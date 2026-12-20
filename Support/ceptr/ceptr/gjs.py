"""Patterns of the LU factors of the system matrices (CEPTR solvers).

The CEPTR linear solvers (solve_type ceptr_direct and precond_type
ceptr_simplified_AJacobian) factor I - gamma J, where J is aJacobian or
aJacobian_precond, with sparse_lu_factor and sparse_lu_solve
(Source/Reactions/SparseLU.H). CEPTR writes what those need, for each:
JacobianLU and JacobianPrecondLU, the compressed sparse row (CSR) pattern
of the factors (the matrix's pattern with the entries the factorization
fills in) and the order of elimination, which does not pivot: the species in
a fill-reducing order (minimum degree), then the temperature. The columns of
each row are stored in that order, so that a row holds its lower part, its
diagonal and its upper part, in turn.

The last unknowns of the order fill in the most: the factorization treats the
last dense_n of them as a dense block, which it eliminates with contiguous
row operations instead of indexed ones. The rows of the block hold every
column of the block (zeros where the factors have none), as their last
dense_n entries. dense_n minimizes a cost model of the factorization (see
dense_block_size); 0 is no block.

Each struct also says where the reactor finds the matrix's entries. With
direct, jacobian_lu() writes J straight in the pattern of the factors (zeros
where only the factorization fills in), so that I - gamma J is formed entry by
entry, in place. Otherwise (QSS mechanisms, whose symbolic aJacobian is dense
and whose _csr forms abort) jacobian() writes J in the CSR layout of the
matrix's _csr form or in the dense layout, and jac_entry() gives, for each
entry of the factors, its position in J, or -1 for the entries that only the
factorization fills in.
"""

from typing import NamedTuple

import ceptr.writer as cw

# The cost of an update through the pattern (an index load and a scattered
# access), relative to one in the dense block (contiguous). With 2, the block
# sizes the model picks matched the fastest measured on drm19, grimech30,
# heptane_lu_88sk, NUIGalway and isooctane_lu (Apple M3 Pro, one core).
INDEXED_UPDATE_COST = 2.0


class Variant(NamedTuple):
    """The names CEPTR writes for one Jacobian variant."""

    matrix: str  # the function that computes it
    csr: str  # the struct of its CSR pattern
    lu: str  # the struct of the pattern of the LU factors of I - gamma J
    count: str  # the number of entries of its CSR pattern


# "f" is aJacobian, "p" aJacobian_precond (JacobianPattern)
VARIANTS = {
    "f": Variant("aJacobian", "JacobianCSR", "JacobianLU", "NUM_JAC_ENTRIES"),
    "p": Variant(
        "aJacobian_precond",
        "JacobianPrecondCSR",
        "JacobianPrecondLU",
        "NUM_PRECOND_JAC_ENTRIES",
    ),
}


def arrow_entries(n):
    """Return the diagonal, last row and last column of an n x n pattern.

    The Jacobians always hold them (the last unknown is the temperature), so
    that I - gamma J has the same pattern as J.
    """
    return (
        {(i, i) for i in range(n)}
        | {(n - 1, m) for m in range(n)}
        | {(k, n - 1) for k in range(n)}
    )


def csr_from_rows(rows, key=None):
    """Return the CSR layout of a pattern, each row's columns sorted by key.

    rows[m] holds the columns of row m. Returns the row pointers, the column
    indices and the position of each entry (k, m), in the order of storage.
    """
    row_ptr = [0]
    col_idx = []
    slots = {}
    for m, columns in enumerate(rows):
        for k in sorted(columns, key=key):
            slots[(k, m)] = len(col_idx)
            col_idx.append(k)
        row_ptr.append(len(col_idx))
    return row_ptr, col_idx, slots


def elimination_order(n, entries):
    """Return the order of elimination: the species by minimum degree, then T.

    The degree of a species is its number of neighbors in the symmetrized
    graph of the species block. Eliminating a species joins its neighbors, as
    the factorization fills in their entries. Ties go to the lower index, so
    the order is reproducible.
    """
    n_species = n - 1
    adjacency = {i: set() for i in range(n_species)}
    for k, m in entries:
        if k != m and k < n_species and m < n_species:
            adjacency[k].add(m)
            adjacency[m].add(k)
    order = []
    left = set(adjacency)
    while left:
        v = min(left, key=lambda i: (len(adjacency[i]), i))
        order.append(v)
        left.remove(v)
        neighbors = adjacency.pop(v)
        for a in neighbors:
            adjacency[a] |= neighbors - {a}
            adjacency[a].discard(v)
    return [*order, n_species]


def dense_fmas(b):
    """Return the multiply-adds of the row-by-row LU of a dense b x b block.

    Row q is updated by each pivot p < q, at b - 1 - p each: the sum of j^2
    for j < b.
    """
    return (b - 1) * b * (2 * b - 1) // 6


def dense_block_size(order, position, rows):
    """Return the size of the dense block that minimizes the factorization's cost.

    A block of size b holds the last b unknowns of the order. Pivots before it
    are eliminated through the pattern from every row they reach, at
    INDEXED_UPDATE_COST per multiply-add; pivots in it, from the block's rows
    only, as a dense LU (zeros included), at 1. Ties go to the smaller block.
    """
    n = len(order)
    upper = {p: sum(position[j] > position[p] for j in rows[p]) for p in order}
    reach = {p: 0 for p in order}
    for i in range(n):
        for k in rows[i]:
            if position[k] < position[i]:
                reach[k] += 1
    sparse = [0.0]
    for p in order:
        sparse.append(sparse[-1] + INDEXED_UPDATE_COST * upper[p] * reach[p])
    best_cost, best = sparse[n], 0
    for b in range(1, n + 1):
        cost = sparse[n - b] + dense_fmas(b)
        if cost < best_cost:
            best_cost, best = cost, b
    return best


class SparseLU:
    """The symbolic LU factorization of a matrix pattern, in a given order.

    entries holds (k, m) for the entry of column k and row m, as in
    JacobianPattern. rows[m] holds the columns of row m once the
    factorization's fill-in is added and, with dense, the dense block's
    columns in the block's rows (dense_n of them, from step dense_start).
    slots gives the position of each entry (k, m) in the CSR layout.
    """

    def __init__(self, n, entries, dense=True):
        self.n = n
        self.order = elimination_order(n, entries)
        self.position = {v: t for t, v in enumerate(self.order)}
        rows = [set() for _ in range(n)]
        for k, m in entries:
            rows[m].add(k)
        # eliminate each pivot from the rows that come after it
        for t, p in enumerate(self.order):
            upper = [j for j in rows[p] if self.position[j] > t]
            for i in self.order[t + 1 :]:
                if p in rows[i]:
                    rows[i].update(upper)
        self.dense_n = dense_block_size(self.order, self.position, rows) if dense else 0
        self.dense_start = n - self.dense_n
        block = set(self.order[self.dense_start :])
        for i in block:
            rows[i] |= block
        self.rows = rows
        # each row's columns in the order of elimination
        self.row_ptr, self.col_idx, self.slots = csr_from_rows(rows, self.position.get)
        self.diag = [self.slots[(m, m)] for m in range(n)]

    def nnz(self):
        """Return the number of entries of the factors."""
        return len(self.col_idx)

    def update_positions(self):
        """Return the position of the entry each sparse update changes.

        The factorization eliminates each row's lower entries through the
        pattern (all of them before the dense block, those of pivots before
        it in the block's rows) in order; pivot k's update of row i takes
        each entry of k's upper part from the entry of the same column in
        row i. This lists, update by update, the position of that entry, so
        that rows are eliminated in place.
        """
        positions = []
        for t, i in enumerate(self.order):
            end = self.row_ptr[i + 1]
            lower_end = self.diag[i] if t < self.dense_start else end - self.dense_n
            for s in range(self.row_ptr[i], lower_end):
                k = self.col_idx[s]
                for u in range(self.diag[k] + 1, self.row_ptr[k + 1]):
                    positions.append(self.slots[(self.col_idx[u], i)])
        return positions


def jacobian_entries(lu, pattern, variant):
    """Return the layout of J and the position in it of each entry of lu.

    The layout is CSR (that of the variant in pattern) unless the mechanism's
    CSR Jacobians abort, then dense. Returns (csr, size of J, positions),
    with -1 for the entries that only the factorization fills in.
    """
    n = lu.n
    if pattern.qss:
        position = {(k, m): k * n + m for k in range(n) for m in range(n)}
        size = n * n
    else:
        _, col_idx, position = pattern.layout(variant)
        size = len(col_idx)
    # lu.slots lists the entries in the order of storage
    entries = [position.get(entry, -1) for entry in lu.slots]
    return not pattern.qss, size, entries


def sparse_lu(fstream, pattern, available):
    """Write the patterns of the LU factors of both system matrices.

    available maps each variant ("f", "p") to whether the mechanism's
    Jacobian of that variant is computed (not a stub that aborts).
    """
    cw.writer(fstream)
    cw.writer(
        fstream,
        cw.comment(
            "the CEPTR CVODE solvers need these patterns; mechanisms without"
            " them still build, and ask for regeneration if a CEPTR solver"
            " is chosen"
        ),
    )
    cw.writer(fstream, "#define PELE_MECHANISM_HAS_SPARSE_LU")
    for variant in VARIANTS:
        write_pattern(fstream, pattern, variant, available[variant])


def write_pattern(fstream, pattern, variant, available):
    """Write the struct of the pattern of the factors of I - gamma J.

    J is the variant's matrix. aJacobian_impl writes the LU layout (direct)
    wherever it was written: then the mechanism has no QSS species and
    computes both variants.
    """
    lu = pattern.lu(variant)
    csr, size, entries = jacobian_entries(lu, pattern, variant)
    direct = pattern.has_template
    matrix, struct = VARIANTS[variant].matrix, VARIANTS[variant].lu

    cw.writer(fstream)
    cw.writer(
        fstream,
        cw.comment(
            f"the pattern of the LU factors of I - gamma {matrix}"
            " (sparse_lu_factor, Source/Reactions/SparseLU.H): compressed sparse"
            " row (CSR, base 0),"
            " each row's columns in the order of elimination, the position of"
            " each diagonal, and the order of elimination"
        ),
    )
    cw.writer(fstream, f"struct {struct} {{")
    cw.writer(fstream, f"static constexpr int n = {lu.n};")
    cw.writer(fstream, f"static constexpr int nnz = {lu.nnz()};")
    cw.writer(
        fstream,
        cw.comment(
            "the dense block: the last dense_n unknowns of the order, from step"
            " dense_start, whose rows hold every column of the block as their"
            " last dense_n entries (0: no block)"
        ),
    )
    cw.writer(fstream, f"static constexpr int dense_start = {lu.dense_start};")
    cw.writer(fstream, f"static constexpr int dense_n = {lu.dense_n};")
    for name in ("row_ptr", "col_idx", "diag", "order"):
        cw.array_accessor(fstream, name, getattr(lu, name))
    cw.writer(
        fstream,
        cw.comment(
            "the step of the order at which each unknown is eliminated: column"
            " k of a row that holds every column is its order_pos[k]-th entry"
        ),
    )
    cw.array_accessor(fstream, "order_pos", [lu.position[i] for i in range(lu.n)])
    positions = lu.update_positions()
    # 16 bits while every position fits, which halves the table
    ctype = "unsigned short" if lu.nnz() <= 65536 else "int"
    cw.writer(
        fstream,
        cw.comment(
            "the position of the entry each update through the pattern changes,"
            " in the order of the factorization, which eliminates rows in place"
        ),
    )
    cw.writer(fstream, f"static constexpr int n_update = {len(positions)};")
    cw.array_accessor(fstream, "update_pos", positions, ctype)
    layout = "CSR" if csr else "dense"
    cw.writer(
        fstream,
        cw.comment(
            f"J, as {matrix}{'_csr' if csr else ''} writes it ({layout}),"
            " and the position in J of each entry of the factors (-1: fill-in)"
        ),
    )
    cw.writer(fstream, f"static constexpr bool csr = {cw.cpp_bool(csr)};")
    cw.writer(fstream, f"static constexpr int njac = {size};")
    cw.writer(
        fstream,
        cw.comment(
            f"whether {matrix} is computed (with QSS, aJacobian_precond never"
            " is, aJacobian only with -qsj; without either with -nj)"
        ),
    )
    cw.writer(
        fstream,
        f"static constexpr bool available = {cw.cpp_bool(available)};",
    )
    cw.array_accessor(fstream, "jac_entry", entries)
    cw.writer(
        fstream,
        cw.comment(
            f"whether jacobian_lu writes {matrix} straight in the pattern of the"
            " factors (nnz values, 0 where only the factorization fills in);"
            " otherwise the reactor gathers it from jacobian through jac_entry"
        ),
    )
    cw.writer(fstream, f"static constexpr bool direct = {cw.cpp_bool(direct)};")
    rank1 = direct and variant == "f" and pattern.rank1
    cw.writer(
        fstream,
        cw.comment(
            "whether, at constant volume (consP 0), J is the matrix of this"
            " pattern plus a rank-1 rest u v^T, u from jacobian_lu (n values),"
            " v 1 in each species column and 0 in T's (JacobianPattern in"
            " CEPTR's jacobian.py); at constant pressure J is the pattern's"
        ),
    )
    cw.writer(fstream, f"static constexpr bool rank1 = {cw.cpp_bool(rank1)};")
    cw.writer(
        fstream,
        cw.comment(
            "entry s at A[s * stride]: stride 1 for one cell's entries in a"
            " row, or the number of cells when they are interleaved; with"
            " rank1 and consP 0, u[i * stride] (n values; ignored otherwise)"
        ),
    )
    cw.writer(
        fstream,
        "template <typename Stride = std::integral_constant<int, 1>,"
        " typename R = amrex::Real>",
    )
    cw.writer(fstream, "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void")

    def arg(name):
        # the arguments are unused when jacobian_lu aborts
        return name if direct else f"/*{name}*/"

    cw.writer(
        fstream,
        f"jacobian_lu(R * AMREX_RESTRICT {arg('A')},"
        f" [[maybe_unused]] R * AMREX_RESTRICT u, const R * AMREX_RESTRICT"
        f" {arg('sc')}, const {cw.PACK_T} {arg('T')}, const int {arg('consP')},"
        f" const Stride {arg('stride')} = Stride{{}}) noexcept {{",
    )
    if direct:
        p = cw.cpp_bool(variant == "p")
        u = "u" if rank1 else "static_cast<R*>(nullptr)"
        cw.writer(
            fstream,
            f"aJacobian_impl<{p}, 2, {struct}>(A, sc, T, consP, stride, {u});",
        )
    else:
        cw.writer(
            fstream,
            f'amrex::Abort("{struct}::jacobian_lu is not available for this'
            ' mechanism");',
        )
    cw.writer(fstream, "}")
    cw.writer(fstream, "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void")
    cw.writer(
        fstream,
        "jacobian(amrex::Real * AMREX_RESTRICT J,"
        " amrex::Real * AMREX_RESTRICT sc, const amrex::Real T,"
        " const int consP) noexcept {",
    )
    cw.writer(fstream, f"{matrix}{'_csr' if csr else ''}(J, sc, T, consP);")
    cw.writer(fstream, "}")
    cw.writer(fstream, "};")

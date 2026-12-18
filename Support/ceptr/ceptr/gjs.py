"""Patterns of the LU factors of the system matrices (custom solvers).

The custom linear solvers (solve_type custom_direct and precond_type
custom_simplified_AJacobian) factor I - gamma J, where J is aJacobian or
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

import ceptr.writer as cw

# The cost of an update through the pattern (an index load and a scattered
# access), relative to one in the dense block (contiguous). With 2, the block
# sizes the model picks matched the fastest measured on drm19, grimech30,
# heptane_lu_88sk, NUIGalway and isooctane_lu (Apple M3 Pro, one core).
INDEXED_UPDATE_COST = 2.0

VARIANTS = (
    # pattern variant, struct, matrix
    ("f", "JacobianLU", "aJacobian"),
    ("p", "JacobianPrecondLU", "aJacobian_precond"),
)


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
    """Return the multiply-adds of the row-by-row LU of a dense b x b block."""
    return sum(b - 1 - p for q in range(b) for p in range(q))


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
        self.row_ptr = [0]
        self.col_idx = []
        self.diag = []
        for m in range(n):
            columns = sorted(rows[m], key=self.position.get)
            self.diag.append(len(self.col_idx) + columns.index(m))
            self.col_idx += columns
            self.row_ptr.append(len(self.col_idx))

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
            begin, end = self.row_ptr[i], self.row_ptr[i + 1]
            where = {self.col_idx[s]: s for s in range(begin, end)}
            lower_end = self.diag[i] if t < self.dense_start else end - self.dense_n
            for s in range(begin, lower_end):
                k = self.col_idx[s]
                for u in range(self.diag[k] + 1, self.row_ptr[k + 1]):
                    positions.append(where[self.col_idx[u]])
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
    entries = []
    for m in range(n):
        for s in range(lu.row_ptr[m], lu.row_ptr[m + 1]):
            entries.append(position.get((lu.col_idx[s], m), -1))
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
            "the custom CVODE solvers need these patterns; mechanisms without"
            " them still build, and ask for regeneration if a custom solver"
            " is chosen"
        ),
    )
    cw.writer(fstream, "#define PELE_MECHANISM_HAS_SPARSE_LU")
    for variant, struct, matrix in VARIANTS:
        lu = pattern.lu(variant)
        csr, size, entries = jacobian_entries(lu, pattern, variant)
        # aJacobian_impl writes the LU layout where it exists and computes
        direct = pattern.has_template and available[variant]
        write_pattern(
            fstream,
            lu,
            struct,
            matrix,
            (csr, size, entries),
            available[variant],
            direct,
            variant == "p",
        )


def write_pattern(fstream, lu, struct, matrix, jac, available, direct, precond):
    """Write the struct of the pattern of the factors of I - gamma matrix.

    jac is (csr, size of J, the position in J of each entry of the factors),
    as jacobian_entries returns it.
    """
    csr, size, entries = jac

    def array(name, values, ctype="int"):
        cw.writer(
            fstream,
            f"AMREX_GPU_HOST_DEVICE static const {ctype} * {name}() noexcept {{",
        )
        cw.writer(
            fstream,
            f"static constexpr {ctype} a[{max(len(values), 1)}] ="
            f" {{{', '.join(map(str, values or [0]))}}};",
        )
        cw.writer(fstream, "return a;")
        cw.writer(fstream, "}")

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
    array("row_ptr", lu.row_ptr)
    array("col_idx", lu.col_idx)
    array("diag", lu.diag)
    array("order", lu.order)
    cw.writer(
        fstream,
        cw.comment(
            "the step of the order at which each unknown is eliminated: column"
            " k of a row that holds every column is its order_pos[k]-th entry"
        ),
    )
    array("order_pos", [lu.position[i] for i in range(lu.n)])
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
    array("update_pos", positions, ctype)
    layout = "CSR" if csr else "dense"
    cw.writer(
        fstream,
        cw.comment(
            f"J, as {matrix}{'_csr' if csr else ''} writes it ({layout}),"
            " and the position in J of each entry of the factors (-1: fill-in)"
        ),
    )
    cw.writer(fstream, f"static constexpr bool csr = {'true' if csr else 'false'};")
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
        f"static constexpr bool available = {'true' if available else 'false'};",
    )
    array("jac_entry", entries)
    cw.writer(
        fstream,
        cw.comment(
            f"whether jacobian_lu writes {matrix} straight in the pattern of the"
            " factors (nnz values, 0 where only the factorization fills in);"
            " otherwise the reactor gathers it from jacobian through jac_entry"
        ),
    )
    cw.writer(
        fstream, f"static constexpr bool direct = {'true' if direct else 'false'};"
    )
    cw.writer(
        fstream,
        cw.comment(
            "entry s at A[s * stride]: stride 1 for one cell's entries in a"
            " row, or the number of cells when they are interleaved"
        ),
    )
    cw.writer(
        fstream,
        "template <typename Stride = std::integral_constant<int, 1>,"
        " typename R = amrex::Real>",
    )
    cw.writer(fstream, "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void")
    cw.writer(
        fstream,
        "jacobian_lu(R * AMREX_RESTRICT "
        + ("A" if direct else "/*A*/")
        + ", const R * AMREX_RESTRICT "
        + ("sc" if direct else "/*sc*/")
        + ", const pele::physics::pack::identity_t<R> "
        + ("T" if direct else "/*T*/")
        + ", const int "
        + ("consP" if direct else "/*consP*/")
        + ", const Stride "
        + ("stride" if direct else "/*stride*/")
        + " = Stride{}) noexcept {",
    )
    if direct:
        p = "true" if precond else "false"
        cw.writer(
            fstream, f"aJacobian_impl<{p}, 2, {struct}>(A, sc, T, consP, stride);"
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

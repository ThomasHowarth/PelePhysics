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

Each struct also says where the reactor finds the matrix's entries: jacobian()
writes J, in the CSR layout of the matrix's _csr form or, where that aborts
(QSS mechanisms, whose symbolic aJacobian is dense), in the dense layout; and
jac_entry() gives, for each entry of the factors, its position in J, or -1
for the entries that only the factorization fills in.
"""

import ceptr.writer as cw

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


class SparseLU:
    """The symbolic LU factorization of a matrix pattern, in a given order.

    entries holds (k, m) for the entry of column k and row m, as in
    JacobianPattern. rows[m] holds the columns of row m once the
    factorization's fill-in is added.
    """

    def __init__(self, n, entries):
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
    n = pattern.n_species + 1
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
        lu = SparseLU(n, pattern.entries[variant])
        csr, size, entries = jacobian_entries(lu, pattern, variant)
        write_pattern(
            fstream, lu, struct, matrix, csr, size, entries, available[variant]
        )


def write_pattern(fstream, lu, struct, matrix, csr, size, entries, available):
    """Write the struct of the pattern of the factors of I - gamma matrix."""

    def array(name, values):
        cw.writer(
            fstream,
            f"AMREX_GPU_HOST_DEVICE static const int * {name}() noexcept {{",
        )
        cw.writer(
            fstream,
            f"static constexpr int a[{len(values)}] = {{{', '.join(map(str, values))}}};",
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
    array("row_ptr", lu.row_ptr)
    array("col_idx", lu.col_idx)
    array("diag", lu.diag)
    array("order", lu.order)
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

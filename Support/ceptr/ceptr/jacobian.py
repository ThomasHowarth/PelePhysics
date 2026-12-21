"""Write jacobian functions."""

import copy
import io
import re
from collections import OrderedDict

import ceptr.constants as cc
import ceptr.gjs as cgjs
import ceptr.production as cprod
import ceptr.utilities as cu
import ceptr.writer as cw


def write_extrapolated_thermo(fstream, n_species, have_h_rt=True):
    """Write c_R, dcRdT and eh_RT of the temperature row, as the EOS has them.

    c_R is cp/R (consP) or cv/R, dcRdT its derivative in T, and eh_RT h/RT
    or e/RT. Outside the fits' range [PELE_THERMO_TMIN, PELE_THERMO_TMAX],
    the EOS extrapolates the enthalpy or energy linearly in T (GET_T_GIVEN_HY
    and _EY): c is c(Tb), at Tb the nearest bound, so dcRdT is 0, and h or e
    is its value at Tb plus c (T - Tb). The right-hand side that the
    Jacobian is of sees them so, through T: methods that need J exact
    (RODAS4) lose their order where it differs. Within the range, Tb is T.

    have_h_rt: whether h_RT, h/RT at T, is computed already: then, where T is
    within the range (in every lane), eh_RT copies it instead of evaluating
    the enthalpy again.
    """
    cw.writer(
        fstream,
        cw.comment(
            "the thermo of the EOS: outside the fits' range, h or e"
            " extrapolated linearly from Tb, the nearest bound, with c(Tb)"
        ),
    )
    cw.writer(
        fstream,
        "const amrex::Real Tb = pele::physics::pack::select("
        "T > amrex::Real(PELE_THERMO_TMAX), amrex::Real(PELE_THERMO_TMAX),"
        " pele::physics::pack::select(T < amrex::Real(PELE_THERMO_TMIN),"
        " amrex::Real(PELE_THERMO_TMIN), T));",
    )
    cw.writer(
        fstream,
        f"amrex::Real c_R[{n_species}], dcRdT[{n_species}], eh_RT[{n_species}];",
    )
    cw.writer(fstream, "if (consP == 1) {")
    cw.writer(fstream, "cp_R(c_R, Tb);")
    cw.writer(fstream, "} else {")
    cw.writer(fstream, "cv_R(c_R, Tb);")
    cw.writer(fstream, "}")
    cw.writer(fstream, "dcvpRdT(dcRdT, Tb);")
    if have_h_rt:
        cw.writer(fstream, "if (pele::physics::pack::all(Tb == T)) {")
        cw.writer(fstream, f"for (int k = 0; k < {n_species}; ++k) {{")
        cw.writer(fstream, "eh_RT[k] = h_RT[k];")
        cw.writer(fstream, "}")
        cw.writer(fstream, "} else {")
        cw.writer(fstream, "speciesEnthalpy(eh_RT, Tb);")
        cw.writer(fstream, "}")
    else:
        cw.writer(fstream, "speciesEnthalpy(eh_RT, Tb);")
    cw.writer(fstream, "const amrex::Real dTb = T - Tb;")
    cw.writer(fstream, "const amrex::Real Tb_T = Tb * invT;")
    cw.writer(
        fstream,
        cw.comment("e/RT = h/RT - 1 for an ideal gas"),
    )
    cw.writer(
        fstream,
        "const amrex::Real eh_shift = amrex::Real(consP == 1 ? 0.0 : 1.0);",
    )
    cw.writer(fstream, f"for (int k = 0; k < {n_species}; ++k) {{")
    cw.writer(fstream, "eh_RT[k] = (eh_RT[k] - eh_shift) * Tb_T + c_R[k] * dTb * invT;")
    cw.writer(
        fstream,
        "dcRdT[k] = pele::physics::pack::select(dTb == amrex::Real(0.0),"
        " dcRdT[k], amrex::Real(0.0));",
    )
    cw.writer(fstream, "}")


class JacobianPattern:
    """The entries of aJacobian and aJacobian_precond, and their CSR layouts.

    Entry (k, m) is d(wdot[m])/d[k]: column k (k = n_species is d/dT) and row
    m (m = n_species is dTdot). The dense Jacobian stores it at k*(n+1)+m.

    A compressed sparse row (CSR) layout stores only the entries in the
    pattern: their values row after row, each row's columns in increasing
    order. Two integer arrays describe it: col_idx, the column of each value,
    and row_ptr, of n+1 entries, where row i's values are row_ptr[i] to
    row_ptr[i+1]-1 (base 0, so row_ptr[0] = 0 and row_ptr[n] = nnz). Variant
    "f" is aJacobian (one pattern for both consP), "p" is aJacobian_precond.
    Both always hold the diagonal, the temperature row and the temperature
    column, so that I - gamma J has the same pattern as J.

    The LU layout of a variant stores the entries in the pattern of the LU
    factors of I - gamma J (gjs.SparseLU, JacobianLU and JacobianPrecondLU):
    row after row, each row's columns in the order of elimination, with zeros
    where only the factorization fills in. The CEPTR solvers form and factor
    I - gamma J in place in it.

    The LU layout of "f" (JacobianLU) holds the entries of the
    constant-pressure form only (system): with the mixture concentration
    held fixed, a collider's derivative by species k is its efficiency less
    the reaction's default, eff_k - d, nonzero for few species. The
    constant-volume form takes eff_k for every k: it is the constant-pressure
    one plus, for each species row m, sum_r nu_mr d_r X_r in every species
    column, a rank-1 term u 1^T (X_r: the collider's factor of reaction r).
    jacobian_lu writes the constant-pressure part in the LU layout and, at
    constant volume, u apart (rank1); the solvers add it with the
    Sherman-Morrison formula. Entries only the constant-volume form writes
    (written with consv set) join the CSR layout of "f" but not system.

    The template writes each position as a placeholder (entry and row_entry),
    which resolve() replaces once every entry is known.

    drop holds species entries (k, m) left out of the precond variant
    (sparsify.py: they never matter in I - gamma h J): that variant's stores
    to them go to jac_dropped, a value the compiler discards with the
    arithmetic that feeds it, and its pattern and LU factors leave them out.
    """

    def __init__(self, n_species, qss=False, drop=None):
        n = n_species
        self.n_species = n
        self.drop = set(drop or ())
        # the rows (m) with an entry left out
        self.dropped_rows = {m for _, m in self.drop}
        self.entries = {v: cgjs.arrow_entries(n + 1) for v in cgjs.VARIANTS}
        # the entries of "f" in the constant-pressure form (JacobianLU), and
        # whether the entries being written are the constant-volume form's
        self.system = {v: cgjs.arrow_entries(n + 1) for v in cgjs.VARIANTS}
        self.consv = False
        # the variants whose constant-volume form has a rank-1 part
        self.rank1 = set()
        # the CSR forms of aJacobian and aJacobian_precond abort
        self.qss = qss
        if qss:
            # The symbolic QSS aJacobian's entries are not recorded: its
            # pattern is dense, which keeps NUM_JAC_ENTRIES and the pattern
            # functions defined (SPARSITY_* probe it at run time instead)
            self.entries["f"] = {(k, m) for k in range(n + 1) for m in range(n + 1)}
        self._layouts = {}
        self._lus = {}
        # whether aJacobian_impl was written: the LU layout exists
        self.has_template = False

    def entry(self, k, m, variants="fp"):
        """Return the C++ lvalue of entry (k, m), written by the variants."""
        dropped = "p" in variants and (k, m) in self.drop
        if dropped:
            variants = variants.replace("p", "")
            if not variants:
                return "jac_dropped"
        for v in variants:
            self.entries[v].add((k, m))
        lu = self._lu_variants(variants)
        for v in lu:
            self.system[v].add((k, m))
        lvalue = f"J[el(at(@E{k}_{m}_{variants}_{lu}@))]"
        return f"(Precond ? jac_dropped : {lvalue})" if dropped else lvalue

    def _lu_variants(self, variants):
        """Return the variants whose LU layout holds what is written."""
        return "" if self.consv else variants

    def row_entry(self, m, variants="fp"):
        """Return the C++ lvalue of entry (k, m) for the loop variable k.

        Every species column of row m joins the pattern, so that they come
        first in the row, in order, and entry (k, m) is at row_ptr[m] + k.
        """
        for v in variants:
            self.entries[v].update((k, m) for k in range(self.n_species))
        lu = self._lu_variants(variants)
        for v in lu:
            self.system[v].update((k, m) for k in range(self.n_species))
        return f"J[el(at(@R{m}_{variants}_{lu}@))]"

    def layout(self, variant):
        """Return the CSR row pointers, column indices and slots (base 0)."""
        if variant not in self._layouts:
            rows = [[] for _ in range(self.n_species + 1)]
            for k, m in self.entries[variant]:
                rows[m].append(k)
            self._layouts[variant] = cgjs.csr_from_rows(rows)
        return self._layouts[variant]

    def lu(self, variant):
        """Return the symbolic LU factorization (gjs.SparseLU) of a variant."""
        if variant not in self._lus:
            # the template's system matrices: the constant-pressure form
            entries = (
                self.system[variant] if self.has_template else self.entries[variant]
            )
            self._lus[variant] = cgjs.SparseLU(self.n_species + 1, entries)
        return self._lus[variant]

    def lu_slot(self, variant, k, m):
        """Return the position of entry (k, m) in a variant's LU layout."""
        return self.lu(variant).slots[(k, m)]

    def nnz(self, variant):
        """Return the number of entries of a variant."""
        return len(self.entries[variant])

    def slot(self, variant, k, m):
        """Return the position of entry (k, m) in a variant's CSR values."""
        return self.layout(variant)[2][(k, m)]

    def resolve(self, text):
        """Replace the placeholders by the positions in every layout.

        The arguments of at(): dense, then the CSR layouts of full and
        precond, then their LU layouts. A position that one variant never
        writes is only reached in code that variant does not run; it takes the
        other variant's value (0 in an LU layout that neither holds: code of
        the constant-volume form, which the LU layout never runs). A row of
        row_entry holds every column, so in the LU layout column k is at its
        step in the order (lu_col).
        """
        n = self.n_species

        def positions(variants, position):
            if not variants:
                return ", ".join("0" for _ in cgjs.VARIANTS)
            values = {v: position(v) for v in variants}
            return ", ".join(
                str(values.get(v, next(iter(values.values())))) for v in cgjs.VARIANTS
            )

        def replace(match):
            kind, a, b = match.group(1), match.group(2), match.group(3)
            if kind == "NNZ":
                return (
                    f"{(n + 1) ** 2}, {self.nnz('f')}, {self.nnz('p')},"
                    f" {self.lu('f').nnz()}, {self.lu('p').nnz()}"
                )
            if kind == "E":
                k, m = int(a), int(b)
                return (
                    f"{k * (n + 1) + m}, "
                    + positions(match.group(4), lambda v: self.slot(v, k, m))
                    + ", "
                    + positions(match.group(5), lambda v: self.lu_slot(v, k, m))
                )
            m = int(a)
            return (
                f"{n + 1}*k + {m}, "
                + positions(match.group(4), lambda v: f"{self.layout(v)[0][m]} + k")
                + ", "
                + positions(
                    match.group(5), lambda v: f"{self.lu(v).row_ptr[m]} + lu_col(k)"
                )
            )

        return re.sub(r"@(NNZ|E|R)(\d*)_?(\d*)_?([fp]*)_?([fp]*)@", replace, text)


def ajac(
    fstream,
    mechanism,
    species_info,
    reaction_info,
    jacobian=True,
    precond=False,
    syms=None,
    pattern=None,
    drop=None,
):
    """Write aJacobian, or with precond aJacobian_precond, and their CSR forms.

    With reactions, all wrap one template, aJacobian_impl<Precond, Layout>
    (write_ajac_template), which the precond call writes first: the converter
    writes aJacobian_precond before aJacobian. The precond call returns the
    JacobianPattern, which the other call takes as pattern. drop: the
    species entries (k, m) that aJacobian_precond leaves out (sparsify.py).
    """
    n_species = species_info.n_species
    n_reactions = mechanism.n_reactions

    # Without reactions, and in the stubs that abort (QSS without the symbolic
    # Jacobian, or no Jacobian), the arguments are unused
    stub = species_info.n_qssa_species > 0 or not jacobian
    if precond:
        if n_reactions > 0 and not stub:
            pattern = write_ajac_template(
                fstream, mechanism, species_info, reaction_info, syms, drop
            )
        else:
            pattern = JacobianPattern(n_species, qss=species_info.n_qssa_species > 0)
            write_csr_structs(fstream, pattern)
    elif pattern is None:
        raise ValueError("ajac needs the pattern of the precond call")

    cw.writer(fstream)
    if precond:
        cw.writer(fstream, cw.comment("compute an approx to the reaction Jacobian"))
    else:
        cw.writer(fstream, cw.comment("compute the reaction Jacobian"))
    cw.writer(fstream, "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE")
    function = cgjs.VARIANTS["p" if precond else "f"].matrix
    flag = "HP" if precond else "consP"
    p = cw.cpp_bool(precond)
    if n_reactions > 0 and not stub:
        cw.writer(
            fstream,
            f"void {function}(amrex::Real * AMREX_RESTRICT J,"
            " const amrex::Real * AMREX_RESTRICT sc, const amrex::Real T,"
            f" const int {flag})",
        )
        cw.writer(fstream, "{")
        cw.writer(fstream, f"aJacobian_impl<{p}, 0>(J, sc, T, {flag});")
        cw.writer(fstream, "}")
        csr_signature(
            fstream,
            function,
            "amrex::Real * AMREX_RESTRICT Jv, const amrex::Real * AMREX_RESTRICT"
            f" sc, const amrex::Real T, const int {flag}",
        )
        cw.writer(fstream, "{")
        cw.writer(fstream, f"aJacobian_impl<{p}, 1>(Jv, sc, T, {flag});")
        cw.writer(fstream, "}")
        csr_pattern(fstream, pattern, precond)
        return pattern

    j = "/*J*/" if stub else "J"
    cw.writer(
        fstream,
        f"void {function}(amrex::Real * {j}, const amrex::Real * /*sc*/,"
        f" const amrex::Real /*T*/, const int /*{flag}*/)",
    )
    cw.writer(fstream, "{")

    cw.writer(fstream)
    # Analytical jacobian not ready with QSS
    if species_info.n_qssa_species > 0:
        cw.writer(
            fstream,
            cw.comment(
                "Analytical Jacobian with QSSA is only supported with symbolic"
                " implementation. Re-build in ceptr with -qsj flag."
            ),
        )
        cw.writer(fstream, "amrex::Abort();")
        cw.writer(fstream)
    elif not jacobian:
        cw.writer(
            fstream,
            cw.comment(
                "Mechanism was generated without a jacobian."
                " Re-build in ceptr without the -nj flag."
            ),
        )
        cw.writer(fstream, "amrex::Abort();")
    else:
        # no reactions
        cw.writer(
            fstream,
            "#if defined(PELE_COMPILE_AJACOBIAN) || !defined(AMREX_USE_HIP)",
        )
        cw.writer(fstream, f"for (int i=0; i<{(n_species + 1) ** 2}; i++) {{")
        cw.writer(fstream, "J[i] = 0.0;")
        cw.writer(fstream, "}")
        cw.writer(fstream, "#else")
        cw.writer(fstream, "amrex::Abort();")
        cw.writer(fstream, "#endif")

    cw.writer(fstream, "}")

    csr_stub(fstream, function, flag, aborts=stub, nnz=pattern.nnz("f"))
    csr_pattern(fstream, pattern, precond)
    return pattern


def ajac_csr_qss(fstream, pattern):
    """Write aJacobian_csr and its pattern next to the symbolic QSS aJacobian.

    The entries of the symbolic Jacobian are not recorded (its pattern is
    dense, see JacobianPattern), so aJacobian_csr aborts.
    """
    csr_stub(fstream, "aJacobian", "consP", aborts=True)
    csr_pattern(fstream, pattern, precond=False)


def csr_signature(fstream, function, arguments):
    """Write the comment and signature of a CSR Jacobian, function_csr."""
    cw.writer(fstream)
    cw.writer(
        fstream,
        cw.comment(
            f"{function}, only the entries in {function}_csr_pattern, in"
            " compressed sparse row (CSR) order"
        ),
    )
    cw.writer(fstream, "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE")
    cw.writer(fstream, f"void {function}_csr({arguments})")


def csr_stub(fstream, function, flag, aborts, nnz=0):
    """Write the CSR form of a Jacobian that is a stub, or has no reactions."""
    jv = "/*Jv*/" if aborts else "Jv"
    csr_signature(
        fstream,
        function,
        f"amrex::Real * {jv}, const amrex::Real * /*sc*/,"
        f" const amrex::Real /*T*/, const int /*{flag}*/",
    )
    cw.writer(fstream, "{")
    if aborts:
        cw.writer(
            fstream,
            f'amrex::Abort("{function}_csr is not available for this mechanism");',
        )
    else:
        # no reactions: the same pattern for both variants
        cw.writer(fstream, f"for (int i=0; i<{nnz}; i++) {{")
        cw.writer(fstream, "Jv[i] = 0.0;")
        cw.writer(fstream, "}")
    cw.writer(fstream, "}")


def write_csr_structs(fstream, pattern):
    """Write the CSR patterns of aJacobian and aJacobian_precond as structs.

    Their arrays are static constexpr in host-device functions, as in
    JacobianLU, so that both host and device code read them: the CSR
    temperature row of aJacobian_impl and the *_csr_pattern functions.
    """
    for variant, names in cgjs.VARIANTS.items():
        row_ptr, col_idx, _ = pattern.layout(variant)
        function = names.matrix
        cw.writer(fstream)
        cw.writer(
            fstream,
            cw.comment(
                f"the CSR pattern (base 0) of {function}_csr: rows dwdot[k]/dt"
                " then dTdot, columns d/d[k] then d/dT"
            ),
        )
        cw.writer(fstream, f"struct {names.csr}")
        cw.writer(fstream, "{")
        cw.writer(fstream, f"static constexpr int n = {pattern.n_species + 1};")
        cw.writer(fstream, f"static constexpr int nnz = {pattern.nnz(variant)};")
        cw.array_accessor(fstream, "row_ptr", row_ptr)
        cw.array_accessor(fstream, "col_idx", col_idx)
        cw.writer(fstream, "};")


def csr_pattern(fstream, pattern, precond):
    """Write the number of entries and the CSR pattern of a Jacobian."""
    names = cgjs.VARIANTS["p" if precond else "f"]
    function, struct, count = names.matrix, names.csr, names.count
    cw.writer(fstream)
    for line in (
        f"the compressed sparse row (CSR) pattern of {function}_csr ({struct}),",
        f"base 0: the values of row i are entries row_ptr[i] to row_ptr[i+1]-1 of"
        f" {function}_csr,",
        "and col_idx holds the column of each. Rows dwdot[k]/dt then dTdot,",
        "columns d/d[k] then d/dT; row_ptr has NUM_SPECIES+2 entries.",
    ):
        cw.writer(fstream, cw.comment(line))
    cw.writer(fstream, f"constexpr int {count} = {struct}::nnz;")
    cw.writer(
        fstream,
        f"inline void {function}_csr_pattern(int * row_ptr, int * col_idx)",
    )
    cw.writer(fstream, "{")
    cw.writer(fstream, f"for (int i = 0; i <= {struct}::n; ++i) {{")
    cw.writer(fstream, f"row_ptr[i] = {struct}::row_ptr()[i];")
    cw.writer(fstream, "}")
    cw.writer(fstream, f"for (int i = 0; i < {struct}::nnz; ++i) {{")
    cw.writer(fstream, f"col_idx[i] = {struct}::col_idx()[i];")
    cw.writer(fstream, "}")
    cw.writer(fstream, "}")


def write_ajac_template(
    fstream, mechanism, species_info, reaction_info, syms=None, drop=None
):
    """Write aJacobian_impl<Precond, Layout, LU>, the body of every aJacobian.

    The approximation (Precond, for aJacobian_precond) drops the dependence of
    the falloff blending on the concentrations; its flag, passed as consP, is
    HP. Layout places the entries (see JacobianPattern): 0 the dense matrix, 1
    the CSR layout of the variant, 2 the pattern of its LU factors, LU
    (JacobianLU or JacobianPrecondLU, which call it: jacobian_lu), with its
    entries stride apart (1 when contiguous; the number of cells when the
    cells' entries are interleaved, as GPUs store the factors). Otherwise
    they are the same, so one body serves all, with the branches resolved at
    compile time.

    Without QSS species, it is generic in the value type R as well
    (amrex::Real by default), as productionRate: on CPUs, it takes packs of
    cells (packed_body).

    drop: the entries the precond variant leaves out (JacobianPattern).

    Returns the JacobianPattern of the entries the body writes.
    """
    n_species = species_info.n_species
    pattern = JacobianPattern(n_species, drop=drop)
    # generic in the value type, as productionRate: packs of cells on CPUs
    packed = species_info.n_qssa_species == 0
    real = "R" if packed else "amrex::Real"
    temperature = cw.PACK_T if packed else real
    # The positions are known once every entry is: write to a buffer, after
    # the template's header, which packed_body leaves as it is
    out, head, fstream = fstream, io.StringIO(), io.StringIO()

    cw.writer(head)
    cw.writer(
        head,
        cw.comment(
            "the reaction Jacobian, or with Precond an approx to it, in Layout:"
            " 0 dense, 1 CSR (aJacobian, aJacobian_precond and their _csr"
            " forms), 2 the pattern of the LU factors LU (jacobian_lu of"
            " JacobianLU and JacobianPrecondLU)"
        ),
    )
    cw.writer(
        head,
        "template <bool Precond, int Layout, typename LU = void,"
        " typename Stride = std::integral_constant<int, 1>"
        + (", typename R = amrex::Real>" if packed else ">"),
    )
    cw.writer(fstream, "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE")
    cw.writer(
        fstream,
        f"void aJacobian_impl({real} * AMREX_RESTRICT J,"
        f" const {real} * AMREX_RESTRICT sc, const {temperature} T,"
        " const int consP, [[maybe_unused]] const Stride stride = Stride{},"
        f" [[maybe_unused]] {real} * AMREX_RESTRICT jac_u = nullptr)",
    )
    cw.writer(fstream, "{")
    cw.writer(fstream)
    cw.writer(
        fstream,
        "#if defined(PELE_COMPILE_AJACOBIAN) || !defined(AMREX_USE_HIP)",
    )
    cw.writer(
        fstream,
        cw.comment(
            "the position of an entry: in the dense matrix, in the CSR layout"
            " of aJacobian (full) or aJacobian_precond (precond), or in the"
            " pattern of their LU factors"
        ),
    )
    cw.writer(
        fstream,
        "constexpr auto at = [](const int dense, const int full, const int precond,"
        " const int full_lu, const int precond_lu) {",
    )
    cw.writer(fstream, "if constexpr (Layout == 0) {")
    cw.writer(fstream, "return dense;")
    cw.writer(fstream, "} else if constexpr (Layout == 1) {")
    cw.writer(fstream, "return Precond ? precond : full;")
    cw.writer(fstream, "} else {")
    cw.writer(fstream, "return Precond ? precond_lu : full_lu;")
    cw.writer(fstream, "}")
    cw.writer(fstream, "};")
    cw.writer(
        fstream,
        cw.comment(
            "the position of column k in a row that holds every column: k, or"
            " in the LU layout its step in the order of elimination"
        ),
    )
    cw.writer(fstream, "[[maybe_unused]] constexpr auto lu_col = [](const int k) {")
    cw.writer(fstream, "if constexpr (Layout == 2) {")
    cw.writer(fstream, "return static_cast<int>(LU::order_pos()[k]);")
    cw.writer(fstream, "} else {")
    cw.writer(fstream, "return k;")
    cw.writer(fstream, "}")
    cw.writer(fstream, "};")
    cw.writer(
        fstream,
        cw.comment(
            "the offset in J of position i: in the LU layout, positions are"
            " stride apart (a cell's entries interleaved with other cells')"
        ),
    )
    cw.writer(fstream, "[[maybe_unused]] const auto el = [=](const int i) {")
    cw.writer(fstream, "if constexpr (Layout == 2) {")
    cw.writer(fstream, "return i * stride;")
    cw.writer(fstream, "} else {")
    cw.writer(fstream, "return i;")
    cw.writer(fstream, "}")
    cw.writer(fstream, "};")
    cw.writer(fstream, "constexpr int n_entries = at(@NNZ@);")
    cw.writer(fstream, "for (int i=0; i<n_entries; i++) {")
    cw.writer(fstream, "J[el(i)] = 0.0;")
    cw.writer(fstream, "}")
    cw.writer(
        fstream,
        cw.comment(
            "the LU layouts, at constant volume: the rank-1 rest of J, u 1^T"
            " over the species columns, u in jac_u (n+1 values, stride apart)"
        ),
    )
    cw.writer(fstream, "if constexpr (Layout == 2) {")
    cw.writer(fstream, "if (consP == 0 && jac_u != nullptr) {")
    cw.writer(fstream, f"for (int i=0; i<{n_species + 1}; i++) {{")
    cw.writer(fstream, "jac_u[el(i)] = 0.0;")
    cw.writer(fstream, "}")
    cw.writer(fstream, "}")
    cw.writer(fstream, "}")
    cw.writer(fstream)

    cw.writer(fstream, f"amrex::Real wdot[{n_species}];")
    if pattern.drop:
        cw.writer(
            fstream,
            cw.comment(
                "where the precond variant stores the entries it leaves out (discarded)"
            ),
        )
        cw.writer(fstream, "[[maybe_unused]] amrex::Real jac_dropped = 0.0;")
    cw.writer(fstream, "for (auto& val : wdot) {")
    cw.writer(fstream, "val = 0.0;")
    cw.writer(fstream, "}")

    cw.writer(fstream)

    cw.writer(fstream, "const amrex::Real invT = 1.0 / T;")
    cw.writer(fstream, "const amrex::Real invT2 = invT * invT;")
    cw.writer(fstream, "[[maybe_unused]] const amrex::Real logT = log(T);")

    cw.writer(fstream)

    cw.writer(
        fstream,
        cw.comment("reference concentration: P_atm / (RT) in inverse mol/m^3"),
    )
    cw.writer(
        fstream,
        f"amrex::Real refC = {cc.Patm_pa:g} / {cc.R_si:.15g} / T;",
    )
    cw.writer(fstream, "[[maybe_unused]] amrex::Real refCinv = 1.0 / refC;")

    cw.writer(fstream)

    cw.writer(fstream, cw.comment("compute the mixture concentration"))
    cw.writer(fstream, "[[maybe_unused]] amrex::Real mixture = 0.0;")
    cw.writer(fstream, f"for (int k = 0; k < {n_species}; ++k) {{")
    cw.writer(fstream, "mixture += sc[k];")
    cw.writer(fstream, "}")

    cw.writer(fstream)

    cw.writer(fstream, cw.comment("compute the Gibbs free energy"))
    cw.writer(fstream, f"amrex::Real g_RT[{n_species}];")
    cw.writer(fstream, "gibbs(g_RT, T);")
    if species_info.n_qssa_species > 0:
        cw.writer(
            fstream,
            f"amrex::Real g_RT_qss[{species_info.n_qssa_species}];",
        )
        cw.writer(fstream, "gibbs_qss(g_RT_qss, T);")
    cu.write_gibbs_exp(fstream, mechanism, species_info)

    cw.writer(fstream)

    cw.writer(fstream, cw.comment("compute the species enthalpy"))
    cw.writer(fstream, f"amrex::Real h_RT[{n_species}];")
    cw.writer(fstream, "speciesEnthalpy(h_RT, T);")
    if species_info.n_qssa_species > 0:
        cw.writer(
            fstream,
            f"[[maybe_unused]] amrex::Real h_RT_qss[{species_info.n_qssa_species}];",
        )
        cw.writer(fstream, "speciesEnthalpy_qss(h_RT_qss, T);")

    if species_info.n_qssa_species > 0:
        cw.writer(fstream)
        cw.writer(fstream, cw.comment("Fill sc_qss here"))
        cw.writer(
            fstream,
            f"amrex::Real sc_qss[{species_info.n_qssa_species}];",
        )
        cw.writer(
            fstream,
            "amrex::Real"
            f" kf_qss[{reaction_info.n_qssa_reactions}],"
            f" qf_qss[{reaction_info.n_qssa_reactions}],"
            f" qr_qss[{reaction_info.n_qssa_reactions}];",
        )
        cw.writer(fstream, "comp_k_f_qss(T, invT, logT, kf_qss);")
        cw.writer(
            fstream,
            "comp_qss_coeff(kf_qss, qf_qss, qr_qss, sc, T, g_RT, g_RT_qss);",
        )
        cw.writer(fstream, "comp_sc_qss(sc_qss, qf_qss, qr_qss);")
        cw.writer(fstream)

    cw.writer(fstream)

    tb_names, log_names = cu.declare_shared_enhancements(
        fstream,
        map(mechanism.reaction, reaction_info.idxmap),
        lambda r: cu.enhancement_d(mechanism, species_info, r),
    )

    cw.writer(
        fstream,
        "[[maybe_unused]] amrex::Real phi_f, k_f, k_r, phi_r, Kc, q, q_nocor,"
        " Corr, alpha;",
    )
    cw.writer(
        fstream,
        "[[maybe_unused]] amrex::Real dlnkfdT, dlnk0dT, dlnKcdT, dkrdT, dqdT;",
    )
    cw.writer(
        fstream,
        f"[[maybe_unused]] amrex::Real dqdci, dcdc_fac, dqdc[{n_species}];",
    )
    cw.writer(fstream, "[[maybe_unused]] amrex::Real Pr, fPr, F, k_0, lnPr;")
    cw.writer(
        fstream,
        "[[maybe_unused]] amrex::Real lnFcent, troe_c, troe_n, troePr_den,"
        " troePr, troe;",
    )
    cw.writer(fstream, "[[maybe_unused]] amrex::Real Fcent1, Fcent2, Fcent3, Fcent;")
    cw.writer(fstream, "[[maybe_unused]] amrex::Real dlnFdc, dlnFdn, dlnFdcn_fac;")
    cw.writer(
        fstream,
        "[[maybe_unused]] amrex::Real dlnPrdT, dlnfPrdT, dlnFdT, dlnFcentdT,"
        " dlnFdlnPr, dlnCorrdT;",
    )

    for orig_idx, _ in reaction_info.idxmap.items():
        reaction = mechanism.reaction(orig_idx)

        cw.writer(
            fstream,
            cw.comment(f"reaction {orig_idx}: {reaction.equation}"),
        )
        ajac_reaction_d(
            fstream,
            mechanism,
            species_info,
            reaction_info,
            reaction,
            orig_idx,
            syms=syms,
            tb_names=tb_names,
            log_names=log_names,
            pattern=pattern,
        )
        cw.writer(fstream)

    write_extrapolated_thermo(fstream, n_species)

    cw.writer(fstream)

    write_temperature_row(fstream, n_species, pattern)
    cw.writer(fstream, "#else")
    cw.writer(fstream, "amrex::Abort();")
    cw.writer(fstream, "#endif")

    cw.writer(fstream, "}")

    fstream, body = out, fstream.getvalue()
    if packed:
        body = cprod.packed_body(body, batch=False)
    pattern.has_template = True
    write_csr_structs(fstream, pattern)
    fstream.write(head.getvalue() + pattern.resolve(body))
    return pattern


def write_temperature_row(fstream, n_species, pattern):
    """Write dTdot/d[X] and dTdot/dT from the species rows of the Jacobian.

    The dense form loops over the matrix. The CSR forms loop over the pattern
    (JacobianCSR, JacobianPrecondCSR), in which each species row ends with its
    d/dT entry and the dTdot row is complete: they sum the same entries in the
    same order, which gives the same values. The LU layout loops over the
    pattern of the factors in the same way: T is last in the order, so each
    row still ends with d/dT, and the dTdot row holds every column, column k
    at lu_col(k); the entries only the factorization fills in are 0, which
    leaves the sums as they are.
    """
    n = n_species
    dense_t = n * (n + 1)

    def mixture_sums(dhdt_entry):
        cw.writer(fstream, f"for (int k = 0; k < {n}; ++k) {{")
        cw.writer(fstream, "cmix += c_R[k]*sc[k];")
        cw.writer(fstream, "dcmixdT += dcRdT[k]*sc[k];")
        cw.writer(fstream, "ehmix += eh_RT[k]*wdot[k];")
        cw.writer(
            fstream,
            f"dehmixdT += invT*(c_R[k]-eh_RT[k])*wdot[k] + eh_RT[k]*J[{dhdt_entry}];",
        )
        cw.writer(fstream, "}")

    cw.writer(
        fstream,
        "amrex::Real cmix = 0.0, ehmix = 0.0, dcmixdT=0.0, dehmixdT=0.0;",
    )
    cw.writer(fstream, "if constexpr (Layout != 0) {")
    for name in ("row_ptr", "col_idx"):
        cw.writer(fstream, f"const int* {name} = nullptr;")
        cw.writer(fstream, "if constexpr (Layout == 2) {")
        cw.writer(fstream, f"{name} = LU::{name}();")
        cw.writer(fstream, "} else {")
        cw.writer(
            fstream,
            f"{name} = Precond ? {cgjs.VARIANTS['p'].csr}::{name}()"
            f" : {cgjs.VARIANTS['f'].csr}::{name}();",
        )
        cw.writer(fstream, "}")
    mixture_sums("el(row_ptr[k+1]-1)")
    cw.writer(fstream)
    cw.writer(fstream, "const amrex::Real cmixinv = 1.0/cmix;")
    cw.writer(fstream, "const amrex::Real tmp1 = ehmix*cmixinv;")
    cw.writer(fstream, "const amrex::Real tmp3 = cmixinv*T;")
    cw.writer(fstream, "const amrex::Real tmp2 = tmp1*tmp3;")
    cw.writer(
        fstream,
        cw.comment(
            "dTdot/d[X]: sum eh_RT[m]*d(wdot[m])/d[X] into the dTdot row, which"
            " is still 0, row by row"
        ),
    )
    cw.writer(fstream, f"amrex::Real* AMREX_RESTRICT Jt = J + el(row_ptr[{n}]);")
    cw.writer(fstream, f"for (int m = 0; m < {n}; ++m) {{")
    cw.writer(fstream, "for (int i = row_ptr[m]; i < row_ptr[m+1]-1; ++i) {")
    cw.writer(fstream, "Jt[el(lu_col(col_idx[i]))] += eh_RT[m]*J[el(i)];")
    cw.writer(fstream, "}")
    cw.writer(fstream, "}")
    cw.writer(fstream, f"for (int k = 0; k < {n}; ++k) {{")
    cw.writer(fstream, "Jt[el(lu_col(k))] = tmp2*c_R[k] - tmp3*Jt[el(lu_col(k))];")
    cw.writer(fstream, "}")
    cw.writer(fstream, cw.comment("dTdot/dT"))
    cw.writer(fstream, f"Jt[el({n})] = -tmp1 + tmp2*dcmixdT - tmp3*dehmixdT;")
    cw.writer(
        fstream,
        cw.comment(
            "u's temperature row, as the species columns' of Jt: dTdot/d[X]"
            " takes -tmp3 sum eh_RT[m] u[m] from the rank-1 rest"
        ),
    )
    cw.writer(fstream, "if constexpr (Layout == 2) {")
    cw.writer(fstream, "if (consP == 0 && jac_u != nullptr) {")
    cw.writer(fstream, "amrex::Real ueh = 0.0;")
    cw.writer(fstream, f"for (int m = 0; m < {n}; ++m) {{")
    cw.writer(fstream, "ueh += eh_RT[m]*jac_u[el(m)];")
    cw.writer(fstream, "}")
    cw.writer(fstream, f"jac_u[el({n})] = -tmp3*ueh;")
    cw.writer(fstream, "}")
    cw.writer(fstream, "}")
    cw.writer(fstream, "} else {")
    mixture_sums(f"{dense_t}+k")
    cw.writer(fstream)
    cw.writer(fstream, "amrex::Real cmixinv = 1.0/cmix;")
    cw.writer(fstream, "amrex::Real tmp1 = ehmix*cmixinv;")
    cw.writer(fstream, "amrex::Real tmp3 = cmixinv*T;")
    cw.writer(fstream, "amrex::Real tmp2 = tmp1*tmp3;")
    cw.writer(fstream, "amrex::Real dehmixdc;")
    cw.writer(fstream, cw.comment("dTdot/d[X]"))
    cw.writer(fstream, f"for (int k = 0; k < {n}; ++k) {{")
    cw.writer(fstream, "dehmixdc = 0.0;")
    cw.writer(fstream, f"for (int m = 0; m < {n}; ++m) {{")
    cw.writer(fstream, f"dehmixdc += eh_RT[m]*J[k*{n + 1}+m];")
    cw.writer(fstream, "}")
    cw.writer(fstream, f"J[k*{n + 1}+{n}] = tmp2*c_R[k] - tmp3*dehmixdc;")
    cw.writer(fstream, "}")
    cw.writer(fstream, cw.comment("dTdot/dT"))
    cw.writer(
        fstream,
        f"J[{dense_t + n}] = -tmp1 + tmp2*dcmixdT - tmp3*dehmixdT;",
    )
    cw.writer(fstream, "}")


def ajac_symbolic(
    fstream,
    mechanism,
    species_info,
    reaction_info,
    jacobian=True,
    syms=None,
):
    """Print the Jacobian obtained from symbolic recording."""
    n_species = species_info.n_species
    n_qssa_species = species_info.n_qssa_species
    n_reactions = mechanism.n_reactions

    cw.writer(fstream)

    # main
    cw.writer(
        fstream,
        "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void "
        " aJacobian(amrex::Real * AMREX_RESTRICT J,"
        " amrex::Real * AMREX_RESTRICT sc, amrex::Real T, const int consP)",
    )
    cw.writer(fstream, "{")

    if not jacobian:
        cw.writer(
            fstream,
            cw.comment(
                "Mechanism was generated without a jacobian."
                " Re-build in ceptr without the -nj flag."
            ),
        )
        cw.writer(fstream, "amrex::Abort();")
        return

    cw.writer(
        fstream,
        "#if defined(PELE_COMPILE_AJACOBIAN) || !defined(AMREX_USE_HIP)",
    )

    if syms.hformat == "cpu":
        cw.writer(
            fstream,
            f"amrex::Real dscqss_dsc[{n_species * n_qssa_species}];",
        )
        cw.writer(
            fstream,
            f"for (int i=0; i<{(n_species * n_qssa_species)}; i++) {{",
        )
        cw.writer(fstream, "dscqss_dsc[i] = 0.0;")
        cw.writer(fstream, "}")

    cw.writer(fstream, "const amrex::Real invT = 1.0 / T;")
    cw.writer(fstream, "[[maybe_unused]] const amrex::Real logT = log(T);")
    cw.writer(fstream)

    if n_reactions == 0:
        cw.writer(fstream)
    else:
        cw.writer(
            fstream,
            cw.comment("reference concentration: P_atm / (RT) in inverse mol/m^3"),
        )
        cw.writer(
            fstream,
            f"const amrex::Real refC = {cc.Patm_pa:g} / {cc.R_si:.15g} * invT;",
        )
        cw.writer(fstream, "[[maybe_unused]] const amrex::Real refCinv = 1 / refC;")

    cw.writer(fstream, f"amrex::Real g_RT[{species_info.n_species}];")
    cw.writer(fstream, f"amrex::Real h_RT[{n_species}];")
    if species_info.n_qssa_species > 0:
        cw.writer(
            fstream,
            f"amrex::Real g_RT_qss[{species_info.n_qssa_species}];",
        )
        cw.writer(
            fstream,
            f"[[maybe_unused]] amrex::Real h_RT_qss[{species_info.n_qssa_species}];",
        )
        cw.writer(
            fstream,
            f"amrex::Real sc_qss[{max(1, species_info.n_qssa_species)}];",
        )
        if syms.store_in_jacobian:
            cw.writer(
                fstream,
                f"amrex::Real kf_qss[{reaction_info.n_qssa_reactions}];",
            )
        else:
            cw.writer(
                fstream,
                f"amrex::Real kf_qss[{reaction_info.n_qssa_reactions}],"
                f" qf_qss[{reaction_info.n_qssa_reactions}],"
                f" qr_qss[{reaction_info.n_qssa_reactions}];",
            )

    # prepare dwdotdT
    cw.writer(fstream, "amrex::Real T_pert1, pertT;")
    cw.writer(
        fstream,
        f"amrex::Real wdot_pert1[{n_species}], wdot[{n_species}];",
    )
    cw.writer(fstream)
    cw.writer(fstream, cw.comment("dwdot/dT by finite difference"))
    cw.writer(fstream, "pertT = 1e-2;")
    cw.writer(fstream, "T_pert1 = T + pertT;")
    cw.writer(fstream)
    if syms.store_in_jacobian:
        cw.writer(fstream, "const amrex::Real invT_pert1 = 1.0 / T_pert1;")
        cw.writer(fstream, "const amrex::Real logT_pert1 = log(T_pert1);")
        cw.writer(
            fstream,
            "productionRate_light(wdot_pert1, sc, g_RT, g_RT_qss, sc_qss,"
            f" kf_qss, &J[{0}], &J[{reaction_info.n_qssa_reactions}], T_pert1,"
            " invT_pert1, logT_pert1);",
        )
        cw.writer(
            fstream,
            "productionRate_light(wdot, sc, g_RT, g_RT_qss, sc_qss,"
            f" kf_qss, &J[{0}], &J[{reaction_info.n_qssa_reactions}], T,"
            " invT, logT);",
        )
    else:
        cw.writer(fstream, "productionRate(wdot_pert1, sc, T_pert1);")
        cw.writer(fstream, "productionRate(wdot, sc, T);")

    cw.writer(fstream)
    if n_reactions > 0:
        # nclassd = n_reactions - nspecial
        # nCorr   = n3body + ntroe + nsri + nlindemann

        # Kc stuff
        if not syms.store_in_jacobian:
            cw.writer(fstream, cw.comment("compute the Gibbs free energy"))
            cw.writer(fstream, "gibbs(g_RT, T);")
            if species_info.n_qssa_species > 0:
                cw.writer(fstream, "gibbs_qss(g_RT_qss, T);")
            cw.writer(fstream)
        cw.writer(fstream, cw.comment("compute the species enthalpy"))
        cw.writer(fstream, "speciesEnthalpy(h_RT, T);")
        if not syms.store_in_jacobian:
            if species_info.n_qssa_species > 0:
                cw.writer(fstream, "speciesEnthalpy_qss(h_RT_qss, T);")

        if species_info.n_qssa_species > 0:
            if not syms.store_in_jacobian:
                cw.writer(fstream, cw.comment("Fill sc_qss here"))
                cw.writer(fstream, "comp_k_f_qss(T, invT, logT, kf_qss);")
                cw.writer(
                    fstream,
                    "comp_qss_coeff(kf_qss, qf_qss, qr_qss, sc, T, g_RT, g_RT_qss);",
                )
                cw.writer(fstream, "comp_sc_qss(sc_qss, qf_qss, qr_qss);")
                cw.writer(fstream)
            # cw.writer(fstream,"comp_Kc_qss(invT, g_RT, g_RT_qss, Kc_qss);")

            # Initialize the big Jacobian array
            cw.writer(fstream, f"for (int i=0; i<{(n_species + 1) ** 2}; i++) {{")
            cw.writer(fstream, "J[i] = 0.0;")
            cw.writer(fstream, "}")

            # Now write out the species jacobian terms
            cw.writer(fstream, cw.comment("Species terms"))
            if syms.hformat == "cpu":
                syms.write_symjac_to_cpp_cpu(species_info, cw, fstream)
            else:
                syms.write_symjac_to_cpp_gpu(species_info, cw, fstream)

            cw.writer(fstream)

    # dwdotdT
    cw.writer(fstream)
    cw.writer(fstream, f"for (int k = 0; k < {n_species} ; k++) {{")
    cw.writer(
        fstream,
        f"J[{n_species * (n_species + 1)} + k] = (wdot_pert1[k] - wdot[k])/(pertT);",
    )
    cw.writer(fstream, "}")

    # depends on dwdotdT and dwdotdsc
    write_extrapolated_thermo(fstream, n_species, have_h_rt=n_reactions > 0)

    cw.writer(fstream)

    cw.writer(
        fstream,
        "amrex::Real cmix = 0.0, ehmix = 0.0, dcmixdT=0.0, dehmixdT=0.0;",
    )
    cw.writer(fstream, f"for (int k = 0; k < {n_species}; ++k) {{")
    cw.writer(fstream, "cmix += c_R[k]*sc[k];")
    cw.writer(fstream, "dcmixdT += dcRdT[k]*sc[k];")
    cw.writer(fstream, "ehmix += eh_RT[k]*wdot[k];")
    cw.writer(
        fstream,
        "dehmixdT += invT*(c_R[k]-eh_RT[k])*wdot[k] +"
        f" eh_RT[k]*J[{n_species * (n_species + 1)}+k];",
    )
    cw.writer(fstream, "}")

    cw.writer(fstream)
    cw.writer(fstream, "amrex::Real cmixinv = 1.0/cmix;")
    cw.writer(fstream, "amrex::Real tmp1 = ehmix*cmixinv;")
    cw.writer(fstream, "amrex::Real tmp3 = cmixinv*T;")
    cw.writer(fstream, "amrex::Real tmp2 = tmp1*tmp3;")
    cw.writer(fstream, "amrex::Real dehmixdc;")

    cw.writer(fstream, cw.comment("dTdot/d[X]"))
    cw.writer(fstream, f"for (int k = 0; k < {n_species}; ++k) {{")
    cw.writer(fstream, "dehmixdc = 0.0;")
    cw.writer(fstream, f"for (int m = 0; m < {n_species}; ++m) {{")
    cw.writer(fstream, f"dehmixdc += eh_RT[m]*J[k*{n_species + 1}+m];")
    cw.writer(fstream, "}")
    cw.writer(
        fstream,
        f"J[k*{n_species + 1}+{n_species}] = tmp2*c_R[k] - tmp3*dehmixdc;",
    )
    cw.writer(fstream, "}")

    cw.writer(fstream, cw.comment("dTdot/dT"))
    cw.writer(
        fstream,
        f"J[{n_species * (n_species + 1) + n_species}] = -tmp1 +"
        " tmp2*dcmixdT - tmp3*dehmixdT;",
    )

    cw.writer(fstream, "#else")
    cw.writer(fstream, "amrex::Abort();")
    cw.writer(fstream, "#endif")
    cw.writer(fstream, "}")

    cw.writer(fstream)


def ajac_reaction_d(
    fstream,
    mechanism,
    species_info,
    reaction_info,
    reaction,
    orig_idx,
    syms=None,
    tb_names=None,
    log_names=(),
    pattern=None,
):
    """Write jacobian of reaction.

    tb_names maps the enhancements that several reactions share to the
    variables that hold them (see cu.shared_enhancements), and log_names
    are those whose logarithm is declared too (see cu.log_enhancements).
    pattern (a JacobianPattern) records the entries written and names their
    positions.
    """
    n_species = species_info.n_species
    remove_forward = cu.is_remove_forward(reaction_info, orig_idx)

    rp = cu.rate_params(mechanism, reaction)
    third_body = rp.third_body
    falloff = rp.falloff
    is_troe = rp.is_troe
    is_sri = rp.is_sri
    pef, beta, ae = rp.pef, rp.beta, rp.ae
    low_pef, low_beta, low_ae = rp.low_pef, rp.low_beta, rp.low_ae
    plog = rp.plog
    plog_sums = rp.plog_sums
    if falloff:
        comment = "a third-body and pressure-fall-off reaction"
    elif plog and third_body:
        comment = "a third-body, non-pressure-fall-off, and PLOG reaction"
    elif plog:
        comment = "a non-third-body and non-pressure-fall-off reaction (PLOG)"
    elif third_body:
        comment = "a third-body and non-pressure-fall-off reaction"
    else:
        comment = "a non-third-body and non-pressure-fall-off reaction"
    cw.writer(fstream, cw.comment(comment))
    if is_troe:
        troe = rp.falloff_coeffs
        ntroe = len(troe)

    has_alpha = False
    corr_s = ""
    if not third_body and not falloff:
        pass
    elif cu.is_explicit_collider(reaction):
        pass
    elif not falloff:
        corr_s = "alpha *"
        has_alpha = True
    else:
        corr_s = "Corr *"
        has_alpha = True

    rea_dict = OrderedDict()
    pro_dict = OrderedDict()
    all_dict = OrderedDict()
    sum_nuk = 0
    all_reactants = copy.deepcopy(reaction.reactants)
    all_products = copy.deepcopy(reaction.products)
    # The explicit collider is a reactant and a product of the rate of progress
    all_reactants = cu.with_explicit_collider(reaction, all_reactants)
    all_products = cu.with_explicit_collider(reaction, all_products)

    # Build rea_dict containing reaction species
    for symbol, coefficient in all_reactants.items():
        k = species_info.ordered_idx_map[symbol]
        sum_nuk -= coefficient
        if k in rea_dict:
            coe_old = rea_dict[k][1]
            rea_dict[k] = (symbol, coefficient + coe_old)
        else:
            rea_dict[k] = (symbol, coefficient)

    # Build pro_dict containing product species
    for symbol, coefficient in all_products.items():
        k = species_info.ordered_idx_map[symbol]
        sum_nuk += coefficient
        if k in pro_dict:
            coe_old = pro_dict[k][1]
            pro_dict[k] = (symbol, coefficient + coe_old)
        else:
            pro_dict[k] = (symbol, coefficient)

    # Build the dict with species and coefficients
    for k in range(n_species):
        if k in rea_dict and k in pro_dict:
            sr, nur = rea_dict[k]
            sp, nup = pro_dict[k]
            all_dict[k] = (sr, nup - nur)
        elif k in rea_dict:
            sr, nur = rea_dict[k]
            all_dict[k] = (sr, -nur)
        elif k in pro_dict:
            sp, nup = pro_dict[k]
            all_dict[k] = (sp, nup)
        elif species_info.all_species_list[k] in reaction.orders:
            sp = species_info.all_species_list[k]
            all_dict[k] = (sp, 0)

    sorted_reactants = sorted(rea_dict.values())
    sorted_products = sorted(pro_dict.values())

    if not reaction.reversible:
        if falloff or has_alpha:
            print("FIXME: irreversible reaction in _ajac_reaction may not work")
            cw.writer(
                fstream,
                cw.comment(
                    "Irreversible reaction in _ajac_reaction may not work",
                ),
            )
        for k in range(n_species):
            if k in sorted_reactants and k in sorted_products:
                print("FIXME: irreversible reaction in _ajac_reaction may not work")
                cw.writer(
                    fstream,
                    cw.comment(
                        "Irreversible reaction in _ajac_reaction may not work",
                    ),
                )

    if has_alpha:
        cw.writer(fstream, cw.comment("3-body correction factor"))
        enhancement_d = cu.enhancement_d(
            # mechanism, species_info, reaction, syms
            mechanism,
            species_info,
            reaction,
            syms=None,
        )
        if tb_names:
            enhancement_d = tb_names.get(enhancement_d, enhancement_d)
        cu.write_collider(fstream, "alpha", "alpha", enhancement_d, reaction)
        ln_alpha = cu.ln_collider(enhancement_d, reaction, log_names, "alpha")

    # forward
    qss_ps = cu.qss_sorted_phase_space(
        mechanism, species_info, reaction, reaction.reactants
    )
    cw.writer(fstream, cw.comment("forward"))
    cw.writer(
        fstream,
        f"phi_f = {qss_ps};",
    )
    k_f, dlnkfdt, _ = cu.forward_rate_code(pef, beta, ae, plog_sums, beta_parens=False)
    cw.writer(fstream, f"k_f = {k_f};")
    if remove_forward:
        cw.writer(fstream, cw.comment("Remove forward reaction"))
        cw.writer(
            fstream,
            cw.comment(
                f"dlnkfdT = {beta:.15g} * invT +"
                f" ({(1.0 / cc.Rc / cc.ureg.kelvin * ae).m:.15g}) * invT2;"
            ),
        )
        cw.writer(fstream, "dlnkfdT = 0.0;")
    else:
        cw.writer(fstream, f"dlnkfdT = {dlnkfdt};")

    if falloff:
        cw.writer(fstream, cw.comment("pressure-fall-off"))
        k_0, dlnk0dt, _ = cu.forward_rate_code(
            low_pef, low_beta, low_ae, beta_parens=False
        )
        if is_troe:
            ln_pr = cu.ln_reduced_pressure(
                reaction,
                ln_alpha,
                pef,
                beta,
                ae,
                low_pef.m,
                low_beta,
                low_ae,
            )
            cw.writer(fstream, f"lnPr = {ln_pr};")
            cw.writer(fstream, "Pr = exp(lnPr);")
        else:
            cw.writer(fstream, f"k_0 = {k_0};")
            cw.writer(fstream, "Pr = alpha / k_f * k_0;")
        cw.writer(fstream, "fPr = Pr / (1.0+Pr);")
        cw.writer(fstream, f"dlnk0dT = {dlnk0dt};")
        cw.writer(fstream, "dlnPrdT = dlnk0dT - dlnkfdT;")
        cw.writer(fstream, "dlnfPrdT = dlnPrdT / (1.0+Pr);")
        #
        if is_sri:
            cw.writer(fstream, cw.comment("SRI form"))
            raise NotImplementedError("FIXME: sri not supported in _ajac_reaction yet")
        elif is_troe:
            cw.writer(fstream, cw.comment("Troe form"))
            troe = reaction.rate.falloff_coeffs
            ntroe = len(troe)
            # Exponentials that are exactly 0 or 1 at every temperature, and
            # terms of coefficient 0, are folded (see cu.fcent_folds); the
            # derivatives below keep them
            a = troe[0]
            c1 = f"(1.+{-a:.15g})" if a < 0 else f"(1.-{a:.15g})"
            t2 = ""
            if ntroe == 4:
                t2 = cu.real_literal(-troe[3])
            # (the term while it depends on T, its coefficient and value)
            terms = [
                (f"{c1}*exp(-T/{cu.real_literal(troe[1])})", c1, 1.0 - cu.literal(a)),
                (
                    f"{a:.15g} * exp(-T/{cu.real_literal(troe[2])})",
                    f"{a:.15g}",
                    cu.literal(a),
                ),
                (f"exp({t2} * invT)", "1.0", 1.0),
            ]
            for i, ((term, coefficient, value), e) in enumerate(
                zip(terms, cu.fcent_folds(troe), strict=True), 1
            ):
                if value == 0.0 or e == 0.0:
                    cw.writer(fstream, f"Fcent{i} = 0.;")
                elif e == 1.0:
                    cw.writer(fstream, f"Fcent{i} = {coefficient};")
                else:
                    cw.writer(fstream, f"Fcent{i} = {term};")
            cw.writer(fstream, "Fcent = Fcent1 + Fcent2 + Fcent3;")
            # In natural logarithms, as cu.write_troe: c, n and ln(Pr) are
            # ln(10) times their log10 forms, which leaves troePr and
            # dln(F)/dln(Pr) = dlog10(F)/dlog10(Pr) unchanged.
            cw.writer(fstream, "lnFcent = log(Fcent);")
            cw.writer(fstream, f"troe_c = {-0.4 * cc.LN10!r} - .67 * lnFcent;")
            cw.writer(fstream, f"troe_n = {0.75 * cc.LN10!r} - 1.27 * lnFcent;")
            cw.writer(fstream, "troePr_den = 1.0 / (troe_n - .14*(troe_c + lnPr));")
            cw.writer(fstream, "troePr = (troe_c + lnPr) * troePr_den;")
            cw.writer(fstream, "troe = 1.0 / (1.0 + troePr*troePr);")
            cw.writer(fstream, "F = exp(lnFcent * troe);")

            cw.writer(fstream, "dlnFcentdT = 1.0/Fcent*( ")
            if abs(troe[1]) > 1.0e-100:
                cw.writer(fstream, f"    -Fcent1/{cu.real_literal(troe[1])}")
            if abs(troe[2]) > 1.0e-100:
                cw.writer(fstream, f"    -Fcent2/{cu.real_literal(troe[2])}")
            if ntroe == 4:
                if abs(troe[3]) > 1.0e-100:
                    cw.writer(fstream, f"    + Fcent3*{cu.real_literal(troe[3])}*invT2")
            cw.writer(fstream, ");")

            cw.writer(
                fstream,
                "dlnFdcn_fac = 2.0 * lnFcent * troe*troe * troePr * troePr_den;",
            )
            cw.writer(fstream, "dlnFdc = -troe_n * dlnFdcn_fac * troePr_den;")
            cw.writer(fstream, "dlnFdn = dlnFdcn_fac * troePr;")
            cw.writer(fstream, "dlnFdlnPr = dlnFdc;")
            cw.writer(
                fstream,
                "dlnFdT = dlnFcentdT*(troe - 0.67*dlnFdc -"
                " 1.27*dlnFdn) + dlnFdlnPr * dlnPrdT;",
            )
        else:
            cw.writer(fstream, cw.comment("Lindemann form"))
            cw.writer(fstream, "F = 1.0;")
            cw.writer(fstream, "dlnFdlnPr = 0.0;")
            cw.writer(fstream, "dlnFdT = 0.0;")

    # reverse
    if not reaction.reversible:
        cw.writer(fstream, cw.comment("rate of progress"))
        if (not has_alpha) and (not falloff):
            if remove_forward:
                cw.writer(fstream, cw.comment("Remove forward reaction"))
                cw.writer(fstream, cw.comment("q = k_f*phi_f;"))
                cw.writer(fstream, "q = 0.0;")
            else:
                cw.writer(fstream, "q = k_f*phi_f;")
        else:
            if remove_forward:
                cw.writer(fstream, cw.comment("Remove forward reaction"))
                cw.writer(fstream, cw.comment("q_nocor = k_f*phi_f;"))
                cw.writer(fstream, "q_nocor = 0.0;")
            else:
                cw.writer(fstream, "q_nocor = k_f*phi_f;")

            if falloff:
                cw.writer(fstream, "Corr = fPr * F;")
                cw.writer(fstream, "q = Corr * q_nocor;")
            else:
                cw.writer(fstream, "q = alpha * q_nocor;")

        if falloff:
            cw.writer(fstream, "dlnCorrdT = dlnfPrdT + dlnFdT;")
            if remove_forward:
                cw.writer(fstream, cw.comment("Remove forward reaction"))
                cw.writer(
                    fstream,
                    cw.comment(
                        f"dqdT = {corr_s}dlnkfdT*k_f*phi_f + dlnCorrdT*q;",
                    ),
                )
                cw.writer(fstream, "dqdT = dlnCorrdT*q;")
            else:
                cw.writer(
                    fstream,
                    f"dqdT = {corr_s}dlnkfdT*k_f*phi_f + dlnCorrdT*q;",
                )
        else:
            if remove_forward:
                cw.writer(fstream, cw.comment("Remove forward reaction"))
                cw.writer(fstream, cw.comment(f"dqdT = {corr_s}dlnkfdT*k_f*phi_f;"))
                cw.writer(fstream, "dqdT = 0;")
            else:
                cw.writer(fstream, f"dqdT = {corr_s}dlnkfdT*k_f*phi_f;")
    else:
        cw.writer(fstream, cw.comment("reverse"))
        qss_ps = cu.qss_sorted_phase_space(
            mechanism, species_info, reaction, reaction.products
        )
        cw.writer(
            fstream,
            f"phi_r = {qss_ps};",
        )
        cw.writer(
            fstream,
            f"Kc = {cu.sorted_kc(mechanism, species_info, reaction)};",
        )
        cw.writer(fstream, "k_r = k_f / Kc;")

        dlnkcdt_s = "invT * ("
        terms = []
        for symbol, coefficient in sorted(
            sorted_reactants, key=lambda v: species_info.dict_species[v[0]]
        ):
            k = species_info.ordered_idx_map[symbol]
            if symbol not in species_info.qssa_species_list:
                if coefficient == 1.0:
                    terms.append(f"h_RT[{k}]")
                else:
                    terms.append(f"{cu.format_number(coefficient)}*h_RT[{k}]")
            else:
                if coefficient == 1.0:
                    terms.append(f"h_RT_qss[{k - n_species}]")
                else:
                    terms.append(
                        f"{cu.format_number(coefficient)}*h_RT_qss[{k - n_species}]"
                    )
        dlnkcdt_s += "-(" + " + ".join(terms) + ")"
        terms = []
        for symbol, coefficient in sorted(
            sorted_products, key=lambda v: species_info.dict_species[v[0]]
        ):
            k = species_info.ordered_idx_map[symbol]
            if symbol not in species_info.qssa_species_list:
                if coefficient == 1.0:
                    terms.append(f"h_RT[{k}]")
                else:
                    terms.append(f"{cu.format_number(coefficient)}*h_RT[{k}]")
            else:
                if coefficient == 1.0:
                    terms.append(f"h_RT_qss[{k - n_species}]")
                else:
                    terms.append(
                        f"{cu.format_number(coefficient)}*h_RT_qss[{k - n_species}]"
                    )
        dlnkcdt_s += " + (" + " + ".join(terms) + ")"
        if sum_nuk > 0:
            dlnkcdt_s += f" - {cu.format_number(sum_nuk)}"
        elif sum_nuk < 0:
            dlnkcdt_s += f" + {cu.format_number(-sum_nuk)}"
        dlnkcdt_s += ")"
        cw.writer(fstream, f"dlnKcdT = {dlnkcdt_s};")

        cw.writer(fstream, "dkrdT = (dlnkfdT - dlnKcdT)*k_r;")

        cw.writer(fstream, cw.comment("rate of progress"))
        if (not has_alpha) and (not falloff):
            if remove_forward:
                cw.writer(fstream, cw.comment("Remove forward reaction"))
                cw.writer(fstream, cw.comment("q = k_f*phi_f - k_r*phi_r;"))
                cw.writer(fstream, "q = - k_r*phi_r;")
            else:
                cw.writer(fstream, "q = k_f*phi_f - k_r*phi_r;")
        else:
            if remove_forward:
                cw.writer(fstream, cw.comment("Remove forward reaction"))
                cw.writer(fstream, cw.comment("q_nocor = k_f*phi_f - k_r*phi_r;"))
                cw.writer(fstream, "q_nocor = - k_r*phi_r;")
            else:
                cw.writer(fstream, "q_nocor = k_f*phi_f - k_r*phi_r;")
            if falloff:
                cw.writer(fstream, "Corr = fPr * F;")
                cw.writer(fstream, "q = Corr * q_nocor;")
            else:
                cw.writer(fstream, "q = alpha * q_nocor;")

        if falloff:
            cw.writer(fstream, "dlnCorrdT = dlnfPrdT + dlnFdT;")
            if remove_forward:
                cw.writer(fstream, cw.comment("Remove forward reaction"))
                cw.writer(
                    fstream,
                    cw.comment(
                        f"dqdT = {corr_s}(dlnkfdT*k_f*phi_f - dkrdT*phi_r)"
                        " + dlnCorrdT*q;",
                    ),
                )
                cw.writer(fstream, f"dqdT = {corr_s}(- dkrdT*phi_r) + dlnCorrdT*q;")
            else:
                cw.writer(
                    fstream,
                    f"dqdT = {corr_s}(dlnkfdT*k_f*phi_f - dkrdT*phi_r) + dlnCorrdT*q;",
                )
        else:
            if remove_forward:
                cw.writer(fstream, cw.comment("Remove forward reaction"))
                cw.writer(
                    fstream,
                    cw.comment(
                        f"dqdT = {corr_s}(dlnkfdT*k_f*phi_f - dkrdT*phi_r);",
                    ),
                )
                cw.writer(fstream, f"dqdT = {corr_s}( - dkrdT*phi_r);")
            else:
                cw.writer(
                    fstream,
                    f"dqdT = {corr_s}(dlnkfdT*k_f*phi_f - dkrdT*phi_r);",
                )

    cw.writer(fstream, cw.comment("update wdot"))
    for k in sorted(all_dict.keys()):
        s, nu = all_dict[k]
        if nu == 1:
            cw.writer(fstream, f"wdot[{k}] += q;" + cw.comment(f"{s}"))
        elif nu == -1:
            cw.writer(fstream, f"wdot[{k}] -= q;" + cw.comment(f"{s}"))
        elif nu > 0:
            cw.writer(
                fstream,
                f"wdot[{k}] += {nu:.15g} * q;" + cw.comment(f"{s}"),
            )
        elif nu < 0:
            cw.writer(
                fstream,
                f"wdot[{k}] -= {-nu:.15g} * q;" + cw.comment(f"{s}"),
            )

    if falloff:
        cw.writer(fstream, cw.comment("for convenience"))
        cw.writer(fstream, "k_f *= Corr;")
        if reaction.reversible:
            cw.writer(fstream, "k_r *= Corr;")
    elif has_alpha:
        cw.writer(fstream, cw.comment("for convenience"))
        cw.writer(fstream, "k_f *= alpha;")
        if reaction.reversible:
            cw.writer(fstream, "k_r *= alpha;")

    if falloff:
        # the approximation (Precond) leaves out the falloff's dependence on
        # the concentrations: only the other branches use dcdc_fac
        cw.writer(fstream, "dcdc_fac = q/alpha*(1.0/(Pr+1.0) + dlnFdlnPr);")
    # elif has_alpha:
    #    cw.writer(fstream,'dcdc_fac = q_nocor;')

    if has_alpha or falloff:
        # the approximation leaves out a falloff's dependence on the
        # concentrations: then only the mass action. Otherwise, at constant
        # pressure, both take the consP == 1 form, and at constant volume
        # the consP == 0 form; the LU layouts take the consP == 1 form at
        # either, with, at constant volume, the rank-1 rest apart, in jac_u
        # (JacobianPattern)
        if falloff:
            cw.writer(fstream, "if constexpr (Precond) {")
            ajac_mass_action_d(
                fstream,
                mechanism,
                species_info,
                reaction,
                (sorted_reactants, sorted_products, rea_dict, pro_dict, all_dict),
                remove_forward,
                syms,
                pattern,
                "p",
            )
            cw.writer(fstream, "} else if (consP == 1 || Layout == 2) {")
        else:
            cw.writer(fstream, "if (consP == 1 || Layout == 2) {")

        for k in range(n_species):
            dqdc_s = denhancement_d(mechanism, species_info, reaction, k, True)
            if dqdc_s != "0":
                if falloff:
                    if dqdc_s == "1":
                        dqdc_s = "dcdc_fac"
                    else:
                        dqdc_s += "*dcdc_fac"
                elif has_alpha:
                    if dqdc_s == "1":
                        dqdc_s = "q_nocor"
                    else:
                        dqdc_s += "*q_nocor"

            dqdc_s = dqdc_d(
                fstream,
                mechanism,
                species_info,
                reaction,
                sorted_reactants,
                sorted_products,
                rea_dict,
                pro_dict,
                dqdc_s,
                k,
                remove_forward,
                reaction.orders,
                syms,
            )
            if dqdc_s:
                symb_k = species_info.all_species_list[k]
                cw.writer(fstream, f"dqdci = {dqdc_s};")
                for m in sorted(all_dict.keys()):
                    if all_dict[m][1] != 0:
                        s1 = accumulate(
                            pattern.entry(k, m, "f" if falloff else "fp"),
                            all_dict[m][1],
                            "dqdci",
                        )
                        s2 = cw.comment(f"dwdot[{all_dict[m][0]}]/d[{symb_k}]")
                        cw.writer(fstream, s1.ljust(30) + s2)

        # the constant-volume form's rest: d X_r in every species column of
        # the rows of the reaction's species, nu_mr d X_r into u_m
        default = reaction.third_body.default_efficiency
        rows = [m for m in sorted(all_dict.keys()) if all_dict[m][1] != 0]
        if default != 0 and rows:
            # the approximation runs this branch unless the reaction falls off
            pattern.rank1.update("f" if falloff else "fp")
            factor = "dcdc_fac" if falloff else "q_nocor"
            cw.writer(fstream, "if constexpr (Layout == 2) {")
            cw.writer(fstream, "if (consP == 0) {")
            cw.writer(fstream, f"dqdci = {default:.15g} * {factor};")
            for m in rows:
                cw.writer(
                    fstream,
                    accumulate(f"jac_u[el({m})]", all_dict[m][1], "dqdci"),
                )
            cw.writer(fstream, "}")
            cw.writer(fstream, "}")

        cw.writer(fstream, "}")
        cw.writer(fstream, "else {")
        # the constant-volume form's entries: not in the LU layout
        pattern.consv = True

        for k in range(n_species):
            # for k in range(len(species_info.all_species_list)):
            dqdc_s = denhancement_d(mechanism, species_info, reaction, k, False)
            if dqdc_s != "0":
                if falloff:
                    if dqdc_s == "1":
                        dqdc_s = "dcdc_fac"
                    else:
                        dqdc_s += "*dcdc_fac"
                elif has_alpha:
                    if dqdc_s == "1":
                        dqdc_s = "q_nocor"
                    else:
                        dqdc_s += "*q_nocor"

            dqdc_s = dqdc_d(
                fstream,
                mechanism,
                species_info,
                reaction,
                sorted_reactants,
                sorted_products,
                rea_dict,
                pro_dict,
                dqdc_s,
                k,
                remove_forward,
                reaction.orders,
                syms,
            )
            if dqdc_s:
                cw.writer(fstream, f"dqdc[{k}] = {dqdc_s};")
            else:
                # dqdc is shared by all reactions: an entry left unwritten
                # would keep the previous reaction's value
                cw.writer(fstream, f"dqdc[{k}] = 0.0;")

        # the approximation runs this loop unless the reaction falls off
        variants = "f" if falloff else "fp"
        rows = [m for m in sorted(all_dict.keys()) if all_dict[m][1] != 0]
        # rows with entries the approximation leaves out are written column
        # by column, so that it can; the others in a loop over the columns
        unrolled = (
            [m for m in rows if m in pattern.dropped_rows] if "p" in variants else []
        )
        looped = [m for m in rows if m not in unrolled]
        if looped:
            cw.writer(fstream, f"for (int k=0; k<{n_species}; k++) {{")
            for m in looped:
                cw.writer(
                    fstream,
                    accumulate(
                        pattern.row_entry(m, variants), all_dict[m][1], "dqdc[k]"
                    ),
                )
            cw.writer(fstream, "}")
        for k in range(n_species):
            for m in unrolled:
                cw.writer(
                    fstream,
                    accumulate(
                        pattern.entry(k, m, variants), all_dict[m][1], f"dqdc[{k}]"
                    ),
                )
        pattern.consv = False

        cw.writer(fstream, "}")

        for m in sorted(all_dict.keys()):
            if all_dict[m][1] != 0:
                cw.writer(
                    fstream,
                    accumulate(pattern.entry(n_species, m), all_dict[m][1], "dqdT")
                    + cw.comment(f"dwdot[{all_dict[m][0]}]/dT"),
                )

    else:
        ajac_mass_action_d(
            fstream,
            mechanism,
            species_info,
            reaction,
            (sorted_reactants, sorted_products, rea_dict, pro_dict, all_dict),
            remove_forward,
            syms,
            pattern,
            "fp",
        )
        for m in sorted(all_dict.keys()):
            if all_dict[m][1] != 0:
                s1 = accumulate(pattern.entry(n_species, m), all_dict[m][1], "dqdT")
                s2 = cw.comment(f"dwdot[{all_dict[m][0]}]/dT")
                cw.writer(fstream, s1.ljust(30) + s2)


def accumulate(lhs, coef, rhs):
    """Return lhs += coef * rhs, with += and -= for the coefficients 1 and -1."""
    return f"{lhs} += {coef:.15g} * {rhs};".replace("+= 1 *", "+=").replace(
        "+= -1 *", "-="
    )


def ajac_mass_action_d(
    fstream,
    mechanism,
    species_info,
    reaction,
    species,
    remove_forward,
    syms,
    pattern,
    variants,
):
    """Write the mass-action part of a reaction's dwdot/d[X].

    It is the whole dwdot/d[X] of a reaction without third body, and the
    Precond one of a falloff: k_f and k_r already hold the blending, so this
    is the Jacobian without the blending's dependence on the concentrations.
    species are the reaction's sorted_reactants, sorted_products, rea_dict,
    pro_dict and all_dict (see ajac_reaction_d); pattern (JacobianPattern)
    names the entries the variants write.
    """
    sorted_reactants, sorted_products, rea_dict, pro_dict, all_dict = species
    n_species = species_info.n_species
    for k in range(n_species):
        dqdc_s = dqdc_d(
            fstream,
            mechanism,
            species_info,
            reaction,
            sorted_reactants,
            sorted_products,
            rea_dict,
            pro_dict,
            "",
            k,
            remove_forward,
            reaction.orders,
            syms,
        )
        if not dqdc_s:
            continue
        symb_k = species_info.all_species_list[k]
        cw.writer(fstream, f"dqdci = {dqdc_s};")
        for m in sorted(all_dict.keys()):
            if all_dict[m][1] != 0:
                s1 = accumulate(pattern.entry(k, m, variants), all_dict[m][1], "dqdci")
                s2 = cw.comment(f"dwdot[{all_dict[m][0]}]/d[{symb_k}]")
                cw.writer(fstream, s1.ljust(30) + s2)


def dqdc_d(
    fstream,
    mechanism,
    species_info,
    reaction,
    sorted_reactants,
    sorted_products,
    rea_dict,
    pro_dict,
    dqdc_s,
    k,
    remove_forward,
    reaction_orders,
    syms,
):
    """Write dqdc."""
    if dqdc_s == "0":
        dqdc_s = ""
    if (
        k in sorted(rea_dict.keys())
        or species_info.all_species_list[k] in reaction.orders
    ):
        dps = dphase_space(
            mechanism,
            species_info,
            sorted_reactants,
            species_info.all_species_list[k],
            reaction_orders,
            syms,
        )
        if dps == "1.0":
            dps_s = ""
        else:
            dps_s = "*" + dps
        if remove_forward:
            cw.writer(fstream, cw.comment("Remove forward reaction"))
            dqdc_s += ""
        else:
            dqdc_s += f" + k_f{dps_s}"
    if reaction.reversible:
        if k in sorted(pro_dict.keys()):
            dps = dphase_space(
                mechanism,
                species_info,
                sorted_products,
                pro_dict[k][0],
                reaction_orders,
                syms,
            )
            if dps == "1.0":
                dps_s = ""
            else:
                dps_s = "*" + dps
            dqdc_s += f" - k_r{dps_s}"
    return dqdc_s


def denhancement_d(mechanism, species_info, reaction, kid, cons_p):
    """Write the derivative of the collider concentration by species kid.

    With [M] = d * mixture + sum_k (eff_k - d) * [k] (see
    cu.collider_coefficients), the derivative is eff_kid, the efficiency of
    species kid (d if it is not listed). For constant pressure (cons_p) the
    derivative is taken with the mixture concentration held fixed, which
    gives eff_kid - d.
    """
    if reaction.third_body is None:
        raise ValueError("denhancement_d called for a reaction without a third body")
    default = reaction.third_body.default_efficiency
    efficiencies = {
        species_info.ordered_idx_map[symbol]: efficiency
        for symbol, efficiency in reaction.third_body.efficiencies.items()
    }
    efficiency = efficiencies.get(kid, default)
    value = efficiency - default if cons_p else efficiency
    if value == 0:
        return "0"
    return f"{value:.15g}" if value > 0 else f"({value:.15g})"


def dphase_space(mechanism, species_info, reagents, r, reaction_orders, syms):
    """Get string for phase space gradient."""
    reagents = {x[0]: x[1] for x in reagents}
    if bool(reaction_orders):
        list_ord = list(reaction_orders.keys())
        for spec in list_ord:
            if spec not in reagents:
                reagents[spec] = 0.0
    phi = []
    sorted_reagents = sorted(
        reagents.keys(), key=lambda v: species_info.dict_species[v]
    )

    for symbol in sorted_reagents:
        coefficient = reagents[symbol]
        if bool(reaction_orders):
            order = reaction_orders[symbol]
        else:
            order = coefficient
        if symbol not in species_info.qssa_species_list:
            if symbol == r:
                if order > 1:
                    phi += [f"{cu.format_number(order)}"]
                    if (order - 1) == 1.0:
                        conc = f"sc[{species_info.ordered_idx_map[symbol]}]"
                    else:
                        exponent = order - 1
                        if exponent.is_integer():
                            conc = "*".join(
                                [f"sc[{species_info.ordered_idx_map[symbol]}]"]
                                * int(exponent)
                            )
                        elif exponent == 0.5:
                            idx = species_info.ordered_idx_map[symbol]
                            conc = (
                                f"std::sqrt(amrex::max(sc[{idx}], {cu.sc_cutoff(0.5)}))"
                            )
                        else:
                            idx = species_info.ordered_idx_map[symbol]
                            conc = (
                                f"pow(amrex::max(sc[{idx}],"
                                f" {cu.sc_cutoff(exponent)}),{cu.format_number(exponent)})"
                            )
                    phi += [conc]
                elif order < 1:
                    phi += [f"{cu.format_number(order)}"]
                    exponent = order - 1.0
                    idx = species_info.ordered_idx_map[symbol]
                    conc = (
                        f"pow(amrex::max(sc[{idx}],"
                        f" {cu.sc_cutoff(exponent)}),{cu.format_number(exponent)})"
                    )
                    phi += [conc]
            else:
                if order == 1.0:
                    conc = f"sc[{species_info.ordered_idx_map[symbol]}]"
                else:
                    if order.is_integer():
                        conc = "*".join(
                            [f"sc[{species_info.ordered_idx_map[symbol]}]"] * int(order)
                        )
                    elif order == 0.5:
                        conc = (
                            f"std::sqrt(amrex::max(sc[{species_info.ordered_idx_map[symbol]}],"
                            f" {cu.sc_cutoff(0.5)}))"
                        )
                    else:
                        conc = (
                            f"pow(amrex::max(sc[{species_info.ordered_idx_map[symbol]}],"
                            f" {cu.sc_cutoff(order)}), {cu.format_number(order)})"
                        )
                phi += [conc]
        # Symbol is in qssa_species_list
        else:
            if symbol == r:
                if order > 1:
                    phi += [f"{cu.format_number(order)}"]
                    if (order - 1) == 1.0:
                        idx = (
                            species_info.ordered_idx_map[symbol]
                            - species_info.n_species
                        )
                        conc = f"sc_qss[{idx}]"
                    else:
                        exponent = order - 1
                        if exponent.is_integer():
                            conc = "*".join(
                                [f"sc[{species_info.ordered_idx_map[symbol]}]"]
                                * int(exponent)
                            )
                        else:
                            idx = (
                                species_info.ordered_idx_map[symbol]
                                - species_info.n_species
                            )
                            conc = f"pow(sc_qss[{idx}],{cu.format_number(exponent)})"
                    phi += [conc]
            else:
                if order == 1.0:
                    idx = species_info.ordered_idx_map[symbol] - species_info.n_species
                    conc = f"sc_qss[{idx}]"
                else:
                    if order.is_integer():
                        conc = "*".join(
                            [f"sc[{species_info.ordered_idx_map[symbol]}]"] * int(order)
                        )
                    else:
                        idx = (
                            species_info.ordered_idx_map[symbol]
                            - species_info.n_species
                        )
                        conc = f"pow(sc_qss[{idx}], {cu.format_number(order)})"
                phi += [conc]

    if phi:
        return "*".join(phi)
    else:
        return "1.0"


def dproduction_rate(fstream, mechanism, species_info, reaction_info, precond=False):
    """Write the reaction jacobian."""
    n_species = species_info.n_species

    cw.writer(fstream)
    if precond:
        cw.writer(
            fstream,
            cw.comment(
                "compute an approx to the reaction Jacobian (for preconditioning)"
            ),
        )
        cw.writer(
            fstream,
            "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void"
            " DWDOT_SIMPLIFIED(amrex::Real *  J, const amrex::Real *  sc,"
            " const amrex::Real *  Tp, const int * HP)",
        )
    else:
        cw.writer(fstream, cw.comment("compute the reaction Jacobian"))
        cw.writer(
            fstream,
            "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void"
            " DWDOT(amrex::Real *  J, const amrex::Real *  sc, const"
            " amrex::Real *  Tp, const int * consP)",
        )

    cw.writer(fstream, "{")
    cw.writer(fstream, f"amrex::Real c[{n_species}];")
    cw.writer(fstream)
    cw.writer(fstream, f"for (int k=0; k<{n_species}; k++) {{")
    cw.writer(fstream, "c[k] = 1.e6 * sc[k];")
    cw.writer(fstream, "}")

    cw.writer(fstream)
    if precond:
        cw.writer(fstream, "aJacobian_precond(J, c, *Tp, *HP);")
    else:
        cw.writer(fstream, "aJacobian(J, c, *Tp, *consP);")

    cw.writer(fstream)
    cw.writer(fstream, cw.comment("dwdot[k]/dT"))
    cw.writer(fstream, cw.comment("dTdot/d[X]"))
    cw.writer(fstream, f"for (int k=0; k<{n_species}; k++) {{")
    cw.writer(fstream, f"J[{n_species * (n_species + 1)}+k] *= 1.e-6;")
    cw.writer(fstream, f"J[k*{n_species + 1}+{n_species}] *= 1.e6;")
    cw.writer(fstream, "}")

    cw.writer(fstream)
    cw.writer(fstream, "}")
    cw.writer(fstream)

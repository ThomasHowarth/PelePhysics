"""The entries of the chemistry Jacobian that never matter, from samples.

The implicit integrators factor I - gamma h J, with J the Jacobian of the
reactor's variables (rho Y and T). An entry J[m][k], d(wdot[m])/d(rho Y[k]),
matters only next to the diagonal of its row, and in the units the
integrator measures errors in: s_i = atol + rtol |rho Y[i]| (rho Y in g/cm3,
as Pele's tolerances), the weights of its norm. A matrix that leaves out
every entry with

    gamma h |J[m][k]| s[k] / s[m] < eps |1 - gamma h J[m][m]|

at every state the integrator meets is close to the full one, row by row, in
the scaled variables y[i] / s[i]. An entry from a major species into a trace
one (s[k] >> s[m]) counts for more than its size; one from a trace species
into a major one for less.
Its LU factors are sparser than the full matrix's, which fills in. A
preconditioner (CVODE's precGMRES) or a W-method (ReactorRodas's ROS34PW2,
whose order holds with any matrix in place of J) can use it, and the fewer
entries the cheaper the factorization.

The states are those of constant-pressure ignitions, run with Cantera over a
grid of equivalence ratios, initial temperatures and pressures; h is
h_factor times the step Cantera's integrator takes there (an implicit
integrator's own steps, at the looser tolerances of a simulation, are at
most about as large). The entries left out are written to
jacobian_sparsity.txt beside the mechanism, which the converter reads: they
leave aJacobian_precond and its LU pattern (JacobianPrecondLU), not
aJacobian.

    sparsify-jacobian -f Mechanisms/drm19/mechanism.yaml --fuel CH4
"""

import argparse
import pathlib

import cantera as ct
import numpy as np

import ceptr.gjs as cgjs

FILENAME = "jacobian_sparsity.txt"


def read_dropped(directory, species_info):
    """Return the species entries (k, m) left out of aJacobian_precond.

    None without the file (directory/jacobian_sparsity.txt) or with QSS
    species, whose aJacobian_precond is not generated.
    """
    path = pathlib.Path(directory) / FILENAME
    if not path.exists() or species_info.n_qssa_species > 0:
        return None
    index = species_info.dict_nonqss_species
    drop = set()
    for line in path.read_text().splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        col, row = line.split()
        if col not in index or row not in index:
            raise ValueError(f"{path}: {col} or {row} is not a species")
        if col != row:
            drop.add((index[col], index[row]))
    print(f"\tLeaving {len(drop)} entries out of aJacobian_precond ({path.name})")
    return drop


def ignition_states(gas, fuel, oxidizer, phi, temperature, pressure, t_end):
    """Yield the states of a constant-pressure ignition and the steps there.

    It runs to t_end, or to twice the time the temperature first rose 400 K
    and on until the end of the step it rose at fastest, whichever comes
    first.
    """
    gas.set_equivalence_ratio(phi, fuel, oxidizer)
    gas.TP = temperature, pressure
    # the reactor must work on gas itself, whose Jacobian is sampled: Cantera
    # 3.2 clones it unless told not to; earlier versions share it, and do not
    # take clone
    try:
        reactor = ct.IdealGasConstPressureReactor(gas, clone=False)
    except TypeError:
        reactor = ct.IdealGasConstPressureReactor(gas)
    net = ct.ReactorNet([reactor])
    net.rtol = 1.0e-8
    net.atol = 1.0e-15
    t, stop = 0.0, t_end
    while t < stop:
        t_new = net.step()
        h = t_new - t
        t = t_new
        if stop == t_end and reactor.T > temperature + 400.0:
            stop = min(t_end, 2.0 * t)
        yield h


def mass_jacobian(gas):
    """Return d(wdot[m])/d(rho Y[k]) (row m, column k), mass for mass.

    From Cantera's derivatives in concentrations, at constant T and the other
    concentrations, with the falloff and third-body terms.
    """
    jc = gas.net_production_rates_ddCi
    if hasattr(jc, "toarray"):  # a sparse matrix, if Cantera has SciPy
        jc = jc.toarray()
    mw = gas.molecular_weights
    return jc * mw[:, None] / mw[None, :]


def sample(
    mechanism, fuel, oxidizer, phis, temperatures, pressures, h_factor, rtol, atol
):
    """Return the largest ratio of each entry, over the states, and their count.

    ratio[m][k] = gamma h |J[m][k]| s[k] / (s[m] |1 - gamma h J[m][m]|), gamma
    0.5, s = atol + rtol |rho Y| (g/cm3).
    """
    gas = ct.Solution(mechanism)
    gas.derivative_settings = {"skip-falloff": False, "skip-third-bodies": False}
    n = gas.n_species
    ratio = np.zeros((n, n))
    count = 0
    for p in pressures:
        for temperature in temperatures:
            for phi in phis:
                for h in ignition_states(
                    gas, fuel, oxidizer, phi, temperature, p * ct.one_atm, 0.1
                ):
                    gh = 0.5 * h_factor * h
                    j = mass_jacobian(gas)
                    diag = np.abs(1.0 - gh * np.diag(j))
                    # rho Y in g/cm3 (Cantera's kg/m3 / 1000)
                    s = atol + rtol * np.abs(gas.density * gas.Y) * 1.0e-3
                    ratio = np.maximum(
                        ratio,
                        gh * np.abs(j) * s[None, :] / (s[:, None] * diag[:, None]),
                    )
                    count += 1
    return gas, ratio, count


def lu_size(n, entries):
    """Return the entries of the LU factors of a species pattern, with T."""
    full = (
        set(entries)
        | {(i, i) for i in range(n + 1)}
        | {(n, m) for m in range(n + 1)}
        | {(k, n) for k in range(n + 1)}
    )
    return len(full), cgjs.SparseLU(n + 1, full).nnz()


def main():
    """Sample the Jacobian and write the entries that never matter."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("-f", "--fname", required=True, help="Mechanism file")
    parser.add_argument(
        "--fuel", required=True, help="Fuel, as Cantera takes it: CH4 or H2:1,CO:1"
    )
    parser.add_argument("--oxidizer", default="O2:1, N2:3.76", help="Oxidizer")
    parser.add_argument(
        "--phi", type=float, nargs="+", default=[0.5, 1.0, 2.0], help="Equivalence"
    )
    parser.add_argument(
        "--temperature",
        type=float,
        nargs="+",
        default=[700.0, 1000.0, 1300.0, 1600.0],
        help="Initial temperatures (K)",
    )
    parser.add_argument(
        "--pressure", type=float, nargs="+", default=[1.0, 10.0], help="(atm)"
    )
    parser.add_argument(
        "--eps", type=float, default=1.0e-3, help="Largest ratio left out"
    )
    parser.add_argument(
        "--rtol", type=float, default=1.0e-6, help="The integrator's rtol"
    )
    parser.add_argument(
        "--atol",
        type=float,
        default=1.0e-10,
        help="The integrator's atol, on rho Y in g/cm3",
    )
    parser.add_argument(
        "--h-factor",
        type=float,
        default=10.0,
        help="h, as a multiple of Cantera's steps",
    )
    args = parser.parse_args()

    gas, ratio, count = sample(
        args.fname,
        args.fuel,
        args.oxidizer,
        args.phi,
        args.temperature,
        args.pressure,
        args.h_factor,
        args.rtol,
        args.atol,
    )
    n = gas.n_species
    names = gas.species_names
    sampled = {(k, m) for m in range(n) for k in range(n) if ratio[m, k] > 0.0}
    kept = {(k, m) for (k, m) in sampled if ratio[m, k] >= args.eps}
    # left out: every off-diagonal entry below eps, sampled or not (those never
    # nonzero at the states are left out as well)
    drop = sorted(
        (k, m) for m in range(n) for k in range(n) if k != m and ratio[m, k] < args.eps
    )
    full_entries, full_lu = lu_size(n, sampled)
    kept_entries, kept_lu = lu_size(n, kept)
    path = pathlib.Path(args.fname).parent / FILENAME
    with open(path, "w") as out:
        out.write(
            f"# {FILENAME}: the species entries of the Jacobian that"
            " aJacobian_precond leaves out,\n"
            "# d(wdot[row])/d(rho Y[col]) with gamma h |J| s[col] / s[row] below"
            " eps times |1 - gamma h J[row][row]|,\n"
            "# s = atol + rtol |rho Y| (g/cm3)\n"
            f"# at {count} states of ignitions (CEPTR's sparsify-jacobian):\n"
            f"#   fuel {args.fuel}, oxidizer {args.oxidizer}, phi {args.phi},\n"
            f"#   T0 {args.temperature} K, p {args.pressure} atm,"
            f" eps {args.eps:g}, h_factor {args.h_factor:g},"
            f" rtol {args.rtol:g}, atol {args.atol:g}\n"
            f"# entries with T: {kept_entries} of {full_entries} nonzero at"
            f" the states; LU factors: {kept_lu} of {full_lu}\n"
            "# col row\n"
        )
        for k, m in drop:
            out.write(f"{names[k]} {names[m]}\n")
    print(
        f"{path}: {count} states; entries {kept_entries} of {full_entries},"
        f" LU factors {kept_lu} of {full_lu}"
    )


if __name__ == "__main__":
    main()

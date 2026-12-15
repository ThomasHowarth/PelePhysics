"""Flame states for the CVODE benchmark: a freely propagating premixed flame
(Cantera), sampled on a uniform grid of a given number of cells per thermal
thickness, as a box's row of cells would see it.

    make_states.py mechanism.yaml fuel T_unburnt cells_per_thickness ncells out.txt

Writes ncells, nspecies and P (dyn/cm^2), then one line per cell: T and the
mass fractions in the mechanism's species order. The cells sweep a window of
6 thermal thicknesses repeatedly, each sweep shifted by a fraction of a cell,
so consecutive cells are neighbours in space.
"""

import sys

import cantera as ct
import numpy as np


def main(yaml, fuel, t_unburnt, cpt, ncells, out):
    t_unburnt, cpt, ncells = float(t_unburnt), int(cpt), int(ncells)
    gas = ct.Solution(yaml)
    gas.TP = t_unburnt, ct.one_atm
    gas.set_equivalence_ratio(1.0, fuel, "O2:1.0, N2:3.76")
    flame = ct.FreeFlame(gas, width=0.02)
    flame.set_refine_criteria(ratio=3, slope=0.05, curve=0.1)
    flame.transport_model = "mixture-averaged"
    flame.solve(loglevel=0, auto=True)
    x, T, Y = flame.grid, flame.T, flame.Y
    grad = np.gradient(T, x)
    delta = (T[-1] - T[0]) / grad.max()
    x0 = x[grad.argmax()] - 2.0 * delta
    per_sweep = 6 * cpt
    dx = delta / cpt
    nsweeps = -(-ncells // per_sweep)
    cells = []
    for s in range(nsweeps):
        xs = x0 + dx * (np.arange(per_sweep) + s / nsweeps)
        for xc in xs:
            y = np.array([np.interp(xc, x, Y[k]) for k in range(gas.n_species)])
            cells.append((np.interp(xc, x, T), y / y.sum()))
    cells = cells[:ncells]
    with open(out, "w") as f:
        f.write(f"{ncells} {gas.n_species} {ct.one_atm * 10.0:.17g}\n")
        for t, y in cells:
            f.write(f"{t:.17g} " + " ".join(f"{v:.17g}" for v in y) + "\n")
    print(
        f"S_L = {flame.velocity[0]:.3f} m/s, thermal thickness {delta * 1e3:.3f} mm,"
        f" T {T[0]:.0f}-{T[-1]:.0f} K, {ncells} cells, {cpt} per thickness"
    )


if __name__ == "__main__":
    main(*sys.argv[1:])

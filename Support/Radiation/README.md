# Planck-mean absorption coefficients for PeleRad

`planck_mean.py` computes the Planck-mean absorption coefficients kp(T) that
PeleRad (`Source/Radiation`) uses, fits them, and writes the fits into
`Source/Radiation/PlanckMeanFits.H`. PeleRad compiles against that header, so
no data files are needed at run time.

```
python3 Support/Radiation/planck_mean.py header           # data/*.yaml -> PlanckMeanFits.H
python3 Support/Radiation/planck_mean.py header --check   # is the header current? (CI)
python3 Support/Radiation/planck_mean.py fit CO2 soot     # recompute data/CO2.yaml, data/soot.yaml
pytest Support/Radiation
```

`header` needs PyYAML; `fit` also needs numpy, and downloads the ExoMol data of
the gases it fits (super-line files are streamed, not stored). Edit the data
through `fit`, then run `header`: the header is generated, not edited.

## Data

| Species | Source | Fitted range |
|---|---|---|
| H2O, CO2, CO, CH4, C2H4, C2H2, NH3, NO, N2O, OH, HCN, CH3, CH, NH, CN, HF, CH3F, HNO3, O2, H2 | ExoMol cooling functions, super-lines, or (CH) the line list itself; one line list each (`DATASETS` in `planck_mean.py`, and each data file) | 250 K to the line list's maximum temperature, at most 5000 K |
| soot | Rayleigh-limit absorption with the refractive index of Chang and Charalampopoulos (1990), Planck mean over 200 to 15000 1/cm | 250 to 4000 K |

- Gases are per unit partial pressure, 1/(cm bar); soot is per unit soot volume
  fraction, 1/cm.
- kp itself is fitted, as continuous polynomials of degree 4 in T, within 0.1%
  of the samples: as many ranges as that needs (1 to 8), each chosen by
  comparisons. A species then costs 4 multiplications, and no log or exp.
- Below the fitted range kp is held; above it, kp falls as (T_max/T)^n, n the
  slope of ln kp in ln T at the end, rounded (at most 4; 0, held, if kp still
  rises).
- C2H4 and NH3 have super-lines every 100 K only: the fit follows a cubic
  spline of ln kp in ln T through them, and is within 0.1% of the samples
  themselves, not of what lies between them.
- N2 is left out: its quadrupole lines give a kp 1e-68 of H2O's at 500 K.
- Some line lists stop early: C2H4 at 700 K, CH4, NH3, N2O, CH3 and C2H2 at
  2000 to 2200 K, CH3F and HNO3 at 500 K. Above those, kp is an extrapolation.
- The soot model reproduces PeleRad's former `kpl_soot.dat` table to 0.02%.

## Licence and citation

The ExoMol data are released under CC BY-SA 4.0
(https://creativecommons.org/licenses/by-sa/4.0/). The gas fits are derived from
them and released under the same licence. Each data file, and each fit in the
header, lists the references to cite.

## Using other tables

PeleRad uses the fits by default. To use a table of your own for some species,
put `kpl_<species>.dat` files (`co2`, `h2o`, `co`, `ch4`, `c2h4`, `soot`) in a
directory and set `pelerad.kppath` to it. Each file has two columns, T from 300
to 2800 K every 20 K, and kp. The species with a file use it; the others keep
the fits. `Testing/Exec/Radiation/kpDB` holds the former tables.

"""Tests of planck_mean.py (no downloads): pytest Support/Radiation."""

import pathlib
import shutil
import subprocess

import numpy as np
import pytest

import planck_mean as pm

REPO = pathlib.Path(__file__).resolve().parents[2]
AMREX = REPO / "Submodules" / "amrex" / "Src" / "Base"


def line(temp, nu=2349.1, a_ul=400.0, g_u=3.0, e_l=1500.0, q=50.0):
    """Intensity S (cm/molecule) and cooling function W of one line at temp."""
    e_u = e_l + nu
    s = (
        g_u
        * a_ul
        / (8.0 * np.pi * pm.C * nu**2)
        * np.exp(-pm.C2 * e_l / temp)
        * (-np.expm1(-pm.C2 * nu / temp))
        / q
    )
    w = g_u * a_ul * pm.H * pm.C * nu * np.exp(-pm.C2 * e_u / temp) / (4.0 * np.pi * q)
    return s, w


def test_kirchhoff():
    """A line gives the same kp from its intensity and its cooling function."""
    nu = 2349.1
    for temp in (300.0, 1000.0, 2800.0):
        s, w = line(temp, nu=nu)
        kp_w = pm.kp_cooling_function([temp - 1, temp + 1], [w, w], [temp])
        kp_s = pm.kp_planck_sum(pm.planck_sum([nu], [s], temp), temp)
        np.testing.assert_allclose(kp_s, kp_w, rtol=1e-12)


def synthetic(temps):
    """Return a smooth kp(T) with a maximum, like that of CO2."""
    x = np.log(temps / 1000.0)
    return np.exp(-1.0 - 0.8 * x - 1.5 * x**2 + 0.3 * x**3 + 0.2 * np.sin(4.0 * x))


def test_fit_one_range():
    """A smooth kp fits in one range; outside, held below and power law above."""
    temps = np.arange(250.0, 2000.0 + 1.0, 10.0)
    x = np.log(temps / 1000.0)
    kp = np.exp(-1.0 - 0.8 * x - 1.5 * x**2 + 0.3 * x**3)
    fit = pm.fit_ln_kp(temps, kp)
    assert len(fit["ranges"]) == 1
    assert fit["max_relative_error"] < 1e-9
    np.testing.assert_allclose(pm.evaluate(fit, temps), kp, rtol=1e-9)
    np.testing.assert_allclose(
        pm.evaluate(fit, [100.0, 200.0]), pm.evaluate(fit, 250.0)[0]
    )
    k_max = pm.evaluate(fit, 2000.0)[0]
    np.testing.assert_allclose(
        pm.evaluate(fit, [3000.0, 4000.0]),
        k_max * (np.array([3000.0, 4000.0]) / 2000.0) ** fit["exponent"],
        rtol=1e-12,
    )
    assert fit["exponent"] <= 0.0


def test_fit_two_ranges():
    """A kink needs two ranges, continuous at the break."""
    temps = np.arange(250.0, 3000.0 + 1.0, 10.0)
    kp = synthetic(temps) * np.where(temps < 800.0, 1.0, (temps / 800.0) ** -1.5)
    fit = pm.fit_ln_kp(temps, kp, tol=1e-2)
    assert len(fit["ranges"]) == 2
    t_b = fit["ranges"][0]["T_max"]
    lo = np.exp(
        np.polynomial.polynomial.polyval(
            np.log(t_b / 1000.0), fit["ranges"][0]["coefficients"]
        )
    )
    hi = np.exp(
        np.polynomial.polynomial.polyval(
            np.log(t_b / 1000.0), fit["ranges"][1]["coefficients"]
        )
    )
    np.testing.assert_allclose(lo, hi, rtol=1e-12)
    np.testing.assert_allclose(pm.evaluate(fit, temps), kp, rtol=1e-2)


def test_fit_three_ranges():
    """A kp falling then rising, like that of CH, needs three ranges."""
    temps = np.arange(250.0, 5000.0 + 1.0, 25.0)
    # Power laws of slope -5, 0 and 3, with kinks at 1000 K and 2500 K
    t = np.clip(temps, 1000.0, None) / 1000.0
    kp = np.minimum(temps / 1000.0, 1.0) ** -5 * np.maximum(t / 2.5, 1.0) ** 3
    fit = pm.fit_ln_kp(temps, kp, tol=1e-2)
    assert len(fit["ranges"]) == 3
    np.testing.assert_allclose(pm.evaluate(fit, temps), kp, rtol=1e-2)
    for lo, hi in zip(fit["ranges"][:-1], fit["ranges"][1:], strict=True):
        x_b = np.log(lo["T_max"] / 1000.0)
        np.testing.assert_allclose(
            pm._polyval(x_b, lo["coefficients"]),
            pm._polyval(x_b, hi["coefficients"]),
            rtol=1e-12,
        )


def test_fit_rising_end_is_held():
    """A kp still rising at T_max is held above it, not extrapolated up."""
    temps = np.arange(250.0, 1000.0 + 1.0, 10.0)
    fit = pm.fit_ln_kp(temps, (temps / 250.0) ** 0.5)
    assert fit["exponent"] == 0.0


def test_isotopes():
    """ExoMol isotopologue formulas are read with their counts."""
    assert pm._isotopes("(1H)2(16O)") == [(1, "H", 2), (16, "O", 1)]
    assert pm._isotopes("(12C)(1H)3(19F)") == [(12, "C", 1), (1, "H", 3), (19, "F", 1)]


def test_references():
    """Every dataset is cited, and every line-list reference is used."""
    used = set()
    for ds in pm.DATASETS.values():
        refs = ds.references()
        assert refs[0] == pm.REFERENCES[ds.linelist][0]
        assert pm.EXOMOL_REF in refs
        assert (pm.EXOCROSS_REF in refs) == ds.cooling_function
        used.update(refs)
    every = {r for refs in pm.REFERENCES.values() for r in refs}
    assert used == every | {pm.EXOMOL_REF, pm.EXOCROSS_REF}


def test_data_files():
    """The committed fits are complete, cited and positive over their range."""
    fits = pm.load_fits()
    assert list(fits)[: len(pm.DEFAULT_SPECIES) + 1] == [*pm.DEFAULT_SPECIES, pm.SOOT]
    for name, data in fits.items():
        fit = data["fit"]
        assert fit["max_relative_error"] <= pm.TOLERANCE
        kp = pm.evaluate(fit, np.linspace(100.0, 6000.0, 60))
        assert np.all(np.isfinite(kp)) and np.all(kp > 0.0)
        if name == pm.SOOT:
            assert data["references"] == pm.SOOT_REFS
            continue
        ds = pm.DATASETS[name]
        assert data["licence"] == pm.LICENCE
        assert data["references"] == ds.references()
        assert data["composition"] == ds.composition


def test_soot_reproduces_kpdb():
    """The soot model gives PeleRad's former kpl_soot.dat table."""
    temps, kp = np.loadtxt(REPO / "Testing/Exec/Radiation/kpDB/kpl_soot.dat").T
    np.testing.assert_allclose(pm.kp_soot(temps), kp, rtol=5e-4)
    fit = pm.load_fits()[pm.SOOT]["fit"]
    np.testing.assert_allclose(pm.evaluate(fit, temps), kp, rtol=1e-3)


def test_header_is_current():
    """PlanckMeanFits.H is the one the data files give."""
    assert pm.HEADER_PATH.read_text() == pm.header_text(pm.load_fits()), (
        "run python3 Support/Radiation/planck_mean.py header"
    )
    assert pm.main(["header", "--check"]) == 0


CONFIG = """#define AMREX_SPACEDIM 3
#define BL_SPACEDIM 3
#define AMREX_GPU_MAX_THREADS 0
"""

HARNESS = """#include <PlanckMeanFits.H>
#include <cstdio>
int main()
{
  double T;
  while (std::scanf("%lf", &T) == 1) {
    for (int s = 0; s < PeleRad::PlanckMeanFits::NumSpecies; ++s) {
      std::printf("%.17e ", double(PeleRad::PlanckMeanFits::kp(s, amrex::Real(T))));
    }
    std::printf("\\n");
  }
}
"""

WARNINGS = ["-Wall", "-Wextra", "-Wshadow", "-Wconversion", "-Werror"]


@pytest.mark.skipif(
    shutil.which("c++") is None or not AMREX.is_dir(),
    reason="no C++ compiler or no AMReX submodule",
)
@pytest.mark.parametrize("real", ["double", "float"])
def test_header(tmp_path, real):
    """The header compiles without warnings and agrees with evaluate()."""
    (tmp_path / "AMReX_Config.H").write_text(CONFIG)
    (tmp_path / "kp.cpp").write_text(HARNESS)
    flags = ["-DBL_USE_FLOAT", "-DAMREX_USE_FLOAT"] if real == "float" else []
    exe = tmp_path / "kp"
    subprocess.run(
        ["c++", "-std=c++20", "-O1", *WARNINGS, *flags,
         "-isystem", tmp_path, "-isystem", AMREX,
         "-I", pm.HEADER_PATH.parent, tmp_path / "kp.cpp", "-o", exe],
        check=True,
    )  # fmt: skip
    temps = [100.0, 250.0, 300.0, 655.0, 1000.0, 2000.0, 2800.0, 4500.0, 9000.0]
    out = subprocess.run(
        [exe], input=" ".join(map(str, temps)), capture_output=True, text=True,
        check=True,
    ).stdout  # fmt: skip
    kp = np.array([[float(v) for v in row.split()] for row in out.splitlines()])
    # Single precision: the rounding of ln kp, as the ranges are centred
    # (without centring, 1e-3)
    rtol = 1e-10 if real == "double" else 1e-5
    for idx, data in enumerate(pm.load_fits().values()):
        np.testing.assert_allclose(
            kp[:, idx], pm.evaluate(data["fit"], temps), rtol=rtol
        )

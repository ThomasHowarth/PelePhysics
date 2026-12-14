"""Tests of planck_mean.py (no downloads): pytest Support/Radiation."""

import bz2
import io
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
    """A polynomial kp fits in one range; held below, (T_max/T)^n above."""
    temps = np.arange(250.0, 2000.0 + 1.0, 10.0)
    kp = 1.0 + 2.0e-3 * temps - 1.0e-6 * temps**2 + 2.0e-10 * temps**3
    fit = pm.fit_kp(temps, kp)
    assert len(fit["ranges"]) == 1
    assert fit["max_relative_error"] < 1e-9
    np.testing.assert_allclose(pm.evaluate(fit, temps), kp, rtol=1e-9)
    np.testing.assert_allclose(
        pm.evaluate(fit, [100.0, 200.0]), pm.evaluate(fit, 250.0)[0]
    )
    n = fit["power_above"]
    k_max = pm.evaluate(fit, 2000.0)[0]
    np.testing.assert_allclose(
        pm.evaluate(fit, [3000.0, 4000.0]),
        k_max * (2000.0 / np.array([3000.0, 4000.0])) ** n,
        rtol=1e-12,
    )


def test_fit_ranges():
    """A kp over decades needs several ranges, continuous, within tol."""
    temps = np.arange(250.0, 5000.0 + 1.0, 10.0)
    kp = synthetic(temps)
    fit = pm.fit_kp(temps, kp)
    assert len(fit["ranges"]) > 1
    assert fit["max_relative_error"] <= pm.TOLERANCE
    np.testing.assert_allclose(pm.evaluate(fit, temps), kp, rtol=pm.TOLERANCE)
    poly = np.polynomial.polynomial
    for lo, hi in zip(fit["ranges"][:-1], fit["ranges"][1:], strict=True):
        assert lo["T_max"] == hi["T_min"]
        assert len(lo["coefficients"]) == pm.DEGREE + 1
        end = poly.polyval(lo["T_max"] - lo["T_min"], lo["coefficients"])
        np.testing.assert_allclose(end, hi["coefficients"][0], rtol=1e-12)


def test_fit_fewer_multiplications():
    """A lower degree needs more ranges, never a larger error."""
    temps = np.arange(250.0, 5000.0 + 1.0, 10.0)
    kp = synthetic(temps)
    counts = [len(pm.fit_kp(temps, kp, deg=d)["ranges"]) for d in (3, 4, 5)]
    assert counts[0] >= counts[1] >= counts[2]


def test_fit_power_above():
    """Above T_max kp falls with the slope it ends with, or is held if rising."""
    temps = np.arange(250.0, 2000.0 + 1.0, 10.0)
    assert pm.fit_kp(temps, (temps / 250.0) ** -3)["power_above"] == 3
    assert pm.fit_kp(temps, (temps / 250.0) ** -9)["power_above"] == pm.MAX_POWER
    assert pm.fit_kp(temps, (temps / 250.0) ** 0.5)["power_above"] == 0


def test_fit_sparse():
    """Samples 100 K apart are interpolated, and the fit goes through them."""
    temps = np.arange(200.0, 2000.0 + 1.0, 100.0)
    kp = synthetic(temps)
    fit = pm.fit_kp(temps, kp)
    assert fit["interpolated"]
    assert fit["samples"] == len(temps) - 1  # from T_LOW
    use = temps >= pm.T_LOW
    np.testing.assert_allclose(pm.evaluate(fit, temps[use]), kp[use], rtol=pm.TOLERANCE)


def test_bz2_lines_multistream():
    """Multi-stream bzip2 (as some ExoMol .trans files) is read to its end."""
    raw = b"".join(f"{i} {i + 1} {0.5 * i}\n".encode() for i in range(20000))
    parts = ((0, 1001), (1001, 99999), (99999, None))
    multi = b"".join(bz2.compress(raw[a:b]) for a, b in parts)
    for data in (bz2.compress(raw), multi):
        chunks = list(pm.bz2_lines(io.BytesIO(data), chunk_bytes=512))
        assert b"".join(chunks) == raw
        assert all(c.endswith(b"\n") for c in chunks)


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
    # The model's agreement with the table, and the fit's with the model
    np.testing.assert_allclose(pm.evaluate(fit, temps), kp, rtol=5e-4 + pm.TOLERANCE)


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
    # Single precision: the rounding of Horner's terms, of the order of kp
    rtol = 1e-10 if real == "double" else 1e-5
    for idx, data in enumerate(pm.load_fits().values()):
        np.testing.assert_allclose(
            kp[:, idx], pm.evaluate(data["fit"], temps), rtol=rtol
        )

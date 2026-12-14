#!/usr/bin/env python3
"""Planck-mean absorption coefficients for PeleRad (Source/Radiation).

Two steps, each a subcommand:

``fit [species ...]``
    Computes the Planck-mean absorption coefficient kp(T) of each species
    from its data, fits it, and writes the fit to ``data/<species>.yaml``.
    Gases come from the ExoMol database (downloaded), soot from a model of
    its optical properties (nothing downloaded). Run it only to add a
    species or update the data.
``header [--check]``
    Writes the fits of ``data/*.yaml`` into
    ``Source/Radiation/PlanckMeanFits.H``, which PeleRad compiles against.
    With ``--check``, only tells whether that header is current (CI runs it).

The header needs PyYAML only; the fits also need numpy.

Gases
-----
The Planck-mean absorption coefficient of a gas at temperature T is

    kp(T) = int kappa_nu(T) E_b,nu(T) dnu / (sigma T^4)

with kappa_nu net of stimulated emission. In local thermodynamic equilibrium,
Kirchhoff's law makes the numerator the total spontaneous emission of the gas,
which ExoMol tabulates as the cooling function W(T), the power emitted per
molecule and per steradian, erg/(s sr molecule):

    W(T) = 1/(4 pi Q(T)) sum_{u,l} A_ul h c nu_ul g_u exp(-c2 E_u / T)

so kp = N pi W(T) / (sigma T^4), N = P / (k_B T). Molecules without a cooling
function have super-lines instead: line intensities S (cm/molecule) at a
temperature, summed in narrow wavenumber bins, and

    kp = N sum_bins S E_b(nu, T) / (sigma T^4)

The two agree (for a line, S E_b(nu, T) = pi W), which the tests check.
Super-line files are read as they download and are not stored. kp is per unit
partial pressure at 1 bar, in 1/(cm bar).

Soot
----
kp/fv, in 1/cm, of soot of volume fraction fv: particles small against the
wavelength (Rayleigh limit), kappa_lambda = 6 pi fv E(m) / lambda with
E(m) = -Im((m^2 - 1)/(m^2 + 2)), the refractive index m(lambda) of Chang and
Charalampopoulos (1990), and the Planck mean over 200 to 15000 1/cm. This
reproduces PeleRad's former kpl_soot.dat table to 0.02% from 300 K to 2800 K.

Fits
----
kp itself is fitted, see fit_kp: continuous polynomial ranges of degree
DEGREE in T between T_low and T_max (for a gas, the maximum temperature of its
line list, capped at T_CAP), as many as TOLERANCE needs; kp is held constant
below T_low, and falls as (T_max / T)^n above T_max. The header then costs
DEGREE multiplications per species, and neither log nor exp: a range is
chosen by comparisons only.

Data
----
The gas data come from the ExoMol database (www.exomol.com), released under
the Creative Commons Attribution-ShareAlike 4.0 International licence
(CC BY-SA 4.0). The fits derived from them, and the header holding them, are
CC BY-SA 4.0 as well, and the references written with each fit must be cited
when it is used.
"""

import argparse
import bz2
import html
import json
import os
import pathlib
import re
import shutil
import sys
import textwrap
import urllib.parse
import urllib.request

import yaml

try:
    import numpy as np
except ImportError:  # the header needs no numpy
    np = None

HERE = pathlib.Path(__file__).resolve().parent
DATA_DIR = HERE / "data"
HEADER_PATH = HERE.parents[1] / "Source" / "Radiation" / "PlanckMeanFits.H"
LICENCE = "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/)"

# CGS constants (CODATA 2018)
H = 6.62607015e-27  # erg s
C = 2.99792458e10  # cm/s
KB = 1.380649e-16  # erg/K
C2 = H * C / KB  # second radiation constant, cm K
SIGMA = 5.670374419e-5  # erg/(s cm^2 K^4)
P_REF = 1.0e6  # reference pressure, dyn/cm^2 (1 bar)

T_LOW = 250.0  # K, kp held constant below
T_CAP = 5000.0  # K, highest T_max of a fit
DT_SAMPLE = 10.0  # K, sampling of cooling functions for the fits
DEGREE = 4  # polynomial degree of a range: its multiplications
TOLERANCE = 1.0e-3  # largest relative error of a fit at its samples
MAX_RANGES = 16  # most polynomial ranges of a fit
MAX_POWER = 4  # largest power n of the (T_max / T)^n continuation

EXOMOL = "https://www.exomol.com"
EXOMOL_DB = f"{EXOMOL}/db"

EXOMOL_REF = (
    "J. Tennyson et al., The ExoMol database: molecular line lists for "
    "exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 "
    "(2016), doi:10.1016/j.jms.2016.05.002"
)
EXOCROSS_REF = (
    "S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general "
    "program for generating spectra from molecular line lists, Astron. "
    "Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531"
)

# References of the ExoMol line lists, by line-list name
REFERENCES = {
    "POKAZATEL": [
        "O. L. Polyansky, A. A. Kyuberis, N. F. Zobov, J. Tennyson, S. N."
        " Yurchenko, L. Lodi, ExoMol molecular line lists XXX: a complete"
        " high-accuracy line list for water, Mon. Not. R. Astron. Soc. "
        "480, 2597-2608 (2018), doi:10.1093/mnras/sty1877",
    ],
    "UCL-4000": [
        "S. N. Yurchenko, T. M. Mellor, R. S. Freedman, J. Tennyson, "
        "ExoMol line lists - XXXIX. Ro-vibrational molecular line list "
        "for CO2, Mon. Not. R. Astron. Soc. 496, 5282-5291 (2020), "
        "doi:10.1093/mnras/staa1874",
    ],
    "Li2015": [
        "G. Li, I. E. Gordon, L. S. Rothman, Y. Tan, S.-M. Hu, S. Kassi, "
        "A. Campargue, E. S. Medvedev, Rovibrational line lists for nine "
        "isotopologues of the CO molecule in the X 1Sigma+ ground "
        "electronic state, Astrophys. J. Suppl. Ser. 216, 15 (2015), "
        "doi:10.1088/0067-0049/216/1/15",
    ],
    "MM": [
        "S. N. Yurchenko, A. Owens, K. Kefala, J. Tennyson, ExoMol line "
        "lists - LVII: High accuracy ro-vibrational line list for methane"
        " (CH4), Mon. Not. R. Astron. Soc. 528, 3719-3729 (2024), "
        "doi:10.1093/mnras/stae148",
    ],
    "MaYTY": [
        "B. P. Mant, A. Yachmenev, J. Tennyson, S. N. Yurchenko, ExoMol "
        "molecular line lists - XXVII: spectra of C2H4, Mon. Not. R. "
        "Astron. Soc. 478, 3220-3232 (2018), doi:10.1093/mnras/sty1239",
    ],
    "aCeTY": [
        "K. L. Chubb, J. Tennyson, S. N. Yurchenko, ExoMol molecular line"
        " lists - XXXVII: spectra of acetylene, Mon. Not. R. Astron. Soc."
        " 493, 1531-1545 (2020), doi:10.1093/mnras/staa229",
    ],
    "CoYuTe": [
        "P. A. Coles, S. N. Yurchenko, J. Tennyson, ExoMol molecular line"
        " lists - XXXV. A rotation-vibration line list for hot ammonia, "
        "Mon. Not. R. Astron. Soc. 490, 4638-4647 (2019), "
        "doi:10.1093/mnras/stz2778",
        "A. R. Al Derzi, T. Furtenbacher, J. Tennyson, S. N. Yurchenko, "
        "A. G. Csaszar, MARVEL analysis of the measured high-resolution "
        "spectra of 14NH3, J. Quant. Spectrosc. Radiat. Transf. 161, "
        "117-130 (2015), doi:10.1016/j.jqsrt.2015.03.034",
    ],
    "XABC": [
        "Q. Qu, S. N. Yurchenko, J. Tennyson, ExoMol molecular line lists"
        " - XLII. Rovibronic molecular line list for the low-lying states"
        " of NO, Mon. Not. R. Astron. Soc. 504, 5768-5777 (2021), "
        "doi:10.1093/mnras/stab1154",
    ],
    "TYM": [
        "S. N. Yurchenko, T. M. Mellor, J. Tennyson, ExoMol line lists - "
        "LIX. High-temperature line list for N2O, Mon. Not. R. Astron. "
        "Soc. 534, 1364-1375 (2024), doi:10.1093/mnras/stae2201",
    ],
    "MYTHOS": [
        "G. B. Mitev, C. A. Bowesman, J. Zhang, S. N. Yurchenko, J. "
        "Tennyson, ExoMol line lists - LXI. A trihybrid line list for "
        "rovibronic transitions of the hydroxyl radical (OH), Mon. Not. "
        "R. Astron. Soc. 536, 3401-3420 (2025), "
        "doi:10.1093/mnras/stae2803",
    ],
    "Harris": [
        "G. J. Harris, J. Tennyson, B. M. Kaminsky, Ya. V. Pavlenko, H. "
        "R. A. Jones, Improved HCN/HNC linelist, model atmospheres and "
        "synthetic spectra for WZ Cas, Mon. Not. R. Astron. Soc. 367, "
        "400-406 (2006), doi:10.1111/j.1365-2966.2005.09960.x",
        "R. J. Barber, J. K. Strange, C. Hill, O. L. Polyansky, G. Ch. "
        "Mellau, S. N. Yurchenko, J. Tennyson, ExoMol line lists - III. "
        "An improved hot rotation-vibration line list for HCN and HNC, "
        "Mon. Not. R. Astron. Soc. 437, 1828-1835 (2014), "
        "doi:10.1093/mnras/stt2011",
    ],
    "AYYJ": [
        "A. Y. Adam, A. Yachmenev, S. N. Yurchenko, P. Jensen, "
        "Variationally computed IR line list for the methyl radical CH3, "
        "J. Phys. Chem. A 123, 4755-4763 (2019), "
        "doi:10.1021/acs.jpca.9b02919",
    ],
    "AYTY": [
        "A. F. Al-Refaie, A. Yachmenev, J. Tennyson, S. N. Yurchenko, ExoMol"
        " line lists - VIII. A variationally computed line list for hot"
        " formaldehyde, Mon. Not. R. Astron. Soc. 448, 1704-1714 (2015),"
        " doi:10.1093/mnras/stv091",
    ],
    "APTY": [
        "A. F. Al-Refaie, O. L. Polyansky, R. I. Ovsyannikov, J. Tennyson,"
        " S. N. Yurchenko, ExoMol line lists - XV. A new hot line list for"
        " hydrogen peroxide, Mon. Not. R. Astron. Soc. 461, 1012-1022 (2016),"
        " doi:10.1093/mnras/stw1295",
    ],
    "MoLLIST": [
        "P. F. Bernath, MoLLIST: Molecular line lists, intensities and "
        "spectra, J. Quant. Spectrosc. Radiat. Transf. 240, 106687 "
        "(2020), doi:10.1016/j.jqsrt.2019.106687",
        "T. Masseron et al., CH in stellar atmospheres: an extensive "
        "linelist, Astron. Astrophys. 571, A47 (2014), "
        "doi:10.1051/0004-6361/201423956",
    ],
    "kNigHt": [
        "A. N. Perri, L. K. McKemmish, Full spectroscopic model and "
        "trihybrid experimental-perturbative-variational line list for "
        "NH, Mon. Not. R. Astron. Soc. 531, 3023-3033 (2024), "
        "doi:10.1093/mnras/stae1340",
    ],
    "KTPSYT": [
        "S. V. Kozlov, V. A. Terashkevich, E. A. Pazyuk, A. V. Stolyarov,"
        " S. N. Yurchenko, J. Tennyson, An upgraded line list for "
        "radiative transitions between the B 2Sigma+, A 2Pi, and X "
        "2Sigma+ states of the CN radical, Astrophys. J. Suppl. Ser. 275,"
        " 29 (2024), doi:10.3847/1538-4365/ad8b40",
    ],
    "Coxon-Hajig": [
        "J. A. Coxon, P. G. Hajigeorgiou, Improved direct potential fit "
        "analyses for the ground electronic states of the hydrogen "
        "halides: HF/DF/TF, HCl/DCl/TCl, HBr/DBr/TBr and HI/DI/TI, J. "
        "Quant. Spectrosc. Radiat. Transf. 151, 133-154 (2015), "
        "doi:10.1016/j.jqsrt.2014.08.028",
        "G. Li, I. E. Gordon, R. J. Le Roy, P. G. Hajigeorgiou, J. A. "
        "Coxon, P. F. Bernath, L. S. Rothman, Reference spectroscopic "
        "data for hydrogen halides. Part I: Construction and validation "
        "of the ro-vibrational dipole moment functions, J. Quant. "
        "Spectrosc. Radiat. Transf. 121, 78-90 (2013), "
        "doi:10.1016/j.jqsrt.2013.02.005",
        "W. Somogyi, S. N. Yurchenko, A. Yachmenev, Calculation of "
        "electric quadrupole linestrengths for diatomic molecules: "
        "Application to the H2, CO, HF, and O2 molecules, J. Chem. Phys. "
        "155, 214303 (2021), doi:10.1063/5.0063256",
    ],
    "OYKYT": [
        "A. Owens, A. Yachmenev, J. Kupper, S. N. Yurchenko, W. Thiel, "
        "The rotation-vibration spectrum of methyl fluoride from first "
        "principles, Phys. Chem. Chem. Phys. 21, 3496-3505 (2019), "
        "doi:10.1039/C8CP01721B",
    ],
    "AIJS": [
        "A. I. Pavlyuchko, S. N. Yurchenko, J. Tennyson, ExoMol molecular"
        " line lists - XI. The spectrum of nitric acid, Mon. Not. R. "
        "Astron. Soc. 452, 1702-1706 (2015), doi:10.1093/mnras/stv1376",
    ],
    "ExoAmes": [
        "D. S. Underwood, J. Tennyson, S. N. Yurchenko, X. Huang, D. W. "
        "Schwenke, T. J. Lee, S. Clausen, A. Fateev, ExoMol molecular "
        "line lists - XIV. The rotation-vibration spectrum of hot SO2, "
        "Mon. Not. R. Astron. Soc. 459, 3890-3899 (2016), "
        "doi:10.1093/mnras/stw849",
        "R. Tobias et al., Critical evaluation of measured rotational-"
        "vibrational transitions of four sulphur isotopologues of S16O2, "
        "J. Quant. Spectrosc. Radiat. Transf. 208, 152-163 (2018), "
        "doi:10.1016/j.jqsrt.2018.01.006",
    ],
    "AYT2": [
        "A. A. A. Azzam, J. Tennyson, S. N. Yurchenko, O. V. Naumenko, "
        "ExoMol molecular line lists - XVI. The rotation-vibration "
        "spectrum of hot H2S, Mon. Not. R. Astron. Soc. 460, 4063-4074 "
        "(2016), doi:10.1093/mnras/stw1133",
        "K. L. Chubb et al., Marvel analysis of the measured high-"
        "resolution rovibrational spectra of H2 32S, J. Quant. Spectrosc."
        " Radiat. Transf. 218, 178-186 (2018), "
        "doi:10.1016/j.jqsrt.2018.07.012",
    ],
    "SWYT": [
        "W. Somogyi, S. N. Yurchenko, J. Tennyson, ExoMol line lists - LXVII:"
        " empirical magnetic dipole and electric quadrupole spectra of the"
        " infrared bands of oxygen (O2), Mon. Not. R. Astron. Soc. 550, stag1279"
        " (2026), doi:10.1093/mnras/stag1279",
    ],
    "RACPPK": [
        "E. Roueff, H. Abgrall, P. Czachorowski, K. Pachucki, M. Puchalski, J."
        " Komasa, The full infrared spectrum of molecular hydrogen, Astron."
        " Astrophys. 630, A58 (2019), doi:10.1051/0004-6361/201936249",
    ],
    "OYT8": [
        "A. Owens, S. N. Yurchenko, J. Tennyson, ExoMol line lists - "
        "LVIII. High-temperature molecular line list of carbonyl sulfide "
        "(OCS), Mon. Not. R. Astron. Soc. 530, 4004-4015 (2024), "
        "doi:10.1093/mnras/stae1110",
    ],
}


def _slug_composition(slug):
    """Elemental composition of an ExoMol isotopologue slug like 14N2-16O."""
    composition = {}
    for part in slug.split("-"):
        _, el, n = re.fullmatch(r"(\d+)([A-Z][a-z]?)(\d*)", part).groups()
        composition[el] = composition.get(el, 0) + int(n or 1)
    return composition


class Dataset:
    """An ExoMol line list and the file(s) kp is computed from.

    Parameters
    ----------
    path : str
        Directory of the line list under EXOMOL_DB: molecule/isotopologue/line list
    files : str, dict or list
        Cooling function file name, {temperature: super-lines file name}, or
        the line list's transition file names (W is then computed from them)
    t_max : float
        Maximum temperature of the line list, K
    refs : list of str, optional
        References of the line list (default: REFERENCES of the line list)
    """

    def __init__(self, path, files, t_max, refs=None):
        self.path = path
        self.files = files
        self.t_max = t_max
        _, self.slug, self.linelist = path.split("/")
        self.refs = REFERENCES[self.linelist] if refs is None else refs

    @property
    def cooling_function(self):
        """Whether kp comes from ExoMol's cooling function file."""
        return isinstance(self.files, str)

    @property
    def transitions(self):
        """Whether kp comes from the line list itself (its transition files)."""
        return isinstance(self.files, list | tuple)

    @property
    def isotopologue(self):
        """What the data cover: natural abundance, or the main isotopologue.

        The main isotopologue then stands for the gas (for CO the two agree to
        0.2%).
        """
        natabund = self.cooling_function and "natabund" in self.files
        return "natural abundance" if natabund else self.slug

    @property
    def composition(self):
        """Elemental composition, to match mechanism species."""
        return _slug_composition(self.slug)

    def url(self, name):
        """Download URL of one of the dataset files."""
        return f"{EXOMOL_DB}/{self.path}/{name}"

    def sources(self):
        """URLs of the files kp is computed from."""
        if self.cooling_function:
            names = [self.files]
        elif self.transitions:
            base = f"{self.slug}__{self.linelist}"
            names = [f"{base}.states.bz2", f"{base}.pf", *self.files]
        else:
            names = self.files.values()
        return [self.url(f) for f in names]

    def references(self):
        """Full references to cite for this dataset."""
        generic = [EXOMOL_REF, EXOCROSS_REF] if self.cooling_function else [EXOMOL_REF]
        return [*self.refs, *generic]


def _trans(iso, linelist, n_files, width=100):
    """Transition file names of a line list split by wavenumber, 0 upwards."""
    return [
        f"{iso}__{linelist}__{a:05d}-{a + width:05d}.trans.bz2"
        for a in range(0, n_files * width, width)
    ]


def _super(iso, linelist, wavenumbers, temps):
    return {t: f"{iso}__{linelist}__{wavenumbers}__{t}K.super.bz2" for t in temps}


DATASETS = {
    "H2O": Dataset("H2O/1H2-16O/POKAZATEL", "H2O__POKAZATEL__natabund.cf", 6000.0),
    "CO2": Dataset("CO2/12C-16O2/UCL-4000", "12C-16O2__UCL-4000.cf", 4000.0),
    "CO": Dataset("CO/12C-16O/Li2015", "CO__Li2015__natabund.cf", 9000.0),
    "CH4": Dataset("CH4/12C-1H4/MM", "12C-1H4__MM.cf", 2000.0),
    "C2H4": Dataset(
        "C2H4/12C2-1H4/MaYTY",
        _super("12C2-1H4", "MaYTY", "00000-07100", range(200, 701, 100)),
        700.0,
    ),
    "C2H2": Dataset("C2H2/12C2-1H2/aCeTY", "12C2-1H2__aCeTY.cf", 2200.0),
    "NH3": Dataset(
        "NH3/14N-1H3/CoYuTe",
        _super("14N-1H3", "CoYuTe", "0-20000", range(200, 2001, 100)),
        2000.0,
    ),
    "NO": Dataset("NO/14N-16O/XABC", "14N-16O__XABC.cf", 3500.0),
    "N2O": Dataset("N2O/14N2-16O/TYM", "N2O__TYM__natabund.cf", 2000.0),
    "OH": Dataset("OH/16O-1H/MYTHOS", "16O-1H__MYTHOS.cf", 10000.0),
    "HCN": Dataset("HCN/1H-12C-14N/Harris", "1H-12C-14N__Harris.cf", 4000.0),
    "CH3": Dataset("CH3/12C-1H3/AYYJ", "12C-1H3__AYYJ.cf", 2000.0),
    # ExoMol's cooling function (and partition function) start at 1000 K:
    # W is computed from the line list, which is small
    "CH": Dataset("CH/12C-1H/MoLLIST", ["12C-1H__MoLLIST.trans.bz2"], 8000.0),
    "NH": Dataset("NH/14N-1H/kNigHt", "14N-1H__kNigHt.cf", 10000.0),
    "CN": Dataset("CN/12C-14N/KTPSYT", "12C-14N__KTPSYT.cf", 10000.0),
    "HF": Dataset("HF/1H-19F/Coxon-Hajig", "1H-19F__Coxon-Hajig.cf", 5000.0),
    "CH3F": Dataset("CH3F/12C-1H3-19F/OYKYT", "12C-1H3-19F__OYKYT.cf", 500.0),
    "HNO3": Dataset("HNO3/1H-14N-16O3/AIJS", "1H-14N-16O3__AIJS.cf", 500.0),
    "O2": Dataset("O2/16O2/SWYT", "O2__SWYT__natabund.cf", 5000.0),
    "H2": Dataset("H2/1H2/RACPPK", "H2__RACPPK__natabund.cf", 10000.0),
    # No cooling function: W from the line lists (100 and 60 files, 175 GB
    # compressed; set PELE_EXOMOL_CACHE to keep them). Named as in the
    # mechanisms: ExoMol's H2CO is formaldehyde, CH2O.
    "CH2O": Dataset(
        "H2CO/1H2-12C-16O/AYTY", _trans("1H2-12C-16O", "AYTY", 100), 3000.0
    ),
    # Its partition function is tabulated to 1500 K only
    "H2O2": Dataset("H2O2/1H2-16O2/APTY", _trans("1H2-16O2", "APTY", 60), 1500.0),
    "SO2": Dataset("SO2/32S-16O2/ExoAmes", "32S-16O2__ExoAmes.cf", 2000.0),
    "H2S": Dataset("H2S/1H2-32S/AYT2", "1H2-32S__AYT2.cf", 1500.0),
    "OCS": Dataset("OCS/16O-12C-32S/OYT8", "16O-12C-32S__OYT8.cf", 2000.0),
}

# Most abundant isotope of the elements of ExoMol molecules, to pick the main
# isotopologue
MAIN_ISOTOPE = {
    "H": 1, "He": 4, "Li": 7, "Be": 9, "B": 11, "C": 12, "N": 14, "O": 16,
    "F": 19, "Na": 23, "Mg": 24, "Al": 27, "Si": 28, "P": 31, "S": 32,
    "Cl": 35, "K": 39, "Ca": 40, "Sc": 45, "Ti": 48, "V": 51, "Cr": 52,
    "Fe": 56, "Ni": 58, "As": 75, "Br": 79, "Y": 89, "Zr": 90, "La": 139,
}  # fmt: skip

# DOIs of the ExoMol and ExoCross papers, which dataset pages list besides
# those of the line list
GENERIC_DOIS = {
    "10.1016/j.jms.2016.05.002",
    "10.1051/0004-6361/201732531",
    "10.1051/0004-6361/202038350",
    "10.1093/rasti/rzae016",
}


# Directory keeping the ExoMol data files downloaded (--cache, or the
# PELE_EXOMOL_CACHE environment variable); None streams them without keeping
CACHE = os.environ.get("PELE_EXOMOL_CACHE") or None


def _fetch(url):
    request = urllib.request.Request(
        url, headers={"User-Agent": "pelephysics-planck-mean"}
    )
    return urllib.request.urlopen(request, timeout=600)


def _download(url):
    """Open ``url``: a data file from the cache, downloading it there first."""
    if CACHE is None or not url.startswith(EXOMOL_DB + "/"):
        return _fetch(url)
    path = pathlib.Path(CACHE) / url[len(EXOMOL_DB) + 1 :]
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        part = path.with_name(path.name + ".part")
        with _fetch(url) as response, open(part, "wb") as f:
            shutil.copyfileobj(response, f, 1 << 24)
        part.rename(path)
    return open(path, "rb")


def _get(url):
    with _download(url) as response:
        return response.read()


def _isotopes(iso_formula):
    """[(mass number, element, count)] of an ExoMol formula like (1H)2(16O)."""
    return [
        (int(a), el, int(n or 1))
        for a, el, n in re.findall(r"\((\d+)([A-Z][a-z]?)\)(\d*)", iso_formula)
    ]


def citation(doi):
    """Format the reference of a DOI from Crossref."""
    url = f"https://api.crossref.org/works/{urllib.parse.quote(doi)}"
    work = json.loads(_get(url))["message"]
    authors = work.get("author", [])
    names = [
        " ".join(
            [*(f"{p[0]}." for p in a.get("given", "").replace("-", " ").split()),
             a.get("family", "")]
        )
        for a in authors
    ]  # fmt: skip
    who = ", ".join(names) if len(names) <= 8 else f"{names[0]} et al."
    title = html.unescape(re.sub(r"<[^>]+>", "", " ".join(work.get("title", [""]))))
    title = re.sub(r"\s+", " ", title).replace(" ,", ",").strip()
    journal = html.unescape(
        (work.get("short-container-title") or work.get("container-title") or [""])[0]
    )
    year = (work.get("issued", {}).get("date-parts") or [[""]])[0][0]
    pages = work.get("page") or work.get("article-number", "")
    return (
        f"{who}, {title}, {journal} {work.get('volume', '')}, {pages} ({year}),"
        f" doi:{doi}"
    ).replace(" ,", ",")


def discover(formula):
    """Find ExoMol data for a molecule absent from DATASETS.

    The main isotopologue's datasets are tried, the recommended one first:
    a natural-abundance cooling function, then the isotopologue's, then
    super-lines. The references are those its ExoMol page lists, formatted
    from Crossref: check them, as pages do not always list every paper.
    """
    query = urllib.parse.urlencode({"molecule": formula, "datatype": "linelist"})
    isos = json.loads(_get(f"{EXOMOL}/api/?{query}"))
    if not isos:
        raise ValueError(f"{formula}: not in ExoMol")
    main = [
        k for k in isos if all(MAIN_ISOTOPE.get(el) == a for a, el, _ in _isotopes(k))
    ]
    entry = isos[(main or list(isos))[0]]
    datasets = [
        (name, ds) for name, ds in entry["linelist"].items()
        if isinstance(ds, dict) and ds.get("files")
    ]  # fmt: skip
    datasets.sort(key=lambda d: not d[1].get("recommended"))
    for name, ds in datasets:
        path = re.search(r"/db/(.+)/[^/]+$", ds["files"][0]["url"])[1]
        slug = path.split("/")[1]
        page = _get(f"{EXOMOL}/data/molecules/{path}/").decode()
        links = sorted(
            set(re.findall(r'href="[^"]*/([^/"]+\.(?:cf|super\.bz2))"', page))
        )
        cfs = [f for f in links if f.endswith(".cf")]
        natabund = [f for f in cfs if "natabund" in f]
        supers = {
            int(m[1]): f for f in links if (m := re.search(r"__(\d+)K\.super\.bz2$", f))
        }
        if not (cfs or supers):
            continue
        info = json.loads(_get(f"{EXOMOL_DB}/{path}/{slug}__{name}.def.json"))
        t_max = info["dataset"].get("max_temperature")
        if not t_max:
            continue
        if cfs:
            files = (natabund or cfs)[0]
        else:
            files = {t: f for t, f in sorted(supers.items()) if t <= t_max}
        dois = sorted(
            set(re.findall(r"doi(?:\.org)?/(10\.[^\"<> ]+)", page)) - GENERIC_DOIS
        )
        refs = [citation(d) for d in dois] or [
            f"See {EXOMOL}/data/molecules/{path}/ for the references"
        ]
        return Dataset(path, files, t_max, refs)
    raise ValueError(f"{formula}: no ExoMol cooling function or super-lines")


def dataset(species):
    """Dataset of ``species``: from DATASETS, or found in ExoMol."""
    return DATASETS[species] if species in DATASETS else discover(species)


# Species of the PelePhysics mechanisms with ExoMol data, fitted by default:
# every ExoMol molecule some mechanism has, but N2. O2 and H2 absorb orders of
# magnitude less than H2O, but cost nothing unless asked for. N2 is left out:
# its electric-quadrupole lines give a kp 1e-68 of H2O's at 500 K and 3e-8
# at 3000 K, negligible, and too steep to fit.
DEFAULT_SPECIES = [
    "H2O", "CO2", "CO", "CH4", "C2H4", "C2H2", "NH3", "NO", "N2O", "OH",
    "HCN", "CH3", "CH", "NH", "CN", "HF", "CH3F", "HNO3", "O2", "H2", "CH2O",
    "H2O2",
]  # fmt: skip


def bz2_lines(f, chunk_bytes=1 << 24):
    """Yield the decompressed text of a bzip2 file object in whole lines.

    Handles multi-stream files (several bzip2 streams back to back, as
    pbzip2 writes them, and as some ExoMol .trans files are): a decompressor
    stops at the end of its stream.
    """
    rest = b""
    decomp = bz2.BZ2Decompressor()
    while chunk := f.read(chunk_bytes):
        data = b""
        while chunk:
            data += decomp.decompress(chunk)
            if not decomp.eof:
                break
            chunk = decomp.unused_data
            decomp = bz2.BZ2Decompressor()
        data = rest + data
        cut = data.rfind(b"\n") + 1
        rest = data[cut:]
        if cut:
            yield data[:cut]
    if rest.strip():
        yield rest


def _upper_power(path):
    """Sum over the transitions of a .trans.bz2 file of A_ul (E_u - E_l) per upper state.

    Returns (upper state ids, sums), the sums in 1/s cm^-1.
    """
    states = _STATE_ENERGIES
    ids, sums = [], []

    def add(text):
        data = np.fromstring(text, sep=" ")  # noqa: NPY201 (text mode is kept)
        ncol = len(text.split("\n", 1)[0].split())
        data = data.reshape(-1, ncol)
        up = data[:, 0].astype(np.int64)
        lo = data[:, 1].astype(np.int64)
        power = data[:, 2] * (states[up] - states[lo])
        u, inv = np.unique(up, return_inverse=True)
        ids.append(u)
        sums.append(np.bincount(inv, weights=power))

    with _download(path) as f:
        for text in bz2_lines(f):
            add(text.decode())
    return np.concatenate(ids), np.concatenate(sums)


_STATE_ENERGIES = None


def _init_worker(energies):
    global _STATE_ENERGIES
    _STATE_ENERGIES = energies


def cooling_function_from_lines(ds, temps, workers=8):
    """Cooling function W(T), erg/(s sr molecule), from a line list's files.

    W(T) = h c / (4 pi Q(T)) sum_u g_u exp(-c2 E_u / T) sum_l A_ul (E_u - E_l),
    ExoMol's definition, with every transition file of the line list
    (``ds.files``: the .trans.bz2 file names).
    """
    import multiprocessing

    slug, ll = ds.slug, ds.linelist
    with _download(ds.url(f"{slug}__{ll}.states.bz2")) as f:
        text = bz2.decompress(f.read())
    first = text.split(b"\n", 1)[0].split()
    ncol = len(first)
    # Only the id, energy and degeneracy columns: the others may be text
    cols = [line.split()[:3] for line in text.splitlines() if line.strip()]
    del text
    table = np.array(cols, dtype=np.float64)
    n = int(table[:, 0].max()) + 1
    energy = np.zeros(n)
    degeneracy = np.zeros(n)
    energy[table[:, 0].astype(np.int64)] = table[:, 1]
    degeneracy[table[:, 0].astype(np.int64)] = table[:, 2]
    del cols, table, ncol

    # The sums over the transition files do not depend on T: with a CACHE,
    # they are kept next to the files they come from
    saved = None
    if CACHE is not None:
        saved = pathlib.Path(CACHE) / ds.path / f"{slug}__{ll}.upper_power.npy"
    if saved is not None and saved.exists():
        power = np.load(saved)
    else:
        power = np.zeros(n)
        urls = [ds.url(name) for name in ds.files]
        with multiprocessing.get_context("fork").Pool(
            workers, initializer=_init_worker, initargs=(energy,)
        ) as pool:
            for k, (ids, sums) in enumerate(pool.imap_unordered(_upper_power, urls)):
                np.add.at(power, ids, sums)
                print(f"  {k + 1}/{len(urls)} transition files", flush=True)
        if saved is not None:
            np.save(saved, power)

    temps = np.asarray(temps, dtype=np.float64)
    keep = power > 0.0
    e_u, g_u, p_u = energy[keep], degeneracy[keep], power[keep]
    w = np.array([np.sum(g_u * np.exp(-C2 * e_u / temp) * p_u) for temp in temps])
    return H * C * w / (4.0 * np.pi * partition_function(ds, energy, degeneracy, temps))


def partition_function(ds, energy, degeneracy, temps):
    """Q(T): ExoMol's .pf table where it covers T, else summed over the states.

    Some tables start well above T_LOW (CH's at 1000 K), and np.interp would
    hold Q constant below. Outside the table the sum over the states is scaled
    to meet the table at its end: the two may differ in convention (CH's
    table leaves out the nuclear-spin factor of 2 the states have) and in
    the states counted.
    """
    t_pf, q_pf = read_columns(_get(ds.url(f"{ds.slug}__{ds.linelist}.pf")))

    def q_states(t):
        return np.array([np.sum(degeneracy * np.exp(-C2 * energy / ti)) for ti in t])

    q = np.interp(temps, t_pf, q_pf)
    for out, t_end, q_end in (
        (temps < t_pf[0], t_pf[0], q_pf[0]),
        (temps > t_pf[-1], t_pf[-1], q_pf[-1]),
    ):
        if out.any():
            scale = q_end / q_states([t_end])[0]
            if abs(scale - 1.0) > 0.01:
                print(f"  {ds.path}: .pf / states sum {scale:.4f} at {t_end:g} K")
            q[out] = scale * q_states(temps[out])
    return q


def kp_cooling_function(t_cf, w_cf, temps):
    """Return kp, 1/(cm bar), from a cooling function W(t_cf), erg/(s sr molec)."""
    temps = np.asarray(temps, dtype=np.float64)
    # Kirchhoff: pi W is the Planck sum of the lines
    return kp_planck_sum(np.pi * np.interp(temps, t_cf, w_cf), temps)


def planck_sum(nu, s, temp):
    """Sum of S_i E_b(nu_i, T), erg/(s molecule), for S in cm/molecule."""
    nu = np.asarray(nu, dtype=np.float64)
    keep = nu > 0.0
    nu = nu[keep]
    eb = 2.0 * np.pi * H * C**2 * nu**3 / np.expm1(C2 * nu / temp)
    return float(np.sum(np.asarray(s, dtype=np.float64)[keep] * eb))


def kp_planck_sum(total, temp):
    """Return kp, 1/(cm bar), from a planck_sum at temperature(s) temp."""
    return P_REF / (KB * temp) * total / (SIGMA * temp**4)


def read_columns(text: bytes):
    """Read two whitespace-separated columns of numbers."""
    data = np.array(text.split(), dtype=np.float64)
    return data[0::2], data[1::2]


def super_line_sum(url, temp, chunk_bytes=1 << 24):
    """Planck sum of a bzip2 super-lines file, streamed from ``url``."""
    total = 0.0
    with _download(url) as response:
        for text in bz2_lines(response, chunk_bytes):
            total += planck_sum(*read_columns(text), temp)
    return total


def sample(ds):
    """Temperatures (K) and kp (1/(cm bar)) of a Dataset from ExoMol."""
    t_max = min(ds.t_max, T_CAP)
    if ds.cooling_function:
        t_cf, w_cf = read_columns(_get(ds.url(ds.files)))
        # np.interp would hold W constant outside the table, silently
        if t_cf[0] > T_LOW or t_cf[-1] < t_max:
            raise ValueError(
                f"{ds.files} covers {t_cf[0]:g}-{t_cf[-1]:g} K, not"
                f" {T_LOW:g}-{t_max:g} K: compute W from the line list"
                " (cooling_function_from_lines)"
            )
        temps = np.arange(T_LOW, t_max + 0.5 * DT_SAMPLE, DT_SAMPLE)
        return temps, kp_cooling_function(t_cf, w_cf, temps)
    if ds.transitions:
        temps = np.arange(T_LOW, t_max + 0.5 * DT_SAMPLE, DT_SAMPLE)
        w = cooling_function_from_lines(ds, temps)
        return temps, kp_cooling_function(temps, w, temps)
    temps = np.array(sorted(ds.files), dtype=np.float64)
    kp = [kp_planck_sum(super_line_sum(ds.url(ds.files[t]), t), t) for t in temps]
    return temps, np.array(kp)


def _range_fit(u, kp, deg, k0):
    """Least squares in relative error of kp(u), u = T - T_min, deg <= DEGREE.

    With k0, the polynomial is k0 at u = 0, for continuity with the range
    below. Returns (largest relative error, coefficients in powers of u).
    A range with too few samples for deg (as the search for a range's end
    tries) gets the degree its samples determine, its coefficients padded
    with zeros to deg + 1.
    """
    poly = np.polynomial.polynomial
    d = min(deg, len(u) - 1)
    if k0 is None:
        coeffs = poly.polyfit(u, kp, d, w=1.0 / kp)
    else:
        q = poly.polyfit(u[1:], (kp[1:] - k0) / u[1:], d - 1, w=u[1:] / kp[1:])
        coeffs = np.r_[k0, q]
    coeffs = np.pad(coeffs, (0, deg + 1 - len(coeffs)))
    return float(np.max(np.abs(poly.polyval(u, coeffs) / kp - 1.0))), coeffs


def densify(temps, kp, step=DT_SAMPLE):
    """Return samples every ``step`` K of sparse data, through the given ones.

    A natural cubic spline of ln kp in ln T: for the super-lines data, given
    every 100 K, which a polynomial of DEGREE cannot follow within TOLERANCE
    one range per sample interval.
    """
    x, y = np.log(temps), np.log(kp)
    n, h = len(x), np.diff(x)
    a = np.zeros((n, n))
    r = np.zeros(n)
    a[0, 0] = a[-1, -1] = 1.0
    for i in range(1, n - 1):
        a[i, i - 1 : i + 2] = h[i - 1], 2.0 * (h[i - 1] + h[i]), h[i]
        r[i] = 3.0 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1])
    c = np.linalg.solve(a, r)
    b = (y[1:] - y[:-1]) / h - h * (2.0 * c[:-1] + c[1:]) / 3.0
    d = (c[1:] - c[:-1]) / (3.0 * h)
    fine = np.arange(temps[0], temps[-1] + 0.5 * step, step)
    xf = np.log(fine)
    k = np.clip(np.searchsorted(x, xf, side="right") - 1, 0, n - 2)
    dx = xf - x[k]
    return fine, np.exp(y[k] + dx * (b[k] + dx * (c[k] + dx * d[k])))


def fit_kp(temps, kp, t_max=None, tol=TOLERANCE, deg=DEGREE):
    """Fit kp(T) as continuous polynomials in T, from T_low to t_max.

    Each range is a polynomial of degree ``deg`` in u = T - T_min (its lower
    bound, K), as long as ``tol`` allows (greedy: the fewest ranges for
    this error), and continuous with the range below. Sparse data (samples
    further apart than DT_SAMPLE) are first interpolated with ``densify``.
    Above T_max, kp falls as (T_max / T)^n, n the slope of ln kp in ln T at
    T_max rounded, at most MAX_POWER (0 when kp still rises).

    Returns
    -------
    dict
        T_low, T_max, ranges ([{T_min, T_max, coefficients}]), the power n
        above T_max, the number of samples and whether they were
        interpolated, and the largest relative error at the samples
    """
    temps = np.asarray(temps, dtype=np.float64)
    kp = np.asarray(kp, dtype=np.float64)
    t_max = temps[-1] if t_max is None else t_max
    use = (temps >= T_LOW - 1e-9) & (temps <= t_max + 1e-9)
    temps, kp = temps[use], kp[use]
    sparse = bool(np.any(np.diff(temps) > DT_SAMPLE + 1e-9))
    t_fit, k_fit = densify(temps, kp) if sparse else (temps, kp)
    deg = min(deg, len(t_fit) - 2)

    pieces, i, k0 = [], 0, None
    while i < len(t_fit) - 1:
        if len(pieces) == MAX_RANGES:
            raise ValueError(f"no fit of kp within {tol:.1%} in {MAX_RANGES} ranges")

        def error(j, i=i, k0=k0):
            return _range_fit(t_fit[i : j + 1] - t_fit[i], k_fit[i : j + 1], deg, k0)[0]

        lo, hi = min(i + deg + 1, len(t_fit) - 1), len(t_fit) - 1
        if error(hi) > tol:
            if error(lo) > tol:
                raise ValueError(f"no range of kp within {tol:.1%} at {t_fit[i]:g} K")
            while hi - lo > 1:  # the furthest end within tol
                mid = (lo + hi) // 2
                lo, hi = (mid, hi) if error(mid) <= tol else (lo, mid)
        j = hi if error(hi) <= tol else lo
        u = t_fit[i : j + 1] - t_fit[i]
        coeffs = _range_fit(u, k_fit[i : j + 1], deg, k0)[1]
        pieces.append((t_fit[i], t_fit[j], coeffs))
        k0 = np.polynomial.polynomial.polyval(u[-1], coeffs)
        i = j

    # The slope of ln kp in ln T at T_max, from the last samples: a range's
    # derivative is least accurate at its end
    last = slice(-min(5, len(t_fit)), None)
    slope = np.polyfit(np.log(t_fit[last]), np.log(k_fit[last]), 1)[0]
    fitted = {
        "T_low": float(t_fit[0]),
        "T_max": float(t_fit[-1]),
        "ranges": [
            {
                "T_min": float(a),
                "T_max": float(b),
                "coefficients": [float(v) for v in c],
            }
            for a, b, c in pieces
        ],
        "power_above": int(min(MAX_POWER, max(0, round(-slope)))),
        "samples": int(len(temps)),
        "interpolated": sparse,
    }
    err = np.max(np.abs(evaluate(fitted, temps) / kp - 1.0))
    fitted["max_relative_error"] = float(f"{err:.2e}")
    return fitted


def evaluate(fit, temps):
    """Evaluate a fit: kp, 1/(cm bar), at temperatures ``temps``, K."""
    temps = np.atleast_1d(np.asarray(temps, dtype=np.float64))
    t = np.clip(temps, fit["T_low"], fit["T_max"])
    ranges = fit["ranges"]
    which = np.searchsorted([r["T_max"] for r in ranges[:-1]], t, side="left")
    kp = np.empty_like(t)
    for k, r in enumerate(ranges):
        sel = which == k
        kp[sel] = np.polynomial.polynomial.polyval(
            t[sel] - r["T_min"], r["coefficients"]
        )
    above = temps > fit["T_max"]
    kp[above] *= (fit["T_max"] / temps[above]) ** fit["power_above"]
    return kp


# Soot: Rayleigh-limit absorption with the refractive index of Chang and
# Charalampopoulos, Planck-averaged over SOOT_WAVENUMBERS
SOOT = "soot"
SOOT_WAVENUMBERS = (200.0, 15000.0)  # 1/cm
SOOT_T_MAX = 4000.0  # K
SOOT_REFS = [
    "H. Chang, T. T. Charalampopoulos, Determination of the wavelength"
    " dependence of refractive indices of flame soot, Proc. R. Soc. Lond. A"
    " 430, 577-591 (1990), doi:10.1098/rspa.1990.0107",
]


def _trapezoid(y, x):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def soot_refractive_index(wavelength_um):
    """Refractive index n - i k of soot (Chang and Charalampopoulos 1990)."""
    ln = np.log(wavelength_um)
    n = 1.811 + 0.1263 * ln + 0.0270 * ln**2 + 0.0417 * ln**3
    k = 0.5821 + 0.1213 * ln + 0.2309 * ln**2 - 0.0100 * ln**3
    return n - 1j * k


def kp_soot(temps, wavenumbers=SOOT_WAVENUMBERS, n_nu=60001):
    """Return kp/fv of soot, 1/cm, at temperatures ``temps``, K."""
    nu = np.linspace(*wavenumbers, n_nu)  # 1/cm
    m2 = soot_refractive_index(1.0e4 / nu) ** 2
    e_m = -np.imag((m2 - 1.0) / (m2 + 2.0))
    kappa_nu = 6.0 * np.pi * e_m * nu  # per unit fv, 1/cm
    kp = []
    for temp in np.atleast_1d(np.asarray(temps, dtype=np.float64)):
        eb_nu = 2.0 * np.pi * H * C**2 * nu**3 / np.expm1(C2 * nu / temp)
        kp.append(_trapezoid(kappa_nu * eb_nu, nu) / (SIGMA * temp**4))
    return np.array(kp)


def soot_data():
    """Return the samples and description of the soot fit."""
    temps = np.arange(T_LOW, SOOT_T_MAX + 0.5 * DT_SAMPLE, DT_SAMPLE)
    lo, hi = SOOT_WAVENUMBERS
    data = {
        "species": SOOT,
        "units": "1/cm per unit soot volume fraction",
        "source": {
            "model": (
                "Rayleigh-limit absorption, kappa_lambda = 6 pi fv E(m) / lambda,"
                " E(m) = -Im((m^2 - 1)/(m^2 + 2))"
            ),
            "refractive_index": "Chang and Charalampopoulos (1990)",
            "wavenumbers": f"{lo:g} to {hi:g} 1/cm",
        },
        "licence": "PelePhysics' licence (computed from a published model)",
        "references": SOOT_REFS,
    }
    return temps, kp_soot(temps), SOOT_T_MAX, data


def gas_data(species):
    """Return the samples (downloaded) and description of the fit of a gas."""
    ds = dataset(species)
    print(f"{species}: ExoMol {ds.linelist} ({ds.isotopologue})", flush=True)
    temps, kp = sample(ds)
    data = {
        "species": species,
        "composition": ds.composition,
        "units": "1/(cm bar)",
        "source": {
            "database": "ExoMol",
            "linelist": ds.linelist,
            "isotopologue": ds.isotopologue,
            "linelist_max_temperature": ds.t_max,
            "files": ds.sources(),
        },
        "licence": LICENCE,
        "references": ds.references(),
    }
    if species not in DATASETS:
        print("  references found on the ExoMol page, check them:")
        for ref in ds.references():
            print(f"    {ref}")
    return temps, kp, min(ds.t_max, T_CAP), data


FIT_FORM = {
    "variable": "u = T - T_min, K, T_min the lower bound of the range",
    "form": (
        "kp = polynomial in u on each range (increasing powers); "
        "kp held at its T_low value below T_low; "
        "kp = kp(T_max) (T_max / T)^power_above above T_max"
    ),
}

DATA_HEADER = (
    "Planck-mean absorption coefficient kp(T) of {species}, {units}: a fit"
    " written by Support/Radiation/planck_mean.py fit, from the source"
    " below. planck_mean.py header writes it into"
    " Source/Radiation/PlanckMeanFits.H.\n\n"
    "Licence: {licence}. Cite the references below when using it."
)


def _comment(text):
    lines = []
    for para in text.split("\n"):
        lines += textwrap.wrap(para, 76, break_on_hyphens=False) or [""]
    return "".join(f"# {line}".rstrip() + "\n" for line in lines)


def write_data(data, directory=DATA_DIR):
    """Write the data file of one fit."""
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{data['species']}.yaml"
    with open(path, "w") as f:
        f.write(_comment(DATA_HEADER.format(**data)))
        yaml.safe_dump(data, f, sort_keys=False, width=88)
    return path


def fit(species, directory=DATA_DIR):
    """Compute, fit and write the data file of ``species``."""
    temps, kp, t_max, data = soot_data() if species == SOOT else gas_data(species)
    fitted = fit_kp(temps, kp, t_max=t_max)
    # The fit after the units, as in the files written before
    data = {
        **{
            k: v
            for k, v in data.items()
            if k not in ("source", "licence", "references")
        },
        "fit": {**FIT_FORM, **fitted},
        **{k: data[k] for k in ("source", "licence", "references")},
    }
    path = write_data(data, directory)
    print(
        f"  {species}: {len(fitted['ranges'])} range(s),"
        f" {fitted['T_low']:.0f}-{fitted['T_max']:.0f} K,"
        f" max error {fitted['max_relative_error']:.2%},"
        f" (T_max/T)^{fitted['power_above']} above: {path}"
    )
    return data


def load_fits(directory=DATA_DIR):
    """Load the data files of ``directory``, by species, in the header's order."""
    fits = {}
    for path in pathlib.Path(directory).glob("*.yaml"):
        with open(path) as f:
            # BaseLoader would keep "NO" a string; safe_load reads the
            # species name as False, so it is taken from the file name.
            data = yaml.safe_load(f)
        data["species"] = path.stem
        fits[path.stem] = data
    known = [*DEFAULT_SPECIES, SOOT]
    order = [s for s in known if s in fits] + sorted(set(fits) - set(known))
    return {s: fits[s] for s in order}


def _literal(v):
    return f"{v:.17g}_rt"


def _horner(coeffs, var):
    expr = _literal(coeffs[-1])
    for c in reversed(coeffs[:-1]):
        expr = f"{_literal(c)} + {var} * ({expr})"
    return expr


def _identifier(name):
    ident = re.sub(r"\W", "_", name)
    return ident[0].upper() + ident[1:]


def _kp_function(name, data):
    """C++ function of kp(T) of one fit, and its comment."""
    fitted, src = data["fit"], data["source"]
    if "database" in src:
        what = f"ExoMol {src['linelist']} ({src['isotopologue']})"
    else:
        what = f"{src['model']}; m from {src['refractive_index']}, {src['wavenumbers']}"
    ranges = fitted["ranges"]
    last = ranges[-1]
    kp_max = sum(
        c * (last["T_max"] - last["T_min"]) ** k
        for k, c in enumerate(last["coefficients"])
    )
    n = fitted["power_above"]
    above = f"(T_max/T)^{n}" if n else "held"
    sampled = (
        f" (interpolated between its {fitted['samples']} samples)"
        if fitted.get("interpolated")
        else ""
    )
    lines = [
        f"// {name}, {data['units']}: {what}.",
        f"// Fit {fitted['T_low']:.0f}-{fitted['T_max']:.0f} K{sampled}, largest error"
        f" {fitted['max_relative_error']:.2%}; held below, {above} above.",
        *(f"//   {ref}" for ref in data["references"]),
        "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real",
        f"kp_{_identifier(name)}(amrex::Real T) noexcept",
        "{",
        "  using namespace amrex::literals;",
        f"  T = amrex::max(T, {_literal(fitted['T_low'])});",
        f"  if (T > {_literal(fitted['T_max'])}) {{",
    ]
    if n:
        lines += [
            f"    amrex::Real const r = {_literal(fitted['T_max'])} / T;",
            f"    return {_literal(kp_max)} * {' * '.join(['r'] * n)};",
        ]
    else:
        lines += [f"    return {_literal(kp_max)};"]
    lines += ["  }"]
    for k, r in enumerate(ranges):
        poly = _horner(r["coefficients"], "d")
        body = [f"amrex::Real const d = T - {_literal(r['T_min'])};", f"return {poly};"]
        if k < len(ranges) - 1:
            lines += [f"  if (T <= {_literal(r['T_max'])}) {{"]
            lines += [f"    {b}" for b in body] + ["  }"]
        else:
            lines += [f"  {b}" for b in body]
    lines += ["}", ""]
    return lines


def header_text(fits):
    """Source of PlanckMeanFits.H."""
    idents = [_identifier(s) for s in fits]
    out = [
        "// Planck-mean absorption coefficients kp(T), fits written by",
        "// Support/Radiation/planck_mean.py header from Support/Radiation/data:",
        "// do not edit, run that script.",
        "//",
        "// Gases: per unit partial pressure, 1/(cm bar), from the ExoMol database",
        "// (www.exomol.com). Derived from ExoMol data, their fits are released, like",
        f"// them, under {LICENCE}.",
        "// Soot: per unit soot volume fraction, 1/cm, from a model.",
        "// Cite the references of each species when using it.",
        "",
        "#ifndef PELERAD_PLANCK_MEAN_FITS_H",
        "#define PELERAD_PLANCK_MEAN_FITS_H",
        "",
        "#include <AMReX_Algorithm.H>",
        "#include <AMReX_GpuQualifiers.H>",
        "#include <AMReX_REAL.H>",
        "",
        "// clang-format off",
        "namespace PeleRad::PlanckMeanFits {",
        "",
        "// The species with a fit",
        f"enum Species : int {{ {', '.join(idents)}, NumSpecies }};",
        "",
        "// Their names, as in the data files",
        "inline constexpr const char* names[NumSpecies] = {",
        *(f'  "{s}",' for s in fits),
        "};",
        "",
    ]
    for name, data in fits.items():
        out += _kp_function(name, data)
    out += [
        "// kp of a species at temperature T, K: 1/(cm bar) for a gas, 1/cm per unit",
        "// soot volume fraction for soot; 0 for an unknown species",
        "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real",
        "kp(int species, amrex::Real T) noexcept",
        "{",
        "  using namespace amrex::literals;",
        "  switch (species) {",
    ]
    for ident in idents:
        out += [f"  case {ident}:", f"    return kp_{ident}(T);"]
    out += [
        "  default:",
        "    return 0.0_rt;",
        "  }",
        "}",
        "",
        "} // namespace PeleRad::PlanckMeanFits",
        "// clang-format on",
        "",
        "#endif",
    ]
    return "\n".join(out) + "\n"


def main(argv=None):
    """Fit Planck-mean absorption coefficients and write them for PeleRad."""
    global CACHE
    parser = argparse.ArgumentParser(description=main.__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p_fit = sub.add_parser(
        "fit",
        help="compute and fit kp, writing data/<species>.yaml",
        description=(
            "Gases are ExoMol formulas (H2O, CO2, ...): those of DATASETS use the"
            " line lists chosen there; for others, the ExoMol data are looked up"
            " (check the references written for them). 'soot' is computed from"
            " its model."
        ),
    )
    default = [*DEFAULT_SPECIES, SOOT]
    p_fit.add_argument(
        "species", nargs="*", default=default, help=f"default: {' '.join(default)}"
    )
    p_fit.add_argument("-o", "--output", type=pathlib.Path, default=DATA_DIR)
    p_fit.add_argument(
        "--cache",
        type=pathlib.Path,
        default=CACHE,
        help="keep the ExoMol files downloaded here (default: $PELE_EXOMOL_CACHE)",
    )
    p_header = sub.add_parser("header", help=f"write {HEADER_PATH.name}")
    p_header.add_argument(
        "--check", action="store_true", help="only check that it is current"
    )
    p_header.add_argument("-o", "--output", type=pathlib.Path, default=HEADER_PATH)
    args = parser.parse_args(argv)

    if args.command == "fit":
        if np is None:
            sys.exit("fit needs numpy")
        CACHE = args.cache
        for sp in args.species:
            fit(sp, args.output)
        return 0
    text = header_text(load_fits())
    if args.check:
        current = args.output.exists() and args.output.read_text() == text
        if not current:
            print(
                f"{args.output} is not current: run"
                " python3 Support/Radiation/planck_mean.py header"
            )
        return 0 if current else 1
    args.output.write_text(text)
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

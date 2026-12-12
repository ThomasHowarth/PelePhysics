// Planck-mean absorption coefficients kp(T), fits written by
// Support/Radiation/planck_mean.py header from Support/Radiation/data:
// do not edit, run that script.
//
// Gases: per unit partial pressure, 1/(cm bar), from the ExoMol database
// (www.exomol.com). Derived from ExoMol data, their fits are released, like
// them, under CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/).
// Soot: per unit soot volume fraction, 1/cm, from a model.
// Cite the references of each species when using it.

#ifndef PELERAD_PLANCK_MEAN_FITS_H
#define PELERAD_PLANCK_MEAN_FITS_H

#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>

// clang-format off
namespace PeleRad::PlanckMeanFits {

// The species with a fit
enum Species : int { H2O, CO2, CO, CH4, C2H4, C2H2, NH3, NO, N2O, OH, HCN, CH3, CH, NH, CN, HF, CH3F, HNO3, Soot, NumSpecies };

// Their names, as in the data files
inline constexpr const char* names[NumSpecies] = {
  "H2O",
  "CO2",
  "CO",
  "CH4",
  "C2H4",
  "C2H2",
  "NH3",
  "NO",
  "N2O",
  "OH",
  "HCN",
  "CH3",
  "CH",
  "NH",
  "CN",
  "HF",
  "CH3F",
  "HNO3",
  "soot",
};

// H2O, 1/(cm bar): ExoMol POKAZATEL (natural abundance).
// Fit 250-5000 K, largest error 0.03%; held below, power law above.
//   O. L. Polyansky, A. A. Kyuberis, N. F. Zobov, J. Tennyson, S. N. Yurchenko, L. Lodi, ExoMol molecular line lists XXX: a complete high-accuracy line list for water, Mon. Not. R. Astron. Soc. 480, 2597-2608 (2018), doi:10.1093/mnras/sty1877
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_H2O(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 1.6094379124341003_rt) {
    return -7.2050534152049845_rt + -3.2772127104771345_rt * (x - 1.6094379124341003_rt);
  }
  if (x <= 0.01980262729617973_rt) {
    amrex::Real const d = x - -0.6832458669118554_rt;
    return -1.6857452638146744_rt + d * (-1.8190988053022703_rt + d * (-0.013676359273426142_rt + d * (-0.42349349601536224_rt + d * (0.4722087596346829_rt + d * (0.18200724218683395_rt + d * (-0.41286767374312117_rt))))));
  }
  amrex::Real const d = x - 0.81462026986514002_rt;
  return -4.8485721746057315_rt + d * (-2.6619937031364751_rt + d * (-0.44897453926968489_rt + d * (0.10196995981068768_rt + d * (0.066210663607473963_rt + d * (-0.085184857516865081_rt + d * (-0.030352107975108737_rt))))));
}

// CO2, 1/(cm bar): ExoMol UCL-4000 (12C-16O2).
// Fit 250-4000 K, largest error 0.11%; held below, power law above.
//   S. N. Yurchenko, T. M. Mellor, R. S. Freedman, J. Tennyson, ExoMol line lists - XXXIX. Ro-vibrational molecular line list for CO2, Mon. Not. R. Astron. Soc. 496, 5282-5291 (2020), doi:10.1093/mnras/staa1874
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_CO2(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 1.3862943611198906_rt) {
    return -5.7929618639594507_rt + -4.7440203599509836_rt * (x - 1.3862943611198906_rt);
  }
  if (x <= -0.73396917508020043_rt) {
    amrex::Real const d = x - -1.0601317681000455_rt;
    return -1.4000447394437536_rt + d * (-0.011746889205085154_rt + d * (2.529235315156825_rt + d * (0.029478007023044484_rt + d * (-8.5212855784241412_rt + d * (-0.047256924720969096_rt + d * (14.79455231356523_rt))))));
  }
  amrex::Real const d = x - 0.32616259301984507_rt;
  return -2.1288205610703184_rt + d * (-2.3970979279604623_rt + d * (-1.011923388802582_rt + d * (0.33536248867006746_rt + d * (-0.2970608834779177_rt + d * (-0.11091282503563607_rt + d * (0.09759580659774196_rt))))));
}

// CO, 1/(cm bar): ExoMol Li2015 (natural abundance).
// Fit 250-5000 K, largest error 0.19%; held below, power law above.
//   G. Li, I. E. Gordon, L. S. Rothman, Y. Tan, S.-M. Hu, S. Kassi, A. Campargue, E. S. Medvedev, Rovibrational line lists for nine isotopologues of the CO molecule in the X 1Sigma+ ground electronic state, Astrophys. J. Suppl. Ser. 216, 15 (2015), doi:10.1088/0067-0049/216/1/15
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_CO(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 1.6094379124341003_rt) {
    return -8.623848507815822_rt + -3.6769751233265699_rt * (x - 1.6094379124341003_rt);
  }
  amrex::Real const d = x - 0.11157177565710485_rt;
  return -3.9750027284673446_rt + d * (-2.054421524285583_rt + d * (-1.1999812972906632_rt + d * (0.50021419051398341_rt + d * (-0.14043252936741318_rt + d * (0.018651635327922907_rt + d * (0.00052485213240099752_rt))))));
}

// CH4, 1/(cm bar): ExoMol MM (12C-1H4).
// Fit 250-2000 K, largest error 0.04%; held below, power law above.
//   S. N. Yurchenko, A. Owens, K. Kefala, J. Tennyson, ExoMol line lists - LVII: High accuracy ro-vibrational line list for methane (CH4), Mon. Not. R. Astron. Soc. 528, 3719-3729 (2024), doi:10.1093/mnras/stae148
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_CH4(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 0.69314718055994529_rt) {
    return -5.0751901920778977_rt + -3.9323956372087339_rt * (x - 0.69314718055994529_rt);
  }
  if (x <= -0.24846135929849961_rt) {
    amrex::Real const d = x - -0.81737786020919512_rt;
    return -2.9874819176620209_rt + d * (-0.11414281873460386_rt + d * (-0.90981231243803462_rt + d * (1.4004552773289909_rt + d * (-0.96968584846636396_rt + d * (-0.6528563149651001_rt + d * (0.39328557388956148_rt))))));
  }
  amrex::Real const d = x - 0.22234291063072284_rt;
  return -3.7668820997329213_rt + d * (-1.7784421876921097_rt + d * (-1.6421323614315397_rt + d * (-1.0098367700537154_rt + d * (-0.53971884213907395_rt + d * (0.56953644903691769_rt + d * (1.0749145821137349_rt))))));
}

// C2H4, 1/(cm bar): ExoMol MaYTY (12C2-1H4).
// Fit 300-700 K, largest error 0.19%; held below, power law above.
//   B. P. Mant, A. Yachmenev, J. Tennyson, S. N. Yurchenko, ExoMol molecular line lists - XXVII: spectra of C2H4, Mon. Not. R. Astron. Soc. 478, 3220-3232 (2018), doi:10.1093/mnras/sty1239
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_C2H4(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.2039728043259361_rt);
  if (x > -0.35667494393873245_rt) {
    return -2.5364550827306696_rt + -2.0248869720382188_rt * (x - -0.35667494393873245_rt);
  }
  amrex::Real const d = x - -0.78032387413233428_rt;
  return -1.7590372257963351_rt + d * (-1.5280193410593252_rt + d * (-1.0013730730271271_rt + d * (0.65299148309140087_rt)));
}

// C2H2, 1/(cm bar): ExoMol aCeTY (12C2-1H2).
// Fit 250-2200 K, largest error 0.36%; held below, power law above.
//   K. L. Chubb, J. Tennyson, S. N. Yurchenko, ExoMol molecular line lists - XXXVII: spectra of acetylene, Mon. Not. R. Astron. Soc. 493, 1531-1545 (2020), doi:10.1093/mnras/staa229
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_C2H2(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 0.78845736036427028_rt) {
    return -5.024229952722119_rt + -3.39599926330727_rt * (x - 0.78845736036427028_rt);
  }
  amrex::Real const d = x - -0.29891850037781015_rt;
  return -2.2886489699541084_rt + d * (-2.3323039717313727_rt + d * (0.43024650941929438_rt + d * (0.063883676337400316_rt + d * (-0.83060791956534707_rt + d * (0.00056764864825636918_rt + d * (0.22384196351196953_rt))))));
}

// NH3, 1/(cm bar): ExoMol CoYuTe (14N-1H3).
// Fit 300-2000 K, largest error 0.07%; held below, power law above.
//   P. A. Coles, S. N. Yurchenko, J. Tennyson, ExoMol molecular line lists - XXXV. A rotation-vibration line list for hot ammonia, Mon. Not. R. Astron. Soc. 490, 4638-4647 (2019), doi:10.1093/mnras/stz2778
//   A. R. Al Derzi, T. Furtenbacher, J. Tennyson, S. N. Yurchenko, A. G. Csaszar, MARVEL analysis of the measured high-resolution spectra of 14NH3, J. Quant. Spectrosc. Radiat. Transf. 161, 117-130 (2015), doi:10.1016/j.jqsrt.2015.03.034
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_NH3(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.2039728043259361_rt);
  if (x > 0.69314718055994529_rt) {
    return -4.9019363401982901_rt + -3.2747931872875942_rt * (x - 0.69314718055994529_rt);
  }
  amrex::Real const d = x - -0.25541281188299542_rt;
  return -2.3361038070257947_rt + d * (-2.5276179884768899_rt + d * (-0.34169564010517722_rt + d * (0.50776334743871043_rt + d * (-0.12752785078016804_rt + d * (-0.21421024113263581_rt + d * (-0.036259786203211818_rt))))));
}

// NO, 1/(cm bar): ExoMol XABC (14N-16O).
// Fit 250-3500 K, largest error 0.09%; held below, power law above.
//   Q. Qu, S. N. Yurchenko, J. Tennyson, ExoMol molecular line lists - XLII. Rovibronic molecular line list for the low-lying states of NO, Mon. Not. R. Astron. Soc. 504, 5768-5777 (2021), doi:10.1093/mnras/stab1154
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_NO(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 1.2527629684953681_rt) {
    return 7.871516314554583_rt + -2.1533427615936489_rt * (x - 1.2527629684953681_rt);
  }
  if (x <= 0.636576829071551_rt) {
    amrex::Real const d = x - -0.37485876602416979_rt;
    return 12.149435332299293_rt + d * (-0.99180574711417624_rt + d * (-1.837322595230144_rt + d * (0.72944935309180059_rt + d * (-0.17778591806824787_rt + d * (0.0076483677976739474_rt + d * (0.0097129439945520864_rt))))));
  }
  amrex::Real const d = x - 0.94466989878345953_rt;
  return 8.8530880709184068_rt + d * (-3.3607004670379013_rt + d * (-0.28234542574966781_rt + d * (0.056089000364067942_rt + d * (0.59641275585494213_rt + d * (15.337576931793961_rt + d * (36.302032658560343_rt))))));
}

// N2O, 1/(cm bar): ExoMol TYM (natural abundance).
// Fit 250-2000 K, largest error 0.01%; held below, power law above.
//   S. N. Yurchenko, T. M. Mellor, J. Tennyson, ExoMol line lists - LIX. High-temperature line list for N2O, Mon. Not. R. Astron. Soc. 534, 1364-1375 (2024), doi:10.1093/mnras/stae2201
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_N2O(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 0.69314718055994529_rt) {
    return -3.7641379182430628_rt + -3.63531744074217_rt * (x - 0.69314718055994529_rt);
  }
  if (x <= -0.41551544396166579_rt) {
    amrex::Real const d = x - -0.90090490254077815_rt;
    return -1.5081453869113477_rt + d * (1.021509912782061_rt + d * (-1.156181670923992_rt + d * (-1.1396413821092324_rt + d * (0.54214721679826017_rt + d * (0.65802940361013773_rt + d * (-0.51384851307197676_rt))))));
  }
  amrex::Real const d = x - 0.13881586829913975_rt;
  return -2.168859352806495_rt + d * (-2.1973651835052745_rt + d * (-1.2046814819943636_rt + d * (0.17941653227073012_rt + d * (-0.36822518181279118_rt + d * (-0.14504269785201043_rt + d * (0.16431757822899212_rt))))));
}

// OH, 1/(cm bar): ExoMol MYTHOS (16O-1H).
// Fit 250-5000 K, largest error 0.41%; held below, power law above.
//   G. B. Mitev, C. A. Bowesman, J. Zhang, S. N. Yurchenko, J. Tennyson, ExoMol line lists - LXI. A trihybrid line list for rovibronic transitions of the hydroxyl radical (OH), Mon. Not. R. Astron. Soc. 536, 3401-3420 (2025), doi:10.1093/mnras/stae2803
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_OH(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 1.6094379124341003_rt) {
    return -5.3001002070990637_rt + 0_rt * (x - 1.6094379124341003_rt);
  }
  if (x <= 0.99325177301028345_rt) {
    amrex::Real const d = x - -0.19652129405480356_rt;
    return -3.8560491572178406_rt + d * (-2.4961676400173132_rt + d * (0.37516264076099065_rt + d * (-0.14436305399950944_rt + d * (-0.33943087225416108_rt + d * (0.042911428924310296_rt + d * (0.11350430314632456_rt))))));
  }
  amrex::Real const d = x - 1.3013448427221919_rt;
  return -6.6768700072197618_rt + d * (3.7974838135236268_rt + d * (8.557244922318489_rt + d * (-22.19536803316754_rt + d * (-21.339395896332064_rt + d * (81.417425534741966_rt + d * (11.552923787656272_rt))))));
}

// HCN, 1/(cm bar): ExoMol Harris (1H-12C-14N).
// Fit 250-4000 K, largest error 0.09%; held below, power law above.
//   G. J. Harris, J. Tennyson, B. M. Kaminsky, Ya. V. Pavlenko, H. R. A. Jones, Improved HCN/HNC linelist, model atmospheres and synthetic spectra for WZ Cas, Mon. Not. R. Astron. Soc. 367, 400-406 (2006), doi:10.1111/j.1365-2966.2005.09960.x
//   R. J. Barber, J. K. Strange, C. Hill, O. L. Polyansky, G. Ch. Mellau, S. N. Yurchenko, J. Tennyson, ExoMol line lists - III. An improved hot rotation-vibration line list for HCN and HNC, Mon. Not. R. Astron. Soc. 437, 1828-1835 (2014), doi:10.1093/mnras/stt2011
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_HCN(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 1.3862943611198906_rt) {
    return -6.9924013038345629_rt + -3.8720952299532003_rt * (x - 1.3862943611198906_rt);
  }
  if (x <= -0.072570692834835374_rt) {
    amrex::Real const d = x - -0.72943252697736294_rt;
    return -2.0631309390113675_rt + d * (-2.1322576262424144_rt + d * (-0.06058148266068808_rt + d * (1.1036524879481577_rt + d * (-0.13098364062998868_rt + d * (-0.60486645044989396_rt + d * (-0.2286479715830122_rt))))));
  }
  amrex::Real const d = x - 0.65686183414252763_rt;
  return -4.7214643502370945_rt + d * (-2.4010070959823939_rt + d * (-0.70892387947803237_rt + d * (-0.30930519593292027_rt + d * (-0.34883734363067465_rt + d * (0.10708465779169241_rt + d * (0.3606289788037837_rt))))));
}

// CH3, 1/(cm bar): ExoMol AYYJ (12C-1H3).
// Fit 250-2000 K, largest error 0.01%; held below, power law above.
//   A. Y. Adam, A. Yachmenev, S. N. Yurchenko, P. Jensen, Variationally computed IR line list for the methyl radical CH3, J. Phys. Chem. A 123, 4755-4763 (2019), doi:10.1021/acs.jpca.9b02919
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_CH3(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 0.69314718055994529_rt) {
    return -5.7769987645318865_rt + -3.4487931107800698_rt * (x - 0.69314718055994529_rt);
  }
  if (x <= -0.051293294387550578_rt) {
    amrex::Real const d = x - -0.71879382775372058_rt;
    return -2.4089924846198696_rt + d * (-2.5039775007991931_rt + d * (-0.26724104215177213_rt + d * (0.73497201476666763_rt + d * (0.15147344967011245_rt + d * (-0.16960997527872768_rt + d * (-0.25693120534262165_rt))))));
  }
  amrex::Real const d = x - 0.32092694308619735_rt;
  return -4.7574935998641035_rt + d * (-2.197077235936717_rt + d * (-0.93156385115781137_rt + d * (-1.5044663705492765_rt + d * (-0.00533097687908278_rt + d * (0.68435606495379597_rt + d * (0.058707441857789047_rt))))));
}

// CH, 1/(cm bar): ExoMol MoLLIST (12C-1H).
// Fit 250-5000 K, largest error 0.36%; held below, power law above.
//   P. F. Bernath, MoLLIST: Molecular line lists, intensities and spectra, J. Quant. Spectrosc. Radiat. Transf. 240, 106687 (2020), doi:10.1016/j.jqsrt.2019.106687
//   T. Masseron et al., CH in stellar atmospheres: an extensive linelist, Astron. Astrophys. 571, A47 (2014), doi:10.1051/0004-6361/201423956
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_CH(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 1.6094379124341003_rt) {
    return -0.93637855030340233_rt + 0_rt * (x - 1.6094379124341003_rt);
  }
  if (x <= 0_rt) {
    amrex::Real const d = x - -0.69314718055994529_rt;
    return 0.38321270289342235_rt + d * (-4.9999999999999964_rt + d * (8.8649853911266193e-15_rt + d * (6.4254511020616589e-17_rt + d * (-2.8750646820271391e-14_rt + d * (-3.6502665578223023e-14_rt + d * (7.6433843644951321e-15_rt))))));
  }
  if (x <= 0.79750719588418817_rt) {
    amrex::Real const d = x - 0.39875359794209408_rt;
    return -3.6837264310862849_rt + d * (-2.0541586294308396_rt + d * (-1.0822500070510594_rt + d * (1.5459422384158366_rt + d * (6.7450526096685017_rt + d * (17.502435599660089_rt + d * (14.457582150065655_rt))))));
  }
  amrex::Real const d = x - 1.2034725541591442_rt;
  return -2.0755285216103729_rt + d * (4.7018022645660551_rt + d * (-4.8534310343122797_rt + d * (-1.1351973051279174_rt + d * (9.3383970598963515_rt + d * (-19.508113695936331_rt + d * (15.119177279269186_rt))))));
}

// NH, 1/(cm bar): ExoMol kNigHt (14N-1H).
// Fit 250-5000 K, largest error 0.31%; held below, power law above.
//   A. N. Perri, L. K. McKemmish, Full spectroscopic model and trihybrid experimental-perturbative-variational line list for NH, Mon. Not. R. Astron. Soc. 531, 3023-3033 (2024), doi:10.1093/mnras/stae1340
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_NH(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 1.6094379124341003_rt) {
    return -2.9419128924882898_rt + 0_rt * (x - 1.6094379124341003_rt);
  }
  if (x <= 0.067658648473814864_rt) {
    amrex::Real const d = x - -0.65931785632303785_rt;
    return -3.0064957537738675_rt + d * (-2.4233918931833696_rt + d * (0.97312559178372715_rt + d * (0.72712362506422523_rt + d * (-0.74170511888449875_rt + d * (-0.6641067536504639_rt + d * (0.30918947075097464_rt))))));
  }
  if (x <= 0.85441532815606758_rt) {
    amrex::Real const d = x - 0.46103698831494122_rt;
    return -4.9396083768000043_rt + d * (-1.9556679088525448_rt + d * (-0.65829199458417964_rt + d * (-0.069451448570372776_rt + d * (-0.016282822887038861_rt + d * (3.4257897667284389_rt + d * (7.9968274979649809_rt))))));
  }
  amrex::Real const d = x - 1.2319266202950838_rt;
  return -4.7375257038153222_rt + d * (6.0518149560220991_rt + d * (0.32277181175686565_rt + d * (-22.423791694030115_rt + d * (35.022503976796088_rt + d * (42.724862558784821_rt + d * (-126.96571871807627_rt))))));
}

// CN, 1/(cm bar): ExoMol KTPSYT (12C-14N).
// Fit 250-5000 K, largest error 0.37%; held below, power law above.
//   S. V. Kozlov, V. A. Terashkevich, E. A. Pazyuk, A. V. Stolyarov, S. N. Yurchenko, J. Tennyson, An upgraded line list for radiative transitions between the B 2Sigma+, A 2Pi, and X 2Sigma+ states of the CN radical, Astrophys. J. Suppl. Ser. 275, 29 (2024), doi:10.3847/1538-4365/ad8b40
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_CN(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 1.6094379124341003_rt) {
    return -0.33869122142709784_rt + 0_rt * (x - 1.6094379124341003_rt);
  }
  if (x <= -0.3285040669720361_rt) {
    amrex::Real const d = x - -0.85739921404596331_rt;
    return -4.4830692896792188_rt + d * (1.4967929915105342_rt + d * (-2.1018410363988824_rt + d * (-2.5193474079322584_rt + d * (5.488874235723415_rt + d * (-0.75011135311770438_rt + d * (-1.9519768302129743_rt))))));
  }
  if (x <= 0.50681760236845186_rt) {
    amrex::Real const d = x - 0.089156767698207878_rt;
    return -2.9852176240585391_rt + d * (5.87577244562228_rt + d * (-0.0085725821658915319_rt + d * (-16.272921695137839_rt + d * (21.766212507494927_rt + d * (27.467361772014634_rt + d * (-66.76988147033272_rt))))));
  }
  amrex::Real const d = x - 1.0581277574012762_rt;
  return -0.33929497153028709_rt + d * (0.050825112995905641_rt + d * (-1.1680622371705773_rt + d * (2.5528997321536409_rt + d * (0.41601946669848999_rt + d * (-1.8561012632035006_rt + d * (-1.5696450459355882_rt))))));
}

// HF, 1/(cm bar): ExoMol Coxon-Hajig (1H-19F).
// Fit 250-5000 K, largest error 0.05%; held below, power law above.
//   J. A. Coxon, P. G. Hajigeorgiou, Improved direct potential fit analyses for the ground electronic states of the hydrogen halides: HF/DF/TF, HCl/DCl/TCl, HBr/DBr/TBr and HI/DI/TI, J. Quant. Spectrosc. Radiat. Transf. 151, 133-154 (2015), doi:10.1016/j.jqsrt.2014.08.028
//   G. Li, I. E. Gordon, R. J. Le Roy, P. G. Hajigeorgiou, J. A. Coxon, P. F. Bernath, L. S. Rothman, Reference spectroscopic data for hydrogen halides. Part I: Construction and validation of the ro-vibrational dipole moment functions, J. Quant. Spectrosc. Radiat. Transf. 121, 78-90 (2013), doi:10.1016/j.jqsrt.2013.02.005
//   W. Somogyi, S. N. Yurchenko, A. Yachmenev, Calculation of electric quadrupole linestrengths for diatomic molecules: Application to the H2, CO, HF, and O2 molecules, J. Chem. Phys. 155, 214303 (2021), doi:10.1063/5.0063256
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_HF(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 1.6094379124341003_rt) {
    return -7.1984547330462316_rt + -3.4669822335575082_rt * (x - 1.6094379124341003_rt);
  }
  if (x <= -0.072570692834835374_rt) {
    amrex::Real const d = x - -0.72943252697736294_rt;
    return -2.0681183621944212_rt + d * (-2.6902896132006218_rt + d * (0.39623246839971493_rt + d * (1.0849615558396124_rt + d * (0.89407558644003515_rt + d * (-0.66630868539761323_rt + d * (-1.0645559052678832_rt))))));
  }
  amrex::Real const d = x - 0.76843360979963249_rt;
  return -4.674383598469495_rt + d * (-2.3761885668905425_rt + d * (-0.95160117994225468_rt + d * (0.26406637282112089_rt + d * (0.06345150681920253_rt + d * (-0.18834546032040667_rt + d * (0.10681259026123743_rt))))));
}

// CH3F, 1/(cm bar): ExoMol OYKYT (12C-1H3-19F).
// Fit 250-500 K, largest error 0.00%; held below, power law above.
//   A. Owens, A. Yachmenev, J. Kupper, S. N. Yurchenko, W. Thiel, The rotation-vibration spectrum of methyl fluoride from first principles, Phys. Chem. Chem. Phys. 21, 3496-3505 (2019), doi:10.1039/C8CP01721B
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_CH3F(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > -0.69314718055994529_rt) {
    return -1.6814083461962097_rt + -1.4164869145578525_rt * (x - -0.69314718055994529_rt);
  }
  amrex::Real const d = x - -1.0397207708399179_rt;
  return -1.3185346135170735_rt + d * (-0.54623311184650347_rt + d * (-1.8203867852367446_rt + d * (1.0606955486761711_rt + d * (0.097875875614676255_rt + d * (-0.090714509845555513_rt + d * (-0.014078949426832825_rt))))));
}

// HNO3, 1/(cm bar): ExoMol AIJS (1H-14N-16O3).
// Fit 250-500 K, largest error 0.00%; held below, power law above.
//   A. I. Pavlyuchko, S. N. Yurchenko, J. Tennyson, ExoMol molecular line lists - XI. The spectrum of nitric acid, Mon. Not. R. Astron. Soc. 452, 1702-1706 (2015), doi:10.1093/mnras/stv1376
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_HNO3(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > -0.69314718055994529_rt) {
    return -0.35601784348597509_rt + -1.7848525969338092_rt * (x - -0.69314718055994529_rt);
  }
  amrex::Real const d = x - -1.0397207708399179_rt;
  return 0.069467107451520738_rt + d * (-0.73403656742885492_rt + d * (-1.1752414289269337_rt + d * (-0.87137839650088988_rt + d * (0.29909463384655055_rt + d * (0.50019892280094269_rt + d * (-0.26978680903553853_rt))))));
}

// soot, 1/cm per unit soot volume fraction: Rayleigh-limit absorption, kappa_lambda = 6 pi fv E(m) / lambda, E(m) = -Im((m^2 - 1)/(m^2 + 2)); m from Chang and Charalampopoulos (1990), 200 to 15000 1/cm.
// Fit 250-4000 K, largest error 0.01%; held below, power law above.
//   H. Chang, T. T. Charalampopoulos, Determination of the wavelength dependence of refractive indices of flame soot, Proc. R. Soc. Lond. A 430, 577-591 (1990), doi:10.1098/rspa.1990.0107
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
ln_kp_Soot(amrex::Real x) noexcept
{
  using namespace amrex::literals;
  x = amrex::max(x, -1.3862943611198906_rt);
  if (x > 1.3862943611198906_rt) {
    return 10.282475071170238_rt + -0.35820109576951364_rt * (x - 1.3862943611198906_rt);
  }
  if (x <= 0.41210965082683298_rt) {
    amrex::Real const d = x - -0.48709235514652882_rt;
    return 8.9916108257996825_rt + d * (1.1630555762748471_rt + d * (-0.24568623546154605_rt + d * (0.017413402499181774_rt + d * (0.029050791281645102_rt + d * (0.001538637483252215_rt + d * (-0.0050020727875485123_rt))))));
  }
  amrex::Real const d = x - 0.89920200597336175_rt;
  return 10.221641966530086_rt + d * (0.53304861653628599_rt + d * (-0.62132012319450913_rt + d * (-0.52062988801287269_rt + d * (0.035524748354990421_rt + d * (0.27041609890660756_rt + d * (-0.04820112612379307_rt))))));
}

// kp of a species at temperature T, K: 1/(cm bar) for a gas, 1/cm per unit
// soot volume fraction for soot; 0 for an unknown species
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp(int species, amrex::Real T) noexcept
{
  using namespace amrex::literals;
  amrex::Real const x = std::log(T * 1.0e-3_rt);
  switch (species) {
  case H2O:
    return std::exp(ln_kp_H2O(x));
  case CO2:
    return std::exp(ln_kp_CO2(x));
  case CO:
    return std::exp(ln_kp_CO(x));
  case CH4:
    return std::exp(ln_kp_CH4(x));
  case C2H4:
    return std::exp(ln_kp_C2H4(x));
  case C2H2:
    return std::exp(ln_kp_C2H2(x));
  case NH3:
    return std::exp(ln_kp_NH3(x));
  case NO:
    return std::exp(ln_kp_NO(x));
  case N2O:
    return std::exp(ln_kp_N2O(x));
  case OH:
    return std::exp(ln_kp_OH(x));
  case HCN:
    return std::exp(ln_kp_HCN(x));
  case CH3:
    return std::exp(ln_kp_CH3(x));
  case CH:
    return std::exp(ln_kp_CH(x));
  case NH:
    return std::exp(ln_kp_NH(x));
  case CN:
    return std::exp(ln_kp_CN(x));
  case HF:
    return std::exp(ln_kp_HF(x));
  case CH3F:
    return std::exp(ln_kp_CH3F(x));
  case HNO3:
    return std::exp(ln_kp_HNO3(x));
  case Soot:
    return std::exp(ln_kp_Soot(x));
  default:
    return 0.0_rt;
  }
}

} // namespace PeleRad::PlanckMeanFits
// clang-format on

#endif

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

// clang-format off
namespace PeleRad::PlanckMeanFits {

// The species with a fit
enum Species : int { H2O, CO2, CO, CH4, C2H4, C2H2, NH3, NO, N2O, OH, HCN, CH3, CH, NH, CN, HF, CH3F, HNO3, O2, H2, CH2O, H2O2, Soot, NumSpecies };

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
  "O2",
  "H2",
  "CH2O",
  "H2O2",
  "soot",
};

// H2O, 1/(cm bar): ExoMol POKAZATEL (natural abundance).
// Fit 250-5000 K, largest error 0.10%; held below, (T_max/T)^3 above.
//   O. L. Polyansky, A. A. Kyuberis, N. F. Zobov, J. Tennyson, S. N. Yurchenko, L. Lodi, ExoMol molecular line lists XXX: a complete high-accuracy line list for water, Mon. Not. R. Astron. Soc. 480, 2597-2608 (2018), doi:10.1093/mnras/sty1877
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_H2O(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 5000_rt) {
    amrex::Real const r = 5000_rt / T;
    return 0.00074308588028959728_rt * r * r * r;
  }
  if (T <= 410_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.79232769209132425_rt + d * (-0.0076284135947970967_rt + d * (5.1201973127612108e-05_rt + d * (-2.0774015804799836e-07_rt + d * (3.6659348179360304e-10_rt))));
  }
  if (T <= 670_rt) {
    amrex::Real const d = T - 410_rt;
    return 0.27189904585431313_rt + d * (-0.0012320361276254694_rt + d * (4.2489715754968935e-06_rt + d * (-1.04582429524617e-08_rt + d * (1.2042838572256225e-11_rt))));
  }
  if (T <= 1180_rt) {
    amrex::Real const d = T - 670_rt;
    return 0.11001893503676788_rt + d * (-0.0003069470209500837_rt + d * (5.7474872303670523e-07_rt + d * (-7.0243269992371715e-10_rt + d * (3.9116604458145306e-13_rt))));
  }
  if (T <= 1950_rt) {
    amrex::Real const d = T - 1180_rt;
    return 0.036252866296176134_rt + d * (-6.3635860033163077e-05_rt + d * (6.9417319042556852e-08_rt + d * (-5.0992450289639323e-11_rt + d * (1.8075026045313817e-14_rt))));
  }
  if (T <= 3140_rt) {
    amrex::Real const d = T - 1950_rt;
    return 0.011484967539362463_rt + d * (-1.481411944395819e-05_rt + d * (1.1249112894771684e-08_rt + d * (-5.3898861052300974e-12_rt + d * (1.2059345267852743e-15_rt))));
  }
  if (T <= 4670_rt) {
    amrex::Real const d = T - 3140_rt;
    return 0.003121526883390258_rt + d * (-2.901747621855117e-06_rt + d * (1.6283498037374793e-09_rt + d * (-5.9527203231509299e-13_rt + d * (1.0332490392731373e-16_rt))));
  }
  amrex::Real const d = T - 4670_rt;
  return 0.00092784558997091333_rt + d * (-6.6424398495053807e-07_rt + d * (5.4800339565617394e-10_rt + d * (-1.1924352022788218e-12_rt + d * (1.485409182373714e-15_rt))));
}

// CO2, 1/(cm bar): ExoMol UCL-4000 (12C-16O2).
// Fit 250-4000 K, largest error 0.10%; held below, (T_max/T)^4 above.
//   S. N. Yurchenko, T. M. Mellor, R. S. Freedman, J. Tennyson, ExoMol line lists - XXXIX. Ro-vibrational molecular line list for CO2, Mon. Not. R. Astron. Soc. 496, 5282-5291 (2020), doi:10.1093/mnras/staa1874
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_CO2(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 4000_rt) {
    amrex::Real const r = 4000_rt / T;
    return 0.0030526670762655831_rt * r * r * r * r;
  }
  if (T <= 430_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.29946975212724858_rt + d * (-0.0010162091430627371_rt + d * (3.3158248057186953e-06_rt + d * (2.461430981111932e-08_rt + d * (-9.1021036373627883e-11_rt))));
  }
  if (T <= 750_rt) {
    amrex::Real const d = T - 430_rt;
    return 0.27198524175610989_rt + d * (0.00052929920985000944_rt + d * (-2.7388548165460266e-08_rt + d * (-7.286897038293283e-09_rt + d * (1.1358278478740969e-11_rt))));
  }
  if (T <= 1340_rt) {
    amrex::Real const d = T - 750_rt;
    return 0.3188795415664184_rt + d * (-0.00028817041158687648_rt + d * (-5.3582901174681943e-07_rt + d * (1.2634994666422838e-09_rt + d * (-7.6841344015442291e-13_rt))));
  }
  if (T <= 2500_rt) {
    amrex::Real const d = T - 1340_rt;
    return 0.12872174618458862_rt + d * (-0.00022205237227747556_rt + d * (1.9608525955839724e-07_rt + d * (-9.7945426865168382e-11_rt + d * (2.1451660740671024e-14_rt))));
  }
  if (T <= 3610_rt) {
    amrex::Real const d = T - 2500_rt;
    return 0.020951915866788157_rt + d * (-2.9367311957145054e-05_rt + d * (2.19280631794538e-08_rt + d * (-1.0216854382366899e-11_rt + d * (2.2971972266877963e-15_rt))));
  }
  amrex::Real const d = T - 3610_rt;
  return 0.0048861865977201518_rt + d * (-6.1259998576760705e-06_rt + d * (4.9895183166260431e-09_rt + d * (-4.9880339717333349e-12_rt + d * (4.0026901161312166e-15_rt))));
}

// CO, 1/(cm bar): ExoMol Li2015 (natural abundance).
// Fit 250-5000 K, largest error 0.10%; held below, (T_max/T)^4 above.
//   G. Li, I. E. Gordon, L. S. Rothman, Y. Tan, S.-M. Hu, S. Kassi, A. Campargue, E. S. Medvedev, Rovibrational line lists for nine isotopologues of the CO molecule in the X 1Sigma+ ground electronic state, Astrophys. J. Suppl. Ser. 216, 15 (2015), doi:10.1088/0067-0049/216/1/15
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_CO(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 5000_rt) {
    amrex::Real const r = 5000_rt / T;
    return 0.00017973762134192658_rt * r * r * r * r;
  }
  if (T <= 400_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.0022198676149858616_rt + d * (6.2713898595811348e-05_rt + d * (6.672434708976982e-07_rt + d * (-9.6102801185827072e-10_rt + d * (-4.2812335340704045e-12_rt))));
  }
  if (T <= 700_rt) {
    amrex::Real const d = T - 400_rt;
    return 0.021229086482910966_rt + d * (0.00014755538115548085_rt + d * (-3.1271023307383104e-07_rt + d * (-4.3635711030860406e-10_rt + d * (1.2457418131308348e-12_rt))));
  }
  if (T <= 1220_rt) {
    amrex::Real const d = T - 700_rt;
    return 0.035660646560937877_rt + d * (-2.9804978177887581e-05_rt + d * (-9.0836644513544522e-08_rt + d * (2.1794642100494484e-10_rt + d * (-1.463522066626325e-13_rt))));
  }
  if (T <= 2330_rt) {
    amrex::Real const d = T - 1220_rt;
    return 0.015544128237939072_rt + d * (-2.8532756035573875e-05_rt + d * (2.6814769577650872e-08_rt + d * (-1.4047964581568158e-11_rt + d * (3.2012631872908111e-15_rt))));
  }
  if (T <= 3420_rt) {
    amrex::Real const d = T - 2330_rt;
    return 0.0025585577056695414_rt + d * (-3.5124985483056481e-06_rt + d * (2.8152975005889129e-09_rt + d * (-1.4341261128896035e-12_rt + d * (3.4501520715404836e-16_rt))));
  }
  if (T <= 4910_rt) {
    amrex::Real const d = T - 3420_rt;
    return 0.00070457146420575714_rt + d * (-7.1793099872923326e-07_rt + d * (4.2959364511870591e-10_rt + d * (-1.6309626434198683e-13_rt + d * (2.9064710453372741e-17_rt))));
  }
  amrex::Real const d = T - 4910_rt;
  return 0.00019233642711391822_rt + d * (-1.6592825711297806e-07_rt + d * (8.5827344046491893e-10_rt + d * (-1.0998532761507155e-11_rt + d * (5.1831319670008307e-14_rt))));
}

// CH4, 1/(cm bar): ExoMol MM (12C-1H4).
// Fit 250-2000 K, largest error 0.10%; held below, (T_max/T)^4 above.
//   S. N. Yurchenko, A. Owens, K. Kefala, J. Tennyson, ExoMol line lists - LVII: High accuracy ro-vibrational line list for methane (CH4), Mon. Not. R. Astron. Soc. 528, 3719-3729 (2024), doi:10.1093/mnras/stae148
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_CH4(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 2000_rt) {
    amrex::Real const r = 2000_rt / T;
    return 0.0062508075714235879_rt * r * r * r * r;
  }
  if (T <= 440_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.029438231232319183_rt + d * (0.00030807670065529546_rt + d * (-1.2392163792062008e-06_rt + d * (-1.6524449555373474e-10_rt + d * (6.4247348847726795e-12_rt))));
  }
  if (T <= 850_rt) {
    amrex::Real const d = T - 440_rt;
    return 0.05047645982166301_rt + d * (-1.8895530277824975e-05_rt + d * (-8.3122118969561199e-08_rt + d * (2.2829348314482797e-10_rt + d * (-2.4528728224878778e-13_rt))));
  }
  if (T <= 1740_rt) {
    amrex::Real const d = T - 850_rt;
    return 0.037559447001050052_rt + d * (-3.6987807549612958e-05_rt + d * (-4.8322275153857029e-09_rt + d * (2.063394227619481e-11_rt + d * (-8.0880167140398188e-15_rt))));
  }
  amrex::Real const d = T - 1740_rt;
  return 0.010284377580621142_rt + d * (-1.8689360312404462e-05_rt + d * (9.9104655719803572e-09_rt + d * (1.8645075854013856e-11_rt + d * (-3.7636474092384323e-14_rt))));
}

// C2H4, 1/(cm bar): ExoMol MaYTY (12C2-1H4).
// Fit 300-700 K (interpolated between its 5 samples), largest error 0.10%; held below, (T_max/T)^2 above.
//   B. P. Mant, A. Yachmenev, J. Tennyson, S. N. Yurchenko, ExoMol molecular line lists - XXVII: spectra of C2H4, Mon. Not. R. Astron. Soc. 478, 3220-3232 (2018), doi:10.1093/mnras/sty1239
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_C2H4(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 300_rt);
  if (T > 700_rt) {
    amrex::Real const r = 700_rt / T;
    return 0.079122348012673011_rt * r * r;
  }
  if (T <= 500_rt) {
    amrex::Real const d = T - 300_rt;
    return 0.26131386990892802_rt + d * (-0.00049768629026253211_rt + d * (1.8825386213387831e-07_rt + d * (-8.705826415438879e-09_rt + d * (3.1162470476897459e-11_rt))));
  }
  amrex::Real const d = T - 500_rt;
  return 0.14952010778130165_rt + d * (-0.00051280402299526547_rt + d * (1.16555352709634e-06_rt + d * (-2.7438679806676663e-09_rt + d * (4.6824047449451137e-12_rt))));
}

// C2H2, 1/(cm bar): ExoMol aCeTY (12C2-1H2).
// Fit 250-2200 K, largest error 0.10%; held below, (T_max/T)^3 above.
//   K. L. Chubb, J. Tennyson, S. N. Yurchenko, ExoMol molecular line lists - XXXVII: spectra of acetylene, Mon. Not. R. Astron. Soc. 493, 1531-1545 (2020), doi:10.1093/mnras/staa229
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_C2H2(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 2200_rt) {
    amrex::Real const r = 2200_rt / T;
    return 0.0065535958538651918_rt * r * r * r;
  }
  if (T <= 440_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.88714076389643515_rt + d * (-0.0025896768766625784_rt + d * (-1.3169141668392595e-05_rt + d * (1.0059953475953805e-07_rt + d * (-1.9103157780627239e-10_rt))));
  }
  if (T <= 830_rt) {
    amrex::Real const d = T - 440_rt;
    return 0.36075408950433174_rt + d * (-0.0018641600882200479_rt + d * (5.385487304178187e-06_rt + d * (-8.5697844213792199e-09_rt + d * (5.7861441563304995e-12_rt))));
  }
  if (T <= 1270_rt) {
    amrex::Real const d = T - 830_rt;
    return 0.078372263203875192_rt + d * (-0.00020855810586868374_rt + d * (4.1506340964324549e-07_rt + d * (-5.9811279901195714e-10_rt + d * (4.0123330014312535e-13_rt))));
  }
  if (T <= 2100_rt) {
    amrex::Real const d = T - 1270_rt;
    return 0.03105194133088459_rt + d * (-5.5590454466213673e-05_rt + d * (5.4668416180873341e-08_rt + d * (-3.5507053572700682e-11_rt + d * (1.1440106254243143e-14_rt))));
  }
  amrex::Real const d = T - 2100_rt;
  return 0.0076997467386368673_rt + d * (-1.3202638581863598e-05_rt + d * (3.6830197884950992e-08_rt + d * (-3.3371357758252149e-10_rt + d * (1.3952457214769559e-12_rt))));
}

// NH3, 1/(cm bar): ExoMol CoYuTe (14N-1H3).
// Fit 300-2000 K (interpolated between its 18 samples), largest error 0.10%; held below, (T_max/T)^3 above.
//   P. A. Coles, S. N. Yurchenko, J. Tennyson, ExoMol molecular line lists - XXXV. A rotation-vibration line list for hot ammonia, Mon. Not. R. Astron. Soc. 490, 4638-4647 (2019), doi:10.1093/mnras/stz2778
//   A. R. Al Derzi, T. Furtenbacher, J. Tennyson, S. N. Yurchenko, A. G. Csaszar, MARVEL analysis of the measured high-resolution spectra of 14NH3, J. Quant. Spectrosc. Radiat. Transf. 161, 117-130 (2015), doi:10.1016/j.jqsrt.2015.03.034
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_NH3(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 300_rt);
  if (T > 2000_rt) {
    amrex::Real const r = 2000_rt / T;
    return 0.0074367386303007162_rt * r * r * r;
  }
  if (T <= 510_rt) {
    amrex::Real const d = T - 300_rt;
    return 0.52441396926004169_rt + d * (-0.0015818312579240512_rt + d * (2.5700729375002591e-06_rt + d * (-1.3489601034952011e-08_rt + d * (3.6771015666990299e-11_rt))));
  }
  if (T <= 1030_rt) {
    amrex::Real const d = T - 510_rt;
    return 0.25215506543438121_rt + d * (-0.00097618932791535549_rt + d * (1.986807680640102e-06_rt + d * (-2.2467390783119064e-09_rt + d * (1.0997781248382067e-12_rt))));
  }
  if (T <= 1580_rt) {
    amrex::Real const d = T - 1030_rt;
    return 0.046271476780369664_rt + d * (-0.00011733047079460555_rt + d * (1.9381449718064113e-07_rt + d * (-2.1126555544387942e-10_rt + d * (1.0626663704010841e-13_rt))));
  }
  amrex::Real const d = T - 1580_rt;
  return 0.014943357909156532_rt + d * (-2.6286333596017962e-05_rt + d * (2.9457338399369863e-08_rt + d * (-3.1030380498864318e-11_rt + d * (2.0450107215574522e-14_rt))));
}

// NO, 1/(cm bar): ExoMol XABC (14N-16O).
// Fit 250-3500 K, largest error 0.10%; held below, (T_max/T)^2 above.
//   Q. Qu, S. N. Yurchenko, J. Tennyson, ExoMol molecular line lists - XLII. Rovibronic molecular line list for the low-lying states of NO, Mon. Not. R. Astron. Soc. 504, 5768-5777 (2021), doi:10.1093/mnras/stab1154
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_NO(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 3500_rt) {
    amrex::Real const r = 3500_rt / T;
    return 2625.1076706003214_rt * r * r;
  }
  if (T <= 440_rt) {
    amrex::Real const d = T - 250_rt;
    return 30822.241352133555_rt + d * (682.85445427132152_rt + d * (4.8900897709265756_rt + d * (-0.028846375300701155_rt + d * (3.8818825924031417e-05_rt))));
  }
  if (T <= 910_rt) {
    amrex::Real const d = T - 440_rt;
    return 189828.62233908178_rt + d * (505.23471939458_rt + d * (-3.2322257791541484_rt + d * (0.0056297880895736889_rt + d * (-3.5288059004900189e-06_rt))));
  }
  if (T <= 1570_rt) {
    amrex::Real const d = T - 910_rt;
    return 125597.28361010175_rt + d * (-259.05095194992697_rt + d * (0.24372485417546449_rt + d * (-9.6481973040300894e-05_rt + d * (8.2388005301818701e-10_rt))));
  }
  if (T <= 2520_rt) {
    amrex::Real const d = T - 1570_rt;
    return 33208.349545804813_rt + d * (-60.428667738320243_rt + d * (0.06111441359197968_rt + d * (-3.6993161516380704e-05_rt + d * (1.0144468732862096e-08_rt))));
  }
  amrex::Real const d = T - 2520_rt;
  return 7502.5947919010869_rt + d * (-10.010467305642809_rt + d * (0.0081323035126031479_rt + d * (-4.4605774936093391e-06_rt + d * (1.4319297373516066e-09_rt))));
}

// N2O, 1/(cm bar): ExoMol TYM (natural abundance).
// Fit 250-2000 K, largest error 0.10%; held below, (T_max/T)^4 above.
//   S. N. Yurchenko, T. M. Mellor, J. Tennyson, ExoMol line lists - LIX. High-temperature line list for N2O, Mon. Not. R. Astron. Soc. 534, 1364-1375 (2024), doi:10.1093/mnras/stae2201
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_N2O(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 2000_rt) {
    amrex::Real const r = 2000_rt / T;
    return 0.023189659108260048_rt * r * r * r * r;
  }
  if (T <= 540_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.11773371778319394_rt + d * (0.00061175766502939754_rt + d * (1.5643342540752686e-06_rt + d * (-9.3875439096125481e-09_rt + d * (9.3044733204354842e-12_rt))));
  }
  if (T <= 1060_rt) {
    amrex::Real const d = T - 540_rt;
    return 0.26355991494341818_rt + d * (7.5450311534186825e-05_rt + d * (-1.6872151430293873e-06_rt + d * (2.9813332624918594e-09_rt + d * (-1.7851491511320458e-12_rt))));
  }
  if (T <= 1940_rt) {
    amrex::Real const d = T - 1060_rt;
    return 0.13524715868046949_rt + d * (-0.00025590697046014944_rt + d * (2.2950141183159685e-07_rt + d * (-1.1093188984613865e-10_rt + d * (2.2806850745638334e-14_rt))));
  }
  amrex::Real const d = T - 1940_rt;
  return 0.025855103729070655_rt + d * (-4.5512198123158911e-05_rt + d * (-3.9677327930619337e-08_rt + d * (1.6636149690705629e-09_rt + d * (-1.1667838440592898e-11_rt))));
}

// OH, 1/(cm bar): ExoMol MYTHOS (16O-1H).
// Fit 250-5000 K, largest error 0.10%; held below, held above.
//   G. B. Mitev, C. A. Bowesman, J. Zhang, S. N. Yurchenko, J. Tennyson, ExoMol line lists - LXI. A trihybrid line list for rovibronic transitions of the hydroxyl radical (OH), Mon. Not. R. Astron. Soc. 536, 3401-3420 (2025), doi:10.1093/mnras/stae2803
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_OH(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 5000_rt) {
    return 0.0049698041643993695_rt;
  }
  if (T <= 400_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.56139337339953166_rt + d * (-0.0061374804563884972_rt + d * (4.0602104601656481e-05_rt + d * (-1.6483262084649757e-07_rt + d * (3.0055260709280224e-10_rt))));
  }
  if (T <= 620_rt) {
    amrex::Real const d = T - 400_rt;
    return 0.15016332046232972_rt + d * (-0.001050175748267124_rt + d * (4.5728946535772511e-06_rt + d * (-1.246047809328804e-08_rt + d * (1.5514254004998387e-11_rt))));
  }
  if (T <= 950_rt) {
    amrex::Real const d = T - 620_rt;
    return 0.04411665720131934_rt + d * (-0.00019195494274698994_rt + d * (5.620486750400358e-07_rt + d * (-1.0479475852102749e-09_rt + d * (8.8675650282197528e-13_rt))));
  }
  if (T <= 1470_rt) {
    amrex::Real const d = T - 950_rt;
    return 0.014834766022802308_rt + d * (-3.7123726606532642e-05_rt + d * (6.4481233613852657e-08_rt + d * (-7.6635235843956613e-11_rt + d * (4.2464120167131731e-14_rt))));
  }
  if (T <= 2350_rt) {
    amrex::Real const d = T - 1470_rt;
    return 0.0052954399194432723_rt + d * (-8.6389355891104173e-06_rt + d * (8.6921210740373978e-09_rt + d * (-5.7334050496985438e-12_rt + d * (1.8040451722544078e-15_rt))));
  }
  if (T <= 3500_rt) {
    amrex::Real const d = T - 2350_rt;
    return 0.0015990776737638689_rt + d * (-1.7987572226789535e-06_rt + d * (1.3783402129893163e-09_rt + d * (-3.8526487649866836e-13_rt + d * (1.7271435449477234e-16_rt))));
  }
  amrex::Real const d = T - 3500_rt;
  return 0.0010695005657926032_rt + d * (8.5325786444339495e-07_rt + d * (1.3168850734217936e-09_rt + d * (3.4979576000139856e-14_rt + d * (-9.0988776742288166e-17_rt))));
}

// HCN, 1/(cm bar): ExoMol Harris (1H-12C-14N).
// Fit 250-4000 K, largest error 0.10%; held below, (T_max/T)^4 above.
//   G. J. Harris, J. Tennyson, B. M. Kaminsky, Ya. V. Pavlenko, H. R. A. Jones, Improved HCN/HNC linelist, model atmospheres and synthetic spectra for WZ Cas, Mon. Not. R. Astron. Soc. 367, 400-406 (2006), doi:10.1111/j.1365-2966.2005.09960.x
//   R. J. Barber, J. K. Strange, C. Hill, O. L. Polyansky, G. Ch. Mellau, S. N. Yurchenko, J. Tennyson, ExoMol line lists - III. An improved hot rotation-vibration line list for HCN and HNC, Mon. Not. R. Astron. Soc. 437, 1828-1835 (2014), doi:10.1093/mnras/stt2011
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_HCN(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 4000_rt) {
    amrex::Real const r = 4000_rt / T;
    return 0.00091853767606784209_rt * r * r * r * r;
  }
  if (T <= 440_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.37911690358689981_rt + d * (-0.0013511156849364367_rt + d * (-2.8092339224574907e-06_rt + d * (3.1668352826350523e-08_rt + d * (-6.4455769396973602e-11_rt))));
  }
  if (T <= 830_rt) {
    amrex::Real const d = T - 440_rt;
    return 0.15420540764836968_rt + d * (-0.00072646919405900529_rt + d * (2.1664137467623316e-06_rt + d * (-3.613628999695211e-09_rt + d * (2.5364243185902961e-12_rt))));
  }
  if (T <= 1320_rt) {
    amrex::Real const d = T - 830_rt;
    return 0.044715774335226582_rt + d * (-8.7977078089341622e-05_rt + d * (1.3994054225338152e-07_rt + d * (-1.8667020089754432e-10_rt + d * (1.2083428934116253e-13_rt))));
  }
  if (T <= 2460_rt) {
    amrex::Real const d = T - 1320_rt;
    return 0.020211024121373131_rt + d * (-2.9376531980382348e-05_rt + d * (2.417341894445757e-08_rt + d * (-1.230088601581552e-11_rt + d * (2.859055978180749e-15_rt))));
  }
  if (T <= 3860_rt) {
    amrex::Real const d = T - 2460_rt;
    return 0.0047420806948960392_rt + d * (-5.4269922156249283e-06_rt + d * (3.2486109186863073e-09_rt + d * (-1.1843953928700847e-12_rt + d * (2.0664212001918673e-16_rt))));
  }
  amrex::Real const d = T - 3860_rt;
  return 0.001055424403876497_rt + d * (-1.1202016797784298e-06_rt + d * (2.252531332203111e-09_rt + d * (-1.5353744929610039e-11_rt + d * (4.6653918513104381e-14_rt))));
}

// CH3, 1/(cm bar): ExoMol AYYJ (12C-1H3).
// Fit 250-2000 K, largest error 0.10%; held below, (T_max/T)^3 above.
//   A. Y. Adam, A. Yachmenev, S. N. Yurchenko, P. Jensen, Variationally computed IR line list for the methyl radical CH3, J. Phys. Chem. A 123, 4755-4763 (2019), doi:10.1021/acs.jpca.9b02919
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_CH3(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 2000_rt) {
    amrex::Real const r = 2000_rt / T;
    return 0.00309829290792424_rt * r * r * r;
  }
  if (T <= 440_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.35188713815784295_rt + d * (-0.0019168618125421763_rt + d * (2.8362854959957375e-06_rt + d * (9.8203123723272615e-09_rt + d * (-3.2061600530127417e-11_rt))));
  }
  if (T <= 770_rt) {
    amrex::Real const d = T - 440_rt;
    return 0.11564782431520088_rt + d * (-0.00062950807666662756_rt + d * (2.0090509435150977e-06_rt + d * (-3.7083621774061092e-09_rt + d * (3.0051471293014744e-12_rt))));
  }
  if (T <= 1190_rt) {
    amrex::Real const d = T - 770_rt;
    return 0.029067066081847906_rt + d * (-8.6267366753571339e-05_rt + d * (1.9731507591527887e-07_rt + d * (-3.0296776109062501e-10_rt + d * (2.0869278129058171e-13_rt))));
  }
  if (T <= 1910_rt) {
    amrex::Real const d = T - 1190_rt;
    return 0.011688760880828687_rt + d * (-1.9681711601402779e-05_rt + d * (1.9841442591032437e-08_rt + d * (-1.6192522807594904e-11_rt + d * (6.9132703014872935e-15_rt))));
  }
  amrex::Real const d = T - 1910_rt;
  return 0.0036177679198331793_rt + d * (-6.5375081498184781e-06_rt + d * (1.8732730820968185e-08_rt + d * (-1.9572826118895031e-10_rt + d * (9.122314331904644e-13_rt))));
}

// CH, 1/(cm bar): ExoMol MoLLIST (12C-1H).
// Fit 250-5000 K, largest error 0.10%; held below, held above.
//   P. F. Bernath, MoLLIST: Molecular line lists, intensities and spectra, J. Quant. Spectrosc. Radiat. Transf. 240, 106687 (2020), doi:10.1016/j.jqsrt.2019.106687
//   T. Masseron et al., CH in stellar atmospheres: an extensive linelist, Astron. Astrophys. 571, A47 (2014), doi:10.1051/0004-6361/201423956
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_CH(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 5000_rt) {
    return 0.39238179775997512_rt;
  }
  if (T <= 440_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.00032540354269154967_rt + d * (1.4154374258190657e-05_rt + d * (2.1403219951926029e-07_rt + d * (2.239736729684235e-09_rt + d * (-6.6720016378011644e-12_rt))));
  }
  if (T <= 780_rt) {
    amrex::Real const d = T - 440_rt;
    return 0.017408632028898384_rt + d * (0.00015926774038864749_rt + d * (8.8522413598545753e-08_rt + d * (-1.3844554404336473e-09_rt + d * (1.747980810129842e-12_rt))));
  }
  if (T <= 1280_rt) {
    amrex::Real const d = T - 780_rt;
    return 0.050737114981083076_rt + d * (7.5231060828043229e-06_rt + d * (-1.9350712666270722e-07_rt + d * (3.0874638664182408e-10_rt + d * (-1.8180564466838951e-13_rt))));
  }
  if (T <= 2120_rt) {
    amrex::Real const d = T - 1280_rt;
    return 0.0333523318952621_rt + d * (-4.4186780887323777e-05_rt + d * (2.4291990241393921e-08_rt + d * (-5.5221755102318118e-12_rt + d * (8.4366055921233063e-15_rt))));
  }
  if (T <= 3610_rt) {
    amrex::Real const d = T - 2120_rt;
    return 0.014303193050555277_rt + d * (5.8372294494297534e-06_rt + d * (4.4550974763942884e-08_rt + d * (4.3931675690035076e-11_rt + d * (-1.826096208477092e-14_rt))));
  }
  amrex::Real const d = T - 3610_rt;
  return 0.17722659308245078_rt + d * (0.00019440121793306666_rt + d * (8.3304306755943727e-09_rt + d * (-3.6174016097895308e-11_rt + d * (6.9627214302515853e-15_rt))));
}

// NH, 1/(cm bar): ExoMol kNigHt (14N-1H).
// Fit 250-5000 K, largest error 0.10%; held below, held above.
//   A. N. Perri, L. K. McKemmish, Full spectroscopic model and trihybrid experimental-perturbative-variational line list for NH, Mon. Not. R. Astron. Soc. 531, 3023-3033 (2024), doi:10.1093/mnras/stae1340
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_NH(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 5000_rt) {
    return 0.052922571032185298_rt;
  }
  if (T <= 400_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.35357033813774014_rt + d * (-0.0037996654341026182_rt + d * (2.4767171235444496e-05_rt + d * (-9.9277962728134554e-08_rt + d * (1.7998740416579025e-10_rt))));
  }
  if (T <= 630_rt) {
    amrex::Real const d = T - 400_rt;
    return 0.096937374971325707_rt + d * (-0.00065484735924041884_rt + d * (2.9158026819694906e-06_rt + d * (-7.7680878154408716e-09_rt + d * (9.2621201547005877e-12_rt))));
  }
  if (T <= 980_rt) {
    amrex::Real const d = T - 630_rt;
    return 0.031973329433862011_rt + d * (-9.9456988020172219e-05_rt + d * (3.0250922746998055e-07_rt + d * (-6.1616425527250183e-10_rt + d * (5.3924223886256813e-13_rt))));
  }
  if (T <= 1730_rt) {
    amrex::Real const d = T - 980_rt;
    return 0.015894725393997246_rt + d * (-2.2764507550213566e-05_rt + d * (2.0753625827670341e-08_rt + d * (-1.5064919540844205e-11_rt + d * (5.955048391011023e-15_rt))));
  }
  if (T <= 2880_rt) {
    amrex::Real const d = T - 1730_rt;
    return 0.0060239608580763219_rt + d * (-7.2306982592304673e-06_rt + d * (5.1951033840007134e-09_rt + d * (-2.4476210802333846e-12_rt + d * (1.5348109645562514e-15_rt))));
  }
  if (T <= 4620_rt) {
    amrex::Real const d = T - 2880_rt;
    return 0.0035410503444796913_rt + d * (4.202698708782636e-06_rt + d * (8.368952858993825e-09_rt + d * (3.3149873224948313e-12_rt + d * (-1.4578200575030668e-15_rt))));
  }
  amrex::Real const d = T - 4620_rt;
  return 0.040292114520192587_rt + d * (3.4522444353975137e-05_rt + d * (-1.0512145369237208e-08_rt + d * (3.7172177743184049e-11_rt + d * (-4.8429948373822268e-14_rt))));
}

// CN, 1/(cm bar): ExoMol KTPSYT (12C-14N).
// Fit 250-5000 K, largest error 0.10%; held below, held above.
//   S. V. Kozlov, V. A. Terashkevich, E. A. Pazyuk, A. V. Stolyarov, S. N. Yurchenko, J. Tennyson, An upgraded line list for radiative transitions between the B 2Sigma+, A 2Pi, and X 2Sigma+ states of the CN radical, Astrophys. J. Suppl. Ser. 275, 29 (2024), doi:10.3847/1538-4365/ad8b40
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_CN(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 5000_rt) {
    return 0.71522532439090925_rt;
  }
  if (T <= 510_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.0062440002117862652_rt + d * (-2.7990219375496635e-05_rt + d * (6.9489786081856976e-07_rt + d * (-2.672419021805011e-09_rt + d * (3.2287649021127918e-12_rt))));
  }
  if (T <= 930_rt) {
    amrex::Real const d = T - 510_rt;
    return 0.013725882537326536_rt + d * (1.6455845366319834e-05_rt + d * (-1.3154162515256709e-07_rt + d * (1.7274664539920416e-10_rt + d * (3.494079572149331e-13_rt))));
  }
  if (T <= 1500_rt) {
    amrex::Real const d = T - 930_rt;
    return 0.021104361806943056_rt + d * (9.8053985520995315e-05_rt + d * (4.417882212154938e-07_rt + d * (4.9687930465276597e-10_rt + d * (-6.3818260905724865e-13_rt))));
  }
  if (T <= 2620_rt) {
    amrex::Real const d = T - 1500_rt;
    return 0.24518413309947473_rt + d * (0.00063023343679816817_rt + d * (1.0529308842259125e-07_rt + d * (-4.8023438434256646e-10_rt + d * (1.8690559557147328e-13_rt))));
  }
  if (T <= 4560_rt) {
    amrex::Real const d = T - 2620_rt;
    return 0.70253007242913168_rt + d * (8.2393161777244225e-05_rt + d * (-1.7596178177114689e-07_rt + d * (1.1488511091117589e-10_rt + d * (-2.349498441410384e-14_rt))));
  }
  amrex::Real const d = T - 4560_rt;
  return 0.706144302682291_rt + d * (4.0108766849801056e-05_rt + d * (-1.4427790533714173e-07_rt + d * (4.2034149458813468e-10_rt + d * (-4.3864946647629279e-13_rt))));
}

// HF, 1/(cm bar): ExoMol Coxon-Hajig (1H-19F).
// Fit 250-5000 K, largest error 0.10%; held below, (T_max/T)^3 above.
//   J. A. Coxon, P. G. Hajigeorgiou, Improved direct potential fit analyses for the ground electronic states of the hydrogen halides: HF/DF/TF, HCl/DCl/TCl, HBr/DBr/TBr and HI/DI/TI, J. Quant. Spectrosc. Radiat. Transf. 151, 133-154 (2015), doi:10.1016/j.jqsrt.2014.08.028
//   G. Li, I. E. Gordon, R. J. Le Roy, P. G. Hajigeorgiou, J. A. Coxon, P. F. Bernath, L. S. Rothman, Reference spectroscopic data for hydrogen halides. Part I: Construction and validation of the ro-vibrational dipole moment functions, J. Quant. Spectrosc. Radiat. Transf. 121, 78-90 (2013), doi:10.1016/j.jqsrt.2013.02.005
//   W. Somogyi, S. N. Yurchenko, A. Yachmenev, Calculation of electric quadrupole linestrengths for diatomic molecules: Application to the H2, CO, HF, and O2 molecules, J. Chem. Phys. 155, 214303 (2021), doi:10.1063/5.0063256
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_HF(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 5000_rt) {
    amrex::Real const r = 5000_rt / T;
    return 0.00074793398211548518_rt * r * r * r;
  }
  if (T <= 400_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.75930206387278409_rt + d * (-0.008039536005376012_rt + d * (5.1839821791610933e-05_rt + d * (-2.0696654841351424e-07_rt + d * (3.7419248027660983e-10_rt))));
  }
  if (T <= 630_rt) {
    amrex::Real const d = T - 400_rt;
    return 0.21069049562205144_rt + d * (-0.001433828321174814_rt + d * (6.1461567590782744e-06_rt + d * (-1.595038530390808e-08_rt + d * (1.891742974431616e-11_rt))));
  }
  if (T <= 990_rt) {
    amrex::Real const d = T - 630_rt;
    return 0.064912060885227107_rt + d * (-0.00022513120287463481_rt + d * (7.4626840368598414e-07_rt + d * (-1.4569641595887976e-09_rt + d * (1.1894238957718952e-12_rt))));
  }
  if (T <= 1620_rt) {
    amrex::Real const d = T - 990_rt;
    return 0.032582847199495252_rt + d * (-3.4724130844313305e-05_rt + d * (3.0659007244529487e-08_rt + d * (-3.9558989249726216e-11_rt + d * (2.5226626590727582e-14_rt))));
  }
  if (T <= 3670_rt) {
    amrex::Real const d = T - 1620_rt;
    return 0.016957538806458276_rt + d * (-1.8869440081253691e-05_rt + d * (1.013767426046795e-08_rt + d * (-2.8989300474049681e-12_rt + d * (3.5069974835513519e-16_rt))));
  }
  amrex::Real const d = T - 3670_rt;
  return 0.0020978284424285117_rt + d * (-1.8234257764656999e-06_rt + d * (9.478388687185703e-10_rt + d * (-3.3813067416411716e-13_rt + d * (6.204152606715193e-17_rt))));
}

// CH3F, 1/(cm bar): ExoMol OYKYT (12C-1H3-19F).
// Fit 250-500 K, largest error 0.03%; held below, (T_max/T)^1 above.
//   A. Owens, A. Yachmenev, J. Kupper, S. N. Yurchenko, W. Thiel, The rotation-vibration spectrum of methyl fluoride from first principles, Phys. Chem. Chem. Phys. 21, 3496-3505 (2019), doi:10.1039/C8CP01721B
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_CH3F(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 500_rt) {
    amrex::Real const r = 500_rt / T;
    return 0.18604977189430297_rt * r;
  }
  amrex::Real const d = T - 250_rt;
  return 0.24896869980566655_rt + d * (0.0010959300280226022_rt + d * (-1.2474047254156821e-05_rt + d * (3.9747912506397097e-08_rt + d * (-4.5653661297834896e-11_rt))));
}

// HNO3, 1/(cm bar): ExoMol AIJS (1H-14N-16O3).
// Fit 250-500 K, largest error 0.06%; held below, (T_max/T)^2 above.
//   A. I. Pavlyuchko, S. N. Yurchenko, J. Tennyson, ExoMol molecular line lists - XI. The spectrum of nitric acid, Mon. Not. R. Astron. Soc. 452, 1702-1706 (2015), doi:10.1093/mnras/stv1376
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_HNO3(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 500_rt) {
    amrex::Real const r = 500_rt / T;
    return 0.70079480867326638_rt * r * r;
  }
  amrex::Real const d = T - 250_rt;
  return 1.245771939457168_rt + d * (-0.0010904689779168604_rt + d * (-5.9571958537256679e-06_rt + d * (-4.8666281513780176e-10_rt + d * (2.7537654026162135e-11_rt))));
}

// O2, 1/(cm bar): ExoMol SWYT (natural abundance).
// Fit 250-5000 K, largest error 0.10%; held below, (T_max/T)^1 above.
//   W. Somogyi, S. N. Yurchenko, J. Tennyson, ExoMol line lists - LXVII: empirical magnetic dipole and electric quadrupole spectra of the infrared bands of oxygen (O2), Mon. Not. R. Astron. Soc. 550, stag1279 (2026), doi:10.1093/mnras/stag1279
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_O2(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 5000_rt) {
    amrex::Real const r = 5000_rt / T;
    return 1.7811506238222434e-08_rt * r;
  }
  if (T <= 370_rt) {
    amrex::Real const d = T - 250_rt;
    return 1.7595180009770632e-08_rt + d * (-2.6630021451802918e-10_rt + d * (2.2889482066706943e-12_rt + d * (-1.168993974182943e-14_rt + d * (2.6484090147006033e-17_rt))));
  }
  if (T <= 520_rt) {
    amrex::Real const d = T - 370_rt;
    return 3.8915335026670433e-09_rt + d * (-3.9995263584870773e-11_rt + d * (2.4424620119058964e-13_rt + d * (-9.3408981747474895e-16_rt + d * (1.6480663885484129e-18_rt))));
  }
  if (T <= 740_rt) {
    amrex::Real const d = T - 520_rt;
    return 1.069563966950051e-09_rt + d * (-7.6488155776909037e-12_rt + d * (3.26663238435454e-14_rt + d * (-8.7023740587809423e-17_rt + d * (1.072510750027707e-19_rt))));
  }
  if (T <= 1120_rt) {
    amrex::Real const d = T - 740_rt;
    return 2.9248790236514537e-10_rt + d * (-1.3745293243656349e-12_rt + d * (4.4526398835496939e-15_rt + d * (-7.311738013054028e-18_rt + d * (9.3550779717141128e-21_rt))));
  }
  if (T <= 1590_rt) {
    amrex::Real const d = T - 1120_rt;
    return 2.0698436865476012e-10_rt + d * (8.8559285283181213e-13_rt + d * (3.7272253494696927e-15_rt + d * (7.4048262396571345e-18_rt + d * (-2.364669975520809e-21_rt))));
  }
  if (T <= 2530_rt) {
    amrex::Real const d = T - 1590_rt;
    return 2.0999600123552964e-09_rt + d * (8.1179874035275827e-12_rt + d * (1.1529457322559592e-14_rt + d * (-4.9849325201379833e-18_rt + d * (-8.7981371701604866e-22_rt))));
  }
  if (T <= 4280_rt) {
    amrex::Real const d = T - 2530_rt;
    return 1.5090977825024578e-08_rt + d * (1.4412765451254586e-11_rt + d * (-6.7545639330814705e-15_rt + d * (-5.1357166248577918e-19_rt + d * (4.7953876749526953e-22_rt))));
  }
  amrex::Real const d = T - 4280_rt;
  return 2.137259133460206e-08_rt + d * (-4.3703101346971933e-12_rt + d * (-3.5349747390162413e-16_rt + d * (-1.7090648744974384e-18_rt + d * (1.5133531166847587e-21_rt))));
}

// H2, 1/(cm bar): ExoMol RACPPK (natural abundance).
// Fit 250-5000 K, largest error 0.10%; held below, (T_max/T)^3 above.
//   E. Roueff, H. Abgrall, P. Czachorowski, K. Pachucki, M. Puchalski, J. Komasa, The full infrared spectrum of molecular hydrogen, Astron. Astrophys. 630, A58 (2019), doi:10.1051/0004-6361/201936249
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
//   S. N. Yurchenko, A. F. Al-Refaie, J. Tennyson, ExoCross: a general program for generating spectra from molecular line lists, Astron. Astrophys. 614, A131 (2018), doi:10.1051/0004-6361/201732531
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_H2(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 5000_rt) {
    amrex::Real const r = 5000_rt / T;
    return 8.6010688673733251e-14_rt * r * r * r;
  }
  if (T <= 410_rt) {
    amrex::Real const d = T - 250_rt;
    return 8.5618676638771341e-11_rt + d * (-8.5798292864733166e-13_rt + d * (5.2185235320282004e-15_rt + d * (-1.9605350786104809e-17_rt + d * (3.3286320364046012e-20_rt))));
  }
  if (T <= 650_rt) {
    amrex::Real const d = T - 410_rt;
    return 2.3446616569016101e-11_rt + d * (-1.5156641648609505e-13_rt + d * (6.1233268456496889e-16_rt + d * (-1.5289054690194713e-18_rt + d * (1.7414261107292064e-21_rt))));
  }
  if (T <= 1010_rt) {
    amrex::Real const d = T - 650_rt;
    return 6.983083932703262e-12_rt + d * (-2.6364558762513516e-14_rt + d * (7.422851093024689e-17_rt + d * (-1.3188705098988916e-19_rt + d * (1.0436428268861205e-22_rt))));
  }
  if (T <= 1610_rt) {
    amrex::Real const d = T - 1010_rt;
    return 2.7114547340972831e-12_rt + d * (-4.9229105147981361e-15_rt + d * (7.2107089808407595e-18_rt + d * (-7.8751847074154201e-21_rt + d * (4.0129552362759136e-24_rt))));
  }
  if (T <= 2850_rt) {
    amrex::Real const d = T - 1610_rt;
    return 1.1726027601407026e-12_rt + d * (-1.3583569455127054e-15_rt + d * (9.691119488545915e-19_rt + d * (-4.5037390136983564e-22_rt + d * (9.8924224651663758e-26_rt))));
  }
  if (T <= 4560_rt) {
    amrex::Real const d = T - 2850_rt;
    return 3.5353100405720083e-13_rt + d * (-2.8761029387126478e-16_rt + d * (1.449860535082759e-19_rt + d * (-4.7946926320116563e-23_rt + d * (7.5180424439590371e-27_rt))));
  }
  amrex::Real const d = T - 4560_rt;
  return 1.1020834767959521e-13_rt + d * (-6.6328540018541092e-17_rt + d * (4.2410421154336897e-20_rt + d * (-6.3139532830313657e-23_rt + d * (5.7488362929710049e-26_rt))));
}

// CH2O, 1/(cm bar): ExoMol AYTY (1H2-12C-16O).
// Fit 250-3000 K, largest error 0.10%; held below, (T_max/T)^4 above.
//   A. F. Al-Refaie, A. Yachmenev, J. Tennyson, S. N. Yurchenko, ExoMol line lists - VIII. A variationally computed line list for hot formaldehyde, Mon. Not. R. Astron. Soc. 448, 1704-1714 (2015), doi:10.1093/mnras/stv091
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_CH2O(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 3000_rt) {
    amrex::Real const r = 3000_rt / T;
    return 0.0017837694305036997_rt * r * r * r * r;
  }
  if (T <= 480_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.05113624090036497_rt + d * (0.00051741791533498039_rt + d * (8.3084630750866372e-07_rt + d * (-1.0223609617836033e-08_rt + d * (1.837444078005373e-11_rt))));
  }
  if (T <= 1120_rt) {
    amrex::Real const d = T - 480_rt;
    return 0.14112269169771793_rt + d * (0.00014543092394412807_rt + d * (-9.0416325910426582e-07_rt + d * (1.1798873270269878e-09_rt + d * (-5.5112693960055917e-13_rt))));
  }
  if (T <= 1930_rt) {
    amrex::Real const d = T - 1120_rt;
    return 0.080689838458039981_rt + d * (-0.00013490839931957241_rt + d * (7.4849469409622412e-08_rt + d * (2.3328646108493587e-12_rt + d * (-1.2521135886591271e-14_rt))));
  }
  if (T <= 2940_rt) {
    amrex::Real const d = T - 1930_rt;
    return 0.016372613359362173_rt + d * (-3.483668779165687e-05_rt + d * (3.5069420266394551e-08_rt + d * (-1.9068562239365592e-11_rt + d * (4.5050863508376502e-15_rt))));
  }
  amrex::Real const d = T - 2940_rt;
  return 0.0020035264818351328_rt + d * (-4.1705163066357624e-06_rt + d * (1.9465601239854398e-08_rt + d * (-3.1078184641479973e-10_rt + d * (2.123969246051975e-12_rt))));
}

// H2O2, 1/(cm bar): ExoMol APTY (1H2-16O2).
// Fit 250-1500 K, largest error 0.10%; held below, (T_max/T)^3 above.
//   A. F. Al-Refaie, O. L. Polyansky, R. I. Ovsyannikov, J. Tennyson, S. N. Yurchenko, ExoMol line lists - XV. A new hot line list for hydrogen peroxide, Mon. Not. R. Astron. Soc. 461, 1012-1022 (2016), doi:10.1093/mnras/stw1295
//   J. Tennyson et al., The ExoMol database: molecular line lists for exoplanet and other hot atmospheres, J. Mol. Spectrosc. 327, 73-94 (2016), doi:10.1016/j.jms.2016.05.002
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_H2O2(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 1500_rt) {
    amrex::Real const r = 1500_rt / T;
    return 0.016698664541364774_rt * r * r * r;
  }
  if (T <= 420_rt) {
    amrex::Real const d = T - 250_rt;
    return 0.96121123269936726_rt + d * (-0.0080668301963742733_rt + d * (5.085550685372643e-05_rt + d * (-2.046227156417405e-07_rt + d * (3.5677102848510224e-10_rt))));
  }
  if (T <= 730_rt) {
    amrex::Real const d = T - 420_rt;
    return 0.35224157614160589_rt + d * (-0.0015641275276439221_rt + d * (4.32168520116562e-06_rt + d * (-7.7924543087760608e-09_rt + d * (6.7053685574000011e-12_rt))));
  }
  if (T <= 1210_rt) {
    amrex::Real const d = T - 730_rt;
    return 0.1124564708462446_rt + d * (-0.00033962653332947958_rt + d * (6.4861610056740173e-07_rt + d * (-8.3844266560968426e-10_rt + d * (5.020806430643755e-13_rt))));
  }
  amrex::Real const d = T - 1210_rt;
  return 0.032804362333049744_rt + d * (-7.8163004147005795e-05_rt + d * (1.0681351965974285e-07_rt + d * (-1.3614216549150378e-10_rt + d * (1.270962576026533e-13_rt))));
}

// soot, 1/cm per unit soot volume fraction: Rayleigh-limit absorption, kappa_lambda = 6 pi fv E(m) / lambda, E(m) = -Im((m^2 - 1)/(m^2 + 2)); m from Chang and Charalampopoulos (1990), 200 to 15000 1/cm.
// Fit 250-4000 K, largest error 0.10%; held below, held above.
//   H. Chang, T. T. Charalampopoulos, Determination of the wavelength dependence of refractive indices of flame soot, Proc. R. Soc. Lond. A 430, 577-591 (1990), doi:10.1098/rspa.1990.0107
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp_Soot(amrex::Real T) noexcept
{
  using namespace amrex::literals;
  T = amrex::max(T, 250_rt);
  if (T > 4000_rt) {
    return 29207.561980922848_rt;
  }
  if (T <= 930_rt) {
    amrex::Real const d = T - 250_rt;
    return 2319.2152481678172_rt + d * (14.890546195264623_rt + d * (0.0069541314754374365_rt + d * (-1.6526369761039503e-05_rt + d * (9.5722660821571419e-09_rt))));
  }
  if (T <= 2750_rt) {
    amrex::Real const d = T - 930_rt;
    return 12510.639761233346_rt + d * (12.937273707079509_rt + d * (-0.0023460428877629912_rt + d * (6.8403241690457697e-07_rt + d * (-3.1908387547683906e-10_rt))));
  }
  amrex::Real const d = T - 2750_rt;
  return 28908.195095557014_rt + d * (4.2254782732434011_rt + d * (-0.0043543502773464799_rt + d * (1.2036054842249891e-06_rt + d * (-2.169244095330199e-10_rt))));
}

// kp of a species at temperature T, K: 1/(cm bar) for a gas, 1/cm per unit
// soot volume fraction for soot; 0 for an unknown species
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
kp(int species, amrex::Real T) noexcept
{
  using namespace amrex::literals;
  switch (species) {
  case H2O:
    return kp_H2O(T);
  case CO2:
    return kp_CO2(T);
  case CO:
    return kp_CO(T);
  case CH4:
    return kp_CH4(T);
  case C2H4:
    return kp_C2H4(T);
  case C2H2:
    return kp_C2H2(T);
  case NH3:
    return kp_NH3(T);
  case NO:
    return kp_NO(T);
  case N2O:
    return kp_N2O(T);
  case OH:
    return kp_OH(T);
  case HCN:
    return kp_HCN(T);
  case CH3:
    return kp_CH3(T);
  case CH:
    return kp_CH(T);
  case NH:
    return kp_NH(T);
  case CN:
    return kp_CN(T);
  case HF:
    return kp_HF(T);
  case CH3F:
    return kp_CH3F(T);
  case HNO3:
    return kp_HNO3(T);
  case O2:
    return kp_O2(T);
  case H2:
    return kp_H2(T);
  case CH2O:
    return kp_CH2O(T);
  case H2O2:
    return kp_H2O2(T);
  case Soot:
    return kp_Soot(T);
  default:
    return 0.0_rt;
  }
}

} // namespace PeleRad::PlanckMeanFits
// clang-format on

#endif

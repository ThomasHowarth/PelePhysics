#ifndef MECHANISM_H
#define MECHANISM_H

#include <AMReX.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <algorithm>
#include <cmath>
#include <string>
#include <type_traits>

#include "PackMath.H"

/* Elements
0  H
1  O
2  C
3  N
*/

// Species
#define H2_ID 0
#define H_ID 1
#define O_ID 2
#define O2_ID 3
#define OH_ID 4
#define H2O_ID 5
#define HO2_ID 6
#define CH3_ID 7
#define CH4_ID 8
#define CO_ID 9
#define CO2_ID 10
#define CH2O_ID 11
#define N2_ID 12

#define NUM_GAS_ELEMENTS 4      // Elements in the homogeneous phase
#define NUM_QSSA_GAS_SPECIES 13 // Species in the homogeneous phase
#define NUM_GAS_REACTIONS 73    // Reactions in the homogeneous phase

#define SITE_DENSITY 0.000000E+00 // mol/cm^2

#define NUM_SURFACE_ELEMENTS 0  // Additional elements in heterogeneous phase
#define NUM_SURFACE_SPECIES 0   // Species in the heterogeneous phase
#define NUM_SURFACE_REACTIONS 0 // Reactions in the heterogeneous phase

#define NUM_ELEMENTS (NUM_GAS_ELEMENTS + NUM_SURFACE_ELEMENTS)
#define NUM_SPECIES (NUM_QSSA_GAS_SPECIES + NUM_SURFACE_SPECIES)
#define NUM_REACTIONS (NUM_GAS_REACTIONS + NUM_SURFACE_REACTIONS)

#define NUM_IONS 0

#define NUM_FIT 4

// The temperatures between which every species' thermodynamic fit holds:
// outside, GET_T_GIVEN_EY and GET_T_GIVEN_HY extrapolate the mean energies
// linearly, with the heat capacity at the bound
#define PELE_THERMO_TMIN 300.0
#define PELE_THERMO_TMAX 3500.0

//  ALWAYS on CPU stuff -- can have different def depending on if we are CPU or
//  GPU based. Defined in mechanism.cpp MISC
void CKSYME_STR(amrex::Vector<std::string>& ename);
void CKSYMS_STR(amrex::Vector<std::string>& kname);
void GET_RMAP(int* _rmap);
void CKINU(const int i, int& nspec, int* ki, int* nu);
void CKKFKR(
  const amrex::Real P,
  const amrex::Real T,
  const amrex::Real* x,
  amrex::Real* q_f,
  amrex::Real* q_r);
void progressRateFR(
  amrex::Real* q_f, amrex::Real* q_r, amrex::Real* sc, amrex::Real T);
//  SPARSE INFORMATION
void SPARSITY_INFO(int* nJdata, const int* consP, int NCELLS);
void SPARSITY_INFO_SYST(int* nJdata, const int* consP, int NCELLS);
void SPARSITY_INFO_SYST_SIMPLIFIED(int* nJdata, const int* consP);
void
SPARSITY_PREPROC_CSC(int* rowVals, int* colPtrs, const int* consP, int NCELLS);
void SPARSITY_PREPROC_CSR(
  int* colVals, int* rowPtrs, const int* consP, int NCELLS, int base);
void SPARSITY_PREPROC_SYST_CSR(
  int* colVals, int* rowPtrs, const int* consP, int NCELLS, int base);
void SPARSITY_PREPROC_SYST_SIMPLIFIED_CSC(
  int* rowVals, int* colPtrs, int* indx, const int* consP);
void SPARSITY_PREPROC_SYST_SIMPLIFIED_CSR(
  int* colVals, int* rowPtr, const int* consP, int base);

// A few mechanism parameters
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKINDX(int& mm, int& kk, int& ii, int& nfit)
{
  mm = 4;
  kk = 13;
  ii = 73;
  nfit = -1; // Why do you need this anyway ?
}

// save atomic weights into array
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
atomicWeight(amrex::Real* awt)
{
  awt[0] = 1.008000;  // H
  awt[1] = 15.999000; // O
  awt[2] = 12.011000; // C
  awt[3] = 14.007000; // N
}

// get atomic weight for all elements
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKAWT(amrex::Real* awt)
{
  atomicWeight(awt);
}

// Returns the elemental composition
// of the speciesi (mdim is num of elements)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKNCF(int* ncf)
{
  int kd = 4;
  // Zero ncf
  for (int id = 0; id < kd * 13; ++id) {
    ncf[id] = 0;
  }

  // H2
  ncf[0 * kd + 0] = 2; // H

  // H
  ncf[1 * kd + 0] = 1; // H

  // O
  ncf[2 * kd + 1] = 1; // O

  // O2
  ncf[3 * kd + 1] = 2; // O

  // OH
  ncf[4 * kd + 0] = 1; // H
  ncf[4 * kd + 1] = 1; // O

  // H2O
  ncf[5 * kd + 0] = 2; // H
  ncf[5 * kd + 1] = 1; // O

  // HO2
  ncf[6 * kd + 0] = 1; // H
  ncf[6 * kd + 1] = 2; // O

  // CH3
  ncf[7 * kd + 2] = 1; // C
  ncf[7 * kd + 0] = 3; // H

  // CH4
  ncf[8 * kd + 2] = 1; // C
  ncf[8 * kd + 0] = 4; // H

  // CO
  ncf[9 * kd + 2] = 1; // C
  ncf[9 * kd + 1] = 1; // O

  // CO2
  ncf[10 * kd + 2] = 1; // C
  ncf[10 * kd + 1] = 2; // O

  // CH2O
  ncf[11 * kd + 2] = 1; // C
  ncf[11 * kd + 0] = 2; // H
  ncf[11 * kd + 1] = 1; // O

  // N2
  ncf[12 * kd + 3] = 2; // N
}

//  inverse molecular weights
#ifdef AMREX_USE_GPU
AMREX_GPU_CONSTANT const amrex::Real global_imw[13] = {
  4.9603174603174605e-01, // H2
  9.9206349206349209e-01, // H
  6.2503906494155881e-02, // O
  3.1251953247077940e-02, // O2
  5.8799317927912029e-02, // OH
  5.5509297807382736e-02, // H2O
  3.0297521662727988e-02, // HO2
  6.6511473229132020e-02, // CH3
  6.2332481456086768e-02, // CH4
  3.5701535166012141e-02, // CO
  2.2722624917630486e-02, // CO2
  3.3304469459801506e-02, // CH2O
  3.5696437495537948e-02, // N2
};
#endif
const amrex::Real h_global_imw[13] = {
  4.9603174603174605e-01, // H2
  9.9206349206349209e-01, // H
  6.2503906494155881e-02, // O
  3.1251953247077940e-02, // O2
  5.8799317927912029e-02, // OH
  5.5509297807382736e-02, // H2O
  3.0297521662727988e-02, // HO2
  6.6511473229132020e-02, // CH3
  6.2332481456086768e-02, // CH4
  3.5701535166012141e-02, // CO
  2.2722624917630486e-02, // CO2
  3.3304469459801506e-02, // CH2O
  3.5696437495537948e-02, // N2
};

//  molecular weights
#ifdef AMREX_USE_GPU
AMREX_GPU_CONSTANT const amrex::Real global_mw[13] = {
  2.0160000000000000e+00, // H2
  1.0080000000000000e+00, // H
  1.5999000000000001e+01, // O
  3.1998000000000001e+01, // O2
  1.7007000000000001e+01, // OH
  1.8015000000000001e+01, // H2O
  3.3006000000000000e+01, // HO2
  1.5035000000000000e+01, // CH3
  1.6042999999999999e+01, // CH4
  2.8009999999999998e+01, // CO
  4.4009000000000000e+01, // CO2
  3.0026000000000000e+01, // CH2O
  2.8013999999999999e+01, // N2
};
#endif
const amrex::Real h_global_mw[13] = {
  2.0160000000000000e+00, // H2
  1.0080000000000000e+00, // H
  1.5999000000000001e+01, // O
  3.1998000000000001e+01, // O2
  1.7007000000000001e+01, // OH
  1.8015000000000001e+01, // H2O
  3.3006000000000000e+01, // HO2
  1.5035000000000000e+01, // CH3
  1.6042999999999999e+01, // CH4
  2.8009999999999998e+01, // CO
  4.4009000000000000e+01, // CO2
  3.0026000000000000e+01, // CH2O
  2.8013999999999999e+01, // N2
};

//  inverse molecular weights
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
get_imw(amrex::Real* imw_new)
{
  imw_new[0] = 4.9603174603174605e-01;  // H2
  imw_new[1] = 9.9206349206349209e-01;  // H
  imw_new[2] = 6.2503906494155881e-02;  // O
  imw_new[3] = 3.1251953247077940e-02;  // O2
  imw_new[4] = 5.8799317927912029e-02;  // OH
  imw_new[5] = 5.5509297807382736e-02;  // H2O
  imw_new[6] = 3.0297521662727988e-02;  // HO2
  imw_new[7] = 6.6511473229132020e-02;  // CH3
  imw_new[8] = 6.2332481456086768e-02;  // CH4
  imw_new[9] = 3.5701535166012141e-02;  // CO
  imw_new[10] = 2.2722624917630486e-02; // CO2
  imw_new[11] = 3.3304469459801506e-02; // CH2O
  imw_new[12] = 3.5696437495537948e-02; // N2
}

//  inverse molecular weight
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
imw(const int n)
{
#if AMREX_DEVICE_COMPILE
  return global_imw[n];
#else
  return h_global_imw[n];
#endif
}
//  molecular weights
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
get_mw(amrex::Real* mw_new)
{
  mw_new[0] = 2.0160000000000000e+00;  // H2
  mw_new[1] = 1.0080000000000000e+00;  // H
  mw_new[2] = 1.5999000000000001e+01;  // O
  mw_new[3] = 3.1998000000000001e+01;  // O2
  mw_new[4] = 1.7007000000000001e+01;  // OH
  mw_new[5] = 1.8015000000000001e+01;  // H2O
  mw_new[6] = 3.3006000000000000e+01;  // HO2
  mw_new[7] = 1.5035000000000000e+01;  // CH3
  mw_new[8] = 1.6042999999999999e+01;  // CH4
  mw_new[9] = 2.8009999999999998e+01;  // CO
  mw_new[10] = 4.4009000000000000e+01; // CO2
  mw_new[11] = 3.0026000000000000e+01; // CH2O
  mw_new[12] = 2.8013999999999999e+01; // N2
}

//  molecular weight
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
mw(const int n)
{
#if AMREX_DEVICE_COMPILE
  return global_mw[n];
#else
  return h_global_mw[n];
#endif
}

//  Returns R, Rc, Patm
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKRP(amrex::Real& ru, amrex::Real& ruc, amrex::Real& pa)
{
  ru = 8.31446261815324e+07;
  ruc = 1.98720425864083161116;
  pa = 1.01325e+06;
}

// compute Cp/R - Shift at the given temperature
template <int Shift, typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
cp_R_minus(R* species, const pele::physics::pack::identity_t<R> T)
{

  if constexpr (pele::physics::pack::is_pack<R>) {
    namespace pk = pele::physics::pack;
    {
      const auto m0_0 = T < 1000;
      // species 0: H2
      species[0] =
        +(+pk::select(m0_0, 2.344331120000000e+00, 3.337279200000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, 7.980520749999999e-03, -4.940247310000000e-05) +
           T *
             (pk::select(m0_0, -1.947815100000000e-05, 4.994567780000000e-07) +
              T *
                (pk::select(
                   m0_0, 2.015720940000000e-08, -1.795663940000000e-10) +
                 T * (pk::select(
                       m0_0, -7.376117610000001e-12, 2.002553760000000e-14)))));
      // species 1: H
      species[1] =
        +(+pk::select(m0_0, 2.500000000000000e+00, 2.500000010000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, 7.053328190000000e-13, -2.308429730000000e-11) +
           T *
             (pk::select(m0_0, -1.995919640000000e-15, 1.615619480000000e-14) +
              T *
                (pk::select(
                   m0_0, 2.300816320000000e-18, -4.735152350000000e-18) +
                 T * (pk::select(
                       m0_0, -9.277323320000001e-22, 4.981973570000000e-22)))));
      // species 2: O
      species[2] =
        +(+pk::select(m0_0, 3.168267100000000e+00, 2.569420780000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, -3.279318840000000e-03, -8.597411370000000e-05) +
           T * (pk::select(m0_0, 6.643063960000000e-06, 4.194845890000000e-08) +
                T * (pk::select(
                       m0_0, -6.128066240000000e-09, -1.001777990000000e-11) +
                     T * (pk::select(
                           m0_0, 2.112659710000000e-12,
                           1.228336910000000e-15)))));
      // species 3: O2
      species[3] =
        +(+pk::select(m0_0, 3.782456360000000e+00, 3.282537840000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, -2.996734160000000e-03, 1.483087540000000e-03) +
           T *
             (pk::select(m0_0, 9.847302010000000e-06, -7.579666690000000e-07) +
              T *
                (pk::select(
                   m0_0, -9.681295090000001e-09, 2.094705550000000e-10) +
                 T * (pk::select(
                       m0_0, 3.243728370000000e-12, -2.167177940000000e-14)))));
      // species 4: OH
      species[4] =
        +(+pk::select(m0_0, 3.992015430000000e+00, 3.092887670000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, -2.401317520000000e-03, 5.484297160000000e-04) +
           T * (pk::select(m0_0, 4.617938410000000e-06, 1.265052280000000e-07) +
                T * (pk::select(
                       m0_0, -3.881133330000000e-09, -8.794615559999999e-11) +
                     T * (pk::select(
                           m0_0, 1.364114700000000e-12,
                           1.174123760000000e-14)))));
      // species 5: H2O
      species[5] =
        +(+pk::select(m0_0, 4.198640560000000e+00, 3.033992490000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, -2.036434100000000e-03, 2.176918040000000e-03) +
           T *
             (pk::select(m0_0, 6.520402110000000e-06, -1.640725180000000e-07) +
              T *
                (pk::select(
                   m0_0, -5.487970620000000e-09, -9.704198700000000e-11) +
                 T * (pk::select(
                       m0_0, 1.771978170000000e-12, 1.682009920000000e-14)))));
      // species 6: HO2
      species[6] =
        +(+pk::select(m0_0, 4.301798010000000e+00, 4.017210900000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, -4.749120510000000e-03, 2.239820130000000e-03) +
           T *
             (pk::select(m0_0, 2.115828910000000e-05, -6.336581500000000e-07) +
              T *
                (pk::select(
                   m0_0, -2.427638940000000e-08, 1.142463700000000e-10) +
                 T * (pk::select(
                       m0_0, 9.292251240000000e-12, -1.079085350000000e-14)))));
      // species 7: CH3
      species[7] =
        +(+pk::select(m0_0, 3.673590400000000e+00, 2.285717720000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, 2.010951750000000e-03, 7.239900370000000e-03) +
           T *
             (pk::select(m0_0, 5.730218560000000e-06, -2.987143480000000e-06) +
              T *
                (pk::select(
                   m0_0, -6.871174250000000e-09, 5.956846440000000e-10) +
                 T * (pk::select(
                       m0_0, 2.543857340000000e-12, -4.671543940000000e-14)))));
      // species 8: CH4
      species[8] =
        +(+pk::select(m0_0, 5.149876130000000e+00, 7.485149500000000e-02) -
          Shift) +
        T *
          (pk::select(m0_0, -1.367097880000000e-02, 1.339094670000000e-02) +
           T *
             (pk::select(m0_0, 4.918005990000000e-05, -5.732858090000000e-06) +
              T *
                (pk::select(
                   m0_0, -4.847430260000000e-08, 1.222925350000000e-09) +
                 T * (pk::select(
                       m0_0, 1.666939560000000e-11, -1.018152300000000e-13)))));
      // species 9: CO
      species[9] =
        +(+pk::select(m0_0, 3.579533470000000e+00, 2.715185610000000e+00) -
          Shift) +
        T * (pk::select(m0_0, -6.103536800000000e-04, 2.062527430000000e-03) +
             T * (pk::select(
                    m0_0, 1.016814330000000e-06, -9.988257710000001e-07) +
                  T * (pk::select(
                         m0_0, 9.070058840000000e-10, 2.300530080000000e-10) +
                       T * (pk::select(
                             m0_0, -9.044244990000000e-13,
                             -2.036477160000000e-14)))));
      // species 10: CO2
      species[10] =
        +(+pk::select(m0_0, 2.356773520000000e+00, 3.857460290000000e+00) -
          Shift) +
        T * (pk::select(m0_0, 8.984596770000000e-03, 4.414370260000000e-03) +
             T * (pk::select(
                    m0_0, -7.123562690000000e-06, -2.214814040000000e-06) +
                  T * (pk::select(
                         m0_0, 2.459190220000000e-09, 5.234901880000001e-10) +
                       T * (pk::select(
                             m0_0, -1.436995480000000e-13,
                             -4.720841640000000e-14)))));
      // species 11: CH2O
      species[11] =
        +(+pk::select(m0_0, 4.793723150000000e+00, 1.760690080000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, -9.908333690000000e-03, 9.200000820000000e-03) +
           T *
             (pk::select(m0_0, 3.732200080000000e-05, -4.422588130000000e-06) +
              T *
                (pk::select(
                   m0_0, -3.792852610000000e-08, 1.006412120000000e-09) +
                 T * (pk::select(
                       m0_0, 1.317726520000000e-11, -8.838556400000001e-14)))));
      // species 12: N2
      species[12] =
        +(+pk::select(m0_0, 3.298677000000000e+00, 2.926640000000000e+00) -
          Shift) +
        T * (pk::select(m0_0, 1.408240400000000e-03, 1.487976800000000e-03) +
             T * (pk::select(
                    m0_0, -3.963222000000000e-06, -5.684760000000000e-07) +
                  T * (pk::select(
                         m0_0, 5.641515000000000e-09, 1.009703800000000e-10) +
                       T * (pk::select(
                             m0_0, -2.444854000000000e-12,
                             -6.753351000000000e-15)))));
    }
  } else {

    // species with midpoint at T=1000 kelvin
    if (T < 1000) {
      // species 0: H2
      species[0] =
        +(+2.344331120000000e+00 - Shift) +
        T * (7.980520749999999e-03 +
             T * (-1.947815100000000e-05 +
                  T * (2.015720940000000e-08 + T * (-7.376117610000001e-12))));
      // species 1: H
      species[1] =
        +(+2.500000000000000e+00 - Shift) +
        T * (7.053328190000000e-13 +
             T * (-1.995919640000000e-15 +
                  T * (2.300816320000000e-18 + T * (-9.277323320000001e-22))));
      // species 2: O
      species[2] =
        +(+3.168267100000000e+00 - Shift) +
        T * (-3.279318840000000e-03 +
             T * (6.643063960000000e-06 +
                  T * (-6.128066240000000e-09 + T * (2.112659710000000e-12))));
      // species 3: O2
      species[3] =
        +(+3.782456360000000e+00 - Shift) +
        T * (-2.996734160000000e-03 +
             T * (9.847302010000000e-06 +
                  T * (-9.681295090000001e-09 + T * (3.243728370000000e-12))));
      // species 4: OH
      species[4] =
        +(+3.992015430000000e+00 - Shift) +
        T * (-2.401317520000000e-03 +
             T * (4.617938410000000e-06 +
                  T * (-3.881133330000000e-09 + T * (1.364114700000000e-12))));
      // species 5: H2O
      species[5] =
        +(+4.198640560000000e+00 - Shift) +
        T * (-2.036434100000000e-03 +
             T * (6.520402110000000e-06 +
                  T * (-5.487970620000000e-09 + T * (1.771978170000000e-12))));
      // species 6: HO2
      species[6] =
        +(+4.301798010000000e+00 - Shift) +
        T * (-4.749120510000000e-03 +
             T * (2.115828910000000e-05 +
                  T * (-2.427638940000000e-08 + T * (9.292251240000000e-12))));
      // species 7: CH3
      species[7] =
        +(+3.673590400000000e+00 - Shift) +
        T * (2.010951750000000e-03 +
             T * (5.730218560000000e-06 +
                  T * (-6.871174250000000e-09 + T * (2.543857340000000e-12))));
      // species 8: CH4
      species[8] =
        +(+5.149876130000000e+00 - Shift) +
        T * (-1.367097880000000e-02 +
             T * (4.918005990000000e-05 +
                  T * (-4.847430260000000e-08 + T * (1.666939560000000e-11))));
      // species 9: CO
      species[9] =
        +(+3.579533470000000e+00 - Shift) +
        T * (-6.103536800000000e-04 +
             T * (1.016814330000000e-06 +
                  T * (9.070058840000000e-10 + T * (-9.044244990000000e-13))));
      // species 10: CO2
      species[10] =
        +(+2.356773520000000e+00 - Shift) +
        T * (8.984596770000000e-03 +
             T * (-7.123562690000000e-06 +
                  T * (2.459190220000000e-09 + T * (-1.436995480000000e-13))));
      // species 11: CH2O
      species[11] =
        +(+4.793723150000000e+00 - Shift) +
        T * (-9.908333690000000e-03 +
             T * (3.732200080000000e-05 +
                  T * (-3.792852610000000e-08 + T * (1.317726520000000e-11))));
      // species 12: N2
      species[12] =
        +(+3.298677000000000e+00 - Shift) +
        T * (1.408240400000000e-03 +
             T * (-3.963222000000000e-06 +
                  T * (5.641515000000000e-09 + T * (-2.444854000000000e-12))));
    } else {
      // species 0: H2
      species[0] =
        +(+3.337279200000000e+00 - Shift) +
        T * (-4.940247310000000e-05 +
             T * (4.994567780000000e-07 +
                  T * (-1.795663940000000e-10 + T * (2.002553760000000e-14))));
      // species 1: H
      species[1] =
        +(+2.500000010000000e+00 - Shift) +
        T * (-2.308429730000000e-11 +
             T * (1.615619480000000e-14 +
                  T * (-4.735152350000000e-18 + T * (4.981973570000000e-22))));
      // species 2: O
      species[2] =
        +(+2.569420780000000e+00 - Shift) +
        T * (-8.597411370000000e-05 +
             T * (4.194845890000000e-08 +
                  T * (-1.001777990000000e-11 + T * (1.228336910000000e-15))));
      // species 3: O2
      species[3] =
        +(+3.282537840000000e+00 - Shift) +
        T * (1.483087540000000e-03 +
             T * (-7.579666690000000e-07 +
                  T * (2.094705550000000e-10 + T * (-2.167177940000000e-14))));
      // species 4: OH
      species[4] =
        +(+3.092887670000000e+00 - Shift) +
        T * (5.484297160000000e-04 +
             T * (1.265052280000000e-07 +
                  T * (-8.794615559999999e-11 + T * (1.174123760000000e-14))));
      // species 5: H2O
      species[5] =
        +(+3.033992490000000e+00 - Shift) +
        T * (2.176918040000000e-03 +
             T * (-1.640725180000000e-07 +
                  T * (-9.704198700000000e-11 + T * (1.682009920000000e-14))));
      // species 6: HO2
      species[6] =
        +(+4.017210900000000e+00 - Shift) +
        T * (2.239820130000000e-03 +
             T * (-6.336581500000000e-07 +
                  T * (1.142463700000000e-10 + T * (-1.079085350000000e-14))));
      // species 7: CH3
      species[7] =
        +(+2.285717720000000e+00 - Shift) +
        T * (7.239900370000000e-03 +
             T * (-2.987143480000000e-06 +
                  T * (5.956846440000000e-10 + T * (-4.671543940000000e-14))));
      // species 8: CH4
      species[8] =
        +(+7.485149500000000e-02 - Shift) +
        T * (1.339094670000000e-02 +
             T * (-5.732858090000000e-06 +
                  T * (1.222925350000000e-09 + T * (-1.018152300000000e-13))));
      // species 9: CO
      species[9] =
        +(+2.715185610000000e+00 - Shift) +
        T * (2.062527430000000e-03 +
             T * (-9.988257710000001e-07 +
                  T * (2.300530080000000e-10 + T * (-2.036477160000000e-14))));
      // species 10: CO2
      species[10] =
        +(+3.857460290000000e+00 - Shift) +
        T * (4.414370260000000e-03 +
             T * (-2.214814040000000e-06 +
                  T * (5.234901880000001e-10 + T * (-4.720841640000000e-14))));
      // species 11: CH2O
      species[11] =
        +(+1.760690080000000e+00 - Shift) +
        T * (9.200000820000000e-03 +
             T * (-4.422588130000000e-06 +
                  T * (1.006412120000000e-09 + T * (-8.838556400000001e-14))));
      // species 12: N2
      species[12] =
        +(+2.926640000000000e+00 - Shift) +
        T * (1.487976800000000e-03 +
             T * (-5.684760000000000e-07 +
                  T * (1.009703800000000e-10 + T * (-6.753351000000000e-15))));
    }
  }
}

// compute Cp/R at the given temperature
template <typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
cp_R(R* species, const pele::physics::pack::identity_t<R> T)
{
  cp_R_minus<0, R>(species, T);
}

// compute Cv/R at the given temperature
template <typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
cv_R(R* species, const pele::physics::pack::identity_t<R> T)
{
  cp_R_minus<1, R>(species, T);
}

// compute the g/(RT) - Shift at the given temperature
template <int Shift, typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
gibbs_minus(R* species, const pele::physics::pack::identity_t<R> T)
{
  const R invT = 1.0 / T;
  const R logT = log(T);

  if constexpr (pele::physics::pack::is_pack<R>) {
    namespace pk = pele::physics::pack;
    {
      const auto m0_0 = T < 1000;
      // species 0: H2
      species[0] =
        +pk::select(m0_0, -9.179351730000000e+02, -9.501589220000000e+02) *
          invT +
        (+pk::select(m0_0, 1.661320882000000e+00, 6.542302510000000e+00) -
         Shift) +
        pk::select(m0_0, -2.344331120000000e+00, -3.337279200000000e+00) *
          logT +
        T *
          (pk::select(m0_0, -3.990260375000000e-03, 2.470123655000000e-05) +
           T *
             (pk::select(m0_0, 3.246358500000000e-06, -8.324279633333333e-08) +
              T *
                (pk::select(
                   m0_0, -1.679767450000000e-09, 1.496386616666667e-11) +
                 T * (pk::select(
                       m0_0, 3.688058805000000e-13, -1.001276880000000e-15)))));
      // species 1: H
      species[1] =
        +2.547365990000000e+04 * invT +
        (+pk::select(m0_0, 2.946682853000000e+00, 2.946682924000000e+00) -
         Shift) +
        pk::select(m0_0, -2.500000000000000e+00, -2.500000010000000e+00) *
          logT +
        T *
          (pk::select(m0_0, -3.526664095000000e-13, 1.154214865000000e-11) +
           T *
             (pk::select(m0_0, 3.326532733333333e-16, -2.692699133333334e-15) +
              T *
                (pk::select(
                   m0_0, -1.917346933333333e-19, 3.945960291666667e-19) +
                 T * (pk::select(
                       m0_0, 4.638661660000000e-23, -2.490986785000000e-23)))));
      // species 2: O
      species[2] =
        +pk::select(m0_0, 2.912225920000000e+04, 2.921757910000000e+04) * invT +
        (+pk::select(m0_0, 1.116333640000000e+00, -2.214917859999999e+00) -
         Shift) +
        pk::select(m0_0, -3.168267100000000e+00, -2.569420780000000e+00) *
          logT +
        T * (pk::select(m0_0, 1.639659420000000e-03, 4.298705685000000e-05) +
             T * (pk::select(
                    m0_0, -1.107177326666667e-06, -6.991409816666667e-09) +
                  T * (pk::select(
                         m0_0, 5.106721866666666e-10, 8.348149916666666e-13) +
                       T * (pk::select(
                             m0_0, -1.056329855000000e-13,
                             -6.141684549999999e-17)))));
      // species 3: O2
      species[3] =
        +pk::select(m0_0, -1.063943560000000e+03, -1.088457720000000e+03) *
          invT +
        (+pk::select(m0_0, 1.247806300000001e-01, -2.170693450000000e+00) -
         Shift) +
        pk::select(m0_0, -3.782456360000000e+00, -3.282537840000000e+00) *
          logT +
        T *
          (pk::select(m0_0, 1.498367080000000e-03, -7.415437700000000e-04) +
           T *
             (pk::select(m0_0, -1.641217001666667e-06, 1.263277781666667e-07) +
              T *
                (pk::select(
                   m0_0, 8.067745908333334e-10, -1.745587958333333e-11) +
                 T * (pk::select(
                       m0_0, -1.621864185000000e-13, 1.083588970000000e-15)))));
      // species 4: OH
      species[4] =
        +pk::select(m0_0, 3.615080560000000e+03, 3.858657000000000e+03) * invT +
        (+pk::select(m0_0, 4.095940888000000e+00, -1.383808430000000e+00) -
         Shift) +
        pk::select(m0_0, -3.992015430000000e+00, -3.092887670000000e+00) *
          logT +
        T * (pk::select(m0_0, 1.200658760000000e-03, -2.742148580000000e-04) +
             T * (pk::select(
                    m0_0, -7.696564016666666e-07, -2.108420466666667e-08) +
                  T * (pk::select(
                         m0_0, 3.234277775000000e-10, 7.328846300000000e-12) +
                       T * (pk::select(
                             m0_0, -6.820573500000000e-14,
                             -5.870618800000000e-16)))));
      // species 5: H2O
      species[5] =
        +pk::select(m0_0, -3.029372670000000e+04, -3.000429710000000e+04) *
          invT +
        (+pk::select(m0_0, 5.047672768000000e+00, -1.932777610000000e+00) -
         Shift) +
        pk::select(m0_0, -4.198640560000000e+00, -3.033992490000000e+00) *
          logT +
        T * (pk::select(m0_0, 1.018217050000000e-03, -1.088459020000000e-03) +
             T * (pk::select(
                    m0_0, -1.086733685000000e-06, 2.734541966666666e-08) +
                  T * (pk::select(
                         m0_0, 4.573308850000000e-10, 8.086832250000000e-12) +
                       T * (pk::select(
                             m0_0, -8.859890850000000e-14,
                             -8.410049600000000e-16)))));
      // species 6: HO2
      species[6] =
        +pk::select(m0_0, 2.948080400000000e+02, 1.118567130000000e+02) * invT +
        (+pk::select(m0_0, 5.851355599999999e-01, 2.321087500000001e-01) -
         Shift) +
        pk::select(m0_0, -4.301798010000000e+00, -4.017210900000000e+00) *
          logT +
        T *
          (pk::select(m0_0, 2.374560255000000e-03, -1.119910065000000e-03) +
           T *
             (pk::select(m0_0, -3.526381516666666e-06, 1.056096916666667e-07) +
              T *
                (pk::select(
                   m0_0, 2.023032450000000e-09, -9.520530833333334e-12) +
                 T * (pk::select(
                       m0_0, -4.646125620000001e-13, 5.395426750000000e-16)))));
      // species 7: CH3
      species[7] =
        +pk::select(m0_0, 1.644499880000000e+04, 1.677558430000000e+04) * invT +
        (+pk::select(m0_0, 2.069026070000000e+00, -6.194354070000000e+00) -
         Shift) +
        pk::select(m0_0, -3.673590400000000e+00, -2.285717720000000e+00) *
          logT +
        T *
          (pk::select(m0_0, -1.005475875000000e-03, -3.619950185000000e-03) +
           T *
             (pk::select(m0_0, -9.550364266666668e-07, 4.978572466666667e-07) +
              T *
                (pk::select(
                   m0_0, 5.725978541666666e-10, -4.964038700000000e-11) +
                 T * (pk::select(
                       m0_0, -1.271928670000000e-13, 2.335771970000000e-15)))));
      // species 8: CH4
      species[8] =
        +pk::select(m0_0, -1.024664760000000e+04, -9.468344590000001e+03) *
          invT +
        (+pk::select(m0_0, 9.791179889999999e+00, -1.836246650500000e+01) -
         Shift) +
        pk::select(m0_0, -5.149876130000000e+00, -7.485149500000000e-02) *
          logT +
        T *
          (pk::select(m0_0, 6.835489400000000e-03, -6.695473350000000e-03) +
           T *
             (pk::select(m0_0, -8.196676650000000e-06, 9.554763483333333e-07) +
              T *
                (pk::select(
                   m0_0, 4.039525216666667e-09, -1.019104458333333e-10) +
                 T * (pk::select(
                       m0_0, -8.334697800000000e-13, 5.090761500000000e-15)))));
      // species 9: CO
      species[9] =
        +pk::select(m0_0, -1.434408600000000e+04, -1.415187240000000e+04) *
          invT +
        (+pk::select(m0_0, 7.112418999999992e-02, -5.103502110000000e+00) -
         Shift) +
        pk::select(m0_0, -3.579533470000000e+00, -2.715185610000000e+00) *
          logT +
        T *
          (pk::select(m0_0, 3.051768400000000e-04, -1.031263715000000e-03) +
           T *
             (pk::select(m0_0, -1.694690550000000e-07, 1.664709618333334e-07) +
              T *
                (pk::select(
                   m0_0, -7.558382366666667e-11, -1.917108400000000e-11) +
                 T * (pk::select(
                       m0_0, 4.522122495000000e-14, 1.018238580000000e-15)))));
      // species 10: CO2
      species[10] =
        +pk::select(m0_0, -4.837196970000000e+04, -4.875916600000000e+04) *
          invT +
        (+pk::select(m0_0, -7.544278700000000e+00, 1.585822230000000e+00) -
         Shift) +
        pk::select(m0_0, -2.356773520000000e+00, -3.857460290000000e+00) *
          logT +
        T *
          (pk::select(m0_0, -4.492298385000000e-03, -2.207185130000000e-03) +
           T * (pk::select(m0_0, 1.187260448333333e-06, 3.691356733333334e-07) +
                T * (pk::select(
                       m0_0, -2.049325183333333e-10, -4.362418233333334e-11) +
                     T * (pk::select(
                           m0_0, 7.184977399999999e-15,
                           2.360420820000000e-15)))));
      // species 11: CH2O
      species[11] =
        +pk::select(m0_0, -1.430895670000000e+04, -1.399583230000000e+04) *
          invT +
        (+pk::select(m0_0, 4.190910250000000e+00, -1.189563292000000e+01) -
         Shift) +
        pk::select(m0_0, -4.793723150000000e+00, -1.760690080000000e+00) *
          logT +
        T *
          (pk::select(m0_0, 4.954166845000000e-03, -4.600000410000000e-03) +
           T *
             (pk::select(m0_0, -6.220333466666666e-06, 7.370980216666666e-07) +
              T *
                (pk::select(
                   m0_0, 3.160710508333333e-09, -8.386767666666666e-11) +
                 T * (pk::select(
                       m0_0, -6.588632600000000e-13, 4.419278200000001e-15)))));
      // species 12: N2
      species[12] =
        +pk::select(m0_0, -1.020899900000000e+03, -9.227977000000000e+02) *
          invT +
        (+pk::select(m0_0, -6.516950000000001e-01, -3.053888000000000e+00) -
         Shift) +
        pk::select(m0_0, -3.298677000000000e+00, -2.926640000000000e+00) *
          logT +
        T *
          (pk::select(m0_0, -7.041202000000000e-04, -7.439884000000000e-04) +
           T * (pk::select(m0_0, 6.605369999999999e-07, 9.474600000000001e-08) +
                T * (pk::select(
                       m0_0, -4.701262500000001e-10, -8.414198333333333e-12) +
                     T * (pk::select(
                           m0_0, 1.222427000000000e-13,
                           3.376675500000000e-16)))));
    }
  } else {

    // species with midpoint at T=1000 kelvin
    if (T < 1000) {
      // species 0: H2
      species[0] =
        -9.179351730000000e+02 * invT + (+1.661320882000000e+00 - Shift) -
        2.344331120000000e+00 * logT +
        T * (-3.990260375000000e-03 +
             T * (3.246358500000000e-06 +
                  T * (-1.679767450000000e-09 + T * (3.688058805000000e-13))));
      // species 1: H
      species[1] =
        +2.547365990000000e+04 * invT + (+2.946682853000000e+00 - Shift) -
        2.500000000000000e+00 * logT +
        T * (-3.526664095000000e-13 +
             T * (3.326532733333333e-16 +
                  T * (-1.917346933333333e-19 + T * (4.638661660000000e-23))));
      // species 2: O
      species[2] =
        +2.912225920000000e+04 * invT + (+1.116333640000000e+00 - Shift) -
        3.168267100000000e+00 * logT +
        T * (1.639659420000000e-03 +
             T * (-1.107177326666667e-06 +
                  T * (5.106721866666666e-10 + T * (-1.056329855000000e-13))));
      // species 3: O2
      species[3] =
        -1.063943560000000e+03 * invT + (+1.247806300000001e-01 - Shift) -
        3.782456360000000e+00 * logT +
        T * (1.498367080000000e-03 +
             T * (-1.641217001666667e-06 +
                  T * (8.067745908333334e-10 + T * (-1.621864185000000e-13))));
      // species 4: OH
      species[4] =
        +3.615080560000000e+03 * invT + (+4.095940888000000e+00 - Shift) -
        3.992015430000000e+00 * logT +
        T * (1.200658760000000e-03 +
             T * (-7.696564016666666e-07 +
                  T * (3.234277775000000e-10 + T * (-6.820573500000000e-14))));
      // species 5: H2O
      species[5] =
        -3.029372670000000e+04 * invT + (+5.047672768000000e+00 - Shift) -
        4.198640560000000e+00 * logT +
        T * (1.018217050000000e-03 +
             T * (-1.086733685000000e-06 +
                  T * (4.573308850000000e-10 + T * (-8.859890850000000e-14))));
      // species 6: HO2
      species[6] =
        +2.948080400000000e+02 * invT + (+5.851355599999999e-01 - Shift) -
        4.301798010000000e+00 * logT +
        T * (2.374560255000000e-03 +
             T * (-3.526381516666666e-06 +
                  T * (2.023032450000000e-09 + T * (-4.646125620000001e-13))));
      // species 7: CH3
      species[7] =
        +1.644499880000000e+04 * invT + (+2.069026070000000e+00 - Shift) -
        3.673590400000000e+00 * logT +
        T * (-1.005475875000000e-03 +
             T * (-9.550364266666668e-07 +
                  T * (5.725978541666666e-10 + T * (-1.271928670000000e-13))));
      // species 8: CH4
      species[8] =
        -1.024664760000000e+04 * invT + (+9.791179889999999e+00 - Shift) -
        5.149876130000000e+00 * logT +
        T * (6.835489400000000e-03 +
             T * (-8.196676650000000e-06 +
                  T * (4.039525216666667e-09 + T * (-8.334697800000000e-13))));
      // species 9: CO
      species[9] =
        -1.434408600000000e+04 * invT + (+7.112418999999992e-02 - Shift) -
        3.579533470000000e+00 * logT +
        T * (3.051768400000000e-04 +
             T * (-1.694690550000000e-07 +
                  T * (-7.558382366666667e-11 + T * (4.522122495000000e-14))));
      // species 10: CO2
      species[10] =
        -4.837196970000000e+04 * invT + (-7.544278700000000e+00 - Shift) -
        2.356773520000000e+00 * logT +
        T * (-4.492298385000000e-03 +
             T * (1.187260448333333e-06 +
                  T * (-2.049325183333333e-10 + T * (7.184977399999999e-15))));
      // species 11: CH2O
      species[11] =
        -1.430895670000000e+04 * invT + (+4.190910250000000e+00 - Shift) -
        4.793723150000000e+00 * logT +
        T * (4.954166845000000e-03 +
             T * (-6.220333466666666e-06 +
                  T * (3.160710508333333e-09 + T * (-6.588632600000000e-13))));
      // species 12: N2
      species[12] =
        -1.020899900000000e+03 * invT + (-6.516950000000001e-01 - Shift) -
        3.298677000000000e+00 * logT +
        T * (-7.041202000000000e-04 +
             T * (6.605369999999999e-07 +
                  T * (-4.701262500000001e-10 + T * (1.222427000000000e-13))));
    } else {
      // species 0: H2
      species[0] =
        -9.501589220000000e+02 * invT + (+6.542302510000000e+00 - Shift) -
        3.337279200000000e+00 * logT +
        T * (2.470123655000000e-05 +
             T * (-8.324279633333333e-08 +
                  T * (1.496386616666667e-11 + T * (-1.001276880000000e-15))));
      // species 1: H
      species[1] =
        +2.547365990000000e+04 * invT + (+2.946682924000000e+00 - Shift) -
        2.500000010000000e+00 * logT +
        T * (1.154214865000000e-11 +
             T * (-2.692699133333334e-15 +
                  T * (3.945960291666667e-19 + T * (-2.490986785000000e-23))));
      // species 2: O
      species[2] =
        +2.921757910000000e+04 * invT + (-2.214917859999999e+00 - Shift) -
        2.569420780000000e+00 * logT +
        T * (4.298705685000000e-05 +
             T * (-6.991409816666667e-09 +
                  T * (8.348149916666666e-13 + T * (-6.141684549999999e-17))));
      // species 3: O2
      species[3] =
        -1.088457720000000e+03 * invT + (-2.170693450000000e+00 - Shift) -
        3.282537840000000e+00 * logT +
        T * (-7.415437700000000e-04 +
             T * (1.263277781666667e-07 +
                  T * (-1.745587958333333e-11 + T * (1.083588970000000e-15))));
      // species 4: OH
      species[4] =
        +3.858657000000000e+03 * invT + (-1.383808430000000e+00 - Shift) -
        3.092887670000000e+00 * logT +
        T * (-2.742148580000000e-04 +
             T * (-2.108420466666667e-08 +
                  T * (7.328846300000000e-12 + T * (-5.870618800000000e-16))));
      // species 5: H2O
      species[5] =
        -3.000429710000000e+04 * invT + (-1.932777610000000e+00 - Shift) -
        3.033992490000000e+00 * logT +
        T * (-1.088459020000000e-03 +
             T * (2.734541966666666e-08 +
                  T * (8.086832250000000e-12 + T * (-8.410049600000000e-16))));
      // species 6: HO2
      species[6] =
        +1.118567130000000e+02 * invT + (+2.321087500000001e-01 - Shift) -
        4.017210900000000e+00 * logT +
        T * (-1.119910065000000e-03 +
             T * (1.056096916666667e-07 +
                  T * (-9.520530833333334e-12 + T * (5.395426750000000e-16))));
      // species 7: CH3
      species[7] =
        +1.677558430000000e+04 * invT + (-6.194354070000000e+00 - Shift) -
        2.285717720000000e+00 * logT +
        T * (-3.619950185000000e-03 +
             T * (4.978572466666667e-07 +
                  T * (-4.964038700000000e-11 + T * (2.335771970000000e-15))));
      // species 8: CH4
      species[8] =
        -9.468344590000001e+03 * invT + (-1.836246650500000e+01 - Shift) -
        7.485149500000000e-02 * logT +
        T * (-6.695473350000000e-03 +
             T * (9.554763483333333e-07 +
                  T * (-1.019104458333333e-10 + T * (5.090761500000000e-15))));
      // species 9: CO
      species[9] =
        -1.415187240000000e+04 * invT + (-5.103502110000000e+00 - Shift) -
        2.715185610000000e+00 * logT +
        T * (-1.031263715000000e-03 +
             T * (1.664709618333334e-07 +
                  T * (-1.917108400000000e-11 + T * (1.018238580000000e-15))));
      // species 10: CO2
      species[10] =
        -4.875916600000000e+04 * invT + (+1.585822230000000e+00 - Shift) -
        3.857460290000000e+00 * logT +
        T * (-2.207185130000000e-03 +
             T * (3.691356733333334e-07 +
                  T * (-4.362418233333334e-11 + T * (2.360420820000000e-15))));
      // species 11: CH2O
      species[11] =
        -1.399583230000000e+04 * invT + (-1.189563292000000e+01 - Shift) -
        1.760690080000000e+00 * logT +
        T * (-4.600000410000000e-03 +
             T * (7.370980216666666e-07 +
                  T * (-8.386767666666666e-11 + T * (4.419278200000001e-15))));
      // species 12: N2
      species[12] =
        -9.227977000000000e+02 * invT + (-3.053888000000000e+00 - Shift) -
        2.926640000000000e+00 * logT +
        T * (-7.439884000000000e-04 +
             T * (9.474600000000001e-08 +
                  T * (-8.414198333333333e-12 + T * (3.376675500000000e-16))));
    }
  }
}

// compute the g/(RT) at the given temperature
template <typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
gibbs(R* species, const pele::physics::pack::identity_t<R> T)
{
  gibbs_minus<0, R>(species, T);
}

// compute the g/(RT) at the given temperature
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
gibbs_qss(amrex::Real* species, const amrex::Real T)
{
  const amrex::Real invT = 1.0 / T;
  const amrex::Real logT = log(T);

  // species with midpoint at T=1000 kelvin
  if (T < 1000) {
    // species 0: CH2
    species[0] =
      +4.600404010000000e+04 * invT + 2.200146820000000e+00 -
      3.762678670000000e+00 * logT +
      T * (-4.844360715000000e-04 +
           T * (-4.658164016666667e-07 +
                T * (3.209092941666667e-10 + T * (-8.437085950000000e-14))));
    // species 1: CH2(S)
    species[1] =
      +5.049681630000000e+04 * invT + 4.967723077000000e+00 -
      4.198604110000000e+00 * logT +
      T * (1.183307095000000e-03 +
           T * (-1.372160366666667e-06 +
                T * (5.573466508333334e-10 + T * (-9.715736850000000e-14))));
    // species 2: HCO
    species[2] =
      +3.839564960000000e+03 * invT + 8.268134100000002e-01 -
      4.221185840000000e+00 * logT +
      T * (1.621962660000000e-03 +
           T * (-2.296657433333333e-06 +
                T * (1.109534108333333e-09 + T * (-2.168844325000000e-13))));
    // species 3: CH2OH
    species[3] =
      -3.193913670000000e+03 * invT - 1.609133250000000e+00 -
      3.863889180000000e+00 * logT +
      T * (-2.798361520000000e-03 +
           T * (-9.887863183333334e-07 +
                T * (8.711001000000001e-10 + T * (-2.184836390000000e-13))));
  } else {
    // species 0: CH2
    species[0] =
      +4.626360400000000e+04 * invT - 3.297092110000000e+00 -
      2.874101130000000e+00 * logT +
      T * (-1.828196460000000e-03 +
           T * (2.348243283333333e-07 +
                T * (-2.168162908333333e-11 + T * (9.386378350000000e-16))));
    // species 1: CH2(S)
    species[1] =
      +5.092599970000000e+04 * invT - 6.334463270000000e+00 -
      2.292038420000000e+00 * logT +
      T * (-2.327943185000000e-03 +
           T * (3.353199116666667e-07 +
                T * (-3.482550000000000e-11 + T * (1.698581825000000e-15))));
    // species 2: HCO
    species[2] =
      +4.011918150000000e+03 * invT - 7.026170540000000e+00 -
      2.772174380000000e+00 * logT +
      T * (-2.478477630000000e-03 +
           T * (4.140760216666667e-07 +
                T * (-4.909681483333334e-11 + T * (2.667543555000000e-15))));
    // species 3: CH2OH
    species[3] =
      -3.242506270000000e+03 * invT - 2.117766459999999e+00 -
      3.692665690000000e+00 * logT +
      T * (-4.322883985000000e-03 +
           T * (6.251685333333334e-07 +
                T * (-6.560288633333334e-11 + T * (3.242771005000000e-15))));
  }
}

// compute the a/(RT) at the given temperature
template <typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
helmholtz(R* species, const pele::physics::pack::identity_t<R> T)
{
  gibbs_minus<1, R>(species, T);
}

// compute the h/(RT) - Shift at the given temperature (Eq 20)
template <int Shift, typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
speciesEnthalpy_minus(R* species, const pele::physics::pack::identity_t<R> T)
{
  const R invT = 1.0 / T;

  if constexpr (pele::physics::pack::is_pack<R>) {
    namespace pk = pele::physics::pack;
    {
      const auto m0_0 = T < 1000;
      // species 0: H2
      species[0] =
        +(+pk::select(m0_0, 2.344331120000000e+00, 3.337279200000000e+00) -
          Shift) +
        pk::select(m0_0, -9.179351730000000e+02, -9.501589220000000e+02) *
          invT +
        T *
          (pk::select(m0_0, 3.990260375000000e-03, -2.470123655000000e-05) +
           T *
             (pk::select(m0_0, -6.492717000000000e-06, 1.664855926666667e-07) +
              T *
                (pk::select(
                   m0_0, 5.039302350000000e-09, -4.489159850000000e-11) +
                 T * (pk::select(
                       m0_0, -1.475223522000000e-12, 4.005107520000000e-15)))));
      // species 1: H
      species[1] =
        +(+pk::select(m0_0, 2.500000000000000e+00, 2.500000010000000e+00) -
          Shift) +
        2.547365990000000e+04 * invT +
        T *
          (pk::select(m0_0, 3.526664095000000e-13, -1.154214865000000e-11) +
           T *
             (pk::select(m0_0, -6.653065466666667e-16, 5.385398266666667e-15) +
              T *
                (pk::select(
                   m0_0, 5.752040800000000e-19, -1.183788087500000e-18) +
                 T * (pk::select(
                       m0_0, -1.855464664000000e-22, 9.963947140000001e-23)))));
      // species 2: O
      species[2] =
        +(+pk::select(m0_0, 3.168267100000000e+00, 2.569420780000000e+00) -
          Shift) +
        pk::select(m0_0, 2.912225920000000e+04, 2.921757910000000e+04) * invT +
        T *
          (pk::select(m0_0, -1.639659420000000e-03, -4.298705685000000e-05) +
           T * (pk::select(m0_0, 2.214354653333333e-06, 1.398281963333333e-08) +
                T * (pk::select(
                       m0_0, -1.532016560000000e-09, -2.504444975000000e-12) +
                     T * (pk::select(
                           m0_0, 4.225319420000000e-13,
                           2.456673820000000e-16)))));
      // species 3: O2
      species[3] =
        +(+pk::select(m0_0, 3.782456360000000e+00, 3.282537840000000e+00) -
          Shift) +
        pk::select(m0_0, -1.063943560000000e+03, -1.088457720000000e+03) *
          invT +
        T *
          (pk::select(m0_0, -1.498367080000000e-03, 7.415437700000000e-04) +
           T *
             (pk::select(m0_0, 3.282434003333333e-06, -2.526555563333333e-07) +
              T *
                (pk::select(
                   m0_0, -2.420323772500000e-09, 5.236763875000000e-11) +
                 T * (pk::select(
                       m0_0, 6.487456740000000e-13, -4.334355880000000e-15)))));
      // species 4: OH
      species[4] =
        +(+pk::select(m0_0, 3.992015430000000e+00, 3.092887670000000e+00) -
          Shift) +
        pk::select(m0_0, 3.615080560000000e+03, 3.858657000000000e+03) * invT +
        T *
          (pk::select(m0_0, -1.200658760000000e-03, 2.742148580000000e-04) +
           T * (pk::select(m0_0, 1.539312803333333e-06, 4.216840933333333e-08) +
                T * (pk::select(
                       m0_0, -9.702833325000000e-10, -2.198653890000000e-11) +
                     T * (pk::select(
                           m0_0, 2.728229400000000e-13,
                           2.348247520000000e-15)))));
      // species 5: H2O
      species[5] =
        +(+pk::select(m0_0, 4.198640560000000e+00, 3.033992490000000e+00) -
          Shift) +
        pk::select(m0_0, -3.029372670000000e+04, -3.000429710000000e+04) *
          invT +
        T *
          (pk::select(m0_0, -1.018217050000000e-03, 1.088459020000000e-03) +
           T *
             (pk::select(m0_0, 2.173467370000000e-06, -5.469083933333333e-08) +
              T *
                (pk::select(
                   m0_0, -1.371992655000000e-09, -2.426049675000000e-11) +
                 T * (pk::select(
                       m0_0, 3.543956340000000e-13, 3.364019840000000e-15)))));
      // species 6: HO2
      species[6] =
        +(+pk::select(m0_0, 4.301798010000000e+00, 4.017210900000000e+00) -
          Shift) +
        pk::select(m0_0, 2.948080400000000e+02, 1.118567130000000e+02) * invT +
        T *
          (pk::select(m0_0, -2.374560255000000e-03, 1.119910065000000e-03) +
           T *
             (pk::select(m0_0, 7.052763033333333e-06, -2.112193833333333e-07) +
              T *
                (pk::select(
                   m0_0, -6.069097350000000e-09, 2.856159250000000e-11) +
                 T * (pk::select(
                       m0_0, 1.858450248000000e-12, -2.158170700000000e-15)))));
      // species 7: CH3
      species[7] =
        +(+pk::select(m0_0, 3.673590400000000e+00, 2.285717720000000e+00) -
          Shift) +
        pk::select(m0_0, 1.644499880000000e+04, 1.677558430000000e+04) * invT +
        T *
          (pk::select(m0_0, 1.005475875000000e-03, 3.619950185000000e-03) +
           T *
             (pk::select(m0_0, 1.910072853333334e-06, -9.957144933333333e-07) +
              T *
                (pk::select(
                   m0_0, -1.717793562500000e-09, 1.489211610000000e-10) +
                 T * (pk::select(
                       m0_0, 5.087714680000000e-13, -9.343087880000001e-15)))));
      // species 8: CH4
      species[8] =
        +(+pk::select(m0_0, 5.149876130000000e+00, 7.485149500000000e-02) -
          Shift) +
        pk::select(m0_0, -1.024664760000000e+04, -9.468344590000001e+03) *
          invT +
        T *
          (pk::select(m0_0, -6.835489400000000e-03, 6.695473350000000e-03) +
           T *
             (pk::select(m0_0, 1.639335330000000e-05, -1.910952696666667e-06) +
              T *
                (pk::select(
                   m0_0, -1.211857565000000e-08, 3.057313375000000e-10) +
                 T * (pk::select(
                       m0_0, 3.333879120000000e-12, -2.036304600000000e-14)))));
      // species 9: CO
      species[9] =
        +(+pk::select(m0_0, 3.579533470000000e+00, 2.715185610000000e+00) -
          Shift) +
        pk::select(m0_0, -1.434408600000000e+04, -1.415187240000000e+04) *
          invT +
        T * (pk::select(m0_0, -3.051768400000000e-04, 1.031263715000000e-03) +
             T * (pk::select(
                    m0_0, 3.389381100000000e-07, -3.329419236666667e-07) +
                  T * (pk::select(
                         m0_0, 2.267514710000000e-10, 5.751325200000000e-11) +
                       T * (pk::select(
                             m0_0, -1.808848998000000e-13,
                             -4.072954320000000e-15)))));
      // species 10: CO2
      species[10] =
        +(+pk::select(m0_0, 2.356773520000000e+00, 3.857460290000000e+00) -
          Shift) +
        pk::select(m0_0, -4.837196970000000e+04, -4.875916600000000e+04) *
          invT +
        T * (pk::select(m0_0, 4.492298385000000e-03, 2.207185130000000e-03) +
             T * (pk::select(
                    m0_0, -2.374520896666666e-06, -7.382713466666667e-07) +
                  T * (pk::select(
                         m0_0, 6.147975550000000e-10, 1.308725470000000e-10) +
                       T * (pk::select(
                             m0_0, -2.873990960000000e-14,
                             -9.441683280000000e-15)))));
      // species 11: CH2O
      species[11] =
        +(+pk::select(m0_0, 4.793723150000000e+00, 1.760690080000000e+00) -
          Shift) +
        pk::select(m0_0, -1.430895670000000e+04, -1.399583230000000e+04) *
          invT +
        T *
          (pk::select(m0_0, -4.954166845000000e-03, 4.600000410000000e-03) +
           T *
             (pk::select(m0_0, 1.244066693333333e-05, -1.474196043333333e-06) +
              T *
                (pk::select(
                   m0_0, -9.482131524999999e-09, 2.516030300000000e-10) +
                 T * (pk::select(
                       m0_0, 2.635453040000000e-12, -1.767711280000000e-14)))));
      // species 12: N2
      species[12] =
        +(+pk::select(m0_0, 3.298677000000000e+00, 2.926640000000000e+00) -
          Shift) +
        pk::select(m0_0, -1.020899900000000e+03, -9.227977000000000e+02) *
          invT +
        T * (pk::select(m0_0, 7.041202000000000e-04, 7.439884000000000e-04) +
             T * (pk::select(
                    m0_0, -1.321074000000000e-06, -1.894920000000000e-07) +
                  T * (pk::select(
                         m0_0, 1.410378750000000e-09, 2.524259500000000e-11) +
                       T * (pk::select(
                             m0_0, -4.889707999999999e-13,
                             -1.350670200000000e-15)))));
    }
  } else {

    // species with midpoint at T=1000 kelvin
    if (T < 1000) {
      // species 0: H2
      species[0] =
        +(+2.344331120000000e+00 - Shift) - 9.179351730000000e+02 * invT +
        T * (3.990260375000000e-03 +
             T * (-6.492717000000000e-06 +
                  T * (5.039302350000000e-09 + T * (-1.475223522000000e-12))));
      // species 1: H
      species[1] =
        +(+2.500000000000000e+00 - Shift) + 2.547365990000000e+04 * invT +
        T * (3.526664095000000e-13 +
             T * (-6.653065466666667e-16 +
                  T * (5.752040800000000e-19 + T * (-1.855464664000000e-22))));
      // species 2: O
      species[2] =
        +(+3.168267100000000e+00 - Shift) + 2.912225920000000e+04 * invT +
        T * (-1.639659420000000e-03 +
             T * (2.214354653333333e-06 +
                  T * (-1.532016560000000e-09 + T * (4.225319420000000e-13))));
      // species 3: O2
      species[3] =
        +(+3.782456360000000e+00 - Shift) - 1.063943560000000e+03 * invT +
        T * (-1.498367080000000e-03 +
             T * (3.282434003333333e-06 +
                  T * (-2.420323772500000e-09 + T * (6.487456740000000e-13))));
      // species 4: OH
      species[4] =
        +(+3.992015430000000e+00 - Shift) + 3.615080560000000e+03 * invT +
        T * (-1.200658760000000e-03 +
             T * (1.539312803333333e-06 +
                  T * (-9.702833325000000e-10 + T * (2.728229400000000e-13))));
      // species 5: H2O
      species[5] =
        +(+4.198640560000000e+00 - Shift) - 3.029372670000000e+04 * invT +
        T * (-1.018217050000000e-03 +
             T * (2.173467370000000e-06 +
                  T * (-1.371992655000000e-09 + T * (3.543956340000000e-13))));
      // species 6: HO2
      species[6] =
        +(+4.301798010000000e+00 - Shift) + 2.948080400000000e+02 * invT +
        T * (-2.374560255000000e-03 +
             T * (7.052763033333333e-06 +
                  T * (-6.069097350000000e-09 + T * (1.858450248000000e-12))));
      // species 7: CH3
      species[7] =
        +(+3.673590400000000e+00 - Shift) + 1.644499880000000e+04 * invT +
        T * (1.005475875000000e-03 +
             T * (1.910072853333334e-06 +
                  T * (-1.717793562500000e-09 + T * (5.087714680000000e-13))));
      // species 8: CH4
      species[8] =
        +(+5.149876130000000e+00 - Shift) - 1.024664760000000e+04 * invT +
        T * (-6.835489400000000e-03 +
             T * (1.639335330000000e-05 +
                  T * (-1.211857565000000e-08 + T * (3.333879120000000e-12))));
      // species 9: CO
      species[9] =
        +(+3.579533470000000e+00 - Shift) - 1.434408600000000e+04 * invT +
        T * (-3.051768400000000e-04 +
             T * (3.389381100000000e-07 +
                  T * (2.267514710000000e-10 + T * (-1.808848998000000e-13))));
      // species 10: CO2
      species[10] =
        +(+2.356773520000000e+00 - Shift) - 4.837196970000000e+04 * invT +
        T * (4.492298385000000e-03 +
             T * (-2.374520896666666e-06 +
                  T * (6.147975550000000e-10 + T * (-2.873990960000000e-14))));
      // species 11: CH2O
      species[11] =
        +(+4.793723150000000e+00 - Shift) - 1.430895670000000e+04 * invT +
        T * (-4.954166845000000e-03 +
             T * (1.244066693333333e-05 +
                  T * (-9.482131524999999e-09 + T * (2.635453040000000e-12))));
      // species 12: N2
      species[12] =
        +(+3.298677000000000e+00 - Shift) - 1.020899900000000e+03 * invT +
        T * (7.041202000000000e-04 +
             T * (-1.321074000000000e-06 +
                  T * (1.410378750000000e-09 + T * (-4.889707999999999e-13))));
    } else {
      // species 0: H2
      species[0] =
        +(+3.337279200000000e+00 - Shift) - 9.501589220000000e+02 * invT +
        T * (-2.470123655000000e-05 +
             T * (1.664855926666667e-07 +
                  T * (-4.489159850000000e-11 + T * (4.005107520000000e-15))));
      // species 1: H
      species[1] =
        +(+2.500000010000000e+00 - Shift) + 2.547365990000000e+04 * invT +
        T * (-1.154214865000000e-11 +
             T * (5.385398266666667e-15 +
                  T * (-1.183788087500000e-18 + T * (9.963947140000001e-23))));
      // species 2: O
      species[2] =
        +(+2.569420780000000e+00 - Shift) + 2.921757910000000e+04 * invT +
        T * (-4.298705685000000e-05 +
             T * (1.398281963333333e-08 +
                  T * (-2.504444975000000e-12 + T * (2.456673820000000e-16))));
      // species 3: O2
      species[3] =
        +(+3.282537840000000e+00 - Shift) - 1.088457720000000e+03 * invT +
        T * (7.415437700000000e-04 +
             T * (-2.526555563333333e-07 +
                  T * (5.236763875000000e-11 + T * (-4.334355880000000e-15))));
      // species 4: OH
      species[4] =
        +(+3.092887670000000e+00 - Shift) + 3.858657000000000e+03 * invT +
        T * (2.742148580000000e-04 +
             T * (4.216840933333333e-08 +
                  T * (-2.198653890000000e-11 + T * (2.348247520000000e-15))));
      // species 5: H2O
      species[5] =
        +(+3.033992490000000e+00 - Shift) - 3.000429710000000e+04 * invT +
        T * (1.088459020000000e-03 +
             T * (-5.469083933333333e-08 +
                  T * (-2.426049675000000e-11 + T * (3.364019840000000e-15))));
      // species 6: HO2
      species[6] =
        +(+4.017210900000000e+00 - Shift) + 1.118567130000000e+02 * invT +
        T * (1.119910065000000e-03 +
             T * (-2.112193833333333e-07 +
                  T * (2.856159250000000e-11 + T * (-2.158170700000000e-15))));
      // species 7: CH3
      species[7] =
        +(+2.285717720000000e+00 - Shift) + 1.677558430000000e+04 * invT +
        T * (3.619950185000000e-03 +
             T * (-9.957144933333333e-07 +
                  T * (1.489211610000000e-10 + T * (-9.343087880000001e-15))));
      // species 8: CH4
      species[8] =
        +(+7.485149500000000e-02 - Shift) - 9.468344590000001e+03 * invT +
        T * (6.695473350000000e-03 +
             T * (-1.910952696666667e-06 +
                  T * (3.057313375000000e-10 + T * (-2.036304600000000e-14))));
      // species 9: CO
      species[9] =
        +(+2.715185610000000e+00 - Shift) - 1.415187240000000e+04 * invT +
        T * (1.031263715000000e-03 +
             T * (-3.329419236666667e-07 +
                  T * (5.751325200000000e-11 + T * (-4.072954320000000e-15))));
      // species 10: CO2
      species[10] =
        +(+3.857460290000000e+00 - Shift) - 4.875916600000000e+04 * invT +
        T * (2.207185130000000e-03 +
             T * (-7.382713466666667e-07 +
                  T * (1.308725470000000e-10 + T * (-9.441683280000000e-15))));
      // species 11: CH2O
      species[11] =
        +(+1.760690080000000e+00 - Shift) - 1.399583230000000e+04 * invT +
        T * (4.600000410000000e-03 +
             T * (-1.474196043333333e-06 +
                  T * (2.516030300000000e-10 + T * (-1.767711280000000e-14))));
      // species 12: N2
      species[12] =
        +(+2.926640000000000e+00 - Shift) - 9.227977000000000e+02 * invT +
        T * (7.439884000000000e-04 +
             T * (-1.894920000000000e-07 +
                  T * (2.524259500000000e-11 + T * (-1.350670200000000e-15))));
    }
  }
}

// compute the h/(RT) at the given temperature (Eq 20)
template <typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
speciesEnthalpy(R* species, const pele::physics::pack::identity_t<R> T)
{
  speciesEnthalpy_minus<0, R>(species, T);
}

// compute the e/(RT) at the given temperature
template <typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
speciesInternalEnergy(R* species, const pele::physics::pack::identity_t<R> T)
{
  speciesEnthalpy_minus<1, R>(species, T);
}

// compute the h/(RT) at the given temperature (Eq 20)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
speciesEnthalpy_qss(amrex::Real* species, const amrex::Real T)
{
  const amrex::Real invT = 1.0 / T;

  // species with midpoint at T=1000 kelvin
  if (T < 1000) {
    // species 0: CH2
    species[0] =
      +3.762678670000000e+00 + 4.600404010000000e+04 * invT +
      T * (4.844360715000000e-04 +
           T * (9.316328033333334e-07 +
                T * (-9.627278825000001e-10 + T * (3.374834380000000e-13))));
    // species 1: CH2(S)
    species[1] =
      +4.198604110000000e+00 + 5.049681630000000e+04 * invT +
      T * (-1.183307095000000e-03 +
           T * (2.744320733333333e-06 +
                T * (-1.672039952500000e-09 + T * (3.886294740000000e-13))));
    // species 2: HCO
    species[2] =
      +4.221185840000000e+00 + 3.839564960000000e+03 * invT +
      T * (-1.621962660000000e-03 +
           T * (4.593314866666667e-06 +
                T * (-3.328602325000000e-09 + T * (8.675377300000000e-13))));
    // species 3: CH2OH
    species[3] =
      +3.863889180000000e+00 - 3.193913670000000e+03 * invT +
      T * (2.798361520000000e-03 +
           T * (1.977572636666667e-06 +
                T * (-2.613300300000000e-09 + T * (8.739345560000000e-13))));
  } else {
    // species 0: CH2
    species[0] =
      +2.874101130000000e+00 + 4.626360400000000e+04 * invT +
      T * (1.828196460000000e-03 +
           T * (-4.696486566666667e-07 +
                T * (6.504488725000000e-11 + T * (-3.754551340000000e-15))));
    // species 1: CH2(S)
    species[1] =
      +2.292038420000000e+00 + 5.092599970000000e+04 * invT +
      T * (2.327943185000000e-03 +
           T * (-6.706398233333333e-07 +
                T * (1.044765000000000e-10 + T * (-6.794327300000000e-15))));
    // species 2: HCO
    species[2] =
      +2.772174380000000e+00 + 4.011918150000000e+03 * invT +
      T * (2.478477630000000e-03 +
           T * (-8.281520433333334e-07 +
                T * (1.472904445000000e-10 + T * (-1.067017422000000e-14))));
    // species 3: CH2OH
    species[3] =
      +3.692665690000000e+00 - 3.242506270000000e+03 * invT +
      T * (4.322883985000000e-03 +
           T * (-1.250337066666667e-06 +
                T * (1.968086590000000e-10 + T * (-1.297108402000000e-14))));
  }
}

// compute the S/R at the given temperature (Eq 21)
template <typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
speciesEntropy(R* species, const pele::physics::pack::identity_t<R> T)
{
  const R logT = log(T);

  if constexpr (pele::physics::pack::is_pack<R>) {
    namespace pk = pele::physics::pack;
    {
      const auto m0_0 = T < 1000;
      // species 0: H2
      species[0] =
        +pk::select(m0_0, 2.344331120000000e+00, 3.337279200000000e+00) * logT +
        pk::select(m0_0, 6.830102380000000e-01, -3.205023310000000e+00) +
        T *
          (pk::select(m0_0, 7.980520749999999e-03, -4.940247310000000e-05) +
           T *
             (pk::select(m0_0, -9.739075499999999e-06, 2.497283890000000e-07) +
              T *
                (pk::select(
                   m0_0, 6.719069800000000e-09, -5.985546466666667e-11) +
                 T * (pk::select(
                       m0_0, -1.844029402500000e-12, 5.006384400000000e-15)))));
      // species 1: H
      species[1] =
        +pk::select(m0_0, 2.500000000000000e+00, 2.500000010000000e+00) * logT +
        pk::select(m0_0, -4.466828530000000e-01, -4.466829140000000e-01) +
        T *
          (pk::select(m0_0, 7.053328190000000e-13, -2.308429730000000e-11) +
           T *
             (pk::select(m0_0, -9.979598200000000e-16, 8.078097400000001e-15) +
              T *
                (pk::select(
                   m0_0, 7.669387733333333e-19, -1.578384116666667e-18) +
                 T * (pk::select(
                       m0_0, -2.319330830000000e-22, 1.245493392500000e-22)))));
      // species 2: O
      species[2] =
        +pk::select(m0_0, 3.168267100000000e+00, 2.569420780000000e+00) * logT +
        pk::select(m0_0, 2.051933460000000e+00, 4.784338640000000e+00) +
        T *
          (pk::select(m0_0, -3.279318840000000e-03, -8.597411370000000e-05) +
           T * (pk::select(m0_0, 3.321531980000000e-06, 2.097422945000000e-08) +
                T * (pk::select(
                       m0_0, -2.042688746666667e-09, -3.339259966666666e-12) +
                     T * (pk::select(
                           m0_0, 5.281649275000000e-13,
                           3.070842275000000e-16)))));
      // species 3: O2
      species[3] =
        +pk::select(m0_0, 3.782456360000000e+00, 3.282537840000000e+00) * logT +
        pk::select(m0_0, 3.657675730000000e+00, 5.453231290000000e+00) +
        T *
          (pk::select(m0_0, -2.996734160000000e-03, 1.483087540000000e-03) +
           T *
             (pk::select(m0_0, 4.923651005000000e-06, -3.789833345000000e-07) +
              T *
                (pk::select(
                   m0_0, -3.227098363333333e-09, 6.982351833333333e-11) +
                 T * (pk::select(
                       m0_0, 8.109320925000000e-13, -5.417944850000000e-15)))));
      // species 4: OH
      species[4] =
        +pk::select(m0_0, 3.992015430000000e+00, 3.092887670000000e+00) * logT +
        pk::select(m0_0, -1.039254580000000e-01, 4.476696100000000e+00) +
        T *
          (pk::select(m0_0, -2.401317520000000e-03, 5.484297160000000e-04) +
           T * (pk::select(m0_0, 2.308969205000000e-06, 6.325261399999999e-08) +
                T * (pk::select(
                       m0_0, -1.293711110000000e-09, -2.931538520000000e-11) +
                     T * (pk::select(
                           m0_0, 3.410286750000000e-13,
                           2.935309400000000e-15)))));
      // species 5: H2O
      species[5] =
        +pk::select(m0_0, 4.198640560000000e+00, 3.033992490000000e+00) * logT +
        pk::select(m0_0, -8.490322080000000e-01, 4.966770100000000e+00) +
        T *
          (pk::select(m0_0, -2.036434100000000e-03, 2.176918040000000e-03) +
           T *
             (pk::select(m0_0, 3.260201055000000e-06, -8.203625899999999e-08) +
              T *
                (pk::select(
                   m0_0, -1.829323540000000e-09, -3.234732900000000e-11) +
                 T * (pk::select(
                       m0_0, 4.429945425000000e-13, 4.205024800000000e-15)))));
      // species 6: HO2
      species[6] =
        +pk::select(m0_0, 4.301798010000000e+00, 4.017210900000000e+00) * logT +
        pk::select(m0_0, 3.716662450000000e+00, 3.785102150000000e+00) +
        T *
          (pk::select(m0_0, -4.749120510000000e-03, 2.239820130000000e-03) +
           T *
             (pk::select(m0_0, 1.057914455000000e-05, -3.168290750000000e-07) +
              T *
                (pk::select(
                   m0_0, -8.092129800000001e-09, 3.808212333333334e-11) +
                 T * (pk::select(
                       m0_0, 2.323062810000000e-12, -2.697713375000000e-15)))));
      // species 7: CH3
      species[7] =
        +pk::select(m0_0, 3.673590400000000e+00, 2.285717720000000e+00) * logT +
        pk::select(m0_0, 1.604564330000000e+00, 8.480071790000000e+00) +
        T *
          (pk::select(m0_0, 2.010951750000000e-03, 7.239900370000000e-03) +
           T *
             (pk::select(m0_0, 2.865109280000000e-06, -1.493571740000000e-06) +
              T *
                (pk::select(
                   m0_0, -2.290391416666667e-09, 1.985615480000000e-10) +
                 T * (pk::select(
                       m0_0, 6.359643350000000e-13, -1.167885985000000e-14)))));
      // species 8: CH4
      species[8] =
        +pk::select(m0_0, 5.149876130000000e+00, 7.485149500000000e-02) * logT +
        pk::select(m0_0, -4.641303760000000e+00, 1.843731800000000e+01) +
        T *
          (pk::select(m0_0, -1.367097880000000e-02, 1.339094670000000e-02) +
           T *
             (pk::select(m0_0, 2.459002995000000e-05, -2.866429045000000e-06) +
              T *
                (pk::select(
                   m0_0, -1.615810086666667e-08, 4.076417833333333e-10) +
                 T * (pk::select(
                       m0_0, 4.167348900000000e-12, -2.545380750000000e-14)))));
      // species 9: CO
      species[9] =
        +pk::select(m0_0, 3.579533470000000e+00, 2.715185610000000e+00) * logT +
        pk::select(m0_0, 3.508409280000000e+00, 7.818687720000000e+00) +
        T * (pk::select(m0_0, -6.103536800000000e-04, 2.062527430000000e-03) +
             T * (pk::select(
                    m0_0, 5.084071650000000e-07, -4.994128855000000e-07) +
                  T * (pk::select(
                         m0_0, 3.023352946666667e-10, 7.668433600000000e-11) +
                       T * (pk::select(
                             m0_0, -2.261061247500000e-13,
                             -5.091192900000000e-15)))));
      // species 10: CO2
      species[10] =
        +pk::select(m0_0, 2.356773520000000e+00, 3.857460290000000e+00) * logT +
        pk::select(m0_0, 9.901052220000000e+00, 2.271638060000000e+00) +
        T * (pk::select(m0_0, 8.984596770000000e-03, 4.414370260000000e-03) +
             T * (pk::select(
                    m0_0, -3.561781345000000e-06, -1.107407020000000e-06) +
                  T * (pk::select(
                         m0_0, 8.197300733333333e-10, 1.744967293333334e-10) +
                       T * (pk::select(
                             m0_0, -3.592488700000000e-14,
                             -1.180210410000000e-14)))));
      // species 11: CH2O
      species[11] =
        +pk::select(m0_0, 4.793723150000000e+00, 1.760690080000000e+00) * logT +
        pk::select(m0_0, 6.028129000000000e-01, 1.365632300000000e+01) +
        T *
          (pk::select(m0_0, -9.908333690000000e-03, 9.200000820000000e-03) +
           T *
             (pk::select(m0_0, 1.866100040000000e-05, -2.211294065000000e-06) +
              T *
                (pk::select(
                   m0_0, -1.264284203333333e-08, 3.354707066666666e-10) +
                 T * (pk::select(
                       m0_0, 3.294316300000000e-12, -2.209639100000000e-14)))));
      // species 12: N2
      species[12] =
        +pk::select(m0_0, 3.298677000000000e+00, 2.926640000000000e+00) * logT +
        pk::select(m0_0, 3.950372000000000e+00, 5.980528000000000e+00) +
        T * (pk::select(m0_0, 1.408240400000000e-03, 1.487976800000000e-03) +
             T * (pk::select(
                    m0_0, -1.981611000000000e-06, -2.842380000000000e-07) +
                  T * (pk::select(
                         m0_0, 1.880505000000000e-09, 3.365679333333333e-11) +
                       T * (pk::select(
                             m0_0, -6.112135000000000e-13,
                             -1.688337750000000e-15)))));
    }
  } else {

    // species with midpoint at T=1000 kelvin
    if (T < 1000) {
      // species 0: H2
      species[0] =
        +2.344331120000000e+00 * logT + 6.830102380000000e-01 +
        T * (7.980520749999999e-03 +
             T * (-9.739075499999999e-06 +
                  T * (6.719069800000000e-09 + T * (-1.844029402500000e-12))));
      // species 1: H
      species[1] =
        +2.500000000000000e+00 * logT - 4.466828530000000e-01 +
        T * (7.053328190000000e-13 +
             T * (-9.979598200000000e-16 +
                  T * (7.669387733333333e-19 + T * (-2.319330830000000e-22))));
      // species 2: O
      species[2] =
        +3.168267100000000e+00 * logT + 2.051933460000000e+00 +
        T * (-3.279318840000000e-03 +
             T * (3.321531980000000e-06 +
                  T * (-2.042688746666667e-09 + T * (5.281649275000000e-13))));
      // species 3: O2
      species[3] =
        +3.782456360000000e+00 * logT + 3.657675730000000e+00 +
        T * (-2.996734160000000e-03 +
             T * (4.923651005000000e-06 +
                  T * (-3.227098363333333e-09 + T * (8.109320925000000e-13))));
      // species 4: OH
      species[4] =
        +3.992015430000000e+00 * logT - 1.039254580000000e-01 +
        T * (-2.401317520000000e-03 +
             T * (2.308969205000000e-06 +
                  T * (-1.293711110000000e-09 + T * (3.410286750000000e-13))));
      // species 5: H2O
      species[5] =
        +4.198640560000000e+00 * logT - 8.490322080000000e-01 +
        T * (-2.036434100000000e-03 +
             T * (3.260201055000000e-06 +
                  T * (-1.829323540000000e-09 + T * (4.429945425000000e-13))));
      // species 6: HO2
      species[6] =
        +4.301798010000000e+00 * logT + 3.716662450000000e+00 +
        T * (-4.749120510000000e-03 +
             T * (1.057914455000000e-05 +
                  T * (-8.092129800000001e-09 + T * (2.323062810000000e-12))));
      // species 7: CH3
      species[7] =
        +3.673590400000000e+00 * logT + 1.604564330000000e+00 +
        T * (2.010951750000000e-03 +
             T * (2.865109280000000e-06 +
                  T * (-2.290391416666667e-09 + T * (6.359643350000000e-13))));
      // species 8: CH4
      species[8] =
        +5.149876130000000e+00 * logT - 4.641303760000000e+00 +
        T * (-1.367097880000000e-02 +
             T * (2.459002995000000e-05 +
                  T * (-1.615810086666667e-08 + T * (4.167348900000000e-12))));
      // species 9: CO
      species[9] =
        +3.579533470000000e+00 * logT + 3.508409280000000e+00 +
        T * (-6.103536800000000e-04 +
             T * (5.084071650000000e-07 +
                  T * (3.023352946666667e-10 + T * (-2.261061247500000e-13))));
      // species 10: CO2
      species[10] =
        +2.356773520000000e+00 * logT + 9.901052220000000e+00 +
        T * (8.984596770000000e-03 +
             T * (-3.561781345000000e-06 +
                  T * (8.197300733333333e-10 + T * (-3.592488700000000e-14))));
      // species 11: CH2O
      species[11] =
        +4.793723150000000e+00 * logT + 6.028129000000000e-01 +
        T * (-9.908333690000000e-03 +
             T * (1.866100040000000e-05 +
                  T * (-1.264284203333333e-08 + T * (3.294316300000000e-12))));
      // species 12: N2
      species[12] =
        +3.298677000000000e+00 * logT + 3.950372000000000e+00 +
        T * (1.408240400000000e-03 +
             T * (-1.981611000000000e-06 +
                  T * (1.880505000000000e-09 + T * (-6.112135000000000e-13))));
    } else {
      // species 0: H2
      species[0] =
        +3.337279200000000e+00 * logT - 3.205023310000000e+00 +
        T * (-4.940247310000000e-05 +
             T * (2.497283890000000e-07 +
                  T * (-5.985546466666667e-11 + T * (5.006384400000000e-15))));
      // species 1: H
      species[1] =
        +2.500000010000000e+00 * logT - 4.466829140000000e-01 +
        T * (-2.308429730000000e-11 +
             T * (8.078097400000001e-15 +
                  T * (-1.578384116666667e-18 + T * (1.245493392500000e-22))));
      // species 2: O
      species[2] =
        +2.569420780000000e+00 * logT + 4.784338640000000e+00 +
        T * (-8.597411370000000e-05 +
             T * (2.097422945000000e-08 +
                  T * (-3.339259966666666e-12 + T * (3.070842275000000e-16))));
      // species 3: O2
      species[3] =
        +3.282537840000000e+00 * logT + 5.453231290000000e+00 +
        T * (1.483087540000000e-03 +
             T * (-3.789833345000000e-07 +
                  T * (6.982351833333333e-11 + T * (-5.417944850000000e-15))));
      // species 4: OH
      species[4] =
        +3.092887670000000e+00 * logT + 4.476696100000000e+00 +
        T * (5.484297160000000e-04 +
             T * (6.325261399999999e-08 +
                  T * (-2.931538520000000e-11 + T * (2.935309400000000e-15))));
      // species 5: H2O
      species[5] =
        +3.033992490000000e+00 * logT + 4.966770100000000e+00 +
        T * (2.176918040000000e-03 +
             T * (-8.203625899999999e-08 +
                  T * (-3.234732900000000e-11 + T * (4.205024800000000e-15))));
      // species 6: HO2
      species[6] =
        +4.017210900000000e+00 * logT + 3.785102150000000e+00 +
        T * (2.239820130000000e-03 +
             T * (-3.168290750000000e-07 +
                  T * (3.808212333333334e-11 + T * (-2.697713375000000e-15))));
      // species 7: CH3
      species[7] =
        +2.285717720000000e+00 * logT + 8.480071790000000e+00 +
        T * (7.239900370000000e-03 +
             T * (-1.493571740000000e-06 +
                  T * (1.985615480000000e-10 + T * (-1.167885985000000e-14))));
      // species 8: CH4
      species[8] =
        +7.485149500000000e-02 * logT + 1.843731800000000e+01 +
        T * (1.339094670000000e-02 +
             T * (-2.866429045000000e-06 +
                  T * (4.076417833333333e-10 + T * (-2.545380750000000e-14))));
      // species 9: CO
      species[9] =
        +2.715185610000000e+00 * logT + 7.818687720000000e+00 +
        T * (2.062527430000000e-03 +
             T * (-4.994128855000000e-07 +
                  T * (7.668433600000000e-11 + T * (-5.091192900000000e-15))));
      // species 10: CO2
      species[10] =
        +3.857460290000000e+00 * logT + 2.271638060000000e+00 +
        T * (4.414370260000000e-03 +
             T * (-1.107407020000000e-06 +
                  T * (1.744967293333334e-10 + T * (-1.180210410000000e-14))));
      // species 11: CH2O
      species[11] =
        +1.760690080000000e+00 * logT + 1.365632300000000e+01 +
        T * (9.200000820000000e-03 +
             T * (-2.211294065000000e-06 +
                  T * (3.354707066666666e-10 + T * (-2.209639100000000e-14))));
      // species 12: N2
      species[12] =
        +2.926640000000000e+00 * logT + 5.980528000000000e+00 +
        T * (1.487976800000000e-03 +
             T * (-2.842380000000000e-07 +
                  T * (3.365679333333333e-11 + T * (-1.688337750000000e-15))));
    }
  }
}

// compute d(Cp/R)/dT and d(Cv/R)/dT at the given temperature
template <typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
dcvpRdT(R* species, const pele::physics::pack::identity_t<R> T)
{

  if constexpr (pele::physics::pack::is_pack<R>) {
    namespace pk = pele::physics::pack;
    {
      const auto m0_0 = T < 1000;
      // species 0: H2
      species[0] =
        +pk::select(m0_0, 7.980520749999999e-03, -4.940247310000000e-05) +
        T * (pk::select(m0_0, -3.895630200000000e-05, 9.989135559999999e-07) +
             T * (pk::select(
                    m0_0, 6.047162820000000e-08, -5.386991820000000e-10) +
                  T * (pk::select(
                        m0_0, -2.950447044000000e-11, 8.010215040000000e-14))));
      // species 1: H
      species[1] =
        +pk::select(m0_0, 7.053328190000000e-13, -2.308429730000000e-11) +
        T * (pk::select(m0_0, -3.991839280000000e-15, 3.231238960000000e-14) +
             T * (pk::select(
                    m0_0, 6.902448959999999e-18, -1.420545705000000e-17) +
                  T * (pk::select(
                        m0_0, -3.710929328000000e-21, 1.992789428000000e-21))));
      // species 2: O
      species[2] =
        +pk::select(m0_0, -3.279318840000000e-03, -8.597411370000000e-05) +
        T * (pk::select(m0_0, 1.328612792000000e-05, 8.389691780000000e-08) +
             T * (pk::select(
                    m0_0, -1.838419872000000e-08, -3.005333970000000e-11) +
                  T * (pk::select(
                        m0_0, 8.450638840000000e-12, 4.913347640000000e-15))));
      // species 3: O2
      species[3] =
        +pk::select(m0_0, -2.996734160000000e-03, 1.483087540000000e-03) +
        T * (pk::select(m0_0, 1.969460402000000e-05, -1.515933338000000e-06) +
             T * (pk::select(
                    m0_0, -2.904388527000000e-08, 6.284116650000000e-10) +
                  T * (pk::select(
                        m0_0, 1.297491348000000e-11, -8.668711760000000e-14))));
      // species 4: OH
      species[4] =
        +pk::select(m0_0, -2.401317520000000e-03, 5.484297160000000e-04) +
        T * (pk::select(m0_0, 9.235876819999999e-06, 2.530104560000000e-07) +
             T * (pk::select(
                    m0_0, -1.164339999000000e-08, -2.638384668000000e-10) +
                  T * (pk::select(
                        m0_0, 5.456458800000000e-12, 4.696495040000000e-14))));
      // species 5: H2O
      species[5] =
        +pk::select(m0_0, -2.036434100000000e-03, 2.176918040000000e-03) +
        T * (pk::select(m0_0, 1.304080422000000e-05, -3.281450360000000e-07) +
             T * (pk::select(
                    m0_0, -1.646391186000000e-08, -2.911259610000000e-10) +
                  T * (pk::select(
                        m0_0, 7.087912680000000e-12, 6.728039680000000e-14))));
      // species 6: HO2
      species[6] =
        +pk::select(m0_0, -4.749120510000000e-03, 2.239820130000000e-03) +
        T * (pk::select(m0_0, 4.231657820000000e-05, -1.267316300000000e-06) +
             T * (pk::select(
                    m0_0, -7.282916820000000e-08, 3.427391100000000e-10) +
                  T * (pk::select(
                        m0_0, 3.716900496000000e-11, -4.316341400000000e-14))));
      // species 7: CH3
      species[7] =
        +pk::select(m0_0, 2.010951750000000e-03, 7.239900370000000e-03) +
        T * (pk::select(m0_0, 1.146043712000000e-05, -5.974286960000000e-06) +
             T * (pk::select(
                    m0_0, -2.061352275000000e-08, 1.787053932000000e-09) +
                  T * (pk::select(
                        m0_0, 1.017542936000000e-11, -1.868617576000000e-13))));
      // species 8: CH4
      species[8] =
        +pk::select(m0_0, -1.367097880000000e-02, 1.339094670000000e-02) +
        T * (pk::select(m0_0, 9.836011980000000e-05, -1.146571618000000e-05) +
             T * (pk::select(
                    m0_0, -1.454229078000000e-07, 3.668776050000000e-09) +
                  T * (pk::select(
                        m0_0, 6.667758240000000e-11, -4.072609200000000e-13))));
      // species 9: CO
      species[9] =
        +pk::select(m0_0, -6.103536800000000e-04, 2.062527430000000e-03) +
        T *
          (pk::select(m0_0, 2.033628660000000e-06, -1.997651542000000e-06) +
           T * (pk::select(m0_0, 2.721017652000000e-09, 6.901590240000000e-10) +
                T * (pk::select(
                      m0_0, -3.617697996000000e-12, -8.145908640000000e-14))));
      // species 10: CO2
      species[10] =
        +pk::select(m0_0, 8.984596770000000e-03, 4.414370260000000e-03) +
        T *
          (pk::select(m0_0, -1.424712538000000e-05, -4.429628080000000e-06) +
           T * (pk::select(m0_0, 7.377570659999999e-09, 1.570470564000000e-09) +
                T * (pk::select(
                      m0_0, -5.747981920000000e-13, -1.888336656000000e-13))));
      // species 11: CH2O
      species[11] =
        +pk::select(m0_0, -9.908333690000000e-03, 9.200000820000000e-03) +
        T * (pk::select(m0_0, 7.464400160000000e-05, -8.845176259999999e-06) +
             T * (pk::select(
                    m0_0, -1.137855783000000e-07, 3.019236360000000e-09) +
                  T * (pk::select(
                        m0_0, 5.270906080000000e-11, -3.535422560000000e-13))));
      // species 12: N2
      species[12] =
        +pk::select(m0_0, 1.408240400000000e-03, 1.487976800000000e-03) +
        T *
          (pk::select(m0_0, -7.926444000000000e-06, -1.136952000000000e-06) +
           T * (pk::select(m0_0, 1.692454500000000e-08, 3.029111400000000e-10) +
                T * (pk::select(
                      m0_0, -9.779416000000000e-12, -2.701340400000000e-14))));
    }
  } else {

    // species with midpoint at T=1000 kelvin
    if (T < 1000) {
      // species 0: H2
      species[0] =
        +7.980520749999999e-03 +
        T * (-3.895630200000000e-05 +
             T * (6.047162820000000e-08 + T * (-2.950447044000000e-11)));
      // species 1: H
      species[1] =
        +7.053328190000000e-13 +
        T * (-3.991839280000000e-15 +
             T * (6.902448959999999e-18 + T * (-3.710929328000000e-21)));
      // species 2: O
      species[2] =
        -3.279318840000000e-03 +
        T * (1.328612792000000e-05 +
             T * (-1.838419872000000e-08 + T * (8.450638840000000e-12)));
      // species 3: O2
      species[3] =
        -2.996734160000000e-03 +
        T * (1.969460402000000e-05 +
             T * (-2.904388527000000e-08 + T * (1.297491348000000e-11)));
      // species 4: OH
      species[4] =
        -2.401317520000000e-03 +
        T * (9.235876819999999e-06 +
             T * (-1.164339999000000e-08 + T * (5.456458800000000e-12)));
      // species 5: H2O
      species[5] =
        -2.036434100000000e-03 +
        T * (1.304080422000000e-05 +
             T * (-1.646391186000000e-08 + T * (7.087912680000000e-12)));
      // species 6: HO2
      species[6] =
        -4.749120510000000e-03 +
        T * (4.231657820000000e-05 +
             T * (-7.282916820000000e-08 + T * (3.716900496000000e-11)));
      // species 7: CH3
      species[7] =
        +2.010951750000000e-03 +
        T * (1.146043712000000e-05 +
             T * (-2.061352275000000e-08 + T * (1.017542936000000e-11)));
      // species 8: CH4
      species[8] =
        -1.367097880000000e-02 +
        T * (9.836011980000000e-05 +
             T * (-1.454229078000000e-07 + T * (6.667758240000000e-11)));
      // species 9: CO
      species[9] =
        -6.103536800000000e-04 +
        T * (2.033628660000000e-06 +
             T * (2.721017652000000e-09 + T * (-3.617697996000000e-12)));
      // species 10: CO2
      species[10] =
        +8.984596770000000e-03 +
        T * (-1.424712538000000e-05 +
             T * (7.377570659999999e-09 + T * (-5.747981920000000e-13)));
      // species 11: CH2O
      species[11] =
        -9.908333690000000e-03 +
        T * (7.464400160000000e-05 +
             T * (-1.137855783000000e-07 + T * (5.270906080000000e-11)));
      // species 12: N2
      species[12] =
        +1.408240400000000e-03 +
        T * (-7.926444000000000e-06 +
             T * (1.692454500000000e-08 + T * (-9.779416000000000e-12)));
    } else {
      // species 0: H2
      species[0] =
        -4.940247310000000e-05 +
        T * (9.989135559999999e-07 +
             T * (-5.386991820000000e-10 + T * (8.010215040000000e-14)));
      // species 1: H
      species[1] =
        -2.308429730000000e-11 +
        T * (3.231238960000000e-14 +
             T * (-1.420545705000000e-17 + T * (1.992789428000000e-21)));
      // species 2: O
      species[2] =
        -8.597411370000000e-05 +
        T * (8.389691780000000e-08 +
             T * (-3.005333970000000e-11 + T * (4.913347640000000e-15)));
      // species 3: O2
      species[3] =
        +1.483087540000000e-03 +
        T * (-1.515933338000000e-06 +
             T * (6.284116650000000e-10 + T * (-8.668711760000000e-14)));
      // species 4: OH
      species[4] =
        +5.484297160000000e-04 +
        T * (2.530104560000000e-07 +
             T * (-2.638384668000000e-10 + T * (4.696495040000000e-14)));
      // species 5: H2O
      species[5] =
        +2.176918040000000e-03 +
        T * (-3.281450360000000e-07 +
             T * (-2.911259610000000e-10 + T * (6.728039680000000e-14)));
      // species 6: HO2
      species[6] =
        +2.239820130000000e-03 +
        T * (-1.267316300000000e-06 +
             T * (3.427391100000000e-10 + T * (-4.316341400000000e-14)));
      // species 7: CH3
      species[7] =
        +7.239900370000000e-03 +
        T * (-5.974286960000000e-06 +
             T * (1.787053932000000e-09 + T * (-1.868617576000000e-13)));
      // species 8: CH4
      species[8] =
        +1.339094670000000e-02 +
        T * (-1.146571618000000e-05 +
             T * (3.668776050000000e-09 + T * (-4.072609200000000e-13)));
      // species 9: CO
      species[9] =
        +2.062527430000000e-03 +
        T * (-1.997651542000000e-06 +
             T * (6.901590240000000e-10 + T * (-8.145908640000000e-14)));
      // species 10: CO2
      species[10] =
        +4.414370260000000e-03 +
        T * (-4.429628080000000e-06 +
             T * (1.570470564000000e-09 + T * (-1.888336656000000e-13)));
      // species 11: CH2O
      species[11] =
        +9.200000820000000e-03 +
        T * (-8.845176259999999e-06 +
             T * (3.019236360000000e-09 + T * (-3.535422560000000e-13)));
      // species 12: N2
      species[12] =
        +1.487976800000000e-03 +
        T * (-1.136952000000000e-06 +
             T * (3.029111400000000e-10 + T * (-2.701340400000000e-14)));
    }
  }
}

// Returns the mean specific heat at CP (Eq. 33)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCPBL(const amrex::Real T, const amrex::Real x[], amrex::Real& cpbl)
{
  amrex::Real result = 0;
  amrex::Real cpor[13]; //  temporary storage
  cp_R(cpor, T);

  // perform dot product
  for (int id = 0; id < 13; ++id) {
    result += x[id] * cpor[id];
  }

  cpbl = result * 8.31446261815324e+07;
}

// the mean specific heat at CP, minus Shift times R/W (Eq. 34)
template <int Shift>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCPBS_minus(const amrex::Real T, const amrex::Real y[], amrex::Real& cpbs)
{
  amrex::Real result = 0.0;

  // species with midpoint at T=1000 kelvin
  if (T < 1000) {
    // species 0: H2
    result +=
      y[0] *
      (+(+2.344331120000000e+00 - Shift) +
       T * (7.980520749999999e-03 +
            T * (-1.947815100000000e-05 +
                 T * (2.015720940000000e-08 + T * (-7.376117610000001e-12))))) *
      0.4960317460317460;
    // species 1: H
    result +=
      y[1] *
      (+(+2.500000000000000e+00 - Shift) +
       T * (7.053328190000000e-13 +
            T * (-1.995919640000000e-15 +
                 T * (2.300816320000000e-18 + T * (-9.277323320000001e-22))))) *
      0.9920634920634921;
    // species 2: O
    result +=
      y[2] *
      (+(+3.168267100000000e+00 - Shift) +
       T * (-3.279318840000000e-03 +
            T * (6.643063960000000e-06 +
                 T * (-6.128066240000000e-09 + T * (2.112659710000000e-12))))) *
      0.0625039064941559;
    // species 3: O2
    result +=
      y[3] *
      (+(+3.782456360000000e+00 - Shift) +
       T * (-2.996734160000000e-03 +
            T * (9.847302010000000e-06 +
                 T * (-9.681295090000001e-09 + T * (3.243728370000000e-12))))) *
      0.0312519532470779;
    // species 4: OH
    result +=
      y[4] *
      (+(+3.992015430000000e+00 - Shift) +
       T * (-2.401317520000000e-03 +
            T * (4.617938410000000e-06 +
                 T * (-3.881133330000000e-09 + T * (1.364114700000000e-12))))) *
      0.0587993179279120;
    // species 5: H2O
    result +=
      y[5] *
      (+(+4.198640560000000e+00 - Shift) +
       T * (-2.036434100000000e-03 +
            T * (6.520402110000000e-06 +
                 T * (-5.487970620000000e-09 + T * (1.771978170000000e-12))))) *
      0.0555092978073827;
    // species 6: HO2
    result +=
      y[6] *
      (+(+4.301798010000000e+00 - Shift) +
       T * (-4.749120510000000e-03 +
            T * (2.115828910000000e-05 +
                 T * (-2.427638940000000e-08 + T * (9.292251240000000e-12))))) *
      0.0302975216627280;
    // species 7: CH3
    result +=
      y[7] *
      (+(+3.673590400000000e+00 - Shift) +
       T * (2.010951750000000e-03 +
            T * (5.730218560000000e-06 +
                 T * (-6.871174250000000e-09 + T * (2.543857340000000e-12))))) *
      0.0665114732291320;
    // species 8: CH4
    result +=
      y[8] *
      (+(+5.149876130000000e+00 - Shift) +
       T * (-1.367097880000000e-02 +
            T * (4.918005990000000e-05 +
                 T * (-4.847430260000000e-08 + T * (1.666939560000000e-11))))) *
      0.0623324814560868;
    // species 9: CO
    result +=
      y[9] *
      (+(+3.579533470000000e+00 - Shift) +
       T * (-6.103536800000000e-04 +
            T * (1.016814330000000e-06 +
                 T * (9.070058840000000e-10 + T * (-9.044244990000000e-13))))) *
      0.0357015351660121;
    // species 10: CO2
    result +=
      y[10] *
      (+(+2.356773520000000e+00 - Shift) +
       T * (8.984596770000000e-03 +
            T * (-7.123562690000000e-06 +
                 T * (2.459190220000000e-09 + T * (-1.436995480000000e-13))))) *
      0.0227226249176305;
    // species 11: CH2O
    result +=
      y[11] *
      (+(+4.793723150000000e+00 - Shift) +
       T * (-9.908333690000000e-03 +
            T * (3.732200080000000e-05 +
                 T * (-3.792852610000000e-08 + T * (1.317726520000000e-11))))) *
      0.0333044694598015;
    // species 12: N2
    result +=
      y[12] *
      (+(+3.298677000000000e+00 - Shift) +
       T * (1.408240400000000e-03 +
            T * (-3.963222000000000e-06 +
                 T * (5.641515000000000e-09 + T * (-2.444854000000000e-12))))) *
      0.0356964374955379;
  } else {
    // species 0: H2
    result +=
      y[0] *
      (+(+3.337279200000000e+00 - Shift) +
       T * (-4.940247310000000e-05 +
            T * (4.994567780000000e-07 +
                 T * (-1.795663940000000e-10 + T * (2.002553760000000e-14))))) *
      0.4960317460317460;
    // species 1: H
    result +=
      y[1] *
      (+(+2.500000010000000e+00 - Shift) +
       T * (-2.308429730000000e-11 +
            T * (1.615619480000000e-14 +
                 T * (-4.735152350000000e-18 + T * (4.981973570000000e-22))))) *
      0.9920634920634921;
    // species 2: O
    result +=
      y[2] *
      (+(+2.569420780000000e+00 - Shift) +
       T * (-8.597411370000000e-05 +
            T * (4.194845890000000e-08 +
                 T * (-1.001777990000000e-11 + T * (1.228336910000000e-15))))) *
      0.0625039064941559;
    // species 3: O2
    result +=
      y[3] *
      (+(+3.282537840000000e+00 - Shift) +
       T * (1.483087540000000e-03 +
            T * (-7.579666690000000e-07 +
                 T * (2.094705550000000e-10 + T * (-2.167177940000000e-14))))) *
      0.0312519532470779;
    // species 4: OH
    result +=
      y[4] *
      (+(+3.092887670000000e+00 - Shift) +
       T * (5.484297160000000e-04 +
            T * (1.265052280000000e-07 +
                 T * (-8.794615559999999e-11 + T * (1.174123760000000e-14))))) *
      0.0587993179279120;
    // species 5: H2O
    result +=
      y[5] *
      (+(+3.033992490000000e+00 - Shift) +
       T * (2.176918040000000e-03 +
            T * (-1.640725180000000e-07 +
                 T * (-9.704198700000000e-11 + T * (1.682009920000000e-14))))) *
      0.0555092978073827;
    // species 6: HO2
    result +=
      y[6] *
      (+(+4.017210900000000e+00 - Shift) +
       T * (2.239820130000000e-03 +
            T * (-6.336581500000000e-07 +
                 T * (1.142463700000000e-10 + T * (-1.079085350000000e-14))))) *
      0.0302975216627280;
    // species 7: CH3
    result +=
      y[7] *
      (+(+2.285717720000000e+00 - Shift) +
       T * (7.239900370000000e-03 +
            T * (-2.987143480000000e-06 +
                 T * (5.956846440000000e-10 + T * (-4.671543940000000e-14))))) *
      0.0665114732291320;
    // species 8: CH4
    result +=
      y[8] *
      (+(+7.485149500000000e-02 - Shift) +
       T * (1.339094670000000e-02 +
            T * (-5.732858090000000e-06 +
                 T * (1.222925350000000e-09 + T * (-1.018152300000000e-13))))) *
      0.0623324814560868;
    // species 9: CO
    result +=
      y[9] *
      (+(+2.715185610000000e+00 - Shift) +
       T * (2.062527430000000e-03 +
            T * (-9.988257710000001e-07 +
                 T * (2.300530080000000e-10 + T * (-2.036477160000000e-14))))) *
      0.0357015351660121;
    // species 10: CO2
    result +=
      y[10] *
      (+(+3.857460290000000e+00 - Shift) +
       T * (4.414370260000000e-03 +
            T * (-2.214814040000000e-06 +
                 T * (5.234901880000001e-10 + T * (-4.720841640000000e-14))))) *
      0.0227226249176305;
    // species 11: CH2O
    result +=
      y[11] *
      (+(+1.760690080000000e+00 - Shift) +
       T * (9.200000820000000e-03 +
            T * (-4.422588130000000e-06 +
                 T * (1.006412120000000e-09 + T * (-8.838556400000001e-14))))) *
      0.0333044694598015;
    // species 12: N2
    result +=
      y[12] *
      (+(+2.926640000000000e+00 - Shift) +
       T * (1.487976800000000e-03 +
            T * (-5.684760000000000e-07 +
                 T * (1.009703800000000e-10 + T * (-6.753351000000000e-15))))) *
      0.0356964374955379;
  }

  cpbs = result * 8.31446261815324e+07;
}

// Returns the mean specific heat at CP (Eq. 34)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCPBS(const amrex::Real T, const amrex::Real y[], amrex::Real& cpbs)
{
  CKCPBS_minus<0>(T, y, cpbs);
}

// Returns the mean specific heat at CV (Eq. 35)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCVBL(const amrex::Real T, const amrex::Real x[], amrex::Real& cvbl)
{
  amrex::Real result = 0;
  amrex::Real cvor[13]; //  temporary storage
  cv_R(cvor, T);

  // perform dot product
  for (int id = 0; id < 13; ++id) {
    result += x[id] * cvor[id];
  }

  cvbl = result * 8.31446261815324e+07;
}

// Returns the mean specific heat at CV (Eq. 36)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCVBS(const amrex::Real T, const amrex::Real y[], amrex::Real& cvbs)
{
  CKCPBS_minus<1>(T, y, cvbs);
}

// Returns the mean enthalpy of the mixture in molar units
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKHBML(const amrex::Real T, const amrex::Real x[], amrex::Real& hbml)
{
  amrex::Real result = 0;
  amrex::Real hml[13];                       //  temporary storage
  amrex::Real RT = 8.31446261815324e+07 * T; // R*T
  speciesEnthalpy(hml, T);

  // perform dot product
  for (int id = 0; id < 13; ++id) {
    result += x[id] * hml[id];
  }

  hbml = result * RT;
}

// mean enthalpy of mixture in mass units, minus Shift times RT/W
template <int Shift>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKHBMS_minus(const amrex::Real T, const amrex::Real y[], amrex::Real& hbms)
{
  amrex::Real result = 0.0;
  const amrex::Real invT = 1.0 / T;

  // species with midpoint at T=1000 kelvin
  if (T < 1000) {
    // species 0: H2
    result +=
      y[0] *
      (+(+2.344331120000000e+00 - Shift) - 9.179351730000000e+02 * invT +
       T * (3.990260375000000e-03 +
            T * (-6.492717000000000e-06 +
                 T * (5.039302350000000e-09 + T * (-1.475223522000000e-12))))) *
      0.4960317460317460;
    // species 1: H
    result +=
      y[1] *
      (+(+2.500000000000000e+00 - Shift) + 2.547365990000000e+04 * invT +
       T * (3.526664095000000e-13 +
            T * (-6.653065466666667e-16 +
                 T * (5.752040800000000e-19 + T * (-1.855464664000000e-22))))) *
      0.9920634920634921;
    // species 2: O
    result +=
      y[2] *
      (+(+3.168267100000000e+00 - Shift) + 2.912225920000000e+04 * invT +
       T * (-1.639659420000000e-03 +
            T * (2.214354653333333e-06 +
                 T * (-1.532016560000000e-09 + T * (4.225319420000000e-13))))) *
      0.0625039064941559;
    // species 3: O2
    result +=
      y[3] *
      (+(+3.782456360000000e+00 - Shift) - 1.063943560000000e+03 * invT +
       T * (-1.498367080000000e-03 +
            T * (3.282434003333333e-06 +
                 T * (-2.420323772500000e-09 + T * (6.487456740000000e-13))))) *
      0.0312519532470779;
    // species 4: OH
    result +=
      y[4] *
      (+(+3.992015430000000e+00 - Shift) + 3.615080560000000e+03 * invT +
       T * (-1.200658760000000e-03 +
            T * (1.539312803333333e-06 +
                 T * (-9.702833325000000e-10 + T * (2.728229400000000e-13))))) *
      0.0587993179279120;
    // species 5: H2O
    result +=
      y[5] *
      (+(+4.198640560000000e+00 - Shift) - 3.029372670000000e+04 * invT +
       T * (-1.018217050000000e-03 +
            T * (2.173467370000000e-06 +
                 T * (-1.371992655000000e-09 + T * (3.543956340000000e-13))))) *
      0.0555092978073827;
    // species 6: HO2
    result +=
      y[6] *
      (+(+4.301798010000000e+00 - Shift) + 2.948080400000000e+02 * invT +
       T * (-2.374560255000000e-03 +
            T * (7.052763033333333e-06 +
                 T * (-6.069097350000000e-09 + T * (1.858450248000000e-12))))) *
      0.0302975216627280;
    // species 7: CH3
    result +=
      y[7] *
      (+(+3.673590400000000e+00 - Shift) + 1.644499880000000e+04 * invT +
       T * (1.005475875000000e-03 +
            T * (1.910072853333334e-06 +
                 T * (-1.717793562500000e-09 + T * (5.087714680000000e-13))))) *
      0.0665114732291320;
    // species 8: CH4
    result +=
      y[8] *
      (+(+5.149876130000000e+00 - Shift) - 1.024664760000000e+04 * invT +
       T * (-6.835489400000000e-03 +
            T * (1.639335330000000e-05 +
                 T * (-1.211857565000000e-08 + T * (3.333879120000000e-12))))) *
      0.0623324814560868;
    // species 9: CO
    result +=
      y[9] *
      (+(+3.579533470000000e+00 - Shift) - 1.434408600000000e+04 * invT +
       T * (-3.051768400000000e-04 +
            T * (3.389381100000000e-07 +
                 T * (2.267514710000000e-10 + T * (-1.808848998000000e-13))))) *
      0.0357015351660121;
    // species 10: CO2
    result +=
      y[10] *
      (+(+2.356773520000000e+00 - Shift) - 4.837196970000000e+04 * invT +
       T * (4.492298385000000e-03 +
            T * (-2.374520896666666e-06 +
                 T * (6.147975550000000e-10 + T * (-2.873990960000000e-14))))) *
      0.0227226249176305;
    // species 11: CH2O
    result +=
      y[11] *
      (+(+4.793723150000000e+00 - Shift) - 1.430895670000000e+04 * invT +
       T * (-4.954166845000000e-03 +
            T * (1.244066693333333e-05 +
                 T * (-9.482131524999999e-09 + T * (2.635453040000000e-12))))) *
      0.0333044694598015;
    // species 12: N2
    result +=
      y[12] *
      (+(+3.298677000000000e+00 - Shift) - 1.020899900000000e+03 * invT +
       T * (7.041202000000000e-04 +
            T * (-1.321074000000000e-06 +
                 T * (1.410378750000000e-09 + T * (-4.889707999999999e-13))))) *
      0.0356964374955379;
  } else {
    // species 0: H2
    result +=
      y[0] *
      (+(+3.337279200000000e+00 - Shift) - 9.501589220000000e+02 * invT +
       T * (-2.470123655000000e-05 +
            T * (1.664855926666667e-07 +
                 T * (-4.489159850000000e-11 + T * (4.005107520000000e-15))))) *
      0.4960317460317460;
    // species 1: H
    result +=
      y[1] *
      (+(+2.500000010000000e+00 - Shift) + 2.547365990000000e+04 * invT +
       T * (-1.154214865000000e-11 +
            T * (5.385398266666667e-15 +
                 T * (-1.183788087500000e-18 + T * (9.963947140000001e-23))))) *
      0.9920634920634921;
    // species 2: O
    result +=
      y[2] *
      (+(+2.569420780000000e+00 - Shift) + 2.921757910000000e+04 * invT +
       T * (-4.298705685000000e-05 +
            T * (1.398281963333333e-08 +
                 T * (-2.504444975000000e-12 + T * (2.456673820000000e-16))))) *
      0.0625039064941559;
    // species 3: O2
    result +=
      y[3] *
      (+(+3.282537840000000e+00 - Shift) - 1.088457720000000e+03 * invT +
       T * (7.415437700000000e-04 +
            T * (-2.526555563333333e-07 +
                 T * (5.236763875000000e-11 + T * (-4.334355880000000e-15))))) *
      0.0312519532470779;
    // species 4: OH
    result +=
      y[4] *
      (+(+3.092887670000000e+00 - Shift) + 3.858657000000000e+03 * invT +
       T * (2.742148580000000e-04 +
            T * (4.216840933333333e-08 +
                 T * (-2.198653890000000e-11 + T * (2.348247520000000e-15))))) *
      0.0587993179279120;
    // species 5: H2O
    result +=
      y[5] *
      (+(+3.033992490000000e+00 - Shift) - 3.000429710000000e+04 * invT +
       T * (1.088459020000000e-03 +
            T * (-5.469083933333333e-08 +
                 T * (-2.426049675000000e-11 + T * (3.364019840000000e-15))))) *
      0.0555092978073827;
    // species 6: HO2
    result +=
      y[6] *
      (+(+4.017210900000000e+00 - Shift) + 1.118567130000000e+02 * invT +
       T * (1.119910065000000e-03 +
            T * (-2.112193833333333e-07 +
                 T * (2.856159250000000e-11 + T * (-2.158170700000000e-15))))) *
      0.0302975216627280;
    // species 7: CH3
    result +=
      y[7] *
      (+(+2.285717720000000e+00 - Shift) + 1.677558430000000e+04 * invT +
       T * (3.619950185000000e-03 +
            T * (-9.957144933333333e-07 +
                 T * (1.489211610000000e-10 + T * (-9.343087880000001e-15))))) *
      0.0665114732291320;
    // species 8: CH4
    result +=
      y[8] *
      (+(+7.485149500000000e-02 - Shift) - 9.468344590000001e+03 * invT +
       T * (6.695473350000000e-03 +
            T * (-1.910952696666667e-06 +
                 T * (3.057313375000000e-10 + T * (-2.036304600000000e-14))))) *
      0.0623324814560868;
    // species 9: CO
    result +=
      y[9] *
      (+(+2.715185610000000e+00 - Shift) - 1.415187240000000e+04 * invT +
       T * (1.031263715000000e-03 +
            T * (-3.329419236666667e-07 +
                 T * (5.751325200000000e-11 + T * (-4.072954320000000e-15))))) *
      0.0357015351660121;
    // species 10: CO2
    result +=
      y[10] *
      (+(+3.857460290000000e+00 - Shift) - 4.875916600000000e+04 * invT +
       T * (2.207185130000000e-03 +
            T * (-7.382713466666667e-07 +
                 T * (1.308725470000000e-10 + T * (-9.441683280000000e-15))))) *
      0.0227226249176305;
    // species 11: CH2O
    result +=
      y[11] *
      (+(+1.760690080000000e+00 - Shift) - 1.399583230000000e+04 * invT +
       T * (4.600000410000000e-03 +
            T * (-1.474196043333333e-06 +
                 T * (2.516030300000000e-10 + T * (-1.767711280000000e-14))))) *
      0.0333044694598015;
    // species 12: N2
    result +=
      y[12] *
      (+(+2.926640000000000e+00 - Shift) - 9.227977000000000e+02 * invT +
       T * (7.439884000000000e-04 +
            T * (-1.894920000000000e-07 +
                 T * (2.524259500000000e-11 + T * (-1.350670200000000e-15))))) *
      0.0356964374955379;
  }

  hbms = result * (8.31446261815324e+07 * T);
}

// Returns mean enthalpy of mixture in mass units
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKHBMS(const amrex::Real T, const amrex::Real y[], amrex::Real& hbms)
{
  CKHBMS_minus<0>(T, y, hbms);
}

// get mean internal energy in molar units
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKUBML(const amrex::Real T, const amrex::Real x[], amrex::Real& ubml)
{
  amrex::Real result = 0;
  amrex::Real uml[13];                       //  temporary energy array
  amrex::Real RT = 8.31446261815324e+07 * T; // R*T
  speciesInternalEnergy(uml, T);

  // perform dot product
  for (int id = 0; id < 13; ++id) {
    result += x[id] * uml[id];
  }

  ubml = result * RT;
}

// get mean internal energy in mass units
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKUBMS(const amrex::Real T, const amrex::Real y[], amrex::Real& ubms)
{
  CKHBMS_minus<1>(T, y, ubms);
}

// mean h and cp, minus Shift times RT/W and R/W, in one pass
template <int Shift>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKHBMS_CPBS_minus(
  const amrex::Real T,
  const amrex::Real y[],
  amrex::Real& mean,
  amrex::Real& cap)
{
  amrex::Real result_mean = 0.0;
  amrex::Real result_cap = 0.0;
  const amrex::Real invT = 1.0 / T;

  // species with midpoint at T=1000 kelvin
  if (T < 1000) {
    // species 0: H2
    result_mean +=
      y[0] *
      (+(+2.344331120000000e+00 - Shift) - 9.179351730000000e+02 * invT +
       T * (3.990260375000000e-03 +
            T * (-6.492717000000000e-06 +
                 T * (5.039302350000000e-09 + T * (-1.475223522000000e-12))))) *
      0.4960317460317460;
    result_cap +=
      y[0] *
      (+(+2.344331120000000e+00 - Shift) +
       T * (7.980520749999999e-03 +
            T * (-1.947815100000000e-05 +
                 T * (2.015720940000000e-08 + T * (-7.376117610000001e-12))))) *
      0.4960317460317460;
    // species 1: H
    result_mean +=
      y[1] *
      (+(+2.500000000000000e+00 - Shift) + 2.547365990000000e+04 * invT +
       T * (3.526664095000000e-13 +
            T * (-6.653065466666667e-16 +
                 T * (5.752040800000000e-19 + T * (-1.855464664000000e-22))))) *
      0.9920634920634921;
    result_cap +=
      y[1] *
      (+(+2.500000000000000e+00 - Shift) +
       T * (7.053328190000000e-13 +
            T * (-1.995919640000000e-15 +
                 T * (2.300816320000000e-18 + T * (-9.277323320000001e-22))))) *
      0.9920634920634921;
    // species 2: O
    result_mean +=
      y[2] *
      (+(+3.168267100000000e+00 - Shift) + 2.912225920000000e+04 * invT +
       T * (-1.639659420000000e-03 +
            T * (2.214354653333333e-06 +
                 T * (-1.532016560000000e-09 + T * (4.225319420000000e-13))))) *
      0.0625039064941559;
    result_cap +=
      y[2] *
      (+(+3.168267100000000e+00 - Shift) +
       T * (-3.279318840000000e-03 +
            T * (6.643063960000000e-06 +
                 T * (-6.128066240000000e-09 + T * (2.112659710000000e-12))))) *
      0.0625039064941559;
    // species 3: O2
    result_mean +=
      y[3] *
      (+(+3.782456360000000e+00 - Shift) - 1.063943560000000e+03 * invT +
       T * (-1.498367080000000e-03 +
            T * (3.282434003333333e-06 +
                 T * (-2.420323772500000e-09 + T * (6.487456740000000e-13))))) *
      0.0312519532470779;
    result_cap +=
      y[3] *
      (+(+3.782456360000000e+00 - Shift) +
       T * (-2.996734160000000e-03 +
            T * (9.847302010000000e-06 +
                 T * (-9.681295090000001e-09 + T * (3.243728370000000e-12))))) *
      0.0312519532470779;
    // species 4: OH
    result_mean +=
      y[4] *
      (+(+3.992015430000000e+00 - Shift) + 3.615080560000000e+03 * invT +
       T * (-1.200658760000000e-03 +
            T * (1.539312803333333e-06 +
                 T * (-9.702833325000000e-10 + T * (2.728229400000000e-13))))) *
      0.0587993179279120;
    result_cap +=
      y[4] *
      (+(+3.992015430000000e+00 - Shift) +
       T * (-2.401317520000000e-03 +
            T * (4.617938410000000e-06 +
                 T * (-3.881133330000000e-09 + T * (1.364114700000000e-12))))) *
      0.0587993179279120;
    // species 5: H2O
    result_mean +=
      y[5] *
      (+(+4.198640560000000e+00 - Shift) - 3.029372670000000e+04 * invT +
       T * (-1.018217050000000e-03 +
            T * (2.173467370000000e-06 +
                 T * (-1.371992655000000e-09 + T * (3.543956340000000e-13))))) *
      0.0555092978073827;
    result_cap +=
      y[5] *
      (+(+4.198640560000000e+00 - Shift) +
       T * (-2.036434100000000e-03 +
            T * (6.520402110000000e-06 +
                 T * (-5.487970620000000e-09 + T * (1.771978170000000e-12))))) *
      0.0555092978073827;
    // species 6: HO2
    result_mean +=
      y[6] *
      (+(+4.301798010000000e+00 - Shift) + 2.948080400000000e+02 * invT +
       T * (-2.374560255000000e-03 +
            T * (7.052763033333333e-06 +
                 T * (-6.069097350000000e-09 + T * (1.858450248000000e-12))))) *
      0.0302975216627280;
    result_cap +=
      y[6] *
      (+(+4.301798010000000e+00 - Shift) +
       T * (-4.749120510000000e-03 +
            T * (2.115828910000000e-05 +
                 T * (-2.427638940000000e-08 + T * (9.292251240000000e-12))))) *
      0.0302975216627280;
    // species 7: CH3
    result_mean +=
      y[7] *
      (+(+3.673590400000000e+00 - Shift) + 1.644499880000000e+04 * invT +
       T * (1.005475875000000e-03 +
            T * (1.910072853333334e-06 +
                 T * (-1.717793562500000e-09 + T * (5.087714680000000e-13))))) *
      0.0665114732291320;
    result_cap +=
      y[7] *
      (+(+3.673590400000000e+00 - Shift) +
       T * (2.010951750000000e-03 +
            T * (5.730218560000000e-06 +
                 T * (-6.871174250000000e-09 + T * (2.543857340000000e-12))))) *
      0.0665114732291320;
    // species 8: CH4
    result_mean +=
      y[8] *
      (+(+5.149876130000000e+00 - Shift) - 1.024664760000000e+04 * invT +
       T * (-6.835489400000000e-03 +
            T * (1.639335330000000e-05 +
                 T * (-1.211857565000000e-08 + T * (3.333879120000000e-12))))) *
      0.0623324814560868;
    result_cap +=
      y[8] *
      (+(+5.149876130000000e+00 - Shift) +
       T * (-1.367097880000000e-02 +
            T * (4.918005990000000e-05 +
                 T * (-4.847430260000000e-08 + T * (1.666939560000000e-11))))) *
      0.0623324814560868;
    // species 9: CO
    result_mean +=
      y[9] *
      (+(+3.579533470000000e+00 - Shift) - 1.434408600000000e+04 * invT +
       T * (-3.051768400000000e-04 +
            T * (3.389381100000000e-07 +
                 T * (2.267514710000000e-10 + T * (-1.808848998000000e-13))))) *
      0.0357015351660121;
    result_cap +=
      y[9] *
      (+(+3.579533470000000e+00 - Shift) +
       T * (-6.103536800000000e-04 +
            T * (1.016814330000000e-06 +
                 T * (9.070058840000000e-10 + T * (-9.044244990000000e-13))))) *
      0.0357015351660121;
    // species 10: CO2
    result_mean +=
      y[10] *
      (+(+2.356773520000000e+00 - Shift) - 4.837196970000000e+04 * invT +
       T * (4.492298385000000e-03 +
            T * (-2.374520896666666e-06 +
                 T * (6.147975550000000e-10 + T * (-2.873990960000000e-14))))) *
      0.0227226249176305;
    result_cap +=
      y[10] *
      (+(+2.356773520000000e+00 - Shift) +
       T * (8.984596770000000e-03 +
            T * (-7.123562690000000e-06 +
                 T * (2.459190220000000e-09 + T * (-1.436995480000000e-13))))) *
      0.0227226249176305;
    // species 11: CH2O
    result_mean +=
      y[11] *
      (+(+4.793723150000000e+00 - Shift) - 1.430895670000000e+04 * invT +
       T * (-4.954166845000000e-03 +
            T * (1.244066693333333e-05 +
                 T * (-9.482131524999999e-09 + T * (2.635453040000000e-12))))) *
      0.0333044694598015;
    result_cap +=
      y[11] *
      (+(+4.793723150000000e+00 - Shift) +
       T * (-9.908333690000000e-03 +
            T * (3.732200080000000e-05 +
                 T * (-3.792852610000000e-08 + T * (1.317726520000000e-11))))) *
      0.0333044694598015;
    // species 12: N2
    result_mean +=
      y[12] *
      (+(+3.298677000000000e+00 - Shift) - 1.020899900000000e+03 * invT +
       T * (7.041202000000000e-04 +
            T * (-1.321074000000000e-06 +
                 T * (1.410378750000000e-09 + T * (-4.889707999999999e-13))))) *
      0.0356964374955379;
    result_cap +=
      y[12] *
      (+(+3.298677000000000e+00 - Shift) +
       T * (1.408240400000000e-03 +
            T * (-3.963222000000000e-06 +
                 T * (5.641515000000000e-09 + T * (-2.444854000000000e-12))))) *
      0.0356964374955379;
  } else {
    // species 0: H2
    result_mean +=
      y[0] *
      (+(+3.337279200000000e+00 - Shift) - 9.501589220000000e+02 * invT +
       T * (-2.470123655000000e-05 +
            T * (1.664855926666667e-07 +
                 T * (-4.489159850000000e-11 + T * (4.005107520000000e-15))))) *
      0.4960317460317460;
    result_cap +=
      y[0] *
      (+(+3.337279200000000e+00 - Shift) +
       T * (-4.940247310000000e-05 +
            T * (4.994567780000000e-07 +
                 T * (-1.795663940000000e-10 + T * (2.002553760000000e-14))))) *
      0.4960317460317460;
    // species 1: H
    result_mean +=
      y[1] *
      (+(+2.500000010000000e+00 - Shift) + 2.547365990000000e+04 * invT +
       T * (-1.154214865000000e-11 +
            T * (5.385398266666667e-15 +
                 T * (-1.183788087500000e-18 + T * (9.963947140000001e-23))))) *
      0.9920634920634921;
    result_cap +=
      y[1] *
      (+(+2.500000010000000e+00 - Shift) +
       T * (-2.308429730000000e-11 +
            T * (1.615619480000000e-14 +
                 T * (-4.735152350000000e-18 + T * (4.981973570000000e-22))))) *
      0.9920634920634921;
    // species 2: O
    result_mean +=
      y[2] *
      (+(+2.569420780000000e+00 - Shift) + 2.921757910000000e+04 * invT +
       T * (-4.298705685000000e-05 +
            T * (1.398281963333333e-08 +
                 T * (-2.504444975000000e-12 + T * (2.456673820000000e-16))))) *
      0.0625039064941559;
    result_cap +=
      y[2] *
      (+(+2.569420780000000e+00 - Shift) +
       T * (-8.597411370000000e-05 +
            T * (4.194845890000000e-08 +
                 T * (-1.001777990000000e-11 + T * (1.228336910000000e-15))))) *
      0.0625039064941559;
    // species 3: O2
    result_mean +=
      y[3] *
      (+(+3.282537840000000e+00 - Shift) - 1.088457720000000e+03 * invT +
       T * (7.415437700000000e-04 +
            T * (-2.526555563333333e-07 +
                 T * (5.236763875000000e-11 + T * (-4.334355880000000e-15))))) *
      0.0312519532470779;
    result_cap +=
      y[3] *
      (+(+3.282537840000000e+00 - Shift) +
       T * (1.483087540000000e-03 +
            T * (-7.579666690000000e-07 +
                 T * (2.094705550000000e-10 + T * (-2.167177940000000e-14))))) *
      0.0312519532470779;
    // species 4: OH
    result_mean +=
      y[4] *
      (+(+3.092887670000000e+00 - Shift) + 3.858657000000000e+03 * invT +
       T * (2.742148580000000e-04 +
            T * (4.216840933333333e-08 +
                 T * (-2.198653890000000e-11 + T * (2.348247520000000e-15))))) *
      0.0587993179279120;
    result_cap +=
      y[4] *
      (+(+3.092887670000000e+00 - Shift) +
       T * (5.484297160000000e-04 +
            T * (1.265052280000000e-07 +
                 T * (-8.794615559999999e-11 + T * (1.174123760000000e-14))))) *
      0.0587993179279120;
    // species 5: H2O
    result_mean +=
      y[5] *
      (+(+3.033992490000000e+00 - Shift) - 3.000429710000000e+04 * invT +
       T * (1.088459020000000e-03 +
            T * (-5.469083933333333e-08 +
                 T * (-2.426049675000000e-11 + T * (3.364019840000000e-15))))) *
      0.0555092978073827;
    result_cap +=
      y[5] *
      (+(+3.033992490000000e+00 - Shift) +
       T * (2.176918040000000e-03 +
            T * (-1.640725180000000e-07 +
                 T * (-9.704198700000000e-11 + T * (1.682009920000000e-14))))) *
      0.0555092978073827;
    // species 6: HO2
    result_mean +=
      y[6] *
      (+(+4.017210900000000e+00 - Shift) + 1.118567130000000e+02 * invT +
       T * (1.119910065000000e-03 +
            T * (-2.112193833333333e-07 +
                 T * (2.856159250000000e-11 + T * (-2.158170700000000e-15))))) *
      0.0302975216627280;
    result_cap +=
      y[6] *
      (+(+4.017210900000000e+00 - Shift) +
       T * (2.239820130000000e-03 +
            T * (-6.336581500000000e-07 +
                 T * (1.142463700000000e-10 + T * (-1.079085350000000e-14))))) *
      0.0302975216627280;
    // species 7: CH3
    result_mean +=
      y[7] *
      (+(+2.285717720000000e+00 - Shift) + 1.677558430000000e+04 * invT +
       T * (3.619950185000000e-03 +
            T * (-9.957144933333333e-07 +
                 T * (1.489211610000000e-10 + T * (-9.343087880000001e-15))))) *
      0.0665114732291320;
    result_cap +=
      y[7] *
      (+(+2.285717720000000e+00 - Shift) +
       T * (7.239900370000000e-03 +
            T * (-2.987143480000000e-06 +
                 T * (5.956846440000000e-10 + T * (-4.671543940000000e-14))))) *
      0.0665114732291320;
    // species 8: CH4
    result_mean +=
      y[8] *
      (+(+7.485149500000000e-02 - Shift) - 9.468344590000001e+03 * invT +
       T * (6.695473350000000e-03 +
            T * (-1.910952696666667e-06 +
                 T * (3.057313375000000e-10 + T * (-2.036304600000000e-14))))) *
      0.0623324814560868;
    result_cap +=
      y[8] *
      (+(+7.485149500000000e-02 - Shift) +
       T * (1.339094670000000e-02 +
            T * (-5.732858090000000e-06 +
                 T * (1.222925350000000e-09 + T * (-1.018152300000000e-13))))) *
      0.0623324814560868;
    // species 9: CO
    result_mean +=
      y[9] *
      (+(+2.715185610000000e+00 - Shift) - 1.415187240000000e+04 * invT +
       T * (1.031263715000000e-03 +
            T * (-3.329419236666667e-07 +
                 T * (5.751325200000000e-11 + T * (-4.072954320000000e-15))))) *
      0.0357015351660121;
    result_cap +=
      y[9] *
      (+(+2.715185610000000e+00 - Shift) +
       T * (2.062527430000000e-03 +
            T * (-9.988257710000001e-07 +
                 T * (2.300530080000000e-10 + T * (-2.036477160000000e-14))))) *
      0.0357015351660121;
    // species 10: CO2
    result_mean +=
      y[10] *
      (+(+3.857460290000000e+00 - Shift) - 4.875916600000000e+04 * invT +
       T * (2.207185130000000e-03 +
            T * (-7.382713466666667e-07 +
                 T * (1.308725470000000e-10 + T * (-9.441683280000000e-15))))) *
      0.0227226249176305;
    result_cap +=
      y[10] *
      (+(+3.857460290000000e+00 - Shift) +
       T * (4.414370260000000e-03 +
            T * (-2.214814040000000e-06 +
                 T * (5.234901880000001e-10 + T * (-4.720841640000000e-14))))) *
      0.0227226249176305;
    // species 11: CH2O
    result_mean +=
      y[11] *
      (+(+1.760690080000000e+00 - Shift) - 1.399583230000000e+04 * invT +
       T * (4.600000410000000e-03 +
            T * (-1.474196043333333e-06 +
                 T * (2.516030300000000e-10 + T * (-1.767711280000000e-14))))) *
      0.0333044694598015;
    result_cap +=
      y[11] *
      (+(+1.760690080000000e+00 - Shift) +
       T * (9.200000820000000e-03 +
            T * (-4.422588130000000e-06 +
                 T * (1.006412120000000e-09 + T * (-8.838556400000001e-14))))) *
      0.0333044694598015;
    // species 12: N2
    result_mean +=
      y[12] *
      (+(+2.926640000000000e+00 - Shift) - 9.227977000000000e+02 * invT +
       T * (7.439884000000000e-04 +
            T * (-1.894920000000000e-07 +
                 T * (2.524259500000000e-11 + T * (-1.350670200000000e-15))))) *
      0.0356964374955379;
    result_cap +=
      y[12] *
      (+(+2.926640000000000e+00 - Shift) +
       T * (1.487976800000000e-03 +
            T * (-5.684760000000000e-07 +
                 T * (1.009703800000000e-10 + T * (-6.753351000000000e-15))))) *
      0.0356964374955379;
  }

  mean = result_mean * (8.31446261815324e+07 * T);
  cap = result_cap * 8.31446261815324e+07;
}

// hbms and cpbs in mass units, in one pass
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKHBMS_CPBS(
  const amrex::Real T,
  const amrex::Real y[],
  amrex::Real& hbms,
  amrex::Real& cpbs)
{
  CKHBMS_CPBS_minus<0>(T, y, hbms, cpbs);
}

// ubms and cvbs in mass units, in one pass
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKUBMS_CVBS(
  const amrex::Real T,
  const amrex::Real y[],
  amrex::Real& ubms,
  amrex::Real& cvbs)
{
  CKHBMS_CPBS_minus<1>(T, y, ubms, cvbs);
}

// get mixture entropy in molar units
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKSBML(
  const amrex::Real P,
  const amrex::Real T,
  const amrex::Real x[],
  amrex::Real& sbml)
{
  amrex::Real result = 0;
  // Log of normalized pressure in cgs units dynes/cm^2 by Patm
  amrex::Real logPratio = log(P / 1013250.0);
  amrex::Real sor[13]; //  temporary storage
  speciesEntropy(sor, T);

  // Compute Eq 42
  for (int id = 0; id < 13; ++id) {
    result += x[id] * (sor[id] - log((x[id] + 1e-100)) - logPratio);
  }

  sbml = result * 8.31446261815324e+07;
}

// get mixture entropy in mass units
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKSBMS(
  const amrex::Real P,
  const amrex::Real T,
  const amrex::Real y[],
  amrex::Real& sbms)
{
  amrex::Real result = 0;
  // Log of normalized pressure in cgs units dynes/cm^2 by Patm
  amrex::Real logPratio = log(P / 1013250.0);
  amrex::Real sor[13]; //  temporary storage
  amrex::Real x[13];   //  need a ytx conversion
  amrex::Real YOW = 0; // See Eq 4, 6 in CK Manual

  // Compute inverse of mean molecular wt first
  for (int i = 0; i < 13; i++) {
    YOW += y[i] * imw(i);
  }
  // Now compute y to x conversion
  x[0] = y[0] / (2.0160000000000000e+00 * YOW);
  x[1] = y[1] / (1.0080000000000000e+00 * YOW);
  x[2] = y[2] / (1.5999000000000001e+01 * YOW);
  x[3] = y[3] / (3.1998000000000001e+01 * YOW);
  x[4] = y[4] / (1.7007000000000001e+01 * YOW);
  x[5] = y[5] / (1.8015000000000001e+01 * YOW);
  x[6] = y[6] / (3.3006000000000000e+01 * YOW);
  x[7] = y[7] / (1.5035000000000000e+01 * YOW);
  x[8] = y[8] / (1.6042999999999999e+01 * YOW);
  x[9] = y[9] / (2.8009999999999998e+01 * YOW);
  x[10] = y[10] / (4.4009000000000000e+01 * YOW);
  x[11] = y[11] / (3.0026000000000000e+01 * YOW);
  x[12] = y[12] / (2.8013999999999999e+01 * YOW);
  speciesEntropy(sor, T);
  // Perform computation in Eq 42 and 43
  for (int i = 0; i < 13; i++) {
    result += x[i] * (sor[i] - log((x[i] + 1e-100)) - logPratio);
  }
  // Scale by R/W
  sbms = result * 8.31446261815324e+07 * YOW;
}
//  get temperature given internal energy in mass units and mass fracs
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
GET_T_GIVEN_EY(
  const amrex::Real e, const amrex::Real y[], amrex::Real& t, int& ierr)
{
#ifdef CONVERGENCE
  const int maxiter = 5000;
  const amrex::Real tol = 1.e-12;
#else
  const int maxiter = 200;
  const amrex::Real tol = 1.e-6;
#endif
  const amrex::Real tmin = PELE_THERMO_TMIN; // max lower bound for thermo def
  const amrex::Real tmax = PELE_THERMO_TMAX; // min upper bound for thermo def
  amrex::Real e1, eb, cv, dt;
  amrex::Real t1 = t;
  // the bounds are evaluated once the solution may lie outside
  bool checked = false;
  // written so that a NaN guess takes this branch
  // NOLINTNEXTLINE(readability-simplify-boolean-expr)
  if (!(t1 >= tmin && t1 <= tmax)) {
    amrex::Real emin, emax;
    CKUBMS(tmin, y, emin);
    CKUBMS(tmax, y, emax);
    if (e < emin) {
      // Linear Extrapolation below tmin
      CKCVBS(tmin, y, cv);
      t = tmin - (emin - e) / cv;
      ierr = 1;
      return;
    }
    if (e > emax) {
      // Linear Extrapolation above tmax
      CKCVBS(tmax, y, cv);
      t = tmax - (emax - e) / cv;
      ierr = 1;
      return;
    }
    t1 = tmin + (tmax - tmin) / (emax - emin) * (e - emin);
    checked = true;
  }
  for (int i = 0; i < maxiter; ++i) {
    CKUBMS_CVBS(t1, y, e1, cv);
    dt = (e - e1) / cv;
    if (dt > 100.) {
      dt = 100.;
    } else if (dt < -100.) {
      dt = -100.;
    } else if (amrex::Math::abs(dt) < tol) {
      break;
    }
    t1 += dt;
    if (!checked && (t1 < tmin || t1 > tmax)) {
      // an iterate leaves the range first on the side of the solution, if that
      // is outside
      checked = true;
      const amrex::Real tb = (t1 < tmin) ? tmin : tmax;
      CKUBMS(tb, y, eb);
      if ((t1 < tmin) ? (e < eb) : (e > eb)) {
        // Linear Extrapolation beyond the bound
        CKCVBS(tb, y, cv);
        t = tb - (eb - e) / cv;
        ierr = 1;
        return;
      }
    }
  }
  t = t1;
  ierr = 0;
}

//  get temperature given enthalpy in mass units and mass fracs
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
GET_T_GIVEN_HY(
  const amrex::Real h, const amrex::Real y[], amrex::Real& t, int& ierr)
{
#ifdef CONVERGENCE
  const int maxiter = 5000;
  const amrex::Real tol = 1.e-12;
#else
  const int maxiter = 200;
  const amrex::Real tol = 1.e-6;
#endif
  const amrex::Real tmin = PELE_THERMO_TMIN; // max lower bound for thermo def
  const amrex::Real tmax = PELE_THERMO_TMAX; // min upper bound for thermo def
  amrex::Real h1, hb, cp, dt;
  amrex::Real t1 = t;
  // the bounds are evaluated once the solution may lie outside
  bool checked = false;
  // written so that a NaN guess takes this branch
  // NOLINTNEXTLINE(readability-simplify-boolean-expr)
  if (!(t1 >= tmin && t1 <= tmax)) {
    amrex::Real hmin, hmax;
    CKHBMS(tmin, y, hmin);
    CKHBMS(tmax, y, hmax);
    if (h < hmin) {
      // Linear Extrapolation below tmin
      CKCPBS(tmin, y, cp);
      t = tmin - (hmin - h) / cp;
      ierr = 1;
      return;
    }
    if (h > hmax) {
      // Linear Extrapolation above tmax
      CKCPBS(tmax, y, cp);
      t = tmax - (hmax - h) / cp;
      ierr = 1;
      return;
    }
    t1 = tmin + (tmax - tmin) / (hmax - hmin) * (h - hmin);
    checked = true;
  }
  for (int i = 0; i < maxiter; ++i) {
    CKHBMS_CPBS(t1, y, h1, cp);
    dt = (h - h1) / cp;
    if (dt > 100.) {
      dt = 100.;
    } else if (dt < -100.) {
      dt = -100.;
    } else if (amrex::Math::abs(dt) < tol) {
      break;
    }
    t1 += dt;
    if (!checked && (t1 < tmin || t1 > tmax)) {
      // an iterate leaves the range first on the side of the solution, if that
      // is outside
      checked = true;
      const amrex::Real tb = (t1 < tmin) ? tmin : tmax;
      CKHBMS(tb, y, hb);
      if ((t1 < tmin) ? (h < hb) : (h > hb)) {
        // Linear Extrapolation beyond the bound
        CKCPBS(tb, y, cp);
        t = tb - (hb - h) / cp;
        ierr = 1;
        return;
      }
    }
  }
  t = t1;
  ierr = 0;
}

// Compute P = rhoRT/W(x)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKPX(
  const amrex::Real rho,
  const amrex::Real T,
  const amrex::Real x[],
  amrex::Real& P)
{
  amrex::Real XW = 0;                      //  To hold mean molecular wt
  XW += x[0] * 2.0160000000000000e+00;     // H2
  XW += x[1] * 1.0080000000000000e+00;     // H
  XW += x[2] * 1.5999000000000001e+01;     // O
  XW += x[3] * 3.1998000000000001e+01;     // O2
  XW += x[4] * 1.7007000000000001e+01;     // OH
  XW += x[5] * 1.8015000000000001e+01;     // H2O
  XW += x[6] * 3.3006000000000000e+01;     // HO2
  XW += x[7] * 1.5035000000000000e+01;     // CH3
  XW += x[8] * 1.6042999999999999e+01;     // CH4
  XW += x[9] * 2.8009999999999998e+01;     // CO
  XW += x[10] * 4.4009000000000000e+01;    // CO2
  XW += x[11] * 3.0026000000000000e+01;    // CH2O
  XW += x[12] * 2.8013999999999999e+01;    // N2
  P = rho * 8.31446261815324e+07 * T / XW; // P = rho*R*T/W
}

// Compute P = rhoRT/W(y)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKPY(
  const amrex::Real rho,
  const amrex::Real T,
  const amrex::Real y[],
  amrex::Real& P)
{
  amrex::Real YOW = 0; //  for computing mean MW

  for (int i = 0; i < 13; i++) {
    YOW += y[i] * imw(i);
  }
  P = rho * 8.31446261815324e+07 * T * YOW; // P = rho*R*T/W
}

// Compute P = rhoRT/W(c)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKPC(
  const amrex::Real rho,
  const amrex::Real T,
  const amrex::Real c[],
  amrex::Real& P)
{
  // See Eq 5 in CK Manual
  amrex::Real W = 0;
  amrex::Real sumC = 0;
  W += c[0] * 2.0160000000000000e+00;  // H2
  W += c[1] * 1.0080000000000000e+00;  // H
  W += c[2] * 1.5999000000000001e+01;  // O
  W += c[3] * 3.1998000000000001e+01;  // O2
  W += c[4] * 1.7007000000000001e+01;  // OH
  W += c[5] * 1.8015000000000001e+01;  // H2O
  W += c[6] * 3.3006000000000000e+01;  // HO2
  W += c[7] * 1.5035000000000000e+01;  // CH3
  W += c[8] * 1.6042999999999999e+01;  // CH4
  W += c[9] * 2.8009999999999998e+01;  // CO
  W += c[10] * 4.4009000000000000e+01; // CO2
  W += c[11] * 3.0026000000000000e+01; // CH2O
  W += c[12] * 2.8013999999999999e+01; // N2

  for (int id = 0; id < 13; ++id) {
    sumC += c[id];
  }
  P = rho * 8.31446261815324e+07 * T * sumC / W; // P = rho*R*T/W
}

// Compute rho = PW(x)/RT
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKRHOX(
  const amrex::Real P,
  const amrex::Real T,
  const amrex::Real x[],
  amrex::Real& rho)
{
  amrex::Real XW = 0;                        //  To hold mean molecular wt
  XW += x[0] * 2.0160000000000000e+00;       // H2
  XW += x[1] * 1.0080000000000000e+00;       // H
  XW += x[2] * 1.5999000000000001e+01;       // O
  XW += x[3] * 3.1998000000000001e+01;       // O2
  XW += x[4] * 1.7007000000000001e+01;       // OH
  XW += x[5] * 1.8015000000000001e+01;       // H2O
  XW += x[6] * 3.3006000000000000e+01;       // HO2
  XW += x[7] * 1.5035000000000000e+01;       // CH3
  XW += x[8] * 1.6042999999999999e+01;       // CH4
  XW += x[9] * 2.8009999999999998e+01;       // CO
  XW += x[10] * 4.4009000000000000e+01;      // CO2
  XW += x[11] * 3.0026000000000000e+01;      // CH2O
  XW += x[12] * 2.8013999999999999e+01;      // N2
  rho = P * XW / (8.31446261815324e+07 * T); // rho = P*W/(R*T)
}

// Compute rho = P*W(y)/RT
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKRHOY(
  const amrex::Real P,
  const amrex::Real T,
  const amrex::Real y[],
  amrex::Real& rho)
{
  amrex::Real YOW = 0;

  for (int i = 0; i < 13; i++) {
    YOW += y[i] * imw(i);
  }

  rho = P / (8.31446261815324e+07 * T * YOW); // rho = P*W/(R*T)
}

// Compute rho = P*W(c)/(R*T)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKRHOC(
  const amrex::Real P,
  const amrex::Real T,
  const amrex::Real c[],
  amrex::Real& rho)
{
  // See Eq 5 in CK Manual
  amrex::Real W = 0;
  amrex::Real sumC = 0;
  W += c[0] * 2.0160000000000000e+00;  // H2
  W += c[1] * 1.0080000000000000e+00;  // H
  W += c[2] * 1.5999000000000001e+01;  // O
  W += c[3] * 3.1998000000000001e+01;  // O2
  W += c[4] * 1.7007000000000001e+01;  // OH
  W += c[5] * 1.8015000000000001e+01;  // H2O
  W += c[6] * 3.3006000000000000e+01;  // HO2
  W += c[7] * 1.5035000000000000e+01;  // CH3
  W += c[8] * 1.6042999999999999e+01;  // CH4
  W += c[9] * 2.8009999999999998e+01;  // CO
  W += c[10] * 4.4009000000000000e+01; // CO2
  W += c[11] * 3.0026000000000000e+01; // CH2O
  W += c[12] * 2.8013999999999999e+01; // N2

  for (int id = 0; id < 13; ++id) {
    sumC += c[id];
  }
  rho = P * W / (sumC * T * 8.31446261815324e+07); // rho = PW/(R*T)
}

// get molecular weight for all species
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKWT(amrex::Real wt[])
{
  get_mw(wt);
}

// given y[species]: mass fractions
// s mean molecular weight (gm/mole)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKMMWY(const amrex::Real y[], amrex::Real& wtm)
{
  amrex::Real YOW = 0;

  for (int i = 0; i < 13; i++) {
    YOW += y[i] * imw(i);
  }

  wtm = 1.0 / YOW;
}

// given x[species]: mole fractions
// returns mean molecular weight (gm/mole)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKMMWX(const amrex::Real x[], amrex::Real& wtm)
{
  amrex::Real XW = 0;                   //  see Eq 4 in CK Manual
  XW += x[0] * 2.0160000000000000e+00;  // H2
  XW += x[1] * 1.0080000000000000e+00;  // H
  XW += x[2] * 1.5999000000000001e+01;  // O
  XW += x[3] * 3.1998000000000001e+01;  // O2
  XW += x[4] * 1.7007000000000001e+01;  // OH
  XW += x[5] * 1.8015000000000001e+01;  // H2O
  XW += x[6] * 3.3006000000000000e+01;  // HO2
  XW += x[7] * 1.5035000000000000e+01;  // CH3
  XW += x[8] * 1.6042999999999999e+01;  // CH4
  XW += x[9] * 2.8009999999999998e+01;  // CO
  XW += x[10] * 4.4009000000000000e+01; // CO2
  XW += x[11] * 3.0026000000000000e+01; // CH2O
  XW += x[12] * 2.8013999999999999e+01; // N2
  wtm = XW;
}

// given c[species]: molar concentration
// returns mean molecular weight (gm/mole)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKMMWC(const amrex::Real c[], amrex::Real& wtm)
{
  // See Eq 5 in CK Manual
  amrex::Real W = 0;
  amrex::Real sumC = 0;
  W += c[0] * 2.0160000000000000e+00;  // H2
  W += c[1] * 1.0080000000000000e+00;  // H
  W += c[2] * 1.5999000000000001e+01;  // O
  W += c[3] * 3.1998000000000001e+01;  // O2
  W += c[4] * 1.7007000000000001e+01;  // OH
  W += c[5] * 1.8015000000000001e+01;  // H2O
  W += c[6] * 3.3006000000000000e+01;  // HO2
  W += c[7] * 1.5035000000000000e+01;  // CH3
  W += c[8] * 1.6042999999999999e+01;  // CH4
  W += c[9] * 2.8009999999999998e+01;  // CO
  W += c[10] * 4.4009000000000000e+01; // CO2
  W += c[11] * 3.0026000000000000e+01; // CH2O
  W += c[12] * 2.8013999999999999e+01; // N2

  for (int id = 0; id < 13; ++id) {
    sumC += c[id];
  }
  //  CK provides no guard against division by zero
  wtm = W / sumC;
}

// get Cp/R as a function of T
// for all species (Eq 19)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCPOR(const amrex::Real T, amrex::Real cpor[])
{
  cp_R(cpor, T);
}

// get H/RT as a function of T
// for all species (Eq 20)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKHORT(const amrex::Real T, amrex::Real hort[])
{
  speciesEnthalpy(hort, T);
}

// get S/R as a function of T
// for all species (Eq 21)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKSOR(const amrex::Real T, amrex::Real sor[])
{
  speciesEntropy(sor, T);
}

// convert y[species] (mass fracs) to x[species] (mole fracs)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKYTX(const amrex::Real y[], amrex::Real x[])
{
  amrex::Real YOW = 0;

  for (int i = 0; i < 13; i++) {
    YOW += y[i] * imw(i);
  }

  amrex::Real YOWINV = 1.0 / YOW;

  for (int i = 0; i < 13; i++) {
    x[i] = y[i] * imw(i) * YOWINV;
  }
}

// convert y[species] (mass fracs) to c[species] (molar conc)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKYTCP(
  const amrex::Real P,
  const amrex::Real T,
  const amrex::Real y[],
  amrex::Real c[])
{
  amrex::Real YOW = 0;
  amrex::Real PWORT;

  // Compute inverse of mean molecular wt first
  for (int i = 0; i < 13; i++) {
    c[i] = y[i] * imw(i);
  }
  for (int i = 0; i < 13; i++) {
    YOW += c[i];
  }

  // PW/RT (see Eq. 7)
  PWORT = P / (YOW * 8.31446261815324e+07 * T);
  // Now compute conversion

  for (int i = 0; i < 13; i++) {
    c[i] = PWORT * y[i] * imw(i);
  }
}

// convert y[species] (mass fracs) to c[species] (molar conc)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKYTCR(
  const amrex::Real rho,
  amrex::Real /*T*/,
  const amrex::Real y[],
  amrex::Real c[])
{

  for (int i = 0; i < 13; i++) {
    c[i] = rho * y[i] * imw(i);
  }
}

// convert x[species] (mole fracs) to y[species] (mass fracs)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKXTY(const amrex::Real x[], amrex::Real y[])
{
  amrex::Real XW = 0; // See Eq 4, 9 in CK Manual
  // Compute mean molecular wt first
  XW += x[0] * 2.0160000000000000e+00;  // H2
  XW += x[1] * 1.0080000000000000e+00;  // H
  XW += x[2] * 1.5999000000000001e+01;  // O
  XW += x[3] * 3.1998000000000001e+01;  // O2
  XW += x[4] * 1.7007000000000001e+01;  // OH
  XW += x[5] * 1.8015000000000001e+01;  // H2O
  XW += x[6] * 3.3006000000000000e+01;  // HO2
  XW += x[7] * 1.5035000000000000e+01;  // CH3
  XW += x[8] * 1.6042999999999999e+01;  // CH4
  XW += x[9] * 2.8009999999999998e+01;  // CO
  XW += x[10] * 4.4009000000000000e+01; // CO2
  XW += x[11] * 3.0026000000000000e+01; // CH2O
  XW += x[12] * 2.8013999999999999e+01; // N2
  // Now compute conversion
  amrex::Real XWinv = 1.0 / XW;
  y[0] = x[0] * 2.0160000000000000e+00 * XWinv;
  y[1] = x[1] * 1.0080000000000000e+00 * XWinv;
  y[2] = x[2] * 1.5999000000000001e+01 * XWinv;
  y[3] = x[3] * 3.1998000000000001e+01 * XWinv;
  y[4] = x[4] * 1.7007000000000001e+01 * XWinv;
  y[5] = x[5] * 1.8015000000000001e+01 * XWinv;
  y[6] = x[6] * 3.3006000000000000e+01 * XWinv;
  y[7] = x[7] * 1.5035000000000000e+01 * XWinv;
  y[8] = x[8] * 1.6042999999999999e+01 * XWinv;
  y[9] = x[9] * 2.8009999999999998e+01 * XWinv;
  y[10] = x[10] * 4.4009000000000000e+01 * XWinv;
  y[11] = x[11] * 3.0026000000000000e+01 * XWinv;
  y[12] = x[12] * 2.8013999999999999e+01 * XWinv;
}

// convert x[species] (mole fracs) to c[species] (molar conc)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKXTCP(
  const amrex::Real P,
  const amrex::Real T,
  const amrex::Real x[],
  amrex::Real c[])
{
  amrex::Real PORT = P / (8.31446261815324e+07 * T); // P/RT

  // Compute conversion, see Eq 10
  for (int id = 0; id < 13; ++id) {
    c[id] = x[id] * PORT;
  }
}

// convert x[species] (mole fracs) to c[species] (molar conc)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKXTCR(
  const amrex::Real rho,
  const amrex::Real /*T*/,
  const amrex::Real x[],
  amrex::Real c[])
{
  amrex::Real XW = 0; // See Eq 4, 11 in CK Manual
  amrex::Real ROW;
  // Compute mean molecular wt first
  XW += x[0] * 2.0160000000000000e+00;  // H2
  XW += x[1] * 1.0080000000000000e+00;  // H
  XW += x[2] * 1.5999000000000001e+01;  // O
  XW += x[3] * 3.1998000000000001e+01;  // O2
  XW += x[4] * 1.7007000000000001e+01;  // OH
  XW += x[5] * 1.8015000000000001e+01;  // H2O
  XW += x[6] * 3.3006000000000000e+01;  // HO2
  XW += x[7] * 1.5035000000000000e+01;  // CH3
  XW += x[8] * 1.6042999999999999e+01;  // CH4
  XW += x[9] * 2.8009999999999998e+01;  // CO
  XW += x[10] * 4.4009000000000000e+01; // CO2
  XW += x[11] * 3.0026000000000000e+01; // CH2O
  XW += x[12] * 2.8013999999999999e+01; // N2
  ROW = rho / XW;

  // Compute conversion, see Eq 11
  for (int id = 0; id < 13; ++id) {
    c[id] = x[id] * ROW;
  }
}

// convert c[species] (molar conc) to x[species] (mole fracs)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCTX(const amrex::Real c[], amrex::Real x[])
{
  amrex::Real sumC = 0;

  // compute sum of c
  for (int id = 0; id < 13; ++id) {
    sumC += c[id];
  }

  //  See Eq 13
  amrex::Real sumCinv = 1.0 / sumC;
  for (int id = 0; id < 13; ++id) {
    x[id] = c[id] * sumCinv;
  }
}

// convert c[species] (molar conc) to y[species] (mass fracs)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCTY(const amrex::Real c[], amrex::Real y[])
{
  amrex::Real CW = 0; // See Eq 12 in CK Manual
  // compute denominator in eq 12 first
  CW += c[0] * 2.0160000000000000e+00;  // H2
  CW += c[1] * 1.0080000000000000e+00;  // H
  CW += c[2] * 1.5999000000000001e+01;  // O
  CW += c[3] * 3.1998000000000001e+01;  // O2
  CW += c[4] * 1.7007000000000001e+01;  // OH
  CW += c[5] * 1.8015000000000001e+01;  // H2O
  CW += c[6] * 3.3006000000000000e+01;  // HO2
  CW += c[7] * 1.5035000000000000e+01;  // CH3
  CW += c[8] * 1.6042999999999999e+01;  // CH4
  CW += c[9] * 2.8009999999999998e+01;  // CO
  CW += c[10] * 4.4009000000000000e+01; // CO2
  CW += c[11] * 3.0026000000000000e+01; // CH2O
  CW += c[12] * 2.8013999999999999e+01; // N2
  // Now compute conversion
  amrex::Real CWinv = 1.0 / CW;
  y[0] = c[0] * 2.0160000000000000e+00 * CWinv;
  y[1] = c[1] * 1.0080000000000000e+00 * CWinv;
  y[2] = c[2] * 1.5999000000000001e+01 * CWinv;
  y[3] = c[3] * 3.1998000000000001e+01 * CWinv;
  y[4] = c[4] * 1.7007000000000001e+01 * CWinv;
  y[5] = c[5] * 1.8015000000000001e+01 * CWinv;
  y[6] = c[6] * 3.3006000000000000e+01 * CWinv;
  y[7] = c[7] * 1.5035000000000000e+01 * CWinv;
  y[8] = c[8] * 1.6042999999999999e+01 * CWinv;
  y[9] = c[9] * 2.8009999999999998e+01 * CWinv;
  y[10] = c[10] * 4.4009000000000000e+01 * CWinv;
  y[11] = c[11] * 3.0026000000000000e+01 * CWinv;
  y[12] = c[12] * 2.8013999999999999e+01 * CWinv;
}

// get specific heat at constant volume as a function
// of T for all species (molar units)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCVML(const amrex::Real T, amrex::Real cvml[])
{
  cv_R(cvml, T);

  // convert to chemkin units
  for (int id = 0; id < 13; ++id) {
    cvml[id] *= 8.31446261815324e+07;
  }
}

// get specific heat at constant pressure as a
// function of T for all species (molar units)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCPML(const amrex::Real T, amrex::Real cpml[])
{
  cp_R(cpml, T);

  // convert to chemkin units
  for (int id = 0; id < 13; ++id) {
    cpml[id] *= 8.31446261815324e+07;
  }
}

// get internal energy as a function
// of T for all species (molar units)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKUML(const amrex::Real T, amrex::Real uml[])
{
  amrex::Real RT = 8.31446261815324e+07 * T; // R*T
  speciesInternalEnergy(uml, T);

  // convert to chemkin units
  for (int id = 0; id < 13; ++id) {
    uml[id] *= RT;
  }
}

// get enthalpy as a function
// of T for all species (molar units)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKHML(const amrex::Real T, amrex::Real hml[])
{
  amrex::Real RT = 8.31446261815324e+07 * T; // R*T
  speciesEnthalpy(hml, T);

  // convert to chemkin units
  for (int id = 0; id < 13; ++id) {
    hml[id] *= RT;
  }
}

// Returns the standard-state entropies in molar units
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKSML(const amrex::Real T, amrex::Real sml[])
{
  speciesEntropy(sml, T);

  // convert to chemkin units
  for (int id = 0; id < 13; ++id) {
    sml[id] *= 8.31446261815324e+07;
  }
}

// Returns the specific heats at constant volume
// in mass units (Eq. 29)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCVMS(const amrex::Real T, amrex::Real cvms[])
{
  cv_R(cvms, T);
  // multiply by R/molecularweight
  cvms[0] *= 4.124237409798234e+07;  // H2
  cvms[1] *= 8.248474819596468e+07;  // H
  cvms[2] *= 5.196863940342046e+06;  // O
  cvms[3] *= 2.598431970171023e+06;  // O2
  cvms[4] *= 4.888847308845322e+06;  // OH
  cvms[5] *= 4.615299815794193e+06;  // H2O
  cvms[6] *= 2.519076112874398e+06;  // HO2
  cvms[7] *= 5.530071578419182e+06;  // CH3
  cvms[8] *= 5.182610869633635e+06;  // CH4
  cvms[9] *= 2.968390795484913e+06;  // CO
  cvms[10] *= 1.889264154639560e+06; // CO2
  cvms[11] *= 2.769087663409458e+06; // CH2O
  cvms[12] *= 2.967966951578939e+06; // N2
}

// Returns the specific heats at constant pressure
// in mass units (Eq. 26)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCPMS(const amrex::Real T, amrex::Real cpms[])
{
  cp_R(cpms, T);
  // multiply by R/molecularweight
  cpms[0] *= 4.124237409798234e+07;  // H2
  cpms[1] *= 8.248474819596468e+07;  // H
  cpms[2] *= 5.196863940342046e+06;  // O
  cpms[3] *= 2.598431970171023e+06;  // O2
  cpms[4] *= 4.888847308845322e+06;  // OH
  cpms[5] *= 4.615299815794193e+06;  // H2O
  cpms[6] *= 2.519076112874398e+06;  // HO2
  cpms[7] *= 5.530071578419182e+06;  // CH3
  cpms[8] *= 5.182610869633635e+06;  // CH4
  cpms[9] *= 2.968390795484913e+06;  // CO
  cpms[10] *= 1.889264154639560e+06; // CO2
  cpms[11] *= 2.769087663409458e+06; // CH2O
  cpms[12] *= 2.967966951578939e+06; // N2
}

// Returns internal energy in mass units (Eq 30.)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKUMS(const amrex::Real T, amrex::Real ums[])
{
  amrex::Real RT = 8.31446261815324e+07 * T; // R*T

  speciesInternalEnergy(ums, T);

  for (int i = 0; i < 13; i++) {
    ums[i] *= RT * imw(i);
  }
}

// Returns enthalpy in mass units (Eq 27.)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKHMS(const amrex::Real T, amrex::Real hms[])
{
  amrex::Real RT = 8.31446261815324e+07 * T; // R*T

  speciesEnthalpy(hms, T);

  for (int i = 0; i < 13; i++) {
    hms[i] *= RT * imw(i);
  }
}

// Returns the entropies in mass units (Eq 28.)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKSMS(const amrex::Real T, amrex::Real sms[])
{
  speciesEntropy(sms, T);
  // multiply by R/molecularweight
  sms[0] *= 4.124237409798234e+07;  // H2
  sms[1] *= 8.248474819596468e+07;  // H
  sms[2] *= 5.196863940342046e+06;  // O
  sms[3] *= 2.598431970171023e+06;  // O2
  sms[4] *= 4.888847308845322e+06;  // OH
  sms[5] *= 4.615299815794193e+06;  // H2O
  sms[6] *= 2.519076112874398e+06;  // HO2
  sms[7] *= 5.530071578419182e+06;  // CH3
  sms[8] *= 5.182610869633635e+06;  // CH4
  sms[9] *= 2.968390795484913e+06;  // CO
  sms[10] *= 1.889264154639560e+06; // CO2
  sms[11] *= 2.769087663409458e+06; // CH2O
  sms[12] *= 2.967966951578939e+06; // N2
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
comp_qss_coeff(
  const amrex::Real* k_f,
  amrex::Real* qf,
  amrex::Real* qr,
  const amrex::Real* sc,
  const amrex::Real T,
  amrex::Real* g_RT,
  amrex::Real* g_RT_qss)
{
  const amrex::Real invT = 1.0 / T;
  [[maybe_unused]] const amrex::Real logT = log(T);
  // Kc from shared exp(-g/RT) factors where no factor or partial product can
  // overflow (checked by CEPTR on this T range); exp of the sum otherwise and
  // in single precision
  const bool kc_fast = sizeof(amrex::Real) == sizeof(double) &&
                       pele::physics::pack::all((T >= 200.0) & (T <= 10000.0));
  [[maybe_unused]] amrex::Real ge[13] = {}, inv_ge[13] = {};
  if (kc_fast) {
    for (int i = 0; i < 13; ++i) {
      ge[i] = exp(-g_RT[i]);
      inv_ge[i] = 1.0 / ge[i];
    }
  }
  [[maybe_unused]] amrex::Real ge_qss[4] = {}, inv_ge_qss[4] = {};
  if (kc_fast) {
    for (int i = 0; i < 4; ++i) {
      ge_qss[i] = exp(-g_RT_qss[i]);
      inv_ge_qss[i] = 1.0 / ge_qss[i];
    }
  }

  // reference concentration: P_atm / (RT) in inverse mol/m^3
  const amrex::Real refC = 101325 / 8.31446261815324 * invT;
  [[maybe_unused]] const amrex::Real refCinv = 1. / refC;
  // compute the mixture concentration
  [[maybe_unused]] amrex::Real mixture = 0.0;
  for (int i = 0; i < 13; ++i) {
    mixture += sc[i];
  }

  {
    // reaction 0: CH2 + H (+M) <=> CH3 (+M)
    amrex::Real Corr =
      mixture + sc[0] + (5) * sc[5] + sc[8] + (0.5) * sc[9] + sc[10];
    {
      const amrex::Real lnPred = log(amrex::max(Corr, amrex::Real(1e-20))) +
                                 (11.759785542901755) + (-2.34) * logT -
                                 (618.9600262034819) * invT;
      const amrex::Real redP = exp(lnPred);
      const amrex::Real F = redP / (1.0 + redP);
      const amrex::Real lnFcent = log(
        0.32 * exp(-T * 0.0128205128205128) +
        0.68 * exp(-T * 0.00050125313283208) + exp(-5590.0 * invT));
      const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const amrex::Real troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    qf[0] = Corr * k_f[0] * (sc[1]);
    qr[0] = Corr * k_f[0] *
            (kc_fast ? (inv_ge[7] * ge[1] * ge_qss[0])
                     : exp(-(g_RT[1] - g_RT[7] + g_RT_qss[0]))) *
            (refC) * (sc[7]);
  }

  {
    // reaction 2: H + HCO (+M) <=> CH2O (+M)
    amrex::Real Corr =
      mixture + sc[0] + (5) * sc[5] + sc[8] + (0.5) * sc[9] + sc[10];
    {
      const amrex::Real lnPred = log(amrex::max(Corr, amrex::Real(1e-20))) +
                                 (14.029437454173559) + (-3.05) * logT -
                                 (847.9249139454204) * invT;
      const amrex::Real redP = exp(lnPred);
      const amrex::Real F = redP / (1.0 + redP);
      const amrex::Real lnFcent = log(
        0.2176 * exp(-T * 0.003690036900369) +
        0.7824 * exp(-T * 0.000362976406533575) + exp(-6570.0 * invT));
      const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const amrex::Real troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    qf[1] = Corr * k_f[1] * (sc[1]);
    qr[1] = Corr * k_f[1] *
            (kc_fast ? (ge_qss[2] * inv_ge[11] * ge[1])
                     : exp(-(g_RT[1] - g_RT[11] + g_RT_qss[2]))) *
            (refC) * (sc[11]);
  }

  {
    // reaction 3: CH2O + H (+M) <=> CH2OH (+M)
    amrex::Real Corr =
      mixture + sc[0] + (5) * sc[5] + sc[8] + (0.5) * sc[9] + sc[10];
    {
      const amrex::Real lnPred = log(amrex::max(Corr, amrex::Real(1e-20))) +
                                 (33.091394341810954) + (-5.274) * logT -
                                 (1474.4332331513838) * invT;
      const amrex::Real redP = exp(lnPred);
      const amrex::Real F = redP / (1.0 + redP);
      const amrex::Real lnFcent = log(
        0.2813 * exp(-T * 0.00970873786407767) +
        0.7187 * exp(-T * 0.000774593338497289) + exp(-4160.0 * invT));
      const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const amrex::Real troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    qf[2] = Corr * k_f[2] * (sc[1] * sc[11]);
    qr[2] = Corr * k_f[2] *
            (kc_fast ? (inv_ge_qss[3] * ge[11] * ge[1])
                     : exp(-(g_RT[1] + g_RT[11] - g_RT_qss[3]))) *
            (refC) * (1.0);
  }

  {
    // reaction 17: HCO + H2O <=> CO + H + H2O
    qf[3] = k_f[3] * (sc[5]);
    qr[3] = k_f[3] *
            (kc_fast ? (ge_qss[2] * inv_ge[9] * inv_ge[1])
                     : exp(-(-g_RT[1] - g_RT[9] + g_RT_qss[2]))) *
            (refCinv) * (sc[1] * sc[5] * sc[9]);
  }

  {
    // reaction 18: HCO + M <=> CO + H + M
    const amrex::Real Corr =
      mixture + sc[0] + (-1) * sc[5] + sc[8] + (0.5) * sc[9] + sc[10];
    qf[4] = Corr * k_f[4] * (1.0);
    qr[4] = Corr * k_f[4] *
            (kc_fast ? (ge_qss[2] * inv_ge[9] * inv_ge[1])
                     : exp(-(-g_RT[1] - g_RT[9] + g_RT_qss[2]))) *
            (refCinv) * (sc[1] * sc[9]);
  }

  {
    // reaction 21: CH2 + O <=> H + HCO
    qf[5] = k_f[5] * (sc[2]);
    qr[5] = k_f[5] *
            (kc_fast ? (inv_ge_qss[2] * inv_ge[1] * ge[2] * ge_qss[0])
                     : exp(-(-g_RT[1] + g_RT[2] + g_RT_qss[0] - g_RT_qss[2]))) *
            (sc[1]);
  }

  {
    // reaction 22: CH2(S) + O <=> CO + H2
    qf[6] = k_f[6] * (sc[2]);
    qr[6] = k_f[6] *
            (kc_fast ? (inv_ge[0] * inv_ge[9] * ge[2] * ge_qss[1])
                     : exp(-(-g_RT[0] + g_RT[2] - g_RT[9] + g_RT_qss[1]))) *
            (sc[0] * sc[9]);
  }

  {
    // reaction 25: HCO + O <=> CO + OH
    qf[7] = k_f[7] * (sc[2]);
    qr[7] = k_f[7] *
            (kc_fast ? (inv_ge[4] * ge_qss[2] * inv_ge[9] * ge[2])
                     : exp(-(g_RT[2] - g_RT[4] - g_RT[9] + g_RT_qss[2]))) *
            (sc[4] * sc[9]);
  }

  {
    // reaction 26: HCO + O <=> CO2 + H
    qf[8] = k_f[8] * (sc[2]);
    qr[8] = k_f[8] *
            (kc_fast ? (ge_qss[2] * inv_ge[1] * ge[2] * inv_ge[10])
                     : exp(-(-g_RT[1] + g_RT[2] - g_RT[10] + g_RT_qss[2]))) *
            (sc[1] * sc[10]);
  }

  {
    // reaction 27: CH2O + O <=> HCO + OH
    qf[9] = k_f[9] * (sc[2] * sc[11]);
    qr[9] = k_f[9] *
            (kc_fast ? (inv_ge[4] * inv_ge_qss[2] * ge[11] * ge[2])
                     : exp(-(g_RT[2] - g_RT[4] + g_RT[11] - g_RT_qss[2]))) *
            (sc[4]);
  }

  {
    // reaction 28: CH2OH + O <=> CH2O + OH
    qf[10] = k_f[10] * (sc[2]);
    qr[10] = k_f[10] *
             (kc_fast ? (inv_ge[4] * ge_qss[3] * inv_ge[11] * ge[2])
                      : exp(-(g_RT[2] - g_RT[4] - g_RT[11] + g_RT_qss[3]))) *
             (sc[4] * sc[11]);
  }

  {
    // reaction 30: CH2O + O2 <=> HCO + HO2
    qf[11] = k_f[11] * (sc[3] * sc[11]);
    qr[11] = k_f[11] *
             (kc_fast ? (ge[3] * inv_ge[6] * inv_ge_qss[2] * ge[11])
                      : exp(-(g_RT[3] - g_RT[6] + g_RT[11] - g_RT_qss[2]))) *
             (sc[6]);
  }

  {
    // reaction 36: H + HCO <=> CO + H2
    qf[12] = k_f[12] * (sc[1]);
    qr[12] = k_f[12] *
             (kc_fast ? (inv_ge[0] * ge_qss[2] * inv_ge[9] * ge[1])
                      : exp(-(-g_RT[0] + g_RT[1] - g_RT[9] + g_RT_qss[2]))) *
             (sc[0] * sc[9]);
  }

  {
    // reaction 37: CH2O + H <=> H2 + HCO
    qf[13] = k_f[13] * (sc[1] * sc[11]);
    qr[13] = k_f[13] *
             (kc_fast ? (inv_ge[0] * inv_ge_qss[2] * ge[11] * ge[1])
                      : exp(-(-g_RT[0] + g_RT[1] + g_RT[11] - g_RT_qss[2]))) *
             (sc[0]);
  }

  {
    // reaction 38: CH2OH + H <=> CH2O + H2
    qf[14] = k_f[14] * (sc[1]);
    qr[14] = k_f[14] *
             (kc_fast ? (inv_ge[0] * ge_qss[3] * inv_ge[11] * ge[1])
                      : exp(-(-g_RT[0] + g_RT[1] - g_RT[11] + g_RT_qss[3]))) *
             (sc[0] * sc[11]);
  }

  {
    // reaction 39: CH2OH + H <=> CH3 + OH
    qf[15] = k_f[15] * (sc[1]);
    qr[15] = k_f[15] *
             (kc_fast ? (inv_ge[4] * ge_qss[3] * ge[1] * inv_ge[7])
                      : exp(-(g_RT[1] - g_RT[4] - g_RT[7] + g_RT_qss[3]))) *
             (sc[4] * sc[7]);
  }

  {
    // reaction 40: CH2OH + H <=> CH2(S) + H2O
    qf[16] = k_f[16] * (sc[1]);
    qr[16] = k_f[16] *
             (kc_fast ? (ge_qss[3] * ge[1] * inv_ge_qss[1] * inv_ge[5])
                      : exp(-(g_RT[1] - g_RT[5] - g_RT_qss[1] + g_RT_qss[3]))) *
             (sc[5]);
  }

  {
    // reaction 44: CH2 + OH <=> CH2O + H
    qf[17] = k_f[17] * (sc[4]);
    qr[17] = k_f[17] *
             (kc_fast ? (ge[4] * inv_ge[11] * inv_ge[1] * ge_qss[0])
                      : exp(-(-g_RT[1] + g_RT[4] - g_RT[11] + g_RT_qss[0]))) *
             (sc[1] * sc[11]);
  }

  {
    // reaction 45: CH2(S) + OH <=> CH2O + H
    qf[18] = k_f[18] * (sc[4]);
    qr[18] = k_f[18] *
             (kc_fast ? (ge[4] * inv_ge[11] * inv_ge[1] * ge_qss[1])
                      : exp(-(-g_RT[1] + g_RT[4] - g_RT[11] + g_RT_qss[1]))) *
             (sc[1] * sc[11]);
  }

  {
    // reaction 46: CH3 + OH <=> CH2 + H2O
    qf[19] = k_f[19] * (sc[4] * sc[7]);
    qr[19] = k_f[19] *
             (kc_fast ? (ge[4] * ge[7] * inv_ge_qss[0] * inv_ge[5])
                      : exp(-(g_RT[4] - g_RT[5] + g_RT[7] - g_RT_qss[0]))) *
             (sc[5]);
  }

  {
    // reaction 47: CH3 + OH <=> CH2(S) + H2O
    qf[20] = k_f[20] * (sc[4] * sc[7]);
    qr[20] = k_f[20] *
             (kc_fast ? (ge[4] * ge[7] * inv_ge_qss[1] * inv_ge[5])
                      : exp(-(g_RT[4] - g_RT[5] + g_RT[7] - g_RT_qss[1]))) *
             (sc[5]);
  }

  {
    // reaction 50: HCO + OH <=> CO + H2O
    qf[21] = k_f[21] * (sc[4]);
    qr[21] = k_f[21] *
             (kc_fast ? (ge[4] * ge_qss[2] * inv_ge[9] * inv_ge[5])
                      : exp(-(g_RT[4] - g_RT[5] - g_RT[9] + g_RT_qss[2]))) *
             (sc[5] * sc[9]);
  }

  {
    // reaction 51: CH2O + OH <=> H2O + HCO
    qf[22] = k_f[22] * (sc[4] * sc[11]);
    qr[22] = k_f[22] *
             (kc_fast ? (ge[4] * inv_ge_qss[2] * ge[11] * inv_ge[5])
                      : exp(-(g_RT[4] - g_RT[5] + g_RT[11] - g_RT_qss[2]))) *
             (sc[5]);
  }

  {
    // reaction 52: CH2OH + OH <=> CH2O + H2O
    qf[23] = k_f[23] * (sc[4]);
    qr[23] = k_f[23] *
             (kc_fast ? (ge[4] * ge_qss[3] * inv_ge[11] * inv_ge[5])
                      : exp(-(g_RT[4] - g_RT[5] - g_RT[11] + g_RT_qss[3]))) *
             (sc[5] * sc[11]);
  }

  {
    // reaction 53: CH2 + HO2 <=> CH2O + OH
    qf[24] = k_f[24] * (sc[6]);
    qr[24] = k_f[24] *
             (kc_fast ? (inv_ge[4] * ge[6] * inv_ge[11] * ge_qss[0])
                      : exp(-(-g_RT[4] + g_RT[6] - g_RT[11] + g_RT_qss[0]))) *
             (sc[4] * sc[11]);
  }

  {
    // reaction 56: CH2 + O2 <=> HCO + OH
    qf[25] = k_f[25] * (sc[3]);
    qr[25] = k_f[25] *
             (kc_fast ? (inv_ge[4] * ge[3] * inv_ge_qss[2] * ge_qss[0])
                      : exp(-(g_RT[3] - g_RT[4] + g_RT_qss[0] - g_RT_qss[2]))) *
             (sc[4]);
  }

  {
    // reaction 57: CH2 + H2 <=> CH3 + H
    qf[26] = k_f[26] * (sc[0]);
    qr[26] = k_f[26] *
             (kc_fast ? (ge[0] * inv_ge[7] * ge_qss[0] * inv_ge[1])
                      : exp(-(g_RT[0] - g_RT[1] - g_RT[7] + g_RT_qss[0]))) *
             (sc[1] * sc[7]);
  }

  {
    // reaction 58: CH2 + CH4 <=> 2 CH3
    qf[27] = k_f[27] * (sc[8]);
    qr[27] = k_f[27] *
             (kc_fast ? (inv_ge[7] * inv_ge[7] * ge_qss[0] * ge[8])
                      : exp(-(-2.000000 * g_RT[7] + g_RT[8] + g_RT_qss[0]))) *
             (sc[7] * sc[7]);
  }

  {
    // reaction 59: CH2(S) + N2 <=> CH2 + N2
    qf[28] = k_f[28] * (sc[12]);
    qr[28] = k_f[28] *
             (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                      : exp(-(-g_RT_qss[0] + g_RT_qss[1]))) *
             (sc[12]);
  }

  {
    // reaction 60: CH2(S) + O2 <=> CO + H + OH
    qf[29] = k_f[29] * (sc[3]);
    qr[29] =
      k_f[29] *
      (kc_fast ? (inv_ge[4] * ge[3] * inv_ge[9] * inv_ge[1] * ge_qss[1])
               : exp(-(-g_RT[1] + g_RT[3] - g_RT[4] - g_RT[9] + g_RT_qss[1]))) *
      (refCinv) * (sc[1] * sc[4] * sc[9]);
  }

  {
    // reaction 61: CH2(S) + O2 <=> CO + H2O
    qf[30] = k_f[30] * (sc[3]);
    qr[30] = k_f[30] *
             (kc_fast ? (ge[3] * inv_ge[9] * inv_ge[5] * ge_qss[1])
                      : exp(-(g_RT[3] - g_RT[5] - g_RT[9] + g_RT_qss[1]))) *
             (sc[5] * sc[9]);
  }

  {
    // reaction 62: CH2(S) + H2 <=> CH3 + H
    qf[31] = k_f[31] * (sc[0]);
    qr[31] = k_f[31] *
             (kc_fast ? (ge[0] * inv_ge[7] * ge_qss[1] * inv_ge[1])
                      : exp(-(g_RT[0] - g_RT[1] - g_RT[7] + g_RT_qss[1]))) *
             (sc[1] * sc[7]);
  }

  {
    // reaction 63: CH2(S) + H2O <=> CH2 + H2O
    qf[32] = k_f[32] * (sc[5]);
    qr[32] = k_f[32] *
             (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                      : exp(-(-g_RT_qss[0] + g_RT_qss[1]))) *
             (sc[5]);
  }

  {
    // reaction 64: CH2(S) + CH4 <=> 2 CH3
    qf[33] = k_f[33] * (sc[8]);
    qr[33] = k_f[33] *
             (kc_fast ? (inv_ge[7] * inv_ge[7] * ge_qss[1] * ge[8])
                      : exp(-(-2.000000 * g_RT[7] + g_RT[8] + g_RT_qss[1]))) *
             (sc[7] * sc[7]);
  }

  {
    // reaction 65: CH2(S) + CO <=> CH2 + CO
    qf[34] = k_f[34] * (sc[9]);
    qr[34] = k_f[34] *
             (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                      : exp(-(-g_RT_qss[0] + g_RT_qss[1]))) *
             (sc[9]);
  }

  {
    // reaction 66: CH2(S) + CO2 <=> CH2 + CO2
    qf[35] = k_f[35] * (sc[10]);
    qr[35] = k_f[35] *
             (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                      : exp(-(-g_RT_qss[0] + g_RT_qss[1]))) *
             (sc[10]);
  }

  {
    // reaction 67: CH2(S) + CO2 <=> CH2O + CO
    qf[36] = k_f[36] * (sc[10]);
    qr[36] = k_f[36] *
             (kc_fast ? (inv_ge[9] * ge[10] * ge_qss[1] * inv_ge[11])
                      : exp(-(-g_RT[9] + g_RT[10] - g_RT[11] + g_RT_qss[1]))) *
             (sc[9] * sc[11]);
  }

  {
    // reaction 69: CH3 + HCO <=> CH4 + CO
    qf[37] = k_f[37] * (sc[7]);
    qr[37] = k_f[37] *
             (kc_fast ? (ge_qss[2] * inv_ge[8] * ge[7] * inv_ge[9])
                      : exp(-(g_RT[7] - g_RT[8] - g_RT[9] + g_RT_qss[2]))) *
             (sc[8] * sc[9]);
  }

  {
    // reaction 70: CH2O + CH3 <=> CH4 + HCO
    qf[38] = k_f[38] * (sc[7] * sc[11]);
    qr[38] = k_f[38] *
             (kc_fast ? (inv_ge_qss[2] * ge[7] * ge[11] * inv_ge[8])
                      : exp(-(g_RT[7] - g_RT[8] + g_RT[11] - g_RT_qss[2]))) *
             (sc[8]);
  }

  {
    // reaction 71: HCO + O2 <=> CO + HO2
    qf[39] = k_f[39] * (sc[3]);
    qr[39] = k_f[39] *
             (kc_fast ? (ge[3] * inv_ge[6] * ge_qss[2] * inv_ge[9])
                      : exp(-(g_RT[3] - g_RT[6] - g_RT[9] + g_RT_qss[2]))) *
             (sc[6] * sc[9]);
  }

  {
    // reaction 72: CH2OH + O2 <=> CH2O + HO2
    qf[40] = k_f[40] * (sc[3]);
    qr[40] = k_f[40] *
             (kc_fast ? (ge[3] * inv_ge[6] * ge_qss[3] * inv_ge[11])
                      : exp(-(g_RT[3] - g_RT[6] - g_RT[11] + g_RT_qss[3]))) *
             (sc[6] * sc[11]);
  }
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
comp_k_f_qss(
  [[maybe_unused]] const amrex::Real T,
  const amrex::Real invT,
  [[maybe_unused]] const amrex::Real logT,
  amrex::Real* k_f)
{
  // reaction 0: CH2 + H (+M) <=> CH3 (+M)
  k_f[0] = 25000000000.0 * exp((-0.8) * logT);
  // reaction 2: H + HCO (+M) <=> CH2O (+M)
  k_f[1] = 1090000.0 * exp((0.48) * logT - (-130.837078709679) * invT);
  // reaction 3: CH2O + H (+M) <=> CH2OH (+M)
  k_f[2] = 540000.0 * exp((0.454) * logT - (1811.59032059556) * invT);
  // reaction 17: HCO + H2O <=> CO + H + H2O
  k_f[3] = 2244000000000.0 * (invT)*exp(-(8554.73206947902) * invT);
  // reaction 18: HCO + M <=> CO + H + M
  k_f[4] = 187000000000.0 * (invT)*exp(-(8554.73206947902) * invT);
  // reaction 21: CH2 + O <=> H + HCO
  k_f[5] = 80000000.0;
  // reaction 22: CH2(S) + O <=> CO + H2
  k_f[6] = 15000000.0;
  // reaction 25: HCO + O <=> CO + OH
  k_f[7] = 30000000.0;
  // reaction 26: HCO + O <=> CO2 + H
  k_f[8] = 30000000.0;
  // reaction 27: CH2O + O <=> HCO + OH
  k_f[9] = 39000000.0 * exp(-(1781.39714858563) * invT);
  // reaction 28: CH2OH + O <=> CH2O + OH
  k_f[10] = 10000000.0;
  // reaction 30: CH2O + O2 <=> HCO + HO2
  k_f[11] = 100000000.0 * exp(-(20128.7813399506) * invT);
  // reaction 36: H + HCO <=> CO + H2
  k_f[12] = 73400000.0;
  // reaction 37: CH2O + H <=> H2 + HCO
  k_f[13] = 23000.0 * exp((1.05) * logT - (1648.04397220846) * invT);
  // reaction 38: CH2OH + H <=> CH2O + H2
  k_f[14] = 20000000.0;
  // reaction 39: CH2OH + H <=> CH3 + OH
  k_f[15] = 12000000.0;
  // reaction 40: CH2OH + H <=> CH2(S) + H2O
  k_f[16] = 6000000.0;
  // reaction 44: CH2 + OH <=> CH2O + H
  k_f[17] = 20000000.0;
  // reaction 45: CH2(S) + OH <=> CH2O + H
  k_f[18] = 30000000.0;
  // reaction 46: CH3 + OH <=> CH2 + H2O
  k_f[19] = 56.0 * exp((1.6) * logT - (2727.44987156331) * invT);
  // reaction 47: CH3 + OH <=> CH2(S) + H2O
  k_f[20] = 25010000.0;
  // reaction 50: HCO + OH <=> CO + H2O
  k_f[21] = 50000000.0;
  // reaction 51: CH2O + OH <=> H2O + HCO
  k_f[22] = 3430.0 * exp((1.18) * logT - (-224.939131473948) * invT);
  // reaction 52: CH2OH + OH <=> CH2O + H2O
  k_f[23] = 5000000.0;
  // reaction 53: CH2 + HO2 <=> CH2O + OH
  k_f[24] = 20000000.0;
  // reaction 56: CH2 + O2 <=> HCO + OH
  k_f[25] = 13200000.0 * exp(-(754.829300248149) * invT);
  // reaction 57: CH2 + H2 <=> CH3 + H
  k_f[26] = 0.5 * (T * T) * exp(-(3638.27722719608) * invT);
  // reaction 58: CH2 + CH4 <=> 2 CH3
  k_f[27] = 2.46 * (T * T) * exp(-(4161.62554203479) * invT);
  // reaction 59: CH2(S) + N2 <=> CH2 + N2
  k_f[28] = 15000000.0 * exp(-(301.93172009926) * invT);
  // reaction 60: CH2(S) + O2 <=> CO + H + OH
  k_f[29] = 28000000.0;
  // reaction 61: CH2(S) + O2 <=> CO + H2O
  k_f[30] = 12000000.0;
  // reaction 62: CH2(S) + H2 <=> CH3 + H
  k_f[31] = 70000000.0;
  // reaction 63: CH2(S) + H2O <=> CH2 + H2O
  k_f[32] = 30000000.0;
  // reaction 64: CH2(S) + CH4 <=> 2 CH3
  k_f[33] = 16000000.0 * exp(-(-286.835134094297) * invT);
  // reaction 65: CH2(S) + CO <=> CH2 + CO
  k_f[34] = 9000000.0;
  // reaction 66: CH2(S) + CO2 <=> CH2 + CO2
  k_f[35] = 7000000.0;
  // reaction 67: CH2(S) + CO2 <=> CH2O + CO
  k_f[36] = 14000000.0;
  // reaction 69: CH3 + HCO <=> CH4 + CO
  k_f[37] = 26480000.0;
  // reaction 70: CH2O + CH3 <=> CH4 + HCO
  k_f[38] = 0.00332 * exp((2.81) * logT - (2948.86646630277) * invT);
  // reaction 71: HCO + O2 <=> CO + HO2
  k_f[39] = 7600000.0 * exp(-(201.287813399506) * invT);
  // reaction 72: CH2OH + O2 <=> CH2O + HO2
  k_f[40] = 18000000.0 * exp(-(452.897580148889) * invT);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
comp_sc_qss(
  amrex::Real* sc_qss, const amrex::Real* qf_co, const amrex::Real* qr_co)
{
  amrex::Real epsilon = 1e-12;

  // QSSA coupling between HCO  CH2OH  CH2(S)  CH2
  // QSSA species 2: HCO

  amrex::Real HCO_num = epsilon + 1.0 * qr_co[1] + 1.0 * qr_co[3] +
                        1.0 * qr_co[4] + 1.0 * qr_co[7] + 1.0 * qr_co[8] +
                        1.0 * qf_co[9] + 1.0 * qf_co[11] + 1.0 * qr_co[12] +
                        1.0 * qf_co[13] + 1.0 * qr_co[21] + 1.0 * qf_co[22] +
                        1.0 * qr_co[37] + 1.0 * qf_co[38] + 1.0 * qr_co[39];
  amrex::Real HCO_denom = epsilon - qf_co[1] - qf_co[3] - qf_co[4] - qr_co[5] -
                          qf_co[7] - qf_co[8] - qr_co[9] - qr_co[11] -
                          qf_co[12] - qr_co[13] - qf_co[21] - qr_co[22] -
                          qr_co[25] - qf_co[37] - qr_co[38] - qf_co[39];
  amrex::Real HCO_rhs = -HCO_num / HCO_denom;

  amrex::Real HCO_CH2 =
    (epsilon + 1.0 * qf_co[5] + 1.0 * qf_co[25]) / HCO_denom;

  // QSSA species 3: CH2OH

  amrex::Real CH2OH_num = epsilon + 1.0 * qf_co[2] + 1.0 * qr_co[10] +
                          1.0 * qr_co[14] + 1.0 * qr_co[15] + 1.0 * qr_co[23] +
                          1.0 * qr_co[40];
  amrex::Real CH2OH_denom = epsilon - qr_co[2] - qf_co[10] - qf_co[14] -
                            qf_co[15] - qf_co[16] - qf_co[23] - qf_co[40];
  amrex::Real CH2OH_rhs = -CH2OH_num / CH2OH_denom;

  amrex::Real CH2OH_CH2_S = (epsilon + 1.0 * qr_co[16]) / CH2OH_denom;

  // QSSA species 1: CH2(S)

  amrex::Real CH2_S_num = epsilon + 1.0 * qr_co[6] + 1.0 * qr_co[18] +
                          1.0 * qf_co[20] + 1.0 * qr_co[29] + 1.0 * qr_co[30] +
                          1.0 * qr_co[31] + 1.0 * qr_co[33] + 1.0 * qr_co[36];
  amrex::Real CH2_S_denom = epsilon - qf_co[6] - qr_co[16] - qf_co[18] -
                            qr_co[20] - qf_co[28] - qf_co[29] - qf_co[30] -
                            qf_co[31] - qf_co[32] - qf_co[33] - qf_co[34] -
                            qf_co[35] - qf_co[36];
  amrex::Real CH2_S_rhs = -CH2_S_num / CH2_S_denom;

  amrex::Real CH2_S_CH2OH = (epsilon + 1.0 * qf_co[16]) / CH2_S_denom;
  amrex::Real CH2_S_CH2 = (epsilon + 1.0 * qr_co[28] + 1.0 * qr_co[32] +
                           1.0 * qr_co[34] + 1.0 * qr_co[35]) /
                          CH2_S_denom;

  // QSSA species 0: CH2

  amrex::Real CH2_num = epsilon + 1.0 * qr_co[0] + 1.0 * qr_co[17] +
                        1.0 * qf_co[19] + 1.0 * qr_co[24] + 1.0 * qr_co[26] +
                        1.0 * qr_co[27];
  amrex::Real CH2_denom = epsilon - qf_co[0] - qf_co[5] - qf_co[17] -
                          qr_co[19] - qf_co[24] - qf_co[25] - qf_co[26] -
                          qf_co[27] - qr_co[28] - qr_co[32] - qr_co[34] -
                          qr_co[35];
  amrex::Real CH2_rhs = -CH2_num / CH2_denom;

  amrex::Real CH2_HCO =
    (epsilon + 1.0 * qr_co[5] + 1.0 * qr_co[25]) / CH2_denom;
  amrex::Real CH2_CH2_S = (epsilon + 1.0 * qf_co[28] + 1.0 * qf_co[32] +
                           1.0 * qf_co[34] + 1.0 * qf_co[35]) /
                          CH2_denom;

  // Putting it all together
  amrex::Real H_0 = CH2_HCO;
  amrex::Real H_1 = CH2_S_CH2OH;
  amrex::Real H_2 = CH2_CH2_S / (1 - CH2OH_CH2_S * H_1);
  sc_qss[0] =
    ((CH2_rhs - HCO_rhs * H_0) - (CH2_S_rhs - CH2OH_rhs * H_1) * H_2) /
    ((1 - HCO_CH2 * H_0) - CH2_S_CH2 * H_2);

  sc_qss[1] = ((CH2_S_rhs - CH2OH_rhs * H_1) - (CH2_S_CH2 * sc_qss[0])) /
              (1 - CH2OH_CH2_S * H_1);

  sc_qss[3] = CH2OH_rhs - (+CH2OH_CH2_S * sc_qss[1]);

  sc_qss[2] = HCO_rhs - (HCO_CH2 * sc_qss[0]);
}

// GPU version of productionRate: no more use of thermo namespace vectors
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
comp_qfqr(
  amrex::Real* qf,
  amrex::Real* qr,
  const amrex::Real* sc,
  const amrex::Real* sc_qss,
  const amrex::Real T,
  const amrex::Real invT,
  [[maybe_unused]] const amrex::Real logT)
{

  // reaction 0: CH2 + H (+M) <=> CH3 (+M)
  qf[0] = sc[1] * sc_qss[0];
  qr[0] = sc[7];

  // reaction 1: CH3 + H (+M) <=> CH4 (+M)
  qf[1] = sc[1] * sc[7];
  qr[1] = sc[8];

  // reaction 2: H + HCO (+M) <=> CH2O (+M)
  qf[2] = sc[1] * sc_qss[2];
  qr[2] = sc[11];

  // reaction 3: CH2O + H (+M) <=> CH2OH (+M)
  qf[3] = sc[1] * sc[11];
  qr[3] = sc_qss[3];

  // reaction 4: CO + H2 (+M) <=> CH2O (+M)
  qf[4] = sc[0] * sc[9];
  qr[4] = sc[11];

  // reaction 5: 2 O + M <=> O2 + M
  qf[5] = (sc[2] * sc[2]);
  qr[5] = sc[3];

  // reaction 6: H + O + M <=> OH + M
  qf[6] = sc[1] * sc[2];
  qr[6] = sc[4];

  // reaction 7: CO + O + M <=> CO2 + M
  qf[7] = sc[2] * sc[9];
  qr[7] = sc[10];

  // reaction 8: H + O2 + M <=> HO2 + M
  qf[8] = sc[1] * sc[3];
  qr[8] = sc[6];

  // reaction 9: H + O2 + O2 <=> HO2 + O2
  qf[9] = sc[1] * (sc[3] * sc[3]);
  qr[9] = sc[3] * sc[6];

  // reaction 10: H + O2 + H2O <=> HO2 + H2O
  qf[10] = sc[1] * sc[3] * sc[5];
  qr[10] = sc[5] * sc[6];

  // reaction 11: H + O2 + N2 <=> HO2 + N2
  qf[11] = sc[1] * sc[3] * sc[12];
  qr[11] = sc[6] * sc[12];

  // reaction 12: 2 H + M <=> H2 + M
  qf[12] = (sc[1] * sc[1]);
  qr[12] = sc[0];

  // reaction 13: 2 H + H2 <=> H2 + H2
  qf[13] = sc[0] * (sc[1] * sc[1]);
  qr[13] = (sc[0] * sc[0]);

  // reaction 14: 2 H + H2O <=> H2 + H2O
  qf[14] = (sc[1] * sc[1]) * sc[5];
  qr[14] = sc[0] * sc[5];

  // reaction 15: 2 H + CO2 <=> H2 + CO2
  qf[15] = (sc[1] * sc[1]) * sc[10];
  qr[15] = sc[0] * sc[10];

  // reaction 16: H + OH + M <=> H2O + M
  qf[16] = sc[1] * sc[4];
  qr[16] = sc[5];

  // reaction 17: HCO + H2O <=> CO + H + H2O
  qf[17] = sc[5] * sc_qss[2];
  qr[17] = sc[1] * sc[5] * sc[9];

  // reaction 18: HCO + M <=> CO + H + M
  qf[18] = sc_qss[2];
  qr[18] = sc[1] * sc[9];

  // reaction 19: H2 + O <=> H + OH
  qf[19] = sc[0] * sc[2];
  qr[19] = sc[1] * sc[4];

  // reaction 20: HO2 + O <=> O2 + OH
  qf[20] = sc[2] * sc[6];
  qr[20] = sc[3] * sc[4];

  // reaction 21: CH2 + O <=> H + HCO
  qf[21] = sc[2] * sc_qss[0];
  qr[21] = sc[1] * sc_qss[2];

  // reaction 22: CH2(S) + O <=> CO + H2
  qf[22] = sc[2] * sc_qss[1];
  qr[22] = sc[0] * sc[9];

  // reaction 23: CH3 + O <=> CH2O + H
  qf[23] = sc[2] * sc[7];
  qr[23] = sc[1] * sc[11];

  // reaction 24: CH4 + O <=> CH3 + OH
  qf[24] = sc[2] * sc[8];
  qr[24] = sc[4] * sc[7];

  // reaction 25: HCO + O <=> CO + OH
  qf[25] = sc[2] * sc_qss[2];
  qr[25] = sc[4] * sc[9];

  // reaction 26: HCO + O <=> CO2 + H
  qf[26] = sc[2] * sc_qss[2];
  qr[26] = sc[1] * sc[10];

  // reaction 27: CH2O + O <=> HCO + OH
  qf[27] = sc[2] * sc[11];
  qr[27] = sc[4] * sc_qss[2];

  // reaction 28: CH2OH + O <=> CH2O + OH
  qf[28] = sc[2] * sc_qss[3];
  qr[28] = sc[4] * sc[11];

  // reaction 29: CO + O2 <=> CO2 + O
  qf[29] = sc[3] * sc[9];
  qr[29] = sc[2] * sc[10];

  // reaction 30: CH2O + O2 <=> HCO + HO2
  qf[30] = sc[3] * sc[11];
  qr[30] = sc[6] * sc_qss[2];

  // reaction 31: H + O2 <=> O + OH
  qf[31] = sc[1] * sc[3];
  qr[31] = sc[2] * sc[4];

  // reaction 32: H + HO2 <=> H2O + O
  qf[32] = sc[1] * sc[6];
  qr[32] = sc[2] * sc[5];

  // reaction 33: H + HO2 <=> H2 + O2
  qf[33] = sc[1] * sc[6];
  qr[33] = sc[0] * sc[3];

  // reaction 34: H + HO2 <=> 2 OH
  qf[34] = sc[1] * sc[6];
  qr[34] = (sc[4] * sc[4]);

  // reaction 35: CH4 + H <=> CH3 + H2
  qf[35] = sc[1] * sc[8];
  qr[35] = sc[0] * sc[7];

  // reaction 36: H + HCO <=> CO + H2
  qf[36] = sc[1] * sc_qss[2];
  qr[36] = sc[0] * sc[9];

  // reaction 37: CH2O + H <=> H2 + HCO
  qf[37] = sc[1] * sc[11];
  qr[37] = sc[0] * sc_qss[2];

  // reaction 38: CH2OH + H <=> CH2O + H2
  qf[38] = sc[1] * sc_qss[3];
  qr[38] = sc[0] * sc[11];

  // reaction 39: CH2OH + H <=> CH3 + OH
  qf[39] = sc[1] * sc_qss[3];
  qr[39] = sc[4] * sc[7];

  // reaction 40: CH2OH + H <=> CH2(S) + H2O
  qf[40] = sc[1] * sc_qss[3];
  qr[40] = sc[5] * sc_qss[1];

  // reaction 41: H2 + OH <=> H + H2O
  qf[41] = sc[0] * sc[4];
  qr[41] = sc[1] * sc[5];

  // reaction 42: 2 OH <=> H2O + O
  qf[42] = (sc[4] * sc[4]);
  qr[42] = sc[2] * sc[5];

  // reaction 43: HO2 + OH <=> H2O + O2
  qf[43] = sc[4] * sc[6];
  qr[43] = sc[3] * sc[5];

  // reaction 44: CH2 + OH <=> CH2O + H
  qf[44] = sc[4] * sc_qss[0];
  qr[44] = sc[1] * sc[11];

  // reaction 45: CH2(S) + OH <=> CH2O + H
  qf[45] = sc[4] * sc_qss[1];
  qr[45] = sc[1] * sc[11];

  // reaction 46: CH3 + OH <=> CH2 + H2O
  qf[46] = sc[4] * sc[7];
  qr[46] = sc[5] * sc_qss[0];

  // reaction 47: CH3 + OH <=> CH2(S) + H2O
  qf[47] = sc[4] * sc[7];
  qr[47] = sc[5] * sc_qss[1];

  // reaction 48: CH4 + OH <=> CH3 + H2O
  qf[48] = sc[4] * sc[8];
  qr[48] = sc[5] * sc[7];

  // reaction 49: CO + OH <=> CO2 + H
  qf[49] = sc[4] * sc[9];
  qr[49] = sc[1] * sc[10];

  // reaction 50: HCO + OH <=> CO + H2O
  qf[50] = sc[4] * sc_qss[2];
  qr[50] = sc[5] * sc[9];

  // reaction 51: CH2O + OH <=> H2O + HCO
  qf[51] = sc[4] * sc[11];
  qr[51] = sc[5] * sc_qss[2];

  // reaction 52: CH2OH + OH <=> CH2O + H2O
  qf[52] = sc[4] * sc_qss[3];
  qr[52] = sc[5] * sc[11];

  // reaction 53: CH2 + HO2 <=> CH2O + OH
  qf[53] = sc[6] * sc_qss[0];
  qr[53] = sc[4] * sc[11];

  // reaction 54: CH3 + HO2 <=> CH4 + O2
  qf[54] = sc[6] * sc[7];
  qr[54] = sc[3] * sc[8];

  // reaction 55: CO + HO2 <=> CO2 + OH
  qf[55] = sc[6] * sc[9];
  qr[55] = sc[4] * sc[10];

  // reaction 56: CH2 + O2 <=> HCO + OH
  qf[56] = sc[3] * sc_qss[0];
  qr[56] = sc[4] * sc_qss[2];

  // reaction 57: CH2 + H2 <=> CH3 + H
  qf[57] = sc[0] * sc_qss[0];
  qr[57] = sc[1] * sc[7];

  // reaction 58: CH2 + CH4 <=> 2 CH3
  qf[58] = sc[8] * sc_qss[0];
  qr[58] = (sc[7] * sc[7]);

  // reaction 59: CH2(S) + N2 <=> CH2 + N2
  qf[59] = sc[12] * sc_qss[1];
  qr[59] = sc[12] * sc_qss[0];

  // reaction 60: CH2(S) + O2 <=> CO + H + OH
  qf[60] = sc[3] * sc_qss[1];
  qr[60] = sc[1] * sc[4] * sc[9];

  // reaction 61: CH2(S) + O2 <=> CO + H2O
  qf[61] = sc[3] * sc_qss[1];
  qr[61] = sc[5] * sc[9];

  // reaction 62: CH2(S) + H2 <=> CH3 + H
  qf[62] = sc[0] * sc_qss[1];
  qr[62] = sc[1] * sc[7];

  // reaction 63: CH2(S) + H2O <=> CH2 + H2O
  qf[63] = sc[5] * sc_qss[1];
  qr[63] = sc[5] * sc_qss[0];

  // reaction 64: CH2(S) + CH4 <=> 2 CH3
  qf[64] = sc[8] * sc_qss[1];
  qr[64] = (sc[7] * sc[7]);

  // reaction 65: CH2(S) + CO <=> CH2 + CO
  qf[65] = sc[9] * sc_qss[1];
  qr[65] = sc[9] * sc_qss[0];

  // reaction 66: CH2(S) + CO2 <=> CH2 + CO2
  qf[66] = sc[10] * sc_qss[1];
  qr[66] = sc[10] * sc_qss[0];

  // reaction 67: CH2(S) + CO2 <=> CH2O + CO
  qf[67] = sc[10] * sc_qss[1];
  qr[67] = sc[9] * sc[11];

  // reaction 68: CH3 + O2 <=> CH2O + OH
  qf[68] = sc[3] * sc[7];
  qr[68] = sc[4] * sc[11];

  // reaction 69: CH3 + HCO <=> CH4 + CO
  qf[69] = sc[7] * sc_qss[2];
  qr[69] = sc[8] * sc[9];

  // reaction 70: CH2O + CH3 <=> CH4 + HCO
  qf[70] = sc[7] * sc[11];
  qr[70] = sc[8] * sc_qss[2];

  // reaction 71: HCO + O2 <=> CO + HO2
  qf[71] = sc[3] * sc_qss[2];
  qr[71] = sc[6] * sc[9];

  // reaction 72: CH2OH + O2 <=> CH2O + HO2
  qf[72] = sc[3] * sc_qss[3];
  qr[72] = sc[6] * sc[11];

  // compute the mixture concentration
  [[maybe_unused]] amrex::Real mixture = 0.0;
  for (int i = 0; i < 13; ++i) {
    mixture += sc[i];
  }

  for (int i = 0; i < 4; ++i) {
    mixture += sc_qss[i];
  }

  // third-body enhancements used by several reactions
  const amrex::Real tb0 =
    mixture + sc[0] + (5) * sc[5] + sc[8] + (0.5) * sc[9] + sc[10];
  const amrex::Real lntb0 = log(amrex::max(tb0, amrex::Real(1e-20)));

  // compute the Gibbs free energy
  amrex::Real g_RT[13];
  gibbs(g_RT, T);
  amrex::Real g_RT_qss[4];
  gibbs_qss(g_RT_qss, T);
  // Kc from shared exp(-g/RT) factors where no factor or partial product can
  // overflow (checked by CEPTR on this T range); exp of the sum otherwise and
  // in single precision
  const bool kc_fast = sizeof(amrex::Real) == sizeof(double) &&
                       pele::physics::pack::all((T >= 200.0) & (T <= 10000.0));
  [[maybe_unused]] amrex::Real ge[13] = {}, inv_ge[13] = {};
  if (kc_fast) {
    for (int i = 0; i < 13; ++i) {
      ge[i] = exp(-g_RT[i]);
      inv_ge[i] = 1.0 / ge[i];
    }
  }
  [[maybe_unused]] amrex::Real ge_qss[4] = {}, inv_ge_qss[4] = {};
  if (kc_fast) {
    for (int i = 0; i < 4; ++i) {
      ge_qss[i] = exp(-g_RT_qss[i]);
      inv_ge_qss[i] = 1.0 / ge_qss[i];
    }
  }

  // reference concentration: P_atm / (RT) in inverse mol/m^3
  amrex::Real refC = 101325 / 8.31446261815324 * invT;
  [[maybe_unused]] amrex::Real refCinv = 1 / refC;

  // Evaluate the kfs
  [[maybe_unused]] amrex::Real k_f, Corr;

  // reaction 0:  CH2 + H (+M) <=> CH3 (+M)
  k_f = 25000000000.0 * exp((-0.8) * logT);
  {
    const amrex::Real lnPred = lntb0 + (11.759785542901755) + (-2.34) * logT -
                               (618.9600262034819) * invT;
    const amrex::Real redP = exp(lnPred);
    const amrex::Real F = redP / (1.0 + redP);
    const amrex::Real lnFcent = log(
      0.32 * exp(-T * 0.0128205128205128) +
      0.68 * exp(-T * 0.00050125313283208) + exp(-5590.0 * invT));
    const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
    const amrex::Real troe =
      troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
    const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
    Corr = F * F_troe;
  }
  qf[0] *= Corr * k_f;
  qr[0] *= Corr * k_f *
           (kc_fast ? (inv_ge[7] * ge[1] * ge_qss[0])
                    : exp(-(g_RT[1] - g_RT[7] + g_RT_qss[0]))) *
           (refC);
  // reaction 1:  CH3 + H (+M) <=> CH4 (+M)
  k_f = 12700000000.0 * exp((-0.63) * logT - (192.733081330027) * invT);
  {
    const amrex::Real lnPred = lntb0 + (25.996467272971223) + (-4.13) * logT -
                               (1035.1225804069613) * invT;
    const amrex::Real redP = exp(lnPred);
    const amrex::Real F = redP / (1.0 + redP);
    const amrex::Real lnFcent = log(
      0.217 * exp(-T * 0.0135135135135135) +
      0.783 * exp(-T * 0.000340020401224073) + exp(-6964.0 * invT));
    const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
    const amrex::Real troe =
      troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
    const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
    Corr = F * F_troe;
  }
  qf[1] *= Corr * k_f;
  qr[1] *= Corr * k_f *
           (kc_fast ? (ge[7] * inv_ge[8] * ge[1])
                    : exp(-(g_RT[1] + g_RT[7] - g_RT[8]))) *
           (refC);
  // reaction 2:  H + HCO (+M) <=> CH2O (+M)
  k_f = 1090000.0 * exp((0.48) * logT - (-130.837078709679) * invT);
  {
    const amrex::Real lnPred = lntb0 + (14.029437454173559) + (-3.05) * logT -
                               (847.9249139454204) * invT;
    const amrex::Real redP = exp(lnPred);
    const amrex::Real F = redP / (1.0 + redP);
    const amrex::Real lnFcent = log(
      0.2176 * exp(-T * 0.003690036900369) +
      0.7824 * exp(-T * 0.000362976406533575) + exp(-6570.0 * invT));
    const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
    const amrex::Real troe =
      troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
    const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
    Corr = F * F_troe;
  }
  qf[2] *= Corr * k_f;
  qr[2] *= Corr * k_f *
           (kc_fast ? (ge_qss[2] * inv_ge[11] * ge[1])
                    : exp(-(g_RT[1] - g_RT[11] + g_RT_qss[2]))) *
           (refC);
  // reaction 3:  CH2O + H (+M) <=> CH2OH (+M)
  k_f = 540000.0 * exp((0.454) * logT - (1811.59032059556) * invT);
  {
    const amrex::Real lnPred = lntb0 + (33.091394341810954) + (-5.274) * logT -
                               (1474.4332331513838) * invT;
    const amrex::Real redP = exp(lnPred);
    const amrex::Real F = redP / (1.0 + redP);
    const amrex::Real lnFcent = log(
      0.2813 * exp(-T * 0.00970873786407767) +
      0.7187 * exp(-T * 0.000774593338497289) + exp(-4160.0 * invT));
    const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
    const amrex::Real troe =
      troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
    const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
    Corr = F * F_troe;
  }
  qf[3] *= Corr * k_f;
  qr[3] *= Corr * k_f *
           (kc_fast ? (inv_ge_qss[3] * ge[11] * ge[1])
                    : exp(-(g_RT[1] + g_RT[11] - g_RT_qss[3]))) *
           (refC);
  // reaction 4:  CO + H2 (+M) <=> CH2O (+M)
  k_f = 43.0 * exp((1.5) * logT - (40056.2748665018) * invT);
  {
    const amrex::Real lnPred = lntb0 + (32.400917096820216) + (-4.92) * logT -
                               (2390.2927841191413) * invT;
    const amrex::Real redP = exp(lnPred);
    const amrex::Real F = redP / (1.0 + redP);
    const amrex::Real lnFcent = log(
      0.0679999999999999 * exp(-T * 0.0050761421319797) +
      0.932 * exp(-T * 0.000649350649350649) + exp(-10300.0 * invT));
    const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
    const amrex::Real troe =
      troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
    const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
    Corr = F * F_troe;
  }
  qf[4] *= Corr * k_f;
  qr[4] *= Corr * k_f *
           (kc_fast ? (ge[0] * inv_ge[11] * ge[9])
                    : exp(-(g_RT[0] + g_RT[9] - g_RT[11]))) *
           (refC);
  // reaction 5:  2 O + M <=> O2 + M
  k_f = 120000.0 * (invT);
  Corr = mixture + (1.4) * sc[0] + (14.4) * sc[5] + sc[8] + (0.75) * sc[9] +
         (2.6) * sc[10];
  qf[5] *= Corr * k_f;
  qr[5] *= Corr * k_f *
           (kc_fast ? (inv_ge[3] * ge[2] * ge[2])
                    : exp(-(2.000000 * g_RT[2] - g_RT[3]))) *
           (refC);
  // reaction 6:  H + O + M <=> OH + M
  k_f = 500000.0 * (invT);
  Corr = tb0;
  qf[6] *= Corr * k_f;
  qr[6] *= Corr * k_f *
           (kc_fast ? (inv_ge[4] * ge[1] * ge[2])
                    : exp(-(g_RT[1] + g_RT[2] - g_RT[4]))) *
           (refC);
  // reaction 7:  CO + O + M <=> CO2 + M
  k_f = 602.0 * exp(-(1509.6586004963) * invT);
  Corr = mixture + sc[0] + (5) * sc[3] + (5) * sc[5] + sc[8] + (0.5) * sc[9] +
         (2.5) * sc[10];
  qf[7] *= Corr * k_f;
  qr[7] *= Corr * k_f *
           (kc_fast ? (ge[9] * ge[2] * inv_ge[10])
                    : exp(-(g_RT[2] + g_RT[9] - g_RT[10]))) *
           (refC);
  // reaction 8:  H + O2 + M <=> HO2 + M
  k_f = 2800000.0 * exp((-0.86) * logT);
  Corr = mixture + (-1) * sc[3] + (-1) * sc[5] + (-0.25) * sc[9] +
         (0.5) * sc[10] + (-1) * sc[12];
  qf[8] *= Corr * k_f;
  qr[8] *= Corr * k_f *
           (kc_fast ? (ge[3] * inv_ge[6] * ge[1])
                    : exp(-(g_RT[1] + g_RT[3] - g_RT[6]))) *
           (refC);
  // reaction 9:  H + O2 + O2 <=> HO2 + O2
  k_f = 300000000.0 * exp((-1.72) * logT);
  qf[9] *= k_f;
  qr[9] *= k_f *
           (kc_fast ? (ge[3] * inv_ge[6] * ge[1])
                    : exp(-(g_RT[1] + g_RT[3] - g_RT[6]))) *
           (refC);
  // reaction 10:  H + O2 + H2O <=> HO2 + H2O
  k_f = 9380000.0 * exp((-0.76) * logT);
  qf[10] *= k_f;
  qr[10] *= k_f *
            (kc_fast ? (ge[3] * inv_ge[6] * ge[1])
                     : exp(-(g_RT[1] + g_RT[3] - g_RT[6]))) *
            (refC);
  // reaction 11:  H + O2 + N2 <=> HO2 + N2
  k_f = 375000000.0 * exp((-1.72) * logT);
  qf[11] *= k_f;
  qr[11] *= k_f *
            (kc_fast ? (ge[3] * inv_ge[6] * ge[1])
                     : exp(-(g_RT[1] + g_RT[3] - g_RT[6]))) *
            (refC);
  // reaction 12:  2 H + M <=> H2 + M
  k_f = 1000000.0 * (invT);
  Corr = mixture + (-1) * sc[0] + (-1) * sc[5] + sc[8] + (-1) * sc[10];
  qf[12] *= Corr * k_f;
  qr[12] *= Corr * k_f *
            (kc_fast ? (inv_ge[0] * ge[1] * ge[1])
                     : exp(-(-g_RT[0] + 2.000000 * g_RT[1]))) *
            (refC);
  // reaction 13:  2 H + H2 <=> H2 + H2
  k_f = 90000.0 * exp((-0.6) * logT);
  qf[13] *= k_f;
  qr[13] *= k_f *
            (kc_fast ? (inv_ge[0] * ge[1] * ge[1])
                     : exp(-(-g_RT[0] + 2.000000 * g_RT[1]))) *
            (refC);
  // reaction 14:  2 H + H2O <=> H2 + H2O
  k_f = 60000000.0 * exp((-1.25) * logT);
  qf[14] *= k_f;
  qr[14] *= k_f *
            (kc_fast ? (inv_ge[0] * ge[1] * ge[1])
                     : exp(-(-g_RT[0] + 2.000000 * g_RT[1]))) *
            (refC);
  // reaction 15:  2 H + CO2 <=> H2 + CO2
  k_f = 550000000.0 * (invT * invT);
  qf[15] *= k_f;
  qr[15] *= k_f *
            (kc_fast ? (inv_ge[0] * ge[1] * ge[1])
                     : exp(-(-g_RT[0] + 2.000000 * g_RT[1]))) *
            (refC);
  // reaction 16:  H + OH + M <=> H2O + M
  k_f = 22000000000.0 * (invT * invT);
  Corr = mixture + (-0.27) * sc[0] + (2.65) * sc[5] + sc[8];
  qf[16] *= Corr * k_f;
  qr[16] *= Corr * k_f *
            (kc_fast ? (ge[4] * ge[1] * inv_ge[5])
                     : exp(-(g_RT[1] + g_RT[4] - g_RT[5]))) *
            (refC);
  // reaction 17:  HCO + H2O <=> CO + H + H2O
  k_f = 2244000000000.0 * (invT)*exp(-(8554.73206947902) * invT);
  qf[17] *= k_f;
  qr[17] *= k_f *
            (kc_fast ? (ge_qss[2] * inv_ge[9] * inv_ge[1])
                     : exp(-(-g_RT[1] - g_RT[9] + g_RT_qss[2]))) *
            (refCinv);
  // reaction 18:  HCO + M <=> CO + H + M
  k_f = 187000000000.0 * (invT)*exp(-(8554.73206947902) * invT);
  Corr = mixture + sc[0] + (-1) * sc[5] + sc[8] + (0.5) * sc[9] + sc[10];
  qf[18] *= Corr * k_f;
  qr[18] *= Corr * k_f *
            (kc_fast ? (ge_qss[2] * inv_ge[9] * inv_ge[1])
                     : exp(-(-g_RT[1] - g_RT[9] + g_RT_qss[2]))) *
            (refCinv);
  // reaction 19:  H2 + O <=> H + OH
  k_f = 0.05 * exp((2.67) * logT - (3165.25086570724) * invT);
  qf[19] *= k_f;
  qr[19] *= k_f * (kc_fast ? (ge[0] * inv_ge[4] * ge[2] * inv_ge[1])
                           : exp(-(g_RT[0] - g_RT[1] + g_RT[2] - g_RT[4])));
  // reaction 20:  HO2 + O <=> O2 + OH
  k_f = 20000000.0;
  qf[20] *= k_f;
  qr[20] *= k_f * (kc_fast ? (inv_ge[4] * ge[6] * inv_ge[3] * ge[2])
                           : exp(-(g_RT[2] - g_RT[3] - g_RT[4] + g_RT[6])));
  // reaction 21:  CH2 + O <=> H + HCO
  k_f = 80000000.0;
  qf[21] *= k_f;
  qr[21] *=
    k_f * (kc_fast ? (inv_ge_qss[2] * inv_ge[1] * ge[2] * ge_qss[0])
                   : exp(-(-g_RT[1] + g_RT[2] + g_RT_qss[0] - g_RT_qss[2])));
  // reaction 22:  CH2(S) + O <=> CO + H2
  k_f = 15000000.0;
  qf[22] *= k_f;
  qr[22] *=
    k_f * (kc_fast ? (inv_ge[0] * inv_ge[9] * ge[2] * ge_qss[1])
                   : exp(-(-g_RT[0] + g_RT[2] - g_RT[9] + g_RT_qss[1])));
  // reaction 23:  CH3 + O <=> CH2O + H
  k_f = 84300000.0;
  qf[23] *= k_f;
  qr[23] *= k_f * (kc_fast ? (ge[7] * inv_ge[1] * inv_ge[11] * ge[2])
                           : exp(-(-g_RT[1] + g_RT[2] + g_RT[7] - g_RT[11])));
  // reaction 24:  CH4 + O <=> CH3 + OH
  k_f = 1020.0 * exp((1.5) * logT - (4327.68798808939) * invT);
  qf[24] *= k_f;
  qr[24] *= k_f * (kc_fast ? (inv_ge[4] * ge[8] * ge[2] * inv_ge[7])
                           : exp(-(g_RT[2] - g_RT[4] - g_RT[7] + g_RT[8])));
  // reaction 25:  HCO + O <=> CO + OH
  k_f = 30000000.0;
  qf[25] *= k_f;
  qr[25] *= k_f * (kc_fast ? (inv_ge[4] * ge_qss[2] * inv_ge[9] * ge[2])
                           : exp(-(g_RT[2] - g_RT[4] - g_RT[9] + g_RT_qss[2])));
  // reaction 26:  HCO + O <=> CO2 + H
  k_f = 30000000.0;
  qf[26] *= k_f;
  qr[26] *=
    k_f * (kc_fast ? (ge_qss[2] * inv_ge[1] * ge[2] * inv_ge[10])
                   : exp(-(-g_RT[1] + g_RT[2] - g_RT[10] + g_RT_qss[2])));
  // reaction 27:  CH2O + O <=> HCO + OH
  k_f = 39000000.0 * exp(-(1781.39714858563) * invT);
  qf[27] *= k_f;
  qr[27] *=
    k_f * (kc_fast ? (inv_ge[4] * inv_ge_qss[2] * ge[11] * ge[2])
                   : exp(-(g_RT[2] - g_RT[4] + g_RT[11] - g_RT_qss[2])));
  // reaction 28:  CH2OH + O <=> CH2O + OH
  k_f = 10000000.0;
  qf[28] *= k_f;
  qr[28] *=
    k_f * (kc_fast ? (inv_ge[4] * ge_qss[3] * inv_ge[11] * ge[2])
                   : exp(-(g_RT[2] - g_RT[4] - g_RT[11] + g_RT_qss[3])));
  // reaction 29:  CO + O2 <=> CO2 + O
  k_f = 2500000.0 * exp(-(24053.893701241) * invT);
  qf[29] *= k_f;
  qr[29] *= k_f * (kc_fast ? (ge[3] * ge[9] * inv_ge[10] * inv_ge[2])
                           : exp(-(-g_RT[2] + g_RT[3] + g_RT[9] - g_RT[10])));
  // reaction 30:  CH2O + O2 <=> HCO + HO2
  k_f = 100000000.0 * exp(-(20128.7813399506) * invT);
  qf[30] *= k_f;
  qr[30] *=
    k_f * (kc_fast ? (ge[3] * inv_ge[6] * inv_ge_qss[2] * ge[11])
                   : exp(-(g_RT[3] - g_RT[6] + g_RT[11] - g_RT_qss[2])));
  // reaction 31:  H + O2 <=> O + OH
  k_f = 83000000.0 * exp(-(7252.90313631771) * invT);
  qf[31] *= k_f;
  qr[31] *= k_f * (kc_fast ? (inv_ge[4] * ge[3] * ge[1] * inv_ge[2])
                           : exp(-(g_RT[1] - g_RT[2] + g_RT[3] - g_RT[4])));
  // reaction 32:  H + HO2 <=> H2O + O
  k_f = 3970000.0 * exp(-(337.660306977672) * invT);
  qf[32] *= k_f;
  qr[32] *= k_f * (kc_fast ? (ge[6] * ge[1] * inv_ge[2] * inv_ge[5])
                           : exp(-(g_RT[1] - g_RT[2] - g_RT[5] + g_RT[6])));
  // reaction 33:  H + HO2 <=> H2 + O2
  k_f = 28000000.0 * exp(-(537.438461776682) * invT);
  qf[33] *= k_f;
  qr[33] *= k_f * (kc_fast ? (inv_ge[0] * ge[6] * inv_ge[3] * ge[1])
                           : exp(-(-g_RT[0] + g_RT[1] - g_RT[3] + g_RT[6])));
  // reaction 34:  H + HO2 <=> 2 OH
  k_f = 134000000.0 * exp(-(319.544403771716) * invT);
  qf[34] *= k_f;
  qr[34] *= k_f * (kc_fast ? (inv_ge[4] * ge[6] * inv_ge[4] * ge[1])
                           : exp(-(g_RT[1] - 2.000000 * g_RT[4] + g_RT[6])));
  // reaction 35:  CH4 + H <=> CH3 + H2
  k_f = 660.0 * exp((1.62) * logT - (5454.89974312662) * invT);
  qf[35] *= k_f;
  qr[35] *= k_f * (kc_fast ? (inv_ge[0] * ge[8] * ge[1] * inv_ge[7])
                           : exp(-(-g_RT[0] + g_RT[1] - g_RT[7] + g_RT[8])));
  // reaction 36:  H + HCO <=> CO + H2
  k_f = 73400000.0;
  qf[36] *= k_f;
  qr[36] *=
    k_f * (kc_fast ? (inv_ge[0] * ge_qss[2] * inv_ge[9] * ge[1])
                   : exp(-(-g_RT[0] + g_RT[1] - g_RT[9] + g_RT_qss[2])));
  // reaction 37:  CH2O + H <=> H2 + HCO
  k_f = 23000.0 * exp((1.05) * logT - (1648.04397220846) * invT);
  qf[37] *= k_f;
  qr[37] *=
    k_f * (kc_fast ? (inv_ge[0] * inv_ge_qss[2] * ge[11] * ge[1])
                   : exp(-(-g_RT[0] + g_RT[1] + g_RT[11] - g_RT_qss[2])));
  // reaction 38:  CH2OH + H <=> CH2O + H2
  k_f = 20000000.0;
  qf[38] *= k_f;
  qr[38] *=
    k_f * (kc_fast ? (inv_ge[0] * ge_qss[3] * inv_ge[11] * ge[1])
                   : exp(-(-g_RT[0] + g_RT[1] - g_RT[11] + g_RT_qss[3])));
  // reaction 39:  CH2OH + H <=> CH3 + OH
  k_f = 12000000.0;
  qf[39] *= k_f;
  qr[39] *= k_f * (kc_fast ? (inv_ge[4] * ge_qss[3] * ge[1] * inv_ge[7])
                           : exp(-(g_RT[1] - g_RT[4] - g_RT[7] + g_RT_qss[3])));
  // reaction 40:  CH2OH + H <=> CH2(S) + H2O
  k_f = 6000000.0;
  qf[40] *= k_f;
  qr[40] *=
    k_f * (kc_fast ? (ge_qss[3] * ge[1] * inv_ge_qss[1] * inv_ge[5])
                   : exp(-(g_RT[1] - g_RT[5] - g_RT_qss[1] + g_RT_qss[3])));
  // reaction 41:  H2 + OH <=> H + H2O
  k_f = 216.0 * exp((1.51) * logT - (1726.04299990077) * invT);
  qf[41] *= k_f;
  qr[41] *= k_f * (kc_fast ? (ge[0] * ge[4] * inv_ge[1] * inv_ge[5])
                           : exp(-(g_RT[0] - g_RT[1] + g_RT[4] - g_RT[5])));
  // reaction 42:  2 OH <=> H2O + O
  k_f = 0.0357 * exp((2.4) * logT - (-1061.7932156824) * invT);
  qf[42] *= k_f;
  qr[42] *= k_f * (kc_fast ? (ge[4] * ge[4] * inv_ge[2] * inv_ge[5])
                           : exp(-(-g_RT[2] + 2.000000 * g_RT[4] - g_RT[5])));
  // reaction 43:  HO2 + OH <=> H2O + O2
  k_f = 29000000.0 * exp(-(-251.609766749383) * invT);
  qf[43] *= k_f;
  qr[43] *= k_f * (kc_fast ? (ge[4] * inv_ge[3] * ge[6] * inv_ge[5])
                           : exp(-(-g_RT[3] + g_RT[4] - g_RT[5] + g_RT[6])));
  // reaction 44:  CH2 + OH <=> CH2O + H
  k_f = 20000000.0;
  qf[44] *= k_f;
  qr[44] *=
    k_f * (kc_fast ? (ge[4] * inv_ge[11] * inv_ge[1] * ge_qss[0])
                   : exp(-(-g_RT[1] + g_RT[4] - g_RT[11] + g_RT_qss[0])));
  // reaction 45:  CH2(S) + OH <=> CH2O + H
  k_f = 30000000.0;
  qf[45] *= k_f;
  qr[45] *=
    k_f * (kc_fast ? (ge[4] * inv_ge[11] * inv_ge[1] * ge_qss[1])
                   : exp(-(-g_RT[1] + g_RT[4] - g_RT[11] + g_RT_qss[1])));
  // reaction 46:  CH3 + OH <=> CH2 + H2O
  k_f = 56.0 * exp((1.6) * logT - (2727.44987156331) * invT);
  qf[46] *= k_f;
  qr[46] *= k_f * (kc_fast ? (ge[4] * ge[7] * inv_ge_qss[0] * inv_ge[5])
                           : exp(-(g_RT[4] - g_RT[5] + g_RT[7] - g_RT_qss[0])));
  // reaction 47:  CH3 + OH <=> CH2(S) + H2O
  k_f = 25010000.0;
  qf[47] *= k_f;
  qr[47] *= k_f * (kc_fast ? (ge[4] * ge[7] * inv_ge_qss[1] * inv_ge[5])
                           : exp(-(g_RT[4] - g_RT[5] + g_RT[7] - g_RT_qss[1])));
  // reaction 48:  CH4 + OH <=> CH3 + H2O
  k_f = 100.0 * exp((1.6) * logT - (1570.04494451615) * invT);
  qf[48] *= k_f;
  qr[48] *= k_f * (kc_fast ? (ge[4] * inv_ge[7] * inv_ge[5] * ge[8])
                           : exp(-(g_RT[4] - g_RT[5] - g_RT[7] + g_RT[8])));
  // reaction 49:  CO + OH <=> CO2 + H
  k_f = 47.6 * exp((1.228) * logT - (35.2253673449136) * invT);
  qf[49] *= k_f;
  qr[49] *= k_f * (kc_fast ? (ge[4] * ge[9] * inv_ge[10] * inv_ge[1])
                           : exp(-(-g_RT[1] + g_RT[4] + g_RT[9] - g_RT[10])));
  // reaction 50:  HCO + OH <=> CO + H2O
  k_f = 50000000.0;
  qf[50] *= k_f;
  qr[50] *= k_f * (kc_fast ? (ge[4] * ge_qss[2] * inv_ge[9] * inv_ge[5])
                           : exp(-(g_RT[4] - g_RT[5] - g_RT[9] + g_RT_qss[2])));
  // reaction 51:  CH2O + OH <=> H2O + HCO
  k_f = 3430.0 * exp((1.18) * logT - (-224.939131473948) * invT);
  qf[51] *= k_f;
  qr[51] *=
    k_f * (kc_fast ? (ge[4] * inv_ge_qss[2] * ge[11] * inv_ge[5])
                   : exp(-(g_RT[4] - g_RT[5] + g_RT[11] - g_RT_qss[2])));
  // reaction 52:  CH2OH + OH <=> CH2O + H2O
  k_f = 5000000.0;
  qf[52] *= k_f;
  qr[52] *=
    k_f * (kc_fast ? (ge[4] * ge_qss[3] * inv_ge[11] * inv_ge[5])
                   : exp(-(g_RT[4] - g_RT[5] - g_RT[11] + g_RT_qss[3])));
  // reaction 53:  CH2 + HO2 <=> CH2O + OH
  k_f = 20000000.0;
  qf[53] *= k_f;
  qr[53] *=
    k_f * (kc_fast ? (inv_ge[4] * ge[6] * inv_ge[11] * ge_qss[0])
                   : exp(-(-g_RT[4] + g_RT[6] - g_RT[11] + g_RT_qss[0])));
  // reaction 54:  CH3 + HO2 <=> CH4 + O2
  k_f = 1000000.0;
  qf[54] *= k_f;
  qr[54] *= k_f * (kc_fast ? (inv_ge[3] * ge[6] * ge[7] * inv_ge[8])
                           : exp(-(-g_RT[3] + g_RT[6] + g_RT[7] - g_RT[8])));
  // reaction 55:  CO + HO2 <=> CO2 + OH
  k_f = 150000000.0 * exp(-(11875.9809905709) * invT);
  qf[55] *= k_f;
  qr[55] *= k_f * (kc_fast ? (inv_ge[4] * ge[6] * ge[9] * inv_ge[10])
                           : exp(-(-g_RT[4] + g_RT[6] + g_RT[9] - g_RT[10])));
  // reaction 56:  CH2 + O2 <=> HCO + OH
  k_f = 13200000.0 * exp(-(754.829300248149) * invT);
  qf[56] *= k_f;
  qr[56] *=
    k_f * (kc_fast ? (inv_ge[4] * ge[3] * inv_ge_qss[2] * ge_qss[0])
                   : exp(-(g_RT[3] - g_RT[4] + g_RT_qss[0] - g_RT_qss[2])));
  // reaction 57:  CH2 + H2 <=> CH3 + H
  k_f = 0.5 * (T * T) * exp(-(3638.27722719608) * invT);
  qf[57] *= k_f;
  qr[57] *= k_f * (kc_fast ? (ge[0] * inv_ge[7] * ge_qss[0] * inv_ge[1])
                           : exp(-(g_RT[0] - g_RT[1] - g_RT[7] + g_RT_qss[0])));
  // reaction 58:  CH2 + CH4 <=> 2 CH3
  k_f = 2.46 * (T * T) * exp(-(4161.62554203479) * invT);
  qf[58] *= k_f;
  qr[58] *=
    k_f * (kc_fast ? (inv_ge[7] * inv_ge[7] * ge_qss[0] * ge[8])
                   : exp(-(-2.000000 * g_RT[7] + g_RT[8] + g_RT_qss[0])));
  // reaction 59:  CH2(S) + N2 <=> CH2 + N2
  k_f = 15000000.0 * exp(-(301.93172009926) * invT);
  qf[59] *= k_f;
  qr[59] *= k_f * (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                           : exp(-(-g_RT_qss[0] + g_RT_qss[1])));
  // reaction 60:  CH2(S) + O2 <=> CO + H + OH
  k_f = 28000000.0;
  qf[60] *= k_f;
  qr[60] *=
    k_f *
    (kc_fast ? (inv_ge[4] * ge[3] * inv_ge[9] * inv_ge[1] * ge_qss[1])
             : exp(-(-g_RT[1] + g_RT[3] - g_RT[4] - g_RT[9] + g_RT_qss[1]))) *
    (refCinv);
  // reaction 61:  CH2(S) + O2 <=> CO + H2O
  k_f = 12000000.0;
  qf[61] *= k_f;
  qr[61] *= k_f * (kc_fast ? (ge[3] * inv_ge[9] * inv_ge[5] * ge_qss[1])
                           : exp(-(g_RT[3] - g_RT[5] - g_RT[9] + g_RT_qss[1])));
  // reaction 62:  CH2(S) + H2 <=> CH3 + H
  k_f = 70000000.0;
  qf[62] *= k_f;
  qr[62] *= k_f * (kc_fast ? (ge[0] * inv_ge[7] * ge_qss[1] * inv_ge[1])
                           : exp(-(g_RT[0] - g_RT[1] - g_RT[7] + g_RT_qss[1])));
  // reaction 63:  CH2(S) + H2O <=> CH2 + H2O
  k_f = 30000000.0;
  qf[63] *= k_f;
  qr[63] *= k_f * (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                           : exp(-(-g_RT_qss[0] + g_RT_qss[1])));
  // reaction 64:  CH2(S) + CH4 <=> 2 CH3
  k_f = 16000000.0 * exp(-(-286.835134094297) * invT);
  qf[64] *= k_f;
  qr[64] *=
    k_f * (kc_fast ? (inv_ge[7] * inv_ge[7] * ge_qss[1] * ge[8])
                   : exp(-(-2.000000 * g_RT[7] + g_RT[8] + g_RT_qss[1])));
  // reaction 65:  CH2(S) + CO <=> CH2 + CO
  k_f = 9000000.0;
  qf[65] *= k_f;
  qr[65] *= k_f * (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                           : exp(-(-g_RT_qss[0] + g_RT_qss[1])));
  // reaction 66:  CH2(S) + CO2 <=> CH2 + CO2
  k_f = 7000000.0;
  qf[66] *= k_f;
  qr[66] *= k_f * (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                           : exp(-(-g_RT_qss[0] + g_RT_qss[1])));
  // reaction 67:  CH2(S) + CO2 <=> CH2O + CO
  k_f = 14000000.0;
  qf[67] *= k_f;
  qr[67] *=
    k_f * (kc_fast ? (inv_ge[9] * ge[10] * ge_qss[1] * inv_ge[11])
                   : exp(-(-g_RT[9] + g_RT[10] - g_RT[11] + g_RT_qss[1])));
  // reaction 68:  CH3 + O2 <=> CH2O + OH
  k_f = 36000.0 * exp(-(4498.78262947897) * invT);
  qf[68] *= k_f;
  qr[68] *= k_f * (kc_fast ? (inv_ge[4] * ge[3] * ge[7] * inv_ge[11])
                           : exp(-(g_RT[3] - g_RT[4] + g_RT[7] - g_RT[11])));
  // reaction 69:  CH3 + HCO <=> CH4 + CO
  k_f = 26480000.0;
  qf[69] *= k_f;
  qr[69] *= k_f * (kc_fast ? (ge_qss[2] * inv_ge[8] * ge[7] * inv_ge[9])
                           : exp(-(g_RT[7] - g_RT[8] - g_RT[9] + g_RT_qss[2])));
  // reaction 70:  CH2O + CH3 <=> CH4 + HCO
  k_f = 0.00332 * exp((2.81) * logT - (2948.86646630277) * invT);
  qf[70] *= k_f;
  qr[70] *=
    k_f * (kc_fast ? (inv_ge_qss[2] * ge[7] * ge[11] * inv_ge[8])
                   : exp(-(g_RT[7] - g_RT[8] + g_RT[11] - g_RT_qss[2])));
  // reaction 71:  HCO + O2 <=> CO + HO2
  k_f = 7600000.0 * exp(-(201.287813399506) * invT);
  qf[71] *= k_f;
  qr[71] *= k_f * (kc_fast ? (ge[3] * inv_ge[6] * ge_qss[2] * inv_ge[9])
                           : exp(-(g_RT[3] - g_RT[6] - g_RT[9] + g_RT_qss[2])));
  // reaction 72:  CH2OH + O2 <=> CH2O + HO2
  k_f = 18000000.0 * exp(-(452.897580148889) * invT);
  qf[72] *= k_f;
  qr[72] *=
    k_f * (kc_fast ? (ge[3] * inv_ge[6] * ge_qss[3] * inv_ge[11])
                   : exp(-(g_RT[3] - g_RT[6] - g_RT[11] + g_RT_qss[3])));
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
productionRate(
  amrex::Real* AMREX_RESTRICT wdot,
  const amrex::Real* AMREX_RESTRICT sc,
  const amrex::Real T)
{
  const amrex::Real invT = 1.0 / T;
  [[maybe_unused]] const amrex::Real logT = log(T);

  // reference concentration: P_atm / (RT) in inverse mol/m^3
  const amrex::Real refC = 101325 / 8.31446261815324 * invT;
  [[maybe_unused]] const amrex::Real refCinv = 1 / refC;

  for (int i = 0; i < 13; ++i) {
    wdot[i] = 0.0;
  }

  // compute the mixture concentration
  [[maybe_unused]] amrex::Real mixture = 0.0;
  for (int i = 0; i < 13; ++i) {
    mixture += sc[i];
  }

  // compute the Gibbs free energy
  amrex::Real g_RT[13];
  gibbs(g_RT, T);
  amrex::Real g_RT_qss[4];
  gibbs_qss(g_RT_qss, T);
  // Kc from shared exp(-g/RT) factors where no factor or partial product can
  // overflow (checked by CEPTR on this T range); exp of the sum otherwise and
  // in single precision
  const bool kc_fast = sizeof(amrex::Real) == sizeof(double) &&
                       pele::physics::pack::all((T >= 200.0) & (T <= 10000.0));
  [[maybe_unused]] amrex::Real ge[13] = {}, inv_ge[13] = {};
  if (kc_fast) {
    for (int i = 0; i < 13; ++i) {
      ge[i] = exp(-g_RT[i]);
      inv_ge[i] = 1.0 / ge[i];
    }
  }
  [[maybe_unused]] amrex::Real ge_qss[4] = {}, inv_ge_qss[4] = {};
  if (kc_fast) {
    for (int i = 0; i < 4; ++i) {
      ge_qss[i] = exp(-g_RT_qss[i]);
      inv_ge_qss[i] = 1.0 / ge_qss[i];
    }
  }

  amrex::Real sc_qss[4];
  amrex::Real kf_qss[41], qf_qss[41], qr_qss[41];
  // Fill sc_qss here
  comp_k_f_qss(T, invT, logT, kf_qss);
  comp_qss_coeff(kf_qss, qf_qss, qr_qss, sc, T, g_RT, g_RT_qss);
  comp_sc_qss(sc_qss, qf_qss, qr_qss);

  // third-body enhancements used by several reactions
  const amrex::Real tb0 =
    mixture + sc[0] + (5) * sc[5] + sc[8] + (0.5) * sc[9] + sc[10];
  const amrex::Real lntb0 = log(amrex::max(tb0, amrex::Real(1e-20)));

  {
    // reaction 0:  CH2 + H (+M) <=> CH3 (+M)
    const amrex::Real k_f = 25000000000.0 * exp((-0.8) * logT);
    amrex::Real Corr;
    {
      const amrex::Real lnPred = lntb0 + (11.759785542901755) + (-2.34) * logT -
                                 (618.9600262034819) * invT;
      const amrex::Real redP = exp(lnPred);
      const amrex::Real F = redP / (1.0 + redP);
      const amrex::Real lnFcent = log(
        0.32 * exp(-T * 0.0128205128205128) +
        0.68 * exp(-T * 0.00050125313283208) + exp(-5590.0 * invT));
      const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const amrex::Real troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const amrex::Real qf = Corr * k_f * (sc[1] * sc_qss[0]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (inv_ge[7] * ge[1] * ge_qss[0])
                                    : exp(-(g_RT[1] - g_RT[7] + g_RT_qss[0]))) *
                           (refC) * (sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[7] += qdot;
  }

  {
    // reaction 1:  CH3 + H (+M) <=> CH4 (+M)
    const amrex::Real k_f =
      12700000000.0 * exp((-0.63) * logT - (192.733081330027) * invT);
    amrex::Real Corr;
    {
      const amrex::Real lnPred = lntb0 + (25.996467272971223) + (-4.13) * logT -
                                 (1035.1225804069613) * invT;
      const amrex::Real redP = exp(lnPred);
      const amrex::Real F = redP / (1.0 + redP);
      const amrex::Real lnFcent = log(
        0.217 * exp(-T * 0.0135135135135135) +
        0.783 * exp(-T * 0.000340020401224073) + exp(-6964.0 * invT));
      const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const amrex::Real troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const amrex::Real qf = Corr * k_f * (sc[1] * sc[7]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (ge[7] * inv_ge[8] * ge[1])
                                    : exp(-(g_RT[1] + g_RT[7] - g_RT[8]))) *
                           (refC) * (sc[8]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[7] -= qdot;
    wdot[8] += qdot;
  }

  {
    // reaction 2:  H + HCO (+M) <=> CH2O (+M)
    const amrex::Real k_f =
      1090000.0 * exp((0.48) * logT - (-130.837078709679) * invT);
    amrex::Real Corr;
    {
      const amrex::Real lnPred = lntb0 + (14.029437454173559) + (-3.05) * logT -
                                 (847.9249139454204) * invT;
      const amrex::Real redP = exp(lnPred);
      const amrex::Real F = redP / (1.0 + redP);
      const amrex::Real lnFcent = log(
        0.2176 * exp(-T * 0.003690036900369) +
        0.7824 * exp(-T * 0.000362976406533575) + exp(-6570.0 * invT));
      const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const amrex::Real troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const amrex::Real qf = Corr * k_f * (sc[1] * sc_qss[2]);
    const amrex::Real qr =
      Corr * k_f *
      (kc_fast ? (ge_qss[2] * inv_ge[11] * ge[1])
               : exp(-(g_RT[1] - g_RT[11] + g_RT_qss[2]))) *
      (refC) * (sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 3:  CH2O + H (+M) <=> CH2OH (+M)
    const amrex::Real k_f =
      540000.0 * exp((0.454) * logT - (1811.59032059556) * invT);
    amrex::Real Corr;
    {
      const amrex::Real lnPred = lntb0 + (33.091394341810954) +
                                 (-5.274) * logT - (1474.4332331513838) * invT;
      const amrex::Real redP = exp(lnPred);
      const amrex::Real F = redP / (1.0 + redP);
      const amrex::Real lnFcent = log(
        0.2813 * exp(-T * 0.00970873786407767) +
        0.7187 * exp(-T * 0.000774593338497289) + exp(-4160.0 * invT));
      const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const amrex::Real troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const amrex::Real qf = Corr * k_f * (sc[1] * sc[11]);
    const amrex::Real qr =
      Corr * k_f *
      (kc_fast ? (inv_ge_qss[3] * ge[11] * ge[1])
               : exp(-(g_RT[1] + g_RT[11] - g_RT_qss[3]))) *
      (refC) * (sc_qss[3]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[11] -= qdot;
  }

  {
    // reaction 4:  CO + H2 (+M) <=> CH2O (+M)
    const amrex::Real k_f =
      43.0 * exp((1.5) * logT - (40056.2748665018) * invT);
    amrex::Real Corr;
    {
      const amrex::Real lnPred = lntb0 + (32.400917096820216) + (-4.92) * logT -
                                 (2390.2927841191413) * invT;
      const amrex::Real redP = exp(lnPred);
      const amrex::Real F = redP / (1.0 + redP);
      const amrex::Real lnFcent = log(
        0.0679999999999999 * exp(-T * 0.0050761421319797) +
        0.932 * exp(-T * 0.000649350649350649) + exp(-10300.0 * invT));
      const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const amrex::Real troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const amrex::Real qf = Corr * k_f * (sc[0] * sc[9]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (ge[0] * inv_ge[11] * ge[9])
                                    : exp(-(g_RT[0] + g_RT[9] - g_RT[11]))) *
                           (refC) * (sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[0] -= qdot;
    wdot[9] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 5:  2 O + M <=> O2 + M
    const amrex::Real k_f = 120000.0 * (invT);
    const amrex::Real Corr = mixture + (1.4) * sc[0] + (14.4) * sc[5] + sc[8] +
                             (0.75) * sc[9] + (2.6) * sc[10];
    const amrex::Real qf = Corr * k_f * ((sc[2] * sc[2]));
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (inv_ge[3] * ge[2] * ge[2])
                                    : exp(-(2.000000 * g_RT[2] - g_RT[3]))) *
                           (refC) * (sc[3]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= 2.000000 * qdot;
    wdot[3] += qdot;
  }

  {
    // reaction 6:  H + O + M <=> OH + M
    const amrex::Real k_f = 500000.0 * (invT);
    const amrex::Real Corr = tb0;
    const amrex::Real qf = Corr * k_f * (sc[1] * sc[2]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (inv_ge[4] * ge[1] * ge[2])
                                    : exp(-(g_RT[1] + g_RT[2] - g_RT[4]))) *
                           (refC) * (sc[4]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[2] -= qdot;
    wdot[4] += qdot;
  }

  {
    // reaction 7:  CO + O + M <=> CO2 + M
    const amrex::Real k_f = 602.0 * exp(-(1509.6586004963) * invT);
    const amrex::Real Corr = mixture + sc[0] + (5) * sc[3] + (5) * sc[5] +
                             sc[8] + (0.5) * sc[9] + (2.5) * sc[10];
    const amrex::Real qf = Corr * k_f * (sc[2] * sc[9]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (ge[9] * ge[2] * inv_ge[10])
                                    : exp(-(g_RT[2] + g_RT[9] - g_RT[10]))) *
                           (refC) * (sc[10]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[9] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 8:  H + O2 + M <=> HO2 + M
    const amrex::Real k_f = 2800000.0 * exp((-0.86) * logT);
    const amrex::Real Corr = mixture + (-1) * sc[3] + (-1) * sc[5] +
                             (-0.25) * sc[9] + (0.5) * sc[10] + (-1) * sc[12];
    const amrex::Real qf = Corr * k_f * (sc[1] * sc[3]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (ge[3] * inv_ge[6] * ge[1])
                                    : exp(-(g_RT[1] + g_RT[3] - g_RT[6]))) *
                           (refC) * (sc[6]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[3] -= qdot;
    wdot[6] += qdot;
  }

  {
    // reaction 9:  H + O2 + O2 <=> HO2 + O2
    const amrex::Real k_f = 300000000.0 * exp((-1.72) * logT);
    const amrex::Real qf = k_f * (sc[1] * (sc[3] * sc[3]));
    const amrex::Real qr = k_f *
                           (kc_fast ? (ge[3] * inv_ge[6] * ge[1])
                                    : exp(-(g_RT[1] + g_RT[3] - g_RT[6]))) *
                           (refC) * (sc[3] * sc[6]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[3] -= qdot;
    wdot[6] += qdot;
  }

  {
    // reaction 10:  H + O2 + H2O <=> HO2 + H2O
    const amrex::Real k_f = 9380000.0 * exp((-0.76) * logT);
    const amrex::Real qf = k_f * (sc[1] * sc[3] * sc[5]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (ge[3] * inv_ge[6] * ge[1])
                                    : exp(-(g_RT[1] + g_RT[3] - g_RT[6]))) *
                           (refC) * (sc[5] * sc[6]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[3] -= qdot;
    wdot[6] += qdot;
  }

  {
    // reaction 11:  H + O2 + N2 <=> HO2 + N2
    const amrex::Real k_f = 375000000.0 * exp((-1.72) * logT);
    const amrex::Real qf = k_f * (sc[1] * sc[3] * sc[12]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (ge[3] * inv_ge[6] * ge[1])
                                    : exp(-(g_RT[1] + g_RT[3] - g_RT[6]))) *
                           (refC) * (sc[6] * sc[12]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[3] -= qdot;
    wdot[6] += qdot;
  }

  {
    // reaction 12:  2 H + M <=> H2 + M
    const amrex::Real k_f = 1000000.0 * (invT);
    const amrex::Real Corr =
      mixture + (-1) * sc[0] + (-1) * sc[5] + sc[8] + (-1) * sc[10];
    const amrex::Real qf = Corr * k_f * ((sc[1] * sc[1]));
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (inv_ge[0] * ge[1] * ge[1])
                                    : exp(-(-g_RT[0] + 2.000000 * g_RT[1]))) *
                           (refC) * (sc[0]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= 2.000000 * qdot;
  }

  {
    // reaction 13:  2 H + H2 <=> H2 + H2
    const amrex::Real k_f = 90000.0 * exp((-0.6) * logT);
    const amrex::Real qf = k_f * (sc[0] * (sc[1] * sc[1]));
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge[0] * ge[1] * ge[1])
                                    : exp(-(-g_RT[0] + 2.000000 * g_RT[1]))) *
                           (refC) * ((sc[0] * sc[0]));
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= 2.000000 * qdot;
  }

  {
    // reaction 14:  2 H + H2O <=> H2 + H2O
    const amrex::Real k_f = 60000000.0 * exp((-1.25) * logT);
    const amrex::Real qf = k_f * ((sc[1] * sc[1]) * sc[5]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge[0] * ge[1] * ge[1])
                                    : exp(-(-g_RT[0] + 2.000000 * g_RT[1]))) *
                           (refC) * (sc[0] * sc[5]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= 2.000000 * qdot;
  }

  {
    // reaction 15:  2 H + CO2 <=> H2 + CO2
    const amrex::Real k_f = 550000000.0 * (invT * invT);
    const amrex::Real qf = k_f * ((sc[1] * sc[1]) * sc[10]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge[0] * ge[1] * ge[1])
                                    : exp(-(-g_RT[0] + 2.000000 * g_RT[1]))) *
                           (refC) * (sc[0] * sc[10]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= 2.000000 * qdot;
  }

  {
    // reaction 16:  H + OH + M <=> H2O + M
    const amrex::Real k_f = 22000000000.0 * (invT * invT);
    const amrex::Real Corr = mixture + (-0.27) * sc[0] + (2.65) * sc[5] + sc[8];
    const amrex::Real qf = Corr * k_f * (sc[1] * sc[4]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (ge[4] * ge[1] * inv_ge[5])
                                    : exp(-(g_RT[1] + g_RT[4] - g_RT[5]))) *
                           (refC) * (sc[5]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[4] -= qdot;
    wdot[5] += qdot;
  }

  {
    // reaction 17:  HCO + H2O <=> CO + H + H2O
    const amrex::Real k_f =
      2244000000000.0 * (invT)*exp(-(8554.73206947902) * invT);
    const amrex::Real qf = k_f * (sc[5] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge_qss[2] * inv_ge[9] * inv_ge[1])
               : exp(-(-g_RT[1] - g_RT[9] + g_RT_qss[2]))) *
      (refCinv) * (sc[1] * sc[5] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 18:  HCO + M <=> CO + H + M
    const amrex::Real k_f =
      187000000000.0 * (invT)*exp(-(8554.73206947902) * invT);
    const amrex::Real Corr =
      mixture + sc[0] + (-1) * sc[5] + sc[8] + (0.5) * sc[9] + sc[10];
    const amrex::Real qf = Corr * k_f * (sc_qss[2]);
    const amrex::Real qr =
      Corr * k_f *
      (kc_fast ? (ge_qss[2] * inv_ge[9] * inv_ge[1])
               : exp(-(-g_RT[1] - g_RT[9] + g_RT_qss[2]))) *
      (refCinv) * (sc[1] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 19:  H2 + O <=> H + OH
    const amrex::Real k_f =
      0.05 * exp((2.67) * logT - (3165.25086570724) * invT);
    const amrex::Real qf = k_f * (sc[0] * sc[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[0] * inv_ge[4] * ge[2] * inv_ge[1])
               : exp(-(g_RT[0] - g_RT[1] + g_RT[2] - g_RT[4]))) *
      (sc[1] * sc[4]);
    const amrex::Real qdot = qf - qr;
    wdot[0] -= qdot;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[4] += qdot;
  }

  {
    // reaction 20:  HO2 + O <=> O2 + OH
    const amrex::Real k_f = 20000000.0;
    const amrex::Real qf = k_f * (sc[2] * sc[6]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[6] * inv_ge[3] * ge[2])
               : exp(-(g_RT[2] - g_RT[3] - g_RT[4] + g_RT[6]))) *
      (sc[3] * sc[4]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[3] += qdot;
    wdot[4] += qdot;
    wdot[6] -= qdot;
  }

  {
    // reaction 21:  CH2 + O <=> H + HCO
    const amrex::Real k_f = 80000000.0;
    const amrex::Real qf = k_f * (sc[2] * sc_qss[0]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge_qss[2] * inv_ge[1] * ge[2] * ge_qss[0])
               : exp(-(-g_RT[1] + g_RT[2] + g_RT_qss[0] - g_RT_qss[2]))) *
      (sc[1] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
  }

  {
    // reaction 22:  CH2(S) + O <=> CO + H2
    const amrex::Real k_f = 15000000.0;
    const amrex::Real qf = k_f * (sc[2] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[0] * inv_ge[9] * ge[2] * ge_qss[1])
               : exp(-(-g_RT[0] + g_RT[2] - g_RT[9] + g_RT_qss[1]))) *
      (sc[0] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[2] -= qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 23:  CH3 + O <=> CH2O + H
    const amrex::Real k_f = 84300000.0;
    const amrex::Real qf = k_f * (sc[2] * sc[7]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[7] * inv_ge[1] * inv_ge[11] * ge[2])
               : exp(-(-g_RT[1] + g_RT[2] + g_RT[7] - g_RT[11]))) *
      (sc[1] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[7] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 24:  CH4 + O <=> CH3 + OH
    const amrex::Real k_f =
      1020.0 * exp((1.5) * logT - (4327.68798808939) * invT);
    const amrex::Real qf = k_f * (sc[2] * sc[8]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[8] * ge[2] * inv_ge[7])
               : exp(-(g_RT[2] - g_RT[4] - g_RT[7] + g_RT[8]))) *
      (sc[4] * sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[4] += qdot;
    wdot[7] += qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 25:  HCO + O <=> CO + OH
    const amrex::Real k_f = 30000000.0;
    const amrex::Real qf = k_f * (sc[2] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge_qss[2] * inv_ge[9] * ge[2])
               : exp(-(g_RT[2] - g_RT[4] - g_RT[9] + g_RT_qss[2]))) *
      (sc[4] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[4] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 26:  HCO + O <=> CO2 + H
    const amrex::Real k_f = 30000000.0;
    const amrex::Real qf = k_f * (sc[2] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge_qss[2] * inv_ge[1] * ge[2] * inv_ge[10])
               : exp(-(-g_RT[1] + g_RT[2] - g_RT[10] + g_RT_qss[2]))) *
      (sc[1] * sc[10]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 27:  CH2O + O <=> HCO + OH
    const amrex::Real k_f = 39000000.0 * exp(-(1781.39714858563) * invT);
    const amrex::Real qf = k_f * (sc[2] * sc[11]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * inv_ge_qss[2] * ge[11] * ge[2])
               : exp(-(g_RT[2] - g_RT[4] + g_RT[11] - g_RT_qss[2]))) *
      (sc[4] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[4] += qdot;
    wdot[11] -= qdot;
  }

  {
    // reaction 28:  CH2OH + O <=> CH2O + OH
    const amrex::Real k_f = 10000000.0;
    const amrex::Real qf = k_f * (sc[2] * sc_qss[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge_qss[3] * inv_ge[11] * ge[2])
               : exp(-(g_RT[2] - g_RT[4] - g_RT[11] + g_RT_qss[3]))) *
      (sc[4] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[4] += qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 29:  CO + O2 <=> CO2 + O
    const amrex::Real k_f = 2500000.0 * exp(-(24053.893701241) * invT);
    const amrex::Real qf = k_f * (sc[3] * sc[9]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[3] * ge[9] * inv_ge[10] * inv_ge[2])
               : exp(-(-g_RT[2] + g_RT[3] + g_RT[9] - g_RT[10]))) *
      (sc[2] * sc[10]);
    const amrex::Real qdot = qf - qr;
    wdot[2] += qdot;
    wdot[3] -= qdot;
    wdot[9] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 30:  CH2O + O2 <=> HCO + HO2
    const amrex::Real k_f = 100000000.0 * exp(-(20128.7813399506) * invT);
    const amrex::Real qf = k_f * (sc[3] * sc[11]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[3] * inv_ge[6] * inv_ge_qss[2] * ge[11])
               : exp(-(g_RT[3] - g_RT[6] + g_RT[11] - g_RT_qss[2]))) *
      (sc[6] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[6] += qdot;
    wdot[11] -= qdot;
  }

  {
    // reaction 31:  H + O2 <=> O + OH
    const amrex::Real k_f = 83000000.0 * exp(-(7252.90313631771) * invT);
    const amrex::Real qf = k_f * (sc[1] * sc[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[3] * ge[1] * inv_ge[2])
               : exp(-(g_RT[1] - g_RT[2] + g_RT[3] - g_RT[4]))) *
      (sc[2] * sc[4]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[2] += qdot;
    wdot[3] -= qdot;
    wdot[4] += qdot;
  }

  {
    // reaction 32:  H + HO2 <=> H2O + O
    const amrex::Real k_f = 3970000.0 * exp(-(337.660306977672) * invT);
    const amrex::Real qf = k_f * (sc[1] * sc[6]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[6] * ge[1] * inv_ge[2] * inv_ge[5])
               : exp(-(g_RT[1] - g_RT[2] - g_RT[5] + g_RT[6]))) *
      (sc[2] * sc[5]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[2] += qdot;
    wdot[5] += qdot;
    wdot[6] -= qdot;
  }

  {
    // reaction 33:  H + HO2 <=> H2 + O2
    const amrex::Real k_f = 28000000.0 * exp(-(537.438461776682) * invT);
    const amrex::Real qf = k_f * (sc[1] * sc[6]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[0] * ge[6] * inv_ge[3] * ge[1])
               : exp(-(-g_RT[0] + g_RT[1] - g_RT[3] + g_RT[6]))) *
      (sc[0] * sc[3]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= qdot;
    wdot[3] += qdot;
    wdot[6] -= qdot;
  }

  {
    // reaction 34:  H + HO2 <=> 2 OH
    const amrex::Real k_f = 134000000.0 * exp(-(319.544403771716) * invT);
    const amrex::Real qf = k_f * (sc[1] * sc[6]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[6] * inv_ge[4] * ge[1])
               : exp(-(g_RT[1] - 2.000000 * g_RT[4] + g_RT[6]))) *
      ((sc[4] * sc[4]));
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[4] += 2.000000 * qdot;
    wdot[6] -= qdot;
  }

  {
    // reaction 35:  CH4 + H <=> CH3 + H2
    const amrex::Real k_f =
      660.0 * exp((1.62) * logT - (5454.89974312662) * invT);
    const amrex::Real qf = k_f * (sc[1] * sc[8]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[0] * ge[8] * ge[1] * inv_ge[7])
               : exp(-(-g_RT[0] + g_RT[1] - g_RT[7] + g_RT[8]))) *
      (sc[0] * sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= qdot;
    wdot[7] += qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 36:  H + HCO <=> CO + H2
    const amrex::Real k_f = 73400000.0;
    const amrex::Real qf = k_f * (sc[1] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[0] * ge_qss[2] * inv_ge[9] * ge[1])
               : exp(-(-g_RT[0] + g_RT[1] - g_RT[9] + g_RT_qss[2]))) *
      (sc[0] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 37:  CH2O + H <=> H2 + HCO
    const amrex::Real k_f =
      23000.0 * exp((1.05) * logT - (1648.04397220846) * invT);
    const amrex::Real qf = k_f * (sc[1] * sc[11]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[0] * inv_ge_qss[2] * ge[11] * ge[1])
               : exp(-(-g_RT[0] + g_RT[1] + g_RT[11] - g_RT_qss[2]))) *
      (sc[0] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= qdot;
    wdot[11] -= qdot;
  }

  {
    // reaction 38:  CH2OH + H <=> CH2O + H2
    const amrex::Real k_f = 20000000.0;
    const amrex::Real qf = k_f * (sc[1] * sc_qss[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[0] * ge_qss[3] * inv_ge[11] * ge[1])
               : exp(-(-g_RT[0] + g_RT[1] - g_RT[11] + g_RT_qss[3]))) *
      (sc[0] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 39:  CH2OH + H <=> CH3 + OH
    const amrex::Real k_f = 12000000.0;
    const amrex::Real qf = k_f * (sc[1] * sc_qss[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge_qss[3] * ge[1] * inv_ge[7])
               : exp(-(g_RT[1] - g_RT[4] - g_RT[7] + g_RT_qss[3]))) *
      (sc[4] * sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[4] += qdot;
    wdot[7] += qdot;
  }

  {
    // reaction 40:  CH2OH + H <=> CH2(S) + H2O
    const amrex::Real k_f = 6000000.0;
    const amrex::Real qf = k_f * (sc[1] * sc_qss[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge_qss[3] * ge[1] * inv_ge_qss[1] * inv_ge[5])
               : exp(-(g_RT[1] - g_RT[5] - g_RT_qss[1] + g_RT_qss[3]))) *
      (sc[5] * sc_qss[1]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[5] += qdot;
  }

  {
    // reaction 41:  H2 + OH <=> H + H2O
    const amrex::Real k_f =
      216.0 * exp((1.51) * logT - (1726.04299990077) * invT);
    const amrex::Real qf = k_f * (sc[0] * sc[4]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[0] * ge[4] * inv_ge[1] * inv_ge[5])
               : exp(-(g_RT[0] - g_RT[1] + g_RT[4] - g_RT[5]))) *
      (sc[1] * sc[5]);
    const amrex::Real qdot = qf - qr;
    wdot[0] -= qdot;
    wdot[1] += qdot;
    wdot[4] -= qdot;
    wdot[5] += qdot;
  }

  {
    // reaction 42:  2 OH <=> H2O + O
    const amrex::Real k_f =
      0.0357 * exp((2.4) * logT - (-1061.7932156824) * invT);
    const amrex::Real qf = k_f * ((sc[4] * sc[4]));
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * ge[4] * inv_ge[2] * inv_ge[5])
               : exp(-(-g_RT[2] + 2.000000 * g_RT[4] - g_RT[5]))) *
      (sc[2] * sc[5]);
    const amrex::Real qdot = qf - qr;
    wdot[2] += qdot;
    wdot[4] -= 2.000000 * qdot;
    wdot[5] += qdot;
  }

  {
    // reaction 43:  HO2 + OH <=> H2O + O2
    const amrex::Real k_f = 29000000.0 * exp(-(-251.609766749383) * invT);
    const amrex::Real qf = k_f * (sc[4] * sc[6]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * inv_ge[3] * ge[6] * inv_ge[5])
               : exp(-(-g_RT[3] + g_RT[4] - g_RT[5] + g_RT[6]))) *
      (sc[3] * sc[5]);
    const amrex::Real qdot = qf - qr;
    wdot[3] += qdot;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[6] -= qdot;
  }

  {
    // reaction 44:  CH2 + OH <=> CH2O + H
    const amrex::Real k_f = 20000000.0;
    const amrex::Real qf = k_f * (sc[4] * sc_qss[0]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * inv_ge[11] * inv_ge[1] * ge_qss[0])
               : exp(-(-g_RT[1] + g_RT[4] - g_RT[11] + g_RT_qss[0]))) *
      (sc[1] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[4] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 45:  CH2(S) + OH <=> CH2O + H
    const amrex::Real k_f = 30000000.0;
    const amrex::Real qf = k_f * (sc[4] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * inv_ge[11] * inv_ge[1] * ge_qss[1])
               : exp(-(-g_RT[1] + g_RT[4] - g_RT[11] + g_RT_qss[1]))) *
      (sc[1] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[4] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 46:  CH3 + OH <=> CH2 + H2O
    const amrex::Real k_f =
      56.0 * exp((1.6) * logT - (2727.44987156331) * invT);
    const amrex::Real qf = k_f * (sc[4] * sc[7]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * ge[7] * inv_ge_qss[0] * inv_ge[5])
               : exp(-(g_RT[4] - g_RT[5] + g_RT[7] - g_RT_qss[0]))) *
      (sc[5] * sc_qss[0]);
    const amrex::Real qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[7] -= qdot;
  }

  {
    // reaction 47:  CH3 + OH <=> CH2(S) + H2O
    const amrex::Real k_f = 25010000.0;
    const amrex::Real qf = k_f * (sc[4] * sc[7]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * ge[7] * inv_ge_qss[1] * inv_ge[5])
               : exp(-(g_RT[4] - g_RT[5] + g_RT[7] - g_RT_qss[1]))) *
      (sc[5] * sc_qss[1]);
    const amrex::Real qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[7] -= qdot;
  }

  {
    // reaction 48:  CH4 + OH <=> CH3 + H2O
    const amrex::Real k_f =
      100.0 * exp((1.6) * logT - (1570.04494451615) * invT);
    const amrex::Real qf = k_f * (sc[4] * sc[8]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * inv_ge[7] * inv_ge[5] * ge[8])
               : exp(-(g_RT[4] - g_RT[5] - g_RT[7] + g_RT[8]))) *
      (sc[5] * sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[7] += qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 49:  CO + OH <=> CO2 + H
    const amrex::Real k_f =
      47.6 * exp((1.228) * logT - (35.2253673449136) * invT);
    const amrex::Real qf = k_f * (sc[4] * sc[9]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * ge[9] * inv_ge[10] * inv_ge[1])
               : exp(-(-g_RT[1] + g_RT[4] + g_RT[9] - g_RT[10]))) *
      (sc[1] * sc[10]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[4] -= qdot;
    wdot[9] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 50:  HCO + OH <=> CO + H2O
    const amrex::Real k_f = 50000000.0;
    const amrex::Real qf = k_f * (sc[4] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * ge_qss[2] * inv_ge[9] * inv_ge[5])
               : exp(-(g_RT[4] - g_RT[5] - g_RT[9] + g_RT_qss[2]))) *
      (sc[5] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 51:  CH2O + OH <=> H2O + HCO
    const amrex::Real k_f =
      3430.0 * exp((1.18) * logT - (-224.939131473948) * invT);
    const amrex::Real qf = k_f * (sc[4] * sc[11]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * inv_ge_qss[2] * ge[11] * inv_ge[5])
               : exp(-(g_RT[4] - g_RT[5] + g_RT[11] - g_RT_qss[2]))) *
      (sc[5] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[11] -= qdot;
  }

  {
    // reaction 52:  CH2OH + OH <=> CH2O + H2O
    const amrex::Real k_f = 5000000.0;
    const amrex::Real qf = k_f * (sc[4] * sc_qss[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * ge_qss[3] * inv_ge[11] * inv_ge[5])
               : exp(-(g_RT[4] - g_RT[5] - g_RT[11] + g_RT_qss[3]))) *
      (sc[5] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 53:  CH2 + HO2 <=> CH2O + OH
    const amrex::Real k_f = 20000000.0;
    const amrex::Real qf = k_f * (sc[6] * sc_qss[0]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[6] * inv_ge[11] * ge_qss[0])
               : exp(-(-g_RT[4] + g_RT[6] - g_RT[11] + g_RT_qss[0]))) *
      (sc[4] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[4] += qdot;
    wdot[6] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 54:  CH3 + HO2 <=> CH4 + O2
    const amrex::Real k_f = 1000000.0;
    const amrex::Real qf = k_f * (sc[6] * sc[7]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[3] * ge[6] * ge[7] * inv_ge[8])
               : exp(-(-g_RT[3] + g_RT[6] + g_RT[7] - g_RT[8]))) *
      (sc[3] * sc[8]);
    const amrex::Real qdot = qf - qr;
    wdot[3] += qdot;
    wdot[6] -= qdot;
    wdot[7] -= qdot;
    wdot[8] += qdot;
  }

  {
    // reaction 55:  CO + HO2 <=> CO2 + OH
    const amrex::Real k_f = 150000000.0 * exp(-(11875.9809905709) * invT);
    const amrex::Real qf = k_f * (sc[6] * sc[9]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[6] * ge[9] * inv_ge[10])
               : exp(-(-g_RT[4] + g_RT[6] + g_RT[9] - g_RT[10]))) *
      (sc[4] * sc[10]);
    const amrex::Real qdot = qf - qr;
    wdot[4] += qdot;
    wdot[6] -= qdot;
    wdot[9] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 56:  CH2 + O2 <=> HCO + OH
    const amrex::Real k_f = 13200000.0 * exp(-(754.829300248149) * invT);
    const amrex::Real qf = k_f * (sc[3] * sc_qss[0]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[3] * inv_ge_qss[2] * ge_qss[0])
               : exp(-(g_RT[3] - g_RT[4] + g_RT_qss[0] - g_RT_qss[2]))) *
      (sc[4] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[4] += qdot;
  }

  {
    // reaction 57:  CH2 + H2 <=> CH3 + H
    const amrex::Real k_f = 0.5 * (T * T) * exp(-(3638.27722719608) * invT);
    const amrex::Real qf = k_f * (sc[0] * sc_qss[0]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[0] * inv_ge[7] * ge_qss[0] * inv_ge[1])
               : exp(-(g_RT[0] - g_RT[1] - g_RT[7] + g_RT_qss[0]))) *
      (sc[1] * sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[0] -= qdot;
    wdot[1] += qdot;
    wdot[7] += qdot;
  }

  {
    // reaction 58:  CH2 + CH4 <=> 2 CH3
    const amrex::Real k_f = 2.46 * (T * T) * exp(-(4161.62554203479) * invT);
    const amrex::Real qf = k_f * (sc[8] * sc_qss[0]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[7] * inv_ge[7] * ge_qss[0] * ge[8])
               : exp(-(-2.000000 * g_RT[7] + g_RT[8] + g_RT_qss[0]))) *
      ((sc[7] * sc[7]));
    const amrex::Real qdot = qf - qr;
    wdot[7] += 2.000000 * qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 59:  CH2(S) + N2 <=> CH2 + N2
    const amrex::Real k_f = 15000000.0 * exp(-(301.93172009926) * invT);
    const amrex::Real qf = k_f * (sc[12] * sc_qss[1]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                                    : exp(-(-g_RT_qss[0] + g_RT_qss[1]))) *
                           (sc[12] * sc_qss[0]);
    const amrex::Real qdot = qf - qr;
    wdot[12] -= qdot;
    wdot[12] += qdot;
  }

  {
    // reaction 60:  CH2(S) + O2 <=> CO + H + OH
    const amrex::Real k_f = 28000000.0;
    const amrex::Real qf = k_f * (sc[3] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[3] * inv_ge[9] * inv_ge[1] * ge_qss[1])
               : exp(-(-g_RT[1] + g_RT[3] - g_RT[4] - g_RT[9] + g_RT_qss[1]))) *
      (refCinv) * (sc[1] * sc[4] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[3] -= qdot;
    wdot[4] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 61:  CH2(S) + O2 <=> CO + H2O
    const amrex::Real k_f = 12000000.0;
    const amrex::Real qf = k_f * (sc[3] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[3] * inv_ge[9] * inv_ge[5] * ge_qss[1])
               : exp(-(g_RT[3] - g_RT[5] - g_RT[9] + g_RT_qss[1]))) *
      (sc[5] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[5] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 62:  CH2(S) + H2 <=> CH3 + H
    const amrex::Real k_f = 70000000.0;
    const amrex::Real qf = k_f * (sc[0] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[0] * inv_ge[7] * ge_qss[1] * inv_ge[1])
               : exp(-(g_RT[0] - g_RT[1] - g_RT[7] + g_RT_qss[1]))) *
      (sc[1] * sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[0] -= qdot;
    wdot[1] += qdot;
    wdot[7] += qdot;
  }

  {
    // reaction 63:  CH2(S) + H2O <=> CH2 + H2O
    const amrex::Real k_f = 30000000.0;
    const amrex::Real qf = k_f * (sc[5] * sc_qss[1]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                                    : exp(-(-g_RT_qss[0] + g_RT_qss[1]))) *
                           (sc[5] * sc_qss[0]);
    const amrex::Real qdot = qf - qr;
    wdot[5] -= qdot;
    wdot[5] += qdot;
  }

  {
    // reaction 64:  CH2(S) + CH4 <=> 2 CH3
    const amrex::Real k_f = 16000000.0 * exp(-(-286.835134094297) * invT);
    const amrex::Real qf = k_f * (sc[8] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[7] * inv_ge[7] * ge_qss[1] * ge[8])
               : exp(-(-2.000000 * g_RT[7] + g_RT[8] + g_RT_qss[1]))) *
      ((sc[7] * sc[7]));
    const amrex::Real qdot = qf - qr;
    wdot[7] += 2.000000 * qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 65:  CH2(S) + CO <=> CH2 + CO
    const amrex::Real k_f = 9000000.0;
    const amrex::Real qf = k_f * (sc[9] * sc_qss[1]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                                    : exp(-(-g_RT_qss[0] + g_RT_qss[1]))) *
                           (sc[9] * sc_qss[0]);
    const amrex::Real qdot = qf - qr;
    wdot[9] -= qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 66:  CH2(S) + CO2 <=> CH2 + CO2
    const amrex::Real k_f = 7000000.0;
    const amrex::Real qf = k_f * (sc[10] * sc_qss[1]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                                    : exp(-(-g_RT_qss[0] + g_RT_qss[1]))) *
                           (sc[10] * sc_qss[0]);
    const amrex::Real qdot = qf - qr;
    wdot[10] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 67:  CH2(S) + CO2 <=> CH2O + CO
    const amrex::Real k_f = 14000000.0;
    const amrex::Real qf = k_f * (sc[10] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[9] * ge[10] * ge_qss[1] * inv_ge[11])
               : exp(-(-g_RT[9] + g_RT[10] - g_RT[11] + g_RT_qss[1]))) *
      (sc[9] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[9] += qdot;
    wdot[10] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 68:  CH3 + O2 <=> CH2O + OH
    const amrex::Real k_f = 36000.0 * exp(-(4498.78262947897) * invT);
    const amrex::Real qf = k_f * (sc[3] * sc[7]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[3] * ge[7] * inv_ge[11])
               : exp(-(g_RT[3] - g_RT[4] + g_RT[7] - g_RT[11]))) *
      (sc[4] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[4] += qdot;
    wdot[7] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 69:  CH3 + HCO <=> CH4 + CO
    const amrex::Real k_f = 26480000.0;
    const amrex::Real qf = k_f * (sc[7] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge_qss[2] * inv_ge[8] * ge[7] * inv_ge[9])
               : exp(-(g_RT[7] - g_RT[8] - g_RT[9] + g_RT_qss[2]))) *
      (sc[8] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[7] -= qdot;
    wdot[8] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 70:  CH2O + CH3 <=> CH4 + HCO
    const amrex::Real k_f =
      0.00332 * exp((2.81) * logT - (2948.86646630277) * invT);
    const amrex::Real qf = k_f * (sc[7] * sc[11]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge_qss[2] * ge[7] * ge[11] * inv_ge[8])
               : exp(-(g_RT[7] - g_RT[8] + g_RT[11] - g_RT_qss[2]))) *
      (sc[8] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[7] -= qdot;
    wdot[8] += qdot;
    wdot[11] -= qdot;
  }

  {
    // reaction 71:  HCO + O2 <=> CO + HO2
    const amrex::Real k_f = 7600000.0 * exp(-(201.287813399506) * invT);
    const amrex::Real qf = k_f * (sc[3] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[3] * inv_ge[6] * ge_qss[2] * inv_ge[9])
               : exp(-(g_RT[3] - g_RT[6] - g_RT[9] + g_RT_qss[2]))) *
      (sc[6] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[6] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 72:  CH2OH + O2 <=> CH2O + HO2
    const amrex::Real k_f = 18000000.0 * exp(-(452.897580148889) * invT);
    const amrex::Real qf = k_f * (sc[3] * sc_qss[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[3] * inv_ge[6] * ge_qss[3] * inv_ge[11])
               : exp(-(g_RT[3] - g_RT[6] - g_RT[11] + g_RT_qss[3]))) *
      (sc[6] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[6] += qdot;
    wdot[11] += qdot;
  }
}

// GPU version of productionRate: no more use of thermo namespace vectors
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
productionRate_light(
  amrex::Real* wdot,
  amrex::Real* sc,
  amrex::Real* g_RT,
  amrex::Real* g_RT_qss,
  amrex::Real* sc_qss,
  amrex::Real* kf_qss,
  amrex::Real* qf_qss,
  amrex::Real* qr_qss,
  const amrex::Real T,
  const amrex::Real invT,
  [[maybe_unused]] const amrex::Real logT)
{
  // reference concentration: P_atm / (RT) in inverse mol/m^3
  const amrex::Real refC = 101325 / 8.31446261815324 * invT;
  [[maybe_unused]] const amrex::Real refCinv = 1 / refC;

  for (int i = 0; i < 13; ++i) {
    wdot[i] = 0.0;
  }

  // compute the mixture concentration
  [[maybe_unused]] amrex::Real mixture = 0.0;
  for (int i = 0; i < 13; ++i) {
    mixture += sc[i];
  }

  // compute the Gibbs free energy
  gibbs(g_RT, T);
  gibbs_qss(g_RT_qss, T);
  // Kc from shared exp(-g/RT) factors where no factor or partial product can
  // overflow (checked by CEPTR on this T range); exp of the sum otherwise and
  // in single precision
  const bool kc_fast = sizeof(amrex::Real) == sizeof(double) &&
                       pele::physics::pack::all((T >= 200.0) & (T <= 10000.0));
  [[maybe_unused]] amrex::Real ge[13] = {}, inv_ge[13] = {};
  if (kc_fast) {
    for (int i = 0; i < 13; ++i) {
      ge[i] = exp(-g_RT[i]);
      inv_ge[i] = 1.0 / ge[i];
    }
  }
  [[maybe_unused]] amrex::Real ge_qss[4] = {}, inv_ge_qss[4] = {};
  if (kc_fast) {
    for (int i = 0; i < 4; ++i) {
      ge_qss[i] = exp(-g_RT_qss[i]);
      inv_ge_qss[i] = 1.0 / ge_qss[i];
    }
  }

  // Fill sc_qss here
  comp_k_f_qss(T, invT, logT, kf_qss);
  comp_qss_coeff(kf_qss, qf_qss, qr_qss, sc, T, g_RT, g_RT_qss);
  comp_sc_qss(sc_qss, qf_qss, qr_qss);

  // third-body enhancements used by several reactions
  const amrex::Real tb0 =
    mixture + sc[0] + (5) * sc[5] + sc[8] + (0.5) * sc[9] + sc[10];
  const amrex::Real lntb0 = log(amrex::max(tb0, amrex::Real(1e-20)));

  {
    // reaction 0:  CH2 + H (+M) <=> CH3 (+M)
    const amrex::Real k_f = 25000000000.0 * exp((-0.8) * logT);
    amrex::Real Corr;
    {
      const amrex::Real lnPred = lntb0 + (11.759785542901755) + (-2.34) * logT -
                                 (618.9600262034819) * invT;
      const amrex::Real redP = exp(lnPred);
      const amrex::Real F = redP / (1.0 + redP);
      const amrex::Real lnFcent = log(
        0.32 * exp(-T * 0.0128205128205128) +
        0.68 * exp(-T * 0.00050125313283208) + exp(-5590.0 * invT));
      const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const amrex::Real troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const amrex::Real qf = Corr * k_f * (sc[1] * sc_qss[0]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (inv_ge[7] * ge[1] * ge_qss[0])
                                    : exp(-(g_RT[1] - g_RT[7] + g_RT_qss[0]))) *
                           (refC) * (sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[7] += qdot;
  }

  {
    // reaction 1:  CH3 + H (+M) <=> CH4 (+M)
    const amrex::Real k_f =
      12700000000.0 * exp((-0.63) * logT - (192.733081330027) * invT);
    amrex::Real Corr;
    {
      const amrex::Real lnPred = lntb0 + (25.996467272971223) + (-4.13) * logT -
                                 (1035.1225804069613) * invT;
      const amrex::Real redP = exp(lnPred);
      const amrex::Real F = redP / (1.0 + redP);
      const amrex::Real lnFcent = log(
        0.217 * exp(-T * 0.0135135135135135) +
        0.783 * exp(-T * 0.000340020401224073) + exp(-6964.0 * invT));
      const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const amrex::Real troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const amrex::Real qf = Corr * k_f * (sc[1] * sc[7]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (ge[7] * inv_ge[8] * ge[1])
                                    : exp(-(g_RT[1] + g_RT[7] - g_RT[8]))) *
                           (refC) * (sc[8]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[7] -= qdot;
    wdot[8] += qdot;
  }

  {
    // reaction 2:  H + HCO (+M) <=> CH2O (+M)
    const amrex::Real k_f =
      1090000.0 * exp((0.48) * logT - (-130.837078709679) * invT);
    amrex::Real Corr;
    {
      const amrex::Real lnPred = lntb0 + (14.029437454173559) + (-3.05) * logT -
                                 (847.9249139454204) * invT;
      const amrex::Real redP = exp(lnPred);
      const amrex::Real F = redP / (1.0 + redP);
      const amrex::Real lnFcent = log(
        0.2176 * exp(-T * 0.003690036900369) +
        0.7824 * exp(-T * 0.000362976406533575) + exp(-6570.0 * invT));
      const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const amrex::Real troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const amrex::Real qf = Corr * k_f * (sc[1] * sc_qss[2]);
    const amrex::Real qr =
      Corr * k_f *
      (kc_fast ? (ge_qss[2] * inv_ge[11] * ge[1])
               : exp(-(g_RT[1] - g_RT[11] + g_RT_qss[2]))) *
      (refC) * (sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 3:  CH2O + H (+M) <=> CH2OH (+M)
    const amrex::Real k_f =
      540000.0 * exp((0.454) * logT - (1811.59032059556) * invT);
    amrex::Real Corr;
    {
      const amrex::Real lnPred = lntb0 + (33.091394341810954) +
                                 (-5.274) * logT - (1474.4332331513838) * invT;
      const amrex::Real redP = exp(lnPred);
      const amrex::Real F = redP / (1.0 + redP);
      const amrex::Real lnFcent = log(
        0.2813 * exp(-T * 0.00970873786407767) +
        0.7187 * exp(-T * 0.000774593338497289) + exp(-4160.0 * invT));
      const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const amrex::Real troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const amrex::Real qf = Corr * k_f * (sc[1] * sc[11]);
    const amrex::Real qr =
      Corr * k_f *
      (kc_fast ? (inv_ge_qss[3] * ge[11] * ge[1])
               : exp(-(g_RT[1] + g_RT[11] - g_RT_qss[3]))) *
      (refC) * (sc_qss[3]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[11] -= qdot;
  }

  {
    // reaction 4:  CO + H2 (+M) <=> CH2O (+M)
    const amrex::Real k_f =
      43.0 * exp((1.5) * logT - (40056.2748665018) * invT);
    amrex::Real Corr;
    {
      const amrex::Real lnPred = lntb0 + (32.400917096820216) + (-4.92) * logT -
                                 (2390.2927841191413) * invT;
      const amrex::Real redP = exp(lnPred);
      const amrex::Real F = redP / (1.0 + redP);
      const amrex::Real lnFcent = log(
        0.0679999999999999 * exp(-T * 0.0050761421319797) +
        0.932 * exp(-T * 0.000649350649350649) + exp(-10300.0 * invT));
      const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const amrex::Real troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const amrex::Real qf = Corr * k_f * (sc[0] * sc[9]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (ge[0] * inv_ge[11] * ge[9])
                                    : exp(-(g_RT[0] + g_RT[9] - g_RT[11]))) *
                           (refC) * (sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[0] -= qdot;
    wdot[9] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 5:  2 O + M <=> O2 + M
    const amrex::Real k_f = 120000.0 * (invT);
    const amrex::Real Corr = mixture + (1.4) * sc[0] + (14.4) * sc[5] + sc[8] +
                             (0.75) * sc[9] + (2.6) * sc[10];
    const amrex::Real qf = Corr * k_f * ((sc[2] * sc[2]));
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (inv_ge[3] * ge[2] * ge[2])
                                    : exp(-(2.000000 * g_RT[2] - g_RT[3]))) *
                           (refC) * (sc[3]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= 2.000000 * qdot;
    wdot[3] += qdot;
  }

  {
    // reaction 6:  H + O + M <=> OH + M
    const amrex::Real k_f = 500000.0 * (invT);
    const amrex::Real Corr = tb0;
    const amrex::Real qf = Corr * k_f * (sc[1] * sc[2]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (inv_ge[4] * ge[1] * ge[2])
                                    : exp(-(g_RT[1] + g_RT[2] - g_RT[4]))) *
                           (refC) * (sc[4]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[2] -= qdot;
    wdot[4] += qdot;
  }

  {
    // reaction 7:  CO + O + M <=> CO2 + M
    const amrex::Real k_f = 602.0 * exp(-(1509.6586004963) * invT);
    const amrex::Real Corr = mixture + sc[0] + (5) * sc[3] + (5) * sc[5] +
                             sc[8] + (0.5) * sc[9] + (2.5) * sc[10];
    const amrex::Real qf = Corr * k_f * (sc[2] * sc[9]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (ge[9] * ge[2] * inv_ge[10])
                                    : exp(-(g_RT[2] + g_RT[9] - g_RT[10]))) *
                           (refC) * (sc[10]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[9] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 8:  H + O2 + M <=> HO2 + M
    const amrex::Real k_f = 2800000.0 * exp((-0.86) * logT);
    const amrex::Real Corr = mixture + (-1) * sc[3] + (-1) * sc[5] +
                             (-0.25) * sc[9] + (0.5) * sc[10] + (-1) * sc[12];
    const amrex::Real qf = Corr * k_f * (sc[1] * sc[3]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (ge[3] * inv_ge[6] * ge[1])
                                    : exp(-(g_RT[1] + g_RT[3] - g_RT[6]))) *
                           (refC) * (sc[6]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[3] -= qdot;
    wdot[6] += qdot;
  }

  {
    // reaction 9:  H + O2 + O2 <=> HO2 + O2
    const amrex::Real k_f = 300000000.0 * exp((-1.72) * logT);
    const amrex::Real qf = k_f * (sc[1] * (sc[3] * sc[3]));
    const amrex::Real qr = k_f *
                           (kc_fast ? (ge[3] * inv_ge[6] * ge[1])
                                    : exp(-(g_RT[1] + g_RT[3] - g_RT[6]))) *
                           (refC) * (sc[3] * sc[6]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[3] -= qdot;
    wdot[6] += qdot;
  }

  {
    // reaction 10:  H + O2 + H2O <=> HO2 + H2O
    const amrex::Real k_f = 9380000.0 * exp((-0.76) * logT);
    const amrex::Real qf = k_f * (sc[1] * sc[3] * sc[5]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (ge[3] * inv_ge[6] * ge[1])
                                    : exp(-(g_RT[1] + g_RT[3] - g_RT[6]))) *
                           (refC) * (sc[5] * sc[6]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[3] -= qdot;
    wdot[6] += qdot;
  }

  {
    // reaction 11:  H + O2 + N2 <=> HO2 + N2
    const amrex::Real k_f = 375000000.0 * exp((-1.72) * logT);
    const amrex::Real qf = k_f * (sc[1] * sc[3] * sc[12]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (ge[3] * inv_ge[6] * ge[1])
                                    : exp(-(g_RT[1] + g_RT[3] - g_RT[6]))) *
                           (refC) * (sc[6] * sc[12]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[3] -= qdot;
    wdot[6] += qdot;
  }

  {
    // reaction 12:  2 H + M <=> H2 + M
    const amrex::Real k_f = 1000000.0 * (invT);
    const amrex::Real Corr =
      mixture + (-1) * sc[0] + (-1) * sc[5] + sc[8] + (-1) * sc[10];
    const amrex::Real qf = Corr * k_f * ((sc[1] * sc[1]));
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (inv_ge[0] * ge[1] * ge[1])
                                    : exp(-(-g_RT[0] + 2.000000 * g_RT[1]))) *
                           (refC) * (sc[0]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= 2.000000 * qdot;
  }

  {
    // reaction 13:  2 H + H2 <=> H2 + H2
    const amrex::Real k_f = 90000.0 * exp((-0.6) * logT);
    const amrex::Real qf = k_f * (sc[0] * (sc[1] * sc[1]));
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge[0] * ge[1] * ge[1])
                                    : exp(-(-g_RT[0] + 2.000000 * g_RT[1]))) *
                           (refC) * ((sc[0] * sc[0]));
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= 2.000000 * qdot;
  }

  {
    // reaction 14:  2 H + H2O <=> H2 + H2O
    const amrex::Real k_f = 60000000.0 * exp((-1.25) * logT);
    const amrex::Real qf = k_f * ((sc[1] * sc[1]) * sc[5]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge[0] * ge[1] * ge[1])
                                    : exp(-(-g_RT[0] + 2.000000 * g_RT[1]))) *
                           (refC) * (sc[0] * sc[5]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= 2.000000 * qdot;
  }

  {
    // reaction 15:  2 H + CO2 <=> H2 + CO2
    const amrex::Real k_f = 550000000.0 * (invT * invT);
    const amrex::Real qf = k_f * ((sc[1] * sc[1]) * sc[10]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge[0] * ge[1] * ge[1])
                                    : exp(-(-g_RT[0] + 2.000000 * g_RT[1]))) *
                           (refC) * (sc[0] * sc[10]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= 2.000000 * qdot;
  }

  {
    // reaction 16:  H + OH + M <=> H2O + M
    const amrex::Real k_f = 22000000000.0 * (invT * invT);
    const amrex::Real Corr = mixture + (-0.27) * sc[0] + (2.65) * sc[5] + sc[8];
    const amrex::Real qf = Corr * k_f * (sc[1] * sc[4]);
    const amrex::Real qr = Corr * k_f *
                           (kc_fast ? (ge[4] * ge[1] * inv_ge[5])
                                    : exp(-(g_RT[1] + g_RT[4] - g_RT[5]))) *
                           (refC) * (sc[5]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[4] -= qdot;
    wdot[5] += qdot;
  }

  {
    // reaction 17:  HCO + H2O <=> CO + H + H2O
    const amrex::Real k_f =
      2244000000000.0 * (invT)*exp(-(8554.73206947902) * invT);
    const amrex::Real qf = k_f * (sc[5] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge_qss[2] * inv_ge[9] * inv_ge[1])
               : exp(-(-g_RT[1] - g_RT[9] + g_RT_qss[2]))) *
      (refCinv) * (sc[1] * sc[5] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 18:  HCO + M <=> CO + H + M
    const amrex::Real k_f =
      187000000000.0 * (invT)*exp(-(8554.73206947902) * invT);
    const amrex::Real Corr =
      mixture + sc[0] + (-1) * sc[5] + sc[8] + (0.5) * sc[9] + sc[10];
    const amrex::Real qf = Corr * k_f * (sc_qss[2]);
    const amrex::Real qr =
      Corr * k_f *
      (kc_fast ? (ge_qss[2] * inv_ge[9] * inv_ge[1])
               : exp(-(-g_RT[1] - g_RT[9] + g_RT_qss[2]))) *
      (refCinv) * (sc[1] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 19:  H2 + O <=> H + OH
    const amrex::Real k_f =
      0.05 * exp((2.67) * logT - (3165.25086570724) * invT);
    const amrex::Real qf = k_f * (sc[0] * sc[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[0] * inv_ge[4] * ge[2] * inv_ge[1])
               : exp(-(g_RT[0] - g_RT[1] + g_RT[2] - g_RT[4]))) *
      (sc[1] * sc[4]);
    const amrex::Real qdot = qf - qr;
    wdot[0] -= qdot;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[4] += qdot;
  }

  {
    // reaction 20:  HO2 + O <=> O2 + OH
    const amrex::Real k_f = 20000000.0;
    const amrex::Real qf = k_f * (sc[2] * sc[6]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[6] * inv_ge[3] * ge[2])
               : exp(-(g_RT[2] - g_RT[3] - g_RT[4] + g_RT[6]))) *
      (sc[3] * sc[4]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[3] += qdot;
    wdot[4] += qdot;
    wdot[6] -= qdot;
  }

  {
    // reaction 21:  CH2 + O <=> H + HCO
    const amrex::Real k_f = 80000000.0;
    const amrex::Real qf = k_f * (sc[2] * sc_qss[0]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge_qss[2] * inv_ge[1] * ge[2] * ge_qss[0])
               : exp(-(-g_RT[1] + g_RT[2] + g_RT_qss[0] - g_RT_qss[2]))) *
      (sc[1] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
  }

  {
    // reaction 22:  CH2(S) + O <=> CO + H2
    const amrex::Real k_f = 15000000.0;
    const amrex::Real qf = k_f * (sc[2] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[0] * inv_ge[9] * ge[2] * ge_qss[1])
               : exp(-(-g_RT[0] + g_RT[2] - g_RT[9] + g_RT_qss[1]))) *
      (sc[0] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[2] -= qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 23:  CH3 + O <=> CH2O + H
    const amrex::Real k_f = 84300000.0;
    const amrex::Real qf = k_f * (sc[2] * sc[7]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[7] * inv_ge[1] * inv_ge[11] * ge[2])
               : exp(-(-g_RT[1] + g_RT[2] + g_RT[7] - g_RT[11]))) *
      (sc[1] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[7] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 24:  CH4 + O <=> CH3 + OH
    const amrex::Real k_f =
      1020.0 * exp((1.5) * logT - (4327.68798808939) * invT);
    const amrex::Real qf = k_f * (sc[2] * sc[8]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[8] * ge[2] * inv_ge[7])
               : exp(-(g_RT[2] - g_RT[4] - g_RT[7] + g_RT[8]))) *
      (sc[4] * sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[4] += qdot;
    wdot[7] += qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 25:  HCO + O <=> CO + OH
    const amrex::Real k_f = 30000000.0;
    const amrex::Real qf = k_f * (sc[2] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge_qss[2] * inv_ge[9] * ge[2])
               : exp(-(g_RT[2] - g_RT[4] - g_RT[9] + g_RT_qss[2]))) *
      (sc[4] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[4] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 26:  HCO + O <=> CO2 + H
    const amrex::Real k_f = 30000000.0;
    const amrex::Real qf = k_f * (sc[2] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge_qss[2] * inv_ge[1] * ge[2] * inv_ge[10])
               : exp(-(-g_RT[1] + g_RT[2] - g_RT[10] + g_RT_qss[2]))) *
      (sc[1] * sc[10]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 27:  CH2O + O <=> HCO + OH
    const amrex::Real k_f = 39000000.0 * exp(-(1781.39714858563) * invT);
    const amrex::Real qf = k_f * (sc[2] * sc[11]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * inv_ge_qss[2] * ge[11] * ge[2])
               : exp(-(g_RT[2] - g_RT[4] + g_RT[11] - g_RT_qss[2]))) *
      (sc[4] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[4] += qdot;
    wdot[11] -= qdot;
  }

  {
    // reaction 28:  CH2OH + O <=> CH2O + OH
    const amrex::Real k_f = 10000000.0;
    const amrex::Real qf = k_f * (sc[2] * sc_qss[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge_qss[3] * inv_ge[11] * ge[2])
               : exp(-(g_RT[2] - g_RT[4] - g_RT[11] + g_RT_qss[3]))) *
      (sc[4] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[4] += qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 29:  CO + O2 <=> CO2 + O
    const amrex::Real k_f = 2500000.0 * exp(-(24053.893701241) * invT);
    const amrex::Real qf = k_f * (sc[3] * sc[9]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[3] * ge[9] * inv_ge[10] * inv_ge[2])
               : exp(-(-g_RT[2] + g_RT[3] + g_RT[9] - g_RT[10]))) *
      (sc[2] * sc[10]);
    const amrex::Real qdot = qf - qr;
    wdot[2] += qdot;
    wdot[3] -= qdot;
    wdot[9] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 30:  CH2O + O2 <=> HCO + HO2
    const amrex::Real k_f = 100000000.0 * exp(-(20128.7813399506) * invT);
    const amrex::Real qf = k_f * (sc[3] * sc[11]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[3] * inv_ge[6] * inv_ge_qss[2] * ge[11])
               : exp(-(g_RT[3] - g_RT[6] + g_RT[11] - g_RT_qss[2]))) *
      (sc[6] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[6] += qdot;
    wdot[11] -= qdot;
  }

  {
    // reaction 31:  H + O2 <=> O + OH
    const amrex::Real k_f = 83000000.0 * exp(-(7252.90313631771) * invT);
    const amrex::Real qf = k_f * (sc[1] * sc[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[3] * ge[1] * inv_ge[2])
               : exp(-(g_RT[1] - g_RT[2] + g_RT[3] - g_RT[4]))) *
      (sc[2] * sc[4]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[2] += qdot;
    wdot[3] -= qdot;
    wdot[4] += qdot;
  }

  {
    // reaction 32:  H + HO2 <=> H2O + O
    const amrex::Real k_f = 3970000.0 * exp(-(337.660306977672) * invT);
    const amrex::Real qf = k_f * (sc[1] * sc[6]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[6] * ge[1] * inv_ge[2] * inv_ge[5])
               : exp(-(g_RT[1] - g_RT[2] - g_RT[5] + g_RT[6]))) *
      (sc[2] * sc[5]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[2] += qdot;
    wdot[5] += qdot;
    wdot[6] -= qdot;
  }

  {
    // reaction 33:  H + HO2 <=> H2 + O2
    const amrex::Real k_f = 28000000.0 * exp(-(537.438461776682) * invT);
    const amrex::Real qf = k_f * (sc[1] * sc[6]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[0] * ge[6] * inv_ge[3] * ge[1])
               : exp(-(-g_RT[0] + g_RT[1] - g_RT[3] + g_RT[6]))) *
      (sc[0] * sc[3]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= qdot;
    wdot[3] += qdot;
    wdot[6] -= qdot;
  }

  {
    // reaction 34:  H + HO2 <=> 2 OH
    const amrex::Real k_f = 134000000.0 * exp(-(319.544403771716) * invT);
    const amrex::Real qf = k_f * (sc[1] * sc[6]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[6] * inv_ge[4] * ge[1])
               : exp(-(g_RT[1] - 2.000000 * g_RT[4] + g_RT[6]))) *
      ((sc[4] * sc[4]));
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[4] += 2.000000 * qdot;
    wdot[6] -= qdot;
  }

  {
    // reaction 35:  CH4 + H <=> CH3 + H2
    const amrex::Real k_f =
      660.0 * exp((1.62) * logT - (5454.89974312662) * invT);
    const amrex::Real qf = k_f * (sc[1] * sc[8]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[0] * ge[8] * ge[1] * inv_ge[7])
               : exp(-(-g_RT[0] + g_RT[1] - g_RT[7] + g_RT[8]))) *
      (sc[0] * sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= qdot;
    wdot[7] += qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 36:  H + HCO <=> CO + H2
    const amrex::Real k_f = 73400000.0;
    const amrex::Real qf = k_f * (sc[1] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[0] * ge_qss[2] * inv_ge[9] * ge[1])
               : exp(-(-g_RT[0] + g_RT[1] - g_RT[9] + g_RT_qss[2]))) *
      (sc[0] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 37:  CH2O + H <=> H2 + HCO
    const amrex::Real k_f =
      23000.0 * exp((1.05) * logT - (1648.04397220846) * invT);
    const amrex::Real qf = k_f * (sc[1] * sc[11]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[0] * inv_ge_qss[2] * ge[11] * ge[1])
               : exp(-(-g_RT[0] + g_RT[1] + g_RT[11] - g_RT_qss[2]))) *
      (sc[0] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= qdot;
    wdot[11] -= qdot;
  }

  {
    // reaction 38:  CH2OH + H <=> CH2O + H2
    const amrex::Real k_f = 20000000.0;
    const amrex::Real qf = k_f * (sc[1] * sc_qss[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[0] * ge_qss[3] * inv_ge[11] * ge[1])
               : exp(-(-g_RT[0] + g_RT[1] - g_RT[11] + g_RT_qss[3]))) *
      (sc[0] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[0] += qdot;
    wdot[1] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 39:  CH2OH + H <=> CH3 + OH
    const amrex::Real k_f = 12000000.0;
    const amrex::Real qf = k_f * (sc[1] * sc_qss[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge_qss[3] * ge[1] * inv_ge[7])
               : exp(-(g_RT[1] - g_RT[4] - g_RT[7] + g_RT_qss[3]))) *
      (sc[4] * sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[4] += qdot;
    wdot[7] += qdot;
  }

  {
    // reaction 40:  CH2OH + H <=> CH2(S) + H2O
    const amrex::Real k_f = 6000000.0;
    const amrex::Real qf = k_f * (sc[1] * sc_qss[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge_qss[3] * ge[1] * inv_ge_qss[1] * inv_ge[5])
               : exp(-(g_RT[1] - g_RT[5] - g_RT_qss[1] + g_RT_qss[3]))) *
      (sc[5] * sc_qss[1]);
    const amrex::Real qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[5] += qdot;
  }

  {
    // reaction 41:  H2 + OH <=> H + H2O
    const amrex::Real k_f =
      216.0 * exp((1.51) * logT - (1726.04299990077) * invT);
    const amrex::Real qf = k_f * (sc[0] * sc[4]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[0] * ge[4] * inv_ge[1] * inv_ge[5])
               : exp(-(g_RT[0] - g_RT[1] + g_RT[4] - g_RT[5]))) *
      (sc[1] * sc[5]);
    const amrex::Real qdot = qf - qr;
    wdot[0] -= qdot;
    wdot[1] += qdot;
    wdot[4] -= qdot;
    wdot[5] += qdot;
  }

  {
    // reaction 42:  2 OH <=> H2O + O
    const amrex::Real k_f =
      0.0357 * exp((2.4) * logT - (-1061.7932156824) * invT);
    const amrex::Real qf = k_f * ((sc[4] * sc[4]));
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * ge[4] * inv_ge[2] * inv_ge[5])
               : exp(-(-g_RT[2] + 2.000000 * g_RT[4] - g_RT[5]))) *
      (sc[2] * sc[5]);
    const amrex::Real qdot = qf - qr;
    wdot[2] += qdot;
    wdot[4] -= 2.000000 * qdot;
    wdot[5] += qdot;
  }

  {
    // reaction 43:  HO2 + OH <=> H2O + O2
    const amrex::Real k_f = 29000000.0 * exp(-(-251.609766749383) * invT);
    const amrex::Real qf = k_f * (sc[4] * sc[6]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * inv_ge[3] * ge[6] * inv_ge[5])
               : exp(-(-g_RT[3] + g_RT[4] - g_RT[5] + g_RT[6]))) *
      (sc[3] * sc[5]);
    const amrex::Real qdot = qf - qr;
    wdot[3] += qdot;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[6] -= qdot;
  }

  {
    // reaction 44:  CH2 + OH <=> CH2O + H
    const amrex::Real k_f = 20000000.0;
    const amrex::Real qf = k_f * (sc[4] * sc_qss[0]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * inv_ge[11] * inv_ge[1] * ge_qss[0])
               : exp(-(-g_RT[1] + g_RT[4] - g_RT[11] + g_RT_qss[0]))) *
      (sc[1] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[4] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 45:  CH2(S) + OH <=> CH2O + H
    const amrex::Real k_f = 30000000.0;
    const amrex::Real qf = k_f * (sc[4] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * inv_ge[11] * inv_ge[1] * ge_qss[1])
               : exp(-(-g_RT[1] + g_RT[4] - g_RT[11] + g_RT_qss[1]))) *
      (sc[1] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[4] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 46:  CH3 + OH <=> CH2 + H2O
    const amrex::Real k_f =
      56.0 * exp((1.6) * logT - (2727.44987156331) * invT);
    const amrex::Real qf = k_f * (sc[4] * sc[7]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * ge[7] * inv_ge_qss[0] * inv_ge[5])
               : exp(-(g_RT[4] - g_RT[5] + g_RT[7] - g_RT_qss[0]))) *
      (sc[5] * sc_qss[0]);
    const amrex::Real qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[7] -= qdot;
  }

  {
    // reaction 47:  CH3 + OH <=> CH2(S) + H2O
    const amrex::Real k_f = 25010000.0;
    const amrex::Real qf = k_f * (sc[4] * sc[7]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * ge[7] * inv_ge_qss[1] * inv_ge[5])
               : exp(-(g_RT[4] - g_RT[5] + g_RT[7] - g_RT_qss[1]))) *
      (sc[5] * sc_qss[1]);
    const amrex::Real qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[7] -= qdot;
  }

  {
    // reaction 48:  CH4 + OH <=> CH3 + H2O
    const amrex::Real k_f =
      100.0 * exp((1.6) * logT - (1570.04494451615) * invT);
    const amrex::Real qf = k_f * (sc[4] * sc[8]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * inv_ge[7] * inv_ge[5] * ge[8])
               : exp(-(g_RT[4] - g_RT[5] - g_RT[7] + g_RT[8]))) *
      (sc[5] * sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[7] += qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 49:  CO + OH <=> CO2 + H
    const amrex::Real k_f =
      47.6 * exp((1.228) * logT - (35.2253673449136) * invT);
    const amrex::Real qf = k_f * (sc[4] * sc[9]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * ge[9] * inv_ge[10] * inv_ge[1])
               : exp(-(-g_RT[1] + g_RT[4] + g_RT[9] - g_RT[10]))) *
      (sc[1] * sc[10]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[4] -= qdot;
    wdot[9] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 50:  HCO + OH <=> CO + H2O
    const amrex::Real k_f = 50000000.0;
    const amrex::Real qf = k_f * (sc[4] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * ge_qss[2] * inv_ge[9] * inv_ge[5])
               : exp(-(g_RT[4] - g_RT[5] - g_RT[9] + g_RT_qss[2]))) *
      (sc[5] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 51:  CH2O + OH <=> H2O + HCO
    const amrex::Real k_f =
      3430.0 * exp((1.18) * logT - (-224.939131473948) * invT);
    const amrex::Real qf = k_f * (sc[4] * sc[11]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * inv_ge_qss[2] * ge[11] * inv_ge[5])
               : exp(-(g_RT[4] - g_RT[5] + g_RT[11] - g_RT_qss[2]))) *
      (sc[5] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[11] -= qdot;
  }

  {
    // reaction 52:  CH2OH + OH <=> CH2O + H2O
    const amrex::Real k_f = 5000000.0;
    const amrex::Real qf = k_f * (sc[4] * sc_qss[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[4] * ge_qss[3] * inv_ge[11] * inv_ge[5])
               : exp(-(g_RT[4] - g_RT[5] - g_RT[11] + g_RT_qss[3]))) *
      (sc[5] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[5] += qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 53:  CH2 + HO2 <=> CH2O + OH
    const amrex::Real k_f = 20000000.0;
    const amrex::Real qf = k_f * (sc[6] * sc_qss[0]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[6] * inv_ge[11] * ge_qss[0])
               : exp(-(-g_RT[4] + g_RT[6] - g_RT[11] + g_RT_qss[0]))) *
      (sc[4] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[4] += qdot;
    wdot[6] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 54:  CH3 + HO2 <=> CH4 + O2
    const amrex::Real k_f = 1000000.0;
    const amrex::Real qf = k_f * (sc[6] * sc[7]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[3] * ge[6] * ge[7] * inv_ge[8])
               : exp(-(-g_RT[3] + g_RT[6] + g_RT[7] - g_RT[8]))) *
      (sc[3] * sc[8]);
    const amrex::Real qdot = qf - qr;
    wdot[3] += qdot;
    wdot[6] -= qdot;
    wdot[7] -= qdot;
    wdot[8] += qdot;
  }

  {
    // reaction 55:  CO + HO2 <=> CO2 + OH
    const amrex::Real k_f = 150000000.0 * exp(-(11875.9809905709) * invT);
    const amrex::Real qf = k_f * (sc[6] * sc[9]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[6] * ge[9] * inv_ge[10])
               : exp(-(-g_RT[4] + g_RT[6] + g_RT[9] - g_RT[10]))) *
      (sc[4] * sc[10]);
    const amrex::Real qdot = qf - qr;
    wdot[4] += qdot;
    wdot[6] -= qdot;
    wdot[9] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 56:  CH2 + O2 <=> HCO + OH
    const amrex::Real k_f = 13200000.0 * exp(-(754.829300248149) * invT);
    const amrex::Real qf = k_f * (sc[3] * sc_qss[0]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[3] * inv_ge_qss[2] * ge_qss[0])
               : exp(-(g_RT[3] - g_RT[4] + g_RT_qss[0] - g_RT_qss[2]))) *
      (sc[4] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[4] += qdot;
  }

  {
    // reaction 57:  CH2 + H2 <=> CH3 + H
    const amrex::Real k_f = 0.5 * (T * T) * exp(-(3638.27722719608) * invT);
    const amrex::Real qf = k_f * (sc[0] * sc_qss[0]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[0] * inv_ge[7] * ge_qss[0] * inv_ge[1])
               : exp(-(g_RT[0] - g_RT[1] - g_RT[7] + g_RT_qss[0]))) *
      (sc[1] * sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[0] -= qdot;
    wdot[1] += qdot;
    wdot[7] += qdot;
  }

  {
    // reaction 58:  CH2 + CH4 <=> 2 CH3
    const amrex::Real k_f = 2.46 * (T * T) * exp(-(4161.62554203479) * invT);
    const amrex::Real qf = k_f * (sc[8] * sc_qss[0]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[7] * inv_ge[7] * ge_qss[0] * ge[8])
               : exp(-(-2.000000 * g_RT[7] + g_RT[8] + g_RT_qss[0]))) *
      ((sc[7] * sc[7]));
    const amrex::Real qdot = qf - qr;
    wdot[7] += 2.000000 * qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 59:  CH2(S) + N2 <=> CH2 + N2
    const amrex::Real k_f = 15000000.0 * exp(-(301.93172009926) * invT);
    const amrex::Real qf = k_f * (sc[12] * sc_qss[1]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                                    : exp(-(-g_RT_qss[0] + g_RT_qss[1]))) *
                           (sc[12] * sc_qss[0]);
    const amrex::Real qdot = qf - qr;
    wdot[12] -= qdot;
    wdot[12] += qdot;
  }

  {
    // reaction 60:  CH2(S) + O2 <=> CO + H + OH
    const amrex::Real k_f = 28000000.0;
    const amrex::Real qf = k_f * (sc[3] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[3] * inv_ge[9] * inv_ge[1] * ge_qss[1])
               : exp(-(-g_RT[1] + g_RT[3] - g_RT[4] - g_RT[9] + g_RT_qss[1]))) *
      (refCinv) * (sc[1] * sc[4] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[1] += qdot;
    wdot[3] -= qdot;
    wdot[4] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 61:  CH2(S) + O2 <=> CO + H2O
    const amrex::Real k_f = 12000000.0;
    const amrex::Real qf = k_f * (sc[3] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[3] * inv_ge[9] * inv_ge[5] * ge_qss[1])
               : exp(-(g_RT[3] - g_RT[5] - g_RT[9] + g_RT_qss[1]))) *
      (sc[5] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[5] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 62:  CH2(S) + H2 <=> CH3 + H
    const amrex::Real k_f = 70000000.0;
    const amrex::Real qf = k_f * (sc[0] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[0] * inv_ge[7] * ge_qss[1] * inv_ge[1])
               : exp(-(g_RT[0] - g_RT[1] - g_RT[7] + g_RT_qss[1]))) *
      (sc[1] * sc[7]);
    const amrex::Real qdot = qf - qr;
    wdot[0] -= qdot;
    wdot[1] += qdot;
    wdot[7] += qdot;
  }

  {
    // reaction 63:  CH2(S) + H2O <=> CH2 + H2O
    const amrex::Real k_f = 30000000.0;
    const amrex::Real qf = k_f * (sc[5] * sc_qss[1]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                                    : exp(-(-g_RT_qss[0] + g_RT_qss[1]))) *
                           (sc[5] * sc_qss[0]);
    const amrex::Real qdot = qf - qr;
    wdot[5] -= qdot;
    wdot[5] += qdot;
  }

  {
    // reaction 64:  CH2(S) + CH4 <=> 2 CH3
    const amrex::Real k_f = 16000000.0 * exp(-(-286.835134094297) * invT);
    const amrex::Real qf = k_f * (sc[8] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[7] * inv_ge[7] * ge_qss[1] * ge[8])
               : exp(-(-2.000000 * g_RT[7] + g_RT[8] + g_RT_qss[1]))) *
      ((sc[7] * sc[7]));
    const amrex::Real qdot = qf - qr;
    wdot[7] += 2.000000 * qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 65:  CH2(S) + CO <=> CH2 + CO
    const amrex::Real k_f = 9000000.0;
    const amrex::Real qf = k_f * (sc[9] * sc_qss[1]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                                    : exp(-(-g_RT_qss[0] + g_RT_qss[1]))) *
                           (sc[9] * sc_qss[0]);
    const amrex::Real qdot = qf - qr;
    wdot[9] -= qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 66:  CH2(S) + CO2 <=> CH2 + CO2
    const amrex::Real k_f = 7000000.0;
    const amrex::Real qf = k_f * (sc[10] * sc_qss[1]);
    const amrex::Real qr = k_f *
                           (kc_fast ? (inv_ge_qss[0] * ge_qss[1])
                                    : exp(-(-g_RT_qss[0] + g_RT_qss[1]))) *
                           (sc[10] * sc_qss[0]);
    const amrex::Real qdot = qf - qr;
    wdot[10] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 67:  CH2(S) + CO2 <=> CH2O + CO
    const amrex::Real k_f = 14000000.0;
    const amrex::Real qf = k_f * (sc[10] * sc_qss[1]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[9] * ge[10] * ge_qss[1] * inv_ge[11])
               : exp(-(-g_RT[9] + g_RT[10] - g_RT[11] + g_RT_qss[1]))) *
      (sc[9] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[9] += qdot;
    wdot[10] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 68:  CH3 + O2 <=> CH2O + OH
    const amrex::Real k_f = 36000.0 * exp(-(4498.78262947897) * invT);
    const amrex::Real qf = k_f * (sc[3] * sc[7]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge[4] * ge[3] * ge[7] * inv_ge[11])
               : exp(-(g_RT[3] - g_RT[4] + g_RT[7] - g_RT[11]))) *
      (sc[4] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[4] += qdot;
    wdot[7] -= qdot;
    wdot[11] += qdot;
  }

  {
    // reaction 69:  CH3 + HCO <=> CH4 + CO
    const amrex::Real k_f = 26480000.0;
    const amrex::Real qf = k_f * (sc[7] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge_qss[2] * inv_ge[8] * ge[7] * inv_ge[9])
               : exp(-(g_RT[7] - g_RT[8] - g_RT[9] + g_RT_qss[2]))) *
      (sc[8] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[7] -= qdot;
    wdot[8] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 70:  CH2O + CH3 <=> CH4 + HCO
    const amrex::Real k_f =
      0.00332 * exp((2.81) * logT - (2948.86646630277) * invT);
    const amrex::Real qf = k_f * (sc[7] * sc[11]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (inv_ge_qss[2] * ge[7] * ge[11] * inv_ge[8])
               : exp(-(g_RT[7] - g_RT[8] + g_RT[11] - g_RT_qss[2]))) *
      (sc[8] * sc_qss[2]);
    const amrex::Real qdot = qf - qr;
    wdot[7] -= qdot;
    wdot[8] += qdot;
    wdot[11] -= qdot;
  }

  {
    // reaction 71:  HCO + O2 <=> CO + HO2
    const amrex::Real k_f = 7600000.0 * exp(-(201.287813399506) * invT);
    const amrex::Real qf = k_f * (sc[3] * sc_qss[2]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[3] * inv_ge[6] * ge_qss[2] * inv_ge[9])
               : exp(-(g_RT[3] - g_RT[6] - g_RT[9] + g_RT_qss[2]))) *
      (sc[6] * sc[9]);
    const amrex::Real qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[6] += qdot;
    wdot[9] += qdot;
  }

  {
    // reaction 72:  CH2OH + O2 <=> CH2O + HO2
    const amrex::Real k_f = 18000000.0 * exp(-(452.897580148889) * invT);
    const amrex::Real qf = k_f * (sc[3] * sc_qss[3]);
    const amrex::Real qr =
      k_f *
      (kc_fast ? (ge[3] * inv_ge[6] * ge_qss[3] * inv_ge[11])
               : exp(-(g_RT[3] - g_RT[6] - g_RT[11] + g_RT_qss[3]))) *
      (sc[6] * sc[11]);
    const amrex::Real qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[6] += qdot;
    wdot[11] += qdot;
  }
}

// compute the production rate for each species
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKWC(const amrex::Real T, amrex::Real C[], amrex::Real wdot[])
{

  // convert to SI
  for (int id = 0; id < 13; ++id) {
    C[id] *= 1.0e6;
  }

  // convert to chemkin units
  productionRate(wdot, C, T);

  // convert to chemkin units
  for (int id = 0; id < 13; ++id) {
    C[id] *= 1.0e-6;
    wdot[id] *= 1.0e-6;
  }
}

// Returns the molar production rate of species
// Given P, T, and mass fractions
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKWYP(
  const amrex::Real P,
  const amrex::Real T,
  const amrex::Real y[],
  amrex::Real wdot[])
{
  amrex::Real c[13]; // temporary storage
  amrex::Real YOW = 0;
  amrex::Real PWORT;

  // Compute inverse of mean molecular wt first
  for (int i = 0; i < 13; i++) {
    YOW += y[i] * imw(i);
  }
  // PW/RT (see Eq. 7)
  PWORT = P / (YOW * 8.31446261815324e+07 * T);
  // multiply by 1e6 so c goes to SI
  PWORT *= 1e6;
  // Now compute conversion (and go to SI)
  for (int i = 0; i < 13; i++) {
    c[i] = PWORT * y[i] * imw(i);
  }

  // convert to chemkin units
  productionRate(wdot, c, T);

  // convert to chemkin units
  for (int id = 0; id < 13; ++id) {
    wdot[id] *= 1.0e-6;
  }
}

// Returns the molar production rate of species
// Given P, T, and mole fractions
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKWXP(
  const amrex::Real P,
  const amrex::Real T,
  const amrex::Real x[],
  amrex::Real wdot[])
{
  amrex::Real c[13]; // temporary storage
  amrex::Real PORT =
    1e6 * P / (8.31446261815324e+07 * T); // 1e6 * P/RT so c goes to SI units

  // Compute conversion, see Eq 10
  for (int id = 0; id < 13; ++id) {
    c[id] = x[id] * PORT;
  }

  // convert to chemkin units
  productionRate(wdot, c, T);

  // convert to chemkin units
  for (int id = 0; id < 13; ++id) {
    wdot[id] *= 1.0e-6;
  }
}

// Returns the molar production rate of species
// Given rho, T, and mass fractions
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKWYR(
  const amrex::Real rho,
  const amrex::Real T,
  const amrex::Real y[],
  amrex::Real wdot[])
{
  amrex::Real c[13]; // temporary storage

  // See Eq 8 with an extra 1e6 so c goes to SI
  for (int i = 0; i < 13; i++) {
    c[i] = 1e6 * rho * y[i] * imw(i);
  }

  // call productionRate
  productionRate(wdot, c, T);

  // convert to chemkin units
  for (int id = 0; id < 13; ++id) {
    wdot[id] *= 1.0e-6;
  }
}

// Returns the molar production rate of species
// Given rho, T, and mole fractions
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKWXR(
  const amrex::Real rho,
  const amrex::Real T,
  const amrex::Real x[],
  amrex::Real wdot[])
{
  amrex::Real c[13];  // temporary storage
  amrex::Real XW = 0; // See Eq 4, 11 in CK Manual
  amrex::Real ROW;
  // Compute mean molecular wt first
  XW += x[0] * 2.0160000000000000e+00;  // H2
  XW += x[1] * 1.0080000000000000e+00;  // H
  XW += x[2] * 1.5999000000000001e+01;  // O
  XW += x[3] * 3.1998000000000001e+01;  // O2
  XW += x[4] * 1.7007000000000001e+01;  // OH
  XW += x[5] * 1.8015000000000001e+01;  // H2O
  XW += x[6] * 3.3006000000000000e+01;  // HO2
  XW += x[7] * 1.5035000000000000e+01;  // CH3
  XW += x[8] * 1.6042999999999999e+01;  // CH4
  XW += x[9] * 2.8009999999999998e+01;  // CO
  XW += x[10] * 4.4009000000000000e+01; // CO2
  XW += x[11] * 3.0026000000000000e+01; // CH2O
  XW += x[12] * 2.8013999999999999e+01; // N2
  // Extra 1e6 factor to take c to SI
  ROW = 1e6 * rho / XW;

  // Compute conversion, see Eq 11
  for (int id = 0; id < 13; ++id) {
    c[id] = x[id] * ROW;
  }

  // convert to chemkin units
  productionRate(wdot, c, T);

  // convert to chemkin units
  for (int id = 0; id < 13; ++id) {
    wdot[id] *= 1.0e-6;
  }
}

//  species unit charge number
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCHRG(int kcharge[])
{
  kcharge[0] = 0;  // H2
  kcharge[1] = 0;  // H
  kcharge[2] = 0;  // O
  kcharge[3] = 0;  // O2
  kcharge[4] = 0;  // OH
  kcharge[5] = 0;  // H2O
  kcharge[6] = 0;  // HO2
  kcharge[7] = 0;  // CH3
  kcharge[8] = 0;  // CH4
  kcharge[9] = 0;  // CO
  kcharge[10] = 0; // CO2
  kcharge[11] = 0; // CH2O
  kcharge[12] = 0; // N2
}

//  species charge per unit mass
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCHRGMASS(amrex::Real zk[])
{

  int kchrg[13];
  CKCHRG(kchrg);

  for (int id = 0; id < 13; ++id) {
    zk[id] = 6.02214076e+23 * 1.60217663e-19 * kchrg[id] * imw(id);
  }
}

// the CSR pattern (base 0) of aJacobian_csr: rows dwdot[k]/dt then dTdot,
// columns d/d[k] then d/dT
struct JacobianCSR
{
  static constexpr int n = 14;
  static constexpr int nnz = 196;
  AMREX_GPU_HOST_DEVICE static const int* row_ptr() noexcept
  {
    static constexpr int a[15] = {0,   14,  28,  42,  56,  70,  84, 98,
                                  112, 126, 140, 154, 168, 182, 196};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* col_idx() noexcept
  {
    static constexpr int a[196] = {
      0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,
      7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13,
      0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,
      7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13,
      0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,
      7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13,
      0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,
      7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13,
      0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,
      7, 8, 9, 10, 11, 12, 13};
    return a;
  }
};

// the CSR pattern (base 0) of aJacobian_precond_csr: rows dwdot[k]/dt then
// dTdot, columns d/d[k] then d/dT
struct JacobianPrecondCSR
{
  static constexpr int n = 14;
  static constexpr int nnz = 40;
  AMREX_GPU_HOST_DEVICE static const int* row_ptr() noexcept
  {
    static constexpr int a[15] = {0,  2,  4,  6,  8,  10, 12, 14,
                                  16, 18, 20, 22, 24, 26, 40};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* col_idx() noexcept
  {
    static constexpr int a[40] = {0,  13, 1,  13, 2,  13, 3,  13, 4,  13,
                                  5,  13, 6,  13, 7,  13, 8,  13, 9,  13,
                                  10, 13, 11, 13, 12, 13, 0,  1,  2,  3,
                                  4,  5,  6,  7,  8,  9,  10, 11, 12, 13};
    return a;
  }
};

// compute an approx to the reaction Jacobian
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
aJacobian_precond(
  amrex::Real* /*J*/,
  const amrex::Real* /*sc*/,
  const amrex::Real /*T*/,
  const int /*HP*/)
{

  // Analytical Jacobian with QSSA is only supported with symbolic
  // implementation. Re-build in ceptr with -qsj flag.
  amrex::Abort();
}

// aJacobian_precond, only the entries in aJacobian_precond_csr_pattern, in
// compressed sparse row (CSR) order
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
aJacobian_precond_csr(
  amrex::Real* /*Jv*/,
  const amrex::Real* /*sc*/,
  const amrex::Real /*T*/,
  const int /*HP*/)
{
  amrex::Abort("aJacobian_precond_csr is not available for this mechanism");
}

// the compressed sparse row (CSR) pattern of aJacobian_precond_csr
// (JacobianPrecondCSR), base 0: the values of row i are entries row_ptr[i] to
// row_ptr[i+1]-1 of aJacobian_precond_csr, and col_idx holds the column of
// each. Rows dwdot[k]/dt then dTdot, columns d/d[k] then d/dT; row_ptr has
// NUM_SPECIES+2 entries.
constexpr int NUM_PRECOND_JAC_ENTRIES = JacobianPrecondCSR::nnz;
inline void
aJacobian_precond_csr_pattern(int* row_ptr, int* col_idx)
{
  for (int i = 0; i <= JacobianPrecondCSR::n; ++i) {
    row_ptr[i] = JacobianPrecondCSR::row_ptr()[i];
  }
  for (int i = 0; i < JacobianPrecondCSR::nnz; ++i) {
    col_idx[i] = JacobianPrecondCSR::col_idx()[i];
  }
}

// compute an approx to the reaction Jacobian (for preconditioning)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
DWDOT_SIMPLIFIED(
  amrex::Real* J, const amrex::Real* sc, const amrex::Real* Tp, const int* HP)
{
  amrex::Real c[13];

  for (int k = 0; k < 13; k++) {
    c[k] = 1.e6 * sc[k];
  }

  aJacobian_precond(J, c, *Tp, *HP);

  // dwdot[k]/dT
  // dTdot/d[X]
  for (int k = 0; k < 13; k++) {
    J[182 + k] *= 1.e-6;
    J[k * 14 + 13] *= 1.e6;
  }
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
aJacobian(
  amrex::Real* AMREX_RESTRICT J,
  amrex::Real* AMREX_RESTRICT sc,
  amrex::Real T,
  const int consP)
{
#if defined(PELE_COMPILE_AJACOBIAN) || !defined(AMREX_USE_HIP)
  const amrex::Real invT = 1.0 / T;
  [[maybe_unused]] const amrex::Real logT = log(T);

  // reference concentration: P_atm / (RT) in inverse mol/m^3
  const amrex::Real refC = 101325 / 8.31446261815324 * invT;
  [[maybe_unused]] const amrex::Real refCinv = 1 / refC;
  amrex::Real g_RT[13];
  amrex::Real h_RT[13];
  amrex::Real g_RT_qss[4];
  [[maybe_unused]] amrex::Real h_RT_qss[4];
  amrex::Real sc_qss[4];
  amrex::Real kf_qss[41];
  amrex::Real T_pert1, pertT;
  amrex::Real wdot_pert1[13], wdot[13];

  // dwdot/dT by finite difference
  pertT = 1e-2;
  T_pert1 = T + pertT;

  const amrex::Real invT_pert1 = 1.0 / T_pert1;
  const amrex::Real logT_pert1 = log(T_pert1);
  productionRate_light(
    wdot_pert1, sc, g_RT, g_RT_qss, sc_qss, kf_qss, &J[0], &J[41], T_pert1,
    invT_pert1, logT_pert1);
  productionRate_light(
    wdot, sc, g_RT, g_RT_qss, sc_qss, kf_qss, &J[0], &J[41], T, invT, logT);

  // compute the species enthalpy
  speciesEnthalpy(h_RT, T);
  for (int i = 0; i < 196; i++) {
    J[i] = 0.0;
  }
  // Species terms
  const amrex::Real x2 = exp(-g_RT[1] + g_RT[5] + g_RT_qss[1] - g_RT_qss[3]);
  const amrex::Real x8 =
    sc[11] + sc[12] + sc[1] + sc[2] + sc[4] + sc[6] + sc[7] + 2 * sc[8];
  amrex::Real x12 = 2 * sc[0] + 2 * sc[10] + sc[3] + 1.5 * sc[9] + x8;
  const amrex::Real x13 = 6.0 * sc[5] + x12;
  amrex::Real x16 = -g_RT[11] - g_RT[1] + g_RT_qss[3];
  amrex::Real x17 = -3286.0235537469407 * invT - 4.82 * logT;
  amrex::Real x23 = log(
    exp(-4160.0 * invT) + 0.2813 * exp(-0.0097087378640776691 * T) +
    0.7187 * exp(-0.00077459333849728897 * T));
  amrex::Real x26 =
    -0.2909773028751787 * x23 +
    0.43429448190325176 * log(1.27e+20 * x13 * exp(x17) / kf_qss[2]) - 0.4;
  amrex::Real x32 =
    ((x26) * (x26)) / ((-0.55155399201712974 * x23 - 0.14 * x26 + 0.75) *
                       (-0.55155399201712974 * x23 - 0.14 * x26 + 0.75)) +
    1.0;
  amrex::Real x36 = exp(M_LN10 * (0.43429448190325176 * x23 / x32)) /
                    (1.0 + 1.27e+20 * x13 * exp(x17) / kf_qss[2]);
  amrex::Real x38 = refC * x36 * exp(x16 + x17);
  amrex::Real x41 = -kf_qss[10] * sc[2] - kf_qss[14] * sc[1] -
                    kf_qss[15] * sc[1] - kf_qss[16] * sc[1] -
                    kf_qss[23] * sc[4] - kf_qss[40] * sc[3] -
                    1.27e+20 * x13 * x38 + 10.0e-13;
  const amrex::Real x43 = (kf_qss[16] * sc[5] * x2 + 10.0e-13) / x41;
  amrex::Real x45 = g_RT[4] - g_RT[5];
  const amrex::Real x47 = exp(-g_RT[7] + g_RT_qss[1] - x45);
  amrex::Real x52 =
    -kf_qss[16] * sc[5] * x2 - kf_qss[18] * sc[4] - kf_qss[20] * sc[5] * x47 -
    kf_qss[28] * sc[12] - kf_qss[29] * sc[3] - kf_qss[30] * sc[3] -
    kf_qss[31] * sc[0] - kf_qss[32] * sc[5] - kf_qss[33] * sc[8] -
    kf_qss[34] * sc[9] - kf_qss[35] * sc[10] - kf_qss[36] * sc[10] -
    kf_qss[6] * sc[2] + 10.0e-13;
  amrex::Real x54 = kf_qss[16] * sc[1] + 10.0e-13;
  amrex::Real x55 = x54 / x52;
  amrex::Real x56 = -x43 * x55 + 1;
  amrex::Real x59 = exp(g_RT_qss[0] - g_RT_qss[1]);
  amrex::Real x64 = kf_qss[28] * sc[12] * x59 + kf_qss[32] * sc[5] * x59 +
                    kf_qss[34] * sc[9] * x59 + kf_qss[35] * sc[10] * x59 +
                    10.0e-13;
  const amrex::Real x66 = x64 / (x52 * x56);
  const amrex::Real x67 = g_RT[7] - g_RT[8];
  amrex::Real x69 = g_RT[11] - g_RT_qss[2];
  amrex::Real x78 =
    kf_qss[25] * exp(-g_RT[3] + g_RT[4] - g_RT_qss[0] + g_RT_qss[2]);
  const amrex::Real x82 = exp(g_RT[1] - g_RT[2] - g_RT_qss[0] + g_RT_qss[2]);
  amrex::Real x87 = g_RT[3] - g_RT[6];
  amrex::Real x90 = -717.0878352357413 * invT - 2.57 * logT;
  amrex::Real x92 = 1350000000000.0 * exp(x90);
  amrex::Real x95 = log(
    exp(-6570.0 * invT) + 0.2176 * exp(-0.0036900369003690036 * T) +
    0.7824 * exp(-0.00036297640653357529 * T));
  amrex::Real x97 = -0.2909773028751787 * x95 +
                    0.43429448190325176 * log(x13 * x92 / kf_qss[1]) - 0.4;
  amrex::Real x102 =
    ((x97) * (x97)) / ((-0.55155399201712974 * x95 - 0.14 * x97 + 0.75) *
                       (-0.55155399201712974 * x95 - 0.14 * x97 + 0.75)) +
    1.0;
  amrex::Real x106 = exp(M_LN10 * (0.43429448190325176 * x95 / x102)) /
                     (1.0 + x13 * x92 / kf_qss[1]);
  amrex::Real x111 = g_RT[2] - g_RT[4];
  amrex::Real x115 = -g_RT[0] + g_RT[11] + g_RT[1] - g_RT_qss[2];
  amrex::Real x117 = -kf_qss[11] * sc[6] * exp(-x69 - x87) -
                     kf_qss[12] * sc[1] - kf_qss[13] * sc[0] * exp(-x115) -
                     kf_qss[21] * sc[4] - kf_qss[22] * sc[5] * exp(-x45 - x69) -
                     kf_qss[37] * sc[7] - kf_qss[38] * sc[8] * exp(-x67 - x69) -
                     kf_qss[39] * sc[3] - kf_qss[3] * sc[5] - kf_qss[4] * x12 -
                     kf_qss[5] * sc[1] * x82 - kf_qss[7] * sc[2] -
                     kf_qss[8] * sc[2] - kf_qss[9] * sc[4] * exp(-x111 - x69) -
                     sc[1] * x106 * x13 * x92 - sc[4] * x78 + 10.0e-13;
  const amrex::Real x122 =
    (kf_qss[25] * sc[3] + kf_qss[5] * sc[2] + 10.0e-13) / x117;
  amrex::Real x124 = 0.43429448190325176 / x13;
  amrex::Real x126 = x124 * ((x97) * (x97)) /
                     ((-0.55155399201712974 * x95 - 0.14 * x97 + 0.75) *
                      (-0.55155399201712974 * x95 - 0.14 * x97 + 0.75) *
                      (-0.55155399201712974 * x95 - 0.14 * x97 + 0.75));
  x97 = x124 * x97 /
        ((-0.55155399201712974 * x95 - 0.14 * x97 + 0.75) *
         (-0.55155399201712974 * x95 - 0.14 * x97 + 0.75));
  amrex::Real x130 = sc[1] * x106 * x13 * x92 * x95 / ((x102) * (x102));
  amrex::Real x133 = exp(M_LN10 * (0.43429448190325176 * x95 / x102)) * x13 /
                     (kf_qss[1] * ((1.0 + x13 * x92 / kf_qss[1]) *
                                   (1.0 + x13 * x92 / kf_qss[1])));
  amrex::Real x136 =
    sc[1] * x133 * exp(-1434.1756704714826 * invT - 5.14 * logT);
  amrex::Real x137 = -2 * kf_qss[4] -
                     2700000000000.0 * sc[1] * x106 * exp(x90) +
                     x130 * (0.56 * x126 + 4.0 * x97) + 3.645e+24 * x136;
  amrex::Real x138 = -kf_qss[13] * exp(-x115) + x137;
  amrex::Real x142 = -618.9600262034819 * invT - 3.14 * logT;
  amrex::Real x144 = 3200000000000000.0 * exp(x142);
  amrex::Real x147 = log(
    exp(-5590.0 * invT) + 0.32 * exp(-0.01282051282051282 * T) +
    0.68 * exp(-0.00050125313283208019 * T));
  amrex::Real x150 = -0.2909773028751787 * x147 +
                     0.43429448190325176 * log(x13 * x144 / kf_qss[0]) - 0.4;
  amrex::Real x155 =
    ((x150) * (x150)) / ((-0.55155399201712974 * x147 - 0.14 * x150 + 0.75) *
                         (-0.55155399201712974 * x147 - 0.14 * x150 + 0.75)) +
    1.0;
  amrex::Real x158 = exp(M_LN10 * (0.43429448190325176 * x147 / x155)) /
                     (1.0 + x13 * x144 / kf_qss[0]);
  amrex::Real x164 = -kf_qss[17] * sc[4] -
                     kf_qss[19] * sc[5] * exp(-g_RT[7] + g_RT_qss[0] - x45) -
                     kf_qss[24] * sc[6] - kf_qss[25] * sc[3] -
                     kf_qss[26] * sc[0] - kf_qss[27] * sc[8] -
                     kf_qss[28] * sc[12] * x59 - kf_qss[32] * sc[5] * x59 -
                     kf_qss[34] * sc[9] * x59 - kf_qss[35] * sc[10] * x59 -
                     kf_qss[5] * sc[2] - sc[1] * x13 * x144 * x158 + 10.0e-13;
  amrex::Real x166 = kf_qss[5] * sc[1] * x82 + sc[4] * x78 + 10.0e-13;
  amrex::Real x167 = x166 / x164;
  amrex::Real x168 = x167 *
                     (kf_qss[25] * sc[3] + kf_qss[5] * sc[2] + 10.0e-13) /
                     ((x117) * (x117));
  amrex::Real x170 = x124 * ((x150) * (x150)) /
                     ((-0.55155399201712974 * x147 - 0.14 * x150 + 0.75) *
                      (-0.55155399201712974 * x147 - 0.14 * x150 + 0.75) *
                      (-0.55155399201712974 * x147 - 0.14 * x150 + 0.75));
  x150 = x124 * x150 /
         ((-0.55155399201712974 * x147 - 0.14 * x150 + 0.75) *
          (-0.55155399201712974 * x147 - 0.14 * x150 + 0.75));
  amrex::Real x174 = sc[1] * x13 * x144 * x147 * x158 / ((x155) * (x155));
  amrex::Real x177 = exp(M_LN10 * (0.43429448190325176 * x147 / x155)) * x13 /
                     (kf_qss[0] * ((1.0 + x13 * x144 / kf_qss[0]) *
                                   (1.0 + x13 * x144 / kf_qss[0])));
  amrex::Real x181 =
    sc[1] * x177 * exp(-1237.9200524069638 * invT - 6.28 * logT);
  amrex::Real x182 = -6400000000000000.0 * sc[1] * x158 * exp(x142) +
                     x174 * (4.0 * x150 + 0.56 * x170) + 2.048e+31 * x181;
  amrex::Real x186 = x122 * x166 / ((x164) * (x164));
  amrex::Real x187 = kf_qss[28] * sc[12] + kf_qss[32] * sc[5] +
                     kf_qss[34] * sc[9] + kf_qss[35] * sc[10] + 10.0e-13;
  amrex::Real x189 = x187 * x66 / ((x164) * (x164));
  amrex::Real x192 = x187 / (x164 * x56);
  amrex::Real x194 = x192 * x64 / ((x52) * (x52));
  amrex::Real x196 = x124 * ((x26) * (x26)) /
                     ((-0.55155399201712974 * x23 - 0.14 * x26 + 0.75) *
                      (-0.55155399201712974 * x23 - 0.14 * x26 + 0.75) *
                      (-0.55155399201712974 * x23 - 0.14 * x26 + 0.75));
  x26 = x124 * x26 /
        ((-0.55155399201712974 * x23 - 0.14 * x26 + 0.75) *
         (-0.55155399201712974 * x23 - 0.14 * x26 + 0.75));
  amrex::Real x200 = 1.27e+20 * x13 * x23 * x38 / ((x32) * (x32));
  amrex::Real x201 =
    exp(M_LN10 * (0.43429448190325176 * x23 / x32)) /
    (kf_qss[2] * ((1.0 + 1.27e+20 * x13 * exp(x17) / kf_qss[2]) *
                  (1.0 + 1.27e+20 * x13 * exp(x17) / kf_qss[2])));
  const amrex::Real x203 = refC * x13;
  amrex::Real x204 = x203 * exp(-6572.0471074938814 * invT - 9.64 * logT + x16);
  amrex::Real x206 = x200 * (0.56 * x196 + 4.0 * x26) +
                     3.2258e+40 * x201 * x204 - 2.54e+20 * x38;
  amrex::Real x208 = (kf_qss[16] * sc[5] * x2 + 10.0e-13) / ((x41) * (x41));
  amrex::Real x209 = x208 * x55;
  amrex::Real x212 = x43 * x54 / ((x52) * (x52));
  amrex::Real x216 = x187 * x64 / (x164 * x52 * ((x56) * (x56)));
  const amrex::Real x219 = exp(g_RT[11] - g_RT_qss[3] - x111);
  const amrex::Real x222 = exp(g_RT[11] - g_RT_qss[3] - x45);
  amrex::Real x226 = kf_qss[40] * exp(g_RT[11] - g_RT_qss[3] - x87);
  const amrex::Real x229 = exp(g_RT[0] + g_RT[11] - g_RT[1] - g_RT_qss[3]);
  amrex::Real x232 = sc[11] * sc[1];
  amrex::Real x233 = 1.27e+20 * x13 * x36 * exp(x17);
  const amrex::Real x237 = exp(-g_RT[1] + g_RT[4] + g_RT[7] - g_RT_qss[3]);
  amrex::Real x240 =
    kf_qss[10] * sc[11] * sc[4] * x219 + kf_qss[14] * sc[0] * sc[11] * x229 +
    kf_qss[15] * sc[4] * sc[7] * x237 + kf_qss[23] * sc[11] * sc[5] * x222 +
    sc[11] * sc[6] * x226 + x232 * x233 + 10.0e-13;
  const amrex::Real x241 = x240 / x41;
  const amrex::Real x244 = exp(-g_RT[3] + g_RT[5] + g_RT[9] - g_RT_qss[1]);
  const amrex::Real x247 = exp(g_RT[0] - g_RT[2] + g_RT[9] - g_RT_qss[1]);
  const amrex::Real x251 = -2.0 * g_RT[7] + g_RT[8];
  const amrex::Real x255 = exp(g_RT[11] + g_RT[1] - g_RT[4] - g_RT_qss[1]);
  const amrex::Real x260 = refCinv * sc[1] * sc[9];
  const amrex::Real x261 =
    exp(g_RT[1] - g_RT[3] + g_RT[4] + g_RT[9] - g_RT_qss[1]);
  const amrex::Real x264 = exp(-g_RT[10] + g_RT[11] + g_RT[9] - g_RT_qss[1]);
  const amrex::Real x269 = exp(-g_RT[0] + g_RT[1] + g_RT[7] - g_RT_qss[1]);
  amrex::Real x272 =
    kf_qss[18] * sc[11] * sc[1] * x255 + kf_qss[20] * sc[4] * sc[7] +
    kf_qss[29] * sc[4] * x260 * x261 + kf_qss[30] * sc[5] * sc[9] * x244 +
    kf_qss[31] * sc[1] * sc[7] * x269 +
    kf_qss[33] * ((sc[7]) * (sc[7])) * exp(-g_RT_qss[1] - x251) +
    kf_qss[36] * sc[11] * sc[9] * x264 + kf_qss[6] * sc[0] * sc[9] * x247 +
    10.0e-13;
  amrex::Real x273 = x241 * x55 - x272 / x52;
  amrex::Real x278 = exp(g_RT[1] + g_RT[9] - g_RT_qss[2]);
  amrex::Real x280 = -g_RT[9] + g_RT_qss[2];
  amrex::Real x282 = kf_qss[39] * exp(-x280 - x87);
  const amrex::Real x285 = refC * sc[11];
  amrex::Real x287 = x106 * exp(g_RT[11] - g_RT[1] - g_RT_qss[2] + x90);
  const amrex::Real x294 = exp(g_RT[10] + g_RT[1] - g_RT[2] - g_RT_qss[2]);
  const amrex::Real x297 = exp(-x280 - x67);
  const amrex::Real x300 = exp(-x280 - x45);
  const amrex::Real x303 = exp(-x111 - x280);
  const amrex::Real x306 = exp(g_RT[0] - g_RT[1] - x280);
  amrex::Real x310 =
    kf_qss[11] * sc[11] * sc[3] + kf_qss[12] * sc[0] * sc[9] * x306 +
    kf_qss[13] * sc[11] * sc[1] + kf_qss[21] * sc[5] * sc[9] * x300 +
    kf_qss[22] * sc[11] * sc[4] + kf_qss[37] * sc[8] * sc[9] * x297 +
    kf_qss[38] * sc[11] * sc[7] + kf_qss[3] * sc[5] * x260 * x278 +
    kf_qss[4] * x12 * x260 * x278 + kf_qss[7] * sc[4] * sc[9] * x303 +
    kf_qss[8] * sc[10] * sc[1] * x294 + kf_qss[9] * sc[11] * sc[2] +
    sc[6] * sc[9] * x282 + 1350000000000.0 * x13 * x285 * x287 + 10.0e-13;
  const amrex::Real x311 = x310 / x117;
  const amrex::Real x313 = exp(g_RT[11] + g_RT[1] - g_RT[4] - g_RT_qss[0]);
  const amrex::Real x316 = -g_RT[1] + g_RT[7] - g_RT_qss[0];
  amrex::Real x319 = refC * sc[7] * exp(x142 + x316);
  const amrex::Real x324 = exp(g_RT[11] + g_RT[4] - g_RT[6] - g_RT_qss[0]);
  amrex::Real x330 =
    kf_qss[26] * exp(-g_RT[0] + g_RT[1] + g_RT[7] - g_RT_qss[0]);
  amrex::Real x333 =
    kf_qss[17] * sc[11] * sc[1] * x313 + kf_qss[19] * sc[4] * sc[7] +
    kf_qss[24] * sc[11] * sc[4] * x324 +
    kf_qss[27] * ((sc[7]) * (sc[7])) * exp(-g_RT_qss[0] - x251) +
    sc[1] * sc[7] * x330 + 3200000000000000.0 * x13 * x158 * x319 + 10.0e-13;
  amrex::Real x336 = (x167 * x311 - x192 * x273 - x333 / x164) /
                     ((-x122 * x167 + 1 - x187 * x66 / x164) *
                      (-x122 * x167 + 1 - x187 * x66 / x164));
  const amrex::Real x337 =
    x336 *
    (-kf_qss[31] * x194 + x138 * x168 + x186 * (-kf_qss[26] + x182) +
     x189 * (-kf_qss[26] + x182) + x216 * (-kf_qss[31] * x212 + x206 * x209));
  amrex::Real x338 = x333 / ((x164) * (x164));
  x102 = 1350000000000.0 * x13 * x285 * x287 * x95 / ((x102) * (x102));
  amrex::Real x340 = x285 * exp(
                              g_RT[11] - g_RT[1] - g_RT_qss[2] -
                              1434.1756704714826 * invT - 5.14 * logT);
  amrex::Real x342 = 2 * kf_qss[4] * x260 * x278 -
                     x102 * (0.56 * x126 + 4.0 * x97) -
                     3.645e+24 * x133 * x340 + 2700000000000.0 * x285 * x287;
  x310 = x310 / ((x117) * (x117));
  x166 = x166 * x311 / ((x164) * (x164));
  amrex::Real x348 = x187 * x273 / (((x164) * (x164)) * x56);
  x155 = 3200000000000000.0 * x13 * x147 * x158 * x319 / ((x155) * (x155));
  amrex::Real x350 =
    refC * sc[7] * exp(-1237.9200524069638 * invT - 6.28 * logT + x316);
  amrex::Real x353 =
    -(-x155 * (4.0 * x150 + 0.56 * x170) + 6400000000000000.0 * x158 * x319 -
      2.048e+31 * x177 * x350) /
    x164;
  x272 = x272 / ((x52) * (x52));
  x32 = x23 * x232 * x233 / ((x32) * (x32));
  amrex::Real x358 = x13 * x232 * exp(-6572.0471074938814 * invT - 9.64 * logT);
  amrex::Real x362 = -3.2258e+40 * x201 * x358 +
                     2.54e+20 * x232 * x36 * exp(x17) -
                     x32 * (0.56 * x196 + 4.0 * x26);
  x240 = x240 / ((x41) * (x41));
  amrex::Real x367 = x241 * x54 / ((x52) * (x52));
  amrex::Real x368 = -kf_qss[31] * x272 + kf_qss[31] * x367 -
                     kf_qss[6] * sc[9] * x247 / x52 - x206 * x240 * x55 +
                     x55 * (kf_qss[14] * sc[11] * x229 + x362) / x41;
  amrex::Real x369 = x187 * x273 / (x164 * ((x56) * (x56)));
  amrex::Real x370 = (1.0 / ((-x122 * x167 + 1 - x187 * x66 / x164)));
  const amrex::Real x371 =
    x370 * (-x138 * x167 * x310 - x166 * (-kf_qss[26] + x182) - x192 * x368 +
            x338 * (-kf_qss[26] + x182) + x348 * (-kf_qss[26] + x182) + x353 +
            x369 * (-kf_qss[31] * x212 + x206 * x209) +
            x167 * (kf_qss[12] * sc[9] * x306 + x342) / x117);
  amrex::Real x374 =
    -sc[1] * x144 * x158 + x174 * (2.0 * x150 + 0.28 * x170) + 1.024e+31 * x181;
  x144 = -x13 * x144 * x158 + x374;
  amrex::Real x378 =
    -kf_qss[4] - sc[1] * x106 * x92 +
    1.8225e+24 * sc[1] * x133 * exp(-1434.1756704714826 * invT - 5.14 * logT) +
    x130 * (0.28 * x126 + 2.0 * x97);
  x92 = -kf_qss[12] - kf_qss[5] * x82 - x106 * x13 * x92 + x378;
  amrex::Real x383 = x200 * (0.28 * x196 + 2.0 * x26) +
                     1.6129e+40 * x201 * x204 - 1.27e+20 * x38;
  amrex::Real x384 = -kf_qss[14] - kf_qss[15] - kf_qss[16] + x383;
  amrex::Real x385 = -kf_qss[16] * x43 / x52 + x209 * x384;
  const amrex::Real x386 =
    x336 * (-kf_qss[5] * x122 * x82 / x164 + x144 * x186 + x144 * x189 +
            x168 * x92 + x216 * x385);
  amrex::Real x387 = -x155 * (2.0 * x150 + 0.28 * x170) +
                     3200000000000000.0 * x158 * x319 - 1.024e+31 * x177 * x350;
  amrex::Real x392 = kf_qss[4] * x260 * x278 -
                     x102 * (0.28 * x126 + 2.0 * x97) -
                     1.8225e+24 * x133 * x340 + 1350000000000.0 * x285 * x287;
  amrex::Real x393 =
    (kf_qss[13] * sc[11] + kf_qss[3] * refCinv * sc[5] * sc[9] * x278 +
     kf_qss[4] * refCinv * sc[9] * x12 * x278 + kf_qss[8] * sc[10] * x294 +
     x392) /
    x117;
  amrex::Real x396 = -1.6129e+40 * x201 * x358 +
                     1.27e+20 * x232 * x36 * exp(x17) -
                     x32 * (0.28 * x196 + 2.0 * x26);
  const amrex::Real x399 =
    (kf_qss[16] * x241 / x52 - x240 * x384 * x55 -
     (kf_qss[18] * sc[11] * x255 + kf_qss[29] * refCinv * sc[4] * sc[9] * x261 +
      kf_qss[31] * sc[7] * x269) /
       x52 +
     x55 * (sc[11] * x233 + x396) / x41) /
    x56;
  x144 = x370 * (kf_qss[5] * x311 * x82 / x164 - x144 * x166 + x144 * x338 +
                 x144 * x348 - x167 * x310 * x92 + x167 * x393 + x369 * x385 -
                 x187 * x399 / x164 -
                 (kf_qss[17] * sc[11] * x313 + sc[7] * x330 + x387) / x164);
  amrex::Real x402 = -kf_qss[7] - kf_qss[8] + x378;
  amrex::Real x405 = -kf_qss[6] * x212 + x209 * (-kf_qss[10] + x383);
  const amrex::Real x406 = x336 * (-kf_qss[5] * x167 / x117 - kf_qss[6] * x194 +
                                   x168 * x402 + x186 * (-kf_qss[5] + x374) +
                                   x189 * (-kf_qss[5] + x374) + x216 * x405);
  amrex::Real x413 = -kf_qss[6] * x272 + kf_qss[6] * x367 -
                     x240 * x55 * (-kf_qss[10] + x383) + x396 * x55 / x41;
  const amrex::Real x414 =
    x370 *
    (-x166 * (-kf_qss[5] + x374) - x167 * x310 * x402 - x192 * x413 +
     x338 * (-kf_qss[5] + x374) + x348 * (-kf_qss[5] + x374) + x369 * x405 -
     x387 / x164 + x167 * (kf_qss[9] * sc[11] + x392) / x117);
  amrex::Real x417 = -kf_qss[29] - kf_qss[30];
  amrex::Real x419 = x209 * (-kf_qss[40] + x383) + x212 * x417;
  const amrex::Real x420 =
    x336 * (-kf_qss[25] * x167 / x117 + x168 * (-kf_qss[39] + x378) +
            x186 * (-kf_qss[25] + x374) + x189 * (-kf_qss[25] + x374) +
            x194 * x417 + x216 * x419);
  amrex::Real x424 = -x240 * x55 * (-kf_qss[40] + x383) + x272 * x417 -
                     x367 * x417 + x396 * x55 / x41;
  const amrex::Real x425 =
    x370 *
    (-x166 * (-kf_qss[25] + x374) - x167 * x310 * (-kf_qss[39] + x378) -
     x192 * x424 + x338 * (-kf_qss[25] + x374) + x348 * (-kf_qss[25] + x374) +
     x369 * x419 - x387 / x164 + x167 * (kf_qss[11] * sc[11] + x392) / x117);
  amrex::Real x428 = -kf_qss[21] - kf_qss[9] * exp(-x111 - x69) + x378 - x78;
  amrex::Real x430 = -kf_qss[18] * x212 + x209 * (-kf_qss[23] + x383);
  const amrex::Real x431 = x336 * (-kf_qss[18] * x194 - x122 * x78 / x164 +
                                   x168 * x428 + x186 * (-kf_qss[17] + x374) +
                                   x189 * (-kf_qss[17] + x374) + x216 * x430);
  amrex::Real x436 =
    -kf_qss[18] * x272 + kf_qss[18] * x367 - x240 * x55 * (-kf_qss[23] + x383) -
    (kf_qss[20] * sc[7] + kf_qss[29] * x260 * x261) / x52 +
    x55 * (kf_qss[10] * sc[11] * x219 + kf_qss[15] * sc[7] * x237 + x396) / x41;
  x78 = x370 *
        (-x166 * (-kf_qss[17] + x374) - x167 * x310 * x428 - x192 * x436 +
         x338 * (-kf_qss[17] + x374) + x348 * (-kf_qss[17] + x374) +
         x369 * x430 + x311 * x78 / x164 -
         (kf_qss[19] * sc[7] + kf_qss[24] * sc[11] * x324 + x387) / x164 +
         x167 * (kf_qss[22] * sc[11] + kf_qss[7] * sc[9] * x303 + x392) / x117);
  x181 = -kf_qss[19] * exp(-g_RT[7] + g_RT_qss[0] - x45) - kf_qss[32] * x59 -
         1.92e+16 * sc[1] * x158 * exp(x142) +
         x174 * (12.0 * x150 + 1.68 * x170) + 6.144e+31 * x181;
  amrex::Real x444 = -kf_qss[22] * exp(-x45 - x69) - kf_qss[3] -
                     8100000000000.0 * sc[1] * x106 * exp(x90) +
                     x130 * (1.68 * x126 + 12.0 * x97) + 1.0935e+25 * x136;
  amrex::Real x450 = -7.62e+20 * refC * x36 * exp(x16 + x17) +
                     x200 * (1.68 * x196 + 12.0 * x26) +
                     9.6774e+40 * x201 * x204;
  amrex::Real x451 = -kf_qss[16] * x2 - kf_qss[20] * x47 - kf_qss[32];
  amrex::Real x452 = -kf_qss[16] * x2 * x55 / x41 + x209 * x450 + x212 * x451;
  const amrex::Real x453 =
    x336 *
    (-kf_qss[32] * x192 * x59 / x52 - kf_qss[32] * x66 / x164 + x168 * x444 +
     x181 * x186 + x181 * x189 + x194 * x451 + x216 * x452);
  amrex::Real x454 =
    (kf_qss[21] * sc[9] * x300 + kf_qss[3] * x260 * x278 -
     x102 * (1.68 * x126 + 12.0 * x97) - 1.0935e+25 * x133 * x340 +
     8100000000000.0 * x285 * x287) /
    x117;
  amrex::Real x458 =
    (kf_qss[23] * sc[11] * x222 - 9.6774e+40 * x201 * x358 +
     7.62e+20 * x232 * x36 * exp(x17) - x32 * (1.68 * x196 + 12.0 * x26)) /
    x41;
  amrex::Real x460 = -kf_qss[30] * sc[9] * x244 / x52 - x240 * x450 * x55 +
                     x272 * x451 - x367 * x451 + x458 * x55;
  x181 = x370 *
         (-kf_qss[32] * x273 / (x164 * x56) - x166 * x181 - x167 * x310 * x444 +
          x167 * x454 + x181 * x338 + x181 * x348 - x192 * x460 + x369 * x452 -
          (-x155 * (12.0 * x150 + 1.68 * x170) + 1.92e+16 * x158 * x319 -
           6.144e+31 * x177 * x350) /
            x164);
  amrex::Real x463 = -kf_qss[11] * exp(-x69 - x87) + x378;
  amrex::Real x464 =
    x187 * x208 * x383 * x54 * x64 / (x164 * ((x52) * (x52)) * ((x56) * (x56)));
  const amrex::Real x465 = x336 * (x168 * x463 + x186 * (-kf_qss[24] + x374) +
                                   x189 * (-kf_qss[24] + x374) + x464);
  amrex::Real x472 = -x240 * x383 * x55;
  const amrex::Real x473 = (x472 + x55 * (sc[11] * x226 + x396) / x41) / x56;
  const amrex::Real x474 =
    x370 *
    (-x166 * (-kf_qss[24] + x374) - x167 * x310 * x463 + x209 * x369 * x383 +
     x338 * (-kf_qss[24] + x374) + x348 * (-kf_qss[24] + x374) -
     x187 * x473 / x164 - x387 / x164 + x167 * (sc[9] * x282 + x392) / x117);
  const amrex::Real x477 =
    x336 * (x168 * (-kf_qss[37] + x378) + x186 * x374 + x189 * x374 + x464);
  const amrex::Real x482 =
    (x472 -
     (kf_qss[20] * sc[4] + kf_qss[31] * sc[1] * x269 +
      2.0 * kf_qss[33] * ((sc[7])) * exp(-g_RT_qss[1] - x251)) /
       x52 +
     x55 * (kf_qss[15] * sc[4] * x237 + x396) / x41) /
    x56;
  x330 =
    x370 *
    (-x166 * x374 - x167 * x310 * (-kf_qss[37] + x378) + x209 * x369 * x383 +
     x338 * x374 + x348 * x374 - x187 * x482 / x164 -
     (kf_qss[19] * sc[4] +
      2.0 * kf_qss[27] * ((sc[7])) * exp(-g_RT_qss[0] - x251) + sc[1] * x330 +
      3200000000000000.0 * x158 * x203 * exp(x142 + x316) + x387) /
       x164 +
     x167 * (kf_qss[38] * sc[11] + x392) / x117);
  amrex::Real x486 = -kf_qss[38] * exp(-x67 - x69) + x137;
  const amrex::Real x488 =
    x336 *
    (-kf_qss[33] * x194 + x168 * x486 + x186 * (-kf_qss[27] + x182) +
     x189 * (-kf_qss[27] + x182) + x216 * (-kf_qss[33] * x212 + x206 * x209));
  amrex::Real x492 = -x206 * x240 * x55 + x362 * x55 / x41;
  const amrex::Real x494 =
    x370 * (-x166 * (-kf_qss[27] + x182) - x167 * x310 * x486 -
            x192 * (-kf_qss[33] * x272 + kf_qss[33] * x367 + x492) +
            x338 * (-kf_qss[27] + x182) + x348 * (-kf_qss[27] + x182) + x353 +
            x369 * (-kf_qss[33] * x212 + x206 * x209) +
            x167 * (kf_qss[37] * sc[9] * x297 + x342) / x117);
  x106 = -1.5 * kf_qss[4] - 2025000000000.0 * sc[1] * x106 * exp(x90) +
         x130 * (0.42 * x126 + 3.0 * x97) + 2.73375e+24 * x136;
  x38 = x200 * (0.42 * x196 + 3.0 * x26) + 2.41935e+40 * x201 * x204 -
        1.905e+20 * x38;
  x130 =
    -kf_qss[34] * x59 - 4800000000000000.0 * sc[1] * x158 * exp(x142) +
    1.536e+31 * sc[1] * x177 * exp(-1237.9200524069638 * invT - 6.28 * logT) +
    x174 * (3.0 * x150 + 0.42 * x170);
  x136 = x336 * (-kf_qss[34] * x192 * x59 / x52 - kf_qss[34] * x194 -
                 kf_qss[34] * x66 / x164 + x106 * x168 + x130 * x186 +
                 x130 * x189 + x216 * (-kf_qss[34] * x212 + x209 * x38));
  x126 =
    (kf_qss[12] * sc[0] * x306 + kf_qss[21] * sc[5] * x300 +
     kf_qss[37] * sc[8] * x297 + kf_qss[3] * refCinv * sc[1] * sc[5] * x278 +
     1.5 * kf_qss[4] * refCinv * sc[1] * sc[9] * x278 +
     kf_qss[4] * refCinv * sc[1] * x12 * x278 + kf_qss[7] * sc[4] * x303 +
     sc[6] * x282 - x102 * (0.42 * x126 + 3.0 * x97) -
     2.73375e+24 * x133 * x340 + 2025000000000.0 * x285 * x287) /
    x117;
  x36 = (-2.41935e+40 * x201 * x358 + 1.905e+20 * x232 * x36 * exp(x17) -
         x32 * (0.42 * x196 + 3.0 * x26)) /
        x41;
  x97 =
    -kf_qss[34] * x272 + kf_qss[34] * x367 - x240 * x38 * x55 + x36 * x55 -
    (kf_qss[29] * refCinv * sc[1] * sc[4] * x261 + kf_qss[30] * sc[5] * x244 +
     kf_qss[36] * sc[11] * x264 + kf_qss[6] * sc[0] * x247) /
      x52;
  x133 = x370 * (-kf_qss[34] * x273 / (x164 * x56) - x106 * x167 * x310 +
                 x126 * x167 - x130 * x166 + x130 * x338 + x130 * x348 -
                 x192 * x97 + x369 * (-kf_qss[34] * x212 + x209 * x38) -
                 (-x155 * (3.0 * x150 + 0.42 * x170) +
                  4800000000000000.0 * x158 * x319 - 1.536e+31 * x177 * x350) /
                   x164);
  x142 = -kf_qss[35] * x59 + x182;
  x158 = (-kf_qss[35] - kf_qss[36]) / ((x52) * (x52));
  x170 = x336 * (-kf_qss[35] * x192 * x59 / x52 - kf_qss[35] * x66 / x164 +
                 x137 * x168 + x142 * x186 + x142 * x189 + x158 * x192 * x64 +
                 x216 * (x158 * x43 * x54 + x206 * x209));
  x150 =
    x370 *
    (-kf_qss[35] * x273 / (x164 * x56) - x137 * x167 * x310 - x142 * x166 +
     x142 * x338 + x142 * x348 -
     x192 * (-x158 * x241 * x54 + x272 * (-kf_qss[35] - kf_qss[36]) + x492) +
     x353 + x369 * (x158 * x43 * x54 + x206 * x209) +
     x167 * (kf_qss[8] * sc[1] * x294 + x342) / x117);
  x174 = x336 * (x168 * x378 + x186 * x374 + x189 * x374 + x464);
  x177 = (kf_qss[11] * sc[3] + kf_qss[13] * sc[1] + kf_qss[22] * sc[4] +
          kf_qss[38] * sc[7] + kf_qss[9] * sc[2] +
          1350000000000.0 * x203 * x287 + x392) /
         x117;
  x182 = (kf_qss[10] * sc[4] * x219 + kf_qss[14] * sc[0] * x229 +
          kf_qss[23] * sc[5] * x222 + sc[1] * x233 + sc[6] * x226 + x396) /
         x41;
  x196 = (x182 * x55 + x472 -
          (kf_qss[18] * sc[1] * x255 + kf_qss[36] * sc[9] * x264) / x52) /
         x56;
  x187 =
    x370 *
    (-x166 * x374 + x167 * x177 - x167 * x310 * x378 + x209 * x369 * x383 +
     x338 * x374 + x348 * x374 - x187 * x196 / x164 -
     (kf_qss[17] * sc[1] * x313 + kf_qss[24] * sc[4] * x324 + x387) / x164);
  x26 = -kf_qss[28] * x59 + x374;
  x168 = x336 * (-kf_qss[28] * x192 * x59 / x52 - kf_qss[28] * x194 -
                 kf_qss[28] * x66 / x164 + x168 * x378 + x186 * x26 +
                 x189 * x26 + x216 * (-kf_qss[28] * x212 + x209 * x383));
  x186 =
    x370 *
    (-kf_qss[28] * x273 / (x164 * x56) - x166 * x26 - x167 * x310 * x378 -
     x192 * (-kf_qss[28] * x272 + kf_qss[28] * x367 + x396 * x55 / x41 + x472) +
     x26 * x338 + x26 * x348 + x369 * (-kf_qss[28] * x212 + x209 * x383) -
     x387 / x164 + x167 * x392 / x117);
  x189 = sc_qss[0] * x64 / ((x52) * (x52));
  x194 = (-kf_qss[31] * x189 + x368) / x56;
  x200 = (-sc_qss[0] * x64 / x52 + x273) / ((x56) * (x56));
  x201 = x200 * (-kf_qss[31] * x212 + x206 * x209);
  x204 = x200 * x385;
  x216 = (-kf_qss[6] * x189 + x413) / x56;
  x278 = x200 * x405;
  x287 = (x189 * x417 + x424) / x56;
  x319 = x200 * x419;
  x336 = (-kf_qss[18] * x189 + x436) / x56;
  x338 = x200 * x430;
  x102 = (-kf_qss[32] * sc_qss[0] * x59 / x52 + x189 * x451 + x460) / x56;
  x340 = x200 * x452;
  x166 = x200 * x209 * x383;
  x348 =
    (-kf_qss[33] * x189 - kf_qss[33] * x272 + kf_qss[33] * x367 + x492) / x56;
  x155 = x200 * (-kf_qss[33] * x212 + x206 * x209);
  x350 = (-kf_qss[34] * sc_qss[0] * x59 / x52 - kf_qss[34] * x189 + x97) / x56;
  x353 = x200 * (-kf_qss[34] * x212 + x209 * x38);
  x32 = (-kf_qss[35] * sc_qss[0] * x59 / x52 + sc_qss[0] * x158 * x64 -
         x158 * x241 * x54 + x272 * (-kf_qss[35] - kf_qss[36]) + x492) /
        x56;
  x54 = x200 * (x158 * x43 * x54 + x206 * x209);
  x55 = (-kf_qss[28] * sc_qss[0] * x59 / x52 - kf_qss[28] * x189 -
         kf_qss[28] * x272 + kf_qss[28] * x367 + x396 * x55 / x41 + x472) /
        x56;
  x59 = x200 * (-kf_qss[28] * x212 + x209 * x383);
  x209 = sc_qss[0] * (kf_qss[25] * sc[3] + kf_qss[5] * sc[2] + 10.0e-13) /
         ((x117) * (x117));
  x138 = x138 * x209 + x138 * x310 - (kf_qss[12] * sc[9] * x306 + x342) / x117;
  x212 = x209 * x92 + x310 * x92 - x393;
  x272 = -kf_qss[5] * sc_qss[0] / x117 + x209 * x402 + x310 * x402 -
         (kf_qss[9] * sc[11] + x392) / x117;
  x358 = -kf_qss[25] * sc_qss[0] / x117 + x209 * (-kf_qss[39] + x378) +
         x310 * (-kf_qss[39] + x378) - (kf_qss[11] * sc[11] + x392) / x117;
  x367 = x209 * x428 + x310 * x428 -
         (kf_qss[22] * sc[11] + kf_qss[7] * sc[9] * x303 + x392) / x117;
  x368 = x209 * x444 + x310 * x444 - x454;
  x282 = x209 * x463 + x310 * x463 - (sc[9] * x282 + x392) / x117;
  x369 = x209 * (-kf_qss[37] + x378) + x310 * (-kf_qss[37] + x378) -
         (kf_qss[38] * sc[11] + x392) / x117;
  x374 = x209 * x486 + x310 * x486 - (kf_qss[37] * sc[9] * x297 + x342) / x117;
  x92 = x106 * x209 + x106 * x310 - x126;
  x137 = x137 * x209 + x137 * x310 - (kf_qss[8] * sc[1] * x294 + x342) / x117;
  x342 = -x177 + x209 * x378 + x310 * x378;
  x117 = x209 * x378 + x310 * x378 - x392 / x117;
  x310 = sc_qss[1] * x206 * x208 + x206 * x240 -
         (kf_qss[14] * sc[11] * x229 + x362) / x41;
  x233 = sc_qss[1] * x208 * x384 + x240 * x384 - (sc[11] * x233 + x396) / x41;
  x378 = sc_qss[1] * x208 * (-kf_qss[10] + x383) + x240 * (-kf_qss[10] + x383) -
         x396 / x41;
  x384 = sc_qss[1] * x208 * (-kf_qss[40] + x383) + x240 * (-kf_qss[40] + x383) -
         x396 / x41;
  x385 = sc_qss[1] * x208 * (-kf_qss[23] + x383) + x240 * (-kf_qss[23] + x383) -
         (kf_qss[10] * sc[11] * x219 + kf_qss[15] * sc[7] * x237 + x396) / x41;
  x387 = -kf_qss[16] * sc_qss[1] * x2 / x41 + sc_qss[1] * x208 * x450 +
         x240 * x450 - x458;
  x383 = sc_qss[1] * x208 * x383 + x240 * x383;
  x226 = x383 - (sc[11] * x226 + x396) / x41;
  x392 = x383 - (kf_qss[15] * sc[4] * x237 + x396) / x41;
  x206 = sc_qss[1] * x206 * x208 + x206 * x240 - x362 / x41;
  x208 = sc_qss[1] * x208 * x38 + x240 * x38 - x36;
  x362 = -x182 + x383;
  x41 = x383 - x396 / x41;
  x115 = 23000.0 * exp(-1648.0439722084579 * invT + 1.05 * logT - x115);
  x240 = sc[0] * x115;
  x393 = -717.0878352357413 * invT - 2.57 * logT;
  x90 = 1238532.1100917431 * x13 *
        exp(-130.8370787096791 * invT - 0.48 * logT + x90);
  x396 = -0.2909773028751787 * x95 + 0.43429448190325176 * log(x90) - 0.4;
  x402 = -0.14 * x396 - 0.55155399201712974 * x95 + 0.75;
  x405 = exp(
    M_LN10 * (0.43429448190325176 * x95 /
              (((x396) * (x396)) / ((x402) * (x402)) + 1.0)));
  x413 = 1350000000000.0 * sc[1] * x13 * x405 * exp(x393) / (x90 + 1.0);
  x417 = 6000000.0 * sc[5] * x2;
  x419 = 80000000.0 * sc[1] * x82;
  x424 = exp(-8554.7320694790178 * invT - logT);
  x428 = 187000000000.0 * x12 * x424;
  x430 = 2244000000000.0 * sc[5] * x424;
  x436 = -1811.5903205955569 * invT + 0.454 * logT;
  x17 = 235185185185185.2 * x13 * exp(x17 - x436);
  x444 = -0.2909773028751787 * x23 + 0.43429448190325176 * log(x17) - 0.4;
  x450 = -0.55155399201712974 * x23 - 0.14 * x444 + 0.75;
  x451 = exp(
    M_LN10 * (0.43429448190325176 * x23 /
              (((x444) * (x444)) / ((x450) * (x450)) + 1.0)));
  x452 = x451 * exp(-5097.6138743424981 * invT - 4.366 * logT + x16 - x436) /
         (x17 + 1.0);
  x454 = 1.27e+20 * refC * x13 * x452;
  x458 = 39000000.0 * exp(-1781.3971485856309 * invT - x111 - x69);
  x460 = sc[4] * x458;
  x463 = 7600000.0 * sc[3] * exp(-201.28781339950632 * invT);
  x464 = 100000000.0 * exp(-20128.78133995063 * invT - x69 - x87);
  x472 = sc[6] * x464;
  x486 = 13200000.0 * exp(
                        -g_RT[3] + g_RT[4] - g_RT_qss[0] + g_RT_qss[2] -
                        754.82930024814868 * invT);
  x492 = sc[4] * x486;
  x106 = 18000000.0 * sc[3] * exp(-452.89758014888923 * invT);
  x38 = 25010000.0 * sc[5] * x47;
  x130 = 3430.0 * exp(224.93913147394832 * invT + 1.18 * logT - x45 - x69);
  x126 = sc[5] * x130;
  x69 = 0.00332 * exp(-2948.8664663027675 * invT + 2.81 * logT - x67 - x69);
  x36 = sc[8] * x69;
  x97 = 32000000.0 * sc[8] * exp(286.83513409429651 * invT);
  x142 = 16000000.0 * sc[8] * exp(286.83513409429651 * invT);
  x158 = 28000000.0 *
         exp(g_RT[0] - g_RT[1] + g_RT[3] - g_RT[6] - 537.43846177668183 * invT);
  x177 = 0.05 * exp(-3165.2508657072367 * invT + 2.67 * logT);
  x182 = 216.0 * sc[4] * exp(-1726.0429999007667 * invT + 1.51 * logT);
  x26 = 0.5 * exp(-3638.2772271960766 * invT + 2.0 * logT);
  x189 = sc[0] * x26;
  x164 = x370 * (x167 * x311 - x192 * x273 - x333 / x164);
  x167 = 660.0 * exp(
                   g_RT[0] - g_RT[1] + g_RT[7] - g_RT[8] -
                   5454.8997431266216 * invT + 1.62 * logT);
  x192 = g_RT[0] - 2.0 * g_RT[1];
  x333 = refC * sc[0];
  x52 = (-sc_qss[0] * x64 / x52 + x273) / x56;
  x56 = sc_qss[0] * x122;
  x64 = -x311 - x56;
  x273 = exp(-logT + x192);
  x370 =
    117906976744186.05 * x13 * exp(-2390.2927841191413 * invT - 4.92 * logT);
  x200 = log(
    exp(-10300.0 * invT) + 0.068 * exp(-0.005076142131979695 * T) +
    0.932 * exp(-0.00064935064935064935 * T));
  x209 = -0.2909773028751787 * x200 + 0.43429448190325176 * log(x370) - 0.4;
  x383 = x124 * x209 /
         ((-0.55155399201712974 * x200 - 0.14 * x209 + 0.75) *
          (-0.55155399201712974 * x200 - 0.14 * x209 + 0.75));
  const amrex::Real x800 = x124 * ((x209) * (x209)) /
                           ((-0.55155399201712974 * x200 - 0.14 * x209 + 0.75) *
                            (-0.55155399201712974 * x200 - 0.14 * x209 + 0.75) *
                            (-0.55155399201712974 * x200 - 0.14 * x209 + 0.75));
  x209 =
    ((x209) * (x209)) / ((-0.55155399201712974 * x200 - 0.14 * x209 + 0.75) *
                         (-0.55155399201712974 * x200 - 0.14 * x209 + 0.75)) +
    1.0;
  const amrex::Real x805 =
    exp(M_LN10 * (0.43429448190325176 * x200 / x209)) / (x370 + 1.0);
  amrex::Real x806 = -42446.567650620898 * invT - 3.42 * logT;
  const amrex::Real x809 = sc[0] * sc[9] * exp(x806);
  const amrex::Real x813 =
    5070000000000000.0 * x13 * x200 * x805 * x809 / ((x209) * (x209));
  const amrex::Real x817 = x285 * exp(-g_RT[0] + g_RT[11] - g_RT[9] + x806);
  x370 = exp(M_LN10 * (0.43429448190325176 * x200 / x209)) * x13 /
         ((x370 + 1.0) * (x370 + 1.0));
  const amrex::Real x823 =
    x285 *
    exp(-g_RT[0] + g_RT[11] - g_RT[9] - 44836.86043474004 * invT - 8.34 * logT);
  x200 = 5070000000000000.0 * x13 * x200 * x805 * x817 / ((x209) * (x209));
  x209 = sc[0] * sc[9] * exp(-44836.86043474004 * invT - 8.34 * logT);
  const amrex::Real x832 =
    -x200 * (4.0 * x383 + 0.56 * x800) + 1.1955767441860465e+30 * x209 * x370 -
    1.1955767441860465e+30 * x370 * x823 - 1.014e+16 * x805 * x809 +
    1.014e+16 * x805 * x817 + x813 * (4.0 * x383 + 0.56 * x800);
  const amrex::Real x838 = 5070000000000000.0 * x13 * x805 * exp(x806);
  const amrex::Real x843 =
    73400000.0 * sc[1] * x138 + 15000000.0 * sc[2] * x194 -
    15000000.0 * sc[2] * x201 - 15000000.0 * sc[9] * x247 -
    73400000.0 * sc[9] * x306 - sc[9] * x838;
  const amrex::Real x846 = 28000000.0 * exp(-537.43846177668183 * invT);
  const amrex::Real x848 =
    0.05 *
    exp(-g_RT[0] + g_RT[1] - 3165.2508657072367 * invT + 2.67 * logT - x111);
  const amrex::Real x850 = 0.5 * exp(
                                   -g_RT[0] + g_RT[1] + g_RT[7] - g_RT_qss[0] -
                                   3638.2772271960766 * invT + 2.0 * logT);
  const amrex::Real x856 =
    23000.0 * exp(-1648.0439722084579 * invT + 1.05 * logT);
  const amrex::Real x863 = exp(-logT);
  const amrex::Real x867 =
    660.0 * sc[8] * exp(-5454.8997431266216 * invT + 1.62 * logT);
  const amrex::Real x870 =
    216.0 *
    exp(-g_RT[0] + g_RT[1] - 1726.0429999007667 * invT + 1.51 * logT - x45);
  const amrex::Real x872 = exp(-2.0 * logT);
  const amrex::Real x882 =
    -x200 * (2.0 * x383 + 0.28 * x800) + 5.9778837209302323e+29 * x209 * x370 -
    5.9778837209302323e+29 * x370 * x823 - 5070000000000000.0 * x805 * x809 +
    5070000000000000.0 * x805 * x817 + x813 * (2.0 * x383 + 0.28 * x800);
  const amrex::Real x883 =
    1000000.0 * ((sc[1]) * (sc[1])) * x863 - 1000000.0 * x273 * x333 + x882;
  const amrex::Real x889 =
    73400000.0 * sc[1] * x212 - 15000000.0 * sc[2] * x204 +
    15000000.0 * sc[2] * x399 - 73400000.0 * x311 - 73400000.0 * x56;
  const amrex::Real x890 = sc_qss[1] * x43;
  const amrex::Real x919 =
    216.0 * sc[0] * exp(-1726.0429999007667 * invT + 1.51 * logT);
  const amrex::Real x950 =
    73400000.0 * sc[1] * x368 + 15000000.0 * sc[2] * x102 -
    15000000.0 * sc[2] * x340 - x200 * (12.0 * x383 + 1.68 * x800) +
    3.5867302325581395e+30 * x209 * x370 -
    3.5867302325581395e+30 * x370 * x823 - 3.042e+16 * x805 * x809 +
    3.042e+16 * x805 * x817 + x813 * (12.0 * x383 + 1.68 * x800);
  const amrex::Real x960 =
    70000000.0 * sc[0] * x166 - 15000000.0 * sc[2] * x166 + x883;
  const amrex::Real x982 =
    660.0 * sc[1] * exp(-5454.8997431266216 * invT + 1.62 * logT);
  const amrex::Real x1012 =
    -15000000.0 * sc[0] * x247 - 73400000.0 * sc[0] * x306 - sc[0] * x838 +
    73400000.0 * sc[1] * x92 + 15000000.0 * sc[2] * x350 -
    15000000.0 * sc[2] * x353 - x200 * (3.0 * x383 + 0.42 * x800) +
    8.9668255813953487e+29 * x209 * x370 -
    8.9668255813953487e+29 * x370 * x823 - 7605000000000000.0 * x805 * x809 +
    7605000000000000.0 * x805 * x817 + x813 * (3.0 * x383 + 0.42 * x800);
  x806 = 5070000000000000.0 * x203 * x805 *
         exp(-g_RT[0] + g_RT[11] - g_RT[9] + x806);
  const amrex::Real x1044 = -618.9600262034819 * invT - 3.14 * logT;
  amrex::Real x1047 =
    127999.99999999999 * x13 * exp(-618.9600262034819 * invT - 2.34 * logT);
  amrex::Real x1048 =
    -0.2909773028751787 * x147 + 0.43429448190325176 * log(x1047) - 0.4;
  amrex::Real x1052 = ((x1048) * (x1048)) /
                        ((-0.14 * x1048 - 0.55155399201712974 * x147 + 0.75) *
                         (-0.14 * x1048 - 0.55155399201712974 * x147 + 0.75)) +
                      1.0;
  const amrex::Real x1055 =
    exp(M_LN10 * (0.43429448190325176 * x147 / x1052)) / (x1047 + 1.0);
  const amrex::Real x1058 =
    3199999999999999.5 * sc[1] * x1055 * x13 * exp(x1044);
  const amrex::Real x1071 = -g_RT[1] - g_RT[3] + g_RT[6];
  const amrex::Real x1075 = refC * sc[6] * exp(-0.86 * logT + x1071);
  const amrex::Real x1079 = sc[1] * sc[3] * exp(-0.86 * logT);
  const amrex::Real x1081 = 2800000.0 * x1075 - 2800000.0 * x1079;
  const amrex::Real x1084 = exp(-g_RT[1] - 2.0 * logT - x45);
  const amrex::Real x1085 = refC * sc[5] * x1084;
  const amrex::Real x1087 = sc[1] * sc[4] * x872;
  const amrex::Real x1089 = sc[2] * x177 + 28000000.0 * sc[3] * x194 -
                            28000000.0 * sc[3] * x201 + 16060000000.0 * x1085 -
                            16060000000.0 * x1087;
  amrex::Real x1093 =
    195039370078.74014 * x13 * exp(-1035.1225804069613 * invT - 4.13 * logT);
  amrex::Real x1094 = log(
    exp(-6964.0 * invT) + 0.217 * exp(-0.013513513513513514 * T) +
    0.783 * exp(-0.00034002040122407346 * T));
  amrex::Real x1095 =
    -0.2909773028751787 * x1094 + 0.43429448190325176 * log(x1093) - 0.4;
  amrex::Real x1099 = ((x1095) * (x1095)) /
                        ((-0.55155399201712974 * x1094 - 0.14 * x1095 + 0.75) *
                         (-0.55155399201712974 * x1094 - 0.14 * x1095 + 0.75)) +
                      1.0;
  const amrex::Real x1102 =
    exp(M_LN10 * (0.43429448190325176 * x1094 / x1099)) * x13 /
    ((x1093 + 1.0) * (x1093 + 1.0));
  const amrex::Real x1106 =
    sc[1] * sc[7] * exp(-2262.97824214395 * invT - 8.89 * logT);
  const amrex::Real x1109 =
    x1095 * x124 /
    ((-0.55155399201712974 * x1094 - 0.14 * x1095 + 0.75) *
     (-0.55155399201712974 * x1094 - 0.14 * x1095 + 0.75));
  x1095 = ((x1095) * (x1095)) * x124 /
          ((-0.55155399201712974 * x1094 - 0.14 * x1095 + 0.75) *
           (-0.55155399201712974 * x1094 - 0.14 * x1095 + 0.75) *
           (-0.55155399201712974 * x1094 - 0.14 * x1095 + 0.75));
  const amrex::Real x1113 = -1227.8556617369886 * invT - 4.76 * logT;
  const amrex::Real x1116 = refC * sc[8] * exp(-g_RT[1] + x1113 - x67);
  x1093 = exp(M_LN10 * (0.43429448190325176 * x1094 / x1099)) / (x1093 + 1.0);
  const amrex::Real x1121 =
    2.477e+21 * x1093 * x1094 * x1116 * x13 / ((x1099) * (x1099));
  const amrex::Real x1125 =
    refC * sc[8] * exp(-g_RT[1] - 2262.97824214395 * invT - 8.89 * logT - x67);
  const amrex::Real x1128 = sc[1] * sc[7] * exp(x1113);
  x1094 = 2.477e+21 * x1093 * x1094 * x1128 * x13 / ((x1099) * (x1099));
  x1099 = 4.954e+21 * x1093 * x1116 - 4.954e+21 * x1093 * x1128 +
          x1094 * (0.56 * x1095 + 4.0 * x1109) +
          9.6622503937007858e+32 * x1102 * x1106 -
          9.6622503937007858e+32 * x1102 * x1125 -
          x1121 * (0.56 * x1095 + 4.0 * x1109);
  const amrex::Real x1134 = 70000000.0 * sc[0] * x194 -
                            70000000.0 * sc[0] * x201 + x1099 + x164 * x26 -
                            x189 * x337 + x189 * x371 + 70000000.0 * x52;
  amrex::Real x1140 = x451 / ((x17 + 1.0) * (x17 + 1.0));
  const amrex::Real x1142 = -x241 - x890;
  x16 = x1142 * x203 *
        exp(-8383.6374280894379 * invT - 9.186 * logT + x16 - 2 * x436);
  amrex::Real x1146 = x124 * x444 / ((x450) * (x450));
  amrex::Real x1147 = x124 * ((x444) * (x444)) / ((x450) * (x450) * (x450));
  x23 = x23 / ((((x444) * (x444)) / ((x450) * (x450)) + 1.0) *
               (((x444) * (x444)) / ((x450) * (x450)) + 1.0));
  x17 =
    x451 * exp(-5097.6138743424981 * invT - 4.366 * logT - x436) / (x17 + 1.0);
  x444 = refC * x1142 * x452;
  x436 = x13 * x232 * exp(-8383.6374280894379 * invT - 9.186 * logT - 2 * x436);
  x450 = -5.973703703703704e+34 * x1140 * x16 +
         5.973703703703704e+34 * x1140 * x436 +
         1.27e+20 * x13 * x17 * x23 * x232 * (4.0 * x1146 + 0.56 * x1147) -
         1.27e+20 * x13 * x23 * x444 * (4.0 * x1146 + 0.56 * x1147) -
         2.54e+20 * x17 * x232 + 2.54e+20 * x444;
  x451 = 30000000.0 * sc[4] * x194 - 30000000.0 * sc[4] * x201 -
         20000000.0 * sc[4] * x337 + 20000000.0 * sc[4] * x371 + x115 * x64 +
         x138 * x240 + x310 * x454 + x450;
  const amrex::Real x1162 = refC * sc[7] * exp(x1044 + x316);
  const amrex::Real x1166 = sc[1] * x164 * exp(x1044);
  const amrex::Real x1170 =
    ((x1048) * (x1048)) * x124 /
    ((-0.14 * x1048 - 0.55155399201712974 * x147 + 0.75) *
     (-0.14 * x1048 - 0.55155399201712974 * x147 + 0.75) *
     (-0.14 * x1048 - 0.55155399201712974 * x147 + 0.75));
  x1048 = x1048 * x124 /
          ((-0.14 * x1048 - 0.55155399201712974 * x147 + 0.75) *
           (-0.14 * x1048 - 0.55155399201712974 * x147 + 0.75));
  amrex::Real x1173 = x147 * (4.0 * x1048 + 0.56 * x1170) / ((x1052) * (x1052));
  amrex::Real x1175 =
    3199999999999999.5 * sc[1] * x1055 * x13 * x164 * exp(x1044);
  const amrex::Real x1180 = x405 * x64 * exp(x393) / (x90 + 1.0);
  amrex::Real x1184 = x124 * ((x396) * (x396)) / ((x402) * (x402) * (x402));
  amrex::Real x1185 = 0.56 * x1184 + 4.0 * x124 * x396 / ((x402) * (x402));
  const amrex::Real x1188 = 1350000000000.0 * sc[1] * x1180 * x13 * x95 /
                            ((((x396) * (x396)) / ((x402) * (x402)) + 1.0) *
                             (((x396) * (x396)) / ((x402) * (x402)) + 1.0));
  x1047 = exp(M_LN10 * (0.43429448190325176 * x147 / x1052)) /
          ((x1047 + 1.0) * (x1047 + 1.0));
  const amrex::Real x1193 =
    sc[1] * x13 * x164 * exp(-1237.9200524069638 * invT - 5.48 * logT);
  const amrex::Real x1195 = x405 / ((x90 + 1.0) * (x90 + 1.0));
  const amrex::Real x1197 =
    sc[1] * x13 * x64 * exp(-1565.0127491811616 * invT - 5.62 * logT);
  x393 = x405 * exp(g_RT[11] - g_RT[1] - g_RT_qss[2] + x393) / (x90 + 1.0);
  x90 = x13 * x285 *
        exp(
          g_RT[11] - g_RT[1] - g_RT_qss[2] - 1565.0127491811616 * invT -
          5.62 * logT);
  x405 =
    refC * sc[7] * x13 * exp(-1237.9200524069638 * invT - 5.48 * logT + x316);
  x95 = 1350000000000.0 * x13 * x285 * x393 * x95 /
        ((((x396) * (x396)) / ((x402) * (x402)) + 1.0) *
         (((x396) * (x396)) / ((x402) * (x402)) + 1.0));
  const amrex::Real x1210 = refC * exp(-g_RT[1] - logT - x111);
  const amrex::Real x1211 = sc[4] * x1210;
  const amrex::Real x1214 = sc[1] * sc[2] * x863;
  amrex::Real x1217 =
    exp(g_RT[1] + g_RT[9] - g_RT_qss[2] - 8554.7320694790178 * invT - logT);
  const amrex::Real x1220 =
    -374000000000.0 * x1217 * x260 + 374000000000.0 * x424 * x64;
  const amrex::Real x1221 =
    -2700000000000.0 * sc[1] * x1180 + 8.192e+20 * x1047 * x1193 -
    8.192e+20 * x1047 * x405 -
    3199999999999999.5 * x1055 * x1162 * x1173 * x13 +
    6399999999999999.0 * x1055 * x1162 - 6399999999999999.0 * x1055 * x1166 +
    x1173 * x1175 + x1185 * x1188 - x1185 * x95 +
    3.3440366972477061e+18 * x1195 * x1197 -
    3.3440366972477061e+18 * x1195 * x90 + 1000000.0 * x1211 -
    1000000.0 * x1214 + x1220 + 2700000000000.0 * x285 * x393;
  const amrex::Real x1228 = 28000000.0 * sc[4] * x261;
  const amrex::Real x1246 = 47.6 * exp(
                                     g_RT[10] + g_RT[1] - g_RT[4] - g_RT[9] -
                                     35.225367344913607 * invT + 1.228 * logT);
  const amrex::Real x1253 = 3970000.0 * exp(-337.66030697767184 * invT);
  const amrex::Real x1255 =
    -sc[6] * x1253 - sc[6] * x846 -
    134000000.0 * sc[6] * exp(-319.5444037717163 * invT);
  const amrex::Real x1256 = 2800000.0 * sc[0] + 4200000.0 * sc[10] +
                            2800000.0 * sc[11] + 2800000.0 * sc[1] +
                            2800000.0 * sc[2] + 2800000.0 * sc[4] +
                            2800000.0 * sc[6] + 2800000.0 * sc[7] +
                            2800000.0 * sc[8] + 2100000.0 * sc[9];
  const amrex::Real x1260 = 83000000.0 * exp(-7252.9031363177119 * invT);
  const amrex::Real x1264 = exp(-1.72 * logT);
  const amrex::Real x1268 = 9380000.0 * exp(-0.76 * logT);
  const amrex::Real x1271 = -375000000.0 * sc[12] * sc[3] * x1264 -
                            300000000.0 * ((sc[3]) * (sc[3])) * x1264 -
                            sc[3] * sc[5] * x1268 -
                            sc[3] * x1256 * exp(-0.86 * logT) - sc[3] * x1260;
  const amrex::Real x1274 = -2244000000000.0 * refCinv * sc[5] * sc[9] * x1217 -
                            187000000000.0 * refCinv * sc[9] * x12 * x1217 +
                            x212 * x428 + x212 * x430;
  const amrex::Real x1275 = 2.477e+21 * x1093 * x13 * exp(x1113);
  const amrex::Real x1277 =
    -70000000.0 * sc[0] * x204 + 70000000.0 * sc[0] * x399 - sc[7] * x1275 -
    70000000.0 * sc[7] * x269 - sc[7] * x850 + x144 * x189 - x189 * x386;
  const amrex::Real x1278 = 16060000000.0 * sc[0] + 22000000000.0 * sc[10] +
                            22000000000.0 * sc[3] + 80300000000.0 * sc[5] +
                            22000000000.0 * sc[9] + 22000000000.0 * x8;
  const amrex::Real x1280 = -28000000.0 * sc[3] * x204 +
                            28000000.0 * sc[3] * x399 - sc[4] * x1278 * x872 -
                            sc[4] * x848;
  const amrex::Real x1287 =
    84300000.0 * exp(g_RT[11] + g_RT[1] - g_RT[2] - g_RT[7]);
  const amrex::Real x1291 =
    -sc[11] * x1287 - 1.27e+20 * sc[11] * x13 * x17 -
    30000000.0 * sc[11] * x255 - 20000000.0 * sc[11] * x313 - sc[11] * x856 +
    20000000.0 * sc[4] * x144 - 30000000.0 * sc[4] * x204 -
    20000000.0 * sc[4] * x386 + 30000000.0 * sc[4] * x399 + x212 * x240 +
    x233 * x454;
  const amrex::Real x1299 = 2.477e+21 * x1093 * x1116 -
                            2.477e+21 * x1093 * x1128 +
                            x1094 * (0.28 * x1095 + 2.0 * x1109) +
                            4.8311251968503929e+32 * x1102 * x1106 -
                            4.8311251968503929e+32 * x1102 * x1125 -
                            x1121 * (0.28 * x1095 + 2.0 * x1109);
  const amrex::Real x1303 =
    -2.986851851851852e+34 * x1140 * x16 +
    2.986851851851852e+34 * x1140 * x436 +
    1.27e+20 * x13 * x17 * x23 * x232 * (2.0 * x1146 + 0.28 * x1147) -
    1.27e+20 * x13 * x23 * x444 * (2.0 * x1146 + 0.28 * x1147) -
    1.27e+20 * x17 * x232 + 1.27e+20 * x444;
  const amrex::Real x1306 = x1175 * x147 / ((x1052) * (x1052));
  amrex::Real x1315 = 0.28 * x1184 + 2.0 * x124 * x396 / ((x402) * (x402));
  x147 = 3199999999999999.5 * x1055 * x1162 * x13 * x147 / ((x1052) * (x1052));
  x1052 = -187000000000.0 * x1217 * x260 + 187000000000.0 * x424 * x64;
  const amrex::Real x1327 = 22000000000.0 * x1085 - 22000000000.0 * x1087;
  const amrex::Real x1329 =
    -2000000.0 * ((sc[1]) * (sc[1])) * x863 - 1350000000000.0 * sc[1] * x1180 +
    4.096e+20 * x1047 * x1193 - 4.096e+20 * x1047 * x405 + x1052 +
    3199999999999999.5 * x1055 * x1162 - 3199999999999999.5 * x1055 * x1166 +
    x1188 * x1315 + 1.6720183486238531e+18 * x1195 * x1197 -
    1.6720183486238531e+18 * x1195 * x90 + 500000.0 * x1211 - 500000.0 * x1214 +
    x1306 * (2.0 * x1048 + 0.28 * x1170) - x1315 * x95 + x1327 -
    x147 * (2.0 * x1048 + 0.28 * x1170) + 2000000.0 * x273 * x333 +
    1350000000000.0 * x285 * x393;
  const amrex::Real x1334 =
    3970000.0 *
    exp(-g_RT[1] + g_RT[2] + g_RT[5] - g_RT[6] - 337.66030697767184 * invT);
  const amrex::Real x1336 =
    83000000.0 *
    exp(-g_RT[1] + g_RT[2] - g_RT[3] + g_RT[4] - 7252.9031363177119 * invT);
  const amrex::Real x1349 =
    30000000.0 * sc[2] * x272 - 30000000.0 * x311 - 30000000.0 * x56;
  const amrex::Real x1358 =
    30000000.0 * sc[4] * x216 - 30000000.0 * sc[4] * x278 -
    20000000.0 * sc[4] * x406 + 20000000.0 * sc[4] * x414 + 84300000.0 * sc[7] +
    x240 * x272 + x378 * x454;
  const amrex::Real x1369 = exp(-1.72 * logT + x1071);
  const amrex::Real x1378 =
    300000000.0 * refC * sc[6] * x1369 - 375000000.0 * sc[12] * sc[1] * x1264 -
    600000000.0 * sc[1] * sc[3] * x1264 - sc[1] * sc[5] * x1268 -
    sc[1] * x1256 * exp(-0.86 * logT) - sc[1] * x1260;
  const amrex::Real x1385 =
    30000000.0 * sc[4] * x287 - 30000000.0 * sc[4] * x319 -
    20000000.0 * sc[4] * x420 + 20000000.0 * sc[4] * x425 + x240 * x358 +
    x384 * x454;
  const amrex::Real x1387 =
    47.6 * sc[9] * exp(-35.225367344913607 * invT + 1.228 * logT);
  const amrex::Real x1389 =
    sc[4] * exp(-g_RT[1] + 2.0 * g_RT[4] - g_RT[6] - 319.5444037717163 * invT);
  const amrex::Real x1414 =
    30000000.0 * sc[4] * x336 - 30000000.0 * sc[4] * x338 -
    20000000.0 * sc[4] * x431 + 20000000.0 * sc[4] * x78 + 20000000.0 * x164 +
    x240 * x367 + x385 * x454 + 30000000.0 * x52;
  const amrex::Real x1416 = -sc[1] * x1278 * x872 - sc[1] * x848 +
                            28000000.0 * sc[3] * x336 -
                            28000000.0 * sc[3] * x338;
  const amrex::Real x1431 =
    1.68 * x1184 + 12.0 * x124 * x396 / ((x402) * (x402));
  const amrex::Real x1443 = 9380000.0 * exp(-0.76 * logT + x1071);
  const amrex::Real x1450 = 30000000.0 * sc[2] * x368 -
                            2244000000000.0 * x1217 * x260 + x368 * x428 +
                            x368 * x430 + 2244000000000.0 * x424 * x64;
  const amrex::Real x1459 =
    70000000.0 * sc[0] * x102 - 70000000.0 * sc[0] * x340 +
    1.4862e+22 * x1093 * x1116 - 1.4862e+22 * x1093 * x1128 +
    x1094 * (1.68 * x1095 + 12.0 * x1109) +
    2.8986751181102357e+33 * x1102 * x1106 -
    2.8986751181102357e+33 * x1102 * x1125 -
    x1121 * (1.68 * x1095 + 12.0 * x1109) + x181 * x189 - x189 * x453;
  const amrex::Real x1463 = refC * x1084 * x1278 + 28000000.0 * sc[3] * x102 -
                            28000000.0 * sc[3] * x340 + 80300000000.0 * x1085 -
                            80300000000.0 * x1087;
  x452 = 7.62e+20 * refC * x1142 * x452 + 30000000.0 * sc[4] * x102 +
         20000000.0 * sc[4] * x181 - 30000000.0 * sc[4] * x340 -
         20000000.0 * sc[4] * x453 - 1.7921111111111108e+35 * x1140 * x16 +
         1.7921111111111108e+35 * x1140 * x436 +
         1.27e+20 * x13 * x17 * x23 * x232 * (12.0 * x1146 + 1.68 * x1147) -
         1.27e+20 * x13 * x23 * x444 * (12.0 * x1146 + 1.68 * x1147) -
         7.62e+20 * x17 * x232 + x240 * x368 + x387 * x454;
  const amrex::Real x1478 =
    -sc[1] * x1253 - sc[1] * x846 -
    134000000.0 * sc[1] * exp(-319.5444037717163 * invT);
  const amrex::Real x1484 =
    375000000.0 * refC * sc[12] * x1369 + 300000000.0 * refC * sc[3] * x1369 +
    refC * sc[5] * x1443 + refC * x1256 * exp(-0.86 * logT + x1071);
  const amrex::Real x1488 = -28000000.0 * sc[3] * x166;
  const amrex::Real x1493 =
    -20000000.0 * sc[4] * x465 + 30000000.0 * sc[4] * x473 +
    20000000.0 * sc[4] * x474 + x226 * x454 + x240 * x282;
  const amrex::Real x1498 = -70000000.0 * sc[0] * x166 -
                            30000000.0 * sc[4] * x166 + x1081 + x1299 + x1303 +
                            x1329 - x166 * x417;
  const amrex::Real x1515 =
    84300000.0 * sc[2] + 20000000.0 * sc[4] * x330 - 20000000.0 * sc[4] * x477 +
    30000000.0 * sc[4] * x482 + x240 * x369 + x392 * x454;
  const amrex::Real x1517 = 70000000.0 * sc[0] * x482 - sc[1] * x1275 -
                            70000000.0 * sc[1] * x269 - sc[1] * x850 +
                            x189 * x330 - x189 * x477;
  const amrex::Real x1537 =
    -30000000.0 * sc[4] * x155 + 30000000.0 * sc[4] * x348 -
    20000000.0 * sc[4] * x488 + 20000000.0 * sc[4] * x494 + x206 * x454 +
    x240 * x374 + x450;
  const amrex::Real x1539 =
    -70000000.0 * sc[0] * x155 + 70000000.0 * sc[0] * x348 +
    2.477e+21 * x1093 * x203 * exp(-g_RT[1] + x1113 - x67) + x1099 -
    x189 * x488 + x189 * x494;
  const amrex::Real x1541 =
    47.6 * sc[4] * exp(-35.225367344913607 * invT + 1.228 * logT);
  x124 = 0.42 * x1184 + 3.0 * x124 * x396 / ((x402) * (x402));
  x396 = 70000000.0 * sc[0] * x350 - 70000000.0 * sc[0] * x353 +
         3.7155e+21 * x1093 * x1116 - 3.7155e+21 * x1093 * x1128 +
         x1094 * (0.42 * x1095 + 3.0 * x1109) +
         7.2466877952755894e+32 * x1102 * x1106 -
         7.2466877952755894e+32 * x1102 * x1125 -
         x1121 * (0.42 * x1095 + 3.0 * x1109) + x133 * x189 - x136 * x189;
  x12 = -2244000000000.0 * refCinv * sc[1] * sc[5] * x1217 -
        187000000000.0 * refCinv * sc[1] * x12 * x1217 +
        30000000.0 * sc[2] * x92 + 2244000000000.0 * sc[5] * x424 * x92 -
        280500000000.0 * x1217 * x260 + 280500000000.0 * x424 * x64 +
        x428 * x92;
  x232 = 20000000.0 * sc[4] * x133 - 20000000.0 * sc[4] * x136 +
         30000000.0 * sc[4] * x350 - 30000000.0 * sc[4] * x353 -
         4.4802777777777771e+34 * x1140 * x16 +
         4.4802777777777771e+34 * x1140 * x436 +
         1.27e+20 * x13 * x17 * x23 * x232 * (3.0 * x1146 + 0.42 * x1147) -
         1.27e+20 * x13 * x23 * x444 * (3.0 * x1146 + 0.42 * x1147) -
         1.905e+20 * x17 * x232 + x208 * x454 + x240 * x92 + 1.905e+20 * x444;
  x402 = 70000000.0 * sc[0] * x32 - 70000000.0 * sc[0] * x54 + x1099 +
         x150 * x189 - x170 * x189;
  x424 = 20000000.0 * sc[4] * x150 - 20000000.0 * sc[4] * x170 +
         30000000.0 * sc[4] * x32 - 30000000.0 * sc[4] * x54 + x137 * x240 +
         x206 * x454 + x450;
  x1099 = -sc[1] * x1287 - 1.27e+20 * sc[1] * x13 * x17 -
          30000000.0 * sc[1] * x255 - 20000000.0 * sc[1] * x313 - sc[1] * x856 -
          20000000.0 * sc[4] * x174 + 20000000.0 * sc[4] * x187 +
          30000000.0 * sc[4] * x196 + x240 * x342 + x362 * x454;
  x1140 = 70000000.0 * sc[0] * x55 - 70000000.0 * sc[0] * x59 + x1299 -
          x168 * x189 + x186 * x189;
  x16 = -20000000.0 * sc[4] * x168 + 20000000.0 * sc[4] * x186 +
        30000000.0 * sc[4] * x55 - 30000000.0 * sc[4] * x59 + x117 * x240 +
        x1303 + x41 * x454;
  x1146 = refC * exp(-2.0 * g_RT[2] + g_RT[3] - logT);
  x1147 = sc[3] * x1146;
  x23 = ((sc[2]) * (sc[2])) * x863;
  x17 = exp(-1509.6586004962974 * invT);
  x444 = sc[2] * sc[9] * x17;
  x436 = exp(g_RT[10] - g_RT[2] - g_RT[9] - 1509.6586004962974 * invT);
  x450 = refC * sc[10] * x436;
  x1184 = 240000.0 * x1147 + 500000.0 * x1211 - 500000.0 * x1214 -
          240000.0 * x23 - 602.0 * x444 + 602.0 * x450;
  x1217 =
    2500000.0 *
    exp(g_RT[10] + g_RT[2] - g_RT[3] - g_RT[9] - 24053.893701241006 * invT);
  const amrex::Real x1685 =
    1020.0 * exp(-4327.6879880893857 * invT + 1.5 * logT);
  const amrex::Real x1688 = 1204.0 * sc[0] + 2107.0 * sc[10] + 3612.0 * sc[3] +
                            3612.0 * sc[5] + 903.0 * sc[9] + 602.0 * x8;
  const amrex::Real x1696 =
    2.4 * sc[0] + 3.6 * sc[10] + sc[3] + 15.4 * sc[5] + 1.75 * sc[9] + x8;
  const amrex::Real x1700 = exp(
    g_RT[2] - 2.0 * g_RT[4] + g_RT[5] + 1061.7932156823958 * invT + 2.4 * logT);
  const amrex::Real x1704 = 39000000.0 * exp(-1781.3971485856309 * invT);
  const amrex::Real x1708 = 2500000.0 * sc[9] * exp(-24053.893701241006 * invT);
  const amrex::Real x1711 = 20000000.0 * sc[4] * exp(g_RT[3] - g_RT[6] - x111);
  const amrex::Real x1718 = 20000000.0 * sc[3] * exp(g_RT[3] - g_RT[6] - x111);
  x111 = 1020.0 *
         exp(g_RT[7] - g_RT[8] - 4327.6879880893857 * invT + 1.5 * logT - x111);
  const amrex::Real x1725 = sc[4] * exp(1061.7932156823958 * invT + 2.4 * logT);
  const amrex::Real x1750 = 2500000.0 * sc[3] * exp(-24053.893701241006 * invT);
  const amrex::Real x1774 =
    13200000.0 * sc[3] * exp(-754.82930024814868 * invT);
  const amrex::Real x1790 = -120000.0 * x1147 + 120000.0 * x23;
  const amrex::Real x1800 = 1000000.0 * exp(g_RT[3] - g_RT[6] - x67);
  const amrex::Real x1804 =
    29000000.0 * exp(g_RT[3] - g_RT[6] + 251.60976674938291 * invT - x45);
  const amrex::Real x1818 = 36000.0 * exp(-4498.7826294789666 * invT);
  const amrex::Real x1825 = 100000000.0 * exp(-20128.78133995063 * invT);
  const amrex::Real x1829 = 29000000.0 * sc[6] * exp(251.60976674938291 * invT);
  const amrex::Real x1835 =
    36000.0 *
    exp(g_RT[11] - g_RT[3] + g_RT[4] - g_RT[7] - 4498.7826294789666 * invT);
  const amrex::Real x1855 = 29000000.0 * sc[4] * exp(251.60976674938291 * invT);
  x280 = 7600000.0 * exp(-201.28781339950632 * invT - x280 - x87);
  x87 =
    18000000.0 * exp(g_RT[11] - g_RT_qss[3] - 452.89758014888923 * invT - x87);
  const amrex::Real x1939 =
    56.0 *
    exp(-g_RT[7] + g_RT_qss[0] - 2727.4498715633108 * invT + 1.6 * logT - x45);
  const amrex::Real x1940 = sc[5] * x1939;
  const amrex::Real x1944 = 12000000.0 * sc[1] * x310 + x194 * x38 -
                            x1940 * x337 + x1940 * x371 - x201 * x38;
  const amrex::Real x1948 = -500000.0 * x1211 + 500000.0 * x1214 + x1327;
  const amrex::Real x1954 = 12000000.0 * sc[1] * x233 + x144 * x1940 -
                            x1940 * x386 - x204 * x38 - 12000000.0 * x241 +
                            x38 * x399 - 12000000.0 * x890;
  const amrex::Real x1966 = 12000000.0 * sc[1] * x378 + sc[8] * x1685 -
                            x1940 * x406 + x1940 * x414 + x216 * x38 -
                            x278 * x38;
  const amrex::Real x1970 = 10000000.0 * sc[2] * x378 -
                            20000000.0 * sc[6] * x406 +
                            20000000.0 * sc[6] * x414 + x126 * x272 -
                            10000000.0 * x241 - 10000000.0 * x890;
  const amrex::Real x1977 = 12000000.0 * sc[1] * x384 - x1940 * x420 +
                            x1940 * x425 + x287 * x38 - x319 * x38;
  const amrex::Real x1981 =
    10000000.0 * sc[2] * x384 - 20000000.0 * sc[6] * x420 +
    20000000.0 * sc[6] * x425 + sc[7] * x1818 + x126 * x358;
  const amrex::Real x1985 =
    100.0 * sc[8] * exp(-1570.0449445161494 * invT + 1.6 * logT);
  const amrex::Real x1995 =
    150000000.0 *
    exp(g_RT[10] + g_RT[4] - g_RT[6] - g_RT[9] - 11875.980990570873 * invT);
  const amrex::Real x2000 = 56.0 * exp(-2727.4498715633108 * invT + 1.6 * logT);
  const amrex::Real x2006 = 12000000.0 * sc[1] * x385 - sc[7] * x111 -
                            sc[7] * x2000 - 12000000.0 * sc[7] * x237 -
                            25010000.0 * sc[7] - x1940 * x431 + x1940 * x78 +
                            x336 * x38 - x338 * x38;
  const amrex::Real x2009 =
    3430.0 * exp(224.93913147394832 * invT + 1.18 * logT);
  const amrex::Real x2013 =
    -sc[11] * x1835 - sc[11] * x2009 - 10000000.0 * sc[11] * x219 -
    20000000.0 * sc[11] * x324 + 10000000.0 * sc[2] * x385 -
    20000000.0 * sc[6] * x431 + 20000000.0 * sc[6] * x78 + x126 * x367;
  x45 = 100.0 *
        exp(g_RT[7] - g_RT[8] - 1570.0449445161494 * invT + 1.6 * logT - x45);
  const amrex::Real x2027 = 12000000.0 * sc[1] * x387 + x102 * x38 +
                            x164 * x1939 + x181 * x1940 - x1940 * x453 -
                            x340 * x38 + 25010000.0 * x47 * x52;
  const amrex::Real x2032 =
    10000000.0 * sc[2] * x387 + 20000000.0 * sc[6] * x181 -
    20000000.0 * sc[6] * x453 + x126 * x368 + x130 * x64;
  const amrex::Real x2036 = 150000000.0 * exp(-11875.980990570873 * invT);
  const amrex::Real x2044 = 12000000.0 * sc[1] * x226 - x166 * x38 -
                            x1940 * x465 + x1940 * x474 + x38 * x473;
  const amrex::Real x2049 =
    10000000.0 * sc[2] * x226 - 20000000.0 * sc[6] * x465 +
    20000000.0 * sc[6] * x474 + x126 * x282 + 20000000.0 * x164;
  const amrex::Real x2057 = 10000000.0 * sc[2] * x392 + sc[3] * x1818 +
                            20000000.0 * sc[6] * x330 -
                            20000000.0 * sc[6] * x477 + x126 * x369;
  const amrex::Real x2063 = 12000000.0 * sc[1] * x392 - sc[4] * x111 -
                            sc[4] * x2000 - 12000000.0 * sc[4] * x237 -
                            25010000.0 * sc[4] + x1940 * x330 - x1940 * x477 +
                            x38 * x482;
  const amrex::Real x2064 =
    100.0 * sc[4] * exp(-1570.0449445161494 * invT + 1.6 * logT);
  const amrex::Real x2078 =
    sc[2] * x1685 - x155 * x38 - x1940 * x488 + x1940 * x494 + x348 * x38;
  const amrex::Real x2088 = 12000000.0 * sc[1] * x208 + x133 * x1940 -
                            x136 * x1940 + x350 * x38 - x353 * x38;
  const amrex::Real x2118 =
    10000000.0 * sc[2] * x362 - sc[4] * x1835 - sc[4] * x2009 -
    10000000.0 * sc[4] * x219 - 20000000.0 * sc[4] * x324 -
    20000000.0 * sc[6] * x174 + 20000000.0 * sc[6] * x187 + x126 * x342;
  const amrex::Real x2129 = 12000000.0 * sc[1] * x41 - x168 * x1940 +
                            x186 * x1940 + x38 * x55 - x38 * x59;
  const amrex::Real x2130 = -22000000000.0 * x1085 + 22000000000.0 * x1087;
  const amrex::Real x2136 =
    -12000000.0 * sc[3] * x166 + x166 * x38 + x166 * x417 + x2130;
  const amrex::Real x2141 = -2800000.0 * x1075 + 2800000.0 * x1079;
  const amrex::Real x2153 = -4161.6255420347934 * invT + 2.0 * logT;
  const amrex::Real x2156 = 4.92 * sc[8] * exp(x2153);
  x1173 = -8.192e+20 * x1047 * x1193 + 8.192e+20 * x1047 * x405 +
          3199999999999999.5 * x1055 * x1162 * x1173 * x13 -
          6399999999999999.0 * x1055 * x1162 +
          6399999999999999.0 * x1055 * x1166 - x1173 * x1175;
  x1175 =
    -4.096e+20 * x1047 * x1193 + 4.096e+20 * x1047 * x405 -
    3199999999999999.5 * x1055 * x1162 + 3199999999999999.5 * x1055 * x1166 -
    x1306 * (2.0 * x1048 + 0.28 * x1170) + x147 * (2.0 * x1048 + 0.28 * x1170);
  const amrex::Real x2173 =
    -70000000.0 * sc[0] * x166 + x1175 + x1299 - x166 * x97;
  const amrex::Real x2181 =
    0.00332 * exp(-2948.8664663027675 * invT + 2.81 * logT);
  const amrex::Real x2204 = 2.46 * sc[8] * exp(x2153);
  const amrex::Real x2205 = -4.954e+21 * x1093 * x1116 +
                            4.954e+21 * x1093 * x1128 -
                            x1094 * (0.56 * x1095 + 4.0 * x1109) -
                            9.6622503937007858e+32 * x1102 * x1106 +
                            9.6622503937007858e+32 * x1102 * x1125 +
                            x1121 * (0.56 * x1095 + 4.0 * x1109);
  const amrex::Real x2206 = -2.477e+21 * x1093 * x1116 +
                            2.477e+21 * x1093 * x1128 -
                            x1094 * (0.28 * x1095 + 2.0 * x1109) -
                            4.8311251968503929e+32 * x1102 * x1106 +
                            4.8311251968503929e+32 * x1102 * x1125 +
                            x1121 * (0.28 * x1095 + 2.0 * x1109);
  const amrex::Real x2217 = x1052 - 602.0 * x444 + 602.0 * x450 + x882;
  const amrex::Real x2235 = -14000000.0 * sc[10] * x166;
  const amrex::Real x2236 =
    -15000000.0 * sc[2] * x166 - 40000000.0 * sc[3] * x166 + x2217;
  const amrex::Real x2258 = 602.0 * x444 - 602.0 * x450;
  x1185 = 2700000000000.0 * sc[1] * x1180 - x1185 * x1188 + x1185 * x95 -
          3.3440366972477061e+18 * x1195 * x1197 +
          3.3440366972477061e+18 * x1195 * x90 +
          x200 * (4.0 * x383 + 0.56 * x800) -
          1.1955767441860465e+30 * x209 * x370 - 2700000000000.0 * x285 * x393 +
          1.1955767441860465e+30 * x370 * x823 + 1.014e+16 * x805 * x809 -
          1.014e+16 * x805 * x817 - x813 * (4.0 * x383 + 0.56 * x800);
  x1315 = 1350000000000.0 * sc[1] * x1180 - x1188 * x1315 -
          1.6720183486238531e+18 * x1195 * x1197 +
          1.6720183486238531e+18 * x1195 * x90 + x1315 * x95 +
          x200 * (2.0 * x383 + 0.28 * x800) -
          5.9778837209302323e+29 * x209 * x370 - 1350000000000.0 * x285 * x393 +
          5.9778837209302323e+29 * x370 * x823 +
          5070000000000000.0 * x805 * x809 - 5070000000000000.0 * x805 * x817 -
          x813 * (2.0 * x383 + 0.28 * x800);
  // Write the full Jacobian expression...
  J[0] =
    -550000000.0 * refC * sc[10] * exp(-2.0 * logT + x192) -
    60000000.0 * refC * sc[5] * exp(-1.25 * logT + x192) -
    1000000.0 * refC * x273 * (sc[3] + sc[9] + x8) - 70000000.0 * sc[0] * x194 +
    70000000.0 * sc[0] * x201 - 20000000.0 * sc[11] * x229 +
    90000.0 * ((sc[1]) * (sc[1])) * exp(-0.6 * logT) +
    20000000.0 * sc[1] * x310 - sc[2] * x177 - sc[3] * x158 - sc[7] * x167 -
    x115 * x64 - x138 * x240 - x164 * x26 - x182 + x189 * x337 - x189 * x371 -
    180000.0 * x333 * exp(-0.6 * logT + x192) - 70000000.0 * x52 + x832 + x843 +
    (70000000.0 * sc[0] * x66 - 73400000.0 * sc[1] * x122 -
     15000000.0 * sc[2] * x66 + x122 * x240) *
      (-x337 + x371) +
    (-20000000.0 * sc[1] * x43) * (x194 - x201 + (-x66) * (-x337 + x371));
  J[14] = 180000.0 * sc[0] * sc[1] * exp(-0.6 * logT) +
          70000000.0 * sc[0] * x204 - 70000000.0 * sc[0] * x399 +
          1100000000.0 * sc[10] * sc[1] * x872 + sc[11] * x856 +
          120000000.0 * sc[1] * sc[5] * exp(-1.25 * logT) +
          20000000.0 * sc[1] * x233 +
          2000000.0 * sc[1] * x863 * (sc[3] + sc[9] + x8) + sc[4] * x848 +
          sc[5] * x870 + sc[6] * x846 + 70000000.0 * sc[7] * x269 +
          sc[7] * x850 - x144 * x189 + x189 * x386 - x212 * x240 -
          20000000.0 * x241 + x867 + x883 + x889 - 20000000.0 * x890 +
          (70000000.0 * sc[0] * x66 - 73400000.0 * sc[1] * x122 -
           15000000.0 * sc[2] * x66 + x122 * x240) *
            (x144 - x386) +
          (-20000000.0 * sc[1] * x43) * (-x204 + x399 + (-x66) * (x144 - x386));
  J[28] = -sc[0] * x177 - 70000000.0 * sc[0] * x216 +
          70000000.0 * sc[0] * x278 + 73400000.0 * sc[1] * x272 +
          20000000.0 * sc[1] * x378 + 15000000.0 * sc[2] * x216 -
          15000000.0 * sc[2] * x278 + x189 * x406 - x189 * x414 - x240 * x272 +
          15000000.0 * x52 + x883 +
          (70000000.0 * sc[0] * x66 - 73400000.0 * sc[1] * x122 -
           15000000.0 * sc[2] * x66 + x122 * x240) *
            (-x406 + x414) +
          (-20000000.0 * sc[1] * x43) * (x216 - x278 + (-x66) * (-x406 + x414));
  J[42] = -sc[0] * x158 - 70000000.0 * sc[0] * x287 +
          70000000.0 * sc[0] * x319 + 73400000.0 * sc[1] * x358 +
          20000000.0 * sc[1] * x384 + 15000000.0 * sc[2] * x287 -
          15000000.0 * sc[2] * x319 + x189 * x420 - x189 * x425 - x240 * x358 +
          x883 +
          (70000000.0 * sc[0] * x66 - 73400000.0 * sc[1] * x122 -
           15000000.0 * sc[2] * x66 + x122 * x240) *
            (-x420 + x425) +
          (-20000000.0 * sc[1] * x43) * (x287 - x319 + (-x66) * (-x420 + x425));
  J[56] = -70000000.0 * sc[0] * x336 + 70000000.0 * sc[0] * x338 +
          73400000.0 * sc[1] * x367 + 20000000.0 * sc[1] * x385 + sc[1] * x848 +
          15000000.0 * sc[2] * x336 - 15000000.0 * sc[2] * x338 + x189 * x431 -
          x189 * x78 - x240 * x367 + x883 - x919 +
          (70000000.0 * sc[0] * x66 - 73400000.0 * sc[1] * x122 -
           15000000.0 * sc[2] * x66 + x122 * x240) *
            (-x431 + x78) +
          (-20000000.0 * sc[1] * x43) * (x336 - x338 + (-x66) * (-x431 + x78));
  J[70] = -70000000.0 * sc[0] * x102 + 70000000.0 * sc[0] * x340 +
          60000000.0 * ((sc[1]) * (sc[1])) * exp(-1.25 * logT) +
          20000000.0 * sc[1] * x387 + sc[1] * x870 - x181 * x189 + x189 * x453 -
          x240 * x368 - 60000000.0 * x333 * exp(-1.25 * logT + x192) + x950 +
          (70000000.0 * sc[0] * x66 - 73400000.0 * sc[1] * x122 -
           15000000.0 * sc[2] * x66 + x122 * x240) *
            (x181 - x453) +
          (-20000000.0 * sc[1] * x43) * (x102 - x340 + (-x66) * (x181 - x453));
  J[84] =
    -70000000.0 * sc[0] * x473 + 20000000.0 * sc[1] * x226 +
    73400000.0 * sc[1] * x282 + sc[1] * x846 + 15000000.0 * sc[2] * x473 +
    x189 * x465 - x189 * x474 - x240 * x282 + x960 +
    (70000000.0 * sc[0] * x66 - 73400000.0 * sc[1] * x122 -
     15000000.0 * sc[2] * x66 + x122 * x240) *
      (-x465 + x474) +
    (-20000000.0 * sc[1] * x43) * (-x166 + x473 + (-x66) * (-x465 + x474));
  J[98] = -sc[0] * x167 - 70000000.0 * sc[0] * x482 +
          70000000.0 * sc[1] * x269 + 73400000.0 * sc[1] * x369 +
          20000000.0 * sc[1] * x392 + sc[1] * x850 + 15000000.0 * sc[2] * x482 -
          x189 * x330 + x189 * x477 - x240 * x369 + x960 +
          (70000000.0 * sc[0] * x66 - 73400000.0 * sc[1] * x122 -
           15000000.0 * sc[2] * x66 + x122 * x240) *
            (x330 - x477) +
          (-20000000.0 * sc[1] * x43) * (-x166 + x482 + (-x66) * (x330 - x477));
  J[112] =
    70000000.0 * sc[0] * x155 - 70000000.0 * sc[0] * x348 +
    2000000.0 * ((sc[1]) * (sc[1])) * x863 + 20000000.0 * sc[1] * x206 +
    73400000.0 * sc[1] * x374 - 15000000.0 * sc[2] * x155 +
    15000000.0 * sc[2] * x348 + x189 * x488 - x189 * x494 - x240 * x374 -
    2000000.0 * x273 * x333 + x832 + x982 +
    (70000000.0 * sc[0] * x66 - 73400000.0 * sc[1] * x122 -
     15000000.0 * sc[2] * x66 + x122 * x240) *
      (-x488 + x494) +
    (-20000000.0 * sc[1] * x43) * (-x155 + x348 + (-x66) * (-x488 + x494));
  J[126] = -70000000.0 * sc[0] * x350 + 70000000.0 * sc[0] * x353 +
           1000000.0 * ((sc[1]) * (sc[1])) * x863 + 20000000.0 * sc[1] * x208 +
           x1012 - x133 * x189 + x136 * x189 - x240 * x92 -
           1000000.0 * x273 * x333 +
           (70000000.0 * sc[0] * x66 - 73400000.0 * sc[1] * x122 -
            15000000.0 * sc[2] * x66 + x122 * x240) *
             (x133 - x136) +
           (-20000000.0 * sc[1] * x43) * (x350 - x353 + (-x66) * (x133 - x136));
  J[140] = -70000000.0 * sc[0] * x32 + 70000000.0 * sc[0] * x54 +
           550000000.0 * ((sc[1]) * (sc[1])) * x872 +
           73400000.0 * sc[1] * x137 + 20000000.0 * sc[1] * x206 +
           15000000.0 * sc[2] * x32 - 15000000.0 * sc[2] * x54 - x137 * x240 -
           x150 * x189 + x170 * x189 -
           550000000.0 * x333 * exp(-2.0 * logT + x192) + x832 +
           (70000000.0 * sc[0] * x66 - 73400000.0 * sc[1] * x122 -
            15000000.0 * sc[2] * x66 + x122 * x240) *
             (x150 - x170) +
           (-20000000.0 * sc[1] * x43) * (x32 - x54 + (-x66) * (x150 - x170));
  J[154] =
    -70000000.0 * sc[0] * x196 - 20000000.0 * sc[0] * x229 +
    73400000.0 * sc[1] * x342 + 20000000.0 * sc[1] * x362 + sc[1] * x856 +
    15000000.0 * sc[2] * x196 + x174 * x189 - x187 * x189 - x240 * x342 + x806 +
    x960 +
    (70000000.0 * sc[0] * x66 - 73400000.0 * sc[1] * x122 -
     15000000.0 * sc[2] * x66 + x122 * x240) *
      (-x174 + x187) +
    (-20000000.0 * sc[1] * x43) * (-x166 + x196 + (-x66) * (-x174 + x187));
  J[168] = -70000000.0 * sc[0] * x55 + 70000000.0 * sc[0] * x59 +
           73400000.0 * sc[1] * x117 + 20000000.0 * sc[1] * x41 +
           15000000.0 * sc[2] * x55 - 15000000.0 * sc[2] * x59 - x117 * x240 +
           x168 * x189 - x186 * x189 + x883 +
           (70000000.0 * sc[0] * x66 - 73400000.0 * sc[1] * x122 -
            15000000.0 * sc[2] * x66 + x122 * x240) *
             (-x168 + x186) +
           (-20000000.0 * sc[1] * x43) * (x55 - x59 + (-x66) * (-x168 + x186));
  J[1] = 1100000000.0 * refC * sc[10] * exp(-2.0 * logT + x192) +
         120000000.0 * refC * sc[5] * exp(-1.25 * logT + x192) +
         2000000.0 * refC * x273 * (sc[3] + sc[9] + x8) +
         20000000.0 * sc[11] * x229 -
         180000.0 * ((sc[1]) * (sc[1])) * exp(-0.6 * logT) -
         73400000.0 * sc[1] * x138 - 38000000.0 * sc[1] * x310 +
         30000000.0 * sc[2] * x138 - 80000000.0 * sc[2] * x337 +
         80000000.0 * sc[2] * x371 + sc[3] * x158 + sc[7] * x167 +
         73400000.0 * sc[9] * x306 + x1058 * x337 - x1058 * x371 + x1081 +
         x1089 + x1134 + x1221 - x138 * x413 - x138 * x419 + x138 * x428 +
         x138 * x430 + x182 + x194 * x417 - x201 * x417 +
         360000.0 * x333 * exp(-0.6 * logT + x192) + x451 +
         (-70000000.0 * sc[0] * x66 + 73400000.0 * sc[1] * x122 -
          30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 -
          30000000.0 * sc[4] * x66 - x122 * x240 + x122 * x413 + x122 * x419 -
          x122 * x428 - x122 * x430 - x417 * x66) *
           (-x337 + x371) +
         (38000000.0 * sc[1] * x43 - x43 * x454) *
           (x194 - x201 + (-x66) * (-x337 + x371));
  J[15] = -refCinv * sc[9] * x1228 -
          360000.0 * sc[0] * sc[1] * exp(-0.6 * logT) -
          2200000000.0 * sc[10] * sc[1] * x872 - sc[10] * x1246 -
          30000000.0 * sc[10] * x294 -
          240000000.0 * sc[1] * sc[5] * exp(-1.25 * logT) -
          73400000.0 * sc[1] * x212 - 38000000.0 * sc[1] * x233 -
          4000000.0 * sc[1] * x863 * (sc[3] + sc[9] + x8) -
          500000.0 * sc[2] * x13 * x863 + 80000000.0 * sc[2] * x144 +
          30000000.0 * sc[2] * x212 - 80000000.0 * sc[2] * x386 - sc[5] * x870 -
          3199999999999999.5 * x1055 * x13 * x164 * exp(x1044) - x1058 * x144 +
          x1058 * x386 + x1081 - 1350000000000.0 * x1180 * x13 + x1255 + x1271 +
          x1274 + x1277 + x1280 + x1291 + x1299 + x1303 + x1329 - x204 * x417 -
          x212 * x413 - x212 * x419 + 38000000.0 * x241 + 73400000.0 * x311 +
          x399 * x417 + 73400000.0 * x56 - 80000000.0 * x64 * x82 - x867 +
          38000000.0 * x890 +
          (-70000000.0 * sc[0] * x66 + 73400000.0 * sc[1] * x122 -
           30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 -
           30000000.0 * sc[4] * x66 - x122 * x240 + x122 * x413 + x122 * x419 -
           x122 * x428 - x122 * x430 - x417 * x66) *
            (x144 - x386) +
          (38000000.0 * sc[1] * x43 - x43 * x454) *
            (-x204 + x399 + (-x66) * (x144 - x386));
  J[29] = sc[0] * x177 + 70000000.0 * sc[0] * x216 - 70000000.0 * sc[0] * x278 -
          500000.0 * sc[1] * x13 * x863 - 73400000.0 * sc[1] * x272 -
          38000000.0 * sc[1] * x378 - 80000000.0 * sc[2] * x406 +
          80000000.0 * sc[2] * x414 + 28000000.0 * sc[3] * x216 -
          28000000.0 * sc[3] * x278 + sc[4] * x1336 + sc[5] * x1334 +
          x1058 * x406 - x1058 * x414 + x1081 + x1299 + x1303 + x1329 + x1349 +
          x1358 + 80000000.0 * x164 - x189 * x406 + x189 * x414 + x216 * x417 -
          x272 * x413 - x272 * x419 + x272 * x428 + x272 * x430 - x278 * x417 +
          (-70000000.0 * sc[0] * x66 + 73400000.0 * sc[1] * x122 -
           30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 -
           30000000.0 * sc[4] * x66 - x122 * x240 + x122 * x413 + x122 * x419 -
           x122 * x428 - x122 * x430 - x417 * x66) *
            (-x406 + x414) +
          (38000000.0 * sc[1] * x43 - x43 * x454) *
            (x216 - x278 + (-x66) * (-x406 + x414));
  J[43] = sc[0] * x158 + 70000000.0 * sc[0] * x287 - 70000000.0 * sc[0] * x319 -
          73400000.0 * sc[1] * x358 - 38000000.0 * sc[1] * x384 +
          30000000.0 * sc[2] * x358 - 80000000.0 * sc[2] * x420 +
          80000000.0 * sc[2] * x425 + 28000000.0 * sc[3] * x287 -
          28000000.0 * sc[3] * x319 + x1058 * x420 - x1058 * x425 + x1299 +
          x1303 + x1329 + x1378 + x1385 - x189 * x420 + x189 * x425 +
          x287 * x417 - x319 * x417 - x358 * x413 - x358 * x419 + x358 * x428 +
          x358 * x430 + 28000000.0 * x52 +
          (-70000000.0 * sc[0] * x66 + 73400000.0 * sc[1] * x122 -
           30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 -
           30000000.0 * sc[4] * x66 - x122 * x240 + x122 * x413 + x122 * x419 -
           x122 * x428 - x122 * x430 - x417 * x66) *
            (-x420 + x425) +
          (38000000.0 * sc[1] * x43 - x43 * x454) *
            (x287 - x319 + (-x66) * (-x420 + x425));
  J[57] = 70000000.0 * sc[0] * x336 - 70000000.0 * sc[0] * x338 -
          73400000.0 * sc[1] * x367 - 38000000.0 * sc[1] * x385 +
          sc[2] * x1336 + 30000000.0 * sc[2] * x367 -
          80000000.0 * sc[2] * x431 + 80000000.0 * sc[2] * x78 +
          12000000.0 * sc[7] * x237 + x1058 * x431 - x1058 * x78 + x1081 +
          500000.0 * x1210 * x13 + x1299 + x1303 + x1329 + x1387 +
          268000000.0 * x1389 + x1414 + x1416 - x189 * x431 + x189 * x78 -
          28000000.0 * x260 * x261 + x336 * x417 - x338 * x417 - x367 * x413 -
          x367 * x419 + x367 * x428 + x367 * x430 + x919 +
          (-70000000.0 * sc[0] * x66 + 73400000.0 * sc[1] * x122 -
           30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 -
           30000000.0 * sc[4] * x66 - x122 * x240 + x122 * x413 + x122 * x419 -
           x122 * x428 - x122 * x430 - x417 * x66) *
            (-x431 + x78) +
          (38000000.0 * sc[1] * x43 - x43 * x454) *
            (x336 - x338 + (-x66) * (-x431 + x78));
  J[71] = refC * sc[6] * x1443 -
          120000000.0 * ((sc[1]) * (sc[1])) * exp(-1.25 * logT) -
          sc[1] * sc[3] * x1268 - 8100000000000.0 * sc[1] * x1180 -
          73400000.0 * sc[1] * x368 - 38000000.0 * sc[1] * x387 - sc[1] * x870 +
          sc[2] * x1334 + 80000000.0 * sc[2] * x181 -
          80000000.0 * sc[2] * x453 + x102 * x417 + 2.4576e+21 * x1047 * x1193 -
          2.4576e+21 * x1047 * x405 + 1.9199999999999996e+16 * x1055 * x1162 -
          1.9199999999999996e+16 * x1055 * x1166 - x1058 * x181 + x1058 * x453 +
          x1188 * x1431 + 1.0032110091743119e+19 * x1195 * x1197 -
          1.0032110091743119e+19 * x1195 * x90 + 3000000.0 * x1211 -
          3000000.0 * x1214 + x1306 * (12.0 * x1048 + 1.68 * x1170) -
          x1431 * x95 + x1450 + x1459 + x1463 -
          x147 * (12.0 * x1048 + 1.68 * x1170) + 6000000.0 * x2 * x52 +
          8100000000000.0 * x285 * x393 +
          120000000.0 * x333 * exp(-1.25 * logT + x192) - x340 * x417 -
          x368 * x413 - x368 * x419 + x452 +
          (-70000000.0 * sc[0] * x66 + 73400000.0 * sc[1] * x122 -
           30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 -
           30000000.0 * sc[4] * x66 - x122 * x240 + x122 * x413 + x122 * x419 -
           x122 * x428 - x122 * x430 - x417 * x66) *
            (x181 - x453) +
          (38000000.0 * sc[1] * x43 - x43 * x454) *
            (x102 - x340 + (-x66) * (x181 - x453));
  J[85] = 70000000.0 * sc[0] * x473 - 38000000.0 * sc[1] * x226 -
          73400000.0 * sc[1] * x282 + 30000000.0 * sc[2] * x282 -
          80000000.0 * sc[2] * x465 + 80000000.0 * sc[2] * x474 +
          28000000.0 * sc[3] * x473 + x1058 * x465 - x1058 * x474 + x1478 +
          x1484 + x1488 + x1493 + x1498 - x189 * x465 + x189 * x474 -
          x282 * x413 - x282 * x419 + x282 * x428 + x282 * x430 + x417 * x473 +
          (-70000000.0 * sc[0] * x66 + 73400000.0 * sc[1] * x122 -
           30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 -
           30000000.0 * sc[4] * x66 - x122 * x240 + x122 * x413 + x122 * x419 -
           x122 * x428 - x122 * x430 - x417 * x66) *
            (-x465 + x474) +
          (38000000.0 * sc[1] * x43 - x43 * x454) *
            (-x166 + x473 + (-x66) * (-x465 + x474));
  J[99] = sc[0] * x167 - 73400000.0 * sc[1] * x369 - 38000000.0 * sc[1] * x392 +
          80000000.0 * sc[2] * x330 + 30000000.0 * sc[2] * x369 -
          80000000.0 * sc[2] * x477 + 28000000.0 * sc[3] * x482 +
          12000000.0 * sc[4] * x237 +
          3199999999999999.5 * x1055 * x203 * exp(x1044 + x316) - x1058 * x330 +
          x1058 * x477 + x1488 + x1498 + x1515 + x1517 - x369 * x413 -
          x369 * x419 + x369 * x428 + x369 * x430 + x417 * x482 +
          (-70000000.0 * sc[0] * x66 + 73400000.0 * sc[1] * x122 -
           30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 -
           30000000.0 * sc[4] * x66 - x122 * x240 + x122 * x413 + x122 * x419 -
           x122 * x428 - x122 * x430 - x417 * x66) *
            (x330 - x477) +
          (38000000.0 * sc[1] * x43 - x43 * x454) *
            (-x166 + x482 + (-x66) * (x330 - x477));
  J[113] = -4000000.0 * ((sc[1]) * (sc[1])) * x863 - 38000000.0 * sc[1] * x206 -
           73400000.0 * sc[1] * x374 + 30000000.0 * sc[2] * x374 -
           80000000.0 * sc[2] * x488 + 80000000.0 * sc[2] * x494 -
           28000000.0 * sc[3] * x155 + 28000000.0 * sc[3] * x348 +
           x1058 * x488 - x1058 * x494 + x1081 + 44000000000.0 * x1085 -
           44000000000.0 * x1087 + x1221 + x1537 + x1539 - x155 * x417 +
           4000000.0 * x273 * x333 + x348 * x417 - x374 * x413 - x374 * x419 +
           x374 * x428 + x374 * x430 - x982 +
           (-70000000.0 * sc[0] * x66 + 73400000.0 * sc[1] * x122 -
            30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 -
            30000000.0 * sc[4] * x66 - x122 * x240 + x122 * x413 + x122 * x419 -
            x122 * x428 - x122 * x430 - x417 * x66) *
             (-x488 + x494) +
           (38000000.0 * sc[1] * x43 - x43 * x454) *
             (-x155 + x348 + (-x66) * (-x488 + x494));
  J[127] =
    -refCinv * sc[1] * x1228 + 73400000.0 * sc[0] * x306 -
    2000000.0 * ((sc[1]) * (sc[1])) * x863 - 2025000000000.0 * sc[1] * x1180 -
    38000000.0 * sc[1] * x208 - 73400000.0 * sc[1] * x92 +
    80000000.0 * sc[2] * x133 - 80000000.0 * sc[2] * x136 +
    28000000.0 * sc[3] * x350 - 28000000.0 * sc[3] * x353 +
    6.144e+20 * x1047 * x1193 - 6.144e+20 * x1047 * x405 +
    4799999999999999.0 * x1055 * x1162 - 4799999999999999.0 * x1055 * x1166 -
    x1058 * x133 + x1058 * x136 + 2100000.0 * x1075 - 2100000.0 * x1079 +
    x1188 * x124 + 2.5080275229357798e+18 * x1195 * x1197 -
    2.5080275229357798e+18 * x1195 * x90 + x12 + 750000.0 * x1211 -
    750000.0 * x1214 - x124 * x95 + x1306 * (3.0 * x1048 + 0.42 * x1170) +
    x1327 - x147 * (3.0 * x1048 + 0.42 * x1170) + x1541 + x232 +
    2000000.0 * x273 * x333 + 2025000000000.0 * x285 * x393 + x350 * x417 -
    x353 * x417 + x396 - x413 * x92 - x419 * x92 +
    (-70000000.0 * sc[0] * x66 + 73400000.0 * sc[1] * x122 -
     30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 -
     30000000.0 * sc[4] * x66 - x122 * x240 + x122 * x413 + x122 * x419 -
     x122 * x428 - x122 * x430 - x417 * x66) *
      (x133 - x136) +
    (38000000.0 * sc[1] * x43 - x43 * x454) *
      (x350 - x353 + (-x66) * (x133 - x136));
  J[141] = -1100000000.0 * ((sc[1]) * (sc[1])) * x872 - sc[1] * x1246 -
           73400000.0 * sc[1] * x137 - 38000000.0 * sc[1] * x206 -
           30000000.0 * sc[1] * x294 + 30000000.0 * sc[2] * x137 +
           80000000.0 * sc[2] * x150 - 80000000.0 * sc[2] * x170 +
           28000000.0 * sc[3] * x32 - 28000000.0 * sc[3] * x54 - x1058 * x150 +
           x1058 * x170 + 4200000.0 * x1075 - 4200000.0 * x1079 + x1221 +
           x1327 - x137 * x413 - x137 * x419 + x137 * x428 + x137 * x430 +
           x32 * x417 + 1100000000.0 * x333 * exp(-2.0 * logT + x192) + x402 -
           x417 * x54 + x424 +
           (-70000000.0 * sc[0] * x66 + 73400000.0 * sc[1] * x122 -
            30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 -
            30000000.0 * sc[4] * x66 - x122 * x240 + x122 * x413 + x122 * x419 -
            x122 * x428 - x122 * x430 - x417 * x66) *
             (x150 - x170) +
           (38000000.0 * sc[1] * x43 - x43 * x454) *
             (x32 - x54 + (-x66) * (x150 - x170));
  J[155] = 70000000.0 * sc[0] * x196 + 20000000.0 * sc[0] * x229 -
           73400000.0 * sc[1] * x342 - 38000000.0 * sc[1] * x362 -
           80000000.0 * sc[2] * x174 + 80000000.0 * sc[2] * x187 +
           30000000.0 * sc[2] * x342 + 28000000.0 * sc[3] * x196 +
           x1058 * x174 - x1058 * x187 + x1099 + x1488 + x1498 - x174 * x189 +
           x187 * x189 + x196 * x417 + 1350000000000.0 * x203 * x393 -
           x342 * x413 - x342 * x419 + x342 * x428 + x342 * x430 +
           (-70000000.0 * sc[0] * x66 + 73400000.0 * sc[1] * x122 -
            30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 -
            30000000.0 * sc[4] * x66 - x122 * x240 + x122 * x413 + x122 * x419 -
            x122 * x428 - x122 * x430 - x417 * x66) *
             (-x174 + x187) +
           (38000000.0 * sc[1] * x43 - x43 * x454) *
             (-x166 + x196 + (-x66) * (-x174 + x187));
  J[169] = 375000000.0 * refC * sc[6] * x1369 -
           375000000.0 * sc[1] * sc[3] * x1264 - 73400000.0 * sc[1] * x117 -
           38000000.0 * sc[1] * x41 + 30000000.0 * sc[2] * x117 -
           80000000.0 * sc[2] * x168 + 80000000.0 * sc[2] * x186 +
           28000000.0 * sc[3] * x55 - 28000000.0 * sc[3] * x59 + x1058 * x168 -
           x1058 * x186 + x1140 - x117 * x413 - x117 * x419 + x117 * x428 +
           x117 * x430 + x1329 + x16 + x417 * x55 - x417 * x59 +
           (-70000000.0 * sc[0] * x66 + 73400000.0 * sc[1] * x122 -
            30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 -
            30000000.0 * sc[4] * x66 - x122 * x240 + x122 * x413 + x122 * x419 -
            x122 * x428 - x122 * x430 - x417 * x66) *
             (-x168 + x186) +
           (38000000.0 * sc[1] * x43 - x43 * x454) *
             (x55 - x59 + (-x66) * (-x168 + x186));
  J[2] = -60000000.0 * sc[2] * x138 - sc[2] * x177 - 15000000.0 * sc[2] * x194 +
         15000000.0 * sc[2] * x201 - 10000000.0 * sc[2] * x310 +
         80000000.0 * sc[2] * x337 - 80000000.0 * sc[2] * x371 +
         15000000.0 * sc[9] * x247 + 576000.0 * x1147 + 1000000.0 * x1211 -
         1000000.0 * x1214 + x138 * x419 + x138 * x460 - 576000.0 * x23 -
         1204.0 * x444 + 1204.0 * x450 +
         (60000000.0 * sc[2] * x122 + 15000000.0 * sc[2] * x66 - x122 * x419 -
          x122 * x460) *
           (-x337 + x371) +
         (10000000.0 * sc[2] * x43) * (x194 - x201 + (-x66) * (-x337 + x371));
  J[16] = 30000000.0 * sc[10] * x294 + sc[11] * x1287 -
          500000.0 * sc[2] * x13 * x863 - 80000000.0 * sc[2] * x144 +
          15000000.0 * sc[2] * x204 - 60000000.0 * sc[2] * x212 -
          10000000.0 * sc[2] * x233 + 80000000.0 * sc[2] * x386 -
          15000000.0 * sc[2] * x399 + sc[3] * x1260 + sc[4] * x848 +
          sc[6] * x1253 + x1184 + x212 * x419 + x212 * x460 +
          80000000.0 * x64 * x82 +
          (60000000.0 * sc[2] * x122 + 15000000.0 * sc[2] * x66 - x122 * x419 -
           x122 * x460) *
            (x144 - x386) +
          (10000000.0 * sc[2] * x43) * (-x204 + x399 + (-x66) * (x144 - x386));
  J[30] = -sc[0] * x177 - sc[10] * x1217 - sc[11] * x1704 -
          500000.0 * sc[1] * x13 * x863 - 480000.0 * sc[2] * x1696 * x863 -
          15000000.0 * sc[2] * x216 - 60000000.0 * sc[2] * x272 +
          15000000.0 * sc[2] * x278 - 10000000.0 * sc[2] * x378 +
          80000000.0 * sc[2] * x406 - 80000000.0 * sc[2] * x414 -
          sc[4] * x1336 - sc[5] * x1334 - 0.0357 * sc[5] * x1700 -
          20000000.0 * sc[6] - 84300000.0 * sc[7] - sc[8] * x1685 -
          sc[9] * x1688 * x17 + x1184 - 80000000.0 * x164 + 10000000.0 * x241 +
          x272 * x419 + x272 * x460 + 60000000.0 * x311 - 15000000.0 * x52 +
          60000000.0 * x56 + 10000000.0 * x890 +
          (60000000.0 * sc[2] * x122 + 15000000.0 * sc[2] * x66 - x122 * x419 -
           x122 * x460) *
            (-x406 + x414) +
          (10000000.0 * sc[2] * x43) * (x216 - x278 + (-x66) * (-x406 + x414));
  J[44] = sc[1] * x1260 - 15000000.0 * sc[2] * x287 +
          15000000.0 * sc[2] * x319 - 60000000.0 * sc[2] * x358 -
          10000000.0 * sc[2] * x384 + 80000000.0 * sc[2] * x420 -
          80000000.0 * sc[2] * x425 + 240000.0 * x1146 * x1696 +
          240000.0 * x1147 + 500000.0 * x1211 - 500000.0 * x1214 + x1708 +
          x1711 - 240000.0 * x23 + x358 * x419 + x358 * x460 - 3612.0 * x444 +
          3612.0 * x450 +
          (60000000.0 * sc[2] * x122 + 15000000.0 * sc[2] * x66 - x122 * x419 -
           x122 * x460) *
            (-x420 + x425) +
          (10000000.0 * sc[2] * x43) * (x287 - x319 + (-x66) * (-x420 + x425));
  J[58] = 10000000.0 * sc[11] * x219 + sc[1] * x848 - sc[2] * x1336 -
          15000000.0 * sc[2] * x336 + 15000000.0 * sc[2] * x338 -
          60000000.0 * sc[2] * x367 - 10000000.0 * sc[2] * x385 +
          80000000.0 * sc[2] * x431 - 80000000.0 * sc[2] * x78 + sc[7] * x111 +
          30000000.0 * sc[9] * x303 + x1184 + 500000.0 * x1210 * x13 + x1718 +
          0.0714 * x1725 + x367 * x419 + x367 * x460 + x458 * x64 +
          (60000000.0 * sc[2] * x122 + 15000000.0 * sc[2] * x66 - x122 * x419 -
           x122 * x460) *
            (-x431 + x78) +
          (10000000.0 * sc[2] * x43) * (x336 - x338 + (-x66) * (-x431 + x78));
  J[72] = -15000000.0 * sc[2] * x102 - sc[2] * x1334 - 0.0357 * sc[2] * x1700 -
          80000000.0 * sc[2] * x181 + 15000000.0 * sc[2] * x340 -
          60000000.0 * sc[2] * x368 - 10000000.0 * sc[2] * x387 +
          80000000.0 * sc[2] * x453 + 3696000.0 * x1147 + 3000000.0 * x1211 -
          3000000.0 * x1214 - 3696000.0 * x23 + x368 * x419 + x368 * x460 -
          3612.0 * x444 + 3612.0 * x450 +
          (60000000.0 * sc[2] * x122 + 15000000.0 * sc[2] * x66 - x122 * x419 -
           x122 * x460) *
            (x181 - x453) +
          (10000000.0 * sc[2] * x43) * (x102 - x340 + (-x66) * (x181 - x453));
  J[86] = sc[1] * x1253 + 15000000.0 * sc[2] * x166 -
          10000000.0 * sc[2] * x226 - 60000000.0 * sc[2] * x282 +
          80000000.0 * sc[2] * x465 - 15000000.0 * sc[2] * x473 -
          80000000.0 * sc[2] * x474 - 20000000.0 * sc[2] + x1184 + x282 * x419 +
          x282 * x460 +
          (60000000.0 * sc[2] * x122 + 15000000.0 * sc[2] * x66 - x122 * x419 -
           x122 * x460) *
            (-x465 + x474) +
          (10000000.0 * sc[2] * x43) * (-x166 + x473 + (-x66) * (-x465 + x474));
  J[100] = 15000000.0 * sc[2] * x166 - 80000000.0 * sc[2] * x330 -
           60000000.0 * sc[2] * x369 - 10000000.0 * sc[2] * x392 +
           80000000.0 * sc[2] * x477 - 15000000.0 * sc[2] * x482 -
           84300000.0 * sc[2] + sc[4] * x111 + x1184 + x369 * x419 +
           x369 * x460 +
           (60000000.0 * sc[2] * x122 + 15000000.0 * sc[2] * x66 - x122 * x419 -
            x122 * x460) *
             (x330 - x477) +
           (10000000.0 * sc[2] * x43) * (-x166 + x482 + (-x66) * (x330 - x477));
  J[114] =
    15000000.0 * sc[2] * x155 - sc[2] * x1685 - 10000000.0 * sc[2] * x206 -
    15000000.0 * sc[2] * x348 - 60000000.0 * sc[2] * x374 +
    80000000.0 * sc[2] * x488 - 80000000.0 * sc[2] * x494 + 480000.0 * x1147 +
    1000000.0 * x1211 - 1000000.0 * x1214 - 480000.0 * x23 + x374 * x419 +
    x374 * x460 - 1204.0 * x444 + 1204.0 * x450 +
    (60000000.0 * sc[2] * x122 + 15000000.0 * sc[2] * x66 - x122 * x419 -
     x122 * x460) *
      (-x488 + x494) +
    (10000000.0 * sc[2] * x43) * (-x155 + x348 + (-x66) * (-x488 + x494));
  J[128] = 15000000.0 * sc[0] * x247 - 80000000.0 * sc[2] * x133 +
           80000000.0 * sc[2] * x136 - sc[2] * x1688 * x17 -
           10000000.0 * sc[2] * x208 - 15000000.0 * sc[2] * x350 +
           15000000.0 * sc[2] * x353 - 60000000.0 * sc[2] * x92 +
           30000000.0 * sc[4] * x303 + 420000.0 * x1147 + 750000.0 * x1211 -
           750000.0 * x1214 + x1750 - 420000.0 * x23 + x419 * x92 -
           903.0 * x444 + 903.0 * x450 + x460 * x92 +
           (60000000.0 * sc[2] * x122 + 15000000.0 * sc[2] * x66 - x122 * x419 -
            x122 * x460) *
             (x133 - x136) +
           (10000000.0 * sc[2] * x43) * (x350 - x353 + (-x66) * (x133 - x136));
  J[142] = refC * x1688 * x436 + 30000000.0 * sc[1] * x294 - sc[2] * x1217 -
           60000000.0 * sc[2] * x137 - 80000000.0 * sc[2] * x150 +
           80000000.0 * sc[2] * x170 - 10000000.0 * sc[2] * x206 -
           15000000.0 * sc[2] * x32 + 15000000.0 * sc[2] * x54 +
           864000.0 * x1147 + 1000000.0 * x1211 - 1000000.0 * x1214 +
           x137 * x419 + x137 * x460 - 864000.0 * x23 - 2107.0 * x444 +
           2107.0 * x450 +
           (60000000.0 * sc[2] * x122 + 15000000.0 * sc[2] * x66 - x122 * x419 -
            x122 * x460) *
             (x150 - x170) +
           (10000000.0 * sc[2] * x43) * (x32 - x54 + (-x66) * (x150 - x170));
  J[156] =
    sc[1] * x1287 + 15000000.0 * sc[2] * x166 - sc[2] * x1704 +
    80000000.0 * sc[2] * x174 - 80000000.0 * sc[2] * x187 -
    15000000.0 * sc[2] * x196 - 60000000.0 * sc[2] * x342 -
    10000000.0 * sc[2] * x362 + 10000000.0 * sc[4] * x219 + x1184 +
    x342 * x419 + x342 * x460 +
    (60000000.0 * sc[2] * x122 + 15000000.0 * sc[2] * x66 - x122 * x419 -
     x122 * x460) *
      (-x174 + x187) +
    (10000000.0 * sc[2] * x43) * (-x166 + x196 + (-x66) * (-x174 + x187));
  J[170] = -60000000.0 * sc[2] * x117 + 80000000.0 * sc[2] * x168 -
           80000000.0 * sc[2] * x186 - 10000000.0 * sc[2] * x41 -
           15000000.0 * sc[2] * x55 + 15000000.0 * sc[2] * x59 + x117 * x419 +
           x117 * x460 + x1184 +
           (60000000.0 * sc[2] * x122 + 15000000.0 * sc[2] * x66 - x122 * x419 -
            x122 * x460) *
             (-x168 + x186) +
           (10000000.0 * sc[2] * x43) * (x55 - x59 + (-x66) * (-x168 + x186));
  J[3] = -sc[3] * x158 - 40000000.0 * sc[3] * x194 + 40000000.0 * sc[3] * x201 -
         x106 * x310 + x1081 - 288000.0 * x1147 - x138 * x463 + x138 * x472 +
         x138 * x492 + x1774 * x337 - x1774 * x371 + 288000.0 * x23 +
         (40000000.0 * sc[3] * x66 + x122 * x463 - x122 * x472 - x122 * x492) *
           (-x337 + x371) +
         (x106 * x43) * (x194 - x201 + (-x66) * (-x337 + x371));
  J[17] = refCinv * sc[9] * x1228 + 40000000.0 * sc[3] * x204 -
          40000000.0 * sc[3] * x399 + sc[6] * x846 - x106 * x233 + x1081 +
          x1271 - x144 * x1774 + x1774 * x386 + x1790 - x212 * x463 +
          x212 * x472 + x212 * x492 +
          (40000000.0 * sc[3] * x66 + x122 * x463 - x122 * x472 - x122 * x492) *
            (x144 - x386) +
          (x106 * x43) * (-x204 + x399 + (-x66) * (x144 - x386));
  J[31] = sc[10] * x1217 + 240000.0 * sc[2] * x1696 * x863 -
          40000000.0 * sc[3] * x216 + 40000000.0 * sc[3] * x278 +
          sc[4] * x1336 + 20000000.0 * sc[6] - x106 * x378 + x1081 +
          x1774 * x406 - x1774 * x414 + x1790 - x272 * x463 + x272 * x472 +
          x272 * x492 +
          (40000000.0 * sc[3] * x66 + x122 * x463 - x122 * x472 - x122 * x492) *
            (-x406 + x414) +
          (x106 * x43) * (x216 - x278 + (-x66) * (-x406 + x414));
  J[45] = -sc[0] * x158 - sc[11] * x1825 - 40000000.0 * sc[3] * x287 +
          40000000.0 * sc[3] * x319 - sc[5] * x1804 - sc[7] * x1818 -
          sc[8] * x1800 - x106 * x384 -
          18000000.0 * x1142 * exp(-452.89758014888923 * invT) -
          120000.0 * x1146 * x1696 + x1378 -
          13200000.0 * x164 * exp(-754.82930024814868 * invT) - x1708 - x1711 +
          x1774 * x420 - x1774 * x425 + x1790 - x358 * x463 + x358 * x472 +
          x358 * x492 - 40000000.0 * x52 -
          7600000.0 * x64 * exp(-201.28781339950632 * invT) +
          (40000000.0 * sc[3] * x66 + x122 * x463 - x122 * x472 - x122 * x492) *
            (-x420 + x425) +
          (x106 * x43) * (x287 - x319 + (-x66) * (-x420 + x425));
  J[59] = sc[11] * x1835 + sc[2] * x1336 - 40000000.0 * sc[3] * x336 +
          40000000.0 * sc[3] * x338 - x106 * x385 + x1081 - x1718 +
          x1774 * x431 - x1774 * x78 + x1790 + x1829 +
          28000000.0 * x260 * x261 - x367 * x463 + x367 * x472 + x367 * x492 +
          x486 * x64 +
          (40000000.0 * sc[3] * x66 + x122 * x463 - x122 * x472 - x122 * x492) *
            (-x431 + x78) +
          (x106 * x43) * (x336 - x338 + (-x66) * (-x431 + x78));
  J[73] = refC * sc[6] * x1443 - sc[1] * sc[3] * x1268 -
          40000000.0 * sc[3] * x102 - sc[3] * x1804 +
          40000000.0 * sc[3] * x340 + 12000000.0 * sc[9] * x244 - x106 * x387 -
          1848000.0 * x1147 - x1774 * x181 + x1774 * x453 + 1848000.0 * x23 -
          x368 * x463 + x368 * x472 + x368 * x492 +
          (40000000.0 * sc[3] * x66 + x122 * x463 - x122 * x472 - x122 * x492) *
            (x181 - x453) +
          (x106 * x43) * (x102 - x340 + (-x66) * (x181 - x453));
  J[87] = sc[11] * x87 + sc[1] * x846 + 20000000.0 * sc[2] +
          40000000.0 * sc[3] * x166 - 40000000.0 * sc[3] * x473 +
          1000000.0 * sc[7] + sc[9] * x280 - x106 * x226 + x1081 + x1484 +
          x1774 * x465 - x1774 * x474 + x1790 + x1855 - x282 * x463 +
          x282 * x472 + x282 * x492 + x464 * x64 +
          (40000000.0 * sc[3] * x66 + x122 * x463 - x122 * x472 - x122 * x492) *
            (-x465 + x474) +
          (x106 * x43) * (-x166 + x473 + (-x66) * (-x465 + x474));
  J[101] =
    40000000.0 * sc[3] * x166 - sc[3] * x1818 - 40000000.0 * sc[3] * x482 +
    1000000.0 * sc[6] - x106 * x392 + x1081 - x1774 * x330 + x1774 * x477 +
    x1790 - x369 * x463 + x369 * x472 + x369 * x492 +
    (40000000.0 * sc[3] * x66 + x122 * x463 - x122 * x472 - x122 * x492) *
      (x330 - x477) +
    (x106 * x43) * (-x166 + x482 + (-x66) * (x330 - x477));
  J[115] =
    40000000.0 * sc[3] * x155 - sc[3] * x1800 - 40000000.0 * sc[3] * x348 -
    x106 * x206 + x1081 - 240000.0 * x1147 + x1774 * x488 - x1774 * x494 +
    240000.0 * x23 - x374 * x463 + x374 * x472 + x374 * x492 +
    (40000000.0 * sc[3] * x66 + x122 * x463 - x122 * x472 - x122 * x492) *
      (-x488 + x494) +
    (x106 * x43) * (-x155 + x348 + (-x66) * (-x488 + x494));
  J[129] =
    refCinv * sc[1] * x1228 - 40000000.0 * sc[3] * x350 +
    40000000.0 * sc[3] * x353 + 12000000.0 * sc[5] * x244 + sc[6] * x280 -
    x106 * x208 + 2100000.0 * x1075 - 2100000.0 * x1079 - 210000.0 * x1147 -
    x133 * x1774 + x136 * x1774 - x1750 + 210000.0 * x23 - x463 * x92 +
    x472 * x92 + x492 * x92 +
    (40000000.0 * sc[3] * x66 + x122 * x463 - x122 * x472 - x122 * x492) *
      (x133 - x136) +
    (x106 * x43) * (x350 - x353 + (-x66) * (x133 - x136));
  J[143] =
    sc[2] * x1217 - 40000000.0 * sc[3] * x32 + 40000000.0 * sc[3] * x54 -
    x106 * x206 + 4200000.0 * x1075 - 4200000.0 * x1079 - 432000.0 * x1147 -
    x137 * x463 + x137 * x472 + x137 * x492 - x150 * x1774 + x170 * x1774 +
    432000.0 * x23 +
    (40000000.0 * sc[3] * x66 + x122 * x463 - x122 * x472 - x122 * x492) *
      (x150 - x170) +
    (x106 * x43) * (x32 - x54 + (-x66) * (x150 - x170));
  J[157] =
    40000000.0 * sc[3] * x166 - sc[3] * x1825 - 40000000.0 * sc[3] * x196 +
    sc[4] * x1835 + sc[6] * x87 - x106 * x362 + x1081 + x174 * x1774 -
    x1774 * x187 + x1790 - x342 * x463 + x342 * x472 + x342 * x492 +
    (40000000.0 * sc[3] * x66 + x122 * x463 - x122 * x472 - x122 * x492) *
      (-x174 + x187) +
    (x106 * x43) * (-x166 + x196 + (-x66) * (-x174 + x187));
  J[171] =
    375000000.0 * refC * sc[6] * x1369 - 375000000.0 * sc[1] * sc[3] * x1264 -
    40000000.0 * sc[3] * x55 + 40000000.0 * sc[3] * x59 - x106 * x41 -
    x117 * x463 + x117 * x472 + x117 * x492 + x168 * x1774 - x1774 * x186 +
    x1790 +
    (40000000.0 * sc[3] * x66 + x122 * x463 - x122 * x472 - x122 * x492) *
      (-x168 + x186) +
    (x106 * x43) * (x55 - x59 + (-x66) * (-x168 + x186));
  J[4] = 30000000.0 * sc[2] * x138 + 10000000.0 * sc[2] * x310 -
         50000000.0 * sc[4] * x138 - 30000000.0 * sc[4] * x194 +
         30000000.0 * sc[4] * x201 - 5000000.0 * sc[4] * x310 +
         20000000.0 * sc[4] * x337 - 20000000.0 * sc[4] * x371 -
         20000000.0 * sc[6] * x337 + 20000000.0 * sc[6] * x371 + x1089 -
         1000000.0 * x1211 + 1000000.0 * x1214 + x126 * x138 - x138 * x460 -
         x138 * x492 - x1774 * x337 + x1774 * x371 - x182 + x1944 +
         (-30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 +
          50000000.0 * sc[4] * x122 + 30000000.0 * sc[4] * x66 - x122 * x126 +
          x122 * x460 + x122 * x492 - x38 * x66) *
           (-x337 + x371) +
         (-12000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 +
          5000000.0 * sc[4] * x43) *
           (x194 - x201 + (-x66) * (-x337 + x371));
  J[18] =
    -refCinv * sc[9] * x1228 + sc[10] * x1246 + 30000000.0 * sc[11] * x255 +
    20000000.0 * sc[11] * x313 + 500000.0 * sc[2] * x13 * x863 +
    30000000.0 * sc[2] * x212 + 10000000.0 * sc[2] * x233 + sc[3] * x1260 -
    20000000.0 * sc[4] * x144 + 30000000.0 * sc[4] * x204 -
    50000000.0 * sc[4] * x212 - 5000000.0 * sc[4] * x233 +
    20000000.0 * sc[4] * x386 - 30000000.0 * sc[4] * x399 + sc[5] * x870 +
    20000000.0 * sc[6] * x144 - 20000000.0 * sc[6] * x386 +
    268000000.0 * sc[6] * exp(-319.5444037717163 * invT) + x126 * x212 + x1280 +
    x144 * x1774 - x1774 * x386 + x1948 + x1954 - x212 * x460 - x212 * x492 +
    (-30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 +
     50000000.0 * sc[4] * x122 + 30000000.0 * sc[4] * x66 - x122 * x126 +
     x122 * x460 + x122 * x492 - x38 * x66) *
      (x144 - x386) +
    (-12000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 +
     5000000.0 * sc[4] * x43) *
      (-x204 + x399 + (-x66) * (x144 - x386));
  J[32] = sc[0] * x177 + sc[11] * x1704 + 500000.0 * sc[1] * x13 * x863 +
          28000000.0 * sc[3] * x216 - 28000000.0 * sc[3] * x278 -
          sc[4] * x1336 - 30000000.0 * sc[4] * x216 -
          50000000.0 * sc[4] * x272 + 30000000.0 * sc[4] * x278 -
          5000000.0 * sc[4] * x378 + 20000000.0 * sc[4] * x406 -
          20000000.0 * sc[4] * x414 + 0.0714 * sc[5] * x1700 +
          20000000.0 * sc[6] + x1349 - x1774 * x406 + x1774 * x414 + x1948 +
          x1966 + x1970 - x272 * x460 - x272 * x492 +
          (-30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 +
           50000000.0 * sc[4] * x122 + 30000000.0 * sc[4] * x66 - x122 * x126 +
           x122 * x460 + x122 * x492 - x38 * x66) *
            (-x406 + x414) +
          (-12000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 +
           5000000.0 * sc[4] * x43) *
            (x216 - x278 + (-x66) * (-x406 + x414));
  J[46] = sc[1] * x1260 + 30000000.0 * sc[2] * x358 +
          28000000.0 * sc[3] * x287 - 28000000.0 * sc[3] * x319 -
          30000000.0 * sc[4] * x287 + 30000000.0 * sc[4] * x319 -
          50000000.0 * sc[4] * x358 - 5000000.0 * sc[4] * x384 +
          20000000.0 * sc[4] * x420 - 20000000.0 * sc[4] * x425 +
          sc[5] * x1804 + 13200000.0 * x164 * exp(-754.82930024814868 * invT) -
          x1711 - x1774 * x420 + x1774 * x425 + x1948 + x1977 + x1981 -
          x358 * x460 - x358 * x492 + 28000000.0 * x52 +
          (-30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 +
           50000000.0 * sc[4] * x122 + 30000000.0 * sc[4] * x66 - x122 * x126 +
           x122 * x460 + x122 * x492 - x38 * x66) *
            (-x420 + x425) +
          (-12000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 +
           5000000.0 * sc[4] * x43) *
            (x287 - x319 + (-x66) * (-x420 + x425));
  J[60] = -sc[10] * x1995 - sc[2] * x1336 + 30000000.0 * sc[2] * x367 -
          30000000.0 * sc[4] * x336 + 30000000.0 * sc[4] * x338 -
          50000000.0 * sc[4] * x367 - 5000000.0 * sc[4] * x385 +
          20000000.0 * sc[4] * x431 - 20000000.0 * sc[4] * x78 -
          30000000.0 * sc[9] * x303 - 500000.0 * x1210 * x13 - x1387 -
          536000000.0 * x1389 + x1416 - 20000000.0 * x164 - x1718 -
          0.1428 * x1725 - x1774 * x431 + x1774 * x78 - x1829 + x1948 - x1985 +
          x2006 + x2013 + 5000000.0 * x241 - 28000000.0 * x260 * x261 +
          50000000.0 * x311 - x367 * x460 - x367 * x492 - x458 * x64 -
          x486 * x64 - 30000000.0 * x52 + 50000000.0 * x56 + 5000000.0 * x890 -
          x919 +
          (-30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 +
           50000000.0 * sc[4] * x122 + 30000000.0 * sc[4] * x66 - x122 * x126 +
           x122 * x460 + x122 * x492 - x38 * x66) *
            (-x431 + x78) +
          (-12000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 +
           5000000.0 * sc[4] * x43) *
            (x336 - x338 + (-x66) * (-x431 + x78));
  J[74] = 5000000.0 * sc[11] * x222 + sc[1] * x870 + 0.0714 * sc[2] * x1700 +
          30000000.0 * sc[2] * x368 + sc[3] * x1804 -
          30000000.0 * sc[4] * x102 - 20000000.0 * sc[4] * x181 +
          30000000.0 * sc[4] * x340 - 50000000.0 * sc[4] * x368 -
          5000000.0 * sc[4] * x387 + 20000000.0 * sc[4] * x453 + sc[7] * x45 +
          50000000.0 * sc[9] * x300 - 3000000.0 * x1211 + 3000000.0 * x1214 +
          x1463 + x1774 * x181 - x1774 * x453 + x2027 + x2032 - x368 * x460 -
          x368 * x492 +
          (-30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 +
           50000000.0 * sc[4] * x122 + 30000000.0 * sc[4] * x66 - x122 * x126 +
           x122 * x460 + x122 * x492 - x38 * x66) *
            (x181 - x453) +
          (-12000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 +
           5000000.0 * sc[4] * x43) *
            (x102 - x340 + (-x66) * (x181 - x453));
  J[88] = 268000000.0 * sc[1] * exp(-319.5444037717163 * invT) +
          30000000.0 * sc[2] * x282 + 20000000.0 * sc[2] +
          28000000.0 * sc[3] * x473 + 30000000.0 * sc[4] * x166 -
          5000000.0 * sc[4] * x226 - 50000000.0 * sc[4] * x282 +
          20000000.0 * sc[4] * x465 - 30000000.0 * sc[4] * x473 -
          20000000.0 * sc[4] * x474 + sc[9] * x2036 + x1488 - x1774 * x465 +
          x1774 * x474 - x1855 + x1948 + x2044 + x2049 - x282 * x460 -
          x282 * x492 +
          (-30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 +
           50000000.0 * sc[4] * x122 + 30000000.0 * sc[4] * x66 - x122 * x126 +
           x122 * x460 + x122 * x492 - x38 * x66) *
            (-x465 + x474) +
          (-12000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 +
           5000000.0 * sc[4] * x43) *
            (-x166 + x473 + (-x66) * (-x465 + x474));
  J[102] = 30000000.0 * sc[2] * x369 + 28000000.0 * sc[3] * x482 +
           30000000.0 * sc[4] * x166 - 20000000.0 * sc[4] * x330 -
           50000000.0 * sc[4] * x369 - 5000000.0 * sc[4] * x392 +
           20000000.0 * sc[4] * x477 - 30000000.0 * sc[4] * x482 + sc[5] * x45 +
           x1488 - x166 * x38 + x1774 * x330 - x1774 * x477 + x1948 + x2057 +
           x2063 - x369 * x460 - x369 * x492 +
           (-30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 +
            50000000.0 * sc[4] * x122 + 30000000.0 * sc[4] * x66 - x122 * x126 +
            x122 * x460 + x122 * x492 - x38 * x66) *
             (x330 - x477) +
           (-12000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 +
            5000000.0 * sc[4] * x43) *
             (-x166 + x482 + (-x66) * (x330 - x477));
  J[116] = 12000000.0 * sc[1] * x206 + 10000000.0 * sc[2] * x206 +
           30000000.0 * sc[2] * x374 - 28000000.0 * sc[3] * x155 +
           28000000.0 * sc[3] * x348 + 30000000.0 * sc[4] * x155 -
           5000000.0 * sc[4] * x206 - 30000000.0 * sc[4] * x348 -
           50000000.0 * sc[4] * x374 + 20000000.0 * sc[4] * x488 -
           20000000.0 * sc[4] * x494 - 20000000.0 * sc[6] * x488 +
           20000000.0 * sc[6] * x494 + 44000000000.0 * x1085 -
           44000000000.0 * x1087 - 1000000.0 * x1211 + 1000000.0 * x1214 +
           x126 * x374 - x1774 * x488 + x1774 * x494 - x2064 + x2078 -
           x374 * x460 - x374 * x492 +
           (-30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 +
            50000000.0 * sc[4] * x122 + 30000000.0 * sc[4] * x66 - x122 * x126 +
            x122 * x460 + x122 * x492 - x38 * x66) *
             (-x488 + x494) +
           (-12000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 +
            5000000.0 * sc[4] * x43) *
             (-x155 + x348 + (-x66) * (-x488 + x494));
  J[130] = -refCinv * sc[1] * x1228 + 10000000.0 * sc[2] * x208 +
           30000000.0 * sc[2] * x92 + 28000000.0 * sc[3] * x350 -
           28000000.0 * sc[3] * x353 - 20000000.0 * sc[4] * x133 +
           20000000.0 * sc[4] * x136 - 5000000.0 * sc[4] * x208 -
           30000000.0 * sc[4] * x303 - 30000000.0 * sc[4] * x350 +
           30000000.0 * sc[4] * x353 - 50000000.0 * sc[4] * x92 +
           sc[5] * x130 * x92 + 50000000.0 * sc[5] * x300 +
           20000000.0 * sc[6] * x133 - 20000000.0 * sc[6] * x136 +
           sc[6] * x2036 - 750000.0 * x1211 + 750000.0 * x1214 + x1327 +
           x133 * x1774 - x136 * x1774 - x1541 + x2088 - x460 * x92 -
           x492 * x92 +
           (-30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 +
            50000000.0 * sc[4] * x122 + 30000000.0 * sc[4] * x66 - x122 * x126 +
            x122 * x460 + x122 * x492 - x38 * x66) *
             (x133 - x136) +
           (-12000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 +
            5000000.0 * sc[4] * x43) *
             (x350 - x353 + (-x66) * (x133 - x136));
  J[144] = sc[1] * x1246 + 12000000.0 * sc[1] * x206 +
           30000000.0 * sc[2] * x137 + 10000000.0 * sc[2] * x206 +
           28000000.0 * sc[3] * x32 - 28000000.0 * sc[3] * x54 -
           50000000.0 * sc[4] * x137 - 20000000.0 * sc[4] * x150 +
           20000000.0 * sc[4] * x170 - sc[4] * x1995 -
           5000000.0 * sc[4] * x206 - 30000000.0 * sc[4] * x32 +
           30000000.0 * sc[4] * x54 + 20000000.0 * sc[6] * x150 -
           20000000.0 * sc[6] * x170 - 1000000.0 * x1211 + 1000000.0 * x1214 +
           x126 * x137 + x1327 - x137 * x460 - x137 * x492 + x150 * x1774 +
           x150 * x1940 - x170 * x1774 - x170 * x1940 + x32 * x38 - x38 * x54 +
           (-30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 +
            50000000.0 * sc[4] * x122 + 30000000.0 * sc[4] * x66 - x122 * x126 +
            x122 * x460 + x122 * x492 - x38 * x66) *
             (x150 - x170) +
           (-12000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 +
            5000000.0 * sc[4] * x43) *
             (x32 - x54 + (-x66) * (x150 - x170));
  J[158] = 30000000.0 * sc[1] * x255 + 20000000.0 * sc[1] * x313 +
           12000000.0 * sc[1] * x362 + sc[2] * x1704 +
           30000000.0 * sc[2] * x342 + 28000000.0 * sc[3] * x196 +
           30000000.0 * sc[4] * x166 + 20000000.0 * sc[4] * x174 -
           20000000.0 * sc[4] * x187 - 30000000.0 * sc[4] * x196 -
           50000000.0 * sc[4] * x342 - 5000000.0 * sc[4] * x362 +
           5000000.0 * sc[5] * x222 + x1488 - x166 * x38 - x174 * x1774 -
           x174 * x1940 + x1774 * x187 + x187 * x1940 + x1948 + x196 * x38 +
           x2118 - x342 * x460 - x342 * x492 +
           (-30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 +
            50000000.0 * sc[4] * x122 + 30000000.0 * sc[4] * x66 - x122 * x126 +
            x122 * x460 + x122 * x492 - x38 * x66) *
             (-x174 + x187) +
           (-12000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 +
            5000000.0 * sc[4] * x43) *
             (-x166 + x196 + (-x66) * (-x174 + x187));
  J[172] = 30000000.0 * sc[2] * x117 + 10000000.0 * sc[2] * x41 +
           28000000.0 * sc[3] * x55 - 28000000.0 * sc[3] * x59 -
           50000000.0 * sc[4] * x117 + 20000000.0 * sc[4] * x168 -
           20000000.0 * sc[4] * x186 - 5000000.0 * sc[4] * x41 -
           30000000.0 * sc[4] * x55 + 30000000.0 * sc[4] * x59 -
           20000000.0 * sc[6] * x168 + 20000000.0 * sc[6] * x186 + x117 * x126 -
           x117 * x460 - x117 * x492 - x168 * x1774 + x1774 * x186 + x1948 +
           x2129 +
           (-30000000.0 * sc[2] * x122 - 28000000.0 * sc[3] * x66 +
            50000000.0 * sc[4] * x122 + 30000000.0 * sc[4] * x66 - x122 * x126 +
            x122 * x460 + x122 * x492 - x38 * x66) *
             (-x168 + x186) +
           (-12000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 +
            5000000.0 * sc[4] * x43) *
             (x55 - x59 + (-x66) * (-x168 + x186));
  J[5] = 6000000.0 * sc[1] * x310 + 12000000.0 * sc[3] * x194 -
         12000000.0 * sc[3] * x201 + 50000000.0 * sc[4] * x138 +
         5000000.0 * sc[4] * x310 - 16060000000.0 * x1085 +
         16060000000.0 * x1087 - x126 * x138 + x182 - x194 * x38 - x194 * x417 +
         x1940 * x337 - x1940 * x371 + x201 * x38 + x201 * x417 +
         (-12000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 + x122 * x126 +
          x38 * x66 + x417 * x66) *
           (-x337 + x371) +
         (-6000000.0 * sc[1] * x43 - 5000000.0 * sc[4] * x43) *
           (x194 - x201 + (-x66) * (-x337 + x371));
  J[19] = 6000000.0 * sc[1] * x233 - 12000000.0 * sc[3] * x204 +
          12000000.0 * sc[3] * x399 + sc[4] * x1278 * x872 +
          50000000.0 * sc[4] * x212 + 5000000.0 * sc[4] * x233 - sc[5] * x870 +
          sc[6] * x1253 - x126 * x212 - x144 * x1940 + x1940 * x386 +
          x204 * x38 + x204 * x417 + x2130 - 6000000.0 * x241 - x38 * x399 -
          x399 * x417 - 6000000.0 * x890 +
          (-12000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 + x122 * x126 +
           x38 * x66 + x417 * x66) *
            (x144 - x386) +
          (-6000000.0 * sc[1] * x43 - 5000000.0 * sc[4] * x43) *
            (-x204 + x399 + (-x66) * (x144 - x386));
  J[33] = 6000000.0 * sc[1] * x378 + 12000000.0 * sc[3] * x216 -
          12000000.0 * sc[3] * x278 + 50000000.0 * sc[4] * x272 +
          5000000.0 * sc[4] * x378 - sc[5] * x1334 - 0.0357 * sc[5] * x1700 -
          x126 * x272 + x1940 * x406 - x1940 * x414 + x2130 - x216 * x38 -
          x216 * x417 + x278 * x38 + x278 * x417 +
          (-12000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 + x122 * x126 +
           x38 * x66 + x417 * x66) *
            (-x406 + x414) +
          (-6000000.0 * sc[1] * x43 - 5000000.0 * sc[4] * x43) *
            (x216 - x278 + (-x66) * (-x406 + x414));
  J[47] = 6000000.0 * sc[1] * x384 + 12000000.0 * sc[3] * x287 -
          12000000.0 * sc[3] * x319 + 50000000.0 * sc[4] * x358 +
          5000000.0 * sc[4] * x384 - sc[5] * x1804 - x126 * x358 +
          x1940 * x420 - x1940 * x425 + x2130 - x287 * x38 - x287 * x417 +
          x319 * x38 + x319 * x417 + 12000000.0 * x52 +
          (-12000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 + x122 * x126 +
           x38 * x66 + x417 * x66) *
            (-x420 + x425) +
          (-6000000.0 * sc[1] * x43 - 5000000.0 * sc[4] * x43) *
            (x287 - x319 + (-x66) * (-x420 + x425));
  J[61] = sc[11] * x2009 + sc[1] * x1278 * x872 + 6000000.0 * sc[1] * x385 +
          12000000.0 * sc[3] * x336 - 12000000.0 * sc[3] * x338 +
          50000000.0 * sc[4] * x367 + 5000000.0 * sc[4] * x385 + sc[7] * x2000 +
          25010000.0 * sc[7] - x126 * x367 + 0.0714 * x1725 + x1829 +
          x1940 * x431 - x1940 * x78 + x1985 + x2130 - 5000000.0 * x241 -
          50000000.0 * x311 - x336 * x38 - x336 * x417 + x338 * x38 +
          x338 * x417 - 50000000.0 * x56 - 5000000.0 * x890 + x919 +
          (-12000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 + x122 * x126 +
           x38 * x66 + x417 * x66) *
            (-x431 + x78) +
          (-6000000.0 * sc[1] * x43 - 5000000.0 * sc[4] * x43) *
            (x336 - x338 + (-x66) * (-x431 + x78));
  J[75] = -refC * x1084 * x1278 - 5000000.0 * sc[11] * x222 +
          6000000.0 * sc[1] * x387 - sc[1] * x870 - sc[2] * x1334 -
          0.0357 * sc[2] * x1700 + 12000000.0 * sc[3] * x102 - sc[3] * x1804 -
          12000000.0 * sc[3] * x340 + 50000000.0 * sc[4] * x368 +
          5000000.0 * sc[4] * x387 - sc[7] * x45 - 12000000.0 * sc[9] * x244 -
          50000000.0 * sc[9] * x300 - x102 * x38 - x102 * x417 -
          80300000000.0 * x1085 + 80300000000.0 * x1087 - x126 * x368 -
          x130 * x64 - x164 * x1939 - x181 * x1940 + x1940 * x453 -
          6000000.0 * x2 * x52 + x340 * x38 + x340 * x417 -
          25010000.0 * x47 * x52 +
          (-12000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 + x122 * x126 +
           x38 * x66 + x417 * x66) *
            (x181 - x453) +
          (-6000000.0 * sc[1] * x43 - 5000000.0 * sc[4] * x43) *
            (x102 - x340 + (-x66) * (x181 - x453));
  J[89] = sc[1] * x1253 + 6000000.0 * sc[1] * x226 + 12000000.0 * sc[3] * x473 +
          5000000.0 * sc[4] * x226 + 50000000.0 * sc[4] * x282 - x126 * x282 +
          x1855 + x1940 * x465 - x1940 * x474 + x2136 - x38 * x473 -
          x417 * x473 +
          (-12000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 + x122 * x126 +
           x38 * x66 + x417 * x66) *
            (-x465 + x474) +
          (-6000000.0 * sc[1] * x43 - 5000000.0 * sc[4] * x43) *
            (-x166 + x473 + (-x66) * (-x465 + x474));
  J[103] = 6000000.0 * sc[1] * x392 + 12000000.0 * sc[3] * x482 +
           sc[4] * x2000 + 50000000.0 * sc[4] * x369 +
           5000000.0 * sc[4] * x392 + 25010000.0 * sc[4] - sc[5] * x45 -
           x126 * x369 - x1940 * x330 + x1940 * x477 + x2136 - x38 * x482 -
           x417 * x482 +
           (-12000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 +
            x122 * x126 + x38 * x66 + x417 * x66) *
             (x330 - x477) +
           (-6000000.0 * sc[1] * x43 - 5000000.0 * sc[4] * x43) *
             (-x166 + x482 + (-x66) * (x330 - x477));
  J[117] = 6000000.0 * sc[1] * x206 - 12000000.0 * sc[3] * x155 +
           12000000.0 * sc[3] * x348 + 5000000.0 * sc[4] * x206 +
           50000000.0 * sc[4] * x374 - 44000000000.0 * x1085 +
           44000000000.0 * x1087 - x126 * x374 + x155 * x38 + x155 * x417 +
           x1940 * x488 - x1940 * x494 + x2064 - x348 * x38 - x348 * x417 +
           (-12000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 +
            x122 * x126 + x38 * x66 + x417 * x66) *
             (-x488 + x494) +
           (-6000000.0 * sc[1] * x43 - 5000000.0 * sc[4] * x43) *
             (-x155 + x348 + (-x66) * (-x488 + x494));
  J[131] = 6000000.0 * sc[1] * x208 + 12000000.0 * sc[3] * x350 -
           12000000.0 * sc[3] * x353 + 5000000.0 * sc[4] * x208 +
           50000000.0 * sc[4] * x92 - sc[5] * x130 * x92 -
           12000000.0 * sc[5] * x244 - 50000000.0 * sc[5] * x300 -
           x133 * x1940 + x136 * x1940 + x2130 - x350 * x38 - x350 * x417 +
           x353 * x38 + x353 * x417 +
           (-12000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 +
            x122 * x126 + x38 * x66 + x417 * x66) *
             (x133 - x136) +
           (-6000000.0 * sc[1] * x43 - 5000000.0 * sc[4] * x43) *
             (x350 - x353 + (-x66) * (x133 - x136));
  J[145] = 6000000.0 * sc[1] * x206 + 12000000.0 * sc[3] * x32 -
           12000000.0 * sc[3] * x54 + 50000000.0 * sc[4] * x137 +
           5000000.0 * sc[4] * x206 - x126 * x137 - x150 * x1940 +
           x170 * x1940 + x2130 - x32 * x38 - x32 * x417 + x38 * x54 +
           x417 * x54 +
           (-12000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 +
            x122 * x126 + x38 * x66 + x417 * x66) *
             (x150 - x170) +
           (-6000000.0 * sc[1] * x43 - 5000000.0 * sc[4] * x43) *
             (x32 - x54 + (-x66) * (x150 - x170));
  J[159] = 6000000.0 * sc[1] * x362 + 12000000.0 * sc[3] * x196 +
           sc[4] * x2009 + 50000000.0 * sc[4] * x342 +
           5000000.0 * sc[4] * x362 - 5000000.0 * sc[5] * x222 - x126 * x342 +
           x174 * x1940 - x187 * x1940 - x196 * x38 - x196 * x417 + x2136 +
           (-12000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 +
            x122 * x126 + x38 * x66 + x417 * x66) *
             (-x174 + x187) +
           (-6000000.0 * sc[1] * x43 - 5000000.0 * sc[4] * x43) *
             (-x166 + x196 + (-x66) * (-x174 + x187));
  J[173] = 6000000.0 * sc[1] * x41 + 12000000.0 * sc[3] * x55 -
           12000000.0 * sc[3] * x59 + 50000000.0 * sc[4] * x117 +
           5000000.0 * sc[4] * x41 - x117 * x126 + x168 * x1940 - x186 * x1940 +
           x2130 - x38 * x55 + x38 * x59 - x417 * x55 + x417 * x59 +
           (-12000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 +
            x122 * x126 + x38 * x66 + x417 * x66) *
             (-x168 + x186) +
           (-6000000.0 * sc[1] * x43 - 5000000.0 * sc[4] * x43) *
             (x55 - x59 + (-x66) * (-x168 + x186));
  J[6] = sc[3] * x158 + 20000000.0 * sc[6] * x337 - 20000000.0 * sc[6] * x371 +
         x106 * x310 + x138 * x463 - x138 * x472 + x2141 +
         (-x122 * x463 + x122 * x472) * (-x337 + x371) +
         (-x106 * x43) * (x194 - x201 + (-x66) * (-x337 + x371));
  J[20] = 375000000.0 * sc[12] * sc[3] * x1264 +
          300000000.0 * ((sc[3]) * (sc[3])) * x1264 + sc[3] * sc[5] * x1268 +
          sc[3] * x1256 * exp(-0.86 * logT) - 20000000.0 * sc[6] * x144 +
          20000000.0 * sc[6] * x386 + x106 * x233 + x1255 + x212 * x463 -
          x212 * x472 + x2141 + (-x122 * x463 + x122 * x472) * (x144 - x386) +
          (-x106 * x43) * (-x204 + x399 + (-x66) * (x144 - x386));
  J[34] = sc[5] * x1334 + 20000000.0 * sc[6] * x406 -
          20000000.0 * sc[6] * x414 - 20000000.0 * sc[6] + x106 * x378 + x2141 +
          x272 * x463 - x272 * x472 +
          (-x122 * x463 + x122 * x472) * (-x406 + x414) +
          (-x106 * x43) * (x216 - x278 + (-x66) * (-x406 + x414));
  J[48] =
    -300000000.0 * refC * sc[6] * x1369 + sc[0] * x158 + sc[11] * x1825 +
    375000000.0 * sc[12] * sc[1] * x1264 + 600000000.0 * sc[1] * sc[3] * x1264 +
    sc[1] * sc[5] * x1268 + sc[1] * x1256 * exp(-0.86 * logT) + sc[5] * x1804 +
    20000000.0 * sc[6] * x420 - 20000000.0 * sc[6] * x425 + sc[8] * x1800 +
    x106 * x384 + 18000000.0 * x1142 * exp(-452.89758014888923 * invT) + x1711 +
    x358 * x463 - x358 * x472 +
    7600000.0 * x64 * exp(-201.28781339950632 * invT) +
    (-x122 * x463 + x122 * x472) * (-x420 + x425) +
    (-x106 * x43) * (x287 - x319 + (-x66) * (-x420 + x425));
  J[62] = sc[10] * x1995 + 20000000.0 * sc[11] * x324 +
          20000000.0 * sc[6] * x431 - 20000000.0 * sc[6] * x78 + x106 * x385 +
          268000000.0 * x1389 + x1718 - x1829 + x2141 + x367 * x463 -
          x367 * x472 + (-x122 * x463 + x122 * x472) * (-x431 + x78) +
          (-x106 * x43) * (x336 - x338 + (-x66) * (-x431 + x78));
  J[76] = -refC * sc[6] * x1443 + sc[1] * sc[3] * x1268 + sc[2] * x1334 +
          sc[3] * x1804 - 20000000.0 * sc[6] * x181 +
          20000000.0 * sc[6] * x453 + x106 * x387 + x368 * x463 - x368 * x472 +
          (-x122 * x463 + x122 * x472) * (x181 - x453) +
          (-x106 * x43) * (x102 - x340 + (-x66) * (x181 - x453));
  J[90] = -375000000.0 * refC * sc[12] * x1369 -
          300000000.0 * refC * sc[3] * x1369 - refC * sc[5] * x1443 -
          refC * x1256 * exp(-0.86 * logT + x1071) - sc[11] * x87 -
          20000000.0 * sc[2] + 20000000.0 * sc[6] * x465 -
          20000000.0 * sc[6] * x474 - 1000000.0 * sc[7] - sc[9] * x2036 -
          sc[9] * x280 + x106 * x226 + x1478 - 20000000.0 * x164 - x1855 +
          x2141 + x282 * x463 - x282 * x472 - x464 * x64 +
          (-x122 * x463 + x122 * x472) * (-x465 + x474) +
          (-x106 * x43) * (-x166 + x473 + (-x66) * (-x465 + x474));
  J[104] = -20000000.0 * sc[6] * x330 + 20000000.0 * sc[6] * x477 -
           1000000.0 * sc[6] + x106 * x392 + x2141 + x369 * x463 - x369 * x472 +
           (-x122 * x463 + x122 * x472) * (x330 - x477) +
           (-x106 * x43) * (-x166 + x482 + (-x66) * (x330 - x477));
  J[118] = sc[3] * x1800 + 20000000.0 * sc[6] * x488 -
           20000000.0 * sc[6] * x494 + x106 * x206 + x2141 + x374 * x463 -
           x374 * x472 + (-x122 * x463 + x122 * x472) * (-x488 + x494) +
           (-x106 * x43) * (-x155 + x348 + (-x66) * (-x488 + x494));
  J[132] = -20000000.0 * sc[6] * x133 + 20000000.0 * sc[6] * x136 -
           sc[6] * x2036 - sc[6] * x280 + x106 * x208 - 2100000.0 * x1075 +
           2100000.0 * x1079 + x463 * x92 - x472 * x92 +
           (-x122 * x463 + x122 * x472) * (x133 - x136) +
           (-x106 * x43) * (x350 - x353 + (-x66) * (x133 - x136));
  J[146] = sc[4] * x1995 - 20000000.0 * sc[6] * x150 +
           20000000.0 * sc[6] * x170 + x106 * x206 - 4200000.0 * x1075 +
           4200000.0 * x1079 + x137 * x463 - x137 * x472 +
           (-x122 * x463 + x122 * x472) * (x150 - x170) +
           (-x106 * x43) * (x32 - x54 + (-x66) * (x150 - x170));
  J[160] = sc[3] * x1825 + 20000000.0 * sc[4] * x324 +
           20000000.0 * sc[6] * x174 - 20000000.0 * sc[6] * x187 - sc[6] * x87 +
           x106 * x362 + x2141 + x342 * x463 - x342 * x472 +
           (-x122 * x463 + x122 * x472) * (-x174 + x187) +
           (-x106 * x43) * (-x166 + x196 + (-x66) * (-x174 + x187));
  J[174] = -375000000.0 * refC * sc[6] * x1369 +
           375000000.0 * sc[1] * sc[3] * x1264 + 20000000.0 * sc[6] * x168 -
           20000000.0 * sc[6] * x186 + x106 * x41 + x117 * x463 - x117 * x472 +
           (-x122 * x463 + x122 * x472) * (-x168 + x186) +
           (-x106 * x43) * (x55 - x59 + (-x66) * (-x168 + x186));
  J[7] = -26480000.0 * sc[7] * x138 - sc[7] * x167 - x1058 * x337 +
         x1058 * x371 + x1134 + x1173 + x138 * x36 + x194 * x97 + x1944 -
         x201 * x97 - x2156 * x337 + x2156 * x371 +
         (-70000000.0 * sc[0] * x66 + 26480000.0 * sc[7] * x122 - x122 * x36 -
          x38 * x66 - x66 * x97) *
           (-x337 + x371) +
         (-12000000.0 * sc[1] * x43) * (x194 - x201 + (-x66) * (-x337 + x371));
  J[21] = sc[11] * x1287 - 26480000.0 * sc[7] * x212 +
          3199999999999999.5 * x1055 * x13 * x164 * exp(x1044) + x1058 * x144 -
          x1058 * x386 + x1175 + x1277 + x1299 + x144 * x2156 + x1954 -
          x204 * x97 + x212 * x36 - x2156 * x386 + x399 * x97 + x867 +
          (-70000000.0 * sc[0] * x66 + 26480000.0 * sc[7] * x122 - x122 * x36 -
           x38 * x66 - x66 * x97) *
            (x144 - x386) +
          (-12000000.0 * sc[1] * x43) * (-x204 + x399 + (-x66) * (x144 - x386));
  J[35] = 70000000.0 * sc[0] * x216 - 70000000.0 * sc[0] * x278 -
          26480000.0 * sc[7] * x272 - 84300000.0 * sc[7] - x1058 * x406 +
          x1058 * x414 + x1175 + x1299 - x189 * x406 + x189 * x414 + x1966 -
          x2156 * x406 + x2156 * x414 + x216 * x97 + x272 * x36 - x278 * x97 +
          (-70000000.0 * sc[0] * x66 + 26480000.0 * sc[7] * x122 - x122 * x36 -
           x38 * x66 - x66 * x97) *
            (-x406 + x414) +
          (-12000000.0 * sc[1] * x43) * (x216 - x278 + (-x66) * (-x406 + x414));
  J[49] = 70000000.0 * sc[0] * x287 - 70000000.0 * sc[0] * x319 -
          sc[7] * x1818 - 26480000.0 * sc[7] * x358 + sc[8] * x1800 -
          x1058 * x420 + x1058 * x425 + x1175 + x1299 - x189 * x420 +
          x189 * x425 + x1977 - x2156 * x420 + x2156 * x425 + x287 * x97 -
          x319 * x97 + x358 * x36 +
          (-70000000.0 * sc[0] * x66 + 26480000.0 * sc[7] * x122 - x122 * x36 -
           x38 * x66 - x66 * x97) *
            (-x420 + x425) +
          (-12000000.0 * sc[1] * x43) * (x287 - x319 + (-x66) * (-x420 + x425));
  J[63] = 70000000.0 * sc[0] * x336 - 70000000.0 * sc[0] * x338 +
          sc[11] * x1835 - 26480000.0 * sc[7] * x367 - x1058 * x431 +
          x1058 * x78 + x1175 + x1299 - x189 * x431 + x189 * x78 + x1985 +
          x2006 - x2156 * x431 + x2156 * x78 + x336 * x97 - x338 * x97 +
          x36 * x367 +
          (-70000000.0 * sc[0] * x66 + 26480000.0 * sc[7] * x122 - x122 * x36 -
           x38 * x66 - x66 * x97) *
            (-x431 + x78) +
          (-12000000.0 * sc[1] * x43) * (x336 - x338 + (-x66) * (-x431 + x78));
  J[77] = -26480000.0 * sc[7] * x368 - sc[7] * x45 + x102 * x97 -
          2.4576e+21 * x1047 * x1193 + 2.4576e+21 * x1047 * x405 -
          1.9199999999999996e+16 * x1055 * x1162 +
          1.9199999999999996e+16 * x1055 * x1166 + x1058 * x181 - x1058 * x453 -
          x1306 * (12.0 * x1048 + 1.68 * x1170) + x1459 +
          x147 * (12.0 * x1048 + 1.68 * x1170) + x181 * x2156 + x2027 -
          x2156 * x453 - x340 * x97 + x36 * x368 +
          (-70000000.0 * sc[0] * x66 + 26480000.0 * sc[7] * x122 - x122 * x36 -
           x38 * x66 - x66 * x97) *
            (x181 - x453) +
          (-12000000.0 * sc[1] * x43) * (x102 - x340 + (-x66) * (x181 - x453));
  J[91] =
    70000000.0 * sc[0] * x473 - 26480000.0 * sc[7] * x282 - 1000000.0 * sc[7] -
    x1058 * x465 + x1058 * x474 - x189 * x465 + x189 * x474 + x2044 -
    x2156 * x465 + x2156 * x474 + x2173 + x282 * x36 + x473 * x97 +
    (-70000000.0 * sc[0] * x66 + 26480000.0 * sc[7] * x122 - x122 * x36 -
     x38 * x66 - x66 * x97) *
      (-x465 + x474) +
    (-12000000.0 * sc[1] * x43) * (-x166 + x473 + (-x66) * (-x465 + x474));
  J[105] =
    -sc[0] * x167 - sc[11] * x2181 - 84300000.0 * sc[2] - sc[3] * x1818 -
    sc[5] * x45 - 1000000.0 * sc[6] - 26480000.0 * sc[7] * x369 -
    9.84 * sc[7] * exp(-g_RT_qss[0] + x2153 - x251) -
    64000000.0 * sc[7] * exp(-g_RT_qss[1] + 286.83513409429651 * invT - x251) -
    3199999999999999.5 * x1055 * x203 * exp(x1044 + x316) + x1058 * x330 -
    x1058 * x477 + x1517 - x166 * x38 + x2063 + x2156 * x330 - x2156 * x477 +
    x2173 + 26480000.0 * x311 + x36 * x369 + x482 * x97 + 26480000.0 * x56 +
    (-70000000.0 * sc[0] * x66 + 26480000.0 * sc[7] * x122 - x122 * x36 -
     x38 * x66 - x66 * x97) *
      (x330 - x477) +
    (-12000000.0 * sc[1] * x43) * (-x166 + x482 + (-x66) * (x330 - x477));
  J[119] =
    12000000.0 * sc[1] * x206 + sc[3] * x1800 - 26480000.0 * sc[7] * x374 +
    26480000.0 * sc[9] * x297 - x1058 * x488 + x1058 * x494 + x1173 + x1539 -
    x155 * x97 + 4.92 * x164 * exp(x2153) + x2064 + x2078 - x2156 * x488 +
    x2156 * x494 + x348 * x97 + x36 * x374 +
    32000000.0 * x52 * exp(286.83513409429651 * invT) + x64 * x69 + x982 +
    (-70000000.0 * sc[0] * x66 + 26480000.0 * sc[7] * x122 - x122 * x36 -
     x38 * x66 - x66 * x97) *
      (-x488 + x494) +
    (-12000000.0 * sc[1] * x43) * (-x155 + x348 + (-x66) * (-x488 + x494));
  J[133] = -26480000.0 * sc[7] * x92 + 26480000.0 * sc[8] * x297 -
           6.144e+20 * x1047 * x1193 + 6.144e+20 * x1047 * x405 -
           4799999999999999.0 * x1055 * x1162 +
           4799999999999999.0 * x1055 * x1166 + x1058 * x133 - x1058 * x136 -
           x1306 * (3.0 * x1048 + 0.42 * x1170) + x133 * x2156 - x136 * x2156 +
           x147 * (3.0 * x1048 + 0.42 * x1170) + x2088 + x350 * x97 -
           x353 * x97 + x36 * x92 + x396 +
           (-70000000.0 * sc[0] * x66 + 26480000.0 * sc[7] * x122 - x122 * x36 -
            x38 * x66 - x66 * x97) *
             (x133 - x136) +
           (-12000000.0 * sc[1] * x43) * (x350 - x353 + (-x66) * (x133 - x136));
  J[147] = 12000000.0 * sc[1] * x206 - 26480000.0 * sc[7] * x137 +
           x1058 * x150 - x1058 * x170 + x1173 + x137 * x36 + x150 * x1940 +
           x150 * x2156 - x170 * x1940 - x170 * x2156 + x32 * x38 + x32 * x97 -
           x38 * x54 + x402 - x54 * x97 +
           (-70000000.0 * sc[0] * x66 + 26480000.0 * sc[7] * x122 - x122 * x36 -
            x38 * x66 - x66 * x97) *
             (x150 - x170) +
           (-12000000.0 * sc[1] * x43) * (x32 - x54 + (-x66) * (x150 - x170));
  J[161] =
    70000000.0 * sc[0] * x196 + sc[1] * x1287 + 12000000.0 * sc[1] * x362 +
    sc[4] * x1835 - sc[7] * x2181 - 26480000.0 * sc[7] * x342 - x1058 * x174 +
    x1058 * x187 - x166 * x38 - x174 * x189 - x174 * x1940 - x174 * x2156 +
    x187 * x189 + x187 * x1940 + x187 * x2156 + x196 * x38 + x196 * x97 +
    x2173 + x342 * x36 +
    (-70000000.0 * sc[0] * x66 + 26480000.0 * sc[7] * x122 - x122 * x36 -
     x38 * x66 - x66 * x97) *
      (-x174 + x187) +
    (-12000000.0 * sc[1] * x43) * (-x166 + x196 + (-x66) * (-x174 + x187));
  J[175] = -26480000.0 * sc[7] * x117 - x1058 * x168 + x1058 * x186 + x1140 +
           x117 * x36 + x1175 - x168 * x2156 + x186 * x2156 + x2129 +
           x55 * x97 - x59 * x97 +
           (-70000000.0 * sc[0] * x66 + 26480000.0 * sc[7] * x122 - x122 * x36 -
            x38 * x66 - x66 * x97) *
             (-x168 + x186) +
           (-12000000.0 * sc[1] * x43) * (x55 - x59 + (-x66) * (-x168 + x186));
  J[8] =
    26480000.0 * sc[7] * x138 + sc[7] * x167 - x138 * x36 - x142 * x194 +
    x142 * x201 + x2204 * x337 - x2204 * x371 + x2205 +
    (-26480000.0 * sc[7] * x122 + x122 * x36 + x142 * x66) * (-x337 + x371);
  J[22] =
    sc[7] * x1275 + 26480000.0 * sc[7] * x212 + x142 * x204 - x142 * x399 -
    x144 * x2204 - x212 * x36 + x2204 * x386 + x2206 - x867 +
    (-26480000.0 * sc[7] * x122 + x122 * x36 + x142 * x66) * (x144 - x386);
  J[36] =
    26480000.0 * sc[7] * x272 - sc[8] * x1685 - x142 * x216 + x142 * x278 +
    x2204 * x406 - x2204 * x414 + x2206 - x272 * x36 +
    (-26480000.0 * sc[7] * x122 + x122 * x36 + x142 * x66) * (-x406 + x414);
  J[50] =
    26480000.0 * sc[7] * x358 - sc[8] * x1800 - x142 * x287 + x142 * x319 +
    x2204 * x420 - x2204 * x425 + x2206 - x358 * x36 +
    (-26480000.0 * sc[7] * x122 + x122 * x36 + x142 * x66) * (-x420 + x425);
  J[64] =
    sc[7] * x111 + 26480000.0 * sc[7] * x367 - x142 * x336 + x142 * x338 -
    x1985 + x2204 * x431 - x2204 * x78 + x2206 - x36 * x367 +
    (-26480000.0 * sc[7] * x122 + x122 * x36 + x142 * x66) * (-x431 + x78);
  J[78] =
    26480000.0 * sc[7] * x368 + sc[7] * x45 - x102 * x142 -
    1.4862e+22 * x1093 * x1116 + 1.4862e+22 * x1093 * x1128 -
    x1094 * (1.68 * x1095 + 12.0 * x1109) -
    2.8986751181102357e+33 * x1102 * x1106 +
    2.8986751181102357e+33 * x1102 * x1125 +
    x1121 * (1.68 * x1095 + 12.0 * x1109) + x142 * x340 - x181 * x2204 +
    x2204 * x453 - x36 * x368 +
    (-26480000.0 * sc[7] * x122 + x122 * x36 + x142 * x66) * (x181 - x453);
  J[92] =
    26480000.0 * sc[7] * x282 + 1000000.0 * sc[7] + x142 * x166 - x142 * x473 +
    x2204 * x465 - x2204 * x474 + x2206 - x282 * x36 +
    (-26480000.0 * sc[7] * x122 + x122 * x36 + x142 * x66) * (-x465 + x474);
  J[106] =
    sc[0] * x167 + sc[11] * x2181 + sc[1] * x1275 + sc[4] * x111 + sc[5] * x45 +
    1000000.0 * sc[6] + 26480000.0 * sc[7] * x369 +
    4.92 * sc[7] * exp(-g_RT_qss[0] + x2153 - x251) +
    32000000.0 * sc[7] * exp(-g_RT_qss[1] + 286.83513409429651 * invT - x251) +
    x142 * x166 - x142 * x482 - x2204 * x330 + x2204 * x477 + x2206 -
    26480000.0 * x311 - x36 * x369 - 26480000.0 * x56 +
    (-26480000.0 * sc[7] * x122 + x122 * x36 + x142 * x66) * (x330 - x477);
  J[120] =
    -sc[2] * x1685 - sc[3] * x1800 + 26480000.0 * sc[7] * x374 -
    26480000.0 * sc[9] * x297 -
    2.477e+21 * x1093 * x203 * exp(-g_RT[1] + x1113 - x67) + x142 * x155 -
    x142 * x348 - 2.46 * x164 * exp(x2153) - x2064 + x2204 * x488 -
    x2204 * x494 + x2205 - x36 * x374 -
    16000000.0 * x52 * exp(286.83513409429651 * invT) - x64 * x69 - x982 +
    (-26480000.0 * sc[7] * x122 + x122 * x36 + x142 * x66) * (-x488 + x494);
  J[134] =
    26480000.0 * sc[7] * x92 - 26480000.0 * sc[8] * x297 -
    3.7155e+21 * x1093 * x1116 + 3.7155e+21 * x1093 * x1128 -
    x1094 * (0.42 * x1095 + 3.0 * x1109) -
    7.2466877952755894e+32 * x1102 * x1106 +
    7.2466877952755894e+32 * x1102 * x1125 +
    x1121 * (0.42 * x1095 + 3.0 * x1109) - x133 * x2204 + x136 * x2204 -
    x142 * x350 + x142 * x353 - x36 * x92 +
    (-26480000.0 * sc[7] * x122 + x122 * x36 + x142 * x66) * (x133 - x136);
  J[148] =
    26480000.0 * sc[7] * x137 - x137 * x36 - x142 * x32 + x142 * x54 -
    x150 * x2204 + x170 * x2204 + x2205 +
    (-26480000.0 * sc[7] * x122 + x122 * x36 + x142 * x66) * (x150 - x170);
  J[162] =
    sc[7] * x2181 + 26480000.0 * sc[7] * x342 + x142 * x166 - x142 * x196 +
    x174 * x2204 - x187 * x2204 + x2206 - x342 * x36 +
    (-26480000.0 * sc[7] * x122 + x122 * x36 + x142 * x66) * (-x174 + x187);
  J[176] =
    26480000.0 * sc[7] * x117 - x117 * x36 - x142 * x55 + x142 * x59 +
    x168 * x2204 - x186 * x2204 + x2206 +
    (-26480000.0 * sc[7] * x122 + x122 * x36 + x142 * x66) * (-x168 + x186);
  J[9] = 14000000.0 * sc[10] * x194 - 14000000.0 * sc[10] * x201 +
         30000000.0 * sc[2] * x138 + 40000000.0 * sc[3] * x194 -
         40000000.0 * sc[3] * x201 + 50000000.0 * sc[4] * x138 +
         26480000.0 * sc[7] * x138 + x1220 + x138 * x428 + x138 * x430 +
         x138 * x463 - 1204.0 * x444 + 1204.0 * x450 + x832 + x843 +
         (-14000000.0 * sc[10] * x66 - 73400000.0 * sc[1] * x122 -
          30000000.0 * sc[2] * x122 - 15000000.0 * sc[2] * x66 -
          40000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 -
          26480000.0 * sc[7] * x122 - x122 * x428 - x122 * x430 - x122 * x463) *
           (-x337 + x371);
  J[23] =
    -refCinv * sc[9] * x1228 + sc[10] * x1246 - 14000000.0 * sc[10] * x204 +
    14000000.0 * sc[10] * x399 + 30000000.0 * sc[2] * x212 -
    40000000.0 * sc[3] * x204 + 40000000.0 * sc[3] * x399 +
    50000000.0 * sc[4] * x212 + 26480000.0 * sc[7] * x212 + x1274 +
    x212 * x463 + x2217 + x889 +
    (-14000000.0 * sc[10] * x66 - 73400000.0 * sc[1] * x122 -
     30000000.0 * sc[2] * x122 - 15000000.0 * sc[2] * x66 -
     40000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 -
     26480000.0 * sc[7] * x122 - x122 * x428 - x122 * x430 - x122 * x463) *
      (x144 - x386);
  J[37] =
    sc[10] * x1217 + 14000000.0 * sc[10] * x216 - 14000000.0 * sc[10] * x278 +
    73400000.0 * sc[1] * x272 + 15000000.0 * sc[2] * x216 -
    15000000.0 * sc[2] * x278 + 40000000.0 * sc[3] * x216 -
    40000000.0 * sc[3] * x278 + 50000000.0 * sc[4] * x272 +
    26480000.0 * sc[7] * x272 - sc[9] * x1688 * x17 + x1349 + x2217 +
    x272 * x428 + x272 * x430 + x272 * x463 + 15000000.0 * x52 +
    (-14000000.0 * sc[10] * x66 - 73400000.0 * sc[1] * x122 -
     30000000.0 * sc[2] * x122 - 15000000.0 * sc[2] * x66 -
     40000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 -
     26480000.0 * sc[7] * x122 - x122 * x428 - x122 * x430 - x122 * x463) *
      (-x406 + x414);
  J[51] =
    14000000.0 * sc[10] * x287 - 14000000.0 * sc[10] * x319 +
    73400000.0 * sc[1] * x358 + 15000000.0 * sc[2] * x287 -
    15000000.0 * sc[2] * x319 + 30000000.0 * sc[2] * x358 +
    40000000.0 * sc[3] * x287 - 40000000.0 * sc[3] * x319 +
    50000000.0 * sc[4] * x358 + 26480000.0 * sc[7] * x358 + x1052 - x1708 +
    x358 * x428 + x358 * x430 + x358 * x463 - 3612.0 * x444 + 3612.0 * x450 +
    40000000.0 * x52 + 7600000.0 * x64 * exp(-201.28781339950632 * invT) +
    x882 +
    (-14000000.0 * sc[10] * x66 - 73400000.0 * sc[1] * x122 -
     30000000.0 * sc[2] * x122 - 15000000.0 * sc[2] * x66 -
     40000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 -
     26480000.0 * sc[7] * x122 - x122 * x428 - x122 * x430 - x122 * x463) *
      (-x420 + x425);
  J[65] =
    sc[10] * x1995 + 14000000.0 * sc[10] * x336 - 14000000.0 * sc[10] * x338 +
    73400000.0 * sc[1] * x367 + 15000000.0 * sc[2] * x336 -
    15000000.0 * sc[2] * x338 + 30000000.0 * sc[2] * x367 +
    40000000.0 * sc[3] * x336 - 40000000.0 * sc[3] * x338 +
    50000000.0 * sc[4] * x367 + 26480000.0 * sc[7] * x367 -
    30000000.0 * sc[9] * x303 - x1387 + x2217 - 28000000.0 * x260 * x261 -
    50000000.0 * x311 + x367 * x428 + x367 * x430 + x367 * x463 -
    50000000.0 * x56 +
    (-14000000.0 * sc[10] * x66 - 73400000.0 * sc[1] * x122 -
     30000000.0 * sc[2] * x122 - 15000000.0 * sc[2] * x66 -
     40000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 -
     26480000.0 * sc[7] * x122 - x122 * x428 - x122 * x430 - x122 * x463) *
      (-x431 + x78);
  J[79] =
    14000000.0 * sc[10] * x102 - 14000000.0 * sc[10] * x340 +
    40000000.0 * sc[3] * x102 - 40000000.0 * sc[3] * x340 +
    50000000.0 * sc[4] * x368 + 26480000.0 * sc[7] * x368 -
    12000000.0 * sc[9] * x244 - 50000000.0 * sc[9] * x300 + x1450 +
    x368 * x463 - 3612.0 * x444 + 3612.0 * x450 + x950 +
    (-14000000.0 * sc[10] * x66 - 73400000.0 * sc[1] * x122 -
     30000000.0 * sc[2] * x122 - 15000000.0 * sc[2] * x66 -
     40000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 -
     26480000.0 * sc[7] * x122 - x122 * x428 - x122 * x430 - x122 * x463) *
      (x181 - x453);
  J[93] =
    14000000.0 * sc[10] * x473 + 73400000.0 * sc[1] * x282 +
    30000000.0 * sc[2] * x282 + 15000000.0 * sc[2] * x473 +
    40000000.0 * sc[3] * x473 + 50000000.0 * sc[4] * x282 +
    26480000.0 * sc[7] * x282 - sc[9] * x2036 - sc[9] * x280 + x2235 + x2236 +
    x282 * x428 + x282 * x430 + x282 * x463 +
    (-14000000.0 * sc[10] * x66 - 73400000.0 * sc[1] * x122 -
     30000000.0 * sc[2] * x122 - 15000000.0 * sc[2] * x66 -
     40000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 -
     26480000.0 * sc[7] * x122 - x122 * x428 - x122 * x430 - x122 * x463) *
      (-x465 + x474);
  J[107] =
    14000000.0 * sc[10] * x482 + 73400000.0 * sc[1] * x369 +
    30000000.0 * sc[2] * x369 + 15000000.0 * sc[2] * x482 +
    40000000.0 * sc[3] * x482 + 50000000.0 * sc[4] * x369 +
    26480000.0 * sc[7] * x369 + x2235 + x2236 - 26480000.0 * x311 +
    x369 * x428 + x369 * x430 + x369 * x463 - 26480000.0 * x56 +
    (-14000000.0 * sc[10] * x66 - 73400000.0 * sc[1] * x122 -
     30000000.0 * sc[2] * x122 - 15000000.0 * sc[2] * x66 -
     40000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 -
     26480000.0 * sc[7] * x122 - x122 * x428 - x122 * x430 - x122 * x463) *
      (x330 - x477);
  J[121] =
    -14000000.0 * sc[10] * x155 + 14000000.0 * sc[10] * x348 +
    73400000.0 * sc[1] * x374 - 15000000.0 * sc[2] * x155 +
    15000000.0 * sc[2] * x348 + 30000000.0 * sc[2] * x374 -
    40000000.0 * sc[3] * x155 + 40000000.0 * sc[3] * x348 +
    50000000.0 * sc[4] * x374 + 26480000.0 * sc[7] * x374 -
    26480000.0 * sc[9] * x297 + x1220 + x374 * x428 + x374 * x430 +
    x374 * x463 - 1204.0 * x444 + 1204.0 * x450 + x832 +
    (-14000000.0 * sc[10] * x66 - 73400000.0 * sc[1] * x122 -
     30000000.0 * sc[2] * x122 - 15000000.0 * sc[2] * x66 -
     40000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 -
     26480000.0 * sc[7] * x122 - x122 * x428 - x122 * x430 - x122 * x463) *
      (-x488 + x494);
  J[135] =
    -refCinv * sc[1] * x1228 + 14000000.0 * sc[10] * x350 -
    14000000.0 * sc[10] * x353 - 14000000.0 * sc[11] * x264 -
    sc[2] * x1688 * x17 + 40000000.0 * sc[3] * x350 -
    40000000.0 * sc[3] * x353 - 30000000.0 * sc[4] * x303 +
    50000000.0 * sc[4] * x92 - 12000000.0 * sc[5] * x244 -
    50000000.0 * sc[5] * x300 - sc[6] * x2036 - sc[6] * x280 +
    26480000.0 * sc[7] * x92 - 26480000.0 * sc[8] * x297 + x1012 + x12 - x1541 -
    x1750 - 903.0 * x444 + 903.0 * x450 + x463 * x92 +
    (-14000000.0 * sc[10] * x66 - 73400000.0 * sc[1] * x122 -
     30000000.0 * sc[2] * x122 - 15000000.0 * sc[2] * x66 -
     40000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 -
     26480000.0 * sc[7] * x122 - x122 * x428 - x122 * x430 - x122 * x463) *
      (x133 - x136);
  J[149] =
    refC * x1688 * x436 + 14000000.0 * sc[10] * x32 -
    14000000.0 * sc[10] * x54 + sc[1] * x1246 + 73400000.0 * sc[1] * x137 +
    sc[2] * x1217 + 30000000.0 * sc[2] * x137 + 15000000.0 * sc[2] * x32 -
    15000000.0 * sc[2] * x54 + 40000000.0 * sc[3] * x32 -
    40000000.0 * sc[3] * x54 + 50000000.0 * sc[4] * x137 + sc[4] * x1995 +
    26480000.0 * sc[7] * x137 + x1220 + x137 * x428 + x137 * x430 +
    x137 * x463 - 2107.0 * x444 + 2107.0 * x450 + 14000000.0 * x52 + x832 +
    (-14000000.0 * sc[10] * x66 - 73400000.0 * sc[1] * x122 -
     30000000.0 * sc[2] * x122 - 15000000.0 * sc[2] * x66 -
     40000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 -
     26480000.0 * sc[7] * x122 - x122 * x428 - x122 * x430 - x122 * x463) *
      (x150 - x170);
  J[163] =
    14000000.0 * sc[10] * x196 + 73400000.0 * sc[1] * x342 +
    15000000.0 * sc[2] * x196 + 30000000.0 * sc[2] * x342 +
    40000000.0 * sc[3] * x196 + 50000000.0 * sc[4] * x342 +
    26480000.0 * sc[7] * x342 - 14000000.0 * sc[9] * x264 + x2235 + x2236 +
    x342 * x428 + x342 * x430 + x342 * x463 + x806 +
    (-14000000.0 * sc[10] * x66 - 73400000.0 * sc[1] * x122 -
     30000000.0 * sc[2] * x122 - 15000000.0 * sc[2] * x66 -
     40000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 -
     26480000.0 * sc[7] * x122 - x122 * x428 - x122 * x430 - x122 * x463) *
      (-x174 + x187);
  J[177] =
    14000000.0 * sc[10] * x55 - 14000000.0 * sc[10] * x59 +
    73400000.0 * sc[1] * x117 + 30000000.0 * sc[2] * x117 +
    15000000.0 * sc[2] * x55 - 15000000.0 * sc[2] * x59 +
    40000000.0 * sc[3] * x55 - 40000000.0 * sc[3] * x59 +
    50000000.0 * sc[4] * x117 + 26480000.0 * sc[7] * x117 + x117 * x428 +
    x117 * x430 + x117 * x463 + x2217 +
    (-14000000.0 * sc[10] * x66 - 73400000.0 * sc[1] * x122 -
     30000000.0 * sc[2] * x122 - 15000000.0 * sc[2] * x66 -
     40000000.0 * sc[3] * x66 - 50000000.0 * sc[4] * x122 -
     26480000.0 * sc[7] * x122 - x122 * x428 - x122 * x430 - x122 * x463) *
      (-x168 + x186);
  J[10] =
    -14000000.0 * sc[10] * x194 + 14000000.0 * sc[10] * x201 +
    30000000.0 * sc[2] * x138 + 1204.0 * x444 - 1204.0 * x450 +
    (14000000.0 * sc[10] * x66 - 30000000.0 * sc[2] * x122) * (-x337 + x371);
  J[24] =
    -sc[10] * x1246 + 14000000.0 * sc[10] * x204 - 30000000.0 * sc[10] * x294 -
    14000000.0 * sc[10] * x399 + 30000000.0 * sc[2] * x212 + x2258 +
    (14000000.0 * sc[10] * x66 - 30000000.0 * sc[2] * x122) * (x144 - x386);
  J[38] =
    -sc[10] * x1217 - 14000000.0 * sc[10] * x216 + 14000000.0 * sc[10] * x278 +
    sc[9] * x1688 * x17 + x1349 + x2258 +
    (14000000.0 * sc[10] * x66 - 30000000.0 * sc[2] * x122) * (-x406 + x414);
  J[52] =
    -14000000.0 * sc[10] * x287 + 14000000.0 * sc[10] * x319 +
    30000000.0 * sc[2] * x358 + x1708 + 3612.0 * x444 - 3612.0 * x450 +
    (14000000.0 * sc[10] * x66 - 30000000.0 * sc[2] * x122) * (-x420 + x425);
  J[66] =
    -sc[10] * x1995 - 14000000.0 * sc[10] * x336 + 14000000.0 * sc[10] * x338 +
    30000000.0 * sc[2] * x367 + x1387 + x2258 +
    (14000000.0 * sc[10] * x66 - 30000000.0 * sc[2] * x122) * (-x431 + x78);
  J[80] =
    -14000000.0 * sc[10] * x102 + 14000000.0 * sc[10] * x340 +
    30000000.0 * sc[2] * x368 + 3612.0 * x444 - 3612.0 * x450 +
    (14000000.0 * sc[10] * x66 - 30000000.0 * sc[2] * x122) * (x181 - x453);
  J[94] =
    14000000.0 * sc[10] * x166 - 14000000.0 * sc[10] * x473 +
    30000000.0 * sc[2] * x282 + sc[9] * x2036 + x2258 +
    (14000000.0 * sc[10] * x66 - 30000000.0 * sc[2] * x122) * (-x465 + x474);
  J[108] =
    14000000.0 * sc[10] * x166 - 14000000.0 * sc[10] * x482 +
    30000000.0 * sc[2] * x369 + x2258 +
    (14000000.0 * sc[10] * x66 - 30000000.0 * sc[2] * x122) * (x330 - x477);
  J[122] =
    14000000.0 * sc[10] * x155 - 14000000.0 * sc[10] * x348 +
    30000000.0 * sc[2] * x374 + 1204.0 * x444 - 1204.0 * x450 +
    (14000000.0 * sc[10] * x66 - 30000000.0 * sc[2] * x122) * (-x488 + x494);
  J[136] =
    -14000000.0 * sc[10] * x350 + 14000000.0 * sc[10] * x353 +
    14000000.0 * sc[11] * x264 + sc[2] * x1688 * x17 +
    30000000.0 * sc[2] * x92 + sc[6] * x2036 + x1541 + x1750 + 903.0 * x444 -
    903.0 * x450 +
    (14000000.0 * sc[10] * x66 - 30000000.0 * sc[2] * x122) * (x133 - x136);
  J[150] =
    -refC * x1688 * x436 - 14000000.0 * sc[10] * x32 +
    14000000.0 * sc[10] * x54 - sc[1] * x1246 - 30000000.0 * sc[1] * x294 -
    sc[2] * x1217 + 30000000.0 * sc[2] * x137 - sc[4] * x1995 + 2107.0 * x444 -
    2107.0 * x450 - 14000000.0 * x52 +
    (14000000.0 * sc[10] * x66 - 30000000.0 * sc[2] * x122) * (x150 - x170);
  J[164] =
    14000000.0 * sc[10] * x166 - 14000000.0 * sc[10] * x196 +
    30000000.0 * sc[2] * x342 + 14000000.0 * sc[9] * x264 + x2258 +
    (14000000.0 * sc[10] * x66 - 30000000.0 * sc[2] * x122) * (-x174 + x187);
  J[178] =
    -14000000.0 * sc[10] * x55 + 14000000.0 * sc[10] * x59 +
    30000000.0 * sc[2] * x117 + x2258 +
    (14000000.0 * sc[10] * x66 - 30000000.0 * sc[2] * x122) * (-x168 + x186);
  J[11] = 14000000.0 * sc[10] * x194 - 14000000.0 * sc[10] * x201 -
          20000000.0 * sc[11] * x229 + 20000000.0 * sc[1] * x310 +
          10000000.0 * sc[2] * x310 + 5000000.0 * sc[4] * x310 -
          20000000.0 * sc[6] * x337 + 20000000.0 * sc[6] * x371 + sc[9] * x838 +
          x106 * x310 + x1185 + x126 * x138 + x138 * x36 + x138 * x413 +
          x138 * x460 + x138 * x472 + x451 +
          (-14000000.0 * sc[10] * x66 - 30000000.0 * sc[4] * x66 - x122 * x126 -
           x122 * x240 - x122 * x36 - x122 * x413 - x122 * x460 - x122 * x472) *
            (-x337 + x371) +
          (-20000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 -
           5000000.0 * sc[4] * x43 - x106 * x43 - x43 * x454) *
            (x194 - x201 + (-x66) * (-x337 + x371));
  J[25] = -14000000.0 * sc[10] * x204 + 14000000.0 * sc[10] * x399 +
          20000000.0 * sc[1] * x233 + 10000000.0 * sc[2] * x233 +
          5000000.0 * sc[4] * x233 + 20000000.0 * sc[6] * x144 -
          20000000.0 * sc[6] * x386 + x106 * x233 +
          1350000000000.0 * x1180 * x13 + x126 * x212 + x1291 + x1303 + x1315 +
          x212 * x36 + x212 * x413 + x212 * x460 + x212 * x472 -
          20000000.0 * x241 - 20000000.0 * x890 +
          (-14000000.0 * sc[10] * x66 - 30000000.0 * sc[4] * x66 - x122 * x126 -
           x122 * x240 - x122 * x36 - x122 * x413 - x122 * x460 - x122 * x472) *
            (x144 - x386) +
          (-20000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 -
           5000000.0 * sc[4] * x43 - x106 * x43 - x43 * x454) *
            (-x204 + x399 + (-x66) * (x144 - x386));
  J[39] = 14000000.0 * sc[10] * x216 - 14000000.0 * sc[10] * x278 -
          sc[11] * x1704 + 20000000.0 * sc[1] * x378 +
          5000000.0 * sc[4] * x378 + x106 * x378 + x1303 + x1315 + x1358 +
          x1970 + x272 * x36 + x272 * x413 + x272 * x460 + x272 * x472 +
          (-14000000.0 * sc[10] * x66 - 30000000.0 * sc[4] * x66 - x122 * x126 -
           x122 * x240 - x122 * x36 - x122 * x413 - x122 * x460 - x122 * x472) *
            (-x406 + x414) +
          (-20000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 -
           5000000.0 * sc[4] * x43 - x106 * x43 - x43 * x454) *
            (x216 - x278 + (-x66) * (-x406 + x414));
  J[53] = 14000000.0 * sc[10] * x287 - 14000000.0 * sc[10] * x319 -
          sc[11] * x1825 + 20000000.0 * sc[1] * x384 +
          5000000.0 * sc[4] * x384 + x106 * x384 +
          18000000.0 * x1142 * exp(-452.89758014888923 * invT) + x1303 + x1315 +
          x1385 + x1981 + x358 * x36 + x358 * x413 + x358 * x460 + x358 * x472 +
          (-14000000.0 * sc[10] * x66 - 30000000.0 * sc[4] * x66 - x122 * x126 -
           x122 * x240 - x122 * x36 - x122 * x413 - x122 * x460 - x122 * x472) *
            (-x420 + x425) +
          (-20000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 -
           5000000.0 * sc[4] * x43 - x106 * x43 - x43 * x454) *
            (x287 - x319 + (-x66) * (-x420 + x425));
  J[67] = 14000000.0 * sc[10] * x336 - 14000000.0 * sc[10] * x338 +
          20000000.0 * sc[1] * x385 + 5000000.0 * sc[4] * x385 + x106 * x385 +
          x1303 + x1315 + x1414 + x2013 - 5000000.0 * x241 + x36 * x367 +
          x367 * x413 + x367 * x460 + x367 * x472 + x458 * x64 -
          5000000.0 * x890 +
          (-14000000.0 * sc[10] * x66 - 30000000.0 * sc[4] * x66 - x122 * x126 -
           x122 * x240 - x122 * x36 - x122 * x413 - x122 * x460 - x122 * x472) *
            (-x431 + x78) +
          (-20000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 -
           5000000.0 * sc[4] * x43 - x106 * x43 - x43 * x454) *
            (x336 - x338 + (-x66) * (-x431 + x78));
  J[81] = 14000000.0 * sc[10] * x102 - 14000000.0 * sc[10] * x340 -
          5000000.0 * sc[11] * x222 + 8100000000000.0 * sc[1] * x1180 +
          20000000.0 * sc[1] * x387 + 5000000.0 * sc[4] * x387 + x106 * x387 -
          x1188 * x1431 - 1.0032110091743119e+19 * x1195 * x1197 +
          1.0032110091743119e+19 * x1195 * x90 + x1431 * x95 +
          x200 * (12.0 * x383 + 1.68 * x800) + x2032 -
          3.5867302325581395e+30 * x209 * x370 - 8100000000000.0 * x285 * x393 +
          x36 * x368 + x368 * x413 + x368 * x460 + x368 * x472 +
          3.5867302325581395e+30 * x370 * x823 + x452 +
          3.042e+16 * x805 * x809 - 3.042e+16 * x805 * x817 -
          x813 * (12.0 * x383 + 1.68 * x800) +
          (-14000000.0 * sc[10] * x66 - 30000000.0 * sc[4] * x66 - x122 * x126 -
           x122 * x240 - x122 * x36 - x122 * x413 - x122 * x460 - x122 * x472) *
            (x181 - x453) +
          (-20000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 -
           5000000.0 * sc[4] * x43 - x106 * x43 - x43 * x454) *
            (x102 - x340 + (-x66) * (x181 - x453));
  J[95] = 14000000.0 * sc[10] * x473 - sc[11] * x87 +
          20000000.0 * sc[1] * x226 - 30000000.0 * sc[4] * x166 +
          5000000.0 * sc[4] * x226 + x106 * x226 + x1303 + x1315 + x1493 +
          x2049 + x2235 + x282 * x36 + x282 * x413 + x282 * x460 + x282 * x472 +
          x464 * x64 +
          (-14000000.0 * sc[10] * x66 - 30000000.0 * sc[4] * x66 - x122 * x126 -
           x122 * x240 - x122 * x36 - x122 * x413 - x122 * x460 - x122 * x472) *
            (-x465 + x474) +
          (-20000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 -
           5000000.0 * sc[4] * x43 - x106 * x43 - x43 * x454) *
            (-x166 + x473 + (-x66) * (-x465 + x474));
  J[109] =
    14000000.0 * sc[10] * x482 - sc[11] * x2181 + 20000000.0 * sc[1] * x392 -
    30000000.0 * sc[4] * x166 + 5000000.0 * sc[4] * x392 + x106 * x392 + x1303 +
    x1315 + x1515 + x2057 + x2235 + x36 * x369 + x369 * x413 + x369 * x460 +
    x369 * x472 +
    (-14000000.0 * sc[10] * x66 - 30000000.0 * sc[4] * x66 - x122 * x126 -
     x122 * x240 - x122 * x36 - x122 * x413 - x122 * x460 - x122 * x472) *
      (x330 - x477) +
    (-20000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 -
     5000000.0 * sc[4] * x43 - x106 * x43 - x43 * x454) *
      (-x166 + x482 + (-x66) * (x330 - x477));
  J[123] =
    -14000000.0 * sc[10] * x155 + 14000000.0 * sc[10] * x348 +
    20000000.0 * sc[1] * x206 + 10000000.0 * sc[2] * x206 +
    5000000.0 * sc[4] * x206 - 20000000.0 * sc[6] * x488 +
    20000000.0 * sc[6] * x494 + x106 * x206 + x1185 + x126 * x374 + x1537 +
    x36 * x374 + x374 * x413 + x374 * x460 + x374 * x472 + x64 * x69 +
    (-14000000.0 * sc[10] * x66 - 30000000.0 * sc[4] * x66 - x122 * x126 -
     x122 * x240 - x122 * x36 - x122 * x413 - x122 * x460 - x122 * x472) *
      (-x488 + x494) +
    (-20000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 -
     5000000.0 * sc[4] * x43 - x106 * x43 - x43 * x454) *
      (-x155 + x348 + (-x66) * (-x488 + x494));
  J[137] =
    sc[0] * x838 + 14000000.0 * sc[10] * x350 - 14000000.0 * sc[10] * x353 -
    14000000.0 * sc[11] * x264 + 2025000000000.0 * sc[1] * x1180 +
    20000000.0 * sc[1] * x208 + 10000000.0 * sc[2] * x208 +
    5000000.0 * sc[4] * x208 + sc[5] * x130 * x92 + 20000000.0 * sc[6] * x133 -
    20000000.0 * sc[6] * x136 + x106 * x208 - x1188 * x124 -
    2.5080275229357798e+18 * x1195 * x1197 +
    2.5080275229357798e+18 * x1195 * x90 + x124 * x95 +
    x200 * (3.0 * x383 + 0.42 * x800) - 8.9668255813953487e+29 * x209 * x370 +
    x232 - 2025000000000.0 * x285 * x393 + x36 * x92 +
    8.9668255813953487e+29 * x370 * x823 + x413 * x92 + x460 * x92 +
    x472 * x92 + 7605000000000000.0 * x805 * x809 -
    7605000000000000.0 * x805 * x817 - x813 * (3.0 * x383 + 0.42 * x800) +
    (-14000000.0 * sc[10] * x66 - 30000000.0 * sc[4] * x66 - x122 * x126 -
     x122 * x240 - x122 * x36 - x122 * x413 - x122 * x460 - x122 * x472) *
      (x133 - x136) +
    (-20000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 -
     5000000.0 * sc[4] * x43 - x106 * x43 - x43 * x454) *
      (x350 - x353 + (-x66) * (x133 - x136));
  J[151] =
    14000000.0 * sc[10] * x32 - 14000000.0 * sc[10] * x54 +
    20000000.0 * sc[1] * x206 + 10000000.0 * sc[2] * x206 +
    5000000.0 * sc[4] * x206 + 20000000.0 * sc[6] * x150 -
    20000000.0 * sc[6] * x170 + x106 * x206 + x1185 + x126 * x137 + x137 * x36 +
    x137 * x413 + x137 * x460 + x137 * x472 + x424 + 14000000.0 * x52 +
    (-14000000.0 * sc[10] * x66 - 30000000.0 * sc[4] * x66 - x122 * x126 -
     x122 * x240 - x122 * x36 - x122 * x413 - x122 * x460 - x122 * x472) *
      (x150 - x170) +
    (-20000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 -
     5000000.0 * sc[4] * x43 - x106 * x43 - x43 * x454) *
      (x32 - x54 + (-x66) * (x150 - x170));
  J[165] =
    -20000000.0 * sc[0] * x229 + 14000000.0 * sc[10] * x196 +
    20000000.0 * sc[1] * x362 - sc[2] * x1704 - sc[3] * x1825 -
    30000000.0 * sc[4] * x166 + 5000000.0 * sc[4] * x362 -
    5000000.0 * sc[5] * x222 - sc[6] * x87 - sc[7] * x2181 -
    14000000.0 * sc[9] * x264 + x106 * x362 + x1099 + x1303 + x1315 -
    1350000000000.0 * x203 * x393 + x2118 + x2235 + x342 * x36 + x342 * x413 +
    x342 * x460 + x342 * x472 - x806 +
    (-14000000.0 * sc[10] * x66 - 30000000.0 * sc[4] * x66 - x122 * x126 -
     x122 * x240 - x122 * x36 - x122 * x413 - x122 * x460 - x122 * x472) *
      (-x174 + x187) +
    (-20000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 -
     5000000.0 * sc[4] * x43 - x106 * x43 - x43 * x454) *
      (-x166 + x196 + (-x66) * (-x174 + x187));
  J[179] =
    14000000.0 * sc[10] * x55 - 14000000.0 * sc[10] * x59 +
    20000000.0 * sc[1] * x41 + 10000000.0 * sc[2] * x41 +
    5000000.0 * sc[4] * x41 - 20000000.0 * sc[6] * x168 +
    20000000.0 * sc[6] * x186 + x106 * x41 + x117 * x126 + x117 * x36 +
    x117 * x413 + x117 * x460 + x117 * x472 + x1315 + x16 +
    (-14000000.0 * sc[10] * x66 - 30000000.0 * sc[4] * x66 - x122 * x126 -
     x122 * x240 - x122 * x36 - x122 * x413 - x122 * x460 - x122 * x472) *
      (-x168 + x186) +
    (-20000000.0 * sc[1] * x43 - 10000000.0 * sc[2] * x43 -
     5000000.0 * sc[4] * x43 - x106 * x43 - x43 * x454) *
      (x55 - x59 + (-x66) * (-x168 + x186));
  J[12] = 0;
  J[26] = 0;
  J[40] = 0;
  J[54] = 0;
  J[68] = 0;
  J[82] = 0;
  J[96] = 0;
  J[110] = 0;
  J[124] = 0;
  J[138] = 0;
  J[152] = 0;
  J[166] = 0;
  J[180] = 0;

  for (int k = 0; k < 13; k++) {
    J[182 + k] = (wdot_pert1[k] - wdot[k]) / (pertT);
  }
  // the thermo of the EOS: outside the fits' range, h or e extrapolated
  // linearly from Tb, the nearest bound, with c(Tb)
  const amrex::Real Tb = pele::physics::pack::select(
    T > amrex::Real(PELE_THERMO_TMAX), amrex::Real(PELE_THERMO_TMAX),
    pele::physics::pack::select(
      T < amrex::Real(PELE_THERMO_TMIN), amrex::Real(PELE_THERMO_TMIN), T));
  amrex::Real c_R[13], dcRdT[13], eh_RT[13];
  if (consP == 1) {
    cp_R(c_R, Tb);
  } else {
    cv_R(c_R, Tb);
  }
  dcvpRdT(dcRdT, Tb);
  if (pele::physics::pack::all(Tb == T)) {
    for (int k = 0; k < 13; ++k) {
      eh_RT[k] = h_RT[k];
    }
  } else {
    speciesEnthalpy(eh_RT, Tb);
  }
  const amrex::Real dTb = T - Tb;
  const amrex::Real Tb_T = Tb * invT;
  // e/RT = h/RT - 1 for an ideal gas
  const amrex::Real eh_shift = amrex::Real(consP == 1 ? 0.0 : 1.0);
  for (int k = 0; k < 13; ++k) {
    eh_RT[k] = (eh_RT[k] - eh_shift) * Tb_T + c_R[k] * dTb * invT;
    dcRdT[k] = pele::physics::pack::select(
      dTb == amrex::Real(0.0), dcRdT[k], amrex::Real(0.0));
  }

  amrex::Real cmix = 0.0, ehmix = 0.0, dcmixdT = 0.0, dehmixdT = 0.0;
  for (int k = 0; k < 13; ++k) {
    cmix += c_R[k] * sc[k];
    dcmixdT += dcRdT[k] * sc[k];
    ehmix += eh_RT[k] * wdot[k];
    dehmixdT += invT * (c_R[k] - eh_RT[k]) * wdot[k] + eh_RT[k] * J[182 + k];
  }

  amrex::Real cmixinv = 1.0 / cmix;
  amrex::Real tmp1 = ehmix * cmixinv;
  amrex::Real tmp3 = cmixinv * T;
  amrex::Real tmp2 = tmp1 * tmp3;
  amrex::Real dehmixdc;
  // dTdot/d[X]
  for (int k = 0; k < 13; ++k) {
    dehmixdc = 0.0;
    for (int m = 0; m < 13; ++m) {
      dehmixdc += eh_RT[m] * J[k * 14 + m];
    }
    J[k * 14 + 13] = tmp2 * c_R[k] - tmp3 * dehmixdc;
  }
  // dTdot/dT
  J[195] = -tmp1 + tmp2 * dcmixdT - tmp3 * dehmixdT;
#else
  amrex::Abort();
#endif
}

// aJacobian, only the entries in aJacobian_csr_pattern, in compressed sparse
// row (CSR) order
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
aJacobian_csr(
  amrex::Real* /*Jv*/,
  const amrex::Real* /*sc*/,
  const amrex::Real /*T*/,
  const int /*consP*/)
{
  amrex::Abort("aJacobian_csr is not available for this mechanism");
}

// the compressed sparse row (CSR) pattern of aJacobian_csr (JacobianCSR),
// base 0: the values of row i are entries row_ptr[i] to row_ptr[i+1]-1 of
// aJacobian_csr, and col_idx holds the column of each. Rows dwdot[k]/dt then
// dTdot, columns d/d[k] then d/dT; row_ptr has NUM_SPECIES+2 entries.
constexpr int NUM_JAC_ENTRIES = JacobianCSR::nnz;
inline void
aJacobian_csr_pattern(int* row_ptr, int* col_idx)
{
  for (int i = 0; i <= JacobianCSR::n; ++i) {
    row_ptr[i] = JacobianCSR::row_ptr()[i];
  }
  for (int i = 0; i < JacobianCSR::nnz; ++i) {
    col_idx[i] = JacobianCSR::col_idx()[i];
  }
}

// compute the reaction Jacobian
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
DWDOT(
  amrex::Real* J,
  const amrex::Real* sc,
  const amrex::Real* Tp,
  const int* consP)
{
  amrex::Real c[13];

  for (int k = 0; k < 13; k++) {
    c[k] = 1.e6 * sc[k];
  }

  aJacobian(J, c, *Tp, *consP);

  // dwdot[k]/dT
  // dTdot/d[X]
  for (int k = 0; k < 13; k++) {
    J[182 + k] *= 1.e-6;
    J[k * 14 + 13] *= 1.e6;
  }
}

// Transport function declarations

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetLENIMC(int* LENIMC)
{
  *LENIMC = 54;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetLENRMC(int* LENRMC)
{
  *LENRMC = 3666;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetNO(int* NO)
{
  *NO = 4;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetKK(int* KK)
{
  *KK = 13;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetNLITE(int* NLITE)
{
  *NLITE = 2;
}

// Patm in ergs/cm3
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetPATM(amrex::Real* PATM)
{
  *PATM = 0.1013250000000000E+07;
}

// the molecular weights in g/mol
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetWT(amrex::Real* WT)
{
  get_mw(WT);
}

// the lennard-jones potential well depth eps/kb in K
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetEPS(amrex::Real* EPS)
{
  EPS[0] = 3.80000000E+01;
  EPS[1] = 1.45000000E+02;
  EPS[2] = 8.00000000E+01;
  EPS[3] = 1.07400000E+02;
  EPS[4] = 8.00000000E+01;
  EPS[5] = 5.72400000E+02;
  EPS[6] = 1.07400000E+02;
  EPS[7] = 1.44000000E+02;
  EPS[8] = 1.41400000E+02;
  EPS[9] = 9.81000000E+01;
  EPS[10] = 2.44000000E+02;
  EPS[11] = 4.98000000E+02;
  EPS[12] = 9.75300000E+01;
}

// the lennard-jones collision diameter in Angstroms
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetSIG(amrex::Real* SIG)
{
  SIG[0] = 2.92000000E+00;
  SIG[1] = 2.05000000E+00;
  SIG[2] = 2.75000000E+00;
  SIG[3] = 3.45800000E+00;
  SIG[4] = 2.75000000E+00;
  SIG[5] = 2.60500000E+00;
  SIG[6] = 3.45800000E+00;
  SIG[7] = 3.80000000E+00;
  SIG[8] = 3.74600000E+00;
  SIG[9] = 3.65000000E+00;
  SIG[10] = 3.76300000E+00;
  SIG[11] = 3.59000000E+00;
  SIG[12] = 3.62100000E+00;
}

// the dipole moment in Debye
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetDIP(amrex::Real* DIP)
{
  DIP[0] = 0.00000000E+00;
  DIP[1] = 0.00000000E+00;
  DIP[2] = 0.00000000E+00;
  DIP[3] = 0.00000000E+00;
  DIP[4] = 0.00000000E+00;
  DIP[5] = 1.84400000E+00;
  DIP[6] = 0.00000000E+00;
  DIP[7] = 0.00000000E+00;
  DIP[8] = 0.00000000E+00;
  DIP[9] = 0.00000000E+00;
  DIP[10] = 0.00000000E+00;
  DIP[11] = 0.00000000E+00;
  DIP[12] = 0.00000000E+00;
}

// the polarizability in cubic Angstroms
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetPOL(amrex::Real* POL)
{
  POL[0] = 7.90000000E-01;
  POL[1] = 0.00000000E+00;
  POL[2] = 0.00000000E+00;
  POL[3] = 1.60000000E+00;
  POL[4] = 0.00000000E+00;
  POL[5] = 0.00000000E+00;
  POL[6] = 0.00000000E+00;
  POL[7] = 0.00000000E+00;
  POL[8] = 2.60000000E+00;
  POL[9] = 1.95000000E+00;
  POL[10] = 2.65000000E+00;
  POL[11] = 0.00000000E+00;
  POL[12] = 1.76000000E+00;
}

// the rotational relaxation collision number at 298 K
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetZROT(amrex::Real* ZROT)
{
  ZROT[0] = 2.80000000E+02;
  ZROT[1] = 0.00000000E+00;
  ZROT[2] = 0.00000000E+00;
  ZROT[3] = 3.80000000E+00;
  ZROT[4] = 0.00000000E+00;
  ZROT[5] = 4.00000000E+00;
  ZROT[6] = 1.00000000E+00;
  ZROT[7] = 0.00000000E+00;
  ZROT[8] = 1.30000000E+01;
  ZROT[9] = 1.80000000E+00;
  ZROT[10] = 2.10000000E+00;
  ZROT[11] = 2.00000000E+00;
  ZROT[12] = 4.00000000E+00;
}

// 0: monoatomic, 1: linear, 2: nonlinear
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetNLIN(int* NLIN)
{
  NLIN[0] = 1;
  NLIN[1] = 0;
  NLIN[2] = 0;
  NLIN[3] = 1;
  NLIN[4] = 1;
  NLIN[5] = 2;
  NLIN[6] = 2;
  NLIN[7] = 1;
  NLIN[8] = 2;
  NLIN[9] = 1;
  NLIN[10] = 1;
  NLIN[11] = 2;
  NLIN[12] = 1;
}

// Poly fits for the viscosities, dim NO*KK
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetCOFETA(amrex::Real* COFETA)
{
  COFETA[0] = -1.36873857E+01;
  COFETA[1] = 9.35842797E-01;
  COFETA[2] = -4.02427518E-02;
  COFETA[3] = 1.84930670E-03;
  COFETA[4] = -2.04335191E+01;
  COFETA[5] = 3.65432323E+00;
  COFETA[6] = -3.96630401E-01;
  COFETA[7] = 1.74218970E-02;
  COFETA[8] = -1.50812536E+01;
  COFETA[9] = 1.91607901E+00;
  COFETA[10] = -1.71255574E-01;
  COFETA[11] = 7.67841973E-03;
  COFETA[12] = -1.71484544E+01;
  COFETA[13] = 2.66837001E+00;
  COFETA[14] = -2.69879084E-01;
  COFETA[15] = 1.19874371E-02;
  COFETA[16] = -1.50507042E+01;
  COFETA[17] = 1.91607901E+00;
  COFETA[18] = -1.71255574E-01;
  COFETA[19] = 7.67841973E-03;
  COFETA[20] = -1.12258781E+01;
  COFETA[21] = -1.05997681E+00;
  COFETA[22] = 3.71615427E-01;
  COFETA[23] = -2.15736840E-02;
  COFETA[24] = -1.71329464E+01;
  COFETA[25] = 2.66837001E+00;
  COFETA[26] = -2.69879084E-01;
  COFETA[27] = 1.19874371E-02;
  COFETA[28] = -2.02818263E+01;
  COFETA[29] = 3.64300047E+00;
  COFETA[30] = -3.95397047E-01;
  COFETA[31] = 1.73786355E-02;
  COFETA[32] = -2.00787693E+01;
  COFETA[33] = 3.59166834E+00;
  COFETA[34] = -3.89117421E-01;
  COFETA[35] = 1.71236768E-02;
  COFETA[36] = -1.66554379E+01;
  COFETA[37] = 2.41275472E+00;
  COFETA[38] = -2.36590412E-01;
  COFETA[39] = 1.05422004E-02;
  COFETA[40] = -2.38575564E+01;
  COFETA[41] = 5.07472310E+00;
  COFETA[42] = -5.63400391E-01;
  COFETA[43] = 2.39279367E-02;
  COFETA[44] = -1.94988036E+01;
  COFETA[45] = 2.57529286E+00;
  COFETA[46] = -1.52695010E-01;
  COFETA[47] = 2.72072746E-03;
  COFETA[48] = -1.66091126E+01;
  COFETA[49] = 2.40153089E+00;
  COFETA[50] = -2.35164458E-01;
  COFETA[51] = 1.04818039E-02;
}

// Poly fits for the conductivities, dim NO*KK
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetCOFLAM(amrex::Real* COFLAM)
{
  COFLAM[0] = 8.43271753E+00;
  COFLAM[1] = -1.66935217E-01;
  COFLAM[2] = 7.99823241E-02;
  COFLAM[3] = -1.27814832E-03;
  COFLAM[4] = -8.83638455E-01;
  COFLAM[5] = 3.65432323E+00;
  COFLAM[6] = -3.96630401E-01;
  COFLAM[7] = 1.74218970E-02;
  COFLAM[8] = 1.70406900E+00;
  COFLAM[9] = 1.91607901E+00;
  COFLAM[10] = -1.71255574E-01;
  COFLAM[11] = 7.67841973E-03;
  COFLAM[12] = -7.71495843E-01;
  COFLAM[13] = 2.40932659E+00;
  COFLAM[14] = -2.05632349E-01;
  COFLAM[15] = 8.61076452E-03;
  COFLAM[16] = 1.26557676E+01;
  COFLAM[17] = -2.61586988E+00;
  COFLAM[18] = 4.47281889E-01;
  COFLAM[19] = -1.93751402E-02;
  COFLAM[20] = 2.14323049E+01;
  COFLAM[21] = -8.11752651E+00;
  COFLAM[22] = 1.40569224E+00;
  COFLAM[23] = -6.99854940E-02;
  COFLAM[24] = 9.69658256E-01;
  COFLAM[25] = 1.40142922E+00;
  COFLAM[26] = -2.42219154E-02;
  COFLAM[27] = -1.01745181E-03;
  COFLAM[28] = 1.20494997E+01;
  COFLAM[29] = -3.76614344E+00;
  COFLAM[30] = 7.76834451E-01;
  COFLAM[31] = -4.12502110E-02;
  COFLAM[32] = 1.28823920E+01;
  COFLAM[33] = -4.68358305E+00;
  COFLAM[34] = 9.78698425E-01;
  COFLAM[35] = -5.30333702E-02;
  COFLAM[36] = 1.07693097E+01;
  COFLAM[37] = -2.63761853E+00;
  COFLAM[38] = 5.22230696E-01;
  COFLAM[39] = -2.62543565E-02;
  COFLAM[40] = -1.15090990E+01;
  COFLAM[41] = 5.96351283E+00;
  COFLAM[42] = -5.83372723E-01;
  COFLAM[43] = 2.12079443E-02;
  COFLAM[44] = 5.95069553E+00;
  COFLAM[45] = -2.53093652E+00;
  COFLAM[46] = 7.43218355E-01;
  COFLAM[47] = -4.51955448E-02;
  COFLAM[48] = 1.15083669E+01;
  COFLAM[49] = -2.88590379E+00;
  COFLAM[50] = 5.49477563E-01;
  COFLAM[51] = -2.71842677E-02;
}

// Poly fits for the diffusion coefficients, dim NO*KK*KK
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetCOFD(amrex::Real* COFD)
{
  COFD[0] = -1.01101572E+01;
  COFD[1] = 2.09734978E+00;
  COFD[2] = -6.15187222E-02;
  COFD[3] = 2.84073834E-03;
  COFD[4] = -1.13693074E+01;
  COFD[5] = 2.74859310E+00;
  COFD[6] = -1.45420669E-01;
  COFD[7] = 6.43551166E-03;
  COFD[8] = -1.48105771E+01;
  COFD[9] = 4.22717376E+00;
  COFD[10] = -3.34321453E-01;
  COFD[11] = 1.44958512E-02;
  COFD[12] = -1.08817111E+01;
  COFD[13] = 2.26860923E+00;
  COFD[14] = -8.09985700E-02;
  COFD[15] = 3.54612755E-03;
  COFD[16] = -1.34330593E+01;
  COFD[17] = 3.48645367E+00;
  COFD[18] = -2.40933383E-01;
  COFD[19] = 1.05632226E-02;
  COFD[20] = -1.31771458E+01;
  COFD[21] = 2.89024134E+00;
  COFD[22] = -1.64297275E-01;
  COFD[23] = 7.27546966E-03;
  COFD[24] = -1.17583513E+01;
  COFD[25] = 2.50878138E+00;
  COFD[26] = -1.13680555E-01;
  COFD[27] = 5.03184823E-03;
  COFD[28] = -1.46273835E+01;
  COFD[29] = 3.81898453E+00;
  COFD[30] = -2.82823132E-01;
  COFD[31] = 1.23246872E-02;
  COFD[32] = -1.43273141E+01;
  COFD[33] = 3.17801656E+00;
  COFD[34] = -2.01568229E-01;
  COFD[35] = 8.88580743E-03;
  COFD[36] = -1.55529334E+01;
  COFD[37] = 3.47737076E+00;
  COFD[38] = -2.39733314E-01;
  COFD[39] = 1.05102929E-02;
  COFD[40] = -1.08850385E+01;
  COFD[41] = 2.26860923E+00;
  COFD[42] = -8.09985700E-02;
  COFD[43] = 3.54612755E-03;
  COFD[44] = -1.34348189E+01;
  COFD[45] = 3.48645367E+00;
  COFD[46] = -2.40933383E-01;
  COFD[47] = 1.05632226E-02;
  COFD[48] = -1.31921872E+01;
  COFD[49] = 2.89024134E+00;
  COFD[50] = -1.64297275E-01;
  COFD[51] = 7.27546966E-03;
  COFD[52] = -1.43474716E+01;
  COFD[53] = 3.17801656E+00;
  COFD[54] = -2.01568229E-01;
  COFD[55] = 8.88580743E-03;
  COFD[56] = -1.32076952E+01;
  COFD[57] = 2.89024134E+00;
  COFD[58] = -1.64297275E-01;
  COFD[59] = 7.27546966E-03;
  COFD[60] = -1.69932880E+01;
  COFD[61] = 4.56536873E+00;
  COFD[62] = -3.74755086E-01;
  COFD[63] = 1.61113959E-02;
  COFD[64] = -1.94369504E+01;
  COFD[65] = 5.54662990E+00;
  COFD[66] = -4.80163449E-01;
  COFD[67] = 1.98117670E-02;
  COFD[68] = -1.92926582E+01;
  COFD[69] = 5.10397931E+00;
  COFD[70] = -4.37926838E-01;
  COFD[71] = 1.85817488E-02;
  COFD[72] = -2.10170231E+01;
  COFD[73] = 5.50384428E+00;
  COFD[74] = -4.77353755E-01;
  COFD[75] = 1.97989312E-02;
  COFD[76] = -1.93086055E+01;
  COFD[77] = 5.10397931E+00;
  COFD[78] = -4.37926838E-01;
  COFD[79] = 1.85817488E-02;
  COFD[80] = -1.22904449E+01;
  COFD[81] = 1.11322176E+00;
  COFD[82] = 2.12292767E-01;
  COFD[83] = -1.43945474E-02;
  COFD[84] = -1.17592571E+01;
  COFD[85] = 2.50878138E+00;
  COFD[86] = -1.13680555E-01;
  COFD[87] = 5.03184823E-03;
  COFD[88] = -1.46278501E+01;
  COFD[89] = 3.81898453E+00;
  COFD[90] = -2.82823132E-01;
  COFD[91] = 1.23246872E-02;
  COFD[92] = -1.43324302E+01;
  COFD[93] = 3.17801656E+00;
  COFD[94] = -2.01568229E-01;
  COFD[95] = 8.88580743E-03;
  COFD[96] = -1.55606272E+01;
  COFD[97] = 3.47737076E+00;
  COFD[98] = -2.39733314E-01;
  COFD[99] = 1.05102929E-02;
  COFD[100] = -1.43527993E+01;
  COFD[101] = 3.17801656E+00;
  COFD[102] = -2.01568229E-01;
  COFD[103] = 8.88580743E-03;
  COFD[104] = -2.05506234E+01;
  COFD[105] = 5.37081763E+00;
  COFD[106] = -4.66090624E-01;
  COFD[107] = 1.95472205E-02;
  COFD[108] = -1.55684413E+01;
  COFD[109] = 3.47737076E+00;
  COFD[110] = -2.39733314E-01;
  COFD[111] = 1.05102929E-02;
  COFD[112] = -1.24465883E+01;
  COFD[113] = 2.74395468E+00;
  COFD[114] = -1.44816789E-01;
  COFD[115] = 6.40923160E-03;
  COFD[116] = -1.58250249E+01;
  COFD[117] = 4.22424999E+00;
  COFD[118] = -3.34065524E-01;
  COFD[119] = 1.44899166E-02;
  COFD[120] = -1.50765022E+01;
  COFD[121] = 3.47529865E+00;
  COFD[122] = -2.39459410E-01;
  COFD[123] = 1.04982068E-02;
  COFD[124] = -1.63266075E+01;
  COFD[125] = 3.80888426E+00;
  COFD[126] = -2.81518975E-01;
  COFD[127] = 1.22683779E-02;
  COFD[128] = -1.50910695E+01;
  COFD[129] = 3.47529865E+00;
  COFD[130] = -2.39459410E-01;
  COFD[131] = 1.04982068E-02;
  COFD[132] = -2.11595239E+01;
  COFD[133] = 5.55326346E+00;
  COFD[134] = -4.81367060E-01;
  COFD[135] = 1.98777985E-02;
  COFD[136] = -1.63315128E+01;
  COFD[137] = 3.80888426E+00;
  COFD[138] = -2.81518975E-01;
  COFD[139] = 1.22683779E-02;
  COFD[140] = -1.73757634E+01;
  COFD[141] = 4.22173009E+00;
  COFD[142] = -3.33873676E-01;
  COFD[143] = 1.44873144E-02;
  COFD[144] = -1.24017835E+01;
  COFD[145] = 2.73189589E+00;
  COFD[146] = -1.43247253E-01;
  COFD[147] = 6.34092566E-03;
  COFD[148] = -1.57745921E+01;
  COFD[149] = 4.21409920E+00;
  COFD[150] = -3.33062255E-01;
  COFD[151] = 1.44597583E-02;
  COFD[152] = -1.49995879E+01;
  COFD[153] = 3.44541570E+00;
  COFD[154] = -2.35504279E-01;
  COFD[155] = 1.03234710E-02;
  COFD[156] = -1.62632517E+01;
  COFD[157] = 3.78232327E+00;
  COFD[158] = -2.78091020E-01;
  COFD[159] = 1.21204556E-02;
  COFD[160] = -1.50146503E+01;
  COFD[161] = 3.44541570E+00;
  COFD[162] = -2.35504279E-01;
  COFD[163] = 1.03234710E-02;
  COFD[164] = -2.09468921E+01;
  COFD[165] = 5.38953715E+00;
  COFD[166] = -4.50408675E-01;
  COFD[167] = 1.81529802E-02;
  COFD[168] = -1.62683772E+01;
  COFD[169] = 3.78232327E+00;
  COFD[170] = -2.78091020E-01;
  COFD[171] = 1.21204556E-02;
  COFD[172] = -1.73307748E+01;
  COFD[173] = 4.20606890E+00;
  COFD[174] = -3.32089585E-01;
  COFD[175] = 1.44206159E-02;
  COFD[176] = -1.72735143E+01;
  COFD[177] = 4.18497513E+00;
  COFD[178] = -3.29539027E-01;
  COFD[179] = 1.43182112E-02;
  COFD[180] = -1.15390117E+01;
  COFD[181] = 2.39766432E+00;
  COFD[182] = -9.82793103E-02;
  COFD[183] = 4.32017385E-03;
  COFD[184] = -1.44167015E+01;
  COFD[185] = 3.71828459E+00;
  COFD[186] = -2.70283303E-01;
  COFD[187] = 1.18033669E-02;
  COFD[188] = -1.40404440E+01;
  COFD[189] = 3.05140842E+00;
  COFD[190] = -1.84733119E-01;
  COFD[191] = 8.13948922E-03;
  COFD[192] = -1.52655779E+01;
  COFD[193] = 3.36052328E+00;
  COFD[194] = -2.24561609E-01;
  COFD[195] = 9.85226394E-03;
  COFD[196] = -1.40596703E+01;
  COFD[197] = 3.05140842E+00;
  COFD[198] = -1.84733119E-01;
  COFD[199] = 8.13948922E-03;
  COFD[200] = -2.08190297E+01;
  COFD[201] = 5.43015948E+00;
  COFD[202] = -4.69521166E-01;
  COFD[203] = 1.95260663E-02;
  COFD[204] = -1.52727568E+01;
  COFD[205] = 3.36052328E+00;
  COFD[206] = -2.24561609E-01;
  COFD[207] = 9.85226394E-03;
  COFD[208] = -1.60949759E+01;
  COFD[209] = 3.71484610E+00;
  COFD[210] = -2.69931604E-01;
  COFD[211] = 1.17921826E-02;
  COFD[212] = -1.60731016E+01;
  COFD[213] = 3.70643306E+00;
  COFD[214] = -2.69098650E-01;
  COFD[215] = 1.17672122E-02;
  COFD[216] = -1.50704901E+01;
  COFD[217] = 3.28270831E+00;
  COFD[218] = -2.14919154E-01;
  COFD[219] = 9.45426015E-03;
  COFD[220] = -1.38334846E+01;
  COFD[221] = 3.25876188E+00;
  COFD[222] = -2.12025538E-01;
  COFD[223] = 9.33788540E-03;
  COFD[224] = -1.76350845E+01;
  COFD[225] = 4.86306236E+00;
  COFD[226] = -4.11591341E-01;
  COFD[227] = 1.76374697E-02;
  COFD[228] = -1.71054606E+01;
  COFD[229] = 4.15727089E+00;
  COFD[230] = -3.26197712E-01;
  COFD[231] = 1.41845166E-02;
  COFD[232] = -1.83320058E+01;
  COFD[233] = 4.42763083E+00;
  COFD[234] = -3.57799694E-01;
  COFD[235] = 1.54119802E-02;
  COFD[236] = -1.71276808E+01;
  COFD[237] = 4.15727089E+00;
  COFD[238] = -3.26197712E-01;
  COFD[239] = 1.41845166E-02;
  COFD[240] = -2.04711744E+01;
  COFD[241] = 4.90612781E+00;
  COFD[242] = -3.64461703E-01;
  COFD[243] = 1.35314079E-02;
  COFD[244] = -1.83409264E+01;
  COFD[245] = 4.42763083E+00;
  COFD[246] = -3.57799694E-01;
  COFD[247] = 1.54119802E-02;
  COFD[248] = -1.93498229E+01;
  COFD[249] = 4.85326981E+00;
  COFD[250] = -4.10383457E-01;
  COFD[251] = 1.75874668E-02;
  COFD[252] = -1.92858700E+01;
  COFD[253] = 4.82656474E+00;
  COFD[254] = -4.07065338E-01;
  COFD[255] = 1.74490450E-02;
  COFD[256] = -1.80746607E+01;
  COFD[257] = 4.33375078E+00;
  COFD[258] = -3.46613360E-01;
  COFD[259] = 1.49664854E-02;
  COFD[260] = -2.12741450E+01;
  COFD[261] = 5.36983045E+00;
  COFD[262] = -4.66949298E-01;
  COFD[263] = 1.96230747E-02;
  COFD[264] = -1.60933178E+01;
  COFD[265] = 4.12239975E+00;
  COFD[266] = -3.21967435E-01;
  COFD[267] = 1.40137861E-02;
  COFD[268] = -1.94975069E+01;
  COFD[269] = 5.45465813E+00;
  COFD[270] = -4.72191282E-01;
  COFD[271] = 1.96222670E-02;
  COFD[272] = -1.93451923E+01;
  COFD[273] = 4.98023556E+00;
  COFD[274] = -4.24662415E-01;
  COFD[275] = 1.81182271E-02;
  COFD[276] = -2.07961757E+01;
  COFD[277] = 5.33167186E+00;
  COFD[278] = -4.64969079E-01;
  COFD[279] = 1.96541793E-02;
  COFD[280] = -1.93649094E+01;
  COFD[281] = 4.98023556E+00;
  COFD[282] = -4.24662415E-01;
  COFD[283] = 1.81182271E-02;
  COFD[284] = -1.74864760E+01;
  COFD[285] = 3.47858122E+00;
  COFD[286] = -1.45832160E-01;
  COFD[287] = 2.78394781E-03;
  COFD[288] = -2.08036231E+01;
  COFD[289] = 5.33167186E+00;
  COFD[290] = -4.64969079E-01;
  COFD[291] = 1.96541793E-02;
  COFD[292] = -2.11796367E+01;
  COFD[293] = 5.44727373E+00;
  COFD[294] = -4.71391887E-01;
  COFD[295] = 1.95937212E-02;
  COFD[296] = -2.11237647E+01;
  COFD[297] = 5.42708301E+00;
  COFD[298] = -4.69182457E-01;
  COFD[299] = 1.95137032E-02;
  COFD[300] = -2.04192662E+01;
  COFD[301] = 5.19184762E+00;
  COFD[302] = -4.48214261E-01;
  COFD[303] = 1.89828776E-02;
  COFD[304] = -2.15520811E+01;
  COFD[305] = 5.29044987E+00;
  COFD[306] = -4.30176835E-01;
  COFD[307] = 1.69893929E-02;
  COFD[308] = -1.89129476E+01;
  COFD[309] = 3.94989870E+00;
  COFD[310] = -2.16444590E-01;
  COFD[311] = 6.20106378E-03;
  COFD[312] = -1.15142749E+01;
  COFD[313] = 2.39129029E+00;
  COFD[314] = -9.74011757E-02;
  COFD[315] = 4.27981872E-03;
  COFD[316] = -1.43969980E+01;
  COFD[317] = 3.71538010E+00;
  COFD[318] = -2.69985830E-01;
  COFD[319] = 1.17938854E-02;
  COFD[320] = -1.40128425E+01;
  COFD[321] = 3.04430574E+00;
  COFD[322] = -1.83804326E-01;
  COFD[323] = 8.09903794E-03;
  COFD[324] = -1.52405047E+01;
  COFD[325] = 3.35424451E+00;
  COFD[326] = -2.23763317E-01;
  COFD[327] = 9.81839474E-03;
  COFD[328] = -1.40320699E+01;
  COFD[329] = 3.04430574E+00;
  COFD[330] = -1.83804326E-01;
  COFD[331] = 8.09903794E-03;
  COFD[332] = -2.07446991E+01;
  COFD[333] = 5.40970250E+00;
  COFD[334] = -4.67408342E-01;
  COFD[335] = 1.94554134E-02;
  COFD[336] = -1.52476841E+01;
  COFD[337] = 3.35424451E+00;
  COFD[338] = -2.23763317E-01;
  COFD[339] = 9.81839474E-03;
  COFD[340] = -1.60779565E+01;
  COFD[341] = 3.71205615E+00;
  COFD[342] = -2.69650779E-01;
  COFD[343] = 1.17835023E-02;
  COFD[344] = -1.60555728E+01;
  COFD[345] = 3.70344461E+00;
  COFD[346] = -2.68789275E-01;
  COFD[347] = 1.17571822E-02;
  COFD[348] = -1.50514837E+01;
  COFD[349] = 3.27883501E+00;
  COFD[350] = -2.14449247E-01;
  COFD[351] = 9.43528002E-03;
  COFD[352] = -1.80463808E+01;
  COFD[353] = 4.32625410E+00;
  COFD[354] = -3.45671307E-01;
  COFD[355] = 1.49267419E-02;
  COFD[356] = -2.03877648E+01;
  COFD[357] = 5.18377705E+00;
  COFD[358] = -4.47275096E-01;
  COFD[359] = 1.89465872E-02;
  COFD[360] = -1.50325607E+01;
  COFD[361] = 3.27500874E+00;
  COFD[362] = -2.13985695E-01;
  COFD[363] = 9.41658443E-03;
}

// List of specs with small weight, dim NLITE
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetKTDIF(int* KTDIF)
{
  KTDIF[0] = 0;
  KTDIF[1] = 1;
}

// Poly fits for thermal diff ratios, dim NO*NLITE*KK
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetCOFTD(amrex::Real* COFTD)
{
  COFTD[0] = 0.00000000E+00;
  COFTD[1] = 0.00000000E+00;
  COFTD[2] = 0.00000000E+00;
  COFTD[3] = 0.00000000E+00;
  COFTD[4] = -1.42938361E-01;
  COFTD[5] = -7.20339571E-05;
  COFTD[6] = 3.76490844E-08;
  COFTD[7] = -6.02045275E-12;
  COFTD[8] = 4.01590915E-01;
  COFTD[9] = 3.71667529E-05;
  COFTD[10] = -1.69595200E-08;
  COFTD[11] = 3.02492179E-12;
  COFTD[12] = 4.21933240E-01;
  COFTD[13] = 1.09392811E-04;
  COFTD[14] = -5.70265230E-08;
  COFTD[15] = 9.47972316E-12;
  COFTD[16] = 4.07726918E-01;
  COFTD[17] = 3.77346326E-05;
  COFTD[18] = -1.72186486E-08;
  COFTD[19] = 3.07114029E-12;
  COFTD[20] = 2.93840813E-02;
  COFTD[21] = 6.14740363E-04;
  COFTD[22] = -2.79219580E-07;
  COFTD[23] = 3.93773307E-11;
  COFTD[24] = 4.23566379E-01;
  COFTD[25] = 1.09816228E-04;
  COFTD[26] = -5.72472505E-08;
  COFTD[27] = 9.51641548E-12;
  COFTD[28] = 3.28376576E-01;
  COFTD[29] = 1.63281054E-04;
  COFTD[30] = -8.53639868E-08;
  COFTD[31] = 1.36609647E-11;
  COFTD[32] = 3.36611429E-01;
  COFTD[33] = 1.61517586E-04;
  COFTD[34] = -8.45005044E-08;
  COFTD[35] = 1.35503199E-11;
  COFTD[36] = 4.25669899E-01;
  COFTD[37] = 8.57080839E-05;
  COFTD[38] = -4.40938041E-08;
  COFTD[39] = 7.44327050E-12;
  COFTD[40] = 2.93003439E-01;
  COFTD[41] = 3.61965587E-04;
  COFTD[42] = -1.82569446E-07;
  COFTD[43] = 2.78232356E-11;
  COFTD[44] = 1.27212495E-01;
  COFTD[45] = 5.64490080E-04;
  COFTD[46] = -2.67236602E-07;
  COFTD[47] = 3.87296021E-11;
  COFTD[48] = 4.26375047E-01;
  COFTD[49] = 8.43531681E-05;
  COFTD[50] = -4.33421152E-08;
  COFTD[51] = 7.32435551E-12;
  COFTD[52] = 1.42938361E-01;
  COFTD[53] = 7.20339571E-05;
  COFTD[54] = -3.76490844E-08;
  COFTD[55] = 6.02045275E-12;
  COFTD[56] = 0.00000000E+00;
  COFTD[57] = 0.00000000E+00;
  COFTD[58] = 0.00000000E+00;
  COFTD[59] = 0.00000000E+00;
  COFTD[60] = 2.36553509E-01;
  COFTD[61] = 4.20793242E-04;
  COFTD[62] = -2.08228234E-07;
  COFTD[63] = 3.11985904E-11;
  COFTD[64] = 1.83297235E-01;
  COFTD[65] = 5.45489977E-04;
  COFTD[66] = -2.62927358E-07;
  COFTD[67] = 3.85957579E-11;
  COFTD[68] = 2.38333491E-01;
  COFTD[69] = 4.23959563E-04;
  COFTD[70] = -2.09795078E-07;
  COFTD[71] = 3.14333488E-11;
  COFTD[72] = -1.62004323E-01;
  COFTD[73] = 7.99240856E-04;
  COFTD[74] = -3.19961609E-07;
  COFTD[75] = 4.17818927E-11;
  COFTD[76] = 1.83650603E-01;
  COFTD[77] = 5.46541596E-04;
  COFTD[78] = -2.63434241E-07;
  COFTD[79] = 3.86701645E-11;
  COFTD[80] = 1.05208775E-01;
  COFTD[81] = 5.91703451E-04;
  COFTD[82] = -2.77538602E-07;
  COFTD[83] = 3.99692258E-11;
  COFTD[84] = 1.10217028E-01;
  COFTD[85] = 5.91754604E-04;
  COFTD[86] = -2.78041731E-07;
  COFTD[87] = 4.00883897E-11;
  COFTD[88] = 2.02900996E-01;
  COFTD[89] = 5.11489444E-04;
  COFTD[90] = -2.48569774E-07;
  COFTD[91] = 3.67121815E-11;
  COFTD[92] = -1.08255079E-02;
  COFTD[93] = 7.78686183E-04;
  COFTD[94] = -3.46573249E-07;
  COFTD[95] = 4.82597196E-11;
  COFTD[96] = -1.48883849E-01;
  COFTD[97] = 8.37847629E-04;
  COFTD[98] = -3.42317799E-07;
  COFTD[99] = 4.52591744E-11;
  COFTD[100] = 2.04261935E-01;
  COFTD[101] = 5.09601696E-04;
  COFTD[102] = -2.47782296E-07;
  COFTD[103] = 3.66104608E-11;
}

// compute the critical parameters for each species
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
GET_CRITPARAMS(
  amrex::Real* Tci, amrex::Real* ai, amrex::Real* bi, amrex::Real* acentric_i)
{

  amrex::Real EPS[13];
  amrex::Real SIG[13];
  amrex::Real wt[13];
  amrex::Real Rcst = 83.144598; // in bar [CGS] !
  amrex::Real avogadro = 6.02214199e23;
  amrex::Real boltzmann = 1.3806503e-16; // we work in CGS

  egtransetEPS(EPS);
  egtransetSIG(SIG);
  get_mw(wt);

  // species 0: H2
  // Imported from NIST
  Tci[0] = 33.145000;
  ai[0] =
    1e6 * 0.42748 * Rcst * Rcst * Tci[0] * Tci[0] / (wt[0] * wt[0] * 12.964000);
  bi[0] = 0.08664 * Rcst * Tci[0] / (wt[0] * 12.964000);
  acentric_i[0] = -0.219000;

  // species 1: H
  Tci[1] = 1.316 * EPS[1];
  ai[1] = (5.55 * avogadro * avogadro * EPS[1] * boltzmann * 1e-24 * SIG[1] *
           SIG[1] * SIG[1]) /
          (wt[1] * wt[1]);
  bi[1] = 0.855 * avogadro * 1e-24 * SIG[1] * SIG[1] * SIG[1] / (wt[1]);
  acentric_i[1] = 0.0;

  // species 2: O
  Tci[2] = 1.316 * EPS[2];
  ai[2] = (5.55 * avogadro * avogadro * EPS[2] * boltzmann * 1e-24 * SIG[2] *
           SIG[2] * SIG[2]) /
          (wt[2] * wt[2]);
  bi[2] = 0.855 * avogadro * 1e-24 * SIG[2] * SIG[2] * SIG[2] / (wt[2]);
  acentric_i[2] = 0.0;

  // species 3: O2
  // Imported from NIST
  Tci[3] = 154.581000;
  ai[3] =
    1e6 * 0.42748 * Rcst * Rcst * Tci[3] * Tci[3] / (wt[3] * wt[3] * 50.430466);
  bi[3] = 0.08664 * Rcst * Tci[3] / (wt[3] * 50.430466);
  acentric_i[3] = 0.022200;

  // species 4: OH
  Tci[4] = 1.316 * EPS[4];
  ai[4] = (5.55 * avogadro * avogadro * EPS[4] * boltzmann * 1e-24 * SIG[4] *
           SIG[4] * SIG[4]) /
          (wt[4] * wt[4]);
  bi[4] = 0.855 * avogadro * 1e-24 * SIG[4] * SIG[4] * SIG[4] / (wt[4]);
  acentric_i[4] = 0.0;

  // species 5: H2O
  // Imported from NIST
  Tci[5] = 647.096000;
  ai[5] = 1e6 * 0.42748 * Rcst * Rcst * Tci[5] * Tci[5] /
          (wt[5] * wt[5] * 220.640000);
  bi[5] = 0.08664 * Rcst * Tci[5] / (wt[5] * 220.640000);
  acentric_i[5] = 0.344300;

  // species 6: HO2
  Tci[6] = 1.316 * EPS[6];
  ai[6] = (5.55 * avogadro * avogadro * EPS[6] * boltzmann * 1e-24 * SIG[6] *
           SIG[6] * SIG[6]) /
          (wt[6] * wt[6]);
  bi[6] = 0.855 * avogadro * 1e-24 * SIG[6] * SIG[6] * SIG[6] / (wt[6]);
  acentric_i[6] = 0.0;

  // species 7: CH3
  Tci[7] = 1.316 * EPS[7];
  ai[7] = (5.55 * avogadro * avogadro * EPS[7] * boltzmann * 1e-24 * SIG[7] *
           SIG[7] * SIG[7]) /
          (wt[7] * wt[7]);
  bi[7] = 0.855 * avogadro * 1e-24 * SIG[7] * SIG[7] * SIG[7] / (wt[7]);
  acentric_i[7] = 0.0;

  // species 8: CH4
  // Imported from NIST
  Tci[8] = 190.560000;
  ai[8] =
    1e6 * 0.42748 * Rcst * Rcst * Tci[8] * Tci[8] / (wt[8] * wt[8] * 45.990000);
  bi[8] = 0.08664 * Rcst * Tci[8] / (wt[8] * 45.990000);
  acentric_i[8] = 0.011000;

  // species 9: CO
  // Imported from NIST
  Tci[9] = 132.850000;
  ai[9] =
    1e6 * 0.42748 * Rcst * Rcst * Tci[9] * Tci[9] / (wt[9] * wt[9] * 34.940000);
  bi[9] = 0.08664 * Rcst * Tci[9] / (wt[9] * 34.940000);
  acentric_i[9] = 0.045000;

  // species 10: CO2
  // Imported from NIST
  Tci[10] = 304.120000;
  ai[10] = 1e6 * 0.42748 * Rcst * Rcst * Tci[10] * Tci[10] /
           (wt[10] * wt[10] * 73.740000);
  bi[10] = 0.08664 * Rcst * Tci[10] / (wt[10] * 73.740000);
  acentric_i[10] = 0.225000;

  // species 11: CH2O
  Tci[11] = 1.316 * EPS[11];
  ai[11] = (5.55 * avogadro * avogadro * EPS[11] * boltzmann * 1e-24 * SIG[11] *
            SIG[11] * SIG[11]) /
           (wt[11] * wt[11]);
  bi[11] = 0.855 * avogadro * 1e-24 * SIG[11] * SIG[11] * SIG[11] / (wt[11]);
  acentric_i[11] = 0.0;

  // species 12: N2
  // Imported from NIST
  Tci[12] = 126.192000;
  ai[12] = 1e6 * 0.42748 * Rcst * Rcst * Tci[12] * Tci[12] /
           (wt[12] * wt[12] * 33.958000);
  bi[12] = 0.08664 * Rcst * Tci[12] / (wt[12] * 33.958000);
  acentric_i[12] = 0.037200;
}

// compute the critical parameter quantities for each species for SRK
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
GET_CRITPARAMS_SRK(
  amrex::Real* sqrtOneOverTc,
  amrex::Real* sqrtAsti,
  amrex::Real* Bi,
  amrex::Real* Fomega)
{

  // species 0: H2
  // Imported from NIST
  sqrtOneOverTc[0] = 1.7369646834812e-01;
  sqrtAsti[0] = 2.4822751673214e+05;
  Bi[0] = 9.1356815940508e+00;
  Fomega[0] = 1.3798618890700e-01;

  // species 1: H
  // Computed from Lennard-Jones
  sqrtOneOverTc[1] = 7.2391579785311e-02;
  sqrtAsti[1] = 5.8451221185793e+05;
  Bi[1] = 4.4006634563410e+00;
  Fomega[1] = 4.8508000000000e-01;

  // species 2: O
  // Computed from Lennard-Jones
  sqrtOneOverTc[2] = 9.7460146948181e-02;
  sqrtAsti[2] = 4.2500156012386e+04;
  Bi[2] = 6.6930234851885e-01;
  Fomega[2] = 4.8508000000000e-01;

  // species 3: O2
  // Imported from NIST
  sqrtOneOverTc[3] = 8.0430717653241e-02;
  sqrtAsti[3] = 3.6981006484573e+04;
  Bi[3] = 6.9006941683238e-01;
  Fomega[3] = 5.1945301904908e-01;

  // species 4: OH
  // Computed from Lennard-Jones
  sqrtOneOverTc[4] = 9.7460146948181e-02;
  sqrtAsti[4] = 3.9981183985545e+04;
  Bi[4] = 6.2963299076575e-01;
  Fomega[4] = 4.8508000000000e-01;

  // species 5: H2O
  // Imported from NIST
  sqrtOneOverTc[5] = 3.9311140369715e-02;
  sqrtAsti[5] = 1.3145716516138e+05;
  Bi[5] = 1.1727425465638e+00;
  Fomega[5] = 1.0013577274636e+00;

  // species 6: HO2
  // Computed from Lennard-Jones
  sqrtOneOverTc[6] = 8.4114315417892e-02;
  sqrtAsti[6] = 3.3657825710980e+04;
  Bi[6] = 6.4505861132042e-01;
  Fomega[6] = 4.8508000000000e-01;

  // species 7: CH3
  // Computed from Lennard-Jones
  sqrtOneOverTc[7] = 7.2642504557751e-02;
  sqrtAsti[7] = 9.8558148656101e+04;
  Bi[7] = 1.8791630452967e+00;
  Fomega[7] = 4.8508000000000e-01;

  // species 8: CH4
  // Imported from NIST
  sqrtOneOverTc[8] = 7.2440948474968e-02;
  sqrtAsti[8] = 9.5215224135411e+04;
  Bi[8] = 1.8605238111914e+00;
  Fomega[8] = 5.0213035482700e-01;

  // species 9: CO
  // Imported from NIST
  sqrtOneOverTc[9] = 8.6759935530451e-02;
  sqrtAsti[9] = 4.3619324712923e+04;
  Bi[9] = 9.7786303823350e-01;
  Fomega[9] = 5.5459948367500e-01;

  // species 10: CO2
  // Imported from NIST
  sqrtOneOverTc[10] = 5.7342616962522e-02;
  sqrtAsti[10] = 4.3746554457255e+04;
  Bi[10] = 6.7507625063210e-01;
  Fomega[10] = 8.2653709187500e-01;

  // species 11: CH2O
  // Computed from Lennard-Jones
  sqrtOneOverTc[11] = 3.9062261583604e-02;
  sqrtAsti[11] = 8.4274889632487e+04;
  Bi[11] = 7.9341968505345e-01;
  Fomega[11] = 4.8508000000000e-01;

  // species 12: N2
  // Imported from NIST
  sqrtOneOverTc[12] = 8.9019282240563e-02;
  sqrtAsti[12] = 4.2022083887070e+04;
  Bi[12] = 9.5558005529504e-01;
  Fomega[12] = 5.4259343186608e-01;
}

// the CEPTR CVODE solvers need these patterns; mechanisms without them still
// build, and ask for regeneration if a CEPTR solver is chosen
#define PELE_MECHANISM_HAS_SPARSE_LU

// the pattern of the LU factors of I - gamma aJacobian (sparse_lu_factor,
// Source/Reactions/SparseLU.H): compressed sparse row (CSR, base 0), each row's
// columns in the order of elimination, the position of each diagonal, and the
// order of elimination
struct JacobianLU
{
  static constexpr int n = 14;
  static constexpr int nnz = 196;
  // the dense block: the last dense_n unknowns of the order, from step
  // dense_start, whose rows hold every column of the block as their last
  // dense_n entries (0: no block)
  static constexpr int dense_start = 0;
  static constexpr int dense_n = 14;
  AMREX_GPU_HOST_DEVICE static const int* row_ptr() noexcept
  {
    static constexpr int a[15] = {0,   14,  28,  42,  56,  70,  84, 98,
                                  112, 126, 140, 154, 168, 182, 196};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* col_idx() noexcept
  {
    static constexpr int a[196] = {
      0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,
      7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13,
      0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,
      7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13,
      0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,
      7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13,
      0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,
      7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13,
      0, 1, 2, 3,  4,  5,  6,  7, 8, 9, 10, 11, 12, 13, 0, 1, 2, 3,  4,  5,  6,
      7, 8, 9, 10, 11, 12, 13};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* diag() noexcept
  {
    static constexpr int a[14] = {0,   15,  30,  45,  60,  75,  90,
                                  105, 120, 135, 150, 165, 180, 195};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* order() noexcept
  {
    static constexpr int a[14] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13};
    return a;
  }
  // the step of the order at which each unknown is eliminated: column k of a
  // row that holds every column is its order_pos[k]-th entry
  AMREX_GPU_HOST_DEVICE static const int* order_pos() noexcept
  {
    static constexpr int a[14] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13};
    return a;
  }
  // the position of the entry each update through the pattern changes, in the
  // order of the factorization, which eliminates rows in place
  static constexpr int n_update = 0;
  AMREX_GPU_HOST_DEVICE static const unsigned short* update_pos() noexcept
  {
    static constexpr unsigned short a[1] = {0};
    return a;
  }
  // J, as aJacobian writes it (dense), and the position in J of each entry of
  // the factors (-1: fill-in)
  static constexpr bool csr = false;
  static constexpr int njac = 196;
  // whether aJacobian is computed (with QSS, aJacobian_precond never is,
  // aJacobian only with -qsj; without either with -nj)
  static constexpr bool available = true;
  AMREX_GPU_HOST_DEVICE static const int* jac_entry() noexcept
  {
    static constexpr int a[196] = {
      0,  14, 28, 42, 56, 70, 84, 98,  112, 126, 140, 154, 168, 182,
      1,  15, 29, 43, 57, 71, 85, 99,  113, 127, 141, 155, 169, 183,
      2,  16, 30, 44, 58, 72, 86, 100, 114, 128, 142, 156, 170, 184,
      3,  17, 31, 45, 59, 73, 87, 101, 115, 129, 143, 157, 171, 185,
      4,  18, 32, 46, 60, 74, 88, 102, 116, 130, 144, 158, 172, 186,
      5,  19, 33, 47, 61, 75, 89, 103, 117, 131, 145, 159, 173, 187,
      6,  20, 34, 48, 62, 76, 90, 104, 118, 132, 146, 160, 174, 188,
      7,  21, 35, 49, 63, 77, 91, 105, 119, 133, 147, 161, 175, 189,
      8,  22, 36, 50, 64, 78, 92, 106, 120, 134, 148, 162, 176, 190,
      9,  23, 37, 51, 65, 79, 93, 107, 121, 135, 149, 163, 177, 191,
      10, 24, 38, 52, 66, 80, 94, 108, 122, 136, 150, 164, 178, 192,
      11, 25, 39, 53, 67, 81, 95, 109, 123, 137, 151, 165, 179, 193,
      12, 26, 40, 54, 68, 82, 96, 110, 124, 138, 152, 166, 180, 194,
      13, 27, 41, 55, 69, 83, 97, 111, 125, 139, 153, 167, 181, 195};
    return a;
  }
  // whether jacobian_lu writes aJacobian straight in the pattern of the factors
  // (nnz values, 0 where only the factorization fills in); otherwise the
  // reactor gathers it from jacobian through jac_entry
  static constexpr bool direct = false;
  // whether, at constant volume (consP 0), J is the matrix of this pattern plus
  // a rank-1 rest u v^T, u from jacobian_lu (n values), v 1 in each species
  // column and 0 in T's (JacobianPattern in CEPTR's jacobian.py); at constant
  // pressure J is the pattern's
  static constexpr bool rank1 = false;
  // entry s at A[s * stride]: stride 1 for one cell's entries in a row, or the
  // number of cells when they are interleaved; with rank1 and consP 0, u[i *
  // stride] (n values; ignored otherwise)
  template <
    typename Stride = std::integral_constant<int, 1>,
    typename R = amrex::Real>
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void jacobian_lu(
    R* AMREX_RESTRICT /*A*/,
    [[maybe_unused]] R* AMREX_RESTRICT u,
    const R* AMREX_RESTRICT /*sc*/,
    const pele::physics::pack::identity_t<R> /*T*/,
    const int /*consP*/,
    const Stride /*stride*/ = Stride{}) noexcept
  {
    amrex::Abort("JacobianLU::jacobian_lu is not available for this mechanism");
  }
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void jacobian(
    amrex::Real* AMREX_RESTRICT J,
    amrex::Real* AMREX_RESTRICT sc,
    const amrex::Real T,
    const int consP) noexcept
  {
    aJacobian(J, sc, T, consP);
  }
};

// the pattern of the LU factors of I - gamma aJacobian_precond
// (sparse_lu_factor, Source/Reactions/SparseLU.H): compressed sparse row (CSR,
// base 0), each row's columns in the order of elimination, the position of each
// diagonal, and the order of elimination
struct JacobianPrecondLU
{
  static constexpr int n = 14;
  static constexpr int nnz = 40;
  // the dense block: the last dense_n unknowns of the order, from step
  // dense_start, whose rows hold every column of the block as their last
  // dense_n entries (0: no block)
  static constexpr int dense_start = 12;
  static constexpr int dense_n = 2;
  AMREX_GPU_HOST_DEVICE static const int* row_ptr() noexcept
  {
    static constexpr int a[15] = {0,  2,  4,  6,  8,  10, 12, 14,
                                  16, 18, 20, 22, 24, 26, 40};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* col_idx() noexcept
  {
    static constexpr int a[40] = {0,  13, 1,  13, 2,  13, 3,  13, 4,  13,
                                  5,  13, 6,  13, 7,  13, 8,  13, 9,  13,
                                  10, 13, 11, 13, 12, 13, 0,  1,  2,  3,
                                  4,  5,  6,  7,  8,  9,  10, 11, 12, 13};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* diag() noexcept
  {
    static constexpr int a[14] = {0,  2,  4,  6,  8,  10, 12,
                                  14, 16, 18, 20, 22, 24, 39};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* order() noexcept
  {
    static constexpr int a[14] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13};
    return a;
  }
  // the step of the order at which each unknown is eliminated: column k of a
  // row that holds every column is its order_pos[k]-th entry
  AMREX_GPU_HOST_DEVICE static const int* order_pos() noexcept
  {
    static constexpr int a[14] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13};
    return a;
  }
  // the position of the entry each update through the pattern changes, in the
  // order of the factorization, which eliminates rows in place
  static constexpr int n_update = 12;
  AMREX_GPU_HOST_DEVICE static const unsigned short* update_pos() noexcept
  {
    static constexpr unsigned short a[12] = {39, 39, 39, 39, 39, 39,
                                             39, 39, 39, 39, 39, 39};
    return a;
  }
  // J, as aJacobian_precond writes it (dense), and the position in J of each
  // entry of the factors (-1: fill-in)
  static constexpr bool csr = false;
  static constexpr int njac = 196;
  // whether aJacobian_precond is computed (with QSS, aJacobian_precond never
  // is, aJacobian only with -qsj; without either with -nj)
  static constexpr bool available = false;
  AMREX_GPU_HOST_DEVICE static const int* jac_entry() noexcept
  {
    static constexpr int a[40] = {
      0,   182, 15,  183, 30,  184, 45,  185, 60,  186, 75,  187, 90, 188,
      105, 189, 120, 190, 135, 191, 150, 192, 165, 193, 180, 194, 13, 27,
      41,  55,  69,  83,  97,  111, 125, 139, 153, 167, 181, 195};
    return a;
  }
  // whether jacobian_lu writes aJacobian_precond straight in the pattern of the
  // factors (nnz values, 0 where only the factorization fills in); otherwise
  // the reactor gathers it from jacobian through jac_entry
  static constexpr bool direct = false;
  // whether, at constant volume (consP 0), J is the matrix of this pattern plus
  // a rank-1 rest u v^T, u from jacobian_lu (n values), v 1 in each species
  // column and 0 in T's (JacobianPattern in CEPTR's jacobian.py); at constant
  // pressure J is the pattern's
  static constexpr bool rank1 = false;
  // entry s at A[s * stride]: stride 1 for one cell's entries in a row, or the
  // number of cells when they are interleaved; with rank1 and consP 0, u[i *
  // stride] (n values; ignored otherwise)
  template <
    typename Stride = std::integral_constant<int, 1>,
    typename R = amrex::Real>
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void jacobian_lu(
    R* AMREX_RESTRICT /*A*/,
    [[maybe_unused]] R* AMREX_RESTRICT u,
    const R* AMREX_RESTRICT /*sc*/,
    const pele::physics::pack::identity_t<R> /*T*/,
    const int /*consP*/,
    const Stride /*stride*/ = Stride{}) noexcept
  {
    amrex::Abort(
      "JacobianPrecondLU::jacobian_lu is not available for this mechanism");
  }
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void jacobian(
    amrex::Real* AMREX_RESTRICT J,
    amrex::Real* AMREX_RESTRICT sc,
    const amrex::Real T,
    const int consP) noexcept
  {
    aJacobian_precond(J, sc, T, consP);
  }
};

#endif

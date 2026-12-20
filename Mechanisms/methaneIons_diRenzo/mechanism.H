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
0  N
1  H
2  O
3  C
4  E
*/

// Species
#define N2_ID 0
#define H2_ID 1
#define H_ID 2
#define O2_ID 3
#define O_ID 4
#define H2O_ID 5
#define OH_ID 6
#define H2O2_ID 7
#define HO2_ID 8
#define CO_ID 9
#define CO2_ID 10
#define CH4_ID 11
#define CH3_ID 12
#define CH2_ID 13
#define CH2_S_ID 14
#define C_ID 15
#define CH_ID 16
#define CH3OH_ID 17
#define CH3O_ID 18
#define CH2OH_ID 19
#define CH2O_ID 20
#define HCO_ID 21
#define CHOp_ID 22
#define H3Op_ID 23
#define O2n_ID 24
#define E_ID 25

#define NUM_GAS_ELEMENTS 5    // Elements in the homogeneous phase
#define NUM_GAS_SPECIES 26    // Species in the homogeneous phase
#define NUM_GAS_REACTIONS 134 // Reactions in the homogeneous phase

#define SITE_DENSITY 0.000000E+00 // mol/cm^2

#define NUM_SURFACE_ELEMENTS 0  // Additional elements in heterogeneous phase
#define NUM_SURFACE_SPECIES 0   // Species in the heterogeneous phase
#define NUM_SURFACE_REACTIONS 0 // Reactions in the heterogeneous phase

#define NUM_ELEMENTS (NUM_GAS_ELEMENTS + NUM_SURFACE_ELEMENTS)
#define NUM_SPECIES (NUM_GAS_SPECIES + NUM_SURFACE_SPECIES)
#define NUM_REACTIONS (NUM_GAS_REACTIONS + NUM_SURFACE_REACTIONS)

#define NUM_IONS 4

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
  mm = 5;
  kk = 26;
  ii = 134;
  nfit = -1; // Why do you need this anyway ?
}

// save atomic weights into array
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
atomicWeight(amrex::Real* awt)
{
  awt[0] = 14.007000; // N
  awt[1] = 1.008000;  // H
  awt[2] = 15.999000; // O
  awt[3] = 12.011000; // C
  awt[4] = 0.000549;  // E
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
  int kd = 5;
  // Zero ncf
  for (int id = 0; id < kd * 26; ++id) {
    ncf[id] = 0;
  }

  // N2
  ncf[0 * kd + 0] = 2; // N

  // H2
  ncf[1 * kd + 1] = 2; // H

  // H
  ncf[2 * kd + 1] = 1; // H

  // O2
  ncf[3 * kd + 2] = 2; // O

  // O
  ncf[4 * kd + 2] = 1; // O

  // H2O
  ncf[5 * kd + 1] = 2; // H
  ncf[5 * kd + 2] = 1; // O

  // OH
  ncf[6 * kd + 1] = 1; // H
  ncf[6 * kd + 2] = 1; // O

  // H2O2
  ncf[7 * kd + 1] = 2; // H
  ncf[7 * kd + 2] = 2; // O

  // HO2
  ncf[8 * kd + 1] = 1; // H
  ncf[8 * kd + 2] = 2; // O

  // CO
  ncf[9 * kd + 3] = 1; // C
  ncf[9 * kd + 2] = 1; // O

  // CO2
  ncf[10 * kd + 3] = 1; // C
  ncf[10 * kd + 2] = 2; // O

  // CH4
  ncf[11 * kd + 3] = 1; // C
  ncf[11 * kd + 1] = 4; // H

  // CH3
  ncf[12 * kd + 3] = 1; // C
  ncf[12 * kd + 1] = 3; // H

  // CH2
  ncf[13 * kd + 3] = 1; // C
  ncf[13 * kd + 1] = 2; // H

  // CH2(S)
  ncf[14 * kd + 3] = 1; // C
  ncf[14 * kd + 1] = 2; // H

  // C
  ncf[15 * kd + 3] = 1; // C

  // CH
  ncf[16 * kd + 3] = 1; // C
  ncf[16 * kd + 1] = 1; // H

  // CH3OH
  ncf[17 * kd + 3] = 1; // C
  ncf[17 * kd + 1] = 4; // H
  ncf[17 * kd + 2] = 1; // O

  // CH3O
  ncf[18 * kd + 3] = 1; // C
  ncf[18 * kd + 1] = 3; // H
  ncf[18 * kd + 2] = 1; // O

  // CH2OH
  ncf[19 * kd + 3] = 1; // C
  ncf[19 * kd + 1] = 3; // H
  ncf[19 * kd + 2] = 1; // O

  // CH2O
  ncf[20 * kd + 3] = 1; // C
  ncf[20 * kd + 1] = 2; // H
  ncf[20 * kd + 2] = 1; // O

  // HCO
  ncf[21 * kd + 3] = 1; // C
  ncf[21 * kd + 1] = 1; // H
  ncf[21 * kd + 2] = 1; // O

  // CHO+
  ncf[22 * kd + 3] = 1;  // C
  ncf[22 * kd + 4] = -1; // E
  ncf[22 * kd + 1] = 1;  // H
  ncf[22 * kd + 2] = 1;  // O

  // H3O+
  ncf[23 * kd + 4] = -1; // E
  ncf[23 * kd + 1] = 3;  // H
  ncf[23 * kd + 2] = 1;  // O

  // O2-
  ncf[24 * kd + 4] = 1; // E
  ncf[24 * kd + 2] = 2; // O

  // E
  ncf[25 * kd + 4] = 1; // E
}

//  inverse molecular weights
#ifdef AMREX_USE_GPU
AMREX_GPU_CONSTANT const amrex::Real global_imw[26] = {
  3.5696437495537948e-02, // N2
  4.9603174603174605e-01, // H2
  9.9206349206349209e-01, // H
  3.1251953247077940e-02, // O2
  6.2503906494155881e-02, // O
  5.5509297807382736e-02, // H2O
  5.8799317927912029e-02, // OH
  2.9399658963956014e-02, // H2O2
  3.0297521662727988e-02, // HO2
  3.5701535166012141e-02, // CO
  2.2722624917630486e-02, // CO2
  6.2332481456086768e-02, // CH4
  6.6511473229132020e-02, // CH3
  7.1291081485706148e-02, // CH2
  7.1291081485706148e-02, // CH2(S)
  8.3257014403463503e-02, // C
  7.6810814962746762e-02, // CH
  3.1209038137444602e-02, // CH3OH
  3.2222723464587225e-02, // CH3O
  3.2222723464587225e-02, // CH2OH
  3.3304469459801506e-02, // CH2O
  3.4461368805568958e-02, // HCO
  3.4462020303672125e-02, // CHO+
  5.2569460050970102e-02, // H3O+
  3.1251417466724607e-02, // O2-
  1.8228884868472639e+03, // E
};
#endif
const amrex::Real h_global_imw[26] = {
  3.5696437495537948e-02, // N2
  4.9603174603174605e-01, // H2
  9.9206349206349209e-01, // H
  3.1251953247077940e-02, // O2
  6.2503906494155881e-02, // O
  5.5509297807382736e-02, // H2O
  5.8799317927912029e-02, // OH
  2.9399658963956014e-02, // H2O2
  3.0297521662727988e-02, // HO2
  3.5701535166012141e-02, // CO
  2.2722624917630486e-02, // CO2
  6.2332481456086768e-02, // CH4
  6.6511473229132020e-02, // CH3
  7.1291081485706148e-02, // CH2
  7.1291081485706148e-02, // CH2(S)
  8.3257014403463503e-02, // C
  7.6810814962746762e-02, // CH
  3.1209038137444602e-02, // CH3OH
  3.2222723464587225e-02, // CH3O
  3.2222723464587225e-02, // CH2OH
  3.3304469459801506e-02, // CH2O
  3.4461368805568958e-02, // HCO
  3.4462020303672125e-02, // CHO+
  5.2569460050970102e-02, // H3O+
  3.1251417466724607e-02, // O2-
  1.8228884868472639e+03, // E
};

//  molecular weights
#ifdef AMREX_USE_GPU
AMREX_GPU_CONSTANT const amrex::Real global_mw[26] = {
  2.8013999999999999e+01, // N2
  2.0160000000000000e+00, // H2
  1.0080000000000000e+00, // H
  3.1998000000000001e+01, // O2
  1.5999000000000001e+01, // O
  1.8015000000000001e+01, // H2O
  1.7007000000000001e+01, // OH
  3.4014000000000003e+01, // H2O2
  3.3006000000000000e+01, // HO2
  2.8009999999999998e+01, // CO
  4.4009000000000000e+01, // CO2
  1.6042999999999999e+01, // CH4
  1.5035000000000000e+01, // CH3
  1.4026999999999999e+01, // CH2
  1.4026999999999999e+01, // CH2(S)
  1.2010999999999999e+01, // C
  1.3018999999999998e+01, // CH
  3.2042000000000002e+01, // CH3OH
  3.1033999999999999e+01, // CH3O
  3.1033999999999999e+01, // CH2OH
  3.0026000000000000e+01, // CH2O
  2.9018000000000001e+01, // HCO
  2.9017451420091128e+01, // CHO+
  1.9022451420091127e+01, // H3O+
  3.1998548579908874e+01, // O2-
  5.4857990887282834e-04, // E
};
#endif
const amrex::Real h_global_mw[26] = {
  2.8013999999999999e+01, // N2
  2.0160000000000000e+00, // H2
  1.0080000000000000e+00, // H
  3.1998000000000001e+01, // O2
  1.5999000000000001e+01, // O
  1.8015000000000001e+01, // H2O
  1.7007000000000001e+01, // OH
  3.4014000000000003e+01, // H2O2
  3.3006000000000000e+01, // HO2
  2.8009999999999998e+01, // CO
  4.4009000000000000e+01, // CO2
  1.6042999999999999e+01, // CH4
  1.5035000000000000e+01, // CH3
  1.4026999999999999e+01, // CH2
  1.4026999999999999e+01, // CH2(S)
  1.2010999999999999e+01, // C
  1.3018999999999998e+01, // CH
  3.2042000000000002e+01, // CH3OH
  3.1033999999999999e+01, // CH3O
  3.1033999999999999e+01, // CH2OH
  3.0026000000000000e+01, // CH2O
  2.9018000000000001e+01, // HCO
  2.9017451420091128e+01, // CHO+
  1.9022451420091127e+01, // H3O+
  3.1998548579908874e+01, // O2-
  5.4857990887282834e-04, // E
};

//  inverse molecular weights
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
get_imw(amrex::Real* imw_new)
{
  imw_new[0] = 3.5696437495537948e-02;  // N2
  imw_new[1] = 4.9603174603174605e-01;  // H2
  imw_new[2] = 9.9206349206349209e-01;  // H
  imw_new[3] = 3.1251953247077940e-02;  // O2
  imw_new[4] = 6.2503906494155881e-02;  // O
  imw_new[5] = 5.5509297807382736e-02;  // H2O
  imw_new[6] = 5.8799317927912029e-02;  // OH
  imw_new[7] = 2.9399658963956014e-02;  // H2O2
  imw_new[8] = 3.0297521662727988e-02;  // HO2
  imw_new[9] = 3.5701535166012141e-02;  // CO
  imw_new[10] = 2.2722624917630486e-02; // CO2
  imw_new[11] = 6.2332481456086768e-02; // CH4
  imw_new[12] = 6.6511473229132020e-02; // CH3
  imw_new[13] = 7.1291081485706148e-02; // CH2
  imw_new[14] = 7.1291081485706148e-02; // CH2(S)
  imw_new[15] = 8.3257014403463503e-02; // C
  imw_new[16] = 7.6810814962746762e-02; // CH
  imw_new[17] = 3.1209038137444602e-02; // CH3OH
  imw_new[18] = 3.2222723464587225e-02; // CH3O
  imw_new[19] = 3.2222723464587225e-02; // CH2OH
  imw_new[20] = 3.3304469459801506e-02; // CH2O
  imw_new[21] = 3.4461368805568958e-02; // HCO
  imw_new[22] = 3.4462020303672125e-02; // CHO+
  imw_new[23] = 5.2569460050970102e-02; // H3O+
  imw_new[24] = 3.1251417466724607e-02; // O2-
  imw_new[25] = 1.8228884868472639e+03; // E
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
  mw_new[0] = 2.8013999999999999e+01;  // N2
  mw_new[1] = 2.0160000000000000e+00;  // H2
  mw_new[2] = 1.0080000000000000e+00;  // H
  mw_new[3] = 3.1998000000000001e+01;  // O2
  mw_new[4] = 1.5999000000000001e+01;  // O
  mw_new[5] = 1.8015000000000001e+01;  // H2O
  mw_new[6] = 1.7007000000000001e+01;  // OH
  mw_new[7] = 3.4014000000000003e+01;  // H2O2
  mw_new[8] = 3.3006000000000000e+01;  // HO2
  mw_new[9] = 2.8009999999999998e+01;  // CO
  mw_new[10] = 4.4009000000000000e+01; // CO2
  mw_new[11] = 1.6042999999999999e+01; // CH4
  mw_new[12] = 1.5035000000000000e+01; // CH3
  mw_new[13] = 1.4026999999999999e+01; // CH2
  mw_new[14] = 1.4026999999999999e+01; // CH2(S)
  mw_new[15] = 1.2010999999999999e+01; // C
  mw_new[16] = 1.3018999999999998e+01; // CH
  mw_new[17] = 3.2042000000000002e+01; // CH3OH
  mw_new[18] = 3.1033999999999999e+01; // CH3O
  mw_new[19] = 3.1033999999999999e+01; // CH2OH
  mw_new[20] = 3.0026000000000000e+01; // CH2O
  mw_new[21] = 2.9018000000000001e+01; // HCO
  mw_new[22] = 2.9017451420091128e+01; // CHO+
  mw_new[23] = 1.9022451420091127e+01; // H3O+
  mw_new[24] = 3.1998548579908874e+01; // O2-
  mw_new[25] = 5.4857990887282834e-04; // E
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
      const auto m0_0 = T < 700;
      // species 1: H2
      species[1] =
        +(+pk::select(m0_0, 2.642044380000000e+00, 3.781998810000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, 5.495292740000000e-03, -1.018732590000000e-03) +
           T *
             (pk::select(m0_0, -1.271636340000000e-05, 1.242262330000000e-06) +
              T *
                (pk::select(
                   m0_0, 1.287491730000000e-08, -4.190118980000000e-10) +
                 T * (pk::select(
                       m0_0, -4.700277490000000e-12, 4.755437930000000e-14)))));
      // species 3: O2
      species[3] =
        +(+pk::select(m0_0, 3.744039210000000e+00, 2.820124080000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, -2.797401470000000e-03, 2.482113570000000e-03) +
           T *
             (pk::select(m0_0, 9.801225580000000e-06, -1.512020940000000e-06) +
              T *
                (pk::select(
                   m0_0, -1.032596430000000e-08, 4.485562010000000e-10) +
                 T * (pk::select(
                       m0_0, 3.799312470000000e-12, -4.873056680000000e-14)))));
      // species 8: HO2
      species[8] =
        +(+pk::select(m0_0, 3.619942990000000e+00, 3.023918890000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, 1.058057050000000e-03, 4.463909070000000e-03) +
           T *
             (pk::select(m0_0, 5.066789410000000e-06, -2.231464920000000e-06) +
              T *
                (pk::select(
                   m0_0, -6.338007620000000e-09, 6.127107990000001e-10) +
                 T * (pk::select(
                       m0_0, 2.415972810000000e-12, -6.642662370000000e-14)))));
      // species 11: CH4
      species[11] =
        +(+pk::select(m0_0, 5.239673350000000e+00, 5.053464050000001e-01) -
          Shift) +
        T *
          (pk::select(m0_0, -1.468351230000000e-02, 1.236978450000000e-02) +
           T *
             (pk::select(m0_0, 5.297327110000000e-05, -4.998079220000000e-06) +
              T *
                (pk::select(
                   m0_0, -5.416688220000000e-08, 1.043927650000000e-09) +
                 T * (pk::select(
                       m0_0, 1.963185660000000e-11, -8.628974160000000e-14)))));
      // species 15: C
      species[15] =
        +(+pk::select(m0_0, 2.544951920000000e+00, 2.494725310000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, -2.477252810000000e-04, 3.928394760000000e-05) +
           T *
             (pk::select(m0_0, 5.480182770000000e-07, -6.700149800000000e-08) +
              T *
                (pk::select(
                   m0_0, -5.485512500000000e-10, 3.718186940000000e-11) +
                 T * (pk::select(
                       m0_0, 2.041173310000000e-13, -5.073068850000000e-15)))));
      // species 20: CH2O
      species[20] =
        +(+pk::select(m0_0, 4.326212960000000e+00, 1.333356520000000e+00) -
          Shift) +
        T *
          (pk::select(m0_0, -7.011518530000000e-03, 1.009051830000000e-02) +
           T *
             (pk::select(m0_0, 3.151769610000000e-05, -5.129525620000000e-06) +
              T *
                (pk::select(
                   m0_0, -3.364786380000000e-08, 1.254252070000000e-09) +
                 T * (pk::select(
                       m0_0, 1.234540230000000e-11, -1.196391090000000e-13)))));
    }
    {
      const auto m1_0 = T < 720;
      // species 4: O
      species[4] =
        +(+pk::select(m1_0, 3.147992010000000e+00, 2.625491430000000e+00) -
          Shift) +
        T *
          (pk::select(m1_0, -3.111740650000000e-03, -2.089596440000000e-04) +
           T * (pk::select(m1_0, 6.181378970000000e-06, 1.339185460000000e-07) +
                T * (pk::select(
                       m1_0, -5.638087980000000e-09, -3.858758960000000e-11) +
                     T * (pk::select(
                           m1_0, 1.948660160000000e-12,
                           4.389186890000000e-15)))));
    }
    {
      const auto m2_0 = T < 770;
      // species 21: HCO
      species[21] =
        +(+pk::select(m2_0, 4.034839790000000e+00, 2.600493180000000e+00) -
          Shift) +
        T *
          (pk::select(m2_0, -2.158368640000000e-03, 5.292782580000000e-03) +
           T *
             (pk::select(m2_0, 1.182338750000000e-05, -2.691842110000000e-06) +
              T *
                (pk::select(
                   m2_0, -1.184594060000000e-08, 7.213577980000000e-10) +
                 T * (pk::select(
                       m2_0, 4.005939540000000e-12, -7.435214090000000e-14)))));
    }
    {
      const auto m3_0 = T < 860;
      // species 2: H
      species[2] =
        +(+pk::select(m3_0, 2.499505440000000e+00, 2.500314930000000e+00) -
          Shift) +
        T *
          (pk::select(m3_0, 2.991640460000000e-06, -7.734068280000000e-07) +
           T *
             (pk::select(m3_0, -5.927597590000000e-09, 6.393453460000000e-10) +
              T *
                (pk::select(
                   m3_0, 4.878101650000000e-12, -2.125517910000000e-13) +
                 T * (pk::select(
                       m3_0, -1.455393200000000e-15, 2.444791910000000e-17)))));
    }
    {
      const auto m4_0 = T < 960;
      // species 9: CO
      species[9] =
        +(+pk::select(m4_0, 3.757238910000000e+00, 2.792553810000000e+00) -
          Shift) +
        T *
          (pk::select(m4_0, -2.144652410000000e-03, 1.874868860000000e-03) +
           T *
             (pk::select(m4_0, 5.420790050000000e-06, -8.597119260000000e-07) +
              T *
                (pk::select(
                   m4_0, -4.170259630000000e-09, 1.912000700000000e-10) +
                 T * (pk::select(
                       m4_0, 1.119011270000000e-12, -1.678552860000000e-14)))));
    }
    {
      const auto m5_0 = T < 970;
      // species 14: CH2(S)
      species[14] =
        +(+pk::select(m5_0, 4.181854340000000e+00, 2.759342990000000e+00) -
          Shift) +
        T *
          (pk::select(m5_0, -2.211343140000000e-03, 3.654683070000000e-03) +
           T *
             (pk::select(m5_0, 7.715275410000000e-06, -1.355899140000000e-06) +
              T *
                (pk::select(
                   m5_0, -5.959503810000000e-09, 2.749804110000000e-10) +
                 T * (pk::select(
                       m5_0, 1.583146280000000e-12, -2.367954720000000e-14)))));
    }
    {
      const auto m6_0 = T < 1050;
      // species 0: N2
      species[0] =
        +(+pk::select(m6_0, 3.731006820000000e+00, 2.811660730000000e+00) -
          Shift) +
        T *
          (pk::select(m6_0, -1.831597300000000e-03, 1.670673530000000e-03) +
           T *
             (pk::select(m6_0, 4.323246620000000e-06, -6.799974280000000e-07) +
              T *
                (pk::select(
                   m6_0, -3.043781510000000e-09, 1.328813790000000e-10) +
                 T * (pk::select(
                       m6_0, 7.460715620000000e-13, -1.027674420000000e-14)))));
    }
    {
      const auto m7_0 = T < 1060;
      // species 12: CH3
      species[12] =
        +(+pk::select(m7_0, 3.478293100000000e+00, 2.788051040000000e+00) -
          Shift) +
        T *
          (pk::select(m7_0, 3.547647730000000e-03, 6.152334770000000e-03) +
           T *
             (pk::select(m7_0, 1.474084400000000e-06, -2.211793490000000e-06) +
              T *
                (pk::select(
                   m7_0, -1.943759550000000e-09, 3.744026480000000e-10) +
                 T * (pk::select(
                       m7_0, 5.219212320000000e-13, -2.481513490000000e-14)))));
    }
    {
      const auto m8_0 = T < 1360;
      // species 19: CH2OH
      species[19] =
        +(+pk::select(m8_0, 2.348215790000000e+00, 5.045349500000000e+00) -
          Shift) +
        T * (pk::select(m8_0, 1.396001680000000e-02, 6.027270590000000e-03) +
             T * (pk::select(
                    m8_0, -1.086322060000000e-05, -2.113868210000000e-06) +
                  T * (pk::select(
                         m8_0, 4.624984160000000e-09, 3.360859050000000e-10) +
                       T * (pk::select(
                             m8_0, -8.084991620000000e-13,
                             -2.009874820000000e-14)))));
    }
    {
      const auto m9_0 = T < 1420;
      // species 5: H2O
      species[5] =
        +(+pk::select(m9_0, 4.060611720000000e+00, 2.667770750000000e+00) -
          Shift) +
        T *
          (pk::select(m9_0, -8.658071890000000e-04, 3.057688490000000e-03) +
           T *
             (pk::select(m9_0, 3.244095280000000e-06, -9.004424110000000e-07) +
              T *
                (pk::select(
                   m9_0, -1.802430790000000e-09, 1.433615520000000e-10) +
                 T * (pk::select(
                       m9_0, 3.324832930000000e-13, -1.008578170000000e-14)))));
    }
    {
      const auto m10_0 = T < 1450;
      // species 10: CO2
      species[10] =
        +(+pk::select(m10_0, 2.316843470000000e+00, 4.708764680000000e+00) -
          Shift) +
        T * (pk::select(m10_0, 9.227550360000000e-03, 2.629147040000000e-03) +
             T * (pk::select(
                    m10_0, -7.756540929999999e-06, -9.306064620000000e-07) +
                  T * (pk::select(
                         m10_0, 3.282253600000000e-09, 1.438929200000000e-10) +
                       T * (pk::select(
                             m10_0, -5.487224820000000e-13,
                             -7.625814139999999e-15)))));
    }
    {
      const auto m11_0 = T < 1590;
      // species 16: CH
      species[16] =
        +(+pk::select(m11_0, 3.772643320000000e+00, 2.279901280000000e+00) -
          Shift) +
        T * (pk::select(m11_0, -1.585473500000000e-03, 2.169852380000000e-03) +
             T * (pk::select(
                    m11_0, 2.835122380000000e-06, -7.076378850000000e-07) +
                  T * (pk::select(
                         m11_0, -1.361460580000000e-09, 1.239734940000000e-10) +
                       T * (pk::select(
                             m11_0, 2.239953320000000e-13,
                             -9.563485150000000e-15)))));
    }
    {
      const auto m12_0 = T < 1700;
      // species 6: OH
      species[6] =
        +(+pk::select(m12_0, 3.913546310000000e+00, 2.498673690000000e+00) -
          Shift) +
        T * (pk::select(m12_0, -1.662759260000000e-03, 1.666352790000000e-03) +
             T * (pk::select(
                    m12_0, 2.309200290000000e-06, -6.282515160000000e-07) +
                  T * (pk::select(
                         m12_0, -1.023595080000000e-09, 1.283468060000000e-10) +
                       T * (pk::select(
                             m12_0, 1.588296290000000e-13,
                             -1.057358940000000e-14)))));
    }
    {
      const auto m13_0 = T < 1740;
      // species 18: CH3O
      species[18] =
        +(+pk::select(m13_0, 8.896609850000000e-01, 5.722380620000000e+00) -
          Shift) +
        T * (pk::select(m13_0, 1.701197670000000e-02, 5.902276370000000e-03) +
             T * (pk::select(
                    m13_0, -1.138073510000000e-05, -1.803407200000000e-06) +
                  T * (pk::select(
                         m13_0, 3.882809280000000e-09, 2.133350090000000e-10) +
                       T * (pk::select(
                             m13_0, -5.328414790000000e-13,
                             -5.618164090000000e-15)))));
    }
    {
      const auto m14_0 = T < 1800;
      // species 7: H2O2
      species[7] =
        +(+pk::select(m14_0, 3.347742240000000e+00, 4.768696390000000e+00) -
          Shift) +
        T * (pk::select(m14_0, 7.050054370000000e-03, 3.892378480000000e-03) +
             T * (pk::select(
                    m14_0, -3.845220060000000e-06, -1.213823490000000e-06) +
                  T * (pk::select(
                         m14_0, 1.167206610000000e-09, 1.926152850000000e-10) +
                       T * (pk::select(
                             m14_0, -1.476181050000000e-13,
                             -1.225819900000000e-14)))));
      // species 13: CH2
      species[13] =
        +(+pk::select(m14_0, 3.764894600000000e+00, 2.812729720000000e+00) -
          Shift) +
        T * (pk::select(m14_0, 1.438391910000000e-03, 3.554313880000000e-03) +
             T * (pk::select(
                    m14_0, 4.755830770000000e-07, -1.287685230000000e-06) +
                  T * (pk::select(
                         m14_0, -4.317885910000000e-10, 2.212737440000000e-10) +
                       T * (pk::select(
                             m14_0, 7.582928740000000e-14,
                             -1.487381470000000e-14)))));
      // species 17: CH3OH
      species[17] =
        +(+pk::select(m14_0, 8.473304790000000e-01, 2.717015300000000e+00) -
          Shift) +
        T * (pk::select(m14_0, 1.630869040000000e-02, 1.215383530000000e-02) +
             T * (pk::select(
                    m14_0, -8.483449609999999e-06, -5.021070310000000e-06) +
                  T * (pk::select(
                         m14_0, 2.293043410000000e-09, 1.010680700000000e-09) +
                       T * (pk::select(
                             m14_0, -2.599520130000000e-13,
                             -8.184608230000000e-14)))));
    }
    {
      const auto m15_0 = T < 2008.71;
      // species 24: O2-
      species[24] =
        +(+pk::select(m15_0, 3.102171800000000e+00, 4.259286700000000e+00) -
          Shift) +
        T * (pk::select(m15_0, 2.798087500000000e-03, 2.246807200000000e-04) +
             T * (pk::select(
                    m15_0, -2.265112600000000e-06, -5.139795500000000e-08) +
                  T * (pk::select(
                         m15_0, 8.691651700000000e-10, 7.354597800000001e-12) +
                       T * (pk::select(
                             m15_0, -1.272188400000000e-13,
                             -3.855865200000000e-16)))));
    }
    {
      const auto m16_0 = T < 3654.18;
      // species 22: CHO+
      species[22] =
        +(+pk::select(m16_0, 2.876276800000000e+00, 6.915726500000000e+00) -
          Shift) +
        T * (pk::select(m16_0, 4.948602000000000e-03, 1.663110700000000e-04) +
             T * (pk::select(
                    m16_0, -2.308530600000000e-06, -1.847634300000000e-08) +
                  T * (pk::select(
                         m16_0, 5.112175200000000e-10, 9.085642900000000e-13) +
                       T * (pk::select(
                             m16_0, -4.352063100000000e-14,
                             -1.645444100000000e-17)))));
    }
    {
      const auto m17_0 = T < 5430.9;
      // species 23: H3O+
      species[23] =
        +(+pk::select(m17_0, 2.688523200000000e+00, 8.950880300000000e+00) -
          Shift) +
        T * (pk::select(m17_0, 5.445365400000000e-03, 2.528166800000000e-04) +
             T * (pk::select(
                    m17_0, -1.705556600000000e-06, -2.459439700000000e-08) +
                  T * (pk::select(
                         m17_0, 2.483329300000000e-10, 1.087831800000000e-12) +
                       T * (pk::select(
                             m17_0, -1.376944000000000e-14,
                             -1.809083700000000e-17)))));
    }
    {
      const auto m18_0 = T < 27300;
      // species 25: E
      species[25] =
        +(+2.500000000000000e+00 - Shift) +
        T *
          (pk::select(m18_0, -8.150260800000000e-18, 0.000000000000000e+00) +
           T *
             (pk::select(m18_0, 1.302986700000000e-21, 0.000000000000000e+00) +
              T *
                (pk::select(
                   m18_0, -7.264833300000000e-26, 0.000000000000000e+00) +
                 T * (pk::select(
                       m18_0, 1.306624700000000e-30, 0.000000000000000e+00)))));
    }
  } else {

    // species with midpoint at T=700 kelvin
    if (T < 700) {
      // species 1: H2
      species[1] =
        +(+2.642044380000000e+00 - Shift) +
        T * (5.495292740000000e-03 +
             T * (-1.271636340000000e-05 +
                  T * (1.287491730000000e-08 + T * (-4.700277490000000e-12))));
      // species 3: O2
      species[3] =
        +(+3.744039210000000e+00 - Shift) +
        T * (-2.797401470000000e-03 +
             T * (9.801225580000000e-06 +
                  T * (-1.032596430000000e-08 + T * (3.799312470000000e-12))));
      // species 8: HO2
      species[8] =
        +(+3.619942990000000e+00 - Shift) +
        T * (1.058057050000000e-03 +
             T * (5.066789410000000e-06 +
                  T * (-6.338007620000000e-09 + T * (2.415972810000000e-12))));
      // species 11: CH4
      species[11] =
        +(+5.239673350000000e+00 - Shift) +
        T * (-1.468351230000000e-02 +
             T * (5.297327110000000e-05 +
                  T * (-5.416688220000000e-08 + T * (1.963185660000000e-11))));
      // species 15: C
      species[15] =
        +(+2.544951920000000e+00 - Shift) +
        T * (-2.477252810000000e-04 +
             T * (5.480182770000000e-07 +
                  T * (-5.485512500000000e-10 + T * (2.041173310000000e-13))));
      // species 20: CH2O
      species[20] =
        +(+4.326212960000000e+00 - Shift) +
        T * (-7.011518530000000e-03 +
             T * (3.151769610000000e-05 +
                  T * (-3.364786380000000e-08 + T * (1.234540230000000e-11))));
    } else {
      // species 1: H2
      species[1] =
        +(+3.781998810000000e+00 - Shift) +
        T * (-1.018732590000000e-03 +
             T * (1.242262330000000e-06 +
                  T * (-4.190118980000000e-10 + T * (4.755437930000000e-14))));
      // species 3: O2
      species[3] =
        +(+2.820124080000000e+00 - Shift) +
        T * (2.482113570000000e-03 +
             T * (-1.512020940000000e-06 +
                  T * (4.485562010000000e-10 + T * (-4.873056680000000e-14))));
      // species 8: HO2
      species[8] =
        +(+3.023918890000000e+00 - Shift) +
        T * (4.463909070000000e-03 +
             T * (-2.231464920000000e-06 +
                  T * (6.127107990000001e-10 + T * (-6.642662370000000e-14))));
      // species 11: CH4
      species[11] =
        +(+5.053464050000001e-01 - Shift) +
        T * (1.236978450000000e-02 +
             T * (-4.998079220000000e-06 +
                  T * (1.043927650000000e-09 + T * (-8.628974160000000e-14))));
      // species 15: C
      species[15] =
        +(+2.494725310000000e+00 - Shift) +
        T * (3.928394760000000e-05 +
             T * (-6.700149800000000e-08 +
                  T * (3.718186940000000e-11 + T * (-5.073068850000000e-15))));
      // species 20: CH2O
      species[20] =
        +(+1.333356520000000e+00 - Shift) +
        T * (1.009051830000000e-02 +
             T * (-5.129525620000000e-06 +
                  T * (1.254252070000000e-09 + T * (-1.196391090000000e-13))));
    }

    // species with midpoint at T=720 kelvin
    if (T < 720) {
      // species 4: O
      species[4] =
        +(+3.147992010000000e+00 - Shift) +
        T * (-3.111740650000000e-03 +
             T * (6.181378970000000e-06 +
                  T * (-5.638087980000000e-09 + T * (1.948660160000000e-12))));
    } else {
      // species 4: O
      species[4] =
        +(+2.625491430000000e+00 - Shift) +
        T * (-2.089596440000000e-04 +
             T * (1.339185460000000e-07 +
                  T * (-3.858758960000000e-11 + T * (4.389186890000000e-15))));
    }

    // species with midpoint at T=770 kelvin
    if (T < 770) {
      // species 21: HCO
      species[21] =
        +(+4.034839790000000e+00 - Shift) +
        T * (-2.158368640000000e-03 +
             T * (1.182338750000000e-05 +
                  T * (-1.184594060000000e-08 + T * (4.005939540000000e-12))));
    } else {
      // species 21: HCO
      species[21] =
        +(+2.600493180000000e+00 - Shift) +
        T * (5.292782580000000e-03 +
             T * (-2.691842110000000e-06 +
                  T * (7.213577980000000e-10 + T * (-7.435214090000000e-14))));
    }

    // species with midpoint at T=860 kelvin
    if (T < 860) {
      // species 2: H
      species[2] =
        +(+2.499505440000000e+00 - Shift) +
        T * (2.991640460000000e-06 +
             T * (-5.927597590000000e-09 +
                  T * (4.878101650000000e-12 + T * (-1.455393200000000e-15))));
    } else {
      // species 2: H
      species[2] =
        +(+2.500314930000000e+00 - Shift) +
        T * (-7.734068280000000e-07 +
             T * (6.393453460000000e-10 +
                  T * (-2.125517910000000e-13 + T * (2.444791910000000e-17))));
    }

    // species with midpoint at T=960 kelvin
    if (T < 960) {
      // species 9: CO
      species[9] =
        +(+3.757238910000000e+00 - Shift) +
        T * (-2.144652410000000e-03 +
             T * (5.420790050000000e-06 +
                  T * (-4.170259630000000e-09 + T * (1.119011270000000e-12))));
    } else {
      // species 9: CO
      species[9] =
        +(+2.792553810000000e+00 - Shift) +
        T * (1.874868860000000e-03 +
             T * (-8.597119260000000e-07 +
                  T * (1.912000700000000e-10 + T * (-1.678552860000000e-14))));
    }

    // species with midpoint at T=970 kelvin
    if (T < 970) {
      // species 14: CH2(S)
      species[14] =
        +(+4.181854340000000e+00 - Shift) +
        T * (-2.211343140000000e-03 +
             T * (7.715275410000000e-06 +
                  T * (-5.959503810000000e-09 + T * (1.583146280000000e-12))));
    } else {
      // species 14: CH2(S)
      species[14] =
        +(+2.759342990000000e+00 - Shift) +
        T * (3.654683070000000e-03 +
             T * (-1.355899140000000e-06 +
                  T * (2.749804110000000e-10 + T * (-2.367954720000000e-14))));
    }

    // species with midpoint at T=1050 kelvin
    if (T < 1050) {
      // species 0: N2
      species[0] =
        +(+3.731006820000000e+00 - Shift) +
        T * (-1.831597300000000e-03 +
             T * (4.323246620000000e-06 +
                  T * (-3.043781510000000e-09 + T * (7.460715620000000e-13))));
    } else {
      // species 0: N2
      species[0] =
        +(+2.811660730000000e+00 - Shift) +
        T * (1.670673530000000e-03 +
             T * (-6.799974280000000e-07 +
                  T * (1.328813790000000e-10 + T * (-1.027674420000000e-14))));
    }

    // species with midpoint at T=1060 kelvin
    if (T < 1060) {
      // species 12: CH3
      species[12] =
        +(+3.478293100000000e+00 - Shift) +
        T * (3.547647730000000e-03 +
             T * (1.474084400000000e-06 +
                  T * (-1.943759550000000e-09 + T * (5.219212320000000e-13))));
    } else {
      // species 12: CH3
      species[12] =
        +(+2.788051040000000e+00 - Shift) +
        T * (6.152334770000000e-03 +
             T * (-2.211793490000000e-06 +
                  T * (3.744026480000000e-10 + T * (-2.481513490000000e-14))));
    }

    // species with midpoint at T=1360 kelvin
    if (T < 1360) {
      // species 19: CH2OH
      species[19] =
        +(+2.348215790000000e+00 - Shift) +
        T * (1.396001680000000e-02 +
             T * (-1.086322060000000e-05 +
                  T * (4.624984160000000e-09 + T * (-8.084991620000000e-13))));
    } else {
      // species 19: CH2OH
      species[19] =
        +(+5.045349500000000e+00 - Shift) +
        T * (6.027270590000000e-03 +
             T * (-2.113868210000000e-06 +
                  T * (3.360859050000000e-10 + T * (-2.009874820000000e-14))));
    }

    // species with midpoint at T=1420 kelvin
    if (T < 1420) {
      // species 5: H2O
      species[5] =
        +(+4.060611720000000e+00 - Shift) +
        T * (-8.658071890000000e-04 +
             T * (3.244095280000000e-06 +
                  T * (-1.802430790000000e-09 + T * (3.324832930000000e-13))));
    } else {
      // species 5: H2O
      species[5] =
        +(+2.667770750000000e+00 - Shift) +
        T * (3.057688490000000e-03 +
             T * (-9.004424110000000e-07 +
                  T * (1.433615520000000e-10 + T * (-1.008578170000000e-14))));
    }

    // species with midpoint at T=1450 kelvin
    if (T < 1450) {
      // species 10: CO2
      species[10] =
        +(+2.316843470000000e+00 - Shift) +
        T * (9.227550360000000e-03 +
             T * (-7.756540929999999e-06 +
                  T * (3.282253600000000e-09 + T * (-5.487224820000000e-13))));
    } else {
      // species 10: CO2
      species[10] =
        +(+4.708764680000000e+00 - Shift) +
        T * (2.629147040000000e-03 +
             T * (-9.306064620000000e-07 +
                  T * (1.438929200000000e-10 + T * (-7.625814139999999e-15))));
    }

    // species with midpoint at T=1590 kelvin
    if (T < 1590) {
      // species 16: CH
      species[16] =
        +(+3.772643320000000e+00 - Shift) +
        T * (-1.585473500000000e-03 +
             T * (2.835122380000000e-06 +
                  T * (-1.361460580000000e-09 + T * (2.239953320000000e-13))));
    } else {
      // species 16: CH
      species[16] =
        +(+2.279901280000000e+00 - Shift) +
        T * (2.169852380000000e-03 +
             T * (-7.076378850000000e-07 +
                  T * (1.239734940000000e-10 + T * (-9.563485150000000e-15))));
    }

    // species with midpoint at T=1700 kelvin
    if (T < 1700) {
      // species 6: OH
      species[6] =
        +(+3.913546310000000e+00 - Shift) +
        T * (-1.662759260000000e-03 +
             T * (2.309200290000000e-06 +
                  T * (-1.023595080000000e-09 + T * (1.588296290000000e-13))));
    } else {
      // species 6: OH
      species[6] =
        +(+2.498673690000000e+00 - Shift) +
        T * (1.666352790000000e-03 +
             T * (-6.282515160000000e-07 +
                  T * (1.283468060000000e-10 + T * (-1.057358940000000e-14))));
    }

    // species with midpoint at T=1740 kelvin
    if (T < 1740) {
      // species 18: CH3O
      species[18] =
        +(+8.896609850000000e-01 - Shift) +
        T * (1.701197670000000e-02 +
             T * (-1.138073510000000e-05 +
                  T * (3.882809280000000e-09 + T * (-5.328414790000000e-13))));
    } else {
      // species 18: CH3O
      species[18] =
        +(+5.722380620000000e+00 - Shift) +
        T * (5.902276370000000e-03 +
             T * (-1.803407200000000e-06 +
                  T * (2.133350090000000e-10 + T * (-5.618164090000000e-15))));
    }

    // species with midpoint at T=1800 kelvin
    if (T < 1800) {
      // species 7: H2O2
      species[7] =
        +(+3.347742240000000e+00 - Shift) +
        T * (7.050054370000000e-03 +
             T * (-3.845220060000000e-06 +
                  T * (1.167206610000000e-09 + T * (-1.476181050000000e-13))));
      // species 13: CH2
      species[13] =
        +(+3.764894600000000e+00 - Shift) +
        T * (1.438391910000000e-03 +
             T * (4.755830770000000e-07 +
                  T * (-4.317885910000000e-10 + T * (7.582928740000000e-14))));
      // species 17: CH3OH
      species[17] =
        +(+8.473304790000000e-01 - Shift) +
        T * (1.630869040000000e-02 +
             T * (-8.483449609999999e-06 +
                  T * (2.293043410000000e-09 + T * (-2.599520130000000e-13))));
    } else {
      // species 7: H2O2
      species[7] =
        +(+4.768696390000000e+00 - Shift) +
        T * (3.892378480000000e-03 +
             T * (-1.213823490000000e-06 +
                  T * (1.926152850000000e-10 + T * (-1.225819900000000e-14))));
      // species 13: CH2
      species[13] =
        +(+2.812729720000000e+00 - Shift) +
        T * (3.554313880000000e-03 +
             T * (-1.287685230000000e-06 +
                  T * (2.212737440000000e-10 + T * (-1.487381470000000e-14))));
      // species 17: CH3OH
      species[17] =
        +(+2.717015300000000e+00 - Shift) +
        T * (1.215383530000000e-02 +
             T * (-5.021070310000000e-06 +
                  T * (1.010680700000000e-09 + T * (-8.184608230000000e-14))));
    }

    // species with midpoint at T=2008.71 kelvin
    if (T < 2008.71) {
      // species 24: O2-
      species[24] =
        +(+3.102171800000000e+00 - Shift) +
        T * (2.798087500000000e-03 +
             T * (-2.265112600000000e-06 +
                  T * (8.691651700000000e-10 + T * (-1.272188400000000e-13))));
    } else {
      // species 24: O2-
      species[24] =
        +(+4.259286700000000e+00 - Shift) +
        T * (2.246807200000000e-04 +
             T * (-5.139795500000000e-08 +
                  T * (7.354597800000001e-12 + T * (-3.855865200000000e-16))));
    }

    // species with midpoint at T=3654.18 kelvin
    if (T < 3654.18) {
      // species 22: CHO+
      species[22] =
        +(+2.876276800000000e+00 - Shift) +
        T * (4.948602000000000e-03 +
             T * (-2.308530600000000e-06 +
                  T * (5.112175200000000e-10 + T * (-4.352063100000000e-14))));
    } else {
      // species 22: CHO+
      species[22] =
        +(+6.915726500000000e+00 - Shift) +
        T * (1.663110700000000e-04 +
             T * (-1.847634300000000e-08 +
                  T * (9.085642900000000e-13 + T * (-1.645444100000000e-17))));
    }

    // species with midpoint at T=5430.9 kelvin
    if (T < 5430.9) {
      // species 23: H3O+
      species[23] =
        +(+2.688523200000000e+00 - Shift) +
        T * (5.445365400000000e-03 +
             T * (-1.705556600000000e-06 +
                  T * (2.483329300000000e-10 + T * (-1.376944000000000e-14))));
    } else {
      // species 23: H3O+
      species[23] =
        +(+8.950880300000000e+00 - Shift) +
        T * (2.528166800000000e-04 +
             T * (-2.459439700000000e-08 +
                  T * (1.087831800000000e-12 + T * (-1.809083700000000e-17))));
    }

    // species with midpoint at T=27300 kelvin
    if (T < 27300) {
      // species 25: E
      species[25] =
        +(+2.500000000000000e+00 - Shift) +
        T * (-8.150260800000000e-18 +
             T * (1.302986700000000e-21 +
                  T * (-7.264833300000000e-26 + T * (1.306624700000000e-30))));
    } else {
      // species 25: E
      species[25] = +(+2.500000000000000e+00 - Shift);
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
      const auto m0_0 = T < 700;
      // species 1: H2
      species[1] =
        +pk::select(m0_0, -9.432366140000000e+02, -1.102830230000000e+03) *
          invT +
        (+pk::select(m0_0, 3.154275482000000e+00, 9.387257909999999e+00) -
         Shift) +
        pk::select(m0_0, -2.642044380000000e+00, -3.781998810000000e+00) *
          logT +
        T *
          (pk::select(m0_0, -2.747646370000000e-03, 5.093662950000000e-04) +
           T *
             (pk::select(m0_0, 2.119393900000000e-06, -2.070437216666667e-07) +
              T *
                (pk::select(
                   m0_0, -1.072909775000000e-09, 3.491765816666666e-11) +
                 T * (pk::select(
                       m0_0, 2.350138745000000e-13, -2.377718965000000e-15)))));
      // species 3: O2
      species[3] =
        +pk::select(m0_0, -1.060698270000000e+03, -9.313501480000000e+02) *
          invT +
        (+pk::select(m0_0, -7.728724999999992e-02, -5.129021440000001e+00) -
         Shift) +
        pk::select(m0_0, -3.744039210000000e+00, -2.820124080000000e+00) *
          logT +
        T *
          (pk::select(m0_0, 1.398700735000000e-03, -1.241056785000000e-03) +
           T *
             (pk::select(m0_0, -1.633537596666667e-06, 2.520034900000000e-07) +
              T *
                (pk::select(
                   m0_0, 8.604970250000000e-10, -3.737968341666667e-11) +
                 T * (pk::select(
                       m0_0, -1.899656235000000e-13, 2.436528340000000e-15)))));
      // species 8: HO2
      species[8] =
        +pk::select(m0_0, 3.158982340000000e+02, 3.993416090000000e+02) * invT +
        (+pk::select(m0_0, -2.824171830000000e+00, -6.083080840000000e+00) -
         Shift) +
        pk::select(m0_0, -3.619942990000000e+00, -3.023918890000000e+00) *
          logT +
        T *
          (pk::select(m0_0, -5.290285250000000e-04, -2.231954535000000e-03) +
           T *
             (pk::select(m0_0, -8.444649016666667e-07, 3.719108200000000e-07) +
              T *
                (pk::select(
                   m0_0, 5.281673016666667e-10, -5.105923325000000e-11) +
                 T * (pk::select(
                       m0_0, -1.207986405000000e-13, 3.321331185000000e-15)))));
      // species 11: CH4
      species[11] =
        +pk::select(m0_0, -1.025263080000000e+04, -9.589825010000000e+03) *
          invT +
        (+pk::select(m0_0, 1.021617083000000e+01, -1.566993109500000e+01) -
         Shift) +
        pk::select(m0_0, -5.239673350000000e+00, -5.053464050000001e-01) *
          logT +
        T *
          (pk::select(m0_0, 7.341756150000000e-03, -6.184892250000000e-03) +
           T *
             (pk::select(m0_0, -8.828878516666666e-06, 8.330132033333333e-07) +
              T *
                (pk::select(
                   m0_0, 4.513906850000000e-09, -8.699397083333333e-11) +
                 T * (pk::select(
                       m0_0, -9.815928299999999e-13, 4.314487080000000e-15)))));
      // species 15: C
      species[15] =
        +pk::select(m0_0, 8.544341050000000e+04, 8.545044220000000e+04) * invT +
        (+pk::select(m0_0, -2.023790810000000e+00, -2.298417230000000e+00) -
         Shift) +
        pk::select(m0_0, -2.544951920000000e+00, -2.494725310000000e+00) *
          logT +
        T *
          (pk::select(m0_0, 1.238626405000000e-04, -1.964197380000000e-05) +
           T *
             (pk::select(m0_0, -9.133637950000000e-08, 1.116691633333333e-08) +
              T *
                (pk::select(
                   m0_0, 4.571260416666667e-11, -3.098489116666667e-12) +
                 T * (pk::select(
                       m0_0, -1.020586655000000e-14, 2.536534425000000e-16)))));
      // species 20: CH2O
      species[20] =
        +pk::select(m0_0, -1.432701690000000e+04, -1.390801700000000e+04) *
          invT +
        (+pk::select(m0_0, 1.705923940000000e+00, -1.465825788000000e+01) -
         Shift) +
        pk::select(m0_0, -4.326212960000000e+00, -1.333356520000000e+00) *
          logT +
        T *
          (pk::select(m0_0, 3.505759265000000e-03, -5.045259150000000e-03) +
           T *
             (pk::select(m0_0, -5.252949350000000e-06, 8.549209366666667e-07) +
              T *
                (pk::select(
                   m0_0, 2.803988650000000e-09, -1.045210058333333e-10) +
                 T * (pk::select(
                       m0_0, -6.172701150000000e-13, 5.981955450000001e-15)))));
    }
    {
      const auto m1_0 = T < 720;
      // species 4: O
      species[4] =
        +pk::select(m1_0, 2.913091180000000e+04, 2.920615190000000e+04) * invT +
        (+pk::select(m1_0, 1.013526520000000e+00, -1.858093760000000e+00) -
         Shift) +
        pk::select(m1_0, -3.147992010000000e+00, -2.625491430000000e+00) *
          logT +
        T * (pk::select(m1_0, 1.555870325000000e-03, 1.044798220000000e-04) +
             T * (pk::select(
                    m1_0, -1.030229828333333e-06, -2.231975766666666e-08) +
                  T * (pk::select(
                         m1_0, 4.698406650000000e-10, 3.215632466666667e-12) +
                       T * (pk::select(
                             m1_0, -9.743300800000001e-14,
                             -2.194593445000000e-16)))));
    }
    {
      const auto m2_0 = T < 770;
      // species 21: HCO
      species[21] =
        +pk::select(m2_0, 3.836363920000000e+03, 4.057253300000000e+03) * invT +
        (+pk::select(m2_0, -1.652479099999997e-01, -8.144600120000000e+00) -
         Shift) +
        pk::select(m2_0, -4.034839790000000e+00, -2.600493180000000e+00) *
          logT +
        T *
          (pk::select(m2_0, 1.079184320000000e-03, -2.646391290000000e-03) +
           T *
             (pk::select(m2_0, -1.970564583333333e-06, 4.486403516666666e-07) +
              T *
                (pk::select(
                   m2_0, 9.871617166666666e-10, -6.011314983333334e-11) +
                 T * (pk::select(
                       m2_0, -2.002969770000000e-13, 3.717607045000000e-15)))));
    }
    {
      const auto m3_0 = T < 860;
      // species 2: H
      species[2] =
        +pk::select(m3_0, 2.547378660000000e+04, 2.547364740000000e+04) * invT +
        (+pk::select(m3_0, 2.944079458000000e+00, 2.948672158000000e+00) -
         Shift) +
        pk::select(m3_0, -2.499505440000000e+00, -2.500314930000000e+00) *
          logT +
        T *
          (pk::select(m3_0, -1.495820230000000e-06, 3.867034140000000e-07) +
           T *
             (pk::select(m3_0, 9.879329316666667e-10, -1.065575576666667e-10) +
              T *
                (pk::select(
                   m3_0, -4.065084708333333e-13, 1.771264925000000e-14) +
                 T * (pk::select(
                       m3_0, 7.276966000000000e-17, -1.222395955000000e-18)))));
    }
    {
      const auto m4_0 = T < 960;
      // species 9: CO
      species[9] =
        +pk::select(m4_0, -1.435755300000000e+04, -1.417233350000000e+04) *
          invT +
        (+pk::select(m4_0, 9.574709200000000e-01, -4.621881790000000e+00) -
         Shift) +
        pk::select(m4_0, -3.757238910000000e+00, -2.792553810000000e+00) *
          logT +
        T *
          (pk::select(m4_0, 1.072326205000000e-03, -9.374344300000000e-04) +
           T *
             (pk::select(m4_0, -9.034650083333333e-07, 1.432853210000000e-07) +
              T *
                (pk::select(
                   m4_0, 3.475216358333333e-10, -1.593333916666667e-11) +
                 T * (pk::select(
                       m4_0, -5.595056350000000e-14, 8.392764300000001e-16)))));
    }
    {
      const auto m5_0 = T < 970;
      // species 14: CH2(S)
      species[14] =
        +pk::select(m5_0, 5.036694070000000e+04, 5.064290790000000e+04) * invT +
        (+pk::select(m5_0, 4.884856942000000e+00, -3.357120840000000e+00) -
         Shift) +
        pk::select(m5_0, -4.181854340000000e+00, -2.759342990000000e+00) *
          logT +
        T *
          (pk::select(m5_0, 1.105671570000000e-03, -1.827341535000000e-03) +
           T *
             (pk::select(m5_0, -1.285879235000000e-06, 2.259831900000000e-07) +
              T *
                (pk::select(
                   m5_0, 4.966253174999999e-10, -2.291503425000000e-11) +
                 T * (pk::select(
                       m5_0, -7.915731400000000e-14, 1.183977360000000e-15)))));
    }
    {
      const auto m6_0 = T < 1050;
      // species 0: N2
      species[0] =
        +pk::select(m6_0, -1.062874260000000e+03, -8.698115790000001e+02) *
          invT +
        (+pk::select(m6_0, 1.562794840000000e+00, -3.836719770000000e+00) -
         Shift) +
        pk::select(m6_0, -3.731006820000000e+00, -2.811660730000000e+00) *
          logT +
        T *
          (pk::select(m6_0, 9.157986500000000e-04, -8.353367650000000e-04) +
           T *
             (pk::select(m6_0, -7.205411033333332e-07, 1.133329046666667e-07) +
              T *
                (pk::select(
                   m6_0, 2.536484591666667e-10, -1.107344825000000e-11) +
                 T * (pk::select(
                       m6_0, -3.730357810000000e-14, 5.138372100000000e-16)))));
    }
    {
      const auto m7_0 = T < 1060;
      // species 12: CH3
      species[12] =
        +pk::select(m7_0, 1.643995160000000e+04, 1.658628290000000e+04) * invT +
        (+pk::select(m7_0, 1.069533540000000e+00, -2.990947140000000e+00) -
         Shift) +
        pk::select(m7_0, -3.478293100000000e+00, -2.788051040000000e+00) *
          logT +
        T *
          (pk::select(m7_0, -1.773823865000000e-03, -3.076167385000000e-03) +
           T *
             (pk::select(m7_0, -2.456807333333333e-07, 3.686322483333333e-07) +
              T *
                (pk::select(
                   m7_0, 1.619799625000000e-10, -3.120022066666666e-11) +
                 T * (pk::select(
                       m7_0, -2.609606160000000e-14, 1.240756745000000e-15)))));
    }
    {
      const auto m8_0 = T < 1360;
      // species 19: CH2OH
      species[19] =
        +pk::select(m8_0, -3.302221060000000e+03, -4.035841430000000e+03) *
          invT +
        (+pk::select(m8_0, -9.917981910000000e+00, 6.620590230000000e+00) -
         Shift) +
        pk::select(m8_0, -2.348215790000000e+00, -5.045349500000000e+00) *
          logT +
        T *
          (pk::select(m8_0, -6.980008400000000e-03, -3.013635295000000e-03) +
           T * (pk::select(m8_0, 1.810536766666667e-06, 3.523113683333333e-07) +
                T * (pk::select(
                       m8_0, -3.854153466666667e-10, -2.800715875000000e-11) +
                     T * (pk::select(
                           m8_0, 4.042495810000000e-14,
                           1.004937410000000e-15)))));
    }
    {
      const auto m9_0 = T < 1420;
      // species 5: H2O
      species[5] =
        +pk::select(m9_0, -3.028313140000000e+04, -2.988756450000000e+04) *
          invT +
        (+pk::select(m9_0, 4.356762201000000e+00, -4.244140560000000e+00) -
         Shift) +
        pk::select(m9_0, -4.060611720000000e+00, -2.667770750000000e+00) *
          logT +
        T *
          (pk::select(m9_0, 4.329035945000000e-04, -1.528844245000000e-03) +
           T *
             (pk::select(m9_0, -5.406825466666667e-07, 1.500737351666667e-07) +
              T *
                (pk::select(
                   m9_0, 1.502025658333333e-10, -1.194679600000000e-11) +
                 T * (pk::select(
                       m9_0, -1.662416465000000e-14, 5.042890850000000e-16)))));
    }
    {
      const auto m10_0 = T < 1450;
      // species 10: CO2
      species[10] =
        +pk::select(m10_0, -4.836260670000000e+04, -4.905626390000000e+04) *
          invT +
        (+pk::select(m10_0, -7.761779929999999e+00, 7.058529200000000e+00) -
         Shift) +
        pk::select(m10_0, -2.316843470000000e+00, -4.708764680000000e+00) *
          logT +
        T *
          (pk::select(m10_0, -4.613775180000000e-03, -1.314573520000000e-03) +
           T *
             (pk::select(m10_0, 1.292756821666666e-06, 1.551010770000000e-07) +
              T *
                (pk::select(
                   m10_0, -2.735211333333333e-10, -1.199107666666667e-11) +
                 T * (pk::select(
                       m10_0, 2.743612410000000e-14, 3.812907069999999e-16)))));
    }
    {
      const auto m11_0 = T < 1590;
      // species 16: CH
      species[16] =
        +pk::select(m11_0, 7.063124920000001e+04, 7.110594120000000e+04) *
          invT +
        (+pk::select(m11_0, 2.893235416000000e+00, -6.493359330000000e+00) -
         Shift) +
        pk::select(m11_0, -3.772643320000000e+00, -2.279901280000000e+00) *
          logT +
        T * (pk::select(m11_0, 7.927367500000000e-04, -1.084926190000000e-03) +
             T * (pk::select(
                    m11_0, -4.725203966666667e-07, 1.179396475000000e-07) +
                  T * (pk::select(
                         m11_0, 1.134550483333333e-10, -1.033112450000000e-11) +
                       T * (pk::select(
                             m11_0, -1.119976660000000e-14,
                             4.781742575000000e-16)))));
    }
    {
      const auto m12_0 = T < 1700;
      // species 6: OH
      species[6] =
        +pk::select(m12_0, 3.400050470000000e+03, 3.881107160000000e+03) *
          invT +
        (+pk::select(m12_0, 3.708071591000000e+00, -5.283514930000001e+00) -
         Shift) +
        pk::select(m12_0, -3.913546310000000e+00, -2.498673690000000e+00) *
          logT +
        T * (pk::select(m12_0, 8.313796300000000e-04, -8.331763950000000e-04) +
             T * (pk::select(
                    m12_0, -3.848667150000000e-07, 1.047085860000000e-07) +
                  T * (pk::select(
                         m12_0, 8.529959000000000e-11, -1.069556716666667e-11) +
                       T * (pk::select(
                             m12_0, -7.941481450000000e-15,
                             5.286794700000000e-16)))));
    }
    {
      const auto m13_0 = T < 1740;
      // species 18: CH3O
      species[18] =
        +pk::select(m13_0, 1.603161210000000e+03, -7.862522250000001e+01) *
          invT +
        (+pk::select(m13_0, -1.761045241500000e+01, 1.321411739000000e+01) -
         Shift) +
        pk::select(m13_0, -8.896609850000000e-01, -5.722380620000000e+00) *
          logT +
        T *
          (pk::select(m13_0, -8.505988350000000e-03, -2.951138185000000e-03) +
           T *
             (pk::select(m13_0, 1.896789183333333e-06, 3.005678666666667e-07) +
              T *
                (pk::select(
                   m13_0, -3.235674400000000e-10, -1.777791741666667e-11) +
                 T * (pk::select(
                       m13_0, 2.664207395000000e-14, 2.809082045000000e-16)))));
    }
    {
      const auto m14_0 = T < 1800;
      // species 7: H2O2
      species[7] =
        +pk::select(m14_0, -1.757847850000000e+04, -1.809002200000000e+04) *
          invT +
        (+pk::select(m14_0, -3.830946270000000e+00, 5.280508167000000e+00) -
         Shift) +
        pk::select(m14_0, -3.347742240000000e+00, -4.768696390000000e+00) *
          logT +
        T *
          (pk::select(m14_0, -3.525027185000000e-03, -1.946189240000000e-03) +
           T *
             (pk::select(m14_0, 6.408700100000000e-07, 2.023039150000000e-07) +
              T *
                (pk::select(
                   m14_0, -9.726721749999999e-11, -1.605127375000000e-11) +
                 T * (pk::select(
                       m14_0, 7.380905249999999e-15, 6.129099500000000e-16)))));
      // species 13: CH2
      species[13] =
        +pk::select(m14_0, 4.586456990000000e+04, 4.620734920000000e+04) *
          invT +
        (+pk::select(m14_0, 2.275363070000000e+00, -3.830116800000000e+00) -
         Shift) +
        pk::select(m14_0, -3.764894600000000e+00, -2.812729720000000e+00) *
          logT +
        T * (pk::select(m14_0, -7.191959550000000e-04, -1.777156940000000e-03) +
             T * (pk::select(
                    m14_0, -7.926384616666667e-08, 2.146142050000000e-07) +
                  T * (pk::select(
                         m14_0, 3.598238258333333e-11, -1.843947866666667e-11) +
                       T * (pk::select(
                             m14_0, -3.791464370000000e-15,
                             7.436907349999999e-16)))));
      // species 17: CH3OH
      species[17] =
        +pk::select(m14_0, -2.509625440000000e+04, -2.576934090000000e+04) *
          invT +
        (+pk::select(m14_0, -1.874599922100000e+01, -6.757190100000001e+00) -
         Shift) +
        pk::select(m14_0, -8.473304790000000e-01, -2.717015300000000e+00) *
          logT +
        T *
          (pk::select(m14_0, -8.154345200000000e-03, -6.076917650000000e-03) +
           T *
             (pk::select(m14_0, 1.413908268333333e-06, 8.368450516666667e-07) +
              T *
                (pk::select(
                   m14_0, -1.910869508333333e-10, -8.422339166666667e-11) +
                 T * (pk::select(
                       m14_0, 1.299760065000000e-14, 4.092304115000000e-15)))));
    }
    {
      const auto m15_0 = T < 2008.71;
      // species 24: O2-
      species[24] =
        +pk::select(m15_0, -6.807479300000000e+03, -7.242625200000000e+03) *
          invT +
        (+pk::select(m15_0, -3.658730200000000e+00, 3.783289729999999e+00) -
         Shift) +
        pk::select(m15_0, -3.102171800000000e+00, -4.259286700000000e+00) *
          logT +
        T *
          (pk::select(m15_0, -1.399043750000000e-03, -1.123403600000000e-04) +
           T *
             (pk::select(m15_0, 3.775187666666667e-07, 8.566325833333332e-09) +
              T *
                (pk::select(
                   m15_0, -7.243043083333333e-11, -6.128831500000000e-13) +
                 T * (pk::select(
                       m15_0, 6.360942000000000e-15, 1.927932600000000e-17)))));
    }
    {
      const auto m16_0 = T < 3654.18;
      // species 22: CHO+
      species[22] =
        +pk::select(m16_0, 9.913002200000000e+04, 9.612933300000000e+04) *
          invT +
        (+pk::select(m16_0, -3.625749800000000e+00, 2.500523650000000e+01) -
         Shift) +
        pk::select(m16_0, -2.876276800000000e+00, -6.915726500000000e+00) *
          logT +
        T *
          (pk::select(m16_0, -2.474301000000000e-03, -8.315553500000000e-05) +
           T *
             (pk::select(m16_0, 3.847551000000000e-07, 3.079390500000000e-09) +
              T *
                (pk::select(
                   m16_0, -4.260146000000000e-11, -7.571369083333333e-14) +
                 T * (pk::select(
                       m16_0, 2.176031550000000e-15, 8.227220500000000e-19)))));
    }
    {
      const auto m17_0 = T < 5430.9;
      // species 23: H3O+
      species[23] =
        +pk::select(m17_0, 7.089026800000000e+04, 6.448074900000000e+04) *
          invT +
        (+pk::select(m17_0, -3.672298500000000e+00, 4.282419930000000e+01) -
         Shift) +
        pk::select(m17_0, -2.688523200000000e+00, -8.950880300000000e+00) *
          logT +
        T *
          (pk::select(m17_0, -2.722682700000000e-03, -1.264083400000000e-04) +
           T *
             (pk::select(m17_0, 2.842594333333333e-07, 4.099066166666667e-09) +
              T *
                (pk::select(
                   m17_0, -2.069441083333333e-11, -9.065265000000000e-14) +
                 T * (pk::select(
                       m17_0, 6.884720000000001e-16, 9.045418500000001e-19)))));
    }
    {
      const auto m18_0 = T < 27300;
      // species 25: E
      species[25] =
        -7.453750000000000e+02 * invT + (+1.423397500000000e+01 - Shift) -
        2.500000000000000e+00 * logT +
        T * (pk::select(m18_0, 4.075130400000000e-18, -0.000000000000000e+00) +
             T * (pk::select(
                    m18_0, -2.171644500000000e-22, -0.000000000000000e+00) +
                  T * (pk::select(
                         m18_0, 6.054027750000001e-27, -0.000000000000000e+00) +
                       T * (pk::select(
                             m18_0, -6.533123499999999e-32,
                             -0.000000000000000e+00)))));
    }
  } else {

    // species with midpoint at T=700 kelvin
    if (T < 700) {
      // species 1: H2
      species[1] =
        -9.432366140000000e+02 * invT + (+3.154275482000000e+00 - Shift) -
        2.642044380000000e+00 * logT +
        T * (-2.747646370000000e-03 +
             T * (2.119393900000000e-06 +
                  T * (-1.072909775000000e-09 + T * (2.350138745000000e-13))));
      // species 3: O2
      species[3] =
        -1.060698270000000e+03 * invT + (-7.728724999999992e-02 - Shift) -
        3.744039210000000e+00 * logT +
        T * (1.398700735000000e-03 +
             T * (-1.633537596666667e-06 +
                  T * (8.604970250000000e-10 + T * (-1.899656235000000e-13))));
      // species 8: HO2
      species[8] =
        +3.158982340000000e+02 * invT + (-2.824171830000000e+00 - Shift) -
        3.619942990000000e+00 * logT +
        T * (-5.290285250000000e-04 +
             T * (-8.444649016666667e-07 +
                  T * (5.281673016666667e-10 + T * (-1.207986405000000e-13))));
      // species 11: CH4
      species[11] =
        -1.025263080000000e+04 * invT + (+1.021617083000000e+01 - Shift) -
        5.239673350000000e+00 * logT +
        T * (7.341756150000000e-03 +
             T * (-8.828878516666666e-06 +
                  T * (4.513906850000000e-09 + T * (-9.815928299999999e-13))));
      // species 15: C
      species[15] =
        +8.544341050000000e+04 * invT + (-2.023790810000000e+00 - Shift) -
        2.544951920000000e+00 * logT +
        T * (1.238626405000000e-04 +
             T * (-9.133637950000000e-08 +
                  T * (4.571260416666667e-11 + T * (-1.020586655000000e-14))));
      // species 20: CH2O
      species[20] =
        -1.432701690000000e+04 * invT + (+1.705923940000000e+00 - Shift) -
        4.326212960000000e+00 * logT +
        T * (3.505759265000000e-03 +
             T * (-5.252949350000000e-06 +
                  T * (2.803988650000000e-09 + T * (-6.172701150000000e-13))));
    } else {
      // species 1: H2
      species[1] =
        -1.102830230000000e+03 * invT + (+9.387257909999999e+00 - Shift) -
        3.781998810000000e+00 * logT +
        T * (5.093662950000000e-04 +
             T * (-2.070437216666667e-07 +
                  T * (3.491765816666666e-11 + T * (-2.377718965000000e-15))));
      // species 3: O2
      species[3] =
        -9.313501480000000e+02 * invT + (-5.129021440000001e+00 - Shift) -
        2.820124080000000e+00 * logT +
        T * (-1.241056785000000e-03 +
             T * (2.520034900000000e-07 +
                  T * (-3.737968341666667e-11 + T * (2.436528340000000e-15))));
      // species 8: HO2
      species[8] =
        +3.993416090000000e+02 * invT + (-6.083080840000000e+00 - Shift) -
        3.023918890000000e+00 * logT +
        T * (-2.231954535000000e-03 +
             T * (3.719108200000000e-07 +
                  T * (-5.105923325000000e-11 + T * (3.321331185000000e-15))));
      // species 11: CH4
      species[11] =
        -9.589825010000000e+03 * invT + (-1.566993109500000e+01 - Shift) -
        5.053464050000001e-01 * logT +
        T * (-6.184892250000000e-03 +
             T * (8.330132033333333e-07 +
                  T * (-8.699397083333333e-11 + T * (4.314487080000000e-15))));
      // species 15: C
      species[15] =
        +8.545044220000000e+04 * invT + (-2.298417230000000e+00 - Shift) -
        2.494725310000000e+00 * logT +
        T * (-1.964197380000000e-05 +
             T * (1.116691633333333e-08 +
                  T * (-3.098489116666667e-12 + T * (2.536534425000000e-16))));
      // species 20: CH2O
      species[20] =
        -1.390801700000000e+04 * invT + (-1.465825788000000e+01 - Shift) -
        1.333356520000000e+00 * logT +
        T * (-5.045259150000000e-03 +
             T * (8.549209366666667e-07 +
                  T * (-1.045210058333333e-10 + T * (5.981955450000001e-15))));
    }

    // species with midpoint at T=720 kelvin
    if (T < 720) {
      // species 4: O
      species[4] =
        +2.913091180000000e+04 * invT + (+1.013526520000000e+00 - Shift) -
        3.147992010000000e+00 * logT +
        T * (1.555870325000000e-03 +
             T * (-1.030229828333333e-06 +
                  T * (4.698406650000000e-10 + T * (-9.743300800000001e-14))));
    } else {
      // species 4: O
      species[4] =
        +2.920615190000000e+04 * invT + (-1.858093760000000e+00 - Shift) -
        2.625491430000000e+00 * logT +
        T * (1.044798220000000e-04 +
             T * (-2.231975766666666e-08 +
                  T * (3.215632466666667e-12 + T * (-2.194593445000000e-16))));
    }

    // species with midpoint at T=770 kelvin
    if (T < 770) {
      // species 21: HCO
      species[21] =
        +3.836363920000000e+03 * invT + (-1.652479099999997e-01 - Shift) -
        4.034839790000000e+00 * logT +
        T * (1.079184320000000e-03 +
             T * (-1.970564583333333e-06 +
                  T * (9.871617166666666e-10 + T * (-2.002969770000000e-13))));
    } else {
      // species 21: HCO
      species[21] =
        +4.057253300000000e+03 * invT + (-8.144600120000000e+00 - Shift) -
        2.600493180000000e+00 * logT +
        T * (-2.646391290000000e-03 +
             T * (4.486403516666666e-07 +
                  T * (-6.011314983333334e-11 + T * (3.717607045000000e-15))));
    }

    // species with midpoint at T=860 kelvin
    if (T < 860) {
      // species 2: H
      species[2] =
        +2.547378660000000e+04 * invT + (+2.944079458000000e+00 - Shift) -
        2.499505440000000e+00 * logT +
        T * (-1.495820230000000e-06 +
             T * (9.879329316666667e-10 +
                  T * (-4.065084708333333e-13 + T * (7.276966000000000e-17))));
    } else {
      // species 2: H
      species[2] =
        +2.547364740000000e+04 * invT + (+2.948672158000000e+00 - Shift) -
        2.500314930000000e+00 * logT +
        T * (3.867034140000000e-07 +
             T * (-1.065575576666667e-10 +
                  T * (1.771264925000000e-14 + T * (-1.222395955000000e-18))));
    }

    // species with midpoint at T=960 kelvin
    if (T < 960) {
      // species 9: CO
      species[9] =
        -1.435755300000000e+04 * invT + (+9.574709200000000e-01 - Shift) -
        3.757238910000000e+00 * logT +
        T * (1.072326205000000e-03 +
             T * (-9.034650083333333e-07 +
                  T * (3.475216358333333e-10 + T * (-5.595056350000000e-14))));
    } else {
      // species 9: CO
      species[9] =
        -1.417233350000000e+04 * invT + (-4.621881790000000e+00 - Shift) -
        2.792553810000000e+00 * logT +
        T * (-9.374344300000000e-04 +
             T * (1.432853210000000e-07 +
                  T * (-1.593333916666667e-11 + T * (8.392764300000001e-16))));
    }

    // species with midpoint at T=970 kelvin
    if (T < 970) {
      // species 14: CH2(S)
      species[14] =
        +5.036694070000000e+04 * invT + (+4.884856942000000e+00 - Shift) -
        4.181854340000000e+00 * logT +
        T * (1.105671570000000e-03 +
             T * (-1.285879235000000e-06 +
                  T * (4.966253174999999e-10 + T * (-7.915731400000000e-14))));
    } else {
      // species 14: CH2(S)
      species[14] =
        +5.064290790000000e+04 * invT + (-3.357120840000000e+00 - Shift) -
        2.759342990000000e+00 * logT +
        T * (-1.827341535000000e-03 +
             T * (2.259831900000000e-07 +
                  T * (-2.291503425000000e-11 + T * (1.183977360000000e-15))));
    }

    // species with midpoint at T=1050 kelvin
    if (T < 1050) {
      // species 0: N2
      species[0] =
        -1.062874260000000e+03 * invT + (+1.562794840000000e+00 - Shift) -
        3.731006820000000e+00 * logT +
        T * (9.157986500000000e-04 +
             T * (-7.205411033333332e-07 +
                  T * (2.536484591666667e-10 + T * (-3.730357810000000e-14))));
    } else {
      // species 0: N2
      species[0] =
        -8.698115790000001e+02 * invT + (-3.836719770000000e+00 - Shift) -
        2.811660730000000e+00 * logT +
        T * (-8.353367650000000e-04 +
             T * (1.133329046666667e-07 +
                  T * (-1.107344825000000e-11 + T * (5.138372100000000e-16))));
    }

    // species with midpoint at T=1060 kelvin
    if (T < 1060) {
      // species 12: CH3
      species[12] =
        +1.643995160000000e+04 * invT + (+1.069533540000000e+00 - Shift) -
        3.478293100000000e+00 * logT +
        T * (-1.773823865000000e-03 +
             T * (-2.456807333333333e-07 +
                  T * (1.619799625000000e-10 + T * (-2.609606160000000e-14))));
    } else {
      // species 12: CH3
      species[12] =
        +1.658628290000000e+04 * invT + (-2.990947140000000e+00 - Shift) -
        2.788051040000000e+00 * logT +
        T * (-3.076167385000000e-03 +
             T * (3.686322483333333e-07 +
                  T * (-3.120022066666666e-11 + T * (1.240756745000000e-15))));
    }

    // species with midpoint at T=1360 kelvin
    if (T < 1360) {
      // species 19: CH2OH
      species[19] =
        -3.302221060000000e+03 * invT + (-9.917981910000000e+00 - Shift) -
        2.348215790000000e+00 * logT +
        T * (-6.980008400000000e-03 +
             T * (1.810536766666667e-06 +
                  T * (-3.854153466666667e-10 + T * (4.042495810000000e-14))));
    } else {
      // species 19: CH2OH
      species[19] =
        -4.035841430000000e+03 * invT + (+6.620590230000000e+00 - Shift) -
        5.045349500000000e+00 * logT +
        T * (-3.013635295000000e-03 +
             T * (3.523113683333333e-07 +
                  T * (-2.800715875000000e-11 + T * (1.004937410000000e-15))));
    }

    // species with midpoint at T=1420 kelvin
    if (T < 1420) {
      // species 5: H2O
      species[5] =
        -3.028313140000000e+04 * invT + (+4.356762201000000e+00 - Shift) -
        4.060611720000000e+00 * logT +
        T * (4.329035945000000e-04 +
             T * (-5.406825466666667e-07 +
                  T * (1.502025658333333e-10 + T * (-1.662416465000000e-14))));
    } else {
      // species 5: H2O
      species[5] =
        -2.988756450000000e+04 * invT + (-4.244140560000000e+00 - Shift) -
        2.667770750000000e+00 * logT +
        T * (-1.528844245000000e-03 +
             T * (1.500737351666667e-07 +
                  T * (-1.194679600000000e-11 + T * (5.042890850000000e-16))));
    }

    // species with midpoint at T=1450 kelvin
    if (T < 1450) {
      // species 10: CO2
      species[10] =
        -4.836260670000000e+04 * invT + (-7.761779929999999e+00 - Shift) -
        2.316843470000000e+00 * logT +
        T * (-4.613775180000000e-03 +
             T * (1.292756821666666e-06 +
                  T * (-2.735211333333333e-10 + T * (2.743612410000000e-14))));
    } else {
      // species 10: CO2
      species[10] =
        -4.905626390000000e+04 * invT + (+7.058529200000000e+00 - Shift) -
        4.708764680000000e+00 * logT +
        T * (-1.314573520000000e-03 +
             T * (1.551010770000000e-07 +
                  T * (-1.199107666666667e-11 + T * (3.812907069999999e-16))));
    }

    // species with midpoint at T=1590 kelvin
    if (T < 1590) {
      // species 16: CH
      species[16] =
        +7.063124920000001e+04 * invT + (+2.893235416000000e+00 - Shift) -
        3.772643320000000e+00 * logT +
        T * (7.927367500000000e-04 +
             T * (-4.725203966666667e-07 +
                  T * (1.134550483333333e-10 + T * (-1.119976660000000e-14))));
    } else {
      // species 16: CH
      species[16] =
        +7.110594120000000e+04 * invT + (-6.493359330000000e+00 - Shift) -
        2.279901280000000e+00 * logT +
        T * (-1.084926190000000e-03 +
             T * (1.179396475000000e-07 +
                  T * (-1.033112450000000e-11 + T * (4.781742575000000e-16))));
    }

    // species with midpoint at T=1700 kelvin
    if (T < 1700) {
      // species 6: OH
      species[6] =
        +3.400050470000000e+03 * invT + (+3.708071591000000e+00 - Shift) -
        3.913546310000000e+00 * logT +
        T * (8.313796300000000e-04 +
             T * (-3.848667150000000e-07 +
                  T * (8.529959000000000e-11 + T * (-7.941481450000000e-15))));
    } else {
      // species 6: OH
      species[6] =
        +3.881107160000000e+03 * invT + (-5.283514930000001e+00 - Shift) -
        2.498673690000000e+00 * logT +
        T * (-8.331763950000000e-04 +
             T * (1.047085860000000e-07 +
                  T * (-1.069556716666667e-11 + T * (5.286794700000000e-16))));
    }

    // species with midpoint at T=1740 kelvin
    if (T < 1740) {
      // species 18: CH3O
      species[18] =
        +1.603161210000000e+03 * invT + (-1.761045241500000e+01 - Shift) -
        8.896609850000000e-01 * logT +
        T * (-8.505988350000000e-03 +
             T * (1.896789183333333e-06 +
                  T * (-3.235674400000000e-10 + T * (2.664207395000000e-14))));
    } else {
      // species 18: CH3O
      species[18] =
        -7.862522250000001e+01 * invT + (+1.321411739000000e+01 - Shift) -
        5.722380620000000e+00 * logT +
        T * (-2.951138185000000e-03 +
             T * (3.005678666666667e-07 +
                  T * (-1.777791741666667e-11 + T * (2.809082045000000e-16))));
    }

    // species with midpoint at T=1800 kelvin
    if (T < 1800) {
      // species 7: H2O2
      species[7] =
        -1.757847850000000e+04 * invT + (-3.830946270000000e+00 - Shift) -
        3.347742240000000e+00 * logT +
        T * (-3.525027185000000e-03 +
             T * (6.408700100000000e-07 +
                  T * (-9.726721749999999e-11 + T * (7.380905249999999e-15))));
      // species 13: CH2
      species[13] =
        +4.586456990000000e+04 * invT + (+2.275363070000000e+00 - Shift) -
        3.764894600000000e+00 * logT +
        T * (-7.191959550000000e-04 +
             T * (-7.926384616666667e-08 +
                  T * (3.598238258333333e-11 + T * (-3.791464370000000e-15))));
      // species 17: CH3OH
      species[17] =
        -2.509625440000000e+04 * invT + (-1.874599922100000e+01 - Shift) -
        8.473304790000000e-01 * logT +
        T * (-8.154345200000000e-03 +
             T * (1.413908268333333e-06 +
                  T * (-1.910869508333333e-10 + T * (1.299760065000000e-14))));
    } else {
      // species 7: H2O2
      species[7] =
        -1.809002200000000e+04 * invT + (+5.280508167000000e+00 - Shift) -
        4.768696390000000e+00 * logT +
        T * (-1.946189240000000e-03 +
             T * (2.023039150000000e-07 +
                  T * (-1.605127375000000e-11 + T * (6.129099500000000e-16))));
      // species 13: CH2
      species[13] =
        +4.620734920000000e+04 * invT + (-3.830116800000000e+00 - Shift) -
        2.812729720000000e+00 * logT +
        T * (-1.777156940000000e-03 +
             T * (2.146142050000000e-07 +
                  T * (-1.843947866666667e-11 + T * (7.436907349999999e-16))));
      // species 17: CH3OH
      species[17] =
        -2.576934090000000e+04 * invT + (-6.757190100000001e+00 - Shift) -
        2.717015300000000e+00 * logT +
        T * (-6.076917650000000e-03 +
             T * (8.368450516666667e-07 +
                  T * (-8.422339166666667e-11 + T * (4.092304115000000e-15))));
    }

    // species with midpoint at T=2008.71 kelvin
    if (T < 2008.71) {
      // species 24: O2-
      species[24] =
        -6.807479300000000e+03 * invT + (-3.658730200000000e+00 - Shift) -
        3.102171800000000e+00 * logT +
        T * (-1.399043750000000e-03 +
             T * (3.775187666666667e-07 +
                  T * (-7.243043083333333e-11 + T * (6.360942000000000e-15))));
    } else {
      // species 24: O2-
      species[24] =
        -7.242625200000000e+03 * invT + (+3.783289729999999e+00 - Shift) -
        4.259286700000000e+00 * logT +
        T * (-1.123403600000000e-04 +
             T * (8.566325833333332e-09 +
                  T * (-6.128831500000000e-13 + T * (1.927932600000000e-17))));
    }

    // species with midpoint at T=3654.18 kelvin
    if (T < 3654.18) {
      // species 22: CHO+
      species[22] =
        +9.913002200000000e+04 * invT + (-3.625749800000000e+00 - Shift) -
        2.876276800000000e+00 * logT +
        T * (-2.474301000000000e-03 +
             T * (3.847551000000000e-07 +
                  T * (-4.260146000000000e-11 + T * (2.176031550000000e-15))));
    } else {
      // species 22: CHO+
      species[22] =
        +9.612933300000000e+04 * invT + (+2.500523650000000e+01 - Shift) -
        6.915726500000000e+00 * logT +
        T * (-8.315553500000000e-05 +
             T * (3.079390500000000e-09 +
                  T * (-7.571369083333333e-14 + T * (8.227220500000000e-19))));
    }

    // species with midpoint at T=5430.9 kelvin
    if (T < 5430.9) {
      // species 23: H3O+
      species[23] =
        +7.089026800000000e+04 * invT + (-3.672298500000000e+00 - Shift) -
        2.688523200000000e+00 * logT +
        T * (-2.722682700000000e-03 +
             T * (2.842594333333333e-07 +
                  T * (-2.069441083333333e-11 + T * (6.884720000000001e-16))));
    } else {
      // species 23: H3O+
      species[23] =
        +6.448074900000000e+04 * invT + (+4.282419930000000e+01 - Shift) -
        8.950880300000000e+00 * logT +
        T * (-1.264083400000000e-04 +
             T * (4.099066166666667e-09 +
                  T * (-9.065265000000000e-14 + T * (9.045418500000001e-19))));
    }

    // species with midpoint at T=27300 kelvin
    if (T < 27300) {
      // species 25: E
      species[25] =
        -7.453750000000000e+02 * invT + (+1.423397500000000e+01 - Shift) -
        2.500000000000000e+00 * logT +
        T * (4.075130400000000e-18 +
             T * (-2.171644500000000e-22 +
                  T * (6.054027750000001e-27 + T * (-6.533123499999999e-32))));
    } else {
      // species 25: E
      species[25] = -7.453750000000000e+02 * invT +
                    (+1.423397500000000e+01 - Shift) -
                    2.500000000000000e+00 * logT;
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
      const auto m0_0 = T < 700;
      // species 1: H2
      species[1] =
        +(+pk::select(m0_0, 2.642044380000000e+00, 3.781998810000000e+00) -
          Shift) +
        pk::select(m0_0, -9.432366140000000e+02, -1.102830230000000e+03) *
          invT +
        T *
          (pk::select(m0_0, 2.747646370000000e-03, -5.093662950000000e-04) +
           T *
             (pk::select(m0_0, -4.238787800000000e-06, 4.140874433333334e-07) +
              T *
                (pk::select(
                   m0_0, 3.218729325000000e-09, -1.047529745000000e-10) +
                 T * (pk::select(
                       m0_0, -9.400554980000000e-13, 9.510875860000000e-15)))));
      // species 3: O2
      species[3] =
        +(+pk::select(m0_0, 3.744039210000000e+00, 2.820124080000000e+00) -
          Shift) +
        pk::select(m0_0, -1.060698270000000e+03, -9.313501480000000e+02) *
          invT +
        T *
          (pk::select(m0_0, -1.398700735000000e-03, 1.241056785000000e-03) +
           T *
             (pk::select(m0_0, 3.267075193333333e-06, -5.040069800000000e-07) +
              T *
                (pk::select(
                   m0_0, -2.581491075000000e-09, 1.121390502500000e-10) +
                 T * (pk::select(
                       m0_0, 7.598624940000000e-13, -9.746113360000000e-15)))));
      // species 8: HO2
      species[8] =
        +(+pk::select(m0_0, 3.619942990000000e+00, 3.023918890000000e+00) -
          Shift) +
        pk::select(m0_0, 3.158982340000000e+02, 3.993416090000000e+02) * invT +
        T *
          (pk::select(m0_0, 5.290285250000000e-04, 2.231954535000000e-03) +
           T *
             (pk::select(m0_0, 1.688929803333333e-06, -7.438216400000000e-07) +
              T *
                (pk::select(
                   m0_0, -1.584501905000000e-09, 1.531776997500000e-10) +
                 T * (pk::select(
                       m0_0, 4.831945620000000e-13, -1.328532474000000e-14)))));
      // species 11: CH4
      species[11] =
        +(+pk::select(m0_0, 5.239673350000000e+00, 5.053464050000001e-01) -
          Shift) +
        pk::select(m0_0, -1.025263080000000e+04, -9.589825010000000e+03) *
          invT +
        T *
          (pk::select(m0_0, -7.341756150000000e-03, 6.184892250000000e-03) +
           T *
             (pk::select(m0_0, 1.765775703333333e-05, -1.666026406666667e-06) +
              T *
                (pk::select(
                   m0_0, -1.354172055000000e-08, 2.609819125000000e-10) +
                 T * (pk::select(
                       m0_0, 3.926371320000000e-12, -1.725794832000000e-14)))));
      // species 15: C
      species[15] =
        +(+pk::select(m0_0, 2.544951920000000e+00, 2.494725310000000e+00) -
          Shift) +
        pk::select(m0_0, 8.544341050000000e+04, 8.545044220000000e+04) * invT +
        T *
          (pk::select(m0_0, -1.238626405000000e-04, 1.964197380000000e-05) +
           T *
             (pk::select(m0_0, 1.826727590000000e-07, -2.233383266666667e-08) +
              T *
                (pk::select(
                   m0_0, -1.371378125000000e-10, 9.295467350000000e-12) +
                 T * (pk::select(
                       m0_0, 4.082346620000000e-14, -1.014613770000000e-15)))));
      // species 20: CH2O
      species[20] =
        +(+pk::select(m0_0, 4.326212960000000e+00, 1.333356520000000e+00) -
          Shift) +
        pk::select(m0_0, -1.432701690000000e+04, -1.390801700000000e+04) *
          invT +
        T *
          (pk::select(m0_0, -3.505759265000000e-03, 5.045259150000000e-03) +
           T *
             (pk::select(m0_0, 1.050589870000000e-05, -1.709841873333333e-06) +
              T *
                (pk::select(
                   m0_0, -8.411965949999999e-09, 3.135630175000000e-10) +
                 T * (pk::select(
                       m0_0, 2.469080460000000e-12, -2.392782180000000e-14)))));
    }
    {
      const auto m1_0 = T < 720;
      // species 4: O
      species[4] =
        +(+pk::select(m1_0, 3.147992010000000e+00, 2.625491430000000e+00) -
          Shift) +
        pk::select(m1_0, 2.913091180000000e+04, 2.920615190000000e+04) * invT +
        T *
          (pk::select(m1_0, -1.555870325000000e-03, -1.044798220000000e-04) +
           T * (pk::select(m1_0, 2.060459656666667e-06, 4.463951533333333e-08) +
                T * (pk::select(
                       m1_0, -1.409521995000000e-09, -9.646897399999999e-12) +
                     T * (pk::select(
                           m1_0, 3.897320320000000e-13,
                           8.778373779999999e-16)))));
    }
    {
      const auto m2_0 = T < 770;
      // species 21: HCO
      species[21] =
        +(+pk::select(m2_0, 4.034839790000000e+00, 2.600493180000000e+00) -
          Shift) +
        pk::select(m2_0, 3.836363920000000e+03, 4.057253300000000e+03) * invT +
        T *
          (pk::select(m2_0, -1.079184320000000e-03, 2.646391290000000e-03) +
           T *
             (pk::select(m2_0, 3.941129166666667e-06, -8.972807033333333e-07) +
              T *
                (pk::select(
                   m2_0, -2.961485150000000e-09, 1.803394495000000e-10) +
                 T * (pk::select(
                       m2_0, 8.011879080000000e-13, -1.487042818000000e-14)))));
    }
    {
      const auto m3_0 = T < 860;
      // species 2: H
      species[2] =
        +(+pk::select(m3_0, 2.499505440000000e+00, 2.500314930000000e+00) -
          Shift) +
        pk::select(m3_0, 2.547378660000000e+04, 2.547364740000000e+04) * invT +
        T *
          (pk::select(m3_0, 1.495820230000000e-06, -3.867034140000000e-07) +
           T *
             (pk::select(m3_0, -1.975865863333333e-09, 2.131151153333333e-10) +
              T *
                (pk::select(
                   m3_0, 1.219525412500000e-12, -5.313794775000000e-14) +
                 T * (pk::select(
                       m3_0, -2.910786400000000e-16, 4.889583820000000e-18)))));
    }
    {
      const auto m4_0 = T < 960;
      // species 9: CO
      species[9] =
        +(+pk::select(m4_0, 3.757238910000000e+00, 2.792553810000000e+00) -
          Shift) +
        pk::select(m4_0, -1.435755300000000e+04, -1.417233350000000e+04) *
          invT +
        T *
          (pk::select(m4_0, -1.072326205000000e-03, 9.374344300000000e-04) +
           T *
             (pk::select(m4_0, 1.806930016666667e-06, -2.865706420000000e-07) +
              T *
                (pk::select(
                   m4_0, -1.042564907500000e-09, 4.780001750000000e-11) +
                 T * (pk::select(
                       m4_0, 2.238022540000000e-13, -3.357105720000000e-15)))));
    }
    {
      const auto m5_0 = T < 970;
      // species 14: CH2(S)
      species[14] =
        +(+pk::select(m5_0, 4.181854340000000e+00, 2.759342990000000e+00) -
          Shift) +
        pk::select(m5_0, 5.036694070000000e+04, 5.064290790000000e+04) * invT +
        T *
          (pk::select(m5_0, -1.105671570000000e-03, 1.827341535000000e-03) +
           T *
             (pk::select(m5_0, 2.571758470000000e-06, -4.519663800000000e-07) +
              T *
                (pk::select(
                   m5_0, -1.489875952500000e-09, 6.874510274999999e-11) +
                 T * (pk::select(
                       m5_0, 3.166292560000000e-13, -4.735909440000000e-15)))));
    }
    {
      const auto m6_0 = T < 1050;
      // species 0: N2
      species[0] =
        +(+pk::select(m6_0, 3.731006820000000e+00, 2.811660730000000e+00) -
          Shift) +
        pk::select(m6_0, -1.062874260000000e+03, -8.698115790000001e+02) *
          invT +
        T *
          (pk::select(m6_0, -9.157986500000000e-04, 8.353367650000000e-04) +
           T *
             (pk::select(m6_0, 1.441082206666666e-06, -2.266658093333333e-07) +
              T *
                (pk::select(
                   m6_0, -7.609453775000000e-10, 3.322034475000000e-11) +
                 T * (pk::select(
                       m6_0, 1.492143124000000e-13, -2.055348840000000e-15)))));
    }
    {
      const auto m7_0 = T < 1060;
      // species 12: CH3
      species[12] =
        +(+pk::select(m7_0, 3.478293100000000e+00, 2.788051040000000e+00) -
          Shift) +
        pk::select(m7_0, 1.643995160000000e+04, 1.658628290000000e+04) * invT +
        T *
          (pk::select(m7_0, 1.773823865000000e-03, 3.076167385000000e-03) +
           T *
             (pk::select(m7_0, 4.913614666666666e-07, -7.372644966666667e-07) +
              T *
                (pk::select(
                   m7_0, -4.859398875000000e-10, 9.360066200000000e-11) +
                 T * (pk::select(
                       m7_0, 1.043842464000000e-13, -4.963026980000000e-15)))));
    }
    {
      const auto m8_0 = T < 1360;
      // species 19: CH2OH
      species[19] =
        +(+pk::select(m8_0, 2.348215790000000e+00, 5.045349500000000e+00) -
          Shift) +
        pk::select(m8_0, -3.302221060000000e+03, -4.035841430000000e+03) *
          invT +
        T * (pk::select(m8_0, 6.980008400000000e-03, 3.013635295000000e-03) +
             T * (pk::select(
                    m8_0, -3.621073533333334e-06, -7.046227366666666e-07) +
                  T * (pk::select(
                         m8_0, 1.156246040000000e-09, 8.402147625000000e-11) +
                       T * (pk::select(
                             m8_0, -1.616998324000000e-13,
                             -4.019749640000000e-15)))));
    }
    {
      const auto m9_0 = T < 1420;
      // species 5: H2O
      species[5] =
        +(+pk::select(m9_0, 4.060611720000000e+00, 2.667770750000000e+00) -
          Shift) +
        pk::select(m9_0, -3.028313140000000e+04, -2.988756450000000e+04) *
          invT +
        T *
          (pk::select(m9_0, -4.329035945000000e-04, 1.528844245000000e-03) +
           T *
             (pk::select(m9_0, 1.081365093333333e-06, -3.001474703333333e-07) +
              T *
                (pk::select(
                   m9_0, -4.506076975000000e-10, 3.584038800000000e-11) +
                 T * (pk::select(
                       m9_0, 6.649665860000001e-14, -2.017156340000000e-15)))));
    }
    {
      const auto m10_0 = T < 1450;
      // species 10: CO2
      species[10] =
        +(+pk::select(m10_0, 2.316843470000000e+00, 4.708764680000000e+00) -
          Shift) +
        pk::select(m10_0, -4.836260670000000e+04, -4.905626390000000e+04) *
          invT +
        T * (pk::select(m10_0, 4.613775180000000e-03, 1.314573520000000e-03) +
             T * (pk::select(
                    m10_0, -2.585513643333333e-06, -3.102021540000000e-07) +
                  T * (pk::select(
                         m10_0, 8.205634000000000e-10, 3.597323000000000e-11) +
                       T * (pk::select(
                             m10_0, -1.097444964000000e-13,
                             -1.525162828000000e-15)))));
    }
    {
      const auto m11_0 = T < 1590;
      // species 16: CH
      species[16] =
        +(+pk::select(m11_0, 3.772643320000000e+00, 2.279901280000000e+00) -
          Shift) +
        pk::select(m11_0, 7.063124920000001e+04, 7.110594120000000e+04) * invT +
        T * (pk::select(m11_0, -7.927367500000000e-04, 1.084926190000000e-03) +
             T * (pk::select(
                    m11_0, 9.450407933333333e-07, -2.358792950000000e-07) +
                  T * (pk::select(
                         m11_0, -3.403651450000000e-10, 3.099337350000000e-11) +
                       T * (pk::select(
                             m11_0, 4.479906640000000e-14,
                             -1.912697030000000e-15)))));
    }
    {
      const auto m12_0 = T < 1700;
      // species 6: OH
      species[6] =
        +(+pk::select(m12_0, 3.913546310000000e+00, 2.498673690000000e+00) -
          Shift) +
        pk::select(m12_0, 3.400050470000000e+03, 3.881107160000000e+03) * invT +
        T * (pk::select(m12_0, -8.313796300000000e-04, 8.331763950000000e-04) +
             T * (pk::select(
                    m12_0, 7.697334299999999e-07, -2.094171720000000e-07) +
                  T * (pk::select(
                         m12_0, -2.558987700000000e-10, 3.208670150000000e-11) +
                       T * (pk::select(
                             m12_0, 3.176592580000000e-14,
                             -2.114717880000000e-15)))));
    }
    {
      const auto m13_0 = T < 1740;
      // species 18: CH3O
      species[18] =
        +(+pk::select(m13_0, 8.896609850000000e-01, 5.722380620000000e+00) -
          Shift) +
        pk::select(m13_0, 1.603161210000000e+03, -7.862522250000001e+01) *
          invT +
        T * (pk::select(m13_0, 8.505988350000000e-03, 2.951138185000000e-03) +
             T * (pk::select(
                    m13_0, -3.793578366666667e-06, -6.011357333333334e-07) +
                  T * (pk::select(
                         m13_0, 9.707023200000000e-10, 5.333375225000000e-11) +
                       T * (pk::select(
                             m13_0, -1.065682958000000e-13,
                             -1.123632818000000e-15)))));
    }
    {
      const auto m14_0 = T < 1800;
      // species 7: H2O2
      species[7] =
        +(+pk::select(m14_0, 3.347742240000000e+00, 4.768696390000000e+00) -
          Shift) +
        pk::select(m14_0, -1.757847850000000e+04, -1.809002200000000e+04) *
          invT +
        T * (pk::select(m14_0, 3.525027185000000e-03, 1.946189240000000e-03) +
             T * (pk::select(
                    m14_0, -1.281740020000000e-06, -4.046078300000000e-07) +
                  T * (pk::select(
                         m14_0, 2.918016525000000e-10, 4.815382125000000e-11) +
                       T * (pk::select(
                             m14_0, -2.952362099999999e-14,
                             -2.451639800000000e-15)))));
      // species 13: CH2
      species[13] =
        +(+pk::select(m14_0, 3.764894600000000e+00, 2.812729720000000e+00) -
          Shift) +
        pk::select(m14_0, 4.586456990000000e+04, 4.620734920000000e+04) * invT +
        T * (pk::select(m14_0, 7.191959550000000e-04, 1.777156940000000e-03) +
             T * (pk::select(
                    m14_0, 1.585276923333333e-07, -4.292284100000000e-07) +
                  T * (pk::select(
                         m14_0, -1.079471477500000e-10, 5.531843600000000e-11) +
                       T * (pk::select(
                             m14_0, 1.516585748000000e-14,
                             -2.974762940000000e-15)))));
      // species 17: CH3OH
      species[17] =
        +(+pk::select(m14_0, 8.473304790000000e-01, 2.717015300000000e+00) -
          Shift) +
        pk::select(m14_0, -2.509625440000000e+04, -2.576934090000000e+04) *
          invT +
        T * (pk::select(m14_0, 8.154345200000000e-03, 6.076917650000000e-03) +
             T * (pk::select(
                    m14_0, -2.827816536666666e-06, -1.673690103333333e-06) +
                  T * (pk::select(
                         m14_0, 5.732608525000000e-10, 2.526701750000000e-10) +
                       T * (pk::select(
                             m14_0, -5.199040260000000e-14,
                             -1.636921646000000e-14)))));
    }
    {
      const auto m15_0 = T < 2008.71;
      // species 24: O2-
      species[24] =
        +(+pk::select(m15_0, 3.102171800000000e+00, 4.259286700000000e+00) -
          Shift) +
        pk::select(m15_0, -6.807479300000000e+03, -7.242625200000000e+03) *
          invT +
        T * (pk::select(m15_0, 1.399043750000000e-03, 1.123403600000000e-04) +
             T * (pk::select(
                    m15_0, -7.550375333333334e-07, -1.713265166666666e-08) +
                  T * (pk::select(
                         m15_0, 2.172912925000000e-10, 1.838649450000000e-12) +
                       T * (pk::select(
                             m15_0, -2.544376800000000e-14,
                             -7.711730400000001e-17)))));
    }
    {
      const auto m16_0 = T < 3654.18;
      // species 22: CHO+
      species[22] =
        +(+pk::select(m16_0, 2.876276800000000e+00, 6.915726500000000e+00) -
          Shift) +
        pk::select(m16_0, 9.913002200000000e+04, 9.612933300000000e+04) * invT +
        T * (pk::select(m16_0, 2.474301000000000e-03, 8.315553500000000e-05) +
             T * (pk::select(
                    m16_0, -7.695102000000001e-07, -6.158781000000000e-09) +
                  T * (pk::select(
                         m16_0, 1.278043800000000e-10, 2.271410725000000e-13) +
                       T * (pk::select(
                             m16_0, -8.704126200000000e-15,
                             -3.290888200000000e-18)))));
    }
    {
      const auto m17_0 = T < 5430.9;
      // species 23: H3O+
      species[23] =
        +(+pk::select(m17_0, 2.688523200000000e+00, 8.950880300000000e+00) -
          Shift) +
        pk::select(m17_0, 7.089026800000000e+04, 6.448074900000000e+04) * invT +
        T * (pk::select(m17_0, 2.722682700000000e-03, 1.264083400000000e-04) +
             T * (pk::select(
                    m17_0, -5.685188666666667e-07, -8.198132333333333e-09) +
                  T * (pk::select(
                         m17_0, 6.208323250000000e-11, 2.719579500000000e-13) +
                       T * (pk::select(
                             m17_0, -2.753888000000000e-15,
                             -3.618167400000001e-18)))));
    }
    {
      const auto m18_0 = T < 27300;
      // species 25: E
      species[25] =
        +(+2.500000000000000e+00 - Shift) - 7.453750000000000e+02 * invT +
        T *
          (pk::select(m18_0, -4.075130400000000e-18, 0.000000000000000e+00) +
           T *
             (pk::select(m18_0, 4.343289000000000e-22, 0.000000000000000e+00) +
              T *
                (pk::select(
                   m18_0, -1.816208325000000e-26, 0.000000000000000e+00) +
                 T * (pk::select(
                       m18_0, 2.613249400000000e-31, 0.000000000000000e+00)))));
    }
  } else {

    // species with midpoint at T=700 kelvin
    if (T < 700) {
      // species 1: H2
      species[1] =
        +(+2.642044380000000e+00 - Shift) - 9.432366140000000e+02 * invT +
        T * (2.747646370000000e-03 +
             T * (-4.238787800000000e-06 +
                  T * (3.218729325000000e-09 + T * (-9.400554980000000e-13))));
      // species 3: O2
      species[3] =
        +(+3.744039210000000e+00 - Shift) - 1.060698270000000e+03 * invT +
        T * (-1.398700735000000e-03 +
             T * (3.267075193333333e-06 +
                  T * (-2.581491075000000e-09 + T * (7.598624940000000e-13))));
      // species 8: HO2
      species[8] =
        +(+3.619942990000000e+00 - Shift) + 3.158982340000000e+02 * invT +
        T * (5.290285250000000e-04 +
             T * (1.688929803333333e-06 +
                  T * (-1.584501905000000e-09 + T * (4.831945620000000e-13))));
      // species 11: CH4
      species[11] =
        +(+5.239673350000000e+00 - Shift) - 1.025263080000000e+04 * invT +
        T * (-7.341756150000000e-03 +
             T * (1.765775703333333e-05 +
                  T * (-1.354172055000000e-08 + T * (3.926371320000000e-12))));
      // species 15: C
      species[15] =
        +(+2.544951920000000e+00 - Shift) + 8.544341050000000e+04 * invT +
        T * (-1.238626405000000e-04 +
             T * (1.826727590000000e-07 +
                  T * (-1.371378125000000e-10 + T * (4.082346620000000e-14))));
      // species 20: CH2O
      species[20] =
        +(+4.326212960000000e+00 - Shift) - 1.432701690000000e+04 * invT +
        T * (-3.505759265000000e-03 +
             T * (1.050589870000000e-05 +
                  T * (-8.411965949999999e-09 + T * (2.469080460000000e-12))));
    } else {
      // species 1: H2
      species[1] =
        +(+3.781998810000000e+00 - Shift) - 1.102830230000000e+03 * invT +
        T * (-5.093662950000000e-04 +
             T * (4.140874433333334e-07 +
                  T * (-1.047529745000000e-10 + T * (9.510875860000000e-15))));
      // species 3: O2
      species[3] =
        +(+2.820124080000000e+00 - Shift) - 9.313501480000000e+02 * invT +
        T * (1.241056785000000e-03 +
             T * (-5.040069800000000e-07 +
                  T * (1.121390502500000e-10 + T * (-9.746113360000000e-15))));
      // species 8: HO2
      species[8] =
        +(+3.023918890000000e+00 - Shift) + 3.993416090000000e+02 * invT +
        T * (2.231954535000000e-03 +
             T * (-7.438216400000000e-07 +
                  T * (1.531776997500000e-10 + T * (-1.328532474000000e-14))));
      // species 11: CH4
      species[11] =
        +(+5.053464050000001e-01 - Shift) - 9.589825010000000e+03 * invT +
        T * (6.184892250000000e-03 +
             T * (-1.666026406666667e-06 +
                  T * (2.609819125000000e-10 + T * (-1.725794832000000e-14))));
      // species 15: C
      species[15] =
        +(+2.494725310000000e+00 - Shift) + 8.545044220000000e+04 * invT +
        T * (1.964197380000000e-05 +
             T * (-2.233383266666667e-08 +
                  T * (9.295467350000000e-12 + T * (-1.014613770000000e-15))));
      // species 20: CH2O
      species[20] =
        +(+1.333356520000000e+00 - Shift) - 1.390801700000000e+04 * invT +
        T * (5.045259150000000e-03 +
             T * (-1.709841873333333e-06 +
                  T * (3.135630175000000e-10 + T * (-2.392782180000000e-14))));
    }

    // species with midpoint at T=720 kelvin
    if (T < 720) {
      // species 4: O
      species[4] =
        +(+3.147992010000000e+00 - Shift) + 2.913091180000000e+04 * invT +
        T * (-1.555870325000000e-03 +
             T * (2.060459656666667e-06 +
                  T * (-1.409521995000000e-09 + T * (3.897320320000000e-13))));
    } else {
      // species 4: O
      species[4] =
        +(+2.625491430000000e+00 - Shift) + 2.920615190000000e+04 * invT +
        T * (-1.044798220000000e-04 +
             T * (4.463951533333333e-08 +
                  T * (-9.646897399999999e-12 + T * (8.778373779999999e-16))));
    }

    // species with midpoint at T=770 kelvin
    if (T < 770) {
      // species 21: HCO
      species[21] =
        +(+4.034839790000000e+00 - Shift) + 3.836363920000000e+03 * invT +
        T * (-1.079184320000000e-03 +
             T * (3.941129166666667e-06 +
                  T * (-2.961485150000000e-09 + T * (8.011879080000000e-13))));
    } else {
      // species 21: HCO
      species[21] =
        +(+2.600493180000000e+00 - Shift) + 4.057253300000000e+03 * invT +
        T * (2.646391290000000e-03 +
             T * (-8.972807033333333e-07 +
                  T * (1.803394495000000e-10 + T * (-1.487042818000000e-14))));
    }

    // species with midpoint at T=860 kelvin
    if (T < 860) {
      // species 2: H
      species[2] =
        +(+2.499505440000000e+00 - Shift) + 2.547378660000000e+04 * invT +
        T * (1.495820230000000e-06 +
             T * (-1.975865863333333e-09 +
                  T * (1.219525412500000e-12 + T * (-2.910786400000000e-16))));
    } else {
      // species 2: H
      species[2] =
        +(+2.500314930000000e+00 - Shift) + 2.547364740000000e+04 * invT +
        T * (-3.867034140000000e-07 +
             T * (2.131151153333333e-10 +
                  T * (-5.313794775000000e-14 + T * (4.889583820000000e-18))));
    }

    // species with midpoint at T=960 kelvin
    if (T < 960) {
      // species 9: CO
      species[9] =
        +(+3.757238910000000e+00 - Shift) - 1.435755300000000e+04 * invT +
        T * (-1.072326205000000e-03 +
             T * (1.806930016666667e-06 +
                  T * (-1.042564907500000e-09 + T * (2.238022540000000e-13))));
    } else {
      // species 9: CO
      species[9] =
        +(+2.792553810000000e+00 - Shift) - 1.417233350000000e+04 * invT +
        T * (9.374344300000000e-04 +
             T * (-2.865706420000000e-07 +
                  T * (4.780001750000000e-11 + T * (-3.357105720000000e-15))));
    }

    // species with midpoint at T=970 kelvin
    if (T < 970) {
      // species 14: CH2(S)
      species[14] =
        +(+4.181854340000000e+00 - Shift) + 5.036694070000000e+04 * invT +
        T * (-1.105671570000000e-03 +
             T * (2.571758470000000e-06 +
                  T * (-1.489875952500000e-09 + T * (3.166292560000000e-13))));
    } else {
      // species 14: CH2(S)
      species[14] =
        +(+2.759342990000000e+00 - Shift) + 5.064290790000000e+04 * invT +
        T * (1.827341535000000e-03 +
             T * (-4.519663800000000e-07 +
                  T * (6.874510274999999e-11 + T * (-4.735909440000000e-15))));
    }

    // species with midpoint at T=1050 kelvin
    if (T < 1050) {
      // species 0: N2
      species[0] =
        +(+3.731006820000000e+00 - Shift) - 1.062874260000000e+03 * invT +
        T * (-9.157986500000000e-04 +
             T * (1.441082206666666e-06 +
                  T * (-7.609453775000000e-10 + T * (1.492143124000000e-13))));
    } else {
      // species 0: N2
      species[0] =
        +(+2.811660730000000e+00 - Shift) - 8.698115790000001e+02 * invT +
        T * (8.353367650000000e-04 +
             T * (-2.266658093333333e-07 +
                  T * (3.322034475000000e-11 + T * (-2.055348840000000e-15))));
    }

    // species with midpoint at T=1060 kelvin
    if (T < 1060) {
      // species 12: CH3
      species[12] =
        +(+3.478293100000000e+00 - Shift) + 1.643995160000000e+04 * invT +
        T * (1.773823865000000e-03 +
             T * (4.913614666666666e-07 +
                  T * (-4.859398875000000e-10 + T * (1.043842464000000e-13))));
    } else {
      // species 12: CH3
      species[12] =
        +(+2.788051040000000e+00 - Shift) + 1.658628290000000e+04 * invT +
        T * (3.076167385000000e-03 +
             T * (-7.372644966666667e-07 +
                  T * (9.360066200000000e-11 + T * (-4.963026980000000e-15))));
    }

    // species with midpoint at T=1360 kelvin
    if (T < 1360) {
      // species 19: CH2OH
      species[19] =
        +(+2.348215790000000e+00 - Shift) - 3.302221060000000e+03 * invT +
        T * (6.980008400000000e-03 +
             T * (-3.621073533333334e-06 +
                  T * (1.156246040000000e-09 + T * (-1.616998324000000e-13))));
    } else {
      // species 19: CH2OH
      species[19] =
        +(+5.045349500000000e+00 - Shift) - 4.035841430000000e+03 * invT +
        T * (3.013635295000000e-03 +
             T * (-7.046227366666666e-07 +
                  T * (8.402147625000000e-11 + T * (-4.019749640000000e-15))));
    }

    // species with midpoint at T=1420 kelvin
    if (T < 1420) {
      // species 5: H2O
      species[5] =
        +(+4.060611720000000e+00 - Shift) - 3.028313140000000e+04 * invT +
        T * (-4.329035945000000e-04 +
             T * (1.081365093333333e-06 +
                  T * (-4.506076975000000e-10 + T * (6.649665860000001e-14))));
    } else {
      // species 5: H2O
      species[5] =
        +(+2.667770750000000e+00 - Shift) - 2.988756450000000e+04 * invT +
        T * (1.528844245000000e-03 +
             T * (-3.001474703333333e-07 +
                  T * (3.584038800000000e-11 + T * (-2.017156340000000e-15))));
    }

    // species with midpoint at T=1450 kelvin
    if (T < 1450) {
      // species 10: CO2
      species[10] =
        +(+2.316843470000000e+00 - Shift) - 4.836260670000000e+04 * invT +
        T * (4.613775180000000e-03 +
             T * (-2.585513643333333e-06 +
                  T * (8.205634000000000e-10 + T * (-1.097444964000000e-13))));
    } else {
      // species 10: CO2
      species[10] =
        +(+4.708764680000000e+00 - Shift) - 4.905626390000000e+04 * invT +
        T * (1.314573520000000e-03 +
             T * (-3.102021540000000e-07 +
                  T * (3.597323000000000e-11 + T * (-1.525162828000000e-15))));
    }

    // species with midpoint at T=1590 kelvin
    if (T < 1590) {
      // species 16: CH
      species[16] =
        +(+3.772643320000000e+00 - Shift) + 7.063124920000001e+04 * invT +
        T * (-7.927367500000000e-04 +
             T * (9.450407933333333e-07 +
                  T * (-3.403651450000000e-10 + T * (4.479906640000000e-14))));
    } else {
      // species 16: CH
      species[16] =
        +(+2.279901280000000e+00 - Shift) + 7.110594120000000e+04 * invT +
        T * (1.084926190000000e-03 +
             T * (-2.358792950000000e-07 +
                  T * (3.099337350000000e-11 + T * (-1.912697030000000e-15))));
    }

    // species with midpoint at T=1700 kelvin
    if (T < 1700) {
      // species 6: OH
      species[6] =
        +(+3.913546310000000e+00 - Shift) + 3.400050470000000e+03 * invT +
        T * (-8.313796300000000e-04 +
             T * (7.697334299999999e-07 +
                  T * (-2.558987700000000e-10 + T * (3.176592580000000e-14))));
    } else {
      // species 6: OH
      species[6] =
        +(+2.498673690000000e+00 - Shift) + 3.881107160000000e+03 * invT +
        T * (8.331763950000000e-04 +
             T * (-2.094171720000000e-07 +
                  T * (3.208670150000000e-11 + T * (-2.114717880000000e-15))));
    }

    // species with midpoint at T=1740 kelvin
    if (T < 1740) {
      // species 18: CH3O
      species[18] =
        +(+8.896609850000000e-01 - Shift) + 1.603161210000000e+03 * invT +
        T * (8.505988350000000e-03 +
             T * (-3.793578366666667e-06 +
                  T * (9.707023200000000e-10 + T * (-1.065682958000000e-13))));
    } else {
      // species 18: CH3O
      species[18] =
        +(+5.722380620000000e+00 - Shift) - 7.862522250000001e+01 * invT +
        T * (2.951138185000000e-03 +
             T * (-6.011357333333334e-07 +
                  T * (5.333375225000000e-11 + T * (-1.123632818000000e-15))));
    }

    // species with midpoint at T=1800 kelvin
    if (T < 1800) {
      // species 7: H2O2
      species[7] =
        +(+3.347742240000000e+00 - Shift) - 1.757847850000000e+04 * invT +
        T * (3.525027185000000e-03 +
             T * (-1.281740020000000e-06 +
                  T * (2.918016525000000e-10 + T * (-2.952362099999999e-14))));
      // species 13: CH2
      species[13] =
        +(+3.764894600000000e+00 - Shift) + 4.586456990000000e+04 * invT +
        T * (7.191959550000000e-04 +
             T * (1.585276923333333e-07 +
                  T * (-1.079471477500000e-10 + T * (1.516585748000000e-14))));
      // species 17: CH3OH
      species[17] =
        +(+8.473304790000000e-01 - Shift) - 2.509625440000000e+04 * invT +
        T * (8.154345200000000e-03 +
             T * (-2.827816536666666e-06 +
                  T * (5.732608525000000e-10 + T * (-5.199040260000000e-14))));
    } else {
      // species 7: H2O2
      species[7] =
        +(+4.768696390000000e+00 - Shift) - 1.809002200000000e+04 * invT +
        T * (1.946189240000000e-03 +
             T * (-4.046078300000000e-07 +
                  T * (4.815382125000000e-11 + T * (-2.451639800000000e-15))));
      // species 13: CH2
      species[13] =
        +(+2.812729720000000e+00 - Shift) + 4.620734920000000e+04 * invT +
        T * (1.777156940000000e-03 +
             T * (-4.292284100000000e-07 +
                  T * (5.531843600000000e-11 + T * (-2.974762940000000e-15))));
      // species 17: CH3OH
      species[17] =
        +(+2.717015300000000e+00 - Shift) - 2.576934090000000e+04 * invT +
        T * (6.076917650000000e-03 +
             T * (-1.673690103333333e-06 +
                  T * (2.526701750000000e-10 + T * (-1.636921646000000e-14))));
    }

    // species with midpoint at T=2008.71 kelvin
    if (T < 2008.71) {
      // species 24: O2-
      species[24] =
        +(+3.102171800000000e+00 - Shift) - 6.807479300000000e+03 * invT +
        T * (1.399043750000000e-03 +
             T * (-7.550375333333334e-07 +
                  T * (2.172912925000000e-10 + T * (-2.544376800000000e-14))));
    } else {
      // species 24: O2-
      species[24] =
        +(+4.259286700000000e+00 - Shift) - 7.242625200000000e+03 * invT +
        T * (1.123403600000000e-04 +
             T * (-1.713265166666666e-08 +
                  T * (1.838649450000000e-12 + T * (-7.711730400000001e-17))));
    }

    // species with midpoint at T=3654.18 kelvin
    if (T < 3654.18) {
      // species 22: CHO+
      species[22] =
        +(+2.876276800000000e+00 - Shift) + 9.913002200000000e+04 * invT +
        T * (2.474301000000000e-03 +
             T * (-7.695102000000001e-07 +
                  T * (1.278043800000000e-10 + T * (-8.704126200000000e-15))));
    } else {
      // species 22: CHO+
      species[22] =
        +(+6.915726500000000e+00 - Shift) + 9.612933300000000e+04 * invT +
        T * (8.315553500000000e-05 +
             T * (-6.158781000000000e-09 +
                  T * (2.271410725000000e-13 + T * (-3.290888200000000e-18))));
    }

    // species with midpoint at T=5430.9 kelvin
    if (T < 5430.9) {
      // species 23: H3O+
      species[23] =
        +(+2.688523200000000e+00 - Shift) + 7.089026800000000e+04 * invT +
        T * (2.722682700000000e-03 +
             T * (-5.685188666666667e-07 +
                  T * (6.208323250000000e-11 + T * (-2.753888000000000e-15))));
    } else {
      // species 23: H3O+
      species[23] =
        +(+8.950880300000000e+00 - Shift) + 6.448074900000000e+04 * invT +
        T * (1.264083400000000e-04 +
             T * (-8.198132333333333e-09 +
                  T * (2.719579500000000e-13 + T * (-3.618167400000001e-18))));
    }

    // species with midpoint at T=27300 kelvin
    if (T < 27300) {
      // species 25: E
      species[25] =
        +(+2.500000000000000e+00 - Shift) - 7.453750000000000e+02 * invT +
        T * (-4.075130400000000e-18 +
             T * (4.343289000000000e-22 +
                  T * (-1.816208325000000e-26 + T * (2.613249400000000e-31))));
    } else {
      // species 25: E
      species[25] =
        +(+2.500000000000000e+00 - Shift) - 7.453750000000000e+02 * invT;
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

// compute the S/R at the given temperature (Eq 21)
template <typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
speciesEntropy(R* species, const pele::physics::pack::identity_t<R> T)
{
  const R logT = log(T);

  if constexpr (pele::physics::pack::is_pack<R>) {
    namespace pk = pele::physics::pack;
    {
      const auto m0_0 = T < 700;
      // species 1: H2
      species[1] =
        +pk::select(m0_0, 2.642044380000000e+00, 3.781998810000000e+00) * logT +
        pk::select(m0_0, -5.122311020000000e-01, -5.605259100000000e+00) +
        T *
          (pk::select(m0_0, 5.495292740000000e-03, -1.018732590000000e-03) +
           T *
             (pk::select(m0_0, -6.358181700000000e-06, 6.211311650000000e-07) +
              T *
                (pk::select(
                   m0_0, 4.291639100000000e-09, -1.396706326666667e-10) +
                 T * (pk::select(
                       m0_0, -1.175069372500000e-12, 1.188859482500000e-14)))));
      // species 3: O2
      species[3] =
        +pk::select(m0_0, 3.744039210000000e+00, 2.820124080000000e+00) * logT +
        pk::select(m0_0, 3.821326460000000e+00, 7.949145520000000e+00) +
        T *
          (pk::select(m0_0, -2.797401470000000e-03, 2.482113570000000e-03) +
           T *
             (pk::select(m0_0, 4.900612790000000e-06, -7.560104700000000e-07) +
              T *
                (pk::select(
                   m0_0, -3.441988100000000e-09, 1.495187336666667e-10) +
                 T * (pk::select(
                       m0_0, 9.498281175000000e-13, -1.218264170000000e-14)))));
      // species 8: HO2
      species[8] =
        +pk::select(m0_0, 3.619942990000000e+00, 3.023918890000000e+00) * logT +
        pk::select(m0_0, 6.444114820000000e+00, 9.106999730000000e+00) +
        T *
          (pk::select(m0_0, 1.058057050000000e-03, 4.463909070000000e-03) +
           T *
             (pk::select(m0_0, 2.533394705000000e-06, -1.115732460000000e-06) +
              T *
                (pk::select(
                   m0_0, -2.112669206666667e-09, 2.042369330000000e-10) +
                 T * (pk::select(
                       m0_0, 6.039932025000000e-13, -1.660665592500000e-14)))));
      // species 11: CH4
      species[11] =
        +pk::select(m0_0, 5.239673350000000e+00, 5.053464050000001e-01) * logT +
        pk::select(m0_0, -4.976497480000000e+00, 1.617527750000000e+01) +
        T *
          (pk::select(m0_0, -1.468351230000000e-02, 1.236978450000000e-02) +
           T *
             (pk::select(m0_0, 2.648663555000000e-05, -2.499039610000000e-06) +
              T *
                (pk::select(
                   m0_0, -1.805562740000000e-08, 3.479758833333333e-10) +
                 T * (pk::select(
                       m0_0, 4.907964150000000e-12, -2.157243540000000e-14)))));
      // species 15: C
      species[15] =
        +pk::select(m0_0, 2.544951920000000e+00, 2.494725310000000e+00) * logT +
        pk::select(m0_0, 4.568742730000000e+00, 4.793142540000000e+00) +
        T *
          (pk::select(m0_0, -2.477252810000000e-04, 3.928394760000000e-05) +
           T *
             (pk::select(m0_0, 2.740091385000000e-07, -3.350074900000000e-08) +
              T *
                (pk::select(
                   m0_0, -1.828504166666667e-10, 1.239395646666667e-11) +
                 T * (pk::select(
                       m0_0, 5.102933275000000e-14, -1.268267212500000e-15)))));
      // species 20: CH2O
      species[20] =
        +pk::select(m0_0, 4.326212960000000e+00, 1.333356520000000e+00) * logT +
        pk::select(m0_0, 2.620289020000000e+00, 1.599161440000000e+01) +
        T *
          (pk::select(m0_0, -7.011518530000000e-03, 1.009051830000000e-02) +
           T *
             (pk::select(m0_0, 1.575884805000000e-05, -2.564762810000000e-06) +
              T *
                (pk::select(
                   m0_0, -1.121595460000000e-08, 4.180840233333333e-10) +
                 T * (pk::select(
                       m0_0, 3.086350575000000e-12, -2.990977725000000e-14)))));
    }
    {
      const auto m1_0 = T < 720;
      // species 4: O
      species[4] =
        +pk::select(m1_0, 3.147992010000000e+00, 2.625491430000000e+00) * logT +
        pk::select(m1_0, 2.134465490000000e+00, 4.483585190000000e+00) +
        T *
          (pk::select(m1_0, -3.111740650000000e-03, -2.089596440000000e-04) +
           T * (pk::select(m1_0, 3.090689485000000e-06, 6.695927300000000e-08) +
                T * (pk::select(
                       m1_0, -1.879362660000000e-09, -1.286252986666667e-11) +
                     T * (pk::select(
                           m1_0, 4.871650400000000e-13,
                           1.097296722500000e-15)))));
    }
    {
      const auto m2_0 = T < 770;
      // species 21: HCO
      species[21] =
        +pk::select(m2_0, 4.034839790000000e+00, 2.600493180000000e+00) * logT +
        pk::select(m2_0, 4.200087700000000e+00, 1.074509330000000e+01) +
        T *
          (pk::select(m2_0, -2.158368640000000e-03, 5.292782580000000e-03) +
           T *
             (pk::select(m2_0, 5.911693750000000e-06, -1.345921055000000e-06) +
              T *
                (pk::select(
                   m2_0, -3.948646866666666e-09, 2.404525993333334e-10) +
                 T * (pk::select(
                       m2_0, 1.001484885000000e-12, -1.858803522500000e-14)))));
    }
    {
      const auto m3_0 = T < 860;
      // species 2: H
      species[2] =
        +pk::select(m3_0, 2.499505440000000e+00, 2.500314930000000e+00) * logT +
        pk::select(m3_0, -4.445740180000000e-01, -4.483572280000000e-01) +
        T *
          (pk::select(m3_0, 2.991640460000000e-06, -7.734068280000000e-07) +
           T *
             (pk::select(m3_0, -2.963798795000000e-09, 3.196726730000000e-10) +
              T *
                (pk::select(
                   m3_0, 1.626033883333333e-12, -7.085059700000000e-14) +
                 T * (pk::select(
                       m3_0, -3.638483000000000e-16, 6.111979775000000e-18)))));
    }
    {
      const auto m4_0 = T < 960;
      // species 9: CO
      species[9] =
        +pk::select(m4_0, 3.757238910000000e+00, 2.792553810000000e+00) * logT +
        pk::select(m4_0, 2.799767990000000e+00, 7.414435600000000e+00) +
        T *
          (pk::select(m4_0, -2.144652410000000e-03, 1.874868860000000e-03) +
           T *
             (pk::select(m4_0, 2.710395025000000e-06, -4.298559630000000e-07) +
              T *
                (pk::select(
                   m4_0, -1.390086543333333e-09, 6.373335666666666e-11) +
                 T * (pk::select(
                       m4_0, 2.797528175000000e-13, -4.196382150000000e-15)))));
    }
    {
      const auto m5_0 = T < 970;
      // species 14: CH2(S)
      species[14] =
        +pk::select(m5_0, 4.181854340000000e+00, 2.759342990000000e+00) * logT +
        pk::select(m5_0, -7.030026020000000e-01, 6.116463830000000e+00) +
        T *
          (pk::select(m5_0, -2.211343140000000e-03, 3.654683070000000e-03) +
           T *
             (pk::select(m5_0, 3.857637705000000e-06, -6.779495700000000e-07) +
              T *
                (pk::select(
                   m5_0, -1.986501270000000e-09, 9.166013699999999e-11) +
                 T * (pk::select(
                       m5_0, 3.957865700000000e-13, -5.919886800000000e-15)))));
    }
    {
      const auto m6_0 = T < 1050;
      // species 0: N2
      species[0] =
        +pk::select(m6_0, 3.731006820000000e+00, 2.811660730000000e+00) * logT +
        pk::select(m6_0, 2.168211980000000e+00, 6.648380500000000e+00) +
        T *
          (pk::select(m6_0, -1.831597300000000e-03, 1.670673530000000e-03) +
           T *
             (pk::select(m6_0, 2.161623310000000e-06, -3.399987140000000e-07) +
              T *
                (pk::select(
                   m6_0, -1.014593836666667e-09, 4.429379300000000e-11) +
                 T * (pk::select(
                       m6_0, 1.865178905000000e-13, -2.569186050000000e-15)))));
    }
    {
      const auto m7_0 = T < 1060;
      // species 12: CH3
      species[12] =
        +pk::select(m7_0, 3.478293100000000e+00, 2.788051040000000e+00) * logT +
        pk::select(m7_0, 2.408759560000000e+00, 5.778998180000000e+00) +
        T *
          (pk::select(m7_0, 3.547647730000000e-03, 6.152334770000000e-03) +
           T *
             (pk::select(m7_0, 7.370422000000000e-07, -1.105896745000000e-06) +
              T *
                (pk::select(
                   m7_0, -6.479198500000000e-10, 1.248008826666667e-10) +
                 T * (pk::select(
                       m7_0, 1.304803080000000e-13, -6.203783725000000e-15)))));
    }
    {
      const auto m8_0 = T < 1360;
      // species 19: CH2OH
      species[19] =
        +pk::select(m8_0, 2.348215790000000e+00, 5.045349500000000e+00) * logT +
        pk::select(m8_0, 1.226619770000000e+01, -1.575240730000000e+00) +
        T * (pk::select(m8_0, 1.396001680000000e-02, 6.027270590000000e-03) +
             T * (pk::select(
                    m8_0, -5.431610300000000e-06, -1.056934105000000e-06) +
                  T * (pk::select(
                         m8_0, 1.541661386666667e-09, 1.120286350000000e-10) +
                       T * (pk::select(
                             m8_0, -2.021247905000000e-13,
                             -5.024687050000000e-15)))));
    }
    {
      const auto m9_0 = T < 1420;
      // species 5: H2O
      species[5] =
        +pk::select(m9_0, 4.060611720000000e+00, 2.667770750000000e+00) * logT +
        pk::select(m9_0, -2.961504810000000e-01, 6.911911310000000e+00) +
        T *
          (pk::select(m9_0, -8.658071890000000e-04, 3.057688490000000e-03) +
           T *
             (pk::select(m9_0, 1.622047640000000e-06, -4.502212055000000e-07) +
              T *
                (pk::select(
                   m9_0, -6.008102633333333e-10, 4.778718400000000e-11) +
                 T * (pk::select(
                       m9_0, 8.312082325000000e-14, -2.521445425000000e-15)))));
    }
    {
      const auto m10_0 = T < 1450;
      // species 10: CO2
      species[10] =
        +pk::select(m10_0, 2.316843470000000e+00, 4.708764680000000e+00) *
          logT +
        pk::select(m10_0, 1.007862340000000e+01, -2.349764520000000e+00) +
        T * (pk::select(m10_0, 9.227550360000000e-03, 2.629147040000000e-03) +
             T * (pk::select(
                    m10_0, -3.878270465000000e-06, -4.653032310000000e-07) +
                  T * (pk::select(
                         m10_0, 1.094084533333333e-09, 4.796430666666667e-11) +
                       T * (pk::select(
                             m10_0, -1.371806205000000e-13,
                             -1.906453535000000e-15)))));
    }
    {
      const auto m11_0 = T < 1590;
      // species 16: CH
      species[16] =
        +pk::select(m11_0, 3.772643320000000e+00, 2.279901280000000e+00) *
          logT +
        pk::select(m11_0, 8.794079040000000e-01, 8.773260609999999e+00) +
        T * (pk::select(m11_0, -1.585473500000000e-03, 2.169852380000000e-03) +
             T * (pk::select(
                    m11_0, 1.417561190000000e-06, -3.538189425000000e-07) +
                  T * (pk::select(
                         m11_0, -4.538201933333334e-10, 4.132449800000000e-11) +
                       T * (pk::select(
                             m11_0, 5.599883300000000e-14,
                             -2.390871287500000e-15)))));
    }
    {
      const auto m12_0 = T < 1700;
      // species 6: OH
      species[6] =
        +pk::select(m12_0, 3.913546310000000e+00, 2.498673690000000e+00) *
          logT +
        pk::select(m12_0, 2.054747190000000e-01, 7.782188620000000e+00) +
        T * (pk::select(m12_0, -1.662759260000000e-03, 1.666352790000000e-03) +
             T * (pk::select(
                    m12_0, 1.154600145000000e-06, -3.141257580000000e-07) +
                  T * (pk::select(
                         m12_0, -3.411983600000000e-10, 4.278226866666667e-11) +
                       T * (pk::select(
                             m12_0, 3.970740725000000e-14,
                             -2.643397350000000e-15)))));
    }
    {
      const auto m13_0 = T < 1740;
      // species 18: CH3O
      species[18] =
        +pk::select(m13_0, 8.896609850000000e-01, 5.722380620000000e+00) *
          logT +
        pk::select(m13_0, 1.850011340000000e+01, -7.491736770000000e+00) +
        T * (pk::select(m13_0, 1.701197670000000e-02, 5.902276370000000e-03) +
             T * (pk::select(
                    m13_0, -5.690367550000000e-06, -9.017036000000000e-07) +
                  T * (pk::select(
                         m13_0, 1.294269760000000e-09, 7.111166966666667e-11) +
                       T * (pk::select(
                             m13_0, -1.332103697500000e-13,
                             -1.404541022500000e-15)))));
    }
    {
      const auto m14_0 = T < 1800;
      // species 7: H2O2
      species[7] =
        +pk::select(m14_0, 3.347742240000000e+00, 4.768696390000000e+00) *
          logT +
        pk::select(m14_0, 7.178688510000000e+00, -5.118117770000000e-01) +
        T * (pk::select(m14_0, 7.050054370000000e-03, 3.892378480000000e-03) +
             T * (pk::select(
                    m14_0, -1.922610030000000e-06, -6.069117450000000e-07) +
                  T * (pk::select(
                         m14_0, 3.890688700000000e-10, 6.420509500000000e-11) +
                       T * (pk::select(
                             m14_0, -3.690452625000000e-14,
                             -3.064549750000000e-15)))));
      // species 13: CH2
      species[13] =
        +pk::select(m14_0, 3.764894600000000e+00, 2.812729720000000e+00) *
          logT +
        pk::select(m14_0, 1.489531530000000e+00, 6.642846520000000e+00) +
        T * (pk::select(m14_0, 1.438391910000000e-03, 3.554313880000000e-03) +
             T * (pk::select(
                    m14_0, 2.377915385000000e-07, -6.438426150000000e-07) +
                  T * (pk::select(
                         m14_0, -1.439295303333333e-10, 7.375791466666666e-11) +
                       T * (pk::select(
                             m14_0, 1.895732185000000e-14,
                             -3.718453675000000e-15)))));
      // species 17: CH3OH
      species[17] =
        +pk::select(m14_0, 8.473304790000000e-01, 2.717015300000000e+00) *
          logT +
        pk::select(m14_0, 1.959332970000000e+01, 9.474205400000001e+00) +
        T * (pk::select(m14_0, 1.630869040000000e-02, 1.215383530000000e-02) +
             T * (pk::select(
                    m14_0, -4.241724805000000e-06, -2.510535155000000e-06) +
                  T * (pk::select(
                         m14_0, 7.643478033333333e-10, 3.368935666666667e-10) +
                       T * (pk::select(
                             m14_0, -6.498800325000000e-14,
                             -2.046152057500000e-14)))));
    }
    {
      const auto m15_0 = T < 2008.71;
      // species 24: O2-
      species[24] =
        +pk::select(m15_0, 3.102171800000000e+00, 4.259286700000000e+00) *
          logT +
        pk::select(m15_0, 6.760902000000000e+00, 4.759969700000000e-01) +
        T * (pk::select(m15_0, 2.798087500000000e-03, 2.246807200000000e-04) +
             T * (pk::select(
                    m15_0, -1.132556300000000e-06, -2.569897750000000e-08) +
                  T * (pk::select(
                         m15_0, 2.897217233333333e-10, 2.451532600000000e-12) +
                       T * (pk::select(
                             m15_0, -3.180471000000000e-14,
                             -9.639663000000000e-17)))));
    }
    {
      const auto m16_0 = T < 3654.18;
      // species 22: CHO+
      species[22] =
        +pk::select(m16_0, 2.876276800000000e+00, 6.915726500000000e+00) *
          logT +
        pk::select(m16_0, 6.502026600000000e+00, -1.808951000000000e+01) +
        T * (pk::select(m16_0, 4.948602000000000e-03, 1.663110700000000e-04) +
             T * (pk::select(
                    m16_0, -1.154265300000000e-06, -9.238171500000000e-09) +
                  T * (pk::select(
                         m16_0, 1.704058400000000e-10, 3.028547633333333e-13) +
                       T * (pk::select(
                             m16_0, -1.088015775000000e-14,
                             -4.113610250000000e-18)))));
    }
    {
      const auto m17_0 = T < 5430.9;
      // species 23: H3O+
      species[23] =
        +pk::select(m17_0, 2.688523200000000e+00, 8.950880300000000e+00) *
          logT +
        pk::select(m17_0, 6.360821700000000e+00, -3.387331900000000e+01) +
        T * (pk::select(m17_0, 5.445365400000000e-03, 2.528166800000000e-04) +
             T * (pk::select(
                    m17_0, -8.527783000000000e-07, -1.229719850000000e-08) +
                  T * (pk::select(
                         m17_0, 8.277764333333333e-11, 3.626106000000000e-13) +
                       T * (pk::select(
                             m17_0, -3.442360000000000e-15,
                             -4.522709250000000e-18)))));
    }
    {
      const auto m18_0 = T < 27300;
      // species 25: E
      species[25] =
        +2.500000000000000e+00 * logT - 1.173397500000000e+01 +
        T *
          (pk::select(m18_0, -8.150260800000000e-18, 0.000000000000000e+00) +
           T *
             (pk::select(m18_0, 6.514933500000000e-22, 0.000000000000000e+00) +
              T *
                (pk::select(
                   m18_0, -2.421611100000000e-26, 0.000000000000000e+00) +
                 T * (pk::select(
                       m18_0, 3.266561750000000e-31, 0.000000000000000e+00)))));
    }
  } else {

    // species with midpoint at T=700 kelvin
    if (T < 700) {
      // species 1: H2
      species[1] =
        +2.642044380000000e+00 * logT - 5.122311020000000e-01 +
        T * (5.495292740000000e-03 +
             T * (-6.358181700000000e-06 +
                  T * (4.291639100000000e-09 + T * (-1.175069372500000e-12))));
      // species 3: O2
      species[3] =
        +3.744039210000000e+00 * logT + 3.821326460000000e+00 +
        T * (-2.797401470000000e-03 +
             T * (4.900612790000000e-06 +
                  T * (-3.441988100000000e-09 + T * (9.498281175000000e-13))));
      // species 8: HO2
      species[8] =
        +3.619942990000000e+00 * logT + 6.444114820000000e+00 +
        T * (1.058057050000000e-03 +
             T * (2.533394705000000e-06 +
                  T * (-2.112669206666667e-09 + T * (6.039932025000000e-13))));
      // species 11: CH4
      species[11] =
        +5.239673350000000e+00 * logT - 4.976497480000000e+00 +
        T * (-1.468351230000000e-02 +
             T * (2.648663555000000e-05 +
                  T * (-1.805562740000000e-08 + T * (4.907964150000000e-12))));
      // species 15: C
      species[15] =
        +2.544951920000000e+00 * logT + 4.568742730000000e+00 +
        T * (-2.477252810000000e-04 +
             T * (2.740091385000000e-07 +
                  T * (-1.828504166666667e-10 + T * (5.102933275000000e-14))));
      // species 20: CH2O
      species[20] =
        +4.326212960000000e+00 * logT + 2.620289020000000e+00 +
        T * (-7.011518530000000e-03 +
             T * (1.575884805000000e-05 +
                  T * (-1.121595460000000e-08 + T * (3.086350575000000e-12))));
    } else {
      // species 1: H2
      species[1] =
        +3.781998810000000e+00 * logT - 5.605259100000000e+00 +
        T * (-1.018732590000000e-03 +
             T * (6.211311650000000e-07 +
                  T * (-1.396706326666667e-10 + T * (1.188859482500000e-14))));
      // species 3: O2
      species[3] =
        +2.820124080000000e+00 * logT + 7.949145520000000e+00 +
        T * (2.482113570000000e-03 +
             T * (-7.560104700000000e-07 +
                  T * (1.495187336666667e-10 + T * (-1.218264170000000e-14))));
      // species 8: HO2
      species[8] =
        +3.023918890000000e+00 * logT + 9.106999730000000e+00 +
        T * (4.463909070000000e-03 +
             T * (-1.115732460000000e-06 +
                  T * (2.042369330000000e-10 + T * (-1.660665592500000e-14))));
      // species 11: CH4
      species[11] =
        +5.053464050000001e-01 * logT + 1.617527750000000e+01 +
        T * (1.236978450000000e-02 +
             T * (-2.499039610000000e-06 +
                  T * (3.479758833333333e-10 + T * (-2.157243540000000e-14))));
      // species 15: C
      species[15] =
        +2.494725310000000e+00 * logT + 4.793142540000000e+00 +
        T * (3.928394760000000e-05 +
             T * (-3.350074900000000e-08 +
                  T * (1.239395646666667e-11 + T * (-1.268267212500000e-15))));
      // species 20: CH2O
      species[20] =
        +1.333356520000000e+00 * logT + 1.599161440000000e+01 +
        T * (1.009051830000000e-02 +
             T * (-2.564762810000000e-06 +
                  T * (4.180840233333333e-10 + T * (-2.990977725000000e-14))));
    }

    // species with midpoint at T=720 kelvin
    if (T < 720) {
      // species 4: O
      species[4] =
        +3.147992010000000e+00 * logT + 2.134465490000000e+00 +
        T * (-3.111740650000000e-03 +
             T * (3.090689485000000e-06 +
                  T * (-1.879362660000000e-09 + T * (4.871650400000000e-13))));
    } else {
      // species 4: O
      species[4] =
        +2.625491430000000e+00 * logT + 4.483585190000000e+00 +
        T * (-2.089596440000000e-04 +
             T * (6.695927300000000e-08 +
                  T * (-1.286252986666667e-11 + T * (1.097296722500000e-15))));
    }

    // species with midpoint at T=770 kelvin
    if (T < 770) {
      // species 21: HCO
      species[21] =
        +4.034839790000000e+00 * logT + 4.200087700000000e+00 +
        T * (-2.158368640000000e-03 +
             T * (5.911693750000000e-06 +
                  T * (-3.948646866666666e-09 + T * (1.001484885000000e-12))));
    } else {
      // species 21: HCO
      species[21] =
        +2.600493180000000e+00 * logT + 1.074509330000000e+01 +
        T * (5.292782580000000e-03 +
             T * (-1.345921055000000e-06 +
                  T * (2.404525993333334e-10 + T * (-1.858803522500000e-14))));
    }

    // species with midpoint at T=860 kelvin
    if (T < 860) {
      // species 2: H
      species[2] =
        +2.499505440000000e+00 * logT - 4.445740180000000e-01 +
        T * (2.991640460000000e-06 +
             T * (-2.963798795000000e-09 +
                  T * (1.626033883333333e-12 + T * (-3.638483000000000e-16))));
    } else {
      // species 2: H
      species[2] =
        +2.500314930000000e+00 * logT - 4.483572280000000e-01 +
        T * (-7.734068280000000e-07 +
             T * (3.196726730000000e-10 +
                  T * (-7.085059700000000e-14 + T * (6.111979775000000e-18))));
    }

    // species with midpoint at T=960 kelvin
    if (T < 960) {
      // species 9: CO
      species[9] =
        +3.757238910000000e+00 * logT + 2.799767990000000e+00 +
        T * (-2.144652410000000e-03 +
             T * (2.710395025000000e-06 +
                  T * (-1.390086543333333e-09 + T * (2.797528175000000e-13))));
    } else {
      // species 9: CO
      species[9] =
        +2.792553810000000e+00 * logT + 7.414435600000000e+00 +
        T * (1.874868860000000e-03 +
             T * (-4.298559630000000e-07 +
                  T * (6.373335666666666e-11 + T * (-4.196382150000000e-15))));
    }

    // species with midpoint at T=970 kelvin
    if (T < 970) {
      // species 14: CH2(S)
      species[14] =
        +4.181854340000000e+00 * logT - 7.030026020000000e-01 +
        T * (-2.211343140000000e-03 +
             T * (3.857637705000000e-06 +
                  T * (-1.986501270000000e-09 + T * (3.957865700000000e-13))));
    } else {
      // species 14: CH2(S)
      species[14] =
        +2.759342990000000e+00 * logT + 6.116463830000000e+00 +
        T * (3.654683070000000e-03 +
             T * (-6.779495700000000e-07 +
                  T * (9.166013699999999e-11 + T * (-5.919886800000000e-15))));
    }

    // species with midpoint at T=1050 kelvin
    if (T < 1050) {
      // species 0: N2
      species[0] =
        +3.731006820000000e+00 * logT + 2.168211980000000e+00 +
        T * (-1.831597300000000e-03 +
             T * (2.161623310000000e-06 +
                  T * (-1.014593836666667e-09 + T * (1.865178905000000e-13))));
    } else {
      // species 0: N2
      species[0] =
        +2.811660730000000e+00 * logT + 6.648380500000000e+00 +
        T * (1.670673530000000e-03 +
             T * (-3.399987140000000e-07 +
                  T * (4.429379300000000e-11 + T * (-2.569186050000000e-15))));
    }

    // species with midpoint at T=1060 kelvin
    if (T < 1060) {
      // species 12: CH3
      species[12] =
        +3.478293100000000e+00 * logT + 2.408759560000000e+00 +
        T * (3.547647730000000e-03 +
             T * (7.370422000000000e-07 +
                  T * (-6.479198500000000e-10 + T * (1.304803080000000e-13))));
    } else {
      // species 12: CH3
      species[12] =
        +2.788051040000000e+00 * logT + 5.778998180000000e+00 +
        T * (6.152334770000000e-03 +
             T * (-1.105896745000000e-06 +
                  T * (1.248008826666667e-10 + T * (-6.203783725000000e-15))));
    }

    // species with midpoint at T=1360 kelvin
    if (T < 1360) {
      // species 19: CH2OH
      species[19] =
        +2.348215790000000e+00 * logT + 1.226619770000000e+01 +
        T * (1.396001680000000e-02 +
             T * (-5.431610300000000e-06 +
                  T * (1.541661386666667e-09 + T * (-2.021247905000000e-13))));
    } else {
      // species 19: CH2OH
      species[19] =
        +5.045349500000000e+00 * logT - 1.575240730000000e+00 +
        T * (6.027270590000000e-03 +
             T * (-1.056934105000000e-06 +
                  T * (1.120286350000000e-10 + T * (-5.024687050000000e-15))));
    }

    // species with midpoint at T=1420 kelvin
    if (T < 1420) {
      // species 5: H2O
      species[5] =
        +4.060611720000000e+00 * logT - 2.961504810000000e-01 +
        T * (-8.658071890000000e-04 +
             T * (1.622047640000000e-06 +
                  T * (-6.008102633333333e-10 + T * (8.312082325000000e-14))));
    } else {
      // species 5: H2O
      species[5] =
        +2.667770750000000e+00 * logT + 6.911911310000000e+00 +
        T * (3.057688490000000e-03 +
             T * (-4.502212055000000e-07 +
                  T * (4.778718400000000e-11 + T * (-2.521445425000000e-15))));
    }

    // species with midpoint at T=1450 kelvin
    if (T < 1450) {
      // species 10: CO2
      species[10] =
        +2.316843470000000e+00 * logT + 1.007862340000000e+01 +
        T * (9.227550360000000e-03 +
             T * (-3.878270465000000e-06 +
                  T * (1.094084533333333e-09 + T * (-1.371806205000000e-13))));
    } else {
      // species 10: CO2
      species[10] =
        +4.708764680000000e+00 * logT - 2.349764520000000e+00 +
        T * (2.629147040000000e-03 +
             T * (-4.653032310000000e-07 +
                  T * (4.796430666666667e-11 + T * (-1.906453535000000e-15))));
    }

    // species with midpoint at T=1590 kelvin
    if (T < 1590) {
      // species 16: CH
      species[16] =
        +3.772643320000000e+00 * logT + 8.794079040000000e-01 +
        T * (-1.585473500000000e-03 +
             T * (1.417561190000000e-06 +
                  T * (-4.538201933333334e-10 + T * (5.599883300000000e-14))));
    } else {
      // species 16: CH
      species[16] =
        +2.279901280000000e+00 * logT + 8.773260609999999e+00 +
        T * (2.169852380000000e-03 +
             T * (-3.538189425000000e-07 +
                  T * (4.132449800000000e-11 + T * (-2.390871287500000e-15))));
    }

    // species with midpoint at T=1700 kelvin
    if (T < 1700) {
      // species 6: OH
      species[6] =
        +3.913546310000000e+00 * logT + 2.054747190000000e-01 +
        T * (-1.662759260000000e-03 +
             T * (1.154600145000000e-06 +
                  T * (-3.411983600000000e-10 + T * (3.970740725000000e-14))));
    } else {
      // species 6: OH
      species[6] =
        +2.498673690000000e+00 * logT + 7.782188620000000e+00 +
        T * (1.666352790000000e-03 +
             T * (-3.141257580000000e-07 +
                  T * (4.278226866666667e-11 + T * (-2.643397350000000e-15))));
    }

    // species with midpoint at T=1740 kelvin
    if (T < 1740) {
      // species 18: CH3O
      species[18] =
        +8.896609850000000e-01 * logT + 1.850011340000000e+01 +
        T * (1.701197670000000e-02 +
             T * (-5.690367550000000e-06 +
                  T * (1.294269760000000e-09 + T * (-1.332103697500000e-13))));
    } else {
      // species 18: CH3O
      species[18] =
        +5.722380620000000e+00 * logT - 7.491736770000000e+00 +
        T * (5.902276370000000e-03 +
             T * (-9.017036000000000e-07 +
                  T * (7.111166966666667e-11 + T * (-1.404541022500000e-15))));
    }

    // species with midpoint at T=1800 kelvin
    if (T < 1800) {
      // species 7: H2O2
      species[7] =
        +3.347742240000000e+00 * logT + 7.178688510000000e+00 +
        T * (7.050054370000000e-03 +
             T * (-1.922610030000000e-06 +
                  T * (3.890688700000000e-10 + T * (-3.690452625000000e-14))));
      // species 13: CH2
      species[13] =
        +3.764894600000000e+00 * logT + 1.489531530000000e+00 +
        T * (1.438391910000000e-03 +
             T * (2.377915385000000e-07 +
                  T * (-1.439295303333333e-10 + T * (1.895732185000000e-14))));
      // species 17: CH3OH
      species[17] =
        +8.473304790000000e-01 * logT + 1.959332970000000e+01 +
        T * (1.630869040000000e-02 +
             T * (-4.241724805000000e-06 +
                  T * (7.643478033333333e-10 + T * (-6.498800325000000e-14))));
    } else {
      // species 7: H2O2
      species[7] =
        +4.768696390000000e+00 * logT - 5.118117770000000e-01 +
        T * (3.892378480000000e-03 +
             T * (-6.069117450000000e-07 +
                  T * (6.420509500000000e-11 + T * (-3.064549750000000e-15))));
      // species 13: CH2
      species[13] =
        +2.812729720000000e+00 * logT + 6.642846520000000e+00 +
        T * (3.554313880000000e-03 +
             T * (-6.438426150000000e-07 +
                  T * (7.375791466666666e-11 + T * (-3.718453675000000e-15))));
      // species 17: CH3OH
      species[17] =
        +2.717015300000000e+00 * logT + 9.474205400000001e+00 +
        T * (1.215383530000000e-02 +
             T * (-2.510535155000000e-06 +
                  T * (3.368935666666667e-10 + T * (-2.046152057500000e-14))));
    }

    // species with midpoint at T=2008.71 kelvin
    if (T < 2008.71) {
      // species 24: O2-
      species[24] =
        +3.102171800000000e+00 * logT + 6.760902000000000e+00 +
        T * (2.798087500000000e-03 +
             T * (-1.132556300000000e-06 +
                  T * (2.897217233333333e-10 + T * (-3.180471000000000e-14))));
    } else {
      // species 24: O2-
      species[24] =
        +4.259286700000000e+00 * logT + 4.759969700000000e-01 +
        T * (2.246807200000000e-04 +
             T * (-2.569897750000000e-08 +
                  T * (2.451532600000000e-12 + T * (-9.639663000000000e-17))));
    }

    // species with midpoint at T=3654.18 kelvin
    if (T < 3654.18) {
      // species 22: CHO+
      species[22] =
        +2.876276800000000e+00 * logT + 6.502026600000000e+00 +
        T * (4.948602000000000e-03 +
             T * (-1.154265300000000e-06 +
                  T * (1.704058400000000e-10 + T * (-1.088015775000000e-14))));
    } else {
      // species 22: CHO+
      species[22] =
        +6.915726500000000e+00 * logT - 1.808951000000000e+01 +
        T * (1.663110700000000e-04 +
             T * (-9.238171500000000e-09 +
                  T * (3.028547633333333e-13 + T * (-4.113610250000000e-18))));
    }

    // species with midpoint at T=5430.9 kelvin
    if (T < 5430.9) {
      // species 23: H3O+
      species[23] =
        +2.688523200000000e+00 * logT + 6.360821700000000e+00 +
        T * (5.445365400000000e-03 +
             T * (-8.527783000000000e-07 +
                  T * (8.277764333333333e-11 + T * (-3.442360000000000e-15))));
    } else {
      // species 23: H3O+
      species[23] =
        +8.950880300000000e+00 * logT - 3.387331900000000e+01 +
        T * (2.528166800000000e-04 +
             T * (-1.229719850000000e-08 +
                  T * (3.626106000000000e-13 + T * (-4.522709250000000e-18))));
    }

    // species with midpoint at T=27300 kelvin
    if (T < 27300) {
      // species 25: E
      species[25] =
        +2.500000000000000e+00 * logT - 1.173397500000000e+01 +
        T * (-8.150260800000000e-18 +
             T * (6.514933500000000e-22 +
                  T * (-2.421611100000000e-26 + T * (3.266561750000000e-31))));
    } else {
      // species 25: E
      species[25] = +2.500000000000000e+00 * logT - 1.173397500000000e+01;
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
      const auto m0_0 = T < 700;
      // species 1: H2
      species[1] =
        +pk::select(m0_0, 5.495292740000000e-03, -1.018732590000000e-03) +
        T * (pk::select(m0_0, -2.543272680000000e-05, 2.484524660000000e-06) +
             T * (pk::select(
                    m0_0, 3.862475190000000e-08, -1.257035694000000e-09) +
                  T * (pk::select(
                        m0_0, -1.880110996000000e-11, 1.902175172000000e-13))));
      // species 3: O2
      species[3] =
        +pk::select(m0_0, -2.797401470000000e-03, 2.482113570000000e-03) +
        T * (pk::select(m0_0, 1.960245116000000e-05, -3.024041880000000e-06) +
             T * (pk::select(
                    m0_0, -3.097789290000000e-08, 1.345668603000000e-09) +
                  T * (pk::select(
                        m0_0, 1.519724988000000e-11, -1.949222672000000e-13))));
      // species 8: HO2
      species[8] =
        +pk::select(m0_0, 1.058057050000000e-03, 4.463909070000000e-03) +
        T * (pk::select(m0_0, 1.013357882000000e-05, -4.462929840000000e-06) +
             T * (pk::select(
                    m0_0, -1.901402286000000e-08, 1.838132397000000e-09) +
                  T * (pk::select(
                        m0_0, 9.663891240000000e-12, -2.657064948000000e-13))));
      // species 11: CH4
      species[11] =
        +pk::select(m0_0, -1.468351230000000e-02, 1.236978450000000e-02) +
        T * (pk::select(m0_0, 1.059465422000000e-04, -9.996158440000000e-06) +
             T * (pk::select(
                    m0_0, -1.625006466000000e-07, 3.131782950000000e-09) +
                  T * (pk::select(
                        m0_0, 7.852742640000000e-11, -3.451589664000000e-13))));
      // species 15: C
      species[15] =
        +pk::select(m0_0, -2.477252810000000e-04, 3.928394760000000e-05) +
        T * (pk::select(m0_0, 1.096036554000000e-06, -1.340029960000000e-07) +
             T * (pk::select(
                    m0_0, -1.645653750000000e-09, 1.115456082000000e-10) +
                  T * (pk::select(
                        m0_0, 8.164693240000000e-13, -2.029227540000000e-14))));
      // species 20: CH2O
      species[20] =
        +pk::select(m0_0, -7.011518530000000e-03, 1.009051830000000e-02) +
        T * (pk::select(m0_0, 6.303539220000000e-05, -1.025905124000000e-05) +
             T * (pk::select(
                    m0_0, -1.009435914000000e-07, 3.762756210000000e-09) +
                  T * (pk::select(
                        m0_0, 4.938160920000000e-11, -4.785564360000000e-13))));
    }
    {
      const auto m1_0 = T < 720;
      // species 4: O
      species[4] =
        +pk::select(m1_0, -3.111740650000000e-03, -2.089596440000000e-04) +
        T * (pk::select(m1_0, 1.236275794000000e-05, 2.678370920000000e-07) +
             T * (pk::select(
                    m1_0, -1.691426394000000e-08, -1.157627688000000e-10) +
                  T * (pk::select(
                        m1_0, 7.794640640000000e-12, 1.755674756000000e-14))));
    }
    {
      const auto m2_0 = T < 770;
      // species 21: HCO
      species[21] =
        +pk::select(m2_0, -2.158368640000000e-03, 5.292782580000000e-03) +
        T * (pk::select(m2_0, 2.364677500000000e-05, -5.383684220000000e-06) +
             T * (pk::select(
                    m2_0, -3.553782180000000e-08, 2.164073394000000e-09) +
                  T * (pk::select(
                        m2_0, 1.602375816000000e-11, -2.974085636000000e-13))));
    }
    {
      const auto m3_0 = T < 860;
      // species 2: H
      species[2] =
        +pk::select(m3_0, 2.991640460000000e-06, -7.734068280000000e-07) +
        T * (pk::select(m3_0, -1.185519518000000e-08, 1.278690692000000e-09) +
             T * (pk::select(
                    m3_0, 1.463430495000000e-11, -6.376553729999999e-13) +
                  T * (pk::select(
                        m3_0, -5.821572800000000e-15, 9.779167640000000e-17))));
    }
    {
      const auto m4_0 = T < 960;
      // species 9: CO
      species[9] =
        +pk::select(m4_0, -2.144652410000000e-03, 1.874868860000000e-03) +
        T * (pk::select(m4_0, 1.084158010000000e-05, -1.719423852000000e-06) +
             T * (pk::select(
                    m4_0, -1.251077889000000e-08, 5.736002100000000e-10) +
                  T * (pk::select(
                        m4_0, 4.476045080000000e-12, -6.714211440000000e-14))));
    }
    {
      const auto m5_0 = T < 970;
      // species 14: CH2(S)
      species[14] =
        +pk::select(m5_0, -2.211343140000000e-03, 3.654683070000000e-03) +
        T * (pk::select(m5_0, 1.543055082000000e-05, -2.711798280000000e-06) +
             T * (pk::select(
                    m5_0, -1.787851143000000e-08, 8.249412330000000e-10) +
                  T * (pk::select(
                        m5_0, 6.332585120000000e-12, -9.471818880000000e-14))));
    }
    {
      const auto m6_0 = T < 1050;
      // species 0: N2
      species[0] =
        +pk::select(m6_0, -1.831597300000000e-03, 1.670673530000000e-03) +
        T * (pk::select(m6_0, 8.646493239999999e-06, -1.359994856000000e-06) +
             T * (pk::select(
                    m6_0, -9.131344529999999e-09, 3.986441370000000e-10) +
                  T * (pk::select(
                        m6_0, 2.984286248000000e-12, -4.110697680000000e-14))));
    }
    {
      const auto m7_0 = T < 1060;
      // species 12: CH3
      species[12] =
        +pk::select(m7_0, 3.547647730000000e-03, 6.152334770000000e-03) +
        T * (pk::select(m7_0, 2.948168800000000e-06, -4.423586980000000e-06) +
             T * (pk::select(
                    m7_0, -5.831278650000001e-09, 1.123207944000000e-09) +
                  T * (pk::select(
                        m7_0, 2.087684928000000e-12, -9.926053960000000e-14))));
    }
    {
      const auto m8_0 = T < 1360;
      // species 19: CH2OH
      species[19] =
        +pk::select(m8_0, 1.396001680000000e-02, 6.027270590000000e-03) +
        T *
          (pk::select(m8_0, -2.172644120000000e-05, -4.227736420000000e-06) +
           T * (pk::select(m8_0, 1.387495248000000e-08, 1.008257715000000e-09) +
                T * (pk::select(
                      m8_0, -3.233996648000000e-12, -8.039499280000000e-14))));
    }
    {
      const auto m9_0 = T < 1420;
      // species 5: H2O
      species[5] =
        +pk::select(m9_0, -8.658071890000000e-04, 3.057688490000000e-03) +
        T * (pk::select(m9_0, 6.488190560000000e-06, -1.800884822000000e-06) +
             T * (pk::select(
                    m9_0, -5.407292369999999e-09, 4.300846560000000e-10) +
                  T * (pk::select(
                        m9_0, 1.329933172000000e-12, -4.034312680000000e-14))));
    }
    {
      const auto m10_0 = T < 1450;
      // species 10: CO2
      species[10] =
        +pk::select(m10_0, 9.227550360000000e-03, 2.629147040000000e-03) +
        T *
          (pk::select(m10_0, -1.551308186000000e-05, -1.861212924000000e-06) +
           T *
             (pk::select(m10_0, 9.846760799999999e-09, 4.316787600000001e-10) +
              T * (pk::select(
                    m10_0, -2.194889928000000e-12, -3.050325656000000e-14))));
    }
    {
      const auto m11_0 = T < 1590;
      // species 16: CH
      species[16] =
        +pk::select(m11_0, -1.585473500000000e-03, 2.169852380000000e-03) +
        T *
          (pk::select(m11_0, 5.670244760000000e-06, -1.415275770000000e-06) +
           T *
             (pk::select(m11_0, -4.084381740000001e-09, 3.719204820000000e-10) +
              T * (pk::select(
                    m11_0, 8.959813280000000e-13, -3.825394060000000e-14))));
    }
    {
      const auto m12_0 = T < 1700;
      // species 6: OH
      species[6] =
        +pk::select(m12_0, -1.662759260000000e-03, 1.666352790000000e-03) +
        T *
          (pk::select(m12_0, 4.618400580000000e-06, -1.256503032000000e-06) +
           T *
             (pk::select(m12_0, -3.070785240000000e-09, 3.850404180000000e-10) +
              T * (pk::select(
                    m12_0, 6.353185160000000e-13, -4.229435760000000e-14))));
    }
    {
      const auto m13_0 = T < 1740;
      // species 18: CH3O
      species[18] =
        +pk::select(m13_0, 1.701197670000000e-02, 5.902276370000000e-03) +
        T *
          (pk::select(m13_0, -2.276147020000000e-05, -3.606814400000000e-06) +
           T *
             (pk::select(m13_0, 1.164842784000000e-08, 6.400050270000000e-10) +
              T * (pk::select(
                    m13_0, -2.131365916000000e-12, -2.247265636000000e-14))));
    }
    {
      const auto m14_0 = T < 1800;
      // species 7: H2O2
      species[7] =
        +pk::select(m14_0, 7.050054370000000e-03, 3.892378480000000e-03) +
        T *
          (pk::select(m14_0, -7.690440120000001e-06, -2.427646980000000e-06) +
           T *
             (pk::select(m14_0, 3.501619830000000e-09, 5.778458550000000e-10) +
              T * (pk::select(
                    m14_0, -5.904724200000000e-13, -4.903279600000000e-14))));
      // species 13: CH2
      species[13] =
        +pk::select(m14_0, 1.438391910000000e-03, 3.554313880000000e-03) +
        T *
          (pk::select(m14_0, 9.511661540000000e-07, -2.575370460000000e-06) +
           T *
             (pk::select(m14_0, -1.295365773000000e-09, 6.638212320000000e-10) +
              T * (pk::select(
                    m14_0, 3.033171496000000e-13, -5.949525879999999e-14))));
      // species 17: CH3OH
      species[17] =
        +pk::select(m14_0, 1.630869040000000e-02, 1.215383530000000e-02) +
        T *
          (pk::select(m14_0, -1.696689922000000e-05, -1.004214062000000e-05) +
           T *
             (pk::select(m14_0, 6.879130230000000e-09, 3.032042100000000e-09) +
              T * (pk::select(
                    m14_0, -1.039808052000000e-12, -3.273843292000000e-13))));
    }
    {
      const auto m15_0 = T < 2008.71;
      // species 24: O2-
      species[24] =
        +pk::select(m15_0, 2.798087500000000e-03, 2.246807200000000e-04) +
        T *
          (pk::select(m15_0, -4.530225200000000e-06, -1.027959100000000e-07) +
           T *
             (pk::select(m15_0, 2.607495510000000e-09, 2.206379340000000e-11) +
              T * (pk::select(
                    m15_0, -5.088753600000000e-13, -1.542346080000000e-15))));
    }
    {
      const auto m16_0 = T < 3654.18;
      // species 22: CHO+
      species[22] =
        +pk::select(m16_0, 4.948602000000000e-03, 1.663110700000000e-04) +
        T *
          (pk::select(m16_0, -4.617061200000000e-06, -3.695268600000000e-08) +
           T *
             (pk::select(m16_0, 1.533652560000000e-09, 2.725692870000000e-12) +
              T * (pk::select(
                    m16_0, -1.740825240000000e-13, -6.581776400000000e-17))));
    }
    {
      const auto m17_0 = T < 5430.9;
      // species 23: H3O+
      species[23] =
        +pk::select(m17_0, 5.445365400000000e-03, 2.528166800000000e-04) +
        T *
          (pk::select(m17_0, -3.411113200000000e-06, -4.918879400000000e-08) +
           T *
             (pk::select(m17_0, 7.449987900000000e-10, 3.263495400000000e-12) +
              T * (pk::select(
                    m17_0, -5.507776000000000e-14, -7.236334800000001e-17))));
    }
    {
      const auto m18_0 = T < 27300;
      // species 25: E
      species[25] =
        +pk::select(m18_0, -8.150260800000000e-18, 0.000000000000000e+00) +
        T * (pk::select(m18_0, 2.605973400000000e-21, 0.000000000000000e+00) +
             T * (pk::select(
                    m18_0, -2.179449990000000e-25, 0.000000000000000e+00) +
                  T * (pk::select(
                        m18_0, 5.226498800000000e-30, 0.000000000000000e+00))));
    }
  } else {

    // species with midpoint at T=700 kelvin
    if (T < 700) {
      // species 1: H2
      species[1] =
        +5.495292740000000e-03 +
        T * (-2.543272680000000e-05 +
             T * (3.862475190000000e-08 + T * (-1.880110996000000e-11)));
      // species 3: O2
      species[3] =
        -2.797401470000000e-03 +
        T * (1.960245116000000e-05 +
             T * (-3.097789290000000e-08 + T * (1.519724988000000e-11)));
      // species 8: HO2
      species[8] =
        +1.058057050000000e-03 +
        T * (1.013357882000000e-05 +
             T * (-1.901402286000000e-08 + T * (9.663891240000000e-12)));
      // species 11: CH4
      species[11] =
        -1.468351230000000e-02 +
        T * (1.059465422000000e-04 +
             T * (-1.625006466000000e-07 + T * (7.852742640000000e-11)));
      // species 15: C
      species[15] =
        -2.477252810000000e-04 +
        T * (1.096036554000000e-06 +
             T * (-1.645653750000000e-09 + T * (8.164693240000000e-13)));
      // species 20: CH2O
      species[20] =
        -7.011518530000000e-03 +
        T * (6.303539220000000e-05 +
             T * (-1.009435914000000e-07 + T * (4.938160920000000e-11)));
    } else {
      // species 1: H2
      species[1] =
        -1.018732590000000e-03 +
        T * (2.484524660000000e-06 +
             T * (-1.257035694000000e-09 + T * (1.902175172000000e-13)));
      // species 3: O2
      species[3] =
        +2.482113570000000e-03 +
        T * (-3.024041880000000e-06 +
             T * (1.345668603000000e-09 + T * (-1.949222672000000e-13)));
      // species 8: HO2
      species[8] =
        +4.463909070000000e-03 +
        T * (-4.462929840000000e-06 +
             T * (1.838132397000000e-09 + T * (-2.657064948000000e-13)));
      // species 11: CH4
      species[11] =
        +1.236978450000000e-02 +
        T * (-9.996158440000000e-06 +
             T * (3.131782950000000e-09 + T * (-3.451589664000000e-13)));
      // species 15: C
      species[15] =
        +3.928394760000000e-05 +
        T * (-1.340029960000000e-07 +
             T * (1.115456082000000e-10 + T * (-2.029227540000000e-14)));
      // species 20: CH2O
      species[20] =
        +1.009051830000000e-02 +
        T * (-1.025905124000000e-05 +
             T * (3.762756210000000e-09 + T * (-4.785564360000000e-13)));
    }

    // species with midpoint at T=720 kelvin
    if (T < 720) {
      // species 4: O
      species[4] =
        -3.111740650000000e-03 +
        T * (1.236275794000000e-05 +
             T * (-1.691426394000000e-08 + T * (7.794640640000000e-12)));
    } else {
      // species 4: O
      species[4] =
        -2.089596440000000e-04 +
        T * (2.678370920000000e-07 +
             T * (-1.157627688000000e-10 + T * (1.755674756000000e-14)));
    }

    // species with midpoint at T=770 kelvin
    if (T < 770) {
      // species 21: HCO
      species[21] =
        -2.158368640000000e-03 +
        T * (2.364677500000000e-05 +
             T * (-3.553782180000000e-08 + T * (1.602375816000000e-11)));
    } else {
      // species 21: HCO
      species[21] =
        +5.292782580000000e-03 +
        T * (-5.383684220000000e-06 +
             T * (2.164073394000000e-09 + T * (-2.974085636000000e-13)));
    }

    // species with midpoint at T=860 kelvin
    if (T < 860) {
      // species 2: H
      species[2] =
        +2.991640460000000e-06 +
        T * (-1.185519518000000e-08 +
             T * (1.463430495000000e-11 + T * (-5.821572800000000e-15)));
    } else {
      // species 2: H
      species[2] =
        -7.734068280000000e-07 +
        T * (1.278690692000000e-09 +
             T * (-6.376553729999999e-13 + T * (9.779167640000000e-17)));
    }

    // species with midpoint at T=960 kelvin
    if (T < 960) {
      // species 9: CO
      species[9] =
        -2.144652410000000e-03 +
        T * (1.084158010000000e-05 +
             T * (-1.251077889000000e-08 + T * (4.476045080000000e-12)));
    } else {
      // species 9: CO
      species[9] =
        +1.874868860000000e-03 +
        T * (-1.719423852000000e-06 +
             T * (5.736002100000000e-10 + T * (-6.714211440000000e-14)));
    }

    // species with midpoint at T=970 kelvin
    if (T < 970) {
      // species 14: CH2(S)
      species[14] =
        -2.211343140000000e-03 +
        T * (1.543055082000000e-05 +
             T * (-1.787851143000000e-08 + T * (6.332585120000000e-12)));
    } else {
      // species 14: CH2(S)
      species[14] =
        +3.654683070000000e-03 +
        T * (-2.711798280000000e-06 +
             T * (8.249412330000000e-10 + T * (-9.471818880000000e-14)));
    }

    // species with midpoint at T=1050 kelvin
    if (T < 1050) {
      // species 0: N2
      species[0] =
        -1.831597300000000e-03 +
        T * (8.646493239999999e-06 +
             T * (-9.131344529999999e-09 + T * (2.984286248000000e-12)));
    } else {
      // species 0: N2
      species[0] =
        +1.670673530000000e-03 +
        T * (-1.359994856000000e-06 +
             T * (3.986441370000000e-10 + T * (-4.110697680000000e-14)));
    }

    // species with midpoint at T=1060 kelvin
    if (T < 1060) {
      // species 12: CH3
      species[12] =
        +3.547647730000000e-03 +
        T * (2.948168800000000e-06 +
             T * (-5.831278650000001e-09 + T * (2.087684928000000e-12)));
    } else {
      // species 12: CH3
      species[12] =
        +6.152334770000000e-03 +
        T * (-4.423586980000000e-06 +
             T * (1.123207944000000e-09 + T * (-9.926053960000000e-14)));
    }

    // species with midpoint at T=1360 kelvin
    if (T < 1360) {
      // species 19: CH2OH
      species[19] =
        +1.396001680000000e-02 +
        T * (-2.172644120000000e-05 +
             T * (1.387495248000000e-08 + T * (-3.233996648000000e-12)));
    } else {
      // species 19: CH2OH
      species[19] =
        +6.027270590000000e-03 +
        T * (-4.227736420000000e-06 +
             T * (1.008257715000000e-09 + T * (-8.039499280000000e-14)));
    }

    // species with midpoint at T=1420 kelvin
    if (T < 1420) {
      // species 5: H2O
      species[5] =
        -8.658071890000000e-04 +
        T * (6.488190560000000e-06 +
             T * (-5.407292369999999e-09 + T * (1.329933172000000e-12)));
    } else {
      // species 5: H2O
      species[5] =
        +3.057688490000000e-03 +
        T * (-1.800884822000000e-06 +
             T * (4.300846560000000e-10 + T * (-4.034312680000000e-14)));
    }

    // species with midpoint at T=1450 kelvin
    if (T < 1450) {
      // species 10: CO2
      species[10] =
        +9.227550360000000e-03 +
        T * (-1.551308186000000e-05 +
             T * (9.846760799999999e-09 + T * (-2.194889928000000e-12)));
    } else {
      // species 10: CO2
      species[10] =
        +2.629147040000000e-03 +
        T * (-1.861212924000000e-06 +
             T * (4.316787600000001e-10 + T * (-3.050325656000000e-14)));
    }

    // species with midpoint at T=1590 kelvin
    if (T < 1590) {
      // species 16: CH
      species[16] =
        -1.585473500000000e-03 +
        T * (5.670244760000000e-06 +
             T * (-4.084381740000001e-09 + T * (8.959813280000000e-13)));
    } else {
      // species 16: CH
      species[16] =
        +2.169852380000000e-03 +
        T * (-1.415275770000000e-06 +
             T * (3.719204820000000e-10 + T * (-3.825394060000000e-14)));
    }

    // species with midpoint at T=1700 kelvin
    if (T < 1700) {
      // species 6: OH
      species[6] =
        -1.662759260000000e-03 +
        T * (4.618400580000000e-06 +
             T * (-3.070785240000000e-09 + T * (6.353185160000000e-13)));
    } else {
      // species 6: OH
      species[6] =
        +1.666352790000000e-03 +
        T * (-1.256503032000000e-06 +
             T * (3.850404180000000e-10 + T * (-4.229435760000000e-14)));
    }

    // species with midpoint at T=1740 kelvin
    if (T < 1740) {
      // species 18: CH3O
      species[18] =
        +1.701197670000000e-02 +
        T * (-2.276147020000000e-05 +
             T * (1.164842784000000e-08 + T * (-2.131365916000000e-12)));
    } else {
      // species 18: CH3O
      species[18] =
        +5.902276370000000e-03 +
        T * (-3.606814400000000e-06 +
             T * (6.400050270000000e-10 + T * (-2.247265636000000e-14)));
    }

    // species with midpoint at T=1800 kelvin
    if (T < 1800) {
      // species 7: H2O2
      species[7] =
        +7.050054370000000e-03 +
        T * (-7.690440120000001e-06 +
             T * (3.501619830000000e-09 + T * (-5.904724200000000e-13)));
      // species 13: CH2
      species[13] =
        +1.438391910000000e-03 +
        T * (9.511661540000000e-07 +
             T * (-1.295365773000000e-09 + T * (3.033171496000000e-13)));
      // species 17: CH3OH
      species[17] =
        +1.630869040000000e-02 +
        T * (-1.696689922000000e-05 +
             T * (6.879130230000000e-09 + T * (-1.039808052000000e-12)));
    } else {
      // species 7: H2O2
      species[7] =
        +3.892378480000000e-03 +
        T * (-2.427646980000000e-06 +
             T * (5.778458550000000e-10 + T * (-4.903279600000000e-14)));
      // species 13: CH2
      species[13] =
        +3.554313880000000e-03 +
        T * (-2.575370460000000e-06 +
             T * (6.638212320000000e-10 + T * (-5.949525879999999e-14)));
      // species 17: CH3OH
      species[17] =
        +1.215383530000000e-02 +
        T * (-1.004214062000000e-05 +
             T * (3.032042100000000e-09 + T * (-3.273843292000000e-13)));
    }

    // species with midpoint at T=2008.71 kelvin
    if (T < 2008.71) {
      // species 24: O2-
      species[24] =
        +2.798087500000000e-03 +
        T * (-4.530225200000000e-06 +
             T * (2.607495510000000e-09 + T * (-5.088753600000000e-13)));
    } else {
      // species 24: O2-
      species[24] =
        +2.246807200000000e-04 +
        T * (-1.027959100000000e-07 +
             T * (2.206379340000000e-11 + T * (-1.542346080000000e-15)));
    }

    // species with midpoint at T=3654.18 kelvin
    if (T < 3654.18) {
      // species 22: CHO+
      species[22] =
        +4.948602000000000e-03 +
        T * (-4.617061200000000e-06 +
             T * (1.533652560000000e-09 + T * (-1.740825240000000e-13)));
    } else {
      // species 22: CHO+
      species[22] =
        +1.663110700000000e-04 +
        T * (-3.695268600000000e-08 +
             T * (2.725692870000000e-12 + T * (-6.581776400000000e-17)));
    }

    // species with midpoint at T=5430.9 kelvin
    if (T < 5430.9) {
      // species 23: H3O+
      species[23] =
        +5.445365400000000e-03 +
        T * (-3.411113200000000e-06 +
             T * (7.449987900000000e-10 + T * (-5.507776000000000e-14)));
    } else {
      // species 23: H3O+
      species[23] =
        +2.528166800000000e-04 +
        T * (-4.918879400000000e-08 +
             T * (3.263495400000000e-12 + T * (-7.236334800000001e-17)));
    }

    // species with midpoint at T=27300 kelvin
    if (T < 27300) {
      // species 25: E
      species[25] =
        -8.150260800000000e-18 +
        T * (2.605973400000000e-21 +
             T * (-2.179449990000000e-25 + T * (5.226498800000000e-30)));
    } else {
      // species 25: E
      species[25] = 0.0;
    }
  }
}

// Returns the mean specific heat at CP (Eq. 33)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCPBL(const amrex::Real T, const amrex::Real x[], amrex::Real& cpbl)
{
  amrex::Real result = 0;
  amrex::Real cpor[26]; //  temporary storage
  cp_R(cpor, T);

  // perform dot product
  for (int id = 0; id < 26; ++id) {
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

  // species with midpoint at T=700 kelvin
  if (T < 700) {
    // species 1: H2
    result +=
      y[1] *
      (+(+2.642044380000000e+00 - Shift) +
       T * (5.495292740000000e-03 +
            T * (-1.271636340000000e-05 +
                 T * (1.287491730000000e-08 + T * (-4.700277490000000e-12))))) *
      0.4960317460317460;
    // species 3: O2
    result +=
      y[3] *
      (+(+3.744039210000000e+00 - Shift) +
       T * (-2.797401470000000e-03 +
            T * (9.801225580000000e-06 +
                 T * (-1.032596430000000e-08 + T * (3.799312470000000e-12))))) *
      0.0312519532470779;
    // species 8: HO2
    result +=
      y[8] *
      (+(+3.619942990000000e+00 - Shift) +
       T * (1.058057050000000e-03 +
            T * (5.066789410000000e-06 +
                 T * (-6.338007620000000e-09 + T * (2.415972810000000e-12))))) *
      0.0302975216627280;
    // species 11: CH4
    result +=
      y[11] *
      (+(+5.239673350000000e+00 - Shift) +
       T * (-1.468351230000000e-02 +
            T * (5.297327110000000e-05 +
                 T * (-5.416688220000000e-08 + T * (1.963185660000000e-11))))) *
      0.0623324814560868;
    // species 15: C
    result +=
      y[15] *
      (+(+2.544951920000000e+00 - Shift) +
       T * (-2.477252810000000e-04 +
            T * (5.480182770000000e-07 +
                 T * (-5.485512500000000e-10 + T * (2.041173310000000e-13))))) *
      0.0832570144034635;
    // species 20: CH2O
    result +=
      y[20] *
      (+(+4.326212960000000e+00 - Shift) +
       T * (-7.011518530000000e-03 +
            T * (3.151769610000000e-05 +
                 T * (-3.364786380000000e-08 + T * (1.234540230000000e-11))))) *
      0.0333044694598015;
  } else {
    // species 1: H2
    result +=
      y[1] *
      (+(+3.781998810000000e+00 - Shift) +
       T * (-1.018732590000000e-03 +
            T * (1.242262330000000e-06 +
                 T * (-4.190118980000000e-10 + T * (4.755437930000000e-14))))) *
      0.4960317460317460;
    // species 3: O2
    result +=
      y[3] *
      (+(+2.820124080000000e+00 - Shift) +
       T * (2.482113570000000e-03 +
            T * (-1.512020940000000e-06 +
                 T * (4.485562010000000e-10 + T * (-4.873056680000000e-14))))) *
      0.0312519532470779;
    // species 8: HO2
    result +=
      y[8] *
      (+(+3.023918890000000e+00 - Shift) +
       T * (4.463909070000000e-03 +
            T * (-2.231464920000000e-06 +
                 T * (6.127107990000001e-10 + T * (-6.642662370000000e-14))))) *
      0.0302975216627280;
    // species 11: CH4
    result +=
      y[11] *
      (+(+5.053464050000001e-01 - Shift) +
       T * (1.236978450000000e-02 +
            T * (-4.998079220000000e-06 +
                 T * (1.043927650000000e-09 + T * (-8.628974160000000e-14))))) *
      0.0623324814560868;
    // species 15: C
    result +=
      y[15] *
      (+(+2.494725310000000e+00 - Shift) +
       T * (3.928394760000000e-05 +
            T * (-6.700149800000000e-08 +
                 T * (3.718186940000000e-11 + T * (-5.073068850000000e-15))))) *
      0.0832570144034635;
    // species 20: CH2O
    result +=
      y[20] *
      (+(+1.333356520000000e+00 - Shift) +
       T * (1.009051830000000e-02 +
            T * (-5.129525620000000e-06 +
                 T * (1.254252070000000e-09 + T * (-1.196391090000000e-13))))) *
      0.0333044694598015;
  }

  // species with midpoint at T=720 kelvin
  if (T < 720) {
    // species 4: O
    result +=
      y[4] *
      (+(+3.147992010000000e+00 - Shift) +
       T * (-3.111740650000000e-03 +
            T * (6.181378970000000e-06 +
                 T * (-5.638087980000000e-09 + T * (1.948660160000000e-12))))) *
      0.0625039064941559;
  } else {
    // species 4: O
    result +=
      y[4] *
      (+(+2.625491430000000e+00 - Shift) +
       T * (-2.089596440000000e-04 +
            T * (1.339185460000000e-07 +
                 T * (-3.858758960000000e-11 + T * (4.389186890000000e-15))))) *
      0.0625039064941559;
  }

  // species with midpoint at T=770 kelvin
  if (T < 770) {
    // species 21: HCO
    result +=
      y[21] *
      (+(+4.034839790000000e+00 - Shift) +
       T * (-2.158368640000000e-03 +
            T * (1.182338750000000e-05 +
                 T * (-1.184594060000000e-08 + T * (4.005939540000000e-12))))) *
      0.0344613688055690;
  } else {
    // species 21: HCO
    result +=
      y[21] *
      (+(+2.600493180000000e+00 - Shift) +
       T * (5.292782580000000e-03 +
            T * (-2.691842110000000e-06 +
                 T * (7.213577980000000e-10 + T * (-7.435214090000000e-14))))) *
      0.0344613688055690;
  }

  // species with midpoint at T=860 kelvin
  if (T < 860) {
    // species 2: H
    result +=
      y[2] *
      (+(+2.499505440000000e+00 - Shift) +
       T * (2.991640460000000e-06 +
            T * (-5.927597590000000e-09 +
                 T * (4.878101650000000e-12 + T * (-1.455393200000000e-15))))) *
      0.9920634920634921;
  } else {
    // species 2: H
    result +=
      y[2] *
      (+(+2.500314930000000e+00 - Shift) +
       T * (-7.734068280000000e-07 +
            T * (6.393453460000000e-10 +
                 T * (-2.125517910000000e-13 + T * (2.444791910000000e-17))))) *
      0.9920634920634921;
  }

  // species with midpoint at T=960 kelvin
  if (T < 960) {
    // species 9: CO
    result +=
      y[9] *
      (+(+3.757238910000000e+00 - Shift) +
       T * (-2.144652410000000e-03 +
            T * (5.420790050000000e-06 +
                 T * (-4.170259630000000e-09 + T * (1.119011270000000e-12))))) *
      0.0357015351660121;
  } else {
    // species 9: CO
    result +=
      y[9] *
      (+(+2.792553810000000e+00 - Shift) +
       T * (1.874868860000000e-03 +
            T * (-8.597119260000000e-07 +
                 T * (1.912000700000000e-10 + T * (-1.678552860000000e-14))))) *
      0.0357015351660121;
  }

  // species with midpoint at T=970 kelvin
  if (T < 970) {
    // species 14: CH2(S)
    result +=
      y[14] *
      (+(+4.181854340000000e+00 - Shift) +
       T * (-2.211343140000000e-03 +
            T * (7.715275410000000e-06 +
                 T * (-5.959503810000000e-09 + T * (1.583146280000000e-12))))) *
      0.0712910814857061;
  } else {
    // species 14: CH2(S)
    result +=
      y[14] *
      (+(+2.759342990000000e+00 - Shift) +
       T * (3.654683070000000e-03 +
            T * (-1.355899140000000e-06 +
                 T * (2.749804110000000e-10 + T * (-2.367954720000000e-14))))) *
      0.0712910814857061;
  }

  // species with midpoint at T=1050 kelvin
  if (T < 1050) {
    // species 0: N2
    result +=
      y[0] *
      (+(+3.731006820000000e+00 - Shift) +
       T * (-1.831597300000000e-03 +
            T * (4.323246620000000e-06 +
                 T * (-3.043781510000000e-09 + T * (7.460715620000000e-13))))) *
      0.0356964374955379;
  } else {
    // species 0: N2
    result +=
      y[0] *
      (+(+2.811660730000000e+00 - Shift) +
       T * (1.670673530000000e-03 +
            T * (-6.799974280000000e-07 +
                 T * (1.328813790000000e-10 + T * (-1.027674420000000e-14))))) *
      0.0356964374955379;
  }

  // species with midpoint at T=1060 kelvin
  if (T < 1060) {
    // species 12: CH3
    result +=
      y[12] *
      (+(+3.478293100000000e+00 - Shift) +
       T * (3.547647730000000e-03 +
            T * (1.474084400000000e-06 +
                 T * (-1.943759550000000e-09 + T * (5.219212320000000e-13))))) *
      0.0665114732291320;
  } else {
    // species 12: CH3
    result +=
      y[12] *
      (+(+2.788051040000000e+00 - Shift) +
       T * (6.152334770000000e-03 +
            T * (-2.211793490000000e-06 +
                 T * (3.744026480000000e-10 + T * (-2.481513490000000e-14))))) *
      0.0665114732291320;
  }

  // species with midpoint at T=1360 kelvin
  if (T < 1360) {
    // species 19: CH2OH
    result +=
      y[19] *
      (+(+2.348215790000000e+00 - Shift) +
       T * (1.396001680000000e-02 +
            T * (-1.086322060000000e-05 +
                 T * (4.624984160000000e-09 + T * (-8.084991620000000e-13))))) *
      0.0322227234645872;
  } else {
    // species 19: CH2OH
    result +=
      y[19] *
      (+(+5.045349500000000e+00 - Shift) +
       T * (6.027270590000000e-03 +
            T * (-2.113868210000000e-06 +
                 T * (3.360859050000000e-10 + T * (-2.009874820000000e-14))))) *
      0.0322227234645872;
  }

  // species with midpoint at T=1420 kelvin
  if (T < 1420) {
    // species 5: H2O
    result +=
      y[5] *
      (+(+4.060611720000000e+00 - Shift) +
       T * (-8.658071890000000e-04 +
            T * (3.244095280000000e-06 +
                 T * (-1.802430790000000e-09 + T * (3.324832930000000e-13))))) *
      0.0555092978073827;
  } else {
    // species 5: H2O
    result +=
      y[5] *
      (+(+2.667770750000000e+00 - Shift) +
       T * (3.057688490000000e-03 +
            T * (-9.004424110000000e-07 +
                 T * (1.433615520000000e-10 + T * (-1.008578170000000e-14))))) *
      0.0555092978073827;
  }

  // species with midpoint at T=1450 kelvin
  if (T < 1450) {
    // species 10: CO2
    result +=
      y[10] *
      (+(+2.316843470000000e+00 - Shift) +
       T * (9.227550360000000e-03 +
            T * (-7.756540929999999e-06 +
                 T * (3.282253600000000e-09 + T * (-5.487224820000000e-13))))) *
      0.0227226249176305;
  } else {
    // species 10: CO2
    result +=
      y[10] *
      (+(+4.708764680000000e+00 - Shift) +
       T * (2.629147040000000e-03 +
            T * (-9.306064620000000e-07 +
                 T * (1.438929200000000e-10 + T * (-7.625814139999999e-15))))) *
      0.0227226249176305;
  }

  // species with midpoint at T=1590 kelvin
  if (T < 1590) {
    // species 16: CH
    result +=
      y[16] *
      (+(+3.772643320000000e+00 - Shift) +
       T * (-1.585473500000000e-03 +
            T * (2.835122380000000e-06 +
                 T * (-1.361460580000000e-09 + T * (2.239953320000000e-13))))) *
      0.0768108149627468;
  } else {
    // species 16: CH
    result +=
      y[16] *
      (+(+2.279901280000000e+00 - Shift) +
       T * (2.169852380000000e-03 +
            T * (-7.076378850000000e-07 +
                 T * (1.239734940000000e-10 + T * (-9.563485150000000e-15))))) *
      0.0768108149627468;
  }

  // species with midpoint at T=1700 kelvin
  if (T < 1700) {
    // species 6: OH
    result +=
      y[6] *
      (+(+3.913546310000000e+00 - Shift) +
       T * (-1.662759260000000e-03 +
            T * (2.309200290000000e-06 +
                 T * (-1.023595080000000e-09 + T * (1.588296290000000e-13))))) *
      0.0587993179279120;
  } else {
    // species 6: OH
    result +=
      y[6] *
      (+(+2.498673690000000e+00 - Shift) +
       T * (1.666352790000000e-03 +
            T * (-6.282515160000000e-07 +
                 T * (1.283468060000000e-10 + T * (-1.057358940000000e-14))))) *
      0.0587993179279120;
  }

  // species with midpoint at T=1740 kelvin
  if (T < 1740) {
    // species 18: CH3O
    result +=
      y[18] *
      (+(+8.896609850000000e-01 - Shift) +
       T * (1.701197670000000e-02 +
            T * (-1.138073510000000e-05 +
                 T * (3.882809280000000e-09 + T * (-5.328414790000000e-13))))) *
      0.0322227234645872;
  } else {
    // species 18: CH3O
    result +=
      y[18] *
      (+(+5.722380620000000e+00 - Shift) +
       T * (5.902276370000000e-03 +
            T * (-1.803407200000000e-06 +
                 T * (2.133350090000000e-10 + T * (-5.618164090000000e-15))))) *
      0.0322227234645872;
  }

  // species with midpoint at T=1800 kelvin
  if (T < 1800) {
    // species 7: H2O2
    result +=
      y[7] *
      (+(+3.347742240000000e+00 - Shift) +
       T * (7.050054370000000e-03 +
            T * (-3.845220060000000e-06 +
                 T * (1.167206610000000e-09 + T * (-1.476181050000000e-13))))) *
      0.0293996589639560;
    // species 13: CH2
    result +=
      y[13] *
      (+(+3.764894600000000e+00 - Shift) +
       T * (1.438391910000000e-03 +
            T * (4.755830770000000e-07 +
                 T * (-4.317885910000000e-10 + T * (7.582928740000000e-14))))) *
      0.0712910814857061;
    // species 17: CH3OH
    result +=
      y[17] *
      (+(+8.473304790000000e-01 - Shift) +
       T * (1.630869040000000e-02 +
            T * (-8.483449609999999e-06 +
                 T * (2.293043410000000e-09 + T * (-2.599520130000000e-13))))) *
      0.0312090381374446;
  } else {
    // species 7: H2O2
    result +=
      y[7] *
      (+(+4.768696390000000e+00 - Shift) +
       T * (3.892378480000000e-03 +
            T * (-1.213823490000000e-06 +
                 T * (1.926152850000000e-10 + T * (-1.225819900000000e-14))))) *
      0.0293996589639560;
    // species 13: CH2
    result +=
      y[13] *
      (+(+2.812729720000000e+00 - Shift) +
       T * (3.554313880000000e-03 +
            T * (-1.287685230000000e-06 +
                 T * (2.212737440000000e-10 + T * (-1.487381470000000e-14))))) *
      0.0712910814857061;
    // species 17: CH3OH
    result +=
      y[17] *
      (+(+2.717015300000000e+00 - Shift) +
       T * (1.215383530000000e-02 +
            T * (-5.021070310000000e-06 +
                 T * (1.010680700000000e-09 + T * (-8.184608230000000e-14))))) *
      0.0312090381374446;
  }

  // species with midpoint at T=2008.71 kelvin
  if (T < 2008.71) {
    // species 24: O2-
    result +=
      y[24] *
      (+(+3.102171800000000e+00 - Shift) +
       T * (2.798087500000000e-03 +
            T * (-2.265112600000000e-06 +
                 T * (8.691651700000000e-10 + T * (-1.272188400000000e-13))))) *
      0.0312514174667246;
  } else {
    // species 24: O2-
    result +=
      y[24] *
      (+(+4.259286700000000e+00 - Shift) +
       T * (2.246807200000000e-04 +
            T * (-5.139795500000000e-08 +
                 T * (7.354597800000001e-12 + T * (-3.855865200000000e-16))))) *
      0.0312514174667246;
  }

  // species with midpoint at T=3654.18 kelvin
  if (T < 3654.18) {
    // species 22: CHO+
    result +=
      y[22] *
      (+(+2.876276800000000e+00 - Shift) +
       T * (4.948602000000000e-03 +
            T * (-2.308530600000000e-06 +
                 T * (5.112175200000000e-10 + T * (-4.352063100000000e-14))))) *
      0.0344620203036721;
  } else {
    // species 22: CHO+
    result +=
      y[22] *
      (+(+6.915726500000000e+00 - Shift) +
       T * (1.663110700000000e-04 +
            T * (-1.847634300000000e-08 +
                 T * (9.085642900000000e-13 + T * (-1.645444100000000e-17))))) *
      0.0344620203036721;
  }

  // species with midpoint at T=5430.9 kelvin
  if (T < 5430.9) {
    // species 23: H3O+
    result +=
      y[23] *
      (+(+2.688523200000000e+00 - Shift) +
       T * (5.445365400000000e-03 +
            T * (-1.705556600000000e-06 +
                 T * (2.483329300000000e-10 + T * (-1.376944000000000e-14))))) *
      0.0525694600509701;
  } else {
    // species 23: H3O+
    result +=
      y[23] *
      (+(+8.950880300000000e+00 - Shift) +
       T * (2.528166800000000e-04 +
            T * (-2.459439700000000e-08 +
                 T * (1.087831800000000e-12 + T * (-1.809083700000000e-17))))) *
      0.0525694600509701;
  }

  // species with midpoint at T=27300 kelvin
  if (T < 27300) {
    // species 25: E
    result +=
      y[25] *
      (+(+2.500000000000000e+00 - Shift) +
       T * (-8.150260800000000e-18 +
            T * (1.302986700000000e-21 +
                 T * (-7.264833300000000e-26 + T * (1.306624700000000e-30))))) *
      1822.8884868472639482;
  } else {
    // species 25: E
    result +=
      y[25] * (+(+2.500000000000000e+00 - Shift)) * 1822.8884868472639482;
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
  amrex::Real cvor[26]; //  temporary storage
  cv_R(cvor, T);

  // perform dot product
  for (int id = 0; id < 26; ++id) {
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
  amrex::Real hml[26];                       //  temporary storage
  amrex::Real RT = 8.31446261815324e+07 * T; // R*T
  speciesEnthalpy(hml, T);

  // perform dot product
  for (int id = 0; id < 26; ++id) {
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

  // species with midpoint at T=700 kelvin
  if (T < 700) {
    // species 1: H2
    result +=
      y[1] *
      (+(+2.642044380000000e+00 - Shift) - 9.432366140000000e+02 * invT +
       T * (2.747646370000000e-03 +
            T * (-4.238787800000000e-06 +
                 T * (3.218729325000000e-09 + T * (-9.400554980000000e-13))))) *
      0.4960317460317460;
    // species 3: O2
    result +=
      y[3] *
      (+(+3.744039210000000e+00 - Shift) - 1.060698270000000e+03 * invT +
       T * (-1.398700735000000e-03 +
            T * (3.267075193333333e-06 +
                 T * (-2.581491075000000e-09 + T * (7.598624940000000e-13))))) *
      0.0312519532470779;
    // species 8: HO2
    result +=
      y[8] *
      (+(+3.619942990000000e+00 - Shift) + 3.158982340000000e+02 * invT +
       T * (5.290285250000000e-04 +
            T * (1.688929803333333e-06 +
                 T * (-1.584501905000000e-09 + T * (4.831945620000000e-13))))) *
      0.0302975216627280;
    // species 11: CH4
    result +=
      y[11] *
      (+(+5.239673350000000e+00 - Shift) - 1.025263080000000e+04 * invT +
       T * (-7.341756150000000e-03 +
            T * (1.765775703333333e-05 +
                 T * (-1.354172055000000e-08 + T * (3.926371320000000e-12))))) *
      0.0623324814560868;
    // species 15: C
    result +=
      y[15] *
      (+(+2.544951920000000e+00 - Shift) + 8.544341050000000e+04 * invT +
       T * (-1.238626405000000e-04 +
            T * (1.826727590000000e-07 +
                 T * (-1.371378125000000e-10 + T * (4.082346620000000e-14))))) *
      0.0832570144034635;
    // species 20: CH2O
    result +=
      y[20] *
      (+(+4.326212960000000e+00 - Shift) - 1.432701690000000e+04 * invT +
       T * (-3.505759265000000e-03 +
            T * (1.050589870000000e-05 +
                 T * (-8.411965949999999e-09 + T * (2.469080460000000e-12))))) *
      0.0333044694598015;
  } else {
    // species 1: H2
    result +=
      y[1] *
      (+(+3.781998810000000e+00 - Shift) - 1.102830230000000e+03 * invT +
       T * (-5.093662950000000e-04 +
            T * (4.140874433333334e-07 +
                 T * (-1.047529745000000e-10 + T * (9.510875860000000e-15))))) *
      0.4960317460317460;
    // species 3: O2
    result +=
      y[3] *
      (+(+2.820124080000000e+00 - Shift) - 9.313501480000000e+02 * invT +
       T * (1.241056785000000e-03 +
            T * (-5.040069800000000e-07 +
                 T * (1.121390502500000e-10 + T * (-9.746113360000000e-15))))) *
      0.0312519532470779;
    // species 8: HO2
    result +=
      y[8] *
      (+(+3.023918890000000e+00 - Shift) + 3.993416090000000e+02 * invT +
       T * (2.231954535000000e-03 +
            T * (-7.438216400000000e-07 +
                 T * (1.531776997500000e-10 + T * (-1.328532474000000e-14))))) *
      0.0302975216627280;
    // species 11: CH4
    result +=
      y[11] *
      (+(+5.053464050000001e-01 - Shift) - 9.589825010000000e+03 * invT +
       T * (6.184892250000000e-03 +
            T * (-1.666026406666667e-06 +
                 T * (2.609819125000000e-10 + T * (-1.725794832000000e-14))))) *
      0.0623324814560868;
    // species 15: C
    result +=
      y[15] *
      (+(+2.494725310000000e+00 - Shift) + 8.545044220000000e+04 * invT +
       T * (1.964197380000000e-05 +
            T * (-2.233383266666667e-08 +
                 T * (9.295467350000000e-12 + T * (-1.014613770000000e-15))))) *
      0.0832570144034635;
    // species 20: CH2O
    result +=
      y[20] *
      (+(+1.333356520000000e+00 - Shift) - 1.390801700000000e+04 * invT +
       T * (5.045259150000000e-03 +
            T * (-1.709841873333333e-06 +
                 T * (3.135630175000000e-10 + T * (-2.392782180000000e-14))))) *
      0.0333044694598015;
  }

  // species with midpoint at T=720 kelvin
  if (T < 720) {
    // species 4: O
    result +=
      y[4] *
      (+(+3.147992010000000e+00 - Shift) + 2.913091180000000e+04 * invT +
       T * (-1.555870325000000e-03 +
            T * (2.060459656666667e-06 +
                 T * (-1.409521995000000e-09 + T * (3.897320320000000e-13))))) *
      0.0625039064941559;
  } else {
    // species 4: O
    result +=
      y[4] *
      (+(+2.625491430000000e+00 - Shift) + 2.920615190000000e+04 * invT +
       T * (-1.044798220000000e-04 +
            T * (4.463951533333333e-08 +
                 T * (-9.646897399999999e-12 + T * (8.778373779999999e-16))))) *
      0.0625039064941559;
  }

  // species with midpoint at T=770 kelvin
  if (T < 770) {
    // species 21: HCO
    result +=
      y[21] *
      (+(+4.034839790000000e+00 - Shift) + 3.836363920000000e+03 * invT +
       T * (-1.079184320000000e-03 +
            T * (3.941129166666667e-06 +
                 T * (-2.961485150000000e-09 + T * (8.011879080000000e-13))))) *
      0.0344613688055690;
  } else {
    // species 21: HCO
    result +=
      y[21] *
      (+(+2.600493180000000e+00 - Shift) + 4.057253300000000e+03 * invT +
       T * (2.646391290000000e-03 +
            T * (-8.972807033333333e-07 +
                 T * (1.803394495000000e-10 + T * (-1.487042818000000e-14))))) *
      0.0344613688055690;
  }

  // species with midpoint at T=860 kelvin
  if (T < 860) {
    // species 2: H
    result +=
      y[2] *
      (+(+2.499505440000000e+00 - Shift) + 2.547378660000000e+04 * invT +
       T * (1.495820230000000e-06 +
            T * (-1.975865863333333e-09 +
                 T * (1.219525412500000e-12 + T * (-2.910786400000000e-16))))) *
      0.9920634920634921;
  } else {
    // species 2: H
    result +=
      y[2] *
      (+(+2.500314930000000e+00 - Shift) + 2.547364740000000e+04 * invT +
       T * (-3.867034140000000e-07 +
            T * (2.131151153333333e-10 +
                 T * (-5.313794775000000e-14 + T * (4.889583820000000e-18))))) *
      0.9920634920634921;
  }

  // species with midpoint at T=960 kelvin
  if (T < 960) {
    // species 9: CO
    result +=
      y[9] *
      (+(+3.757238910000000e+00 - Shift) - 1.435755300000000e+04 * invT +
       T * (-1.072326205000000e-03 +
            T * (1.806930016666667e-06 +
                 T * (-1.042564907500000e-09 + T * (2.238022540000000e-13))))) *
      0.0357015351660121;
  } else {
    // species 9: CO
    result +=
      y[9] *
      (+(+2.792553810000000e+00 - Shift) - 1.417233350000000e+04 * invT +
       T * (9.374344300000000e-04 +
            T * (-2.865706420000000e-07 +
                 T * (4.780001750000000e-11 + T * (-3.357105720000000e-15))))) *
      0.0357015351660121;
  }

  // species with midpoint at T=970 kelvin
  if (T < 970) {
    // species 14: CH2(S)
    result +=
      y[14] *
      (+(+4.181854340000000e+00 - Shift) + 5.036694070000000e+04 * invT +
       T * (-1.105671570000000e-03 +
            T * (2.571758470000000e-06 +
                 T * (-1.489875952500000e-09 + T * (3.166292560000000e-13))))) *
      0.0712910814857061;
  } else {
    // species 14: CH2(S)
    result +=
      y[14] *
      (+(+2.759342990000000e+00 - Shift) + 5.064290790000000e+04 * invT +
       T * (1.827341535000000e-03 +
            T * (-4.519663800000000e-07 +
                 T * (6.874510274999999e-11 + T * (-4.735909440000000e-15))))) *
      0.0712910814857061;
  }

  // species with midpoint at T=1050 kelvin
  if (T < 1050) {
    // species 0: N2
    result +=
      y[0] *
      (+(+3.731006820000000e+00 - Shift) - 1.062874260000000e+03 * invT +
       T * (-9.157986500000000e-04 +
            T * (1.441082206666666e-06 +
                 T * (-7.609453775000000e-10 + T * (1.492143124000000e-13))))) *
      0.0356964374955379;
  } else {
    // species 0: N2
    result +=
      y[0] *
      (+(+2.811660730000000e+00 - Shift) - 8.698115790000001e+02 * invT +
       T * (8.353367650000000e-04 +
            T * (-2.266658093333333e-07 +
                 T * (3.322034475000000e-11 + T * (-2.055348840000000e-15))))) *
      0.0356964374955379;
  }

  // species with midpoint at T=1060 kelvin
  if (T < 1060) {
    // species 12: CH3
    result +=
      y[12] *
      (+(+3.478293100000000e+00 - Shift) + 1.643995160000000e+04 * invT +
       T * (1.773823865000000e-03 +
            T * (4.913614666666666e-07 +
                 T * (-4.859398875000000e-10 + T * (1.043842464000000e-13))))) *
      0.0665114732291320;
  } else {
    // species 12: CH3
    result +=
      y[12] *
      (+(+2.788051040000000e+00 - Shift) + 1.658628290000000e+04 * invT +
       T * (3.076167385000000e-03 +
            T * (-7.372644966666667e-07 +
                 T * (9.360066200000000e-11 + T * (-4.963026980000000e-15))))) *
      0.0665114732291320;
  }

  // species with midpoint at T=1360 kelvin
  if (T < 1360) {
    // species 19: CH2OH
    result +=
      y[19] *
      (+(+2.348215790000000e+00 - Shift) - 3.302221060000000e+03 * invT +
       T * (6.980008400000000e-03 +
            T * (-3.621073533333334e-06 +
                 T * (1.156246040000000e-09 + T * (-1.616998324000000e-13))))) *
      0.0322227234645872;
  } else {
    // species 19: CH2OH
    result +=
      y[19] *
      (+(+5.045349500000000e+00 - Shift) - 4.035841430000000e+03 * invT +
       T * (3.013635295000000e-03 +
            T * (-7.046227366666666e-07 +
                 T * (8.402147625000000e-11 + T * (-4.019749640000000e-15))))) *
      0.0322227234645872;
  }

  // species with midpoint at T=1420 kelvin
  if (T < 1420) {
    // species 5: H2O
    result +=
      y[5] *
      (+(+4.060611720000000e+00 - Shift) - 3.028313140000000e+04 * invT +
       T * (-4.329035945000000e-04 +
            T * (1.081365093333333e-06 +
                 T * (-4.506076975000000e-10 + T * (6.649665860000001e-14))))) *
      0.0555092978073827;
  } else {
    // species 5: H2O
    result +=
      y[5] *
      (+(+2.667770750000000e+00 - Shift) - 2.988756450000000e+04 * invT +
       T * (1.528844245000000e-03 +
            T * (-3.001474703333333e-07 +
                 T * (3.584038800000000e-11 + T * (-2.017156340000000e-15))))) *
      0.0555092978073827;
  }

  // species with midpoint at T=1450 kelvin
  if (T < 1450) {
    // species 10: CO2
    result +=
      y[10] *
      (+(+2.316843470000000e+00 - Shift) - 4.836260670000000e+04 * invT +
       T * (4.613775180000000e-03 +
            T * (-2.585513643333333e-06 +
                 T * (8.205634000000000e-10 + T * (-1.097444964000000e-13))))) *
      0.0227226249176305;
  } else {
    // species 10: CO2
    result +=
      y[10] *
      (+(+4.708764680000000e+00 - Shift) - 4.905626390000000e+04 * invT +
       T * (1.314573520000000e-03 +
            T * (-3.102021540000000e-07 +
                 T * (3.597323000000000e-11 + T * (-1.525162828000000e-15))))) *
      0.0227226249176305;
  }

  // species with midpoint at T=1590 kelvin
  if (T < 1590) {
    // species 16: CH
    result +=
      y[16] *
      (+(+3.772643320000000e+00 - Shift) + 7.063124920000001e+04 * invT +
       T * (-7.927367500000000e-04 +
            T * (9.450407933333333e-07 +
                 T * (-3.403651450000000e-10 + T * (4.479906640000000e-14))))) *
      0.0768108149627468;
  } else {
    // species 16: CH
    result +=
      y[16] *
      (+(+2.279901280000000e+00 - Shift) + 7.110594120000000e+04 * invT +
       T * (1.084926190000000e-03 +
            T * (-2.358792950000000e-07 +
                 T * (3.099337350000000e-11 + T * (-1.912697030000000e-15))))) *
      0.0768108149627468;
  }

  // species with midpoint at T=1700 kelvin
  if (T < 1700) {
    // species 6: OH
    result +=
      y[6] *
      (+(+3.913546310000000e+00 - Shift) + 3.400050470000000e+03 * invT +
       T * (-8.313796300000000e-04 +
            T * (7.697334299999999e-07 +
                 T * (-2.558987700000000e-10 + T * (3.176592580000000e-14))))) *
      0.0587993179279120;
  } else {
    // species 6: OH
    result +=
      y[6] *
      (+(+2.498673690000000e+00 - Shift) + 3.881107160000000e+03 * invT +
       T * (8.331763950000000e-04 +
            T * (-2.094171720000000e-07 +
                 T * (3.208670150000000e-11 + T * (-2.114717880000000e-15))))) *
      0.0587993179279120;
  }

  // species with midpoint at T=1740 kelvin
  if (T < 1740) {
    // species 18: CH3O
    result +=
      y[18] *
      (+(+8.896609850000000e-01 - Shift) + 1.603161210000000e+03 * invT +
       T * (8.505988350000000e-03 +
            T * (-3.793578366666667e-06 +
                 T * (9.707023200000000e-10 + T * (-1.065682958000000e-13))))) *
      0.0322227234645872;
  } else {
    // species 18: CH3O
    result +=
      y[18] *
      (+(+5.722380620000000e+00 - Shift) - 7.862522250000001e+01 * invT +
       T * (2.951138185000000e-03 +
            T * (-6.011357333333334e-07 +
                 T * (5.333375225000000e-11 + T * (-1.123632818000000e-15))))) *
      0.0322227234645872;
  }

  // species with midpoint at T=1800 kelvin
  if (T < 1800) {
    // species 7: H2O2
    result +=
      y[7] *
      (+(+3.347742240000000e+00 - Shift) - 1.757847850000000e+04 * invT +
       T * (3.525027185000000e-03 +
            T * (-1.281740020000000e-06 +
                 T * (2.918016525000000e-10 + T * (-2.952362099999999e-14))))) *
      0.0293996589639560;
    // species 13: CH2
    result +=
      y[13] *
      (+(+3.764894600000000e+00 - Shift) + 4.586456990000000e+04 * invT +
       T * (7.191959550000000e-04 +
            T * (1.585276923333333e-07 +
                 T * (-1.079471477500000e-10 + T * (1.516585748000000e-14))))) *
      0.0712910814857061;
    // species 17: CH3OH
    result +=
      y[17] *
      (+(+8.473304790000000e-01 - Shift) - 2.509625440000000e+04 * invT +
       T * (8.154345200000000e-03 +
            T * (-2.827816536666666e-06 +
                 T * (5.732608525000000e-10 + T * (-5.199040260000000e-14))))) *
      0.0312090381374446;
  } else {
    // species 7: H2O2
    result +=
      y[7] *
      (+(+4.768696390000000e+00 - Shift) - 1.809002200000000e+04 * invT +
       T * (1.946189240000000e-03 +
            T * (-4.046078300000000e-07 +
                 T * (4.815382125000000e-11 + T * (-2.451639800000000e-15))))) *
      0.0293996589639560;
    // species 13: CH2
    result +=
      y[13] *
      (+(+2.812729720000000e+00 - Shift) + 4.620734920000000e+04 * invT +
       T * (1.777156940000000e-03 +
            T * (-4.292284100000000e-07 +
                 T * (5.531843600000000e-11 + T * (-2.974762940000000e-15))))) *
      0.0712910814857061;
    // species 17: CH3OH
    result +=
      y[17] *
      (+(+2.717015300000000e+00 - Shift) - 2.576934090000000e+04 * invT +
       T * (6.076917650000000e-03 +
            T * (-1.673690103333333e-06 +
                 T * (2.526701750000000e-10 + T * (-1.636921646000000e-14))))) *
      0.0312090381374446;
  }

  // species with midpoint at T=2008.71 kelvin
  if (T < 2008.71) {
    // species 24: O2-
    result +=
      y[24] *
      (+(+3.102171800000000e+00 - Shift) - 6.807479300000000e+03 * invT +
       T * (1.399043750000000e-03 +
            T * (-7.550375333333334e-07 +
                 T * (2.172912925000000e-10 + T * (-2.544376800000000e-14))))) *
      0.0312514174667246;
  } else {
    // species 24: O2-
    result +=
      y[24] *
      (+(+4.259286700000000e+00 - Shift) - 7.242625200000000e+03 * invT +
       T * (1.123403600000000e-04 +
            T * (-1.713265166666666e-08 +
                 T * (1.838649450000000e-12 + T * (-7.711730400000001e-17))))) *
      0.0312514174667246;
  }

  // species with midpoint at T=3654.18 kelvin
  if (T < 3654.18) {
    // species 22: CHO+
    result +=
      y[22] *
      (+(+2.876276800000000e+00 - Shift) + 9.913002200000000e+04 * invT +
       T * (2.474301000000000e-03 +
            T * (-7.695102000000001e-07 +
                 T * (1.278043800000000e-10 + T * (-8.704126200000000e-15))))) *
      0.0344620203036721;
  } else {
    // species 22: CHO+
    result +=
      y[22] *
      (+(+6.915726500000000e+00 - Shift) + 9.612933300000000e+04 * invT +
       T * (8.315553500000000e-05 +
            T * (-6.158781000000000e-09 +
                 T * (2.271410725000000e-13 + T * (-3.290888200000000e-18))))) *
      0.0344620203036721;
  }

  // species with midpoint at T=5430.9 kelvin
  if (T < 5430.9) {
    // species 23: H3O+
    result +=
      y[23] *
      (+(+2.688523200000000e+00 - Shift) + 7.089026800000000e+04 * invT +
       T * (2.722682700000000e-03 +
            T * (-5.685188666666667e-07 +
                 T * (6.208323250000000e-11 + T * (-2.753888000000000e-15))))) *
      0.0525694600509701;
  } else {
    // species 23: H3O+
    result +=
      y[23] *
      (+(+8.950880300000000e+00 - Shift) + 6.448074900000000e+04 * invT +
       T * (1.264083400000000e-04 +
            T * (-8.198132333333333e-09 +
                 T * (2.719579500000000e-13 + T * (-3.618167400000001e-18))))) *
      0.0525694600509701;
  }

  // species with midpoint at T=27300 kelvin
  if (T < 27300) {
    // species 25: E
    result +=
      y[25] *
      (+(+2.500000000000000e+00 - Shift) - 7.453750000000000e+02 * invT +
       T * (-4.075130400000000e-18 +
            T * (4.343289000000000e-22 +
                 T * (-1.816208325000000e-26 + T * (2.613249400000000e-31))))) *
      1822.8884868472639482;
  } else {
    // species 25: E
    result +=
      y[25] *
      (+(+2.500000000000000e+00 - Shift) - 7.453750000000000e+02 * invT) *
      1822.8884868472639482;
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
  amrex::Real uml[26];                       //  temporary energy array
  amrex::Real RT = 8.31446261815324e+07 * T; // R*T
  speciesInternalEnergy(uml, T);

  // perform dot product
  for (int id = 0; id < 26; ++id) {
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

  // species with midpoint at T=700 kelvin
  if (T < 700) {
    // species 1: H2
    result_mean +=
      y[1] *
      (+(+2.642044380000000e+00 - Shift) - 9.432366140000000e+02 * invT +
       T * (2.747646370000000e-03 +
            T * (-4.238787800000000e-06 +
                 T * (3.218729325000000e-09 + T * (-9.400554980000000e-13))))) *
      0.4960317460317460;
    result_cap +=
      y[1] *
      (+(+2.642044380000000e+00 - Shift) +
       T * (5.495292740000000e-03 +
            T * (-1.271636340000000e-05 +
                 T * (1.287491730000000e-08 + T * (-4.700277490000000e-12))))) *
      0.4960317460317460;
    // species 3: O2
    result_mean +=
      y[3] *
      (+(+3.744039210000000e+00 - Shift) - 1.060698270000000e+03 * invT +
       T * (-1.398700735000000e-03 +
            T * (3.267075193333333e-06 +
                 T * (-2.581491075000000e-09 + T * (7.598624940000000e-13))))) *
      0.0312519532470779;
    result_cap +=
      y[3] *
      (+(+3.744039210000000e+00 - Shift) +
       T * (-2.797401470000000e-03 +
            T * (9.801225580000000e-06 +
                 T * (-1.032596430000000e-08 + T * (3.799312470000000e-12))))) *
      0.0312519532470779;
    // species 8: HO2
    result_mean +=
      y[8] *
      (+(+3.619942990000000e+00 - Shift) + 3.158982340000000e+02 * invT +
       T * (5.290285250000000e-04 +
            T * (1.688929803333333e-06 +
                 T * (-1.584501905000000e-09 + T * (4.831945620000000e-13))))) *
      0.0302975216627280;
    result_cap +=
      y[8] *
      (+(+3.619942990000000e+00 - Shift) +
       T * (1.058057050000000e-03 +
            T * (5.066789410000000e-06 +
                 T * (-6.338007620000000e-09 + T * (2.415972810000000e-12))))) *
      0.0302975216627280;
    // species 11: CH4
    result_mean +=
      y[11] *
      (+(+5.239673350000000e+00 - Shift) - 1.025263080000000e+04 * invT +
       T * (-7.341756150000000e-03 +
            T * (1.765775703333333e-05 +
                 T * (-1.354172055000000e-08 + T * (3.926371320000000e-12))))) *
      0.0623324814560868;
    result_cap +=
      y[11] *
      (+(+5.239673350000000e+00 - Shift) +
       T * (-1.468351230000000e-02 +
            T * (5.297327110000000e-05 +
                 T * (-5.416688220000000e-08 + T * (1.963185660000000e-11))))) *
      0.0623324814560868;
    // species 15: C
    result_mean +=
      y[15] *
      (+(+2.544951920000000e+00 - Shift) + 8.544341050000000e+04 * invT +
       T * (-1.238626405000000e-04 +
            T * (1.826727590000000e-07 +
                 T * (-1.371378125000000e-10 + T * (4.082346620000000e-14))))) *
      0.0832570144034635;
    result_cap +=
      y[15] *
      (+(+2.544951920000000e+00 - Shift) +
       T * (-2.477252810000000e-04 +
            T * (5.480182770000000e-07 +
                 T * (-5.485512500000000e-10 + T * (2.041173310000000e-13))))) *
      0.0832570144034635;
    // species 20: CH2O
    result_mean +=
      y[20] *
      (+(+4.326212960000000e+00 - Shift) - 1.432701690000000e+04 * invT +
       T * (-3.505759265000000e-03 +
            T * (1.050589870000000e-05 +
                 T * (-8.411965949999999e-09 + T * (2.469080460000000e-12))))) *
      0.0333044694598015;
    result_cap +=
      y[20] *
      (+(+4.326212960000000e+00 - Shift) +
       T * (-7.011518530000000e-03 +
            T * (3.151769610000000e-05 +
                 T * (-3.364786380000000e-08 + T * (1.234540230000000e-11))))) *
      0.0333044694598015;
  } else {
    // species 1: H2
    result_mean +=
      y[1] *
      (+(+3.781998810000000e+00 - Shift) - 1.102830230000000e+03 * invT +
       T * (-5.093662950000000e-04 +
            T * (4.140874433333334e-07 +
                 T * (-1.047529745000000e-10 + T * (9.510875860000000e-15))))) *
      0.4960317460317460;
    result_cap +=
      y[1] *
      (+(+3.781998810000000e+00 - Shift) +
       T * (-1.018732590000000e-03 +
            T * (1.242262330000000e-06 +
                 T * (-4.190118980000000e-10 + T * (4.755437930000000e-14))))) *
      0.4960317460317460;
    // species 3: O2
    result_mean +=
      y[3] *
      (+(+2.820124080000000e+00 - Shift) - 9.313501480000000e+02 * invT +
       T * (1.241056785000000e-03 +
            T * (-5.040069800000000e-07 +
                 T * (1.121390502500000e-10 + T * (-9.746113360000000e-15))))) *
      0.0312519532470779;
    result_cap +=
      y[3] *
      (+(+2.820124080000000e+00 - Shift) +
       T * (2.482113570000000e-03 +
            T * (-1.512020940000000e-06 +
                 T * (4.485562010000000e-10 + T * (-4.873056680000000e-14))))) *
      0.0312519532470779;
    // species 8: HO2
    result_mean +=
      y[8] *
      (+(+3.023918890000000e+00 - Shift) + 3.993416090000000e+02 * invT +
       T * (2.231954535000000e-03 +
            T * (-7.438216400000000e-07 +
                 T * (1.531776997500000e-10 + T * (-1.328532474000000e-14))))) *
      0.0302975216627280;
    result_cap +=
      y[8] *
      (+(+3.023918890000000e+00 - Shift) +
       T * (4.463909070000000e-03 +
            T * (-2.231464920000000e-06 +
                 T * (6.127107990000001e-10 + T * (-6.642662370000000e-14))))) *
      0.0302975216627280;
    // species 11: CH4
    result_mean +=
      y[11] *
      (+(+5.053464050000001e-01 - Shift) - 9.589825010000000e+03 * invT +
       T * (6.184892250000000e-03 +
            T * (-1.666026406666667e-06 +
                 T * (2.609819125000000e-10 + T * (-1.725794832000000e-14))))) *
      0.0623324814560868;
    result_cap +=
      y[11] *
      (+(+5.053464050000001e-01 - Shift) +
       T * (1.236978450000000e-02 +
            T * (-4.998079220000000e-06 +
                 T * (1.043927650000000e-09 + T * (-8.628974160000000e-14))))) *
      0.0623324814560868;
    // species 15: C
    result_mean +=
      y[15] *
      (+(+2.494725310000000e+00 - Shift) + 8.545044220000000e+04 * invT +
       T * (1.964197380000000e-05 +
            T * (-2.233383266666667e-08 +
                 T * (9.295467350000000e-12 + T * (-1.014613770000000e-15))))) *
      0.0832570144034635;
    result_cap +=
      y[15] *
      (+(+2.494725310000000e+00 - Shift) +
       T * (3.928394760000000e-05 +
            T * (-6.700149800000000e-08 +
                 T * (3.718186940000000e-11 + T * (-5.073068850000000e-15))))) *
      0.0832570144034635;
    // species 20: CH2O
    result_mean +=
      y[20] *
      (+(+1.333356520000000e+00 - Shift) - 1.390801700000000e+04 * invT +
       T * (5.045259150000000e-03 +
            T * (-1.709841873333333e-06 +
                 T * (3.135630175000000e-10 + T * (-2.392782180000000e-14))))) *
      0.0333044694598015;
    result_cap +=
      y[20] *
      (+(+1.333356520000000e+00 - Shift) +
       T * (1.009051830000000e-02 +
            T * (-5.129525620000000e-06 +
                 T * (1.254252070000000e-09 + T * (-1.196391090000000e-13))))) *
      0.0333044694598015;
  }

  // species with midpoint at T=720 kelvin
  if (T < 720) {
    // species 4: O
    result_mean +=
      y[4] *
      (+(+3.147992010000000e+00 - Shift) + 2.913091180000000e+04 * invT +
       T * (-1.555870325000000e-03 +
            T * (2.060459656666667e-06 +
                 T * (-1.409521995000000e-09 + T * (3.897320320000000e-13))))) *
      0.0625039064941559;
    result_cap +=
      y[4] *
      (+(+3.147992010000000e+00 - Shift) +
       T * (-3.111740650000000e-03 +
            T * (6.181378970000000e-06 +
                 T * (-5.638087980000000e-09 + T * (1.948660160000000e-12))))) *
      0.0625039064941559;
  } else {
    // species 4: O
    result_mean +=
      y[4] *
      (+(+2.625491430000000e+00 - Shift) + 2.920615190000000e+04 * invT +
       T * (-1.044798220000000e-04 +
            T * (4.463951533333333e-08 +
                 T * (-9.646897399999999e-12 + T * (8.778373779999999e-16))))) *
      0.0625039064941559;
    result_cap +=
      y[4] *
      (+(+2.625491430000000e+00 - Shift) +
       T * (-2.089596440000000e-04 +
            T * (1.339185460000000e-07 +
                 T * (-3.858758960000000e-11 + T * (4.389186890000000e-15))))) *
      0.0625039064941559;
  }

  // species with midpoint at T=770 kelvin
  if (T < 770) {
    // species 21: HCO
    result_mean +=
      y[21] *
      (+(+4.034839790000000e+00 - Shift) + 3.836363920000000e+03 * invT +
       T * (-1.079184320000000e-03 +
            T * (3.941129166666667e-06 +
                 T * (-2.961485150000000e-09 + T * (8.011879080000000e-13))))) *
      0.0344613688055690;
    result_cap +=
      y[21] *
      (+(+4.034839790000000e+00 - Shift) +
       T * (-2.158368640000000e-03 +
            T * (1.182338750000000e-05 +
                 T * (-1.184594060000000e-08 + T * (4.005939540000000e-12))))) *
      0.0344613688055690;
  } else {
    // species 21: HCO
    result_mean +=
      y[21] *
      (+(+2.600493180000000e+00 - Shift) + 4.057253300000000e+03 * invT +
       T * (2.646391290000000e-03 +
            T * (-8.972807033333333e-07 +
                 T * (1.803394495000000e-10 + T * (-1.487042818000000e-14))))) *
      0.0344613688055690;
    result_cap +=
      y[21] *
      (+(+2.600493180000000e+00 - Shift) +
       T * (5.292782580000000e-03 +
            T * (-2.691842110000000e-06 +
                 T * (7.213577980000000e-10 + T * (-7.435214090000000e-14))))) *
      0.0344613688055690;
  }

  // species with midpoint at T=860 kelvin
  if (T < 860) {
    // species 2: H
    result_mean +=
      y[2] *
      (+(+2.499505440000000e+00 - Shift) + 2.547378660000000e+04 * invT +
       T * (1.495820230000000e-06 +
            T * (-1.975865863333333e-09 +
                 T * (1.219525412500000e-12 + T * (-2.910786400000000e-16))))) *
      0.9920634920634921;
    result_cap +=
      y[2] *
      (+(+2.499505440000000e+00 - Shift) +
       T * (2.991640460000000e-06 +
            T * (-5.927597590000000e-09 +
                 T * (4.878101650000000e-12 + T * (-1.455393200000000e-15))))) *
      0.9920634920634921;
  } else {
    // species 2: H
    result_mean +=
      y[2] *
      (+(+2.500314930000000e+00 - Shift) + 2.547364740000000e+04 * invT +
       T * (-3.867034140000000e-07 +
            T * (2.131151153333333e-10 +
                 T * (-5.313794775000000e-14 + T * (4.889583820000000e-18))))) *
      0.9920634920634921;
    result_cap +=
      y[2] *
      (+(+2.500314930000000e+00 - Shift) +
       T * (-7.734068280000000e-07 +
            T * (6.393453460000000e-10 +
                 T * (-2.125517910000000e-13 + T * (2.444791910000000e-17))))) *
      0.9920634920634921;
  }

  // species with midpoint at T=960 kelvin
  if (T < 960) {
    // species 9: CO
    result_mean +=
      y[9] *
      (+(+3.757238910000000e+00 - Shift) - 1.435755300000000e+04 * invT +
       T * (-1.072326205000000e-03 +
            T * (1.806930016666667e-06 +
                 T * (-1.042564907500000e-09 + T * (2.238022540000000e-13))))) *
      0.0357015351660121;
    result_cap +=
      y[9] *
      (+(+3.757238910000000e+00 - Shift) +
       T * (-2.144652410000000e-03 +
            T * (5.420790050000000e-06 +
                 T * (-4.170259630000000e-09 + T * (1.119011270000000e-12))))) *
      0.0357015351660121;
  } else {
    // species 9: CO
    result_mean +=
      y[9] *
      (+(+2.792553810000000e+00 - Shift) - 1.417233350000000e+04 * invT +
       T * (9.374344300000000e-04 +
            T * (-2.865706420000000e-07 +
                 T * (4.780001750000000e-11 + T * (-3.357105720000000e-15))))) *
      0.0357015351660121;
    result_cap +=
      y[9] *
      (+(+2.792553810000000e+00 - Shift) +
       T * (1.874868860000000e-03 +
            T * (-8.597119260000000e-07 +
                 T * (1.912000700000000e-10 + T * (-1.678552860000000e-14))))) *
      0.0357015351660121;
  }

  // species with midpoint at T=970 kelvin
  if (T < 970) {
    // species 14: CH2(S)
    result_mean +=
      y[14] *
      (+(+4.181854340000000e+00 - Shift) + 5.036694070000000e+04 * invT +
       T * (-1.105671570000000e-03 +
            T * (2.571758470000000e-06 +
                 T * (-1.489875952500000e-09 + T * (3.166292560000000e-13))))) *
      0.0712910814857061;
    result_cap +=
      y[14] *
      (+(+4.181854340000000e+00 - Shift) +
       T * (-2.211343140000000e-03 +
            T * (7.715275410000000e-06 +
                 T * (-5.959503810000000e-09 + T * (1.583146280000000e-12))))) *
      0.0712910814857061;
  } else {
    // species 14: CH2(S)
    result_mean +=
      y[14] *
      (+(+2.759342990000000e+00 - Shift) + 5.064290790000000e+04 * invT +
       T * (1.827341535000000e-03 +
            T * (-4.519663800000000e-07 +
                 T * (6.874510274999999e-11 + T * (-4.735909440000000e-15))))) *
      0.0712910814857061;
    result_cap +=
      y[14] *
      (+(+2.759342990000000e+00 - Shift) +
       T * (3.654683070000000e-03 +
            T * (-1.355899140000000e-06 +
                 T * (2.749804110000000e-10 + T * (-2.367954720000000e-14))))) *
      0.0712910814857061;
  }

  // species with midpoint at T=1050 kelvin
  if (T < 1050) {
    // species 0: N2
    result_mean +=
      y[0] *
      (+(+3.731006820000000e+00 - Shift) - 1.062874260000000e+03 * invT +
       T * (-9.157986500000000e-04 +
            T * (1.441082206666666e-06 +
                 T * (-7.609453775000000e-10 + T * (1.492143124000000e-13))))) *
      0.0356964374955379;
    result_cap +=
      y[0] *
      (+(+3.731006820000000e+00 - Shift) +
       T * (-1.831597300000000e-03 +
            T * (4.323246620000000e-06 +
                 T * (-3.043781510000000e-09 + T * (7.460715620000000e-13))))) *
      0.0356964374955379;
  } else {
    // species 0: N2
    result_mean +=
      y[0] *
      (+(+2.811660730000000e+00 - Shift) - 8.698115790000001e+02 * invT +
       T * (8.353367650000000e-04 +
            T * (-2.266658093333333e-07 +
                 T * (3.322034475000000e-11 + T * (-2.055348840000000e-15))))) *
      0.0356964374955379;
    result_cap +=
      y[0] *
      (+(+2.811660730000000e+00 - Shift) +
       T * (1.670673530000000e-03 +
            T * (-6.799974280000000e-07 +
                 T * (1.328813790000000e-10 + T * (-1.027674420000000e-14))))) *
      0.0356964374955379;
  }

  // species with midpoint at T=1060 kelvin
  if (T < 1060) {
    // species 12: CH3
    result_mean +=
      y[12] *
      (+(+3.478293100000000e+00 - Shift) + 1.643995160000000e+04 * invT +
       T * (1.773823865000000e-03 +
            T * (4.913614666666666e-07 +
                 T * (-4.859398875000000e-10 + T * (1.043842464000000e-13))))) *
      0.0665114732291320;
    result_cap +=
      y[12] *
      (+(+3.478293100000000e+00 - Shift) +
       T * (3.547647730000000e-03 +
            T * (1.474084400000000e-06 +
                 T * (-1.943759550000000e-09 + T * (5.219212320000000e-13))))) *
      0.0665114732291320;
  } else {
    // species 12: CH3
    result_mean +=
      y[12] *
      (+(+2.788051040000000e+00 - Shift) + 1.658628290000000e+04 * invT +
       T * (3.076167385000000e-03 +
            T * (-7.372644966666667e-07 +
                 T * (9.360066200000000e-11 + T * (-4.963026980000000e-15))))) *
      0.0665114732291320;
    result_cap +=
      y[12] *
      (+(+2.788051040000000e+00 - Shift) +
       T * (6.152334770000000e-03 +
            T * (-2.211793490000000e-06 +
                 T * (3.744026480000000e-10 + T * (-2.481513490000000e-14))))) *
      0.0665114732291320;
  }

  // species with midpoint at T=1360 kelvin
  if (T < 1360) {
    // species 19: CH2OH
    result_mean +=
      y[19] *
      (+(+2.348215790000000e+00 - Shift) - 3.302221060000000e+03 * invT +
       T * (6.980008400000000e-03 +
            T * (-3.621073533333334e-06 +
                 T * (1.156246040000000e-09 + T * (-1.616998324000000e-13))))) *
      0.0322227234645872;
    result_cap +=
      y[19] *
      (+(+2.348215790000000e+00 - Shift) +
       T * (1.396001680000000e-02 +
            T * (-1.086322060000000e-05 +
                 T * (4.624984160000000e-09 + T * (-8.084991620000000e-13))))) *
      0.0322227234645872;
  } else {
    // species 19: CH2OH
    result_mean +=
      y[19] *
      (+(+5.045349500000000e+00 - Shift) - 4.035841430000000e+03 * invT +
       T * (3.013635295000000e-03 +
            T * (-7.046227366666666e-07 +
                 T * (8.402147625000000e-11 + T * (-4.019749640000000e-15))))) *
      0.0322227234645872;
    result_cap +=
      y[19] *
      (+(+5.045349500000000e+00 - Shift) +
       T * (6.027270590000000e-03 +
            T * (-2.113868210000000e-06 +
                 T * (3.360859050000000e-10 + T * (-2.009874820000000e-14))))) *
      0.0322227234645872;
  }

  // species with midpoint at T=1420 kelvin
  if (T < 1420) {
    // species 5: H2O
    result_mean +=
      y[5] *
      (+(+4.060611720000000e+00 - Shift) - 3.028313140000000e+04 * invT +
       T * (-4.329035945000000e-04 +
            T * (1.081365093333333e-06 +
                 T * (-4.506076975000000e-10 + T * (6.649665860000001e-14))))) *
      0.0555092978073827;
    result_cap +=
      y[5] *
      (+(+4.060611720000000e+00 - Shift) +
       T * (-8.658071890000000e-04 +
            T * (3.244095280000000e-06 +
                 T * (-1.802430790000000e-09 + T * (3.324832930000000e-13))))) *
      0.0555092978073827;
  } else {
    // species 5: H2O
    result_mean +=
      y[5] *
      (+(+2.667770750000000e+00 - Shift) - 2.988756450000000e+04 * invT +
       T * (1.528844245000000e-03 +
            T * (-3.001474703333333e-07 +
                 T * (3.584038800000000e-11 + T * (-2.017156340000000e-15))))) *
      0.0555092978073827;
    result_cap +=
      y[5] *
      (+(+2.667770750000000e+00 - Shift) +
       T * (3.057688490000000e-03 +
            T * (-9.004424110000000e-07 +
                 T * (1.433615520000000e-10 + T * (-1.008578170000000e-14))))) *
      0.0555092978073827;
  }

  // species with midpoint at T=1450 kelvin
  if (T < 1450) {
    // species 10: CO2
    result_mean +=
      y[10] *
      (+(+2.316843470000000e+00 - Shift) - 4.836260670000000e+04 * invT +
       T * (4.613775180000000e-03 +
            T * (-2.585513643333333e-06 +
                 T * (8.205634000000000e-10 + T * (-1.097444964000000e-13))))) *
      0.0227226249176305;
    result_cap +=
      y[10] *
      (+(+2.316843470000000e+00 - Shift) +
       T * (9.227550360000000e-03 +
            T * (-7.756540929999999e-06 +
                 T * (3.282253600000000e-09 + T * (-5.487224820000000e-13))))) *
      0.0227226249176305;
  } else {
    // species 10: CO2
    result_mean +=
      y[10] *
      (+(+4.708764680000000e+00 - Shift) - 4.905626390000000e+04 * invT +
       T * (1.314573520000000e-03 +
            T * (-3.102021540000000e-07 +
                 T * (3.597323000000000e-11 + T * (-1.525162828000000e-15))))) *
      0.0227226249176305;
    result_cap +=
      y[10] *
      (+(+4.708764680000000e+00 - Shift) +
       T * (2.629147040000000e-03 +
            T * (-9.306064620000000e-07 +
                 T * (1.438929200000000e-10 + T * (-7.625814139999999e-15))))) *
      0.0227226249176305;
  }

  // species with midpoint at T=1590 kelvin
  if (T < 1590) {
    // species 16: CH
    result_mean +=
      y[16] *
      (+(+3.772643320000000e+00 - Shift) + 7.063124920000001e+04 * invT +
       T * (-7.927367500000000e-04 +
            T * (9.450407933333333e-07 +
                 T * (-3.403651450000000e-10 + T * (4.479906640000000e-14))))) *
      0.0768108149627468;
    result_cap +=
      y[16] *
      (+(+3.772643320000000e+00 - Shift) +
       T * (-1.585473500000000e-03 +
            T * (2.835122380000000e-06 +
                 T * (-1.361460580000000e-09 + T * (2.239953320000000e-13))))) *
      0.0768108149627468;
  } else {
    // species 16: CH
    result_mean +=
      y[16] *
      (+(+2.279901280000000e+00 - Shift) + 7.110594120000000e+04 * invT +
       T * (1.084926190000000e-03 +
            T * (-2.358792950000000e-07 +
                 T * (3.099337350000000e-11 + T * (-1.912697030000000e-15))))) *
      0.0768108149627468;
    result_cap +=
      y[16] *
      (+(+2.279901280000000e+00 - Shift) +
       T * (2.169852380000000e-03 +
            T * (-7.076378850000000e-07 +
                 T * (1.239734940000000e-10 + T * (-9.563485150000000e-15))))) *
      0.0768108149627468;
  }

  // species with midpoint at T=1700 kelvin
  if (T < 1700) {
    // species 6: OH
    result_mean +=
      y[6] *
      (+(+3.913546310000000e+00 - Shift) + 3.400050470000000e+03 * invT +
       T * (-8.313796300000000e-04 +
            T * (7.697334299999999e-07 +
                 T * (-2.558987700000000e-10 + T * (3.176592580000000e-14))))) *
      0.0587993179279120;
    result_cap +=
      y[6] *
      (+(+3.913546310000000e+00 - Shift) +
       T * (-1.662759260000000e-03 +
            T * (2.309200290000000e-06 +
                 T * (-1.023595080000000e-09 + T * (1.588296290000000e-13))))) *
      0.0587993179279120;
  } else {
    // species 6: OH
    result_mean +=
      y[6] *
      (+(+2.498673690000000e+00 - Shift) + 3.881107160000000e+03 * invT +
       T * (8.331763950000000e-04 +
            T * (-2.094171720000000e-07 +
                 T * (3.208670150000000e-11 + T * (-2.114717880000000e-15))))) *
      0.0587993179279120;
    result_cap +=
      y[6] *
      (+(+2.498673690000000e+00 - Shift) +
       T * (1.666352790000000e-03 +
            T * (-6.282515160000000e-07 +
                 T * (1.283468060000000e-10 + T * (-1.057358940000000e-14))))) *
      0.0587993179279120;
  }

  // species with midpoint at T=1740 kelvin
  if (T < 1740) {
    // species 18: CH3O
    result_mean +=
      y[18] *
      (+(+8.896609850000000e-01 - Shift) + 1.603161210000000e+03 * invT +
       T * (8.505988350000000e-03 +
            T * (-3.793578366666667e-06 +
                 T * (9.707023200000000e-10 + T * (-1.065682958000000e-13))))) *
      0.0322227234645872;
    result_cap +=
      y[18] *
      (+(+8.896609850000000e-01 - Shift) +
       T * (1.701197670000000e-02 +
            T * (-1.138073510000000e-05 +
                 T * (3.882809280000000e-09 + T * (-5.328414790000000e-13))))) *
      0.0322227234645872;
  } else {
    // species 18: CH3O
    result_mean +=
      y[18] *
      (+(+5.722380620000000e+00 - Shift) - 7.862522250000001e+01 * invT +
       T * (2.951138185000000e-03 +
            T * (-6.011357333333334e-07 +
                 T * (5.333375225000000e-11 + T * (-1.123632818000000e-15))))) *
      0.0322227234645872;
    result_cap +=
      y[18] *
      (+(+5.722380620000000e+00 - Shift) +
       T * (5.902276370000000e-03 +
            T * (-1.803407200000000e-06 +
                 T * (2.133350090000000e-10 + T * (-5.618164090000000e-15))))) *
      0.0322227234645872;
  }

  // species with midpoint at T=1800 kelvin
  if (T < 1800) {
    // species 7: H2O2
    result_mean +=
      y[7] *
      (+(+3.347742240000000e+00 - Shift) - 1.757847850000000e+04 * invT +
       T * (3.525027185000000e-03 +
            T * (-1.281740020000000e-06 +
                 T * (2.918016525000000e-10 + T * (-2.952362099999999e-14))))) *
      0.0293996589639560;
    result_cap +=
      y[7] *
      (+(+3.347742240000000e+00 - Shift) +
       T * (7.050054370000000e-03 +
            T * (-3.845220060000000e-06 +
                 T * (1.167206610000000e-09 + T * (-1.476181050000000e-13))))) *
      0.0293996589639560;
    // species 13: CH2
    result_mean +=
      y[13] *
      (+(+3.764894600000000e+00 - Shift) + 4.586456990000000e+04 * invT +
       T * (7.191959550000000e-04 +
            T * (1.585276923333333e-07 +
                 T * (-1.079471477500000e-10 + T * (1.516585748000000e-14))))) *
      0.0712910814857061;
    result_cap +=
      y[13] *
      (+(+3.764894600000000e+00 - Shift) +
       T * (1.438391910000000e-03 +
            T * (4.755830770000000e-07 +
                 T * (-4.317885910000000e-10 + T * (7.582928740000000e-14))))) *
      0.0712910814857061;
    // species 17: CH3OH
    result_mean +=
      y[17] *
      (+(+8.473304790000000e-01 - Shift) - 2.509625440000000e+04 * invT +
       T * (8.154345200000000e-03 +
            T * (-2.827816536666666e-06 +
                 T * (5.732608525000000e-10 + T * (-5.199040260000000e-14))))) *
      0.0312090381374446;
    result_cap +=
      y[17] *
      (+(+8.473304790000000e-01 - Shift) +
       T * (1.630869040000000e-02 +
            T * (-8.483449609999999e-06 +
                 T * (2.293043410000000e-09 + T * (-2.599520130000000e-13))))) *
      0.0312090381374446;
  } else {
    // species 7: H2O2
    result_mean +=
      y[7] *
      (+(+4.768696390000000e+00 - Shift) - 1.809002200000000e+04 * invT +
       T * (1.946189240000000e-03 +
            T * (-4.046078300000000e-07 +
                 T * (4.815382125000000e-11 + T * (-2.451639800000000e-15))))) *
      0.0293996589639560;
    result_cap +=
      y[7] *
      (+(+4.768696390000000e+00 - Shift) +
       T * (3.892378480000000e-03 +
            T * (-1.213823490000000e-06 +
                 T * (1.926152850000000e-10 + T * (-1.225819900000000e-14))))) *
      0.0293996589639560;
    // species 13: CH2
    result_mean +=
      y[13] *
      (+(+2.812729720000000e+00 - Shift) + 4.620734920000000e+04 * invT +
       T * (1.777156940000000e-03 +
            T * (-4.292284100000000e-07 +
                 T * (5.531843600000000e-11 + T * (-2.974762940000000e-15))))) *
      0.0712910814857061;
    result_cap +=
      y[13] *
      (+(+2.812729720000000e+00 - Shift) +
       T * (3.554313880000000e-03 +
            T * (-1.287685230000000e-06 +
                 T * (2.212737440000000e-10 + T * (-1.487381470000000e-14))))) *
      0.0712910814857061;
    // species 17: CH3OH
    result_mean +=
      y[17] *
      (+(+2.717015300000000e+00 - Shift) - 2.576934090000000e+04 * invT +
       T * (6.076917650000000e-03 +
            T * (-1.673690103333333e-06 +
                 T * (2.526701750000000e-10 + T * (-1.636921646000000e-14))))) *
      0.0312090381374446;
    result_cap +=
      y[17] *
      (+(+2.717015300000000e+00 - Shift) +
       T * (1.215383530000000e-02 +
            T * (-5.021070310000000e-06 +
                 T * (1.010680700000000e-09 + T * (-8.184608230000000e-14))))) *
      0.0312090381374446;
  }

  // species with midpoint at T=2008.71 kelvin
  if (T < 2008.71) {
    // species 24: O2-
    result_mean +=
      y[24] *
      (+(+3.102171800000000e+00 - Shift) - 6.807479300000000e+03 * invT +
       T * (1.399043750000000e-03 +
            T * (-7.550375333333334e-07 +
                 T * (2.172912925000000e-10 + T * (-2.544376800000000e-14))))) *
      0.0312514174667246;
    result_cap +=
      y[24] *
      (+(+3.102171800000000e+00 - Shift) +
       T * (2.798087500000000e-03 +
            T * (-2.265112600000000e-06 +
                 T * (8.691651700000000e-10 + T * (-1.272188400000000e-13))))) *
      0.0312514174667246;
  } else {
    // species 24: O2-
    result_mean +=
      y[24] *
      (+(+4.259286700000000e+00 - Shift) - 7.242625200000000e+03 * invT +
       T * (1.123403600000000e-04 +
            T * (-1.713265166666666e-08 +
                 T * (1.838649450000000e-12 + T * (-7.711730400000001e-17))))) *
      0.0312514174667246;
    result_cap +=
      y[24] *
      (+(+4.259286700000000e+00 - Shift) +
       T * (2.246807200000000e-04 +
            T * (-5.139795500000000e-08 +
                 T * (7.354597800000001e-12 + T * (-3.855865200000000e-16))))) *
      0.0312514174667246;
  }

  // species with midpoint at T=3654.18 kelvin
  if (T < 3654.18) {
    // species 22: CHO+
    result_mean +=
      y[22] *
      (+(+2.876276800000000e+00 - Shift) + 9.913002200000000e+04 * invT +
       T * (2.474301000000000e-03 +
            T * (-7.695102000000001e-07 +
                 T * (1.278043800000000e-10 + T * (-8.704126200000000e-15))))) *
      0.0344620203036721;
    result_cap +=
      y[22] *
      (+(+2.876276800000000e+00 - Shift) +
       T * (4.948602000000000e-03 +
            T * (-2.308530600000000e-06 +
                 T * (5.112175200000000e-10 + T * (-4.352063100000000e-14))))) *
      0.0344620203036721;
  } else {
    // species 22: CHO+
    result_mean +=
      y[22] *
      (+(+6.915726500000000e+00 - Shift) + 9.612933300000000e+04 * invT +
       T * (8.315553500000000e-05 +
            T * (-6.158781000000000e-09 +
                 T * (2.271410725000000e-13 + T * (-3.290888200000000e-18))))) *
      0.0344620203036721;
    result_cap +=
      y[22] *
      (+(+6.915726500000000e+00 - Shift) +
       T * (1.663110700000000e-04 +
            T * (-1.847634300000000e-08 +
                 T * (9.085642900000000e-13 + T * (-1.645444100000000e-17))))) *
      0.0344620203036721;
  }

  // species with midpoint at T=5430.9 kelvin
  if (T < 5430.9) {
    // species 23: H3O+
    result_mean +=
      y[23] *
      (+(+2.688523200000000e+00 - Shift) + 7.089026800000000e+04 * invT +
       T * (2.722682700000000e-03 +
            T * (-5.685188666666667e-07 +
                 T * (6.208323250000000e-11 + T * (-2.753888000000000e-15))))) *
      0.0525694600509701;
    result_cap +=
      y[23] *
      (+(+2.688523200000000e+00 - Shift) +
       T * (5.445365400000000e-03 +
            T * (-1.705556600000000e-06 +
                 T * (2.483329300000000e-10 + T * (-1.376944000000000e-14))))) *
      0.0525694600509701;
  } else {
    // species 23: H3O+
    result_mean +=
      y[23] *
      (+(+8.950880300000000e+00 - Shift) + 6.448074900000000e+04 * invT +
       T * (1.264083400000000e-04 +
            T * (-8.198132333333333e-09 +
                 T * (2.719579500000000e-13 + T * (-3.618167400000001e-18))))) *
      0.0525694600509701;
    result_cap +=
      y[23] *
      (+(+8.950880300000000e+00 - Shift) +
       T * (2.528166800000000e-04 +
            T * (-2.459439700000000e-08 +
                 T * (1.087831800000000e-12 + T * (-1.809083700000000e-17))))) *
      0.0525694600509701;
  }

  // species with midpoint at T=27300 kelvin
  if (T < 27300) {
    // species 25: E
    result_mean +=
      y[25] *
      (+(+2.500000000000000e+00 - Shift) - 7.453750000000000e+02 * invT +
       T * (-4.075130400000000e-18 +
            T * (4.343289000000000e-22 +
                 T * (-1.816208325000000e-26 + T * (2.613249400000000e-31))))) *
      1822.8884868472639482;
    result_cap +=
      y[25] *
      (+(+2.500000000000000e+00 - Shift) +
       T * (-8.150260800000000e-18 +
            T * (1.302986700000000e-21 +
                 T * (-7.264833300000000e-26 + T * (1.306624700000000e-30))))) *
      1822.8884868472639482;
  } else {
    // species 25: E
    result_mean +=
      y[25] *
      (+(+2.500000000000000e+00 - Shift) - 7.453750000000000e+02 * invT) *
      1822.8884868472639482;
    result_cap +=
      y[25] * (+(+2.500000000000000e+00 - Shift)) * 1822.8884868472639482;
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
  amrex::Real sor[26]; //  temporary storage
  speciesEntropy(sor, T);

  // Compute Eq 42
  for (int id = 0; id < 26; ++id) {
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
  amrex::Real sor[26]; //  temporary storage
  amrex::Real x[26];   //  need a ytx conversion
  amrex::Real YOW = 0; // See Eq 4, 6 in CK Manual

  // Compute inverse of mean molecular wt first
  for (int i = 0; i < 26; i++) {
    YOW += y[i] * imw(i);
  }
  // Now compute y to x conversion
  x[0] = y[0] / (2.8013999999999999e+01 * YOW);
  x[1] = y[1] / (2.0160000000000000e+00 * YOW);
  x[2] = y[2] / (1.0080000000000000e+00 * YOW);
  x[3] = y[3] / (3.1998000000000001e+01 * YOW);
  x[4] = y[4] / (1.5999000000000001e+01 * YOW);
  x[5] = y[5] / (1.8015000000000001e+01 * YOW);
  x[6] = y[6] / (1.7007000000000001e+01 * YOW);
  x[7] = y[7] / (3.4014000000000003e+01 * YOW);
  x[8] = y[8] / (3.3006000000000000e+01 * YOW);
  x[9] = y[9] / (2.8009999999999998e+01 * YOW);
  x[10] = y[10] / (4.4009000000000000e+01 * YOW);
  x[11] = y[11] / (1.6042999999999999e+01 * YOW);
  x[12] = y[12] / (1.5035000000000000e+01 * YOW);
  x[13] = y[13] / (1.4026999999999999e+01 * YOW);
  x[14] = y[14] / (1.4026999999999999e+01 * YOW);
  x[15] = y[15] / (1.2010999999999999e+01 * YOW);
  x[16] = y[16] / (1.3018999999999998e+01 * YOW);
  x[17] = y[17] / (3.2042000000000002e+01 * YOW);
  x[18] = y[18] / (3.1033999999999999e+01 * YOW);
  x[19] = y[19] / (3.1033999999999999e+01 * YOW);
  x[20] = y[20] / (3.0026000000000000e+01 * YOW);
  x[21] = y[21] / (2.9018000000000001e+01 * YOW);
  x[22] = y[22] / (2.9017451420091128e+01 * YOW);
  x[23] = y[23] / (1.9022451420091127e+01 * YOW);
  x[24] = y[24] / (3.1998548579908874e+01 * YOW);
  x[25] = y[25] / (5.4857990887282834e-04 * YOW);
  speciesEntropy(sor, T);
  // Perform computation in Eq 42 and 43
  for (int i = 0; i < 26; i++) {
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
  XW += x[0] * 2.8013999999999999e+01;     // N2
  XW += x[1] * 2.0160000000000000e+00;     // H2
  XW += x[2] * 1.0080000000000000e+00;     // H
  XW += x[3] * 3.1998000000000001e+01;     // O2
  XW += x[4] * 1.5999000000000001e+01;     // O
  XW += x[5] * 1.8015000000000001e+01;     // H2O
  XW += x[6] * 1.7007000000000001e+01;     // OH
  XW += x[7] * 3.4014000000000003e+01;     // H2O2
  XW += x[8] * 3.3006000000000000e+01;     // HO2
  XW += x[9] * 2.8009999999999998e+01;     // CO
  XW += x[10] * 4.4009000000000000e+01;    // CO2
  XW += x[11] * 1.6042999999999999e+01;    // CH4
  XW += x[12] * 1.5035000000000000e+01;    // CH3
  XW += x[13] * 1.4026999999999999e+01;    // CH2
  XW += x[14] * 1.4026999999999999e+01;    // CH2(S)
  XW += x[15] * 1.2010999999999999e+01;    // C
  XW += x[16] * 1.3018999999999998e+01;    // CH
  XW += x[17] * 3.2042000000000002e+01;    // CH3OH
  XW += x[18] * 3.1033999999999999e+01;    // CH3O
  XW += x[19] * 3.1033999999999999e+01;    // CH2OH
  XW += x[20] * 3.0026000000000000e+01;    // CH2O
  XW += x[21] * 2.9018000000000001e+01;    // HCO
  XW += x[22] * 2.9017451420091128e+01;    // CHO+
  XW += x[23] * 1.9022451420091127e+01;    // H3O+
  XW += x[24] * 3.1998548579908874e+01;    // O2-
  XW += x[25] * 5.4857990887282834e-04;    // E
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

  for (int i = 0; i < 26; i++) {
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
  W += c[0] * 2.8013999999999999e+01;  // N2
  W += c[1] * 2.0160000000000000e+00;  // H2
  W += c[2] * 1.0080000000000000e+00;  // H
  W += c[3] * 3.1998000000000001e+01;  // O2
  W += c[4] * 1.5999000000000001e+01;  // O
  W += c[5] * 1.8015000000000001e+01;  // H2O
  W += c[6] * 1.7007000000000001e+01;  // OH
  W += c[7] * 3.4014000000000003e+01;  // H2O2
  W += c[8] * 3.3006000000000000e+01;  // HO2
  W += c[9] * 2.8009999999999998e+01;  // CO
  W += c[10] * 4.4009000000000000e+01; // CO2
  W += c[11] * 1.6042999999999999e+01; // CH4
  W += c[12] * 1.5035000000000000e+01; // CH3
  W += c[13] * 1.4026999999999999e+01; // CH2
  W += c[14] * 1.4026999999999999e+01; // CH2(S)
  W += c[15] * 1.2010999999999999e+01; // C
  W += c[16] * 1.3018999999999998e+01; // CH
  W += c[17] * 3.2042000000000002e+01; // CH3OH
  W += c[18] * 3.1033999999999999e+01; // CH3O
  W += c[19] * 3.1033999999999999e+01; // CH2OH
  W += c[20] * 3.0026000000000000e+01; // CH2O
  W += c[21] * 2.9018000000000001e+01; // HCO
  W += c[22] * 2.9017451420091128e+01; // CHO+
  W += c[23] * 1.9022451420091127e+01; // H3O+
  W += c[24] * 3.1998548579908874e+01; // O2-
  W += c[25] * 5.4857990887282834e-04; // E

  for (int id = 0; id < 26; ++id) {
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
  XW += x[0] * 2.8013999999999999e+01;       // N2
  XW += x[1] * 2.0160000000000000e+00;       // H2
  XW += x[2] * 1.0080000000000000e+00;       // H
  XW += x[3] * 3.1998000000000001e+01;       // O2
  XW += x[4] * 1.5999000000000001e+01;       // O
  XW += x[5] * 1.8015000000000001e+01;       // H2O
  XW += x[6] * 1.7007000000000001e+01;       // OH
  XW += x[7] * 3.4014000000000003e+01;       // H2O2
  XW += x[8] * 3.3006000000000000e+01;       // HO2
  XW += x[9] * 2.8009999999999998e+01;       // CO
  XW += x[10] * 4.4009000000000000e+01;      // CO2
  XW += x[11] * 1.6042999999999999e+01;      // CH4
  XW += x[12] * 1.5035000000000000e+01;      // CH3
  XW += x[13] * 1.4026999999999999e+01;      // CH2
  XW += x[14] * 1.4026999999999999e+01;      // CH2(S)
  XW += x[15] * 1.2010999999999999e+01;      // C
  XW += x[16] * 1.3018999999999998e+01;      // CH
  XW += x[17] * 3.2042000000000002e+01;      // CH3OH
  XW += x[18] * 3.1033999999999999e+01;      // CH3O
  XW += x[19] * 3.1033999999999999e+01;      // CH2OH
  XW += x[20] * 3.0026000000000000e+01;      // CH2O
  XW += x[21] * 2.9018000000000001e+01;      // HCO
  XW += x[22] * 2.9017451420091128e+01;      // CHO+
  XW += x[23] * 1.9022451420091127e+01;      // H3O+
  XW += x[24] * 3.1998548579908874e+01;      // O2-
  XW += x[25] * 5.4857990887282834e-04;      // E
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

  for (int i = 0; i < 26; i++) {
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
  W += c[0] * 2.8013999999999999e+01;  // N2
  W += c[1] * 2.0160000000000000e+00;  // H2
  W += c[2] * 1.0080000000000000e+00;  // H
  W += c[3] * 3.1998000000000001e+01;  // O2
  W += c[4] * 1.5999000000000001e+01;  // O
  W += c[5] * 1.8015000000000001e+01;  // H2O
  W += c[6] * 1.7007000000000001e+01;  // OH
  W += c[7] * 3.4014000000000003e+01;  // H2O2
  W += c[8] * 3.3006000000000000e+01;  // HO2
  W += c[9] * 2.8009999999999998e+01;  // CO
  W += c[10] * 4.4009000000000000e+01; // CO2
  W += c[11] * 1.6042999999999999e+01; // CH4
  W += c[12] * 1.5035000000000000e+01; // CH3
  W += c[13] * 1.4026999999999999e+01; // CH2
  W += c[14] * 1.4026999999999999e+01; // CH2(S)
  W += c[15] * 1.2010999999999999e+01; // C
  W += c[16] * 1.3018999999999998e+01; // CH
  W += c[17] * 3.2042000000000002e+01; // CH3OH
  W += c[18] * 3.1033999999999999e+01; // CH3O
  W += c[19] * 3.1033999999999999e+01; // CH2OH
  W += c[20] * 3.0026000000000000e+01; // CH2O
  W += c[21] * 2.9018000000000001e+01; // HCO
  W += c[22] * 2.9017451420091128e+01; // CHO+
  W += c[23] * 1.9022451420091127e+01; // H3O+
  W += c[24] * 3.1998548579908874e+01; // O2-
  W += c[25] * 5.4857990887282834e-04; // E

  for (int id = 0; id < 26; ++id) {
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

  for (int i = 0; i < 26; i++) {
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
  XW += x[0] * 2.8013999999999999e+01;  // N2
  XW += x[1] * 2.0160000000000000e+00;  // H2
  XW += x[2] * 1.0080000000000000e+00;  // H
  XW += x[3] * 3.1998000000000001e+01;  // O2
  XW += x[4] * 1.5999000000000001e+01;  // O
  XW += x[5] * 1.8015000000000001e+01;  // H2O
  XW += x[6] * 1.7007000000000001e+01;  // OH
  XW += x[7] * 3.4014000000000003e+01;  // H2O2
  XW += x[8] * 3.3006000000000000e+01;  // HO2
  XW += x[9] * 2.8009999999999998e+01;  // CO
  XW += x[10] * 4.4009000000000000e+01; // CO2
  XW += x[11] * 1.6042999999999999e+01; // CH4
  XW += x[12] * 1.5035000000000000e+01; // CH3
  XW += x[13] * 1.4026999999999999e+01; // CH2
  XW += x[14] * 1.4026999999999999e+01; // CH2(S)
  XW += x[15] * 1.2010999999999999e+01; // C
  XW += x[16] * 1.3018999999999998e+01; // CH
  XW += x[17] * 3.2042000000000002e+01; // CH3OH
  XW += x[18] * 3.1033999999999999e+01; // CH3O
  XW += x[19] * 3.1033999999999999e+01; // CH2OH
  XW += x[20] * 3.0026000000000000e+01; // CH2O
  XW += x[21] * 2.9018000000000001e+01; // HCO
  XW += x[22] * 2.9017451420091128e+01; // CHO+
  XW += x[23] * 1.9022451420091127e+01; // H3O+
  XW += x[24] * 3.1998548579908874e+01; // O2-
  XW += x[25] * 5.4857990887282834e-04; // E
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
  W += c[0] * 2.8013999999999999e+01;  // N2
  W += c[1] * 2.0160000000000000e+00;  // H2
  W += c[2] * 1.0080000000000000e+00;  // H
  W += c[3] * 3.1998000000000001e+01;  // O2
  W += c[4] * 1.5999000000000001e+01;  // O
  W += c[5] * 1.8015000000000001e+01;  // H2O
  W += c[6] * 1.7007000000000001e+01;  // OH
  W += c[7] * 3.4014000000000003e+01;  // H2O2
  W += c[8] * 3.3006000000000000e+01;  // HO2
  W += c[9] * 2.8009999999999998e+01;  // CO
  W += c[10] * 4.4009000000000000e+01; // CO2
  W += c[11] * 1.6042999999999999e+01; // CH4
  W += c[12] * 1.5035000000000000e+01; // CH3
  W += c[13] * 1.4026999999999999e+01; // CH2
  W += c[14] * 1.4026999999999999e+01; // CH2(S)
  W += c[15] * 1.2010999999999999e+01; // C
  W += c[16] * 1.3018999999999998e+01; // CH
  W += c[17] * 3.2042000000000002e+01; // CH3OH
  W += c[18] * 3.1033999999999999e+01; // CH3O
  W += c[19] * 3.1033999999999999e+01; // CH2OH
  W += c[20] * 3.0026000000000000e+01; // CH2O
  W += c[21] * 2.9018000000000001e+01; // HCO
  W += c[22] * 2.9017451420091128e+01; // CHO+
  W += c[23] * 1.9022451420091127e+01; // H3O+
  W += c[24] * 3.1998548579908874e+01; // O2-
  W += c[25] * 5.4857990887282834e-04; // E

  for (int id = 0; id < 26; ++id) {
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

  for (int i = 0; i < 26; i++) {
    YOW += y[i] * imw(i);
  }

  amrex::Real YOWINV = 1.0 / YOW;

  for (int i = 0; i < 26; i++) {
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
  for (int i = 0; i < 26; i++) {
    c[i] = y[i] * imw(i);
  }
  for (int i = 0; i < 26; i++) {
    YOW += c[i];
  }

  // PW/RT (see Eq. 7)
  PWORT = P / (YOW * 8.31446261815324e+07 * T);
  // Now compute conversion

  for (int i = 0; i < 26; i++) {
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

  for (int i = 0; i < 26; i++) {
    c[i] = rho * y[i] * imw(i);
  }
}

// convert x[species] (mole fracs) to y[species] (mass fracs)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKXTY(const amrex::Real x[], amrex::Real y[])
{
  amrex::Real XW = 0; // See Eq 4, 9 in CK Manual
  // Compute mean molecular wt first
  XW += x[0] * 2.8013999999999999e+01;  // N2
  XW += x[1] * 2.0160000000000000e+00;  // H2
  XW += x[2] * 1.0080000000000000e+00;  // H
  XW += x[3] * 3.1998000000000001e+01;  // O2
  XW += x[4] * 1.5999000000000001e+01;  // O
  XW += x[5] * 1.8015000000000001e+01;  // H2O
  XW += x[6] * 1.7007000000000001e+01;  // OH
  XW += x[7] * 3.4014000000000003e+01;  // H2O2
  XW += x[8] * 3.3006000000000000e+01;  // HO2
  XW += x[9] * 2.8009999999999998e+01;  // CO
  XW += x[10] * 4.4009000000000000e+01; // CO2
  XW += x[11] * 1.6042999999999999e+01; // CH4
  XW += x[12] * 1.5035000000000000e+01; // CH3
  XW += x[13] * 1.4026999999999999e+01; // CH2
  XW += x[14] * 1.4026999999999999e+01; // CH2(S)
  XW += x[15] * 1.2010999999999999e+01; // C
  XW += x[16] * 1.3018999999999998e+01; // CH
  XW += x[17] * 3.2042000000000002e+01; // CH3OH
  XW += x[18] * 3.1033999999999999e+01; // CH3O
  XW += x[19] * 3.1033999999999999e+01; // CH2OH
  XW += x[20] * 3.0026000000000000e+01; // CH2O
  XW += x[21] * 2.9018000000000001e+01; // HCO
  XW += x[22] * 2.9017451420091128e+01; // CHO+
  XW += x[23] * 1.9022451420091127e+01; // H3O+
  XW += x[24] * 3.1998548579908874e+01; // O2-
  XW += x[25] * 5.4857990887282834e-04; // E
  // Now compute conversion
  amrex::Real XWinv = 1.0 / XW;
  y[0] = x[0] * 2.8013999999999999e+01 * XWinv;
  y[1] = x[1] * 2.0160000000000000e+00 * XWinv;
  y[2] = x[2] * 1.0080000000000000e+00 * XWinv;
  y[3] = x[3] * 3.1998000000000001e+01 * XWinv;
  y[4] = x[4] * 1.5999000000000001e+01 * XWinv;
  y[5] = x[5] * 1.8015000000000001e+01 * XWinv;
  y[6] = x[6] * 1.7007000000000001e+01 * XWinv;
  y[7] = x[7] * 3.4014000000000003e+01 * XWinv;
  y[8] = x[8] * 3.3006000000000000e+01 * XWinv;
  y[9] = x[9] * 2.8009999999999998e+01 * XWinv;
  y[10] = x[10] * 4.4009000000000000e+01 * XWinv;
  y[11] = x[11] * 1.6042999999999999e+01 * XWinv;
  y[12] = x[12] * 1.5035000000000000e+01 * XWinv;
  y[13] = x[13] * 1.4026999999999999e+01 * XWinv;
  y[14] = x[14] * 1.4026999999999999e+01 * XWinv;
  y[15] = x[15] * 1.2010999999999999e+01 * XWinv;
  y[16] = x[16] * 1.3018999999999998e+01 * XWinv;
  y[17] = x[17] * 3.2042000000000002e+01 * XWinv;
  y[18] = x[18] * 3.1033999999999999e+01 * XWinv;
  y[19] = x[19] * 3.1033999999999999e+01 * XWinv;
  y[20] = x[20] * 3.0026000000000000e+01 * XWinv;
  y[21] = x[21] * 2.9018000000000001e+01 * XWinv;
  y[22] = x[22] * 2.9017451420091128e+01 * XWinv;
  y[23] = x[23] * 1.9022451420091127e+01 * XWinv;
  y[24] = x[24] * 3.1998548579908874e+01 * XWinv;
  y[25] = x[25] * 5.4857990887282834e-04 * XWinv;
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
  for (int id = 0; id < 26; ++id) {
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
  XW += x[0] * 2.8013999999999999e+01;  // N2
  XW += x[1] * 2.0160000000000000e+00;  // H2
  XW += x[2] * 1.0080000000000000e+00;  // H
  XW += x[3] * 3.1998000000000001e+01;  // O2
  XW += x[4] * 1.5999000000000001e+01;  // O
  XW += x[5] * 1.8015000000000001e+01;  // H2O
  XW += x[6] * 1.7007000000000001e+01;  // OH
  XW += x[7] * 3.4014000000000003e+01;  // H2O2
  XW += x[8] * 3.3006000000000000e+01;  // HO2
  XW += x[9] * 2.8009999999999998e+01;  // CO
  XW += x[10] * 4.4009000000000000e+01; // CO2
  XW += x[11] * 1.6042999999999999e+01; // CH4
  XW += x[12] * 1.5035000000000000e+01; // CH3
  XW += x[13] * 1.4026999999999999e+01; // CH2
  XW += x[14] * 1.4026999999999999e+01; // CH2(S)
  XW += x[15] * 1.2010999999999999e+01; // C
  XW += x[16] * 1.3018999999999998e+01; // CH
  XW += x[17] * 3.2042000000000002e+01; // CH3OH
  XW += x[18] * 3.1033999999999999e+01; // CH3O
  XW += x[19] * 3.1033999999999999e+01; // CH2OH
  XW += x[20] * 3.0026000000000000e+01; // CH2O
  XW += x[21] * 2.9018000000000001e+01; // HCO
  XW += x[22] * 2.9017451420091128e+01; // CHO+
  XW += x[23] * 1.9022451420091127e+01; // H3O+
  XW += x[24] * 3.1998548579908874e+01; // O2-
  XW += x[25] * 5.4857990887282834e-04; // E
  ROW = rho / XW;

  // Compute conversion, see Eq 11
  for (int id = 0; id < 26; ++id) {
    c[id] = x[id] * ROW;
  }
}

// convert c[species] (molar conc) to x[species] (mole fracs)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCTX(const amrex::Real c[], amrex::Real x[])
{
  amrex::Real sumC = 0;

  // compute sum of c
  for (int id = 0; id < 26; ++id) {
    sumC += c[id];
  }

  //  See Eq 13
  amrex::Real sumCinv = 1.0 / sumC;
  for (int id = 0; id < 26; ++id) {
    x[id] = c[id] * sumCinv;
  }
}

// convert c[species] (molar conc) to y[species] (mass fracs)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCTY(const amrex::Real c[], amrex::Real y[])
{
  amrex::Real CW = 0; // See Eq 12 in CK Manual
  // compute denominator in eq 12 first
  CW += c[0] * 2.8013999999999999e+01;  // N2
  CW += c[1] * 2.0160000000000000e+00;  // H2
  CW += c[2] * 1.0080000000000000e+00;  // H
  CW += c[3] * 3.1998000000000001e+01;  // O2
  CW += c[4] * 1.5999000000000001e+01;  // O
  CW += c[5] * 1.8015000000000001e+01;  // H2O
  CW += c[6] * 1.7007000000000001e+01;  // OH
  CW += c[7] * 3.4014000000000003e+01;  // H2O2
  CW += c[8] * 3.3006000000000000e+01;  // HO2
  CW += c[9] * 2.8009999999999998e+01;  // CO
  CW += c[10] * 4.4009000000000000e+01; // CO2
  CW += c[11] * 1.6042999999999999e+01; // CH4
  CW += c[12] * 1.5035000000000000e+01; // CH3
  CW += c[13] * 1.4026999999999999e+01; // CH2
  CW += c[14] * 1.4026999999999999e+01; // CH2(S)
  CW += c[15] * 1.2010999999999999e+01; // C
  CW += c[16] * 1.3018999999999998e+01; // CH
  CW += c[17] * 3.2042000000000002e+01; // CH3OH
  CW += c[18] * 3.1033999999999999e+01; // CH3O
  CW += c[19] * 3.1033999999999999e+01; // CH2OH
  CW += c[20] * 3.0026000000000000e+01; // CH2O
  CW += c[21] * 2.9018000000000001e+01; // HCO
  CW += c[22] * 2.9017451420091128e+01; // CHO+
  CW += c[23] * 1.9022451420091127e+01; // H3O+
  CW += c[24] * 3.1998548579908874e+01; // O2-
  CW += c[25] * 5.4857990887282834e-04; // E
  // Now compute conversion
  amrex::Real CWinv = 1.0 / CW;
  y[0] = c[0] * 2.8013999999999999e+01 * CWinv;
  y[1] = c[1] * 2.0160000000000000e+00 * CWinv;
  y[2] = c[2] * 1.0080000000000000e+00 * CWinv;
  y[3] = c[3] * 3.1998000000000001e+01 * CWinv;
  y[4] = c[4] * 1.5999000000000001e+01 * CWinv;
  y[5] = c[5] * 1.8015000000000001e+01 * CWinv;
  y[6] = c[6] * 1.7007000000000001e+01 * CWinv;
  y[7] = c[7] * 3.4014000000000003e+01 * CWinv;
  y[8] = c[8] * 3.3006000000000000e+01 * CWinv;
  y[9] = c[9] * 2.8009999999999998e+01 * CWinv;
  y[10] = c[10] * 4.4009000000000000e+01 * CWinv;
  y[11] = c[11] * 1.6042999999999999e+01 * CWinv;
  y[12] = c[12] * 1.5035000000000000e+01 * CWinv;
  y[13] = c[13] * 1.4026999999999999e+01 * CWinv;
  y[14] = c[14] * 1.4026999999999999e+01 * CWinv;
  y[15] = c[15] * 1.2010999999999999e+01 * CWinv;
  y[16] = c[16] * 1.3018999999999998e+01 * CWinv;
  y[17] = c[17] * 3.2042000000000002e+01 * CWinv;
  y[18] = c[18] * 3.1033999999999999e+01 * CWinv;
  y[19] = c[19] * 3.1033999999999999e+01 * CWinv;
  y[20] = c[20] * 3.0026000000000000e+01 * CWinv;
  y[21] = c[21] * 2.9018000000000001e+01 * CWinv;
  y[22] = c[22] * 2.9017451420091128e+01 * CWinv;
  y[23] = c[23] * 1.9022451420091127e+01 * CWinv;
  y[24] = c[24] * 3.1998548579908874e+01 * CWinv;
  y[25] = c[25] * 5.4857990887282834e-04 * CWinv;
}

// get specific heat at constant volume as a function
// of T for all species (molar units)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCVML(const amrex::Real T, amrex::Real cvml[])
{
  cv_R(cvml, T);

  // convert to chemkin units
  for (int id = 0; id < 26; ++id) {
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
  for (int id = 0; id < 26; ++id) {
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
  for (int id = 0; id < 26; ++id) {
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
  for (int id = 0; id < 26; ++id) {
    hml[id] *= RT;
  }
}

// Returns the standard-state entropies in molar units
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKSML(const amrex::Real T, amrex::Real sml[])
{
  speciesEntropy(sml, T);

  // convert to chemkin units
  for (int id = 0; id < 26; ++id) {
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
  cvms[0] *= 2.967966951578939e+06;  // N2
  cvms[1] *= 4.124237409798234e+07;  // H2
  cvms[2] *= 8.248474819596468e+07;  // H
  cvms[3] *= 2.598431970171023e+06;  // O2
  cvms[4] *= 5.196863940342046e+06;  // O
  cvms[5] *= 4.615299815794193e+06;  // H2O
  cvms[6] *= 4.888847308845322e+06;  // OH
  cvms[7] *= 2.444423654422661e+06;  // H2O2
  cvms[8] *= 2.519076112874398e+06;  // HO2
  cvms[9] *= 2.968390795484913e+06;  // CO
  cvms[10] *= 1.889264154639560e+06; // CO2
  cvms[11] *= 5.182610869633635e+06; // CH4
  cvms[12] *= 5.530071578419182e+06; // CH3
  cvms[13] *= 5.927470320206203e+06; // CH2
  cvms[14] *= 5.927470320206203e+06; // CH2(S)
  cvms[15] *= 6.922373339566431e+06; // C
  cvms[16] *= 6.386406496776436e+06; // CH
  cvms[17] *= 2.594863809423020e+06; // CH3OH
  cvms[18] *= 2.679146297013998e+06; // CH3O
  cvms[19] *= 2.679146297013998e+06; // CH2OH
  cvms[20] *= 2.769087663409458e+06; // CH2O
  cvms[21] *= 2.865277627042952e+06; // HCO
  cvms[22] *= 2.865331795609199e+06; // CHO+
  cvms[23] *= 4.370868104502911e+06; // H3O+
  cvms[24] *= 2.598387422913829e+06; // O2-
  cvms[25] *= 1.515633818095350e+11; // E
}

// Returns the specific heats at constant pressure
// in mass units (Eq. 26)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCPMS(const amrex::Real T, amrex::Real cpms[])
{
  cp_R(cpms, T);
  // multiply by R/molecularweight
  cpms[0] *= 2.967966951578939e+06;  // N2
  cpms[1] *= 4.124237409798234e+07;  // H2
  cpms[2] *= 8.248474819596468e+07;  // H
  cpms[3] *= 2.598431970171023e+06;  // O2
  cpms[4] *= 5.196863940342046e+06;  // O
  cpms[5] *= 4.615299815794193e+06;  // H2O
  cpms[6] *= 4.888847308845322e+06;  // OH
  cpms[7] *= 2.444423654422661e+06;  // H2O2
  cpms[8] *= 2.519076112874398e+06;  // HO2
  cpms[9] *= 2.968390795484913e+06;  // CO
  cpms[10] *= 1.889264154639560e+06; // CO2
  cpms[11] *= 5.182610869633635e+06; // CH4
  cpms[12] *= 5.530071578419182e+06; // CH3
  cpms[13] *= 5.927470320206203e+06; // CH2
  cpms[14] *= 5.927470320206203e+06; // CH2(S)
  cpms[15] *= 6.922373339566431e+06; // C
  cpms[16] *= 6.386406496776436e+06; // CH
  cpms[17] *= 2.594863809423020e+06; // CH3OH
  cpms[18] *= 2.679146297013998e+06; // CH3O
  cpms[19] *= 2.679146297013998e+06; // CH2OH
  cpms[20] *= 2.769087663409458e+06; // CH2O
  cpms[21] *= 2.865277627042952e+06; // HCO
  cpms[22] *= 2.865331795609199e+06; // CHO+
  cpms[23] *= 4.370868104502911e+06; // H3O+
  cpms[24] *= 2.598387422913829e+06; // O2-
  cpms[25] *= 1.515633818095350e+11; // E
}

// Returns internal energy in mass units (Eq 30.)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKUMS(const amrex::Real T, amrex::Real ums[])
{
  amrex::Real RT = 8.31446261815324e+07 * T; // R*T

  speciesInternalEnergy(ums, T);

  for (int i = 0; i < 26; i++) {
    ums[i] *= RT * imw(i);
  }
}

// Returns enthalpy in mass units (Eq 27.)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKHMS(const amrex::Real T, amrex::Real hms[])
{
  amrex::Real RT = 8.31446261815324e+07 * T; // R*T

  speciesEnthalpy(hms, T);

  for (int i = 0; i < 26; i++) {
    hms[i] *= RT * imw(i);
  }
}

// Returns the entropies in mass units (Eq 28.)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKSMS(const amrex::Real T, amrex::Real sms[])
{
  speciesEntropy(sms, T);
  // multiply by R/molecularweight
  sms[0] *= 2.967966951578939e+06;  // N2
  sms[1] *= 4.124237409798234e+07;  // H2
  sms[2] *= 8.248474819596468e+07;  // H
  sms[3] *= 2.598431970171023e+06;  // O2
  sms[4] *= 5.196863940342046e+06;  // O
  sms[5] *= 4.615299815794193e+06;  // H2O
  sms[6] *= 4.888847308845322e+06;  // OH
  sms[7] *= 2.444423654422661e+06;  // H2O2
  sms[8] *= 2.519076112874398e+06;  // HO2
  sms[9] *= 2.968390795484913e+06;  // CO
  sms[10] *= 1.889264154639560e+06; // CO2
  sms[11] *= 5.182610869633635e+06; // CH4
  sms[12] *= 5.530071578419182e+06; // CH3
  sms[13] *= 5.927470320206203e+06; // CH2
  sms[14] *= 5.927470320206203e+06; // CH2(S)
  sms[15] *= 6.922373339566431e+06; // C
  sms[16] *= 6.386406496776436e+06; // CH
  sms[17] *= 2.594863809423020e+06; // CH3OH
  sms[18] *= 2.679146297013998e+06; // CH3O
  sms[19] *= 2.679146297013998e+06; // CH2OH
  sms[20] *= 2.769087663409458e+06; // CH2O
  sms[21] *= 2.865277627042952e+06; // HCO
  sms[22] *= 2.865331795609199e+06; // CHO+
  sms[23] *= 4.370868104502911e+06; // H3O+
  sms[24] *= 2.598387422913829e+06; // O2-
  sms[25] *= 1.515633818095350e+11; // E
}

// GPU version of productionRate: no more use of thermo namespace vectors
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
comp_qfqr(
  amrex::Real* qf,
  amrex::Real* qr,
  const amrex::Real* sc,
  const amrex::Real* /*sc_qss*/,
  const amrex::Real T,
  const amrex::Real invT,
  [[maybe_unused]] const amrex::Real logT)
{

  // reaction 6: H2O2 (+M) <=> 2 OH (+M)
  qf[0] = sc[7];
  qr[0] = (sc[6] * sc[6]);

  // reaction 19: H + O2 (+M) <=> HO2 (+M)
  qf[1] = sc[2] * sc[3];
  qr[1] = sc[8];

  // reaction 24: CH3 + H (+M) <=> CH4 (+M)
  qf[2] = sc[2] * sc[12];
  qr[2] = sc[11];

  // reaction 43: CH2 + H (+M) <=> CH3 (+M)
  qf[3] = sc[2] * sc[13];
  qr[3] = sc[12];

  // reaction 66: CH3OH (+M) <=> CH3 + OH (+M)
  qf[4] = sc[17];
  qr[4] = sc[6] * sc[12];

  // reaction 67: CH3OH (+M) <=> CH2(S) + H2O (+M)
  qf[5] = sc[17];
  qr[5] = sc[5] * sc[14];

  // reaction 106: CH2O + H (+M) <=> CH2OH (+M)
  qf[6] = sc[2] * sc[20];
  qr[6] = sc[19];

  // reaction 107: CH3O (+M) <=> CH2O + H (+M)
  qf[7] = sc[18];
  qr[7] = sc[2] * sc[20];

  // reaction 20: CO + O (+M) <=> CO2 (+M)
  qf[8] = sc[4] * sc[9];
  qr[8] = sc[10];

  // reaction 3: H + OH + M <=> H2O + M
  qf[9] = sc[2] * sc[6];
  qr[9] = sc[5];

  // reaction 5: H + O + M <=> OH + M
  qf[10] = sc[2] * sc[4];
  qr[10] = sc[6];

  // reaction 97: HCO + M <=> CO + H + M
  qf[11] = sc[21];
  qr[11] = sc[2] * sc[9];

  // reaction 108: O + OH + M <=> HO2 + M
  qf[12] = sc[4] * sc[6];
  qr[12] = sc[8];

  // reaction 120: CH3 + O + M => CH3O + M
  qf[13] = sc[4] * sc[12];
  qr[13] = 0.0;

  // reaction 131: E + O2 + O2 <=> O2- + O2
  qf[14] = (sc[3] * sc[3]) * sc[25];
  qr[14] = sc[3] * sc[24];

  // reaction 132: E + O2 + H2O <=> O2- + H2O
  qf[15] = sc[3] * sc[5] * sc[25];
  qr[15] = sc[5] * sc[24];

  // reaction 133: E + O2 + N2 <=> O2- + N2
  qf[16] = sc[0] * sc[3] * sc[25];
  qr[16] = sc[0] * sc[24];

  // reaction 0: H2 + O <=> H + OH
  qf[17] = sc[1] * sc[4];
  qr[17] = sc[2] * sc[6];

  // reaction 1: H2 + OH <=> H + H2O
  qf[18] = sc[1] * sc[6];
  qr[18] = sc[2] * sc[5];

  // reaction 2: H + O2 <=> O + OH
  qf[19] = sc[2] * sc[3];
  qr[19] = sc[4] * sc[6];

  // reaction 4: H2O + O <=> 2 OH
  qf[20] = sc[4] * sc[5];
  qr[20] = (sc[6] * sc[6]);

  // reaction 7: H + H2O2 <=> H2O + OH
  qf[21] = sc[2] * sc[7];
  qr[21] = sc[5] * sc[6];

  // reaction 8: H + H2O2 <=> H2 + HO2
  qf[22] = sc[2] * sc[7];
  qr[22] = sc[1] * sc[8];

  // reaction 9: H2O2 + O <=> HO2 + OH
  qf[23] = sc[4] * sc[7];
  qr[23] = sc[6] * sc[8];

  // reaction 10: H2O2 + OH <=> H2O + HO2
  qf[24] = sc[6] * sc[7];
  qr[24] = sc[5] * sc[8];

  // reaction 11: H2O2 + OH <=> H2O + HO2
  qf[25] = sc[6] * sc[7];
  qr[25] = sc[5] * sc[8];

  // reaction 12: H + HO2 <=> 2 OH
  qf[26] = sc[2] * sc[8];
  qr[26] = (sc[6] * sc[6]);

  // reaction 13: H + HO2 <=> H2 + O2
  qf[27] = sc[2] * sc[8];
  qr[27] = sc[1] * sc[3];

  // reaction 14: HO2 + O <=> O2 + OH
  qf[28] = sc[4] * sc[8];
  qr[28] = sc[3] * sc[6];

  // reaction 15: HO2 + OH <=> H2O + O2
  qf[29] = sc[6] * sc[8];
  qr[29] = sc[3] * sc[5];

  // reaction 16: HO2 + OH <=> H2O + O2
  qf[30] = sc[6] * sc[8];
  qr[30] = sc[3] * sc[5];

  // reaction 17: 2 HO2 <=> H2O2 + O2
  qf[31] = (sc[8] * sc[8]);
  qr[31] = sc[3] * sc[7];

  // reaction 18: 2 HO2 <=> H2O2 + O2
  qf[32] = (sc[8] * sc[8]);
  qr[32] = sc[3] * sc[7];

  // reaction 21: CO + OH <=> CO2 + H
  qf[33] = sc[6] * sc[9];
  qr[33] = sc[2] * sc[10];

  // reaction 22: CO + OH <=> CO2 + H
  qf[34] = sc[6] * sc[9];
  qr[34] = sc[2] * sc[10];

  // reaction 23: CO + HO2 <=> CO2 + OH
  qf[35] = sc[8] * sc[9];
  qr[35] = sc[6] * sc[10];

  // reaction 25: CH4 + H <=> CH3 + H2
  qf[36] = sc[2] * sc[11];
  qr[36] = sc[1] * sc[12];

  // reaction 26: CH4 + O <=> CH3 + OH
  qf[37] = sc[4] * sc[11];
  qr[37] = sc[6] * sc[12];

  // reaction 27: CH4 + OH <=> CH3 + H2O
  qf[38] = sc[6] * sc[11];
  qr[38] = sc[5] * sc[12];

  // reaction 28: CH4 + HO2 <=> CH3 + H2O2
  qf[39] = sc[8] * sc[11];
  qr[39] = sc[7] * sc[12];

  // reaction 29: CH3 + HO2 <=> CH4 + O2
  qf[40] = sc[8] * sc[12];
  qr[40] = sc[3] * sc[11];

  // reaction 30: CH2 + CH4 <=> 2 CH3
  qf[41] = sc[11] * sc[13];
  qr[41] = (sc[12] * sc[12]);

  // reaction 31: CH2(S) + N2 <=> CH2 + N2
  qf[42] = sc[0] * sc[14];
  qr[42] = sc[0] * sc[13];

  // reaction 32: CH2(S) + H2O <=> CH2 + H2O
  qf[43] = sc[5] * sc[14];
  qr[43] = sc[5] * sc[13];

  // reaction 33: CH2(S) + CO <=> CH2 + CO
  qf[44] = sc[9] * sc[14];
  qr[44] = sc[9] * sc[13];

  // reaction 34: CH2(S) + CO2 <=> CH2 + CO2
  qf[45] = sc[10] * sc[14];
  qr[45] = sc[10] * sc[13];

  // reaction 35: CH2(S) + O2 => CO + H + OH
  qf[46] = sc[3] * sc[14];
  qr[46] = 0.0;

  // reaction 36: CH2(S) + O2 <=> CO + H2O
  qf[47] = sc[3] * sc[14];
  qr[47] = sc[5] * sc[9];

  // reaction 37: CH2(S) + O <=> CO + H2
  qf[48] = sc[4] * sc[14];
  qr[48] = sc[1] * sc[9];

  // reaction 38: CH2(S) + O <=> H + HCO
  qf[49] = sc[4] * sc[14];
  qr[49] = sc[2] * sc[21];

  // reaction 39: CH2(S) + H2 <=> CH3 + H
  qf[50] = sc[1] * sc[14];
  qr[50] = sc[2] * sc[12];

  // reaction 40: CH2(S) + H <=> CH + H2
  qf[51] = sc[2] * sc[14];
  qr[51] = sc[1] * sc[16];

  // reaction 41: CH2(S) + OH <=> CH2O + H
  qf[52] = sc[6] * sc[14];
  qr[52] = sc[2] * sc[20];

  // reaction 42: CH2(S) + CO2 <=> CH2O + CO
  qf[53] = sc[10] * sc[14];
  qr[53] = sc[9] * sc[20];

  // reaction 44: CH2 + O2 <=> HCO + OH
  qf[54] = sc[3] * sc[13];
  qr[54] = sc[6] * sc[21];

  // reaction 45: CH2 + O2 => CO2 + 2 H
  qf[55] = sc[3] * sc[13];
  qr[55] = 0.0;

  // reaction 46: CH2 + O => CO + 2 H
  qf[56] = sc[4] * sc[13];
  qr[56] = 0.0;

  // reaction 47: CH2 + H <=> CH + H2
  qf[57] = sc[2] * sc[13];
  qr[57] = sc[1] * sc[16];

  // reaction 48: CH2 + OH <=> CH + H2O
  qf[58] = sc[6] * sc[13];
  qr[58] = sc[5] * sc[16];

  // reaction 49: CH + O2 <=> HCO + O
  qf[59] = sc[3] * sc[16];
  qr[59] = sc[4] * sc[21];

  // reaction 50: CH + O <=> CO + H
  qf[60] = sc[4] * sc[16];
  qr[60] = sc[2] * sc[9];

  // reaction 51: CH + H <=> C + H2
  qf[61] = sc[2] * sc[16];
  qr[61] = sc[1] * sc[15];

  // reaction 52: CH + OH <=> H + HCO
  qf[62] = sc[6] * sc[16];
  qr[62] = sc[2] * sc[21];

  // reaction 53: CH + H2O <=> CH2O + H
  qf[63] = sc[5] * sc[16];
  qr[63] = sc[2] * sc[20];

  // reaction 54: CH + CO2 <=> CO + HCO
  qf[64] = sc[10] * sc[16];
  qr[64] = sc[9] * sc[21];

  // reaction 55: C + OH <=> CO + H
  qf[65] = sc[6] * sc[15];
  qr[65] = sc[2] * sc[9];

  // reaction 56: C + O2 <=> CO + O
  qf[66] = sc[3] * sc[15];
  qr[66] = sc[4] * sc[9];

  // reaction 57: CH3 + O2 <=> CH3O + O
  qf[67] = sc[3] * sc[12];
  qr[67] = sc[4] * sc[18];

  // reaction 58: CH3 + O2 <=> CH2O + OH
  qf[68] = sc[3] * sc[12];
  qr[68] = sc[6] * sc[20];

  // reaction 59: CH3 + O <=> CH2O + H
  qf[69] = sc[4] * sc[12];
  qr[69] = sc[2] * sc[20];

  // reaction 60: CH3 + OH <=> CH2(S) + H2O
  qf[70] = sc[6] * sc[12];
  qr[70] = sc[5] * sc[14];

  // reaction 61: CH3 + OH <=> CH2O + H2
  qf[71] = sc[6] * sc[12];
  qr[71] = sc[1] * sc[20];

  // reaction 62: CH3 + OH <=> CH2OH + H
  qf[72] = sc[6] * sc[12];
  qr[72] = sc[2] * sc[19];

  // reaction 63: CH3 + OH <=> CH3O + H
  qf[73] = sc[6] * sc[12];
  qr[73] = sc[2] * sc[18];

  // reaction 64: CH3 + OH <=> CH2 + H2O
  qf[74] = sc[6] * sc[12];
  qr[74] = sc[5] * sc[13];

  // reaction 65: CH3 + HO2 <=> CH3O + OH
  qf[75] = sc[8] * sc[12];
  qr[75] = sc[6] * sc[18];

  // reaction 68: CH3OH + H <=> CH3O + H2
  qf[76] = sc[2] * sc[17];
  qr[76] = sc[1] * sc[18];

  // reaction 69: CH3OH + H <=> CH2OH + H2
  qf[77] = sc[2] * sc[17];
  qr[77] = sc[1] * sc[19];

  // reaction 70: CH3OH + O <=> CH3O + OH
  qf[78] = sc[4] * sc[17];
  qr[78] = sc[6] * sc[18];

  // reaction 71: CH3OH + O <=> CH2OH + OH
  qf[79] = sc[4] * sc[17];
  qr[79] = sc[6] * sc[19];

  // reaction 72: CH3OH + OH <=> CH3O + H2O
  qf[80] = sc[6] * sc[17];
  qr[80] = sc[5] * sc[18];

  // reaction 73: CH3OH + OH <=> CH2OH + H2O
  qf[81] = sc[6] * sc[17];
  qr[81] = sc[5] * sc[19];

  // reaction 74: CH3OH + O2 <=> CH3O + HO2
  qf[82] = sc[3] * sc[17];
  qr[82] = sc[8] * sc[18];

  // reaction 75: CH3OH + HO2 <=> CH3O + H2O2
  qf[83] = sc[8] * sc[17];
  qr[83] = sc[7] * sc[18];

  // reaction 76: CH3OH + HO2 <=> CH2OH + H2O2
  qf[84] = sc[8] * sc[17];
  qr[84] = sc[7] * sc[19];

  // reaction 77: CH3 + CH3OH <=> CH2OH + CH4
  qf[85] = sc[12] * sc[17];
  qr[85] = sc[11] * sc[19];

  // reaction 78: CH3 + CH3OH <=> CH3O + CH4
  qf[86] = sc[12] * sc[17];
  qr[86] = sc[11] * sc[18];

  // reaction 79: CH2OH + O2 <=> CH2O + HO2
  qf[87] = sc[3] * sc[19];
  qr[87] = sc[8] * sc[20];

  // reaction 80: CH2OH + O2 <=> CH2O + HO2
  qf[88] = sc[3] * sc[19];
  qr[88] = sc[8] * sc[20];

  // reaction 81: CH2OH + H <=> CH2O + H2
  qf[89] = sc[2] * sc[19];
  qr[89] = sc[1] * sc[20];

  // reaction 82: CH2OH + HO2 <=> CH2O + H2O2
  qf[90] = sc[8] * sc[19];
  qr[90] = sc[7] * sc[20];

  // reaction 83: CH2OH + HCO <=> 2 CH2O
  qf[91] = sc[19] * sc[21];
  qr[91] = (sc[20] * sc[20]);

  // reaction 84: CH2OH + OH <=> CH2O + H2O
  qf[92] = sc[6] * sc[19];
  qr[92] = sc[5] * sc[20];

  // reaction 85: CH2OH + O <=> CH2O + OH
  qf[93] = sc[4] * sc[19];
  qr[93] = sc[6] * sc[20];

  // reaction 86: CH3O + O2 <=> CH2O + HO2
  qf[94] = sc[3] * sc[18];
  qr[94] = sc[8] * sc[20];

  // reaction 87: CH3O + H <=> CH2O + H2
  qf[95] = sc[2] * sc[18];
  qr[95] = sc[1] * sc[20];

  // reaction 88: CH3O + HO2 <=> CH2O + H2O2
  qf[96] = sc[8] * sc[18];
  qr[96] = sc[7] * sc[20];

  // reaction 89: CH3 + CH3O <=> CH2O + CH4
  qf[97] = sc[12] * sc[18];
  qr[97] = sc[11] * sc[20];

  // reaction 90: 2 CH3O <=> CH2O + CH3OH
  qf[98] = (sc[18] * sc[18]);
  qr[98] = sc[17] * sc[20];

  // reaction 91: CH2O + O <=> HCO + OH
  qf[99] = sc[4] * sc[20];
  qr[99] = sc[6] * sc[21];

  // reaction 92: CH2O + H <=> H2 + HCO
  qf[100] = sc[2] * sc[20];
  qr[100] = sc[1] * sc[21];

  // reaction 93: CH2O + OH <=> H2O + HCO
  qf[101] = sc[6] * sc[20];
  qr[101] = sc[5] * sc[21];

  // reaction 94: CH2O + HO2 <=> H2O2 + HCO
  qf[102] = sc[8] * sc[20];
  qr[102] = sc[7] * sc[21];

  // reaction 95: CH2O + CH3 <=> CH4 + HCO
  qf[103] = sc[12] * sc[20];
  qr[103] = sc[11] * sc[21];

  // reaction 96: CH2O + CH3O <=> CH3OH + HCO
  qf[104] = sc[18] * sc[20];
  qr[104] = sc[17] * sc[21];

  // reaction 98: HCO + O2 <=> CO + HO2
  qf[105] = sc[3] * sc[21];
  qr[105] = sc[8] * sc[9];

  // reaction 99: HCO + O <=> CO + OH
  qf[106] = sc[4] * sc[21];
  qr[106] = sc[6] * sc[9];

  // reaction 100: H + HCO <=> CO + H2
  qf[107] = sc[2] * sc[21];
  qr[107] = sc[1] * sc[9];

  // reaction 101: HCO + OH <=> CO + H2O
  qf[108] = sc[6] * sc[21];
  qr[108] = sc[5] * sc[9];

  // reaction 102: CH3 + HCO <=> CH4 + CO
  qf[109] = sc[12] * sc[21];
  qr[109] = sc[9] * sc[11];

  // reaction 103: 2 HCO <=> CH2O + CO
  qf[110] = (sc[21] * sc[21]);
  qr[110] = sc[9] * sc[20];

  // reaction 104: HCO + O <=> CO2 + H
  qf[111] = sc[4] * sc[21];
  qr[111] = sc[2] * sc[10];

  // reaction 105: HCO + HO2 => CO2 + H + OH
  qf[112] = sc[8] * sc[21];
  qr[112] = 0.0;

  // reaction 109: CH + OH <=> C + H2O
  qf[113] = sc[6] * sc[16];
  qr[113] = sc[5] * sc[15];

  // reaction 110: CH2 + HCO <=> CH3 + CO
  qf[114] = sc[13] * sc[21];
  qr[114] = sc[9] * sc[12];

  // reaction 111: CH2 + O <=> CO + H2
  qf[115] = sc[4] * sc[13];
  qr[115] = sc[1] * sc[9];

  // reaction 112: CH2 + OH <=> CH2O + H
  qf[116] = sc[6] * sc[13];
  qr[116] = sc[2] * sc[20];

  // reaction 113: CH2 + CO2 <=> CH2O + CO
  qf[117] = sc[10] * sc[13];
  qr[117] = sc[9] * sc[20];

  // reaction 114: CH2(S) + O <=> CO + 2 H
  qf[118] = sc[4] * sc[14];
  qr[118] = (sc[2] * sc[2]) * sc[9];

  // reaction 115: CH2(S) + CH4 <=> 2 CH3
  qf[119] = sc[11] * sc[14];
  qr[119] = (sc[12] * sc[12]);

  // reaction 116: CH3OH + H => CH3 + H2O
  qf[120] = sc[2] * sc[17];
  qr[120] = 0.0;

  // reaction 117: CH2O + O => CO2 + 2 H
  qf[121] = sc[4] * sc[20];
  qr[121] = 0.0;

  // reaction 118: CH2O + OH => CO2 + H + H2
  qf[122] = sc[6] * sc[20];
  qr[122] = 0.0;

  // reaction 119: CH3O + CO <=> CH3 + CO2
  qf[123] = sc[9] * sc[18];
  qr[123] = sc[10] * sc[12];

  // reaction 121: HCO + HO2 <=> CO + H2O2
  qf[124] = sc[8] * sc[21];
  qr[124] = sc[7] * sc[9];

  // reaction 122: CH3O + OH => CH2O + H2O
  qf[125] = sc[6] * sc[18];
  qr[125] = 0.0;

  // reaction 123: CH2OH + CH3 => CH2O + CH4
  qf[126] = sc[12] * sc[19];
  qr[126] = 0.0;

  // reaction 124: CH + O <=> CHO+ + E
  qf[127] = sc[4] * sc[16];
  qr[127] = sc[22] * sc[25];

  // reaction 125: CHO+ + H2O <=> CO + H3O+
  qf[128] = sc[5] * sc[22];
  qr[128] = sc[9] * sc[23];

  // reaction 126: E + H3O+ <=> H + H2O
  qf[129] = sc[23] * sc[25];
  qr[129] = sc[2] * sc[5];

  // reaction 127: E + H3O+ <=> 2 H + OH
  qf[130] = sc[23] * sc[25];
  qr[130] = (sc[2] * sc[2]) * sc[6];

  // reaction 128: E + H3O+ <=> H2 + OH
  qf[131] = sc[23] * sc[25];
  qr[131] = sc[1] * sc[6];

  // reaction 129: H2 + O2- <=> E + H2O2
  qf[132] = sc[1] * sc[24];
  qr[132] = sc[7] * sc[25];

  // reaction 130: H + O2- <=> E + HO2
  qf[133] = sc[2] * sc[24];
  qr[133] = sc[8] * sc[25];

  // compute the mixture concentration
  [[maybe_unused]] amrex::Real mixture = 0.0;
  for (int i = 0; i < 26; ++i) {
    mixture += sc[i];
  }

  // third-body enhancements used by several reactions
  const amrex::Real tb0 =
    mixture + sc[1] + (5) * sc[5] + (0.5) * sc[9] + sc[10] + sc[11];
  const amrex::Real lntb0 = log(amrex::max(tb0, amrex::Real(1e-20)));
  const amrex::Real tb1 = mixture;
  const amrex::Real lntb1 = log(amrex::max(tb1, amrex::Real(1e-20)));

  // compute the Gibbs free energy
  amrex::Real g_RT[26];
  gibbs(g_RT, T);
  // Kc from shared exp(-g/RT) factors where no factor or partial product can
  // overflow (checked by CEPTR on this T range); exp of the sum otherwise and
  // in single precision
  const bool kc_fast = sizeof(amrex::Real) == sizeof(double) &&
                       pele::physics::pack::all((T >= 200.0) & (T <= 10000.0));
  [[maybe_unused]] amrex::Real ge[26] = {}, inv_ge[26] = {};
  if (kc_fast) {
    for (int i = 0; i < 26; ++i) {
      ge[i] = exp(-g_RT[i]);
      inv_ge[i] = 1.0 / ge[i];
    }
  }

  // reference concentration: P_atm / (RT) in inverse mol/m^3
  amrex::Real refC = 101325 / 8.31446261815324 * invT;
  [[maybe_unused]] amrex::Real refCinv = 1 / refC;

  // Evaluate the kfs
  [[maybe_unused]] amrex::Real k_f, Corr;

  // reaction 0:  H2 + O <=> H + OH
  k_f = 0.0508 * exp((2.67) * logT - (3166.25730477423) * invT);
  qf[17] *= k_f;
  qr[17] *= k_f * (kc_fast ? (ge[1] * inv_ge[6] * ge[4] * inv_ge[2])
                           : exp(-(g_RT[1] - g_RT[2] + g_RT[4] - g_RT[6])));
  // reaction 1:  H2 + OH <=> H + H2O
  k_f = 43800000.0 * exp(-(3517.50453915637) * invT);
  qf[18] *= k_f;
  qr[18] *= k_f * (kc_fast ? (ge[1] * ge[6] * inv_ge[2] * inv_ge[5])
                           : exp(-(g_RT[1] - g_RT[2] - g_RT[5] + g_RT[6])));
  // reaction 2:  H + O2 <=> O + OH
  k_f = 114000000.0 * exp(-(7692.21378906213) * invT);
  qf[19] *= k_f;
  qr[19] *= k_f * (kc_fast ? (inv_ge[6] * ge[3] * ge[2] * inv_ge[4])
                           : exp(-(g_RT[2] + g_RT[3] - g_RT[4] - g_RT[6])));
  // reaction 3:  H + OH + M <=> H2O + M
  k_f = 35000000000.0 * (invT * invT);
  Corr = mixture + (-0.27) * sc[1] + (2.65) * sc[5] + sc[11];
  qf[9] *= Corr * k_f;
  qr[9] *= Corr * k_f *
           (kc_fast ? (ge[6] * ge[2] * inv_ge[5])
                    : exp(-(g_RT[2] - g_RT[5] + g_RT[6]))) *
           (refC);
  // reaction 4:  H2O + O <=> 2 OH
  k_f = 67.0 * exp((1.704) * logT - (7541.6505046393) * invT);
  qf[20] *= k_f;
  qr[20] *= k_f * (kc_fast ? (inv_ge[6] * inv_ge[6] * ge[4] * ge[5])
                           : exp(-(g_RT[4] + g_RT[5] - 2.000000 * g_RT[6])));
  // reaction 5:  H + O + M <=> OH + M
  k_f = 4714000.0 * (invT);
  Corr =
    mixture + (1.5) * sc[1] + (11) * sc[5] + (0.5) * sc[9] + sc[10] + sc[11];
  qf[10] *= Corr * k_f;
  qr[10] *= Corr * k_f *
            (kc_fast ? (inv_ge[6] * ge[2] * ge[4])
                     : exp(-(g_RT[2] + g_RT[4] - g_RT[6]))) *
            (refC);
  // reaction 6:  H2O2 (+M) <=> 2 OH (+M)
  k_f = 2000000000000.0 * exp((0.9) * logT - (24531.4490385313) * invT);
  Corr = mixture + (0.5) * sc[0] + (2.7) * sc[1] + (0.2) * sc[3] +
         (6.65) * sc[5] + (6.7) * sc[7] + (1.8) * sc[9] + (0.6) * sc[10];
  {
    const amrex::Real lnPred = log(amrex::max(Corr, amrex::Real(1e-20))) +
                               (14.034646087880946) +
                               (-3.1999999999999997) * logT;
    const amrex::Real redP = exp(lnPred);
    const amrex::Real F = redP / (1.0 + redP);
    const amrex::Real lnFcent = log(0.43 + exp(-1e-16 * invT));
    const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
    const amrex::Real troe =
      troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
    const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
    Corr = F * F_troe;
  }
  qf[0] *= Corr * k_f;
  qr[0] *= Corr * k_f *
           (kc_fast ? (inv_ge[6] * inv_ge[6] * ge[7])
                    : exp(-(-2.000000 * g_RT[6] + g_RT[7]))) *
           (refCinv);
  // reaction 7:  H + H2O2 <=> H2O + OH
  k_f = 24100000.0 * exp(-(1997.7815479901) * invT);
  qf[21] *= k_f;
  qr[21] *= k_f * (kc_fast ? (inv_ge[6] * ge[7] * ge[2] * inv_ge[5])
                           : exp(-(g_RT[2] - g_RT[5] - g_RT[6] + g_RT[7])));
  // reaction 8:  H + H2O2 <=> H2 + HO2
  k_f = 21500.0 * (T)*exp(-(3019.31720099259) * invT);
  qf[22] *= k_f;
  qr[22] *= k_f * (kc_fast ? (inv_ge[1] * inv_ge[8] * ge[7] * ge[2])
                           : exp(-(-g_RT[1] + g_RT[2] + g_RT[7] - g_RT[8])));
  // reaction 9:  H2O2 + O <=> HO2 + OH
  k_f = 9.55 * (T * T) * exp(-(1997.7815479901) * invT);
  qf[23] *= k_f;
  qr[23] *= k_f * (kc_fast ? (inv_ge[6] * inv_ge[8] * ge[7] * ge[4])
                           : exp(-(g_RT[4] - g_RT[6] + g_RT[7] - g_RT[8])));
  // reaction 10:  H2O2 + OH <=> H2O + HO2
  k_f = 1740000.0 * exp(-(160.023811652608) * invT);
  qf[24] *= k_f;
  qr[24] *= k_f * (kc_fast ? (ge[6] * inv_ge[8] * ge[7] * inv_ge[5])
                           : exp(-(-g_RT[5] + g_RT[6] + g_RT[7] - g_RT[8])));
  // reaction 11:  H2O2 + OH <=> H2O + HO2
  k_f = 75900000.0 * exp(-(3657.90278900253) * invT);
  qf[25] *= k_f;
  qr[25] *= k_f * (kc_fast ? (ge[6] * inv_ge[8] * ge[7] * inv_ge[5])
                           : exp(-(-g_RT[5] + g_RT[6] + g_RT[7] - g_RT[8])));
  // reaction 12:  H + HO2 <=> 2 OH
  k_f = 70790000.0 * exp(-(148.449762382136) * invT);
  qf[26] *= k_f;
  qr[26] *= k_f * (kc_fast ? (inv_ge[6] * ge[8] * inv_ge[6] * ge[2])
                           : exp(-(g_RT[2] - 2.000000 * g_RT[6] + g_RT[8])));
  // reaction 13:  H + HO2 <=> H2 + O2
  k_f = 11402.0 * exp((1.083) * logT - (278.672913260947) * invT);
  qf[27] *= k_f;
  qr[27] *= k_f * (kc_fast ? (inv_ge[1] * ge[8] * inv_ge[3] * ge[2])
                           : exp(-(-g_RT[1] + g_RT[2] - g_RT[3] + g_RT[8])));
  // reaction 14:  HO2 + O <=> O2 + OH
  k_f = 32500000.0;
  qf[28] *= k_f;
  qr[28] *= k_f * (kc_fast ? (inv_ge[6] * ge[8] * inv_ge[3] * ge[4])
                           : exp(-(-g_RT[3] + g_RT[4] - g_RT[6] + g_RT[8])));
  // reaction 15:  HO2 + OH <=> H2O + O2
  k_f = 7000000.0 * exp(-(-549.998821332811) * invT);
  qf[29] *= k_f;
  qr[29] *= k_f * (kc_fast ? (ge[6] * inv_ge[3] * ge[8] * inv_ge[5])
                           : exp(-(-g_RT[3] - g_RT[5] + g_RT[6] + g_RT[8])));
  // reaction 16:  HO2 + OH <=> H2O + O2
  k_f = 450000000.0 * exp(-(5499.98821332811) * invT);
  qf[30] *= k_f;
  qr[30] *= k_f * (kc_fast ? (ge[6] * inv_ge[3] * ge[8] * inv_ge[5])
                           : exp(-(-g_RT[3] - g_RT[5] + g_RT[6] + g_RT[8])));
  // reaction 17:  2 HO2 <=> H2O2 + O2
  k_f = 100000000.0 * exp(-(5555.98648301585) * invT);
  qf[31] *= k_f;
  qr[31] *= k_f * (kc_fast ? (inv_ge[3] * ge[8] * ge[8] * inv_ge[7])
                           : exp(-(-g_RT[3] - g_RT[7] + 2.000000 * g_RT[8])));
  // reaction 18:  2 HO2 <=> H2O2 + O2
  k_f = 190000.0 * exp(-(-708.996065137081) * invT);
  qf[32] *= k_f;
  qr[32] *= k_f * (kc_fast ? (inv_ge[3] * ge[8] * ge[8] * inv_ge[7])
                           : exp(-(-g_RT[3] - g_RT[7] + 2.000000 * g_RT[8])));
  // reaction 19:  H + O2 (+M) <=> HO2 (+M)
  k_f = 4650000.0 * exp((0.44) * logT);
  Corr = mixture + (0.3) * sc[1] + (9) * sc[5] + (0.9) * sc[9] +
         (2.8) * sc[10] + sc[11];
  {
    const amrex::Real lnPred = log(amrex::max(Corr, amrex::Real(1e-20))) +
                               (1.3196029866212184) + (-1.67) * logT;
    const amrex::Real redP = exp(lnPred);
    const amrex::Real F = redP / (1.0 + redP);
    const amrex::Real lnFcent = log(0.67);
    const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
    const amrex::Real troe =
      troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
    const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
    Corr = F * F_troe;
  }
  qf[1] *= Corr * k_f;
  qr[1] *= Corr * k_f *
           (kc_fast ? (ge[3] * inv_ge[8] * ge[2])
                    : exp(-(g_RT[2] + g_RT[3] - g_RT[8]))) *
           (refC);
  // reaction 20:  CO + O (+M) <=> CO2 (+M)
  k_f = 13620.0 * exp(-(1199.67536786106) * invT);
  Corr = mixture + sc[1] + (11) * sc[5] + (0.75) * sc[9] + (2.6) * sc[10];
  {
    const amrex::Real redP = Corr / k_f * 1170000000000.0 *
                             exp(-2.79 * logT - (2108.99306489333) * invT);
    Corr = redP / (1.0 + redP);
  }
  qf[8] *= Corr * k_f;
  qr[8] *= Corr * k_f *
           (kc_fast ? (ge[9] * ge[4] * inv_ge[10])
                    : exp(-(g_RT[4] + g_RT[9] - g_RT[10]))) *
           (refC);
  // reaction 21:  CO + OH <=> CO2 + H
  k_f = 0.07015 * exp((2.053) * logT - (-178.995188065511) * invT);
  qf[33] *= k_f;
  qr[33] *= k_f * (kc_fast ? (ge[6] * ge[9] * inv_ge[10] * inv_ge[2])
                           : exp(-(-g_RT[2] + g_RT[6] + g_RT[9] - g_RT[10])));
  // reaction 22:  CO + OH <=> CO2 + H
  k_f = 5757000.0 * exp((-0.664) * logT - (166.96824121489) * invT);
  qf[34] *= k_f;
  qr[34] *= k_f * (kc_fast ? (ge[6] * ge[9] * inv_ge[10] * inv_ge[2])
                           : exp(-(-g_RT[2] + g_RT[6] + g_RT[9] - g_RT[10])));
  // reaction 23:  CO + HO2 <=> CO2 + OH
  k_f = 0.157 * exp((2.18) * logT - (9027.75843096786) * invT);
  qf[35] *= k_f;
  qr[35] *= k_f * (kc_fast ? (inv_ge[6] * ge[8] * ge[9] * inv_ge[10])
                           : exp(-(-g_RT[6] + g_RT[8] + g_RT[9] - g_RT[10])));
  // reaction 24:  CH3 + H (+M) <=> CH4 (+M)
  k_f = 12700000000.0 * exp((-0.63) * logT - (192.733081330027) * invT);
  {
    const amrex::Real lnPred = lntb0 + (25.997677682640894) + (-4.13) * logT -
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
  qf[2] *= Corr * k_f;
  qr[2] *= Corr * k_f *
           (kc_fast ? (ge[12] * inv_ge[11] * ge[2])
                    : exp(-(g_RT[2] - g_RT[11] + g_RT[12]))) *
           (refC);
  // reaction 25:  CH4 + H <=> CH3 + H2
  k_f = 0.614 * exp((2.5) * logT - (4824.36566765267) * invT);
  qf[36] *= k_f;
  qr[36] *= k_f * (kc_fast ? (inv_ge[1] * ge[11] * ge[2] * inv_ge[12])
                           : exp(-(-g_RT[1] + g_RT[2] + g_RT[11] - g_RT[12])));
  // reaction 26:  CH4 + O <=> CH3 + OH
  k_f = 1020.0 * exp((1.5) * logT - (4327.68798808939) * invT);
  qf[37] *= k_f;
  qr[37] *= k_f * (kc_fast ? (inv_ge[6] * ge[11] * ge[4] * inv_ge[12])
                           : exp(-(g_RT[4] - g_RT[6] + g_RT[11] - g_RT[12])));
  // reaction 27:  CH4 + OH <=> CH3 + H2O
  k_f = 0.0583 * exp((2.6) * logT - (1102.0507783623) * invT);
  qf[38] *= k_f;
  qr[38] *= k_f * (kc_fast ? (ge[6] * inv_ge[12] * inv_ge[5] * ge[11])
                           : exp(-(-g_RT[5] + g_RT[6] + g_RT[11] - g_RT[12])));
  // reaction 28:  CH4 + HO2 <=> CH3 + H2O2
  k_f = 1.13e-05 * exp((3.74) * logT - (10572.6423988091) * invT);
  qf[39] *= k_f;
  qr[39] *= k_f * (kc_fast ? (ge[8] * inv_ge[12] * inv_ge[7] * ge[11])
                           : exp(-(-g_RT[7] + g_RT[8] + g_RT[11] - g_RT[12])));
  // reaction 29:  CH3 + HO2 <=> CH4 + O2
  k_f = 0.116 * exp((2.23) * logT - (-1520.72943023327) * invT);
  qf[40] *= k_f;
  qr[40] *= k_f * (kc_fast ? (inv_ge[3] * ge[8] * ge[12] * inv_ge[11])
                           : exp(-(-g_RT[3] + g_RT[8] - g_RT[11] + g_RT[12])));
  // reaction 30:  CH2 + CH4 <=> 2 CH3
  k_f = 2.46 * (T * T) * exp(-(4161.62554203479) * invT);
  qf[41] *= k_f;
  qr[41] *= k_f * (kc_fast ? (inv_ge[12] * inv_ge[12] * ge[13] * ge[11])
                           : exp(-(g_RT[11] - 2.000000 * g_RT[12] + g_RT[13])));
  // reaction 31:  CH2(S) + N2 <=> CH2 + N2
  k_f = 15000000.0 * exp(-(301.93172009926) * invT);
  qf[42] *= k_f;
  qr[42] *=
    k_f * (kc_fast ? (inv_ge[13] * ge[14]) : exp(-(-g_RT[13] + g_RT[14])));
  // reaction 32:  CH2(S) + H2O <=> CH2 + H2O
  k_f = 30000000.0;
  qf[43] *= k_f;
  qr[43] *=
    k_f * (kc_fast ? (inv_ge[13] * ge[14]) : exp(-(-g_RT[13] + g_RT[14])));
  // reaction 33:  CH2(S) + CO <=> CH2 + CO
  k_f = 9000000.0;
  qf[44] *= k_f;
  qr[44] *=
    k_f * (kc_fast ? (inv_ge[13] * ge[14]) : exp(-(-g_RT[13] + g_RT[14])));
  // reaction 34:  CH2(S) + CO2 <=> CH2 + CO2
  k_f = 7000000.0;
  qf[45] *= k_f;
  qr[45] *=
    k_f * (kc_fast ? (inv_ge[13] * ge[14]) : exp(-(-g_RT[13] + g_RT[14])));
  // reaction 35:  CH2(S) + O2 => CO + H + OH
  k_f = 28000000.0;
  qf[46] *= k_f;
  // reaction 36:  CH2(S) + O2 <=> CO + H2O
  k_f = 12000000.0;
  qf[47] *= k_f;
  qr[47] *= k_f * (kc_fast ? (ge[3] * inv_ge[9] * inv_ge[5] * ge[14])
                           : exp(-(g_RT[3] - g_RT[5] - g_RT[9] + g_RT[14])));
  // reaction 37:  CH2(S) + O <=> CO + H2
  k_f = 15000000.0;
  qf[48] *= k_f;
  qr[48] *= k_f * (kc_fast ? (inv_ge[1] * inv_ge[9] * ge[4] * ge[14])
                           : exp(-(-g_RT[1] + g_RT[4] - g_RT[9] + g_RT[14])));
  // reaction 38:  CH2(S) + O <=> H + HCO
  k_f = 15000000.0;
  qf[49] *= k_f;
  qr[49] *= k_f * (kc_fast ? (inv_ge[21] * inv_ge[2] * ge[4] * ge[14])
                           : exp(-(-g_RT[2] + g_RT[4] + g_RT[14] - g_RT[21])));
  // reaction 39:  CH2(S) + H2 <=> CH3 + H
  k_f = 70000000.0;
  qf[50] *= k_f;
  qr[50] *= k_f * (kc_fast ? (ge[1] * inv_ge[12] * ge[14] * inv_ge[2])
                           : exp(-(g_RT[1] - g_RT[2] - g_RT[12] + g_RT[14])));
  // reaction 40:  CH2(S) + H <=> CH + H2
  k_f = 30000000.0;
  qf[51] *= k_f;
  qr[51] *= k_f * (kc_fast ? (inv_ge[1] * ge[2] * inv_ge[16] * ge[14])
                           : exp(-(-g_RT[1] + g_RT[2] + g_RT[14] - g_RT[16])));
  // reaction 41:  CH2(S) + OH <=> CH2O + H
  k_f = 30000000.0;
  qf[52] *= k_f;
  qr[52] *= k_f * (kc_fast ? (ge[6] * inv_ge[20] * inv_ge[2] * ge[14])
                           : exp(-(-g_RT[2] + g_RT[6] + g_RT[14] - g_RT[20])));
  // reaction 42:  CH2(S) + CO2 <=> CH2O + CO
  k_f = 14000000.0;
  qf[53] *= k_f;
  qr[53] *= k_f * (kc_fast ? (inv_ge[9] * ge[10] * ge[14] * inv_ge[20])
                           : exp(-(-g_RT[9] + g_RT[10] + g_RT[14] - g_RT[20])));
  // reaction 43:  CH2 + H (+M) <=> CH3 (+M)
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
  qf[3] *= Corr * k_f;
  qr[3] *= Corr * k_f *
           (kc_fast ? (inv_ge[12] * ge[2] * ge[13])
                    : exp(-(g_RT[2] - g_RT[12] + g_RT[13]))) *
           (refC);
  // reaction 44:  CH2 + O2 <=> HCO + OH
  k_f = 10600000.0 * exp(-(754.829300248149) * invT);
  qf[54] *= k_f;
  qr[54] *= k_f * (kc_fast ? (inv_ge[6] * ge[3] * inv_ge[21] * ge[13])
                           : exp(-(g_RT[3] - g_RT[6] + g_RT[13] - g_RT[21])));
  // reaction 45:  CH2 + O2 => CO2 + 2 H
  k_f = 2640000.0 * exp(-(754.829300248149) * invT);
  qf[55] *= k_f;
  // reaction 46:  CH2 + O => CO + 2 H
  k_f = 50000000.0;
  qf[56] *= k_f;
  // reaction 47:  CH2 + H <=> CH + H2
  k_f = 283000000.0 * exp(-(369.866357121593) * invT);
  qf[57] *= k_f;
  qr[57] *= k_f * (kc_fast ? (inv_ge[1] * ge[2] * inv_ge[16] * ge[13])
                           : exp(-(-g_RT[1] + g_RT[2] + g_RT[13] - g_RT[16])));
  // reaction 48:  CH2 + OH <=> CH + H2O
  k_f = 11.3 * (T * T) * exp(-(1509.6586004963) * invT);
  qf[58] *= k_f;
  qr[58] *= k_f * (kc_fast ? (ge[6] * inv_ge[5] * inv_ge[16] * ge[13])
                           : exp(-(-g_RT[5] + g_RT[6] + g_RT[13] - g_RT[16])));
  // reaction 49:  CH + O2 <=> HCO + O
  k_f = 33000000.0;
  qf[59] *= k_f;
  qr[59] *= k_f * (kc_fast ? (ge[3] * inv_ge[21] * inv_ge[4] * ge[16])
                           : exp(-(g_RT[3] - g_RT[4] + g_RT[16] - g_RT[21])));
  // reaction 50:  CH + O <=> CO + H
  k_f = 57000000.0;
  qf[60] *= k_f;
  qr[60] *= k_f * (kc_fast ? (inv_ge[9] * inv_ge[2] * ge[4] * ge[16])
                           : exp(-(-g_RT[2] + g_RT[4] - g_RT[9] + g_RT[16])));
  // reaction 51:  CH + H <=> C + H2
  k_f = 110000000.0;
  qf[61] *= k_f;
  qr[61] *= k_f * (kc_fast ? (inv_ge[1] * ge[2] * inv_ge[15] * ge[16])
                           : exp(-(-g_RT[1] + g_RT[2] - g_RT[15] + g_RT[16])));
  // reaction 52:  CH + OH <=> H + HCO
  k_f = 30000000.0;
  qf[62] *= k_f;
  qr[62] *= k_f * (kc_fast ? (ge[6] * inv_ge[21] * inv_ge[2] * ge[16])
                           : exp(-(-g_RT[2] + g_RT[6] + g_RT[16] - g_RT[21])));
  // reaction 53:  CH + H2O <=> CH2O + H
  k_f = 17130000.0 * exp(-(-379.930747791568) * invT);
  qf[63] *= k_f;
  qr[63] *= k_f * (kc_fast ? (inv_ge[20] * inv_ge[2] * ge[5] * ge[16])
                           : exp(-(-g_RT[2] + g_RT[5] + g_RT[16] - g_RT[20])));
  // reaction 54:  CH + CO2 <=> CO + HCO
  k_f = 1700000.0 * exp(-(344.705380446655) * invT);
  qf[64] *= k_f;
  qr[64] *= k_f * (kc_fast ? (inv_ge[21] * inv_ge[9] * ge[10] * ge[16])
                           : exp(-(-g_RT[9] + g_RT[10] + g_RT[16] - g_RT[21])));
  // reaction 55:  C + OH <=> CO + H
  k_f = 50000000.0;
  qf[65] *= k_f;
  qr[65] *= k_f * (kc_fast ? (ge[6] * inv_ge[9] * inv_ge[2] * ge[15])
                           : exp(-(-g_RT[2] + g_RT[6] - g_RT[9] + g_RT[15])));
  // reaction 56:  C + O2 <=> CO + O
  k_f = 50000000.0;
  qf[66] *= k_f;
  qr[66] *= k_f * (kc_fast ? (ge[3] * inv_ge[9] * inv_ge[4] * ge[15])
                           : exp(-(g_RT[3] - g_RT[4] - g_RT[9] + g_RT[15])));
  // reaction 57:  CH3 + O2 <=> CH3O + O
  k_f = 7546000.0 * exp(-(14251.177188685) * invT);
  qf[67] *= k_f;
  qr[67] *= k_f * (kc_fast ? (ge[3] * inv_ge[18] * ge[12] * inv_ge[4])
                           : exp(-(g_RT[3] - g_RT[4] + g_RT[12] - g_RT[18])));
  // reaction 58:  CH3 + O2 <=> CH2O + OH
  k_f = 2.641e-06 * exp((3.283) * logT - (4078.5943190075) * invT);
  qf[68] *= k_f;
  qr[68] *= k_f * (kc_fast ? (inv_ge[6] * ge[3] * ge[12] * inv_ge[20])
                           : exp(-(g_RT[3] - g_RT[6] + g_RT[12] - g_RT[20])));
  // reaction 59:  CH3 + O <=> CH2O + H
  k_f = 55400000.0 * exp((0.05) * logT - (-68.4378565558322) * invT);
  qf[69] *= k_f;
  qr[69] *= k_f * (kc_fast ? (ge[12] * inv_ge[2] * inv_ge[20] * ge[4])
                           : exp(-(-g_RT[2] + g_RT[4] + g_RT[12] - g_RT[20])));
  // reaction 60:  CH3 + OH <=> CH2(S) + H2O
  k_f = 4.788e+17 * exp((-3.155) * logT - (3524.04639309186) * invT);
  qf[70] *= k_f;
  qr[70] *= k_f * (kc_fast ? (ge[6] * ge[12] * inv_ge[14] * inv_ge[5])
                           : exp(-(-g_RT[5] + g_RT[6] + g_RT[12] - g_RT[14])));
  // reaction 61:  CH3 + OH <=> CH2O + H2
  k_f = 5374.0 * exp((0.287) * logT - (140.901469379654) * invT);
  qf[71] *= k_f;
  qr[71] *= k_f * (kc_fast ? (inv_ge[1] * ge[6] * ge[12] * inv_ge[20])
                           : exp(-(-g_RT[1] + g_RT[6] + g_RT[12] - g_RT[20])));
  // reaction 62:  CH3 + OH <=> CH2OH + H
  k_f = 15250000.0 * exp((0.134) * logT - (2838.66138846654) * invT);
  qf[72] *= k_f;
  qr[72] *= k_f * (kc_fast ? (ge[6] * inv_ge[19] * inv_ge[2] * ge[12])
                           : exp(-(-g_RT[2] + g_RT[6] + g_RT[12] - g_RT[19])));
  // reaction 63:  CH3 + OH <=> CH3O + H
  k_f = 1798.0 * exp((0.965) * logT - (6068.82757399512) * invT);
  qf[73] *= k_f;
  qr[73] *= k_f * (kc_fast ? (ge[6] * inv_ge[18] * ge[12] * inv_ge[2])
                           : exp(-(-g_RT[2] + g_RT[6] + g_RT[12] - g_RT[18])));
  // reaction 64:  CH3 + OH <=> CH2 + H2O
  k_f = 0.04293 * exp((2.568) * logT - (2011.77105102137) * invT);
  qf[74] *= k_f;
  qr[74] *= k_f * (kc_fast ? (ge[6] * ge[12] * inv_ge[13] * inv_ge[5])
                           : exp(-(-g_RT[5] + g_RT[6] + g_RT[12] - g_RT[13])));
  // reaction 65:  CH3 + HO2 <=> CH3O + OH
  k_f = 1000000.0 * exp((0.269) * logT - (-345.963429280401) * invT);
  qf[75] *= k_f;
  qr[75] *= k_f * (kc_fast ? (inv_ge[6] * ge[8] * ge[12] * inv_ge[18])
                           : exp(-(-g_RT[6] + g_RT[8] + g_RT[12] - g_RT[18])));
  // reaction 66:  CH3OH (+M) <=> CH3 + OH (+M)
  k_f = 2.084e+18 * exp((-0.615) * logT - (46568.2375616959) * invT);
  {
    const amrex::Real lnPred = lntb1 + (43.420292751103915) + (-6.38) * logT -
                               (2743.3516088218676) * invT;
    const amrex::Real redP = exp(lnPred);
    const amrex::Real F = redP / (1.0 + redP);
    const amrex::Real lnFcent = log(
      1.4748 * exp(-T * 2.81056773468241e-05) +
      -0.4748 * exp(-T * 0.000896057347670251) + exp(-9023.0 * invT));
    const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
    const amrex::Real troe =
      troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
    const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
    Corr = F * F_troe;
  }
  qf[4] *= Corr * k_f;
  qr[4] *= Corr * k_f *
           (kc_fast ? (inv_ge[6] * inv_ge[12] * ge[17])
                    : exp(-(-g_RT[6] - g_RT[12] + g_RT[17]))) *
           (refCinv);
  // reaction 67:  CH3OH (+M) <=> CH2(S) + H2O (+M)
  k_f = 3.121e+18 * exp((-1.017) * logT - (46151.2698562388) * invT);
  {
    const amrex::Real lnPred = lntb1 + (52.17897811984623) +
                               (-7.210000000000001) * logT -
                               (3877.3568275613434) * invT;
    const amrex::Real redP = exp(lnPred);
    const amrex::Real F = redP / (1.0 + redP);
    const amrex::Real lnFcent = log(
      -1.545 * exp(-T * 0.000303951367781155) +
      2.545 * exp(-T * 2.11327134404057e-05) + exp(-47110.0 * invT));
    const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
    const amrex::Real troe =
      troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
    const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
    Corr = F * F_troe;
  }
  qf[5] *= Corr * k_f;
  qr[5] *= Corr * k_f *
           (kc_fast ? (ge[17] * inv_ge[5] * inv_ge[14])
                    : exp(-(-g_RT[5] - g_RT[14] + g_RT[17]))) *
           (refCinv);
  // reaction 68:  CH3OH + H <=> CH3O + H2
  k_f = 0.199 * exp((2.56) * logT - (5183.16119503729) * invT);
  qf[76] *= k_f;
  qr[76] *= k_f * (kc_fast ? (inv_ge[1] * inv_ge[18] * ge[17] * ge[2])
                           : exp(-(-g_RT[1] + g_RT[2] + g_RT[17] - g_RT[18])));
  // reaction 69:  CH3OH + H <=> CH2OH + H2
  k_f = 0.307 * exp((2.55) * logT - (2737.51426223329) * invT);
  qf[77] *= k_f;
  qr[77] *= k_f * (kc_fast ? (inv_ge[1] * inv_ge[19] * ge[17] * ge[2])
                           : exp(-(-g_RT[1] + g_RT[2] + g_RT[17] - g_RT[19])));
  // reaction 70:  CH3OH + O <=> CH3O + OH
  k_f = 0.0388 * exp((2.5) * logT - (1549.9161631762) * invT);
  qf[78] *= k_f;
  qr[78] *= k_f * (kc_fast ? (inv_ge[6] * inv_ge[18] * ge[17] * ge[4])
                           : exp(-(g_RT[4] - g_RT[6] + g_RT[17] - g_RT[18])));
  // reaction 71:  CH3OH + O <=> CH2OH + OH
  k_f = 0.388 * exp((2.5) * logT - (1549.9161631762) * invT);
  qf[79] *= k_f;
  qr[79] *= k_f * (kc_fast ? (inv_ge[6] * inv_ge[19] * ge[17] * ge[4])
                           : exp(-(g_RT[4] - g_RT[6] + g_RT[17] - g_RT[19])));
  // reaction 72:  CH3OH + OH <=> CH3O + H2O
  k_f = 0.00015 * exp((3.03) * logT - (-383.956504059558) * invT);
  qf[80] *= k_f;
  qr[80] *= k_f * (kc_fast ? (ge[6] * inv_ge[18] * ge[17] * inv_ge[5])
                           : exp(-(-g_RT[5] + g_RT[6] + g_RT[17] - g_RT[18])));
  // reaction 73:  CH3OH + OH <=> CH2OH + H2O
  k_f = 0.0308 * exp((2.65) * logT - (-405.947197673454) * invT);
  qf[81] *= k_f;
  qr[81] *= k_f * (kc_fast ? (ge[6] * inv_ge[19] * ge[17] * inv_ge[5])
                           : exp(-(-g_RT[5] + g_RT[6] + g_RT[17] - g_RT[19])));
  // reaction 74:  CH3OH + O2 <=> CH3O + HO2
  k_f = 0.0358 * exp((2.27) * logT - (21519.931740308) * invT);
  qf[82] *= k_f;
  qr[82] *= k_f * (kc_fast ? (ge[3] * inv_ge[8] * inv_ge[18] * ge[17])
                           : exp(-(g_RT[3] - g_RT[8] + g_RT[17] - g_RT[18])));
  // reaction 75:  CH3OH + HO2 <=> CH3O + H2O2
  k_f = 1220000.0 * exp(-(10099.9682909937) * invT);
  qf[83] *= k_f;
  qr[83] *= k_f * (kc_fast ? (ge[8] * inv_ge[18] * inv_ge[7] * ge[17])
                           : exp(-(-g_RT[7] + g_RT[8] + g_RT[17] - g_RT[18])));
  // reaction 76:  CH3OH + HO2 <=> CH2OH + H2O2
  k_f = 32600000.0 * exp(-(9451.56992208052) * invT);
  qf[84] *= k_f;
  qr[84] *= k_f * (kc_fast ? (ge[8] * inv_ge[19] * inv_ge[7] * ge[17])
                           : exp(-(-g_RT[7] + g_RT[8] + g_RT[17] - g_RT[19])));
  // reaction 77:  CH3 + CH3OH <=> CH2OH + CH4
  k_f = 2.13e-07 * exp((3.953) * logT - (3550.26413078714) * invT);
  qf[85] *= k_f;
  qr[85] *=
    k_f * (kc_fast ? (inv_ge[19] * ge[12] * ge[17] * inv_ge[11])
                   : exp(-(-g_RT[11] + g_RT[12] + g_RT[17] - g_RT[19])));
  // reaction 78:  CH3 + CH3OH <=> CH3O + CH4
  k_f = 0.00322 * exp((2.425) * logT - (4317.37198765266) * invT);
  qf[86] *= k_f;
  qr[86] *=
    k_f * (kc_fast ? (inv_ge[18] * ge[12] * ge[17] * inv_ge[11])
                   : exp(-(-g_RT[11] + g_RT[12] + g_RT[17] - g_RT[18])));
  // reaction 79:  CH2OH + O2 <=> CH2O + HO2
  k_f = 1510000000.0 * (invT);
  qf[87] *= k_f;
  qr[87] *= k_f * (kc_fast ? (ge[3] * inv_ge[8] * ge[19] * inv_ge[20])
                           : exp(-(g_RT[3] - g_RT[8] + g_RT[19] - g_RT[20])));
  // reaction 80:  CH2OH + O2 <=> CH2O + HO2
  k_f = 241000000.0 * exp(-(2524.65239956331) * invT);
  qf[88] *= k_f;
  qr[88] *= k_f * (kc_fast ? (ge[3] * inv_ge[8] * ge[19] * inv_ge[20])
                           : exp(-(g_RT[3] - g_RT[8] + g_RT[19] - g_RT[20])));
  // reaction 81:  CH2OH + H <=> CH2O + H2
  k_f = 6000000.0;
  qf[89] *= k_f;
  qr[89] *= k_f * (kc_fast ? (inv_ge[1] * ge[19] * inv_ge[20] * ge[2])
                           : exp(-(-g_RT[1] + g_RT[2] + g_RT[19] - g_RT[20])));
  // reaction 82:  CH2OH + HO2 <=> CH2O + H2O2
  k_f = 12000000.0;
  qf[90] *= k_f;
  qr[90] *= k_f * (kc_fast ? (ge[8] * inv_ge[20] * ge[19] * inv_ge[7])
                           : exp(-(-g_RT[7] + g_RT[8] + g_RT[19] - g_RT[20])));
  // reaction 83:  CH2OH + HCO <=> 2 CH2O
  k_f = 180000000.0;
  qf[91] *= k_f;
  qr[91] *= k_f * (kc_fast ? (ge[21] * inv_ge[20] * ge[19] * inv_ge[20])
                           : exp(-(g_RT[19] - 2.000000 * g_RT[20] + g_RT[21])));
  // reaction 84:  CH2OH + OH <=> CH2O + H2O
  k_f = 24000000.0;
  qf[92] *= k_f;
  qr[92] *= k_f * (kc_fast ? (ge[6] * ge[19] * inv_ge[20] * inv_ge[5])
                           : exp(-(-g_RT[5] + g_RT[6] + g_RT[19] - g_RT[20])));
  // reaction 85:  CH2OH + O <=> CH2O + OH
  k_f = 42000000.0;
  qf[93] *= k_f;
  qr[93] *= k_f * (kc_fast ? (inv_ge[6] * ge[19] * inv_ge[20] * ge[4])
                           : exp(-(g_RT[4] - g_RT[6] + g_RT[19] - g_RT[20])));
  // reaction 86:  CH3O + O2 <=> CH2O + HO2
  k_f = 4.38e-25 * exp((9.5) * logT - (-2768.21065377671) * invT);
  qf[94] *= k_f;
  qr[94] *= k_f * (kc_fast ? (ge[3] * inv_ge[8] * ge[18] * inv_ge[20])
                           : exp(-(g_RT[3] - g_RT[8] + g_RT[18] - g_RT[20])));
  // reaction 87:  CH3O + H <=> CH2O + H2
  k_f = 20000000.0;
  qf[95] *= k_f;
  qr[95] *= k_f * (kc_fast ? (inv_ge[1] * ge[18] * inv_ge[20] * ge[2])
                           : exp(-(-g_RT[1] + g_RT[2] + g_RT[18] - g_RT[20])));
  // reaction 88:  CH3O + HO2 <=> CH2O + H2O2
  k_f = 301000.0;
  qf[96] *= k_f;
  qr[96] *= k_f * (kc_fast ? (ge[8] * inv_ge[20] * ge[18] * inv_ge[7])
                           : exp(-(-g_RT[7] + g_RT[8] + g_RT[18] - g_RT[20])));
  // reaction 89:  CH3 + CH3O <=> CH2O + CH4
  k_f = 12000000.0;
  qf[97] *= k_f;
  qr[97] *=
    k_f * (kc_fast ? (ge[18] * inv_ge[11] * ge[12] * inv_ge[20])
                   : exp(-(-g_RT[11] + g_RT[12] + g_RT[18] - g_RT[20])));
  // reaction 90:  2 CH3O <=> CH2O + CH3OH
  k_f = 60300000.0;
  qf[98] *= k_f;
  qr[98] *=
    k_f * (kc_fast ? (ge[18] * inv_ge[20] * ge[18] * inv_ge[17])
                   : exp(-(-g_RT[17] + 2.000000 * g_RT[18] - g_RT[20])));
  // reaction 91:  CH2O + O <=> HCO + OH
  k_f = 6260.0 * exp((1.15) * logT - (1137.27614570721) * invT);
  qf[99] *= k_f;
  qr[99] *= k_f * (kc_fast ? (inv_ge[6] * inv_ge[21] * ge[20] * ge[4])
                           : exp(-(g_RT[4] - g_RT[6] + g_RT[20] - g_RT[21])));
  // reaction 92:  CH2O + H <=> H2 + HCO
  k_f = 57.4 * exp((1.9) * logT - (1378.82152178662) * invT);
  qf[100] *= k_f;
  qr[100] *= k_f * (kc_fast ? (inv_ge[1] * inv_ge[21] * ge[20] * ge[2])
                            : exp(-(-g_RT[1] + g_RT[2] + g_RT[20] - g_RT[21])));
  // reaction 93:  CH2O + OH <=> H2O + HCO
  k_f = 78.2 * exp((1.63) * logT - (-530.896607841198) * invT);
  qf[101] *= k_f;
  qr[101] *= k_f * (kc_fast ? (ge[6] * inv_ge[21] * ge[20] * inv_ge[5])
                            : exp(-(-g_RT[5] + g_RT[6] + g_RT[20] - g_RT[21])));
  // reaction 94:  CH2O + HO2 <=> H2O2 + HCO
  k_f = 0.0188 * exp((2.7) * logT - (5797.08902590578) * invT);
  qf[102] *= k_f;
  qr[102] *= k_f * (kc_fast ? (inv_ge[21] * ge[8] * inv_ge[7] * ge[20])
                            : exp(-(-g_RT[7] + g_RT[8] + g_RT[20] - g_RT[21])));
  // reaction 95:  CH2O + CH3 <=> CH4 + HCO
  k_f = 3.83e-05 * exp((3.36) * logT - (2169.88262844668) * invT);
  qf[103] *= k_f;
  qr[103] *=
    k_f * (kc_fast ? (inv_ge[21] * ge[12] * ge[20] * inv_ge[11])
                   : exp(-(-g_RT[11] + g_RT[12] + g_RT[20] - g_RT[21])));
  // reaction 96:  CH2O + CH3O <=> CH3OH + HCO
  k_f = 662000.0 * exp(-(1154.38560984617) * invT);
  qf[104] *= k_f;
  qr[104] *=
    k_f * (kc_fast ? (inv_ge[21] * ge[18] * ge[20] * inv_ge[17])
                   : exp(-(-g_RT[17] + g_RT[18] + g_RT[20] - g_RT[21])));
  // reaction 97:  HCO + M <=> CO + H + M
  k_f = 570000.0 * exp((0.66) * logT - (7482.87446312665) * invT);
  Corr = tb0;
  qf[11] *= Corr * k_f;
  qr[11] *= Corr * k_f *
            (kc_fast ? (ge[21] * inv_ge[9] * inv_ge[2])
                     : exp(-(-g_RT[2] - g_RT[9] + g_RT[21]))) *
            (refCinv);
  // reaction 98:  HCO + O2 <=> CO + HO2
  k_f = 7580000.0 * exp(-(206.320008734494) * invT);
  qf[105] *= k_f;
  qr[105] *= k_f * (kc_fast ? (ge[3] * inv_ge[8] * ge[21] * inv_ge[9])
                            : exp(-(g_RT[3] - g_RT[8] - g_RT[9] + g_RT[21])));
  // reaction 99:  HCO + O <=> CO + OH
  k_f = 30200000.0;
  qf[106] *= k_f;
  qr[106] *= k_f * (kc_fast ? (inv_ge[6] * ge[21] * inv_ge[9] * ge[4])
                            : exp(-(g_RT[4] - g_RT[6] - g_RT[9] + g_RT[21])));
  // reaction 100:  H + HCO <=> CO + H2
  k_f = 73400000.0;
  qf[107] *= k_f;
  qr[107] *= k_f * (kc_fast ? (inv_ge[1] * ge[21] * inv_ge[9] * ge[2])
                            : exp(-(-g_RT[1] + g_RT[2] - g_RT[9] + g_RT[21])));
  // reaction 101:  HCO + OH <=> CO + H2O
  k_f = 30110000.0;
  qf[108] *= k_f;
  qr[108] *= k_f * (kc_fast ? (ge[6] * ge[21] * inv_ge[9] * inv_ge[5])
                            : exp(-(-g_RT[5] + g_RT[6] - g_RT[9] + g_RT[21])));
  // reaction 102:  CH3 + HCO <=> CH4 + CO
  k_f = 26500000.0;
  qf[109] *= k_f;
  qr[109] *=
    k_f * (kc_fast ? (ge[21] * inv_ge[11] * ge[12] * inv_ge[9])
                   : exp(-(-g_RT[9] - g_RT[11] + g_RT[12] + g_RT[21])));
  // reaction 103:  2 HCO <=> CH2O + CO
  k_f = 18000000.0;
  qf[110] *= k_f;
  qr[110] *=
    k_f * (kc_fast ? (ge[21] * ge[21] * inv_ge[9] * inv_ge[20])
                   : exp(-(-g_RT[9] - g_RT[20] + 2.000000 * g_RT[21])));
  // reaction 104:  HCO + O <=> CO2 + H
  k_f = 30000000.0;
  qf[111] *= k_f;
  qr[111] *= k_f * (kc_fast ? (ge[21] * inv_ge[2] * ge[4] * inv_ge[10])
                            : exp(-(-g_RT[2] + g_RT[4] - g_RT[10] + g_RT[21])));
  // reaction 105:  HCO + HO2 => CO2 + H + OH
  k_f = 30000000.0;
  qf[112] *= k_f;
  // reaction 106:  CH2O + H (+M) <=> CH2OH (+M)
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
  qf[6] *= Corr * k_f;
  qr[6] *= Corr * k_f *
           (kc_fast ? (inv_ge[19] * ge[20] * ge[2])
                    : exp(-(g_RT[2] - g_RT[19] + g_RT[20]))) *
           (refC);
  // reaction 107:  CH3O (+M) <=> CH2O + H (+M)
  k_f = 68000000000000.0 * exp(-(13169.2551916627) * invT);
  {
    const amrex::Real lnPred = lntb0 + (12.524526376648708) + (-3.0) * logT -
                               (-937.4979909082012) * invT;
    const amrex::Real redP = exp(lnPred);
    const amrex::Real F = redP / (1.0 + redP);
    const amrex::Real lnFcent =
      log(0.1 * exp(-T * 0.0004) + 0.9 * exp(-T * 0.000769230769230769));
    const amrex::Real troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
    const amrex::Real troe =
      troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
    const amrex::Real F_troe = exp(lnFcent / (1.0 + troe * troe));
    Corr = F * F_troe;
  }
  qf[7] *= Corr * k_f;
  qr[7] *= Corr * k_f *
           (kc_fast ? (ge[18] * inv_ge[20] * inv_ge[2])
                    : exp(-(-g_RT[2] + g_RT[18] - g_RT[20]))) *
           (refCinv);
  // reaction 108:  O + OH + M <=> HO2 + M
  k_f = 10000.0;
  Corr = tb1;
  qf[12] *= Corr * k_f;
  qr[12] *= Corr * k_f *
            (kc_fast ? (ge[6] * inv_ge[8] * ge[4])
                     : exp(-(g_RT[4] + g_RT[6] - g_RT[8]))) *
            (refC);
  // reaction 109:  CH + OH <=> C + H2O
  k_f = 40.0 * (T * T) * exp(-(1509.6586004963) * invT);
  qf[113] *= k_f;
  qr[113] *= k_f * (kc_fast ? (ge[6] * inv_ge[5] * inv_ge[15] * ge[16])
                            : exp(-(-g_RT[5] + g_RT[6] - g_RT[15] + g_RT[16])));
  // reaction 110:  CH2 + HCO <=> CH3 + CO
  k_f = 20000000.0;
  qf[114] *= k_f;
  qr[114] *=
    k_f * (kc_fast ? (ge[21] * inv_ge[12] * inv_ge[9] * ge[13])
                   : exp(-(-g_RT[9] - g_RT[12] + g_RT[13] + g_RT[21])));
  // reaction 111:  CH2 + O <=> CO + H2
  k_f = 50000000.0;
  qf[115] *= k_f;
  qr[115] *= k_f * (kc_fast ? (inv_ge[1] * inv_ge[9] * ge[4] * ge[13])
                            : exp(-(-g_RT[1] + g_RT[4] - g_RT[9] + g_RT[13])));
  // reaction 112:  CH2 + OH <=> CH2O + H
  k_f = 30000000.0;
  qf[116] *= k_f;
  qr[116] *= k_f * (kc_fast ? (ge[6] * inv_ge[20] * inv_ge[2] * ge[13])
                            : exp(-(-g_RT[2] + g_RT[6] + g_RT[13] - g_RT[20])));
  // reaction 113:  CH2 + CO2 <=> CH2O + CO
  k_f = 110000.0 * exp(-(503.219533498766) * invT);
  qf[117] *= k_f;
  qr[117] *=
    k_f * (kc_fast ? (inv_ge[9] * ge[10] * ge[13] * inv_ge[20])
                   : exp(-(-g_RT[9] + g_RT[10] + g_RT[13] - g_RT[20])));
  // reaction 114:  CH2(S) + O <=> CO + 2 H
  k_f = 30000000.0;
  qf[118] *= k_f;
  qr[118] *=
    k_f *
    (kc_fast ? (inv_ge[9] * inv_ge[2] * ge[4] * inv_ge[2] * ge[14])
             : exp(-(-2.000000 * g_RT[2] + g_RT[4] - g_RT[9] + g_RT[14]))) *
    (refCinv);
  // reaction 115:  CH2(S) + CH4 <=> 2 CH3
  k_f = 43000000.0;
  qf[119] *= k_f;
  qr[119] *=
    k_f * (kc_fast ? (inv_ge[12] * inv_ge[12] * ge[14] * ge[11])
                   : exp(-(g_RT[11] - 2.000000 * g_RT[12] + g_RT[14])));
  // reaction 116:  CH3OH + H => CH3 + H2O
  k_f = 650000.0 * exp(-(2667.06352754346) * invT);
  qf[120] *= k_f;
  // reaction 117:  CH2O + O => CO2 + 2 H
  k_f = 20000000.0 * exp(-(2516.09766749383) * invT);
  qf[121] *= k_f;
  // reaction 118:  CH2O + OH => CO2 + H + H2
  k_f = 100000.0;
  qf[122] *= k_f;
  // reaction 119:  CH3O + CO <=> CH3 + CO2
  k_f = 500000.0 * exp(-(3270.92696774198) * invT);
  qf[123] *= k_f;
  qr[123] *= k_f * (kc_fast ? (ge[18] * inv_ge[12] * ge[9] * inv_ge[10])
                            : exp(-(g_RT[9] - g_RT[10] - g_RT[12] + g_RT[18])));
  // reaction 120:  CH3 + O + M => CH3O + M
  k_f = 50000.0;
  Corr = tb1;
  qf[13] *= Corr * k_f;
  // reaction 121:  HCO + HO2 <=> CO + H2O2
  k_f = 400000.0;
  qf[124] *= k_f;
  qr[124] *= k_f * (kc_fast ? (ge[21] * ge[8] * inv_ge[9] * inv_ge[7])
                            : exp(-(-g_RT[7] + g_RT[8] - g_RT[9] + g_RT[21])));
  // reaction 122:  CH3O + OH => CH2O + H2O
  k_f = 15000000.0;
  qf[125] *= k_f;
  // reaction 123:  CH2OH + CH3 => CH2O + CH4
  k_f = 15000000.0;
  qf[126] *= k_f;
  // reaction 124:  CH + O <=> CHO+ + E
  k_f = 1746000000000.0 * exp((-2.19) * logT - (165.000149619377) * invT);
  qf[127] *= k_f;
  qr[127] *= k_f * (kc_fast ? (inv_ge[25] * ge[4] * inv_ge[22] * ge[16])
                            : exp(-(g_RT[4] + g_RT[16] - g_RT[22] - g_RT[25])));
  // reaction 125:  CHO+ + H2O <=> CO + H3O+
  k_f = 26080000000.0 * exp((-0.5) * logT);
  qf[128] *= k_f;
  qr[128] *= k_f * (kc_fast ? (inv_ge[9] * ge[5] * ge[22] * inv_ge[23])
                            : exp(-(g_RT[5] - g_RT[9] + g_RT[22] - g_RT[23])));
  // reaction 126:  E + H3O+ <=> H + H2O
  k_f = 739500000000.0 * exp((-0.5) * logT);
  qf[129] *= k_f;
  qr[129] *= k_f * (kc_fast ? (ge[25] * inv_ge[2] * inv_ge[5] * ge[23])
                            : exp(-(-g_RT[2] - g_RT[5] + g_RT[23] + g_RT[25])));
  // reaction 127:  E + H3O+ <=> 2 H + OH
  k_f = 3181000000000.0 * exp((-0.5) * logT);
  qf[130] *= k_f;
  qr[130] *=
    k_f *
    (kc_fast ? (ge[25] * inv_ge[6] * inv_ge[2] * ge[23] * inv_ge[2])
             : exp(-(-2.000000 * g_RT[2] - g_RT[6] + g_RT[23] + g_RT[25]))) *
    (refCinv);
  // reaction 128:  E + H3O+ <=> H2 + OH
  k_f = 560100000000.0 * exp((-0.5) * logT);
  qf[131] *= k_f;
  qr[131] *= k_f * (kc_fast ? (ge[25] * inv_ge[1] * inv_ge[6] * ge[23])
                            : exp(-(-g_RT[1] - g_RT[6] + g_RT[23] + g_RT[25])));
  // reaction 129:  H2 + O2- <=> E + H2O2
  k_f = 602000000.0;
  qf[132] *= k_f;
  qr[132] *= k_f * (kc_fast ? (inv_ge[25] * ge[1] * ge[24] * inv_ge[7])
                            : exp(-(g_RT[1] - g_RT[7] + g_RT[24] - g_RT[25])));
  // reaction 130:  H + O2- <=> E + HO2
  k_f = 723000000.0;
  qf[133] *= k_f;
  qr[133] *= k_f * (kc_fast ? (inv_ge[25] * inv_ge[8] * ge[24] * ge[2])
                            : exp(-(g_RT[2] - g_RT[8] + g_RT[24] - g_RT[25])));
  // reaction 131:  E + O2 + O2 <=> O2- + O2
  k_f = 1520000000.0 * (invT)*exp(-(600.159744431968) * invT);
  qf[14] *= k_f;
  qr[14] *= k_f *
            (kc_fast ? (ge[25] * ge[3] * inv_ge[24])
                     : exp(-(g_RT[3] - g_RT[24] + g_RT[25]))) *
            (refC);
  // reaction 132:  E + O2 + H2O <=> O2- + H2O
  k_f = 5080000.0;
  qf[15] *= k_f;
  qr[15] *= k_f *
            (kc_fast ? (ge[25] * ge[3] * inv_ge[24])
                     : exp(-(g_RT[3] - g_RT[24] + g_RT[25]))) *
            (refC);
  // reaction 133:  E + O2 + N2 <=> O2- + N2
  k_f = 3590000000.0 * (invT * invT) * exp(-(69.7562917335989) * invT);
  qf[16] *= k_f;
  qr[16] *= k_f *
            (kc_fast ? (ge[25] * ge[3] * inv_ge[24])
                     : exp(-(g_RT[3] - g_RT[24] + g_RT[25]))) *
            (refC);
}

template <typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
productionRate(
  R* AMREX_RESTRICT wdot,
  const R* AMREX_RESTRICT sc,
  const pele::physics::pack::identity_t<R> T)
{
  const R invT = 1.0 / T;
  [[maybe_unused]] const R logT = log(T);

  // reference concentration: P_atm / (RT) in inverse mol/m^3
  const R refC = 101325 / 8.31446261815324 * invT;
  [[maybe_unused]] const R refCinv = 1 / refC;
#ifdef PELE_EXP_BATCHES
  // the exps of T, evaluated together (one cell at a time)
  [[maybe_unused]] R kexp[94];
  if constexpr (!pele::physics::pack::is_pack<R>) {
    R karg[94];
    karg[0] = (0.9) * logT - (24531.4490385313) * invT;
    karg[1] = -1e-16 * invT;
    karg[2] = (0.44) * logT;
    karg[3] = (-0.63) * logT - (192.733081330027) * invT;
    karg[4] = -T * 0.0135135135135135;
    karg[5] = -T * 0.000340020401224073;
    karg[6] = -6964.0 * invT;
    karg[7] = (-0.8) * logT;
    karg[8] = -T * 0.0128205128205128;
    karg[9] = -T * 0.00050125313283208;
    karg[10] = -5590.0 * invT;
    karg[11] = (-0.615) * logT - (46568.2375616959) * invT;
    karg[12] = -T * 2.81056773468241e-05;
    karg[13] = -T * 0.000896057347670251;
    karg[14] = -9023.0 * invT;
    karg[15] = (-1.017) * logT - (46151.2698562388) * invT;
    karg[16] = -T * 0.000303951367781155;
    karg[17] = -T * 2.11327134404057e-05;
    karg[18] = -47110.0 * invT;
    karg[19] = (0.454) * logT - (1811.59032059556) * invT;
    karg[20] = -T * 0.00970873786407767;
    karg[21] = -T * 0.000774593338497289;
    karg[22] = -4160.0 * invT;
    karg[23] = -(13169.2551916627) * invT;
    karg[24] = -T * 0.0004;
    karg[25] = -T * 0.000769230769230769;
    karg[26] = -(1199.67536786106) * invT;
    karg[27] = -2.79 * logT - (2108.99306489333) * invT;
    karg[28] = (0.66) * logT - (7482.87446312665) * invT;
    karg[29] = -(600.159744431968) * invT;
    karg[30] = -(69.7562917335989) * invT;
    karg[31] = (2.67) * logT - (3166.25730477423) * invT;
    karg[32] = -(3517.50453915637) * invT;
    karg[33] = -(7692.21378906213) * invT;
    karg[34] = (1.704) * logT - (7541.6505046393) * invT;
    karg[35] = -(1997.7815479901) * invT;
    karg[36] = -(3019.31720099259) * invT;
    karg[37] = -(160.023811652608) * invT;
    karg[38] = -(3657.90278900253) * invT;
    karg[39] = -(148.449762382136) * invT;
    karg[40] = (1.083) * logT - (278.672913260947) * invT;
    karg[41] = -(-549.998821332811) * invT;
    karg[42] = -(5499.98821332811) * invT;
    karg[43] = -(5555.98648301585) * invT;
    karg[44] = -(-708.996065137081) * invT;
    karg[45] = (2.053) * logT - (-178.995188065511) * invT;
    karg[46] = (-0.664) * logT - (166.96824121489) * invT;
    karg[47] = (2.18) * logT - (9027.75843096786) * invT;
    karg[48] = (2.5) * logT - (4824.36566765267) * invT;
    karg[49] = (1.5) * logT - (4327.68798808939) * invT;
    karg[50] = (2.6) * logT - (1102.0507783623) * invT;
    karg[51] = (3.74) * logT - (10572.6423988091) * invT;
    karg[52] = (2.23) * logT - (-1520.72943023327) * invT;
    karg[53] = -(4161.62554203479) * invT;
    karg[54] = -(301.93172009926) * invT;
    karg[55] = -(754.829300248149) * invT;
    karg[56] = -(369.866357121593) * invT;
    karg[57] = -(1509.6586004963) * invT;
    karg[58] = -(-379.930747791568) * invT;
    karg[59] = -(344.705380446655) * invT;
    karg[60] = -(14251.177188685) * invT;
    karg[61] = (3.283) * logT - (4078.5943190075) * invT;
    karg[62] = (0.05) * logT - (-68.4378565558322) * invT;
    karg[63] = (-3.155) * logT - (3524.04639309186) * invT;
    karg[64] = (0.287) * logT - (140.901469379654) * invT;
    karg[65] = (0.134) * logT - (2838.66138846654) * invT;
    karg[66] = (0.965) * logT - (6068.82757399512) * invT;
    karg[67] = (2.568) * logT - (2011.77105102137) * invT;
    karg[68] = (0.269) * logT - (-345.963429280401) * invT;
    karg[69] = (2.56) * logT - (5183.16119503729) * invT;
    karg[70] = (2.55) * logT - (2737.51426223329) * invT;
    karg[71] = (2.5) * logT - (1549.9161631762) * invT;
    karg[72] = (3.03) * logT - (-383.956504059558) * invT;
    karg[73] = (2.65) * logT - (-405.947197673454) * invT;
    karg[74] = (2.27) * logT - (21519.931740308) * invT;
    karg[75] = -(10099.9682909937) * invT;
    karg[76] = -(9451.56992208052) * invT;
    karg[77] = (3.953) * logT - (3550.26413078714) * invT;
    karg[78] = (2.425) * logT - (4317.37198765266) * invT;
    karg[79] = -(2524.65239956331) * invT;
    karg[80] = (9.5) * logT - (-2768.21065377671) * invT;
    karg[81] = (1.15) * logT - (1137.27614570721) * invT;
    karg[82] = (1.9) * logT - (1378.82152178662) * invT;
    karg[83] = (1.63) * logT - (-530.896607841198) * invT;
    karg[84] = (2.7) * logT - (5797.08902590578) * invT;
    karg[85] = (3.36) * logT - (2169.88262844668) * invT;
    karg[86] = -(1154.38560984617) * invT;
    karg[87] = -(206.320008734494) * invT;
    karg[88] = -(503.219533498766) * invT;
    karg[89] = -(2667.06352754346) * invT;
    karg[90] = -(2516.09766749383) * invT;
    karg[91] = -(3270.92696774198) * invT;
    karg[92] = (-2.19) * logT - (165.000149619377) * invT;
    karg[93] = (-0.5) * logT;
    pele::physics::pack::exp_array(karg, kexp, 94);
  }
#endif

  for (int i = 0; i < 26; ++i) {
    wdot[i] = pele::physics::pack::splat<R>(0.0);
  }

  // compute the mixture concentration
  [[maybe_unused]] R mixture = pele::physics::pack::splat<R>(0.0);
  for (int i = 0; i < 26; ++i) {
    mixture += sc[i];
  }

  // compute the Gibbs free energy
  R g_RT[26];
  gibbs(g_RT, T);
  // Kc from shared exp(-g/RT) factors where no factor or partial product can
  // overflow (checked by CEPTR on this T range); exp of the sum otherwise and
  // in single precision
  const bool kc_fast = sizeof(amrex::Real) == sizeof(double) &&
                       pele::physics::pack::all((T >= 200.0) & (T <= 10000.0));
  [[maybe_unused]] R ge[26] = {}, inv_ge[26] = {};
  if (kc_fast) {
#ifdef PELE_EXP_BATCHES
    if constexpr (!pele::physics::pack::is_pack<R>) {
      R mg[26];
      for (int i = 0; i < 26; ++i) {
        mg[i] = -g_RT[i];
      }
      pele::physics::pack::exp_array(mg, ge, 26);
      for (int i = 0; i < 26; ++i) {
        inv_ge[i] = 1.0 / ge[i];
      }
    } else
#endif
    {
      for (int i = 0; i < 26; ++i) {
        ge[i] = exp(-g_RT[i]);
        inv_ge[i] = 1.0 / ge[i];
      }
    }
  }

  // third-body enhancements used by several reactions
  const R tb0 = mixture + sc[1] + (5) * sc[5] + (0.5) * sc[9] + sc[10] + sc[11];
  const R lntb0 =
    log(pele::physics::pack::max(tb0, pele::physics::pack::splat<R>(1e-20)));
  const R tb1 = mixture;
  const R lntb1 =
    log(pele::physics::pack::max(tb1, pele::physics::pack::splat<R>(1e-20)));

  {
    // reaction 6:  H2O2 (+M) <=> 2 OH (+M)
    const R k_f =
      2000000000000.0 * PELE_KEXP(0, (0.9) * logT - (24531.4490385313) * invT);
    R Corr = mixture + (0.5) * sc[0] + (2.7) * sc[1] + (0.2) * sc[3] +
             (6.65) * sc[5] + (6.7) * sc[7] + (1.8) * sc[9] + (0.6) * sc[10];
    {
      const R lnPred = log(
                         pele::physics::pack::max(
                           Corr, pele::physics::pack::splat<R>(1e-20))) +
                       (14.034646087880946) + (-3.1999999999999997) * logT;
      const R redP = exp(lnPred);
      const R F = redP / (1.0 + redP);
      const R lnFcent = log(0.43 + PELE_KEXP(1, -1e-16 * invT));
      const R troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const R troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const R F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const R qf = Corr * k_f * (sc[7]);
    const R qr = Corr * k_f *
                 (kc_fast ? (inv_ge[6] * inv_ge[6] * ge[7])
                          : exp(-(-2.000000 * g_RT[6] + g_RT[7]))) *
                 (refCinv) * ((sc[6] * sc[6]));
    const R qdot = qf - qr;
    wdot[6] += 2.000000 * qdot;
    wdot[7] -= qdot;
  }

  {
    // reaction 19:  H + O2 (+M) <=> HO2 (+M)
    const R k_f = 4650000.0 * PELE_KEXP(2, (0.44) * logT);
    R Corr = mixture + (0.3) * sc[1] + (9) * sc[5] + (0.9) * sc[9] +
             (2.8) * sc[10] + sc[11];
    {
      const R lnPred = log(
                         pele::physics::pack::max(
                           Corr, pele::physics::pack::splat<R>(1e-20))) +
                       (1.3196029866212184) + (-1.67) * logT;
      const R redP = exp(lnPred);
      const R F = redP / (1.0 + redP);
      const R lnFcent = pele::physics::pack::splat<R>(log(0.67));
      const R troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const R troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const R F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const R qf = Corr * k_f * (sc[2] * sc[3]);
    const R qr = Corr * k_f *
                 (kc_fast ? (ge[3] * inv_ge[8] * ge[2])
                          : exp(-(g_RT[2] + g_RT[3] - g_RT[8]))) *
                 (refC) * (sc[8]);
    const R qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[3] -= qdot;
    wdot[8] += qdot;
  }

  {
    // reaction 24:  CH3 + H (+M) <=> CH4 (+M)
    const R k_f =
      12700000000.0 * PELE_KEXP(3, (-0.63) * logT - (192.733081330027) * invT);
    R Corr;
    {
      const R lnPred = lntb0 + (25.997677682640894) + (-4.13) * logT -
                       (1035.1225804069613) * invT;
      const R redP = exp(lnPred);
      const R F = redP / (1.0 + redP);
      const R lnFcent = log(
        0.217 * PELE_KEXP(4, -T * 0.0135135135135135) +
        0.783 * PELE_KEXP(5, -T * 0.000340020401224073) +
        PELE_KEXP(6, -6964.0 * invT));
      const R troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const R troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const R F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const R qf = Corr * k_f * (sc[2] * sc[12]);
    const R qr = Corr * k_f *
                 (kc_fast ? (ge[12] * inv_ge[11] * ge[2])
                          : exp(-(g_RT[2] - g_RT[11] + g_RT[12]))) *
                 (refC) * (sc[11]);
    const R qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[11] += qdot;
    wdot[12] -= qdot;
  }

  {
    // reaction 43:  CH2 + H (+M) <=> CH3 (+M)
    const R k_f = 25000000000.0 * PELE_KEXP(7, (-0.8) * logT);
    R Corr;
    {
      const R lnPred = lntb0 + (11.759785542901755) + (-2.34) * logT -
                       (618.9600262034819) * invT;
      const R redP = exp(lnPred);
      const R F = redP / (1.0 + redP);
      const R lnFcent = log(
        0.32 * PELE_KEXP(8, -T * 0.0128205128205128) +
        0.68 * PELE_KEXP(9, -T * 0.00050125313283208) +
        PELE_KEXP(10, -5590.0 * invT));
      const R troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const R troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const R F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const R qf = Corr * k_f * (sc[2] * sc[13]);
    const R qr = Corr * k_f *
                 (kc_fast ? (inv_ge[12] * ge[2] * ge[13])
                          : exp(-(g_RT[2] - g_RT[12] + g_RT[13]))) *
                 (refC) * (sc[12]);
    const R qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[12] += qdot;
    wdot[13] -= qdot;
  }

  {
    // reaction 66:  CH3OH (+M) <=> CH3 + OH (+M)
    const R k_f =
      2.084e+18 * PELE_KEXP(11, (-0.615) * logT - (46568.2375616959) * invT);
    R Corr;
    {
      const R lnPred = lntb1 + (43.420292751103915) + (-6.38) * logT -
                       (2743.3516088218676) * invT;
      const R redP = exp(lnPred);
      const R F = redP / (1.0 + redP);
      const R lnFcent = log(
        1.4748 * PELE_KEXP(12, -T * 2.81056773468241e-05) +
        -0.4748 * PELE_KEXP(13, -T * 0.000896057347670251) +
        PELE_KEXP(14, -9023.0 * invT));
      const R troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const R troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const R F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const R qf = Corr * k_f * (sc[17]);
    const R qr = Corr * k_f *
                 (kc_fast ? (inv_ge[6] * inv_ge[12] * ge[17])
                          : exp(-(-g_RT[6] - g_RT[12] + g_RT[17]))) *
                 (refCinv) * (sc[6] * sc[12]);
    const R qdot = qf - qr;
    wdot[6] += qdot;
    wdot[12] += qdot;
    wdot[17] -= qdot;
  }

  {
    // reaction 67:  CH3OH (+M) <=> CH2(S) + H2O (+M)
    const R k_f =
      3.121e+18 * PELE_KEXP(15, (-1.017) * logT - (46151.2698562388) * invT);
    R Corr;
    {
      const R lnPred = lntb1 + (52.17897811984623) +
                       (-7.210000000000001) * logT -
                       (3877.3568275613434) * invT;
      const R redP = exp(lnPred);
      const R F = redP / (1.0 + redP);
      const R lnFcent = log(
        -1.545 * PELE_KEXP(16, -T * 0.000303951367781155) +
        2.545 * PELE_KEXP(17, -T * 2.11327134404057e-05) +
        PELE_KEXP(18, -47110.0 * invT));
      const R troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const R troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const R F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const R qf = Corr * k_f * (sc[17]);
    const R qr = Corr * k_f *
                 (kc_fast ? (ge[17] * inv_ge[5] * inv_ge[14])
                          : exp(-(-g_RT[5] - g_RT[14] + g_RT[17]))) *
                 (refCinv) * (sc[5] * sc[14]);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[14] += qdot;
    wdot[17] -= qdot;
  }

  {
    // reaction 106:  CH2O + H (+M) <=> CH2OH (+M)
    const R k_f =
      540000.0 * PELE_KEXP(19, (0.454) * logT - (1811.59032059556) * invT);
    R Corr;
    {
      const R lnPred = lntb0 + (33.091394341810954) + (-5.274) * logT -
                       (1474.4332331513838) * invT;
      const R redP = exp(lnPred);
      const R F = redP / (1.0 + redP);
      const R lnFcent = log(
        0.2813 * PELE_KEXP(20, -T * 0.00970873786407767) +
        0.7187 * PELE_KEXP(21, -T * 0.000774593338497289) +
        PELE_KEXP(22, -4160.0 * invT));
      const R troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const R troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const R F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const R qf = Corr * k_f * (sc[2] * sc[20]);
    const R qr = Corr * k_f *
                 (kc_fast ? (inv_ge[19] * ge[20] * ge[2])
                          : exp(-(g_RT[2] - g_RT[19] + g_RT[20]))) *
                 (refC) * (sc[19]);
    const R qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[19] += qdot;
    wdot[20] -= qdot;
  }

  {
    // reaction 107:  CH3O (+M) <=> CH2O + H (+M)
    const R k_f = 68000000000000.0 * PELE_KEXP(23, -(13169.2551916627) * invT);
    R Corr;
    {
      const R lnPred = lntb0 + (12.524526376648708) + (-3.0) * logT -
                       (-937.4979909082012) * invT;
      const R redP = exp(lnPred);
      const R F = redP / (1.0 + redP);
      const R lnFcent = log(
        0.1 * PELE_KEXP(24, -T * 0.0004) +
        0.9 * PELE_KEXP(25, -T * 0.000769230769230769));
      const R troe_cp = -0.9210340371976184 - 0.67 * lnFcent + lnPred;
      const R troe =
        troe_cp / (1.7269388197455344 - 1.27 * lnFcent - 0.14 * troe_cp);
      const R F_troe = exp(lnFcent / (1.0 + troe * troe));
      Corr = F * F_troe;
    }
    const R qf = Corr * k_f * (sc[18]);
    const R qr = Corr * k_f *
                 (kc_fast ? (ge[18] * inv_ge[20] * inv_ge[2])
                          : exp(-(-g_RT[2] + g_RT[18] - g_RT[20]))) *
                 (refCinv) * (sc[2] * sc[20]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[18] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 20:  CO + O (+M) <=> CO2 (+M)
    const R k_f = 13620.0 * PELE_KEXP(26, -(1199.67536786106) * invT);
    R Corr = mixture + sc[1] + (11) * sc[5] + (0.75) * sc[9] + (2.6) * sc[10];
    {
      const R redP = Corr / k_f * 1170000000000.0 *
                     PELE_KEXP(27, -2.79 * logT - (2108.99306489333) * invT);
      Corr = redP / (1.0 + redP);
    }
    const R qf = Corr * k_f * (sc[4] * sc[9]);
    const R qr = Corr * k_f *
                 (kc_fast ? (ge[9] * ge[4] * inv_ge[10])
                          : exp(-(g_RT[4] + g_RT[9] - g_RT[10]))) *
                 (refC) * (sc[10]);
    const R qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[9] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 3:  H + OH + M <=> H2O + M
    const R k_f = 35000000000.0 * (invT * invT);
    const R Corr = mixture + (-0.27) * sc[1] + (2.65) * sc[5] + sc[11];
    const R qf = Corr * k_f * (sc[2] * sc[6]);
    const R qr = Corr * k_f *
                 (kc_fast ? (ge[6] * ge[2] * inv_ge[5])
                          : exp(-(g_RT[2] - g_RT[5] + g_RT[6]))) *
                 (refC) * (sc[5]);
    const R qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[5] += qdot;
    wdot[6] -= qdot;
  }

  {
    // reaction 5:  H + O + M <=> OH + M
    const R k_f = 4714000.0 * (invT);
    const R Corr =
      mixture + (1.5) * sc[1] + (11) * sc[5] + (0.5) * sc[9] + sc[10] + sc[11];
    const R qf = Corr * k_f * (sc[2] * sc[4]);
    const R qr = Corr * k_f *
                 (kc_fast ? (inv_ge[6] * ge[2] * ge[4])
                          : exp(-(g_RT[2] + g_RT[4] - g_RT[6]))) *
                 (refC) * (sc[6]);
    const R qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[4] -= qdot;
    wdot[6] += qdot;
  }

  {
    // reaction 97:  HCO + M <=> CO + H + M
    const R k_f =
      570000.0 * PELE_KEXP(28, (0.66) * logT - (7482.87446312665) * invT);
    const R Corr = tb0;
    const R qf = Corr * k_f * (sc[21]);
    const R qr = Corr * k_f *
                 (kc_fast ? (ge[21] * inv_ge[9] * inv_ge[2])
                          : exp(-(-g_RT[2] - g_RT[9] + g_RT[21]))) *
                 (refCinv) * (sc[2] * sc[9]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[9] += qdot;
    wdot[21] -= qdot;
  }

  {
    // reaction 108:  O + OH + M <=> HO2 + M
    const R k_f = pele::physics::pack::splat<R>(10000.0);
    const R Corr = tb1;
    const R qf = Corr * k_f * (sc[4] * sc[6]);
    const R qr = Corr * k_f *
                 (kc_fast ? (ge[6] * inv_ge[8] * ge[4])
                          : exp(-(g_RT[4] + g_RT[6] - g_RT[8]))) *
                 (refC) * (sc[8]);
    const R qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[6] -= qdot;
    wdot[8] += qdot;
  }

  {
    // reaction 120:  CH3 + O + M => CH3O + M
    const R k_f = pele::physics::pack::splat<R>(50000.0);
    const R Corr = tb1;
    const R qf = Corr * k_f * (sc[4] * sc[12]);
    const R qr = pele::physics::pack::splat<R>(0.0);
    const R qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[12] -= qdot;
    wdot[18] += qdot;
  }

  {
    // reaction 131:  E + O2 + O2 <=> O2- + O2
    const R k_f =
      1520000000.0 * (invT)*PELE_KEXP(29, -(600.159744431968) * invT);
    const R qf = k_f * ((sc[3] * sc[3]) * sc[25]);
    const R qr = k_f *
                 (kc_fast ? (ge[25] * ge[3] * inv_ge[24])
                          : exp(-(g_RT[3] - g_RT[24] + g_RT[25]))) *
                 (refC) * (sc[3] * sc[24]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[24] += qdot;
    wdot[25] -= qdot;
  }

  {
    // reaction 132:  E + O2 + H2O <=> O2- + H2O
    const R k_f = pele::physics::pack::splat<R>(5080000.0);
    const R qf = k_f * (sc[3] * sc[5] * sc[25]);
    const R qr = k_f *
                 (kc_fast ? (ge[25] * ge[3] * inv_ge[24])
                          : exp(-(g_RT[3] - g_RT[24] + g_RT[25]))) *
                 (refC) * (sc[5] * sc[24]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[24] += qdot;
    wdot[25] -= qdot;
  }

  {
    // reaction 133:  E + O2 + N2 <=> O2- + N2
    const R k_f =
      3590000000.0 * (invT * invT) * PELE_KEXP(30, -(69.7562917335989) * invT);
    const R qf = k_f * (sc[0] * sc[3] * sc[25]);
    const R qr = k_f *
                 (kc_fast ? (ge[25] * ge[3] * inv_ge[24])
                          : exp(-(g_RT[3] - g_RT[24] + g_RT[25]))) *
                 (refC) * (sc[0] * sc[24]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[24] += qdot;
    wdot[25] -= qdot;
  }

  {
    // reaction 0:  H2 + O <=> H + OH
    const R k_f =
      0.0508 * PELE_KEXP(31, (2.67) * logT - (3166.25730477423) * invT);
    const R qf = k_f * (sc[1] * sc[4]);
    const R qr = k_f *
                 (kc_fast ? (ge[1] * inv_ge[6] * ge[4] * inv_ge[2])
                          : exp(-(g_RT[1] - g_RT[2] + g_RT[4] - g_RT[6]))) *
                 (sc[2] * sc[6]);
    const R qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[2] += qdot;
    wdot[4] -= qdot;
    wdot[6] += qdot;
  }

  {
    // reaction 1:  H2 + OH <=> H + H2O
    const R k_f = 43800000.0 * PELE_KEXP(32, -(3517.50453915637) * invT);
    const R qf = k_f * (sc[1] * sc[6]);
    const R qr = k_f *
                 (kc_fast ? (ge[1] * ge[6] * inv_ge[2] * inv_ge[5])
                          : exp(-(g_RT[1] - g_RT[2] - g_RT[5] + g_RT[6]))) *
                 (sc[2] * sc[5]);
    const R qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[2] += qdot;
    wdot[5] += qdot;
    wdot[6] -= qdot;
  }

  {
    // reaction 2:  H + O2 <=> O + OH
    const R k_f = 114000000.0 * PELE_KEXP(33, -(7692.21378906213) * invT);
    const R qf = k_f * (sc[2] * sc[3]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * ge[3] * ge[2] * inv_ge[4])
                          : exp(-(g_RT[2] + g_RT[3] - g_RT[4] - g_RT[6]))) *
                 (sc[4] * sc[6]);
    const R qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[3] -= qdot;
    wdot[4] += qdot;
    wdot[6] += qdot;
  }

  {
    // reaction 4:  H2O + O <=> 2 OH
    const R k_f =
      67.0 * PELE_KEXP(34, (1.704) * logT - (7541.6505046393) * invT);
    const R qf = k_f * (sc[4] * sc[5]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * inv_ge[6] * ge[4] * ge[5])
                          : exp(-(g_RT[4] + g_RT[5] - 2.000000 * g_RT[6]))) *
                 ((sc[6] * sc[6]));
    const R qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[5] -= qdot;
    wdot[6] += 2.000000 * qdot;
  }

  {
    // reaction 7:  H + H2O2 <=> H2O + OH
    const R k_f = 24100000.0 * PELE_KEXP(35, -(1997.7815479901) * invT);
    const R qf = k_f * (sc[2] * sc[7]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * ge[7] * ge[2] * inv_ge[5])
                          : exp(-(g_RT[2] - g_RT[5] - g_RT[6] + g_RT[7]))) *
                 (sc[5] * sc[6]);
    const R qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[5] += qdot;
    wdot[6] += qdot;
    wdot[7] -= qdot;
  }

  {
    // reaction 8:  H + H2O2 <=> H2 + HO2
    const R k_f = 21500.0 * (T)*PELE_KEXP(36, -(3019.31720099259) * invT);
    const R qf = k_f * (sc[2] * sc[7]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * inv_ge[8] * ge[7] * ge[2])
                          : exp(-(-g_RT[1] + g_RT[2] + g_RT[7] - g_RT[8]))) *
                 (sc[1] * sc[8]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[7] -= qdot;
    wdot[8] += qdot;
  }

  {
    // reaction 9:  H2O2 + O <=> HO2 + OH
    const R k_f = 9.55 * (T * T) * PELE_KEXP(35, -(1997.7815479901) * invT);
    const R qf = k_f * (sc[4] * sc[7]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * inv_ge[8] * ge[7] * ge[4])
                          : exp(-(g_RT[4] - g_RT[6] + g_RT[7] - g_RT[8]))) *
                 (sc[6] * sc[8]);
    const R qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[6] += qdot;
    wdot[7] -= qdot;
    wdot[8] += qdot;
  }

  {
    // reaction 10:  H2O2 + OH <=> H2O + HO2
    const R k_f = 1740000.0 * PELE_KEXP(37, -(160.023811652608) * invT);
    const R qf = k_f * (sc[6] * sc[7]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[8] * ge[7] * inv_ge[5])
                          : exp(-(-g_RT[5] + g_RT[6] + g_RT[7] - g_RT[8]))) *
                 (sc[5] * sc[8]);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[7] -= qdot;
    wdot[8] += qdot;
  }

  {
    // reaction 11:  H2O2 + OH <=> H2O + HO2
    const R k_f = 75900000.0 * PELE_KEXP(38, -(3657.90278900253) * invT);
    const R qf = k_f * (sc[6] * sc[7]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[8] * ge[7] * inv_ge[5])
                          : exp(-(-g_RT[5] + g_RT[6] + g_RT[7] - g_RT[8]))) *
                 (sc[5] * sc[8]);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[7] -= qdot;
    wdot[8] += qdot;
  }

  {
    // reaction 12:  H + HO2 <=> 2 OH
    const R k_f = 70790000.0 * PELE_KEXP(39, -(148.449762382136) * invT);
    const R qf = k_f * (sc[2] * sc[8]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * ge[8] * inv_ge[6] * ge[2])
                          : exp(-(g_RT[2] - 2.000000 * g_RT[6] + g_RT[8]))) *
                 ((sc[6] * sc[6]));
    const R qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[6] += 2.000000 * qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 13:  H + HO2 <=> H2 + O2
    const R k_f =
      11402.0 * PELE_KEXP(40, (1.083) * logT - (278.672913260947) * invT);
    const R qf = k_f * (sc[2] * sc[8]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * ge[8] * inv_ge[3] * ge[2])
                          : exp(-(-g_RT[1] + g_RT[2] - g_RT[3] + g_RT[8]))) *
                 (sc[1] * sc[3]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[3] += qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 14:  HO2 + O <=> O2 + OH
    const R k_f = pele::physics::pack::splat<R>(32500000.0);
    const R qf = k_f * (sc[4] * sc[8]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * ge[8] * inv_ge[3] * ge[4])
                          : exp(-(-g_RT[3] + g_RT[4] - g_RT[6] + g_RT[8]))) *
                 (sc[3] * sc[6]);
    const R qdot = qf - qr;
    wdot[3] += qdot;
    wdot[4] -= qdot;
    wdot[6] += qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 15:  HO2 + OH <=> H2O + O2
    const R k_f = 7000000.0 * PELE_KEXP(41, -(-549.998821332811) * invT);
    const R qf = k_f * (sc[6] * sc[8]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[3] * ge[8] * inv_ge[5])
                          : exp(-(-g_RT[3] - g_RT[5] + g_RT[6] + g_RT[8]))) *
                 (sc[3] * sc[5]);
    const R qdot = qf - qr;
    wdot[3] += qdot;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 16:  HO2 + OH <=> H2O + O2
    const R k_f = 450000000.0 * PELE_KEXP(42, -(5499.98821332811) * invT);
    const R qf = k_f * (sc[6] * sc[8]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[3] * ge[8] * inv_ge[5])
                          : exp(-(-g_RT[3] - g_RT[5] + g_RT[6] + g_RT[8]))) *
                 (sc[3] * sc[5]);
    const R qdot = qf - qr;
    wdot[3] += qdot;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[8] -= qdot;
  }

  {
    // reaction 17:  2 HO2 <=> H2O2 + O2
    const R k_f = 100000000.0 * PELE_KEXP(43, -(5555.98648301585) * invT);
    const R qf = k_f * ((sc[8] * sc[8]));
    const R qr = k_f *
                 (kc_fast ? (inv_ge[3] * ge[8] * ge[8] * inv_ge[7])
                          : exp(-(-g_RT[3] - g_RT[7] + 2.000000 * g_RT[8]))) *
                 (sc[3] * sc[7]);
    const R qdot = qf - qr;
    wdot[3] += qdot;
    wdot[7] += qdot;
    wdot[8] -= 2.000000 * qdot;
  }

  {
    // reaction 18:  2 HO2 <=> H2O2 + O2
    const R k_f = 190000.0 * PELE_KEXP(44, -(-708.996065137081) * invT);
    const R qf = k_f * ((sc[8] * sc[8]));
    const R qr = k_f *
                 (kc_fast ? (inv_ge[3] * ge[8] * ge[8] * inv_ge[7])
                          : exp(-(-g_RT[3] - g_RT[7] + 2.000000 * g_RT[8]))) *
                 (sc[3] * sc[7]);
    const R qdot = qf - qr;
    wdot[3] += qdot;
    wdot[7] += qdot;
    wdot[8] -= 2.000000 * qdot;
  }

  {
    // reaction 21:  CO + OH <=> CO2 + H
    const R k_f =
      0.07015 * PELE_KEXP(45, (2.053) * logT - (-178.995188065511) * invT);
    const R qf = k_f * (sc[6] * sc[9]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * ge[9] * inv_ge[10] * inv_ge[2])
                          : exp(-(-g_RT[2] + g_RT[6] + g_RT[9] - g_RT[10]))) *
                 (sc[2] * sc[10]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[6] -= qdot;
    wdot[9] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 22:  CO + OH <=> CO2 + H
    const R k_f =
      5757000.0 * PELE_KEXP(46, (-0.664) * logT - (166.96824121489) * invT);
    const R qf = k_f * (sc[6] * sc[9]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * ge[9] * inv_ge[10] * inv_ge[2])
                          : exp(-(-g_RT[2] + g_RT[6] + g_RT[9] - g_RT[10]))) *
                 (sc[2] * sc[10]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[6] -= qdot;
    wdot[9] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 23:  CO + HO2 <=> CO2 + OH
    const R k_f =
      0.157 * PELE_KEXP(47, (2.18) * logT - (9027.75843096786) * invT);
    const R qf = k_f * (sc[8] * sc[9]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * ge[8] * ge[9] * inv_ge[10])
                          : exp(-(-g_RT[6] + g_RT[8] + g_RT[9] - g_RT[10]))) *
                 (sc[6] * sc[10]);
    const R qdot = qf - qr;
    wdot[6] += qdot;
    wdot[8] -= qdot;
    wdot[9] -= qdot;
    wdot[10] += qdot;
  }

  {
    // reaction 25:  CH4 + H <=> CH3 + H2
    const R k_f =
      0.614 * PELE_KEXP(48, (2.5) * logT - (4824.36566765267) * invT);
    const R qf = k_f * (sc[2] * sc[11]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * ge[11] * ge[2] * inv_ge[12])
                          : exp(-(-g_RT[1] + g_RT[2] + g_RT[11] - g_RT[12]))) *
                 (sc[1] * sc[12]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[11] -= qdot;
    wdot[12] += qdot;
  }

  {
    // reaction 26:  CH4 + O <=> CH3 + OH
    const R k_f =
      1020.0 * PELE_KEXP(49, (1.5) * logT - (4327.68798808939) * invT);
    const R qf = k_f * (sc[4] * sc[11]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * ge[11] * ge[4] * inv_ge[12])
                          : exp(-(g_RT[4] - g_RT[6] + g_RT[11] - g_RT[12]))) *
                 (sc[6] * sc[12]);
    const R qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[6] += qdot;
    wdot[11] -= qdot;
    wdot[12] += qdot;
  }

  {
    // reaction 27:  CH4 + OH <=> CH3 + H2O
    const R k_f =
      0.0583 * PELE_KEXP(50, (2.6) * logT - (1102.0507783623) * invT);
    const R qf = k_f * (sc[6] * sc[11]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[12] * inv_ge[5] * ge[11])
                          : exp(-(-g_RT[5] + g_RT[6] + g_RT[11] - g_RT[12]))) *
                 (sc[5] * sc[12]);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[11] -= qdot;
    wdot[12] += qdot;
  }

  {
    // reaction 28:  CH4 + HO2 <=> CH3 + H2O2
    const R k_f =
      1.13e-05 * PELE_KEXP(51, (3.74) * logT - (10572.6423988091) * invT);
    const R qf = k_f * (sc[8] * sc[11]);
    const R qr = k_f *
                 (kc_fast ? (ge[8] * inv_ge[12] * inv_ge[7] * ge[11])
                          : exp(-(-g_RT[7] + g_RT[8] + g_RT[11] - g_RT[12]))) *
                 (sc[7] * sc[12]);
    const R qdot = qf - qr;
    wdot[7] += qdot;
    wdot[8] -= qdot;
    wdot[11] -= qdot;
    wdot[12] += qdot;
  }

  {
    // reaction 29:  CH3 + HO2 <=> CH4 + O2
    const R k_f =
      0.116 * PELE_KEXP(52, (2.23) * logT - (-1520.72943023327) * invT);
    const R qf = k_f * (sc[8] * sc[12]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[3] * ge[8] * ge[12] * inv_ge[11])
                          : exp(-(-g_RT[3] + g_RT[8] - g_RT[11] + g_RT[12]))) *
                 (sc[3] * sc[11]);
    const R qdot = qf - qr;
    wdot[3] += qdot;
    wdot[8] -= qdot;
    wdot[11] += qdot;
    wdot[12] -= qdot;
  }

  {
    // reaction 30:  CH2 + CH4 <=> 2 CH3
    const R k_f = 2.46 * (T * T) * PELE_KEXP(53, -(4161.62554203479) * invT);
    const R qf = k_f * (sc[11] * sc[13]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[12] * inv_ge[12] * ge[13] * ge[11])
                          : exp(-(g_RT[11] - 2.000000 * g_RT[12] + g_RT[13]))) *
                 ((sc[12] * sc[12]));
    const R qdot = qf - qr;
    wdot[11] -= qdot;
    wdot[12] += 2.000000 * qdot;
    wdot[13] -= qdot;
  }

  {
    // reaction 31:  CH2(S) + N2 <=> CH2 + N2
    const R k_f = 15000000.0 * PELE_KEXP(54, -(301.93172009926) * invT);
    const R qf = k_f * (sc[0] * sc[14]);
    const R qr =
      k_f * (kc_fast ? (inv_ge[13] * ge[14]) : exp(-(-g_RT[13] + g_RT[14]))) *
      (sc[0] * sc[13]);
    const R qdot = qf - qr;
    wdot[0] -= qdot;
    wdot[0] += qdot;
    wdot[13] += qdot;
    wdot[14] -= qdot;
  }

  {
    // reaction 32:  CH2(S) + H2O <=> CH2 + H2O
    const R k_f = pele::physics::pack::splat<R>(30000000.0);
    const R qf = k_f * (sc[5] * sc[14]);
    const R qr =
      k_f * (kc_fast ? (inv_ge[13] * ge[14]) : exp(-(-g_RT[13] + g_RT[14]))) *
      (sc[5] * sc[13]);
    const R qdot = qf - qr;
    wdot[5] -= qdot;
    wdot[5] += qdot;
    wdot[13] += qdot;
    wdot[14] -= qdot;
  }

  {
    // reaction 33:  CH2(S) + CO <=> CH2 + CO
    const R k_f = pele::physics::pack::splat<R>(9000000.0);
    const R qf = k_f * (sc[9] * sc[14]);
    const R qr =
      k_f * (kc_fast ? (inv_ge[13] * ge[14]) : exp(-(-g_RT[13] + g_RT[14]))) *
      (sc[9] * sc[13]);
    const R qdot = qf - qr;
    wdot[9] -= qdot;
    wdot[9] += qdot;
    wdot[13] += qdot;
    wdot[14] -= qdot;
  }

  {
    // reaction 34:  CH2(S) + CO2 <=> CH2 + CO2
    const R k_f = pele::physics::pack::splat<R>(7000000.0);
    const R qf = k_f * (sc[10] * sc[14]);
    const R qr =
      k_f * (kc_fast ? (inv_ge[13] * ge[14]) : exp(-(-g_RT[13] + g_RT[14]))) *
      (sc[10] * sc[13]);
    const R qdot = qf - qr;
    wdot[10] -= qdot;
    wdot[10] += qdot;
    wdot[13] += qdot;
    wdot[14] -= qdot;
  }

  {
    // reaction 35:  CH2(S) + O2 => CO + H + OH
    const R k_f = pele::physics::pack::splat<R>(28000000.0);
    const R qf = k_f * (sc[3] * sc[14]);
    const R qr = pele::physics::pack::splat<R>(0.0);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[3] -= qdot;
    wdot[6] += qdot;
    wdot[9] += qdot;
    wdot[14] -= qdot;
  }

  {
    // reaction 36:  CH2(S) + O2 <=> CO + H2O
    const R k_f = pele::physics::pack::splat<R>(12000000.0);
    const R qf = k_f * (sc[3] * sc[14]);
    const R qr = k_f *
                 (kc_fast ? (ge[3] * inv_ge[9] * inv_ge[5] * ge[14])
                          : exp(-(g_RT[3] - g_RT[5] - g_RT[9] + g_RT[14]))) *
                 (sc[5] * sc[9]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[5] += qdot;
    wdot[9] += qdot;
    wdot[14] -= qdot;
  }

  {
    // reaction 37:  CH2(S) + O <=> CO + H2
    const R k_f = pele::physics::pack::splat<R>(15000000.0);
    const R qf = k_f * (sc[4] * sc[14]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * inv_ge[9] * ge[4] * ge[14])
                          : exp(-(-g_RT[1] + g_RT[4] - g_RT[9] + g_RT[14]))) *
                 (sc[1] * sc[9]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[4] -= qdot;
    wdot[9] += qdot;
    wdot[14] -= qdot;
  }

  {
    // reaction 38:  CH2(S) + O <=> H + HCO
    const R k_f = pele::physics::pack::splat<R>(15000000.0);
    const R qf = k_f * (sc[4] * sc[14]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[21] * inv_ge[2] * ge[4] * ge[14])
                          : exp(-(-g_RT[2] + g_RT[4] + g_RT[14] - g_RT[21]))) *
                 (sc[2] * sc[21]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[4] -= qdot;
    wdot[14] -= qdot;
    wdot[21] += qdot;
  }

  {
    // reaction 39:  CH2(S) + H2 <=> CH3 + H
    const R k_f = pele::physics::pack::splat<R>(70000000.0);
    const R qf = k_f * (sc[1] * sc[14]);
    const R qr = k_f *
                 (kc_fast ? (ge[1] * inv_ge[12] * ge[14] * inv_ge[2])
                          : exp(-(g_RT[1] - g_RT[2] - g_RT[12] + g_RT[14]))) *
                 (sc[2] * sc[12]);
    const R qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[2] += qdot;
    wdot[12] += qdot;
    wdot[14] -= qdot;
  }

  {
    // reaction 40:  CH2(S) + H <=> CH + H2
    const R k_f = pele::physics::pack::splat<R>(30000000.0);
    const R qf = k_f * (sc[2] * sc[14]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * ge[2] * inv_ge[16] * ge[14])
                          : exp(-(-g_RT[1] + g_RT[2] + g_RT[14] - g_RT[16]))) *
                 (sc[1] * sc[16]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[14] -= qdot;
    wdot[16] += qdot;
  }

  {
    // reaction 41:  CH2(S) + OH <=> CH2O + H
    const R k_f = pele::physics::pack::splat<R>(30000000.0);
    const R qf = k_f * (sc[6] * sc[14]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[20] * inv_ge[2] * ge[14])
                          : exp(-(-g_RT[2] + g_RT[6] + g_RT[14] - g_RT[20]))) *
                 (sc[2] * sc[20]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[6] -= qdot;
    wdot[14] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 42:  CH2(S) + CO2 <=> CH2O + CO
    const R k_f = pele::physics::pack::splat<R>(14000000.0);
    const R qf = k_f * (sc[10] * sc[14]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[9] * ge[10] * ge[14] * inv_ge[20])
                          : exp(-(-g_RT[9] + g_RT[10] + g_RT[14] - g_RT[20]))) *
                 (sc[9] * sc[20]);
    const R qdot = qf - qr;
    wdot[9] += qdot;
    wdot[10] -= qdot;
    wdot[14] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 44:  CH2 + O2 <=> HCO + OH
    const R k_f = 10600000.0 * PELE_KEXP(55, -(754.829300248149) * invT);
    const R qf = k_f * (sc[3] * sc[13]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * ge[3] * inv_ge[21] * ge[13])
                          : exp(-(g_RT[3] - g_RT[6] + g_RT[13] - g_RT[21]))) *
                 (sc[6] * sc[21]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[6] += qdot;
    wdot[13] -= qdot;
    wdot[21] += qdot;
  }

  {
    // reaction 45:  CH2 + O2 => CO2 + 2 H
    const R k_f = 2640000.0 * PELE_KEXP(55, -(754.829300248149) * invT);
    const R qf = k_f * (sc[3] * sc[13]);
    const R qr = pele::physics::pack::splat<R>(0.0);
    const R qdot = qf - qr;
    wdot[2] += 2.000000 * qdot;
    wdot[3] -= qdot;
    wdot[10] += qdot;
    wdot[13] -= qdot;
  }

  {
    // reaction 46:  CH2 + O => CO + 2 H
    const R k_f = pele::physics::pack::splat<R>(50000000.0);
    const R qf = k_f * (sc[4] * sc[13]);
    const R qr = pele::physics::pack::splat<R>(0.0);
    const R qdot = qf - qr;
    wdot[2] += 2.000000 * qdot;
    wdot[4] -= qdot;
    wdot[9] += qdot;
    wdot[13] -= qdot;
  }

  {
    // reaction 47:  CH2 + H <=> CH + H2
    const R k_f = 283000000.0 * PELE_KEXP(56, -(369.866357121593) * invT);
    const R qf = k_f * (sc[2] * sc[13]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * ge[2] * inv_ge[16] * ge[13])
                          : exp(-(-g_RT[1] + g_RT[2] + g_RT[13] - g_RT[16]))) *
                 (sc[1] * sc[16]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[13] -= qdot;
    wdot[16] += qdot;
  }

  {
    // reaction 48:  CH2 + OH <=> CH + H2O
    const R k_f = 11.3 * (T * T) * PELE_KEXP(57, -(1509.6586004963) * invT);
    const R qf = k_f * (sc[6] * sc[13]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[5] * inv_ge[16] * ge[13])
                          : exp(-(-g_RT[5] + g_RT[6] + g_RT[13] - g_RT[16]))) *
                 (sc[5] * sc[16]);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[13] -= qdot;
    wdot[16] += qdot;
  }

  {
    // reaction 49:  CH + O2 <=> HCO + O
    const R k_f = pele::physics::pack::splat<R>(33000000.0);
    const R qf = k_f * (sc[3] * sc[16]);
    const R qr = k_f *
                 (kc_fast ? (ge[3] * inv_ge[21] * inv_ge[4] * ge[16])
                          : exp(-(g_RT[3] - g_RT[4] + g_RT[16] - g_RT[21]))) *
                 (sc[4] * sc[21]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[4] += qdot;
    wdot[16] -= qdot;
    wdot[21] += qdot;
  }

  {
    // reaction 50:  CH + O <=> CO + H
    const R k_f = pele::physics::pack::splat<R>(57000000.0);
    const R qf = k_f * (sc[4] * sc[16]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[9] * inv_ge[2] * ge[4] * ge[16])
                          : exp(-(-g_RT[2] + g_RT[4] - g_RT[9] + g_RT[16]))) *
                 (sc[2] * sc[9]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[4] -= qdot;
    wdot[9] += qdot;
    wdot[16] -= qdot;
  }

  {
    // reaction 51:  CH + H <=> C + H2
    const R k_f = pele::physics::pack::splat<R>(110000000.0);
    const R qf = k_f * (sc[2] * sc[16]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * ge[2] * inv_ge[15] * ge[16])
                          : exp(-(-g_RT[1] + g_RT[2] - g_RT[15] + g_RT[16]))) *
                 (sc[1] * sc[15]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[15] += qdot;
    wdot[16] -= qdot;
  }

  {
    // reaction 52:  CH + OH <=> H + HCO
    const R k_f = pele::physics::pack::splat<R>(30000000.0);
    const R qf = k_f * (sc[6] * sc[16]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[21] * inv_ge[2] * ge[16])
                          : exp(-(-g_RT[2] + g_RT[6] + g_RT[16] - g_RT[21]))) *
                 (sc[2] * sc[21]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[6] -= qdot;
    wdot[16] -= qdot;
    wdot[21] += qdot;
  }

  {
    // reaction 53:  CH + H2O <=> CH2O + H
    const R k_f = 17130000.0 * PELE_KEXP(58, -(-379.930747791568) * invT);
    const R qf = k_f * (sc[5] * sc[16]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[20] * inv_ge[2] * ge[5] * ge[16])
                          : exp(-(-g_RT[2] + g_RT[5] + g_RT[16] - g_RT[20]))) *
                 (sc[2] * sc[20]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[5] -= qdot;
    wdot[16] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 54:  CH + CO2 <=> CO + HCO
    const R k_f = 1700000.0 * PELE_KEXP(59, -(344.705380446655) * invT);
    const R qf = k_f * (sc[10] * sc[16]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[21] * inv_ge[9] * ge[10] * ge[16])
                          : exp(-(-g_RT[9] + g_RT[10] + g_RT[16] - g_RT[21]))) *
                 (sc[9] * sc[21]);
    const R qdot = qf - qr;
    wdot[9] += qdot;
    wdot[10] -= qdot;
    wdot[16] -= qdot;
    wdot[21] += qdot;
  }

  {
    // reaction 55:  C + OH <=> CO + H
    const R k_f = pele::physics::pack::splat<R>(50000000.0);
    const R qf = k_f * (sc[6] * sc[15]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[9] * inv_ge[2] * ge[15])
                          : exp(-(-g_RT[2] + g_RT[6] - g_RT[9] + g_RT[15]))) *
                 (sc[2] * sc[9]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[6] -= qdot;
    wdot[9] += qdot;
    wdot[15] -= qdot;
  }

  {
    // reaction 56:  C + O2 <=> CO + O
    const R k_f = pele::physics::pack::splat<R>(50000000.0);
    const R qf = k_f * (sc[3] * sc[15]);
    const R qr = k_f *
                 (kc_fast ? (ge[3] * inv_ge[9] * inv_ge[4] * ge[15])
                          : exp(-(g_RT[3] - g_RT[4] - g_RT[9] + g_RT[15]))) *
                 (sc[4] * sc[9]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[4] += qdot;
    wdot[9] += qdot;
    wdot[15] -= qdot;
  }

  {
    // reaction 57:  CH3 + O2 <=> CH3O + O
    const R k_f = 7546000.0 * PELE_KEXP(60, -(14251.177188685) * invT);
    const R qf = k_f * (sc[3] * sc[12]);
    const R qr = k_f *
                 (kc_fast ? (ge[3] * inv_ge[18] * ge[12] * inv_ge[4])
                          : exp(-(g_RT[3] - g_RT[4] + g_RT[12] - g_RT[18]))) *
                 (sc[4] * sc[18]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[4] += qdot;
    wdot[12] -= qdot;
    wdot[18] += qdot;
  }

  {
    // reaction 58:  CH3 + O2 <=> CH2O + OH
    const R k_f =
      2.641e-06 * PELE_KEXP(61, (3.283) * logT - (4078.5943190075) * invT);
    const R qf = k_f * (sc[3] * sc[12]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * ge[3] * ge[12] * inv_ge[20])
                          : exp(-(g_RT[3] - g_RT[6] + g_RT[12] - g_RT[20]))) *
                 (sc[6] * sc[20]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[6] += qdot;
    wdot[12] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 59:  CH3 + O <=> CH2O + H
    const R k_f =
      55400000.0 * PELE_KEXP(62, (0.05) * logT - (-68.4378565558322) * invT);
    const R qf = k_f * (sc[4] * sc[12]);
    const R qr = k_f *
                 (kc_fast ? (ge[12] * inv_ge[2] * inv_ge[20] * ge[4])
                          : exp(-(-g_RT[2] + g_RT[4] + g_RT[12] - g_RT[20]))) *
                 (sc[2] * sc[20]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[4] -= qdot;
    wdot[12] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 60:  CH3 + OH <=> CH2(S) + H2O
    const R k_f =
      4.788e+17 * PELE_KEXP(63, (-3.155) * logT - (3524.04639309186) * invT);
    const R qf = k_f * (sc[6] * sc[12]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * ge[12] * inv_ge[14] * inv_ge[5])
                          : exp(-(-g_RT[5] + g_RT[6] + g_RT[12] - g_RT[14]))) *
                 (sc[5] * sc[14]);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[12] -= qdot;
    wdot[14] += qdot;
  }

  {
    // reaction 61:  CH3 + OH <=> CH2O + H2
    const R k_f =
      5374.0 * PELE_KEXP(64, (0.287) * logT - (140.901469379654) * invT);
    const R qf = k_f * (sc[6] * sc[12]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * ge[6] * ge[12] * inv_ge[20])
                          : exp(-(-g_RT[1] + g_RT[6] + g_RT[12] - g_RT[20]))) *
                 (sc[1] * sc[20]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[6] -= qdot;
    wdot[12] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 62:  CH3 + OH <=> CH2OH + H
    const R k_f =
      15250000.0 * PELE_KEXP(65, (0.134) * logT - (2838.66138846654) * invT);
    const R qf = k_f * (sc[6] * sc[12]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[19] * inv_ge[2] * ge[12])
                          : exp(-(-g_RT[2] + g_RT[6] + g_RT[12] - g_RT[19]))) *
                 (sc[2] * sc[19]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[6] -= qdot;
    wdot[12] -= qdot;
    wdot[19] += qdot;
  }

  {
    // reaction 63:  CH3 + OH <=> CH3O + H
    const R k_f =
      1798.0 * PELE_KEXP(66, (0.965) * logT - (6068.82757399512) * invT);
    const R qf = k_f * (sc[6] * sc[12]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[18] * ge[12] * inv_ge[2])
                          : exp(-(-g_RT[2] + g_RT[6] + g_RT[12] - g_RT[18]))) *
                 (sc[2] * sc[18]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[6] -= qdot;
    wdot[12] -= qdot;
    wdot[18] += qdot;
  }

  {
    // reaction 64:  CH3 + OH <=> CH2 + H2O
    const R k_f =
      0.04293 * PELE_KEXP(67, (2.568) * logT - (2011.77105102137) * invT);
    const R qf = k_f * (sc[6] * sc[12]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * ge[12] * inv_ge[13] * inv_ge[5])
                          : exp(-(-g_RT[5] + g_RT[6] + g_RT[12] - g_RT[13]))) *
                 (sc[5] * sc[13]);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[12] -= qdot;
    wdot[13] += qdot;
  }

  {
    // reaction 65:  CH3 + HO2 <=> CH3O + OH
    const R k_f =
      1000000.0 * PELE_KEXP(68, (0.269) * logT - (-345.963429280401) * invT);
    const R qf = k_f * (sc[8] * sc[12]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * ge[8] * ge[12] * inv_ge[18])
                          : exp(-(-g_RT[6] + g_RT[8] + g_RT[12] - g_RT[18]))) *
                 (sc[6] * sc[18]);
    const R qdot = qf - qr;
    wdot[6] += qdot;
    wdot[8] -= qdot;
    wdot[12] -= qdot;
    wdot[18] += qdot;
  }

  {
    // reaction 68:  CH3OH + H <=> CH3O + H2
    const R k_f =
      0.199 * PELE_KEXP(69, (2.56) * logT - (5183.16119503729) * invT);
    const R qf = k_f * (sc[2] * sc[17]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * inv_ge[18] * ge[17] * ge[2])
                          : exp(-(-g_RT[1] + g_RT[2] + g_RT[17] - g_RT[18]))) *
                 (sc[1] * sc[18]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[17] -= qdot;
    wdot[18] += qdot;
  }

  {
    // reaction 69:  CH3OH + H <=> CH2OH + H2
    const R k_f =
      0.307 * PELE_KEXP(70, (2.55) * logT - (2737.51426223329) * invT);
    const R qf = k_f * (sc[2] * sc[17]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * inv_ge[19] * ge[17] * ge[2])
                          : exp(-(-g_RT[1] + g_RT[2] + g_RT[17] - g_RT[19]))) *
                 (sc[1] * sc[19]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[17] -= qdot;
    wdot[19] += qdot;
  }

  {
    // reaction 70:  CH3OH + O <=> CH3O + OH
    const R k_f =
      0.0388 * PELE_KEXP(71, (2.5) * logT - (1549.9161631762) * invT);
    const R qf = k_f * (sc[4] * sc[17]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * inv_ge[18] * ge[17] * ge[4])
                          : exp(-(g_RT[4] - g_RT[6] + g_RT[17] - g_RT[18]))) *
                 (sc[6] * sc[18]);
    const R qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[6] += qdot;
    wdot[17] -= qdot;
    wdot[18] += qdot;
  }

  {
    // reaction 71:  CH3OH + O <=> CH2OH + OH
    const R k_f =
      0.388 * PELE_KEXP(71, (2.5) * logT - (1549.9161631762) * invT);
    const R qf = k_f * (sc[4] * sc[17]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * inv_ge[19] * ge[17] * ge[4])
                          : exp(-(g_RT[4] - g_RT[6] + g_RT[17] - g_RT[19]))) *
                 (sc[6] * sc[19]);
    const R qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[6] += qdot;
    wdot[17] -= qdot;
    wdot[19] += qdot;
  }

  {
    // reaction 72:  CH3OH + OH <=> CH3O + H2O
    const R k_f =
      0.00015 * PELE_KEXP(72, (3.03) * logT - (-383.956504059558) * invT);
    const R qf = k_f * (sc[6] * sc[17]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[18] * ge[17] * inv_ge[5])
                          : exp(-(-g_RT[5] + g_RT[6] + g_RT[17] - g_RT[18]))) *
                 (sc[5] * sc[18]);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[17] -= qdot;
    wdot[18] += qdot;
  }

  {
    // reaction 73:  CH3OH + OH <=> CH2OH + H2O
    const R k_f =
      0.0308 * PELE_KEXP(73, (2.65) * logT - (-405.947197673454) * invT);
    const R qf = k_f * (sc[6] * sc[17]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[19] * ge[17] * inv_ge[5])
                          : exp(-(-g_RT[5] + g_RT[6] + g_RT[17] - g_RT[19]))) *
                 (sc[5] * sc[19]);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[17] -= qdot;
    wdot[19] += qdot;
  }

  {
    // reaction 74:  CH3OH + O2 <=> CH3O + HO2
    const R k_f =
      0.0358 * PELE_KEXP(74, (2.27) * logT - (21519.931740308) * invT);
    const R qf = k_f * (sc[3] * sc[17]);
    const R qr = k_f *
                 (kc_fast ? (ge[3] * inv_ge[8] * inv_ge[18] * ge[17])
                          : exp(-(g_RT[3] - g_RT[8] + g_RT[17] - g_RT[18]))) *
                 (sc[8] * sc[18]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[8] += qdot;
    wdot[17] -= qdot;
    wdot[18] += qdot;
  }

  {
    // reaction 75:  CH3OH + HO2 <=> CH3O + H2O2
    const R k_f = 1220000.0 * PELE_KEXP(75, -(10099.9682909937) * invT);
    const R qf = k_f * (sc[8] * sc[17]);
    const R qr = k_f *
                 (kc_fast ? (ge[8] * inv_ge[18] * inv_ge[7] * ge[17])
                          : exp(-(-g_RT[7] + g_RT[8] + g_RT[17] - g_RT[18]))) *
                 (sc[7] * sc[18]);
    const R qdot = qf - qr;
    wdot[7] += qdot;
    wdot[8] -= qdot;
    wdot[17] -= qdot;
    wdot[18] += qdot;
  }

  {
    // reaction 76:  CH3OH + HO2 <=> CH2OH + H2O2
    const R k_f = 32600000.0 * PELE_KEXP(76, -(9451.56992208052) * invT);
    const R qf = k_f * (sc[8] * sc[17]);
    const R qr = k_f *
                 (kc_fast ? (ge[8] * inv_ge[19] * inv_ge[7] * ge[17])
                          : exp(-(-g_RT[7] + g_RT[8] + g_RT[17] - g_RT[19]))) *
                 (sc[7] * sc[19]);
    const R qdot = qf - qr;
    wdot[7] += qdot;
    wdot[8] -= qdot;
    wdot[17] -= qdot;
    wdot[19] += qdot;
  }

  {
    // reaction 77:  CH3 + CH3OH <=> CH2OH + CH4
    const R k_f =
      2.13e-07 * PELE_KEXP(77, (3.953) * logT - (3550.26413078714) * invT);
    const R qf = k_f * (sc[12] * sc[17]);
    const R qr =
      k_f *
      (kc_fast ? (inv_ge[19] * ge[12] * ge[17] * inv_ge[11])
               : exp(-(-g_RT[11] + g_RT[12] + g_RT[17] - g_RT[19]))) *
      (sc[11] * sc[19]);
    const R qdot = qf - qr;
    wdot[11] += qdot;
    wdot[12] -= qdot;
    wdot[17] -= qdot;
    wdot[19] += qdot;
  }

  {
    // reaction 78:  CH3 + CH3OH <=> CH3O + CH4
    const R k_f =
      0.00322 * PELE_KEXP(78, (2.425) * logT - (4317.37198765266) * invT);
    const R qf = k_f * (sc[12] * sc[17]);
    const R qr =
      k_f *
      (kc_fast ? (inv_ge[18] * ge[12] * ge[17] * inv_ge[11])
               : exp(-(-g_RT[11] + g_RT[12] + g_RT[17] - g_RT[18]))) *
      (sc[11] * sc[18]);
    const R qdot = qf - qr;
    wdot[11] += qdot;
    wdot[12] -= qdot;
    wdot[17] -= qdot;
    wdot[18] += qdot;
  }

  {
    // reaction 79:  CH2OH + O2 <=> CH2O + HO2
    const R k_f = 1510000000.0 * (invT);
    const R qf = k_f * (sc[3] * sc[19]);
    const R qr = k_f *
                 (kc_fast ? (ge[3] * inv_ge[8] * ge[19] * inv_ge[20])
                          : exp(-(g_RT[3] - g_RT[8] + g_RT[19] - g_RT[20]))) *
                 (sc[8] * sc[20]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[8] += qdot;
    wdot[19] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 80:  CH2OH + O2 <=> CH2O + HO2
    const R k_f = 241000000.0 * PELE_KEXP(79, -(2524.65239956331) * invT);
    const R qf = k_f * (sc[3] * sc[19]);
    const R qr = k_f *
                 (kc_fast ? (ge[3] * inv_ge[8] * ge[19] * inv_ge[20])
                          : exp(-(g_RT[3] - g_RT[8] + g_RT[19] - g_RT[20]))) *
                 (sc[8] * sc[20]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[8] += qdot;
    wdot[19] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 81:  CH2OH + H <=> CH2O + H2
    const R k_f = pele::physics::pack::splat<R>(6000000.0);
    const R qf = k_f * (sc[2] * sc[19]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * ge[19] * inv_ge[20] * ge[2])
                          : exp(-(-g_RT[1] + g_RT[2] + g_RT[19] - g_RT[20]))) *
                 (sc[1] * sc[20]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[19] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 82:  CH2OH + HO2 <=> CH2O + H2O2
    const R k_f = pele::physics::pack::splat<R>(12000000.0);
    const R qf = k_f * (sc[8] * sc[19]);
    const R qr = k_f *
                 (kc_fast ? (ge[8] * inv_ge[20] * ge[19] * inv_ge[7])
                          : exp(-(-g_RT[7] + g_RT[8] + g_RT[19] - g_RT[20]))) *
                 (sc[7] * sc[20]);
    const R qdot = qf - qr;
    wdot[7] += qdot;
    wdot[8] -= qdot;
    wdot[19] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 83:  CH2OH + HCO <=> 2 CH2O
    const R k_f = pele::physics::pack::splat<R>(180000000.0);
    const R qf = k_f * (sc[19] * sc[21]);
    const R qr = k_f *
                 (kc_fast ? (ge[21] * inv_ge[20] * ge[19] * inv_ge[20])
                          : exp(-(g_RT[19] - 2.000000 * g_RT[20] + g_RT[21]))) *
                 ((sc[20] * sc[20]));
    const R qdot = qf - qr;
    wdot[19] -= qdot;
    wdot[20] += 2.000000 * qdot;
    wdot[21] -= qdot;
  }

  {
    // reaction 84:  CH2OH + OH <=> CH2O + H2O
    const R k_f = pele::physics::pack::splat<R>(24000000.0);
    const R qf = k_f * (sc[6] * sc[19]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * ge[19] * inv_ge[20] * inv_ge[5])
                          : exp(-(-g_RT[5] + g_RT[6] + g_RT[19] - g_RT[20]))) *
                 (sc[5] * sc[20]);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[19] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 85:  CH2OH + O <=> CH2O + OH
    const R k_f = pele::physics::pack::splat<R>(42000000.0);
    const R qf = k_f * (sc[4] * sc[19]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * ge[19] * inv_ge[20] * ge[4])
                          : exp(-(g_RT[4] - g_RT[6] + g_RT[19] - g_RT[20]))) *
                 (sc[6] * sc[20]);
    const R qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[6] += qdot;
    wdot[19] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 86:  CH3O + O2 <=> CH2O + HO2
    const R k_f =
      4.38e-25 * PELE_KEXP(80, (9.5) * logT - (-2768.21065377671) * invT);
    const R qf = k_f * (sc[3] * sc[18]);
    const R qr = k_f *
                 (kc_fast ? (ge[3] * inv_ge[8] * ge[18] * inv_ge[20])
                          : exp(-(g_RT[3] - g_RT[8] + g_RT[18] - g_RT[20]))) *
                 (sc[8] * sc[20]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[8] += qdot;
    wdot[18] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 87:  CH3O + H <=> CH2O + H2
    const R k_f = pele::physics::pack::splat<R>(20000000.0);
    const R qf = k_f * (sc[2] * sc[18]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * ge[18] * inv_ge[20] * ge[2])
                          : exp(-(-g_RT[1] + g_RT[2] + g_RT[18] - g_RT[20]))) *
                 (sc[1] * sc[20]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[18] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 88:  CH3O + HO2 <=> CH2O + H2O2
    const R k_f = pele::physics::pack::splat<R>(301000.0);
    const R qf = k_f * (sc[8] * sc[18]);
    const R qr = k_f *
                 (kc_fast ? (ge[8] * inv_ge[20] * ge[18] * inv_ge[7])
                          : exp(-(-g_RT[7] + g_RT[8] + g_RT[18] - g_RT[20]))) *
                 (sc[7] * sc[20]);
    const R qdot = qf - qr;
    wdot[7] += qdot;
    wdot[8] -= qdot;
    wdot[18] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 89:  CH3 + CH3O <=> CH2O + CH4
    const R k_f = pele::physics::pack::splat<R>(12000000.0);
    const R qf = k_f * (sc[12] * sc[18]);
    const R qr =
      k_f *
      (kc_fast ? (ge[18] * inv_ge[11] * ge[12] * inv_ge[20])
               : exp(-(-g_RT[11] + g_RT[12] + g_RT[18] - g_RT[20]))) *
      (sc[11] * sc[20]);
    const R qdot = qf - qr;
    wdot[11] += qdot;
    wdot[12] -= qdot;
    wdot[18] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 90:  2 CH3O <=> CH2O + CH3OH
    const R k_f = pele::physics::pack::splat<R>(60300000.0);
    const R qf = k_f * ((sc[18] * sc[18]));
    const R qr =
      k_f *
      (kc_fast ? (ge[18] * inv_ge[20] * ge[18] * inv_ge[17])
               : exp(-(-g_RT[17] + 2.000000 * g_RT[18] - g_RT[20]))) *
      (sc[17] * sc[20]);
    const R qdot = qf - qr;
    wdot[17] += qdot;
    wdot[18] -= 2.000000 * qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 91:  CH2O + O <=> HCO + OH
    const R k_f =
      6260.0 * PELE_KEXP(81, (1.15) * logT - (1137.27614570721) * invT);
    const R qf = k_f * (sc[4] * sc[20]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * inv_ge[21] * ge[20] * ge[4])
                          : exp(-(g_RT[4] - g_RT[6] + g_RT[20] - g_RT[21]))) *
                 (sc[6] * sc[21]);
    const R qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[6] += qdot;
    wdot[20] -= qdot;
    wdot[21] += qdot;
  }

  {
    // reaction 92:  CH2O + H <=> H2 + HCO
    const R k_f =
      57.4 * PELE_KEXP(82, (1.9) * logT - (1378.82152178662) * invT);
    const R qf = k_f * (sc[2] * sc[20]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * inv_ge[21] * ge[20] * ge[2])
                          : exp(-(-g_RT[1] + g_RT[2] + g_RT[20] - g_RT[21]))) *
                 (sc[1] * sc[21]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[20] -= qdot;
    wdot[21] += qdot;
  }

  {
    // reaction 93:  CH2O + OH <=> H2O + HCO
    const R k_f =
      78.2 * PELE_KEXP(83, (1.63) * logT - (-530.896607841198) * invT);
    const R qf = k_f * (sc[6] * sc[20]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[21] * ge[20] * inv_ge[5])
                          : exp(-(-g_RT[5] + g_RT[6] + g_RT[20] - g_RT[21]))) *
                 (sc[5] * sc[21]);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[20] -= qdot;
    wdot[21] += qdot;
  }

  {
    // reaction 94:  CH2O + HO2 <=> H2O2 + HCO
    const R k_f =
      0.0188 * PELE_KEXP(84, (2.7) * logT - (5797.08902590578) * invT);
    const R qf = k_f * (sc[8] * sc[20]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[21] * ge[8] * inv_ge[7] * ge[20])
                          : exp(-(-g_RT[7] + g_RT[8] + g_RT[20] - g_RT[21]))) *
                 (sc[7] * sc[21]);
    const R qdot = qf - qr;
    wdot[7] += qdot;
    wdot[8] -= qdot;
    wdot[20] -= qdot;
    wdot[21] += qdot;
  }

  {
    // reaction 95:  CH2O + CH3 <=> CH4 + HCO
    const R k_f =
      3.83e-05 * PELE_KEXP(85, (3.36) * logT - (2169.88262844668) * invT);
    const R qf = k_f * (sc[12] * sc[20]);
    const R qr =
      k_f *
      (kc_fast ? (inv_ge[21] * ge[12] * ge[20] * inv_ge[11])
               : exp(-(-g_RT[11] + g_RT[12] + g_RT[20] - g_RT[21]))) *
      (sc[11] * sc[21]);
    const R qdot = qf - qr;
    wdot[11] += qdot;
    wdot[12] -= qdot;
    wdot[20] -= qdot;
    wdot[21] += qdot;
  }

  {
    // reaction 96:  CH2O + CH3O <=> CH3OH + HCO
    const R k_f = 662000.0 * PELE_KEXP(86, -(1154.38560984617) * invT);
    const R qf = k_f * (sc[18] * sc[20]);
    const R qr =
      k_f *
      (kc_fast ? (inv_ge[21] * ge[18] * ge[20] * inv_ge[17])
               : exp(-(-g_RT[17] + g_RT[18] + g_RT[20] - g_RT[21]))) *
      (sc[17] * sc[21]);
    const R qdot = qf - qr;
    wdot[17] += qdot;
    wdot[18] -= qdot;
    wdot[20] -= qdot;
    wdot[21] += qdot;
  }

  {
    // reaction 98:  HCO + O2 <=> CO + HO2
    const R k_f = 7580000.0 * PELE_KEXP(87, -(206.320008734494) * invT);
    const R qf = k_f * (sc[3] * sc[21]);
    const R qr = k_f *
                 (kc_fast ? (ge[3] * inv_ge[8] * ge[21] * inv_ge[9])
                          : exp(-(g_RT[3] - g_RT[8] - g_RT[9] + g_RT[21]))) *
                 (sc[8] * sc[9]);
    const R qdot = qf - qr;
    wdot[3] -= qdot;
    wdot[8] += qdot;
    wdot[9] += qdot;
    wdot[21] -= qdot;
  }

  {
    // reaction 99:  HCO + O <=> CO + OH
    const R k_f = pele::physics::pack::splat<R>(30200000.0);
    const R qf = k_f * (sc[4] * sc[21]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[6] * ge[21] * inv_ge[9] * ge[4])
                          : exp(-(g_RT[4] - g_RT[6] - g_RT[9] + g_RT[21]))) *
                 (sc[6] * sc[9]);
    const R qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[6] += qdot;
    wdot[9] += qdot;
    wdot[21] -= qdot;
  }

  {
    // reaction 100:  H + HCO <=> CO + H2
    const R k_f = pele::physics::pack::splat<R>(73400000.0);
    const R qf = k_f * (sc[2] * sc[21]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * ge[21] * inv_ge[9] * ge[2])
                          : exp(-(-g_RT[1] + g_RT[2] - g_RT[9] + g_RT[21]))) *
                 (sc[1] * sc[9]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] -= qdot;
    wdot[9] += qdot;
    wdot[21] -= qdot;
  }

  {
    // reaction 101:  HCO + OH <=> CO + H2O
    const R k_f = pele::physics::pack::splat<R>(30110000.0);
    const R qf = k_f * (sc[6] * sc[21]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * ge[21] * inv_ge[9] * inv_ge[5])
                          : exp(-(-g_RT[5] + g_RT[6] - g_RT[9] + g_RT[21]))) *
                 (sc[5] * sc[9]);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[9] += qdot;
    wdot[21] -= qdot;
  }

  {
    // reaction 102:  CH3 + HCO <=> CH4 + CO
    const R k_f = pele::physics::pack::splat<R>(26500000.0);
    const R qf = k_f * (sc[12] * sc[21]);
    const R qr = k_f *
                 (kc_fast ? (ge[21] * inv_ge[11] * ge[12] * inv_ge[9])
                          : exp(-(-g_RT[9] - g_RT[11] + g_RT[12] + g_RT[21]))) *
                 (sc[9] * sc[11]);
    const R qdot = qf - qr;
    wdot[9] += qdot;
    wdot[11] += qdot;
    wdot[12] -= qdot;
    wdot[21] -= qdot;
  }

  {
    // reaction 103:  2 HCO <=> CH2O + CO
    const R k_f = pele::physics::pack::splat<R>(18000000.0);
    const R qf = k_f * ((sc[21] * sc[21]));
    const R qr = k_f *
                 (kc_fast ? (ge[21] * ge[21] * inv_ge[9] * inv_ge[20])
                          : exp(-(-g_RT[9] - g_RT[20] + 2.000000 * g_RT[21]))) *
                 (sc[9] * sc[20]);
    const R qdot = qf - qr;
    wdot[9] += qdot;
    wdot[20] += qdot;
    wdot[21] -= 2.000000 * qdot;
  }

  {
    // reaction 104:  HCO + O <=> CO2 + H
    const R k_f = pele::physics::pack::splat<R>(30000000.0);
    const R qf = k_f * (sc[4] * sc[21]);
    const R qr = k_f *
                 (kc_fast ? (ge[21] * inv_ge[2] * ge[4] * inv_ge[10])
                          : exp(-(-g_RT[2] + g_RT[4] - g_RT[10] + g_RT[21]))) *
                 (sc[2] * sc[10]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[4] -= qdot;
    wdot[10] += qdot;
    wdot[21] -= qdot;
  }

  {
    // reaction 105:  HCO + HO2 => CO2 + H + OH
    const R k_f = pele::physics::pack::splat<R>(30000000.0);
    const R qf = k_f * (sc[8] * sc[21]);
    const R qr = pele::physics::pack::splat<R>(0.0);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[6] += qdot;
    wdot[8] -= qdot;
    wdot[10] += qdot;
    wdot[21] -= qdot;
  }

  {
    // reaction 109:  CH + OH <=> C + H2O
    const R k_f = 40.0 * (T * T) * PELE_KEXP(57, -(1509.6586004963) * invT);
    const R qf = k_f * (sc[6] * sc[16]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[5] * inv_ge[15] * ge[16])
                          : exp(-(-g_RT[5] + g_RT[6] - g_RT[15] + g_RT[16]))) *
                 (sc[5] * sc[15]);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[15] += qdot;
    wdot[16] -= qdot;
  }

  {
    // reaction 110:  CH2 + HCO <=> CH3 + CO
    const R k_f = pele::physics::pack::splat<R>(20000000.0);
    const R qf = k_f * (sc[13] * sc[21]);
    const R qr = k_f *
                 (kc_fast ? (ge[21] * inv_ge[12] * inv_ge[9] * ge[13])
                          : exp(-(-g_RT[9] - g_RT[12] + g_RT[13] + g_RT[21]))) *
                 (sc[9] * sc[12]);
    const R qdot = qf - qr;
    wdot[9] += qdot;
    wdot[12] += qdot;
    wdot[13] -= qdot;
    wdot[21] -= qdot;
  }

  {
    // reaction 111:  CH2 + O <=> CO + H2
    const R k_f = pele::physics::pack::splat<R>(50000000.0);
    const R qf = k_f * (sc[4] * sc[13]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[1] * inv_ge[9] * ge[4] * ge[13])
                          : exp(-(-g_RT[1] + g_RT[4] - g_RT[9] + g_RT[13]))) *
                 (sc[1] * sc[9]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[4] -= qdot;
    wdot[9] += qdot;
    wdot[13] -= qdot;
  }

  {
    // reaction 112:  CH2 + OH <=> CH2O + H
    const R k_f = pele::physics::pack::splat<R>(30000000.0);
    const R qf = k_f * (sc[6] * sc[13]);
    const R qr = k_f *
                 (kc_fast ? (ge[6] * inv_ge[20] * inv_ge[2] * ge[13])
                          : exp(-(-g_RT[2] + g_RT[6] + g_RT[13] - g_RT[20]))) *
                 (sc[2] * sc[20]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[6] -= qdot;
    wdot[13] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 113:  CH2 + CO2 <=> CH2O + CO
    const R k_f = 110000.0 * PELE_KEXP(88, -(503.219533498766) * invT);
    const R qf = k_f * (sc[10] * sc[13]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[9] * ge[10] * ge[13] * inv_ge[20])
                          : exp(-(-g_RT[9] + g_RT[10] + g_RT[13] - g_RT[20]))) *
                 (sc[9] * sc[20]);
    const R qdot = qf - qr;
    wdot[9] += qdot;
    wdot[10] -= qdot;
    wdot[13] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 114:  CH2(S) + O <=> CO + 2 H
    const R k_f = pele::physics::pack::splat<R>(30000000.0);
    const R qf = k_f * (sc[4] * sc[14]);
    const R qr =
      k_f *
      (kc_fast ? (inv_ge[9] * inv_ge[2] * ge[4] * inv_ge[2] * ge[14])
               : exp(-(-2.000000 * g_RT[2] + g_RT[4] - g_RT[9] + g_RT[14]))) *
      (refCinv) * ((sc[2] * sc[2]) * sc[9]);
    const R qdot = qf - qr;
    wdot[2] += 2.000000 * qdot;
    wdot[4] -= qdot;
    wdot[9] += qdot;
    wdot[14] -= qdot;
  }

  {
    // reaction 115:  CH2(S) + CH4 <=> 2 CH3
    const R k_f = pele::physics::pack::splat<R>(43000000.0);
    const R qf = k_f * (sc[11] * sc[14]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[12] * inv_ge[12] * ge[14] * ge[11])
                          : exp(-(g_RT[11] - 2.000000 * g_RT[12] + g_RT[14]))) *
                 ((sc[12] * sc[12]));
    const R qdot = qf - qr;
    wdot[11] -= qdot;
    wdot[12] += 2.000000 * qdot;
    wdot[14] -= qdot;
  }

  {
    // reaction 116:  CH3OH + H => CH3 + H2O
    const R k_f = 650000.0 * PELE_KEXP(89, -(2667.06352754346) * invT);
    const R qf = k_f * (sc[2] * sc[17]);
    const R qr = pele::physics::pack::splat<R>(0.0);
    const R qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[5] += qdot;
    wdot[12] += qdot;
    wdot[17] -= qdot;
  }

  {
    // reaction 117:  CH2O + O => CO2 + 2 H
    const R k_f = 20000000.0 * PELE_KEXP(90, -(2516.09766749383) * invT);
    const R qf = k_f * (sc[4] * sc[20]);
    const R qr = pele::physics::pack::splat<R>(0.0);
    const R qdot = qf - qr;
    wdot[2] += 2.000000 * qdot;
    wdot[4] -= qdot;
    wdot[10] += qdot;
    wdot[20] -= qdot;
  }

  {
    // reaction 118:  CH2O + OH => CO2 + H + H2
    const R k_f = pele::physics::pack::splat<R>(100000.0);
    const R qf = k_f * (sc[6] * sc[20]);
    const R qr = pele::physics::pack::splat<R>(0.0);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[2] += qdot;
    wdot[6] -= qdot;
    wdot[10] += qdot;
    wdot[20] -= qdot;
  }

  {
    // reaction 119:  CH3O + CO <=> CH3 + CO2
    const R k_f = 500000.0 * PELE_KEXP(91, -(3270.92696774198) * invT);
    const R qf = k_f * (sc[9] * sc[18]);
    const R qr = k_f *
                 (kc_fast ? (ge[18] * inv_ge[12] * ge[9] * inv_ge[10])
                          : exp(-(g_RT[9] - g_RT[10] - g_RT[12] + g_RT[18]))) *
                 (sc[10] * sc[12]);
    const R qdot = qf - qr;
    wdot[9] -= qdot;
    wdot[10] += qdot;
    wdot[12] += qdot;
    wdot[18] -= qdot;
  }

  {
    // reaction 121:  HCO + HO2 <=> CO + H2O2
    const R k_f = pele::physics::pack::splat<R>(400000.0);
    const R qf = k_f * (sc[8] * sc[21]);
    const R qr = k_f *
                 (kc_fast ? (ge[21] * ge[8] * inv_ge[9] * inv_ge[7])
                          : exp(-(-g_RT[7] + g_RT[8] - g_RT[9] + g_RT[21]))) *
                 (sc[7] * sc[9]);
    const R qdot = qf - qr;
    wdot[7] += qdot;
    wdot[8] -= qdot;
    wdot[9] += qdot;
    wdot[21] -= qdot;
  }

  {
    // reaction 122:  CH3O + OH => CH2O + H2O
    const R k_f = pele::physics::pack::splat<R>(15000000.0);
    const R qf = k_f * (sc[6] * sc[18]);
    const R qr = pele::physics::pack::splat<R>(0.0);
    const R qdot = qf - qr;
    wdot[5] += qdot;
    wdot[6] -= qdot;
    wdot[18] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 123:  CH2OH + CH3 => CH2O + CH4
    const R k_f = pele::physics::pack::splat<R>(15000000.0);
    const R qf = k_f * (sc[12] * sc[19]);
    const R qr = pele::physics::pack::splat<R>(0.0);
    const R qdot = qf - qr;
    wdot[11] += qdot;
    wdot[12] -= qdot;
    wdot[19] -= qdot;
    wdot[20] += qdot;
  }

  {
    // reaction 124:  CH + O <=> CHO+ + E
    const R k_f = 1746000000000.0 *
                  PELE_KEXP(92, (-2.19) * logT - (165.000149619377) * invT);
    const R qf = k_f * (sc[4] * sc[16]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[25] * ge[4] * inv_ge[22] * ge[16])
                          : exp(-(g_RT[4] + g_RT[16] - g_RT[22] - g_RT[25]))) *
                 (sc[22] * sc[25]);
    const R qdot = qf - qr;
    wdot[4] -= qdot;
    wdot[16] -= qdot;
    wdot[22] += qdot;
    wdot[25] += qdot;
  }

  {
    // reaction 125:  CHO+ + H2O <=> CO + H3O+
    const R k_f = 26080000000.0 * PELE_KEXP(93, (-0.5) * logT);
    const R qf = k_f * (sc[5] * sc[22]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[9] * ge[5] * ge[22] * inv_ge[23])
                          : exp(-(g_RT[5] - g_RT[9] + g_RT[22] - g_RT[23]))) *
                 (sc[9] * sc[23]);
    const R qdot = qf - qr;
    wdot[5] -= qdot;
    wdot[9] += qdot;
    wdot[22] -= qdot;
    wdot[23] += qdot;
  }

  {
    // reaction 126:  E + H3O+ <=> H + H2O
    const R k_f = 739500000000.0 * PELE_KEXP(93, (-0.5) * logT);
    const R qf = k_f * (sc[23] * sc[25]);
    const R qr = k_f *
                 (kc_fast ? (ge[25] * inv_ge[2] * inv_ge[5] * ge[23])
                          : exp(-(-g_RT[2] - g_RT[5] + g_RT[23] + g_RT[25]))) *
                 (sc[2] * sc[5]);
    const R qdot = qf - qr;
    wdot[2] += qdot;
    wdot[5] += qdot;
    wdot[23] -= qdot;
    wdot[25] -= qdot;
  }

  {
    // reaction 127:  E + H3O+ <=> 2 H + OH
    const R k_f = 3181000000000.0 * PELE_KEXP(93, (-0.5) * logT);
    const R qf = k_f * (sc[23] * sc[25]);
    const R qr =
      k_f *
      (kc_fast ? (ge[25] * inv_ge[6] * inv_ge[2] * ge[23] * inv_ge[2])
               : exp(-(-2.000000 * g_RT[2] - g_RT[6] + g_RT[23] + g_RT[25]))) *
      (refCinv) * ((sc[2] * sc[2]) * sc[6]);
    const R qdot = qf - qr;
    wdot[2] += 2.000000 * qdot;
    wdot[6] += qdot;
    wdot[23] -= qdot;
    wdot[25] -= qdot;
  }

  {
    // reaction 128:  E + H3O+ <=> H2 + OH
    const R k_f = 560100000000.0 * PELE_KEXP(93, (-0.5) * logT);
    const R qf = k_f * (sc[23] * sc[25]);
    const R qr = k_f *
                 (kc_fast ? (ge[25] * inv_ge[1] * inv_ge[6] * ge[23])
                          : exp(-(-g_RT[1] - g_RT[6] + g_RT[23] + g_RT[25]))) *
                 (sc[1] * sc[6]);
    const R qdot = qf - qr;
    wdot[1] += qdot;
    wdot[6] += qdot;
    wdot[23] -= qdot;
    wdot[25] -= qdot;
  }

  {
    // reaction 129:  H2 + O2- <=> E + H2O2
    const R k_f = pele::physics::pack::splat<R>(602000000.0);
    const R qf = k_f * (sc[1] * sc[24]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[25] * ge[1] * ge[24] * inv_ge[7])
                          : exp(-(g_RT[1] - g_RT[7] + g_RT[24] - g_RT[25]))) *
                 (sc[7] * sc[25]);
    const R qdot = qf - qr;
    wdot[1] -= qdot;
    wdot[7] += qdot;
    wdot[24] -= qdot;
    wdot[25] += qdot;
  }

  {
    // reaction 130:  H + O2- <=> E + HO2
    const R k_f = pele::physics::pack::splat<R>(723000000.0);
    const R qf = k_f * (sc[2] * sc[24]);
    const R qr = k_f *
                 (kc_fast ? (inv_ge[25] * inv_ge[8] * ge[24] * ge[2])
                          : exp(-(g_RT[2] - g_RT[8] + g_RT[24] - g_RT[25]))) *
                 (sc[8] * sc[25]);
    const R qdot = qf - qr;
    wdot[2] -= qdot;
    wdot[8] += qdot;
    wdot[24] -= qdot;
    wdot[25] += qdot;
  }
}

// compute the production rate for each species
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKWC(const amrex::Real T, amrex::Real C[], amrex::Real wdot[])
{

  // convert to SI
  for (int id = 0; id < 26; ++id) {
    C[id] *= 1.0e6;
  }

  // convert to chemkin units
  productionRate(wdot, C, T);

  // convert to chemkin units
  for (int id = 0; id < 26; ++id) {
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
  amrex::Real c[26]; // temporary storage
  amrex::Real YOW = 0;
  amrex::Real PWORT;

  // Compute inverse of mean molecular wt first
  for (int i = 0; i < 26; i++) {
    YOW += y[i] * imw(i);
  }
  // PW/RT (see Eq. 7)
  PWORT = P / (YOW * 8.31446261815324e+07 * T);
  // multiply by 1e6 so c goes to SI
  PWORT *= 1e6;
  // Now compute conversion (and go to SI)
  for (int i = 0; i < 26; i++) {
    c[i] = PWORT * y[i] * imw(i);
  }

  // convert to chemkin units
  productionRate(wdot, c, T);

  // convert to chemkin units
  for (int id = 0; id < 26; ++id) {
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
  amrex::Real c[26]; // temporary storage
  amrex::Real PORT =
    1e6 * P / (8.31446261815324e+07 * T); // 1e6 * P/RT so c goes to SI units

  // Compute conversion, see Eq 10
  for (int id = 0; id < 26; ++id) {
    c[id] = x[id] * PORT;
  }

  // convert to chemkin units
  productionRate(wdot, c, T);

  // convert to chemkin units
  for (int id = 0; id < 26; ++id) {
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
  amrex::Real c[26]; // temporary storage

  // See Eq 8 with an extra 1e6 so c goes to SI
  for (int i = 0; i < 26; i++) {
    c[i] = 1e6 * rho * y[i] * imw(i);
  }

  // call productionRate
  productionRate(wdot, c, T);

  // convert to chemkin units
  for (int id = 0; id < 26; ++id) {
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
  amrex::Real c[26];  // temporary storage
  amrex::Real XW = 0; // See Eq 4, 11 in CK Manual
  amrex::Real ROW;
  // Compute mean molecular wt first
  XW += x[0] * 2.8013999999999999e+01;  // N2
  XW += x[1] * 2.0160000000000000e+00;  // H2
  XW += x[2] * 1.0080000000000000e+00;  // H
  XW += x[3] * 3.1998000000000001e+01;  // O2
  XW += x[4] * 1.5999000000000001e+01;  // O
  XW += x[5] * 1.8015000000000001e+01;  // H2O
  XW += x[6] * 1.7007000000000001e+01;  // OH
  XW += x[7] * 3.4014000000000003e+01;  // H2O2
  XW += x[8] * 3.3006000000000000e+01;  // HO2
  XW += x[9] * 2.8009999999999998e+01;  // CO
  XW += x[10] * 4.4009000000000000e+01; // CO2
  XW += x[11] * 1.6042999999999999e+01; // CH4
  XW += x[12] * 1.5035000000000000e+01; // CH3
  XW += x[13] * 1.4026999999999999e+01; // CH2
  XW += x[14] * 1.4026999999999999e+01; // CH2(S)
  XW += x[15] * 1.2010999999999999e+01; // C
  XW += x[16] * 1.3018999999999998e+01; // CH
  XW += x[17] * 3.2042000000000002e+01; // CH3OH
  XW += x[18] * 3.1033999999999999e+01; // CH3O
  XW += x[19] * 3.1033999999999999e+01; // CH2OH
  XW += x[20] * 3.0026000000000000e+01; // CH2O
  XW += x[21] * 2.9018000000000001e+01; // HCO
  XW += x[22] * 2.9017451420091128e+01; // CHO+
  XW += x[23] * 1.9022451420091127e+01; // H3O+
  XW += x[24] * 3.1998548579908874e+01; // O2-
  XW += x[25] * 5.4857990887282834e-04; // E
  // Extra 1e6 factor to take c to SI
  ROW = 1e6 * rho / XW;

  // Compute conversion, see Eq 11
  for (int id = 0; id < 26; ++id) {
    c[id] = x[id] * ROW;
  }

  // convert to chemkin units
  productionRate(wdot, c, T);

  // convert to chemkin units
  for (int id = 0; id < 26; ++id) {
    wdot[id] *= 1.0e-6;
  }
}

//  species unit charge number
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCHRG(int kcharge[])
{
  kcharge[0] = 0;   // N2
  kcharge[1] = 0;   // H2
  kcharge[2] = 0;   // H
  kcharge[3] = 0;   // O2
  kcharge[4] = 0;   // O
  kcharge[5] = 0;   // H2O
  kcharge[6] = 0;   // OH
  kcharge[7] = 0;   // H2O2
  kcharge[8] = 0;   // HO2
  kcharge[9] = 0;   // CO
  kcharge[10] = 0;  // CO2
  kcharge[11] = 0;  // CH4
  kcharge[12] = 0;  // CH3
  kcharge[13] = 0;  // CH2
  kcharge[14] = 0;  // CH2(S)
  kcharge[15] = 0;  // C
  kcharge[16] = 0;  // CH
  kcharge[17] = 0;  // CH3OH
  kcharge[18] = 0;  // CH3O
  kcharge[19] = 0;  // CH2OH
  kcharge[20] = 0;  // CH2O
  kcharge[21] = 0;  // HCO
  kcharge[22] = 1;  // CHO+
  kcharge[23] = 1;  // H3O+
  kcharge[24] = -1; // O2-
  kcharge[25] = -1; // E
}

//  species charge per unit mass
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
CKCHRGMASS(amrex::Real zk[])
{

  int kchrg[26];
  CKCHRG(kchrg);

  for (int id = 0; id < 26; ++id) {
    zk[id] = 6.02214076e+23 * 1.60217663e-19 * kchrg[id] * imw(id);
  }
}

// the CSR pattern (base 0) of aJacobian_csr: rows dwdot[k]/dt then dTdot,
// columns d/d[k] then d/dT
struct JacobianCSR
{
  static constexpr int n = 27;
  static constexpr int nnz = 608;
  AMREX_GPU_HOST_DEVICE static const int* row_ptr() noexcept
  {
    static constexpr int a[28] = {
      0,   2,   26,  53,  80,  107, 134, 161, 188, 215, 242, 269, 296, 323,
      350, 377, 387, 404, 431, 458, 485, 512, 539, 547, 556, 566, 581, 608};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* col_idx() noexcept
  {
    static constexpr int a[608] = {
      0,  26, 1,  2,  3,  4,  5,  6,  7,  8,  9,  11, 12, 13, 14, 15, 16, 17,
      18, 19, 20, 21, 23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
      10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 0,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18,
      19, 20, 21, 22, 23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
      10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 0,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18,
      19, 20, 21, 22, 23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
      10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 0,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18,
      19, 20, 21, 22, 23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
      10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 0,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18,
      19, 20, 21, 22, 23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
      10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 0,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18,
      19, 20, 21, 22, 23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
      10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 0,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18,
      19, 20, 21, 22, 23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
      10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 1,
      2,  3,  4,  5,  6,  9,  15, 16, 26, 1,  2,  3,  4,  5,  6,  9,  10, 13,
      14, 15, 16, 20, 21, 22, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
      10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 0,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18,
      19, 20, 21, 22, 23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
      10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 0,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18,
      19, 20, 21, 22, 23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
      10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 4,
      5,  9,  16, 22, 23, 25, 26, 1,  2,  5,  6,  9,  22, 23, 25, 26, 0,  1,
      2,  3,  5,  7,  8,  24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  16,
      22, 23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12,
      13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26};
    return a;
  }
};

// the CSR pattern (base 0) of aJacobian_precond_csr: rows dwdot[k]/dt then
// dTdot, columns d/d[k] then d/dT
struct JacobianPrecondCSR
{
  static constexpr int n = 27;
  static constexpr int nnz = 530;
  AMREX_GPU_HOST_DEVICE static const int* row_ptr() noexcept
  {
    static constexpr int a[28] = {
      0,   2,   26,  53,  77,  104, 131, 158, 177, 204, 231, 246, 265, 292,
      309, 327, 337, 354, 371, 398, 413, 434, 461, 469, 478, 488, 503, 530};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* col_idx() noexcept
  {
    static constexpr int a[530] = {
      0,  26, 1,  2,  3,  4,  5,  6,  7,  8,  9,  11, 12, 13, 14, 15, 16, 17,
      18, 19, 20, 21, 23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,
      10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 0,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  11, 12, 13, 14, 15, 16, 17, 18, 19,
      20, 21, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12,
      13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 0,  1,  2,  3,
      4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21,
      22, 23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12,
      13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 1,  2,  3,  4,
      5,  6,  7,  8,  9,  11, 12, 17, 18, 19, 20, 21, 24, 25, 26, 0,  1,  2,
      3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20,
      21, 22, 23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11,
      12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 2,  3,  4,
      6,  8,  9,  10, 12, 13, 14, 16, 18, 20, 21, 26, 1,  2,  3,  4,  5,  6,
      7,  8,  9,  11, 12, 13, 14, 17, 18, 19, 20, 21, 26, 0,  1,  2,  3,  4,
      5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22,
      23, 24, 25, 26, 0,  1,  2,  3,  4,  5,  6,  9,  10, 11, 12, 13, 14, 16,
      20, 21, 26, 0,  1,  2,  3,  4,  5,  6,  9,  10, 11, 12, 13, 14, 16, 17,
      20, 21, 26, 1,  2,  3,  4,  5,  6,  9,  15, 16, 26, 1,  2,  3,  4,  5,
      6,  9,  10, 13, 14, 15, 16, 20, 21, 22, 25, 26, 1,  2,  3,  4,  5,  6,
      7,  8,  11, 12, 14, 17, 18, 19, 20, 21, 26, 0,  1,  2,  3,  4,  5,  6,
      7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24,
      25, 26, 1,  2,  3,  4,  5,  6,  7,  8,  11, 12, 17, 19, 20, 21, 26, 1,
      2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 16, 17, 18, 19, 20,
      21, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15,
      16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 4,  5,  9,  16, 22, 23, 25,
      26, 1,  2,  5,  6,  9,  22, 23, 25, 26, 0,  1,  2,  3,  5,  7,  8,  24,
      25, 26, 0,  1,  2,  3,  4,  5,  6,  7,  8,  16, 22, 23, 24, 25, 26, 0,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16, 17, 18,
      19, 20, 21, 22, 23, 24, 25, 26};
    return a;
  }
};

// the reaction Jacobian, or with Precond an approx to it, in Layout: 0 dense, 1
// CSR (aJacobian, aJacobian_precond and their _csr forms), 2 the pattern of the
// LU factors LU (jacobian_lu of JacobianLU and JacobianPrecondLU)
template <
  bool Precond,
  int Layout,
  typename LU = void,
  typename Stride = std::integral_constant<int, 1>,
  typename R = amrex::Real>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
aJacobian_impl(
  R* AMREX_RESTRICT J,
  const R* AMREX_RESTRICT sc,
  const pele::physics::pack::identity_t<R> T,
  const int consP,
  [[maybe_unused]] const Stride stride = Stride{},
  [[maybe_unused]] R* AMREX_RESTRICT jac_u = nullptr)
{

#if defined(PELE_COMPILE_AJACOBIAN) || !defined(AMREX_USE_HIP)
  // the position of an entry: in the dense matrix, in the CSR layout of
  // aJacobian (full) or aJacobian_precond (precond), or in the pattern of their
  // LU factors
  constexpr auto at = [](
                        const int dense, const int full, const int precond,
                        const int full_lu, const int precond_lu) {
    if constexpr (Layout == 0) {
      return dense;
    } else if constexpr (Layout == 1) {
      return Precond ? precond : full;
    } else {
      return Precond ? precond_lu : full_lu;
    }
  };
  // the position of column k in a row that holds every column: k, or in the LU
  // layout its step in the order of elimination
  [[maybe_unused]] constexpr auto lu_col = [](const int k) {
    if constexpr (Layout == 2) {
      return static_cast<int>(LU::order_pos()[k]);
    } else {
      return k;
    }
  };
  // the offset in J of position i: in the LU layout, positions are stride apart
  // (a cell's entries interleaved with other cells')
  [[maybe_unused]] const auto el = [=](const int i) {
    if constexpr (Layout == 2) {
      return i * stride;
    } else {
      return i;
    }
  };
  constexpr int n_entries = at(729, 608, 530, 543, 597);
  for (int i = 0; i < n_entries; i++) {
    J[el(i)] = pele::physics::pack::splat<R>(0.0);
  }
  // the LU layout of the full Jacobian, at constant volume: the rank-1 rest of
  // J, u 1^T over the species columns, u in jac_u (n+1 values, stride apart)
  if constexpr (Layout == 2 && !Precond) {
    if (consP == 0 && jac_u != nullptr) {
      for (int i = 0; i < 27; i++) {
        jac_u[el(i)] = pele::physics::pack::splat<R>(0.0);
      }
    }
  }

  R wdot[26];
  for (auto& val : wdot) {
    val = pele::physics::pack::splat<R>(0.0);
  }

  const R invT = 1.0 / T;
  const R invT2 = invT * invT;
  [[maybe_unused]] const R logT = log(T);

  // reference concentration: P_atm / (RT) in inverse mol/m^3
  R refC = 101325 / 8.31446261815324 / T;
  [[maybe_unused]] R refCinv = 1.0 / refC;

  // compute the mixture concentration
  [[maybe_unused]] R mixture = pele::physics::pack::splat<R>(0.0);
  for (int k = 0; k < 26; ++k) {
    mixture += sc[k];
  }

  // compute the Gibbs free energy
  R g_RT[26];
  gibbs(g_RT, T);
  // Kc from shared exp(-g/RT) factors where no factor or partial product can
  // overflow (checked by CEPTR on this T range); exp of the sum otherwise and
  // in single precision
  const bool kc_fast = sizeof(amrex::Real) == sizeof(double) &&
                       pele::physics::pack::all((T >= 200.0) & (T <= 10000.0));
  [[maybe_unused]] R ge[26] = {}, inv_ge[26] = {};
  if (kc_fast) {
    for (int i = 0; i < 26; ++i) {
      ge[i] = exp(-g_RT[i]);
      inv_ge[i] = 1.0 / ge[i];
    }
  }

  // compute the species enthalpy
  R h_RT[26];
  speciesEnthalpy(h_RT, T);

  // third-body enhancements used by several reactions
  const R tb0 = mixture + sc[1] + (5) * sc[5] + (0.5) * sc[9] + sc[10] + sc[11];
  const R lntb0 =
    log(pele::physics::pack::max(tb0, pele::physics::pack::splat<R>(1e-20)));
  const R tb1 = mixture;
  const R lntb1 =
    log(pele::physics::pack::max(tb1, pele::physics::pack::splat<R>(1e-20)));

  [[maybe_unused]] R phi_f, k_f, k_r, phi_r, Kc, q, q_nocor, Corr, alpha;
  [[maybe_unused]] R dlnkfdT, dlnk0dT, dlnKcdT, dkrdT, dqdT;
  [[maybe_unused]] R dqdci, dcdc_fac, dqdc[26];
  [[maybe_unused]] R Pr, fPr, F, k_0, lnPr;
  [[maybe_unused]] R lnFcent, troe_c, troe_n, troePr_den, troePr, troe;
  [[maybe_unused]] R Fcent1, Fcent2, Fcent3, Fcent;
  [[maybe_unused]] R dlnFdc, dlnFdn, dlnFdcn_fac;
  [[maybe_unused]] R dlnPrdT, dlnfPrdT, dlnFdT, dlnFcentdT, dlnFdlnPr,
    dlnCorrdT;
  // reaction 6: H2O2 (+M) <=> 2 OH (+M)
  // a third-body and pressure-fall-off reaction
  // 3-body correction factor
  alpha = mixture + (0.5) * sc[0] + (2.7) * sc[1] + (0.2) * sc[3] +
          (6.65) * sc[5] + (6.7) * sc[7] + (1.8) * sc[9] + (0.6) * sc[10];
  // forward
  phi_f = sc[7];
  k_f = 2000000000000.0 * exp(0.9 * logT - (24531.4490385313) * invT);
  dlnkfdT = 0.9 * invT + (24531.4490385313) * invT2;
  // pressure-fall-off
  lnPr =
    log(pele::physics::pack::max(alpha, pele::physics::pack::splat<R>(1e-20))) +
    (14.034646087880946) + (-3.1999999999999997) * logT;
  Pr = exp(lnPr);
  fPr = Pr / (1.0 + Pr);
  dlnk0dT = -2.3 * invT + (24531.4490385313) * invT2;
  dlnPrdT = dlnk0dT - dlnkfdT;
  dlnfPrdT = dlnPrdT / (1.0 + Pr);
  // Troe form
  Fcent1 = pele::physics::pack::splat<R>(0.);
  Fcent2 = pele::physics::pack::splat<R>(0.43);
  Fcent3 = exp(-1e-16 * invT);
  Fcent = Fcent1 + Fcent2 + Fcent3;
  lnFcent = log(Fcent);
  troe_c = -0.9210340371976184 - .67 * lnFcent;
  troe_n = 1.7269388197455344 - 1.27 * lnFcent;
  troePr_den = 1.0 / (troe_n - .14 * (troe_c + lnPr));
  troePr = (troe_c + lnPr) * troePr_den;
  troe = 1.0 / (1.0 + troePr * troePr);
  F = exp(lnFcent * troe);
  dlnFcentdT =
    1.0 / Fcent * (-Fcent1 / 1e-30 - Fcent2 / 1e+30 + Fcent3 * 1e-16 * invT2);
  dlnFdcn_fac = 2.0 * lnFcent * troe * troe * troePr * troePr_den;
  dlnFdc = -troe_n * dlnFdcn_fac * troePr_den;
  dlnFdn = dlnFdcn_fac * troePr;
  dlnFdlnPr = dlnFdc;
  dlnFdT =
    dlnFcentdT * (troe - 0.67 * dlnFdc - 1.27 * dlnFdn) + dlnFdlnPr * dlnPrdT;
  // reverse
  phi_r = (sc[6] * sc[6]);
  Kc = refC * (kc_fast ? (ge[6] * ge[6] * inv_ge[7])
                       : exp(-2.000000 * g_RT[6] + g_RT[7]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[7]) + (2.000000 * h_RT[6]) - 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q_nocor = k_f * phi_f - k_r * phi_r;
  Corr = fPr * F;
  q = Corr * q_nocor;
  dlnCorrdT = dlnfPrdT + dlnFdT;
  dqdT = Corr * (dlnkfdT * k_f * phi_f - dkrdT * phi_r) + dlnCorrdT * q;
  // update wdot
  wdot[6] += 2 * q; // OH
  wdot[7] -= q;     // H2O2
  // for convenience
  k_f *= Corr;
  k_r *= Corr;
  dcdc_fac = q / alpha * (1.0 / (Pr + 1.0) + dlnFdlnPr);
  if constexpr (Precond) {
    dqdci = -k_r * 2.000000 * sc[6];
    J[el(at(168, 137, 137, 146, 146))] += 2 * dqdci; // dwdot[OH]/d[OH]
    J[el(at(169, 163, 163, 168, 168))] -= dqdci;     // dwdot[H2O2]/d[OH]
    dqdci = +k_f;
    J[el(at(195, 138, 138, 147, 147))] += 2 * dqdci; // dwdot[OH]/d[H2O2]
    J[el(at(196, 164, 164, 169, 169))] -= dqdci;     // dwdot[H2O2]/d[H2O2]
  } else if (consP == 1 || Layout == 2) {
    dqdci = 0.5 * dcdc_fac;
    J[el(at(6, 134, 134, 127, 127))] += 2 * dqdci; // dwdot[OH]/d[N2]
    J[el(at(7, 161, 161, 152, 152))] -= dqdci;     // dwdot[H2O2]/d[N2]
    dqdci = 2.7 * dcdc_fac;
    J[el(at(33, 135, 135, 135, 135))] += 2 * dqdci; // dwdot[OH]/d[H2]
    J[el(at(34, 162, 162, 159, 159))] -= dqdci;     // dwdot[H2O2]/d[H2]
    dqdci = 0.2 * dcdc_fac;
    J[el(at(87, 137, 137, 137, 137))] += 2 * dqdci; // dwdot[OH]/d[O2]
    J[el(at(88, 164, 164, 161, 161))] -= dqdci;     // dwdot[H2O2]/d[O2]
    dqdci = 6.65 * dcdc_fac;
    J[el(at(141, 139, 139, 139, 139))] += 2 * dqdci; // dwdot[OH]/d[H2O]
    J[el(at(142, 166, 166, 163, 163))] -= dqdci;     // dwdot[H2O2]/d[H2O]
    dqdci = -k_r * 2.000000 * sc[6];
    J[el(at(168, 140, 140, 140, 140))] += 2 * dqdci; // dwdot[OH]/d[OH]
    J[el(at(169, 167, 167, 164, 164))] -= dqdci;     // dwdot[H2O2]/d[OH]
    dqdci = 6.7 * dcdc_fac + k_f;
    J[el(at(195, 141, 141, 141, 141))] += 2 * dqdci; // dwdot[OH]/d[H2O2]
    J[el(at(196, 168, 168, 165, 165))] -= dqdci;     // dwdot[H2O2]/d[H2O2]
    dqdci = 1.8 * dcdc_fac;
    J[el(at(249, 143, 143, 143, 143))] += 2 * dqdci; // dwdot[OH]/d[CO]
    J[el(at(250, 170, 170, 167, 167))] -= dqdci;     // dwdot[H2O2]/d[CO]
    dqdci = 0.6 * dcdc_fac;
    J[el(at(276, 144, 144, 144, 144))] += 2 * dqdci; // dwdot[OH]/d[CO2]
    J[el(at(277, 171, 171, 168, 168))] -= dqdci;     // dwdot[H2O2]/d[CO2]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * dcdc_fac;
        jac_u[el(6)] += 2 * dqdci;
        jac_u[el(7)] -= dqdci;
      }
    }
  } else {
    dqdc[0] = 1.5 * dcdc_fac;
    dqdc[1] = 3.7 * dcdc_fac;
    dqdc[2] = dcdc_fac;
    dqdc[3] = 1.2 * dcdc_fac;
    dqdc[4] = dcdc_fac;
    dqdc[5] = 7.65 * dcdc_fac;
    dqdc[6] = dcdc_fac - k_r * 2.000000 * sc[6];
    dqdc[7] = 7.7 * dcdc_fac + k_f;
    dqdc[8] = dcdc_fac;
    dqdc[9] = 2.8 * dcdc_fac;
    dqdc[10] = 1.6 * dcdc_fac;
    dqdc[11] = dcdc_fac;
    dqdc[12] = dcdc_fac;
    dqdc[13] = dcdc_fac;
    dqdc[14] = dcdc_fac;
    dqdc[15] = dcdc_fac;
    dqdc[16] = dcdc_fac;
    dqdc[17] = dcdc_fac;
    dqdc[18] = dcdc_fac;
    dqdc[19] = dcdc_fac;
    dqdc[20] = dcdc_fac;
    dqdc[21] = dcdc_fac;
    dqdc[22] = dcdc_fac;
    dqdc[23] = dcdc_fac;
    dqdc[24] = dcdc_fac;
    dqdc[25] = dcdc_fac;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 6, 134 + k, 134 + k, 0, 0))] += 2 * dqdc[k];
      J[el(at(27 * k + 7, 161 + k, 161 + k, 0, 0))] -= dqdc[k];
    }
  }
  J[el(at(708, 160, 157, 151, 157))] += 2 * dqdT; // dwdot[OH]/dT
  J[el(at(709, 187, 176, 175, 179))] -= dqdT;     // dwdot[H2O2]/dT

  // reaction 19: H + O2 (+M) <=> HO2 (+M)
  // a third-body and pressure-fall-off reaction
  // 3-body correction factor
  alpha = mixture + (0.3) * sc[1] + (9) * sc[5] + (0.9) * sc[9] +
          (2.8) * sc[10] + sc[11];
  // forward
  phi_f = sc[2] * sc[3];
  k_f = 4650000.0 * exp(0.44 * logT);
  dlnkfdT = 0.44 * invT;
  // pressure-fall-off
  lnPr =
    log(pele::physics::pack::max(alpha, pele::physics::pack::splat<R>(1e-20))) +
    (1.3196029866212184) + (-1.67) * logT;
  Pr = exp(lnPr);
  fPr = Pr / (1.0 + Pr);
  dlnk0dT = -1.23 * invT;
  dlnPrdT = dlnk0dT - dlnkfdT;
  dlnfPrdT = dlnPrdT / (1.0 + Pr);
  // Troe form
  Fcent1 = pele::physics::pack::splat<R>(0.);
  Fcent2 = pele::physics::pack::splat<R>(0.67);
  Fcent3 = pele::physics::pack::splat<R>(0.);
  Fcent = Fcent1 + Fcent2 + Fcent3;
  lnFcent = log(Fcent);
  troe_c = -0.9210340371976184 - .67 * lnFcent;
  troe_n = 1.7269388197455344 - 1.27 * lnFcent;
  troePr_den = 1.0 / (troe_n - .14 * (troe_c + lnPr));
  troePr = (troe_c + lnPr) * troePr_den;
  troe = 1.0 / (1.0 + troePr * troePr);
  F = exp(lnFcent * troe);
  dlnFcentdT =
    1.0 / Fcent * (-Fcent1 / 1e-30 - Fcent2 / 1e+30 + Fcent3 * 1e+30 * invT2);
  dlnFdcn_fac = 2.0 * lnFcent * troe * troe * troePr * troePr_den;
  dlnFdc = -troe_n * dlnFdcn_fac * troePr_den;
  dlnFdn = dlnFdcn_fac * troePr;
  dlnFdlnPr = dlnFdc;
  dlnFdT =
    dlnFcentdT * (troe - 0.67 * dlnFdc - 1.27 * dlnFdn) + dlnFdlnPr * dlnPrdT;
  // reverse
  phi_r = sc[8];
  Kc = refCinv * (kc_fast ? (inv_ge[3] * ge[8] * inv_ge[2])
                          : exp(g_RT[2] + g_RT[3] - g_RT[8]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[3]) + (h_RT[8]) + 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q_nocor = k_f * phi_f - k_r * phi_r;
  Corr = fPr * F;
  q = Corr * q_nocor;
  dlnCorrdT = dlnfPrdT + dlnFdT;
  dqdT = Corr * (dlnkfdT * k_f * phi_f - dkrdT * phi_r) + dlnCorrdT * q;
  // update wdot
  wdot[2] -= q; // H
  wdot[3] -= q; // O2
  wdot[8] += q; // HO2
  // for convenience
  k_f *= Corr;
  k_r *= Corr;
  dcdc_fac = q / alpha * (1.0 / (Pr + 1.0) + dlnFdlnPr);
  if constexpr (Precond) {
    dqdci = +k_f * sc[3];
    J[el(at(56, 28, 28, 37, 37))] -= dqdci;     // dwdot[H]/d[H]
    J[el(at(57, 55, 55, 61, 61))] -= dqdci;     // dwdot[O2]/d[H]
    J[el(at(62, 179, 179, 191, 191))] += dqdci; // dwdot[HO2]/d[H]
    dqdci = +k_f * sc[2];
    J[el(at(83, 29, 29, 38, 38))] -= dqdci;     // dwdot[H]/d[O2]
    J[el(at(84, 56, 56, 62, 62))] -= dqdci;     // dwdot[O2]/d[O2]
    J[el(at(89, 180, 180, 192, 192))] += dqdci; // dwdot[HO2]/d[O2]
    dqdci = -k_r;
    J[el(at(218, 34, 34, 43, 43))] -= dqdci;     // dwdot[H]/d[HO2]
    J[el(at(219, 61, 61, 67, 67))] -= dqdci;     // dwdot[O2]/d[HO2]
    J[el(at(224, 185, 185, 197, 197))] += dqdci; // dwdot[HO2]/d[HO2]
  } else if (consP == 1 || Layout == 2) {
    dqdci = 0.3 * dcdc_fac;
    J[el(at(29, 27, 27, 35, 35))] -= dqdci;     // dwdot[H]/d[H2]
    J[el(at(30, 54, 54, 60, 60))] -= dqdci;     // dwdot[O2]/d[H2]
    J[el(at(35, 189, 189, 182, 182))] += dqdci; // dwdot[HO2]/d[H2]
    dqdci = +k_f * sc[3];
    J[el(at(56, 28, 28, 36, 36))] -= dqdci;     // dwdot[H]/d[H]
    J[el(at(57, 55, 55, 61, 61))] -= dqdci;     // dwdot[O2]/d[H]
    J[el(at(62, 190, 190, 183, 183))] += dqdci; // dwdot[HO2]/d[H]
    dqdci = +k_f * sc[2];
    J[el(at(83, 29, 29, 37, 37))] -= dqdci;     // dwdot[H]/d[O2]
    J[el(at(84, 56, 56, 62, 62))] -= dqdci;     // dwdot[O2]/d[O2]
    J[el(at(89, 191, 191, 184, 184))] += dqdci; // dwdot[HO2]/d[O2]
    dqdci = 9 * dcdc_fac;
    J[el(at(137, 31, 31, 39, 39))] -= dqdci;     // dwdot[H]/d[H2O]
    J[el(at(138, 58, 58, 64, 64))] -= dqdci;     // dwdot[O2]/d[H2O]
    J[el(at(143, 193, 193, 186, 186))] += dqdci; // dwdot[HO2]/d[H2O]
    dqdci = -k_r;
    J[el(at(218, 34, 34, 42, 42))] -= dqdci;     // dwdot[H]/d[HO2]
    J[el(at(219, 61, 61, 67, 67))] -= dqdci;     // dwdot[O2]/d[HO2]
    J[el(at(224, 196, 196, 189, 189))] += dqdci; // dwdot[HO2]/d[HO2]
    dqdci = 0.9 * dcdc_fac;
    J[el(at(245, 35, 35, 43, 43))] -= dqdci;     // dwdot[H]/d[CO]
    J[el(at(246, 62, 62, 68, 68))] -= dqdci;     // dwdot[O2]/d[CO]
    J[el(at(251, 197, 197, 190, 190))] += dqdci; // dwdot[HO2]/d[CO]
    dqdci = 2.8 * dcdc_fac;
    J[el(at(272, 36, 36, 44, 44))] -= dqdci;     // dwdot[H]/d[CO2]
    J[el(at(273, 63, 63, 69, 69))] -= dqdci;     // dwdot[O2]/d[CO2]
    J[el(at(278, 198, 198, 191, 191))] += dqdci; // dwdot[HO2]/d[CO2]
    dqdci = dcdc_fac;
    J[el(at(299, 37, 37, 45, 45))] -= dqdci;     // dwdot[H]/d[CH4]
    J[el(at(300, 64, 64, 70, 70))] -= dqdci;     // dwdot[O2]/d[CH4]
    J[el(at(305, 199, 199, 192, 192))] += dqdci; // dwdot[HO2]/d[CH4]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * dcdc_fac;
        jac_u[el(2)] -= dqdci;
        jac_u[el(3)] -= dqdci;
        jac_u[el(8)] += dqdci;
      }
    }
  } else {
    dqdc[0] = dcdc_fac;
    dqdc[1] = 1.3 * dcdc_fac;
    dqdc[2] = dcdc_fac + k_f * sc[3];
    dqdc[3] = dcdc_fac + k_f * sc[2];
    dqdc[4] = dcdc_fac;
    dqdc[5] = 10 * dcdc_fac;
    dqdc[6] = dcdc_fac;
    dqdc[7] = dcdc_fac;
    dqdc[8] = dcdc_fac - k_r;
    dqdc[9] = 1.9 * dcdc_fac;
    dqdc[10] = 3.8 * dcdc_fac;
    dqdc[11] = 2 * dcdc_fac;
    dqdc[12] = dcdc_fac;
    dqdc[13] = dcdc_fac;
    dqdc[14] = dcdc_fac;
    dqdc[15] = dcdc_fac;
    dqdc[16] = dcdc_fac;
    dqdc[17] = dcdc_fac;
    dqdc[18] = dcdc_fac;
    dqdc[19] = dcdc_fac;
    dqdc[20] = dcdc_fac;
    dqdc[21] = dcdc_fac;
    dqdc[22] = dcdc_fac;
    dqdc[23] = dcdc_fac;
    dqdc[24] = dcdc_fac;
    dqdc[25] = dcdc_fac;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 2, 26 + k, 26 + k, 0, 0))] -= dqdc[k];
      J[el(at(27 * k + 3, 53 + k, 53 + k, 0, 0))] -= dqdc[k];
      J[el(at(27 * k + 8, 188 + k, 188 + k, 0, 0))] += dqdc[k];
    }
  }
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;     // dwdot[H]/dT
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;     // dwdot[O2]/dT
  J[el(at(710, 214, 203, 198, 206))] += dqdT; // dwdot[HO2]/dT

  // reaction 24: CH3 + H (+M) <=> CH4 (+M)
  // a third-body and pressure-fall-off reaction
  // 3-body correction factor
  alpha = tb0;
  // forward
  phi_f = sc[2] * sc[12];
  k_f = 12700000000.0 * exp(-0.63 * logT - (192.733081330027) * invT);
  dlnkfdT = -0.63 * invT + (192.733081330027) * invT2;
  // pressure-fall-off
  lnPr =
    lntb0 + (25.997677682640894) + (-4.13) * logT - (1035.1225804069613) * invT;
  Pr = exp(lnPr);
  fPr = Pr / (1.0 + Pr);
  dlnk0dT = -4.76 * invT + (1227.85566173699) * invT2;
  dlnPrdT = dlnk0dT - dlnkfdT;
  dlnfPrdT = dlnPrdT / (1.0 + Pr);
  // Troe form
  Fcent1 = (1. - 0.783) * exp(-T / 74.0);
  Fcent2 = 0.783 * exp(-T / 2941.0);
  Fcent3 = exp(-6964.0 * invT);
  Fcent = Fcent1 + Fcent2 + Fcent3;
  lnFcent = log(Fcent);
  troe_c = -0.9210340371976184 - .67 * lnFcent;
  troe_n = 1.7269388197455344 - 1.27 * lnFcent;
  troePr_den = 1.0 / (troe_n - .14 * (troe_c + lnPr));
  troePr = (troe_c + lnPr) * troePr_den;
  troe = 1.0 / (1.0 + troePr * troePr);
  F = exp(lnFcent * troe);
  dlnFcentdT =
    1.0 / Fcent * (-Fcent1 / 74.0 - Fcent2 / 2941.0 + Fcent3 * 6964.0 * invT2);
  dlnFdcn_fac = 2.0 * lnFcent * troe * troe * troePr * troePr_den;
  dlnFdc = -troe_n * dlnFdcn_fac * troePr_den;
  dlnFdn = dlnFdcn_fac * troePr;
  dlnFdlnPr = dlnFdc;
  dlnFdT =
    dlnFcentdT * (troe - 0.67 * dlnFdc - 1.27 * dlnFdn) + dlnFdlnPr * dlnPrdT;
  // reverse
  phi_r = sc[11];
  Kc = refCinv * (kc_fast ? (inv_ge[12] * ge[11] * inv_ge[2])
                          : exp(g_RT[2] - g_RT[11] + g_RT[12]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[12]) + (h_RT[11]) + 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q_nocor = k_f * phi_f - k_r * phi_r;
  Corr = fPr * F;
  q = Corr * q_nocor;
  dlnCorrdT = dlnfPrdT + dlnFdT;
  dqdT = Corr * (dlnkfdT * k_f * phi_f - dkrdT * phi_r) + dlnCorrdT * q;
  // update wdot
  wdot[2] -= q;  // H
  wdot[11] += q; // CH4
  wdot[12] -= q; // CH3
  // for convenience
  k_f *= Corr;
  k_r *= Corr;
  dcdc_fac = q / alpha * (1.0 / (Pr + 1.0) + dlnFdlnPr);
  if constexpr (Precond) {
    dqdci = +k_f * sc[12];
    J[el(at(56, 28, 28, 37, 37))] -= dqdci;     // dwdot[H]/d[H]
    J[el(at(65, 247, 247, 255, 255))] += dqdci; // dwdot[CH4]/d[H]
    J[el(at(66, 267, 267, 282, 282))] -= dqdci; // dwdot[CH3]/d[H]
    dqdci = -k_r;
    J[el(at(299, 37, 37, 34, 34))] -= dqdci;     // dwdot[H]/d[CH4]
    J[el(at(308, 255, 255, 252, 252))] += dqdci; // dwdot[CH4]/d[CH4]
    J[el(at(309, 276, 276, 279, 279))] -= dqdci; // dwdot[CH3]/d[CH4]
    dqdci = +k_f * sc[2];
    J[el(at(326, 38, 38, 45, 45))] -= dqdci;     // dwdot[H]/d[CH3]
    J[el(at(335, 256, 256, 263, 263))] += dqdci; // dwdot[CH4]/d[CH3]
    J[el(at(336, 277, 277, 290, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  } else if (consP == 1 || Layout == 2) {
    dqdci = dcdc_fac;
    J[el(at(29, 27, 27, 35, 35))] -= dqdci;     // dwdot[H]/d[H2]
    J[el(at(38, 270, 270, 249, 249))] += dqdci; // dwdot[CH4]/d[H2]
    J[el(at(39, 297, 297, 270, 270))] -= dqdci; // dwdot[CH3]/d[H2]
    dqdci = +k_f * sc[12];
    J[el(at(56, 28, 28, 36, 36))] -= dqdci;     // dwdot[H]/d[H]
    J[el(at(65, 271, 271, 250, 250))] += dqdci; // dwdot[CH4]/d[H]
    J[el(at(66, 298, 298, 271, 271))] -= dqdci; // dwdot[CH3]/d[H]
    dqdci = 5 * dcdc_fac;
    J[el(at(137, 31, 31, 39, 39))] -= dqdci;     // dwdot[H]/d[H2O]
    J[el(at(146, 274, 274, 253, 253))] += dqdci; // dwdot[CH4]/d[H2O]
    J[el(at(147, 301, 301, 274, 274))] -= dqdci; // dwdot[CH3]/d[H2O]
    dqdci = 0.5 * dcdc_fac;
    J[el(at(245, 35, 35, 43, 43))] -= dqdci;     // dwdot[H]/d[CO]
    J[el(at(254, 278, 278, 257, 257))] += dqdci; // dwdot[CH4]/d[CO]
    J[el(at(255, 305, 305, 278, 278))] -= dqdci; // dwdot[CH3]/d[CO]
    dqdci = dcdc_fac;
    J[el(at(272, 36, 36, 44, 44))] -= dqdci;     // dwdot[H]/d[CO2]
    J[el(at(281, 279, 279, 258, 258))] += dqdci; // dwdot[CH4]/d[CO2]
    J[el(at(282, 306, 306, 279, 279))] -= dqdci; // dwdot[CH3]/d[CO2]
    dqdci = dcdc_fac - k_r;
    J[el(at(299, 37, 37, 45, 45))] -= dqdci;     // dwdot[H]/d[CH4]
    J[el(at(308, 280, 280, 259, 259))] += dqdci; // dwdot[CH4]/d[CH4]
    J[el(at(309, 307, 307, 280, 280))] -= dqdci; // dwdot[CH3]/d[CH4]
    dqdci = +k_f * sc[2];
    J[el(at(326, 38, 38, 46, 46))] -= dqdci;     // dwdot[H]/d[CH3]
    J[el(at(335, 281, 281, 260, 260))] += dqdci; // dwdot[CH4]/d[CH3]
    J[el(at(336, 308, 308, 281, 281))] -= dqdci; // dwdot[CH3]/d[CH3]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * dcdc_fac;
        jac_u[el(2)] -= dqdci;
        jac_u[el(11)] += dqdci;
        jac_u[el(12)] -= dqdci;
      }
    }
  } else {
    dqdc[0] = dcdc_fac;
    dqdc[1] = 2 * dcdc_fac;
    dqdc[2] = dcdc_fac + k_f * sc[12];
    dqdc[3] = dcdc_fac;
    dqdc[4] = dcdc_fac;
    dqdc[5] = 6 * dcdc_fac;
    dqdc[6] = dcdc_fac;
    dqdc[7] = dcdc_fac;
    dqdc[8] = dcdc_fac;
    dqdc[9] = 1.5 * dcdc_fac;
    dqdc[10] = 2 * dcdc_fac;
    dqdc[11] = 2 * dcdc_fac - k_r;
    dqdc[12] = dcdc_fac + k_f * sc[2];
    dqdc[13] = dcdc_fac;
    dqdc[14] = dcdc_fac;
    dqdc[15] = dcdc_fac;
    dqdc[16] = dcdc_fac;
    dqdc[17] = dcdc_fac;
    dqdc[18] = dcdc_fac;
    dqdc[19] = dcdc_fac;
    dqdc[20] = dcdc_fac;
    dqdc[21] = dcdc_fac;
    dqdc[22] = dcdc_fac;
    dqdc[23] = dcdc_fac;
    dqdc[24] = dcdc_fac;
    dqdc[25] = dcdc_fac;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 2, 26 + k, 26 + k, 0, 0))] -= dqdc[k];
      J[el(at(27 * k + 11, 269 + k, 269 + k, 0, 0))] += dqdc[k];
      J[el(at(27 * k + 12, 296 + k, 296 + k, 0, 0))] -= dqdc[k];
    }
  }
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;     // dwdot[H]/dT
  J[el(at(713, 295, 264, 265, 270))] += dqdT; // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT; // dwdot[CH3]/dT

  // reaction 43: CH2 + H (+M) <=> CH3 (+M)
  // a third-body and pressure-fall-off reaction
  // 3-body correction factor
  alpha = tb0;
  // forward
  phi_f = sc[2] * sc[13];
  k_f = 25000000000.0 * exp(-0.8 * logT);
  dlnkfdT = -0.8 * invT;
  // pressure-fall-off
  lnPr =
    lntb0 + (11.759785542901755) + (-2.34) * logT - (618.9600262034819) * invT;
  Pr = exp(lnPr);
  fPr = Pr / (1.0 + Pr);
  dlnk0dT = -3.14 * invT + (618.960026203482) * invT2;
  dlnPrdT = dlnk0dT - dlnkfdT;
  dlnfPrdT = dlnPrdT / (1.0 + Pr);
  // Troe form
  Fcent1 = (1. - 0.68) * exp(-T / 78.0);
  Fcent2 = 0.68 * exp(-T / 1995.0);
  Fcent3 = exp(-5590.0 * invT);
  Fcent = Fcent1 + Fcent2 + Fcent3;
  lnFcent = log(Fcent);
  troe_c = -0.9210340371976184 - .67 * lnFcent;
  troe_n = 1.7269388197455344 - 1.27 * lnFcent;
  troePr_den = 1.0 / (troe_n - .14 * (troe_c + lnPr));
  troePr = (troe_c + lnPr) * troePr_den;
  troe = 1.0 / (1.0 + troePr * troePr);
  F = exp(lnFcent * troe);
  dlnFcentdT =
    1.0 / Fcent * (-Fcent1 / 78.0 - Fcent2 / 1995.0 + Fcent3 * 5590.0 * invT2);
  dlnFdcn_fac = 2.0 * lnFcent * troe * troe * troePr * troePr_den;
  dlnFdc = -troe_n * dlnFdcn_fac * troePr_den;
  dlnFdn = dlnFdcn_fac * troePr;
  dlnFdlnPr = dlnFdc;
  dlnFdT =
    dlnFcentdT * (troe - 0.67 * dlnFdc - 1.27 * dlnFdn) + dlnFdlnPr * dlnPrdT;
  // reverse
  phi_r = sc[12];
  Kc = refCinv * (kc_fast ? (ge[12] * inv_ge[2] * inv_ge[13])
                          : exp(g_RT[2] - g_RT[12] + g_RT[13]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[13]) + (h_RT[12]) + 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q_nocor = k_f * phi_f - k_r * phi_r;
  Corr = fPr * F;
  q = Corr * q_nocor;
  dlnCorrdT = dlnfPrdT + dlnFdT;
  dqdT = Corr * (dlnkfdT * k_f * phi_f - dkrdT * phi_r) + dlnCorrdT * q;
  // update wdot
  wdot[2] -= q;  // H
  wdot[12] += q; // CH3
  wdot[13] -= q; // CH2
  // for convenience
  k_f *= Corr;
  k_r *= Corr;
  dcdc_fac = q / alpha * (1.0 / (Pr + 1.0) + dlnFdlnPr);
  if constexpr (Precond) {
    dqdci = +k_f * sc[13];
    J[el(at(56, 28, 28, 37, 37))] -= dqdci;     // dwdot[H]/d[H]
    J[el(at(66, 267, 267, 282, 282))] += dqdci; // dwdot[CH3]/d[H]
    J[el(at(67, 294, 294, 306, 306))] -= dqdci; // dwdot[CH2]/d[H]
    dqdci = -k_r;
    J[el(at(326, 38, 38, 45, 45))] -= dqdci;     // dwdot[H]/d[CH3]
    J[el(at(336, 277, 277, 290, 290))] += dqdci; // dwdot[CH3]/d[CH3]
    J[el(at(337, 302, 302, 314, 314))] -= dqdci; // dwdot[CH2]/d[CH3]
    dqdci = +k_f * sc[2];
    J[el(at(353, 39, 39, 46, 46))] -= dqdci;     // dwdot[H]/d[CH2]
    J[el(at(363, 278, 278, 291, 291))] += dqdci; // dwdot[CH3]/d[CH2]
    J[el(at(364, 303, 303, 315, 315))] -= dqdci; // dwdot[CH2]/d[CH2]
  } else if (consP == 1 || Layout == 2) {
    dqdci = dcdc_fac;
    J[el(at(29, 27, 27, 35, 35))] -= dqdci;     // dwdot[H]/d[H2]
    J[el(at(39, 297, 297, 270, 270))] += dqdci; // dwdot[CH3]/d[H2]
    J[el(at(40, 324, 324, 292, 292))] -= dqdci; // dwdot[CH2]/d[H2]
    dqdci = +k_f * sc[13];
    J[el(at(56, 28, 28, 36, 36))] -= dqdci;     // dwdot[H]/d[H]
    J[el(at(66, 298, 298, 271, 271))] += dqdci; // dwdot[CH3]/d[H]
    J[el(at(67, 325, 325, 293, 293))] -= dqdci; // dwdot[CH2]/d[H]
    dqdci = 5 * dcdc_fac;
    J[el(at(137, 31, 31, 39, 39))] -= dqdci;     // dwdot[H]/d[H2O]
    J[el(at(147, 301, 301, 274, 274))] += dqdci; // dwdot[CH3]/d[H2O]
    J[el(at(148, 328, 328, 296, 296))] -= dqdci; // dwdot[CH2]/d[H2O]
    dqdci = 0.5 * dcdc_fac;
    J[el(at(245, 35, 35, 43, 43))] -= dqdci;     // dwdot[H]/d[CO]
    J[el(at(255, 305, 305, 278, 278))] += dqdci; // dwdot[CH3]/d[CO]
    J[el(at(256, 332, 332, 300, 300))] -= dqdci; // dwdot[CH2]/d[CO]
    dqdci = dcdc_fac;
    J[el(at(272, 36, 36, 44, 44))] -= dqdci;     // dwdot[H]/d[CO2]
    J[el(at(282, 306, 306, 279, 279))] += dqdci; // dwdot[CH3]/d[CO2]
    J[el(at(283, 333, 333, 301, 301))] -= dqdci; // dwdot[CH2]/d[CO2]
    dqdci = dcdc_fac;
    J[el(at(299, 37, 37, 45, 45))] -= dqdci;     // dwdot[H]/d[CH4]
    J[el(at(309, 307, 307, 280, 280))] += dqdci; // dwdot[CH3]/d[CH4]
    J[el(at(310, 334, 334, 302, 302))] -= dqdci; // dwdot[CH2]/d[CH4]
    dqdci = -k_r;
    J[el(at(326, 38, 38, 46, 46))] -= dqdci;     // dwdot[H]/d[CH3]
    J[el(at(336, 308, 308, 281, 281))] += dqdci; // dwdot[CH3]/d[CH3]
    J[el(at(337, 335, 335, 303, 303))] -= dqdci; // dwdot[CH2]/d[CH3]
    dqdci = +k_f * sc[2];
    J[el(at(353, 39, 39, 32, 32))] -= dqdci;     // dwdot[H]/d[CH2]
    J[el(at(363, 309, 309, 267, 267))] += dqdci; // dwdot[CH3]/d[CH2]
    J[el(at(364, 336, 336, 289, 289))] -= dqdci; // dwdot[CH2]/d[CH2]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * dcdc_fac;
        jac_u[el(2)] -= dqdci;
        jac_u[el(12)] += dqdci;
        jac_u[el(13)] -= dqdci;
      }
    }
  } else {
    dqdc[0] = dcdc_fac;
    dqdc[1] = 2 * dcdc_fac;
    dqdc[2] = dcdc_fac + k_f * sc[13];
    dqdc[3] = dcdc_fac;
    dqdc[4] = dcdc_fac;
    dqdc[5] = 6 * dcdc_fac;
    dqdc[6] = dcdc_fac;
    dqdc[7] = dcdc_fac;
    dqdc[8] = dcdc_fac;
    dqdc[9] = 1.5 * dcdc_fac;
    dqdc[10] = 2 * dcdc_fac;
    dqdc[11] = 2 * dcdc_fac;
    dqdc[12] = dcdc_fac - k_r;
    dqdc[13] = dcdc_fac + k_f * sc[2];
    dqdc[14] = dcdc_fac;
    dqdc[15] = dcdc_fac;
    dqdc[16] = dcdc_fac;
    dqdc[17] = dcdc_fac;
    dqdc[18] = dcdc_fac;
    dqdc[19] = dcdc_fac;
    dqdc[20] = dcdc_fac;
    dqdc[21] = dcdc_fac;
    dqdc[22] = dcdc_fac;
    dqdc[23] = dcdc_fac;
    dqdc[24] = dcdc_fac;
    dqdc[25] = dcdc_fac;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 2, 26 + k, 26 + k, 0, 0))] -= dqdc[k];
      J[el(at(27 * k + 12, 296 + k, 296 + k, 0, 0))] += dqdc[k];
      J[el(at(27 * k + 13, 323 + k, 323 + k, 0, 0))] -= dqdc[k];
    }
  }
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;     // dwdot[H]/dT
  J[el(at(714, 322, 291, 286, 297))] += dqdT; // dwdot[CH3]/dT
  J[el(at(715, 349, 308, 308, 321))] -= dqdT; // dwdot[CH2]/dT

  // reaction 66: CH3OH (+M) <=> CH3 + OH (+M)
  // a third-body and pressure-fall-off reaction
  // 3-body correction factor
  alpha = tb1;
  // forward
  phi_f = sc[17];
  k_f = 2.084e+18 * exp(-0.615 * logT - (46568.2375616959) * invT);
  dlnkfdT = -0.615 * invT + (46568.2375616959) * invT2;
  // pressure-fall-off
  lnPr =
    lntb1 + (43.420292751103915) + (-6.38) * logT - (2743.3516088218676) * invT;
  Pr = exp(lnPr);
  fPr = Pr / (1.0 + Pr);
  dlnk0dT = -6.995 * invT + (49311.5891705178) * invT2;
  dlnPrdT = dlnk0dT - dlnkfdT;
  dlnfPrdT = dlnPrdT / (1.0 + Pr);
  // Troe form
  Fcent1 = (1. + 0.4748) * exp(-T / 35580.0);
  Fcent2 = -0.4748 * exp(-T / 1116.0);
  Fcent3 = exp(-9023.0 * invT);
  Fcent = Fcent1 + Fcent2 + Fcent3;
  lnFcent = log(Fcent);
  troe_c = -0.9210340371976184 - .67 * lnFcent;
  troe_n = 1.7269388197455344 - 1.27 * lnFcent;
  troePr_den = 1.0 / (troe_n - .14 * (troe_c + lnPr));
  troePr = (troe_c + lnPr) * troePr_den;
  troe = 1.0 / (1.0 + troePr * troePr);
  F = exp(lnFcent * troe);
  dlnFcentdT = 1.0 / Fcent *
               (-Fcent1 / 35580.0 - Fcent2 / 1116.0 + Fcent3 * 9023.0 * invT2);
  dlnFdcn_fac = 2.0 * lnFcent * troe * troe * troePr * troePr_den;
  dlnFdc = -troe_n * dlnFdcn_fac * troePr_den;
  dlnFdn = dlnFdcn_fac * troePr;
  dlnFdlnPr = dlnFdc;
  dlnFdT =
    dlnFcentdT * (troe - 0.67 * dlnFdc - 1.27 * dlnFdn) + dlnFdlnPr * dlnPrdT;
  // reverse
  phi_r = sc[6] * sc[12];
  Kc = refC * (kc_fast ? (ge[6] * ge[12] * inv_ge[17])
                       : exp(-g_RT[6] - g_RT[12] + g_RT[17]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[17]) + (h_RT[6] + h_RT[12]) - 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q_nocor = k_f * phi_f - k_r * phi_r;
  Corr = fPr * F;
  q = Corr * q_nocor;
  dlnCorrdT = dlnfPrdT + dlnFdT;
  dqdT = Corr * (dlnkfdT * k_f * phi_f - dkrdT * phi_r) + dlnCorrdT * q;
  // update wdot
  wdot[6] += q;  // OH
  wdot[12] += q; // CH3
  wdot[17] -= q; // CH3OH
  // for convenience
  k_f *= Corr;
  k_r *= Corr;
  dcdc_fac = q / alpha * (1.0 / (Pr + 1.0) + dlnFdlnPr);
  if constexpr (Precond) {
    dqdci = -k_r * sc[12];
    J[el(at(168, 137, 137, 146, 146))] += dqdci; // dwdot[OH]/d[OH]
    J[el(at(174, 271, 271, 286, 286))] += dqdci; // dwdot[CH3]/d[OH]
    J[el(at(179, 359, 359, 392, 392))] -= dqdci; // dwdot[CH3OH]/d[OH]
    dqdci = -k_r * sc[6];
    J[el(at(330, 143, 143, 150, 150))] += dqdci; // dwdot[OH]/d[CH3]
    J[el(at(336, 277, 277, 290, 290))] += dqdci; // dwdot[CH3]/d[CH3]
    J[el(at(341, 363, 363, 396, 396))] -= dqdci; // dwdot[CH3OH]/d[CH3]
    dqdci = +k_f;
    J[el(at(465, 148, 148, 138, 138))] += dqdci; // dwdot[OH]/d[CH3OH]
    J[el(at(471, 282, 282, 278, 278))] += dqdci; // dwdot[CH3]/d[CH3OH]
    J[el(at(476, 365, 365, 384, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  } else if (consP == 1 || Layout == 2) {
    dqdci = -k_r * sc[12];
    J[el(at(168, 140, 140, 140, 140))] += dqdci; // dwdot[OH]/d[OH]
    J[el(at(174, 302, 302, 275, 275))] += dqdci; // dwdot[CH3]/d[OH]
    J[el(at(179, 410, 410, 375, 375))] -= dqdci; // dwdot[CH3OH]/d[OH]
    dqdci = -k_r * sc[6];
    J[el(at(330, 146, 146, 146, 146))] += dqdci; // dwdot[OH]/d[CH3]
    J[el(at(336, 308, 308, 281, 281))] += dqdci; // dwdot[CH3]/d[CH3]
    J[el(at(341, 416, 416, 381, 381))] -= dqdci; // dwdot[CH3OH]/d[CH3]
    dqdci = +k_f;
    J[el(at(465, 151, 151, 147, 147))] += dqdci; // dwdot[OH]/d[CH3OH]
    J[el(at(471, 313, 313, 282, 282))] += dqdci; // dwdot[CH3]/d[CH3OH]
    J[el(at(476, 421, 421, 382, 382))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * dcdc_fac;
        jac_u[el(6)] += dqdci;
        jac_u[el(12)] += dqdci;
        jac_u[el(17)] -= dqdci;
      }
    }
  } else {
    dqdc[0] = dcdc_fac;
    dqdc[1] = dcdc_fac;
    dqdc[2] = dcdc_fac;
    dqdc[3] = dcdc_fac;
    dqdc[4] = dcdc_fac;
    dqdc[5] = dcdc_fac;
    dqdc[6] = dcdc_fac - k_r * sc[12];
    dqdc[7] = dcdc_fac;
    dqdc[8] = dcdc_fac;
    dqdc[9] = dcdc_fac;
    dqdc[10] = dcdc_fac;
    dqdc[11] = dcdc_fac;
    dqdc[12] = dcdc_fac - k_r * sc[6];
    dqdc[13] = dcdc_fac;
    dqdc[14] = dcdc_fac;
    dqdc[15] = dcdc_fac;
    dqdc[16] = dcdc_fac;
    dqdc[17] = dcdc_fac + k_f;
    dqdc[18] = dcdc_fac;
    dqdc[19] = dcdc_fac;
    dqdc[20] = dcdc_fac;
    dqdc[21] = dcdc_fac;
    dqdc[22] = dcdc_fac;
    dqdc[23] = dcdc_fac;
    dqdc[24] = dcdc_fac;
    dqdc[25] = dcdc_fac;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 6, 134 + k, 134 + k, 0, 0))] += dqdc[k];
      J[el(at(27 * k + 12, 296 + k, 296 + k, 0, 0))] += dqdc[k];
      J[el(at(27 * k + 17, 404 + k, 404 + k, 0, 0))] -= dqdc[k];
    }
  }
  J[el(at(708, 160, 157, 151, 157))] += dqdT; // dwdot[OH]/dT
  J[el(at(714, 322, 291, 286, 297))] += dqdT; // dwdot[CH3]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT; // dwdot[CH3OH]/dT

  // reaction 67: CH3OH (+M) <=> CH2(S) + H2O (+M)
  // a third-body and pressure-fall-off reaction
  // 3-body correction factor
  alpha = tb1;
  // forward
  phi_f = sc[17];
  k_f = 3.121e+18 * exp(-1.017 * logT - (46151.2698562388) * invT);
  dlnkfdT = -1.017 * invT + (46151.2698562388) * invT2;
  // pressure-fall-off
  lnPr = lntb1 + (52.17897811984623) + (-7.210000000000001) * logT -
         (3877.3568275613434) * invT;
  Pr = exp(lnPr);
  fPr = Pr / (1.0 + Pr);
  dlnk0dT = -8.227 * invT + (50028.6266838002) * invT2;
  dlnPrdT = dlnk0dT - dlnkfdT;
  dlnfPrdT = dlnPrdT / (1.0 + Pr);
  // Troe form
  Fcent1 = (1. - 2.545) * exp(-T / 3290.0);
  Fcent2 = 2.545 * exp(-T / 47320.0);
  Fcent3 = exp(-47110.0 * invT);
  Fcent = Fcent1 + Fcent2 + Fcent3;
  lnFcent = log(Fcent);
  troe_c = -0.9210340371976184 - .67 * lnFcent;
  troe_n = 1.7269388197455344 - 1.27 * lnFcent;
  troePr_den = 1.0 / (troe_n - .14 * (troe_c + lnPr));
  troePr = (troe_c + lnPr) * troePr_den;
  troe = 1.0 / (1.0 + troePr * troePr);
  F = exp(lnFcent * troe);
  dlnFcentdT = 1.0 / Fcent *
               (-Fcent1 / 3290.0 - Fcent2 / 47320.0 + Fcent3 * 47110.0 * invT2);
  dlnFdcn_fac = 2.0 * lnFcent * troe * troe * troePr * troePr_den;
  dlnFdc = -troe_n * dlnFdcn_fac * troePr_den;
  dlnFdn = dlnFdcn_fac * troePr;
  dlnFdlnPr = dlnFdc;
  dlnFdT =
    dlnFcentdT * (troe - 0.67 * dlnFdc - 1.27 * dlnFdn) + dlnFdlnPr * dlnPrdT;
  // reverse
  phi_r = sc[5] * sc[14];
  Kc = refC * (kc_fast ? (inv_ge[17] * ge[5] * ge[14])
                       : exp(-g_RT[5] - g_RT[14] + g_RT[17]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[17]) + (h_RT[5] + h_RT[14]) - 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q_nocor = k_f * phi_f - k_r * phi_r;
  Corr = fPr * F;
  q = Corr * q_nocor;
  dlnCorrdT = dlnfPrdT + dlnFdT;
  dqdT = Corr * (dlnkfdT * k_f * phi_f - dkrdT * phi_r) + dlnCorrdT * q;
  // update wdot
  wdot[5] += q;  // H2O
  wdot[14] += q; // CH2(S)
  wdot[17] -= q; // CH3OH
  // for convenience
  k_f *= Corr;
  k_r *= Corr;
  dcdc_fac = q / alpha * (1.0 / (Pr + 1.0) + dlnFdlnPr);
  if constexpr (Precond) {
    dqdci = -k_r * sc[14];
    J[el(at(140, 109, 109, 118, 118))] += dqdci; // dwdot[H2O]/d[H2O]
    J[el(at(149, 314, 314, 333, 333))] += dqdci; // dwdot[CH2(S)]/d[H2O]
    J[el(at(152, 358, 358, 391, 391))] -= dqdci; // dwdot[CH3OH]/d[H2O]
    dqdci = -k_r * sc[5];
    J[el(at(383, 118, 118, 125, 125))] += dqdci; // dwdot[H2O]/d[CH2(S)]
    J[el(at(392, 321, 321, 340, 340))] += dqdci; // dwdot[CH2(S)]/d[CH2(S)]
    J[el(at(395, 364, 364, 398, 398))] -= dqdci; // dwdot[CH3OH]/d[CH2(S)]
    dqdci = +k_f;
    J[el(at(464, 121, 121, 111, 111))] += dqdci; // dwdot[H2O]/d[CH3OH]
    J[el(at(473, 323, 323, 326, 326))] += dqdci; // dwdot[CH2(S)]/d[CH3OH]
    J[el(at(476, 365, 365, 384, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  } else if (consP == 1 || Layout == 2) {
    dqdci = -k_r * sc[14];
    J[el(at(140, 112, 112, 114, 114))] += dqdci; // dwdot[H2O]/d[H2O]
    J[el(at(149, 355, 355, 318, 318))] += dqdci; // dwdot[CH2(S)]/d[H2O]
    J[el(at(152, 409, 409, 374, 374))] -= dqdci; // dwdot[CH3OH]/d[H2O]
    dqdci = -k_r * sc[5];
    J[el(at(383, 121, 121, 108, 108))] += dqdci; // dwdot[H2O]/d[CH2(S)]
    J[el(at(392, 364, 364, 312, 312))] += dqdci; // dwdot[CH2(S)]/d[CH2(S)]
    J[el(at(395, 418, 418, 368, 368))] -= dqdci; // dwdot[CH3OH]/d[CH2(S)]
    dqdci = +k_f;
    J[el(at(464, 124, 124, 122, 122))] += dqdci; // dwdot[H2O]/d[CH3OH]
    J[el(at(473, 367, 367, 326, 326))] += dqdci; // dwdot[CH2(S)]/d[CH3OH]
    J[el(at(476, 421, 421, 382, 382))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * dcdc_fac;
        jac_u[el(5)] += dqdci;
        jac_u[el(14)] += dqdci;
        jac_u[el(17)] -= dqdci;
      }
    }
  } else {
    dqdc[0] = dcdc_fac;
    dqdc[1] = dcdc_fac;
    dqdc[2] = dcdc_fac;
    dqdc[3] = dcdc_fac;
    dqdc[4] = dcdc_fac;
    dqdc[5] = dcdc_fac - k_r * sc[14];
    dqdc[6] = dcdc_fac;
    dqdc[7] = dcdc_fac;
    dqdc[8] = dcdc_fac;
    dqdc[9] = dcdc_fac;
    dqdc[10] = dcdc_fac;
    dqdc[11] = dcdc_fac;
    dqdc[12] = dcdc_fac;
    dqdc[13] = dcdc_fac;
    dqdc[14] = dcdc_fac - k_r * sc[5];
    dqdc[15] = dcdc_fac;
    dqdc[16] = dcdc_fac;
    dqdc[17] = dcdc_fac + k_f;
    dqdc[18] = dcdc_fac;
    dqdc[19] = dcdc_fac;
    dqdc[20] = dcdc_fac;
    dqdc[21] = dcdc_fac;
    dqdc[22] = dcdc_fac;
    dqdc[23] = dcdc_fac;
    dqdc[24] = dcdc_fac;
    dqdc[25] = dcdc_fac;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 5, 107 + k, 107 + k, 0, 0))] += dqdc[k];
      J[el(at(27 * k + 14, 350 + k, 350 + k, 0, 0))] += dqdc[k];
      J[el(at(27 * k + 17, 404 + k, 404 + k, 0, 0))] -= dqdc[k];
    }
  }
  J[el(at(707, 133, 130, 126, 130))] += dqdT; // dwdot[H2O]/dT
  J[el(at(716, 376, 326, 330, 345))] += dqdT; // dwdot[CH2(S)]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT; // dwdot[CH3OH]/dT

  // reaction 106: CH2O + H (+M) <=> CH2OH (+M)
  // a third-body and pressure-fall-off reaction
  // 3-body correction factor
  alpha = tb0;
  // forward
  phi_f = sc[2] * sc[20];
  k_f = 540000.0 * exp(0.454 * logT - (1811.59032059556) * invT);
  dlnkfdT = 0.454 * invT + (1811.59032059556) * invT2;
  // pressure-fall-off
  lnPr = lntb0 + (33.091394341810954) + (-5.274) * logT -
         (1474.4332331513838) * invT;
  Pr = exp(lnPr);
  fPr = Pr / (1.0 + Pr);
  dlnk0dT = -4.82 * invT + (3286.02355374694) * invT2;
  dlnPrdT = dlnk0dT - dlnkfdT;
  dlnfPrdT = dlnPrdT / (1.0 + Pr);
  // Troe form
  Fcent1 = (1. - 0.7187) * exp(-T / 103.0);
  Fcent2 = 0.7187 * exp(-T / 1291.0);
  Fcent3 = exp(-4160.0 * invT);
  Fcent = Fcent1 + Fcent2 + Fcent3;
  lnFcent = log(Fcent);
  troe_c = -0.9210340371976184 - .67 * lnFcent;
  troe_n = 1.7269388197455344 - 1.27 * lnFcent;
  troePr_den = 1.0 / (troe_n - .14 * (troe_c + lnPr));
  troePr = (troe_c + lnPr) * troePr_den;
  troe = 1.0 / (1.0 + troePr * troePr);
  F = exp(lnFcent * troe);
  dlnFcentdT =
    1.0 / Fcent * (-Fcent1 / 103.0 - Fcent2 / 1291.0 + Fcent3 * 4160.0 * invT2);
  dlnFdcn_fac = 2.0 * lnFcent * troe * troe * troePr * troePr_den;
  dlnFdc = -troe_n * dlnFdcn_fac * troePr_den;
  dlnFdn = dlnFdcn_fac * troePr;
  dlnFdlnPr = dlnFdc;
  dlnFdT =
    dlnFcentdT * (troe - 0.67 * dlnFdc - 1.27 * dlnFdn) + dlnFdlnPr * dlnPrdT;
  // reverse
  phi_r = sc[19];
  Kc = refCinv * (kc_fast ? (ge[19] * inv_ge[20] * inv_ge[2])
                          : exp(g_RT[2] - g_RT[19] + g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[20]) + (h_RT[19]) + 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q_nocor = k_f * phi_f - k_r * phi_r;
  Corr = fPr * F;
  q = Corr * q_nocor;
  dlnCorrdT = dlnfPrdT + dlnFdT;
  dqdT = Corr * (dlnkfdT * k_f * phi_f - dkrdT * phi_r) + dlnCorrdT * q;
  // update wdot
  wdot[2] -= q;  // H
  wdot[19] += q; // CH2OH
  wdot[20] -= q; // CH2O
  // for convenience
  k_f *= Corr;
  k_r *= Corr;
  dcdc_fac = q / alpha * (1.0 / (Pr + 1.0) + dlnFdlnPr);
  if constexpr (Precond) {
    dqdci = +k_f * sc[20];
    J[el(at(56, 28, 28, 37, 37))] -= dqdci;     // dwdot[H]/d[H]
    J[el(at(73, 399, 399, 437, 437))] += dqdci; // dwdot[CH2OH]/d[H]
    J[el(at(74, 414, 414, 460, 460))] -= dqdci; // dwdot[CH2O]/d[H]
    dqdci = -k_r;
    J[el(at(515, 45, 45, 32, 32))] -= dqdci;     // dwdot[H]/d[CH2OH]
    J[el(at(532, 409, 409, 432, 432))] += dqdci; // dwdot[CH2OH]/d[CH2OH]
    J[el(at(533, 430, 430, 455, 455))] -= dqdci; // dwdot[CH2O]/d[CH2OH]
    dqdci = +k_f * sc[2];
    J[el(at(542, 46, 46, 35, 35))] -= dqdci;     // dwdot[H]/d[CH2O]
    J[el(at(559, 410, 410, 435, 435))] += dqdci; // dwdot[CH2OH]/d[CH2O]
    J[el(at(560, 431, 431, 458, 458))] -= dqdci; // dwdot[CH2O]/d[CH2O]
  } else if (consP == 1 || Layout == 2) {
    dqdci = dcdc_fac;
    J[el(at(29, 27, 27, 35, 35))] -= dqdci;     // dwdot[H]/d[H2]
    J[el(at(46, 459, 459, 412, 412))] += dqdci; // dwdot[CH2OH]/d[H2]
    J[el(at(47, 486, 486, 433, 433))] -= dqdci; // dwdot[CH2O]/d[H2]
    dqdci = +k_f * sc[20];
    J[el(at(56, 28, 28, 36, 36))] -= dqdci;     // dwdot[H]/d[H]
    J[el(at(73, 460, 460, 413, 413))] += dqdci; // dwdot[CH2OH]/d[H]
    J[el(at(74, 487, 487, 434, 434))] -= dqdci; // dwdot[CH2O]/d[H]
    dqdci = 5 * dcdc_fac;
    J[el(at(137, 31, 31, 39, 39))] -= dqdci;     // dwdot[H]/d[H2O]
    J[el(at(154, 463, 463, 416, 416))] += dqdci; // dwdot[CH2OH]/d[H2O]
    J[el(at(155, 490, 490, 437, 437))] -= dqdci; // dwdot[CH2O]/d[H2O]
    dqdci = 0.5 * dcdc_fac;
    J[el(at(245, 35, 35, 43, 43))] -= dqdci;     // dwdot[H]/d[CO]
    J[el(at(262, 467, 467, 420, 420))] += dqdci; // dwdot[CH2OH]/d[CO]
    J[el(at(263, 494, 494, 441, 441))] -= dqdci; // dwdot[CH2O]/d[CO]
    dqdci = dcdc_fac;
    J[el(at(272, 36, 36, 44, 44))] -= dqdci;     // dwdot[H]/d[CO2]
    J[el(at(289, 468, 468, 421, 421))] += dqdci; // dwdot[CH2OH]/d[CO2]
    J[el(at(290, 495, 495, 442, 442))] -= dqdci; // dwdot[CH2O]/d[CO2]
    dqdci = dcdc_fac;
    J[el(at(299, 37, 37, 45, 45))] -= dqdci;     // dwdot[H]/d[CH4]
    J[el(at(316, 469, 469, 422, 422))] += dqdci; // dwdot[CH2OH]/d[CH4]
    J[el(at(317, 496, 496, 443, 443))] -= dqdci; // dwdot[CH2O]/d[CH4]
    dqdci = -k_r;
    J[el(at(515, 45, 45, 48, 48))] -= dqdci;     // dwdot[H]/d[CH2OH]
    J[el(at(532, 477, 477, 425, 425))] += dqdci; // dwdot[CH2OH]/d[CH2OH]
    J[el(at(533, 504, 504, 446, 446))] -= dqdci; // dwdot[CH2O]/d[CH2OH]
    dqdci = +k_f * sc[2];
    J[el(at(542, 46, 46, 49, 49))] -= dqdci;     // dwdot[H]/d[CH2O]
    J[el(at(559, 478, 478, 426, 426))] += dqdci; // dwdot[CH2OH]/d[CH2O]
    J[el(at(560, 505, 505, 447, 447))] -= dqdci; // dwdot[CH2O]/d[CH2O]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * dcdc_fac;
        jac_u[el(2)] -= dqdci;
        jac_u[el(19)] += dqdci;
        jac_u[el(20)] -= dqdci;
      }
    }
  } else {
    dqdc[0] = dcdc_fac;
    dqdc[1] = 2 * dcdc_fac;
    dqdc[2] = dcdc_fac + k_f * sc[20];
    dqdc[3] = dcdc_fac;
    dqdc[4] = dcdc_fac;
    dqdc[5] = 6 * dcdc_fac;
    dqdc[6] = dcdc_fac;
    dqdc[7] = dcdc_fac;
    dqdc[8] = dcdc_fac;
    dqdc[9] = 1.5 * dcdc_fac;
    dqdc[10] = 2 * dcdc_fac;
    dqdc[11] = 2 * dcdc_fac;
    dqdc[12] = dcdc_fac;
    dqdc[13] = dcdc_fac;
    dqdc[14] = dcdc_fac;
    dqdc[15] = dcdc_fac;
    dqdc[16] = dcdc_fac;
    dqdc[17] = dcdc_fac;
    dqdc[18] = dcdc_fac;
    dqdc[19] = dcdc_fac - k_r;
    dqdc[20] = dcdc_fac + k_f * sc[2];
    dqdc[21] = dcdc_fac;
    dqdc[22] = dcdc_fac;
    dqdc[23] = dcdc_fac;
    dqdc[24] = dcdc_fac;
    dqdc[25] = dcdc_fac;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 2, 26 + k, 26 + k, 0, 0))] -= dqdc[k];
      J[el(at(27 * k + 19, 458 + k, 458 + k, 0, 0))] += dqdc[k];
      J[el(at(27 * k + 20, 485 + k, 485 + k, 0, 0))] -= dqdc[k];
    }
  }
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;     // dwdot[H]/dT
  J[el(at(721, 484, 412, 428, 452))] += dqdT; // dwdot[CH2OH]/dT
  J[el(at(722, 511, 433, 449, 475))] -= dqdT; // dwdot[CH2O]/dT

  // reaction 107: CH3O (+M) <=> CH2O + H (+M)
  // a third-body and pressure-fall-off reaction
  // 3-body correction factor
  alpha = tb0;
  // forward
  phi_f = sc[18];
  k_f = 68000000000000.0 * exp(-(13169.2551916627) * invT);
  dlnkfdT = (13169.2551916627) * invT2;
  // pressure-fall-off
  lnPr =
    lntb0 + (12.524526376648708) + (-3.0) * logT - (-937.4979909082012) * invT;
  Pr = exp(lnPr);
  fPr = Pr / (1.0 + Pr);
  dlnk0dT = -3 * invT + (12231.7572007545) * invT2;
  dlnPrdT = dlnk0dT - dlnkfdT;
  dlnfPrdT = dlnPrdT / (1.0 + Pr);
  // Troe form
  Fcent1 = (1. - 0.9) * exp(-T / 2500.0);
  Fcent2 = 0.9 * exp(-T / 1300.0);
  Fcent3 = pele::physics::pack::splat<R>(0.);
  Fcent = Fcent1 + Fcent2 + Fcent3;
  lnFcent = log(Fcent);
  troe_c = -0.9210340371976184 - .67 * lnFcent;
  troe_n = 1.7269388197455344 - 1.27 * lnFcent;
  troePr_den = 1.0 / (troe_n - .14 * (troe_c + lnPr));
  troePr = (troe_c + lnPr) * troePr_den;
  troe = 1.0 / (1.0 + troePr * troePr);
  F = exp(lnFcent * troe);
  dlnFcentdT =
    1.0 / Fcent * (-Fcent1 / 2500.0 - Fcent2 / 1300.0 + Fcent3 * 1e+99 * invT2);
  dlnFdcn_fac = 2.0 * lnFcent * troe * troe * troePr * troePr_den;
  dlnFdc = -troe_n * dlnFdcn_fac * troePr_den;
  dlnFdn = dlnFdcn_fac * troePr;
  dlnFdlnPr = dlnFdc;
  dlnFdT =
    dlnFcentdT * (troe - 0.67 * dlnFdc - 1.27 * dlnFdn) + dlnFdlnPr * dlnPrdT;
  // reverse
  phi_r = sc[2] * sc[20];
  Kc = refC * (kc_fast ? (inv_ge[18] * ge[20] * ge[2])
                       : exp(-g_RT[2] + g_RT[18] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[18]) + (h_RT[2] + h_RT[20]) - 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q_nocor = k_f * phi_f - k_r * phi_r;
  Corr = fPr * F;
  q = Corr * q_nocor;
  dlnCorrdT = dlnfPrdT + dlnFdT;
  dqdT = Corr * (dlnkfdT * k_f * phi_f - dkrdT * phi_r) + dlnCorrdT * q;
  // update wdot
  wdot[2] += q;  // H
  wdot[18] -= q; // CH3O
  wdot[20] += q; // CH2O
  // for convenience
  k_f *= Corr;
  k_r *= Corr;
  dcdc_fac = q / alpha * (1.0 / (Pr + 1.0) + dlnFdlnPr);
  if constexpr (Precond) {
    dqdci = -k_r * sc[20];
    J[el(at(56, 28, 28, 37, 37))] += dqdci;     // dwdot[H]/d[H]
    J[el(at(72, 373, 373, 415, 415))] -= dqdci; // dwdot[CH3O]/d[H]
    J[el(at(74, 414, 414, 460, 460))] += dqdci; // dwdot[CH2O]/d[H]
    dqdci = +k_f;
    J[el(at(488, 44, 44, 48, 48))] += dqdci;     // dwdot[H]/d[CH3O]
    J[el(at(504, 389, 389, 426, 426))] -= dqdci; // dwdot[CH3O]/d[CH3O]
    J[el(at(506, 429, 429, 471, 471))] += dqdci; // dwdot[CH2O]/d[CH3O]
    dqdci = -k_r * sc[2];
    J[el(at(542, 46, 46, 35, 35))] += dqdci;     // dwdot[H]/d[CH2O]
    J[el(at(558, 391, 391, 413, 413))] -= dqdci; // dwdot[CH3O]/d[CH2O]
    J[el(at(560, 431, 431, 458, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  } else if (consP == 1 || Layout == 2) {
    dqdci = dcdc_fac;
    J[el(at(29, 27, 27, 35, 35))] += dqdci;     // dwdot[H]/d[H2]
    J[el(at(45, 432, 432, 391, 391))] -= dqdci; // dwdot[CH3O]/d[H2]
    J[el(at(47, 486, 486, 433, 433))] += dqdci; // dwdot[CH2O]/d[H2]
    dqdci = -k_r * sc[20];
    J[el(at(56, 28, 28, 36, 36))] += dqdci;     // dwdot[H]/d[H]
    J[el(at(72, 433, 433, 392, 392))] -= dqdci; // dwdot[CH3O]/d[H]
    J[el(at(74, 487, 487, 434, 434))] += dqdci; // dwdot[CH2O]/d[H]
    dqdci = 5 * dcdc_fac;
    J[el(at(137, 31, 31, 39, 39))] += dqdci;     // dwdot[H]/d[H2O]
    J[el(at(153, 436, 436, 395, 395))] -= dqdci; // dwdot[CH3O]/d[H2O]
    J[el(at(155, 490, 490, 437, 437))] += dqdci; // dwdot[CH2O]/d[H2O]
    dqdci = 0.5 * dcdc_fac;
    J[el(at(245, 35, 35, 43, 43))] += dqdci;     // dwdot[H]/d[CO]
    J[el(at(261, 440, 440, 399, 399))] -= dqdci; // dwdot[CH3O]/d[CO]
    J[el(at(263, 494, 494, 441, 441))] += dqdci; // dwdot[CH2O]/d[CO]
    dqdci = dcdc_fac;
    J[el(at(272, 36, 36, 44, 44))] += dqdci;     // dwdot[H]/d[CO2]
    J[el(at(288, 441, 441, 400, 400))] -= dqdci; // dwdot[CH3O]/d[CO2]
    J[el(at(290, 495, 495, 442, 442))] += dqdci; // dwdot[CH2O]/d[CO2]
    dqdci = dcdc_fac;
    J[el(at(299, 37, 37, 45, 45))] += dqdci;     // dwdot[H]/d[CH4]
    J[el(at(315, 442, 442, 401, 401))] -= dqdci; // dwdot[CH3O]/d[CH4]
    J[el(at(317, 496, 496, 443, 443))] += dqdci; // dwdot[CH2O]/d[CH4]
    dqdci = +k_f;
    J[el(at(488, 44, 44, 34, 34))] += dqdci;     // dwdot[H]/d[CH3O]
    J[el(at(504, 449, 449, 390, 390))] -= dqdci; // dwdot[CH3O]/d[CH3O]
    J[el(at(506, 503, 503, 432, 432))] += dqdci; // dwdot[CH2O]/d[CH3O]
    dqdci = -k_r * sc[2];
    J[el(at(542, 46, 46, 49, 49))] += dqdci;     // dwdot[H]/d[CH2O]
    J[el(at(558, 451, 451, 405, 405))] -= dqdci; // dwdot[CH3O]/d[CH2O]
    J[el(at(560, 505, 505, 447, 447))] += dqdci; // dwdot[CH2O]/d[CH2O]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * dcdc_fac;
        jac_u[el(2)] += dqdci;
        jac_u[el(18)] -= dqdci;
        jac_u[el(20)] += dqdci;
      }
    }
  } else {
    dqdc[0] = dcdc_fac;
    dqdc[1] = 2 * dcdc_fac;
    dqdc[2] = dcdc_fac - k_r * sc[20];
    dqdc[3] = dcdc_fac;
    dqdc[4] = dcdc_fac;
    dqdc[5] = 6 * dcdc_fac;
    dqdc[6] = dcdc_fac;
    dqdc[7] = dcdc_fac;
    dqdc[8] = dcdc_fac;
    dqdc[9] = 1.5 * dcdc_fac;
    dqdc[10] = 2 * dcdc_fac;
    dqdc[11] = 2 * dcdc_fac;
    dqdc[12] = dcdc_fac;
    dqdc[13] = dcdc_fac;
    dqdc[14] = dcdc_fac;
    dqdc[15] = dcdc_fac;
    dqdc[16] = dcdc_fac;
    dqdc[17] = dcdc_fac;
    dqdc[18] = dcdc_fac + k_f;
    dqdc[19] = dcdc_fac;
    dqdc[20] = dcdc_fac - k_r * sc[2];
    dqdc[21] = dcdc_fac;
    dqdc[22] = dcdc_fac;
    dqdc[23] = dcdc_fac;
    dqdc[24] = dcdc_fac;
    dqdc[25] = dcdc_fac;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 2, 26 + k, 26 + k, 0, 0))] += dqdc[k];
      J[el(at(27 * k + 18, 431 + k, 431 + k, 0, 0))] -= dqdc[k];
      J[el(at(27 * k + 20, 485 + k, 485 + k, 0, 0))] += dqdc[k];
    }
  }
  J[el(at(704, 52, 52, 51, 52))] += dqdT;     // dwdot[H]/dT
  J[el(at(720, 457, 397, 407, 430))] -= dqdT; // dwdot[CH3O]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT; // dwdot[CH2O]/dT

  // reaction 20: CO + O (+M) <=> CO2 (+M)
  // a third-body and pressure-fall-off reaction
  // 3-body correction factor
  alpha = mixture + sc[1] + (11) * sc[5] + (0.75) * sc[9] + (2.6) * sc[10];
  // forward
  phi_f = sc[4] * sc[9];
  k_f = 13620.0 * exp(-(1199.67536786106) * invT);
  dlnkfdT = (1199.67536786106) * invT2;
  // pressure-fall-off
  k_0 = 1170000000000.0 * exp(-2.79 * logT - (2108.99306489333) * invT);
  Pr = alpha / k_f * k_0;
  fPr = Pr / (1.0 + Pr);
  dlnk0dT = -2.79 * invT + (2108.99306489333) * invT2;
  dlnPrdT = dlnk0dT - dlnkfdT;
  dlnfPrdT = dlnPrdT / (1.0 + Pr);
  // Lindemann form
  F = pele::physics::pack::splat<R>(1.0);
  dlnFdlnPr = pele::physics::pack::splat<R>(0.0);
  dlnFdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[10];
  Kc = refCinv * (kc_fast ? (inv_ge[9] * inv_ge[4] * ge[10])
                          : exp(g_RT[4] + g_RT[9] - g_RT[10]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[9]) + (h_RT[10]) + 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q_nocor = k_f * phi_f - k_r * phi_r;
  Corr = fPr * F;
  q = Corr * q_nocor;
  dlnCorrdT = dlnfPrdT + dlnFdT;
  dqdT = Corr * (dlnkfdT * k_f * phi_f - dkrdT * phi_r) + dlnCorrdT * q;
  // update wdot
  wdot[4] -= q;  // O
  wdot[9] -= q;  // CO
  wdot[10] += q; // CO2
  // for convenience
  k_f *= Corr;
  k_r *= Corr;
  dcdc_fac = q / alpha * (1.0 / (Pr + 1.0) + dlnFdlnPr);
  if constexpr (Precond) {
    dqdci = +k_f * sc[9];
    J[el(at(112, 81, 81, 90, 90))] -= dqdci;     // dwdot[O]/d[O]
    J[el(at(117, 208, 208, 220, 220))] -= dqdci; // dwdot[CO]/d[O]
    J[el(at(118, 233, 233, 239, 239))] += dqdci; // dwdot[CO2]/d[O]
    dqdci = +k_f * sc[4];
    J[el(at(247, 86, 86, 95, 95))] -= dqdci;     // dwdot[O]/d[CO]
    J[el(at(252, 213, 213, 225, 225))] -= dqdci; // dwdot[CO]/d[CO]
    J[el(at(253, 236, 236, 242, 242))] += dqdci; // dwdot[CO2]/d[CO]
    dqdci = -k_r;
    J[el(at(274, 87, 87, 81, 81))] -= dqdci;     // dwdot[O]/d[CO2]
    J[el(at(279, 214, 214, 211, 211))] -= dqdci; // dwdot[CO]/d[CO2]
    J[el(at(280, 237, 237, 234, 234))] += dqdci; // dwdot[CO2]/d[CO2]
  } else if (consP == 1 || Layout == 2) {
    dqdci = dcdc_fac;
    J[el(at(31, 81, 81, 85, 85))] -= dqdci;     // dwdot[O]/d[H2]
    J[el(at(36, 216, 216, 207, 207))] -= dqdci; // dwdot[CO]/d[H2]
    J[el(at(37, 243, 243, 228, 228))] += dqdci; // dwdot[CO2]/d[H2]
    dqdci = +k_f * sc[9];
    J[el(at(112, 84, 84, 88, 88))] -= dqdci;     // dwdot[O]/d[O]
    J[el(at(117, 219, 219, 210, 210))] -= dqdci; // dwdot[CO]/d[O]
    J[el(at(118, 246, 246, 231, 231))] += dqdci; // dwdot[CO2]/d[O]
    dqdci = 11 * dcdc_fac;
    J[el(at(139, 85, 85, 89, 89))] -= dqdci;     // dwdot[O]/d[H2O]
    J[el(at(144, 220, 220, 211, 211))] -= dqdci; // dwdot[CO]/d[H2O]
    J[el(at(145, 247, 247, 232, 232))] += dqdci; // dwdot[CO2]/d[H2O]
    dqdci = 0.75 * dcdc_fac + k_f * sc[4];
    J[el(at(247, 89, 89, 93, 93))] -= dqdci;     // dwdot[O]/d[CO]
    J[el(at(252, 224, 224, 215, 215))] -= dqdci; // dwdot[CO]/d[CO]
    J[el(at(253, 251, 251, 236, 236))] += dqdci; // dwdot[CO2]/d[CO]
    dqdci = 2.6 * dcdc_fac - k_r;
    J[el(at(274, 90, 90, 94, 94))] -= dqdci;     // dwdot[O]/d[CO2]
    J[el(at(279, 225, 225, 216, 216))] -= dqdci; // dwdot[CO]/d[CO2]
    J[el(at(280, 252, 252, 237, 237))] += dqdci; // dwdot[CO2]/d[CO2]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * dcdc_fac;
        jac_u[el(4)] -= dqdci;
        jac_u[el(9)] -= dqdci;
        jac_u[el(10)] += dqdci;
      }
    }
  } else {
    dqdc[0] = dcdc_fac;
    dqdc[1] = 2 * dcdc_fac;
    dqdc[2] = dcdc_fac;
    dqdc[3] = dcdc_fac;
    dqdc[4] = dcdc_fac + k_f * sc[9];
    dqdc[5] = 12 * dcdc_fac;
    dqdc[6] = dcdc_fac;
    dqdc[7] = dcdc_fac;
    dqdc[8] = dcdc_fac;
    dqdc[9] = 1.75 * dcdc_fac + k_f * sc[4];
    dqdc[10] = 3.6 * dcdc_fac - k_r;
    dqdc[11] = dcdc_fac;
    dqdc[12] = dcdc_fac;
    dqdc[13] = dcdc_fac;
    dqdc[14] = dcdc_fac;
    dqdc[15] = dcdc_fac;
    dqdc[16] = dcdc_fac;
    dqdc[17] = dcdc_fac;
    dqdc[18] = dcdc_fac;
    dqdc[19] = dcdc_fac;
    dqdc[20] = dcdc_fac;
    dqdc[21] = dcdc_fac;
    dqdc[22] = dcdc_fac;
    dqdc[23] = dcdc_fac;
    dqdc[24] = dcdc_fac;
    dqdc[25] = dcdc_fac;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 4, 80 + k, 80 + k, 0, 0))] -= dqdc[k];
      J[el(at(27 * k + 9, 215 + k, 215 + k, 0, 0))] -= dqdc[k];
      J[el(at(27 * k + 10, 242 + k, 242 + k, 0, 0))] += dqdc[k];
    }
  }
  J[el(at(706, 106, 103, 101, 103))] -= dqdT; // dwdot[O]/dT
  J[el(at(711, 241, 230, 223, 233))] -= dqdT; // dwdot[CO]/dT
  J[el(at(712, 268, 245, 244, 248))] += dqdT; // dwdot[CO2]/dT

  // reaction 3: H + OH + M <=> H2O + M
  // a third-body and non-pressure-fall-off reaction
  // 3-body correction factor
  alpha = mixture + (-0.27) * sc[1] + (2.65) * sc[5] + sc[11];
  // forward
  phi_f = sc[2] * sc[6];
  k_f = 35000000000.0 * (invT * invT);
  dlnkfdT = -2 * invT;
  // reverse
  phi_r = sc[5];
  Kc = refCinv * (kc_fast ? (inv_ge[6] * inv_ge[2] * ge[5])
                          : exp(g_RT[2] - g_RT[5] + g_RT[6]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[6]) + (h_RT[5]) + 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q_nocor = k_f * phi_f - k_r * phi_r;
  q = alpha * q_nocor;
  dqdT = alpha * (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] -= q; // H
  wdot[5] += q; // H2O
  wdot[6] -= q; // OH
  // for convenience
  k_f *= alpha;
  k_r *= alpha;
  if (!Precond && (consP == 1 || Layout == 2)) {
    dqdci = (-0.27) * q_nocor;
    J[el(at(29, 27, 27, 35, 35))] -= dqdci;     // dwdot[H]/d[H2]
    J[el(at(32, 108, 108, 110, 110))] += dqdci; // dwdot[H2O]/d[H2]
    J[el(at(33, 135, 135, 135, 135))] -= dqdci; // dwdot[OH]/d[H2]
    dqdci = +k_f * sc[6];
    J[el(at(56, 28, 28, 36, 36))] -= dqdci;     // dwdot[H]/d[H]
    J[el(at(59, 109, 109, 111, 111))] += dqdci; // dwdot[H2O]/d[H]
    J[el(at(60, 136, 136, 136, 136))] -= dqdci; // dwdot[OH]/d[H]
    dqdci = 2.65 * q_nocor - k_r;
    J[el(at(137, 31, 31, 39, 39))] -= dqdci;     // dwdot[H]/d[H2O]
    J[el(at(140, 112, 112, 114, 114))] += dqdci; // dwdot[H2O]/d[H2O]
    J[el(at(141, 139, 139, 139, 139))] -= dqdci; // dwdot[OH]/d[H2O]
    dqdci = +k_f * sc[2];
    J[el(at(164, 32, 32, 40, 40))] -= dqdci;     // dwdot[H]/d[OH]
    J[el(at(167, 113, 113, 115, 115))] += dqdci; // dwdot[H2O]/d[OH]
    J[el(at(168, 140, 140, 140, 140))] -= dqdci; // dwdot[OH]/d[OH]
    dqdci = q_nocor;
    J[el(at(299, 37, 37, 45, 45))] -= dqdci;     // dwdot[H]/d[CH4]
    J[el(at(302, 118, 118, 120, 120))] += dqdci; // dwdot[H2O]/d[CH4]
    J[el(at(303, 145, 145, 145, 145))] -= dqdci; // dwdot[OH]/d[CH4]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * q_nocor;
        jac_u[el(2)] -= dqdci;
        jac_u[el(5)] += dqdci;
        jac_u[el(6)] -= dqdci;
      }
    }
  } else {
    dqdc[0] = q_nocor;
    dqdc[1] = 0.73 * q_nocor;
    dqdc[2] = q_nocor + k_f * sc[6];
    dqdc[3] = q_nocor;
    dqdc[4] = q_nocor;
    dqdc[5] = 3.65 * q_nocor - k_r;
    dqdc[6] = q_nocor + k_f * sc[2];
    dqdc[7] = q_nocor;
    dqdc[8] = q_nocor;
    dqdc[9] = q_nocor;
    dqdc[10] = q_nocor;
    dqdc[11] = 2 * q_nocor;
    dqdc[12] = q_nocor;
    dqdc[13] = q_nocor;
    dqdc[14] = q_nocor;
    dqdc[15] = q_nocor;
    dqdc[16] = q_nocor;
    dqdc[17] = q_nocor;
    dqdc[18] = q_nocor;
    dqdc[19] = q_nocor;
    dqdc[20] = q_nocor;
    dqdc[21] = q_nocor;
    dqdc[22] = q_nocor;
    dqdc[23] = q_nocor;
    dqdc[24] = q_nocor;
    dqdc[25] = q_nocor;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 2, 26 + k, 26 + k, 26 + lu_col(k), 26 + lu_col(k)))] -=
        dqdc[k];
      J[el(
        at(27 * k + 5, 107 + k, 104 + k, 104 + lu_col(k), 104 + lu_col(k)))] +=
        dqdc[k];
      J[el(
        at(27 * k + 6, 134 + k, 131 + k, 131 + lu_col(k), 131 + lu_col(k)))] -=
        dqdc[k];
    }
  }
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;     // dwdot[H]/dT
  J[el(at(707, 133, 130, 126, 130))] += dqdT; // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT; // dwdot[OH]/dT

  // reaction 5: H + O + M <=> OH + M
  // a third-body and non-pressure-fall-off reaction
  // 3-body correction factor
  alpha =
    mixture + (1.5) * sc[1] + (11) * sc[5] + (0.5) * sc[9] + sc[10] + sc[11];
  // forward
  phi_f = sc[2] * sc[4];
  k_f = 4714000.0 * (invT);
  dlnkfdT = -1 * invT;
  // reverse
  phi_r = sc[6];
  Kc = refCinv * (kc_fast ? (ge[6] * inv_ge[2] * inv_ge[4])
                          : exp(g_RT[2] + g_RT[4] - g_RT[6]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[4]) + (h_RT[6]) + 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q_nocor = k_f * phi_f - k_r * phi_r;
  q = alpha * q_nocor;
  dqdT = alpha * (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] -= q; // H
  wdot[4] -= q; // O
  wdot[6] += q; // OH
  // for convenience
  k_f *= alpha;
  k_r *= alpha;
  if (!Precond && (consP == 1 || Layout == 2)) {
    dqdci = 1.5 * q_nocor;
    J[el(at(29, 27, 27, 35, 35))] -= dqdci;     // dwdot[H]/d[H2]
    J[el(at(31, 81, 81, 85, 85))] -= dqdci;     // dwdot[O]/d[H2]
    J[el(at(33, 135, 135, 135, 135))] += dqdci; // dwdot[OH]/d[H2]
    dqdci = +k_f * sc[4];
    J[el(at(56, 28, 28, 36, 36))] -= dqdci;     // dwdot[H]/d[H]
    J[el(at(58, 82, 82, 86, 86))] -= dqdci;     // dwdot[O]/d[H]
    J[el(at(60, 136, 136, 136, 136))] += dqdci; // dwdot[OH]/d[H]
    dqdci = +k_f * sc[2];
    J[el(at(110, 30, 30, 38, 38))] -= dqdci;     // dwdot[H]/d[O]
    J[el(at(112, 84, 84, 88, 88))] -= dqdci;     // dwdot[O]/d[O]
    J[el(at(114, 138, 138, 138, 138))] += dqdci; // dwdot[OH]/d[O]
    dqdci = 11 * q_nocor;
    J[el(at(137, 31, 31, 39, 39))] -= dqdci;     // dwdot[H]/d[H2O]
    J[el(at(139, 85, 85, 89, 89))] -= dqdci;     // dwdot[O]/d[H2O]
    J[el(at(141, 139, 139, 139, 139))] += dqdci; // dwdot[OH]/d[H2O]
    dqdci = -k_r;
    J[el(at(164, 32, 32, 40, 40))] -= dqdci;     // dwdot[H]/d[OH]
    J[el(at(166, 86, 86, 90, 90))] -= dqdci;     // dwdot[O]/d[OH]
    J[el(at(168, 140, 140, 140, 140))] += dqdci; // dwdot[OH]/d[OH]
    dqdci = 0.5 * q_nocor;
    J[el(at(245, 35, 35, 43, 43))] -= dqdci;     // dwdot[H]/d[CO]
    J[el(at(247, 89, 89, 93, 93))] -= dqdci;     // dwdot[O]/d[CO]
    J[el(at(249, 143, 143, 143, 143))] += dqdci; // dwdot[OH]/d[CO]
    dqdci = q_nocor;
    J[el(at(272, 36, 36, 44, 44))] -= dqdci;     // dwdot[H]/d[CO2]
    J[el(at(274, 90, 90, 94, 94))] -= dqdci;     // dwdot[O]/d[CO2]
    J[el(at(276, 144, 144, 144, 144))] += dqdci; // dwdot[OH]/d[CO2]
    dqdci = q_nocor;
    J[el(at(299, 37, 37, 45, 45))] -= dqdci;     // dwdot[H]/d[CH4]
    J[el(at(301, 91, 91, 95, 95))] -= dqdci;     // dwdot[O]/d[CH4]
    J[el(at(303, 145, 145, 145, 145))] += dqdci; // dwdot[OH]/d[CH4]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * q_nocor;
        jac_u[el(2)] -= dqdci;
        jac_u[el(4)] -= dqdci;
        jac_u[el(6)] += dqdci;
      }
    }
  } else {
    dqdc[0] = q_nocor;
    dqdc[1] = 2.5 * q_nocor;
    dqdc[2] = q_nocor + k_f * sc[4];
    dqdc[3] = q_nocor;
    dqdc[4] = q_nocor + k_f * sc[2];
    dqdc[5] = 12 * q_nocor;
    dqdc[6] = q_nocor - k_r;
    dqdc[7] = q_nocor;
    dqdc[8] = q_nocor;
    dqdc[9] = 1.5 * q_nocor;
    dqdc[10] = 2 * q_nocor;
    dqdc[11] = 2 * q_nocor;
    dqdc[12] = q_nocor;
    dqdc[13] = q_nocor;
    dqdc[14] = q_nocor;
    dqdc[15] = q_nocor;
    dqdc[16] = q_nocor;
    dqdc[17] = q_nocor;
    dqdc[18] = q_nocor;
    dqdc[19] = q_nocor;
    dqdc[20] = q_nocor;
    dqdc[21] = q_nocor;
    dqdc[22] = q_nocor;
    dqdc[23] = q_nocor;
    dqdc[24] = q_nocor;
    dqdc[25] = q_nocor;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 2, 26 + k, 26 + k, 26 + lu_col(k), 26 + lu_col(k)))] -=
        dqdc[k];
      J[el(at(27 * k + 4, 80 + k, 77 + k, 77 + lu_col(k), 77 + lu_col(k)))] -=
        dqdc[k];
      J[el(
        at(27 * k + 6, 134 + k, 131 + k, 131 + lu_col(k), 131 + lu_col(k)))] +=
        dqdc[k];
    }
  }
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;     // dwdot[H]/dT
  J[el(at(706, 106, 103, 101, 103))] -= dqdT; // dwdot[O]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT; // dwdot[OH]/dT

  // reaction 97: HCO + M <=> CO + H + M
  // a third-body and non-pressure-fall-off reaction
  // 3-body correction factor
  alpha = tb0;
  // forward
  phi_f = sc[21];
  k_f = 570000.0 * exp(0.66 * logT - (7482.87446312665) * invT);
  dlnkfdT = 0.66 * invT + (7482.87446312665) * invT2;
  // reverse
  phi_r = sc[2] * sc[9];
  Kc = refC * (kc_fast ? (inv_ge[21] * ge[9] * ge[2])
                       : exp(-g_RT[2] - g_RT[9] + g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[21]) + (h_RT[2] + h_RT[9]) - 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q_nocor = k_f * phi_f - k_r * phi_r;
  q = alpha * q_nocor;
  dqdT = alpha * (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[9] += q;  // CO
  wdot[21] -= q; // HCO
  // for convenience
  k_f *= alpha;
  k_r *= alpha;
  if (!Precond && (consP == 1 || Layout == 2)) {
    dqdci = q_nocor;
    J[el(at(29, 27, 27, 35, 35))] += dqdci;     // dwdot[H]/d[H2]
    J[el(at(36, 216, 216, 207, 207))] += dqdci; // dwdot[CO]/d[H2]
    J[el(at(48, 513, 513, 454, 454))] -= dqdci; // dwdot[HCO]/d[H2]
    dqdci = -k_r * sc[9];
    J[el(at(56, 28, 28, 36, 36))] += dqdci;     // dwdot[H]/d[H]
    J[el(at(63, 217, 217, 208, 208))] += dqdci; // dwdot[CO]/d[H]
    J[el(at(75, 514, 514, 455, 455))] -= dqdci; // dwdot[HCO]/d[H]
    dqdci = 5 * q_nocor;
    J[el(at(137, 31, 31, 39, 39))] += dqdci;     // dwdot[H]/d[H2O]
    J[el(at(144, 220, 220, 211, 211))] += dqdci; // dwdot[CO]/d[H2O]
    J[el(at(156, 517, 517, 458, 458))] -= dqdci; // dwdot[HCO]/d[H2O]
    dqdci = 0.5 * q_nocor - k_r * sc[2];
    J[el(at(245, 35, 35, 43, 43))] += dqdci;     // dwdot[H]/d[CO]
    J[el(at(252, 224, 224, 215, 215))] += dqdci; // dwdot[CO]/d[CO]
    J[el(at(264, 521, 521, 462, 462))] -= dqdci; // dwdot[HCO]/d[CO]
    dqdci = q_nocor;
    J[el(at(272, 36, 36, 44, 44))] += dqdci;     // dwdot[H]/d[CO2]
    J[el(at(279, 225, 225, 216, 216))] += dqdci; // dwdot[CO]/d[CO2]
    J[el(at(291, 522, 522, 463, 463))] -= dqdci; // dwdot[HCO]/d[CO2]
    dqdci = q_nocor;
    J[el(at(299, 37, 37, 45, 45))] += dqdci;     // dwdot[H]/d[CH4]
    J[el(at(306, 226, 226, 217, 217))] += dqdci; // dwdot[CO]/d[CH4]
    J[el(at(318, 523, 523, 464, 464))] -= dqdci; // dwdot[HCO]/d[CH4]
    dqdci = +k_f;
    J[el(at(569, 47, 47, 50, 50))] += dqdci;     // dwdot[H]/d[HCO]
    J[el(at(576, 236, 236, 222, 222))] += dqdci; // dwdot[CO]/d[HCO]
    J[el(at(588, 533, 533, 469, 469))] -= dqdci; // dwdot[HCO]/d[HCO]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * q_nocor;
        jac_u[el(2)] += dqdci;
        jac_u[el(9)] += dqdci;
        jac_u[el(21)] -= dqdci;
      }
    }
  } else {
    dqdc[0] = q_nocor;
    dqdc[1] = 2 * q_nocor;
    dqdc[2] = q_nocor - k_r * sc[9];
    dqdc[3] = q_nocor;
    dqdc[4] = q_nocor;
    dqdc[5] = 6 * q_nocor;
    dqdc[6] = q_nocor;
    dqdc[7] = q_nocor;
    dqdc[8] = q_nocor;
    dqdc[9] = 1.5 * q_nocor - k_r * sc[2];
    dqdc[10] = 2 * q_nocor;
    dqdc[11] = 2 * q_nocor;
    dqdc[12] = q_nocor;
    dqdc[13] = q_nocor;
    dqdc[14] = q_nocor;
    dqdc[15] = q_nocor;
    dqdc[16] = q_nocor;
    dqdc[17] = q_nocor;
    dqdc[18] = q_nocor;
    dqdc[19] = q_nocor;
    dqdc[20] = q_nocor;
    dqdc[21] = q_nocor + k_f;
    dqdc[22] = q_nocor;
    dqdc[23] = q_nocor;
    dqdc[24] = q_nocor;
    dqdc[25] = q_nocor;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 2, 26 + k, 26 + k, 26 + lu_col(k), 26 + lu_col(k)))] +=
        dqdc[k];
      J[el(
        at(27 * k + 9, 215 + k, 204 + k, 207 + lu_col(k), 207 + lu_col(k)))] +=
        dqdc[k];
      J[el(
        at(27 * k + 21, 512 + k, 434 + k, 476 + lu_col(k), 476 + lu_col(k)))] -=
        dqdc[k];
    }
  }
  J[el(at(704, 52, 52, 51, 52))] += dqdT;     // dwdot[H]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT; // dwdot[CO]/dT
  J[el(at(723, 538, 460, 470, 502))] -= dqdT; // dwdot[HCO]/dT

  // reaction 108: O + OH + M <=> HO2 + M
  // a third-body and non-pressure-fall-off reaction
  // 3-body correction factor
  alpha = tb1;
  // forward
  phi_f = sc[4] * sc[6];
  k_f = pele::physics::pack::splat<R>(10000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[8];
  Kc = refCinv * (kc_fast ? (inv_ge[6] * ge[8] * inv_ge[4])
                          : exp(g_RT[4] + g_RT[6] - g_RT[8]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[6]) + (h_RT[8]) + 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q_nocor = k_f * phi_f - k_r * phi_r;
  q = alpha * q_nocor;
  dqdT = alpha * (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[4] -= q; // O
  wdot[6] -= q; // OH
  wdot[8] += q; // HO2
  // for convenience
  k_f *= alpha;
  k_r *= alpha;
  if (!Precond && (consP == 1 || Layout == 2)) {
    dqdci = +k_f * sc[6];
    J[el(at(112, 84, 84, 88, 88))] -= dqdci;     // dwdot[O]/d[O]
    J[el(at(114, 138, 138, 138, 138))] -= dqdci; // dwdot[OH]/d[O]
    J[el(at(116, 192, 192, 185, 185))] += dqdci; // dwdot[HO2]/d[O]
    dqdci = +k_f * sc[4];
    J[el(at(166, 86, 86, 90, 90))] -= dqdci;     // dwdot[O]/d[OH]
    J[el(at(168, 140, 140, 140, 140))] -= dqdci; // dwdot[OH]/d[OH]
    J[el(at(170, 194, 194, 187, 187))] += dqdci; // dwdot[HO2]/d[OH]
    dqdci = -k_r;
    J[el(at(220, 88, 88, 92, 92))] -= dqdci;     // dwdot[O]/d[HO2]
    J[el(at(222, 142, 142, 142, 142))] -= dqdci; // dwdot[OH]/d[HO2]
    J[el(at(224, 196, 196, 189, 189))] += dqdci; // dwdot[HO2]/d[HO2]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * q_nocor;
        jac_u[el(4)] -= dqdci;
        jac_u[el(6)] -= dqdci;
        jac_u[el(8)] += dqdci;
      }
    }
  } else {
    dqdc[0] = q_nocor;
    dqdc[1] = q_nocor;
    dqdc[2] = q_nocor;
    dqdc[3] = q_nocor;
    dqdc[4] = q_nocor + k_f * sc[6];
    dqdc[5] = q_nocor;
    dqdc[6] = q_nocor + k_f * sc[4];
    dqdc[7] = q_nocor;
    dqdc[8] = q_nocor - k_r;
    dqdc[9] = q_nocor;
    dqdc[10] = q_nocor;
    dqdc[11] = q_nocor;
    dqdc[12] = q_nocor;
    dqdc[13] = q_nocor;
    dqdc[14] = q_nocor;
    dqdc[15] = q_nocor;
    dqdc[16] = q_nocor;
    dqdc[17] = q_nocor;
    dqdc[18] = q_nocor;
    dqdc[19] = q_nocor;
    dqdc[20] = q_nocor;
    dqdc[21] = q_nocor;
    dqdc[22] = q_nocor;
    dqdc[23] = q_nocor;
    dqdc[24] = q_nocor;
    dqdc[25] = q_nocor;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 4, 80 + k, 77 + k, 77 + lu_col(k), 77 + lu_col(k)))] -=
        dqdc[k];
      J[el(
        at(27 * k + 6, 134 + k, 131 + k, 131 + lu_col(k), 131 + lu_col(k)))] -=
        dqdc[k];
      J[el(
        at(27 * k + 8, 188 + k, 177 + k, 180 + lu_col(k), 180 + lu_col(k)))] +=
        dqdc[k];
    }
  }
  J[el(at(706, 106, 103, 101, 103))] -= dqdT; // dwdot[O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT; // dwdot[OH]/dT
  J[el(at(710, 214, 203, 198, 206))] += dqdT; // dwdot[HO2]/dT

  // reaction 120: CH3 + O + M => CH3O + M
  // a third-body and non-pressure-fall-off reaction
  // Irreversible reaction in _ajac_reaction may not work
  // 3-body correction factor
  alpha = tb1;
  // forward
  phi_f = sc[4] * sc[12];
  k_f = pele::physics::pack::splat<R>(50000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // rate of progress
  q_nocor = k_f * phi_f;
  q = alpha * q_nocor;
  dqdT = alpha * dlnkfdT * k_f * phi_f;
  // update wdot
  wdot[4] -= q;  // O
  wdot[12] -= q; // CH3
  wdot[18] += q; // CH3O
  // for convenience
  k_f *= alpha;
  if (!Precond && (consP == 1 || Layout == 2)) {
    dqdci = +k_f * sc[12];
    J[el(at(112, 84, 84, 88, 88))] -= dqdci;     // dwdot[O]/d[O]
    J[el(at(120, 300, 300, 273, 273))] -= dqdci; // dwdot[CH3]/d[O]
    J[el(at(126, 435, 435, 394, 394))] += dqdci; // dwdot[CH3O]/d[O]
    dqdci = +k_f * sc[4];
    J[el(at(328, 92, 92, 96, 96))] -= dqdci;     // dwdot[O]/d[CH3]
    J[el(at(336, 308, 308, 281, 281))] -= dqdci; // dwdot[CH3]/d[CH3]
    J[el(at(342, 443, 443, 402, 402))] += dqdci; // dwdot[CH3O]/d[CH3]
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0) {
        dqdci = 1 * q_nocor;
        jac_u[el(4)] -= dqdci;
        jac_u[el(12)] -= dqdci;
        jac_u[el(18)] += dqdci;
      }
    }
  } else {
    dqdc[0] = q_nocor;
    dqdc[1] = q_nocor;
    dqdc[2] = q_nocor;
    dqdc[3] = q_nocor;
    dqdc[4] = q_nocor + k_f * sc[12];
    dqdc[5] = q_nocor;
    dqdc[6] = q_nocor;
    dqdc[7] = q_nocor;
    dqdc[8] = q_nocor;
    dqdc[9] = q_nocor;
    dqdc[10] = q_nocor;
    dqdc[11] = q_nocor;
    dqdc[12] = q_nocor + k_f * sc[4];
    dqdc[13] = q_nocor;
    dqdc[14] = q_nocor;
    dqdc[15] = q_nocor;
    dqdc[16] = q_nocor;
    dqdc[17] = q_nocor;
    dqdc[18] = q_nocor;
    dqdc[19] = q_nocor;
    dqdc[20] = q_nocor;
    dqdc[21] = q_nocor;
    dqdc[22] = q_nocor;
    dqdc[23] = q_nocor;
    dqdc[24] = q_nocor;
    dqdc[25] = q_nocor;
    for (int k = 0; k < 26; k++) {
      J[el(at(27 * k + 4, 80 + k, 77 + k, 77 + lu_col(k), 77 + lu_col(k)))] -=
        dqdc[k];
      J[el(
        at(27 * k + 12, 296 + k, 265 + k, 271 + lu_col(k), 271 + lu_col(k)))] -=
        dqdc[k];
      J[el(
        at(27 * k + 18, 431 + k, 371 + k, 404 + lu_col(k), 404 + lu_col(k)))] +=
        dqdc[k];
    }
  }
  J[el(at(706, 106, 103, 101, 103))] -= dqdT; // dwdot[O]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT; // dwdot[CH3]/dT
  J[el(at(720, 457, 397, 407, 430))] += dqdT; // dwdot[CH3O]/dT

  // reaction 131: E + O2 + O2 <=> O2- + O2
  // a third-body and non-pressure-fall-off reaction
  // forward
  phi_f = (sc[3] * sc[3]) * sc[25];
  k_f = 1520000000.0 * (invT)*exp(-(600.159744431968) * invT);
  dlnkfdT = -1 * invT + (600.159744431968) * invT2;
  // reverse
  phi_r = sc[3] * sc[24];
  Kc = refCinv * (kc_fast ? (inv_ge[25] * inv_ge[3] * ge[24])
                          : exp(g_RT[3] - g_RT[24] + g_RT[25]));
  k_r = k_f / Kc;
  dlnKcdT =
    invT * (-(2.000000 * h_RT[3] + h_RT[25]) + (h_RT[3] + h_RT[24]) + 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[24] += q; // O2-
  wdot[25] -= q; // E
  dqdci = +k_f * 2.000000 * sc[3] * sc[25] - k_r * sc[24];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;      // dwdot[O2]/d[O2]
  J[el(at(105, 559, 481, 495, 530))] += dqdci; // dwdot[O2-]/d[O2]
  J[el(at(106, 569, 491, 508, 555))] -= dqdci; // dwdot[E]/d[O2]
  dqdci = -k_r * sc[3];
  J[el(at(651, 77, 74, 54, 74))] -= dqdci;     // dwdot[O2]/d[O2-]
  J[el(at(672, 563, 485, 491, 542))] += dqdci; // dwdot[O2-]/d[O2-]
  J[el(at(673, 578, 500, 503, 567))] -= dqdci; // dwdot[E]/d[O2-]
  dqdci = +k_f * sc[3] * sc[3];
  J[el(at(678, 78, 75, 55, 75))] -= dqdci;     // dwdot[O2]/d[E]
  J[el(at(699, 564, 486, 492, 543))] += dqdci; // dwdot[O2-]/d[E]
  J[el(at(700, 579, 501, 504, 568))] -= dqdci; // dwdot[E]/d[E]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(726, 565, 487, 499, 544))] += dqdT;  // dwdot[O2-]/dT
  J[el(at(727, 580, 502, 515, 569))] -= dqdT;  // dwdot[E]/dT

  // reaction 132: E + O2 + H2O <=> O2- + H2O
  // a third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[5] * sc[25];
  k_f = pele::physics::pack::splat<R>(5080000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[5] * sc[24];
  Kc = refCinv * (kc_fast ? (inv_ge[25] * inv_ge[3] * ge[24])
                          : exp(g_RT[3] - g_RT[24] + g_RT[25]));
  k_r = k_f / Kc;
  dlnKcdT =
    invT * (-(h_RT[3] + h_RT[5] + h_RT[25]) + (h_RT[5] + h_RT[24]) + 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[24] += q; // O2-
  wdot[25] -= q; // E
  dqdci = +k_f * sc[5] * sc[25];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;      // dwdot[O2]/d[O2]
  J[el(at(105, 559, 481, 495, 530))] += dqdci; // dwdot[O2-]/d[O2]
  J[el(at(106, 569, 491, 508, 555))] -= dqdci; // dwdot[E]/d[O2]
  dqdci = +k_f * sc[3] * sc[25] - k_r * sc[24];
  J[el(at(138, 58, 58, 64, 64))] -= dqdci;     // dwdot[O2]/d[H2O]
  J[el(at(159, 560, 482, 496, 532))] += dqdci; // dwdot[O2-]/d[H2O]
  J[el(at(160, 571, 493, 510, 557))] -= dqdci; // dwdot[E]/d[H2O]
  dqdci = -k_r * sc[5];
  J[el(at(651, 77, 74, 54, 74))] -= dqdci;     // dwdot[O2]/d[O2-]
  J[el(at(672, 563, 485, 491, 542))] += dqdci; // dwdot[O2-]/d[O2-]
  J[el(at(673, 578, 500, 503, 567))] -= dqdci; // dwdot[E]/d[O2-]
  dqdci = +k_f * sc[3] * sc[5];
  J[el(at(678, 78, 75, 55, 75))] -= dqdci;     // dwdot[O2]/d[E]
  J[el(at(699, 564, 486, 492, 543))] += dqdci; // dwdot[O2-]/d[E]
  J[el(at(700, 579, 501, 504, 568))] -= dqdci; // dwdot[E]/d[E]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(726, 565, 487, 499, 544))] += dqdT;  // dwdot[O2-]/dT
  J[el(at(727, 580, 502, 515, 569))] -= dqdT;  // dwdot[E]/dT

  // reaction 133: E + O2 + N2 <=> O2- + N2
  // a third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[0] * sc[3] * sc[25];
  k_f = 3590000000.0 * (invT * invT) * exp(-(69.7562917335989) * invT);
  dlnkfdT = -2 * invT + (69.7562917335989) * invT2;
  // reverse
  phi_r = sc[0] * sc[24];
  Kc = refCinv * (kc_fast ? (inv_ge[25] * inv_ge[3] * ge[24])
                          : exp(g_RT[3] - g_RT[24] + g_RT[25]));
  k_r = k_f / Kc;
  dlnKcdT =
    invT * (-(h_RT[0] + h_RT[3] + h_RT[25]) + (h_RT[0] + h_RT[24]) + 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[24] += q; // O2-
  wdot[25] -= q; // E
  dqdci = +k_f * sc[3] * sc[25] - k_r * sc[24];
  J[el(at(3, 53, 53, 52, 54))] -= dqdci;      // dwdot[O2]/d[N2]
  J[el(at(24, 556, 478, 490, 522))] += dqdci; // dwdot[O2-]/d[N2]
  J[el(at(25, 566, 488, 501, 547))] -= dqdci; // dwdot[E]/d[N2]
  dqdci = +k_f * sc[0] * sc[25];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;      // dwdot[O2]/d[O2]
  J[el(at(105, 559, 481, 495, 530))] += dqdci; // dwdot[O2-]/d[O2]
  J[el(at(106, 569, 491, 508, 555))] -= dqdci; // dwdot[E]/d[O2]
  dqdci = -k_r * sc[0];
  J[el(at(651, 77, 74, 54, 74))] -= dqdci;     // dwdot[O2]/d[O2-]
  J[el(at(672, 563, 485, 491, 542))] += dqdci; // dwdot[O2-]/d[O2-]
  J[el(at(673, 578, 500, 503, 567))] -= dqdci; // dwdot[E]/d[O2-]
  dqdci = +k_f * sc[0] * sc[3];
  J[el(at(678, 78, 75, 55, 75))] -= dqdci;     // dwdot[O2]/d[E]
  J[el(at(699, 564, 486, 492, 543))] += dqdci; // dwdot[O2-]/d[E]
  J[el(at(700, 579, 501, 504, 568))] -= dqdci; // dwdot[E]/d[E]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(726, 565, 487, 499, 544))] += dqdT;  // dwdot[O2-]/dT
  J[el(at(727, 580, 502, 515, 569))] -= dqdT;  // dwdot[E]/dT

  // reaction 0: H2 + O <=> H + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[1] * sc[4];
  k_f = 0.0508 * exp(2.67 * logT - (3166.25730477423) * invT);
  dlnkfdT = 2.67 * invT + (3166.25730477423) * invT2;
  // reverse
  phi_r = sc[2] * sc[6];
  Kc =
    (kc_fast ? (inv_ge[1] * ge[6] * inv_ge[4] * ge[2])
             : exp(g_RT[1] - g_RT[2] + g_RT[4] - g_RT[6]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[1] + h_RT[4]) + (h_RT[2] + h_RT[6]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] -= q; // H2
  wdot[2] += q; // H
  wdot[4] -= q; // O
  wdot[6] += q; // OH
  dqdci = +k_f * sc[4];
  J[el(at(28, 2, 2, 10, 9))] -= dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] += dqdci;     // dwdot[H]/d[H2]
  J[el(at(31, 81, 78, 85, 87))] -= dqdci;     // dwdot[O]/d[H2]
  J[el(at(33, 135, 132, 135, 141))] += dqdci; // dwdot[OH]/d[H2]
  dqdci = -k_r * sc[6];
  J[el(at(55, 3, 3, 11, 10))] -= dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(58, 82, 79, 86, 88))] -= dqdci;     // dwdot[O]/d[H]
  J[el(at(60, 136, 133, 136, 142))] += dqdci; // dwdot[OH]/d[H]
  dqdci = +k_f * sc[1];
  J[el(at(109, 5, 5, 13, 12))] -= dqdci;       // dwdot[H2]/d[O]
  J[el(at(110, 30, 30, 38, 39))] += dqdci;     // dwdot[H]/d[O]
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(114, 138, 135, 138, 144))] += dqdci; // dwdot[OH]/d[O]
  dqdci = -k_r * sc[2];
  J[el(at(163, 7, 7, 15, 14))] -= dqdci;       // dwdot[H2]/d[OH]
  J[el(at(164, 32, 32, 40, 41))] += dqdci;     // dwdot[H]/d[OH]
  J[el(at(166, 86, 83, 90, 92))] -= dqdci;     // dwdot[O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(703, 25, 25, 26, 25))] -= dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT

  // reaction 1: H2 + OH <=> H + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[1] * sc[6];
  k_f = 43800000.0 * exp(-(3517.50453915637) * invT);
  dlnkfdT = (3517.50453915637) * invT2;
  // reverse
  phi_r = sc[2] * sc[5];
  Kc =
    (kc_fast ? (inv_ge[1] * inv_ge[6] * ge[2] * ge[5])
             : exp(g_RT[1] - g_RT[2] - g_RT[5] + g_RT[6]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[1] + h_RT[6]) + (h_RT[2] + h_RT[5]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] -= q; // H2
  wdot[2] += q; // H
  wdot[5] += q; // H2O
  wdot[6] -= q; // OH
  dqdci = +k_f * sc[6];
  J[el(at(28, 2, 2, 10, 9))] -= dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] += dqdci;     // dwdot[H]/d[H2]
  J[el(at(32, 108, 105, 110, 114))] += dqdci; // dwdot[H2O]/d[H2]
  J[el(at(33, 135, 132, 135, 141))] -= dqdci; // dwdot[OH]/d[H2]
  dqdci = -k_r * sc[5];
  J[el(at(55, 3, 3, 11, 10))] -= dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(59, 109, 106, 111, 115))] += dqdci; // dwdot[H2O]/d[H]
  J[el(at(60, 136, 133, 136, 142))] -= dqdci; // dwdot[OH]/d[H]
  dqdci = -k_r * sc[2];
  J[el(at(136, 6, 6, 14, 13))] -= dqdci;       // dwdot[H2]/d[H2O]
  J[el(at(137, 31, 31, 39, 40))] += dqdci;     // dwdot[H]/d[H2O]
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  dqdci = +k_f * sc[1];
  J[el(at(163, 7, 7, 15, 14))] -= dqdci;       // dwdot[H2]/d[OH]
  J[el(at(164, 32, 32, 40, 41))] += dqdci;     // dwdot[H]/d[OH]
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(703, 25, 25, 26, 25))] -= dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT

  // reaction 2: H + O2 <=> O + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[3];
  k_f = 114000000.0 * exp(-(7692.21378906213) * invT);
  dlnkfdT = (7692.21378906213) * invT2;
  // reverse
  phi_r = sc[4] * sc[6];
  Kc =
    (kc_fast ? (ge[6] * inv_ge[3] * inv_ge[2] * ge[4])
             : exp(g_RT[2] + g_RT[3] - g_RT[4] - g_RT[6]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[3]) + (h_RT[4] + h_RT[6]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] -= q; // H
  wdot[3] -= q; // O2
  wdot[4] += q; // O
  wdot[6] += q; // OH
  dqdci = +k_f * sc[3];
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(57, 55, 55, 61, 61))] -= dqdci;     // dwdot[O2]/d[H]
  J[el(at(58, 82, 79, 86, 88))] += dqdci;     // dwdot[O]/d[H]
  J[el(at(60, 136, 133, 136, 142))] += dqdci; // dwdot[OH]/d[H]
  dqdci = +k_f * sc[2];
  J[el(at(83, 29, 29, 37, 38))] -= dqdci;     // dwdot[H]/d[O2]
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;     // dwdot[O2]/d[O2]
  J[el(at(85, 83, 80, 87, 89))] += dqdci;     // dwdot[O]/d[O2]
  J[el(at(87, 137, 134, 137, 143))] += dqdci; // dwdot[OH]/d[O2]
  dqdci = -k_r * sc[6];
  J[el(at(110, 30, 30, 38, 39))] -= dqdci;     // dwdot[H]/d[O]
  J[el(at(111, 57, 57, 63, 63))] -= dqdci;     // dwdot[O2]/d[O]
  J[el(at(112, 84, 81, 88, 90))] += dqdci;     // dwdot[O]/d[O]
  J[el(at(114, 138, 135, 138, 144))] += dqdci; // dwdot[OH]/d[O]
  dqdci = -k_r * sc[4];
  J[el(at(164, 32, 32, 40, 41))] -= dqdci;     // dwdot[H]/d[OH]
  J[el(at(165, 59, 59, 65, 65))] -= dqdci;     // dwdot[O2]/d[OH]
  J[el(at(166, 86, 83, 90, 92))] += dqdci;     // dwdot[O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(706, 106, 103, 101, 103))] += dqdT;  // dwdot[O]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT

  // reaction 4: H2O + O <=> 2 OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[5];
  k_f = 67.0 * exp(1.704 * logT - (7541.6505046393) * invT);
  dlnkfdT = 1.704 * invT + (7541.6505046393) * invT2;
  // reverse
  phi_r = (sc[6] * sc[6]);
  Kc =
    (kc_fast ? (ge[6] * ge[6] * inv_ge[4] * inv_ge[5])
             : exp(g_RT[4] + g_RT[5] - 2.000000 * g_RT[6]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[5]) + (2.000000 * h_RT[6]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[4] -= q;     // O
  wdot[5] -= q;     // H2O
  wdot[6] += 2 * q; // OH
  dqdci = +k_f * sc[5];
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;         // dwdot[O]/d[O]
  J[el(at(113, 111, 108, 113, 117))] -= dqdci;     // dwdot[H2O]/d[O]
  J[el(at(114, 138, 135, 138, 144))] += 2 * dqdci; // dwdot[OH]/d[O]
  dqdci = +k_f * sc[4];
  J[el(at(139, 85, 82, 89, 91))] -= dqdci;         // dwdot[O]/d[H2O]
  J[el(at(140, 112, 109, 114, 118))] -= dqdci;     // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] += 2 * dqdci; // dwdot[OH]/d[H2O]
  dqdci = -k_r * 2.000000 * sc[6];
  J[el(at(166, 86, 83, 90, 92))] -= dqdci;         // dwdot[O]/d[OH]
  J[el(at(167, 113, 110, 115, 119))] -= dqdci;     // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += 2 * dqdci; // dwdot[OH]/d[OH]
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;      // dwdot[O]/dT
  J[el(at(707, 133, 130, 126, 130))] -= dqdT;      // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] += 2 * dqdT;  // dwdot[OH]/dT

  // reaction 7: H + H2O2 <=> H2O + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[7];
  k_f = 24100000.0 * exp(-(1997.7815479901) * invT);
  dlnkfdT = (1997.7815479901) * invT2;
  // reverse
  phi_r = sc[5] * sc[6];
  Kc =
    (kc_fast ? (ge[6] * inv_ge[7] * inv_ge[2] * ge[5])
             : exp(g_RT[2] - g_RT[5] - g_RT[6] + g_RT[7]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[7]) + (h_RT[5] + h_RT[6]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] -= q; // H
  wdot[5] += q; // H2O
  wdot[6] += q; // OH
  wdot[7] -= q; // H2O2
  dqdci = +k_f * sc[7];
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(59, 109, 106, 111, 115))] += dqdci; // dwdot[H2O]/d[H]
  J[el(at(60, 136, 133, 136, 142))] += dqdci; // dwdot[OH]/d[H]
  J[el(at(61, 163, 159, 160, 164))] -= dqdci; // dwdot[H2O2]/d[H]
  dqdci = -k_r * sc[6];
  J[el(at(137, 31, 31, 39, 40))] -= dqdci;     // dwdot[H]/d[H2O]
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] += dqdci; // dwdot[OH]/d[H2O]
  J[el(at(142, 166, 162, 163, 167))] -= dqdci; // dwdot[H2O2]/d[H2O]
  dqdci = -k_r * sc[5];
  J[el(at(164, 32, 32, 40, 41))] -= dqdci;     // dwdot[H]/d[OH]
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(169, 167, 163, 164, 168))] -= dqdci; // dwdot[H2O2]/d[OH]
  dqdci = +k_f * sc[2];
  J[el(at(191, 33, 33, 41, 42))] -= dqdci;     // dwdot[H]/d[H2O2]
  J[el(at(194, 114, 111, 116, 120))] += dqdci; // dwdot[H2O]/d[H2O2]
  J[el(at(195, 141, 138, 141, 147))] += dqdci; // dwdot[OH]/d[H2O2]
  J[el(at(196, 168, 164, 165, 169))] -= dqdci; // dwdot[H2O2]/d[H2O2]
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(709, 187, 176, 175, 179))] -= dqdT;  // dwdot[H2O2]/dT

  // reaction 8: H + H2O2 <=> H2 + HO2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[7];
  k_f = 21500.0 * (T)*exp(-(3019.31720099259) * invT);
  dlnkfdT = 1 * invT + (3019.31720099259) * invT2;
  // reverse
  phi_r = sc[1] * sc[8];
  Kc =
    (kc_fast ? (ge[1] * ge[8] * inv_ge[7] * inv_ge[2])
             : exp(-g_RT[1] + g_RT[2] + g_RT[7] - g_RT[8]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[7]) + (h_RT[1] + h_RT[8]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q; // H2
  wdot[2] -= q; // H
  wdot[7] -= q; // H2O2
  wdot[8] += q; // HO2
  dqdci = -k_r * sc[8];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] -= dqdci;     // dwdot[H]/d[H2]
  J[el(at(34, 162, 158, 159, 163))] -= dqdci; // dwdot[H2O2]/d[H2]
  J[el(at(35, 189, 178, 182, 190))] += dqdci; // dwdot[HO2]/d[H2]
  dqdci = +k_f * sc[7];
  J[el(at(55, 3, 3, 11, 10))] += dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(61, 163, 159, 160, 164))] -= dqdci; // dwdot[H2O2]/d[H]
  J[el(at(62, 190, 179, 183, 191))] += dqdci; // dwdot[HO2]/d[H]
  dqdci = +k_f * sc[2];
  J[el(at(190, 8, 8, 16, 15))] += dqdci;       // dwdot[H2]/d[H2O2]
  J[el(at(191, 33, 33, 41, 42))] -= dqdci;     // dwdot[H]/d[H2O2]
  J[el(at(196, 168, 164, 165, 169))] -= dqdci; // dwdot[H2O2]/d[H2O2]
  J[el(at(197, 195, 184, 188, 196))] += dqdci; // dwdot[HO2]/d[H2O2]
  dqdci = -k_r * sc[1];
  J[el(at(217, 9, 9, 17, 16))] += dqdci;       // dwdot[H2]/d[HO2]
  J[el(at(218, 34, 34, 42, 43))] -= dqdci;     // dwdot[H]/d[HO2]
  J[el(at(223, 169, 165, 166, 170))] -= dqdci; // dwdot[H2O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] += dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(709, 187, 176, 175, 179))] -= dqdT;  // dwdot[H2O2]/dT
  J[el(at(710, 214, 203, 198, 206))] += dqdT;  // dwdot[HO2]/dT

  // reaction 9: H2O2 + O <=> HO2 + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[7];
  k_f = 9.55 * (T * T) * exp(-(1997.7815479901) * invT);
  dlnkfdT = 2 * invT + (1997.7815479901) * invT2;
  // reverse
  phi_r = sc[6] * sc[8];
  Kc =
    (kc_fast ? (ge[6] * ge[8] * inv_ge[7] * inv_ge[4])
             : exp(g_RT[4] - g_RT[6] + g_RT[7] - g_RT[8]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[7]) + (h_RT[6] + h_RT[8]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[4] -= q; // O
  wdot[6] += q; // OH
  wdot[7] -= q; // H2O2
  wdot[8] += q; // HO2
  dqdci = +k_f * sc[7];
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(114, 138, 135, 138, 144))] += dqdci; // dwdot[OH]/d[O]
  J[el(at(115, 165, 161, 162, 166))] -= dqdci; // dwdot[H2O2]/d[O]
  J[el(at(116, 192, 181, 185, 193))] += dqdci; // dwdot[HO2]/d[O]
  dqdci = -k_r * sc[8];
  J[el(at(166, 86, 83, 90, 92))] -= dqdci;     // dwdot[O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(169, 167, 163, 164, 168))] -= dqdci; // dwdot[H2O2]/d[OH]
  J[el(at(170, 194, 183, 187, 195))] += dqdci; // dwdot[HO2]/d[OH]
  dqdci = +k_f * sc[4];
  J[el(at(193, 87, 84, 91, 93))] -= dqdci;     // dwdot[O]/d[H2O2]
  J[el(at(195, 141, 138, 141, 147))] += dqdci; // dwdot[OH]/d[H2O2]
  J[el(at(196, 168, 164, 165, 169))] -= dqdci; // dwdot[H2O2]/d[H2O2]
  J[el(at(197, 195, 184, 188, 196))] += dqdci; // dwdot[HO2]/d[H2O2]
  dqdci = -k_r * sc[6];
  J[el(at(220, 88, 85, 92, 94))] -= dqdci;     // dwdot[O]/d[HO2]
  J[el(at(222, 142, 139, 142, 148))] += dqdci; // dwdot[OH]/d[HO2]
  J[el(at(223, 169, 165, 166, 170))] -= dqdci; // dwdot[H2O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] += dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(709, 187, 176, 175, 179))] -= dqdT;  // dwdot[H2O2]/dT
  J[el(at(710, 214, 203, 198, 206))] += dqdT;  // dwdot[HO2]/dT

  // reaction 10: H2O2 + OH <=> H2O + HO2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[7];
  k_f = 1740000.0 * exp(-(160.023811652608) * invT);
  dlnkfdT = (160.023811652608) * invT2;
  // reverse
  phi_r = sc[5] * sc[8];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[8] * inv_ge[7] * ge[5])
             : exp(-g_RT[5] + g_RT[6] + g_RT[7] - g_RT[8]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[7]) + (h_RT[5] + h_RT[8]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[5] += q; // H2O
  wdot[6] -= q; // OH
  wdot[7] -= q; // H2O2
  wdot[8] += q; // HO2
  dqdci = -k_r * sc[8];
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(142, 166, 162, 163, 167))] -= dqdci; // dwdot[H2O2]/d[H2O]
  J[el(at(143, 193, 182, 186, 194))] += dqdci; // dwdot[HO2]/d[H2O]
  dqdci = +k_f * sc[7];
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(169, 167, 163, 164, 168))] -= dqdci; // dwdot[H2O2]/d[OH]
  J[el(at(170, 194, 183, 187, 195))] += dqdci; // dwdot[HO2]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(194, 114, 111, 116, 120))] += dqdci; // dwdot[H2O]/d[H2O2]
  J[el(at(195, 141, 138, 141, 147))] -= dqdci; // dwdot[OH]/d[H2O2]
  J[el(at(196, 168, 164, 165, 169))] -= dqdci; // dwdot[H2O2]/d[H2O2]
  J[el(at(197, 195, 184, 188, 196))] += dqdci; // dwdot[HO2]/d[H2O2]
  dqdci = -k_r * sc[5];
  J[el(at(221, 115, 112, 117, 121))] += dqdci; // dwdot[H2O]/d[HO2]
  J[el(at(222, 142, 139, 142, 148))] -= dqdci; // dwdot[OH]/d[HO2]
  J[el(at(223, 169, 165, 166, 170))] -= dqdci; // dwdot[H2O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] += dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(709, 187, 176, 175, 179))] -= dqdT;  // dwdot[H2O2]/dT
  J[el(at(710, 214, 203, 198, 206))] += dqdT;  // dwdot[HO2]/dT

  // reaction 11: H2O2 + OH <=> H2O + HO2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[7];
  k_f = 75900000.0 * exp(-(3657.90278900253) * invT);
  dlnkfdT = (3657.90278900253) * invT2;
  // reverse
  phi_r = sc[5] * sc[8];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[8] * inv_ge[7] * ge[5])
             : exp(-g_RT[5] + g_RT[6] + g_RT[7] - g_RT[8]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[7]) + (h_RT[5] + h_RT[8]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[5] += q; // H2O
  wdot[6] -= q; // OH
  wdot[7] -= q; // H2O2
  wdot[8] += q; // HO2
  dqdci = -k_r * sc[8];
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(142, 166, 162, 163, 167))] -= dqdci; // dwdot[H2O2]/d[H2O]
  J[el(at(143, 193, 182, 186, 194))] += dqdci; // dwdot[HO2]/d[H2O]
  dqdci = +k_f * sc[7];
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(169, 167, 163, 164, 168))] -= dqdci; // dwdot[H2O2]/d[OH]
  J[el(at(170, 194, 183, 187, 195))] += dqdci; // dwdot[HO2]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(194, 114, 111, 116, 120))] += dqdci; // dwdot[H2O]/d[H2O2]
  J[el(at(195, 141, 138, 141, 147))] -= dqdci; // dwdot[OH]/d[H2O2]
  J[el(at(196, 168, 164, 165, 169))] -= dqdci; // dwdot[H2O2]/d[H2O2]
  J[el(at(197, 195, 184, 188, 196))] += dqdci; // dwdot[HO2]/d[H2O2]
  dqdci = -k_r * sc[5];
  J[el(at(221, 115, 112, 117, 121))] += dqdci; // dwdot[H2O]/d[HO2]
  J[el(at(222, 142, 139, 142, 148))] -= dqdci; // dwdot[OH]/d[HO2]
  J[el(at(223, 169, 165, 166, 170))] -= dqdci; // dwdot[H2O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] += dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(709, 187, 176, 175, 179))] -= dqdT;  // dwdot[H2O2]/dT
  J[el(at(710, 214, 203, 198, 206))] += dqdT;  // dwdot[HO2]/dT

  // reaction 12: H + HO2 <=> 2 OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[8];
  k_f = 70790000.0 * exp(-(148.449762382136) * invT);
  dlnkfdT = (148.449762382136) * invT2;
  // reverse
  phi_r = (sc[6] * sc[6]);
  Kc =
    (kc_fast ? (ge[6] * inv_ge[8] * ge[6] * inv_ge[2])
             : exp(g_RT[2] - 2.000000 * g_RT[6] + g_RT[8]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[8]) + (2.000000 * h_RT[6]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] -= q;     // H
  wdot[6] += 2 * q; // OH
  wdot[8] -= q;     // HO2
  dqdci = +k_f * sc[8];
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;         // dwdot[H]/d[H]
  J[el(at(60, 136, 133, 136, 142))] += 2 * dqdci; // dwdot[OH]/d[H]
  J[el(at(62, 190, 179, 183, 191))] -= dqdci;     // dwdot[HO2]/d[H]
  dqdci = -k_r * 2.000000 * sc[6];
  J[el(at(164, 32, 32, 40, 41))] -= dqdci;         // dwdot[H]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += 2 * dqdci; // dwdot[OH]/d[OH]
  J[el(at(170, 194, 183, 187, 195))] -= dqdci;     // dwdot[HO2]/d[OH]
  dqdci = +k_f * sc[2];
  J[el(at(218, 34, 34, 42, 43))] -= dqdci;         // dwdot[H]/d[HO2]
  J[el(at(222, 142, 139, 142, 148))] += 2 * dqdci; // dwdot[OH]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci;     // dwdot[HO2]/d[HO2]
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;          // dwdot[H]/dT
  J[el(at(708, 160, 157, 151, 157))] += 2 * dqdT;  // dwdot[OH]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;      // dwdot[HO2]/dT

  // reaction 13: H + HO2 <=> H2 + O2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[8];
  k_f = 11402.0 * exp(1.083 * logT - (278.672913260947) * invT);
  dlnkfdT = 1.083 * invT + (278.672913260947) * invT2;
  // reverse
  phi_r = sc[1] * sc[3];
  Kc =
    (kc_fast ? (ge[1] * inv_ge[8] * ge[3] * inv_ge[2])
             : exp(-g_RT[1] + g_RT[2] - g_RT[3] + g_RT[8]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[8]) + (h_RT[1] + h_RT[3]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q; // H2
  wdot[2] -= q; // H
  wdot[3] += q; // O2
  wdot[8] -= q; // HO2
  dqdci = -k_r * sc[3];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] -= dqdci;     // dwdot[H]/d[H2]
  J[el(at(30, 54, 54, 60, 60))] += dqdci;     // dwdot[O2]/d[H2]
  J[el(at(35, 189, 178, 182, 190))] -= dqdci; // dwdot[HO2]/d[H2]
  dqdci = +k_f * sc[8];
  J[el(at(55, 3, 3, 11, 10))] += dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(57, 55, 55, 61, 61))] += dqdci;     // dwdot[O2]/d[H]
  J[el(at(62, 190, 179, 183, 191))] -= dqdci; // dwdot[HO2]/d[H]
  dqdci = -k_r * sc[1];
  J[el(at(82, 4, 4, 12, 11))] += dqdci;       // dwdot[H2]/d[O2]
  J[el(at(83, 29, 29, 37, 38))] -= dqdci;     // dwdot[H]/d[O2]
  J[el(at(84, 56, 56, 62, 62))] += dqdci;     // dwdot[O2]/d[O2]
  J[el(at(89, 191, 180, 184, 192))] -= dqdci; // dwdot[HO2]/d[O2]
  dqdci = +k_f * sc[2];
  J[el(at(217, 9, 9, 17, 16))] += dqdci;       // dwdot[H2]/d[HO2]
  J[el(at(218, 34, 34, 42, 43))] -= dqdci;     // dwdot[H]/d[HO2]
  J[el(at(219, 61, 61, 67, 67))] += dqdci;     // dwdot[O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(705, 79, 76, 76, 76))] += dqdT;      // dwdot[O2]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT

  // reaction 14: HO2 + O <=> O2 + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[8];
  k_f = pele::physics::pack::splat<R>(32500000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[3] * sc[6];
  Kc =
    (kc_fast ? (ge[6] * inv_ge[8] * ge[3] * inv_ge[4])
             : exp(-g_RT[3] + g_RT[4] - g_RT[6] + g_RT[8]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[8]) + (h_RT[3] + h_RT[6]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] += q; // O2
  wdot[4] -= q; // O
  wdot[6] += q; // OH
  wdot[8] -= q; // HO2
  dqdci = -k_r * sc[6];
  J[el(at(84, 56, 56, 62, 62))] += dqdci;     // dwdot[O2]/d[O2]
  J[el(at(85, 83, 80, 87, 89))] -= dqdci;     // dwdot[O]/d[O2]
  J[el(at(87, 137, 134, 137, 143))] += dqdci; // dwdot[OH]/d[O2]
  J[el(at(89, 191, 180, 184, 192))] -= dqdci; // dwdot[HO2]/d[O2]
  dqdci = +k_f * sc[8];
  J[el(at(111, 57, 57, 63, 63))] += dqdci;     // dwdot[O2]/d[O]
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(114, 138, 135, 138, 144))] += dqdci; // dwdot[OH]/d[O]
  J[el(at(116, 192, 181, 185, 193))] -= dqdci; // dwdot[HO2]/d[O]
  dqdci = -k_r * sc[3];
  J[el(at(165, 59, 59, 65, 65))] += dqdci;     // dwdot[O2]/d[OH]
  J[el(at(166, 86, 83, 90, 92))] -= dqdci;     // dwdot[O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(170, 194, 183, 187, 195))] -= dqdci; // dwdot[HO2]/d[OH]
  dqdci = +k_f * sc[4];
  J[el(at(219, 61, 61, 67, 67))] += dqdci;     // dwdot[O2]/d[HO2]
  J[el(at(220, 88, 85, 92, 94))] -= dqdci;     // dwdot[O]/d[HO2]
  J[el(at(222, 142, 139, 142, 148))] += dqdci; // dwdot[OH]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(705, 79, 76, 76, 76))] += dqdT;      // dwdot[O2]/dT
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT

  // reaction 15: HO2 + OH <=> H2O + O2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[8];
  k_f = 7000000.0 * exp(-(-549.998821332811) * invT);
  dlnkfdT = (-549.998821332811) * invT2;
  // reverse
  phi_r = sc[3] * sc[5];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[3] * inv_ge[8] * ge[5])
             : exp(-g_RT[3] - g_RT[5] + g_RT[6] + g_RT[8]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[8]) + (h_RT[3] + h_RT[5]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] += q; // O2
  wdot[5] += q; // H2O
  wdot[6] -= q; // OH
  wdot[8] -= q; // HO2
  dqdci = -k_r * sc[5];
  J[el(at(84, 56, 56, 62, 62))] += dqdci;     // dwdot[O2]/d[O2]
  J[el(at(86, 110, 107, 112, 116))] += dqdci; // dwdot[H2O]/d[O2]
  J[el(at(87, 137, 134, 137, 143))] -= dqdci; // dwdot[OH]/d[O2]
  J[el(at(89, 191, 180, 184, 192))] -= dqdci; // dwdot[HO2]/d[O2]
  dqdci = -k_r * sc[3];
  J[el(at(138, 58, 58, 64, 64))] += dqdci;     // dwdot[O2]/d[H2O]
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(143, 193, 182, 186, 194))] -= dqdci; // dwdot[HO2]/d[H2O]
  dqdci = +k_f * sc[8];
  J[el(at(165, 59, 59, 65, 65))] += dqdci;     // dwdot[O2]/d[OH]
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(170, 194, 183, 187, 195))] -= dqdci; // dwdot[HO2]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(219, 61, 61, 67, 67))] += dqdci;     // dwdot[O2]/d[HO2]
  J[el(at(221, 115, 112, 117, 121))] += dqdci; // dwdot[H2O]/d[HO2]
  J[el(at(222, 142, 139, 142, 148))] -= dqdci; // dwdot[OH]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(705, 79, 76, 76, 76))] += dqdT;      // dwdot[O2]/dT
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT

  // reaction 16: HO2 + OH <=> H2O + O2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[8];
  k_f = 450000000.0 * exp(-(5499.98821332811) * invT);
  dlnkfdT = (5499.98821332811) * invT2;
  // reverse
  phi_r = sc[3] * sc[5];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[3] * inv_ge[8] * ge[5])
             : exp(-g_RT[3] - g_RT[5] + g_RT[6] + g_RT[8]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[8]) + (h_RT[3] + h_RT[5]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] += q; // O2
  wdot[5] += q; // H2O
  wdot[6] -= q; // OH
  wdot[8] -= q; // HO2
  dqdci = -k_r * sc[5];
  J[el(at(84, 56, 56, 62, 62))] += dqdci;     // dwdot[O2]/d[O2]
  J[el(at(86, 110, 107, 112, 116))] += dqdci; // dwdot[H2O]/d[O2]
  J[el(at(87, 137, 134, 137, 143))] -= dqdci; // dwdot[OH]/d[O2]
  J[el(at(89, 191, 180, 184, 192))] -= dqdci; // dwdot[HO2]/d[O2]
  dqdci = -k_r * sc[3];
  J[el(at(138, 58, 58, 64, 64))] += dqdci;     // dwdot[O2]/d[H2O]
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(143, 193, 182, 186, 194))] -= dqdci; // dwdot[HO2]/d[H2O]
  dqdci = +k_f * sc[8];
  J[el(at(165, 59, 59, 65, 65))] += dqdci;     // dwdot[O2]/d[OH]
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(170, 194, 183, 187, 195))] -= dqdci; // dwdot[HO2]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(219, 61, 61, 67, 67))] += dqdci;     // dwdot[O2]/d[HO2]
  J[el(at(221, 115, 112, 117, 121))] += dqdci; // dwdot[H2O]/d[HO2]
  J[el(at(222, 142, 139, 142, 148))] -= dqdci; // dwdot[OH]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(705, 79, 76, 76, 76))] += dqdT;      // dwdot[O2]/dT
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT

  // reaction 17: 2 HO2 <=> H2O2 + O2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = (sc[8] * sc[8]);
  k_f = 100000000.0 * exp(-(5555.98648301585) * invT);
  dlnkfdT = (5555.98648301585) * invT2;
  // reverse
  phi_r = sc[3] * sc[7];
  Kc =
    (kc_fast ? (ge[3] * inv_ge[8] * inv_ge[8] * ge[7])
             : exp(-g_RT[3] - g_RT[7] + 2.000000 * g_RT[8]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(2.000000 * h_RT[8]) + (h_RT[3] + h_RT[7]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] += q;     // O2
  wdot[7] += q;     // H2O2
  wdot[8] -= 2 * q; // HO2
  dqdci = -k_r * sc[7];
  J[el(at(84, 56, 56, 62, 62))] += dqdci;          // dwdot[O2]/d[O2]
  J[el(at(88, 164, 160, 161, 165))] += dqdci;      // dwdot[H2O2]/d[O2]
  J[el(at(89, 191, 180, 184, 192))] += -2 * dqdci; // dwdot[HO2]/d[O2]
  dqdci = -k_r * sc[3];
  J[el(at(192, 60, 60, 66, 66))] += dqdci;          // dwdot[O2]/d[H2O2]
  J[el(at(196, 168, 164, 165, 169))] += dqdci;      // dwdot[H2O2]/d[H2O2]
  J[el(at(197, 195, 184, 188, 196))] += -2 * dqdci; // dwdot[HO2]/d[H2O2]
  dqdci = +k_f * 2.000000 * sc[8];
  J[el(at(219, 61, 61, 67, 67))] += dqdci;          // dwdot[O2]/d[HO2]
  J[el(at(223, 169, 165, 166, 170))] += dqdci;      // dwdot[H2O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] += -2 * dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(705, 79, 76, 76, 76))] += dqdT;           // dwdot[O2]/dT
  J[el(at(709, 187, 176, 175, 179))] += dqdT;       // dwdot[H2O2]/dT
  J[el(at(710, 214, 203, 198, 206))] += -2 * dqdT;  // dwdot[HO2]/dT

  // reaction 18: 2 HO2 <=> H2O2 + O2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = (sc[8] * sc[8]);
  k_f = 190000.0 * exp(-(-708.996065137081) * invT);
  dlnkfdT = (-708.996065137081) * invT2;
  // reverse
  phi_r = sc[3] * sc[7];
  Kc =
    (kc_fast ? (ge[3] * inv_ge[8] * inv_ge[8] * ge[7])
             : exp(-g_RT[3] - g_RT[7] + 2.000000 * g_RT[8]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(2.000000 * h_RT[8]) + (h_RT[3] + h_RT[7]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] += q;     // O2
  wdot[7] += q;     // H2O2
  wdot[8] -= 2 * q; // HO2
  dqdci = -k_r * sc[7];
  J[el(at(84, 56, 56, 62, 62))] += dqdci;          // dwdot[O2]/d[O2]
  J[el(at(88, 164, 160, 161, 165))] += dqdci;      // dwdot[H2O2]/d[O2]
  J[el(at(89, 191, 180, 184, 192))] += -2 * dqdci; // dwdot[HO2]/d[O2]
  dqdci = -k_r * sc[3];
  J[el(at(192, 60, 60, 66, 66))] += dqdci;          // dwdot[O2]/d[H2O2]
  J[el(at(196, 168, 164, 165, 169))] += dqdci;      // dwdot[H2O2]/d[H2O2]
  J[el(at(197, 195, 184, 188, 196))] += -2 * dqdci; // dwdot[HO2]/d[H2O2]
  dqdci = +k_f * 2.000000 * sc[8];
  J[el(at(219, 61, 61, 67, 67))] += dqdci;          // dwdot[O2]/d[HO2]
  J[el(at(223, 169, 165, 166, 170))] += dqdci;      // dwdot[H2O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] += -2 * dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(705, 79, 76, 76, 76))] += dqdT;           // dwdot[O2]/dT
  J[el(at(709, 187, 176, 175, 179))] += dqdT;       // dwdot[H2O2]/dT
  J[el(at(710, 214, 203, 198, 206))] += -2 * dqdT;  // dwdot[HO2]/dT

  // reaction 21: CO + OH <=> CO2 + H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[9];
  k_f = 0.07015 * exp(2.053 * logT - (-178.995188065511) * invT);
  dlnkfdT = 2.053 * invT + (-178.995188065511) * invT2;
  // reverse
  phi_r = sc[2] * sc[10];
  Kc =
    (kc_fast ? (inv_ge[6] * inv_ge[9] * ge[10] * ge[2])
             : exp(-g_RT[2] + g_RT[6] + g_RT[9] - g_RT[10]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[9]) + (h_RT[2] + h_RT[10]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[6] -= q;  // OH
  wdot[9] -= q;  // CO
  wdot[10] += q; // CO2
  dqdci = -k_r * sc[10];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(60, 136, 133, 136, 142))] -= dqdci; // dwdot[OH]/d[H]
  J[el(at(63, 217, 206, 208, 218))] -= dqdci; // dwdot[CO]/d[H]
  J[el(at(64, 244, 231, 229, 237))] += dqdci; // dwdot[CO2]/d[H]
  dqdci = +k_f * sc[9];
  J[el(at(164, 32, 32, 40, 41))] += dqdci;     // dwdot[H]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(171, 221, 210, 212, 222))] -= dqdci; // dwdot[CO]/d[OH]
  J[el(at(172, 248, 234, 233, 240))] += dqdci; // dwdot[CO2]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(245, 35, 35, 43, 44))] += dqdci;     // dwdot[H]/d[CO]
  J[el(at(249, 143, 140, 143, 149))] -= dqdci; // dwdot[OH]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] -= dqdci; // dwdot[CO]/d[CO]
  J[el(at(253, 251, 236, 236, 242))] += dqdci; // dwdot[CO2]/d[CO]
  dqdci = -k_r * sc[2];
  J[el(at(272, 36, 36, 44, 30))] += dqdci;     // dwdot[H]/d[CO2]
  J[el(at(276, 144, 141, 144, 135))] -= dqdci; // dwdot[OH]/d[CO2]
  J[el(at(279, 225, 214, 216, 211))] -= dqdci; // dwdot[CO]/d[CO2]
  J[el(at(280, 252, 237, 237, 234))] += dqdci; // dwdot[CO2]/d[CO2]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(711, 241, 230, 223, 233))] -= dqdT;  // dwdot[CO]/dT
  J[el(at(712, 268, 245, 244, 248))] += dqdT;  // dwdot[CO2]/dT

  // reaction 22: CO + OH <=> CO2 + H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[9];
  k_f = 5757000.0 * exp(-0.664 * logT - (166.96824121489) * invT);
  dlnkfdT = -0.664 * invT + (166.96824121489) * invT2;
  // reverse
  phi_r = sc[2] * sc[10];
  Kc =
    (kc_fast ? (inv_ge[6] * inv_ge[9] * ge[10] * ge[2])
             : exp(-g_RT[2] + g_RT[6] + g_RT[9] - g_RT[10]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[9]) + (h_RT[2] + h_RT[10]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[6] -= q;  // OH
  wdot[9] -= q;  // CO
  wdot[10] += q; // CO2
  dqdci = -k_r * sc[10];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(60, 136, 133, 136, 142))] -= dqdci; // dwdot[OH]/d[H]
  J[el(at(63, 217, 206, 208, 218))] -= dqdci; // dwdot[CO]/d[H]
  J[el(at(64, 244, 231, 229, 237))] += dqdci; // dwdot[CO2]/d[H]
  dqdci = +k_f * sc[9];
  J[el(at(164, 32, 32, 40, 41))] += dqdci;     // dwdot[H]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(171, 221, 210, 212, 222))] -= dqdci; // dwdot[CO]/d[OH]
  J[el(at(172, 248, 234, 233, 240))] += dqdci; // dwdot[CO2]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(245, 35, 35, 43, 44))] += dqdci;     // dwdot[H]/d[CO]
  J[el(at(249, 143, 140, 143, 149))] -= dqdci; // dwdot[OH]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] -= dqdci; // dwdot[CO]/d[CO]
  J[el(at(253, 251, 236, 236, 242))] += dqdci; // dwdot[CO2]/d[CO]
  dqdci = -k_r * sc[2];
  J[el(at(272, 36, 36, 44, 30))] += dqdci;     // dwdot[H]/d[CO2]
  J[el(at(276, 144, 141, 144, 135))] -= dqdci; // dwdot[OH]/d[CO2]
  J[el(at(279, 225, 214, 216, 211))] -= dqdci; // dwdot[CO]/d[CO2]
  J[el(at(280, 252, 237, 237, 234))] += dqdci; // dwdot[CO2]/d[CO2]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(711, 241, 230, 223, 233))] -= dqdT;  // dwdot[CO]/dT
  J[el(at(712, 268, 245, 244, 248))] += dqdT;  // dwdot[CO2]/dT

  // reaction 23: CO + HO2 <=> CO2 + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[8] * sc[9];
  k_f = 0.157 * exp(2.18 * logT - (9027.75843096786) * invT);
  dlnkfdT = 2.18 * invT + (9027.75843096786) * invT2;
  // reverse
  phi_r = sc[6] * sc[10];
  Kc =
    (kc_fast ? (ge[6] * inv_ge[8] * inv_ge[9] * ge[10])
             : exp(-g_RT[6] + g_RT[8] + g_RT[9] - g_RT[10]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[8] + h_RT[9]) + (h_RT[6] + h_RT[10]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[6] += q;  // OH
  wdot[8] -= q;  // HO2
  wdot[9] -= q;  // CO
  wdot[10] += q; // CO2
  dqdci = -k_r * sc[10];
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(170, 194, 183, 187, 195))] -= dqdci; // dwdot[HO2]/d[OH]
  J[el(at(171, 221, 210, 212, 222))] -= dqdci; // dwdot[CO]/d[OH]
  J[el(at(172, 248, 234, 233, 240))] += dqdci; // dwdot[CO2]/d[OH]
  dqdci = +k_f * sc[9];
  J[el(at(222, 142, 139, 142, 148))] += dqdci; // dwdot[OH]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(225, 223, 212, 214, 224))] -= dqdci; // dwdot[CO]/d[HO2]
  J[el(at(226, 250, 235, 235, 241))] += dqdci; // dwdot[CO2]/d[HO2]
  dqdci = +k_f * sc[8];
  J[el(at(249, 143, 140, 143, 149))] += dqdci; // dwdot[OH]/d[CO]
  J[el(at(251, 197, 186, 190, 198))] -= dqdci; // dwdot[HO2]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] -= dqdci; // dwdot[CO]/d[CO]
  J[el(at(253, 251, 236, 236, 242))] += dqdci; // dwdot[CO2]/d[CO]
  dqdci = -k_r * sc[6];
  J[el(at(276, 144, 141, 144, 135))] += dqdci; // dwdot[OH]/d[CO2]
  J[el(at(278, 198, 187, 191, 184))] -= dqdci; // dwdot[HO2]/d[CO2]
  J[el(at(279, 225, 214, 216, 211))] -= dqdci; // dwdot[CO]/d[CO2]
  J[el(at(280, 252, 237, 237, 234))] += dqdci; // dwdot[CO2]/d[CO2]
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT
  J[el(at(711, 241, 230, 223, 233))] -= dqdT;  // dwdot[CO]/dT
  J[el(at(712, 268, 245, 244, 248))] += dqdT;  // dwdot[CO2]/dT

  // reaction 25: CH4 + H <=> CH3 + H2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[11];
  k_f = 0.614 * exp(2.5 * logT - (4824.36566765267) * invT);
  dlnkfdT = 2.5 * invT + (4824.36566765267) * invT2;
  // reverse
  phi_r = sc[1] * sc[12];
  Kc =
    (kc_fast ? (ge[1] * inv_ge[11] * inv_ge[2] * ge[12])
             : exp(-g_RT[1] + g_RT[2] + g_RT[11] - g_RT[12]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[11]) + (h_RT[1] + h_RT[12]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[2] -= q;  // H
  wdot[11] -= q; // CH4
  wdot[12] += q; // CH3
  dqdci = -k_r * sc[12];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] -= dqdci;     // dwdot[H]/d[H2]
  J[el(at(38, 270, 246, 249, 254))] -= dqdci; // dwdot[CH4]/d[H2]
  J[el(at(39, 297, 266, 270, 281))] += dqdci; // dwdot[CH3]/d[H2]
  dqdci = +k_f * sc[11];
  J[el(at(55, 3, 3, 11, 10))] += dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(65, 271, 247, 250, 255))] -= dqdci; // dwdot[CH4]/d[H]
  J[el(at(66, 298, 267, 271, 282))] += dqdci; // dwdot[CH3]/d[H]
  dqdci = +k_f * sc[2];
  J[el(at(298, 11, 11, 20, 7))] += dqdci;      // dwdot[H2]/d[CH4]
  J[el(at(299, 37, 37, 45, 34))] -= dqdci;     // dwdot[H]/d[CH4]
  J[el(at(308, 280, 255, 259, 252))] -= dqdci; // dwdot[CH4]/d[CH4]
  J[el(at(309, 307, 276, 280, 279))] += dqdci; // dwdot[CH3]/d[CH4]
  dqdci = -k_r * sc[1];
  J[el(at(325, 12, 12, 21, 18))] += dqdci;     // dwdot[H2]/d[CH3]
  J[el(at(326, 38, 38, 46, 45))] -= dqdci;     // dwdot[H]/d[CH3]
  J[el(at(335, 281, 256, 260, 263))] -= dqdci; // dwdot[CH4]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] += dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(713, 295, 264, 265, 270))] -= dqdT;  // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] += dqdT;  // dwdot[CH3]/dT

  // reaction 26: CH4 + O <=> CH3 + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[11];
  k_f = 1020.0 * exp(1.5 * logT - (4327.68798808939) * invT);
  dlnkfdT = 1.5 * invT + (4327.68798808939) * invT2;
  // reverse
  phi_r = sc[6] * sc[12];
  Kc =
    (kc_fast ? (ge[6] * inv_ge[11] * inv_ge[4] * ge[12])
             : exp(g_RT[4] - g_RT[6] + g_RT[11] - g_RT[12]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[11]) + (h_RT[6] + h_RT[12]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[4] -= q;  // O
  wdot[6] += q;  // OH
  wdot[11] -= q; // CH4
  wdot[12] += q; // CH3
  dqdci = +k_f * sc[11];
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(114, 138, 135, 138, 144))] += dqdci; // dwdot[OH]/d[O]
  J[el(at(119, 273, 249, 252, 257))] -= dqdci; // dwdot[CH4]/d[O]
  J[el(at(120, 300, 269, 273, 284))] += dqdci; // dwdot[CH3]/d[O]
  dqdci = -k_r * sc[12];
  J[el(at(166, 86, 83, 90, 92))] -= dqdci;     // dwdot[O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(173, 275, 251, 254, 259))] -= dqdci; // dwdot[CH4]/d[OH]
  J[el(at(174, 302, 271, 275, 286))] += dqdci; // dwdot[CH3]/d[OH]
  dqdci = +k_f * sc[4];
  J[el(at(301, 91, 88, 95, 85))] -= dqdci;     // dwdot[O]/d[CH4]
  J[el(at(303, 145, 142, 145, 139))] += dqdci; // dwdot[OH]/d[CH4]
  J[el(at(308, 280, 255, 259, 252))] -= dqdci; // dwdot[CH4]/d[CH4]
  J[el(at(309, 307, 276, 280, 279))] += dqdci; // dwdot[CH3]/d[CH4]
  dqdci = -k_r * sc[6];
  J[el(at(328, 92, 89, 96, 96))] -= dqdci;     // dwdot[O]/d[CH3]
  J[el(at(330, 146, 143, 146, 150))] += dqdci; // dwdot[OH]/d[CH3]
  J[el(at(335, 281, 256, 260, 263))] -= dqdci; // dwdot[CH4]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] += dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(713, 295, 264, 265, 270))] -= dqdT;  // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] += dqdT;  // dwdot[CH3]/dT

  // reaction 27: CH4 + OH <=> CH3 + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[11];
  k_f = 0.0583 * exp(2.6 * logT - (1102.0507783623) * invT);
  dlnkfdT = 2.6 * invT + (1102.0507783623) * invT2;
  // reverse
  phi_r = sc[5] * sc[12];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[12] * ge[5] * inv_ge[11])
             : exp(-g_RT[5] + g_RT[6] + g_RT[11] - g_RT[12]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[11]) + (h_RT[5] + h_RT[12]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[5] += q;  // H2O
  wdot[6] -= q;  // OH
  wdot[11] -= q; // CH4
  wdot[12] += q; // CH3
  dqdci = -k_r * sc[12];
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(146, 274, 250, 253, 258))] -= dqdci; // dwdot[CH4]/d[H2O]
  J[el(at(147, 301, 270, 274, 285))] += dqdci; // dwdot[CH3]/d[H2O]
  dqdci = +k_f * sc[11];
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(173, 275, 251, 254, 259))] -= dqdci; // dwdot[CH4]/d[OH]
  J[el(at(174, 302, 271, 275, 286))] += dqdci; // dwdot[CH3]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(302, 118, 115, 120, 112))] += dqdci; // dwdot[H2O]/d[CH4]
  J[el(at(303, 145, 142, 145, 139))] -= dqdci; // dwdot[OH]/d[CH4]
  J[el(at(308, 280, 255, 259, 252))] -= dqdci; // dwdot[CH4]/d[CH4]
  J[el(at(309, 307, 276, 280, 279))] += dqdci; // dwdot[CH3]/d[CH4]
  dqdci = -k_r * sc[5];
  J[el(at(329, 119, 116, 121, 123))] += dqdci; // dwdot[H2O]/d[CH3]
  J[el(at(330, 146, 143, 146, 150))] -= dqdci; // dwdot[OH]/d[CH3]
  J[el(at(335, 281, 256, 260, 263))] -= dqdci; // dwdot[CH4]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] += dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(713, 295, 264, 265, 270))] -= dqdT;  // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] += dqdT;  // dwdot[CH3]/dT

  // reaction 28: CH4 + HO2 <=> CH3 + H2O2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[8] * sc[11];
  k_f = 1.13e-05 * exp(3.74 * logT - (10572.6423988091) * invT);
  dlnkfdT = 3.74 * invT + (10572.6423988091) * invT2;
  // reverse
  phi_r = sc[7] * sc[12];
  Kc =
    (kc_fast ? (inv_ge[8] * ge[12] * ge[7] * inv_ge[11])
             : exp(-g_RT[7] + g_RT[8] + g_RT[11] - g_RT[12]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[8] + h_RT[11]) + (h_RT[7] + h_RT[12]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[7] += q;  // H2O2
  wdot[8] -= q;  // HO2
  wdot[11] -= q; // CH4
  wdot[12] += q; // CH3
  dqdci = -k_r * sc[12];
  J[el(at(196, 168, 164, 165, 169))] += dqdci; // dwdot[H2O2]/d[H2O2]
  J[el(at(197, 195, 184, 188, 196))] -= dqdci; // dwdot[HO2]/d[H2O2]
  J[el(at(200, 276, 252, 255, 260))] -= dqdci; // dwdot[CH4]/d[H2O2]
  J[el(at(201, 303, 272, 276, 287))] += dqdci; // dwdot[CH3]/d[H2O2]
  dqdci = +k_f * sc[11];
  J[el(at(223, 169, 165, 166, 170))] += dqdci; // dwdot[H2O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(227, 277, 253, 256, 261))] -= dqdci; // dwdot[CH4]/d[HO2]
  J[el(at(228, 304, 273, 277, 288))] += dqdci; // dwdot[CH3]/d[HO2]
  dqdci = +k_f * sc[8];
  J[el(at(304, 172, 167, 169, 161))] += dqdci; // dwdot[H2O2]/d[CH4]
  J[el(at(305, 199, 188, 192, 188))] -= dqdci; // dwdot[HO2]/d[CH4]
  J[el(at(308, 280, 255, 259, 252))] -= dqdci; // dwdot[CH4]/d[CH4]
  J[el(at(309, 307, 276, 280, 279))] += dqdci; // dwdot[CH3]/d[CH4]
  dqdci = -k_r * sc[7];
  J[el(at(331, 173, 168, 170, 172))] += dqdci; // dwdot[H2O2]/d[CH3]
  J[el(at(332, 200, 189, 193, 199))] -= dqdci; // dwdot[HO2]/d[CH3]
  J[el(at(335, 281, 256, 260, 263))] -= dqdci; // dwdot[CH4]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] += dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(709, 187, 176, 175, 179))] += dqdT;  // dwdot[H2O2]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT
  J[el(at(713, 295, 264, 265, 270))] -= dqdT;  // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] += dqdT;  // dwdot[CH3]/dT

  // reaction 29: CH3 + HO2 <=> CH4 + O2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[8] * sc[12];
  k_f = 0.116 * exp(2.23 * logT - (-1520.72943023327) * invT);
  dlnkfdT = 2.23 * invT + (-1520.72943023327) * invT2;
  // reverse
  phi_r = sc[3] * sc[11];
  Kc =
    (kc_fast ? (ge[3] * inv_ge[8] * inv_ge[12] * ge[11])
             : exp(-g_RT[3] + g_RT[8] - g_RT[11] + g_RT[12]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[8] + h_RT[12]) + (h_RT[3] + h_RT[11]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] += q;  // O2
  wdot[8] -= q;  // HO2
  wdot[11] += q; // CH4
  wdot[12] -= q; // CH3
  dqdci = -k_r * sc[11];
  J[el(at(84, 56, 56, 62, 62))] += dqdci;     // dwdot[O2]/d[O2]
  J[el(at(89, 191, 180, 184, 192))] -= dqdci; // dwdot[HO2]/d[O2]
  J[el(at(92, 272, 248, 251, 256))] += dqdci; // dwdot[CH4]/d[O2]
  J[el(at(93, 299, 268, 272, 283))] -= dqdci; // dwdot[CH3]/d[O2]
  dqdci = +k_f * sc[12];
  J[el(at(219, 61, 61, 67, 67))] += dqdci;     // dwdot[O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(227, 277, 253, 256, 261))] += dqdci; // dwdot[CH4]/d[HO2]
  J[el(at(228, 304, 273, 277, 288))] -= dqdci; // dwdot[CH3]/d[HO2]
  dqdci = -k_r * sc[3];
  J[el(at(300, 64, 63, 70, 58))] += dqdci;     // dwdot[O2]/d[CH4]
  J[el(at(305, 199, 188, 192, 188))] -= dqdci; // dwdot[HO2]/d[CH4]
  J[el(at(308, 280, 255, 259, 252))] += dqdci; // dwdot[CH4]/d[CH4]
  J[el(at(309, 307, 276, 280, 279))] -= dqdci; // dwdot[CH3]/d[CH4]
  dqdci = +k_f * sc[8];
  J[el(at(327, 65, 64, 71, 69))] += dqdci;     // dwdot[O2]/d[CH3]
  J[el(at(332, 200, 189, 193, 199))] -= dqdci; // dwdot[HO2]/d[CH3]
  J[el(at(335, 281, 256, 260, 263))] += dqdci; // dwdot[CH4]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(705, 79, 76, 76, 76))] += dqdT;      // dwdot[O2]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT
  J[el(at(713, 295, 264, 265, 270))] += dqdT;  // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT

  // reaction 30: CH2 + CH4 <=> 2 CH3
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[11] * sc[13];
  k_f = 2.46 * (T * T) * exp(-(4161.62554203479) * invT);
  dlnkfdT = 2 * invT + (4161.62554203479) * invT2;
  // reverse
  phi_r = (sc[12] * sc[12]);
  Kc =
    (kc_fast ? (ge[12] * ge[12] * inv_ge[13] * inv_ge[11])
             : exp(g_RT[11] - 2.000000 * g_RT[12] + g_RT[13]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[11] + h_RT[13]) + (2.000000 * h_RT[12]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[11] -= q;     // CH4
  wdot[12] += 2 * q; // CH3
  wdot[13] -= q;     // CH2
  dqdci = +k_f * sc[13];
  J[el(at(308, 280, 255, 259, 252))] -= dqdci;     // dwdot[CH4]/d[CH4]
  J[el(at(309, 307, 276, 280, 279))] += 2 * dqdci; // dwdot[CH3]/d[CH4]
  J[el(at(310, 334, 301, 302, 303))] -= dqdci;     // dwdot[CH2]/d[CH4]
  dqdci = -k_r * 2.000000 * sc[12];
  J[el(at(335, 281, 256, 260, 263))] -= dqdci;     // dwdot[CH4]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] += 2 * dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(337, 335, 302, 303, 314))] -= dqdci;     // dwdot[CH2]/d[CH3]
  dqdci = +k_f * sc[11];
  J[el(at(362, 282, 257, 246, 264))] -= dqdci;     // dwdot[CH4]/d[CH2]
  J[el(at(363, 309, 278, 267, 291))] += 2 * dqdci; // dwdot[CH3]/d[CH2]
  J[el(at(364, 336, 303, 289, 315))] -= dqdci;     // dwdot[CH2]/d[CH2]
  J[el(at(713, 295, 264, 265, 270))] -= dqdT;      // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] += 2 * dqdT;  // dwdot[CH3]/dT
  J[el(at(715, 349, 308, 308, 321))] -= dqdT;      // dwdot[CH2]/dT

  // reaction 31: CH2(S) + N2 <=> CH2 + N2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[0] * sc[14];
  k_f = 15000000.0 * exp(-(301.93172009926) * invT);
  dlnkfdT = (301.93172009926) * invT2;
  // reverse
  phi_r = sc[0] * sc[13];
  Kc = (kc_fast ? (ge[13] * inv_ge[14]) : exp(-g_RT[13] + g_RT[14]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[0] + h_RT[14]) + (h_RT[0] + h_RT[13]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[13] += q; // CH2
  wdot[14] -= q; // CH2(S)
  dqdci = +k_f * sc[14] - k_r * sc[13];
  J[el(at(13, 323, 292, 287, 298))] += dqdci; // dwdot[CH2]/d[N2]
  J[el(at(14, 350, 309, 309, 322))] -= dqdci; // dwdot[CH2(S)]/d[N2]
  dqdci = -k_r * sc[0];
  J[el(at(364, 336, 303, 289, 315))] += dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(365, 363, 320, 311, 339))] -= dqdci; // dwdot[CH2(S)]/d[CH2]
  dqdci = +k_f * sc[0];
  J[el(at(391, 337, 304, 290, 316))] += dqdci; // dwdot[CH2]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(715, 349, 308, 308, 321))] += dqdT;  // dwdot[CH2]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;  // dwdot[CH2(S)]/dT

  // reaction 32: CH2(S) + H2O <=> CH2 + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[5] * sc[14];
  k_f = pele::physics::pack::splat<R>(30000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[5] * sc[13];
  Kc = (kc_fast ? (ge[13] * inv_ge[14]) : exp(-g_RT[13] + g_RT[14]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[5] + h_RT[14]) + (h_RT[5] + h_RT[13]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[13] += q; // CH2
  wdot[14] -= q; // CH2(S)
  dqdci = +k_f * sc[14] - k_r * sc[13];
  J[el(at(148, 328, 297, 296, 309))] += dqdci; // dwdot[CH2]/d[H2O]
  J[el(at(149, 355, 314, 318, 333))] -= dqdci; // dwdot[CH2(S)]/d[H2O]
  dqdci = -k_r * sc[5];
  J[el(at(364, 336, 303, 289, 315))] += dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(365, 363, 320, 311, 339))] -= dqdci; // dwdot[CH2(S)]/d[CH2]
  dqdci = +k_f * sc[5];
  J[el(at(391, 337, 304, 290, 316))] += dqdci; // dwdot[CH2]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(715, 349, 308, 308, 321))] += dqdT;  // dwdot[CH2]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;  // dwdot[CH2(S)]/dT

  // reaction 33: CH2(S) + CO <=> CH2 + CO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[9] * sc[14];
  k_f = pele::physics::pack::splat<R>(9000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[9] * sc[13];
  Kc = (kc_fast ? (ge[13] * inv_ge[14]) : exp(-g_RT[13] + g_RT[14]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[9] + h_RT[14]) + (h_RT[9] + h_RT[13]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[13] += q; // CH2
  wdot[14] -= q; // CH2(S)
  dqdci = +k_f * sc[14] - k_r * sc[13];
  J[el(at(256, 332, 299, 300, 313))] += dqdci; // dwdot[CH2]/d[CO]
  J[el(at(257, 359, 316, 322, 337))] -= dqdci; // dwdot[CH2(S)]/d[CO]
  dqdci = -k_r * sc[9];
  J[el(at(364, 336, 303, 289, 315))] += dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(365, 363, 320, 311, 339))] -= dqdci; // dwdot[CH2(S)]/d[CH2]
  dqdci = +k_f * sc[9];
  J[el(at(391, 337, 304, 290, 316))] += dqdci; // dwdot[CH2]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(715, 349, 308, 308, 321))] += dqdT;  // dwdot[CH2]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;  // dwdot[CH2(S)]/dT

  // reaction 34: CH2(S) + CO2 <=> CH2 + CO2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[10] * sc[14];
  k_f = pele::physics::pack::splat<R>(7000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[10] * sc[13];
  Kc = (kc_fast ? (ge[13] * inv_ge[14]) : exp(-g_RT[13] + g_RT[14]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[10] + h_RT[14]) + (h_RT[10] + h_RT[13]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[13] += q; // CH2
  wdot[14] -= q; // CH2(S)
  dqdci = +k_f * sc[14] - k_r * sc[13];
  J[el(at(283, 333, 300, 301, 299))] += dqdci; // dwdot[CH2]/d[CO2]
  J[el(at(284, 360, 317, 323, 323))] -= dqdci; // dwdot[CH2(S)]/d[CO2]
  dqdci = -k_r * sc[10];
  J[el(at(364, 336, 303, 289, 315))] += dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(365, 363, 320, 311, 339))] -= dqdci; // dwdot[CH2(S)]/d[CH2]
  dqdci = +k_f * sc[10];
  J[el(at(391, 337, 304, 290, 316))] += dqdci; // dwdot[CH2]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(715, 349, 308, 308, 321))] += dqdT;  // dwdot[CH2]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;  // dwdot[CH2(S)]/dT

  // reaction 35: CH2(S) + O2 => CO + H + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[14];
  k_f = pele::physics::pack::splat<R>(28000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // rate of progress
  q = k_f * phi_f;
  dqdT = dlnkfdT * k_f * phi_f;
  // update wdot
  wdot[2] += q;  // H
  wdot[3] -= q;  // O2
  wdot[6] += q;  // OH
  wdot[9] += q;  // CO
  wdot[14] -= q; // CH2(S)
  dqdci = +k_f * sc[14];
  J[el(at(83, 29, 29, 37, 38))] += dqdci;     // dwdot[H]/d[O2]
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;     // dwdot[O2]/d[O2]
  J[el(at(87, 137, 134, 137, 143))] += dqdci; // dwdot[OH]/d[O2]
  J[el(at(90, 218, 207, 209, 219))] += dqdci; // dwdot[CO]/d[O2]
  J[el(at(95, 353, 312, 316, 331))] -= dqdci; // dwdot[CH2(S)]/d[O2]
  dqdci = +k_f * sc[3];
  J[el(at(380, 40, 40, 33, 47))] += dqdci;     // dwdot[H]/d[CH2(S)]
  J[el(at(381, 67, 66, 58, 71))] -= dqdci;     // dwdot[O2]/d[CH2(S)]
  J[el(at(384, 148, 145, 133, 152))] += dqdci; // dwdot[OH]/d[CH2(S)]
  J[el(at(387, 229, 218, 205, 228))] += dqdci; // dwdot[CO]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;  // dwdot[CH2(S)]/dT

  // reaction 36: CH2(S) + O2 <=> CO + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[14];
  k_f = pele::physics::pack::splat<R>(12000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[5] * sc[9];
  Kc =
    (kc_fast ? (inv_ge[3] * ge[9] * ge[5] * inv_ge[14])
             : exp(g_RT[3] - g_RT[5] - g_RT[9] + g_RT[14]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[3] + h_RT[14]) + (h_RT[5] + h_RT[9]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[5] += q;  // H2O
  wdot[9] += q;  // CO
  wdot[14] -= q; // CH2(S)
  dqdci = +k_f * sc[14];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;     // dwdot[O2]/d[O2]
  J[el(at(86, 110, 107, 112, 116))] += dqdci; // dwdot[H2O]/d[O2]
  J[el(at(90, 218, 207, 209, 219))] += dqdci; // dwdot[CO]/d[O2]
  J[el(at(95, 353, 312, 316, 331))] -= dqdci; // dwdot[CH2(S)]/d[O2]
  dqdci = -k_r * sc[9];
  J[el(at(138, 58, 58, 64, 64))] -= dqdci;     // dwdot[O2]/d[H2O]
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(144, 220, 209, 211, 221))] += dqdci; // dwdot[CO]/d[H2O]
  J[el(at(149, 355, 314, 318, 333))] -= dqdci; // dwdot[CH2(S)]/d[H2O]
  dqdci = -k_r * sc[5];
  J[el(at(246, 62, 62, 68, 68))] -= dqdci;     // dwdot[O2]/d[CO]
  J[el(at(248, 116, 113, 118, 122))] += dqdci; // dwdot[H2O]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(257, 359, 316, 322, 337))] -= dqdci; // dwdot[CH2(S)]/d[CO]
  dqdci = +k_f * sc[3];
  J[el(at(381, 67, 66, 58, 71))] -= dqdci;     // dwdot[O2]/d[CH2(S)]
  J[el(at(383, 121, 118, 108, 125))] += dqdci; // dwdot[H2O]/d[CH2(S)]
  J[el(at(387, 229, 218, 205, 228))] += dqdci; // dwdot[CO]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;  // dwdot[CH2(S)]/dT

  // reaction 37: CH2(S) + O <=> CO + H2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[14];
  k_f = pele::physics::pack::splat<R>(15000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[1] * sc[9];
  Kc =
    (kc_fast ? (ge[1] * ge[9] * inv_ge[4] * inv_ge[14])
             : exp(-g_RT[1] + g_RT[4] - g_RT[9] + g_RT[14]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[14]) + (h_RT[1] + h_RT[9]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[4] -= q;  // O
  wdot[9] += q;  // CO
  wdot[14] -= q; // CH2(S)
  dqdci = -k_r * sc[9];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(31, 81, 78, 85, 87))] -= dqdci;     // dwdot[O]/d[H2]
  J[el(at(36, 216, 205, 207, 217))] += dqdci; // dwdot[CO]/d[H2]
  J[el(at(41, 351, 310, 314, 329))] -= dqdci; // dwdot[CH2(S)]/d[H2]
  dqdci = +k_f * sc[14];
  J[el(at(109, 5, 5, 13, 12))] += dqdci;       // dwdot[H2]/d[O]
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(117, 219, 208, 210, 220))] += dqdci; // dwdot[CO]/d[O]
  J[el(at(122, 354, 313, 317, 332))] -= dqdci; // dwdot[CH2(S)]/d[O]
  dqdci = -k_r * sc[1];
  J[el(at(244, 10, 10, 18, 17))] += dqdci;     // dwdot[H2]/d[CO]
  J[el(at(247, 89, 86, 93, 95))] -= dqdci;     // dwdot[O]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(257, 359, 316, 322, 337))] -= dqdci; // dwdot[CH2(S)]/d[CO]
  dqdci = +k_f * sc[4];
  J[el(at(379, 14, 14, 8, 20))] += dqdci;      // dwdot[H2]/d[CH2(S)]
  J[el(at(382, 94, 91, 83, 98))] -= dqdci;     // dwdot[O]/d[CH2(S)]
  J[el(at(387, 229, 218, 205, 228))] += dqdci; // dwdot[CO]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;  // dwdot[CH2(S)]/dT

  // reaction 38: CH2(S) + O <=> H + HCO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[14];
  k_f = pele::physics::pack::splat<R>(15000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[2] * sc[21];
  Kc =
    (kc_fast ? (ge[21] * ge[2] * inv_ge[4] * inv_ge[14])
             : exp(-g_RT[2] + g_RT[4] + g_RT[14] - g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[14]) + (h_RT[2] + h_RT[21]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[4] -= q;  // O
  wdot[14] -= q; // CH2(S)
  wdot[21] += q; // HCO
  dqdci = -k_r * sc[21];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(58, 82, 79, 86, 88))] -= dqdci;     // dwdot[O]/d[H]
  J[el(at(68, 352, 311, 315, 330))] -= dqdci; // dwdot[CH2(S)]/d[H]
  J[el(at(75, 514, 436, 455, 487))] += dqdci; // dwdot[HCO]/d[H]
  dqdci = +k_f * sc[14];
  J[el(at(110, 30, 30, 38, 39))] += dqdci;     // dwdot[H]/d[O]
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(122, 354, 313, 317, 332))] -= dqdci; // dwdot[CH2(S)]/d[O]
  J[el(at(129, 516, 438, 457, 489))] += dqdci; // dwdot[HCO]/d[O]
  dqdci = +k_f * sc[4];
  J[el(at(380, 40, 40, 33, 47))] += dqdci;     // dwdot[H]/d[CH2(S)]
  J[el(at(382, 94, 91, 83, 98))] -= dqdci;     // dwdot[O]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(399, 526, 448, 452, 497))] += dqdci; // dwdot[HCO]/d[CH2(S)]
  dqdci = -k_r * sc[2];
  J[el(at(569, 47, 47, 50, 49))] += dqdci;     // dwdot[H]/d[HCO]
  J[el(at(571, 101, 98, 100, 100))] -= dqdci;  // dwdot[O]/d[HCO]
  J[el(at(581, 371, 325, 329, 342))] -= dqdci; // dwdot[CH2(S)]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] += dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;  // dwdot[CH2(S)]/dT
  J[el(at(723, 538, 460, 470, 502))] += dqdT;  // dwdot[HCO]/dT

  // reaction 39: CH2(S) + H2 <=> CH3 + H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[1] * sc[14];
  k_f = pele::physics::pack::splat<R>(70000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[2] * sc[12];
  Kc =
    (kc_fast ? (inv_ge[1] * ge[12] * inv_ge[14] * ge[2])
             : exp(g_RT[1] - g_RT[2] - g_RT[12] + g_RT[14]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[1] + h_RT[14]) + (h_RT[2] + h_RT[12]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] -= q;  // H2
  wdot[2] += q;  // H
  wdot[12] += q; // CH3
  wdot[14] -= q; // CH2(S)
  dqdci = +k_f * sc[14];
  J[el(at(28, 2, 2, 10, 9))] -= dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] += dqdci;     // dwdot[H]/d[H2]
  J[el(at(39, 297, 266, 270, 281))] += dqdci; // dwdot[CH3]/d[H2]
  J[el(at(41, 351, 310, 314, 329))] -= dqdci; // dwdot[CH2(S)]/d[H2]
  dqdci = -k_r * sc[12];
  J[el(at(55, 3, 3, 11, 10))] -= dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(66, 298, 267, 271, 282))] += dqdci; // dwdot[CH3]/d[H]
  J[el(at(68, 352, 311, 315, 330))] -= dqdci; // dwdot[CH2(S)]/d[H]
  dqdci = -k_r * sc[2];
  J[el(at(325, 12, 12, 21, 18))] -= dqdci;     // dwdot[H2]/d[CH3]
  J[el(at(326, 38, 38, 46, 45))] += dqdci;     // dwdot[H]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] += dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(338, 362, 319, 325, 338))] -= dqdci; // dwdot[CH2(S)]/d[CH3]
  dqdci = +k_f * sc[1];
  J[el(at(379, 14, 14, 8, 20))] -= dqdci;      // dwdot[H2]/d[CH2(S)]
  J[el(at(380, 40, 40, 33, 47))] += dqdci;     // dwdot[H]/d[CH2(S)]
  J[el(at(390, 310, 279, 268, 292))] += dqdci; // dwdot[CH3]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(703, 25, 25, 26, 25))] -= dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(714, 322, 291, 286, 297))] += dqdT;  // dwdot[CH3]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;  // dwdot[CH2(S)]/dT

  // reaction 40: CH2(S) + H <=> CH + H2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[14];
  k_f = pele::physics::pack::splat<R>(30000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[1] * sc[16];
  Kc =
    (kc_fast ? (ge[1] * inv_ge[2] * ge[16] * inv_ge[14])
             : exp(-g_RT[1] + g_RT[2] + g_RT[14] - g_RT[16]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[14]) + (h_RT[1] + h_RT[16]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[2] -= q;  // H
  wdot[14] -= q; // CH2(S)
  wdot[16] += q; // CH
  dqdci = -k_r * sc[16];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] -= dqdci;     // dwdot[H]/d[H2]
  J[el(at(41, 351, 310, 314, 329))] -= dqdci; // dwdot[CH2(S)]/d[H2]
  J[el(at(43, 387, 337, 349, 365))] += dqdci; // dwdot[CH]/d[H2]
  dqdci = +k_f * sc[14];
  J[el(at(55, 3, 3, 11, 10))] += dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(68, 352, 311, 315, 330))] -= dqdci; // dwdot[CH2(S)]/d[H]
  J[el(at(70, 388, 338, 350, 366))] += dqdci; // dwdot[CH]/d[H]
  dqdci = +k_f * sc[2];
  J[el(at(379, 14, 14, 8, 20))] += dqdci;      // dwdot[H2]/d[CH2(S)]
  J[el(at(380, 40, 40, 33, 47))] -= dqdci;     // dwdot[H]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(394, 396, 346, 347, 376))] += dqdci; // dwdot[CH]/d[CH2(S)]
  dqdci = -k_r * sc[1];
  J[el(at(433, 16, 16, 6, 4))] += dqdci;       // dwdot[H2]/d[CH]
  J[el(at(434, 42, 42, 31, 31))] -= dqdci;     // dwdot[H]/d[CH]
  J[el(at(446, 366, 322, 310, 324))] -= dqdci; // dwdot[CH2(S)]/d[CH]
  J[el(at(448, 398, 348, 345, 360))] += dqdci; // dwdot[CH]/d[CH]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;  // dwdot[CH2(S)]/dT
  J[el(at(718, 403, 353, 365, 381))] += dqdT;  // dwdot[CH]/dT

  // reaction 41: CH2(S) + OH <=> CH2O + H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[14];
  k_f = pele::physics::pack::splat<R>(30000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[2] * sc[20];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[20] * ge[2] * inv_ge[14])
             : exp(-g_RT[2] + g_RT[6] + g_RT[14] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[14]) + (h_RT[2] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[6] -= q;  // OH
  wdot[14] -= q; // CH2(S)
  wdot[20] += q; // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(60, 136, 133, 136, 142))] -= dqdci; // dwdot[OH]/d[H]
  J[el(at(68, 352, 311, 315, 330))] -= dqdci; // dwdot[CH2(S)]/d[H]
  J[el(at(74, 487, 414, 434, 460))] += dqdci; // dwdot[CH2O]/d[H]
  dqdci = +k_f * sc[14];
  J[el(at(164, 32, 32, 40, 41))] += dqdci;     // dwdot[H]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(176, 356, 315, 319, 334))] -= dqdci; // dwdot[CH2(S)]/d[OH]
  J[el(at(182, 491, 418, 438, 464))] += dqdci; // dwdot[CH2O]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(380, 40, 40, 33, 47))] += dqdci;     // dwdot[H]/d[CH2(S)]
  J[el(at(384, 148, 145, 133, 152))] -= dqdci; // dwdot[OH]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(398, 499, 426, 431, 470))] += dqdci; // dwdot[CH2O]/d[CH2(S)]
  dqdci = -k_r * sc[2];
  J[el(at(542, 46, 46, 49, 35))] += dqdci;     // dwdot[H]/d[CH2O]
  J[el(at(546, 154, 151, 149, 140))] -= dqdci; // dwdot[OH]/d[CH2O]
  J[el(at(554, 370, 324, 328, 328))] -= dqdci; // dwdot[CH2(S)]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;  // dwdot[CH2(S)]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 42: CH2(S) + CO2 <=> CH2O + CO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[10] * sc[14];
  k_f = pele::physics::pack::splat<R>(14000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[9] * sc[20];
  Kc =
    (kc_fast ? (ge[9] * inv_ge[10] * inv_ge[14] * ge[20])
             : exp(-g_RT[9] + g_RT[10] + g_RT[14] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[10] + h_RT[14]) + (h_RT[9] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[9] += q;  // CO
  wdot[10] -= q; // CO2
  wdot[14] -= q; // CH2(S)
  wdot[20] += q; // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(253, 251, 236, 236, 242))] -= dqdci; // dwdot[CO2]/d[CO]
  J[el(at(257, 359, 316, 322, 337))] -= dqdci; // dwdot[CH2(S)]/d[CO]
  J[el(at(263, 494, 421, 441, 467))] += dqdci; // dwdot[CH2O]/d[CO]
  dqdci = +k_f * sc[14];
  J[el(at(279, 225, 214, 216, 211))] += dqdci; // dwdot[CO]/d[CO2]
  J[el(at(280, 252, 237, 237, 234))] -= dqdci; // dwdot[CO2]/d[CO2]
  J[el(at(284, 360, 317, 323, 323))] -= dqdci; // dwdot[CH2(S)]/d[CO2]
  J[el(at(290, 495, 422, 442, 453))] += dqdci; // dwdot[CH2O]/d[CO2]
  dqdci = +k_f * sc[10];
  J[el(at(387, 229, 218, 205, 228))] += dqdci; // dwdot[CO]/d[CH2(S)]
  J[el(at(388, 256, 240, 226, 245))] -= dqdci; // dwdot[CO2]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(398, 499, 426, 431, 470))] += dqdci; // dwdot[CH2O]/d[CH2(S)]
  dqdci = -k_r * sc[9];
  J[el(at(549, 235, 224, 221, 216))] += dqdci; // dwdot[CO]/d[CH2O]
  J[el(at(550, 262, 243, 242, 236))] -= dqdci; // dwdot[CO2]/d[CH2O]
  J[el(at(554, 370, 324, 328, 328))] -= dqdci; // dwdot[CH2(S)]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(712, 268, 245, 244, 248))] -= dqdT;  // dwdot[CO2]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;  // dwdot[CH2(S)]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 44: CH2 + O2 <=> HCO + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[13];
  k_f = 10600000.0 * exp(-(754.829300248149) * invT);
  dlnkfdT = (754.829300248149) * invT2;
  // reverse
  phi_r = sc[6] * sc[21];
  Kc =
    (kc_fast ? (ge[6] * inv_ge[3] * ge[21] * inv_ge[13])
             : exp(g_RT[3] - g_RT[6] + g_RT[13] - g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[3] + h_RT[13]) + (h_RT[6] + h_RT[21]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[6] += q;  // OH
  wdot[13] -= q; // CH2
  wdot[21] += q; // HCO
  dqdci = +k_f * sc[13];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;      // dwdot[O2]/d[O2]
  J[el(at(87, 137, 134, 137, 143))] += dqdci;  // dwdot[OH]/d[O2]
  J[el(at(94, 326, 295, 294, 307))] -= dqdci;  // dwdot[CH2]/d[O2]
  J[el(at(102, 515, 437, 456, 488))] += dqdci; // dwdot[HCO]/d[O2]
  dqdci = -k_r * sc[21];
  J[el(at(165, 59, 59, 65, 65))] -= dqdci;     // dwdot[O2]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(175, 329, 298, 297, 310))] -= dqdci; // dwdot[CH2]/d[OH]
  J[el(at(183, 518, 440, 459, 491))] += dqdci; // dwdot[HCO]/d[OH]
  dqdci = +k_f * sc[3];
  J[el(at(354, 66, 65, 57, 70))] -= dqdci;     // dwdot[O2]/d[CH2]
  J[el(at(357, 147, 144, 132, 151))] += dqdci; // dwdot[OH]/d[CH2]
  J[el(at(364, 336, 303, 289, 315))] -= dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(372, 525, 447, 451, 496))] += dqdci; // dwdot[HCO]/d[CH2]
  dqdci = -k_r * sc[6];
  J[el(at(570, 74, 73, 75, 73))] -= dqdci;     // dwdot[O2]/d[HCO]
  J[el(at(573, 155, 152, 150, 154))] += dqdci; // dwdot[OH]/d[HCO]
  J[el(at(580, 344, 307, 307, 318))] -= dqdci; // dwdot[CH2]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] += dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(715, 349, 308, 308, 321))] -= dqdT;  // dwdot[CH2]/dT
  J[el(at(723, 538, 460, 470, 502))] += dqdT;  // dwdot[HCO]/dT

  // reaction 45: CH2 + O2 => CO2 + 2 H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[13];
  k_f = 2640000.0 * exp(-(754.829300248149) * invT);
  dlnkfdT = (754.829300248149) * invT2;
  // rate of progress
  q = k_f * phi_f;
  dqdT = dlnkfdT * k_f * phi_f;
  // update wdot
  wdot[2] += 2 * q; // H
  wdot[3] -= q;     // O2
  wdot[10] += q;    // CO2
  wdot[13] -= q;    // CH2
  dqdci = +k_f * sc[13];
  J[el(at(83, 29, 29, 37, 38))] += 2 * dqdci; // dwdot[H]/d[O2]
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;     // dwdot[O2]/d[O2]
  J[el(at(91, 245, 232, 230, 238))] += dqdci; // dwdot[CO2]/d[O2]
  J[el(at(94, 326, 295, 294, 307))] -= dqdci; // dwdot[CH2]/d[O2]
  dqdci = +k_f * sc[3];
  J[el(at(353, 39, 39, 32, 46))] += 2 * dqdci; // dwdot[H]/d[CH2]
  J[el(at(354, 66, 65, 57, 70))] -= dqdci;     // dwdot[O2]/d[CH2]
  J[el(at(361, 255, 239, 225, 244))] += dqdci; // dwdot[CO2]/d[CH2]
  J[el(at(364, 336, 303, 289, 315))] -= dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(704, 52, 52, 51, 52))] += 2 * dqdT;  // dwdot[H]/dT
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(712, 268, 245, 244, 248))] += dqdT;  // dwdot[CO2]/dT
  J[el(at(715, 349, 308, 308, 321))] -= dqdT;  // dwdot[CH2]/dT

  // reaction 46: CH2 + O => CO + 2 H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[13];
  k_f = pele::physics::pack::splat<R>(50000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // rate of progress
  q = k_f * phi_f;
  dqdT = dlnkfdT * k_f * phi_f;
  // update wdot
  wdot[2] += 2 * q; // H
  wdot[4] -= q;     // O
  wdot[9] += q;     // CO
  wdot[13] -= q;    // CH2
  dqdci = +k_f * sc[13];
  J[el(at(110, 30, 30, 38, 39))] += 2 * dqdci; // dwdot[H]/d[O]
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(117, 219, 208, 210, 220))] += dqdci; // dwdot[CO]/d[O]
  J[el(at(121, 327, 296, 295, 308))] -= dqdci; // dwdot[CH2]/d[O]
  dqdci = +k_f * sc[4];
  J[el(at(353, 39, 39, 32, 46))] += 2 * dqdci; // dwdot[H]/d[CH2]
  J[el(at(355, 93, 90, 82, 97))] -= dqdci;     // dwdot[O]/d[CH2]
  J[el(at(360, 228, 217, 204, 227))] += dqdci; // dwdot[CO]/d[CH2]
  J[el(at(364, 336, 303, 289, 315))] -= dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(704, 52, 52, 51, 52))] += 2 * dqdT;  // dwdot[H]/dT
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(715, 349, 308, 308, 321))] -= dqdT;  // dwdot[CH2]/dT

  // reaction 47: CH2 + H <=> CH + H2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[13];
  k_f = 283000000.0 * exp(-(369.866357121593) * invT);
  dlnkfdT = (369.866357121593) * invT2;
  // reverse
  phi_r = sc[1] * sc[16];
  Kc =
    (kc_fast ? (ge[1] * inv_ge[2] * ge[16] * inv_ge[13])
             : exp(-g_RT[1] + g_RT[2] + g_RT[13] - g_RT[16]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[13]) + (h_RT[1] + h_RT[16]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[2] -= q;  // H
  wdot[13] -= q; // CH2
  wdot[16] += q; // CH
  dqdci = -k_r * sc[16];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] -= dqdci;     // dwdot[H]/d[H2]
  J[el(at(40, 324, 293, 292, 305))] -= dqdci; // dwdot[CH2]/d[H2]
  J[el(at(43, 387, 337, 349, 365))] += dqdci; // dwdot[CH]/d[H2]
  dqdci = +k_f * sc[13];
  J[el(at(55, 3, 3, 11, 10))] += dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(67, 325, 294, 293, 306))] -= dqdci; // dwdot[CH2]/d[H]
  J[el(at(70, 388, 338, 350, 366))] += dqdci; // dwdot[CH]/d[H]
  dqdci = +k_f * sc[2];
  J[el(at(352, 13, 13, 7, 19))] += dqdci;      // dwdot[H2]/d[CH2]
  J[el(at(353, 39, 39, 32, 46))] -= dqdci;     // dwdot[H]/d[CH2]
  J[el(at(364, 336, 303, 289, 315))] -= dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(367, 395, 345, 346, 375))] += dqdci; // dwdot[CH]/d[CH2]
  dqdci = -k_r * sc[1];
  J[el(at(433, 16, 16, 6, 4))] += dqdci;       // dwdot[H2]/d[CH]
  J[el(at(434, 42, 42, 31, 31))] -= dqdci;     // dwdot[H]/d[CH]
  J[el(at(445, 339, 305, 288, 300))] -= dqdci; // dwdot[CH2]/d[CH]
  J[el(at(448, 398, 348, 345, 360))] += dqdci; // dwdot[CH]/d[CH]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(715, 349, 308, 308, 321))] -= dqdT;  // dwdot[CH2]/dT
  J[el(at(718, 403, 353, 365, 381))] += dqdT;  // dwdot[CH]/dT

  // reaction 48: CH2 + OH <=> CH + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[13];
  k_f = 11.3 * (T * T) * exp(-(1509.6586004963) * invT);
  dlnkfdT = 2 * invT + (1509.6586004963) * invT2;
  // reverse
  phi_r = sc[5] * sc[16];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[5] * ge[16] * inv_ge[13])
             : exp(-g_RT[5] + g_RT[6] + g_RT[13] - g_RT[16]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[13]) + (h_RT[5] + h_RT[16]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[5] += q;  // H2O
  wdot[6] -= q;  // OH
  wdot[13] -= q; // CH2
  wdot[16] += q; // CH
  dqdci = -k_r * sc[16];
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(148, 328, 297, 296, 309))] -= dqdci; // dwdot[CH2]/d[H2O]
  J[el(at(151, 391, 341, 353, 369))] += dqdci; // dwdot[CH]/d[H2O]
  dqdci = +k_f * sc[13];
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(175, 329, 298, 297, 310))] -= dqdci; // dwdot[CH2]/d[OH]
  J[el(at(178, 392, 342, 354, 370))] += dqdci; // dwdot[CH]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(356, 120, 117, 107, 124))] += dqdci; // dwdot[H2O]/d[CH2]
  J[el(at(357, 147, 144, 132, 151))] -= dqdci; // dwdot[OH]/d[CH2]
  J[el(at(364, 336, 303, 289, 315))] -= dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(367, 395, 345, 346, 375))] += dqdci; // dwdot[CH]/d[CH2]
  dqdci = -k_r * sc[5];
  J[el(at(437, 123, 120, 106, 109))] += dqdci; // dwdot[H2O]/d[CH]
  J[el(at(438, 150, 147, 131, 136))] -= dqdci; // dwdot[OH]/d[CH]
  J[el(at(445, 339, 305, 288, 300))] -= dqdci; // dwdot[CH2]/d[CH]
  J[el(at(448, 398, 348, 345, 360))] += dqdci; // dwdot[CH]/d[CH]
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(715, 349, 308, 308, 321))] -= dqdT;  // dwdot[CH2]/dT
  J[el(at(718, 403, 353, 365, 381))] += dqdT;  // dwdot[CH]/dT

  // reaction 49: CH + O2 <=> HCO + O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[16];
  k_f = pele::physics::pack::splat<R>(33000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[4] * sc[21];
  Kc =
    (kc_fast ? (inv_ge[3] * ge[21] * ge[4] * inv_ge[16])
             : exp(g_RT[3] - g_RT[4] + g_RT[16] - g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[3] + h_RT[16]) + (h_RT[4] + h_RT[21]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[4] += q;  // O
  wdot[16] -= q; // CH
  wdot[21] += q; // HCO
  dqdci = +k_f * sc[16];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;      // dwdot[O2]/d[O2]
  J[el(at(85, 83, 80, 87, 89))] += dqdci;      // dwdot[O]/d[O2]
  J[el(at(97, 389, 339, 351, 367))] -= dqdci;  // dwdot[CH]/d[O2]
  J[el(at(102, 515, 437, 456, 488))] += dqdci; // dwdot[HCO]/d[O2]
  dqdci = -k_r * sc[21];
  J[el(at(111, 57, 57, 63, 63))] -= dqdci;     // dwdot[O2]/d[O]
  J[el(at(112, 84, 81, 88, 90))] += dqdci;     // dwdot[O]/d[O]
  J[el(at(124, 390, 340, 352, 368))] -= dqdci; // dwdot[CH]/d[O]
  J[el(at(129, 516, 438, 457, 489))] += dqdci; // dwdot[HCO]/d[O]
  dqdci = +k_f * sc[3];
  J[el(at(435, 69, 68, 56, 55))] -= dqdci;     // dwdot[O2]/d[CH]
  J[el(at(436, 96, 93, 81, 82))] += dqdci;     // dwdot[O]/d[CH]
  J[el(at(448, 398, 348, 345, 360))] -= dqdci; // dwdot[CH]/d[CH]
  J[el(at(453, 528, 450, 450, 481))] += dqdci; // dwdot[HCO]/d[CH]
  dqdci = -k_r * sc[4];
  J[el(at(570, 74, 73, 75, 73))] -= dqdci;     // dwdot[O2]/d[HCO]
  J[el(at(571, 101, 98, 100, 100))] += dqdci;  // dwdot[O]/d[HCO]
  J[el(at(583, 400, 350, 364, 378))] -= dqdci; // dwdot[CH]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] += dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(706, 106, 103, 101, 103))] += dqdT;  // dwdot[O]/dT
  J[el(at(718, 403, 353, 365, 381))] -= dqdT;  // dwdot[CH]/dT
  J[el(at(723, 538, 460, 470, 502))] += dqdT;  // dwdot[HCO]/dT

  // reaction 50: CH + O <=> CO + H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[16];
  k_f = pele::physics::pack::splat<R>(57000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[2] * sc[9];
  Kc =
    (kc_fast ? (ge[9] * ge[2] * inv_ge[4] * inv_ge[16])
             : exp(-g_RT[2] + g_RT[4] - g_RT[9] + g_RT[16]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[16]) + (h_RT[2] + h_RT[9]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[4] -= q;  // O
  wdot[9] += q;  // CO
  wdot[16] -= q; // CH
  dqdci = -k_r * sc[9];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(58, 82, 79, 86, 88))] -= dqdci;     // dwdot[O]/d[H]
  J[el(at(63, 217, 206, 208, 218))] += dqdci; // dwdot[CO]/d[H]
  J[el(at(70, 388, 338, 350, 366))] -= dqdci; // dwdot[CH]/d[H]
  dqdci = +k_f * sc[16];
  J[el(at(110, 30, 30, 38, 39))] += dqdci;     // dwdot[H]/d[O]
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(117, 219, 208, 210, 220))] += dqdci; // dwdot[CO]/d[O]
  J[el(at(124, 390, 340, 352, 368))] -= dqdci; // dwdot[CH]/d[O]
  dqdci = -k_r * sc[2];
  J[el(at(245, 35, 35, 43, 44))] += dqdci;     // dwdot[H]/d[CO]
  J[el(at(247, 89, 86, 93, 95))] -= dqdci;     // dwdot[O]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(259, 393, 343, 357, 373))] -= dqdci; // dwdot[CH]/d[CO]
  dqdci = +k_f * sc[4];
  J[el(at(434, 42, 42, 31, 31))] += dqdci;     // dwdot[H]/d[CH]
  J[el(at(436, 96, 93, 81, 82))] -= dqdci;     // dwdot[O]/d[CH]
  J[el(at(441, 231, 220, 203, 212))] += dqdci; // dwdot[CO]/d[CH]
  J[el(at(448, 398, 348, 345, 360))] -= dqdci; // dwdot[CH]/d[CH]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(718, 403, 353, 365, 381))] -= dqdT;  // dwdot[CH]/dT

  // reaction 51: CH + H <=> C + H2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[16];
  k_f = pele::physics::pack::splat<R>(110000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[1] * sc[15];
  Kc =
    (kc_fast ? (ge[1] * inv_ge[2] * ge[15] * inv_ge[16])
             : exp(-g_RT[1] + g_RT[2] - g_RT[15] + g_RT[16]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[16]) + (h_RT[1] + h_RT[15]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[2] -= q;  // H
  wdot[15] += q; // C
  wdot[16] -= q; // CH
  dqdci = -k_r * sc[15];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] -= dqdci;     // dwdot[H]/d[H2]
  J[el(at(42, 377, 327, 333, 348))] += dqdci; // dwdot[C]/d[H2]
  J[el(at(43, 387, 337, 349, 365))] -= dqdci; // dwdot[CH]/d[H2]
  dqdci = +k_f * sc[16];
  J[el(at(55, 3, 3, 11, 10))] += dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(69, 378, 328, 334, 349))] += dqdci; // dwdot[C]/d[H]
  J[el(at(70, 388, 338, 350, 366))] -= dqdci; // dwdot[CH]/d[H]
  dqdci = -k_r * sc[1];
  J[el(at(406, 15, 15, 2, 2))] += dqdci;       // dwdot[H2]/d[C]
  J[el(at(407, 41, 41, 27, 26))] -= dqdci;     // dwdot[H]/d[C]
  J[el(at(420, 384, 334, 331, 346))] += dqdci; // dwdot[C]/d[C]
  J[el(at(421, 397, 347, 342, 356))] -= dqdci; // dwdot[CH]/d[C]
  dqdci = +k_f * sc[2];
  J[el(at(433, 16, 16, 6, 4))] += dqdci;       // dwdot[H2]/d[CH]
  J[el(at(434, 42, 42, 31, 31))] -= dqdci;     // dwdot[H]/d[CH]
  J[el(at(447, 385, 335, 332, 347))] += dqdci; // dwdot[C]/d[CH]
  J[el(at(448, 398, 348, 345, 360))] -= dqdci; // dwdot[CH]/d[CH]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(717, 386, 336, 340, 355))] += dqdT;  // dwdot[C]/dT
  J[el(at(718, 403, 353, 365, 381))] -= dqdT;  // dwdot[CH]/dT

  // reaction 52: CH + OH <=> H + HCO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[16];
  k_f = pele::physics::pack::splat<R>(30000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[2] * sc[21];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[21] * ge[2] * inv_ge[16])
             : exp(-g_RT[2] + g_RT[6] + g_RT[16] - g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[16]) + (h_RT[2] + h_RT[21]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[6] -= q;  // OH
  wdot[16] -= q; // CH
  wdot[21] += q; // HCO
  dqdci = -k_r * sc[21];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(60, 136, 133, 136, 142))] -= dqdci; // dwdot[OH]/d[H]
  J[el(at(70, 388, 338, 350, 366))] -= dqdci; // dwdot[CH]/d[H]
  J[el(at(75, 514, 436, 455, 487))] += dqdci; // dwdot[HCO]/d[H]
  dqdci = +k_f * sc[16];
  J[el(at(164, 32, 32, 40, 41))] += dqdci;     // dwdot[H]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(178, 392, 342, 354, 370))] -= dqdci; // dwdot[CH]/d[OH]
  J[el(at(183, 518, 440, 459, 491))] += dqdci; // dwdot[HCO]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(434, 42, 42, 31, 31))] += dqdci;     // dwdot[H]/d[CH]
  J[el(at(438, 150, 147, 131, 136))] -= dqdci; // dwdot[OH]/d[CH]
  J[el(at(448, 398, 348, 345, 360))] -= dqdci; // dwdot[CH]/d[CH]
  J[el(at(453, 528, 450, 450, 481))] += dqdci; // dwdot[HCO]/d[CH]
  dqdci = -k_r * sc[2];
  J[el(at(569, 47, 47, 50, 49))] += dqdci;     // dwdot[H]/d[HCO]
  J[el(at(573, 155, 152, 150, 154))] -= dqdci; // dwdot[OH]/d[HCO]
  J[el(at(583, 400, 350, 364, 378))] -= dqdci; // dwdot[CH]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] += dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(718, 403, 353, 365, 381))] -= dqdT;  // dwdot[CH]/dT
  J[el(at(723, 538, 460, 470, 502))] += dqdT;  // dwdot[HCO]/dT

  // reaction 53: CH + H2O <=> CH2O + H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[5] * sc[16];
  k_f = 17130000.0 * exp(-(-379.930747791568) * invT);
  dlnkfdT = (-379.930747791568) * invT2;
  // reverse
  phi_r = sc[2] * sc[20];
  Kc =
    (kc_fast ? (ge[20] * ge[2] * inv_ge[5] * inv_ge[16])
             : exp(-g_RT[2] + g_RT[5] + g_RT[16] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[5] + h_RT[16]) + (h_RT[2] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[5] -= q;  // H2O
  wdot[16] -= q; // CH
  wdot[20] += q; // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(59, 109, 106, 111, 115))] -= dqdci; // dwdot[H2O]/d[H]
  J[el(at(70, 388, 338, 350, 366))] -= dqdci; // dwdot[CH]/d[H]
  J[el(at(74, 487, 414, 434, 460))] += dqdci; // dwdot[CH2O]/d[H]
  dqdci = +k_f * sc[16];
  J[el(at(137, 31, 31, 39, 40))] += dqdci;     // dwdot[H]/d[H2O]
  J[el(at(140, 112, 109, 114, 118))] -= dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(151, 391, 341, 353, 369))] -= dqdci; // dwdot[CH]/d[H2O]
  J[el(at(155, 490, 417, 437, 463))] += dqdci; // dwdot[CH2O]/d[H2O]
  dqdci = +k_f * sc[5];
  J[el(at(434, 42, 42, 31, 31))] += dqdci;     // dwdot[H]/d[CH]
  J[el(at(437, 123, 120, 106, 109))] -= dqdci; // dwdot[H2O]/d[CH]
  J[el(at(448, 398, 348, 345, 360))] -= dqdci; // dwdot[CH]/d[CH]
  J[el(at(452, 501, 427, 429, 454))] += dqdci; // dwdot[CH2O]/d[CH]
  dqdci = -k_r * sc[2];
  J[el(at(542, 46, 46, 49, 35))] += dqdci;     // dwdot[H]/d[CH2O]
  J[el(at(545, 127, 124, 124, 113))] -= dqdci; // dwdot[H2O]/d[CH2O]
  J[el(at(556, 399, 349, 363, 364))] -= dqdci; // dwdot[CH]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(707, 133, 130, 126, 130))] -= dqdT;  // dwdot[H2O]/dT
  J[el(at(718, 403, 353, 365, 381))] -= dqdT;  // dwdot[CH]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 54: CH + CO2 <=> CO + HCO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[10] * sc[16];
  k_f = 1700000.0 * exp(-(344.705380446655) * invT);
  dlnkfdT = (344.705380446655) * invT2;
  // reverse
  phi_r = sc[9] * sc[21];
  Kc =
    (kc_fast ? (ge[21] * ge[9] * inv_ge[10] * inv_ge[16])
             : exp(-g_RT[9] + g_RT[10] + g_RT[16] - g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[10] + h_RT[16]) + (h_RT[9] + h_RT[21]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[9] += q;  // CO
  wdot[10] -= q; // CO2
  wdot[16] -= q; // CH
  wdot[21] += q; // HCO
  dqdci = -k_r * sc[21];
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(253, 251, 236, 236, 242))] -= dqdci; // dwdot[CO2]/d[CO]
  J[el(at(259, 393, 343, 357, 373))] -= dqdci; // dwdot[CH]/d[CO]
  J[el(at(264, 521, 443, 462, 494))] += dqdci; // dwdot[HCO]/d[CO]
  dqdci = +k_f * sc[16];
  J[el(at(279, 225, 214, 216, 211))] += dqdci; // dwdot[CO]/d[CO2]
  J[el(at(280, 252, 237, 237, 234))] -= dqdci; // dwdot[CO2]/d[CO2]
  J[el(at(286, 394, 344, 358, 359))] -= dqdci; // dwdot[CH]/d[CO2]
  J[el(at(291, 522, 444, 463, 480))] += dqdci; // dwdot[HCO]/d[CO2]
  dqdci = +k_f * sc[10];
  J[el(at(441, 231, 220, 203, 212))] += dqdci; // dwdot[CO]/d[CH]
  J[el(at(442, 258, 241, 224, 235))] -= dqdci; // dwdot[CO2]/d[CH]
  J[el(at(448, 398, 348, 345, 360))] -= dqdci; // dwdot[CH]/d[CH]
  J[el(at(453, 528, 450, 450, 481))] += dqdci; // dwdot[HCO]/d[CH]
  dqdci = -k_r * sc[9];
  J[el(at(576, 236, 225, 222, 230))] += dqdci; // dwdot[CO]/d[HCO]
  J[el(at(577, 263, 244, 243, 247))] -= dqdci; // dwdot[CO2]/d[HCO]
  J[el(at(583, 400, 350, 364, 378))] -= dqdci; // dwdot[CH]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] += dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(712, 268, 245, 244, 248))] -= dqdT;  // dwdot[CO2]/dT
  J[el(at(718, 403, 353, 365, 381))] -= dqdT;  // dwdot[CH]/dT
  J[el(at(723, 538, 460, 470, 502))] += dqdT;  // dwdot[HCO]/dT

  // reaction 55: C + OH <=> CO + H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[15];
  k_f = pele::physics::pack::splat<R>(50000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[2] * sc[9];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[9] * ge[2] * inv_ge[15])
             : exp(-g_RT[2] + g_RT[6] - g_RT[9] + g_RT[15]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[15]) + (h_RT[2] + h_RT[9]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[6] -= q;  // OH
  wdot[9] += q;  // CO
  wdot[15] -= q; // C
  dqdci = -k_r * sc[9];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(60, 136, 133, 136, 142))] -= dqdci; // dwdot[OH]/d[H]
  J[el(at(63, 217, 206, 208, 218))] += dqdci; // dwdot[CO]/d[H]
  J[el(at(69, 378, 328, 334, 349))] -= dqdci; // dwdot[C]/d[H]
  dqdci = +k_f * sc[15];
  J[el(at(164, 32, 32, 40, 41))] += dqdci;     // dwdot[H]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(171, 221, 210, 212, 222))] += dqdci; // dwdot[CO]/d[OH]
  J[el(at(177, 382, 332, 338, 353))] -= dqdci; // dwdot[C]/d[OH]
  dqdci = -k_r * sc[2];
  J[el(at(245, 35, 35, 43, 44))] += dqdci;     // dwdot[H]/d[CO]
  J[el(at(249, 143, 140, 143, 149))] -= dqdci; // dwdot[OH]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(258, 383, 333, 339, 354))] -= dqdci; // dwdot[C]/d[CO]
  dqdci = +k_f * sc[6];
  J[el(at(407, 41, 41, 27, 26))] += dqdci;     // dwdot[H]/d[C]
  J[el(at(411, 149, 146, 128, 131))] -= dqdci; // dwdot[OH]/d[C]
  J[el(at(414, 230, 219, 200, 207))] += dqdci; // dwdot[CO]/d[C]
  J[el(at(420, 384, 334, 331, 346))] -= dqdci; // dwdot[C]/d[C]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(717, 386, 336, 340, 355))] -= dqdT;  // dwdot[C]/dT

  // reaction 56: C + O2 <=> CO + O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[15];
  k_f = pele::physics::pack::splat<R>(50000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[4] * sc[9];
  Kc =
    (kc_fast ? (inv_ge[3] * ge[9] * ge[4] * inv_ge[15])
             : exp(g_RT[3] - g_RT[4] - g_RT[9] + g_RT[15]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[3] + h_RT[15]) + (h_RT[4] + h_RT[9]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[4] += q;  // O
  wdot[9] += q;  // CO
  wdot[15] -= q; // C
  dqdci = +k_f * sc[15];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;     // dwdot[O2]/d[O2]
  J[el(at(85, 83, 80, 87, 89))] += dqdci;     // dwdot[O]/d[O2]
  J[el(at(90, 218, 207, 209, 219))] += dqdci; // dwdot[CO]/d[O2]
  J[el(at(96, 379, 329, 335, 350))] -= dqdci; // dwdot[C]/d[O2]
  dqdci = -k_r * sc[9];
  J[el(at(111, 57, 57, 63, 63))] -= dqdci;     // dwdot[O2]/d[O]
  J[el(at(112, 84, 81, 88, 90))] += dqdci;     // dwdot[O]/d[O]
  J[el(at(117, 219, 208, 210, 220))] += dqdci; // dwdot[CO]/d[O]
  J[el(at(123, 380, 330, 336, 351))] -= dqdci; // dwdot[C]/d[O]
  dqdci = -k_r * sc[4];
  J[el(at(246, 62, 62, 68, 68))] -= dqdci;     // dwdot[O2]/d[CO]
  J[el(at(247, 89, 86, 93, 95))] += dqdci;     // dwdot[O]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(258, 383, 333, 339, 354))] -= dqdci; // dwdot[C]/d[CO]
  dqdci = +k_f * sc[3];
  J[el(at(408, 68, 67, 53, 53))] -= dqdci;     // dwdot[O2]/d[C]
  J[el(at(409, 95, 92, 78, 77))] += dqdci;     // dwdot[O]/d[C]
  J[el(at(414, 230, 219, 200, 207))] += dqdci; // dwdot[CO]/d[C]
  J[el(at(420, 384, 334, 331, 346))] -= dqdci; // dwdot[C]/d[C]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(706, 106, 103, 101, 103))] += dqdT;  // dwdot[O]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(717, 386, 336, 340, 355))] -= dqdT;  // dwdot[C]/dT

  // reaction 57: CH3 + O2 <=> CH3O + O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[12];
  k_f = 7546000.0 * exp(-(14251.177188685) * invT);
  dlnkfdT = (14251.177188685) * invT2;
  // reverse
  phi_r = sc[4] * sc[18];
  Kc =
    (kc_fast ? (inv_ge[3] * ge[18] * inv_ge[12] * ge[4])
             : exp(g_RT[3] - g_RT[4] + g_RT[12] - g_RT[18]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[3] + h_RT[12]) + (h_RT[4] + h_RT[18]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[4] += q;  // O
  wdot[12] -= q; // CH3
  wdot[18] += q; // CH3O
  dqdci = +k_f * sc[12];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;     // dwdot[O2]/d[O2]
  J[el(at(85, 83, 80, 87, 89))] += dqdci;     // dwdot[O]/d[O2]
  J[el(at(93, 299, 268, 272, 283))] -= dqdci; // dwdot[CH3]/d[O2]
  J[el(at(99, 434, 374, 393, 416))] += dqdci; // dwdot[CH3O]/d[O2]
  dqdci = -k_r * sc[18];
  J[el(at(111, 57, 57, 63, 63))] -= dqdci;     // dwdot[O2]/d[O]
  J[el(at(112, 84, 81, 88, 90))] += dqdci;     // dwdot[O]/d[O]
  J[el(at(120, 300, 269, 273, 284))] -= dqdci; // dwdot[CH3]/d[O]
  J[el(at(126, 435, 375, 394, 417))] += dqdci; // dwdot[CH3O]/d[O]
  dqdci = +k_f * sc[3];
  J[el(at(327, 65, 64, 71, 69))] -= dqdci;     // dwdot[O2]/d[CH3]
  J[el(at(328, 92, 89, 96, 96))] += dqdci;     // dwdot[O]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(342, 443, 383, 402, 423))] += dqdci; // dwdot[CH3O]/d[CH3]
  dqdci = -k_r * sc[4];
  J[el(at(489, 71, 70, 59, 72))] -= dqdci;     // dwdot[O2]/d[CH3O]
  J[el(at(490, 98, 95, 84, 99))] += dqdci;     // dwdot[O]/d[CH3O]
  J[el(at(498, 314, 283, 269, 293))] -= dqdci; // dwdot[CH3]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] += dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(706, 106, 103, 101, 103))] += dqdT;  // dwdot[O]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(720, 457, 397, 407, 430))] += dqdT;  // dwdot[CH3O]/dT

  // reaction 58: CH3 + O2 <=> CH2O + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[12];
  k_f = 2.641e-06 * exp(3.283 * logT - (4078.5943190075) * invT);
  dlnkfdT = 3.283 * invT + (4078.5943190075) * invT2;
  // reverse
  phi_r = sc[6] * sc[20];
  Kc =
    (kc_fast ? (ge[6] * inv_ge[3] * inv_ge[12] * ge[20])
             : exp(g_RT[3] - g_RT[6] + g_RT[12] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[3] + h_RT[12]) + (h_RT[6] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[6] += q;  // OH
  wdot[12] -= q; // CH3
  wdot[20] += q; // CH2O
  dqdci = +k_f * sc[12];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;      // dwdot[O2]/d[O2]
  J[el(at(87, 137, 134, 137, 143))] += dqdci;  // dwdot[OH]/d[O2]
  J[el(at(93, 299, 268, 272, 283))] -= dqdci;  // dwdot[CH3]/d[O2]
  J[el(at(101, 488, 415, 435, 461))] += dqdci; // dwdot[CH2O]/d[O2]
  dqdci = -k_r * sc[20];
  J[el(at(165, 59, 59, 65, 65))] -= dqdci;     // dwdot[O2]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(174, 302, 271, 275, 286))] -= dqdci; // dwdot[CH3]/d[OH]
  J[el(at(182, 491, 418, 438, 464))] += dqdci; // dwdot[CH2O]/d[OH]
  dqdci = +k_f * sc[3];
  J[el(at(327, 65, 64, 71, 69))] -= dqdci;     // dwdot[O2]/d[CH3]
  J[el(at(330, 146, 143, 146, 150))] += dqdci; // dwdot[OH]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(344, 497, 424, 444, 468))] += dqdci; // dwdot[CH2O]/d[CH3]
  dqdci = -k_r * sc[6];
  J[el(at(543, 73, 72, 74, 59))] -= dqdci;     // dwdot[O2]/d[CH2O]
  J[el(at(546, 154, 151, 149, 140))] += dqdci; // dwdot[OH]/d[CH2O]
  J[el(at(552, 316, 285, 284, 280))] -= dqdci; // dwdot[CH3]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 59: CH3 + O <=> CH2O + H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[12];
  k_f = 55400000.0 * exp(0.05 * logT - (-68.4378565558322) * invT);
  dlnkfdT = 0.05 * invT + (-68.4378565558322) * invT2;
  // reverse
  phi_r = sc[2] * sc[20];
  Kc =
    (kc_fast ? (inv_ge[12] * ge[2] * ge[20] * inv_ge[4])
             : exp(-g_RT[2] + g_RT[4] + g_RT[12] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[12]) + (h_RT[2] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[4] -= q;  // O
  wdot[12] -= q; // CH3
  wdot[20] += q; // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(58, 82, 79, 86, 88))] -= dqdci;     // dwdot[O]/d[H]
  J[el(at(66, 298, 267, 271, 282))] -= dqdci; // dwdot[CH3]/d[H]
  J[el(at(74, 487, 414, 434, 460))] += dqdci; // dwdot[CH2O]/d[H]
  dqdci = +k_f * sc[12];
  J[el(at(110, 30, 30, 38, 39))] += dqdci;     // dwdot[H]/d[O]
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(120, 300, 269, 273, 284))] -= dqdci; // dwdot[CH3]/d[O]
  J[el(at(128, 489, 416, 436, 462))] += dqdci; // dwdot[CH2O]/d[O]
  dqdci = +k_f * sc[4];
  J[el(at(326, 38, 38, 46, 45))] += dqdci;     // dwdot[H]/d[CH3]
  J[el(at(328, 92, 89, 96, 96))] -= dqdci;     // dwdot[O]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(344, 497, 424, 444, 468))] += dqdci; // dwdot[CH2O]/d[CH3]
  dqdci = -k_r * sc[2];
  J[el(at(542, 46, 46, 49, 35))] += dqdci;     // dwdot[H]/d[CH2O]
  J[el(at(544, 100, 97, 99, 86))] -= dqdci;    // dwdot[O]/d[CH2O]
  J[el(at(552, 316, 285, 284, 280))] -= dqdci; // dwdot[CH3]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 60: CH3 + OH <=> CH2(S) + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[12];
  k_f = 4.788e+17 * exp(-3.155 * logT - (3524.04639309186) * invT);
  dlnkfdT = -3.155 * invT + (3524.04639309186) * invT2;
  // reverse
  phi_r = sc[5] * sc[14];
  Kc =
    (kc_fast ? (inv_ge[6] * inv_ge[12] * ge[14] * ge[5])
             : exp(-g_RT[5] + g_RT[6] + g_RT[12] - g_RT[14]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[12]) + (h_RT[5] + h_RT[14]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[5] += q;  // H2O
  wdot[6] -= q;  // OH
  wdot[12] -= q; // CH3
  wdot[14] += q; // CH2(S)
  dqdci = -k_r * sc[14];
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(147, 301, 270, 274, 285))] -= dqdci; // dwdot[CH3]/d[H2O]
  J[el(at(149, 355, 314, 318, 333))] += dqdci; // dwdot[CH2(S)]/d[H2O]
  dqdci = +k_f * sc[12];
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(174, 302, 271, 275, 286))] -= dqdci; // dwdot[CH3]/d[OH]
  J[el(at(176, 356, 315, 319, 334))] += dqdci; // dwdot[CH2(S)]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(329, 119, 116, 121, 123))] += dqdci; // dwdot[H2O]/d[CH3]
  J[el(at(330, 146, 143, 146, 150))] -= dqdci; // dwdot[OH]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(338, 362, 319, 325, 338))] += dqdci; // dwdot[CH2(S)]/d[CH3]
  dqdci = -k_r * sc[5];
  J[el(at(383, 121, 118, 108, 125))] += dqdci; // dwdot[H2O]/d[CH2(S)]
  J[el(at(384, 148, 145, 133, 152))] -= dqdci; // dwdot[OH]/d[CH2(S)]
  J[el(at(390, 310, 279, 268, 292))] -= dqdci; // dwdot[CH3]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] += dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(716, 376, 326, 330, 345))] += dqdT;  // dwdot[CH2(S)]/dT

  // reaction 61: CH3 + OH <=> CH2O + H2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[12];
  k_f = 5374.0 * exp(0.287 * logT - (140.901469379654) * invT);
  dlnkfdT = 0.287 * invT + (140.901469379654) * invT2;
  // reverse
  phi_r = sc[1] * sc[20];
  Kc =
    (kc_fast ? (ge[1] * inv_ge[6] * inv_ge[12] * ge[20])
             : exp(-g_RT[1] + g_RT[6] + g_RT[12] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[12]) + (h_RT[1] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[6] -= q;  // OH
  wdot[12] -= q; // CH3
  wdot[20] += q; // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(33, 135, 132, 135, 141))] -= dqdci; // dwdot[OH]/d[H2]
  J[el(at(39, 297, 266, 270, 281))] -= dqdci; // dwdot[CH3]/d[H2]
  J[el(at(47, 486, 413, 433, 459))] += dqdci; // dwdot[CH2O]/d[H2]
  dqdci = +k_f * sc[12];
  J[el(at(163, 7, 7, 15, 14))] += dqdci;       // dwdot[H2]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(174, 302, 271, 275, 286))] -= dqdci; // dwdot[CH3]/d[OH]
  J[el(at(182, 491, 418, 438, 464))] += dqdci; // dwdot[CH2O]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(325, 12, 12, 21, 18))] += dqdci;     // dwdot[H2]/d[CH3]
  J[el(at(330, 146, 143, 146, 150))] -= dqdci; // dwdot[OH]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(344, 497, 424, 444, 468))] += dqdci; // dwdot[CH2O]/d[CH3]
  dqdci = -k_r * sc[1];
  J[el(at(541, 20, 20, 24, 8))] += dqdci;      // dwdot[H2]/d[CH2O]
  J[el(at(546, 154, 151, 149, 140))] -= dqdci; // dwdot[OH]/d[CH2O]
  J[el(at(552, 316, 285, 284, 280))] -= dqdci; // dwdot[CH3]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 62: CH3 + OH <=> CH2OH + H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[12];
  k_f = 15250000.0 * exp(0.134 * logT - (2838.66138846654) * invT);
  dlnkfdT = 0.134 * invT + (2838.66138846654) * invT2;
  // reverse
  phi_r = sc[2] * sc[19];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[19] * ge[2] * inv_ge[12])
             : exp(-g_RT[2] + g_RT[6] + g_RT[12] - g_RT[19]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[12]) + (h_RT[2] + h_RT[19]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[6] -= q;  // OH
  wdot[12] -= q; // CH3
  wdot[19] += q; // CH2OH
  dqdci = -k_r * sc[19];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(60, 136, 133, 136, 142))] -= dqdci; // dwdot[OH]/d[H]
  J[el(at(66, 298, 267, 271, 282))] -= dqdci; // dwdot[CH3]/d[H]
  J[el(at(73, 460, 399, 413, 437))] += dqdci; // dwdot[CH2OH]/d[H]
  dqdci = +k_f * sc[12];
  J[el(at(164, 32, 32, 40, 41))] += dqdci;     // dwdot[H]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(174, 302, 271, 275, 286))] -= dqdci; // dwdot[CH3]/d[OH]
  J[el(at(181, 464, 403, 417, 441))] += dqdci; // dwdot[CH2OH]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(326, 38, 38, 46, 45))] += dqdci;     // dwdot[H]/d[CH3]
  J[el(at(330, 146, 143, 146, 150))] -= dqdci; // dwdot[OH]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(343, 470, 407, 423, 445))] += dqdci; // dwdot[CH2OH]/d[CH3]
  dqdci = -k_r * sc[2];
  J[el(at(515, 45, 45, 48, 32))] += dqdci;     // dwdot[H]/d[CH2OH]
  J[el(at(519, 153, 150, 148, 137))] -= dqdci; // dwdot[OH]/d[CH2OH]
  J[el(at(525, 315, 284, 283, 277))] -= dqdci; // dwdot[CH3]/d[CH2OH]
  J[el(at(532, 477, 409, 425, 432))] += dqdci; // dwdot[CH2OH]/d[CH2OH]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(721, 484, 412, 428, 452))] += dqdT;  // dwdot[CH2OH]/dT

  // reaction 63: CH3 + OH <=> CH3O + H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[12];
  k_f = 1798.0 * exp(0.965 * logT - (6068.82757399512) * invT);
  dlnkfdT = 0.965 * invT + (6068.82757399512) * invT2;
  // reverse
  phi_r = sc[2] * sc[18];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[18] * inv_ge[12] * ge[2])
             : exp(-g_RT[2] + g_RT[6] + g_RT[12] - g_RT[18]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[12]) + (h_RT[2] + h_RT[18]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[6] -= q;  // OH
  wdot[12] -= q; // CH3
  wdot[18] += q; // CH3O
  dqdci = -k_r * sc[18];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(60, 136, 133, 136, 142))] -= dqdci; // dwdot[OH]/d[H]
  J[el(at(66, 298, 267, 271, 282))] -= dqdci; // dwdot[CH3]/d[H]
  J[el(at(72, 433, 373, 392, 415))] += dqdci; // dwdot[CH3O]/d[H]
  dqdci = +k_f * sc[12];
  J[el(at(164, 32, 32, 40, 41))] += dqdci;     // dwdot[H]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(174, 302, 271, 275, 286))] -= dqdci; // dwdot[CH3]/d[OH]
  J[el(at(180, 437, 377, 396, 419))] += dqdci; // dwdot[CH3O]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(326, 38, 38, 46, 45))] += dqdci;     // dwdot[H]/d[CH3]
  J[el(at(330, 146, 143, 146, 150))] -= dqdci; // dwdot[OH]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(342, 443, 383, 402, 423))] += dqdci; // dwdot[CH3O]/d[CH3]
  dqdci = -k_r * sc[2];
  J[el(at(488, 44, 44, 34, 48))] += dqdci;     // dwdot[H]/d[CH3O]
  J[el(at(492, 152, 149, 134, 153))] -= dqdci; // dwdot[OH]/d[CH3O]
  J[el(at(498, 314, 283, 269, 293))] -= dqdci; // dwdot[CH3]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] += dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(720, 457, 397, 407, 430))] += dqdT;  // dwdot[CH3O]/dT

  // reaction 64: CH3 + OH <=> CH2 + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[12];
  k_f = 0.04293 * exp(2.568 * logT - (2011.77105102137) * invT);
  dlnkfdT = 2.568 * invT + (2011.77105102137) * invT2;
  // reverse
  phi_r = sc[5] * sc[13];
  Kc =
    (kc_fast ? (inv_ge[6] * inv_ge[12] * ge[13] * ge[5])
             : exp(-g_RT[5] + g_RT[6] + g_RT[12] - g_RT[13]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[12]) + (h_RT[5] + h_RT[13]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[5] += q;  // H2O
  wdot[6] -= q;  // OH
  wdot[12] -= q; // CH3
  wdot[13] += q; // CH2
  dqdci = -k_r * sc[13];
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(147, 301, 270, 274, 285))] -= dqdci; // dwdot[CH3]/d[H2O]
  J[el(at(148, 328, 297, 296, 309))] += dqdci; // dwdot[CH2]/d[H2O]
  dqdci = +k_f * sc[12];
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(174, 302, 271, 275, 286))] -= dqdci; // dwdot[CH3]/d[OH]
  J[el(at(175, 329, 298, 297, 310))] += dqdci; // dwdot[CH2]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(329, 119, 116, 121, 123))] += dqdci; // dwdot[H2O]/d[CH3]
  J[el(at(330, 146, 143, 146, 150))] -= dqdci; // dwdot[OH]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(337, 335, 302, 303, 314))] += dqdci; // dwdot[CH2]/d[CH3]
  dqdci = -k_r * sc[5];
  J[el(at(356, 120, 117, 107, 124))] += dqdci; // dwdot[H2O]/d[CH2]
  J[el(at(357, 147, 144, 132, 151))] -= dqdci; // dwdot[OH]/d[CH2]
  J[el(at(363, 309, 278, 267, 291))] -= dqdci; // dwdot[CH3]/d[CH2]
  J[el(at(364, 336, 303, 289, 315))] += dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(715, 349, 308, 308, 321))] += dqdT;  // dwdot[CH2]/dT

  // reaction 65: CH3 + HO2 <=> CH3O + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[8] * sc[12];
  k_f = 1000000.0 * exp(0.269 * logT - (-345.963429280401) * invT);
  dlnkfdT = 0.269 * invT + (-345.963429280401) * invT2;
  // reverse
  phi_r = sc[6] * sc[18];
  Kc =
    (kc_fast ? (ge[6] * inv_ge[8] * inv_ge[12] * ge[18])
             : exp(-g_RT[6] + g_RT[8] + g_RT[12] - g_RT[18]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[8] + h_RT[12]) + (h_RT[6] + h_RT[18]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[6] += q;  // OH
  wdot[8] -= q;  // HO2
  wdot[12] -= q; // CH3
  wdot[18] += q; // CH3O
  dqdci = -k_r * sc[18];
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(170, 194, 183, 187, 195))] -= dqdci; // dwdot[HO2]/d[OH]
  J[el(at(174, 302, 271, 275, 286))] -= dqdci; // dwdot[CH3]/d[OH]
  J[el(at(180, 437, 377, 396, 419))] += dqdci; // dwdot[CH3O]/d[OH]
  dqdci = +k_f * sc[12];
  J[el(at(222, 142, 139, 142, 148))] += dqdci; // dwdot[OH]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(228, 304, 273, 277, 288))] -= dqdci; // dwdot[CH3]/d[HO2]
  J[el(at(234, 439, 379, 398, 421))] += dqdci; // dwdot[CH3O]/d[HO2]
  dqdci = +k_f * sc[8];
  J[el(at(330, 146, 143, 146, 150))] += dqdci; // dwdot[OH]/d[CH3]
  J[el(at(332, 200, 189, 193, 199))] -= dqdci; // dwdot[HO2]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(342, 443, 383, 402, 423))] += dqdci; // dwdot[CH3O]/d[CH3]
  dqdci = -k_r * sc[6];
  J[el(at(492, 152, 149, 134, 153))] += dqdci; // dwdot[OH]/d[CH3O]
  J[el(at(494, 206, 195, 181, 202))] -= dqdci; // dwdot[HO2]/d[CH3O]
  J[el(at(498, 314, 283, 269, 293))] -= dqdci; // dwdot[CH3]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] += dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(720, 457, 397, 407, 430))] += dqdT;  // dwdot[CH3O]/dT

  // reaction 68: CH3OH + H <=> CH3O + H2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[17];
  k_f = 0.199 * exp(2.56 * logT - (5183.16119503729) * invT);
  dlnkfdT = 2.56 * invT + (5183.16119503729) * invT2;
  // reverse
  phi_r = sc[1] * sc[18];
  Kc =
    (kc_fast ? (ge[1] * ge[18] * inv_ge[17] * inv_ge[2])
             : exp(-g_RT[1] + g_RT[2] + g_RT[17] - g_RT[18]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[17]) + (h_RT[1] + h_RT[18]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[2] -= q;  // H
  wdot[17] -= q; // CH3OH
  wdot[18] += q; // CH3O
  dqdci = -k_r * sc[18];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] -= dqdci;     // dwdot[H]/d[H2]
  J[el(at(44, 405, 354, 370, 387))] -= dqdci; // dwdot[CH3OH]/d[H2]
  J[el(at(45, 432, 372, 391, 414))] += dqdci; // dwdot[CH3O]/d[H2]
  dqdci = +k_f * sc[17];
  J[el(at(55, 3, 3, 11, 10))] += dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(71, 406, 355, 371, 388))] -= dqdci; // dwdot[CH3OH]/d[H]
  J[el(at(72, 433, 373, 392, 415))] += dqdci; // dwdot[CH3O]/d[H]
  dqdci = +k_f * sc[2];
  J[el(at(460, 17, 17, 22, 6))] += dqdci;      // dwdot[H2]/d[CH3OH]
  J[el(at(461, 43, 43, 47, 33))] -= dqdci;     // dwdot[H]/d[CH3OH]
  J[el(at(476, 421, 365, 382, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  J[el(at(477, 448, 388, 403, 411))] += dqdci; // dwdot[CH3O]/d[CH3OH]
  dqdci = -k_r * sc[1];
  J[el(at(487, 18, 18, 9, 21))] += dqdci;      // dwdot[H2]/d[CH3O]
  J[el(at(488, 44, 44, 34, 48))] -= dqdci;     // dwdot[H]/d[CH3O]
  J[el(at(503, 422, 366, 369, 399))] -= dqdci; // dwdot[CH3OH]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] += dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT;  // dwdot[CH3OH]/dT
  J[el(at(720, 457, 397, 407, 430))] += dqdT;  // dwdot[CH3O]/dT

  // reaction 69: CH3OH + H <=> CH2OH + H2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[17];
  k_f = 0.307 * exp(2.55 * logT - (2737.51426223329) * invT);
  dlnkfdT = 2.55 * invT + (2737.51426223329) * invT2;
  // reverse
  phi_r = sc[1] * sc[19];
  Kc =
    (kc_fast ? (ge[1] * ge[19] * inv_ge[17] * inv_ge[2])
             : exp(-g_RT[1] + g_RT[2] + g_RT[17] - g_RT[19]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[17]) + (h_RT[1] + h_RT[19]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[2] -= q;  // H
  wdot[17] -= q; // CH3OH
  wdot[19] += q; // CH2OH
  dqdci = -k_r * sc[19];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] -= dqdci;     // dwdot[H]/d[H2]
  J[el(at(44, 405, 354, 370, 387))] -= dqdci; // dwdot[CH3OH]/d[H2]
  J[el(at(46, 459, 398, 412, 436))] += dqdci; // dwdot[CH2OH]/d[H2]
  dqdci = +k_f * sc[17];
  J[el(at(55, 3, 3, 11, 10))] += dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(71, 406, 355, 371, 388))] -= dqdci; // dwdot[CH3OH]/d[H]
  J[el(at(73, 460, 399, 413, 437))] += dqdci; // dwdot[CH2OH]/d[H]
  dqdci = +k_f * sc[2];
  J[el(at(460, 17, 17, 22, 6))] += dqdci;      // dwdot[H2]/d[CH3OH]
  J[el(at(461, 43, 43, 47, 33))] -= dqdci;     // dwdot[H]/d[CH3OH]
  J[el(at(476, 421, 365, 382, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  J[el(at(478, 475, 408, 424, 433))] += dqdci; // dwdot[CH2OH]/d[CH3OH]
  dqdci = -k_r * sc[1];
  J[el(at(514, 19, 19, 23, 5))] += dqdci;      // dwdot[H2]/d[CH2OH]
  J[el(at(515, 45, 45, 48, 32))] -= dqdci;     // dwdot[H]/d[CH2OH]
  J[el(at(530, 423, 367, 383, 383))] -= dqdci; // dwdot[CH3OH]/d[CH2OH]
  J[el(at(532, 477, 409, 425, 432))] += dqdci; // dwdot[CH2OH]/d[CH2OH]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT;  // dwdot[CH3OH]/dT
  J[el(at(721, 484, 412, 428, 452))] += dqdT;  // dwdot[CH2OH]/dT

  // reaction 70: CH3OH + O <=> CH3O + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[17];
  k_f = 0.0388 * exp(2.5 * logT - (1549.9161631762) * invT);
  dlnkfdT = 2.5 * invT + (1549.9161631762) * invT2;
  // reverse
  phi_r = sc[6] * sc[18];
  Kc =
    (kc_fast ? (ge[6] * ge[18] * inv_ge[17] * inv_ge[4])
             : exp(g_RT[4] - g_RT[6] + g_RT[17] - g_RT[18]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[17]) + (h_RT[6] + h_RT[18]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[4] -= q;  // O
  wdot[6] += q;  // OH
  wdot[17] -= q; // CH3OH
  wdot[18] += q; // CH3O
  dqdci = +k_f * sc[17];
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(114, 138, 135, 138, 144))] += dqdci; // dwdot[OH]/d[O]
  J[el(at(125, 408, 357, 373, 390))] -= dqdci; // dwdot[CH3OH]/d[O]
  J[el(at(126, 435, 375, 394, 417))] += dqdci; // dwdot[CH3O]/d[O]
  dqdci = -k_r * sc[18];
  J[el(at(166, 86, 83, 90, 92))] -= dqdci;     // dwdot[O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(179, 410, 359, 375, 392))] -= dqdci; // dwdot[CH3OH]/d[OH]
  J[el(at(180, 437, 377, 396, 419))] += dqdci; // dwdot[CH3O]/d[OH]
  dqdci = +k_f * sc[4];
  J[el(at(463, 97, 94, 97, 84))] -= dqdci;     // dwdot[O]/d[CH3OH]
  J[el(at(465, 151, 148, 147, 138))] += dqdci; // dwdot[OH]/d[CH3OH]
  J[el(at(476, 421, 365, 382, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  J[el(at(477, 448, 388, 403, 411))] += dqdci; // dwdot[CH3O]/d[CH3OH]
  dqdci = -k_r * sc[6];
  J[el(at(490, 98, 95, 84, 99))] -= dqdci;     // dwdot[O]/d[CH3O]
  J[el(at(492, 152, 149, 134, 153))] += dqdci; // dwdot[OH]/d[CH3O]
  J[el(at(503, 422, 366, 369, 399))] -= dqdci; // dwdot[CH3OH]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] += dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT;  // dwdot[CH3OH]/dT
  J[el(at(720, 457, 397, 407, 430))] += dqdT;  // dwdot[CH3O]/dT

  // reaction 71: CH3OH + O <=> CH2OH + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[17];
  k_f = 0.388 * exp(2.5 * logT - (1549.9161631762) * invT);
  dlnkfdT = 2.5 * invT + (1549.9161631762) * invT2;
  // reverse
  phi_r = sc[6] * sc[19];
  Kc =
    (kc_fast ? (ge[6] * ge[19] * inv_ge[17] * inv_ge[4])
             : exp(g_RT[4] - g_RT[6] + g_RT[17] - g_RT[19]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[17]) + (h_RT[6] + h_RT[19]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[4] -= q;  // O
  wdot[6] += q;  // OH
  wdot[17] -= q; // CH3OH
  wdot[19] += q; // CH2OH
  dqdci = +k_f * sc[17];
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(114, 138, 135, 138, 144))] += dqdci; // dwdot[OH]/d[O]
  J[el(at(125, 408, 357, 373, 390))] -= dqdci; // dwdot[CH3OH]/d[O]
  J[el(at(127, 462, 401, 415, 439))] += dqdci; // dwdot[CH2OH]/d[O]
  dqdci = -k_r * sc[19];
  J[el(at(166, 86, 83, 90, 92))] -= dqdci;     // dwdot[O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(179, 410, 359, 375, 392))] -= dqdci; // dwdot[CH3OH]/d[OH]
  J[el(at(181, 464, 403, 417, 441))] += dqdci; // dwdot[CH2OH]/d[OH]
  dqdci = +k_f * sc[4];
  J[el(at(463, 97, 94, 97, 84))] -= dqdci;     // dwdot[O]/d[CH3OH]
  J[el(at(465, 151, 148, 147, 138))] += dqdci; // dwdot[OH]/d[CH3OH]
  J[el(at(476, 421, 365, 382, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  J[el(at(478, 475, 408, 424, 433))] += dqdci; // dwdot[CH2OH]/d[CH3OH]
  dqdci = -k_r * sc[6];
  J[el(at(517, 99, 96, 98, 83))] -= dqdci;     // dwdot[O]/d[CH2OH]
  J[el(at(519, 153, 150, 148, 137))] += dqdci; // dwdot[OH]/d[CH2OH]
  J[el(at(530, 423, 367, 383, 383))] -= dqdci; // dwdot[CH3OH]/d[CH2OH]
  J[el(at(532, 477, 409, 425, 432))] += dqdci; // dwdot[CH2OH]/d[CH2OH]
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT;  // dwdot[CH3OH]/dT
  J[el(at(721, 484, 412, 428, 452))] += dqdT;  // dwdot[CH2OH]/dT

  // reaction 72: CH3OH + OH <=> CH3O + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[17];
  k_f = 0.00015 * exp(3.03 * logT - (-383.956504059558) * invT);
  dlnkfdT = 3.03 * invT + (-383.956504059558) * invT2;
  // reverse
  phi_r = sc[5] * sc[18];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[18] * inv_ge[17] * ge[5])
             : exp(-g_RT[5] + g_RT[6] + g_RT[17] - g_RT[18]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[17]) + (h_RT[5] + h_RT[18]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[5] += q;  // H2O
  wdot[6] -= q;  // OH
  wdot[17] -= q; // CH3OH
  wdot[18] += q; // CH3O
  dqdci = -k_r * sc[18];
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(152, 409, 358, 374, 391))] -= dqdci; // dwdot[CH3OH]/d[H2O]
  J[el(at(153, 436, 376, 395, 418))] += dqdci; // dwdot[CH3O]/d[H2O]
  dqdci = +k_f * sc[17];
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(179, 410, 359, 375, 392))] -= dqdci; // dwdot[CH3OH]/d[OH]
  J[el(at(180, 437, 377, 396, 419))] += dqdci; // dwdot[CH3O]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(464, 124, 121, 122, 111))] += dqdci; // dwdot[H2O]/d[CH3OH]
  J[el(at(465, 151, 148, 147, 138))] -= dqdci; // dwdot[OH]/d[CH3OH]
  J[el(at(476, 421, 365, 382, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  J[el(at(477, 448, 388, 403, 411))] += dqdci; // dwdot[CH3O]/d[CH3OH]
  dqdci = -k_r * sc[5];
  J[el(at(491, 125, 122, 109, 126))] += dqdci; // dwdot[H2O]/d[CH3O]
  J[el(at(492, 152, 149, 134, 153))] -= dqdci; // dwdot[OH]/d[CH3O]
  J[el(at(503, 422, 366, 369, 399))] -= dqdci; // dwdot[CH3OH]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] += dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT;  // dwdot[CH3OH]/dT
  J[el(at(720, 457, 397, 407, 430))] += dqdT;  // dwdot[CH3O]/dT

  // reaction 73: CH3OH + OH <=> CH2OH + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[17];
  k_f = 0.0308 * exp(2.65 * logT - (-405.947197673454) * invT);
  dlnkfdT = 2.65 * invT + (-405.947197673454) * invT2;
  // reverse
  phi_r = sc[5] * sc[19];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[19] * inv_ge[17] * ge[5])
             : exp(-g_RT[5] + g_RT[6] + g_RT[17] - g_RT[19]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[17]) + (h_RT[5] + h_RT[19]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[5] += q;  // H2O
  wdot[6] -= q;  // OH
  wdot[17] -= q; // CH3OH
  wdot[19] += q; // CH2OH
  dqdci = -k_r * sc[19];
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(152, 409, 358, 374, 391))] -= dqdci; // dwdot[CH3OH]/d[H2O]
  J[el(at(154, 463, 402, 416, 440))] += dqdci; // dwdot[CH2OH]/d[H2O]
  dqdci = +k_f * sc[17];
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(179, 410, 359, 375, 392))] -= dqdci; // dwdot[CH3OH]/d[OH]
  J[el(at(181, 464, 403, 417, 441))] += dqdci; // dwdot[CH2OH]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(464, 124, 121, 122, 111))] += dqdci; // dwdot[H2O]/d[CH3OH]
  J[el(at(465, 151, 148, 147, 138))] -= dqdci; // dwdot[OH]/d[CH3OH]
  J[el(at(476, 421, 365, 382, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  J[el(at(478, 475, 408, 424, 433))] += dqdci; // dwdot[CH2OH]/d[CH3OH]
  dqdci = -k_r * sc[5];
  J[el(at(518, 126, 123, 123, 110))] += dqdci; // dwdot[H2O]/d[CH2OH]
  J[el(at(519, 153, 150, 148, 137))] -= dqdci; // dwdot[OH]/d[CH2OH]
  J[el(at(530, 423, 367, 383, 383))] -= dqdci; // dwdot[CH3OH]/d[CH2OH]
  J[el(at(532, 477, 409, 425, 432))] += dqdci; // dwdot[CH2OH]/d[CH2OH]
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT;  // dwdot[CH3OH]/dT
  J[el(at(721, 484, 412, 428, 452))] += dqdT;  // dwdot[CH2OH]/dT

  // reaction 74: CH3OH + O2 <=> CH3O + HO2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[17];
  k_f = 0.0358 * exp(2.27 * logT - (21519.931740308) * invT);
  dlnkfdT = 2.27 * invT + (21519.931740308) * invT2;
  // reverse
  phi_r = sc[8] * sc[18];
  Kc =
    (kc_fast ? (inv_ge[3] * ge[8] * ge[18] * inv_ge[17])
             : exp(g_RT[3] - g_RT[8] + g_RT[17] - g_RT[18]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[3] + h_RT[17]) + (h_RT[8] + h_RT[18]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[8] += q;  // HO2
  wdot[17] -= q; // CH3OH
  wdot[18] += q; // CH3O
  dqdci = +k_f * sc[17];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;     // dwdot[O2]/d[O2]
  J[el(at(89, 191, 180, 184, 192))] += dqdci; // dwdot[HO2]/d[O2]
  J[el(at(98, 407, 356, 372, 389))] -= dqdci; // dwdot[CH3OH]/d[O2]
  J[el(at(99, 434, 374, 393, 416))] += dqdci; // dwdot[CH3O]/d[O2]
  dqdci = -k_r * sc[18];
  J[el(at(219, 61, 61, 67, 67))] -= dqdci;     // dwdot[O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] += dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(233, 412, 361, 377, 394))] -= dqdci; // dwdot[CH3OH]/d[HO2]
  J[el(at(234, 439, 379, 398, 421))] += dqdci; // dwdot[CH3O]/d[HO2]
  dqdci = +k_f * sc[3];
  J[el(at(462, 70, 69, 72, 57))] -= dqdci;     // dwdot[O2]/d[CH3OH]
  J[el(at(467, 205, 194, 194, 187))] += dqdci; // dwdot[HO2]/d[CH3OH]
  J[el(at(476, 421, 365, 382, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  J[el(at(477, 448, 388, 403, 411))] += dqdci; // dwdot[CH3O]/d[CH3OH]
  dqdci = -k_r * sc[8];
  J[el(at(489, 71, 70, 59, 72))] -= dqdci;     // dwdot[O2]/d[CH3O]
  J[el(at(494, 206, 195, 181, 202))] += dqdci; // dwdot[HO2]/d[CH3O]
  J[el(at(503, 422, 366, 369, 399))] -= dqdci; // dwdot[CH3OH]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] += dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(710, 214, 203, 198, 206))] += dqdT;  // dwdot[HO2]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT;  // dwdot[CH3OH]/dT
  J[el(at(720, 457, 397, 407, 430))] += dqdT;  // dwdot[CH3O]/dT

  // reaction 75: CH3OH + HO2 <=> CH3O + H2O2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[8] * sc[17];
  k_f = 1220000.0 * exp(-(10099.9682909937) * invT);
  dlnkfdT = (10099.9682909937) * invT2;
  // reverse
  phi_r = sc[7] * sc[18];
  Kc =
    (kc_fast ? (inv_ge[8] * ge[18] * ge[7] * inv_ge[17])
             : exp(-g_RT[7] + g_RT[8] + g_RT[17] - g_RT[18]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[8] + h_RT[17]) + (h_RT[7] + h_RT[18]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[7] += q;  // H2O2
  wdot[8] -= q;  // HO2
  wdot[17] -= q; // CH3OH
  wdot[18] += q; // CH3O
  dqdci = -k_r * sc[18];
  J[el(at(196, 168, 164, 165, 169))] += dqdci; // dwdot[H2O2]/d[H2O2]
  J[el(at(197, 195, 184, 188, 196))] -= dqdci; // dwdot[HO2]/d[H2O2]
  J[el(at(206, 411, 360, 376, 393))] -= dqdci; // dwdot[CH3OH]/d[H2O2]
  J[el(at(207, 438, 378, 397, 420))] += dqdci; // dwdot[CH3O]/d[H2O2]
  dqdci = +k_f * sc[17];
  J[el(at(223, 169, 165, 166, 170))] += dqdci; // dwdot[H2O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(233, 412, 361, 377, 394))] -= dqdci; // dwdot[CH3OH]/d[HO2]
  J[el(at(234, 439, 379, 398, 421))] += dqdci; // dwdot[CH3O]/d[HO2]
  dqdci = +k_f * sc[8];
  J[el(at(466, 178, 169, 171, 160))] += dqdci; // dwdot[H2O2]/d[CH3OH]
  J[el(at(467, 205, 194, 194, 187))] -= dqdci; // dwdot[HO2]/d[CH3OH]
  J[el(at(476, 421, 365, 382, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  J[el(at(477, 448, 388, 403, 411))] += dqdci; // dwdot[CH3O]/d[CH3OH]
  dqdci = -k_r * sc[7];
  J[el(at(493, 179, 170, 158, 175))] += dqdci; // dwdot[H2O2]/d[CH3O]
  J[el(at(494, 206, 195, 181, 202))] -= dqdci; // dwdot[HO2]/d[CH3O]
  J[el(at(503, 422, 366, 369, 399))] -= dqdci; // dwdot[CH3OH]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] += dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(709, 187, 176, 175, 179))] += dqdT;  // dwdot[H2O2]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT;  // dwdot[CH3OH]/dT
  J[el(at(720, 457, 397, 407, 430))] += dqdT;  // dwdot[CH3O]/dT

  // reaction 76: CH3OH + HO2 <=> CH2OH + H2O2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[8] * sc[17];
  k_f = 32600000.0 * exp(-(9451.56992208052) * invT);
  dlnkfdT = (9451.56992208052) * invT2;
  // reverse
  phi_r = sc[7] * sc[19];
  Kc =
    (kc_fast ? (inv_ge[8] * ge[19] * ge[7] * inv_ge[17])
             : exp(-g_RT[7] + g_RT[8] + g_RT[17] - g_RT[19]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[8] + h_RT[17]) + (h_RT[7] + h_RT[19]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[7] += q;  // H2O2
  wdot[8] -= q;  // HO2
  wdot[17] -= q; // CH3OH
  wdot[19] += q; // CH2OH
  dqdci = -k_r * sc[19];
  J[el(at(196, 168, 164, 165, 169))] += dqdci; // dwdot[H2O2]/d[H2O2]
  J[el(at(197, 195, 184, 188, 196))] -= dqdci; // dwdot[HO2]/d[H2O2]
  J[el(at(206, 411, 360, 376, 393))] -= dqdci; // dwdot[CH3OH]/d[H2O2]
  J[el(at(208, 465, 404, 418, 442))] += dqdci; // dwdot[CH2OH]/d[H2O2]
  dqdci = +k_f * sc[17];
  J[el(at(223, 169, 165, 166, 170))] += dqdci; // dwdot[H2O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(233, 412, 361, 377, 394))] -= dqdci; // dwdot[CH3OH]/d[HO2]
  J[el(at(235, 466, 405, 419, 443))] += dqdci; // dwdot[CH2OH]/d[HO2]
  dqdci = +k_f * sc[8];
  J[el(at(466, 178, 169, 171, 160))] += dqdci; // dwdot[H2O2]/d[CH3OH]
  J[el(at(467, 205, 194, 194, 187))] -= dqdci; // dwdot[HO2]/d[CH3OH]
  J[el(at(476, 421, 365, 382, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  J[el(at(478, 475, 408, 424, 433))] += dqdci; // dwdot[CH2OH]/d[CH3OH]
  dqdci = -k_r * sc[7];
  J[el(at(520, 180, 171, 172, 159))] += dqdci; // dwdot[H2O2]/d[CH2OH]
  J[el(at(521, 207, 196, 195, 186))] -= dqdci; // dwdot[HO2]/d[CH2OH]
  J[el(at(530, 423, 367, 383, 383))] -= dqdci; // dwdot[CH3OH]/d[CH2OH]
  J[el(at(532, 477, 409, 425, 432))] += dqdci; // dwdot[CH2OH]/d[CH2OH]
  J[el(at(709, 187, 176, 175, 179))] += dqdT;  // dwdot[H2O2]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT;  // dwdot[CH3OH]/dT
  J[el(at(721, 484, 412, 428, 452))] += dqdT;  // dwdot[CH2OH]/dT

  // reaction 77: CH3 + CH3OH <=> CH2OH + CH4
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[12] * sc[17];
  k_f = 2.13e-07 * exp(3.953 * logT - (3550.26413078714) * invT);
  dlnkfdT = 3.953 * invT + (3550.26413078714) * invT2;
  // reverse
  phi_r = sc[11] * sc[19];
  Kc =
    (kc_fast ? (ge[19] * inv_ge[12] * inv_ge[17] * ge[11])
             : exp(-g_RT[11] + g_RT[12] + g_RT[17] - g_RT[19]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[12] + h_RT[17]) + (h_RT[11] + h_RT[19]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[11] += q; // CH4
  wdot[12] -= q; // CH3
  wdot[17] -= q; // CH3OH
  wdot[19] += q; // CH2OH
  dqdci = -k_r * sc[19];
  J[el(at(308, 280, 255, 259, 252))] += dqdci; // dwdot[CH4]/d[CH4]
  J[el(at(309, 307, 276, 280, 279))] -= dqdci; // dwdot[CH3]/d[CH4]
  J[el(at(314, 415, 362, 380, 385))] -= dqdci; // dwdot[CH3OH]/d[CH4]
  J[el(at(316, 469, 406, 422, 434))] += dqdci; // dwdot[CH2OH]/d[CH4]
  dqdci = +k_f * sc[17];
  J[el(at(335, 281, 256, 260, 263))] += dqdci; // dwdot[CH4]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(341, 416, 363, 381, 396))] -= dqdci; // dwdot[CH3OH]/d[CH3]
  J[el(at(343, 470, 407, 423, 445))] += dqdci; // dwdot[CH2OH]/d[CH3]
  dqdci = +k_f * sc[12];
  J[el(at(470, 286, 259, 261, 251))] += dqdci; // dwdot[CH4]/d[CH3OH]
  J[el(at(471, 313, 282, 282, 278))] -= dqdci; // dwdot[CH3]/d[CH3OH]
  J[el(at(476, 421, 365, 382, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  J[el(at(478, 475, 408, 424, 433))] += dqdci; // dwdot[CH2OH]/d[CH3OH]
  dqdci = -k_r * sc[11];
  J[el(at(524, 288, 261, 262, 250))] += dqdci; // dwdot[CH4]/d[CH2OH]
  J[el(at(525, 315, 284, 283, 277))] -= dqdci; // dwdot[CH3]/d[CH2OH]
  J[el(at(530, 423, 367, 383, 383))] -= dqdci; // dwdot[CH3OH]/d[CH2OH]
  J[el(at(532, 477, 409, 425, 432))] += dqdci; // dwdot[CH2OH]/d[CH2OH]
  J[el(at(713, 295, 264, 265, 270))] += dqdT;  // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT;  // dwdot[CH3OH]/dT
  J[el(at(721, 484, 412, 428, 452))] += dqdT;  // dwdot[CH2OH]/dT

  // reaction 78: CH3 + CH3OH <=> CH3O + CH4
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[12] * sc[17];
  k_f = 0.00322 * exp(2.425 * logT - (4317.37198765266) * invT);
  dlnkfdT = 2.425 * invT + (4317.37198765266) * invT2;
  // reverse
  phi_r = sc[11] * sc[18];
  Kc =
    (kc_fast ? (ge[18] * inv_ge[12] * inv_ge[17] * ge[11])
             : exp(-g_RT[11] + g_RT[12] + g_RT[17] - g_RT[18]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[12] + h_RT[17]) + (h_RT[11] + h_RT[18]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[11] += q; // CH4
  wdot[12] -= q; // CH3
  wdot[17] -= q; // CH3OH
  wdot[18] += q; // CH3O
  dqdci = -k_r * sc[18];
  J[el(at(308, 280, 255, 259, 252))] += dqdci; // dwdot[CH4]/d[CH4]
  J[el(at(309, 307, 276, 280, 279))] -= dqdci; // dwdot[CH3]/d[CH4]
  J[el(at(314, 415, 362, 380, 385))] -= dqdci; // dwdot[CH3OH]/d[CH4]
  J[el(at(315, 442, 382, 401, 412))] += dqdci; // dwdot[CH3O]/d[CH4]
  dqdci = +k_f * sc[17];
  J[el(at(335, 281, 256, 260, 263))] += dqdci; // dwdot[CH4]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(341, 416, 363, 381, 396))] -= dqdci; // dwdot[CH3OH]/d[CH3]
  J[el(at(342, 443, 383, 402, 423))] += dqdci; // dwdot[CH3O]/d[CH3]
  dqdci = +k_f * sc[12];
  J[el(at(470, 286, 259, 261, 251))] += dqdci; // dwdot[CH4]/d[CH3OH]
  J[el(at(471, 313, 282, 282, 278))] -= dqdci; // dwdot[CH3]/d[CH3OH]
  J[el(at(476, 421, 365, 382, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  J[el(at(477, 448, 388, 403, 411))] += dqdci; // dwdot[CH3O]/d[CH3OH]
  dqdci = -k_r * sc[11];
  J[el(at(497, 287, 260, 248, 266))] += dqdci; // dwdot[CH4]/d[CH3O]
  J[el(at(498, 314, 283, 269, 293))] -= dqdci; // dwdot[CH3]/d[CH3O]
  J[el(at(503, 422, 366, 369, 399))] -= dqdci; // dwdot[CH3OH]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] += dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(713, 295, 264, 265, 270))] += dqdT;  // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT;  // dwdot[CH3OH]/dT
  J[el(at(720, 457, 397, 407, 430))] += dqdT;  // dwdot[CH3O]/dT

  // reaction 79: CH2OH + O2 <=> CH2O + HO2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[19];
  k_f = 1510000000.0 * (invT);
  dlnkfdT = -1 * invT;
  // reverse
  phi_r = sc[8] * sc[20];
  Kc =
    (kc_fast ? (inv_ge[3] * ge[8] * inv_ge[19] * ge[20])
             : exp(g_RT[3] - g_RT[8] + g_RT[19] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[3] + h_RT[19]) + (h_RT[8] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[8] += q;  // HO2
  wdot[19] -= q; // CH2OH
  wdot[20] += q; // CH2O
  dqdci = +k_f * sc[19];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;      // dwdot[O2]/d[O2]
  J[el(at(89, 191, 180, 184, 192))] += dqdci;  // dwdot[HO2]/d[O2]
  J[el(at(100, 461, 400, 414, 438))] -= dqdci; // dwdot[CH2OH]/d[O2]
  J[el(at(101, 488, 415, 435, 461))] += dqdci; // dwdot[CH2O]/d[O2]
  dqdci = -k_r * sc[20];
  J[el(at(219, 61, 61, 67, 67))] -= dqdci;     // dwdot[O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] += dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(235, 466, 405, 419, 443))] -= dqdci; // dwdot[CH2OH]/d[HO2]
  J[el(at(236, 493, 420, 440, 466))] += dqdci; // dwdot[CH2O]/d[HO2]
  dqdci = +k_f * sc[3];
  J[el(at(516, 72, 71, 73, 56))] -= dqdci;     // dwdot[O2]/d[CH2OH]
  J[el(at(521, 207, 196, 195, 186))] += dqdci; // dwdot[HO2]/d[CH2OH]
  J[el(at(532, 477, 409, 425, 432))] -= dqdci; // dwdot[CH2OH]/d[CH2OH]
  J[el(at(533, 504, 430, 446, 455))] += dqdci; // dwdot[CH2O]/d[CH2OH]
  dqdci = -k_r * sc[8];
  J[el(at(543, 73, 72, 74, 59))] -= dqdci;     // dwdot[O2]/d[CH2O]
  J[el(at(548, 208, 197, 196, 189))] += dqdci; // dwdot[HO2]/d[CH2O]
  J[el(at(559, 478, 410, 426, 435))] -= dqdci; // dwdot[CH2OH]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(710, 214, 203, 198, 206))] += dqdT;  // dwdot[HO2]/dT
  J[el(at(721, 484, 412, 428, 452))] -= dqdT;  // dwdot[CH2OH]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 80: CH2OH + O2 <=> CH2O + HO2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[19];
  k_f = 241000000.0 * exp(-(2524.65239956331) * invT);
  dlnkfdT = (2524.65239956331) * invT2;
  // reverse
  phi_r = sc[8] * sc[20];
  Kc =
    (kc_fast ? (inv_ge[3] * ge[8] * inv_ge[19] * ge[20])
             : exp(g_RT[3] - g_RT[8] + g_RT[19] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[3] + h_RT[19]) + (h_RT[8] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[8] += q;  // HO2
  wdot[19] -= q; // CH2OH
  wdot[20] += q; // CH2O
  dqdci = +k_f * sc[19];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;      // dwdot[O2]/d[O2]
  J[el(at(89, 191, 180, 184, 192))] += dqdci;  // dwdot[HO2]/d[O2]
  J[el(at(100, 461, 400, 414, 438))] -= dqdci; // dwdot[CH2OH]/d[O2]
  J[el(at(101, 488, 415, 435, 461))] += dqdci; // dwdot[CH2O]/d[O2]
  dqdci = -k_r * sc[20];
  J[el(at(219, 61, 61, 67, 67))] -= dqdci;     // dwdot[O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] += dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(235, 466, 405, 419, 443))] -= dqdci; // dwdot[CH2OH]/d[HO2]
  J[el(at(236, 493, 420, 440, 466))] += dqdci; // dwdot[CH2O]/d[HO2]
  dqdci = +k_f * sc[3];
  J[el(at(516, 72, 71, 73, 56))] -= dqdci;     // dwdot[O2]/d[CH2OH]
  J[el(at(521, 207, 196, 195, 186))] += dqdci; // dwdot[HO2]/d[CH2OH]
  J[el(at(532, 477, 409, 425, 432))] -= dqdci; // dwdot[CH2OH]/d[CH2OH]
  J[el(at(533, 504, 430, 446, 455))] += dqdci; // dwdot[CH2O]/d[CH2OH]
  dqdci = -k_r * sc[8];
  J[el(at(543, 73, 72, 74, 59))] -= dqdci;     // dwdot[O2]/d[CH2O]
  J[el(at(548, 208, 197, 196, 189))] += dqdci; // dwdot[HO2]/d[CH2O]
  J[el(at(559, 478, 410, 426, 435))] -= dqdci; // dwdot[CH2OH]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(710, 214, 203, 198, 206))] += dqdT;  // dwdot[HO2]/dT
  J[el(at(721, 484, 412, 428, 452))] -= dqdT;  // dwdot[CH2OH]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 81: CH2OH + H <=> CH2O + H2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[19];
  k_f = pele::physics::pack::splat<R>(6000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[1] * sc[20];
  Kc =
    (kc_fast ? (ge[1] * inv_ge[19] * ge[20] * inv_ge[2])
             : exp(-g_RT[1] + g_RT[2] + g_RT[19] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[19]) + (h_RT[1] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[2] -= q;  // H
  wdot[19] -= q; // CH2OH
  wdot[20] += q; // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] -= dqdci;     // dwdot[H]/d[H2]
  J[el(at(46, 459, 398, 412, 436))] -= dqdci; // dwdot[CH2OH]/d[H2]
  J[el(at(47, 486, 413, 433, 459))] += dqdci; // dwdot[CH2O]/d[H2]
  dqdci = +k_f * sc[19];
  J[el(at(55, 3, 3, 11, 10))] += dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(73, 460, 399, 413, 437))] -= dqdci; // dwdot[CH2OH]/d[H]
  J[el(at(74, 487, 414, 434, 460))] += dqdci; // dwdot[CH2O]/d[H]
  dqdci = +k_f * sc[2];
  J[el(at(514, 19, 19, 23, 5))] += dqdci;      // dwdot[H2]/d[CH2OH]
  J[el(at(515, 45, 45, 48, 32))] -= dqdci;     // dwdot[H]/d[CH2OH]
  J[el(at(532, 477, 409, 425, 432))] -= dqdci; // dwdot[CH2OH]/d[CH2OH]
  J[el(at(533, 504, 430, 446, 455))] += dqdci; // dwdot[CH2O]/d[CH2OH]
  dqdci = -k_r * sc[1];
  J[el(at(541, 20, 20, 24, 8))] += dqdci;      // dwdot[H2]/d[CH2O]
  J[el(at(542, 46, 46, 49, 35))] -= dqdci;     // dwdot[H]/d[CH2O]
  J[el(at(559, 478, 410, 426, 435))] -= dqdci; // dwdot[CH2OH]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(721, 484, 412, 428, 452))] -= dqdT;  // dwdot[CH2OH]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 82: CH2OH + HO2 <=> CH2O + H2O2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[8] * sc[19];
  k_f = pele::physics::pack::splat<R>(12000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[7] * sc[20];
  Kc =
    (kc_fast ? (inv_ge[8] * ge[20] * inv_ge[19] * ge[7])
             : exp(-g_RT[7] + g_RT[8] + g_RT[19] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[8] + h_RT[19]) + (h_RT[7] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[7] += q;  // H2O2
  wdot[8] -= q;  // HO2
  wdot[19] -= q; // CH2OH
  wdot[20] += q; // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(196, 168, 164, 165, 169))] += dqdci; // dwdot[H2O2]/d[H2O2]
  J[el(at(197, 195, 184, 188, 196))] -= dqdci; // dwdot[HO2]/d[H2O2]
  J[el(at(208, 465, 404, 418, 442))] -= dqdci; // dwdot[CH2OH]/d[H2O2]
  J[el(at(209, 492, 419, 439, 465))] += dqdci; // dwdot[CH2O]/d[H2O2]
  dqdci = +k_f * sc[19];
  J[el(at(223, 169, 165, 166, 170))] += dqdci; // dwdot[H2O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(235, 466, 405, 419, 443))] -= dqdci; // dwdot[CH2OH]/d[HO2]
  J[el(at(236, 493, 420, 440, 466))] += dqdci; // dwdot[CH2O]/d[HO2]
  dqdci = +k_f * sc[8];
  J[el(at(520, 180, 171, 172, 159))] += dqdci; // dwdot[H2O2]/d[CH2OH]
  J[el(at(521, 207, 196, 195, 186))] -= dqdci; // dwdot[HO2]/d[CH2OH]
  J[el(at(532, 477, 409, 425, 432))] -= dqdci; // dwdot[CH2OH]/d[CH2OH]
  J[el(at(533, 504, 430, 446, 455))] += dqdci; // dwdot[CH2O]/d[CH2OH]
  dqdci = -k_r * sc[7];
  J[el(at(547, 181, 172, 173, 162))] += dqdci; // dwdot[H2O2]/d[CH2O]
  J[el(at(548, 208, 197, 196, 189))] -= dqdci; // dwdot[HO2]/d[CH2O]
  J[el(at(559, 478, 410, 426, 435))] -= dqdci; // dwdot[CH2OH]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(709, 187, 176, 175, 179))] += dqdT;  // dwdot[H2O2]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT
  J[el(at(721, 484, 412, 428, 452))] -= dqdT;  // dwdot[CH2OH]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 83: CH2OH + HCO <=> 2 CH2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[19] * sc[21];
  k_f = pele::physics::pack::splat<R>(180000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = (sc[20] * sc[20]);
  Kc =
    (kc_fast ? (inv_ge[21] * ge[20] * inv_ge[19] * ge[20])
             : exp(g_RT[19] - 2.000000 * g_RT[20] + g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[19] + h_RT[21]) + (2.000000 * h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[19] -= q;     // CH2OH
  wdot[20] += 2 * q; // CH2O
  wdot[21] -= q;     // HCO
  dqdci = +k_f * sc[21];
  J[el(at(532, 477, 409, 425, 432))] -= dqdci;     // dwdot[CH2OH]/d[CH2OH]
  J[el(at(533, 504, 430, 446, 455))] += 2 * dqdci; // dwdot[CH2O]/d[CH2OH]
  J[el(at(534, 531, 453, 467, 482))] -= dqdci;     // dwdot[HCO]/d[CH2OH]
  dqdci = -k_r * 2.000000 * sc[20];
  J[el(at(559, 478, 410, 426, 435))] -= dqdci;     // dwdot[CH2OH]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += 2 * dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(561, 532, 454, 468, 485))] -= dqdci;     // dwdot[HCO]/d[CH2O]
  dqdci = +k_f * sc[19];
  J[el(at(586, 479, 411, 427, 449))] -= dqdci;     // dwdot[CH2OH]/d[HCO]
  J[el(at(587, 506, 432, 448, 472))] += 2 * dqdci; // dwdot[CH2O]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] -= dqdci;     // dwdot[HCO]/d[HCO]
  J[el(at(721, 484, 412, 428, 452))] -= dqdT;      // dwdot[CH2OH]/dT
  J[el(at(722, 511, 433, 449, 475))] += 2 * dqdT;  // dwdot[CH2O]/dT
  J[el(at(723, 538, 460, 470, 502))] -= dqdT;      // dwdot[HCO]/dT

  // reaction 84: CH2OH + OH <=> CH2O + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[19];
  k_f = pele::physics::pack::splat<R>(24000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[5] * sc[20];
  Kc =
    (kc_fast ? (inv_ge[6] * inv_ge[19] * ge[20] * ge[5])
             : exp(-g_RT[5] + g_RT[6] + g_RT[19] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[19]) + (h_RT[5] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[5] += q;  // H2O
  wdot[6] -= q;  // OH
  wdot[19] -= q; // CH2OH
  wdot[20] += q; // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(154, 463, 402, 416, 440))] -= dqdci; // dwdot[CH2OH]/d[H2O]
  J[el(at(155, 490, 417, 437, 463))] += dqdci; // dwdot[CH2O]/d[H2O]
  dqdci = +k_f * sc[19];
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(181, 464, 403, 417, 441))] -= dqdci; // dwdot[CH2OH]/d[OH]
  J[el(at(182, 491, 418, 438, 464))] += dqdci; // dwdot[CH2O]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(518, 126, 123, 123, 110))] += dqdci; // dwdot[H2O]/d[CH2OH]
  J[el(at(519, 153, 150, 148, 137))] -= dqdci; // dwdot[OH]/d[CH2OH]
  J[el(at(532, 477, 409, 425, 432))] -= dqdci; // dwdot[CH2OH]/d[CH2OH]
  J[el(at(533, 504, 430, 446, 455))] += dqdci; // dwdot[CH2O]/d[CH2OH]
  dqdci = -k_r * sc[5];
  J[el(at(545, 127, 124, 124, 113))] += dqdci; // dwdot[H2O]/d[CH2O]
  J[el(at(546, 154, 151, 149, 140))] -= dqdci; // dwdot[OH]/d[CH2O]
  J[el(at(559, 478, 410, 426, 435))] -= dqdci; // dwdot[CH2OH]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(721, 484, 412, 428, 452))] -= dqdT;  // dwdot[CH2OH]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 85: CH2OH + O <=> CH2O + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[19];
  k_f = pele::physics::pack::splat<R>(42000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[6] * sc[20];
  Kc =
    (kc_fast ? (ge[6] * inv_ge[19] * ge[20] * inv_ge[4])
             : exp(g_RT[4] - g_RT[6] + g_RT[19] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[19]) + (h_RT[6] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[4] -= q;  // O
  wdot[6] += q;  // OH
  wdot[19] -= q; // CH2OH
  wdot[20] += q; // CH2O
  dqdci = +k_f * sc[19];
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(114, 138, 135, 138, 144))] += dqdci; // dwdot[OH]/d[O]
  J[el(at(127, 462, 401, 415, 439))] -= dqdci; // dwdot[CH2OH]/d[O]
  J[el(at(128, 489, 416, 436, 462))] += dqdci; // dwdot[CH2O]/d[O]
  dqdci = -k_r * sc[20];
  J[el(at(166, 86, 83, 90, 92))] -= dqdci;     // dwdot[O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(181, 464, 403, 417, 441))] -= dqdci; // dwdot[CH2OH]/d[OH]
  J[el(at(182, 491, 418, 438, 464))] += dqdci; // dwdot[CH2O]/d[OH]
  dqdci = +k_f * sc[4];
  J[el(at(517, 99, 96, 98, 83))] -= dqdci;     // dwdot[O]/d[CH2OH]
  J[el(at(519, 153, 150, 148, 137))] += dqdci; // dwdot[OH]/d[CH2OH]
  J[el(at(532, 477, 409, 425, 432))] -= dqdci; // dwdot[CH2OH]/d[CH2OH]
  J[el(at(533, 504, 430, 446, 455))] += dqdci; // dwdot[CH2O]/d[CH2OH]
  dqdci = -k_r * sc[6];
  J[el(at(544, 100, 97, 99, 86))] -= dqdci;    // dwdot[O]/d[CH2O]
  J[el(at(546, 154, 151, 149, 140))] += dqdci; // dwdot[OH]/d[CH2O]
  J[el(at(559, 478, 410, 426, 435))] -= dqdci; // dwdot[CH2OH]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(721, 484, 412, 428, 452))] -= dqdT;  // dwdot[CH2OH]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 86: CH3O + O2 <=> CH2O + HO2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[18];
  k_f = 4.38e-25 * exp(9.5 * logT - (-2768.21065377671) * invT);
  dlnkfdT = 9.5 * invT + (-2768.21065377671) * invT2;
  // reverse
  phi_r = sc[8] * sc[20];
  Kc =
    (kc_fast ? (inv_ge[3] * ge[8] * inv_ge[18] * ge[20])
             : exp(g_RT[3] - g_RT[8] + g_RT[18] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[3] + h_RT[18]) + (h_RT[8] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[8] += q;  // HO2
  wdot[18] -= q; // CH3O
  wdot[20] += q; // CH2O
  dqdci = +k_f * sc[18];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;      // dwdot[O2]/d[O2]
  J[el(at(89, 191, 180, 184, 192))] += dqdci;  // dwdot[HO2]/d[O2]
  J[el(at(99, 434, 374, 393, 416))] -= dqdci;  // dwdot[CH3O]/d[O2]
  J[el(at(101, 488, 415, 435, 461))] += dqdci; // dwdot[CH2O]/d[O2]
  dqdci = -k_r * sc[20];
  J[el(at(219, 61, 61, 67, 67))] -= dqdci;     // dwdot[O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] += dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(234, 439, 379, 398, 421))] -= dqdci; // dwdot[CH3O]/d[HO2]
  J[el(at(236, 493, 420, 440, 466))] += dqdci; // dwdot[CH2O]/d[HO2]
  dqdci = +k_f * sc[3];
  J[el(at(489, 71, 70, 59, 72))] -= dqdci;     // dwdot[O2]/d[CH3O]
  J[el(at(494, 206, 195, 181, 202))] += dqdci; // dwdot[HO2]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] -= dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(506, 503, 429, 432, 471))] += dqdci; // dwdot[CH2O]/d[CH3O]
  dqdci = -k_r * sc[8];
  J[el(at(543, 73, 72, 74, 59))] -= dqdci;     // dwdot[O2]/d[CH2O]
  J[el(at(548, 208, 197, 196, 189))] += dqdci; // dwdot[HO2]/d[CH2O]
  J[el(at(558, 451, 391, 405, 413))] -= dqdci; // dwdot[CH3O]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(710, 214, 203, 198, 206))] += dqdT;  // dwdot[HO2]/dT
  J[el(at(720, 457, 397, 407, 430))] -= dqdT;  // dwdot[CH3O]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 87: CH3O + H <=> CH2O + H2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[18];
  k_f = pele::physics::pack::splat<R>(20000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[1] * sc[20];
  Kc =
    (kc_fast ? (ge[1] * inv_ge[18] * ge[20] * inv_ge[2])
             : exp(-g_RT[1] + g_RT[2] + g_RT[18] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[18]) + (h_RT[1] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[2] -= q;  // H
  wdot[18] -= q; // CH3O
  wdot[20] += q; // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] -= dqdci;     // dwdot[H]/d[H2]
  J[el(at(45, 432, 372, 391, 414))] -= dqdci; // dwdot[CH3O]/d[H2]
  J[el(at(47, 486, 413, 433, 459))] += dqdci; // dwdot[CH2O]/d[H2]
  dqdci = +k_f * sc[18];
  J[el(at(55, 3, 3, 11, 10))] += dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(72, 433, 373, 392, 415))] -= dqdci; // dwdot[CH3O]/d[H]
  J[el(at(74, 487, 414, 434, 460))] += dqdci; // dwdot[CH2O]/d[H]
  dqdci = +k_f * sc[2];
  J[el(at(487, 18, 18, 9, 21))] += dqdci;      // dwdot[H2]/d[CH3O]
  J[el(at(488, 44, 44, 34, 48))] -= dqdci;     // dwdot[H]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] -= dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(506, 503, 429, 432, 471))] += dqdci; // dwdot[CH2O]/d[CH3O]
  dqdci = -k_r * sc[1];
  J[el(at(541, 20, 20, 24, 8))] += dqdci;      // dwdot[H2]/d[CH2O]
  J[el(at(542, 46, 46, 49, 35))] -= dqdci;     // dwdot[H]/d[CH2O]
  J[el(at(558, 451, 391, 405, 413))] -= dqdci; // dwdot[CH3O]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(720, 457, 397, 407, 430))] -= dqdT;  // dwdot[CH3O]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 88: CH3O + HO2 <=> CH2O + H2O2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[8] * sc[18];
  k_f = pele::physics::pack::splat<R>(301000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[7] * sc[20];
  Kc =
    (kc_fast ? (inv_ge[8] * ge[20] * inv_ge[18] * ge[7])
             : exp(-g_RT[7] + g_RT[8] + g_RT[18] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[8] + h_RT[18]) + (h_RT[7] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[7] += q;  // H2O2
  wdot[8] -= q;  // HO2
  wdot[18] -= q; // CH3O
  wdot[20] += q; // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(196, 168, 164, 165, 169))] += dqdci; // dwdot[H2O2]/d[H2O2]
  J[el(at(197, 195, 184, 188, 196))] -= dqdci; // dwdot[HO2]/d[H2O2]
  J[el(at(207, 438, 378, 397, 420))] -= dqdci; // dwdot[CH3O]/d[H2O2]
  J[el(at(209, 492, 419, 439, 465))] += dqdci; // dwdot[CH2O]/d[H2O2]
  dqdci = +k_f * sc[18];
  J[el(at(223, 169, 165, 166, 170))] += dqdci; // dwdot[H2O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(234, 439, 379, 398, 421))] -= dqdci; // dwdot[CH3O]/d[HO2]
  J[el(at(236, 493, 420, 440, 466))] += dqdci; // dwdot[CH2O]/d[HO2]
  dqdci = +k_f * sc[8];
  J[el(at(493, 179, 170, 158, 175))] += dqdci; // dwdot[H2O2]/d[CH3O]
  J[el(at(494, 206, 195, 181, 202))] -= dqdci; // dwdot[HO2]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] -= dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(506, 503, 429, 432, 471))] += dqdci; // dwdot[CH2O]/d[CH3O]
  dqdci = -k_r * sc[7];
  J[el(at(547, 181, 172, 173, 162))] += dqdci; // dwdot[H2O2]/d[CH2O]
  J[el(at(548, 208, 197, 196, 189))] -= dqdci; // dwdot[HO2]/d[CH2O]
  J[el(at(558, 451, 391, 405, 413))] -= dqdci; // dwdot[CH3O]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(709, 187, 176, 175, 179))] += dqdT;  // dwdot[H2O2]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT
  J[el(at(720, 457, 397, 407, 430))] -= dqdT;  // dwdot[CH3O]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 89: CH3 + CH3O <=> CH2O + CH4
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[12] * sc[18];
  k_f = pele::physics::pack::splat<R>(12000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[11] * sc[20];
  Kc =
    (kc_fast ? (inv_ge[18] * ge[11] * inv_ge[12] * ge[20])
             : exp(-g_RT[11] + g_RT[12] + g_RT[18] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[12] + h_RT[18]) + (h_RT[11] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[11] += q; // CH4
  wdot[12] -= q; // CH3
  wdot[18] -= q; // CH3O
  wdot[20] += q; // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(308, 280, 255, 259, 252))] += dqdci; // dwdot[CH4]/d[CH4]
  J[el(at(309, 307, 276, 280, 279))] -= dqdci; // dwdot[CH3]/d[CH4]
  J[el(at(315, 442, 382, 401, 412))] -= dqdci; // dwdot[CH3O]/d[CH4]
  J[el(at(317, 496, 423, 443, 457))] += dqdci; // dwdot[CH2O]/d[CH4]
  dqdci = +k_f * sc[18];
  J[el(at(335, 281, 256, 260, 263))] += dqdci; // dwdot[CH4]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(342, 443, 383, 402, 423))] -= dqdci; // dwdot[CH3O]/d[CH3]
  J[el(at(344, 497, 424, 444, 468))] += dqdci; // dwdot[CH2O]/d[CH3]
  dqdci = +k_f * sc[12];
  J[el(at(497, 287, 260, 248, 266))] += dqdci; // dwdot[CH4]/d[CH3O]
  J[el(at(498, 314, 283, 269, 293))] -= dqdci; // dwdot[CH3]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] -= dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(506, 503, 429, 432, 471))] += dqdci; // dwdot[CH2O]/d[CH3O]
  dqdci = -k_r * sc[11];
  J[el(at(551, 289, 262, 263, 253))] += dqdci; // dwdot[CH4]/d[CH2O]
  J[el(at(552, 316, 285, 284, 280))] -= dqdci; // dwdot[CH3]/d[CH2O]
  J[el(at(558, 451, 391, 405, 413))] -= dqdci; // dwdot[CH3O]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(713, 295, 264, 265, 270))] += dqdT;  // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(720, 457, 397, 407, 430))] -= dqdT;  // dwdot[CH3O]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 90: 2 CH3O <=> CH2O + CH3OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = (sc[18] * sc[18]);
  k_f = pele::physics::pack::splat<R>(60300000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[17] * sc[20];
  Kc =
    (kc_fast ? (inv_ge[18] * ge[20] * inv_ge[18] * ge[17])
             : exp(-g_RT[17] + 2.000000 * g_RT[18] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(2.000000 * h_RT[18]) + (h_RT[17] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[17] += q;     // CH3OH
  wdot[18] -= 2 * q; // CH3O
  wdot[20] += q;     // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(476, 421, 365, 382, 384))] += dqdci;      // dwdot[CH3OH]/d[CH3OH]
  J[el(at(477, 448, 388, 403, 411))] += -2 * dqdci; // dwdot[CH3O]/d[CH3OH]
  J[el(at(479, 502, 428, 445, 456))] += dqdci;      // dwdot[CH2O]/d[CH3OH]
  dqdci = +k_f * 2.000000 * sc[18];
  J[el(at(503, 422, 366, 369, 399))] += dqdci;      // dwdot[CH3OH]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] += -2 * dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(506, 503, 429, 432, 471))] += dqdci;      // dwdot[CH2O]/d[CH3O]
  dqdci = -k_r * sc[17];
  J[el(at(557, 424, 368, 384, 386))] += dqdci;      // dwdot[CH3OH]/d[CH2O]
  J[el(at(558, 451, 391, 405, 413))] += -2 * dqdci; // dwdot[CH3O]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci;      // dwdot[CH2O]/d[CH2O]
  J[el(at(719, 430, 370, 386, 403))] += dqdT;       // dwdot[CH3OH]/dT
  J[el(at(720, 457, 397, 407, 430))] += -2 * dqdT;  // dwdot[CH3O]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;       // dwdot[CH2O]/dT

  // reaction 91: CH2O + O <=> HCO + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[20];
  k_f = 6260.0 * exp(1.15 * logT - (1137.27614570721) * invT);
  dlnkfdT = 1.15 * invT + (1137.27614570721) * invT2;
  // reverse
  phi_r = sc[6] * sc[21];
  Kc =
    (kc_fast ? (ge[6] * ge[21] * inv_ge[20] * inv_ge[4])
             : exp(g_RT[4] - g_RT[6] + g_RT[20] - g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[20]) + (h_RT[6] + h_RT[21]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[4] -= q;  // O
  wdot[6] += q;  // OH
  wdot[20] -= q; // CH2O
  wdot[21] += q; // HCO
  dqdci = +k_f * sc[20];
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(114, 138, 135, 138, 144))] += dqdci; // dwdot[OH]/d[O]
  J[el(at(128, 489, 416, 436, 462))] -= dqdci; // dwdot[CH2O]/d[O]
  J[el(at(129, 516, 438, 457, 489))] += dqdci; // dwdot[HCO]/d[O]
  dqdci = -k_r * sc[21];
  J[el(at(166, 86, 83, 90, 92))] -= dqdci;     // dwdot[O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(182, 491, 418, 438, 464))] -= dqdci; // dwdot[CH2O]/d[OH]
  J[el(at(183, 518, 440, 459, 491))] += dqdci; // dwdot[HCO]/d[OH]
  dqdci = +k_f * sc[4];
  J[el(at(544, 100, 97, 99, 86))] -= dqdci;    // dwdot[O]/d[CH2O]
  J[el(at(546, 154, 151, 149, 140))] += dqdci; // dwdot[OH]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] -= dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(561, 532, 454, 468, 485))] += dqdci; // dwdot[HCO]/d[CH2O]
  dqdci = -k_r * sc[6];
  J[el(at(571, 101, 98, 100, 100))] -= dqdci;  // dwdot[O]/d[HCO]
  J[el(at(573, 155, 152, 150, 154))] += dqdci; // dwdot[OH]/d[HCO]
  J[el(at(587, 506, 432, 448, 472))] -= dqdci; // dwdot[CH2O]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] += dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(722, 511, 433, 449, 475))] -= dqdT;  // dwdot[CH2O]/dT
  J[el(at(723, 538, 460, 470, 502))] += dqdT;  // dwdot[HCO]/dT

  // reaction 92: CH2O + H <=> H2 + HCO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[20];
  k_f = 57.4 * exp(1.9 * logT - (1378.82152178662) * invT);
  dlnkfdT = 1.9 * invT + (1378.82152178662) * invT2;
  // reverse
  phi_r = sc[1] * sc[21];
  Kc =
    (kc_fast ? (ge[1] * ge[21] * inv_ge[20] * inv_ge[2])
             : exp(-g_RT[1] + g_RT[2] + g_RT[20] - g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[20]) + (h_RT[1] + h_RT[21]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[2] -= q;  // H
  wdot[20] -= q; // CH2O
  wdot[21] += q; // HCO
  dqdci = -k_r * sc[21];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] -= dqdci;     // dwdot[H]/d[H2]
  J[el(at(47, 486, 413, 433, 459))] -= dqdci; // dwdot[CH2O]/d[H2]
  J[el(at(48, 513, 435, 454, 486))] += dqdci; // dwdot[HCO]/d[H2]
  dqdci = +k_f * sc[20];
  J[el(at(55, 3, 3, 11, 10))] += dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(74, 487, 414, 434, 460))] -= dqdci; // dwdot[CH2O]/d[H]
  J[el(at(75, 514, 436, 455, 487))] += dqdci; // dwdot[HCO]/d[H]
  dqdci = +k_f * sc[2];
  J[el(at(541, 20, 20, 24, 8))] += dqdci;      // dwdot[H2]/d[CH2O]
  J[el(at(542, 46, 46, 49, 35))] -= dqdci;     // dwdot[H]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] -= dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(561, 532, 454, 468, 485))] += dqdci; // dwdot[HCO]/d[CH2O]
  dqdci = -k_r * sc[1];
  J[el(at(568, 21, 21, 25, 22))] += dqdci;     // dwdot[H2]/d[HCO]
  J[el(at(569, 47, 47, 50, 49))] -= dqdci;     // dwdot[H]/d[HCO]
  J[el(at(587, 506, 432, 448, 472))] -= dqdci; // dwdot[CH2O]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] += dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(722, 511, 433, 449, 475))] -= dqdT;  // dwdot[CH2O]/dT
  J[el(at(723, 538, 460, 470, 502))] += dqdT;  // dwdot[HCO]/dT

  // reaction 93: CH2O + OH <=> H2O + HCO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[20];
  k_f = 78.2 * exp(1.63 * logT - (-530.896607841198) * invT);
  dlnkfdT = 1.63 * invT + (-530.896607841198) * invT2;
  // reverse
  phi_r = sc[5] * sc[21];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[21] * inv_ge[20] * ge[5])
             : exp(-g_RT[5] + g_RT[6] + g_RT[20] - g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[20]) + (h_RT[5] + h_RT[21]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[5] += q;  // H2O
  wdot[6] -= q;  // OH
  wdot[20] -= q; // CH2O
  wdot[21] += q; // HCO
  dqdci = -k_r * sc[21];
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(155, 490, 417, 437, 463))] -= dqdci; // dwdot[CH2O]/d[H2O]
  J[el(at(156, 517, 439, 458, 490))] += dqdci; // dwdot[HCO]/d[H2O]
  dqdci = +k_f * sc[20];
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(182, 491, 418, 438, 464))] -= dqdci; // dwdot[CH2O]/d[OH]
  J[el(at(183, 518, 440, 459, 491))] += dqdci; // dwdot[HCO]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(545, 127, 124, 124, 113))] += dqdci; // dwdot[H2O]/d[CH2O]
  J[el(at(546, 154, 151, 149, 140))] -= dqdci; // dwdot[OH]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] -= dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(561, 532, 454, 468, 485))] += dqdci; // dwdot[HCO]/d[CH2O]
  dqdci = -k_r * sc[5];
  J[el(at(572, 128, 125, 125, 127))] += dqdci; // dwdot[H2O]/d[HCO]
  J[el(at(573, 155, 152, 150, 154))] -= dqdci; // dwdot[OH]/d[HCO]
  J[el(at(587, 506, 432, 448, 472))] -= dqdci; // dwdot[CH2O]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] += dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(722, 511, 433, 449, 475))] -= dqdT;  // dwdot[CH2O]/dT
  J[el(at(723, 538, 460, 470, 502))] += dqdT;  // dwdot[HCO]/dT

  // reaction 94: CH2O + HO2 <=> H2O2 + HCO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[8] * sc[20];
  k_f = 0.0188 * exp(2.7 * logT - (5797.08902590578) * invT);
  dlnkfdT = 2.7 * invT + (5797.08902590578) * invT2;
  // reverse
  phi_r = sc[7] * sc[21];
  Kc =
    (kc_fast ? (ge[21] * inv_ge[8] * ge[7] * inv_ge[20])
             : exp(-g_RT[7] + g_RT[8] + g_RT[20] - g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[8] + h_RT[20]) + (h_RT[7] + h_RT[21]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[7] += q;  // H2O2
  wdot[8] -= q;  // HO2
  wdot[20] -= q; // CH2O
  wdot[21] += q; // HCO
  dqdci = -k_r * sc[21];
  J[el(at(196, 168, 164, 165, 169))] += dqdci; // dwdot[H2O2]/d[H2O2]
  J[el(at(197, 195, 184, 188, 196))] -= dqdci; // dwdot[HO2]/d[H2O2]
  J[el(at(209, 492, 419, 439, 465))] -= dqdci; // dwdot[CH2O]/d[H2O2]
  J[el(at(210, 519, 441, 460, 492))] += dqdci; // dwdot[HCO]/d[H2O2]
  dqdci = +k_f * sc[20];
  J[el(at(223, 169, 165, 166, 170))] += dqdci; // dwdot[H2O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(236, 493, 420, 440, 466))] -= dqdci; // dwdot[CH2O]/d[HO2]
  J[el(at(237, 520, 442, 461, 493))] += dqdci; // dwdot[HCO]/d[HO2]
  dqdci = +k_f * sc[8];
  J[el(at(547, 181, 172, 173, 162))] += dqdci; // dwdot[H2O2]/d[CH2O]
  J[el(at(548, 208, 197, 196, 189))] -= dqdci; // dwdot[HO2]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] -= dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(561, 532, 454, 468, 485))] += dqdci; // dwdot[HCO]/d[CH2O]
  dqdci = -k_r * sc[7];
  J[el(at(574, 182, 173, 174, 176))] += dqdci; // dwdot[H2O2]/d[HCO]
  J[el(at(575, 209, 198, 197, 203))] -= dqdci; // dwdot[HO2]/d[HCO]
  J[el(at(587, 506, 432, 448, 472))] -= dqdci; // dwdot[CH2O]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] += dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(709, 187, 176, 175, 179))] += dqdT;  // dwdot[H2O2]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT
  J[el(at(722, 511, 433, 449, 475))] -= dqdT;  // dwdot[CH2O]/dT
  J[el(at(723, 538, 460, 470, 502))] += dqdT;  // dwdot[HCO]/dT

  // reaction 95: CH2O + CH3 <=> CH4 + HCO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[12] * sc[20];
  k_f = 3.83e-05 * exp(3.36 * logT - (2169.88262844668) * invT);
  dlnkfdT = 3.36 * invT + (2169.88262844668) * invT2;
  // reverse
  phi_r = sc[11] * sc[21];
  Kc =
    (kc_fast ? (ge[21] * inv_ge[12] * inv_ge[20] * ge[11])
             : exp(-g_RT[11] + g_RT[12] + g_RT[20] - g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[12] + h_RT[20]) + (h_RT[11] + h_RT[21]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[11] += q; // CH4
  wdot[12] -= q; // CH3
  wdot[20] -= q; // CH2O
  wdot[21] += q; // HCO
  dqdci = -k_r * sc[21];
  J[el(at(308, 280, 255, 259, 252))] += dqdci; // dwdot[CH4]/d[CH4]
  J[el(at(309, 307, 276, 280, 279))] -= dqdci; // dwdot[CH3]/d[CH4]
  J[el(at(317, 496, 423, 443, 457))] -= dqdci; // dwdot[CH2O]/d[CH4]
  J[el(at(318, 523, 445, 464, 484))] += dqdci; // dwdot[HCO]/d[CH4]
  dqdci = +k_f * sc[20];
  J[el(at(335, 281, 256, 260, 263))] += dqdci; // dwdot[CH4]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(344, 497, 424, 444, 468))] -= dqdci; // dwdot[CH2O]/d[CH3]
  J[el(at(345, 524, 446, 465, 495))] += dqdci; // dwdot[HCO]/d[CH3]
  dqdci = +k_f * sc[12];
  J[el(at(551, 289, 262, 263, 253))] += dqdci; // dwdot[CH4]/d[CH2O]
  J[el(at(552, 316, 285, 284, 280))] -= dqdci; // dwdot[CH3]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] -= dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(561, 532, 454, 468, 485))] += dqdci; // dwdot[HCO]/d[CH2O]
  dqdci = -k_r * sc[11];
  J[el(at(578, 290, 263, 264, 267))] += dqdci; // dwdot[CH4]/d[HCO]
  J[el(at(579, 317, 286, 285, 294))] -= dqdci; // dwdot[CH3]/d[HCO]
  J[el(at(587, 506, 432, 448, 472))] -= dqdci; // dwdot[CH2O]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] += dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(713, 295, 264, 265, 270))] += dqdT;  // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(722, 511, 433, 449, 475))] -= dqdT;  // dwdot[CH2O]/dT
  J[el(at(723, 538, 460, 470, 502))] += dqdT;  // dwdot[HCO]/dT

  // reaction 96: CH2O + CH3O <=> CH3OH + HCO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[18] * sc[20];
  k_f = 662000.0 * exp(-(1154.38560984617) * invT);
  dlnkfdT = (1154.38560984617) * invT2;
  // reverse
  phi_r = sc[17] * sc[21];
  Kc =
    (kc_fast ? (ge[21] * inv_ge[18] * inv_ge[20] * ge[17])
             : exp(-g_RT[17] + g_RT[18] + g_RT[20] - g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[18] + h_RT[20]) + (h_RT[17] + h_RT[21]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[17] += q; // CH3OH
  wdot[18] -= q; // CH3O
  wdot[20] -= q; // CH2O
  wdot[21] += q; // HCO
  dqdci = -k_r * sc[21];
  J[el(at(476, 421, 365, 382, 384))] += dqdci; // dwdot[CH3OH]/d[CH3OH]
  J[el(at(477, 448, 388, 403, 411))] -= dqdci; // dwdot[CH3O]/d[CH3OH]
  J[el(at(479, 502, 428, 445, 456))] -= dqdci; // dwdot[CH2O]/d[CH3OH]
  J[el(at(480, 529, 451, 466, 483))] += dqdci; // dwdot[HCO]/d[CH3OH]
  dqdci = +k_f * sc[20];
  J[el(at(503, 422, 366, 369, 399))] += dqdci; // dwdot[CH3OH]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] -= dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(506, 503, 429, 432, 471))] -= dqdci; // dwdot[CH2O]/d[CH3O]
  J[el(at(507, 530, 452, 453, 498))] += dqdci; // dwdot[HCO]/d[CH3O]
  dqdci = +k_f * sc[18];
  J[el(at(557, 424, 368, 384, 386))] += dqdci; // dwdot[CH3OH]/d[CH2O]
  J[el(at(558, 451, 391, 405, 413))] -= dqdci; // dwdot[CH3O]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] -= dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(561, 532, 454, 468, 485))] += dqdci; // dwdot[HCO]/d[CH2O]
  dqdci = -k_r * sc[17];
  J[el(at(584, 425, 369, 385, 400))] += dqdci; // dwdot[CH3OH]/d[HCO]
  J[el(at(585, 452, 392, 406, 427))] -= dqdci; // dwdot[CH3O]/d[HCO]
  J[el(at(587, 506, 432, 448, 472))] -= dqdci; // dwdot[CH2O]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] += dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(719, 430, 370, 386, 403))] += dqdT;  // dwdot[CH3OH]/dT
  J[el(at(720, 457, 397, 407, 430))] -= dqdT;  // dwdot[CH3O]/dT
  J[el(at(722, 511, 433, 449, 475))] -= dqdT;  // dwdot[CH2O]/dT
  J[el(at(723, 538, 460, 470, 502))] += dqdT;  // dwdot[HCO]/dT

  // reaction 98: HCO + O2 <=> CO + HO2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[3] * sc[21];
  k_f = 7580000.0 * exp(-(206.320008734494) * invT);
  dlnkfdT = (206.320008734494) * invT2;
  // reverse
  phi_r = sc[8] * sc[9];
  Kc =
    (kc_fast ? (inv_ge[3] * ge[8] * inv_ge[21] * ge[9])
             : exp(g_RT[3] - g_RT[8] - g_RT[9] + g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[3] + h_RT[21]) + (h_RT[8] + h_RT[9]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[3] -= q;  // O2
  wdot[8] += q;  // HO2
  wdot[9] += q;  // CO
  wdot[21] -= q; // HCO
  dqdci = +k_f * sc[21];
  J[el(at(84, 56, 56, 62, 62))] -= dqdci;      // dwdot[O2]/d[O2]
  J[el(at(89, 191, 180, 184, 192))] += dqdci;  // dwdot[HO2]/d[O2]
  J[el(at(90, 218, 207, 209, 219))] += dqdci;  // dwdot[CO]/d[O2]
  J[el(at(102, 515, 437, 456, 488))] -= dqdci; // dwdot[HCO]/d[O2]
  dqdci = -k_r * sc[9];
  J[el(at(219, 61, 61, 67, 67))] -= dqdci;     // dwdot[O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] += dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(225, 223, 212, 214, 224))] += dqdci; // dwdot[CO]/d[HO2]
  J[el(at(237, 520, 442, 461, 493))] -= dqdci; // dwdot[HCO]/d[HO2]
  dqdci = -k_r * sc[8];
  J[el(at(246, 62, 62, 68, 68))] -= dqdci;     // dwdot[O2]/d[CO]
  J[el(at(251, 197, 186, 190, 198))] += dqdci; // dwdot[HO2]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(264, 521, 443, 462, 494))] -= dqdci; // dwdot[HCO]/d[CO]
  dqdci = +k_f * sc[3];
  J[el(at(570, 74, 73, 75, 73))] -= dqdci;     // dwdot[O2]/d[HCO]
  J[el(at(575, 209, 198, 197, 203))] += dqdci; // dwdot[HO2]/d[HCO]
  J[el(at(576, 236, 225, 222, 230))] += dqdci; // dwdot[CO]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] -= dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(705, 79, 76, 76, 76))] -= dqdT;      // dwdot[O2]/dT
  J[el(at(710, 214, 203, 198, 206))] += dqdT;  // dwdot[HO2]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(723, 538, 460, 470, 502))] -= dqdT;  // dwdot[HCO]/dT

  // reaction 99: HCO + O <=> CO + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[21];
  k_f = pele::physics::pack::splat<R>(30200000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[6] * sc[9];
  Kc =
    (kc_fast ? (ge[6] * inv_ge[21] * ge[9] * inv_ge[4])
             : exp(g_RT[4] - g_RT[6] - g_RT[9] + g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[21]) + (h_RT[6] + h_RT[9]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[4] -= q;  // O
  wdot[6] += q;  // OH
  wdot[9] += q;  // CO
  wdot[21] -= q; // HCO
  dqdci = +k_f * sc[21];
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(114, 138, 135, 138, 144))] += dqdci; // dwdot[OH]/d[O]
  J[el(at(117, 219, 208, 210, 220))] += dqdci; // dwdot[CO]/d[O]
  J[el(at(129, 516, 438, 457, 489))] -= dqdci; // dwdot[HCO]/d[O]
  dqdci = -k_r * sc[9];
  J[el(at(166, 86, 83, 90, 92))] -= dqdci;     // dwdot[O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(171, 221, 210, 212, 222))] += dqdci; // dwdot[CO]/d[OH]
  J[el(at(183, 518, 440, 459, 491))] -= dqdci; // dwdot[HCO]/d[OH]
  dqdci = -k_r * sc[6];
  J[el(at(247, 89, 86, 93, 95))] -= dqdci;     // dwdot[O]/d[CO]
  J[el(at(249, 143, 140, 143, 149))] += dqdci; // dwdot[OH]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(264, 521, 443, 462, 494))] -= dqdci; // dwdot[HCO]/d[CO]
  dqdci = +k_f * sc[4];
  J[el(at(571, 101, 98, 100, 100))] -= dqdci;  // dwdot[O]/d[HCO]
  J[el(at(573, 155, 152, 150, 154))] += dqdci; // dwdot[OH]/d[HCO]
  J[el(at(576, 236, 225, 222, 230))] += dqdci; // dwdot[CO]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] -= dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(723, 538, 460, 470, 502))] -= dqdT;  // dwdot[HCO]/dT

  // reaction 100: H + HCO <=> CO + H2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[21];
  k_f = pele::physics::pack::splat<R>(73400000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[1] * sc[9];
  Kc =
    (kc_fast ? (ge[1] * inv_ge[21] * ge[9] * inv_ge[2])
             : exp(-g_RT[1] + g_RT[2] - g_RT[9] + g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[21]) + (h_RT[1] + h_RT[9]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[2] -= q;  // H
  wdot[9] += q;  // CO
  wdot[21] -= q; // HCO
  dqdci = -k_r * sc[9];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(29, 27, 27, 35, 36))] -= dqdci;     // dwdot[H]/d[H2]
  J[el(at(36, 216, 205, 207, 217))] += dqdci; // dwdot[CO]/d[H2]
  J[el(at(48, 513, 435, 454, 486))] -= dqdci; // dwdot[HCO]/d[H2]
  dqdci = +k_f * sc[21];
  J[el(at(55, 3, 3, 11, 10))] += dqdci;       // dwdot[H2]/d[H]
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(63, 217, 206, 208, 218))] += dqdci; // dwdot[CO]/d[H]
  J[el(at(75, 514, 436, 455, 487))] -= dqdci; // dwdot[HCO]/d[H]
  dqdci = -k_r * sc[1];
  J[el(at(244, 10, 10, 18, 17))] += dqdci;     // dwdot[H2]/d[CO]
  J[el(at(245, 35, 35, 43, 44))] -= dqdci;     // dwdot[H]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(264, 521, 443, 462, 494))] -= dqdci; // dwdot[HCO]/d[CO]
  dqdci = +k_f * sc[2];
  J[el(at(568, 21, 21, 25, 22))] += dqdci;     // dwdot[H2]/d[HCO]
  J[el(at(569, 47, 47, 50, 49))] -= dqdci;     // dwdot[H]/d[HCO]
  J[el(at(576, 236, 225, 222, 230))] += dqdci; // dwdot[CO]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] -= dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(723, 538, 460, 470, 502))] -= dqdT;  // dwdot[HCO]/dT

  // reaction 101: HCO + OH <=> CO + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[21];
  k_f = pele::physics::pack::splat<R>(30110000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[5] * sc[9];
  Kc =
    (kc_fast ? (inv_ge[6] * inv_ge[21] * ge[9] * ge[5])
             : exp(-g_RT[5] + g_RT[6] - g_RT[9] + g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[21]) + (h_RT[5] + h_RT[9]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[5] += q;  // H2O
  wdot[6] -= q;  // OH
  wdot[9] += q;  // CO
  wdot[21] -= q; // HCO
  dqdci = -k_r * sc[9];
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(144, 220, 209, 211, 221))] += dqdci; // dwdot[CO]/d[H2O]
  J[el(at(156, 517, 439, 458, 490))] -= dqdci; // dwdot[HCO]/d[H2O]
  dqdci = +k_f * sc[21];
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(171, 221, 210, 212, 222))] += dqdci; // dwdot[CO]/d[OH]
  J[el(at(183, 518, 440, 459, 491))] -= dqdci; // dwdot[HCO]/d[OH]
  dqdci = -k_r * sc[5];
  J[el(at(248, 116, 113, 118, 122))] += dqdci; // dwdot[H2O]/d[CO]
  J[el(at(249, 143, 140, 143, 149))] -= dqdci; // dwdot[OH]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(264, 521, 443, 462, 494))] -= dqdci; // dwdot[HCO]/d[CO]
  dqdci = +k_f * sc[6];
  J[el(at(572, 128, 125, 125, 127))] += dqdci; // dwdot[H2O]/d[HCO]
  J[el(at(573, 155, 152, 150, 154))] -= dqdci; // dwdot[OH]/d[HCO]
  J[el(at(576, 236, 225, 222, 230))] += dqdci; // dwdot[CO]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] -= dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(723, 538, 460, 470, 502))] -= dqdT;  // dwdot[HCO]/dT

  // reaction 102: CH3 + HCO <=> CH4 + CO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[12] * sc[21];
  k_f = pele::physics::pack::splat<R>(26500000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[9] * sc[11];
  Kc =
    (kc_fast ? (inv_ge[21] * ge[11] * inv_ge[12] * ge[9])
             : exp(-g_RT[9] - g_RT[11] + g_RT[12] + g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[12] + h_RT[21]) + (h_RT[9] + h_RT[11]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[9] += q;  // CO
  wdot[11] += q; // CH4
  wdot[12] -= q; // CH3
  wdot[21] -= q; // HCO
  dqdci = -k_r * sc[11];
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(254, 278, 254, 257, 262))] += dqdci; // dwdot[CH4]/d[CO]
  J[el(at(255, 305, 274, 278, 289))] -= dqdci; // dwdot[CH3]/d[CO]
  J[el(at(264, 521, 443, 462, 494))] -= dqdci; // dwdot[HCO]/d[CO]
  dqdci = -k_r * sc[9];
  J[el(at(306, 226, 215, 217, 215))] += dqdci; // dwdot[CO]/d[CH4]
  J[el(at(308, 280, 255, 259, 252))] += dqdci; // dwdot[CH4]/d[CH4]
  J[el(at(309, 307, 276, 280, 279))] -= dqdci; // dwdot[CH3]/d[CH4]
  J[el(at(318, 523, 445, 464, 484))] -= dqdci; // dwdot[HCO]/d[CH4]
  dqdci = +k_f * sc[21];
  J[el(at(333, 227, 216, 218, 226))] += dqdci; // dwdot[CO]/d[CH3]
  J[el(at(335, 281, 256, 260, 263))] += dqdci; // dwdot[CH4]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(345, 524, 446, 465, 495))] -= dqdci; // dwdot[HCO]/d[CH3]
  dqdci = +k_f * sc[12];
  J[el(at(576, 236, 225, 222, 230))] += dqdci; // dwdot[CO]/d[HCO]
  J[el(at(578, 290, 263, 264, 267))] += dqdci; // dwdot[CH4]/d[HCO]
  J[el(at(579, 317, 286, 285, 294))] -= dqdci; // dwdot[CH3]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] -= dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(713, 295, 264, 265, 270))] += dqdT;  // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(723, 538, 460, 470, 502))] -= dqdT;  // dwdot[HCO]/dT

  // reaction 103: 2 HCO <=> CH2O + CO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = (sc[21] * sc[21]);
  k_f = pele::physics::pack::splat<R>(18000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[9] * sc[20];
  Kc =
    (kc_fast ? (inv_ge[21] * inv_ge[21] * ge[9] * ge[20])
             : exp(-g_RT[9] - g_RT[20] + 2.000000 * g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(2.000000 * h_RT[21]) + (h_RT[9] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[9] += q;      // CO
  wdot[20] += q;     // CH2O
  wdot[21] -= 2 * q; // HCO
  dqdci = -k_r * sc[20];
  J[el(at(252, 224, 213, 215, 225))] += dqdci;      // dwdot[CO]/d[CO]
  J[el(at(263, 494, 421, 441, 467))] += dqdci;      // dwdot[CH2O]/d[CO]
  J[el(at(264, 521, 443, 462, 494))] += -2 * dqdci; // dwdot[HCO]/d[CO]
  dqdci = -k_r * sc[9];
  J[el(at(549, 235, 224, 221, 216))] += dqdci;      // dwdot[CO]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci;      // dwdot[CH2O]/d[CH2O]
  J[el(at(561, 532, 454, 468, 485))] += -2 * dqdci; // dwdot[HCO]/d[CH2O]
  dqdci = +k_f * 2.000000 * sc[21];
  J[el(at(576, 236, 225, 222, 230))] += dqdci;      // dwdot[CO]/d[HCO]
  J[el(at(587, 506, 432, 448, 472))] += dqdci;      // dwdot[CH2O]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] += -2 * dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(711, 241, 230, 223, 233))] += dqdT;       // dwdot[CO]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;       // dwdot[CH2O]/dT
  J[el(at(723, 538, 460, 470, 502))] += -2 * dqdT;  // dwdot[HCO]/dT

  // reaction 104: HCO + O <=> CO2 + H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[21];
  k_f = pele::physics::pack::splat<R>(30000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[2] * sc[10];
  Kc =
    (kc_fast ? (inv_ge[21] * ge[2] * inv_ge[4] * ge[10])
             : exp(-g_RT[2] + g_RT[4] - g_RT[10] + g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[21]) + (h_RT[2] + h_RT[10]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[4] -= q;  // O
  wdot[10] += q; // CO2
  wdot[21] -= q; // HCO
  dqdci = -k_r * sc[10];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(58, 82, 79, 86, 88))] -= dqdci;     // dwdot[O]/d[H]
  J[el(at(64, 244, 231, 229, 237))] += dqdci; // dwdot[CO2]/d[H]
  J[el(at(75, 514, 436, 455, 487))] -= dqdci; // dwdot[HCO]/d[H]
  dqdci = +k_f * sc[21];
  J[el(at(110, 30, 30, 38, 39))] += dqdci;     // dwdot[H]/d[O]
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(118, 246, 233, 231, 239))] += dqdci; // dwdot[CO2]/d[O]
  J[el(at(129, 516, 438, 457, 489))] -= dqdci; // dwdot[HCO]/d[O]
  dqdci = -k_r * sc[2];
  J[el(at(272, 36, 36, 44, 30))] += dqdci;     // dwdot[H]/d[CO2]
  J[el(at(274, 90, 87, 94, 81))] -= dqdci;     // dwdot[O]/d[CO2]
  J[el(at(280, 252, 237, 237, 234))] += dqdci; // dwdot[CO2]/d[CO2]
  J[el(at(291, 522, 444, 463, 480))] -= dqdci; // dwdot[HCO]/d[CO2]
  dqdci = +k_f * sc[4];
  J[el(at(569, 47, 47, 50, 49))] += dqdci;     // dwdot[H]/d[HCO]
  J[el(at(571, 101, 98, 100, 100))] -= dqdci;  // dwdot[O]/d[HCO]
  J[el(at(577, 263, 244, 243, 247))] += dqdci; // dwdot[CO2]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] -= dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(712, 268, 245, 244, 248))] += dqdT;  // dwdot[CO2]/dT
  J[el(at(723, 538, 460, 470, 502))] -= dqdT;  // dwdot[HCO]/dT

  // reaction 105: HCO + HO2 => CO2 + H + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[8] * sc[21];
  k_f = pele::physics::pack::splat<R>(30000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // rate of progress
  q = k_f * phi_f;
  dqdT = dlnkfdT * k_f * phi_f;
  // update wdot
  wdot[2] += q;  // H
  wdot[6] += q;  // OH
  wdot[8] -= q;  // HO2
  wdot[10] += q; // CO2
  wdot[21] -= q; // HCO
  dqdci = +k_f * sc[21];
  J[el(at(218, 34, 34, 42, 43))] += dqdci;     // dwdot[H]/d[HO2]
  J[el(at(222, 142, 139, 142, 148))] += dqdci; // dwdot[OH]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(226, 250, 235, 235, 241))] += dqdci; // dwdot[CO2]/d[HO2]
  J[el(at(237, 520, 442, 461, 493))] -= dqdci; // dwdot[HCO]/d[HO2]
  dqdci = +k_f * sc[8];
  J[el(at(569, 47, 47, 50, 49))] += dqdci;     // dwdot[H]/d[HCO]
  J[el(at(573, 155, 152, 150, 154))] += dqdci; // dwdot[OH]/d[HCO]
  J[el(at(575, 209, 198, 197, 203))] -= dqdci; // dwdot[HO2]/d[HCO]
  J[el(at(577, 263, 244, 243, 247))] += dqdci; // dwdot[CO2]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] -= dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT
  J[el(at(712, 268, 245, 244, 248))] += dqdT;  // dwdot[CO2]/dT
  J[el(at(723, 538, 460, 470, 502))] -= dqdT;  // dwdot[HCO]/dT

  // reaction 109: CH + OH <=> C + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[16];
  k_f = 40.0 * (T * T) * exp(-(1509.6586004963) * invT);
  dlnkfdT = 2 * invT + (1509.6586004963) * invT2;
  // reverse
  phi_r = sc[5] * sc[15];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[5] * ge[15] * inv_ge[16])
             : exp(-g_RT[5] + g_RT[6] - g_RT[15] + g_RT[16]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[16]) + (h_RT[5] + h_RT[15]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[5] += q;  // H2O
  wdot[6] -= q;  // OH
  wdot[15] += q; // C
  wdot[16] -= q; // CH
  dqdci = -k_r * sc[15];
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(141, 139, 136, 139, 145))] -= dqdci; // dwdot[OH]/d[H2O]
  J[el(at(150, 381, 331, 337, 352))] += dqdci; // dwdot[C]/d[H2O]
  J[el(at(151, 391, 341, 353, 369))] -= dqdci; // dwdot[CH]/d[H2O]
  dqdci = +k_f * sc[16];
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(177, 382, 332, 338, 353))] += dqdci; // dwdot[C]/d[OH]
  J[el(at(178, 392, 342, 354, 370))] -= dqdci; // dwdot[CH]/d[OH]
  dqdci = -k_r * sc[5];
  J[el(at(410, 122, 119, 103, 104))] += dqdci; // dwdot[H2O]/d[C]
  J[el(at(411, 149, 146, 128, 131))] -= dqdci; // dwdot[OH]/d[C]
  J[el(at(420, 384, 334, 331, 346))] += dqdci; // dwdot[C]/d[C]
  J[el(at(421, 397, 347, 342, 356))] -= dqdci; // dwdot[CH]/d[C]
  dqdci = +k_f * sc[6];
  J[el(at(437, 123, 120, 106, 109))] += dqdci; // dwdot[H2O]/d[CH]
  J[el(at(438, 150, 147, 131, 136))] -= dqdci; // dwdot[OH]/d[CH]
  J[el(at(447, 385, 335, 332, 347))] += dqdci; // dwdot[C]/d[CH]
  J[el(at(448, 398, 348, 345, 360))] -= dqdci; // dwdot[CH]/d[CH]
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(717, 386, 336, 340, 355))] += dqdT;  // dwdot[C]/dT
  J[el(at(718, 403, 353, 365, 381))] -= dqdT;  // dwdot[CH]/dT

  // reaction 110: CH2 + HCO <=> CH3 + CO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[13] * sc[21];
  k_f = pele::physics::pack::splat<R>(20000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[9] * sc[12];
  Kc =
    (kc_fast ? (inv_ge[21] * ge[12] * ge[9] * inv_ge[13])
             : exp(-g_RT[9] - g_RT[12] + g_RT[13] + g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[13] + h_RT[21]) + (h_RT[9] + h_RT[12]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[9] += q;  // CO
  wdot[12] += q; // CH3
  wdot[13] -= q; // CH2
  wdot[21] -= q; // HCO
  dqdci = -k_r * sc[12];
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(255, 305, 274, 278, 289))] += dqdci; // dwdot[CH3]/d[CO]
  J[el(at(256, 332, 299, 300, 313))] -= dqdci; // dwdot[CH2]/d[CO]
  J[el(at(264, 521, 443, 462, 494))] -= dqdci; // dwdot[HCO]/d[CO]
  dqdci = -k_r * sc[9];
  J[el(at(333, 227, 216, 218, 226))] += dqdci; // dwdot[CO]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] += dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(337, 335, 302, 303, 314))] -= dqdci; // dwdot[CH2]/d[CH3]
  J[el(at(345, 524, 446, 465, 495))] -= dqdci; // dwdot[HCO]/d[CH3]
  dqdci = +k_f * sc[21];
  J[el(at(360, 228, 217, 204, 227))] += dqdci; // dwdot[CO]/d[CH2]
  J[el(at(363, 309, 278, 267, 291))] += dqdci; // dwdot[CH3]/d[CH2]
  J[el(at(364, 336, 303, 289, 315))] -= dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(372, 525, 447, 451, 496))] -= dqdci; // dwdot[HCO]/d[CH2]
  dqdci = +k_f * sc[13];
  J[el(at(576, 236, 225, 222, 230))] += dqdci; // dwdot[CO]/d[HCO]
  J[el(at(579, 317, 286, 285, 294))] += dqdci; // dwdot[CH3]/d[HCO]
  J[el(at(580, 344, 307, 307, 318))] -= dqdci; // dwdot[CH2]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] -= dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(714, 322, 291, 286, 297))] += dqdT;  // dwdot[CH3]/dT
  J[el(at(715, 349, 308, 308, 321))] -= dqdT;  // dwdot[CH2]/dT
  J[el(at(723, 538, 460, 470, 502))] -= dqdT;  // dwdot[HCO]/dT

  // reaction 111: CH2 + O <=> CO + H2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[13];
  k_f = pele::physics::pack::splat<R>(50000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[1] * sc[9];
  Kc =
    (kc_fast ? (ge[1] * ge[9] * inv_ge[4] * inv_ge[13])
             : exp(-g_RT[1] + g_RT[4] - g_RT[9] + g_RT[13]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[13]) + (h_RT[1] + h_RT[9]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[4] -= q;  // O
  wdot[9] += q;  // CO
  wdot[13] -= q; // CH2
  dqdci = -k_r * sc[9];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(31, 81, 78, 85, 87))] -= dqdci;     // dwdot[O]/d[H2]
  J[el(at(36, 216, 205, 207, 217))] += dqdci; // dwdot[CO]/d[H2]
  J[el(at(40, 324, 293, 292, 305))] -= dqdci; // dwdot[CH2]/d[H2]
  dqdci = +k_f * sc[13];
  J[el(at(109, 5, 5, 13, 12))] += dqdci;       // dwdot[H2]/d[O]
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(117, 219, 208, 210, 220))] += dqdci; // dwdot[CO]/d[O]
  J[el(at(121, 327, 296, 295, 308))] -= dqdci; // dwdot[CH2]/d[O]
  dqdci = -k_r * sc[1];
  J[el(at(244, 10, 10, 18, 17))] += dqdci;     // dwdot[H2]/d[CO]
  J[el(at(247, 89, 86, 93, 95))] -= dqdci;     // dwdot[O]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(256, 332, 299, 300, 313))] -= dqdci; // dwdot[CH2]/d[CO]
  dqdci = +k_f * sc[4];
  J[el(at(352, 13, 13, 7, 19))] += dqdci;      // dwdot[H2]/d[CH2]
  J[el(at(355, 93, 90, 82, 97))] -= dqdci;     // dwdot[O]/d[CH2]
  J[el(at(360, 228, 217, 204, 227))] += dqdci; // dwdot[CO]/d[CH2]
  J[el(at(364, 336, 303, 289, 315))] -= dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(715, 349, 308, 308, 321))] -= dqdT;  // dwdot[CH2]/dT

  // reaction 112: CH2 + OH <=> CH2O + H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[13];
  k_f = pele::physics::pack::splat<R>(30000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[2] * sc[20];
  Kc =
    (kc_fast ? (inv_ge[6] * ge[20] * ge[2] * inv_ge[13])
             : exp(-g_RT[2] + g_RT[6] + g_RT[13] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[6] + h_RT[13]) + (h_RT[2] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[6] -= q;  // OH
  wdot[13] -= q; // CH2
  wdot[20] += q; // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(60, 136, 133, 136, 142))] -= dqdci; // dwdot[OH]/d[H]
  J[el(at(67, 325, 294, 293, 306))] -= dqdci; // dwdot[CH2]/d[H]
  J[el(at(74, 487, 414, 434, 460))] += dqdci; // dwdot[CH2O]/d[H]
  dqdci = +k_f * sc[13];
  J[el(at(164, 32, 32, 40, 41))] += dqdci;     // dwdot[H]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(175, 329, 298, 297, 310))] -= dqdci; // dwdot[CH2]/d[OH]
  J[el(at(182, 491, 418, 438, 464))] += dqdci; // dwdot[CH2O]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(353, 39, 39, 32, 46))] += dqdci;     // dwdot[H]/d[CH2]
  J[el(at(357, 147, 144, 132, 151))] -= dqdci; // dwdot[OH]/d[CH2]
  J[el(at(364, 336, 303, 289, 315))] -= dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(371, 498, 425, 430, 469))] += dqdci; // dwdot[CH2O]/d[CH2]
  dqdci = -k_r * sc[2];
  J[el(at(542, 46, 46, 49, 35))] += dqdci;     // dwdot[H]/d[CH2O]
  J[el(at(546, 154, 151, 149, 140))] -= dqdci; // dwdot[OH]/d[CH2O]
  J[el(at(553, 343, 306, 306, 304))] -= dqdci; // dwdot[CH2]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(715, 349, 308, 308, 321))] -= dqdT;  // dwdot[CH2]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 113: CH2 + CO2 <=> CH2O + CO
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[10] * sc[13];
  k_f = 110000.0 * exp(-(503.219533498766) * invT);
  dlnkfdT = (503.219533498766) * invT2;
  // reverse
  phi_r = sc[9] * sc[20];
  Kc =
    (kc_fast ? (ge[9] * inv_ge[10] * inv_ge[13] * ge[20])
             : exp(-g_RT[9] + g_RT[10] + g_RT[13] - g_RT[20]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[10] + h_RT[13]) + (h_RT[9] + h_RT[20]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[9] += q;  // CO
  wdot[10] -= q; // CO2
  wdot[13] -= q; // CH2
  wdot[20] += q; // CH2O
  dqdci = -k_r * sc[20];
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(253, 251, 236, 236, 242))] -= dqdci; // dwdot[CO2]/d[CO]
  J[el(at(256, 332, 299, 300, 313))] -= dqdci; // dwdot[CH2]/d[CO]
  J[el(at(263, 494, 421, 441, 467))] += dqdci; // dwdot[CH2O]/d[CO]
  dqdci = +k_f * sc[13];
  J[el(at(279, 225, 214, 216, 211))] += dqdci; // dwdot[CO]/d[CO2]
  J[el(at(280, 252, 237, 237, 234))] -= dqdci; // dwdot[CO2]/d[CO2]
  J[el(at(283, 333, 300, 301, 299))] -= dqdci; // dwdot[CH2]/d[CO2]
  J[el(at(290, 495, 422, 442, 453))] += dqdci; // dwdot[CH2O]/d[CO2]
  dqdci = +k_f * sc[10];
  J[el(at(360, 228, 217, 204, 227))] += dqdci; // dwdot[CO]/d[CH2]
  J[el(at(361, 255, 239, 225, 244))] -= dqdci; // dwdot[CO2]/d[CH2]
  J[el(at(364, 336, 303, 289, 315))] -= dqdci; // dwdot[CH2]/d[CH2]
  J[el(at(371, 498, 425, 430, 469))] += dqdci; // dwdot[CH2O]/d[CH2]
  dqdci = -k_r * sc[9];
  J[el(at(549, 235, 224, 221, 216))] += dqdci; // dwdot[CO]/d[CH2O]
  J[el(at(550, 262, 243, 242, 236))] -= dqdci; // dwdot[CO2]/d[CH2O]
  J[el(at(553, 343, 306, 306, 304))] -= dqdci; // dwdot[CH2]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] += dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(712, 268, 245, 244, 248))] -= dqdT;  // dwdot[CO2]/dT
  J[el(at(715, 349, 308, 308, 321))] -= dqdT;  // dwdot[CH2]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 114: CH2(S) + O <=> CO + 2 H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[14];
  k_f = pele::physics::pack::splat<R>(30000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = (sc[2] * sc[2]) * sc[9];
  Kc =
    refC * (kc_fast ? (ge[9] * ge[2] * inv_ge[4] * ge[2] * inv_ge[14])
                    : exp(-2.000000 * g_RT[2] + g_RT[4] - g_RT[9] + g_RT[14]));
  k_r = k_f / Kc;
  dlnKcdT =
    invT * (-(h_RT[4] + h_RT[14]) + (2.000000 * h_RT[2] + h_RT[9]) - 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += 2 * q; // H
  wdot[4] -= q;     // O
  wdot[9] += q;     // CO
  wdot[14] -= q;    // CH2(S)
  dqdci = -k_r * 2.000000 * sc[2] * sc[9];
  J[el(at(56, 28, 28, 36, 37))] += 2 * dqdci; // dwdot[H]/d[H]
  J[el(at(58, 82, 79, 86, 88))] -= dqdci;     // dwdot[O]/d[H]
  J[el(at(63, 217, 206, 208, 218))] += dqdci; // dwdot[CO]/d[H]
  J[el(at(68, 352, 311, 315, 330))] -= dqdci; // dwdot[CH2(S)]/d[H]
  dqdci = +k_f * sc[14];
  J[el(at(110, 30, 30, 38, 39))] += 2 * dqdci; // dwdot[H]/d[O]
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(117, 219, 208, 210, 220))] += dqdci; // dwdot[CO]/d[O]
  J[el(at(122, 354, 313, 317, 332))] -= dqdci; // dwdot[CH2(S)]/d[O]
  dqdci = -k_r * sc[2] * sc[2];
  J[el(at(245, 35, 35, 43, 44))] += 2 * dqdci; // dwdot[H]/d[CO]
  J[el(at(247, 89, 86, 93, 95))] -= dqdci;     // dwdot[O]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(257, 359, 316, 322, 337))] -= dqdci; // dwdot[CH2(S)]/d[CO]
  dqdci = +k_f * sc[4];
  J[el(at(380, 40, 40, 33, 47))] += 2 * dqdci; // dwdot[H]/d[CH2(S)]
  J[el(at(382, 94, 91, 83, 98))] -= dqdci;     // dwdot[O]/d[CH2(S)]
  J[el(at(387, 229, 218, 205, 228))] += dqdci; // dwdot[CO]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci; // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(704, 52, 52, 51, 52))] += 2 * dqdT;  // dwdot[H]/dT
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;  // dwdot[CH2(S)]/dT

  // reaction 115: CH2(S) + CH4 <=> 2 CH3
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[11] * sc[14];
  k_f = pele::physics::pack::splat<R>(43000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = (sc[12] * sc[12]);
  Kc =
    (kc_fast ? (ge[12] * ge[12] * inv_ge[14] * inv_ge[11])
             : exp(g_RT[11] - 2.000000 * g_RT[12] + g_RT[14]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[11] + h_RT[14]) + (2.000000 * h_RT[12]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[11] -= q;     // CH4
  wdot[12] += 2 * q; // CH3
  wdot[14] -= q;     // CH2(S)
  dqdci = +k_f * sc[14];
  J[el(at(308, 280, 255, 259, 252))] -= dqdci;     // dwdot[CH4]/d[CH4]
  J[el(at(309, 307, 276, 280, 279))] += 2 * dqdci; // dwdot[CH3]/d[CH4]
  J[el(at(311, 361, 318, 324, 327))] -= dqdci;     // dwdot[CH2(S)]/d[CH4]
  dqdci = -k_r * 2.000000 * sc[12];
  J[el(at(335, 281, 256, 260, 263))] -= dqdci;     // dwdot[CH4]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] += 2 * dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(338, 362, 319, 325, 338))] -= dqdci;     // dwdot[CH2(S)]/d[CH3]
  dqdci = +k_f * sc[11];
  J[el(at(389, 283, 258, 247, 265))] -= dqdci;     // dwdot[CH4]/d[CH2(S)]
  J[el(at(390, 310, 279, 268, 292))] += 2 * dqdci; // dwdot[CH3]/d[CH2(S)]
  J[el(at(392, 364, 321, 312, 340))] -= dqdci;     // dwdot[CH2(S)]/d[CH2(S)]
  J[el(at(713, 295, 264, 265, 270))] -= dqdT;      // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] += 2 * dqdT;  // dwdot[CH3]/dT
  J[el(at(716, 376, 326, 330, 345))] -= dqdT;      // dwdot[CH2(S)]/dT

  // reaction 116: CH3OH + H => CH3 + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[17];
  k_f = 650000.0 * exp(-(2667.06352754346) * invT);
  dlnkfdT = (2667.06352754346) * invT2;
  // rate of progress
  q = k_f * phi_f;
  dqdT = dlnkfdT * k_f * phi_f;
  // update wdot
  wdot[2] -= q;  // H
  wdot[5] += q;  // H2O
  wdot[12] += q; // CH3
  wdot[17] -= q; // CH3OH
  dqdci = +k_f * sc[17];
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(59, 109, 106, 111, 115))] += dqdci; // dwdot[H2O]/d[H]
  J[el(at(66, 298, 267, 271, 282))] += dqdci; // dwdot[CH3]/d[H]
  J[el(at(71, 406, 355, 371, 388))] -= dqdci; // dwdot[CH3OH]/d[H]
  dqdci = +k_f * sc[2];
  J[el(at(461, 43, 43, 47, 33))] -= dqdci;     // dwdot[H]/d[CH3OH]
  J[el(at(464, 124, 121, 122, 111))] += dqdci; // dwdot[H2O]/d[CH3OH]
  J[el(at(471, 313, 282, 282, 278))] += dqdci; // dwdot[CH3]/d[CH3OH]
  J[el(at(476, 421, 365, 382, 384))] -= dqdci; // dwdot[CH3OH]/d[CH3OH]
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(714, 322, 291, 286, 297))] += dqdT;  // dwdot[CH3]/dT
  J[el(at(719, 430, 370, 386, 403))] -= dqdT;  // dwdot[CH3OH]/dT

  // reaction 117: CH2O + O => CO2 + 2 H
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[20];
  k_f = 20000000.0 * exp(-(2516.09766749383) * invT);
  dlnkfdT = (2516.09766749383) * invT2;
  // rate of progress
  q = k_f * phi_f;
  dqdT = dlnkfdT * k_f * phi_f;
  // update wdot
  wdot[2] += 2 * q; // H
  wdot[4] -= q;     // O
  wdot[10] += q;    // CO2
  wdot[20] -= q;    // CH2O
  dqdci = +k_f * sc[20];
  J[el(at(110, 30, 30, 38, 39))] += 2 * dqdci; // dwdot[H]/d[O]
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(118, 246, 233, 231, 239))] += dqdci; // dwdot[CO2]/d[O]
  J[el(at(128, 489, 416, 436, 462))] -= dqdci; // dwdot[CH2O]/d[O]
  dqdci = +k_f * sc[4];
  J[el(at(542, 46, 46, 49, 35))] += 2 * dqdci; // dwdot[H]/d[CH2O]
  J[el(at(544, 100, 97, 99, 86))] -= dqdci;    // dwdot[O]/d[CH2O]
  J[el(at(550, 262, 243, 242, 236))] += dqdci; // dwdot[CO2]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] -= dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(704, 52, 52, 51, 52))] += 2 * dqdT;  // dwdot[H]/dT
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(712, 268, 245, 244, 248))] += dqdT;  // dwdot[CO2]/dT
  J[el(at(722, 511, 433, 449, 475))] -= dqdT;  // dwdot[CH2O]/dT

  // reaction 118: CH2O + OH => CO2 + H + H2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[20];
  k_f = pele::physics::pack::splat<R>(100000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // rate of progress
  q = k_f * phi_f;
  dqdT = dlnkfdT * k_f * phi_f;
  // update wdot
  wdot[1] += q;  // H2
  wdot[2] += q;  // H
  wdot[6] -= q;  // OH
  wdot[10] += q; // CO2
  wdot[20] -= q; // CH2O
  dqdci = +k_f * sc[20];
  J[el(at(163, 7, 7, 15, 14))] += dqdci;       // dwdot[H2]/d[OH]
  J[el(at(164, 32, 32, 40, 41))] += dqdci;     // dwdot[H]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(172, 248, 234, 233, 240))] += dqdci; // dwdot[CO2]/d[OH]
  J[el(at(182, 491, 418, 438, 464))] -= dqdci; // dwdot[CH2O]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(541, 20, 20, 24, 8))] += dqdci;      // dwdot[H2]/d[CH2O]
  J[el(at(542, 46, 46, 49, 35))] += dqdci;     // dwdot[H]/d[CH2O]
  J[el(at(546, 154, 151, 149, 140))] -= dqdci; // dwdot[OH]/d[CH2O]
  J[el(at(550, 262, 243, 242, 236))] += dqdci; // dwdot[CO2]/d[CH2O]
  J[el(at(560, 505, 431, 447, 458))] -= dqdci; // dwdot[CH2O]/d[CH2O]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(712, 268, 245, 244, 248))] += dqdT;  // dwdot[CO2]/dT
  J[el(at(722, 511, 433, 449, 475))] -= dqdT;  // dwdot[CH2O]/dT

  // reaction 119: CH3O + CO <=> CH3 + CO2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[9] * sc[18];
  k_f = 500000.0 * exp(-(3270.92696774198) * invT);
  dlnkfdT = (3270.92696774198) * invT2;
  // reverse
  phi_r = sc[10] * sc[12];
  Kc =
    (kc_fast ? (inv_ge[18] * ge[12] * inv_ge[9] * ge[10])
             : exp(g_RT[9] - g_RT[10] - g_RT[12] + g_RT[18]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[9] + h_RT[18]) + (h_RT[10] + h_RT[12]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[9] -= q;  // CO
  wdot[10] += q; // CO2
  wdot[12] += q; // CH3
  wdot[18] -= q; // CH3O
  dqdci = +k_f * sc[18];
  J[el(at(252, 224, 213, 215, 225))] -= dqdci; // dwdot[CO]/d[CO]
  J[el(at(253, 251, 236, 236, 242))] += dqdci; // dwdot[CO2]/d[CO]
  J[el(at(255, 305, 274, 278, 289))] += dqdci; // dwdot[CH3]/d[CO]
  J[el(at(261, 440, 380, 399, 422))] -= dqdci; // dwdot[CH3O]/d[CO]
  dqdci = -k_r * sc[12];
  J[el(at(279, 225, 214, 216, 211))] -= dqdci; // dwdot[CO]/d[CO2]
  J[el(at(280, 252, 237, 237, 234))] += dqdci; // dwdot[CO2]/d[CO2]
  J[el(at(282, 306, 275, 279, 275))] += dqdci; // dwdot[CH3]/d[CO2]
  J[el(at(288, 441, 381, 400, 408))] -= dqdci; // dwdot[CH3O]/d[CO2]
  dqdci = -k_r * sc[10];
  J[el(at(333, 227, 216, 218, 226))] -= dqdci; // dwdot[CO]/d[CH3]
  J[el(at(334, 254, 238, 239, 243))] += dqdci; // dwdot[CO2]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] += dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(342, 443, 383, 402, 423))] -= dqdci; // dwdot[CH3O]/d[CH3]
  dqdci = +k_f * sc[9];
  J[el(at(495, 233, 222, 206, 229))] -= dqdci; // dwdot[CO]/d[CH3O]
  J[el(at(496, 260, 242, 227, 246))] += dqdci; // dwdot[CO2]/d[CH3O]
  J[el(at(498, 314, 283, 269, 293))] += dqdci; // dwdot[CH3]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] -= dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(711, 241, 230, 223, 233))] -= dqdT;  // dwdot[CO]/dT
  J[el(at(712, 268, 245, 244, 248))] += dqdT;  // dwdot[CO2]/dT
  J[el(at(714, 322, 291, 286, 297))] += dqdT;  // dwdot[CH3]/dT
  J[el(at(720, 457, 397, 407, 430))] -= dqdT;  // dwdot[CH3O]/dT

  // reaction 121: HCO + HO2 <=> CO + H2O2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[8] * sc[21];
  k_f = pele::physics::pack::splat<R>(400000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[7] * sc[9];
  Kc =
    (kc_fast ? (inv_ge[21] * inv_ge[8] * ge[9] * ge[7])
             : exp(-g_RT[7] + g_RT[8] - g_RT[9] + g_RT[21]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[8] + h_RT[21]) + (h_RT[7] + h_RT[9]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[7] += q;  // H2O2
  wdot[8] -= q;  // HO2
  wdot[9] += q;  // CO
  wdot[21] -= q; // HCO
  dqdci = -k_r * sc[9];
  J[el(at(196, 168, 164, 165, 169))] += dqdci; // dwdot[H2O2]/d[H2O2]
  J[el(at(197, 195, 184, 188, 196))] -= dqdci; // dwdot[HO2]/d[H2O2]
  J[el(at(198, 222, 211, 213, 223))] += dqdci; // dwdot[CO]/d[H2O2]
  J[el(at(210, 519, 441, 460, 492))] -= dqdci; // dwdot[HCO]/d[H2O2]
  dqdci = +k_f * sc[21];
  J[el(at(223, 169, 165, 166, 170))] += dqdci; // dwdot[H2O2]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] -= dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(225, 223, 212, 214, 224))] += dqdci; // dwdot[CO]/d[HO2]
  J[el(at(237, 520, 442, 461, 493))] -= dqdci; // dwdot[HCO]/d[HO2]
  dqdci = -k_r * sc[7];
  J[el(at(250, 170, 166, 167, 171))] += dqdci; // dwdot[H2O2]/d[CO]
  J[el(at(251, 197, 186, 190, 198))] -= dqdci; // dwdot[HO2]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(264, 521, 443, 462, 494))] -= dqdci; // dwdot[HCO]/d[CO]
  dqdci = +k_f * sc[8];
  J[el(at(574, 182, 173, 174, 176))] += dqdci; // dwdot[H2O2]/d[HCO]
  J[el(at(575, 209, 198, 197, 203))] -= dqdci; // dwdot[HO2]/d[HCO]
  J[el(at(576, 236, 225, 222, 230))] += dqdci; // dwdot[CO]/d[HCO]
  J[el(at(588, 533, 455, 469, 499))] -= dqdci; // dwdot[HCO]/d[HCO]
  J[el(at(709, 187, 176, 175, 179))] += dqdT;  // dwdot[H2O2]/dT
  J[el(at(710, 214, 203, 198, 206))] -= dqdT;  // dwdot[HO2]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(723, 538, 460, 470, 502))] -= dqdT;  // dwdot[HCO]/dT

  // reaction 122: CH3O + OH => CH2O + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[6] * sc[18];
  k_f = pele::physics::pack::splat<R>(15000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // rate of progress
  q = k_f * phi_f;
  dqdT = dlnkfdT * k_f * phi_f;
  // update wdot
  wdot[5] += q;  // H2O
  wdot[6] -= q;  // OH
  wdot[18] -= q; // CH3O
  wdot[20] += q; // CH2O
  dqdci = +k_f * sc[18];
  J[el(at(167, 113, 110, 115, 119))] += dqdci; // dwdot[H2O]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] -= dqdci; // dwdot[OH]/d[OH]
  J[el(at(180, 437, 377, 396, 419))] -= dqdci; // dwdot[CH3O]/d[OH]
  J[el(at(182, 491, 418, 438, 464))] += dqdci; // dwdot[CH2O]/d[OH]
  dqdci = +k_f * sc[6];
  J[el(at(491, 125, 122, 109, 126))] += dqdci; // dwdot[H2O]/d[CH3O]
  J[el(at(492, 152, 149, 134, 153))] -= dqdci; // dwdot[OH]/d[CH3O]
  J[el(at(504, 449, 389, 390, 426))] -= dqdci; // dwdot[CH3O]/d[CH3O]
  J[el(at(506, 503, 429, 432, 471))] += dqdci; // dwdot[CH2O]/d[CH3O]
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(708, 160, 157, 151, 157))] -= dqdT;  // dwdot[OH]/dT
  J[el(at(720, 457, 397, 407, 430))] -= dqdT;  // dwdot[CH3O]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 123: CH2OH + CH3 => CH2O + CH4
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[12] * sc[19];
  k_f = pele::physics::pack::splat<R>(15000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // rate of progress
  q = k_f * phi_f;
  dqdT = dlnkfdT * k_f * phi_f;
  // update wdot
  wdot[11] += q; // CH4
  wdot[12] -= q; // CH3
  wdot[19] -= q; // CH2OH
  wdot[20] += q; // CH2O
  dqdci = +k_f * sc[19];
  J[el(at(335, 281, 256, 260, 263))] += dqdci; // dwdot[CH4]/d[CH3]
  J[el(at(336, 308, 277, 281, 290))] -= dqdci; // dwdot[CH3]/d[CH3]
  J[el(at(343, 470, 407, 423, 445))] -= dqdci; // dwdot[CH2OH]/d[CH3]
  J[el(at(344, 497, 424, 444, 468))] += dqdci; // dwdot[CH2O]/d[CH3]
  dqdci = +k_f * sc[12];
  J[el(at(524, 288, 261, 262, 250))] += dqdci; // dwdot[CH4]/d[CH2OH]
  J[el(at(525, 315, 284, 283, 277))] -= dqdci; // dwdot[CH3]/d[CH2OH]
  J[el(at(532, 477, 409, 425, 432))] -= dqdci; // dwdot[CH2OH]/d[CH2OH]
  J[el(at(533, 504, 430, 446, 455))] += dqdci; // dwdot[CH2O]/d[CH2OH]
  J[el(at(713, 295, 264, 265, 270))] += dqdT;  // dwdot[CH4]/dT
  J[el(at(714, 322, 291, 286, 297))] -= dqdT;  // dwdot[CH3]/dT
  J[el(at(721, 484, 412, 428, 452))] -= dqdT;  // dwdot[CH2OH]/dT
  J[el(at(722, 511, 433, 449, 475))] += dqdT;  // dwdot[CH2O]/dT

  // reaction 124: CH + O <=> CHO+ + E
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[4] * sc[16];
  k_f = 1746000000000.0 * exp(-2.19 * logT - (165.000149619377) * invT);
  dlnkfdT = -2.19 * invT + (165.000149619377) * invT2;
  // reverse
  phi_r = sc[22] * sc[25];
  Kc =
    (kc_fast ? (ge[25] * inv_ge[4] * ge[22] * inv_ge[16])
             : exp(g_RT[4] + g_RT[16] - g_RT[22] - g_RT[25]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[4] + h_RT[16]) + (h_RT[22] + h_RT[25]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[4] -= q;  // O
  wdot[16] -= q; // CH
  wdot[22] += q; // CHO+
  wdot[25] += q; // E
  dqdci = +k_f * sc[16];
  J[el(at(112, 84, 81, 88, 90))] -= dqdci;     // dwdot[O]/d[O]
  J[el(at(124, 390, 340, 352, 368))] -= dqdci; // dwdot[CH]/d[O]
  J[el(at(130, 539, 461, 475, 506))] += dqdci; // dwdot[CHO+]/d[O]
  J[el(at(133, 570, 492, 509, 556))] += dqdci; // dwdot[E]/d[O]
  dqdci = +k_f * sc[4];
  J[el(at(436, 96, 93, 81, 82))] -= dqdci;     // dwdot[O]/d[CH]
  J[el(at(448, 398, 348, 345, 360))] -= dqdci; // dwdot[CH]/d[CH]
  J[el(at(454, 542, 464, 474, 505))] += dqdci; // dwdot[CHO+]/d[CH]
  J[el(at(457, 575, 497, 505, 548))] += dqdci; // dwdot[E]/d[CH]
  dqdci = -k_r * sc[25];
  J[el(at(598, 102, 99, 77, 78))] -= dqdci;    // dwdot[O]/d[CHO+]
  J[el(at(610, 401, 351, 341, 357))] -= dqdci; // dwdot[CH]/d[CHO+]
  J[el(at(616, 543, 465, 471, 503))] += dqdci; // dwdot[CHO+]/d[CHO+]
  J[el(at(619, 576, 498, 500, 545))] += dqdci; // dwdot[E]/d[CHO+]
  dqdci = -k_r * sc[22];
  J[el(at(679, 105, 102, 80, 102))] -= dqdci;  // dwdot[O]/d[E]
  J[el(at(691, 402, 352, 344, 380))] -= dqdci; // dwdot[CH]/d[E]
  J[el(at(697, 545, 467, 473, 509))] += dqdci; // dwdot[CHO+]/d[E]
  J[el(at(700, 579, 501, 504, 568))] += dqdci; // dwdot[E]/d[E]
  J[el(at(706, 106, 103, 101, 103))] -= dqdT;  // dwdot[O]/dT
  J[el(at(718, 403, 353, 365, 381))] -= dqdT;  // dwdot[CH]/dT
  J[el(at(724, 546, 468, 478, 510))] += dqdT;  // dwdot[CHO+]/dT
  J[el(at(727, 580, 502, 515, 569))] += dqdT;  // dwdot[E]/dT

  // reaction 125: CHO+ + H2O <=> CO + H3O+
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[5] * sc[22];
  k_f = 26080000000.0 * exp(-0.5 * logT);
  dlnkfdT = -0.5 * invT;
  // reverse
  phi_r = sc[9] * sc[23];
  Kc =
    (kc_fast ? (ge[9] * inv_ge[5] * inv_ge[22] * ge[23])
             : exp(g_RT[5] - g_RT[9] + g_RT[22] - g_RT[23]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[5] + h_RT[22]) + (h_RT[9] + h_RT[23]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[5] -= q;  // H2O
  wdot[9] += q;  // CO
  wdot[22] -= q; // CHO+
  wdot[23] += q; // H3O+
  dqdci = +k_f * sc[22];
  J[el(at(140, 112, 109, 114, 118))] -= dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(144, 220, 209, 211, 221))] += dqdci; // dwdot[CO]/d[H2O]
  J[el(at(157, 540, 462, 476, 507))] -= dqdci; // dwdot[CHO+]/d[H2O]
  J[el(at(158, 549, 471, 486, 517))] += dqdci; // dwdot[H3O+]/d[H2O]
  dqdci = -k_r * sc[23];
  J[el(at(248, 116, 113, 118, 122))] -= dqdci; // dwdot[H2O]/d[CO]
  J[el(at(252, 224, 213, 215, 225))] += dqdci; // dwdot[CO]/d[CO]
  J[el(at(265, 541, 463, 477, 508))] -= dqdci; // dwdot[CHO+]/d[CO]
  J[el(at(266, 551, 473, 488, 519))] += dqdci; // dwdot[H3O+]/d[CO]
  dqdci = +k_f * sc[5];
  J[el(at(599, 129, 126, 102, 105))] -= dqdci; // dwdot[H2O]/d[CHO+]
  J[el(at(603, 237, 226, 199, 208))] += dqdci; // dwdot[CO]/d[CHO+]
  J[el(at(616, 543, 465, 471, 503))] -= dqdci; // dwdot[CHO+]/d[CHO+]
  J[el(at(617, 552, 474, 479, 511))] += dqdci; // dwdot[H3O+]/d[CHO+]
  dqdci = -k_r * sc[9];
  J[el(at(626, 130, 127, 104, 106))] -= dqdci; // dwdot[H2O]/d[H3O+]
  J[el(at(630, 238, 227, 201, 209))] += dqdci; // dwdot[CO]/d[H3O+]
  J[el(at(643, 544, 466, 472, 504))] -= dqdci; // dwdot[CHO+]/d[H3O+]
  J[el(at(644, 553, 475, 480, 512))] += dqdci; // dwdot[H3O+]/d[H3O+]
  J[el(at(707, 133, 130, 126, 130))] -= dqdT;  // dwdot[H2O]/dT
  J[el(at(711, 241, 230, 223, 233))] += dqdT;  // dwdot[CO]/dT
  J[el(at(724, 546, 468, 478, 510))] -= dqdT;  // dwdot[CHO+]/dT
  J[el(at(725, 555, 477, 489, 521))] += dqdT;  // dwdot[H3O+]/dT

  // reaction 126: E + H3O+ <=> H + H2O
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[23] * sc[25];
  k_f = 739500000000.0 * exp(-0.5 * logT);
  dlnkfdT = -0.5 * invT;
  // reverse
  phi_r = sc[2] * sc[5];
  Kc =
    (kc_fast ? (inv_ge[25] * ge[2] * ge[5] * inv_ge[23])
             : exp(-g_RT[2] - g_RT[5] + g_RT[23] + g_RT[25]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[23] + h_RT[25]) + (h_RT[2] + h_RT[5]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += q;  // H
  wdot[5] += q;  // H2O
  wdot[23] -= q; // H3O+
  wdot[25] -= q; // E
  dqdci = -k_r * sc[5];
  J[el(at(56, 28, 28, 36, 37))] += dqdci;     // dwdot[H]/d[H]
  J[el(at(59, 109, 106, 111, 115))] += dqdci; // dwdot[H2O]/d[H]
  J[el(at(77, 548, 470, 484, 515))] -= dqdci; // dwdot[H3O+]/d[H]
  J[el(at(79, 568, 490, 507, 554))] -= dqdci; // dwdot[E]/d[H]
  dqdci = -k_r * sc[2];
  J[el(at(137, 31, 31, 39, 40))] += dqdci;     // dwdot[H]/d[H2O]
  J[el(at(140, 112, 109, 114, 118))] += dqdci; // dwdot[H2O]/d[H2O]
  J[el(at(158, 549, 471, 486, 517))] -= dqdci; // dwdot[H3O+]/d[H2O]
  J[el(at(160, 571, 493, 510, 557))] -= dqdci; // dwdot[E]/d[H2O]
  dqdci = +k_f * sc[25];
  J[el(at(623, 49, 49, 28, 28))] += dqdci;     // dwdot[H]/d[H3O+]
  J[el(at(626, 130, 127, 104, 106))] += dqdci; // dwdot[H2O]/d[H3O+]
  J[el(at(644, 553, 475, 480, 512))] -= dqdci; // dwdot[H3O+]/d[H3O+]
  J[el(at(646, 577, 499, 502, 546))] -= dqdci; // dwdot[E]/d[H3O+]
  dqdci = +k_f * sc[23];
  J[el(at(677, 51, 51, 30, 51))] += dqdci;     // dwdot[H]/d[E]
  J[el(at(680, 132, 129, 105, 129))] += dqdci; // dwdot[H2O]/d[E]
  J[el(at(698, 554, 476, 481, 520))] -= dqdci; // dwdot[H3O+]/d[E]
  J[el(at(700, 579, 501, 504, 568))] -= dqdci; // dwdot[E]/d[E]
  J[el(at(704, 52, 52, 51, 52))] += dqdT;      // dwdot[H]/dT
  J[el(at(707, 133, 130, 126, 130))] += dqdT;  // dwdot[H2O]/dT
  J[el(at(725, 555, 477, 489, 521))] -= dqdT;  // dwdot[H3O+]/dT
  J[el(at(727, 580, 502, 515, 569))] -= dqdT;  // dwdot[E]/dT

  // reaction 127: E + H3O+ <=> 2 H + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[23] * sc[25];
  k_f = 3181000000000.0 * exp(-0.5 * logT);
  dlnkfdT = -0.5 * invT;
  // reverse
  phi_r = (sc[2] * sc[2]) * sc[6];
  Kc =
    refC * (kc_fast ? (inv_ge[25] * ge[6] * ge[2] * inv_ge[23] * ge[2])
                    : exp(-2.000000 * g_RT[2] - g_RT[6] + g_RT[23] + g_RT[25]));
  k_r = k_f / Kc;
  dlnKcdT =
    invT * (-(h_RT[23] + h_RT[25]) + (2.000000 * h_RT[2] + h_RT[6]) - 1.000000);
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] += 2 * q; // H
  wdot[6] += q;     // OH
  wdot[23] -= q;    // H3O+
  wdot[25] -= q;    // E
  dqdci = -k_r * 2.000000 * sc[2] * sc[6];
  J[el(at(56, 28, 28, 36, 37))] += 2 * dqdci; // dwdot[H]/d[H]
  J[el(at(60, 136, 133, 136, 142))] += dqdci; // dwdot[OH]/d[H]
  J[el(at(77, 548, 470, 484, 515))] -= dqdci; // dwdot[H3O+]/d[H]
  J[el(at(79, 568, 490, 507, 554))] -= dqdci; // dwdot[E]/d[H]
  dqdci = -k_r * sc[2] * sc[2];
  J[el(at(164, 32, 32, 40, 41))] += 2 * dqdci; // dwdot[H]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(185, 550, 472, 487, 518))] -= dqdci; // dwdot[H3O+]/d[OH]
  J[el(at(187, 572, 494, 511, 558))] -= dqdci; // dwdot[E]/d[OH]
  dqdci = +k_f * sc[25];
  J[el(at(623, 49, 49, 28, 28))] += 2 * dqdci; // dwdot[H]/d[H3O+]
  J[el(at(627, 157, 154, 129, 133))] += dqdci; // dwdot[OH]/d[H3O+]
  J[el(at(644, 553, 475, 480, 512))] -= dqdci; // dwdot[H3O+]/d[H3O+]
  J[el(at(646, 577, 499, 502, 546))] -= dqdci; // dwdot[E]/d[H3O+]
  dqdci = +k_f * sc[23];
  J[el(at(677, 51, 51, 30, 51))] += 2 * dqdci; // dwdot[H]/d[E]
  J[el(at(681, 159, 156, 130, 156))] += dqdci; // dwdot[OH]/d[E]
  J[el(at(698, 554, 476, 481, 520))] -= dqdci; // dwdot[H3O+]/d[E]
  J[el(at(700, 579, 501, 504, 568))] -= dqdci; // dwdot[E]/d[E]
  J[el(at(704, 52, 52, 51, 52))] += 2 * dqdT;  // dwdot[H]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(725, 555, 477, 489, 521))] -= dqdT;  // dwdot[H3O+]/dT
  J[el(at(727, 580, 502, 515, 569))] -= dqdT;  // dwdot[E]/dT

  // reaction 128: E + H3O+ <=> H2 + OH
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[23] * sc[25];
  k_f = 560100000000.0 * exp(-0.5 * logT);
  dlnkfdT = -0.5 * invT;
  // reverse
  phi_r = sc[1] * sc[6];
  Kc =
    (kc_fast ? (inv_ge[25] * ge[1] * ge[6] * inv_ge[23])
             : exp(-g_RT[1] - g_RT[6] + g_RT[23] + g_RT[25]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[23] + h_RT[25]) + (h_RT[1] + h_RT[6]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] += q;  // H2
  wdot[6] += q;  // OH
  wdot[23] -= q; // H3O+
  wdot[25] -= q; // E
  dqdci = -k_r * sc[6];
  J[el(at(28, 2, 2, 10, 9))] += dqdci;        // dwdot[H2]/d[H2]
  J[el(at(33, 135, 132, 135, 141))] += dqdci; // dwdot[OH]/d[H2]
  J[el(at(50, 547, 469, 483, 514))] -= dqdci; // dwdot[H3O+]/d[H2]
  J[el(at(52, 567, 489, 506, 553))] -= dqdci; // dwdot[E]/d[H2]
  dqdci = -k_r * sc[1];
  J[el(at(163, 7, 7, 15, 14))] += dqdci;       // dwdot[H2]/d[OH]
  J[el(at(168, 140, 137, 140, 146))] += dqdci; // dwdot[OH]/d[OH]
  J[el(at(185, 550, 472, 487, 518))] -= dqdci; // dwdot[H3O+]/d[OH]
  J[el(at(187, 572, 494, 511, 558))] -= dqdci; // dwdot[E]/d[OH]
  dqdci = +k_f * sc[25];
  J[el(at(622, 22, 22, 3, 3))] += dqdci;       // dwdot[H2]/d[H3O+]
  J[el(at(627, 157, 154, 129, 133))] += dqdci; // dwdot[OH]/d[H3O+]
  J[el(at(644, 553, 475, 480, 512))] -= dqdci; // dwdot[H3O+]/d[H3O+]
  J[el(at(646, 577, 499, 502, 546))] -= dqdci; // dwdot[E]/d[H3O+]
  dqdci = +k_f * sc[23];
  J[el(at(676, 24, 24, 5, 24))] += dqdci;      // dwdot[H2]/d[E]
  J[el(at(681, 159, 156, 130, 156))] += dqdci; // dwdot[OH]/d[E]
  J[el(at(698, 554, 476, 481, 520))] -= dqdci; // dwdot[H3O+]/d[E]
  J[el(at(700, 579, 501, 504, 568))] -= dqdci; // dwdot[E]/d[E]
  J[el(at(703, 25, 25, 26, 25))] += dqdT;      // dwdot[H2]/dT
  J[el(at(708, 160, 157, 151, 157))] += dqdT;  // dwdot[OH]/dT
  J[el(at(725, 555, 477, 489, 521))] -= dqdT;  // dwdot[H3O+]/dT
  J[el(at(727, 580, 502, 515, 569))] -= dqdT;  // dwdot[E]/dT

  // reaction 129: H2 + O2- <=> E + H2O2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[1] * sc[24];
  k_f = pele::physics::pack::splat<R>(602000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[7] * sc[25];
  Kc =
    (kc_fast ? (ge[25] * inv_ge[1] * inv_ge[24] * ge[7])
             : exp(g_RT[1] - g_RT[7] + g_RT[24] - g_RT[25]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[1] + h_RT[24]) + (h_RT[7] + h_RT[25]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[1] -= q;  // H2
  wdot[7] += q;  // H2O2
  wdot[24] -= q; // O2-
  wdot[25] += q; // E
  dqdci = +k_f * sc[24];
  J[el(at(28, 2, 2, 10, 9))] -= dqdci;        // dwdot[H2]/d[H2]
  J[el(at(34, 162, 158, 159, 163))] += dqdci; // dwdot[H2O2]/d[H2]
  J[el(at(51, 557, 479, 493, 528))] -= dqdci; // dwdot[O2-]/d[H2]
  J[el(at(52, 567, 489, 506, 553))] += dqdci; // dwdot[E]/d[H2]
  dqdci = -k_r * sc[25];
  J[el(at(190, 8, 8, 16, 15))] -= dqdci;       // dwdot[H2]/d[H2O2]
  J[el(at(196, 168, 164, 165, 169))] += dqdci; // dwdot[H2O2]/d[H2O2]
  J[el(at(213, 561, 483, 497, 534))] -= dqdci; // dwdot[O2-]/d[H2O2]
  J[el(at(214, 573, 495, 512, 559))] += dqdci; // dwdot[E]/d[H2O2]
  dqdci = +k_f * sc[1];
  J[el(at(649, 23, 23, 4, 23))] -= dqdci;      // dwdot[H2]/d[O2-]
  J[el(at(655, 185, 174, 153, 177))] += dqdci; // dwdot[H2O2]/d[O2-]
  J[el(at(672, 563, 485, 491, 542))] -= dqdci; // dwdot[O2-]/d[O2-]
  J[el(at(673, 578, 500, 503, 567))] += dqdci; // dwdot[E]/d[O2-]
  dqdci = -k_r * sc[7];
  J[el(at(676, 24, 24, 5, 24))] -= dqdci;      // dwdot[H2]/d[E]
  J[el(at(682, 186, 175, 154, 178))] += dqdci; // dwdot[H2O2]/d[E]
  J[el(at(699, 564, 486, 492, 543))] -= dqdci; // dwdot[O2-]/d[E]
  J[el(at(700, 579, 501, 504, 568))] += dqdci; // dwdot[E]/d[E]
  J[el(at(703, 25, 25, 26, 25))] -= dqdT;      // dwdot[H2]/dT
  J[el(at(709, 187, 176, 175, 179))] += dqdT;  // dwdot[H2O2]/dT
  J[el(at(726, 565, 487, 499, 544))] -= dqdT;  // dwdot[O2-]/dT
  J[el(at(727, 580, 502, 515, 569))] += dqdT;  // dwdot[E]/dT

  // reaction 130: H + O2- <=> E + HO2
  // a non-third-body and non-pressure-fall-off reaction
  // forward
  phi_f = sc[2] * sc[24];
  k_f = pele::physics::pack::splat<R>(723000000.0);
  dlnkfdT = pele::physics::pack::splat<R>(0.0);
  // reverse
  phi_r = sc[8] * sc[25];
  Kc =
    (kc_fast ? (ge[25] * ge[8] * inv_ge[24] * inv_ge[2])
             : exp(g_RT[2] - g_RT[8] + g_RT[24] - g_RT[25]));
  k_r = k_f / Kc;
  dlnKcdT = invT * (-(h_RT[2] + h_RT[24]) + (h_RT[8] + h_RT[25]));
  dkrdT = (dlnkfdT - dlnKcdT) * k_r;
  // rate of progress
  q = k_f * phi_f - k_r * phi_r;
  dqdT = (dlnkfdT * k_f * phi_f - dkrdT * phi_r);
  // update wdot
  wdot[2] -= q;  // H
  wdot[8] += q;  // HO2
  wdot[24] -= q; // O2-
  wdot[25] += q; // E
  dqdci = +k_f * sc[24];
  J[el(at(56, 28, 28, 36, 37))] -= dqdci;     // dwdot[H]/d[H]
  J[el(at(62, 190, 179, 183, 191))] += dqdci; // dwdot[HO2]/d[H]
  J[el(at(78, 558, 480, 494, 529))] -= dqdci; // dwdot[O2-]/d[H]
  J[el(at(79, 568, 490, 507, 554))] += dqdci; // dwdot[E]/d[H]
  dqdci = -k_r * sc[25];
  J[el(at(218, 34, 34, 42, 43))] -= dqdci;     // dwdot[H]/d[HO2]
  J[el(at(224, 196, 185, 189, 197))] += dqdci; // dwdot[HO2]/d[HO2]
  J[el(at(240, 562, 484, 498, 535))] -= dqdci; // dwdot[O2-]/d[HO2]
  J[el(at(241, 574, 496, 513, 560))] += dqdci; // dwdot[E]/d[HO2]
  dqdci = +k_f * sc[2];
  J[el(at(650, 50, 50, 29, 50))] -= dqdci;     // dwdot[H]/d[O2-]
  J[el(at(656, 212, 201, 176, 204))] += dqdci; // dwdot[HO2]/d[O2-]
  J[el(at(672, 563, 485, 491, 542))] -= dqdci; // dwdot[O2-]/d[O2-]
  J[el(at(673, 578, 500, 503, 567))] += dqdci; // dwdot[E]/d[O2-]
  dqdci = -k_r * sc[8];
  J[el(at(677, 51, 51, 30, 51))] -= dqdci;     // dwdot[H]/d[E]
  J[el(at(683, 213, 202, 177, 205))] += dqdci; // dwdot[HO2]/d[E]
  J[el(at(699, 564, 486, 492, 543))] -= dqdci; // dwdot[O2-]/d[E]
  J[el(at(700, 579, 501, 504, 568))] += dqdci; // dwdot[E]/d[E]
  J[el(at(704, 52, 52, 51, 52))] -= dqdT;      // dwdot[H]/dT
  J[el(at(710, 214, 203, 198, 206))] += dqdT;  // dwdot[HO2]/dT
  J[el(at(726, 565, 487, 499, 544))] -= dqdT;  // dwdot[O2-]/dT
  J[el(at(727, 580, 502, 515, 569))] += dqdT;  // dwdot[E]/dT

  // the thermo of the EOS: outside the fits' range, h or e extrapolated
  // linearly from Tb, the nearest bound, with c(Tb)
  const R Tb = pele::physics::pack::select(
    T > pele::physics::pack::splat<R>(PELE_THERMO_TMAX),
    pele::physics::pack::splat<R>(PELE_THERMO_TMAX),
    pele::physics::pack::select(
      T < pele::physics::pack::splat<R>(PELE_THERMO_TMIN),
      pele::physics::pack::splat<R>(PELE_THERMO_TMIN), T));
  R c_R[26], dcRdT[26], eh_RT[26];
  if (consP == 1) {
    cp_R(c_R, Tb);
  } else {
    cv_R(c_R, Tb);
  }
  dcvpRdT(dcRdT, Tb);
  if (pele::physics::pack::all(Tb == T)) {
    for (int k = 0; k < 26; ++k) {
      eh_RT[k] = h_RT[k];
    }
  } else {
    speciesEnthalpy(eh_RT, Tb);
  }
  const R dTb = T - Tb;
  const R Tb_T = Tb * invT;
  // e/RT = h/RT - 1 for an ideal gas
  const R eh_shift = pele::physics::pack::splat<R>(consP == 1 ? 0.0 : 1.0);
  for (int k = 0; k < 26; ++k) {
    eh_RT[k] = (eh_RT[k] - eh_shift) * Tb_T + c_R[k] * dTb * invT;
    dcRdT[k] = pele::physics::pack::select(
      dTb == pele::physics::pack::splat<R>(0.0), dcRdT[k],
      pele::physics::pack::splat<R>(0.0));
  }

  R cmix = pele::physics::pack::splat<R>(0.0),
    ehmix = pele::physics::pack::splat<R>(0.0),
    dcmixdT = pele::physics::pack::splat<R>(0.0),
    dehmixdT = pele::physics::pack::splat<R>(0.0);
  if constexpr (Layout != 0) {
    const int* row_ptr = nullptr;
    if constexpr (Layout == 2) {
      row_ptr = LU::row_ptr();
    } else {
      row_ptr =
        Precond ? JacobianPrecondCSR::row_ptr() : JacobianCSR::row_ptr();
    }
    const int* col_idx = nullptr;
    if constexpr (Layout == 2) {
      col_idx = LU::col_idx();
    } else {
      col_idx =
        Precond ? JacobianPrecondCSR::col_idx() : JacobianCSR::col_idx();
    }
    for (int k = 0; k < 26; ++k) {
      cmix += c_R[k] * sc[k];
      dcmixdT += dcRdT[k] * sc[k];
      ehmix += eh_RT[k] * wdot[k];
      dehmixdT += invT * (c_R[k] - eh_RT[k]) * wdot[k] +
                  eh_RT[k] * J[el(row_ptr[k + 1] - 1)];
    }

    const R cmixinv = 1.0 / cmix;
    const R tmp1 = ehmix * cmixinv;
    const R tmp3 = cmixinv * T;
    const R tmp2 = tmp1 * tmp3;
    // dTdot/d[X]: sum eh_RT[m]*d(wdot[m])/d[X] into the dTdot row, which is
    // still 0, row by row
    R* AMREX_RESTRICT Jt = J + el(row_ptr[26]);
    for (int m = 0; m < 26; ++m) {
      for (int i = row_ptr[m]; i < row_ptr[m + 1] - 1; ++i) {
        Jt[el(lu_col(col_idx[i]))] += eh_RT[m] * J[el(i)];
      }
    }
    for (int k = 0; k < 26; ++k) {
      Jt[el(lu_col(k))] = tmp2 * c_R[k] - tmp3 * Jt[el(lu_col(k))];
    }
    // dTdot/dT
    Jt[el(26)] = -tmp1 + tmp2 * dcmixdT - tmp3 * dehmixdT;
    // u's temperature row, as the species columns' of Jt: dTdot/d[X] takes
    // -tmp3 sum eh_RT[m] u[m] from the rank-1 rest
    if constexpr (Layout == 2 && !Precond) {
      if (consP == 0 && jac_u != nullptr) {
        R ueh = pele::physics::pack::splat<R>(0.0);
        for (int m = 0; m < 26; ++m) {
          ueh += eh_RT[m] * jac_u[el(m)];
        }
        jac_u[el(26)] = -tmp3 * ueh;
      }
    }
  } else {
    for (int k = 0; k < 26; ++k) {
      cmix += c_R[k] * sc[k];
      dcmixdT += dcRdT[k] * sc[k];
      ehmix += eh_RT[k] * wdot[k];
      dehmixdT += invT * (c_R[k] - eh_RT[k]) * wdot[k] + eh_RT[k] * J[702 + k];
    }

    R cmixinv = 1.0 / cmix;
    R tmp1 = ehmix * cmixinv;
    R tmp3 = cmixinv * T;
    R tmp2 = tmp1 * tmp3;
    R dehmixdc;
    // dTdot/d[X]
    for (int k = 0; k < 26; ++k) {
      dehmixdc = pele::physics::pack::splat<R>(0.0);
      for (int m = 0; m < 26; ++m) {
        dehmixdc += eh_RT[m] * J[k * 27 + m];
      }
      J[k * 27 + 26] = tmp2 * c_R[k] - tmp3 * dehmixdc;
    }
    // dTdot/dT
    J[728] = -tmp1 + tmp2 * dcmixdT - tmp3 * dehmixdT;
  }
#else
  amrex::Abort();
#endif
}

// compute an approx to the reaction Jacobian
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
aJacobian_precond(
  amrex::Real* AMREX_RESTRICT J,
  const amrex::Real* AMREX_RESTRICT sc,
  const amrex::Real T,
  const int HP)
{
  aJacobian_impl<true, 0>(J, sc, T, HP);
}

// aJacobian_precond, only the entries in aJacobian_precond_csr_pattern, in
// compressed sparse row (CSR) order
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
aJacobian_precond_csr(
  amrex::Real* AMREX_RESTRICT Jv,
  const amrex::Real* AMREX_RESTRICT sc,
  const amrex::Real T,
  const int HP)
{
  aJacobian_impl<true, 1>(Jv, sc, T, HP);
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
  amrex::Real c[26];

  for (int k = 0; k < 26; k++) {
    c[k] = 1.e6 * sc[k];
  }

  aJacobian_precond(J, c, *Tp, *HP);

  // dwdot[k]/dT
  // dTdot/d[X]
  for (int k = 0; k < 26; k++) {
    J[702 + k] *= 1.e-6;
    J[k * 27 + 26] *= 1.e6;
  }
}

// compute the reaction Jacobian
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
aJacobian(
  amrex::Real* AMREX_RESTRICT J,
  const amrex::Real* AMREX_RESTRICT sc,
  const amrex::Real T,
  const int consP)
{
  aJacobian_impl<false, 0>(J, sc, T, consP);
}

// aJacobian, only the entries in aJacobian_csr_pattern, in compressed sparse
// row (CSR) order
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
aJacobian_csr(
  amrex::Real* AMREX_RESTRICT Jv,
  const amrex::Real* AMREX_RESTRICT sc,
  const amrex::Real T,
  const int consP)
{
  aJacobian_impl<false, 1>(Jv, sc, T, consP);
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
  amrex::Real c[26];

  for (int k = 0; k < 26; k++) {
    c[k] = 1.e6 * sc[k];
  }

  aJacobian(J, c, *Tp, *consP);

  // dwdot[k]/dT
  // dTdot/d[X]
  for (int k = 0; k < 26; k++) {
    J[702 + k] *= 1.e-6;
    J[k * 27 + 26] *= 1.e6;
  }
}

// Transport function declarations

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetLENIMC(int* LENIMC)
{
  *LENIMC = 107;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetLENRMC(int* LENRMC)
{
  *LENRMC = 13858;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetNO(int* NO)
{
  *NO = 4;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetKK(int* KK)
{
  *KK = 26;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetNLITE(int* NLITE)
{
  *NLITE = 3;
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
  EPS[0] = 9.75300000E+01;
  EPS[1] = 3.80000000E+01;
  EPS[2] = 1.45000000E+02;
  EPS[3] = 1.07400000E+02;
  EPS[4] = 8.00000000E+01;
  EPS[5] = 5.72400000E+02;
  EPS[6] = 8.00000000E+01;
  EPS[7] = 1.07400000E+02;
  EPS[8] = 1.07400000E+02;
  EPS[9] = 9.81000000E+01;
  EPS[10] = 2.44000000E+02;
  EPS[11] = 1.41400000E+02;
  EPS[12] = 1.44000000E+02;
  EPS[13] = 1.44000000E+02;
  EPS[14] = 1.44000000E+02;
  EPS[15] = 7.14000000E+01;
  EPS[16] = 8.00000000E+01;
  EPS[17] = 4.81800000E+02;
  EPS[18] = 4.17000000E+02;
  EPS[19] = 4.17000000E+02;
  EPS[20] = 4.98000000E+02;
  EPS[21] = 4.98000000E+02;
  EPS[22] = 8.00000000E+01;
  EPS[23] = 1.06200000E+02;
  EPS[24] = 1.36500000E+02;
  EPS[25] = 8.50000000E+02;
}

// the lennard-jones collision diameter in Angstroms
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetSIG(amrex::Real* SIG)
{
  SIG[0] = 3.62100000E+00;
  SIG[1] = 2.92000000E+00;
  SIG[2] = 2.05000000E+00;
  SIG[3] = 3.45800000E+00;
  SIG[4] = 2.75000000E+00;
  SIG[5] = 2.60500000E+00;
  SIG[6] = 2.75000000E+00;
  SIG[7] = 3.45800000E+00;
  SIG[8] = 3.45800000E+00;
  SIG[9] = 3.65000000E+00;
  SIG[10] = 3.76300000E+00;
  SIG[11] = 3.74600000E+00;
  SIG[12] = 3.80000000E+00;
  SIG[13] = 3.80000000E+00;
  SIG[14] = 3.80000000E+00;
  SIG[15] = 3.29800000E+00;
  SIG[16] = 2.75000000E+00;
  SIG[17] = 3.62600000E+00;
  SIG[18] = 3.69000000E+00;
  SIG[19] = 3.69000000E+00;
  SIG[20] = 3.59000000E+00;
  SIG[21] = 3.59000000E+00;
  SIG[22] = 2.75000000E+00;
  SIG[23] = 3.15000000E+00;
  SIG[24] = 3.33000000E+00;
  SIG[25] = 4.25000000E+02;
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
  DIP[5] = 1.84400053E+00;
  DIP[6] = 0.00000000E+00;
  DIP[7] = 0.00000000E+00;
  DIP[8] = 0.00000000E+00;
  DIP[9] = 0.00000000E+00;
  DIP[10] = 0.00000000E+00;
  DIP[11] = 0.00000000E+00;
  DIP[12] = 0.00000000E+00;
  DIP[13] = 0.00000000E+00;
  DIP[14] = 0.00000000E+00;
  DIP[15] = 0.00000000E+00;
  DIP[16] = 0.00000000E+00;
  DIP[17] = 0.00000000E+00;
  DIP[18] = 1.70000049E+00;
  DIP[19] = 1.70000049E+00;
  DIP[20] = 0.00000000E+00;
  DIP[21] = 0.00000000E+00;
  DIP[22] = 0.00000000E+00;
  DIP[23] = 0.00000000E+00;
  DIP[24] = 0.00000000E+00;
  DIP[25] = 0.00000000E+00;
}

// the polarizability in cubic Angstroms
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetPOL(amrex::Real* POL)
{
  POL[0] = 1.76000000E+00;
  POL[1] = 7.90000000E-01;
  POL[2] = 0.00000000E+00;
  POL[3] = 1.60000000E+00;
  POL[4] = 0.00000000E+00;
  POL[5] = 0.00000000E+00;
  POL[6] = 0.00000000E+00;
  POL[7] = 0.00000000E+00;
  POL[8] = 0.00000000E+00;
  POL[9] = 1.95000000E+00;
  POL[10] = 2.65000000E+00;
  POL[11] = 2.60000000E+00;
  POL[12] = 0.00000000E+00;
  POL[13] = 0.00000000E+00;
  POL[14] = 0.00000000E+00;
  POL[15] = 0.00000000E+00;
  POL[16] = 0.00000000E+00;
  POL[17] = 0.00000000E+00;
  POL[18] = 0.00000000E+00;
  POL[19] = 0.00000000E+00;
  POL[20] = 0.00000000E+00;
  POL[21] = 0.00000000E+00;
  POL[22] = 1.34100000E+00;
  POL[23] = 9.64000000E-01;
  POL[24] = 1.58100000E+00;
  POL[25] = 0.00000000E+00;
}

// the rotational relaxation collision number at 298 K
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetZROT(amrex::Real* ZROT)
{
  ZROT[0] = 4.00000000E+00;
  ZROT[1] = 2.80000000E+02;
  ZROT[2] = 0.00000000E+00;
  ZROT[3] = 3.80000000E+00;
  ZROT[4] = 0.00000000E+00;
  ZROT[5] = 4.00000000E+00;
  ZROT[6] = 0.00000000E+00;
  ZROT[7] = 3.80000000E+00;
  ZROT[8] = 1.00000000E+00;
  ZROT[9] = 1.80000000E+00;
  ZROT[10] = 2.10000000E+00;
  ZROT[11] = 1.30000000E+01;
  ZROT[12] = 0.00000000E+00;
  ZROT[13] = 0.00000000E+00;
  ZROT[14] = 0.00000000E+00;
  ZROT[15] = 0.00000000E+00;
  ZROT[16] = 0.00000000E+00;
  ZROT[17] = 1.00000000E+00;
  ZROT[18] = 2.00000000E+00;
  ZROT[19] = 2.00000000E+00;
  ZROT[20] = 2.00000000E+00;
  ZROT[21] = 0.00000000E+00;
  ZROT[22] = 0.00000000E+00;
  ZROT[23] = 1.00000000E+01;
  ZROT[24] = 3.80000000E+00;
  ZROT[25] = 1.00000000E+00;
}

// 0: monoatomic, 1: linear, 2: nonlinear
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetNLIN(int* NLIN)
{
  NLIN[0] = 1;
  NLIN[1] = 1;
  NLIN[2] = 0;
  NLIN[3] = 1;
  NLIN[4] = 0;
  NLIN[5] = 2;
  NLIN[6] = 1;
  NLIN[7] = 2;
  NLIN[8] = 2;
  NLIN[9] = 1;
  NLIN[10] = 1;
  NLIN[11] = 2;
  NLIN[12] = 1;
  NLIN[13] = 1;
  NLIN[14] = 1;
  NLIN[15] = 0;
  NLIN[16] = 1;
  NLIN[17] = 2;
  NLIN[18] = 2;
  NLIN[19] = 2;
  NLIN[20] = 2;
  NLIN[21] = 2;
  NLIN[22] = 1;
  NLIN[23] = 2;
  NLIN[24] = 1;
  NLIN[25] = 0;
}

// Poly fits for the viscosities, dim NO*KK
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetCOFETA(amrex::Real* COFETA)
{
  COFETA[0] = -1.66091126E+01;
  COFETA[1] = 2.40153089E+00;
  COFETA[2] = -2.35164458E-01;
  COFETA[3] = 1.04818039E-02;
  COFETA[4] = -1.36873857E+01;
  COFETA[5] = 9.35842797E-01;
  COFETA[6] = -4.02427518E-02;
  COFETA[7] = 1.84930670E-03;
  COFETA[8] = -2.04335191E+01;
  COFETA[9] = 3.65432323E+00;
  COFETA[10] = -3.96630401E-01;
  COFETA[11] = 1.74218970E-02;
  COFETA[12] = -1.71484544E+01;
  COFETA[13] = 2.66837001E+00;
  COFETA[14] = -2.69879084E-01;
  COFETA[15] = 1.19874371E-02;
  COFETA[16] = -1.50812536E+01;
  COFETA[17] = 1.91607901E+00;
  COFETA[18] = -1.71255574E-01;
  COFETA[19] = 7.67841973E-03;
  COFETA[20] = -1.12258766E+01;
  COFETA[21] = -1.05997768E+00;
  COFETA[22] = 3.71615559E-01;
  COFETA[23] = -2.15736900E-02;
  COFETA[24] = -1.50507042E+01;
  COFETA[25] = 1.91607901E+00;
  COFETA[26] = -1.71255574E-01;
  COFETA[27] = 7.67841973E-03;
  COFETA[28] = -1.71179050E+01;
  COFETA[29] = 2.66837001E+00;
  COFETA[30] = -2.69879084E-01;
  COFETA[31] = 1.19874371E-02;
  COFETA[32] = -1.71329464E+01;
  COFETA[33] = 2.66837001E+00;
  COFETA[34] = -2.69879084E-01;
  COFETA[35] = 1.19874371E-02;
  COFETA[36] = -1.66554379E+01;
  COFETA[37] = 2.41275472E+00;
  COFETA[38] = -2.36590412E-01;
  COFETA[39] = 1.05422004E-02;
  COFETA[40] = -2.38575564E+01;
  COFETA[41] = 5.07472310E+00;
  COFETA[42] = -5.63400391E-01;
  COFETA[43] = 2.39279367E-02;
  COFETA[44] = -2.00787693E+01;
  COFETA[45] = 3.59166834E+00;
  COFETA[46] = -3.89117421E-01;
  COFETA[47] = 1.71236768E-02;
  COFETA[48] = -2.02818263E+01;
  COFETA[49] = 3.64300047E+00;
  COFETA[50] = -3.95397047E-01;
  COFETA[51] = 1.73786355E-02;
  COFETA[52] = -2.03165247E+01;
  COFETA[53] = 3.64300047E+00;
  COFETA[54] = -3.95397047E-01;
  COFETA[55] = 1.73786355E-02;
  COFETA[56] = -2.03165247E+01;
  COFETA[57] = 3.64300047E+00;
  COFETA[58] = -3.95397047E-01;
  COFETA[59] = 1.73786355E-02;
  COFETA[60] = -1.50161692E+01;
  COFETA[61] = 1.69393823E+00;
  COFETA[62] = -1.41631158E-01;
  COFETA[63] = 6.36168031E-03;
  COFETA[64] = -1.51843118E+01;
  COFETA[65] = 1.91607901E+00;
  COFETA[66] = -1.71255574E-01;
  COFETA[67] = 7.67841973E-03;
  COFETA[68] = -2.02115088E+01;
  COFETA[69] = 2.90882068E+00;
  COFETA[70] = -2.01730753E-01;
  COFETA[71] = 5.06636291E-03;
  COFETA[72] = -1.96817917E+01;
  COFETA[73] = 2.75353431E+00;
  COFETA[74] = -1.89829211E-01;
  COFETA[75] = 4.90735142E-03;
  COFETA[76] = -1.96817917E+01;
  COFETA[77] = 2.75353431E+00;
  COFETA[78] = -1.89829211E-01;
  COFETA[79] = 4.90735142E-03;
  COFETA[80] = -1.94988036E+01;
  COFETA[81] = 2.57529286E+00;
  COFETA[82] = -1.52695010E-01;
  COFETA[83] = 2.72072746E-03;
  COFETA[84] = -1.95158773E+01;
  COFETA[85] = 2.57529286E+00;
  COFETA[86] = -1.52695010E-01;
  COFETA[87] = 2.72072746E-03;
  COFETA[88] = -1.47835680E+01;
  COFETA[89] = 1.91607901E+00;
  COFETA[90] = -1.71255574E-01;
  COFETA[91] = 7.67841973E-03;
  COFETA[92] = -1.71087962E+01;
  COFETA[93] = 2.62376531E+00;
  COFETA[94] = -2.63928963E-01;
  COFETA[95] = 1.17229254E-02;
  COFETA[96] = -1.92045126E+01;
  COFETA[97] = 3.48365884E+00;
  COFETA[98] = -3.75660714E-01;
  COFETA[99] = 1.65658909E-02;
  COFETA[100] = -1.98133058E+01;
  COFETA[101] = -3.90850490E+00;
  COFETA[102] = 7.69167311E-01;
  COFETA[103] = -4.00997258E-02;
}

// Poly fits for the conductivities, dim NO*KK
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetCOFLAM(amrex::Real* COFLAM)
{
  COFLAM[0] = 1.13420133E+01;
  COFLAM[1] = -2.81685623E+00;
  COFLAM[2] = 5.39860866E-01;
  COFLAM[3] = -2.67351668E-02;
  COFLAM[4] = 7.12109681E+00;
  COFLAM[5] = 3.95283560E-01;
  COFLAM[6] = 1.47304296E-04;
  COFLAM[7] = 2.47734211E-03;
  COFLAM[8] = -8.83638455E-01;
  COFLAM[9] = 3.65432323E+00;
  COFLAM[10] = -3.96630401E-01;
  COFLAM[11] = 1.74218970E-02;
  COFLAM[12] = -1.86765744E-01;
  COFLAM[13] = 2.15780616E+00;
  COFLAM[14] = -1.69802755E-01;
  COFLAM[15] = 6.92096910E-03;
  COFLAM[16] = 1.70406900E+00;
  COFLAM[17] = 1.91607901E+00;
  COFLAM[18] = -1.71255574E-01;
  COFLAM[19] = 7.67841973E-03;
  COFLAM[20] = 2.03797726E+01;
  COFLAM[21] = -7.64533847E+00;
  COFLAM[22] = 1.33605889E+00;
  COFLAM[23] = -6.66155237E-02;
  COFLAM[24] = 1.27368893E+01;
  COFLAM[25] = -2.65007722E+00;
  COFLAM[26] = 4.52079288E-01;
  COFLAM[27] = -1.95995953E-02;
  COFLAM[28] = 2.23038251E+00;
  COFLAM[29] = 7.76355833E-01;
  COFLAM[30] = 8.91419065E-02;
  COFLAM[31] = -7.31801764E-03;
  COFLAM[32] = 3.94044190E+00;
  COFLAM[33] = 1.26220197E-01;
  COFLAM[34] = 1.55953239E-01;
  COFLAM[35] = -9.35404095E-03;
  COFLAM[36] = 1.04921838E+01;
  COFLAM[37] = -2.51997252E+00;
  COFLAM[38] = 5.05591927E-01;
  COFLAM[39] = -2.54702920E-02;
  COFLAM[40] = -1.15075751E+01;
  COFLAM[41] = 5.96289754E+00;
  COFLAM[42] = -5.83395146E-01;
  COFLAM[43] = 2.12191438E-02;
  COFLAM[44] = 1.10948914E+01;
  COFLAM[45] = -3.83507280E+00;
  COFLAM[46] = 8.44801088E-01;
  COFLAM[47] = -4.60088791E-02;
  COFLAM[48] = 1.21643086E+01;
  COFLAM[49] = -3.81088825E+00;
  COFLAM[50] = 7.82459367E-01;
  COFLAM[51] = -4.14769129E-02;
  COFLAM[52] = 1.09922524E+01;
  COFLAM[53] = -2.85928507E+00;
  COFLAM[54] = 5.83446046E-01;
  COFLAM[55] = -2.97998726E-02;
  COFLAM[56] = 1.37040363E+01;
  COFLAM[57] = -4.06302026E+00;
  COFLAM[58] = 7.53082388E-01;
  COFLAM[59] = -3.73874200E-02;
  COFLAM[60] = 2.05585674E+00;
  COFLAM[61] = 1.69393823E+00;
  COFLAM[62] = -1.41631158E-01;
  COFLAM[63] = 6.36168031E-03;
  COFLAM[64] = 1.93203731E+01;
  COFLAM[65] = -5.62498135E+00;
  COFLAM[66] = 8.98453977E-01;
  COFLAM[67] = -4.12860761E-02;
  COFLAM[68] = -6.74002328E+00;
  COFLAM[69] = 2.68370522E+00;
  COFLAM[70] = 4.31741343E-02;
  COFLAM[71] = -1.36735078E-02;
  COFLAM[72] = -1.11971095E+01;
  COFLAM[73] = 4.87064722E+00;
  COFLAM[74] = -2.98565466E-01;
  COFLAM[75] = 3.28397873E-03;
  COFLAM[76] = -5.43556612E+00;
  COFLAM[77] = 2.84097763E+00;
  COFLAM[78] = -6.72135842E-02;
  COFLAM[79] = -5.32748044E-03;
  COFLAM[80] = 5.91954238E+00;
  COFLAM[81] = -2.51470821E+00;
  COFLAM[82] = 7.40439679E-01;
  COFLAM[83] = -4.50387340E-02;
  COFLAM[84] = 2.54782996E+00;
  COFLAM[85] = -3.20945398E-01;
  COFLAM[86] = 3.16900656E-01;
  COFLAM[87] = -2.02678748E-02;
  COFLAM[88] = 7.11544958E+00;
  COFLAM[89] = -1.19950715E+00;
  COFLAM[90] = 3.77822583E-01;
  COFLAM[91] = -2.15651056E-02;
  COFLAM[92] = 1.11891193E+01;
  COFLAM[93] = -3.13831239E+00;
  COFLAM[94] = 6.68500453E-01;
  COFLAM[95] = -3.52187374E-02;
  COFLAM[96] = -5.57898380E+00;
  COFLAM[97] = 4.37696874E+00;
  COFLAM[98] = -4.61698126E-01;
  COFLAM[99] = 1.92767978E-02;
  COFLAM[100] = 7.25272062E+00;
  COFLAM[101] = -3.90850490E+00;
  COFLAM[102] = 7.69167311E-01;
  COFLAM[103] = -4.00997258E-02;
}

// Poly fits for the diffusion coefficients, dim NO*KK*KK
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetCOFD(amrex::Real* COFD)
{
  COFD[0] = -1.50325607E+01;
  COFD[1] = 3.27500874E+00;
  COFD[2] = -2.13985695E-01;
  COFD[3] = 9.41658443E-03;
  COFD[4] = -1.15142749E+01;
  COFD[5] = 2.39129029E+00;
  COFD[6] = -9.74011757E-02;
  COFD[7] = 4.27981872E-03;
  COFD[8] = -1.01101572E+01;
  COFD[9] = 2.09734978E+00;
  COFD[10] = -6.15187222E-02;
  COFD[11] = 2.84073834E-03;
  COFD[12] = -1.43969980E+01;
  COFD[13] = 3.71538010E+00;
  COFD[14] = -2.69985830E-01;
  COFD[15] = 1.17938854E-02;
  COFD[16] = -1.13693074E+01;
  COFD[17] = 2.74859310E+00;
  COFD[18] = -1.45420669E-01;
  COFD[19] = 6.43551166E-03;
  COFD[20] = -1.48105771E+01;
  COFD[21] = 4.22717376E+00;
  COFD[22] = -3.34321453E-01;
  COFD[23] = 1.44958512E-02;
  COFD[24] = -1.52405047E+01;
  COFD[25] = 3.35424451E+00;
  COFD[26] = -2.23763317E-01;
  COFD[27] = 9.81839474E-03;
  COFD[28] = -1.17583513E+01;
  COFD[29] = 2.50878138E+00;
  COFD[30] = -1.13680555E-01;
  COFD[31] = 5.03184823E-03;
  COFD[32] = -1.46273835E+01;
  COFD[33] = 3.81898453E+00;
  COFD[34] = -2.82823132E-01;
  COFD[35] = 1.23246872E-02;
  COFD[36] = -1.55529334E+01;
  COFD[37] = 3.47737076E+00;
  COFD[38] = -2.39733314E-01;
  COFD[39] = 1.05102929E-02;
  COFD[40] = -1.40128425E+01;
  COFD[41] = 3.04430574E+00;
  COFD[42] = -1.83804326E-01;
  COFD[43] = 8.09903794E-03;
  COFD[44] = -1.08817111E+01;
  COFD[45] = 2.26860923E+00;
  COFD[46] = -8.09985700E-02;
  COFD[47] = 3.54612755E-03;
  COFD[48] = -1.34330593E+01;
  COFD[49] = 3.48645367E+00;
  COFD[50] = -2.40933383E-01;
  COFD[51] = 1.05632226E-02;
  COFD[52] = -1.43273141E+01;
  COFD[53] = 3.17801656E+00;
  COFD[54] = -2.01568229E-01;
  COFD[55] = 8.88580743E-03;
  COFD[56] = -1.31771458E+01;
  COFD[57] = 2.89024134E+00;
  COFD[58] = -1.64297275E-01;
  COFD[59] = 7.27546966E-03;
  COFD[60] = -2.07446993E+01;
  COFD[61] = 5.40970255E+00;
  COFD[62] = -4.67408345E-01;
  COFD[63] = 1.94554134E-02;
  COFD[64] = -1.69932887E+01;
  COFD[65] = 4.56536898E+00;
  COFD[66] = -3.74755117E-01;
  COFD[67] = 1.61113972E-02;
  COFD[68] = -1.94369504E+01;
  COFD[69] = 5.54662990E+00;
  COFD[70] = -4.80163449E-01;
  COFD[71] = 1.98117670E-02;
  COFD[72] = -2.10170234E+01;
  COFD[73] = 5.50384439E+00;
  COFD[74] = -4.77353765E-01;
  COFD[75] = 1.97989315E-02;
  COFD[76] = -1.92926582E+01;
  COFD[77] = 5.10397931E+00;
  COFD[78] = -4.37926838E-01;
  COFD[79] = 1.85817488E-02;
  COFD[80] = -1.22904422E+01;
  COFD[81] = 1.11322035E+00;
  COFD[82] = 2.12292983E-01;
  COFD[83] = -1.43945577E-02;
  COFD[84] = -1.40320699E+01;
  COFD[85] = 3.04430574E+00;
  COFD[86] = -1.83804326E-01;
  COFD[87] = 8.09903794E-03;
  COFD[88] = -1.08850385E+01;
  COFD[89] = 2.26860923E+00;
  COFD[90] = -8.09985700E-02;
  COFD[91] = 3.54612755E-03;
  COFD[92] = -1.34348189E+01;
  COFD[93] = 3.48645367E+00;
  COFD[94] = -2.40933383E-01;
  COFD[95] = 1.05632226E-02;
  COFD[96] = -1.43474716E+01;
  COFD[97] = 3.17801656E+00;
  COFD[98] = -2.01568229E-01;
  COFD[99] = 8.88580743E-03;
  COFD[100] = -1.31921872E+01;
  COFD[101] = 2.89024134E+00;
  COFD[102] = -1.64297275E-01;
  COFD[103] = 7.27546966E-03;
  COFD[104] = -1.93086055E+01;
  COFD[105] = 5.10397931E+00;
  COFD[106] = -4.37926838E-01;
  COFD[107] = 1.85817488E-02;
  COFD[108] = -1.32076952E+01;
  COFD[109] = 2.89024134E+00;
  COFD[110] = -1.64297275E-01;
  COFD[111] = 7.27546966E-03;
  COFD[112] = -1.52545334E+01;
  COFD[113] = 3.35424451E+00;
  COFD[114] = -2.23763317E-01;
  COFD[115] = 9.81839474E-03;
  COFD[116] = -1.17601108E+01;
  COFD[117] = 2.50878138E+00;
  COFD[118] = -1.13680555E-01;
  COFD[119] = 5.03184823E-03;
  COFD[120] = -1.46282894E+01;
  COFD[121] = 3.81898453E+00;
  COFD[122] = -2.82823132E-01;
  COFD[123] = 1.23246872E-02;
  COFD[124] = -1.55679748E+01;
  COFD[125] = 3.47737076E+00;
  COFD[126] = -2.39733314E-01;
  COFD[127] = 1.05102929E-02;
  COFD[128] = -1.43372913E+01;
  COFD[129] = 3.17801656E+00;
  COFD[130] = -2.01568229E-01;
  COFD[131] = 8.88580743E-03;
  COFD[132] = -2.05558829E+01;
  COFD[133] = 5.37081763E+00;
  COFD[134] = -4.66090624E-01;
  COFD[135] = 1.95472205E-02;
  COFD[136] = -1.43578635E+01;
  COFD[137] = 3.17801656E+00;
  COFD[138] = -2.01568229E-01;
  COFD[139] = 8.88580743E-03;
  COFD[140] = -1.55834828E+01;
  COFD[141] = 3.47737076E+00;
  COFD[142] = -2.39733314E-01;
  COFD[143] = 1.05102929E-02;
  COFD[144] = -1.52476841E+01;
  COFD[145] = 3.35424451E+00;
  COFD[146] = -2.23763317E-01;
  COFD[147] = 9.81839474E-03;
  COFD[148] = -1.17592571E+01;
  COFD[149] = 2.50878138E+00;
  COFD[150] = -1.13680555E-01;
  COFD[151] = 5.03184823E-03;
  COFD[152] = -1.46278501E+01;
  COFD[153] = 3.81898453E+00;
  COFD[154] = -2.82823132E-01;
  COFD[155] = 1.23246872E-02;
  COFD[156] = -1.55606272E+01;
  COFD[157] = 3.47737076E+00;
  COFD[158] = -2.39733314E-01;
  COFD[159] = 1.05102929E-02;
  COFD[160] = -1.43324302E+01;
  COFD[161] = 3.17801656E+00;
  COFD[162] = -2.01568229E-01;
  COFD[163] = 8.88580743E-03;
  COFD[164] = -2.05506234E+01;
  COFD[165] = 5.37081763E+00;
  COFD[166] = -4.66090624E-01;
  COFD[167] = 1.95472205E-02;
  COFD[168] = -1.43527993E+01;
  COFD[169] = 3.17801656E+00;
  COFD[170] = -2.01568229E-01;
  COFD[171] = 8.88580743E-03;
  COFD[172] = -1.55759055E+01;
  COFD[173] = 3.47737076E+00;
  COFD[174] = -2.39733314E-01;
  COFD[175] = 1.05102929E-02;
  COFD[176] = -1.55684413E+01;
  COFD[177] = 3.47737076E+00;
  COFD[178] = -2.39733314E-01;
  COFD[179] = 1.05102929E-02;
  COFD[180] = -1.50514837E+01;
  COFD[181] = 3.27883501E+00;
  COFD[182] = -2.14449247E-01;
  COFD[183] = 9.43528002E-03;
  COFD[184] = -1.15390117E+01;
  COFD[185] = 2.39766432E+00;
  COFD[186] = -9.82793103E-02;
  COFD[187] = 4.32017385E-03;
  COFD[188] = -1.44167015E+01;
  COFD[189] = 3.71828459E+00;
  COFD[190] = -2.70283303E-01;
  COFD[191] = 1.18033669E-02;
  COFD[192] = -1.52655779E+01;
  COFD[193] = 3.36052328E+00;
  COFD[194] = -2.24561609E-01;
  COFD[195] = 9.85226394E-03;
  COFD[196] = -1.40404440E+01;
  COFD[197] = 3.05140842E+00;
  COFD[198] = -1.84733119E-01;
  COFD[199] = 8.13948922E-03;
  COFD[200] = -2.08190301E+01;
  COFD[201] = 5.43015962E+00;
  COFD[202] = -4.69521182E-01;
  COFD[203] = 1.95260669E-02;
  COFD[204] = -1.40596703E+01;
  COFD[205] = 3.05140842E+00;
  COFD[206] = -1.84733119E-01;
  COFD[207] = 8.13948922E-03;
  COFD[208] = -1.52796056E+01;
  COFD[209] = 3.36052328E+00;
  COFD[210] = -2.24561609E-01;
  COFD[211] = 9.85226394E-03;
  COFD[212] = -1.52727568E+01;
  COFD[213] = 3.36052328E+00;
  COFD[214] = -2.24561609E-01;
  COFD[215] = 9.85226394E-03;
  COFD[216] = -1.50704901E+01;
  COFD[217] = 3.28270831E+00;
  COFD[218] = -2.14919154E-01;
  COFD[219] = 9.45426015E-03;
  COFD[220] = -1.80463808E+01;
  COFD[221] = 4.32625410E+00;
  COFD[222] = -3.45671307E-01;
  COFD[223] = 1.49267419E-02;
  COFD[224] = -1.38334846E+01;
  COFD[225] = 3.25876188E+00;
  COFD[226] = -2.12025538E-01;
  COFD[227] = 9.33788540E-03;
  COFD[228] = -1.76350845E+01;
  COFD[229] = 4.86306236E+00;
  COFD[230] = -4.11591341E-01;
  COFD[231] = 1.76374697E-02;
  COFD[232] = -1.83320058E+01;
  COFD[233] = 4.42763083E+00;
  COFD[234] = -3.57799694E-01;
  COFD[235] = 1.54119802E-02;
  COFD[236] = -1.71054606E+01;
  COFD[237] = 4.15727089E+00;
  COFD[238] = -3.26197712E-01;
  COFD[239] = 1.41845166E-02;
  COFD[240] = -2.04711740E+01;
  COFD[241] = 4.90612760E+00;
  COFD[242] = -3.64461670E-01;
  COFD[243] = 1.35314063E-02;
  COFD[244] = -1.71276808E+01;
  COFD[245] = 4.15727089E+00;
  COFD[246] = -3.26197712E-01;
  COFD[247] = 1.41845166E-02;
  COFD[248] = -1.83494661E+01;
  COFD[249] = 4.42763083E+00;
  COFD[250] = -3.57799694E-01;
  COFD[251] = 1.54119802E-02;
  COFD[252] = -1.83409264E+01;
  COFD[253] = 4.42763083E+00;
  COFD[254] = -3.57799694E-01;
  COFD[255] = 1.54119802E-02;
  COFD[256] = -1.80746607E+01;
  COFD[257] = 4.33375078E+00;
  COFD[258] = -3.46613360E-01;
  COFD[259] = 1.49664854E-02;
  COFD[260] = -2.12741450E+01;
  COFD[261] = 5.36983045E+00;
  COFD[262] = -4.66949298E-01;
  COFD[263] = 1.96230747E-02;
  COFD[264] = -1.60555728E+01;
  COFD[265] = 3.70344461E+00;
  COFD[266] = -2.68789275E-01;
  COFD[267] = 1.17571822E-02;
  COFD[268] = -1.24017835E+01;
  COFD[269] = 2.73189589E+00;
  COFD[270] = -1.43247253E-01;
  COFD[271] = 6.34092566E-03;
  COFD[272] = -1.57745921E+01;
  COFD[273] = 4.21409920E+00;
  COFD[274] = -3.33062255E-01;
  COFD[275] = 1.44597583E-02;
  COFD[276] = -1.62632517E+01;
  COFD[277] = 3.78232327E+00;
  COFD[278] = -2.78091020E-01;
  COFD[279] = 1.21204556E-02;
  COFD[280] = -1.49995879E+01;
  COFD[281] = 3.44541570E+00;
  COFD[282] = -2.35504279E-01;
  COFD[283] = 1.03234710E-02;
  COFD[284] = -2.09468921E+01;
  COFD[285] = 5.38953709E+00;
  COFD[286] = -4.50408663E-01;
  COFD[287] = 1.81529795E-02;
  COFD[288] = -1.50146503E+01;
  COFD[289] = 3.44541570E+00;
  COFD[290] = -2.35504279E-01;
  COFD[291] = 1.03234710E-02;
  COFD[292] = -1.62732473E+01;
  COFD[293] = 3.78232327E+00;
  COFD[294] = -2.78091020E-01;
  COFD[295] = 1.21204556E-02;
  COFD[296] = -1.62683772E+01;
  COFD[297] = 3.78232327E+00;
  COFD[298] = -2.78091020E-01;
  COFD[299] = 1.21204556E-02;
  COFD[300] = -1.60731016E+01;
  COFD[301] = 3.70643306E+00;
  COFD[302] = -2.69098650E-01;
  COFD[303] = 1.17672122E-02;
  COFD[304] = -1.92858700E+01;
  COFD[305] = 4.82656474E+00;
  COFD[306] = -4.07065338E-01;
  COFD[307] = 1.74490450E-02;
  COFD[308] = -1.72735143E+01;
  COFD[309] = 4.18497513E+00;
  COFD[310] = -3.29539027E-01;
  COFD[311] = 1.43182112E-02;
  COFD[312] = -1.60779565E+01;
  COFD[313] = 3.71205615E+00;
  COFD[314] = -2.69650779E-01;
  COFD[315] = 1.17835023E-02;
  COFD[316] = -1.24465883E+01;
  COFD[317] = 2.74395468E+00;
  COFD[318] = -1.44816789E-01;
  COFD[319] = 6.40923160E-03;
  COFD[320] = -1.58250249E+01;
  COFD[321] = 4.22424999E+00;
  COFD[322] = -3.34065524E-01;
  COFD[323] = 1.44899166E-02;
  COFD[324] = -1.63266075E+01;
  COFD[325] = 3.80888426E+00;
  COFD[326] = -2.81518975E-01;
  COFD[327] = 1.22683779E-02;
  COFD[328] = -1.50765022E+01;
  COFD[329] = 3.47529865E+00;
  COFD[330] = -2.39459410E-01;
  COFD[331] = 1.04982068E-02;
  COFD[332] = -2.11595239E+01;
  COFD[333] = 5.55326346E+00;
  COFD[334] = -4.81367060E-01;
  COFD[335] = 1.98777985E-02;
  COFD[336] = -1.50910695E+01;
  COFD[337] = 3.47529865E+00;
  COFD[338] = -2.39459410E-01;
  COFD[339] = 1.04982068E-02;
  COFD[340] = -1.63361717E+01;
  COFD[341] = 3.80888426E+00;
  COFD[342] = -2.81518975E-01;
  COFD[343] = 1.22683779E-02;
  COFD[344] = -1.63315128E+01;
  COFD[345] = 3.80888426E+00;
  COFD[346] = -2.81518975E-01;
  COFD[347] = 1.22683779E-02;
  COFD[348] = -1.60949759E+01;
  COFD[349] = 3.71484610E+00;
  COFD[350] = -2.69931604E-01;
  COFD[351] = 1.17921826E-02;
  COFD[352] = -1.93498229E+01;
  COFD[353] = 4.85326981E+00;
  COFD[354] = -4.10383457E-01;
  COFD[355] = 1.75874668E-02;
  COFD[356] = -1.73307748E+01;
  COFD[357] = 4.20606890E+00;
  COFD[358] = -3.32089585E-01;
  COFD[359] = 1.44206159E-02;
  COFD[360] = -1.73757634E+01;
  COFD[361] = 4.22173009E+00;
  COFD[362] = -3.33873676E-01;
  COFD[363] = 1.44873144E-02;
  COFD[364] = -1.60551050E+01;
  COFD[365] = 3.71205615E+00;
  COFD[366] = -2.69650779E-01;
  COFD[367] = 1.17835023E-02;
  COFD[368] = -1.24423580E+01;
  COFD[369] = 2.74395468E+00;
  COFD[370] = -1.44816789E-01;
  COFD[371] = 6.40923160E-03;
  COFD[372] = -1.58227724E+01;
  COFD[373] = 4.22424999E+00;
  COFD[374] = -3.34065524E-01;
  COFD[375] = 1.44899166E-02;
  COFD[376] = -1.63027415E+01;
  COFD[377] = 3.80888426E+00;
  COFD[378] = -2.81518975E-01;
  COFD[379] = 1.22683779E-02;
  COFD[380] = -1.50583137E+01;
  COFD[381] = 3.47529865E+00;
  COFD[382] = -2.39459410E-01;
  COFD[383] = 1.04982068E-02;
  COFD[384] = -2.11403125E+01;
  COFD[385] = 5.55326346E+00;
  COFD[386] = -4.81367060E-01;
  COFD[387] = 1.98777985E-02;
  COFD[388] = -1.50723532E+01;
  COFD[389] = 3.47529865E+00;
  COFD[390] = -2.39459410E-01;
  COFD[391] = 1.04982068E-02;
  COFD[392] = -1.63118558E+01;
  COFD[393] = 3.80888426E+00;
  COFD[394] = -2.81518975E-01;
  COFD[395] = 1.22683779E-02;
  COFD[396] = -1.63074171E+01;
  COFD[397] = 3.80888426E+00;
  COFD[398] = -2.81518975E-01;
  COFD[399] = 1.22683779E-02;
  COFD[400] = -1.60721255E+01;
  COFD[401] = 3.71484610E+00;
  COFD[402] = -2.69931604E-01;
  COFD[403] = 1.17921826E-02;
  COFD[404] = -1.93237342E+01;
  COFD[405] = 4.85326981E+00;
  COFD[406] = -4.10383457E-01;
  COFD[407] = 1.75874668E-02;
  COFD[408] = -1.73125625E+01;
  COFD[409] = 4.20606890E+00;
  COFD[410] = -3.32089585E-01;
  COFD[411] = 1.44206159E-02;
  COFD[412] = -1.73581132E+01;
  COFD[413] = 4.22173009E+00;
  COFD[414] = -3.33873676E-01;
  COFD[415] = 1.44873144E-02;
  COFD[416] = -1.73410650E+01;
  COFD[417] = 4.22173009E+00;
  COFD[418] = -3.33873676E-01;
  COFD[419] = 1.44873144E-02;
  COFD[420] = -1.60551050E+01;
  COFD[421] = 3.71205615E+00;
  COFD[422] = -2.69650779E-01;
  COFD[423] = 1.17835023E-02;
  COFD[424] = -1.24423580E+01;
  COFD[425] = 2.74395468E+00;
  COFD[426] = -1.44816789E-01;
  COFD[427] = 6.40923160E-03;
  COFD[428] = -1.58227724E+01;
  COFD[429] = 4.22424999E+00;
  COFD[430] = -3.34065524E-01;
  COFD[431] = 1.44899166E-02;
  COFD[432] = -1.63027415E+01;
  COFD[433] = 3.80888426E+00;
  COFD[434] = -2.81518975E-01;
  COFD[435] = 1.22683779E-02;
  COFD[436] = -1.50583137E+01;
  COFD[437] = 3.47529865E+00;
  COFD[438] = -2.39459410E-01;
  COFD[439] = 1.04982068E-02;
  COFD[440] = -2.11403125E+01;
  COFD[441] = 5.55326346E+00;
  COFD[442] = -4.81367060E-01;
  COFD[443] = 1.98777985E-02;
  COFD[444] = -1.50723532E+01;
  COFD[445] = 3.47529865E+00;
  COFD[446] = -2.39459410E-01;
  COFD[447] = 1.04982068E-02;
  COFD[448] = -1.63118558E+01;
  COFD[449] = 3.80888426E+00;
  COFD[450] = -2.81518975E-01;
  COFD[451] = 1.22683779E-02;
  COFD[452] = -1.63074171E+01;
  COFD[453] = 3.80888426E+00;
  COFD[454] = -2.81518975E-01;
  COFD[455] = 1.22683779E-02;
  COFD[456] = -1.60721255E+01;
  COFD[457] = 3.71484610E+00;
  COFD[458] = -2.69931604E-01;
  COFD[459] = 1.17921826E-02;
  COFD[460] = -1.93237342E+01;
  COFD[461] = 4.85326981E+00;
  COFD[462] = -4.10383457E-01;
  COFD[463] = 1.75874668E-02;
  COFD[464] = -1.73125625E+01;
  COFD[465] = 4.20606890E+00;
  COFD[466] = -3.32089585E-01;
  COFD[467] = 1.44206159E-02;
  COFD[468] = -1.73581132E+01;
  COFD[469] = 4.22173009E+00;
  COFD[470] = -3.33873676E-01;
  COFD[471] = 1.44873144E-02;
  COFD[472] = -1.73410650E+01;
  COFD[473] = 4.22173009E+00;
  COFD[474] = -3.33873676E-01;
  COFD[475] = 1.44873144E-02;
  COFD[476] = -1.73410650E+01;
  COFD[477] = 4.22173009E+00;
  COFD[478] = -3.33873676E-01;
  COFD[479] = 1.44873144E-02;
  COFD[480] = -1.38140692E+01;
  COFD[481] = 2.94510301E+00;
  COFD[482] = -1.71148157E-01;
  COFD[483] = 7.56087308E-03;
  COFD[484] = -1.08627932E+01;
  COFD[485] = 2.19848270E+00;
  COFD[486] = -7.17112256E-02;
  COFD[487] = 3.13623573E-03;
  COFD[488] = -1.32543289E+01;
  COFD[489] = 3.34029865E+00;
  COFD[490] = -2.21971496E-01;
  COFD[491] = 9.74158724E-03;
  COFD[492] = -1.40019356E+01;
  COFD[493] = 3.02480592E+00;
  COFD[494] = -1.81276093E-01;
  COFD[495] = 7.98985552E-03;
  COFD[496] = -1.30027437E+01;
  COFD[497] = 2.77902239E+00;
  COFD[498] = -1.49471351E-01;
  COFD[499] = 6.61558069E-03;
  COFD[500] = -1.90938915E+01;
  COFD[501] = 5.00512309E+00;
  COFD[502] = -4.27390101E-01;
  COFD[503] = 1.82162823E-02;
  COFD[504] = -1.30156157E+01;
  COFD[505] = 2.77902239E+00;
  COFD[506] = -1.49471351E-01;
  COFD[507] = 6.61558069E-03;
  COFD[508] = -1.40100897E+01;
  COFD[509] = 3.02480592E+00;
  COFD[510] = -1.81276093E-01;
  COFD[511] = 7.98985552E-03;
  COFD[512] = -1.40061206E+01;
  COFD[513] = 3.02480592E+00;
  COFD[514] = -1.81276093E-01;
  COFD[515] = 7.98985552E-03;
  COFD[516] = -1.38324145E+01;
  COFD[517] = 2.94863929E+00;
  COFD[518] = -1.71584460E-01;
  COFD[519] = 7.57881534E-03;
  COFD[520] = -1.67775379E+01;
  COFD[521] = 4.01938317E+00;
  COFD[522] = -3.09123440E-01;
  COFD[523] = 1.34788519E-02;
  COFD[524] = -1.47284246E+01;
  COFD[525] = 3.31171760E+00;
  COFD[526] = -2.18320677E-01;
  COFD[527] = 9.58603591E-03;
  COFD[528] = -1.47841467E+01;
  COFD[529] = 3.33203477E+00;
  COFD[530] = -2.20909919E-01;
  COFD[531] = 9.69609475E-03;
  COFD[532] = -1.47684394E+01;
  COFD[533] = 3.33203477E+00;
  COFD[534] = -2.20909919E-01;
  COFD[535] = 9.69609475E-03;
  COFD[536] = -1.47684394E+01;
  COFD[537] = 3.33203477E+00;
  COFD[538] = -2.20909919E-01;
  COFD[539] = 9.69609475E-03;
  COFD[540] = -1.29267047E+01;
  COFD[541] = 2.71274604E+00;
  COFD[542] = -1.41057814E-01;
  COFD[543] = 6.25922458E-03;
  COFD[544] = -1.39448386E+01;
  COFD[545] = 3.04430574E+00;
  COFD[546] = -1.83804326E-01;
  COFD[547] = 8.09903794E-03;
  COFD[548] = -1.08690649E+01;
  COFD[549] = 2.26860923E+00;
  COFD[550] = -8.09985700E-02;
  COFD[551] = 3.54612755E-03;
  COFD[552] = -1.34263216E+01;
  COFD[553] = 3.48645367E+00;
  COFD[554] = -2.40933383E-01;
  COFD[555] = 1.05632226E-02;
  COFD[556] = -1.42563051E+01;
  COFD[557] = 3.17801656E+00;
  COFD[558] = -2.01568229E-01;
  COFD[559] = 8.88580743E-03;
  COFD[560] = -1.31229661E+01;
  COFD[561] = 2.89024134E+00;
  COFD[562] = -1.64297275E-01;
  COFD[563] = 7.27546966E-03;
  COFD[564] = -1.92354444E+01;
  COFD[565] = 5.10397931E+00;
  COFD[566] = -4.37926838E-01;
  COFD[567] = 1.85817488E-02;
  COFD[568] = -1.31364418E+01;
  COFD[569] = 2.89024134E+00;
  COFD[570] = -1.64297275E-01;
  COFD[571] = 7.27546966E-03;
  COFD[572] = -1.42649499E+01;
  COFD[573] = 3.17801656E+00;
  COFD[574] = -2.01568229E-01;
  COFD[575] = 8.88580743E-03;
  COFD[576] = -1.42607408E+01;
  COFD[577] = 3.17801656E+00;
  COFD[578] = -2.01568229E-01;
  COFD[579] = 8.88580743E-03;
  COFD[580] = -1.39724433E+01;
  COFD[581] = 3.05140842E+00;
  COFD[582] = -1.84733119E-01;
  COFD[583] = 8.13948922E-03;
  COFD[584] = -1.70278701E+01;
  COFD[585] = 4.15727089E+00;
  COFD[586] = -3.26197712E-01;
  COFD[587] = 1.41845166E-02;
  COFD[588] = -1.49453378E+01;
  COFD[589] = 3.44541570E+00;
  COFD[590] = -2.35504279E-01;
  COFD[591] = 1.03234710E-02;
  COFD[592] = -1.50239201E+01;
  COFD[593] = 3.47529865E+00;
  COFD[594] = -2.39459410E-01;
  COFD[595] = 1.04982068E-02;
  COFD[596] = -1.50075178E+01;
  COFD[597] = 3.47529865E+00;
  COFD[598] = -2.39459410E-01;
  COFD[599] = 1.04982068E-02;
  COFD[600] = -1.50075178E+01;
  COFD[601] = 3.47529865E+00;
  COFD[602] = -2.39459410E-01;
  COFD[603] = 1.04982068E-02;
  COFD[604] = -1.29559287E+01;
  COFD[605] = 2.77902239E+00;
  COFD[606] = -1.49471351E-01;
  COFD[607] = 6.61558069E-03;
  COFD[608] = -1.30740876E+01;
  COFD[609] = 2.89024134E+00;
  COFD[610] = -1.64297275E-01;
  COFD[611] = 7.27546966E-03;
  COFD[612] = -2.02736488E+01;
  COFD[613] = 5.13529394E+00;
  COFD[614] = -4.41554198E-01;
  COFD[615] = 1.87217887E-02;
  COFD[616] = -1.60038287E+01;
  COFD[617] = 4.08581087E+00;
  COFD[618] = -3.17501893E-01;
  COFD[619] = 1.38321307E-02;
  COFD[620] = -1.93980796E+01;
  COFD[621] = 5.41819998E+00;
  COFD[622] = -4.68208632E-01;
  COFD[623] = 1.94783519E-02;
  COFD[624] = -2.06831069E+01;
  COFD[625] = 5.28274419E+00;
  COFD[626] = -4.59121933E-01;
  COFD[627] = 1.94200371E-02;
  COFD[628] = -1.92687685E+01;
  COFD[629] = 4.94802142E+00;
  COFD[630] = -4.21103322E-01;
  COFD[631] = 1.79888561E-02;
  COFD[632] = -1.77356090E+01;
  COFD[633] = 3.58646553E+00;
  COFD[634] = -1.61991926E-01;
  COFD[635] = 3.56513673E-03;
  COFD[636] = -1.92889354E+01;
  COFD[637] = 4.94802142E+00;
  COFD[638] = -4.21103322E-01;
  COFD[639] = 1.79888561E-02;
  COFD[640] = -2.06981588E+01;
  COFD[641] = 5.28274419E+00;
  COFD[642] = -4.59121933E-01;
  COFD[643] = 1.94200371E-02;
  COFD[644] = -2.06908061E+01;
  COFD[645] = 5.28274419E+00;
  COFD[646] = -4.59121933E-01;
  COFD[647] = 1.94200371E-02;
  COFD[648] = -2.03083144E+01;
  COFD[649] = 5.14478732E+00;
  COFD[650] = -4.42702120E-01;
  COFD[651] = 1.87682112E-02;
  COFD[652] = -2.16061029E+01;
  COFD[653] = 5.31451733E+00;
  COFD[654] = -4.34871010E-01;
  COFD[655] = 1.72548064E-02;
  COFD[656] = -2.10644991E+01;
  COFD[657] = 5.40462482E+00;
  COFD[658] = -4.67164673E-01;
  COFD[659] = 1.94611657E-02;
  COFD[660] = -2.10883564E+01;
  COFD[661] = 5.41149319E+00;
  COFD[662] = -4.67505789E-01;
  COFD[663] = 1.94543472E-02;
  COFD[664] = -2.10644802E+01;
  COFD[665] = 5.41149319E+00;
  COFD[666] = -4.67505789E-01;
  COFD[667] = 1.94543472E-02;
  COFD[668] = -2.10644802E+01;
  COFD[669] = 5.41149319E+00;
  COFD[670] = -4.67505789E-01;
  COFD[671] = 1.94543472E-02;
  COFD[672] = -1.89642223E+01;
  COFD[673] = 4.82266403E+00;
  COFD[674] = -4.06588972E-01;
  COFD[675] = 1.74295325E-02;
  COFD[676] = -1.91977292E+01;
  COFD[677] = 4.94802142E+00;
  COFD[678] = -4.21103322E-01;
  COFD[679] = 1.79888561E-02;
  COFD[680] = -1.94333182E+01;
  COFD[681] = 4.17264093E+00;
  COFD[682] = -2.49762395E-01;
  COFD[683] = 7.81146486E-03;
  COFD[684] = -2.00645105E+01;
  COFD[685] = 5.06535347E+00;
  COFD[686] = -4.33745616E-01;
  COFD[687] = 1.84333888E-02;
  COFD[688] = -1.58711120E+01;
  COFD[689] = 4.03359523E+00;
  COFD[690] = -3.10967283E-01;
  COFD[691] = 1.35589472E-02;
  COFD[692] = -1.91878623E+01;
  COFD[693] = 5.37047302E+00;
  COFD[694] = -4.66562577E-01;
  COFD[695] = 1.95879429E-02;
  COFD[696] = -2.03829830E+01;
  COFD[697] = 5.17600131E+00;
  COFD[698] = -4.46371559E-01;
  COFD[699] = 1.89117301E-02;
  COFD[700] = -1.87998145E+01;
  COFD[701] = 4.78195315E+00;
  COFD[702] = -4.01612536E-01;
  COFD[703] = 1.72254405E-02;
  COFD[704] = -1.65117399E+01;
  COFD[705] = 2.98684731E+00;
  COFD[706] = -7.20827169E-02;
  COFD[707] = -7.23895284E-04;
  COFD[708] = -1.88197612E+01;
  COFD[709] = 4.78195315E+00;
  COFD[710] = -4.01612536E-01;
  COFD[711] = 1.72254405E-02;
  COFD[712] = -2.01321172E+01;
  COFD[713] = 5.08382300E+00;
  COFD[714] = -4.35746605E-01;
  COFD[715] = 1.85044974E-02;
  COFD[716] = -2.01248846E+01;
  COFD[717] = 5.08382300E+00;
  COFD[718] = -4.35746605E-01;
  COFD[719] = 1.85044974E-02;
  COFD[720] = -2.01048185E+01;
  COFD[721] = 5.07588662E+00;
  COFD[722] = -4.34887264E-01;
  COFD[723] = 1.84739884E-02;
  COFD[724] = -2.16600348E+01;
  COFD[725] = 5.36757565E+00;
  COFD[726] = -4.45355915E-01;
  COFD[727] = 1.78499683E-02;
  COFD[728] = -2.09471686E+01;
  COFD[729] = 5.37439225E+00;
  COFD[730] = -4.65086263E-01;
  COFD[731] = 1.94446957E-02;
  COFD[732] = -2.08838948E+01;
  COFD[733] = 5.37020209E+00;
  COFD[734] = -4.66738187E-01;
  COFD[735] = 1.96037945E-02;
  COFD[736] = -2.08602580E+01;
  COFD[737] = 5.37020209E+00;
  COFD[738] = -4.66738187E-01;
  COFD[739] = 1.96037945E-02;
  COFD[740] = -2.08602580E+01;
  COFD[741] = 5.37020209E+00;
  COFD[742] = -4.66738187E-01;
  COFD[743] = 1.96037945E-02;
  COFD[744] = -1.83773401E+01;
  COFD[745] = 4.60526249E+00;
  COFD[746] = -3.79768235E-01;
  COFD[747] = 1.63224702E-02;
  COFD[748] = -1.87294843E+01;
  COFD[749] = 4.78195315E+00;
  COFD[750] = -4.01612536E-01;
  COFD[751] = 1.72254405E-02;
  COFD[752] = -2.00423766E+01;
  COFD[753] = 4.48050973E+00;
  COFD[754] = -2.97635890E-01;
  COFD[755] = 1.01825175E-02;
  COFD[756] = -1.93511758E+01;
  COFD[757] = 4.18703569E+00;
  COFD[758] = -2.57272836E-01;
  COFD[759] = 8.36998812E-03;
  COFD[760] = -2.00645105E+01;
  COFD[761] = 5.06535347E+00;
  COFD[762] = -4.33745616E-01;
  COFD[763] = 1.84333888E-02;
  COFD[764] = -1.58711120E+01;
  COFD[765] = 4.03359523E+00;
  COFD[766] = -3.10967283E-01;
  COFD[767] = 1.35589472E-02;
  COFD[768] = -1.91878623E+01;
  COFD[769] = 5.37047302E+00;
  COFD[770] = -4.66562577E-01;
  COFD[771] = 1.95879429E-02;
  COFD[772] = -2.03829830E+01;
  COFD[773] = 5.17600131E+00;
  COFD[774] = -4.46371559E-01;
  COFD[775] = 1.89117301E-02;
  COFD[776] = -1.87998145E+01;
  COFD[777] = 4.78195315E+00;
  COFD[778] = -4.01612536E-01;
  COFD[779] = 1.72254405E-02;
  COFD[780] = -1.65117399E+01;
  COFD[781] = 2.98684731E+00;
  COFD[782] = -7.20827169E-02;
  COFD[783] = -7.23895284E-04;
  COFD[784] = -1.88197612E+01;
  COFD[785] = 4.78195315E+00;
  COFD[786] = -4.01612536E-01;
  COFD[787] = 1.72254405E-02;
  COFD[788] = -2.01321172E+01;
  COFD[789] = 5.08382300E+00;
  COFD[790] = -4.35746605E-01;
  COFD[791] = 1.85044974E-02;
  COFD[792] = -2.01248846E+01;
  COFD[793] = 5.08382300E+00;
  COFD[794] = -4.35746605E-01;
  COFD[795] = 1.85044974E-02;
  COFD[796] = -2.01048185E+01;
  COFD[797] = 5.07588662E+00;
  COFD[798] = -4.34887264E-01;
  COFD[799] = 1.84739884E-02;
  COFD[800] = -2.16600348E+01;
  COFD[801] = 5.36757565E+00;
  COFD[802] = -4.45355915E-01;
  COFD[803] = 1.78499683E-02;
  COFD[804] = -2.09471686E+01;
  COFD[805] = 5.37439225E+00;
  COFD[806] = -4.65086263E-01;
  COFD[807] = 1.94446957E-02;
  COFD[808] = -2.08838948E+01;
  COFD[809] = 5.37020209E+00;
  COFD[810] = -4.66738187E-01;
  COFD[811] = 1.96037945E-02;
  COFD[812] = -2.08602580E+01;
  COFD[813] = 5.37020209E+00;
  COFD[814] = -4.66738187E-01;
  COFD[815] = 1.96037945E-02;
  COFD[816] = -2.08602580E+01;
  COFD[817] = 5.37020209E+00;
  COFD[818] = -4.66738187E-01;
  COFD[819] = 1.96037945E-02;
  COFD[820] = -1.83773401E+01;
  COFD[821] = 4.60526249E+00;
  COFD[822] = -3.79768235E-01;
  COFD[823] = 1.63224702E-02;
  COFD[824] = -1.87294843E+01;
  COFD[825] = 4.78195315E+00;
  COFD[826] = -4.01612536E-01;
  COFD[827] = 1.72254405E-02;
  COFD[828] = -2.00423766E+01;
  COFD[829] = 4.48050973E+00;
  COFD[830] = -2.97635890E-01;
  COFD[831] = 1.01825175E-02;
  COFD[832] = -1.93511758E+01;
  COFD[833] = 4.18703569E+00;
  COFD[834] = -2.57272836E-01;
  COFD[835] = 8.36998812E-03;
  COFD[836] = -1.93511758E+01;
  COFD[837] = 4.18703569E+00;
  COFD[838] = -2.57272836E-01;
  COFD[839] = 8.36998812E-03;
  COFD[840] = -2.03877648E+01;
  COFD[841] = 5.18377705E+00;
  COFD[842] = -4.47275096E-01;
  COFD[843] = 1.89465872E-02;
  COFD[844] = -1.60933178E+01;
  COFD[845] = 4.12239975E+00;
  COFD[846] = -3.21967435E-01;
  COFD[847] = 1.40137861E-02;
  COFD[848] = -1.94975069E+01;
  COFD[849] = 5.45465813E+00;
  COFD[850] = -4.72191282E-01;
  COFD[851] = 1.96222670E-02;
  COFD[852] = -2.07961757E+01;
  COFD[853] = 5.33167186E+00;
  COFD[854] = -4.64969079E-01;
  COFD[855] = 1.96541793E-02;
  COFD[856] = -1.93451923E+01;
  COFD[857] = 4.98023556E+00;
  COFD[858] = -4.24662415E-01;
  COFD[859] = 1.81182271E-02;
  COFD[860] = -1.74864760E+01;
  COFD[861] = 3.47858122E+00;
  COFD[862] = -1.45832160E-01;
  COFD[863] = 2.78394781E-03;
  COFD[864] = -1.93649094E+01;
  COFD[865] = 4.98023556E+00;
  COFD[866] = -4.24662415E-01;
  COFD[867] = 1.81182271E-02;
  COFD[868] = -2.08107318E+01;
  COFD[869] = 5.33167186E+00;
  COFD[870] = -4.64969079E-01;
  COFD[871] = 1.96541793E-02;
  COFD[872] = -2.08036231E+01;
  COFD[873] = 5.33167186E+00;
  COFD[874] = -4.64969079E-01;
  COFD[875] = 1.96541793E-02;
  COFD[876] = -2.04192662E+01;
  COFD[877] = 5.19184762E+00;
  COFD[878] = -4.48214261E-01;
  COFD[879] = 1.89828776E-02;
  COFD[880] = -2.15520811E+01;
  COFD[881] = 5.29044987E+00;
  COFD[882] = -4.30176835E-01;
  COFD[883] = 1.69893929E-02;
  COFD[884] = -2.11237647E+01;
  COFD[885] = 5.42708301E+00;
  COFD[886] = -4.69182457E-01;
  COFD[887] = 1.95137032E-02;
  COFD[888] = -2.11796367E+01;
  COFD[889] = 5.44727373E+00;
  COFD[890] = -4.71391887E-01;
  COFD[891] = 1.95937212E-02;
  COFD[892] = -2.11562502E+01;
  COFD[893] = 5.44727373E+00;
  COFD[894] = -4.71391887E-01;
  COFD[895] = 1.95937212E-02;
  COFD[896] = -2.11562502E+01;
  COFD[897] = 5.44727373E+00;
  COFD[898] = -4.71391887E-01;
  COFD[899] = 1.95937212E-02;
  COFD[900] = -1.90682304E+01;
  COFD[901] = 4.86667654E+00;
  COFD[902] = -4.11962448E-01;
  COFD[903] = 1.76496021E-02;
  COFD[904] = -1.92756035E+01;
  COFD[905] = 4.98023556E+00;
  COFD[906] = -4.24662415E-01;
  COFD[907] = 1.81182271E-02;
  COFD[908] = -1.91654368E+01;
  COFD[909] = 4.05785778E+00;
  COFD[910] = -2.32585543E-01;
  COFD[911] = 6.98028567E-03;
  COFD[912] = -1.98888917E+01;
  COFD[913] = 4.41316317E+00;
  COFD[914] = -2.86953378E-01;
  COFD[915] = 9.64470900E-03;
  COFD[916] = -1.98888917E+01;
  COFD[917] = 4.41316317E+00;
  COFD[918] = -2.86953378E-01;
  COFD[919] = 9.64470900E-03;
  COFD[920] = -1.89129476E+01;
  COFD[921] = 3.94989870E+00;
  COFD[922] = -2.16444590E-01;
  COFD[923] = 6.20106378E-03;
  COFD[924] = -2.03794511E+01;
  COFD[925] = 5.18377705E+00;
  COFD[926] = -4.47275096E-01;
  COFD[927] = 1.89465872E-02;
  COFD[928] = -1.60922262E+01;
  COFD[929] = 4.12239975E+00;
  COFD[930] = -3.21967435E-01;
  COFD[931] = 1.40137861E-02;
  COFD[932] = -1.94969431E+01;
  COFD[933] = 5.45465813E+00;
  COFD[934] = -4.72191282E-01;
  COFD[935] = 1.96222670E-02;
  COFD[936] = -2.07872947E+01;
  COFD[937] = 5.33167186E+00;
  COFD[938] = -4.64969079E-01;
  COFD[939] = 1.96541793E-02;
  COFD[940] = -1.93391909E+01;
  COFD[941] = 4.98023556E+00;
  COFD[942] = -4.24662415E-01;
  COFD[943] = 1.81182271E-02;
  COFD[944] = -1.74800050E+01;
  COFD[945] = 3.47858122E+00;
  COFD[946] = -1.45832160E-01;
  COFD[947] = 2.78394781E-03;
  COFD[948] = -1.93586681E+01;
  COFD[949] = 4.98023556E+00;
  COFD[950] = -4.24662415E-01;
  COFD[951] = 1.81182271E-02;
  COFD[952] = -2.08015909E+01;
  COFD[953] = 5.33167186E+00;
  COFD[954] = -4.64969079E-01;
  COFD[955] = 1.96541793E-02;
  COFD[956] = -2.07946100E+01;
  COFD[957] = 5.33167186E+00;
  COFD[958] = -4.64969079E-01;
  COFD[959] = 1.96541793E-02;
  COFD[960] = -2.04109531E+01;
  COFD[961] = 5.19184762E+00;
  COFD[962] = -4.48214261E-01;
  COFD[963] = 1.89828776E-02;
  COFD[964] = -2.15418618E+01;
  COFD[965] = 5.29044987E+00;
  COFD[966] = -4.30176835E-01;
  COFD[967] = 1.69893929E-02;
  COFD[968] = -2.11177526E+01;
  COFD[969] = 5.42708301E+00;
  COFD[970] = -4.69182457E-01;
  COFD[971] = 1.95137032E-02;
  COFD[972] = -2.11738749E+01;
  COFD[973] = 5.44727373E+00;
  COFD[974] = -4.71391887E-01;
  COFD[975] = 1.95937212E-02;
  COFD[976] = -2.11507502E+01;
  COFD[977] = 5.44727373E+00;
  COFD[978] = -4.71391887E-01;
  COFD[979] = 1.95937212E-02;
  COFD[980] = -2.11507502E+01;
  COFD[981] = 5.44727373E+00;
  COFD[982] = -4.71391887E-01;
  COFD[983] = 1.95937212E-02;
  COFD[984] = -1.90632923E+01;
  COFD[985] = 4.86667654E+00;
  COFD[986] = -4.11962448E-01;
  COFD[987] = 1.76496021E-02;
  COFD[988] = -1.92703778E+01;
  COFD[989] = 4.98023556E+00;
  COFD[990] = -4.24662415E-01;
  COFD[991] = 1.81182271E-02;
  COFD[992] = -1.91565499E+01;
  COFD[993] = 4.05785778E+00;
  COFD[994] = -2.32585543E-01;
  COFD[995] = 6.98028567E-03;
  COFD[996] = -1.98801411E+01;
  COFD[997] = 4.41316317E+00;
  COFD[998] = -2.86953378E-01;
  COFD[999] = 9.64470900E-03;
  COFD[1000] = -1.98801411E+01;
  COFD[1001] = 4.41316317E+00;
  COFD[1002] = -2.86953378E-01;
  COFD[1003] = 9.64470900E-03;
  COFD[1004] = -1.89043379E+01;
  COFD[1005] = 3.94989870E+00;
  COFD[1006] = -2.16444590E-01;
  COFD[1007] = 6.20106378E-03;
  COFD[1008] = -1.88958739E+01;
  COFD[1009] = 3.94989870E+00;
  COFD[1010] = -2.16444590E-01;
  COFD[1011] = 6.20106378E-03;
  COFD[1012] = -1.41809692E+01;
  COFD[1013] = 3.04430574E+00;
  COFD[1014] = -1.83804326E-01;
  COFD[1015] = 8.09903794E-03;
  COFD[1016] = -1.09074663E+01;
  COFD[1017] = 2.26860923E+00;
  COFD[1018] = -8.09985700E-02;
  COFD[1019] = 3.54612755E-03;
  COFD[1020] = -1.34465347E+01;
  COFD[1021] = 3.48645367E+00;
  COFD[1022] = -2.40933383E-01;
  COFD[1023] = 1.05632226E-02;
  COFD[1024] = -1.45050054E+01;
  COFD[1025] = 3.17801656E+00;
  COFD[1026] = -2.01568229E-01;
  COFD[1027] = 8.88580743E-03;
  COFD[1028] = -1.33041541E+01;
  COFD[1029] = 2.89024134E+00;
  COFD[1030] = -1.64297275E-01;
  COFD[1031] = 7.27546966E-03;
  COFD[1032] = -2.04141782E+01;
  COFD[1033] = 5.40512273E+00;
  COFD[1034] = -4.67165754E-01;
  COFD[1035] = 1.94586905E-02;
  COFD[1036] = -1.33236311E+01;
  COFD[1037] = 2.89024134E+00;
  COFD[1038] = -1.64297275E-01;
  COFD[1039] = 7.27546966E-03;
  COFD[1040] = -1.45193015E+01;
  COFD[1041] = 3.17801656E+00;
  COFD[1042] = -2.01568229E-01;
  COFD[1043] = 8.88580743E-03;
  COFD[1044] = -1.45123207E+01;
  COFD[1045] = 3.17801656E+00;
  COFD[1046] = -2.01568229E-01;
  COFD[1047] = 8.88580743E-03;
  COFD[1048] = -1.42085603E+01;
  COFD[1049] = 3.05140842E+00;
  COFD[1050] = -1.84733119E-01;
  COFD[1051] = 8.13948922E-03;
  COFD[1052] = -1.73049742E+01;
  COFD[1053] = 4.15727089E+00;
  COFD[1054] = -3.26197712E-01;
  COFD[1055] = 1.41845166E-02;
  COFD[1056] = -1.51267948E+01;
  COFD[1057] = 3.44541570E+00;
  COFD[1058] = -2.35504279E-01;
  COFD[1059] = 1.03234710E-02;
  COFD[1060] = -1.51990390E+01;
  COFD[1061] = 3.47529865E+00;
  COFD[1062] = -2.39459410E-01;
  COFD[1063] = 1.04982068E-02;
  COFD[1064] = -1.51759145E+01;
  COFD[1065] = 3.47529865E+00;
  COFD[1066] = -2.39459410E-01;
  COFD[1067] = 1.04982068E-02;
  COFD[1068] = -1.51759145E+01;
  COFD[1069] = 3.47529865E+00;
  COFD[1070] = -2.39459410E-01;
  COFD[1071] = 1.04982068E-02;
  COFD[1072] = -1.31095772E+01;
  COFD[1073] = 2.77902239E+00;
  COFD[1074] = -1.49471351E-01;
  COFD[1075] = 6.61558069E-03;
  COFD[1076] = -1.32353413E+01;
  COFD[1077] = 2.89024134E+00;
  COFD[1078] = -1.64297275E-01;
  COFD[1079] = 7.27546966E-03;
  COFD[1080] = -1.94465575E+01;
  COFD[1081] = 4.94802142E+00;
  COFD[1082] = -4.21103322E-01;
  COFD[1083] = 1.79888561E-02;
  COFD[1084] = -1.94468306E+01;
  COFD[1085] = 4.94801937E+00;
  COFD[1086] = -4.21103105E-01;
  COFD[1087] = 1.79888487E-02;
  COFD[1088] = -1.94468306E+01;
  COFD[1089] = 4.94801937E+00;
  COFD[1090] = -4.21103105E-01;
  COFD[1091] = 1.79888487E-02;
  COFD[1092] = -1.95183335E+01;
  COFD[1093] = 4.98023556E+00;
  COFD[1094] = -4.24662415E-01;
  COFD[1095] = 1.81182271E-02;
  COFD[1096] = -1.95098696E+01;
  COFD[1097] = 4.98023556E+00;
  COFD[1098] = -4.24662415E-01;
  COFD[1099] = 1.81182271E-02;
  COFD[1100] = -1.34748314E+01;
  COFD[1101] = 2.89024134E+00;
  COFD[1102] = -1.64297275E-01;
  COFD[1103] = 7.27546966E-03;
  COFD[1104] = -1.49776318E+01;
  COFD[1105] = 3.34083984E+00;
  COFD[1106] = -2.22041041E-01;
  COFD[1107] = 9.74456874E-03;
  COFD[1108] = -1.15988909E+01;
  COFD[1109] = 2.49220219E+00;
  COFD[1110] = -1.11377461E-01;
  COFD[1111] = 4.92526205E-03;
  COFD[1112] = -1.44585700E+01;
  COFD[1113] = 3.80256164E+00;
  COFD[1114] = -2.80702286E-01;
  COFD[1115] = 1.22331042E-02;
  COFD[1116] = -1.52679895E+01;
  COFD[1117] = 3.45906198E+00;
  COFD[1118] = -2.37311556E-01;
  COFD[1119] = 1.04033639E-02;
  COFD[1120] = -1.40795314E+01;
  COFD[1121] = 3.16081930E+00;
  COFD[1122] = -1.99256669E-01;
  COFD[1123] = 8.78218081E-03;
  COFD[1124] = -2.06433907E+01;
  COFD[1125] = 5.45298508E+00;
  COFD[1126] = -4.72010612E-01;
  COFD[1127] = 1.96158365E-02;
  COFD[1128] = -1.40958928E+01;
  COFD[1129] = 3.16081930E+00;
  COFD[1130] = -1.99256669E-01;
  COFD[1131] = 8.78218081E-03;
  COFD[1132] = -1.52791625E+01;
  COFD[1133] = 3.45906198E+00;
  COFD[1134] = -2.37311556E-01;
  COFD[1135] = 1.04033639E-02;
  COFD[1136] = -1.52737154E+01;
  COFD[1137] = 3.45906198E+00;
  COFD[1138] = -2.37311556E-01;
  COFD[1139] = 1.04033639E-02;
  COFD[1140] = -1.50046789E+01;
  COFD[1141] = 3.34779976E+00;
  COFD[1142] = -2.22935348E-01;
  COFD[1143] = 9.78290596E-03;
  COFD[1144] = -1.80431119E+01;
  COFD[1145] = 4.41538626E+00;
  COFD[1146] = -3.56345823E-01;
  COFD[1147] = 1.53543555E-02;
  COFD[1148] = -1.60303671E+01;
  COFD[1149] = 3.76614556E+00;
  COFD[1150] = -2.76007426E-01;
  COFD[1151] = 1.20307422E-02;
  COFD[1152] = -1.60978217E+01;
  COFD[1153] = 3.79245707E+00;
  COFD[1154] = -2.79397864E-01;
  COFD[1155] = 1.21768011E-02;
  COFD[1156] = -1.60781452E+01;
  COFD[1157] = 3.79245707E+00;
  COFD[1158] = -2.79397864E-01;
  COFD[1159] = 1.21768011E-02;
  COFD[1160] = -1.60781452E+01;
  COFD[1161] = 3.79245707E+00;
  COFD[1162] = -2.79397864E-01;
  COFD[1163] = 1.21768011E-02;
  COFD[1164] = -1.37904027E+01;
  COFD[1165] = 3.01238057E+00;
  COFD[1166] = -1.79668222E-01;
  COFD[1167] = 7.92056113E-03;
  COFD[1168] = -1.40209383E+01;
  COFD[1169] = 3.16081930E+00;
  COFD[1170] = -1.99256669E-01;
  COFD[1171] = 8.78218081E-03;
  COFD[1172] = -2.03884323E+01;
  COFD[1173] = 5.26130120E+00;
  COFD[1174] = -4.56468517E-01;
  COFD[1175] = 1.93100432E-02;
  COFD[1176] = -2.00406227E+01;
  COFD[1177] = 5.13745909E+00;
  COFD[1178] = -4.41816379E-01;
  COFD[1179] = 1.87324082E-02;
  COFD[1180] = -2.00406227E+01;
  COFD[1181] = 5.13745909E+00;
  COFD[1182] = -4.41816379E-01;
  COFD[1183] = 1.87324082E-02;
  COFD[1184] = -2.05300816E+01;
  COFD[1185] = 5.32083454E+00;
  COFD[1186] = -4.63804974E-01;
  COFD[1187] = 1.96132500E-02;
  COFD[1188] = -2.05233905E+01;
  COFD[1189] = 5.32083454E+00;
  COFD[1190] = -4.63804974E-01;
  COFD[1191] = 1.96132500E-02;
  COFD[1192] = -1.42191814E+01;
  COFD[1193] = 3.16081930E+00;
  COFD[1194] = -1.99256669E-01;
  COFD[1195] = 8.78218081E-03;
  COFD[1196] = -1.50114891E+01;
  COFD[1197] = 3.44047339E+00;
  COFD[1198] = -2.34849284E-01;
  COFD[1199] = 1.02944971E-02;
  COFD[1200] = -1.60503845E+01;
  COFD[1201] = 3.67608716E+00;
  COFD[1202] = -2.65562756E-01;
  COFD[1203] = 1.16312092E-02;
  COFD[1204] = -1.22637643E+01;
  COFD[1205] = 2.71973743E+00;
  COFD[1206] = -1.41866042E-01;
  COFD[1207] = 6.28973630E-03;
  COFD[1208] = -1.55256473E+01;
  COFD[1209] = 4.17327361E+00;
  COFD[1210] = -3.28126652E-01;
  COFD[1211] = 1.42616392E-02;
  COFD[1212] = -1.62177779E+01;
  COFD[1213] = 3.73440936E+00;
  COFD[1214] = -2.71982345E-01;
  COFD[1215] = 1.18602836E-02;
  COFD[1216] = -1.48829425E+01;
  COFD[1217] = 3.39658043E+00;
  COFD[1218] = -2.29111919E-01;
  COFD[1219] = 1.00439169E-02;
  COFD[1220] = -2.10006784E+01;
  COFD[1221] = 5.42658675E+00;
  COFD[1222] = -4.57767606E-01;
  COFD[1223] = 1.85703481E-02;
  COFD[1224] = -1.49031001E+01;
  COFD[1225] = 3.39658043E+00;
  COFD[1226] = -2.29111919E-01;
  COFD[1227] = 1.00439169E-02;
  COFD[1228] = -1.62328195E+01;
  COFD[1229] = 3.73440936E+00;
  COFD[1230] = -2.71982345E-01;
  COFD[1231] = 1.18602836E-02;
  COFD[1232] = -1.62254718E+01;
  COFD[1233] = 3.73440936E+00;
  COFD[1234] = -2.71982345E-01;
  COFD[1235] = 1.18602836E-02;
  COFD[1236] = -1.60722930E+01;
  COFD[1237] = 3.68086573E+00;
  COFD[1238] = -2.66140600E-01;
  COFD[1239] = 1.16544950E-02;
  COFD[1240] = -1.92689283E+01;
  COFD[1241] = 4.78013207E+00;
  COFD[1242] = -4.01398431E-01;
  COFD[1243] = 1.72170446E-02;
  COFD[1244] = -1.71888467E+01;
  COFD[1245] = 4.14473055E+00;
  COFD[1246] = -3.24698146E-01;
  COFD[1247] = 1.41251008E-02;
  COFD[1248] = -1.72404821E+01;
  COFD[1249] = 4.16528354E+00;
  COFD[1250] = -3.27163187E-01;
  COFD[1251] = 1.42230987E-02;
  COFD[1252] = -1.72166160E+01;
  COFD[1253] = 4.16528354E+00;
  COFD[1254] = -3.27163187E-01;
  COFD[1255] = 1.42230987E-02;
  COFD[1256] = -1.72166160E+01;
  COFD[1257] = 4.16528354E+00;
  COFD[1258] = -3.27163187E-01;
  COFD[1259] = 1.42230987E-02;
  COFD[1260] = -1.46656612E+01;
  COFD[1261] = 3.29128559E+00;
  COFD[1262] = -2.15962133E-01;
  COFD[1263] = 9.49649044E-03;
  COFD[1264] = -1.48119331E+01;
  COFD[1265] = 3.39658043E+00;
  COFD[1266] = -2.29111919E-01;
  COFD[1267] = 1.00439169E-02;
  COFD[1268] = -2.10866490E+01;
  COFD[1269] = 5.39024667E+00;
  COFD[1270] = -4.66407951E-01;
  COFD[1271] = 1.94726125E-02;
  COFD[1272] = -2.09862557E+01;
  COFD[1273] = 5.37092669E+00;
  COFD[1274] = -4.66201858E-01;
  COFD[1275] = 1.95558838E-02;
  COFD[1276] = -2.09862557E+01;
  COFD[1277] = 5.37092669E+00;
  COFD[1278] = -4.66201858E-01;
  COFD[1279] = 1.95558838E-02;
  COFD[1280] = -2.11202787E+01;
  COFD[1281] = 5.40408858E+00;
  COFD[1282] = -4.67167480E-01;
  COFD[1283] = 1.94641687E-02;
  COFD[1284] = -2.11113976E+01;
  COFD[1285] = 5.40408858E+00;
  COFD[1286] = -4.67167480E-01;
  COFD[1287] = 1.94641687E-02;
  COFD[1288] = -1.50606350E+01;
  COFD[1289] = 3.39658043E+00;
  COFD[1290] = -2.29111919E-01;
  COFD[1291] = 1.00439169E-02;
  COFD[1292] = -1.59510046E+01;
  COFD[1293] = 3.72503711E+00;
  COFD[1294] = -2.70874061E-01;
  COFD[1295] = 1.18168203E-02;
  COFD[1296] = -1.71588502E+01;
  COFD[1297] = 4.10517459E+00;
  COFD[1298] = -3.19864222E-01;
  COFD[1299] = 1.39281841E-02;
  COFD[1300] = -2.47529813E+01;
  COFD[1301] = 5.54777955E+00;
  COFD[1302] = -4.80371150E-01;
  COFD[1303] = 1.98231362E-02;
  COFD[1304] = -2.21438240E+01;
  COFD[1305] = 4.74124062E+00;
  COFD[1306] = -3.96749021E-01;
  COFD[1307] = 1.70316339E-02;
  COFD[1308] = -2.44691790E+01;
  COFD[1309] = 5.27983219E+00;
  COFD[1310] = -4.28102363E-01;
  COFD[1311] = 1.68718038E-02;
  COFD[1312] = -2.46282844E+01;
  COFD[1313] = 5.45755575E+00;
  COFD[1314] = -4.63944146E-01;
  COFD[1315] = 1.89218016E-02;
  COFD[1316] = -2.42447903E+01;
  COFD[1317] = 5.40417302E+00;
  COFD[1318] = -4.67167317E-01;
  COFD[1319] = 1.94637191E-02;
  COFD[1320] = -1.62978593E+01;
  COFD[1321] = 1.32153774E+00;
  COFD[1322] = 1.68768374E-01;
  COFD[1323] = -1.21104787E-02;
  COFD[1324] = -2.42447913E+01;
  COFD[1325] = 5.40417302E+00;
  COFD[1326] = -4.67167317E-01;
  COFD[1327] = 1.94637191E-02;
  COFD[1328] = -2.46282849E+01;
  COFD[1329] = 5.45755575E+00;
  COFD[1330] = -4.63944146E-01;
  COFD[1331] = 1.89218016E-02;
  COFD[1332] = -2.46282847E+01;
  COFD[1333] = 5.45755575E+00;
  COFD[1334] = -4.63944146E-01;
  COFD[1335] = 1.89218016E-02;
  COFD[1336] = -2.47450580E+01;
  COFD[1337] = 5.54208852E+00;
  COFD[1338] = -4.79342728E-01;
  COFD[1339] = 1.97668356E-02;
  COFD[1340] = -2.29285314E+01;
  COFD[1341] = 4.41571962E+00;
  COFD[1342] = -2.87358181E-01;
  COFD[1343] = 9.66503646E-03;
  COFD[1344] = -2.44960764E+01;
  COFD[1345] = 5.29813857E+00;
  COFD[1346] = -4.31699451E-01;
  COFD[1347] = 1.70761451E-02;
  COFD[1348] = -2.44829274E+01;
  COFD[1349] = 5.28495055E+00;
  COFD[1350] = -4.29105123E-01;
  COFD[1351] = 1.69287117E-02;
  COFD[1352] = -2.44829261E+01;
  COFD[1353] = 5.28495055E+00;
  COFD[1354] = -4.29105123E-01;
  COFD[1355] = 1.69287117E-02;
  COFD[1356] = -2.44829261E+01;
  COFD[1357] = 5.28495055E+00;
  COFD[1358] = -4.29105123E-01;
  COFD[1359] = 1.69287117E-02;
  COFD[1360] = -2.40735863E+01;
  COFD[1361] = 5.37060722E+00;
  COFD[1362] = -4.66466411E-01;
  COFD[1363] = 1.95793315E-02;
  COFD[1364] = -2.42447864E+01;
  COFD[1365] = 5.40417302E+00;
  COFD[1366] = -4.67167317E-01;
  COFD[1367] = 1.94637191E-02;
  COFD[1368] = -1.80289357E+01;
  COFD[1369] = 2.10129790E+00;
  COFD[1370] = 5.64595271E-02;
  COFD[1371] = -6.84802428E-03;
  COFD[1372] = -1.92532720E+01;
  COFD[1373] = 2.66239997E+00;
  COFD[1374] = -2.50140814E-02;
  COFD[1375] = -3.01109438E-03;
  COFD[1376] = -1.92532720E+01;
  COFD[1377] = 2.66239997E+00;
  COFD[1378] = -2.50140814E-02;
  COFD[1379] = -3.01109438E-03;
  COFD[1380] = -1.77691915E+01;
  COFD[1381] = 1.98275784E+00;
  COFD[1382] = 7.35468466E-02;
  COFD[1383] = -7.64550393E-03;
  COFD[1384] = -1.77691912E+01;
  COFD[1385] = 1.98275784E+00;
  COFD[1386] = 7.35468466E-02;
  COFD[1387] = -7.64550393E-03;
  COFD[1388] = -2.42447980E+01;
  COFD[1389] = 5.40417302E+00;
  COFD[1390] = -4.67167317E-01;
  COFD[1391] = 1.94637191E-02;
  COFD[1392] = -2.46399674E+01;
  COFD[1393] = 5.46744652E+00;
  COFD[1394] = -4.65760045E-01;
  COFD[1395] = 1.90217076E-02;
  COFD[1396] = -2.45229071E+01;
  COFD[1397] = 5.32451945E+00;
  COFD[1398] = -4.36793790E-01;
  COFD[1399] = 1.73627654E-02;
  COFD[1400] = -1.32067582E+01;
  COFD[1401] = -5.01224501E-01;
  COFD[1402] = 4.26385913E-01;
  COFD[1403] = -2.39652038E-02;
}

// List of specs with small weight, dim NLITE
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetKTDIF(int* KTDIF)
{
  KTDIF[0] = 1;
  KTDIF[1] = 2;
  KTDIF[2] = 25;
}

// Poly fits for thermal diff ratios, dim NO*NLITE*KK
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
egtransetCOFTD(amrex::Real* COFTD)
{
  COFTD[0] = 4.26375047E-01;
  COFTD[1] = 8.43531681E-05;
  COFTD[2] = -4.33421152E-08;
  COFTD[3] = 7.32435551E-12;
  COFTD[4] = 0.00000000E+00;
  COFTD[5] = 0.00000000E+00;
  COFTD[6] = 0.00000000E+00;
  COFTD[7] = 0.00000000E+00;
  COFTD[8] = -1.42938361E-01;
  COFTD[9] = -7.20339571E-05;
  COFTD[10] = 3.76490844E-08;
  COFTD[11] = -6.02045275E-12;
  COFTD[12] = 4.21933240E-01;
  COFTD[13] = 1.09392811E-04;
  COFTD[14] = -5.70265230E-08;
  COFTD[15] = 9.47972316E-12;
  COFTD[16] = 4.01590915E-01;
  COFTD[17] = 3.71667529E-05;
  COFTD[18] = -1.69595200E-08;
  COFTD[19] = 3.02492179E-12;
  COFTD[20] = 2.93840497E-02;
  COFTD[21] = 6.14740395E-04;
  COFTD[22] = -2.79219590E-07;
  COFTD[23] = 3.93773318E-11;
  COFTD[24] = 4.07726918E-01;
  COFTD[25] = 3.77346326E-05;
  COFTD[26] = -1.72186486E-08;
  COFTD[27] = 3.07114029E-12;
  COFTD[28] = 4.25108139E-01;
  COFTD[29] = 1.10215953E-04;
  COFTD[30] = -5.74556276E-08;
  COFTD[31] = 9.55105474E-12;
  COFTD[32] = 4.23566379E-01;
  COFTD[33] = 1.09816228E-04;
  COFTD[34] = -5.72472505E-08;
  COFTD[35] = 9.51641548E-12;
  COFTD[36] = 4.25669899E-01;
  COFTD[37] = 8.57080839E-05;
  COFTD[38] = -4.40938041E-08;
  COFTD[39] = 7.44327050E-12;
  COFTD[40] = 2.93003439E-01;
  COFTD[41] = 3.61965587E-04;
  COFTD[42] = -1.82569446E-07;
  COFTD[43] = 2.78232356E-11;
  COFTD[44] = 3.36611429E-01;
  COFTD[45] = 1.61517586E-04;
  COFTD[46] = -8.45005044E-08;
  COFTD[47] = 1.35503199E-11;
  COFTD[48] = 3.28376576E-01;
  COFTD[49] = 1.63281054E-04;
  COFTD[50] = -8.53639868E-08;
  COFTD[51] = 1.36609647E-11;
  COFTD[52] = 3.21986735E-01;
  COFTD[53] = 1.60103788E-04;
  COFTD[54] = -8.37028992E-08;
  COFTD[55] = 1.33951376E-11;
  COFTD[56] = 3.21986735E-01;
  COFTD[57] = 1.60103788E-04;
  COFTD[58] = -8.37028992E-08;
  COFTD[59] = 1.33951376E-11;
  COFTD[60] = 3.77281304E-01;
  COFTD[61] = 1.63667239E-05;
  COFTD[62] = -4.99221264E-09;
  COFTD[63] = 9.98119138E-13;
  COFTD[64] = 3.78639108E-01;
  COFTD[65] = 3.50425910E-05;
  COFTD[66] = -1.59902460E-08;
  COFTD[67] = 2.85204084E-12;
  COFTD[68] = 1.35760100E-01;
  COFTD[69] = 5.59867134E-04;
  COFTD[70] = -2.65866699E-07;
  COFTD[71] = 3.86136934E-11;
  COFTD[72] = 1.44359416E-01;
  COFTD[73] = 5.45835188E-04;
  COFTD[74] = -2.60186023E-07;
  COFTD[75] = 3.78891508E-11;
  COFTD[76] = 1.44359416E-01;
  COFTD[77] = 5.45835188E-04;
  COFTD[78] = -2.60186023E-07;
  COFTD[79] = 3.78891508E-11;
  COFTD[80] = 1.27212495E-01;
  COFTD[81] = 5.64490080E-04;
  COFTD[82] = -2.67236602E-07;
  COFTD[83] = 3.87296021E-11;
  COFTD[84] = 1.26617710E-01;
  COFTD[85] = 5.61850794E-04;
  COFTD[86] = -2.65987131E-07;
  COFTD[87] = 3.85485209E-11;
  COFTD[88] = 4.50168206E-01;
  COFTD[89] = 4.16625224E-05;
  COFTD[90] = -1.90109796E-08;
  COFTD[91] = 3.39082276E-12;
  COFTD[92] = 3.88285856E-01;
  COFTD[93] = 9.77424781E-05;
  COFTD[94] = -5.08968504E-08;
  COFTD[95] = 8.47573482E-12;
  COFTD[96] = 3.87530233E-01;
  COFTD[97] = 1.73319907E-04;
  COFTD[98] = -9.07777882E-08;
  COFTD[99] = 1.46157691E-11;
  COFTD[100] = -1.06114086E-02;
  COFTD[101] = -7.94814505E-04;
  COFTD[102] = 3.57124875E-07;
  COFTD[103] = -5.00227477E-11;
  COFTD[104] = 2.04261935E-01;
  COFTD[105] = 5.09601696E-04;
  COFTD[106] = -2.47782296E-07;
  COFTD[107] = 3.66104608E-11;
  COFTD[108] = 1.42938361E-01;
  COFTD[109] = 7.20339571E-05;
  COFTD[110] = -3.76490844E-08;
  COFTD[111] = 6.02045275E-12;
  COFTD[112] = 0.00000000E+00;
  COFTD[113] = 0.00000000E+00;
  COFTD[114] = 0.00000000E+00;
  COFTD[115] = 0.00000000E+00;
  COFTD[116] = 1.83297235E-01;
  COFTD[117] = 5.45489977E-04;
  COFTD[118] = -2.62927358E-07;
  COFTD[119] = 3.85957579E-11;
  COFTD[120] = 2.36553509E-01;
  COFTD[121] = 4.20793242E-04;
  COFTD[122] = -2.08228234E-07;
  COFTD[123] = 3.11985904E-11;
  COFTD[124] = -1.62004323E-01;
  COFTD[125] = 7.99240856E-04;
  COFTD[126] = -3.19961609E-07;
  COFTD[127] = 4.17818927E-11;
  COFTD[128] = 2.38333491E-01;
  COFTD[129] = 4.23959563E-04;
  COFTD[130] = -2.09795078E-07;
  COFTD[131] = 3.14333488E-11;
  COFTD[132] = 1.83983630E-01;
  COFTD[133] = 5.47532680E-04;
  COFTD[134] = -2.63911945E-07;
  COFTD[135] = 3.87402880E-11;
  COFTD[136] = 1.83650603E-01;
  COFTD[137] = 5.46541596E-04;
  COFTD[138] = -2.63434241E-07;
  COFTD[139] = 3.86701645E-11;
  COFTD[140] = 2.02900996E-01;
  COFTD[141] = 5.11489444E-04;
  COFTD[142] = -2.48569774E-07;
  COFTD[143] = 3.67121815E-11;
  COFTD[144] = -1.08255079E-02;
  COFTD[145] = 7.78686183E-04;
  COFTD[146] = -3.46573249E-07;
  COFTD[147] = 4.82597196E-11;
  COFTD[148] = 1.10217028E-01;
  COFTD[149] = 5.91754604E-04;
  COFTD[150] = -2.78041731E-07;
  COFTD[151] = 4.00883897E-11;
  COFTD[152] = 1.05208775E-01;
  COFTD[153] = 5.91703451E-04;
  COFTD[154] = -2.77538602E-07;
  COFTD[155] = 3.99692258E-11;
  COFTD[156] = 1.04195016E-01;
  COFTD[157] = 5.86001980E-04;
  COFTD[158] = -2.74864326E-07;
  COFTD[159] = 3.95840947E-11;
  COFTD[160] = 1.04195016E-01;
  COFTD[161] = 5.86001980E-04;
  COFTD[162] = -2.74864326E-07;
  COFTD[163] = 3.95840947E-11;
  COFTD[164] = 2.49775872E-01;
  COFTD[165] = 3.68876830E-04;
  COFTD[166] = -1.84338700E-07;
  COFTD[167] = 2.78533653E-11;
  COFTD[168] = 2.29795157E-01;
  COFTD[169] = 4.08771147E-04;
  COFTD[170] = -2.02279138E-07;
  COFTD[171] = 3.03072443E-11;
  COFTD[172] = -1.44242758E-01;
  COFTD[173] = 8.40994564E-04;
  COFTD[174] = -3.45187366E-07;
  COFTD[175] = 4.57658443E-11;
  COFTD[176] = -1.19428242E-01;
  COFTD[177] = 8.33736487E-04;
  COFTD[178] = -3.48833578E-07;
  COFTD[179] = 4.67875348E-11;
  COFTD[180] = -1.19428242E-01;
  COFTD[181] = 8.33736487E-04;
  COFTD[182] = -3.48833578E-07;
  COFTD[183] = 4.67875348E-11;
  COFTD[184] = -1.48883849E-01;
  COFTD[185] = 8.37847629E-04;
  COFTD[186] = -3.42317799E-07;
  COFTD[187] = 4.52591744E-11;
  COFTD[188] = -1.48536606E-01;
  COFTD[189] = 8.35893509E-04;
  COFTD[190] = -3.41519408E-07;
  COFTD[191] = 4.51536160E-11;
  COFTD[192] = 2.50346521E-01;
  COFTD[193] = 4.45328942E-04;
  COFTD[194] = -2.20369649E-07;
  COFTD[195] = 3.30177244E-11;
  COFTD[196] = 1.78130886E-01;
  COFTD[197] = 5.19042321E-04;
  COFTD[198] = -2.50435573E-07;
  COFTD[199] = 3.67897238E-11;
  COFTD[200] = 1.25843895E-01;
  COFTD[201] = 6.19732813E-04;
  COFTD[202] = -2.92157504E-07;
  COFTD[203] = 4.22190313E-11;
  COFTD[204] = 2.27007996E-01;
  COFTD[205] = -8.51627890E-04;
  COFTD[206] = 3.17864859E-07;
  COFTD[207] = -3.97140375E-11;
  COFTD[208] = -1.81027214E-01;
  COFTD[209] = 8.93991533E-04;
  COFTD[210] = -3.57957512E-07;
  COFTD[211] = 4.67486872E-11;
  COFTD[212] = 1.06114086E-02;
  COFTD[213] = 7.94814505E-04;
  COFTD[214] = -3.57124875E-07;
  COFTD[215] = 5.00227477E-11;
  COFTD[216] = -2.27007996E-01;
  COFTD[217] = 8.51627890E-04;
  COFTD[218] = -3.17864859E-07;
  COFTD[219] = 3.97140375E-11;
  COFTD[220] = -1.94600717E-01;
  COFTD[221] = 8.88844608E-04;
  COFTD[222] = -3.50534267E-07;
  COFTD[223] = 4.53533557E-11;
  COFTD[224] = -1.48911869E-01;
  COFTD[225] = 8.94955959E-04;
  COFTD[226] = -3.68695189E-07;
  COFTD[227] = 4.89918655E-11;
  COFTD[228] = -1.49795380E-01;
  COFTD[229] = 2.98250773E-04;
  COFTD[230] = -1.16977539E-08;
  COFTD[231] = -6.20129809E-12;
  COFTD[232] = -1.48912475E-01;
  COFTD[233] = 8.94959596E-04;
  COFTD[234] = -3.68696688E-07;
  COFTD[235] = 4.89920646E-11;
  COFTD[236] = -1.94601112E-01;
  COFTD[237] = 8.88846414E-04;
  COFTD[238] = -3.50534980E-07;
  COFTD[239] = 4.53534478E-11;
  COFTD[240] = -1.94600921E-01;
  COFTD[241] = 8.88845539E-04;
  COFTD[242] = -3.50534634E-07;
  COFTD[243] = 4.53534032E-11;
  COFTD[244] = -1.81887406E-01;
  COFTD[245] = 8.93768213E-04;
  COFTD[246] = -3.57549602E-07;
  COFTD[247] = 4.66699505E-11;
  COFTD[248] = -2.44548069E-01;
  COFTD[249] = 7.15226908E-04;
  COFTD[250] = -2.30107626E-07;
  COFTD[251] = 2.58178323E-11;
  COFTD[252] = -2.25098384E-01;
  COFTD[253] = 8.56734576E-04;
  COFTD[254] = -3.21429252E-07;
  COFTD[255] = 4.02948511E-11;
  COFTD[256] = -2.26660494E-01;
  COFTD[257] = 8.53681567E-04;
  COFTD[258] = -3.19089278E-07;
  COFTD[259] = 3.99043881E-11;
  COFTD[260] = -2.26659306E-01;
  COFTD[261] = 8.53677090E-04;
  COFTD[262] = -3.19087604E-07;
  COFTD[263] = 3.99041789E-11;
  COFTD[264] = -2.26659306E-01;
  COFTD[265] = 8.53677090E-04;
  COFTD[266] = -3.19087604E-07;
  COFTD[267] = 3.99041789E-11;
  COFTD[268] = -1.28140049E-01;
  COFTD[269] = 8.89866559E-04;
  COFTD[270] = -3.72141076E-07;
  COFTD[271] = 4.98993576E-11;
  COFTD[272] = -1.48909532E-01;
  COFTD[273] = 8.94941911E-04;
  COFTD[274] = -3.68689402E-07;
  COFTD[275] = 4.89910965E-11;
  COFTD[276] = -1.81720645E-01;
  COFTD[277] = 3.99601359E-04;
  COFTD[278] = -6.17193191E-08;
  COFTD[279] = 9.43537523E-13;
  COFTD[280] = -2.03510122E-01;
  COFTD[281] = 4.78432339E-04;
  COFTD[282] = -1.01691581E-07;
  COFTD[283] = 6.72163126E-12;
  COFTD[284] = -2.03510122E-01;
  COFTD[285] = 4.78432339E-04;
  COFTD[286] = -1.01691581E-07;
  COFTD[287] = 6.72163126E-12;
  COFTD[288] = -1.76090710E-01;
  COFTD[289] = 3.80743673E-04;
  COFTD[290] = -5.23029158E-08;
  COFTD[291] = -4.08470747E-13;
  COFTD[292] = -1.76090487E-01;
  COFTD[293] = 3.80743189E-04;
  COFTD[294] = -5.23028494E-08;
  COFTD[295] = -4.08470228E-13;
  COFTD[296] = -1.48916451E-01;
  COFTD[297] = 8.94983494E-04;
  COFTD[298] = -3.68706533E-07;
  COFTD[299] = 4.89933728E-11;
  COFTD[300] = -1.93087376E-01;
  COFTD[301] = 8.89584698E-04;
  COFTD[302] = -3.51465712E-07;
  COFTD[303] = 4.55251300E-11;
  COFTD[304] = -2.21912904E-01;
  COFTD[305] = 8.62337338E-04;
  COFTD[306] = -3.25822629E-07;
  COFTD[307] = 4.10324410E-11;
  COFTD[308] = 0.00000000E+00;
  COFTD[309] = 0.00000000E+00;
  COFTD[310] = 0.00000000E+00;
  COFTD[311] = 0.00000000E+00;
}

// compute the critical parameters for each species
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
GET_CRITPARAMS(
  amrex::Real* Tci, amrex::Real* ai, amrex::Real* bi, amrex::Real* acentric_i)
{

  amrex::Real EPS[26];
  amrex::Real SIG[26];
  amrex::Real wt[26];
  amrex::Real Rcst = 83.144598; // in bar [CGS] !
  amrex::Real avogadro = 6.02214199e23;
  amrex::Real boltzmann = 1.3806503e-16; // we work in CGS

  egtransetEPS(EPS);
  egtransetSIG(SIG);
  get_mw(wt);

  // species 0: N2
  // Imported from NIST
  Tci[0] = 126.192000;
  ai[0] =
    1e6 * 0.42748 * Rcst * Rcst * Tci[0] * Tci[0] / (wt[0] * wt[0] * 33.958000);
  bi[0] = 0.08664 * Rcst * Tci[0] / (wt[0] * 33.958000);
  acentric_i[0] = 0.037200;

  // species 1: H2
  // Imported from NIST
  Tci[1] = 33.145000;
  ai[1] =
    1e6 * 0.42748 * Rcst * Rcst * Tci[1] * Tci[1] / (wt[1] * wt[1] * 12.964000);
  bi[1] = 0.08664 * Rcst * Tci[1] / (wt[1] * 12.964000);
  acentric_i[1] = -0.219000;

  // species 2: H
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

  // species 4: O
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

  // species 6: OH
  Tci[6] = 1.316 * EPS[6];
  ai[6] = (5.55 * avogadro * avogadro * EPS[6] * boltzmann * 1e-24 * SIG[6] *
           SIG[6] * SIG[6]) /
          (wt[6] * wt[6]);
  bi[6] = 0.855 * avogadro * 1e-24 * SIG[6] * SIG[6] * SIG[6] / (wt[6]);
  acentric_i[6] = 0.0;

  // species 7: H2O2
  Tci[7] = 1.316 * EPS[7];
  ai[7] = (5.55 * avogadro * avogadro * EPS[7] * boltzmann * 1e-24 * SIG[7] *
           SIG[7] * SIG[7]) /
          (wt[7] * wt[7]);
  bi[7] = 0.855 * avogadro * 1e-24 * SIG[7] * SIG[7] * SIG[7] / (wt[7]);
  acentric_i[7] = 0.0;

  // species 8: HO2
  Tci[8] = 1.316 * EPS[8];
  ai[8] = (5.55 * avogadro * avogadro * EPS[8] * boltzmann * 1e-24 * SIG[8] *
           SIG[8] * SIG[8]) /
          (wt[8] * wt[8]);
  bi[8] = 0.855 * avogadro * 1e-24 * SIG[8] * SIG[8] * SIG[8] / (wt[8]);
  acentric_i[8] = 0.0;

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

  // species 11: CH4
  // Imported from NIST
  Tci[11] = 190.560000;
  ai[11] = 1e6 * 0.42748 * Rcst * Rcst * Tci[11] * Tci[11] /
           (wt[11] * wt[11] * 45.990000);
  bi[11] = 0.08664 * Rcst * Tci[11] / (wt[11] * 45.990000);
  acentric_i[11] = 0.011000;

  // species 12: CH3
  Tci[12] = 1.316 * EPS[12];
  ai[12] = (5.55 * avogadro * avogadro * EPS[12] * boltzmann * 1e-24 * SIG[12] *
            SIG[12] * SIG[12]) /
           (wt[12] * wt[12]);
  bi[12] = 0.855 * avogadro * 1e-24 * SIG[12] * SIG[12] * SIG[12] / (wt[12]);
  acentric_i[12] = 0.0;

  // species 13: CH2
  Tci[13] = 1.316 * EPS[13];
  ai[13] = (5.55 * avogadro * avogadro * EPS[13] * boltzmann * 1e-24 * SIG[13] *
            SIG[13] * SIG[13]) /
           (wt[13] * wt[13]);
  bi[13] = 0.855 * avogadro * 1e-24 * SIG[13] * SIG[13] * SIG[13] / (wt[13]);
  acentric_i[13] = 0.0;

  // species 14: CH2(S)
  Tci[14] = 1.316 * EPS[14];
  ai[14] = (5.55 * avogadro * avogadro * EPS[14] * boltzmann * 1e-24 * SIG[14] *
            SIG[14] * SIG[14]) /
           (wt[14] * wt[14]);
  bi[14] = 0.855 * avogadro * 1e-24 * SIG[14] * SIG[14] * SIG[14] / (wt[14]);
  acentric_i[14] = 0.0;

  // species 15: C
  Tci[15] = 1.316 * EPS[15];
  ai[15] = (5.55 * avogadro * avogadro * EPS[15] * boltzmann * 1e-24 * SIG[15] *
            SIG[15] * SIG[15]) /
           (wt[15] * wt[15]);
  bi[15] = 0.855 * avogadro * 1e-24 * SIG[15] * SIG[15] * SIG[15] / (wt[15]);
  acentric_i[15] = 0.0;

  // species 16: CH
  Tci[16] = 1.316 * EPS[16];
  ai[16] = (5.55 * avogadro * avogadro * EPS[16] * boltzmann * 1e-24 * SIG[16] *
            SIG[16] * SIG[16]) /
           (wt[16] * wt[16]);
  bi[16] = 0.855 * avogadro * 1e-24 * SIG[16] * SIG[16] * SIG[16] / (wt[16]);
  acentric_i[16] = 0.0;

  // species 17: CH3OH
  // Imported from NIST
  Tci[17] = 512.640000;
  ai[17] = 1e6 * 0.42748 * Rcst * Rcst * Tci[17] * Tci[17] /
           (wt[17] * wt[17] * 80.970000);
  bi[17] = 0.08664 * Rcst * Tci[17] / (wt[17] * 80.970000);
  acentric_i[17] = 0.565000;

  // species 18: CH3O
  Tci[18] = 1.316 * EPS[18];
  ai[18] = (5.55 * avogadro * avogadro * EPS[18] * boltzmann * 1e-24 * SIG[18] *
            SIG[18] * SIG[18]) /
           (wt[18] * wt[18]);
  bi[18] = 0.855 * avogadro * 1e-24 * SIG[18] * SIG[18] * SIG[18] / (wt[18]);
  acentric_i[18] = 0.0;

  // species 19: CH2OH
  Tci[19] = 1.316 * EPS[19];
  ai[19] = (5.55 * avogadro * avogadro * EPS[19] * boltzmann * 1e-24 * SIG[19] *
            SIG[19] * SIG[19]) /
           (wt[19] * wt[19]);
  bi[19] = 0.855 * avogadro * 1e-24 * SIG[19] * SIG[19] * SIG[19] / (wt[19]);
  acentric_i[19] = 0.0;

  // species 20: CH2O
  Tci[20] = 1.316 * EPS[20];
  ai[20] = (5.55 * avogadro * avogadro * EPS[20] * boltzmann * 1e-24 * SIG[20] *
            SIG[20] * SIG[20]) /
           (wt[20] * wt[20]);
  bi[20] = 0.855 * avogadro * 1e-24 * SIG[20] * SIG[20] * SIG[20] / (wt[20]);
  acentric_i[20] = 0.0;

  // species 21: HCO
  Tci[21] = 1.316 * EPS[21];
  ai[21] = (5.55 * avogadro * avogadro * EPS[21] * boltzmann * 1e-24 * SIG[21] *
            SIG[21] * SIG[21]) /
           (wt[21] * wt[21]);
  bi[21] = 0.855 * avogadro * 1e-24 * SIG[21] * SIG[21] * SIG[21] / (wt[21]);
  acentric_i[21] = 0.0;

  // species 22: CHO+
  Tci[22] = 1.316 * EPS[22];
  ai[22] = (5.55 * avogadro * avogadro * EPS[22] * boltzmann * 1e-24 * SIG[22] *
            SIG[22] * SIG[22]) /
           (wt[22] * wt[22]);
  bi[22] = 0.855 * avogadro * 1e-24 * SIG[22] * SIG[22] * SIG[22] / (wt[22]);
  acentric_i[22] = 0.0;

  // species 23: H3O+
  Tci[23] = 1.316 * EPS[23];
  ai[23] = (5.55 * avogadro * avogadro * EPS[23] * boltzmann * 1e-24 * SIG[23] *
            SIG[23] * SIG[23]) /
           (wt[23] * wt[23]);
  bi[23] = 0.855 * avogadro * 1e-24 * SIG[23] * SIG[23] * SIG[23] / (wt[23]);
  acentric_i[23] = 0.0;

  // species 24: O2-
  Tci[24] = 1.316 * EPS[24];
  ai[24] = (5.55 * avogadro * avogadro * EPS[24] * boltzmann * 1e-24 * SIG[24] *
            SIG[24] * SIG[24]) /
           (wt[24] * wt[24]);
  bi[24] = 0.855 * avogadro * 1e-24 * SIG[24] * SIG[24] * SIG[24] / (wt[24]);
  acentric_i[24] = 0.0;

  // species 25: E
  Tci[25] = 1.316 * EPS[25];
  ai[25] = (5.55 * avogadro * avogadro * EPS[25] * boltzmann * 1e-24 * SIG[25] *
            SIG[25] * SIG[25]) /
           (wt[25] * wt[25]);
  bi[25] = 0.855 * avogadro * 1e-24 * SIG[25] * SIG[25] * SIG[25] / (wt[25]);
  acentric_i[25] = 0.0;
}

// compute the critical parameter quantities for each species for SRK
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
GET_CRITPARAMS_SRK(
  amrex::Real* sqrtOneOverTc,
  amrex::Real* sqrtAsti,
  amrex::Real* Bi,
  amrex::Real* Fomega)
{

  // species 0: N2
  // Imported from NIST
  sqrtOneOverTc[0] = 8.9019282240563e-02;
  sqrtAsti[0] = 4.2022083887070e+04;
  Bi[0] = 9.5558005529504e-01;
  Fomega[0] = 5.4259343186608e-01;

  // species 1: H2
  // Imported from NIST
  sqrtOneOverTc[1] = 1.7369646834812e-01;
  sqrtAsti[1] = 2.4822751673214e+05;
  Bi[1] = 9.1356815940508e+00;
  Fomega[1] = 1.3798618890700e-01;

  // species 2: H
  // Computed from Lennard-Jones
  sqrtOneOverTc[2] = 7.2391579785311e-02;
  sqrtAsti[2] = 5.8451221185793e+05;
  Bi[2] = 4.4006634563410e+00;
  Fomega[2] = 4.8508000000000e-01;

  // species 3: O2
  // Imported from NIST
  sqrtOneOverTc[3] = 8.0430717653241e-02;
  sqrtAsti[3] = 3.6981006484573e+04;
  Bi[3] = 6.9006941683238e-01;
  Fomega[3] = 5.1945301904908e-01;

  // species 4: O
  // Computed from Lennard-Jones
  sqrtOneOverTc[4] = 9.7460146948181e-02;
  sqrtAsti[4] = 4.2500156012386e+04;
  Bi[4] = 6.6930234851885e-01;
  Fomega[4] = 4.8508000000000e-01;

  // species 5: H2O
  // Imported from NIST
  sqrtOneOverTc[5] = 3.9311140369715e-02;
  sqrtAsti[5] = 1.3145716516138e+05;
  Bi[5] = 1.1727425465638e+00;
  Fomega[5] = 1.0013577274636e+00;

  // species 6: OH
  // Computed from Lennard-Jones
  sqrtOneOverTc[6] = 9.7460146948181e-02;
  sqrtAsti[6] = 3.9981183985545e+04;
  Bi[6] = 6.2963299076575e-01;
  Fomega[6] = 4.8508000000000e-01;

  // species 7: H2O2
  // Computed from Lennard-Jones
  sqrtOneOverTc[7] = 8.4114315417892e-02;
  sqrtAsti[7] = 3.2660380884830e+04;
  Bi[7] = 6.2594239211036e-01;
  Fomega[7] = 4.8508000000000e-01;

  // species 8: HO2
  // Computed from Lennard-Jones
  sqrtOneOverTc[8] = 8.4114315417892e-02;
  sqrtAsti[8] = 3.3657825710980e+04;
  Bi[8] = 6.4505861132042e-01;
  Fomega[8] = 4.8508000000000e-01;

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

  // species 11: CH4
  // Imported from NIST
  sqrtOneOverTc[11] = 7.2440948474968e-02;
  sqrtAsti[11] = 9.5215224135411e+04;
  Bi[11] = 1.8605238111914e+00;
  Fomega[11] = 5.0213035482700e-01;

  // species 12: CH3
  // Computed from Lennard-Jones
  sqrtOneOverTc[12] = 7.2642504557751e-02;
  sqrtAsti[12] = 9.8558148656101e+04;
  Bi[12] = 1.8791630452967e+00;
  Fomega[12] = 4.8508000000000e-01;

  // species 13: CH2
  // Computed from Lennard-Jones
  sqrtOneOverTc[13] = 7.2642504557751e-02;
  sqrtAsti[13] = 1.0564067619908e+05;
  Bi[13] = 2.0142023516102e+00;
  Fomega[13] = 4.8508000000000e-01;

  // species 14: CH2(S)
  // Computed from Lennard-Jones
  sqrtOneOverTc[14] = 7.2642504557751e-02;
  sqrtAsti[14] = 1.0564067619908e+05;
  Bi[14] = 2.0142023516102e+00;
  Fomega[14] = 4.8508000000000e-01;

  // species 15: C
  // Computed from Lennard-Jones
  sqrtOneOverTc[15] = 1.0316275924140e-01;
  sqrtAsti[15] = 7.0240119914876e+04;
  Bi[15] = 1.5377647194458e+00;
  Fomega[15] = 4.8508000000000e-01;

  // species 16: CH
  // Computed from Lennard-Jones
  sqrtOneOverTc[16] = 9.7460146948181e-02;
  sqrtAsti[16] = 5.2228281438065e+04;
  Bi[16] = 8.2250313188056e-01;
  Fomega[16] = 4.8508000000000e-01;

  // species 17: CH3OH
  // Imported from NIST
  sqrtOneOverTc[17] = 4.4166578333598e-02;
  sqrtAsti[17] = 9.6654647783180e+04;
  Bi[17] = 1.4233811698894e+00;
  Fomega[17] = 1.3133918400750e+00;

  // species 18: CH3O
  // Computed from Lennard-Jones
  sqrtOneOverTc[18] = 4.2687825036676e-02;
  sqrtAsti[18] = 7.7751566794340e+04;
  Bi[18] = 8.3360142526260e-01;
  Fomega[18] = 4.8508000000000e-01;

  // species 19: CH2OH
  // Computed from Lennard-Jones
  sqrtOneOverTc[19] = 4.2687825036676e-02;
  sqrtAsti[19] = 7.7751566794340e+04;
  Bi[19] = 8.3360142526260e-01;
  Fomega[19] = 4.8508000000000e-01;

  // species 20: CH2O
  // Computed from Lennard-Jones
  sqrtOneOverTc[20] = 3.9062261583604e-02;
  sqrtAsti[20] = 8.4274889632487e+04;
  Bi[20] = 7.9341968505345e-01;
  Fomega[20] = 4.8508000000000e-01;

  // species 21: HCO
  // Computed from Lennard-Jones
  sqrtOneOverTc[21] = 3.9062261583604e-02;
  sqrtAsti[21] = 8.7202351509582e+04;
  Bi[21] = 8.2098075206475e-01;
  Fomega[21] = 4.8508000000000e-01;

  // species 22: CHO+
  // Computed from Lennard-Jones
  sqrtOneOverTc[22] = 9.7460146948181e-02;
  sqrtAsti[22] = 2.3432795189290e+04;
  Bi[22] = 3.6902511247211e-01;
  Fomega[22] = 4.8508000000000e-01;

  // species 23: H3O+
  // Computed from Lennard-Jones
  sqrtOneOverTc[23] = 8.4588202634765e-02;
  sqrtAsti[23] = 5.0489484185304e+04;
  Bi[23] = 8.4602322126222e-01;
  Fomega[23] = 4.8508000000000e-01;

  // species 24: O2-
  // Computed from Lennard-Jones
  sqrtOneOverTc[24] = 7.4611492866627e-02;
  sqrtAsti[24] = 3.6986371266605e+04;
  Bi[24] = 5.9418204849386e-01;
  Fomega[24] = 4.8508000000000e-01;

  // species 25: E
  // Computed from Lennard-Jones
  sqrtOneOverTc[25] = 2.9899408206870e-02;
  sqrtAsti[25] = 7.7623333318521e+12;
  Bi[25] = 7.2051661156636e+10;
  Fomega[25] = 4.8508000000000e-01;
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
  static constexpr int n = 27;
  static constexpr int nnz = 543;
  // the dense block: the last dense_n unknowns of the order, from step
  // dense_start, whose rows hold every column of the block as their last
  // dense_n entries (0: no block)
  static constexpr int dense_start = 6;
  static constexpr int dense_n = 21;
  AMREX_GPU_HOST_DEVICE static const int* row_ptr() noexcept
  {
    static constexpr int a[28] = {
      0,   2,   27,  52,  77,  102, 127, 152, 176, 199, 224, 245, 266, 287,
      309, 331, 341, 366, 387, 408, 429, 450, 471, 479, 490, 500, 516, 543};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* col_idx() noexcept
  {
    static constexpr int a[543] = {
      0,  26, 15, 23, 24, 25, 16, 13, 14, 18, 1,  2,  3,  4,  5,  6,  7,  8,
      9,  10, 11, 12, 17, 19, 20, 21, 26, 15, 23, 24, 25, 16, 13, 14, 18, 1,
      2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 17, 19, 20, 21, 26, 0,  15,
      24, 25, 16, 13, 14, 18, 1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12,
      17, 19, 20, 21, 26, 22, 15, 23, 25, 16, 13, 14, 18, 1,  2,  3,  4,  5,
      6,  7,  8,  9,  10, 11, 12, 17, 19, 20, 21, 26, 22, 15, 23, 25, 16, 13,
      14, 18, 1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 17, 19, 20, 21,
      26, 0,  15, 23, 25, 16, 13, 14, 18, 1,  2,  3,  4,  5,  6,  7,  8,  9,
      10, 11, 12, 17, 19, 20, 21, 26, 0,  24, 25, 16, 13, 14, 18, 1,  2,  3,
      4,  5,  6,  7,  8,  9,  10, 11, 12, 17, 19, 20, 21, 26, 24, 25, 16, 13,
      14, 18, 1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 17, 19, 20, 21,
      26, 22, 15, 23, 25, 16, 13, 14, 18, 1,  2,  3,  4,  5,  6,  7,  8,  9,
      10, 11, 12, 17, 19, 20, 21, 26, 16, 13, 14, 18, 1,  2,  3,  4,  5,  6,
      7,  8,  9,  10, 11, 12, 17, 19, 20, 21, 26, 16, 13, 14, 18, 1,  2,  3,
      4,  5,  6,  7,  8,  9,  10, 11, 12, 17, 19, 20, 21, 26, 16, 13, 14, 18,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 17, 19, 20, 21, 26, 0,
      16, 13, 14, 18, 1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 17, 19,
      20, 21, 26, 0,  16, 13, 14, 18, 1,  2,  3,  4,  5,  6,  7,  8,  9,  10,
      11, 12, 17, 19, 20, 21, 26, 15, 16, 1,  2,  3,  4,  5,  6,  9,  26, 22,
      15, 23, 25, 16, 13, 14, 18, 1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11,
      12, 17, 19, 20, 21, 26, 16, 13, 14, 18, 1,  2,  3,  4,  5,  6,  7,  8,
      9,  10, 11, 12, 17, 19, 20, 21, 26, 16, 13, 14, 18, 1,  2,  3,  4,  5,
      6,  7,  8,  9,  10, 11, 12, 17, 19, 20, 21, 26, 16, 13, 14, 18, 1,  2,
      3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 17, 19, 20, 21, 26, 16, 13, 14,
      18, 1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 17, 19, 20, 21, 26,
      16, 13, 14, 18, 1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 17, 19,
      20, 21, 26, 22, 23, 25, 16, 4,  5,  9,  26, 22, 23, 25, 16, 1,  2,  4,
      5,  6,  9,  26, 0,  24, 25, 1,  2,  3,  5,  7,  8,  26, 22, 0,  23, 24,
      25, 16, 1,  2,  3,  4,  5,  6,  7,  8,  9,  26, 22, 0,  15, 23, 24, 25,
      16, 13, 14, 18, 1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 17, 19,
      20, 21, 26};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* diag() noexcept
  {
    static constexpr int a[27] = {0,   10,  36,  62,  88,  114, 140, 165, 189,
                                  215, 237, 259, 281, 289, 312, 331, 345, 382,
                                  390, 425, 447, 469, 471, 480, 491, 504, 542};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* order() noexcept
  {
    static constexpr int a[27] = {22, 0,  15, 23, 24, 25, 16, 13, 14,
                                  18, 1,  2,  3,  4,  5,  6,  7,  8,
                                  9,  10, 11, 12, 17, 19, 20, 21, 26};
    return a;
  }
  // the step of the order at which each unknown is eliminated: column k of a
  // row that holds every column is its order_pos[k]-th entry
  AMREX_GPU_HOST_DEVICE static const int* order_pos() noexcept
  {
    static constexpr int a[27] = {1,  10, 11, 12, 13, 14, 15, 16, 17,
                                  18, 19, 20, 21, 7,  8,  2,  6,  22,
                                  9,  23, 24, 25, 0,  3,  4,  5,  26};
    return a;
  }
  // the position of the entry each update through the pattern changes, in the
  // order of the factorization, which eliminates rows in place
  static constexpr int n_update = 396;
  AMREX_GPU_HOST_DEVICE static const unsigned short* update_pos() noexcept
  {
    static constexpr unsigned short a[396] = {
      480, 481, 482, 485, 486, 488, 489, 499, 502, 504, 505, 509, 510, 514, 515,
      515, 504, 505, 506, 507, 509, 510, 511, 514, 515, 504, 506, 507, 508, 510,
      512, 513, 515, 343, 344, 345, 352, 353, 357, 365, 345, 349, 350, 351, 352,
      353, 354, 357, 365, 344, 345, 349, 350, 352, 353, 354, 357, 365, 345, 349,
      350, 351, 352, 353, 354, 355, 356, 357, 365, 308, 330, 6,   10,  11,  12,
      13,  14,  15,  18,  26,  5,   6,   10,  11,  13,  14,  15,  18,  26,  5,
      10,  11,  12,  14,  16,  17,  26,  6,   10,  11,  12,  13,  14,  15,  16,
      17,  18,  26,  31,  35,  36,  37,  38,  39,  40,  43,  51,  30,  31,  35,
      36,  38,  39,  40,  43,  51,  30,  35,  36,  37,  39,  41,  42,  51,  31,
      35,  36,  37,  38,  39,  40,  41,  42,  43,  51,  76,  56,  60,  61,  62,
      63,  64,  65,  68,  76,  55,  60,  61,  62,  64,  66,  67,  76,  56,  60,
      61,  62,  63,  64,  65,  66,  67,  68,  76,  79,  80,  81,  88,  89,  93,
      101, 81,  85,  86,  87,  88,  89,  90,  93,  101, 80,  81,  85,  86,  88,
      89,  90,  93,  101, 81,  85,  86,  87,  88,  89,  90,  91,  92,  93,  101,
      104, 105, 106, 113, 114, 118, 126, 106, 110, 111, 112, 113, 114, 115, 118,
      126, 105, 106, 110, 111, 113, 114, 115, 118, 126, 106, 110, 111, 112, 113,
      114, 115, 116, 117, 118, 126, 151, 131, 135, 136, 137, 138, 139, 140, 143,
      151, 130, 131, 135, 136, 138, 139, 140, 143, 151, 131, 135, 136, 137, 138,
      139, 140, 141, 142, 143, 151, 175, 154, 159, 160, 161, 163, 165, 166, 175,
      155, 159, 160, 161, 162, 163, 164, 165, 166, 167, 175, 177, 182, 183, 184,
      186, 188, 189, 198, 178, 182, 183, 184, 185, 186, 187, 188, 189, 190, 198,
      201, 202, 203, 210, 211, 215, 223, 203, 207, 208, 209, 210, 211, 212, 215,
      223, 202, 203, 207, 208, 210, 211, 212, 215, 223, 203, 207, 208, 209, 210,
      211, 212, 213, 214, 215, 223, 519, 521, 522, 529, 530, 534, 542, 542, 522,
      526, 527, 528, 529, 530, 531, 534, 542, 521, 522, 526, 527, 529, 530, 531,
      534, 542, 521, 526, 527, 528, 530, 532, 533, 542, 522, 526, 527, 528, 529,
      530, 531, 532, 533, 534, 542};
    return a;
  }
  // J, as aJacobian_csr writes it (CSR), and the position in J of each entry of
  // the factors (-1: fill-in)
  static constexpr bool csr = true;
  static constexpr int njac = 608;
  // whether aJacobian is computed (with QSS, aJacobian_precond never is,
  // aJacobian only with -qsj; without either with -nj)
  static constexpr bool available = true;
  AMREX_GPU_HOST_DEVICE static const int* jac_entry() noexcept
  {
    static constexpr int a[543] = {
      0,   1,   15,  22,  23,  24,  16,  13,  14,  18,  2,   3,   4,   5,   6,
      7,   8,   9,   10,  -1,  11,  12,  17,  19,  20,  21,  25,  41,  49,  50,
      51,  42,  39,  40,  44,  27,  28,  29,  30,  31,  32,  33,  34,  35,  36,
      37,  38,  43,  45,  46,  47,  52,  53,  68,  77,  78,  69,  66,  67,  71,
      54,  55,  56,  57,  58,  59,  60,  61,  62,  63,  64,  65,  70,  72,  73,
      74,  79,  102, 95,  103, 105, 96,  93,  94,  98,  81,  82,  83,  84,  85,
      86,  87,  88,  89,  90,  91,  92,  97,  99,  100, 101, 106, 129, 122, 130,
      132, 123, 120, 121, 125, 108, 109, 110, 111, 112, 113, 114, 115, 116, 117,
      118, 119, 124, 126, 127, 128, 133, 134, 149, 157, 159, 150, 147, 148, 152,
      135, 136, 137, 138, 139, 140, 141, 142, 143, 144, 145, 146, 151, 153, 154,
      155, 160, 161, 185, 186, 177, 174, 175, 179, 162, 163, 164, 165, 166, 167,
      168, 169, 170, 171, 172, 173, 178, 180, 181, 182, 187, 212, 213, 204, 201,
      202, 206, 189, 190, 191, 192, 193, 194, 195, 196, 197, 198, 199, 200, 205,
      207, 208, 209, 214, 237, 230, 238, 240, 231, 228, 229, 233, 216, 217, 218,
      219, 220, 221, 222, 223, 224, 225, 226, 227, 232, 234, 235, 236, 241, 258,
      255, 256, 260, 243, 244, 245, 246, 247, 248, 249, 250, 251, 252, 253, 254,
      259, 261, 262, 263, 268, 285, 282, 283, 287, 270, 271, 272, 273, 274, 275,
      276, 277, 278, 279, 280, 281, 286, 288, 289, 290, 295, 312, 309, 310, 314,
      297, 298, 299, 300, 301, 302, 303, 304, 305, 306, 307, 308, 313, 315, 316,
      317, 322, 323, 339, 336, 337, 341, 324, 325, 326, 327, 328, 329, 330, 331,
      332, 333, 334, 335, 340, 342, 343, 344, 349, 350, 366, 363, 364, 368, 351,
      352, 353, 354, 355, 356, 357, 358, 359, 360, 361, 362, 367, 369, 370, 371,
      376, 384, 385, 377, 378, 379, 380, 381, 382, 383, 386, 401, 397, -1,  402,
      398, 395, 396, -1,  387, 388, 389, 390, 391, 392, -1,  -1,  393, 394, -1,
      -1,  -1,  -1,  399, 400, 403, 420, 417, 418, 422, 405, 406, 407, 408, 409,
      410, 411, 412, 413, 414, 415, 416, 421, 423, 424, 425, 430, 447, 444, 445,
      449, 432, 433, 434, 435, 436, 437, 438, 439, 440, 441, 442, 443, 448, 450,
      451, 452, 457, 474, 471, 472, 476, 459, 460, 461, 462, 463, 464, 465, 466,
      467, 468, 469, 470, 475, 477, 478, 479, 484, 501, 498, 499, 503, 486, 487,
      488, 489, 490, 491, 492, 493, 494, 495, 496, 497, 502, 504, 505, 506, 511,
      528, 525, 526, 530, 513, 514, 515, 516, 517, 518, 519, 520, 521, 522, 523,
      524, 529, 531, 532, 533, 538, 543, 544, 545, 542, 539, 540, 541, 546, 552,
      553, 554, -1,  547, 548, -1,  549, 550, 551, 555, 556, 563, 564, 557, 558,
      559, 560, 561, 562, 565, 576, 566, 577, 578, 579, 575, 567, 568, 569, 570,
      571, 572, 573, 574, -1,  580, 603, 581, 596, 604, 605, 606, 597, 594, 595,
      599, 582, 583, 584, 585, 586, 587, 588, 589, 590, 591, 592, 593, 598, 600,
      601, 602, 607};
    return a;
  }
  // whether jacobian_lu writes aJacobian straight in the pattern of the factors
  // (nnz values, 0 where only the factorization fills in); otherwise the
  // reactor gathers it from jacobian through jac_entry
  static constexpr bool direct = true;
  // whether, at constant volume (consP 0), J is the matrix of this pattern plus
  // a rank-1 rest u v^T, u from jacobian_lu (n values), v 1 in each species
  // column and 0 in T's (JacobianPattern in CEPTR's jacobian.py); at constant
  // pressure J is the pattern's
  static constexpr bool rank1 = true;
  // entry s at A[s * stride]: stride 1 for one cell's entries in a row, or the
  // number of cells when they are interleaved; with rank1 and consP 0, u[i *
  // stride] (n values; ignored otherwise)
  template <
    typename Stride = std::integral_constant<int, 1>,
    typename R = amrex::Real>
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void jacobian_lu(
    R* AMREX_RESTRICT A,
    [[maybe_unused]] R* AMREX_RESTRICT u,
    const R* AMREX_RESTRICT sc,
    const pele::physics::pack::identity_t<R> T,
    const int consP,
    const Stride stride = Stride{}) noexcept
  {
    aJacobian_impl<false, 2, JacobianLU>(A, sc, T, consP, stride, u);
  }
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void jacobian(
    amrex::Real* AMREX_RESTRICT J,
    amrex::Real* AMREX_RESTRICT sc,
    const amrex::Real T,
    const int consP) noexcept
  {
    aJacobian_csr(J, sc, T, consP);
  }
};

// the pattern of the LU factors of I - gamma aJacobian_precond
// (sparse_lu_factor, Source/Reactions/SparseLU.H): compressed sparse row (CSR,
// base 0), each row's columns in the order of elimination, the position of each
// diagonal, and the order of elimination
struct JacobianPrecondLU
{
  static constexpr int n = 27;
  static constexpr int nnz = 597;
  // the dense block: the last dense_n unknowns of the order, from step
  // dense_start, whose rows hold every column of the block as their last
  // dense_n entries (0: no block)
  static constexpr int dense_start = 5;
  static constexpr int dense_n = 22;
  AMREX_GPU_HOST_DEVICE static const int* row_ptr() noexcept
  {
    static constexpr int a[28] = {
      0,   2,   26,  53,  77,  104, 131, 158, 180, 207, 234, 249, 271, 298,
      322, 346, 356, 382, 404, 431, 453, 476, 503, 511, 522, 545, 570, 597};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* col_idx() noexcept
  {
    static constexpr int a[597] = {
      0,  26, 15, 23, 16, 19, 17, 11, 20, 1,  2,  3,  4,  5,  6,  7,  8,  9,
      12, 13, 14, 18, 21, 24, 25, 26, 15, 22, 23, 0,  10, 16, 19, 17, 11, 20,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14, 18, 21, 24, 25, 26, 15,
      0,  16, 19, 17, 11, 20, 1,  2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14,
      18, 21, 24, 25, 26, 15, 22, 23, 0,  10, 16, 19, 17, 11, 20, 1,  2,  3,
      4,  5,  6,  7,  8,  9,  12, 13, 14, 18, 21, 24, 25, 26, 15, 22, 23, 0,
      10, 16, 19, 17, 11, 20, 1,  2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14,
      18, 21, 24, 25, 26, 15, 22, 23, 0,  10, 16, 19, 17, 11, 20, 1,  2,  3,
      4,  5,  6,  7,  8,  9,  12, 13, 14, 18, 21, 24, 25, 26, 16, 19, 17, 11,
      20, 1,  2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14, 18, 21, 24, 25, 26,
      15, 22, 23, 0,  10, 16, 19, 17, 11, 20, 1,  2,  3,  4,  5,  6,  7,  8,
      9,  12, 13, 14, 18, 21, 24, 25, 26, 15, 22, 23, 0,  10, 16, 19, 17, 11,
      20, 1,  2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14, 18, 21, 24, 25, 26,
      10, 16, 20, 2,  3,  4,  6,  8,  9,  12, 13, 14, 18, 21, 26, 16, 19, 17,
      11, 20, 1,  2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14, 18, 21, 24, 25,
      26, 15, 22, 23, 0,  10, 16, 19, 17, 11, 20, 1,  2,  3,  4,  5,  6,  7,
      8,  9,  12, 13, 14, 18, 21, 24, 25, 26, 0,  10, 16, 19, 17, 11, 20, 1,
      2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14, 18, 21, 24, 25, 26, 0,  10,
      16, 19, 17, 11, 20, 1,  2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14, 18,
      21, 24, 25, 26, 15, 16, 1,  2,  3,  4,  5,  6,  9,  26, 15, 22, 23, 10,
      16, 19, 17, 11, 20, 1,  2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14, 18,
      21, 24, 25, 26, 16, 19, 17, 11, 20, 1,  2,  3,  4,  5,  6,  7,  8,  9,
      12, 13, 14, 18, 21, 24, 25, 26, 15, 22, 23, 0,  10, 16, 19, 17, 11, 20,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14, 18, 21, 24, 25, 26, 16,
      19, 17, 11, 20, 1,  2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14, 18, 21,
      24, 25, 26, 10, 16, 19, 17, 11, 20, 1,  2,  3,  4,  5,  6,  7,  8,  9,
      12, 13, 14, 18, 21, 24, 25, 26, 15, 22, 23, 0,  10, 16, 19, 17, 11, 20,
      1,  2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14, 18, 21, 24, 25, 26, 22,
      23, 16, 4,  5,  9,  25, 26, 22, 23, 16, 1,  2,  4,  5,  6,  9,  25, 26,
      0,  16, 19, 17, 11, 20, 1,  2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14,
      18, 21, 24, 25, 26, 22, 23, 0,  16, 19, 17, 11, 20, 1,  2,  3,  4,  5,
      6,  7,  8,  9,  12, 13, 14, 18, 21, 24, 25, 26, 15, 22, 23, 0,  10, 16,
      19, 17, 11, 20, 1,  2,  3,  4,  5,  6,  7,  8,  9,  12, 13, 14, 18, 21,
      24, 25, 26};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* diag() noexcept
  {
    static constexpr int a[27] = {0,   9,   37,  62,  90,  118, 146, 169, 197,
                                  225, 234, 252, 290, 315, 340, 346, 360, 384,
                                  426, 432, 458, 499, 503, 512, 542, 568, 596};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* order() noexcept
  {
    static constexpr int a[27] = {15, 22, 23, 0,  10, 16, 19, 17, 11,
                                  20, 1,  2,  3,  4,  5,  6,  7,  8,
                                  9,  12, 13, 14, 18, 21, 24, 25, 26};
    return a;
  }
  // the step of the order at which each unknown is eliminated: column k of a
  // row that holds every column is its order_pos[k]-th entry
  AMREX_GPU_HOST_DEVICE static const int* order_pos() noexcept
  {
    static constexpr int a[27] = {3,  10, 11, 12, 13, 14, 15, 16, 17,
                                  18, 4,  8,  19, 20, 21, 0,  5,  7,
                                  22, 6,  9,  23, 1,  2,  24, 25, 26};
    return a;
  }
  // the position of the entry each update through the pattern changes, in the
  // order of the factorization, which eliminates rows in place
  static constexpr int n_update = 536;
  AMREX_GPU_HOST_DEVICE static const unsigned short* update_pos() noexcept
  {
    static constexpr unsigned short a[536] = {
      512, 513, 516, 517, 519, 520, 521, 360, 365, 366, 367, 368, 369, 370, 373,
      381, 358, 360, 368, 369, 373, 380, 381, 360, 365, 366, 368, 369, 370, 373,
      380, 381, 360, 364, 366, 367, 368, 370, 372, 373, 374, 375, 376, 377, 378,
      381, 454, 458, 460, 461, 462, 464, 466, 467, 468, 469, 470, 471, 472, 475,
      4,   9,   10,  11,  12,  13,  14,  17,  25,  4,   9,   10,  12,  13,  14,
      17,  24,  25,  31,  36,  37,  38,  39,  40,  41,  44,  52,  28,  31,  39,
      40,  44,  51,  52,  31,  36,  37,  39,  40,  41,  44,  51,  52,  52,  31,
      35,  37,  38,  39,  41,  43,  44,  45,  46,  47,  48,  49,  52,  55,  60,
      61,  62,  63,  64,  65,  68,  76,  76,  82,  87,  88,  89,  90,  91,  92,
      95,  103, 79,  82,  90,  91,  95,  102, 103, 82,  87,  88,  90,  91,  92,
      95,  102, 103, 103, 82,  86,  88,  89,  90,  92,  94,  95,  96,  97,  98,
      99,  100, 103, 109, 114, 115, 116, 117, 118, 119, 122, 130, 106, 109, 117,
      118, 122, 129, 130, 109, 114, 115, 117, 118, 119, 122, 129, 130, 130, 109,
      113, 115, 116, 117, 119, 121, 122, 123, 124, 125, 126, 127, 130, 136, 141,
      142, 143, 144, 145, 146, 149, 157, 133, 136, 144, 145, 149, 156, 157, 136,
      141, 142, 144, 145, 146, 149, 156, 157, 157, 136, 140, 142, 143, 144, 146,
      148, 149, 150, 151, 152, 153, 154, 157, 185, 190, 191, 192, 193, 194, 195,
      198, 206, 182, 185, 193, 194, 198, 205, 206, 185, 190, 191, 193, 194, 195,
      198, 205, 206, 206, 185, 189, 191, 192, 193, 195, 197, 198, 199, 200, 201,
      202, 203, 206, 212, 217, 218, 219, 220, 221, 222, 225, 233, 209, 212, 220,
      221, 225, 232, 233, 212, 217, 218, 220, 221, 222, 225, 232, 233, 233, 212,
      216, 218, 219, 220, 222, 224, 225, 226, 227, 228, 229, 230, 233, 276, 281,
      282, 283, 284, 285, 286, 289, 297, 273, 276, 284, 285, 289, 296, 297, 276,
      281, 282, 284, 285, 286, 289, 296, 297, 297, 276, 280, 282, 283, 284, 286,
      288, 289, 290, 291, 292, 293, 294, 297, 321, 300, 304, 306, 307, 308, 310,
      312, 313, 314, 315, 316, 317, 318, 321, 345, 324, 328, 330, 331, 332, 334,
      336, 337, 338, 339, 340, 341, 342, 345, 409, 414, 415, 416, 417, 418, 419,
      422, 430, 406, 409, 417, 418, 422, 429, 430, 409, 414, 415, 417, 418, 419,
      422, 429, 430, 430, 409, 413, 415, 416, 417, 419, 421, 422, 423, 424, 425,
      426, 427, 430, 481, 486, 487, 488, 489, 490, 491, 494, 502, 478, 481, 489,
      490, 494, 501, 502, 481, 486, 487, 489, 490, 491, 494, 501, 502, 502, 481,
      485, 487, 488, 489, 491, 493, 494, 495, 496, 497, 498, 499, 502, 544, 546,
      548, 556, 557, 561, 568, 569, 548, 553, 554, 556, 557, 558, 561, 568, 569,
      569, 575, 580, 581, 582, 583, 584, 585, 588, 596, 572, 575, 583, 584, 588,
      595, 596, 575, 580, 581, 583, 584, 585, 588, 595, 596, 596, 575, 579, 581,
      582, 583, 585, 587, 588, 589, 590, 591, 592, 593, 596};
    return a;
  }
  // J, as aJacobian_precond_csr writes it (CSR), and the position in J of each
  // entry of the factors (-1: fill-in)
  static constexpr bool csr = true;
  static constexpr int njac = 530;
  // whether aJacobian_precond is computed (with QSS, aJacobian_precond never
  // is, aJacobian only with -qsj; without either with -nj)
  static constexpr bool available = true;
  AMREX_GPU_HOST_DEVICE static const int* jac_entry() noexcept
  {
    static constexpr int a[597] = {
      0,   1,   15,  22,  16,  19,  17,  11,  20,  2,   3,   4,   5,   6,   7,
      8,   9,   10,  12,  13,  14,  18,  21,  23,  24,  25,  41,  48,  49,  26,
      36,  42,  45,  43,  37,  46,  27,  28,  29,  30,  31,  32,  33,  34,  35,
      38,  39,  40,  44,  47,  50,  51,  52,  67,  53,  68,  71,  69,  63,  72,
      54,  55,  56,  57,  58,  59,  60,  61,  62,  64,  65,  66,  70,  73,  74,
      75,  76,  92,  99,  100, 77,  87,  93,  96,  94,  88,  97,  78,  79,  80,
      81,  82,  83,  84,  85,  86,  89,  90,  91,  95,  98,  101, 102, 103, 119,
      126, 127, 104, 114, 120, 123, 121, 115, 124, 105, 106, 107, 108, 109, 110,
      111, 112, 113, 116, 117, 118, 122, 125, 128, 129, 130, 146, 153, 154, 131,
      141, 147, 150, 148, 142, 151, 132, 133, 134, 135, 136, 137, 138, 139, 140,
      143, 144, 145, 149, 152, 155, 156, 157, -1,  171, 169, 167, 172, 158, 159,
      160, 161, 162, 163, 164, 165, 166, 168, -1,  -1,  170, 173, 174, 175, 176,
      192, 199, 200, 177, 187, 193, 196, 194, 188, 197, 178, 179, 180, 181, 182,
      183, 184, 185, 186, 189, 190, 191, 195, 198, 201, 202, 203, 219, 226, 227,
      204, 214, 220, 223, 221, 215, 224, 205, 206, 207, 208, 209, 210, 211, 212,
      213, 216, 217, 218, 222, 225, 228, 229, 230, 237, 241, 243, 231, 232, 233,
      234, 235, 236, 238, 239, 240, 242, 244, 245, -1,  261, 259, 255, 262, 246,
      247, 248, 249, 250, 251, 252, 253, 254, 256, 257, 258, 260, 263, -1,  -1,
      264, 280, 287, 288, 265, 275, 281, 284, 282, 276, 285, 266, 267, 268, 269,
      270, 271, 272, 273, 274, 277, 278, 279, 283, 286, 289, 290, 291, 292, 300,
      305, -1,  -1,  301, 306, 293, 294, 295, 296, 297, 298, -1,  -1,  299, 302,
      303, 304, -1,  307, -1,  -1,  308, 309, 317, 322, -1,  323, 318, 324, 310,
      311, 312, 313, 314, 315, -1,  -1,  316, 319, 320, 321, -1,  325, -1,  -1,
      326, 334, 335, 327, 328, 329, 330, 331, 332, 333, 336, 347, 351, -1,  344,
      348, -1,  -1,  -1,  349, 337, 338, 339, 340, 341, 342, -1,  -1,  343, -1,
      345, 346, -1,  350, -1,  352, 353, -1,  367, 365, 362, 368, 354, 355, 356,
      357, 358, 359, 360, 361, -1,  363, -1,  364, 366, 369, -1,  -1,  370, 386,
      393, 394, 371, 381, 387, 390, 388, 382, 391, 372, 373, 374, 375, 376, 377,
      378, 379, 380, 383, 384, 385, 389, 392, 395, 396, 397, -1,  409, 408, 406,
      410, 398, 399, 400, 401, 402, 403, 404, 405, -1,  407, -1,  -1,  -1,  411,
      -1,  -1,  412, 422, 427, 430, 428, 423, 431, 413, 414, 415, 416, 417, 418,
      419, 420, 421, 424, 425, 426, 429, 432, -1,  -1,  433, 449, 456, 457, 434,
      444, 450, 453, 451, 445, 454, 435, 436, 437, 438, 439, 440, 441, 442, 443,
      446, 447, 448, 452, 455, 458, 459, 460, 465, 466, 464, 461, 462, 463, 467,
      468, 474, 475, -1,  469, 470, -1,  471, 472, 473, 476, 477, 478, -1,  -1,
      -1,  -1,  -1,  479, 480, 481, -1,  482, -1,  483, 484, -1,  -1,  -1,  -1,
      -1,  -1,  485, 486, 487, 498, 499, 488, 497, -1,  -1,  -1,  -1,  489, 490,
      491, 492, 493, 494, 495, 496, -1,  -1,  -1,  -1,  -1,  -1,  500, 501, 502,
      518, 525, 526, 503, 513, 519, 522, 520, 514, 523, 504, 505, 506, 507, 508,
      509, 510, 511, 512, 515, 516, 517, 521, 524, 527, 528, 529};
    return a;
  }
  // whether jacobian_lu writes aJacobian_precond straight in the pattern of the
  // factors (nnz values, 0 where only the factorization fills in); otherwise
  // the reactor gathers it from jacobian through jac_entry
  static constexpr bool direct = true;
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
    R* AMREX_RESTRICT A,
    [[maybe_unused]] R* AMREX_RESTRICT u,
    const R* AMREX_RESTRICT sc,
    const pele::physics::pack::identity_t<R> T,
    const int consP,
    const Stride stride = Stride{}) noexcept
  {
    aJacobian_impl<true, 2, JacobianPrecondLU>(
      A, sc, T, consP, stride, static_cast<R*>(nullptr));
  }
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void jacobian(
    amrex::Real* AMREX_RESTRICT J,
    amrex::Real* AMREX_RESTRICT sc,
    const amrex::Real T,
    const int consP) noexcept
  {
    aJacobian_precond_csr(J, sc, T, consP);
  }
};

#endif

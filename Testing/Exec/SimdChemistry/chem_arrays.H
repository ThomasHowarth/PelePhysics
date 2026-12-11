// The data-driven (loop) form of productionRate: the same quantities and units
// as CEPTR's generated productionRate (mol/m^3, mol/m^3/s), from the tables of
// mechanism_arrays.H. Prototype.
#pragma once
#include <cmath>

#ifdef __CUDACC__
#define PELE_TABLE __constant__ const
#define PELE_HD __host__ __device__
#else
#define PELE_TABLE static constexpr
#define PELE_HD
#endif
#ifndef PELE_UNROLL
#define PELE_UNROLL
#endif
#define PELE_PRAGMA(x) _Pragma(#x)

#include "mechanism_arrays.H"

namespace pele_arrays {

PELE_HD inline void
productionRate(double* wdot, const double* sc_in, const double T)
{
  const double invT = 1.0 / T;
  const double logT = log(T);
  const double T2 = T * T, T3 = T2 * T, T4 = T3 * T;
  const double refC = 101325.0 / 8.31446261815324 * invT;
  // A padding index (PELE_NS) reads a concentration of 1 and an exp(g/RT) of 1
  double sc[PELE_NS + 1], eg[PELE_NS + 1], inv_eg[PELE_NS + 1];
  double mixture = 0.0;
  PELE_UNROLL
  for (int k = 0; k < PELE_NS; ++k) {
    sc[k] = sc_in[k];
    mixture += sc[k];
  }
  sc[PELE_NS] = 1.0;
  PELE_UNROLL
  for (int k = 0; k < PELE_NS; ++k) {
    const double* c = (T < pele_tmid[k]) ? &pele_nasa_lo[7 * k] : &pele_nasa_hi[7 * k];
    const double g = c[5] * invT + (c[0] - c[6]) - c[0] * logT - 0.5 * c[1] * T -
           c[2] / 6.0 * T2 - c[3] / 12.0 * T3 - c[4] / 20.0 * T4;
    eg[k] = exp(g);
    inv_eg[k] = 1.0 / eg[k];
  }
  eg[PELE_NS] = inv_eg[PELE_NS] = 1.0;
  double kf[PELE_NR];
  PELE_UNROLL
  for (int j = 0; j < PELE_NR; ++j) {
    kf[j] = pele_A[j] * exp(pele_b[j] * logT - pele_E[j] * invT);
  }
  int nfo = 0;
  PELE_UNROLL
  for (int t = 0; t < PELE_NTB; ++t) {
    double M = mixture;
    for (int k = 0; k < PELE_NS; ++k) {
      M += pele_eff[t * PELE_NS + k] * sc[k];
    }
    const int j = pele_tb_rxn[t];
    if (pele_tb_kind[t] == 1) {
      kf[j] *= M;
    } else {
      const double* p = &pele_falloff[9 * nfo++];
      const double redP = M * p[0] * exp(p[1] * logT - p[2] * invT) / kf[j];
      double F = redP / (1.0 + redP);
      if (p[8] != 0.0) {
        const double logPred = log10(redP);
        const double logFcent = log10(
          (1.0 - p[3]) * exp(-T / p[4]) + p[3] * exp(-T / p[5]) +
          (p[7] != 0.0 ? exp(-p[6] * invT) : 0.0));
        const double troe_c = -0.4 - 0.67 * logFcent;
        const double troe_n = 0.75 - 1.27 * logFcent;
        const double troe = (troe_c + logPred) / (troe_n - 0.14 * (troe_c + logPred));
        F *= exp(M_LN10 * logFcent / (1.0 + troe * troe));
      }
      kf[j] *= F;
    }
  }
  // The padding index accumulates into w[PELE_NS], which is dropped
  double w[PELE_NS + 1];
  PELE_UNROLL
  for (int k = 0; k <= PELE_NS; ++k) {
    w[k] = 0.0;
  }
  const double refC_pow[3] = {1.0 / refC, 1.0, refC};  // refC^-dn, dn = 1, 0, -1
  PELE_UNROLL
  for (int j = 0; j < PELE_NR; ++j) {
    const int* r = &pele_reac[PELE_NREAC * j];
    const int* p = &pele_prod[PELE_NPROD * j];
    const double qf = kf[j] * sc[r[0]] * sc[r[1]];
    const double kr = kf[j] * eg[p[0]] * eg[p[1]] * eg[p[2]] * inv_eg[r[0]] * inv_eg[r[1]] *
                      refC_pow[1 - pele_dn[j]];
    const double q = qf - kr * sc[p[0]] * sc[p[1]] * sc[p[2]];
    w[r[0]] -= q;
    w[r[1]] -= q;
    w[p[0]] += q;
    w[p[1]] += q;
    w[p[2]] += q;
  }
  PELE_UNROLL
  for (int k = 0; k < PELE_NS; ++k) {
    wdot[k] = w[k];
  }
}

} // namespace pele_arrays

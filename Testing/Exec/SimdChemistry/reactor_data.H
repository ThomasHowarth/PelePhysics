// States and scalar references for the reactor chemistry benchmarks: the
// generated functions, called as fKernelSpec (e-reactor, Fuego EOS) and
// RTY2JAC call them. SoA arrays of n cells.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

#include "mechanism.H"

constexpr int NS = NUM_SPECIES;
constexpr int NJ = (NS + 1) * (NS + 1);

struct States
{
  int n;
  std::vector<double> rhoY, T, Tguess, rhoe, rhoesrc, rYs, rho, Y;

  explicit States(int n_) : n(n_)
  {
    std::mt19937 rng(1);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    rhoY.resize(size_t(n) * NS);
    rYs.assign(size_t(n) * NS, 0.0);
    Y.resize(size_t(n) * NS);
    T.resize(n), Tguess.resize(n), rhoe.resize(n), rhoesrc.resize(n), rho.resize(n);
    for (int i = 0; i < n; ++i) {
      double y[NS], sum = 0.0;
      for (int k = 0; k < NS; ++k) sum += (y[k] = std::pow(10.0, -8.0 * u(rng)));
      double wmix_inv = 0.0;
      for (int k = 0; k < NS; ++k) {
        y[k] /= sum;
        wmix_inv += y[k] * imw(k);
      }
      T[i] = 400.0 + 2200.0 * u(rng);
      rho[i] = 1.01325e6 / (8.31446261815324e7 * T[i] * wmix_inv);  // 1 atm
      double e;
      CKUBMS(T[i], y, e);
      rhoe[i] = rho[i] * e;
      rhoesrc[i] = 0.0;
      Tguess[i] = T[i] + 100.0 * (u(rng) - 0.5);  // the previous step's T
      for (int k = 0; k < NS; ++k) {
        Y[size_t(k) * n + i] = y[k];
        rhoY[size_t(k) * n + i] = rho[i] * y[k];
      }
    }
  }
};

// fKernelSpec, e-reactor, for one cell
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
reference_rhs(int i, int n, const double* rhoY, const double* Tg, const double* rhoe,
              const double* rhoesrc_ext, const double* rYs, double* ydot, double* Tdot)
{
  double rho = 0.0, y[NS];
  for (int k = 0; k < NS; ++k) rho += rhoY[k * n + i];
  const double rho_inv = 1.0 / rho;
  for (int k = 0; k < NS; ++k) y[k] = rhoY[k * n + i] * rho_inv;
  double T = Tg[i];
  int ierr = 0;
  GET_T_GIVEN_EY(rhoe[i] * rho_inv, y, T, ierr);
  double ei[NS], cv, c[NS], wdot[NS];
  CKUMS(T, ei);
  CKCVBS(T, y, cv);
  CKYTCR(rho, T, y, c);
  CKWC(T, c, wdot);
  double rhoesrc = rhoesrc_ext[i];
  for (int k = 0; k < NS; ++k) {
    const double cdot = wdot[k] * mw(k) + rYs[k * n + i];
    ydot[k * n + i] = cdot;
    rhoesrc -= cdot * ei[k];
  }
  Tdot[i] = rhoesrc * (rho_inv / cv);
}

// RTY2JAC for one cell; J in SoA
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
reference_jac(int i, int n, const double* rho, const double* T, const double* Y,
              double* J, int consP)
{
  double y[NS], c[NS], j[NJ];
  for (int k = 0; k < NS; ++k) y[k] = Y[k * n + i];
  CKYTCR(rho[i], T[i], y, c);
  DWDOT(j, c, &T[i], &consP);
  for (int e = 0; e < NJ; ++e) J[size_t(e) * n + i] = j[e];
}

// Largest difference relative to each output's largest magnitude over the cells
inline double
max_diff(const std::vector<double>& ref, const std::vector<double>& out, int n)
{
  double worst = 0.0;
  for (size_t s = 0; s < ref.size() / n; ++s) {
    double scale = 0.0;
    for (int i = 0; i < n; ++i) scale = std::max(scale, std::abs(ref[s * n + i]));
    if (scale == 0.0) continue;
    for (int i = 0; i < n; ++i)
      worst = std::max(worst, std::abs(out[s * n + i] - ref[s * n + i]) / scale);
  }
  return worst;
}

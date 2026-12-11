// The reactor's per-cell chemistry (the e-reactor right-hand side of
// fKernelSpec, and the Jacobian of RTY2JAC) as templates over the value
// type, on the templates of mechanism_amrex.H, with AMReX's SIMD support:
// ParallelForSIMD gives the kernels packs of cells on the CPU, ParallelFor
// one cell per GPU thread. CGS units, as Fuego's EOS. Prototype.
#pragma once
#include <type_traits>

#include <AMReX_GpuLaunchFunctsSIMD.H>
#include <AMReX_SIMD.H>

#include "mechanism_amrex.H"

// NASA-7 tables (make_arrays.py), for the mixture-polynomial T solve
#ifndef PELE_TABLE
#ifdef __CUDACC__
#define PELE_TABLE __constant__ const
#else
#define PELE_TABLE static constexpr
#endif
#endif
#include "mechanism_arrays.H"

namespace pele_simd {

constexpr double R_CGS = 8.31446261815324e+07; // erg/mol/K

// CKYTCR: mol/cm^3 from rho (g/cm^3) and mass fractions
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
ytcr(const R& rho, const R* y, R* c)
{
  for (int k = 0; k < NUM_SPECIES; ++k) {
    c[k] = rho * y[k] * imw(k);
  }
}

// CKUBMS and CKCVBS: mixture energy (erg/g) and cv (erg/g/K)
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE R
ubms(const R& T, const R* y)
{
  R e_RT[NUM_SPECIES];
  speciesInternalEnergy<R>(e_RT, T);
  R sum = 0.0;
  for (int k = 0; k < NUM_SPECIES; ++k) {
    sum += y[k] * e_RT[k] * imw(k);
  }
  return sum * (R_CGS * T);
}

template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE R
cvbs(const R& T, const R* y)
{
  R cv[NUM_SPECIES];
  cv_R<R>(cv, T);
  R sum = 0.0;
  for (int k = 0; k < NUM_SPECIES; ++k) {
    sum += y[k] * cv[k] * imw(k);
  }
  return sum * R_CGS;
}

// GET_T_GIVEN_EY per lane: a lane stops (keeps its T) when it converges, as
// the scalar loop breaks; the pack iterates until every lane has converged
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE R
t_given_ey(const R& e, const R* y, const R& t_guess, int& iters)
{
  const int maxiter = 200;
  const double tol = 1.e-6, tmin = 300.0, tmax = 3000.0;
  const R emin = ubms(R(tmin), y), emax = ubms(R(tmax), y);
  const auto below = e < emin, above = e > emax;
  // Linear extrapolation outside the thermo range
  const R t_lo = tmin - (emin - e) / cvbs(R(tmin), y);
  const R t_hi = tmax - (emax - e) / cvbs(R(tmax), y);
  const auto out = t_guess < tmin || t_guess > tmax;
  R t1 = sel(out, tmin + (tmax - tmin) / (emax - emin) * (e - emin), t_guess);
  auto done = below || above;
  iters = 0;
  for (int i = 0; i < maxiter && !all_true(done); ++i, ++iters) {
    R dt = (e - ubms(t1, y)) / cvbs(t1, y);
    done = done || vabs(dt) < tol;  // |dt| > 100 is clipped, not converged
    dt = sel(dt > 100.0, R(100.0), sel(dt < -100.0, R(-100.0), dt));
    t1 = sel(done, t1, t1 + dt);
  }
  return sel(below, t_lo, sel(above, t_hi, t1));
}

// The same T solve on the mixture's own NASA polynomials: over each range,
// e(T) = R (b0 + b1 T + b2 T^2 + ... + b5 T^5), with b the mass-weighted sums
// of the species' coefficients, built once per cell (O(NS)), so that each
// iteration costs O(1) instead of two O(NS) passes. One midpoint, species
// 0's, for all species but those with one range (checked by the caller). cv = de/dT, exactly.
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
mixture_e_poly(const R* y, R* lo, R* hi)
{
  for (int j = 0; j < 6; ++j) {
    lo[j] = 0.0;
    hi[j] = 0.0;
  }
  for (int k = 0; k < NUM_SPECIES; ++k) {
    const R w = y[k] * imw(k);
    const double* a = &pele_nasa_lo[7 * k];
    const double* b = &pele_nasa_hi[7 * k];
    // e/R: a5 + (a0 - 1) T + a1/2 T^2 + a2/3 T^3 + a3/4 T^4 + a4/5 T^5
    lo[0] += w * a[5], hi[0] += w * b[5];
    lo[1] += w * (a[0] - 1.0), hi[1] += w * (b[0] - 1.0);
    lo[2] += w * (a[1] / 2.0), hi[2] += w * (b[1] / 2.0);
    lo[3] += w * (a[2] / 3.0), hi[3] += w * (b[2] / 3.0);
    lo[4] += w * (a[3] / 4.0), hi[4] += w * (b[3] / 4.0);
    lo[5] += w * (a[4] / 5.0), hi[5] += w * (b[4] / 5.0);
  }
}

// e (erg/g) and cv (erg/g/K) at T from the mixture coefficients
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
mixture_e_cv(const R& T, const R* lo, const R* hi, R& e, R& cv)
{
  const auto low = T < pele_tmid[0];
  R c[6];
  for (int j = 0; j < 6; ++j) {
    c[j] = sel(low, lo[j], hi[j]);
  }
  e = R_CGS * (c[0] + T * (c[1] + T * (c[2] + T * (c[3] + T * (c[4] + T * c[5])))));
  cv = R_CGS * (c[1] + T * (2.0 * c[2] + T * (3.0 * c[3] + T * (4.0 * c[4] + T * (5.0 * c[5])))));
}

template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE R
t_given_ey_poly(const R& e, const R* y, const R& t_guess, int& iters)
{
  const int maxiter = 200;
  const double tol = 1.e-6, tmin = 300.0, tmax = 3000.0;
  R lo[6], hi[6], emin, emax, cvmin, cvmax;
  mixture_e_poly(y, lo, hi);
  mixture_e_cv(R(tmin), lo, hi, emin, cvmin);
  mixture_e_cv(R(tmax), lo, hi, emax, cvmax);
  const auto below = e < emin, above = e > emax;
  const R t_lo = tmin - (emin - e) / cvmin;
  const R t_hi = tmax - (emax - e) / cvmax;
  const auto out = t_guess < tmin || t_guess > tmax;
  R t1 = sel(out, tmin + (tmax - tmin) / (emax - emin) * (e - emin), t_guess);
  auto done = below || above;
  iters = 0;
  for (int i = 0; i < maxiter && !all_true(done); ++i, ++iters) {
    R e1, cv;
    mixture_e_cv(t1, lo, hi, e1, cv);
    R dt = (e - e1) / cv;
    done = done || vabs(dt) < tol;
    dt = sel(dt > 100.0, R(100.0), sel(dt < -100.0, R(-100.0), dt));
    t1 = sel(done, t1, t1 + dt);
  }
  return sel(below, t_lo, sel(above, t_hi, t1));
}

// fKernelSpec for the e-reactor: rhoY and T (the guess) in, d(rhoY)/dt and
// dT/dt out
template <bool Poly, typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
rhs_e(
  const R* rhoY, const R& T_guess, const R& rhoe, const R& rhoesrc_ext,
  const R* rYs, R* ydot, R& Tdot, int& iters)
{
  R rho = 0.0;
  for (int k = 0; k < NUM_SPECIES; ++k) {
    rho += rhoY[k];
  }
  const R rho_inv = 1.0 / rho;
  R y[NUM_SPECIES];
  for (int k = 0; k < NUM_SPECIES; ++k) {
    y[k] = rhoY[k] * rho_inv;
  }
  R T;
  if constexpr (Poly) {
    T = t_given_ey_poly(rhoe * rho_inv, y, T_guess, iters);
  } else {
    T = t_given_ey(rhoe * rho_inv, y, T_guess, iters);
  }
  R ei[NUM_SPECIES];
  speciesInternalEnergy<R>(ei, T);
  for (int k = 0; k < NUM_SPECIES; ++k) {
    ei[k] *= (R_CGS * T) * imw(k);
  }
  const R cv = cvbs(T, y);
  // RTY2WDOT: CKYTCR, CKWC (productionRate in SI), times mw
  R c[NUM_SPECIES], wdot[NUM_SPECIES];
  ytcr(rho, y, c);
  for (int k = 0; k < NUM_SPECIES; ++k) {
    c[k] *= 1e6;
  }
  productionRate<R>(wdot, c, T);
  R rhoesrc = rhoesrc_ext;
  for (int k = 0; k < NUM_SPECIES; ++k) {
    const R cdot = wdot[k] * 1.0e-6 * mw(k) + rYs[k];
    ydot[k] = cdot;
    rhoesrc -= cdot * ei[k];
  }
  Tdot = rhoesrc * (rho_inv / cv);
}

// RTY2JAC: CKYTCR then DWDOT
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
jac(const R& rho, const R& T, const R* y, R* J, int consP)
{
  R c[NUM_SPECIES];
  ytcr(rho, y, c);
  for (int k = 0; k < NUM_SPECIES; ++k) {
    c[k] *= 1.e6;
  }
  aJacobian<R>(J, c, T, consP);
  for (int k = 0; k < NUM_SPECIES; k++) {
    J[NUM_SPECIES * (NUM_SPECIES + 1) + k] *= 1.e-6;
    J[k * (NUM_SPECIES + 1) + NUM_SPECIES] *= 1.e6;
  }
}

// Store a value or a pack to an SoA array at a cell or SIMD index
template <typename R, typename I>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
store(const R& v, amrex::Real* p, I i)
{
  if constexpr (std::is_integral_v<I>) {
    p[i] = v;
  } else if constexpr (std::is_same_v<R, amrex::Real>) {
    p[i.index] = v;
  } else {
#ifdef AMREX_USE_SIMD
    v.copy_to(p + i.index, amrex::simd::stdx::element_aligned);
#endif
  }
}

template <typename I>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE int
first_cell(I i)
{
  if constexpr (std::is_integral_v<I>) {
    return i;
  } else {
    return i.index;
  }
}

} // namespace pele_simd

// SoA arrays of n cells. iters: the Newton iterations of each call (per pack)
template <int W = amrex::simd::native_simd_size_real, bool Poly = false>
struct RhsKernel : amrex::simd::Vectorized<W>
{
  int n;
  const amrex::Real *rhoY, *T, *rhoe, *rhoesrc, *rYs;
  amrex::Real *ydot, *Tdot;
  int* iters;

  template <typename I>
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void operator()(I i) const
  {
    using amrex::simd::load_1d;
    using R = std::decay_t<decltype(load_1d(T, i))>;
    R ry[NUM_SPECIES], r_s[NUM_SPECIES], yd[NUM_SPECIES], td;
    for (int k = 0; k < NUM_SPECIES; ++k) {
      ry[k] = load_1d(rhoY + k * n, i);
      r_s[k] = load_1d(rYs + k * n, i);
    }
    int it = 0;
    pele_simd::rhs_e<Poly, R>(
      ry, load_1d(T, i), load_1d(rhoe, i), load_1d(rhoesrc, i), r_s, yd, td, it);
    for (int k = 0; k < NUM_SPECIES; ++k) {
      pele_simd::store(yd[k], ydot + k * n, i);
    }
    pele_simd::store(td, Tdot, i);
    iters[pele_simd::first_cell(i)] = it;
  }
};

// J: (NUM_SPECIES+1)^2 SoA arrays of n cells
template <int W = amrex::simd::native_simd_size_real>
struct JacKernel : amrex::simd::Vectorized<W>
{
  int n;
  const amrex::Real *rho, *T, *Y;
  amrex::Real* J;
  int consP;

  template <typename I>
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void operator()(I i) const
  {
    using amrex::simd::load_1d;
    using R = std::decay_t<decltype(load_1d(T, i))>;
    constexpr int NJ = (NUM_SPECIES + 1) * (NUM_SPECIES + 1);
    R y[NUM_SPECIES], j[NJ];
    for (int k = 0; k < NUM_SPECIES; ++k) {
      y[k] = load_1d(Y + k * n, i);
    }
    pele_simd::jac<R>(load_1d(rho, i), load_1d(T, i), y, j, consP);
    for (int e = 0; e < NJ; ++e) {
      pele_simd::store(j[e], J + size_t(e) * n, i);
    }
  }
};

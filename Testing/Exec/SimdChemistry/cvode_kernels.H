// The e-reactor right-hand side (fKernelSpec) and the analytic Jacobian
// (RTY2JAC) as templates over the value type, on mechanism_simd.H
// (std::experimental::simd, simd_math.H): the same functions as
// chem_kernels.H without AMReX's SIMD support, for the CVODE benchmark.
#pragma once
#include "mechanism_simd.H"

namespace pele_simd {

AMREX_FORCE_INLINE double
vabs(double x)
{
  return std::fabs(x);
}
AMREX_FORCE_INLINE bool
all_true(bool m)
{
  return m;
}
template <typename V>
  requires stdx::is_simd_v<V>
AMREX_FORCE_INLINE V
vabs(const V& x)
{
  return stdx::abs(x);
}
template <typename M>
  requires stdx::is_simd_mask_v<M>
AMREX_FORCE_INLINE bool
all_true(const M& m)
{
  return stdx::all_of(m);
}

constexpr double R_CGS = 8.31446261815324e+07; // erg/mol/K

template <typename R>
AMREX_FORCE_INLINE void
ytcr(const R& rho, const R* y, R* c)
{
  for (int k = 0; k < NUM_SPECIES; ++k)
    c[k] = rho * y[k] * imw(k);
}

template <typename R>
AMREX_FORCE_INLINE R
ubms(const R& T, const R* y)
{
  R e_RT[NUM_SPECIES];
  speciesInternalEnergy<R>(e_RT, T);
  R sum = 0.0;
  for (int k = 0; k < NUM_SPECIES; ++k)
    sum += y[k] * e_RT[k] * imw(k);
  return sum * (R_CGS * T);
}

template <typename R>
AMREX_FORCE_INLINE R
cvbs(const R& T, const R* y)
{
  R cv[NUM_SPECIES];
  cv_R<R>(cv, T);
  R sum = 0.0;
  for (int k = 0; k < NUM_SPECIES; ++k)
    sum += y[k] * cv[k] * imw(k);
  return sum * R_CGS;
}

// GET_T_GIVEN_EY per lane: a converged lane keeps its T; the pack iterates
// until every lane has converged
template <typename R>
AMREX_FORCE_INLINE R
t_given_ey(const R& e, const R* y, const R& t_guess)
{
  const int maxiter = 200;
  const double tol = 1.e-6, tmin = 300.0, tmax = 3000.0;
  const R emin = ubms(R(tmin), y), emax = ubms(R(tmax), y);
  const auto below = e<emin, above = e> emax;
  const R t_lo = tmin - (emin - e) / cvbs(R(tmin), y);
  const R t_hi = tmax - (emax - e) / cvbs(R(tmax), y);
  const auto out = t_guess < tmin || t_guess > tmax;
  R t1 = sel(out, tmin + (tmax - tmin) / (emax - emin) * (e - emin), t_guess);
  auto done = below || above;
  for (int i = 0; i < maxiter && !all_true(done); ++i) {
    R dt = (e - ubms(t1, y)) / cvbs(t1, y);
    done = done || vabs(dt) < tol;
    dt = sel(dt > 100.0, R(100.0), sel(dt < -100.0, R(-100.0), dt));
    t1 = sel(done, t1, t1 + dt);
  }
  return sel(below, t_lo, sel(above, t_hi, t1));
}

// fKernelSpec, e-reactor, no external sources
template <typename R>
AMREX_FORCE_INLINE void
rhs_e(const R* rhoY, const R& T_guess, const R& rhoe, R* ydot, R& Tdot)
{
  R rho = 0.0;
  for (int k = 0; k < NUM_SPECIES; ++k)
    rho += rhoY[k];
  const R rho_inv = 1.0 / rho;
  R y[NUM_SPECIES];
  for (int k = 0; k < NUM_SPECIES; ++k)
    y[k] = rhoY[k] * rho_inv;
  const R T = t_given_ey(rhoe * rho_inv, y, T_guess);
  R ei[NUM_SPECIES];
  speciesInternalEnergy<R>(ei, T);
  for (int k = 0; k < NUM_SPECIES; ++k)
    ei[k] *= (R_CGS * T) * imw(k);
  const R cv = cvbs(T, y);
  R c[NUM_SPECIES], wdot[NUM_SPECIES];
  ytcr(rho, y, c);
  for (int k = 0; k < NUM_SPECIES; ++k)
    c[k] *= 1e6;
  productionRate<R>(wdot, c, T);
  R rhoesrc = 0.0;
  for (int k = 0; k < NUM_SPECIES; ++k) {
    ydot[k] = wdot[k] * 1.0e-6 * mw(k);
    rhoesrc -= ydot[k] * ei[k];
  }
  Tdot = rhoesrc * (rho_inv / cv);
}

// RTY2JAC: CKYTCR then DWDOT
template <typename R>
AMREX_FORCE_INLINE void
jac(const R& rho, const R& T, const R* y, R* J, int consP)
{
  R c[NUM_SPECIES];
  ytcr(rho, y, c);
  for (int k = 0; k < NUM_SPECIES; ++k)
    c[k] *= 1.e6;
  aJacobian<R>(J, c, T, consP);
  for (int k = 0; k < NUM_SPECIES; k++) {
    J[NUM_SPECIES * (NUM_SPECIES + 1) + k] *= 1.e-6;
    J[k * (NUM_SPECIES + 1) + NUM_SPECIES] *= 1.e6;
  }
}

} // namespace pele_simd

#ifndef REACTORBDF_H
#define REACTORBDF_H

#include "ReactorBase.H"

// BDF time-stepping schemes. The values are ode.bdf_scheme's and the rows
// of BDFParams' tables.
enum class BDFScheme : int { BDF1 = 0, TRPZ = 1, BDF2 = 2, BDF3 = 3 };

inline constexpr int NBDFSCHEMES = static_cast<int>(BDFScheme::BDF3) + 1;
inline constexpr int NBDFSTENCIL = 4;

// GMRES preconditioners. The values are ode.bdf_gmres_precond's.
enum class BDFPrecond : int { None = 0, GaussJacobi = 1, SGS = 2 };

// A scheme's row in BDFParams' tables (the clamp is for the analyzer)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE constexpr int
bdf_row(BDFScheme scheme) noexcept
{
  return amrex::Clamp(static_cast<int>(scheme), 0, NBDFSCHEMES - 1);
}

// The scheme step `step` uses: BDF2 starts with one trapezoidal step and
// BDF3 with two, for the history they need
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE constexpr BDFScheme
bdf_scheme_at_step(BDFScheme scheme, int step) noexcept
{
  const int nstart = (scheme == BDFScheme::BDF3)   ? 2
                     : (scheme == BDFScheme::BDF2) ? 1
                                                   : 0;
  return (step < nstart) ? BDFScheme::TRPZ : scheme;
}
static_assert(bdf_scheme_at_step(BDFScheme::BDF1, 0) == BDFScheme::BDF1);
static_assert(bdf_scheme_at_step(BDFScheme::BDF2, 0) == BDFScheme::TRPZ);
static_assert(bdf_scheme_at_step(BDFScheme::BDF2, 1) == BDFScheme::BDF2);
static_assert(bdf_scheme_at_step(BDFScheme::BDF3, 1) == BDFScheme::TRPZ);
static_assert(bdf_scheme_at_step(BDFScheme::BDF3, 2) == BDFScheme::BDF3);

// BDF stencil coefficients, a row per scheme
struct BDFParams
{
  // BDF1, TRPZ, BDF2, BDF3 (exact fractions: truncated values make the
  // schemes inconsistent, so the error stops falling with dt)

  // mass matrix multipliers
  const amrex::Real TCOEFFMAT[NBDFSCHEMES][NBDFSTENCIL] = {
    {1.0, -1.0, 0.0, 0.0},
    {1.0, -1.0, 0.0, 0.0},
    {1.0, amrex::Real(-4.0 / 3.0), amrex::Real(1.0 / 3.0), 0.0},
    {1.0, amrex::Real(-18.0 / 11.0), amrex::Real(9.0 / 11.0),
     amrex::Real(-2.0 / 11.0)}};

  // forcing multipliers
  const amrex::Real FCOEFFMAT[NBDFSCHEMES][NBDFSTENCIL] = {
    {1.0, 0.0, 0.0, 0.0},
    {0.5, 0.5, 0.0, 0.0},
    {amrex::Real(2.0 / 3.0), 0.0, 0.0, 0.0},
    {amrex::Real(6.0 / 11.0), 0.0, 0.0, 0.0}};
};

namespace pele::physics::reactions {

class ReactorBDF : public ReactorBase::Register<ReactorBDF>
{
public:
  static std::string identifier() { return "ReactorBDF"; }

  using Ordering = utils::YCOrder;

  int init(int reactor_type, int ncells) override;

  void close() override {}

  void print_final_stats(void* /*mem*/) override {}

  int react(
    const amrex::Box& box,
    amrex::Array4<amrex::Real> const& rY_in,
    amrex::Array4<amrex::Real> const& rYsrc_in,
    amrex::Array4<amrex::Real> const& T_in,
    amrex::Array4<amrex::Real> const& rEner_in,
    amrex::Array4<amrex::Real> const& rEner_src_in,
    amrex::Array4<amrex::Real> const& FC_in,
    amrex::Array4<int> const& mask,
    amrex::Real& dt_react,
    amrex::Real& time
#ifdef AMREX_USE_GPU
    ,
    amrex::gpuStream_t stream
#endif
    ) override;

  int react(
    amrex::Real* rY_in,
    amrex::Real* rYsrc_in,
    amrex::Real* rX_in,
    amrex::Real* rX_src_in,
    amrex::Real& dt_react,
    amrex::Real& time,
    int ncells
#ifdef AMREX_USE_GPU
    ,
    amrex::gpuStream_t stream
#endif
    ) override;

  void flatten(
    const amrex::Box& box,
    const int ncells,
    amrex::Array4<const amrex::Real> const& rhoY,
    amrex::Array4<const amrex::Real> const& frcExt,
    amrex::Array4<const amrex::Real> const& temperature,
    amrex::Array4<const amrex::Real> const& rhoE,
    amrex::Array4<const amrex::Real> const& frcEExt,
    amrex::Real* y_vect,
    amrex::Real* src_vect,
    amrex::Real* vect_energy,
    amrex::Real* src_vect_energy) override
  {
    flatten_ops.flatten(
      box, ncells, m_reactor_type, m_clean_init_massfrac, rhoY, frcExt,
      temperature, rhoE, frcEExt, y_vect, src_vect, vect_energy,
      src_vect_energy);
  }

  void unflatten(
    const amrex::Box& box,
    const int ncells,
    amrex::Array4<amrex::Real> const& rhoY,
    amrex::Array4<amrex::Real> const& temperature,
    amrex::Array4<amrex::Real> const& rhoE,
    amrex::Array4<amrex::Real> const& frcEExt,
    amrex::Array4<amrex::Real> const& FC_in,
    amrex::Real* y_vect,
    amrex::Real* vect_energy,
    long int* FCunt,
    amrex::Real dt) override
  {
    flatten_ops.unflatten(
      box, ncells, m_reactor_type, m_clean_init_massfrac, rhoY, temperature,
      rhoE, frcEExt, FC_in, y_vect, vect_energy, FCunt, dt);
  }

private:
  amrex::Real m_nonlin_tol{1e-6};
  int m_nsubsteps{1};
  int m_nonlinear_iters{1};
  int m_gmres_restarts{10};
  amrex::Real m_gmres_tol{1e-10};
  int m_reactor_type{0};
  bool m_clean_init_massfrac{false};
  utils::FlattenOps<Ordering> flatten_ops;
  BDFPrecond m_gmres_precond{BDFPrecond::SGS};
  int m_gmres_kspiters{NUM_SPECIES + 1};
  BDFScheme m_tstepscheme{BDFScheme::BDF3};
};
} // namespace pele::physics::reactions
#endif

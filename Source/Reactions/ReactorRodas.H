#ifndef REACTORRODAS_H
#define REACTORRODAS_H

// ReactorRodas: the chemistry integrated by a Rosenbrock method, RODAS4
// (Hairer and Wanner, Solving Ordinary Differential Equations II, IV.7: 4th
// order, L-stable, stiffly accurate, with an embedded 3rd order solution for
// the error). Each step evaluates J and factors the system matrix once, then
// solves one linear system for each of the 6 stages: there is no Newton
// iteration, so the control flow is the same for every cell. The linear
// algebra is the custom direct solver's: J written straight in the pattern
// of its LU factors (CEPTR's JacobianLU), factored in place by SparseLU.H.
//
// The state is rho Y then T, as ReactorCvode's, but T is integrated as a
// variable, dT/dt = (the energy source - sum e_k d(rho Y_k)/dt) / (rho c_v)
// (h and c_p for the h reactor), rather than recomputed from the energy at
// each evaluation: the right-hand side does not depend on time, and J
// (with its T row and column) is its Jacobian, as Rosenbrock methods need.
// At the end, T is recomputed from the energy, as for the other reactors.
//
// On CPUs, cells are integrated in packs of the vector width (PackMath.H)
// in lockstep, each with its own step size (rodas.pack = 1: one at a time).
// On GPUs, one kernel integrates the box's cells over the whole step: each
// thread takes cells from a counter the threads share until none are left,
// with its matrix interleaved with the other threads' (coalesced), so that
// the memory is that of the threads in flight (rodas.gpu_scratch_mb), not of
// the cells.

#include "ReactorBase.H"
#include "ReactorCvodeCustomLinSolver.H"
#include "SparseLU.H"

#include <type_traits>

// Packs of cells where the target has them and the mechanism computes on
// them (its QSS species' functions do not)
#if defined(PELE_HAS_PACKS) && \
  !(defined(NUM_QSSA_GAS_SPECIES) && NUM_QSSA_GAS_SPECIES > 0)
#define PELE_RODAS_PACKS
#endif

namespace pele::physics::reactions {

// RODAS4's coefficients, in the form of Hairer and Wanner's RODAS code: with
// W = I / (gamma h) - J, stage i solves
//   W u_i = f(y + sum_j a[i][j] u_j) + sum_j (c[i][j] / h) u_j   (j < i)
// and the step's solution is the argument of the last stage plus u_6; u_6
// is the error estimate (the embedded solution is the last stage's
// argument). The last stage's argument is the fifth's plus u_5.
struct Rodas4
{
  static constexpr int stages = 6;
  static constexpr amrex::Real gamma = 0.25;
  // functions rather than arrays: device code cannot index a static
  // constexpr member array at run time
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  a(const int i, const int j) noexcept
  {
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {1.544},
      {0.9466785280815826, 0.2557011698983284},
      {3.314825187068521, 2.896124015972201, 0.9986419139977817},
      {1.221224509226641, 6.019134481288629, 12.53708332932087,
       -0.6878860361058950},
      {1.221224509226641, 6.019134481288629, 12.53708332932087,
       -0.6878860361058950, 1.0}};
    return t[i][j];
  }
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  c(const int i, const int j) noexcept
  {
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {-5.6688},
      {-2.430093356833875, -0.2063599157091915},
      {-0.1073529058151375, -9.594562251023355, -20.47028614809616},
      {7.496443313967647, -10.24680431464352, -33.99990352819905,
       11.70890893206160},
      {8.083246795921522, -7.981132988064893, -31.52159432874371,
       16.31930543123136, -6.058818238834054}};
    return t[i][j];
  }
  // The order of the error estimate's solution, plus one: the exponent of
  // the step size controller is -1/err_order
  static constexpr amrex::Real err_order = 4.0;
};

// What one cell's integration did
struct RodasCellStats
{
  int steps = 0;       // accepted steps
  int rejects = 0;     // rejected by the error test
  int zero_pivots = 0; // attempts stopped by a zero pivot (in any lane)
  int nfe = 0;         // right-hand side evaluations
  int nje = 0;         // Jacobian evaluations (and factorisations)
  bool failed = false; // stopped before the end (too many steps, h too small)
};

// Lane w of x: x itself when R is a number
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
rodas_lane(const R& x, const int w) noexcept
{
  if constexpr (pele::physics::pack::is_pack<R>) {
    return x[w];
  } else {
    amrex::ignore_unused(w);
    return x;
  }
}
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
rodas_set_lane(R& x, const int w, const amrex::Real v) noexcept
{
  if constexpr (pele::physics::pack::is_pack<R>) {
    x[w] = v;
  } else {
    amrex::ignore_unused(w);
    x = v;
  }
}

// The right-hand side, with T a variable of the state (see above): y and ydot
// are rho Y then T, in the reactors' (CGS) units. R is amrex::Real or a pack
// of cells. rho c_v is sum rho Y_k c_v,k, so rho itself is not needed.
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
rodas_rhs(
  const R* AMREX_RESTRICT y,
  R* AMREX_RESTRICT ydot,
  const R* AMREX_RESTRICT rYsrc,
  const R rhoesrc,
  const int reactor_type)
{
  namespace pk = pele::physics::pack;
  // the gas constant, erg / (mol K)
  constexpr amrex::Real Ru = 8.31446261815324e+07;
  const R T = y[NUM_SPECIES];
  R c[NUM_SPECIES];
  for (int k = 0; k < NUM_SPECIES; ++k) {
    c[k] = y[k] * (imw(k) * 1.0e6); // SI concentrations
  }
  R wdot[NUM_SPECIES];
  productionRate(wdot, c, T);
  // The energies and heat capacities as the EOS has them, so that T stays
  // the one it finds from the energy (GET_T_GIVEN_EY, GET_T_GIVEN_HY):
  // outside [PELE_THERMO_TMIN, PELE_THERMO_TMAX], the energies extrapolated
  // linearly from the bound Tb, with the heat capacities at Tb
#ifdef PELE_THERMO_TMIN
  constexpr amrex::Real tlo = PELE_THERMO_TMIN;
  constexpr amrex::Real thi = PELE_THERMO_TMAX;
#else
  // a mechanism that predates them (ReactorRodas::init stops it)
  constexpr amrex::Real tlo = 0.0;
  constexpr amrex::Real thi = 1.0e30;
#endif
  R Tb = pk::select(T > thi, pk::splat<R>(thi), T);
  Tb = pk::select(Tb < tlo, pk::splat<R>(tlo), Tb);
  R e[NUM_SPECIES];   // e_k / (R Tb) (h_k for the h reactor)
  R cvr[NUM_SPECIES]; // c_v,k / R at Tb (c_p,k)
  if (reactor_type == ReactorTypes::e_reactor_type) {
    speciesInternalEnergy(e, Tb);
    cv_R(cvr, Tb);
  } else {
    speciesEnthalpy(e, Tb);
    cp_R(cvr, Tb);
  }
  const R dT = T - Tb;
  R src = rhoesrc;
  R rhocv = pk::splat<R>(0.0); // rho c_v / Ru
  for (int k = 0; k < NUM_SPECIES; ++k) {
    const R yd = wdot[k] * (1.0e-6 * mw(k)) + rYsrc[k];
    ydot[k] = yd;
    // e_k / Ru, mass units
    const R ek = (e[k] * Tb + cvr[k] * dT) * imw(k);
    src -= yd * (ek * Ru);
    rhocv += y[k] * (cvr[k] * imw(k));
  }
  ydot[NUM_SPECIES] = src / (rhocv * Ru);
}

// The data of one cell for rodas_integrate: its state (rho Y then T), and its
// sources, constant over dt
struct RodasCell
{
  amrex::Real y[NUM_SPECIES + 1];
  amrex::Real rYsrc[NUM_SPECIES];
  amrex::Real rhoesrc;
};

// Integrate cells over dt, lanes<R> at a time in lockstep (one at a time
// when R is a number: on GPUs, each thread runs this). next() gives the
// next cell to integrate, or -1 when there are none left (on GPUs, from a
// counter that the threads share); load(c, cell) fills cell c's data;
// store(c, y, stats) takes its result. Each lane has its own step size and
// accepts or rejects its own steps; a lane whose cell is done takes the
// next. When none is left, it integrates its last cell again, discarded, so
// that every lane's arithmetic stays valid. A is scratch for the system
// matrix: LU::nnz values of R, entry s at A[s * stride] (on GPUs, the
// threads' interleaved).
//
// Errors are measured as CVODE's: the weighted RMS norm, weights 1 / (rtol
// |y_i| + atol), with |y_i| the larger of the step's start and end values
// (Hairer and Wanner's choice).
template <
  typename LU,
  typename R,
  typename Next,
  typename Load,
  typename Store,
  typename Stride = SparseLUContiguous>
AMREX_GPU_HOST_DEVICE void
rodas_integrate(
  const Next& next,
  const Load& load,
  const Store& store,
  const amrex::Real dt,
  const int reactor_type,
  const amrex::Real rtol,
  const amrex::Real atol,
  const int max_steps,
  R* AMREX_RESTRICT A,
  const Stride stride = Stride{})
{
  namespace pk = pele::physics::pack;
  using M = Rodas4;
  constexpr int n = LU::n;
  constexpr int W = pk::is_pack<R> ? pk::lanes<R>::value : 1;
  const int consP =
    static_cast<int>(reactor_type == ReactorTypes::h_reactor_type);
  const int* diag = LU::diag();

  R y[n];
  R f0[n]; // f at the step's start: the first stage's
  R u[M::stages][n];
  R yi[n]; // a stage's argument
  R ynew[n];
  R rYsrc[NUM_SPECIES];
  R rhoesrc;

  // per lane
  int cell[W];      // the cell it integrates
  bool live[W];     // whether its result is wanted
  bool fresh[W];    // whether its cell was just loaded
  bool rejected[W]; // whether its last attempt was rejected
  amrex::Real t[W]; // time reached
  amrex::Real h[W]; // next step size
  RodasCellStats stats[W];

  const auto load_lane = [&](const int w, const int c) {
    RodasCell d;
    load(c, d);
    for (int i = 0; i < n; ++i) {
      rodas_set_lane(y[i], w, d.y[i]);
    }
    for (int k = 0; k < NUM_SPECIES; ++k) {
      rodas_set_lane(rYsrc[k], w, d.rYsrc[k]);
    }
    rodas_set_lane(rhoesrc, w, d.rhoesrc);
    t[w] = 0.0;
    rejected[w] = false;
    fresh[w] = true;
    stats[w] = RodasCellStats{};
  };

  // The weighted RMS norm of v, lane by lane; ya and yb are the step's start
  // and end (yb nullptr: ya only)
  const auto wrms = [&](const R* v, const R* ya, const R* yb, amrex::Real* e) {
    R s = pk::splat<R>(0.0);
    for (int i = 0; i < n; ++i) {
      R ymax = pk::max(ya[i], -ya[i]);
      if (yb != nullptr) {
        ymax = pk::max(ymax, pk::max(yb[i], -yb[i]));
      }
      const R q = v[i] / (rtol * ymax + atol);
      s += q * q;
    }
    for (int w = 0; w < W; ++w) {
      e[w] = std::sqrt(rodas_lane(s, w) / n);
    }
  };

  for (int w = 0; w < W; ++w) {
    // with fewer cells than lanes, the rest integrate the first, discarded
    const int c = next();
    if (c < 0 && w == 0) {
      return;
    }
    live[w] = c >= 0;
    cell[w] = live[w] ? c : cell[0];
    load_lane(w, cell[w]);
  }
  int nlive = 0;
  for (int w = 0; w < W; ++w) {
    nlive += static_cast<int>(live[w]);
  }

  amrex::Real yl[n]; // one lane's state
  bool need_f0 = true;
  while (nlive > 0) {
    if (need_f0) {
      rodas_rhs(y, f0, rYsrc, rhoesrc, reactor_type);
      for (int w = 0; w < W; ++w) {
        ++stats[w].nfe;
      }
    }
    // First steps: a hundredth of the time over which f changes y by its
    // size (Hairer and Wanner, II.4), at most dt
    bool any_fresh = false;
    for (int w = 0; w < W; ++w) {
      any_fresh = any_fresh || fresh[w];
    }
    if (any_fresh) {
      amrex::Real d0[W];
      amrex::Real d1[W];
      wrms(y, y, nullptr, d0);
      wrms(f0, y, nullptr, d1);
      for (int w = 0; w < W; ++w) {
        if (fresh[w]) {
          h[w] = (d0[w] > 1e-5 && d1[w] > 1e-5)
                   ? amrex::min(dt, 0.01 * d0[w] / d1[w])
                   : dt;
          fresh[w] = false;
        }
      }
    }

    // This attempt's step sizes: not past dt, nor leaving a sliver
    amrex::Real hs[W];
    R inv_gh = pk::splat<R>(0.0);
    R inv_h = pk::splat<R>(0.0);
    for (int w = 0; w < W; ++w) {
      hs[w] = t[w] + 1.05 * h[w] >= dt ? dt - t[w] : h[w];
      rodas_set_lane(inv_gh, w, 1.0 / (M::gamma * hs[w]));
      rodas_set_lane(inv_h, w, 1.0 / hs[w]);
    }

    // W = I / (gamma h) - J, in the pattern of its factors, factored in
    // place: each lane's J written straight in the packs (entry s of lane w
    // at double s * W + w)
    for (int w = 0; w < W; ++w) {
      for (int i = 0; i < n; ++i) {
        yl[i] = rodas_lane(y[i], w);
      }
      // in doubles: W times the stride of R's (packs: contiguous). Only
      // mechanisms that write J in the factors' pattern have this (init
      // stops the others)
      if constexpr (!cvode::SparseLUDirect<LU>::value) {
        amrex::ignore_unused(consP);
      } else if constexpr (std::is_integral_v<Stride>) {
        cvode::sparse_lu_jacobian_direct<LU>(
          yl, consP, reinterpret_cast<amrex::Real*>(A) + w, W * stride);
      } else {
        cvode::sparse_lu_jacobian_direct<LU>(
          yl, consP, reinterpret_cast<amrex::Real*>(A) + w,
          std::integral_constant<int, W * Stride::value>{});
      }
      ++stats[w].nje;
    }
    for (int s = 0; s < LU::nnz; ++s) {
      A[s * stride] = -A[s * stride];
    }
    for (int i = 0; i < n; ++i) {
      A[diag[i] * stride] += inv_gh;
    }
    if (sparse_lu_factor<LU, R>(A, stride) != 0) {
      for (int w = 0; w < W; ++w) {
        ++stats[w].zero_pivots;
        h[w] = 0.25 * hs[w];
        rejected[w] = true;
      }
      need_f0 = false;
    } else {
      for (int i = 0; i < n; ++i) {
        u[0][i] = f0[i];
      }
      sparse_lu_solve<LU, R>(A, u[0], u[0], stride);
      for (int s = 1; s < M::stages; ++s) {
        for (int i = 0; i < n; ++i) {
          R v = y[i];
          for (int j = 0; j < s; ++j) {
            v += M::a(s, j) * u[j][i];
          }
          yi[i] = v;
        }
        rodas_rhs(yi, u[s], rYsrc, rhoesrc, reactor_type);
        for (int i = 0; i < n; ++i) {
          R v = u[s][i];
          for (int j = 0; j < s; ++j) {
            v += (M::c(s, j) * inv_h) * u[j][i];
          }
          u[s][i] = v;
        }
        sparse_lu_solve<LU, R>(A, u[s], u[s], stride);
      }
      for (int i = 0; i < n; ++i) {
        ynew[i] = yi[i] + u[M::stages - 1][i];
      }
      amrex::Real err[W];
      wrms(u[M::stages - 1], y, ynew, err);

      // accept or reject, lane by lane, and the next step sizes: the factor
      // kept within [0.2, 6], and not above 1 after a rejection
      R acc = pk::splat<R>(0.0);
      bool any_acc = false;
      for (int w = 0; w < W; ++w) {
        stats[w].nfe += M::stages - 1;
        const bool ok = err[w] <= 1.0;
        amrex::Real fac =
          err[w] > 0.0 ? 0.9 * std::pow(err[w], -1.0 / M::err_order) : 6.0;
        fac = amrex::min<amrex::Real>(6.0, amrex::max<amrex::Real>(0.2, fac));
        if (ok) {
          t[w] += hs[w];
          ++stats[w].steps;
          if (rejected[w]) {
            fac = amrex::min<amrex::Real>(fac, 1.0);
          }
          rodas_set_lane(acc, w, 1.0);
          any_acc = true;
        } else {
          ++stats[w].rejects;
        }
        rejected[w] = !ok;
        h[w] = hs[w] * fac;
      }
      for (int i = 0; i < n; ++i) {
        y[i] = pk::select(acc > 0.5, ynew[i], y[i]);
      }
      need_f0 = any_acc;
    }

    // Lanes done (or stopped) store their cell and take the next
    for (int w = 0; w < W; ++w) {
      const bool done = t[w] >= dt;
      const bool stop =
        !done && (stats[w].steps + stats[w].rejects + stats[w].zero_pivots >=
                    max_steps ||
                  h[w] < 1e-14 * dt);
      if (!done && !stop) {
        continue;
      }
      if (live[w]) {
        stats[w].failed = stop;
        for (int i = 0; i < n; ++i) {
          yl[i] = rodas_lane(y[i], w);
        }
        store(cell[w], yl, stats[w]);
      }
      const int c = live[w] ? next() : -1;
      if (c >= 0) {
        cell[w] = c;
      } else if (live[w]) {
        live[w] = false;
        --nlive;
      }
      load_lane(w, cell[w]);
      need_f0 = true;
    }
  }
}

class ReactorRodas : public ReactorBase::Register<ReactorRodas>
{
public:
  static std::string identifier() { return "ReactorRodas"; }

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

  void set_eos_parm(
    const pele::physics::eos::EosParm<pele::physics::PhysicsType::eos_type>*
      h_eosparm,
    const pele::physics::eos::EosParm<pele::physics::PhysicsType::eos_type>*
      d_eosparm) override
  {
    m_h_eosparm = h_eosparm;
    m_d_eosparm = d_eosparm;
  }

#ifdef AMREX_USE_GPU
  // Integrate ncells cells on the device (y: rho Y then T, cell by cell;
  // their sources; stats: theirs, out). Public only because a CUDA device
  // lambda's enclosing function cannot be private.
  void integrate_device(
    int ncells,
    amrex::Real* y,
    const amrex::Real* rYsrc,
    const amrex::Real* rhoesrc,
    RodasCellStats* stats,
    amrex::Real dt);
#endif

private:
#ifdef AMREX_USE_GPU
  // The statistics of the cells integrated on the device, added to the
  // totals (failures reported)
  void finish_device(
    int ncells, const RodasCellStats* d_stats, const amrex::Real* d_y);
#endif

  // Integrate ncells cells (load and store as rodas_integrate's), with the
  // pack width chosen by rodas.pack
  template <typename Load, typename Store>
  void
  integrate(int ncells, const Load& load, const Store& store, amrex::Real dt);

  // The result of one cell: its statistics added to the totals, and a
  // failure reported
  void finish_cell(amrex::Real T, const RodasCellStats& stats);

  void reset_stats();

  // The cells integrated together
  int pack_width() const;

  void print_stats() const;

  amrex::Real relTol{1e-6};
  amrex::Real absTol{1e-10};
  int m_max_steps{100000};
  bool m_abort_on_failure{true};
  // the cells integrated together: 1, or the target's packs (0)
  int m_pack{0};
  // the device memory for the threads' matrices (GPUs), in MiB
  int m_gpu_scratch_mb{1024};
  utils::FlattenOps<Ordering> flatten_ops;
  int m_reactor_type{0};
  bool m_clean_init_massfrac{false};

  // Totals over the cells of one react() call (verbose > 1)
  long m_ncells{0}, m_steps{0}, m_rejects{0}, m_zero_pivots{0}, m_nfe{0},
    m_nje{0}, m_steps_max{0}, m_steps_min{0};
};
} // namespace pele::physics::reactions
#endif

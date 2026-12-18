#include "ReactorRodas.H"

#include <algorithm>
#include <vector>

namespace pele::physics::reactions {

int
ReactorRodas::init(int reactor_type, int /*ncells*/)
{
  BL_PROFILE("Pele::ReactorRodas::init()");
  m_reactor_type = reactor_type;
  ReactorTypes::check_reactor_type(m_reactor_type);
#ifdef USE_MANIFOLD_EOS
  amrex::Abort(
    "ReactorRodas needs the species' energies: not the manifold EOS");
#endif
  cvode::check_sparse_lu(false);
#ifndef PELE_THERMO_TMIN
  amrex::Abort(
    "ReactorRodas needs the range of the mechanism's thermodynamic fits "
    "(PELE_THERMO_TMIN, PELE_THERMO_TMAX): regenerate it with CEPTR");
#endif
  if constexpr (!cvode::SparseLUDirect<cvode::SystemLU>::value) {
    amrex::Abort(
      "ReactorRodas needs J written in the pattern of its LU factors "
      "(JacobianLU::direct): regenerate the mechanism with CEPTR");
  }
  amrex::ParmParse pp("ode");
  pp.query("verbose", verbose);
  pp.query("rtol", relTol);
  pp.query("atol", absTol);
  pp.query("clean_init_massfrac", m_clean_init_massfrac);
  int use_typ_vals = 0;
  pp.query("use_typ_vals", use_typ_vals);
  if (use_typ_vals != 0) {
    amrex::Abort("ReactorRodas: ode.use_typ_vals is not supported yet");
  }
  amrex::ParmParse pr("rodas");
  pr.query("max_steps", m_max_steps);
  pr.query("abort_on_failure", m_abort_on_failure);
  pr.query("pack", m_pack);
  pr.query("gpu_scratch_mb", m_gpu_scratch_mb);
  std::string method = "rodas4";
  pr.query("method", method);
  if (method == "rodas4") {
    m_method = Method::rodas4;
  } else if (method == "ros34pw2") {
    m_method = Method::ros34pw2;
  } else {
    amrex::Abort("ReactorRodas: rodas.method is rodas4 or ros34pw2");
  }
  std::string jacobian = "exact";
  pr.query("jacobian", jacobian);
  if (jacobian != "exact" && jacobian != "precond") {
    amrex::Abort("ReactorRodas: rodas.jacobian is exact or precond");
  }
  m_precond = jacobian == "precond";
  pr.query("jac_reuse", m_jac_reuse);
  if (m_jac_reuse < 1) {
    amrex::Abort("ReactorRodas: rodas.jac_reuse is at least 1");
  }
  if (m_method == Method::rodas4 && (m_precond || m_jac_reuse > 1)) {
    amrex::Abort(
      "ReactorRodas: RODAS4 needs the exact Jacobian of each step: for an "
      "approximate one (rodas.jacobian = precond) or one kept between steps "
      "(rodas.jac_reuse > 1), choose a W-method (rodas.method = ros34pw2)");
  }
  if (m_precond) {
    cvode::check_sparse_lu(true);
    if constexpr (!cvode::SparseLUDirect<cvode::PrecondLU>::value) {
      amrex::Abort(
        "ReactorRodas: rodas.jacobian = precond needs aJacobian_precond "
        "written in the pattern of its LU factors: regenerate the mechanism");
    }
  }
  if (m_pack != 0 && m_pack != 1) {
    amrex::Abort("ReactorRodas: rodas.pack is 0 (the target's packs) or 1");
  }
  if (verbose > 0) {
    amrex::Print() << "ReactorRodas: " << method << ", " << jacobian
                   << " Jacobian"
                   << (m_jac_reuse > 1
                         ? " kept for up to " + std::to_string(m_jac_reuse) +
                             " attempts"
                         : std::string(""))
                   << ", " << pack_width() << " cell(s) at a time\n";
  }
  return (0);
}

int
ReactorRodas::pack_width() const
{
#ifdef PELE_RODAS_PACKS
  if (m_pack == 0) {
    return pele::physics::pack::native_lanes;
  }
#endif
  return 1;
}

template <typename Method, typename LU, typename Load, typename Store>
void
ReactorRodas::integrate_impl(
  const int ncells, const Load& load, const Store& store, const amrex::Real dt)
{
  int counter = 0;
  const auto next = [&]() { return counter < ncells ? counter++ : -1; };
#ifdef PELE_RODAS_PACKS
  if (pack_width() > 1) {
    using R = pele::physics::pack::PackNative;
    std::vector<R> A(LU::nnz);
    std::vector<R> Jk(LU::nnz);
    rodas_integrate<Method, LU, R>(
      next, load, store, dt, m_reactor_type, relTol, absTol, m_max_steps,
      m_jac_reuse, A.data(), Jk.data());
    return;
  }
#endif
  std::vector<amrex::Real> A(LU::nnz);
  std::vector<amrex::Real> Jk(LU::nnz);
  rodas_integrate<Method, LU, amrex::Real>(
    next, load, store, dt, m_reactor_type, relTol, absTol, m_max_steps,
    m_jac_reuse, A.data(), Jk.data());
}

template <typename Load, typename Store>
void
ReactorRodas::integrate(
  const int ncells, const Load& load, const Store& store, const amrex::Real dt)
{
  reset_stats();
  if (m_method == Method::rodas4) {
    integrate_impl<Rodas4, cvode::SystemLU>(ncells, load, store, dt);
  } else if (m_precond) {
    integrate_impl<Ros34pw2, cvode::PrecondLU>(ncells, load, store, dt);
  } else {
    integrate_impl<Ros34pw2, cvode::SystemLU>(ncells, load, store, dt);
  }
}

#ifdef AMREX_USE_GPU
void
ReactorRodas::integrate_device(
  const int ncells,
  amrex::Real* y,
  const amrex::Real* rYsrc,
  const amrex::Real* rhoesrc,
  RodasCellStats* stats,
  const amrex::Real dt)
{
  BL_PROFILE("Pele::ReactorRodas::integrate_device()");
  if (m_method == Method::rodas4) {
    integrate_device_impl<Rodas4, cvode::SystemLU>(
      ncells, y, rYsrc, rhoesrc, stats, dt);
  } else if (m_precond) {
    integrate_device_impl<Ros34pw2, cvode::PrecondLU>(
      ncells, y, rYsrc, rhoesrc, stats, dt);
  } else {
    integrate_device_impl<Ros34pw2, cvode::SystemLU>(
      ncells, y, rYsrc, rhoesrc, stats, dt);
  }
}

template <typename Method, typename LU>
void
ReactorRodas::integrate_device_impl(
  const int ncells,
  amrex::Real* y,
  const amrex::Real* rYsrc,
  const amrex::Real* rhoesrc,
  RodasCellStats* stats,
  const amrex::Real dt)
{
  constexpr int neq = NUM_SPECIES + 1;
  // The threads in flight, each with its matrix (interleaved: entry s of
  // thread t at A[s * nth + t]), within rodas.gpu_scratch_mb; each takes
  // cells until none are left
  const amrex::Long budget =
    static_cast<amrex::Long>(m_gpu_scratch_mb) * 1024 * 1024;
  const amrex::Long per_thread =
    static_cast<amrex::Long>(LU::nnz) * sizeof(amrex::Real) * 2;
  const amrex::Long nth = std::max<amrex::Long>(
    1, std::min<amrex::Long>(ncells, budget / per_thread));
  amrex::Gpu::DeviceVector<amrex::Real> v_A(LU::nnz * nth);
  amrex::Gpu::DeviceVector<amrex::Real> v_J(LU::nnz * nth);
  amrex::Gpu::DeviceVector<int> v_counter(1, 0);
  amrex::Real* A = v_A.data();
  amrex::Real* Jk = v_J.data();
  const int jac_reuse = m_jac_reuse;
  int* counter = v_counter.data();
  const int reactor_type = m_reactor_type;
  const amrex::Real rtol = relTol;
  const amrex::Real atol = absTol;
  const int max_steps = m_max_steps;
  amrex::ParallelFor(nth, [=] AMREX_GPU_DEVICE(amrex::Long t) noexcept {
    const auto next = [=]() {
      const int c = amrex::Gpu::Atomic::Add(counter, 1);
      return c < ncells ? c : -1;
    };
    const auto load = [=](const int c, RodasCell& d) {
      const amrex::Long c0 = c;
      for (int i = 0; i < neq; ++i) {
        d.y[i] = y[c0 * neq + i];
      }
      for (int k = 0; k < NUM_SPECIES; ++k) {
        d.rYsrc[k] = rYsrc[c0 * NUM_SPECIES + k];
      }
      d.rhoesrc = rhoesrc[c];
    };
    const auto store =
      [=](const int c, const amrex::Real* yc, const RodasCellStats& sc) {
        const amrex::Long c0 = c;
        for (int i = 0; i < neq; ++i) {
          y[c0 * neq + i] = yc[i];
        }
        stats[c] = sc;
      };
    rodas_integrate<Method, LU, amrex::Real>(
      next, load, store, dt, reactor_type, rtol, atol, max_steps, jac_reuse,
      A + t, Jk + t, nth);
  });
  amrex::Gpu::streamSynchronize();
}

void
ReactorRodas::finish_device(
  const int ncells, const RodasCellStats* d_stats, const amrex::Real* d_y)
{
  std::vector<RodasCellStats> h_stats(ncells);
  amrex::Gpu::copy(
    amrex::Gpu::deviceToHost, d_stats, d_stats + ncells, h_stats.begin());
  constexpr int neq = NUM_SPECIES + 1;
  for (int c = 0; c < ncells; ++c) {
    amrex::Real T = 0.0;
    if (h_stats[c].failed) {
      const amrex::Real* p = d_y + static_cast<amrex::Long>(c) * neq;
      amrex::Gpu::copy(amrex::Gpu::deviceToHost, p + NUM_SPECIES, p + neq, &T);
    }
    finish_cell(T, h_stats[c]);
  }
}
#endif

void
ReactorRodas::reset_stats()
{
  m_ncells = m_steps = m_rejects = m_zero_pivots = m_nfe = m_nje = 0;
  m_steps_max = m_steps_min = 0;
}

void
ReactorRodas::finish_cell(const amrex::Real T, const RodasCellStats& s)
{
  const long steps = s.steps;
  m_steps_min = m_ncells == 0 ? steps : std::min(m_steps_min, steps);
  m_steps_max = std::max(m_steps_max, steps);
  ++m_ncells;
  m_steps += s.steps;
  m_rejects += s.rejects;
  m_zero_pivots += s.zero_pivots;
  m_nfe += s.nfe;
  m_nje += s.nje;
  if (s.failed) {
    std::string msg =
      "ReactorRodas: a cell's integration stopped after " +
      std::to_string(s.steps) + " steps and " +
      std::to_string(s.rejects + s.zero_pivots) +
      " rejections (rodas.max_steps = " + std::to_string(m_max_steps) +
      "), T = " + std::to_string(T);
    if (m_abort_on_failure) {
      amrex::Abort(msg);
    }
    amrex::AllPrint() << msg << "; continuing (rodas.abort_on_failure = 0)\n";
  }
}

void
ReactorRodas::print_stats() const
{
  if (m_ncells == 0) {
    return;
  }
  const auto mean = [this](const long v) {
    return static_cast<double>(v) / static_cast<double>(m_ncells);
  };
  amrex::Print() << (m_method == Method::rodas4 ? "RODAS4" : "ROS34PW2")
                 << " statistics over " << m_ncells
                 << " cells (total, mean a cell):\n"
                 << "  steps                " << m_steps << "  "
                 << mean(m_steps) << " (min " << m_steps_min << ", max "
                 << m_steps_max << ")\n"
                 << "  error test failures  " << m_rejects << "  "
                 << mean(m_rejects) << "\n"
                 << "  zero pivots          " << m_zero_pivots << "  "
                 << mean(m_zero_pivots) << "\n"
                 << "  RHS evaluations      " << m_nfe << "  " << mean(m_nfe)
                 << "\n"
                 << "  Jacobian evaluations " << m_nje << "  " << mean(m_nje)
                 << "\n";
}

int
ReactorRodas::react(
  amrex::Real* rY_in,
  amrex::Real* rYsrc_in,
  amrex::Real* rX_in,
  amrex::Real* rX_src_in,
  amrex::Real& dt_react,
  amrex::Real& time,
  int ncells
#ifdef AMREX_USE_GPU
  ,
  amrex::gpuStream_t /*stream*/
#endif
)
{
  BL_PROFILE("Pele::ReactorRodas::react()");
  constexpr int neq = NUM_SPECIES + 1;
#ifdef AMREX_USE_GPU
  // the data are on the host: to the device and back
  reset_stats();
  const amrex::Long nc = ncells;
  amrex::Gpu::DeviceVector<amrex::Real> v_y(nc * neq);
  amrex::Gpu::DeviceVector<amrex::Real> v_src(nc * NUM_SPECIES);
  amrex::Gpu::DeviceVector<amrex::Real> v_esrc(nc);
  amrex::Gpu::DeviceVector<RodasCellStats> v_stats(nc);
  amrex::Gpu::copy(
    amrex::Gpu::hostToDevice, rY_in, rY_in + nc * neq, v_y.begin());
  amrex::Gpu::copy(
    amrex::Gpu::hostToDevice, rYsrc_in, rYsrc_in + nc * NUM_SPECIES,
    v_src.begin());
  amrex::Gpu::copy(
    amrex::Gpu::hostToDevice, rX_src_in, rX_src_in + nc, v_esrc.begin());
  integrate_device(
    ncells, v_y.data(), v_src.data(), v_esrc.data(), v_stats.data(), dt_react);
  amrex::Gpu::copy(amrex::Gpu::deviceToHost, v_y.begin(), v_y.end(), rY_in);
  for (int c = 0; c < ncells; ++c) {
    rX_in[c] += dt_react * rX_src_in[c];
  }
  finish_device(ncells, v_stats.data(), v_y.data());
  const long nfe_tot = m_nfe;
#else
  const auto load = [&](const int c, RodasCell& d) {
    const amrex::Long c0 = c;
    std::copy_n(rY_in + c0 * neq, neq, d.y);
    std::copy_n(rYsrc_in + c0 * NUM_SPECIES, NUM_SPECIES, d.rYsrc);
    d.rhoesrc = rX_src_in[c];
  };
  long nfe_tot = 0;
  const auto store =
    [&](const int c, const amrex::Real* y, const RodasCellStats& s) {
      std::copy_n(y, neq, rY_in + static_cast<amrex::Long>(c) * neq);
      rX_in[c] += dt_react * rX_src_in[c];
      nfe_tot += s.nfe;
      finish_cell(y[NUM_SPECIES], s);
    };
  integrate(ncells, load, store, dt_react);
#endif
  if (verbose > 1) {
    print_stats();
  }
#ifdef MOD_REACTOR
  time += dt_react;
#else
  amrex::ignore_unused(time);
#endif
  return ncells > 0 ? static_cast<int>(nfe_tot / ncells) : 0;
}

int
ReactorRodas::react(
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
  amrex::gpuStream_t /*stream*/
#endif
)
{
  BL_PROFILE("Pele::ReactorRodas::react()");
#ifdef AMREX_USE_GPU
  // every cell of the box, as ReactorCvode on GPUs (the mask is not used)
  amrex::ignore_unused(mask);
  reset_stats();
  constexpr int neq = NUM_SPECIES + 1;
  const int ncells = static_cast<int>(box.numPts());
  const amrex::Long nc = ncells;
  amrex::Gpu::DeviceVector<amrex::Real> v_y(nc * neq);
  amrex::Gpu::DeviceVector<amrex::Real> v_src(nc * NUM_SPECIES);
  amrex::Gpu::DeviceVector<amrex::Real> v_e(nc);
  amrex::Gpu::DeviceVector<amrex::Real> v_esrc(nc);
  amrex::Gpu::DeviceVector<RodasCellStats> v_stats(nc);
  amrex::Gpu::DeviceVector<long int> v_nfe(nc);
  flatten(
    box, ncells, rY_in, rYsrc_in, T_in, rEner_in, rEner_src_in, v_y.data(),
    v_src.data(), v_e.data(), v_esrc.data());
  integrate_device(
    ncells, v_y.data(), v_src.data(), v_esrc.data(), v_stats.data(), dt_react);
  // failed cells are marked with a negative function count, -(nfe + 1)
  const RodasCellStats* d_stats = v_stats.data();
  long int* d_nfe = v_nfe.data();
  amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int c) noexcept {
    const long int nfe = d_stats[c].nfe;
    d_nfe[c] = d_stats[c].failed ? -nfe - 1 : nfe;
  });
  unflatten(
    box, ncells, rY_in, T_in, rEner_in, rEner_src_in, FC_in, v_y.data(),
    v_e.data(), d_nfe, dt_react);
  finish_device(ncells, d_stats, v_y.data());
  const long nfe_tot = m_nfe;
#else
  // the cells to integrate (mask -1: none)
  std::vector<amrex::IntVect> cells;
  cells.reserve(box.numPts());
  amrex::LoopOnCpu(box, [&](int i, int j, int k) {
    if (mask(i, j, k) == -1) {
      FC_in(i, j, k, 0) = 0.0;
    } else {
      cells.emplace_back(AMREX_D_DECL(i, j, k));
    }
  });
  // each cell's energy at the start, for its end
  std::vector<amrex::Real> rhoe(cells.size());
  const auto load = [&](const int c, RodasCell& d) {
    const amrex::IntVect& iv = cells[c];
    amrex::Real rhoe_c = 0.0;
    utils::box_flatten<Ordering>(
      0, iv[0], iv[1], AMREX_SPACEDIM > 2 ? iv[2] : 0, 1, m_reactor_type,
      m_clean_init_massfrac, rY_in, rYsrc_in, T_in, rEner_in, rEner_src_in, d.y,
      d.rYsrc, &rhoe_c, &d.rhoesrc);
    rhoe[c] = rhoe_c;
  };
  long nfe_tot = 0;
  const auto store =
    [&](const int c, const amrex::Real* y, const RodasCellStats& s) {
      const amrex::IntVect& iv = cells[c];
      const int i = iv[0];
      const int j = iv[1];
      const int k = AMREX_SPACEDIM > 2 ? iv[2] : 0;
      const long int nfe = s.nfe;
      utils::box_unflatten<Ordering>(
        0, i, j, k, 1, m_reactor_type, m_clean_init_massfrac, rY_in, T_in,
        rEner_in, rEner_src_in, FC_in, y, &rhoe[c], nfe, dt_react);
      if (s.failed) {
        FC_in(i, j, k, 0) = -static_cast<amrex::Real>(nfe) - 1.0;
      }
      nfe_tot += nfe;
      finish_cell(y[NUM_SPECIES], s);
    };
  const int ncells = static_cast<int>(cells.size());
  integrate(ncells, load, store, dt_react);
#endif
  if (verbose > 1) {
    print_stats();
  }
#ifdef MOD_REACTOR
  time += dt_react;
#else
  amrex::ignore_unused(time);
#endif
  return ncells > 0 ? static_cast<int>(nfe_tot / ncells) : 0;
}

} // namespace pele::physics::reactions

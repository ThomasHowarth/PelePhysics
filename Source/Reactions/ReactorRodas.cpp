#include "ReactorRodas.H"

#include <algorithm>
#include <numeric>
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
  } else if (method == "rodas5p") {
    m_method = Method::rodas5p;
  } else if (method == "ros34pw2") {
    m_method = Method::ros34pw2;
  } else {
    amrex::Abort("ReactorRodas: rodas.method is rodas4, rodas5p or ros34pw2");
  }
  std::string jacobian = "exact";
  pr.query("jacobian", jacobian);
  if (jacobian != "exact" && jacobian != "precond") {
    amrex::Abort("ReactorRodas: rodas.jacobian is exact or precond");
  }
  m_precond = jacobian == "precond";
  pr.query("jac_reuse", m_jac_reuse);
  std::string precision = "double";
  pr.query("precision", precision);
  if (precision != "double" && precision != "single") {
    amrex::Abort("ReactorRodas: rodas.precision is double or single");
  }
  m_single = precision == "single";
  pr.query("refine", m_refine);
  if (m_refine < 0) {
    amrex::Abort("ReactorRodas: rodas.refine is at least 0");
  }
  pr.query("order_cells", m_order_cells);
  std::string controller = "pi";
  pr.query("controller", controller);
  if (controller != "pi" && controller != "standard") {
    amrex::Abort("ReactorRodas: rodas.controller is pi or standard");
  }
  m_pi_control = controller == "pi";
  if (m_jac_reuse < 1) {
    amrex::Abort("ReactorRodas: rodas.jac_reuse is at least 1");
  }
  if (m_method != Method::ros34pw2 && (m_precond || m_jac_reuse > 1)) {
    amrex::Abort(
      "ReactorRodas: " + method +
      " needs the exact Jacobian of each step: for an "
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
    amrex::Print()
      << "ReactorRodas: " << method << ", " << jacobian << " Jacobian"
      << (m_jac_reuse > 1
            ? " kept for up to " + std::to_string(m_jac_reuse) + " attempts"
            : std::string(""))
      << ", " << pack_width() << " cell(s) at a time"
      << (m_single ? ", factors in single precision, solves "
                     "refined " +
                       std::to_string(m_refine) + " time(s)"
                   : std::string(""))
      << (m_order_cells ? ", fastest cells first" : std::string("")) << "\n";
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

template <
  typename Method,
  typename LU,
  bool Single,
  typename Load,
  typename Store>
void
ReactorRodas::integrate_impl(
  const std::vector<int>& order,
  const Load& load,
  const Store& store,
  const amrex::Real dt)
{
  const int ncells = static_cast<int>(order.size());
  int counter = 0;
  const auto next = [&]() { return counter < ncells ? order[counter++] : -1; };
  const auto run = [&](auto r) {
    using R = decltype(r);
    using F = std::conditional_t<Single, rodas_single_t<R>, R>;
    std::vector<F> A(LU::nnz);
    std::vector<R> Jk(LU::nnz);
    rodas_integrate<Method, LU, R, F>(
      next, load, store, dt, m_reactor_type, relTol, absTol, m_max_steps,
      m_jac_reuse, m_refine, m_pi_control, A.data(), Jk.data());
  };
#ifdef PELE_RODAS_PACKS
  if (pack_width() > 1) {
    run(pele::physics::pack::PackNative{});
    return;
  }
#endif
  run(amrex::Real{});
}

template <typename Load, typename Store>
void
ReactorRodas::integrate(
  const int ncells, const Load& load, const Store& store, const amrex::Real dt)
{
  reset_stats();
  // the queue: the fastest-moving cells first (rodas_activity)
  std::vector<int> order(ncells);
  std::iota(order.begin(), order.end(), 0);
  if (m_order_cells && ncells > 1) {
    std::vector<amrex::Real> key(ncells);
    RodasCell d;
    for (int c = 0; c < ncells; ++c) {
      load(c, d);
      key[c] = rodas_activity(d, relTol, absTol, m_reactor_type);
    }
    std::stable_sort(order.begin(), order.end(), [&](const int a, const int b) {
      return key[a] > key[b];
    });
  }
  dispatch([&](auto method, auto lu, auto single) {
    integrate_impl<
      typename decltype(method)::type, typename decltype(lu)::type,
      decltype(single)::value>(order, load, store, dt);
  });
}

#ifdef AMREX_USE_GPU
void
ReactorRodas::integrate_device(
  const int ncells,
  amrex::Real* y,
  const amrex::Real* rYsrc,
  const amrex::Real* rhoesrc,
  RodasCellStats* stats,
  amrex::Real* hsteps,
  const amrex::Real dt)
{
  BL_PROFILE("Pele::ReactorRodas::integrate_device()");
  dispatch([&](auto method, auto lu, auto single) {
    integrate_device_impl<
      typename decltype(method)::type, typename decltype(lu)::type,
      decltype(single)::value>(ncells, y, rYsrc, rhoesrc, stats, hsteps, dt);
  });
}

template <typename Method, typename LU, bool Single>
void
ReactorRodas::integrate_device_impl(
  const int ncells,
  amrex::Real* y,
  const amrex::Real* rYsrc,
  const amrex::Real* rhoesrc,
  RodasCellStats* stats,
  amrex::Real* hsteps,
  const amrex::Real dt)
{
  constexpr int neq = NUM_SPECIES + 1;
  using F = std::conditional_t<Single, float, amrex::Real>;
  const int reactor_type = m_reactor_type;
  const amrex::Real rtol = relTol;
  const amrex::Real atol = absTol;
  // The queue: the fastest-moving cells first (rodas_activity), sorted on
  // the host
  amrex::Gpu::DeviceVector<int> v_order(ncells);
  int* order = v_order.data();
  if (m_order_cells && ncells > 1) {
    amrex::Gpu::DeviceVector<amrex::Real> v_key(ncells);
    amrex::Real* key = v_key.data();
    amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int c) noexcept {
      const amrex::Long c0 = c;
      RodasCell d;
      for (int i = 0; i < neq; ++i) {
        d.y[i] = y[c0 * neq + i];
      }
      for (int k = 0; k < NUM_SPECIES; ++k) {
        d.rYsrc[k] = rYsrc[c0 * NUM_SPECIES + k];
      }
      d.rhoesrc = rhoesrc[c];
      key[c] = rodas_activity(d, rtol, atol, reactor_type);
    });
    std::vector<amrex::Real> h_key(ncells);
    std::vector<int> h_order(ncells);
    amrex::Gpu::copy(
      amrex::Gpu::deviceToHost, v_key.begin(), v_key.end(), h_key.begin());
    std::iota(h_order.begin(), h_order.end(), 0);
    std::stable_sort(
      h_order.begin(), h_order.end(),
      [&](const int a, const int b) { return h_key[a] > h_key[b]; });
    amrex::Gpu::copy(
      amrex::Gpu::hostToDevice, h_order.begin(), h_order.end(),
      v_order.begin());
  } else {
    amrex::ParallelFor(
      ncells, [=] AMREX_GPU_DEVICE(int c) noexcept { order[c] = c; });
  }
  // The threads in flight, each with its matrix (interleaved: entry s of
  // thread t at A[s * nth + t]), within rodas.gpu_scratch_mb; each takes
  // cells until none are left
  const amrex::Long budget =
    static_cast<amrex::Long>(m_gpu_scratch_mb) * 1024 * 1024;
  const amrex::Long per_thread =
    static_cast<amrex::Long>(LU::nnz) * (sizeof(F) + sizeof(amrex::Real));
  const amrex::Long nth = std::max<amrex::Long>(
    1, std::min<amrex::Long>(ncells, budget / per_thread));
  amrex::Gpu::DeviceVector<F> v_A(LU::nnz * nth);
  amrex::Gpu::DeviceVector<amrex::Real> v_J(LU::nnz * nth);
  amrex::Gpu::DeviceVector<int> v_counter(1, 0);
  F* A = v_A.data();
  amrex::Real* Jk = v_J.data();
  const int jac_reuse = m_jac_reuse;
  const int refine = m_refine;
  const bool pi_control = m_pi_control;
  int* counter = v_counter.data();
  const int max_steps = m_max_steps;
  amrex::ParallelFor(nth, [=] AMREX_GPU_DEVICE(amrex::Long t) noexcept {
    const auto next = [=]() {
      const int c = amrex::Gpu::Atomic::Add(counter, 1);
      return c < ncells ? order[c] : -1;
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
      d.h0 = hsteps != nullptr ? hsteps[c] : 0.0;
    };
    const auto store =
      [=](const int c, const amrex::Real* yc, const RodasCellStats& sc) {
        const amrex::Long c0 = c;
        for (int i = 0; i < neq; ++i) {
          y[c0 * neq + i] = yc[i];
        }
        stats[c] = sc;
        if (hsteps != nullptr) {
          hsteps[c] = sc.h_next;
        }
      };
    rodas_integrate<Method, LU, amrex::Real, F>(
      next, load, store, dt, reactor_type, rtol, atol, max_steps, jac_reuse,
      refine, pi_control, A + t, Jk + t, nth);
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
  amrex::Print() << (m_method == Method::rodas4    ? "RODAS4"
                     : m_method == Method::rodas5p ? "RODAS5P"
                                                   : "ROS34PW2")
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
  amrex::Real* h_host = m_step_sizes_flat;
  amrex::Gpu::DeviceVector<amrex::Real> v_h(h_host != nullptr ? nc : 0);
  if (h_host != nullptr) {
    amrex::Gpu::copy(
      amrex::Gpu::hostToDevice, h_host, h_host + nc, v_h.begin());
  }
  integrate_device(
    ncells, v_y.data(), v_src.data(), v_esrc.data(), v_stats.data(),
    h_host != nullptr ? v_h.data() : nullptr, dt_react);
  if (h_host != nullptr) {
    amrex::Gpu::copy(amrex::Gpu::deviceToHost, v_h.begin(), v_h.end(), h_host);
  }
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
    d.h0 = m_step_sizes_flat != nullptr ? m_step_sizes_flat[c] : 0.0;
  };
  long nfe_tot = 0;
  const auto store =
    [&](const int c, const amrex::Real* y, const RodasCellStats& s) {
      std::copy_n(y, neq, rY_in + static_cast<amrex::Long>(c) * neq);
      rX_in[c] += dt_react * rX_src_in[c];
      if (m_step_sizes_flat != nullptr) {
        m_step_sizes_flat[c] = s.h_next;
      }
      nfe_tot += s.nfe;
      finish_cell(y[NUM_SPECIES], s);
    };
  integrate(ncells, load, store, dt_react);
#endif
  // set_step_sizes holds for one call
  m_step_sizes = amrex::Array4<amrex::Real>{};
  m_step_sizes_flat = nullptr;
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
  // the step sizes, in flatten's order
  const auto hbox = m_step_sizes;
  const bool keep_h = hbox.dataPtr() != nullptr;
  amrex::Gpu::DeviceVector<amrex::Real> v_h(keep_h ? nc : 0);
  amrex::Real* d_h = keep_h ? v_h.data() : nullptr;
  const auto len = amrex::length(box);
  const auto lo = amrex::lbound(box);
  if (keep_h) {
    amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      d_h[(k - lo.z) * len.x * len.y + (j - lo.y) * len.x + (i - lo.x)] =
        hbox(i, j, k);
    });
  }
  integrate_device(
    ncells, v_y.data(), v_src.data(), v_esrc.data(), v_stats.data(), d_h,
    dt_react);
  if (keep_h) {
    amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      hbox(i, j, k) =
        d_h[(k - lo.z) * len.x * len.y + (j - lo.y) * len.x + (i - lo.x)];
    });
  }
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
  // the step sizes kept between calls (set_step_sizes)
  const bool keep_h = m_step_sizes.dataPtr() != nullptr;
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
    d.h0 = keep_h ? m_step_sizes(iv) : 0.0;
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
      if (keep_h) {
        m_step_sizes(iv) = s.h_next;
      }
      nfe_tot += nfe;
      finish_cell(y[NUM_SPECIES], s);
    };
  const int ncells = static_cast<int>(cells.size());
  integrate(ncells, load, store, dt_react);
#endif
  // set_step_sizes holds for one call
  m_step_sizes = amrex::Array4<amrex::Real>{};
  m_step_sizes_flat = nullptr;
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

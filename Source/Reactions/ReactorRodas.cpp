#include "ReactorRodas.H"

#include <algorithm>
#include <numeric>
#include <vector>

namespace pele::physics::reactions {

namespace {
// The cells in the queue's order: by key, largest first (stable)
std::vector<int>
order_by_key(const std::vector<amrex::Real>& key)
{
  std::vector<int> order(key.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](const int a, const int b) {
    return key[a] > key[b];
  });
  return order;
}

#ifdef AMREX_USE_GPU
// Cell c's data from the device arrays (y: rho Y then T, cell by cell)
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
load_cell(
  const amrex::Real* y,
  const amrex::Real* rYsrc,
  const amrex::Real* rhoesrc,
  const int c,
  RodasCell& d) noexcept
{
  constexpr int neq = NUM_SPECIES + 1;
  const amrex::Long c0 = c;
  for (int i = 0; i < neq; ++i) {
    d.y[i] = y[c0 * neq + i];
  }
  for (int k = 0; k < NUM_SPECIES; ++k) {
    d.rYsrc[k] = rYsrc[c0 * NUM_SPECIES + k];
  }
  d.rhoesrc = rhoesrc[c];
}
#endif
} // namespace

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
  if constexpr (!RodasLU::direct) {
    amrex::Abort(
      "ReactorRodas needs J written in the pattern of its LU factors "
      "(JacobianLU::direct): regenerate the mechanism with CEPTR");
  }
  amrex::ParmParse pp("ode");
  pp.query("verbose", verbose);
  pp.query("rtol", relTol);
  pp.query("atol", absTol);
  pp.query("clean_init_massfrac", m_clean_init_massfrac);
  amrex::ParmParse pr("rodas");
  pr.query("max_steps", m_max_steps);
  pr.query("abort_on_failure", m_abort_on_failure);
  pr.query("pack", m_pack);
  pr.query("gpu_scratch_mb", m_gpu_scratch_mb);
  std::string method = "rodas5p";
  pr.query("method", method);
  if (method == "rodas4p2") {
    m_method = Method::rodas4p2;
  } else if (method == "rodas5p") {
    m_method = Method::rodas5p;
  } else {
    amrex::Abort("ReactorRodas: rodas.method is rodas5p or rodas4p2");
  }
  pr.query("order_cells", m_order_cells);
  std::string controller = "pi";
  pr.query("controller", controller);
  if (controller != "pi" && controller != "standard") {
    amrex::Abort("ReactorRodas: rodas.controller is pi or standard");
  }
  m_pi_control = controller == "pi";
  if (m_pack != 0 && m_pack != 1) {
    amrex::Abort("ReactorRodas: rodas.pack is 0 (the target's packs) or 1");
  }
  if (verbose > 0) {
    amrex::Print() << "ReactorRodas: " << method << ", " << pack_width()
                   << " cell(s) at a time"
                   << (m_order_cells ? ", fastest cells first"
                                     : std::string(""))
                   << "\n";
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

template <typename Method, typename Load, typename Store>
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
  const RodasAtol atol = atol_values();
  const auto run = [&](auto r) {
    using R = decltype(r);
    std::vector<R> A(rodas_matrix_size());
    std::vector<R> Jk(rodas_matrix_size());
    rodas_integrate<Method, R>(
      next, load, store, dt, m_reactor_type, relTol, atol, m_max_steps,
      m_pi_control, A.data(), Jk.data());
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
  // the queue: the fastest-moving cells first (rodas_activity)
  std::vector<int> order(ncells);
  std::iota(order.begin(), order.end(), 0);
  if (m_order_cells && ncells > 1) {
    std::vector<amrex::Real> key(ncells);
    const RodasAtol atol = atol_values();
    RodasCell d;
    for (int c = 0; c < ncells; ++c) {
      load(c, d);
      key[c] = rodas_activity(d, relTol, atol, m_reactor_type);
    }
    order = order_by_key(key);
  }
  dispatch([&](auto method) {
    integrate_impl<typename decltype(method)::type>(order, load, store, dt);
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
  const amrex::Real dt)
{
  BL_PROFILE("Pele::ReactorRodas::integrate_device()");
  dispatch([&](auto method) {
    integrate_device_impl<typename decltype(method)::type>(
      ncells, y, rYsrc, rhoesrc, stats, dt);
  });
}

template <typename Method>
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
  const int reactor_type = m_reactor_type;
  const amrex::Real rtol = relTol;
  const RodasAtol atol = atol_values();
  // The queue: the fastest-moving cells first (rodas_activity), sorted on
  // the host
  amrex::Gpu::DeviceVector<int> v_order(ncells);
  int* order = v_order.data();
  if (m_order_cells && ncells > 1) {
    amrex::Gpu::DeviceVector<amrex::Real> v_key(ncells);
    amrex::Real* key = v_key.data();
    amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int c) noexcept {
      RodasCell d;
      load_cell(y, rYsrc, rhoesrc, c, d);
      key[c] = rodas_activity(d, rtol, atol, reactor_type);
    });
    std::vector<amrex::Real> h_key(ncells);
    amrex::Gpu::copy(
      amrex::Gpu::deviceToHost, v_key.begin(), v_key.end(), h_key.begin());
    const std::vector<int> h_order = order_by_key(h_key);
    amrex::Gpu::copy(
      amrex::Gpu::hostToDevice, h_order.begin(), h_order.end(),
      v_order.begin());
  } else {
    amrex::ParallelFor(
      ncells, [=] AMREX_GPU_DEVICE(int c) noexcept { order[c] = c; });
  }
  // The threads in flight, each with its matrix (interleaved: entry s of
  // thread t at A[s * nth + t]), within rodas.gpu_scratch_mb; each takes
  // cells until none are left. No more than the device holds at once
  // (AMReX's device properties; SYCL's are unknown, -1): the threads of a
  // later wave start once the first have emptied the queue, and would only
  // take memory
  const amrex::Long budget =
    static_cast<amrex::Long>(m_gpu_scratch_mb) * 1024 * 1024;
  const amrex::Long per_thread =
    static_cast<amrex::Long>(rodas_matrix_size()) * 2 * sizeof(amrex::Real);
  const amrex::Long resident =
    static_cast<amrex::Long>(amrex::Gpu::Device::numMultiProcessors()) *
    amrex::Gpu::Device::maxThreadsPerMultiProcessor();
  amrex::Long nth = std::min<amrex::Long>(ncells, budget / per_thread);
  if (resident > 0) {
    nth = std::min(nth, resident);
  }
  nth = std::max<amrex::Long>(1, nth);
  if (verbose > 1) {
    amrex::Print() << "ReactorRodas: " << nth << " threads in flight, "
                   << (nth * per_thread) / (1024 * 1024)
                   << " MiB of matrices\n";
  }
  amrex::Gpu::DeviceVector<amrex::Real> v_A(rodas_matrix_size() * nth);
  amrex::Gpu::DeviceVector<amrex::Real> v_J(rodas_matrix_size() * nth);
  amrex::Gpu::DeviceVector<int> v_counter(1, 0);
  amrex::Real* A = v_A.data();
  amrex::Real* Jk = v_J.data();
  const bool pi_control = m_pi_control;
  int* counter = v_counter.data();
  const int max_steps = m_max_steps;
  // The states stay cell first (y[c * neq + i]), not species first as
  // CVODE's vectors on GPUs (CYOrder): a thread reads its cell's once and
  // writes them once, and the queue hands the threads of a warp cells that
  // are not neighbours, so a cell's values together take the fewest cache
  // lines. The vectors a step works on are the thread's own arrays
  // (rodas_integrate), which CUDA and HIP interleave across a warp's
  // threads, and its matrices are interleaved here: both coalesce already.
  amrex::ParallelFor(nth, [=] AMREX_GPU_DEVICE(amrex::Long t) noexcept {
    const auto next = [=]() {
      const int c = amrex::Gpu::Atomic::Add(counter, 1);
      return c < ncells ? order[c] : -1;
    };
    const auto load = [=](const int c, RodasCell& d) {
      load_cell(y, rYsrc, rhoesrc, c, d);
    };
    const auto store =
      [=](const int c, const amrex::Real* yc, const RodasCellStats& sc) {
        const amrex::Long c0 = c;
        for (int i = 0; i < neq; ++i) {
          y[c0 * neq + i] = yc[i];
        }
        stats[c] = sc;
      };
    rodas_integrate<Method, amrex::Real>(
      next, load, store, dt, reactor_type, rtol, atol, max_steps, pi_control,
      A + t, Jk + t, nth);
  });
  amrex::Gpu::streamSynchronize();
}

void
ReactorRodas::finish_device(
  Totals& tot,
  const int ncells,
  const RodasCellStats* d_stats,
  const amrex::Real* d_y) const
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
    finish_cell(tot, T, h_stats[c]);
  }
}
#endif

void
ReactorRodas::finish_cell(
  Totals& tot, const amrex::Real T, const RodasCellStats& s) const
{
  const long steps = s.steps;
  tot.steps_min = tot.ncells == 0 ? steps : std::min(tot.steps_min, steps);
  tot.steps_max = std::max(tot.steps_max, steps);
  ++tot.ncells;
  tot.steps += s.steps;
  tot.rejects += s.rejects;
  tot.zero_pivots += s.zero_pivots;
  tot.nfe += s.nfe;
  tot.nje += s.nje;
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

RodasAtol
ReactorRodas::atol_values() const
{
  // as utils::set_sundials_solver_tols: typical values set when the first is
  RodasAtol atol;
  for (int i = 0; i < NUM_SPECIES + 1; ++i) {
    atol[i] = m_typ_vals[0] > 0.0 ? m_typ_vals[i] * absTol : absTol;
  }
  return atol;
}

void
ReactorRodas::print_stats(const Totals& tot) const
{
  if (tot.ncells == 0) {
    return;
  }
  const auto mean = [&tot](const long v) {
    return static_cast<double>(v) / static_cast<double>(tot.ncells);
  };
  amrex::Print() << (m_method == Method::rodas4p2 ? "RODAS4P2" : "RODAS5P")
                 << " statistics over " << tot.ncells
                 << " cells (total, mean a cell):\n"
                 << "  steps                " << tot.steps << "  "
                 << mean(tot.steps) << " (min " << tot.steps_min << ", max "
                 << tot.steps_max << ")\n"
                 << "  error test failures  " << tot.rejects << "  "
                 << mean(tot.rejects) << "\n"
                 << "  zero pivots          " << tot.zero_pivots << "  "
                 << mean(tot.zero_pivots) << "\n"
                 << "  RHS evaluations      " << tot.nfe << "  "
                 << mean(tot.nfe) << "\n"
                 << "  Jacobian evaluations " << tot.nje << "  "
                 << mean(tot.nje) << "\n";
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
  Totals tot;
  constexpr int neq = NUM_SPECIES + 1;
#ifdef AMREX_USE_GPU
  // the data are on the host: to the device and back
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
  finish_device(tot, ncells, v_stats.data(), v_y.data());
#else
  const auto load = [&](const int c, RodasCell& d) {
    const amrex::Long c0 = c;
    std::copy_n(rY_in + c0 * neq, neq, d.y);
    std::copy_n(rYsrc_in + c0 * NUM_SPECIES, NUM_SPECIES, d.rYsrc);
    d.rhoesrc = rX_src_in[c];
  };
  const auto store =
    [&](const int c, const amrex::Real* y, const RodasCellStats& s) {
      std::copy_n(y, neq, rY_in + static_cast<amrex::Long>(c) * neq);
      rX_in[c] += dt_react * rX_src_in[c];
      finish_cell(tot, y[NUM_SPECIES], s);
    };
  integrate(ncells, load, store, dt_react);
#endif
  if (verbose > 1) {
    print_stats(tot);
  }
#ifdef MOD_REACTOR
  time += dt_react;
#else
  amrex::ignore_unused(time);
#endif
  return ncells > 0 ? static_cast<int>(tot.nfe / ncells) : 0;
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
  Totals tot;
#ifdef AMREX_USE_GPU
  // every cell of the box, as ReactorCvode on GPUs (the mask is not used)
  amrex::ignore_unused(mask);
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
  finish_device(tot, ncells, d_stats, v_y.data());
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
      finish_cell(tot, y[NUM_SPECIES], s);
    };
  const int ncells = static_cast<int>(cells.size());
  integrate(ncells, load, store, dt_react);
#endif
  if (verbose > 1) {
    print_stats(tot);
  }
#ifdef MOD_REACTOR
  time += dt_react;
#else
  amrex::ignore_unused(time);
#endif
  return ncells > 0 ? static_cast<int>(tot.nfe / ncells) : 0;
}

} // namespace pele::physics::reactions

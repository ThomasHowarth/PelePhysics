#include "DiagAverage.H"
#include "DiagFramePlane.H"
#include "PltFileManager.H"
#include "Utilities.H"

#include <AMReX_PlotFileUtil.H>
#include <AMReX_VisMF.H>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>

void
DiagAverage::init(const std::string& a_prefix, std::string_view a_diagName)
{
  DiagBase::init(a_prefix, a_diagName);
  AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
    m_filters.empty(), "DiagAverage " + a_prefix + ": filters are not used");

  amrex::ParmParse pp(a_prefix);
  amrex::Vector<std::string> fields;
  amrex::Vector<std::string> rmsFields;
  amrex::Vector<std::string> stressFields;
  amrex::Vector<std::string> covariances;
  pp.queryarr("field_names", fields);
  pp.queryarr("rms_field_names", rmsFields);
  pp.queryarr("reynolds_stress_fields", stressFields);
  pp.queryarr("covariances", covariances);
  pp.query("favre", m_favre);
  pp.query("density_name", m_densityName);
  for (const auto& f : expandSpecies(fields)) {
    fieldSlot(f);
  }
  // A second moment's fields are averaged too: their means are needed
  for (const auto& f : expandSpecies(rmsFields)) {
    addPair(f, f, true);
  }
  for (const auto& f : stressFields) {
    addPair(f, f, true);
  }
  for (int i = 0; i < static_cast<int>(stressFields.size()); ++i) {
    for (int j = i + 1; j < static_cast<int>(stressFields.size()); ++j) {
      addPair(stressFields[i], stressFields[j], false);
    }
  }
  for (const auto& c : covariances) {
    const auto colon = c.find(':');
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
      colon != std::string::npos && colon > 0 && colon + 1 < c.size(),
      "DiagAverage " + a_prefix + ": covariances are given as f:g, not " + c);
    addPair(c.substr(0, colon), c.substr(colon + 1), false);
  }
  AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
    !m_fields.empty(), "DiagAverage " + a_prefix + ": no fields to average");
  m_pairsD.resize(m_pairs.size());
  amrex::Gpu::copy(
    amrex::Gpu::hostToDevice, m_pairs.begin(), m_pairs.end(), m_pairsD.begin());

  pp.query("sample_int", m_sampleInt);
  pp.query("begin_time", m_beginTime);
  pp.query("checkpoint_int", m_checkpointInt);
  pp.query("restart_file", m_restartFile);
  AMREX_ALWAYS_ASSERT(m_sampleInt > 0);

  pp.queryarr("average_directions", m_avgDirs);
  pp.query("azimuthal_axis", m_axis);
  for (const int d : m_avgDirs) {
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
      d >= 0 && d < AMREX_SPACEDIM,
      "DiagAverage " + a_prefix + ": average_directions out of range");
  }
  std::sort(m_avgDirs.begin(), m_avgDirs.end());
  AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
    std::adjacent_find(m_avgDirs.begin(), m_avgDirs.end()) == m_avgDirs.end(),
    "DiagAverage " + a_prefix + ": a direction given twice");

  if (m_axis >= 0) {
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
      AMREX_SPACEDIM == 3 && m_axis < 3 && m_avgDirs.empty(),
      "DiagAverage " + a_prefix +
        ": azimuthal_axis needs a 3D run and no average_directions");
    m_reduction = Reduction::Azimuthal;
    pp.getarr("center", m_center);
    AMREX_ALWAYS_ASSERT(m_center.size() == AMREX_SPACEDIM);
    pp.query("rmax", m_rmax);
    pp.query("nr", m_nr);
  } else if (m_avgDirs.size() == AMREX_SPACEDIM - 1) {
    m_reduction = Reduction::Line;
  } else if (!m_avgDirs.empty()) {
    // Only left in 3D: one direction of three
    m_reduction = Reduction::Plane;
  } else {
    m_reduction = Reduction::None;
  }
  AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
    static_cast<int>(m_avgDirs.size()) < AMREX_SPACEDIM,
    "DiagAverage " + a_prefix + ": cannot average along every direction");
}

int
DiagAverage::fieldSlot(const std::string& a_field)
{
  const auto it = std::find(m_fields.begin(), m_fields.end(), a_field);
  if (it != m_fields.end()) {
    return static_cast<int>(it - m_fields.begin());
  }
  m_fields.push_back(a_field);
  return static_cast<int>(m_fields.size()) - 1;
}

void
DiagAverage::addPair(const std::string& a_f, const std::string& a_g, bool a_rms)
{
  int a = fieldSlot(a_f);
  int b = fieldSlot(a_g);
  if (a > b) {
    std::swap(a, b);
  }
  // Each pair once: an rms and a covariance of f:f are the same moment
  for (const auto& pr : m_pairs) {
    if (pr.a == a && pr.b == b) {
      return;
    }
  }
  m_pairs.push_back({a, b, a_rms && a == b});
}

void
DiagAverage::addVars(amrex::Vector<std::string>& a_varList)
{
  DiagBase::addVars(a_varList);
  a_varList.insert(a_varList.end(), m_fields.begin(), m_fields.end());
  if (m_favre) {
    a_varList.push_back(m_densityName);
  }
}

bool
DiagAverage::sampleDue(amrex::Real a_time, int a_nstep) const
{
  return a_time >= m_beginTime && a_nstep % m_sampleInt == 0;
}

bool
DiagAverage::outputDue(amrex::Real a_time, int a_nstep) const
{
  if (m_interval > 0 && a_nstep % m_interval == 0) {
    return true;
  }
  // per: on the first call past each multiple of per (and the first call)
  return m_per > 0.0 &&
         (!m_haveOutputTime ||
          std::floor(a_time / m_per) > std::floor(m_lastOutputTime / m_per));
}

bool
DiagAverage::doDiag(const amrex::Real& a_time, int a_nstep)
{
  return sampleDue(a_time, a_nstep) || outputDue(a_time, a_nstep) ||
         (m_checkpointInt > 0 && a_nstep % m_checkpointInt == 0);
}

void
DiagAverage::processDiag(
  int a_nstep,
  const amrex::Real& a_time,
  const amrex::Vector<const amrex::MultiFab*>& a_state,
  const amrex::Vector<std::string>& a_stateVar)
{
  BL_PROFILE("DiagAverage::processDiag()");
  if (sampleDue(a_time, a_nstep)) {
    sample(a_time, a_state, a_stateVar);
  }

  if (outputDue(a_time, a_nstep)) {
    m_lastOutputTime = a_time;
    m_haveOutputTime = true;
    if (m_tSum > 0.0) {
      const std::string name = outputName(a_nstep, a_time);
      if (m_reduction == Reduction::None) {
        writeBase(name, a_nstep, a_time);
      } else {
        writeReduced(name, a_nstep, a_time);
      }
    } else if (m_verbose > 0) {
      amrex::Print() << "DiagAverage " << m_diagfile
                     << ": no averaging window yet, nothing written\n";
    }
  }

  if (
    m_reduction != Reduction::None && m_checkpointInt > 0 &&
    a_nstep % m_checkpointInt == 0 && m_tSum > 0.0) {
    writeBase(outputName(a_nstep, a_time, "_chk"), a_nstep, a_time);
  }
}

void
DiagAverage::defineSums(const amrex::Vector<const amrex::MultiFab*>& a_state)
{
  AMREX_ALWAYS_ASSERT(static_cast<int>(a_state.size()) >= m_nAvgLevels);
  const int ncomp = numComps();
  m_sums.resize(m_nAvgLevels);
  for (int lev = 0; lev < m_nAvgLevels; ++lev) {
    const auto& ba = a_state[lev]->boxArray();
    const auto& dm = a_state[lev]->DistributionMap();
    if (!m_sums[lev].ok()) {
      m_sums[lev].define(ba, dm, ncomp, 0);
      m_sums[lev].setVal(0.0);
    } else if (
      m_sums[lev].boxArray() != ba || m_sums[lev].DistributionMap() != dm) {
      // The base level covers the domain whatever its boxes: a copy keeps
      // the sums. (A finer averaging level would need its new cells
      // interpolated from the level below.)
      AMREX_ALWAYS_ASSERT(lev == 0);
      amrex::MultiFab remapped(ba, dm, ncomp, 0);
      remapped.ParallelCopy(m_sums[lev], 0, 0, ncomp);
      m_sums[lev] = std::move(remapped);
    }
  }
}

const amrex::MultiFab&
DiagAverage::volume(
  int a_lev,
  const amrex::BoxArray& a_grids,
  const amrex::DistributionMapping& a_dmap) const
{
  if (a_lev >= static_cast<int>(m_volumes.size())) {
    m_volumes.resize(a_lev + 1);
  }
  amrex::MultiFab& vol = m_volumes[a_lev];
  if (
    !vol.ok() || vol.boxArray() != a_grids || vol.DistributionMap() != a_dmap) {
    vol = fluidVolume(a_lev, a_grids, a_dmap);
  }
  return vol;
}

void
DiagAverage::sample(
  amrex::Real a_time,
  const amrex::Vector<const amrex::MultiFab*>& a_state,
  const amrex::Vector<std::string>& a_stateVar)
{
  BL_PROFILE("DiagAverage::sample()");
  defineSums(a_state);

  if (!m_started) {
    // The first sample starts the clock (or, after a restart, restarts it)
    if (m_restartFile.empty()) {
      m_tStart = a_time;
    } else {
      restart(m_restartFile);
      if (std::abs(a_time - m_tLast) > 1e-12 * std::abs(a_time)) {
        amrex::Print() << "DiagAverage " << m_diagfile
                       << ": restarting the averages at t = " << a_time
                       << ", their last sample was at t = " << m_tLast
                       << "; the time in between is left out\n";
      }
    }
    m_tLast = a_time;
    m_started = true;
    return;
  }
  const amrex::Real dt = a_time - m_tLast;
  if (dt <= 0.0) {
    return; // the same time again (or a step back): nothing to add
  }

  // From the finest level down, the sampled terms of each running sum (w,
  // w f and w f g per unit time, w = rho with favre, else 1) formed on each
  // level, then replaced by the finer level's average where it covers it. A
  // covered cell then holds the fine cells' average of each term, second
  // moments included: they keep the fluctuations between the fine cells
  // under it, rather than being the products of its averaged-down fields.
  const auto indices = fieldIndices(m_fields, a_stateVar);
  const int* idx = indices.data();
  const int iRho = m_favre ? getFieldIndex(m_densityName, a_stateVar) : -1;
  const Moments mom = moments(m_pairsD.data());
  const int nC = mom.numComps();
  amrex::MultiFab fine; // the level above's terms
  for (int lev = static_cast<int>(a_state.size()) - 1; lev >= 0; --lev) {
    const amrex::MultiFab& state = *a_state[lev];
    amrex::MultiFab terms(state.boxArray(), state.DistributionMap(), nC, 0);
    auto const& tarrs = terms.arrays();
    auto const& sarrs = state.const_arrays();
    amrex::ParallelFor(
      terms, [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept {
        auto const& st = sarrs[box_no];
        auto const& t = tarrs[box_no];
        mom.terms(
          [&](int n) { return st(i, j, k, idx[n]); },
          iRho >= 0 ? st(i, j, k, iRho) : amrex::Real(1.0),
          [&](int c, amrex::Real v) { t(i, j, k, c) = v; });
      });
    if (fine.ok()) {
      averageDown(
        fine, volume(lev + 1, fine.boxArray(), fine.DistributionMap()), terms,
        lev + 1, nC);
    }
    if (lev < m_nAvgLevels) {
      amrex::MultiFab::Saxpy(m_sums[lev], dt, terms, 0, 0, nC, 0);
    }
    fine = std::move(terms);
  }
  amrex::Gpu::streamSynchronize();
  m_tSum += dt;
  m_tLast = a_time;
  ++m_nSamples;
}

amrex::Vector<std::string>
DiagAverage::baseNames() const
{
  // The Favre statistics are named apart, so that a restart cannot mix them
  // up with Reynolds ones
  const std::string pre = m_favre ? "favre_" : "";
  amrex::Vector<std::string> names;
  if (m_favre) {
    names.push_back("mean_" + m_densityName);
  }
  for (const auto& f : m_fields) {
    names.push_back((m_favre ? pre : std::string("mean_")) + f);
  }
  for (const auto& pr : m_pairs) {
    names.push_back(
      pr.rms ? pre + "rms_" + m_fields[pr.a]
             : pre + "cov_" + m_fields[pr.a] + "_" + m_fields[pr.b]);
  }
  return names;
}

amrex::MultiFab
DiagAverage::baseAverages() const
{
  AMREX_ALWAYS_ASSERT(!m_sums.empty() && m_tSum > 0.0);
  const amrex::MultiFab& sums = m_sums[0];
  const Moments mom = moments(m_pairsD.data());
  amrex::MultiFab avg(
    sums.boxArray(), sums.DistributionMap(), mom.numComps(), 0);
  const amrex::Real invT = 1.0 / m_tSum;
  auto const& aarrs = avg.arrays();
  auto const& sarrs = sums.const_arrays();
  amrex::ParallelFor(
    avg, [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept {
      mom.stats(
        1.0, [&](int c) { return sarrs[box_no](i, j, k, c) * invT; },
        [&](int c, amrex::Real v) { aarrs[box_no](i, j, k, c) = v; });
    });
  amrex::Gpu::streamSynchronize();
  return avg;
}

namespace {
// The bin of a base-level cell in a reduction to at most two dimensions,
// -1 when it falls in none (beyond rmax)
struct BinMap
{
  DiagAverage::Reduction mode{DiagAverage::Reduction::None};
  int a{0}; // kept direction (Plane, Line), axis (Azimuthal)
  int b{0}; // second kept direction (Plane)
  int p{0}; // radial directions (Azimuthal)
  int q{0};
  int na{0}; // bins along the first output dimension
  amrex::IntVect lo;
  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> plo{};
  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> dx{};
  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> center{};
  amrex::Real dr{1.0};

  // Azimuthal: add a_f(bin, fraction) for each ring the cell's
  // cross-section overlaps, with the fraction of its area inside the ring
  // (exact: the area of the cell inside the circle of the ring's outer
  // radius less that inside its inner radius). Each cell is then spread over
  // the rings by its overlap, which binning by the cell centre (all of the
  // cell in one ring) is not: that gives jagged profiles where few cells
  // fall in each ring, as near the axis.
  template <typename F>
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
  forEachRing(const amrex::IntVect& iv, const F& a_f) const noexcept
  {
    const amrex::Real p0 = plo[p] + iv[p] * dx[p];
    const amrex::Real p1 = p0 + dx[p];
    const amrex::Real q0 = plo[q] + iv[q] * dx[q];
    const amrex::Real q1 = q0 + dx[q];
    // Nearest and farthest distances of the cell from the axis
    const amrex::Real np =
      amrex::max(amrex::max(p0 - center[p], center[p] - p1), amrex::Real(0.0));
    const amrex::Real nq =
      amrex::max(amrex::max(q0 - center[q], center[q] - q1), amrex::Real(0.0));
    const amrex::Real fp =
      amrex::max(std::abs(p0 - center[p]), std::abs(p1 - center[p]));
    const amrex::Real fq =
      amrex::max(std::abs(q0 - center[q]), std::abs(q1 - center[q]));
    const int ilo = static_cast<int>(std::sqrt(np * np + nq * nq) / dr);
    const int ihi =
      amrex::min(static_cast<int>(std::sqrt(fp * fp + fq * fq) / dr), na - 1);
    const amrex::Real invArea = 1.0 / (dx[p] * dx[q]);
    const int axial = na * (iv[a] - lo[a]);
    auto inside = [&](amrex::Real r) {
      return r > 0.0
               ? pele::physics::utilities::rectangle_circle_intersection_area(
                   p0, p1, q0, q1, center[p], center[q], r)
               : amrex::Real(0.0);
    };
    amrex::Real below = inside(ilo * dr);
    for (int ir = ilo; ir <= ihi; ++ir) {
      const amrex::Real within = inside((ir + 1) * dr);
      const amrex::Real frac = (within - below) * invArea;
      below = within;
      if (frac > 0.0) {
        a_f(ir + axial, frac);
      }
    }
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE int
  operator()(const amrex::IntVect& iv) const noexcept
  {
    switch (mode) {
    case DiagAverage::Reduction::Plane:
      return (iv[a] - lo[a]) + na * (iv[b] - lo[b]);
    case DiagAverage::Reduction::Line:
      return iv[a] - lo[a];
    default:
      return -1;
    }
  }
};
} // namespace

DiagAverage::Reduced
DiagAverage::reduce() const
{
  BL_PROFILE("DiagAverage::reduce()");
  AMREX_ALWAYS_ASSERT(
    m_reduction != Reduction::None && !m_sums.empty() && m_tSum > 0.0);
  const amrex::Geometry& geom = m_geoms[0];
  const amrex::Box& domain = geom.Domain();

  BinMap map;
  map.mode = m_reduction;
  map.lo = domain.smallEnd();
  map.plo = geom.ProbLoArray();
  map.dx = geom.CellSizeArray();
  Reduced out;
  auto centres = [&](int a_dir) {
    amrex::Vector<amrex::Real> c(domain.length(a_dir));
    for (int i = 0; i < c.size(); ++i) {
      c[i] = geom.CellCenter(domain.smallEnd(a_dir) + i, a_dir);
    }
    return c;
  };
  const amrex::Vector<int> kept = keptDirs();
  if (m_reduction == Reduction::Plane) {
    map.a = kept[0];
    map.b = kept[1];
    out.coordsA = centres(kept[0]);
    out.coordsB = centres(kept[1]);
  } else if (m_reduction == Reduction::Line) {
    map.a = kept[0];
    out.coordsA = centres(kept[0]);
    out.coordsB = {0.0};
  } else {
    map.a = m_axis;
    map.p = (m_axis + 1) % 3;
    map.q = (m_axis + 2) % 3;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
      map.center[d] = m_center[d];
    }
    amrex::Real rmax = m_rmax;
    if (rmax <= 0.0) {
      // The farthest corner of the domain, across the axis
      const amrex::Real hp = amrex::max(
        std::abs(geom.ProbLo(map.p) - m_center[map.p]),
        std::abs(geom.ProbHi(map.p) - m_center[map.p]));
      const amrex::Real hq = amrex::max(
        std::abs(geom.ProbLo(map.q) - m_center[map.q]),
        std::abs(geom.ProbHi(map.q) - m_center[map.q]));
      rmax = std::sqrt(hp * hp + hq * hq);
    }
    int nr = m_nr;
    if (nr <= 0) {
      nr = static_cast<int>(std::ceil(
        rmax / amrex::min(geom.CellSize(map.p), geom.CellSize(map.q))));
    }
    map.dr = rmax / nr;
    out.coordsA.resize(nr);
    for (int i = 0; i < nr; ++i) {
      out.coordsA[i] = (i + 0.5) * map.dr;
    }
    out.coordsB = centres(m_axis);
  }
  out.na = static_cast<int>(out.coordsA.size());
  out.nb = static_cast<int>(out.coordsB.size());
  map.na = out.na;
  const int nbins = out.na * out.nb;

  // Per bin, the fluid volume then the volume integral of each time-averaged
  // sum
  const int nM = numComps();
  const amrex::MultiFab& sums = m_sums[0];
  const amrex::MultiFab& vol =
    volume(0, sums.boxArray(), sums.DistributionMap());
  amrex::Gpu::DeviceVector<amrex::Real> acc(
    static_cast<std::size_t>(nbins) * (nM + 1), 0.0);
  amrex::Real* acc_p = acc.data();
  const amrex::Real invT = 1.0 / m_tSum;
  auto const& sarrs = sums.const_arrays();
  auto const& varrs = vol.const_arrays();
  amrex::ParallelFor(
    sums, [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept {
      const amrex::IntVect iv(AMREX_D_DECL(i, j, k));
      const amrex::Real w = varrs[box_no](i, j, k);
      if (w <= 0.0) {
        return;
      }
      auto add = [&](int a_bin, amrex::Real a_frac) {
        const amrex::Real wb = w * a_frac;
        amrex::Real* a = acc_p + static_cast<std::ptrdiff_t>(a_bin) * (nM + 1);
        amrex::HostDevice::Atomic::Add(a, wb);
        for (int n = 0; n < nM; ++n) {
          amrex::HostDevice::Atomic::Add(
            a + 1 + n, wb * sarrs[box_no](i, j, k, n) * invT);
        }
      };
      if (map.mode == DiagAverage::Reduction::Azimuthal) {
        map.forEachRing(iv, add);
      } else if (const int bin = map(iv); bin >= 0) {
        add(bin, 1.0);
      }
    });
  amrex::Vector<amrex::Real> host(acc.size());
  amrex::Gpu::copy(
    amrex::Gpu::deviceToHost, acc.begin(), acc.end(), host.begin());
  amrex::ParallelDescriptor::ReduceRealSum(
    host.data(), static_cast<int>(host.size()));

  out.names = baseNames();
  out.values.assign(
    static_cast<std::size_t>(nbins) * nM,
    std::numeric_limits<amrex::Real>::quiet_NaN());
  out.volume.resize(nbins);
  const Moments mom = moments(m_pairs.data());
  for (int bin = 0; bin < nbins; ++bin) {
    const amrex::Real* a = &host[static_cast<std::size_t>(bin) * (nM + 1)];
    out.volume[bin] = a[0];
    if (a[0] > 0.0) {
      mom.stats(
        a[0], [&](int c) { return a[1 + c]; },
        [&](int c, amrex::Real v) {
          out.values[static_cast<std::size_t>(c) * nbins + bin] = v;
        });
    }
  }
  return out;
}

void
DiagAverage::writeInfo(std::ostream& a_os, const std::string& a_comment) const
{
  a_os << std::setprecision(17);
  a_os << a_comment << "DiagAverage\n";
  a_os << a_comment << "t_start " << m_tStart << "\n";
  a_os << a_comment << "t_last " << m_tLast << "\n";
  a_os << a_comment << "window " << m_tSum << "\n";
  a_os << a_comment << "samples " << m_nSamples << "\n";
  if (m_reduction == Reduction::Azimuthal) {
    a_os << a_comment << "azimuthal_axis " << m_axis << "\n";
    a_os << a_comment << "center";
    for (const auto c : m_center) {
      a_os << " " << c;
    }
    a_os << "\n";
  } else if (!m_avgDirs.empty()) {
    a_os << a_comment << "average_directions";
    for (const int d : m_avgDirs) {
      a_os << " " << d;
    }
    a_os << "\n";
  }
}

void
DiagAverage::writeBase(
  const std::string& a_name, int a_nstep, amrex::Real a_time) const
{
  const amrex::MultiFab avg = baseAverages();
  amrex::WriteSingleLevelPlotfile(
    a_name, avg, baseNames(), m_geoms[0], a_time, a_nstep);
  if (amrex::ParallelDescriptor::IOProcessor()) {
    std::ofstream info(a_name + "/AverageInfo");
    writeInfo(info, "");
  }
  amrex::ParallelDescriptor::Barrier();
}

amrex::Vector<int>
DiagAverage::keptDirs() const
{
  amrex::Vector<int> kept;
  for (int d = 0; d < AMREX_SPACEDIM; ++d) {
    if (std::find(m_avgDirs.begin(), m_avgDirs.end(), d) == m_avgDirs.end()) {
      kept.push_back(d);
    }
  }
  return kept;
}

void
DiagAverage::writeReduced(
  const std::string& a_name, int a_nstep, amrex::Real a_time) const
{
  const Reduced red = reduce();
  const int nbins = red.na * red.nb;
  const int ncomp = static_cast<int>(red.names.size());

  if (m_reduction == Reduction::Line) {
    if (amrex::ParallelDescriptor::IOProcessor()) {
      std::ofstream dat(a_name + ".dat");
      writeInfo(dat, "# ");
      dat << "# time " << a_time << "\n# step " << a_nstep << "\n";
      dat << "# coord: cell centres along direction " << keptDirs()[0] << "\n";
      dat << "# coord";
      for (const auto& n : red.names) {
        dat << " " << n;
      }
      dat << "\n";
      for (int i = 0; i < red.na; ++i) {
        dat << red.coordsA[i];
        for (int n = 0; n < ncomp; ++n) {
          dat << " " << red.values[static_cast<std::size_t>(n) * nbins + i];
        }
        dat << "\n";
      }
    }
    amrex::ParallelDescriptor::Barrier();
    return;
  }

#if AMREX_SPACEDIM == 3
  // A 2D plotfile: the bins as an (na, nb, 1) box, written by
  // DiagFramePlane's 2D writer, which drops the third dimension
  const amrex::Box box(
    amrex::IntVect(0), amrex::IntVect(red.na - 1, red.nb - 1, 0));
  const amrex::Real dA =
    red.na > 1 ? red.coordsA[1] - red.coordsA[0] : 2.0 * red.coordsA[0];
  const amrex::Real dB = red.nb > 1 ? red.coordsB[1] - red.coordsB[0] : 1.0;
  const amrex::RealBox rb(
    {red.coordsA[0] - 0.5 * dA, red.coordsB[0] - 0.5 * dB, 0.0},
    {red.coordsA.back() + 0.5 * dA, red.coordsB.back() + 0.5 * dB, dB});
  // (r, axial) is the RZ layout: readers then weight the cells by r
  const int coord = m_reduction == Reduction::Azimuthal ? 1 : 0;
  const amrex::Array<int, 3> notPeriodic{0, 0, 0};
  const amrex::Geometry geom(box, rb, coord, notPeriodic);
  amrex::BoxArray ba(box);
  ba.maxSize(64);
  const amrex::DistributionMapping dm(ba);
  amrex::MultiFab mf(ba, dm, ncomp, 0);
  amrex::Gpu::DeviceVector<amrex::Real> vals(red.values.size());
  amrex::Gpu::copy(
    amrex::Gpu::hostToDevice, red.values.begin(), red.values.end(),
    vals.begin());
  const amrex::Real* vals_p = vals.data();
  const int na = red.na;
  auto const& marrs = mf.arrays();
  amrex::ParallelFor(
    mf, amrex::IntVect(0), ncomp,
    [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k, int n) noexcept {
      marrs[box_no](i, j, k, n) =
        vals_p[static_cast<std::ptrdiff_t>(n) * nbins + i + na * j];
    });
  amrex::Gpu::streamSynchronize();

  DiagFramePlane::Write2DPlotfile(
    a_name, 1, {&mf}, red.names, {geom}, a_time, {a_nstep}, {},
    amrex::min(256, amrex::ParallelDescriptor::NProcs()),
    [&](const std::string& a_dir) {
      std::ofstream info(a_dir + "/AverageInfo");
      writeInfo(info, "");
    });
  amrex::ParallelDescriptor::Barrier();
#else
  amrex::ignore_unused(a_name, a_nstep, a_time, nbins, ncomp);
  amrex::Abort("DiagAverage: 2D reductions need a 3D run");
#endif
}

void
DiagAverage::restart(const std::string& a_plotfile)
{
  pele::physics::pltfilemanager::PltFileManager pf(a_plotfile);
  AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
    pf.getGeom(0).Domain() == m_geoms[0].Domain(),
    "DiagAverage: restart_file " + a_plotfile +
      " is not on the base level's domain");

  // The averaging window
  amrex::Vector<char> buffer;
  amrex::ParallelDescriptor::ReadAndBcastFile(
    a_plotfile + "/AverageInfo", buffer);
  std::istringstream is(buffer.dataPtr());
  const std::map<std::string, amrex::Real*> window{
    {"t_start", &m_tStart}, {"t_last", &m_tLast}, {"window", &m_tSum}};
  std::string key;
  while (is >> key) {
    if (const auto it = window.find(key); it != window.end()) {
      is >> *it->second;
    } else if (key == "samples") {
      is >> m_nSamples;
    }
  }
  AMREX_ALWAYS_ASSERT(m_tSum > 0.0);

  // The averages, then back to running sums
  const auto vars = pf.getVariableList();
  const auto names = baseNames();
  amrex::MultiFab& sums = m_sums[0];
  for (int n = 0; n < static_cast<int>(names.size()); ++n) {
    const auto it = std::find(vars.begin(), vars.end(), names[n]);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
      it != vars.end(),
      "DiagAverage: " + names[n] + " not in restart_file " + a_plotfile);
    amrex::MultiFab comp;
    pf.readPlotFileComponents(0, static_cast<int>(it - vars.begin()), 1, comp);
    sums.ParallelCopy(comp, 0, n, 1);
  }
  // Back to the running sums, per cell
  const Moments mom = moments(m_pairsD.data());
  const amrex::Real T = m_tSum;
  auto const& sarrs = sums.arrays();
  amrex::ParallelFor(
    sums, [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept {
      auto const& s = sarrs[box_no];
      mom.unstats(T, [&](int c) -> amrex::Real& { return s(i, j, k, c); });
    });
  amrex::Gpu::streamSynchronize();
  if (m_verbose > 0) {
    amrex::Print() << "DiagAverage " << m_diagfile << ": restarted from "
                   << a_plotfile << ", window " << m_tSum
                   << " from t = " << m_tStart << "\n";
  }
}

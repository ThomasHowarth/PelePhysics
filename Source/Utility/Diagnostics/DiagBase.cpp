#include "DiagBase.H"
#include "AMReX_MultiFabUtil.H"
#include "mechanism.H"
#ifdef AMREX_USE_EB
#include "AMReX_EB2.H"
#endif

#include <cmath>
#include <limits>

void
DiagBase::init(const std::string& a_prefix, std::string_view a_diagName)
{
  amrex::ParmParse pp(a_prefix);

  // IO
  pp.query("int", m_interval);
  pp.query("per", m_per);
  m_diagfile = a_diagName;
  pp.query("file", m_diagfile);
  AMREX_ASSERT(m_interval > 0 || m_per > 0.0);

  // Filters
  amrex::Vector<std::string> filterNames;
  pp.queryarr("filters", filterNames);
  m_filters.resize(filterNames.size());
  for (int n = 0; n < filterNames.size(); ++n) {
    m_filters[n].init(a_prefix + "." + filterNames[n]);
  }
}

void
DiagBase::prepare(
  int a_nlevels,
  const amrex::Vector<amrex::Geometry>& a_geoms,
  const amrex::Vector<amrex::BoxArray>& /*a_grids*/,
  const amrex::Vector<amrex::DistributionMapping>& /*a_dmap*/,
  const amrex::Vector<std::string>& a_varNames)
{
  if (first_time) {
    // Move the filter data to the device
    amrex::Vector<DiagFilterData> hostFilterData;
    for (auto& filter : m_filters) {
      filter.setup(a_varNames);
      hostFilterData.push_back(filter.m_fdata);
    }
    m_filterData.resize(hostFilterData.size());
    amrex::Gpu::copy(
      amrex::Gpu::hostToDevice, hostFilterData.begin(), hostFilterData.end(),
      m_filterData.begin());
    first_time = false;
  }

  m_geoms.resize(a_nlevels);
  m_refRatio.resize(a_nlevels - 1);
  for (int lev = 0; lev < a_nlevels; lev++) {
    m_geoms[lev] = a_geoms[lev];
    if (lev > 0) {
      for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        m_refRatio[lev - 1][d] = static_cast<int>(
          std::lround(a_geoms[lev - 1].CellSize(d) / a_geoms[lev].CellSize(d)));
      }
    }
  }
}

namespace {
bool
hasEB()
{
#ifdef AMREX_USE_EB
  return amrex::EB2::TopIndexSpaceIfPresent() != nullptr;
#else
  return false;
#endif
}

// Fill a_vfrac (and its ghost cells) with the EB volume fraction (an EB must
// be present)
void
fillVolumeFraction(const amrex::Geometry& a_geom, amrex::MultiFab& a_vfrac)
{
#ifdef AMREX_USE_EB
  amrex::EB2::TopIndexSpace()->getLevel(a_geom).fillVolFrac(a_vfrac, a_geom);
#else
  amrex::ignore_unused(a_geom, a_vfrac);
#endif
}
} // namespace

std::string
DiagBase::outputName(
  int a_nstep, amrex::Real a_time, const std::string& a_suffix) const
{
  const std::string prefix = m_diagfile + a_suffix;
  std::string name;
  if (m_interval > 0) {
    name = amrex::Concatenate(prefix, a_nstep, 6);
  }
  if (m_per > 0.0) {
    name = prefix + std::to_string(a_time);
  }
  return name;
}

amrex::Vector<std::string>
DiagBase::expandSpecies(const amrex::Vector<std::string>& a_names)
{
  amrex::Vector<std::string> species;
  CKSYMS_STR(species);
  amrex::Vector<std::string> out;
  for (const auto& name : a_names) {
    // "(*)", not a bare '*': species names such as CH2* contain one
    const std::string token = "(*)";
    if (name.find(token) == std::string::npos) {
      out.push_back(name);
      continue;
    }
    for (const auto& sp : species) {
      const std::string with = "(" + sp + ")";
      std::string expanded = name;
      for (auto pos = expanded.find(token); pos != std::string::npos;
           pos = expanded.find(token, pos + with.size())) {
        expanded.replace(pos, token.size(), with);
      }
      out.push_back(expanded);
    }
  }
  return out;
}

amrex::Gpu::DeviceVector<int>
DiagBase::fieldIndices(
  const amrex::Vector<std::string>& a_names,
  const amrex::Vector<std::string>& a_varList)
{
  amrex::Vector<int> indices;
  for (const auto& name : a_names) {
    indices.push_back(getFieldIndex(name, a_varList));
  }
  amrex::Gpu::DeviceVector<int> indices_d(indices.size());
  amrex::Gpu::copy(
    amrex::Gpu::hostToDevice, indices.begin(), indices.end(),
    indices_d.begin());
  return indices_d;
}

void
DiagBase::checkLevel(int a_lev) const
{
  AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
    a_lev >= 0 && a_lev < static_cast<int>(m_geoms.size()),
    "Diagnostics: level not set up by DiagBase::prepare");
}

amrex::iMultiFab
DiagBase::coveredMask(
  int a_lev,
  const amrex::BoxArray& a_grids,
  const amrex::DistributionMapping& a_dmap,
  const amrex::BoxArray* a_fineGrids,
  int a_nGrow,
  const amrex::MultiFab* a_vfrac) const
{
  checkLevel(a_lev);
  const amrex::Geometry& geom = m_geoms[a_lev];
  amrex::iMultiFab mask;
  if (a_fineGrids != nullptr) {
    checkLevel(a_lev + 1);
    mask = amrex::makeFineMask(
      a_grids, a_dmap, amrex::IntVect(a_nGrow), *a_fineGrids, m_refRatio[a_lev],
      geom.periodicity(), 1, 0);
  } else {
    mask.define(a_grids, a_dmap, 1, a_nGrow);
    mask.setVal(1);
  }

  amrex::MultiFab vfracLocal;
  if (a_vfrac == nullptr) {
    if (!hasEB()) {
      return mask;
    }
    vfracLocal.define(a_grids, a_dmap, 1, a_nGrow);
    fillVolumeFraction(geom, vfracLocal);
    a_vfrac = &vfracLocal;
  }
  AMREX_ALWAYS_ASSERT(a_vfrac->nGrowVect().allGE(amrex::IntVect(a_nGrow)));
  auto const& marrs = mask.arrays();
  auto const& vfarrs = a_vfrac->const_arrays();
  amrex::ParallelFor(
    mask, amrex::IntVect(a_nGrow),
    [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept {
      if (vfarrs[box_no](i, j, k) <= 0.0) {
        marrs[box_no](i, j, k) = 0;
      }
    });
  amrex::Gpu::streamSynchronize();
  return mask;
}

void
DiagBase::applyFilters(
  amrex::iMultiFab& a_mask,
  const amrex::MultiFab& a_data,
  int a_firstFilterComp) const
{
  const int nFilters = static_cast<int>(m_filters.size());
  if (nFilters == 0) {
    return;
  }
  AMREX_ALWAYS_ASSERT(a_data.nGrowVect().allGE(a_mask.nGrowVect()));
  AMREX_ALWAYS_ASSERT(
    a_firstFilterComp < 0 || a_firstFilterComp + nFilters <= a_data.nComp());
  auto const& marrs = a_mask.arrays();
  auto const& darrs = a_data.const_arrays();
  const auto* fdata_p = m_filterData.data();
  amrex::ParallelFor(
    a_mask, a_mask.nGrowVect(),
    [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept {
      for (int f = 0; f < nFilters; ++f) {
        const int comp = a_firstFilterComp >= 0 ? a_firstFilterComp + f
                                                : fdata_p[f].m_filterVarIdx;
        const amrex::Real v = darrs[box_no](i, j, k, comp);
        if (v < fdata_p[f].m_low_val || v > fdata_p[f].m_high_val) {
          marrs[box_no](i, j, k) = 0;
        }
      }
    });
  amrex::Gpu::streamSynchronize();
}

amrex::Vector<DiagBase::LevelCells>
DiagBase::levelCells(const amrex::Vector<const amrex::MultiFab*>& a_state) const
{
  const int nlev = static_cast<int>(a_state.size());
  amrex::Vector<LevelCells> cells(nlev);
  for (int lev = 0; lev < nlev; ++lev) {
    checkLevel(lev);
    const amrex::MultiFab& state = *a_state[lev];
    const amrex::BoxArray& ba = state.boxArray();
    const amrex::DistributionMapping& dm = state.DistributionMap();
    amrex::MultiFab vfrac;
    if (hasEB()) {
      vfrac.define(ba, dm, 1, 0);
      fillVolumeFraction(m_geoms[lev], vfrac);
    }

    cells[lev].mask = coveredMask(
      lev, ba, dm, lev + 1 < nlev ? &a_state[lev + 1]->boxArray() : nullptr, 0,
      vfrac.ok() ? &vfrac : nullptr);
    applyFilters(cells[lev].mask, state);

    cells[lev].volume = fluidVolume(lev, ba, dm, vfrac.ok() ? &vfrac : nullptr);
  }
  return cells;
}

amrex::MultiFab
DiagBase::fluidVolume(
  int a_lev,
  const amrex::BoxArray& a_grids,
  const amrex::DistributionMapping& a_dmap,
  const amrex::MultiFab* a_vfrac) const
{
  checkLevel(a_lev);
  // Geometric volume (accounts for 2D-RZ) times the volume fraction
  amrex::MultiFab volume(a_grids, a_dmap, 1, 0);
  m_geoms[a_lev].GetVolume(volume);
  amrex::MultiFab vfracLocal;
  if (a_vfrac == nullptr && hasEB()) {
    vfracLocal.define(a_grids, a_dmap, 1, 0);
    fillVolumeFraction(m_geoms[a_lev], vfracLocal);
    a_vfrac = &vfracLocal;
  }
  if (a_vfrac != nullptr) {
    amrex::MultiFab::Multiply(volume, *a_vfrac, 0, 0, 1, 0);
  }
  return volume;
}

void
DiagBase::averageDown(
  const amrex::MultiFab& a_fine,
  const amrex::MultiFab& a_fineVol,
  amrex::MultiFab& a_crse,
  int a_fineLev,
  int a_ncomp) const
{
  checkLevel(a_fineLev);
  const amrex::IntVect ratio = m_refRatio[a_fineLev - 1];
  // The coarse cells under the fine level, on the fine level's ranks
  amrex::MultiFab crse(
    amrex::coarsen(a_fine.boxArray(), ratio), a_fine.DistributionMap(), a_ncomp,
    0);
  auto const& carrs = crse.arrays();
  auto const& farrs = a_fine.const_arrays();
  auto const& varrs = a_fineVol.const_arrays();
  amrex::ParallelFor(
    crse, amrex::IntVect(0), a_ncomp,
    [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k, int n) noexcept {
      const amrex::IntVect lo = amrex::IntVect(AMREX_D_DECL(i, j, k)) * ratio;
      const amrex::Box children(lo, lo + ratio - 1);
      amrex::Real sum = 0.0;
      amrex::Real wsum = 0.0;
      amrex::Real plain = 0.0;
      amrex::Loop(children, [&](int ii, int jj, int kk) noexcept {
        const amrex::Real w = varrs[box_no](ii, jj, kk);
        const amrex::Real v = farrs[box_no](ii, jj, kk, n);
        sum += w * v;
        wsum += w;
        plain += v;
      });
      const auto count = static_cast<amrex::Real>(children.numPts());
      // Covered by the EB everywhere: the plain average, as meaningless
      // as the coarse cell's own value
      carrs[box_no](i, j, k, n) = wsum > 0.0 ? sum / wsum : plain / count;
    });
  a_crse.ParallelCopy(crse, 0, 0, a_ncomp);
}

std::pair<amrex::Real, amrex::Real>
DiagBase::maskedMinMax(
  const amrex::Vector<const amrex::MultiFab*>& a_state,
  const amrex::Vector<LevelCells>& a_cells,
  int a_comp)
{
  amrex::Real vmin = std::numeric_limits<amrex::Real>::max();
  amrex::Real vmax = std::numeric_limits<amrex::Real>::lowest();
  for (int lev = 0; lev < static_cast<int>(a_state.size()); ++lev) {
    auto const& sarrs = a_state[lev]->const_arrays();
    auto const& marrs = a_cells[lev].mask.const_arrays();
    const auto mm = amrex::ParReduce(
      amrex::TypeList<amrex::ReduceOpMin, amrex::ReduceOpMax>{},
      amrex::TypeList<amrex::Real, amrex::Real>{}, *a_state[lev],
      amrex::IntVect(0),
      [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept
        -> amrex::GpuTuple<amrex::Real, amrex::Real> {
        if (marrs[box_no](i, j, k) == 0) {
          return {
            std::numeric_limits<amrex::Real>::max(),
            std::numeric_limits<amrex::Real>::lowest()};
        }
        const amrex::Real v = sarrs[box_no](i, j, k, a_comp);
        return {v, v};
      });
    vmin = amrex::min(vmin, amrex::get<0>(mm));
    vmax = amrex::max(vmax, amrex::get<1>(mm));
  }
  amrex::Real mm[2] = {-vmin, vmax};
  amrex::ParallelDescriptor::ReduceRealMax(mm, 2);
  return {-mm[0], mm[1]};
}

bool
DiagBase::doDiag(const amrex::Real& /*a_time*/, int a_nstep)
{
  // TODO: using a_time (per)
  return m_interval > 0 && a_nstep % m_interval == 0;
}

void
DiagBase::addVars(amrex::Vector<std::string>& a_varList)
{
  for (const auto& filter : m_filters) {
    a_varList.push_back(filter.m_filterVar);
  }
}

int
DiagBase::getFieldIndex(
  const std::string& a_field, const amrex::Vector<std::string>& a_varList)
{
  for (int n{0}; n < a_varList.size(); ++n) {
    if (a_varList[n] == a_field) {
      return n;
    }
  }
  amrex::Abort("Field : " + a_field + " wasn't found in available fields");
  return -1;
}

void
DiagBins::init(const amrex::ParmParse& a_pp)
{
  a_pp.get("nBins", nBins);
  AMREX_ASSERT(nBins > 0);
  fromData = !DiagFilter::queryRange(a_pp, "range", low, high);
}

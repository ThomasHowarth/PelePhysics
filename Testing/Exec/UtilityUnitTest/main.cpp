#include <AMReX.H>
#include <AMReX_Print.H>
#include "Utilities.H"
#include "Table.H"
#include "BlackBoxFunction.H"
#include "DiagSummary.H"
#include "DiagAverage.H"
#include "mechanism.H"

#include <cmath>
#include <cstdio>
#include <limits>
#include <fstream>
#include <sstream>

namespace m2c = pele::physics::utilities::mks2cgs;
namespace c2m = pele::physics::utilities::cgs2mks;

namespace {
bool
close(amrex::Real a, amrex::Real b, amrex::Real rtol = 1e-12)
{
  return std::abs(a - b) <= rtol * std::max(std::abs(a), std::abs(b));
}

// f = x + 2 and g = -3 at the cell centres
void
fillSummaryFields(amrex::MultiFab& a_mf, const amrex::Geometry& a_geom)
{
  const auto plo = a_geom.ProbLoArray();
  const auto dx = a_geom.CellSizeArray();
  auto const& arrs = a_mf.arrays();
  amrex::ParallelFor(
    a_mf, [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept {
      arrs[box_no](i, j, k, 0) = plo[0] + (i + 0.5) * dx[0] + 2.0;
      arrs[box_no](i, j, k, 1) = -3.0;
    });
  amrex::Gpu::streamSynchronize();
}

// DiagSummary on two levels: [0,1]^d at 16^d cells, refined by 2 on
// [1/4,3/4]^d, so that the extrema are on the coarse level and the fine
// level hides the coarse cells under it.
void
testDiagSummary()
{
  const amrex::RealBox rb(
    {AMREX_D_DECL(0.0, 0.0, 0.0)}, {AMREX_D_DECL(1.0, 1.0, 1.0)});
  const amrex::Array<int, AMREX_SPACEDIM> notPeriodic{AMREX_D_DECL(0, 0, 0)};
  const amrex::Box dom0(amrex::IntVect(0), amrex::IntVect(15));
  const amrex::Vector<amrex::Geometry> geoms{
    amrex::Geometry(dom0, rb, amrex::CoordSys::cartesian, notPeriodic),
    amrex::Geometry(
      amrex::refine(dom0, 2), rb, amrex::CoordSys::cartesian, notPeriodic)};
  amrex::Vector<amrex::BoxArray> grids{
    amrex::BoxArray(dom0),
    amrex::BoxArray(amrex::Box(amrex::IntVect(8), amrex::IntVect(23)))};
  amrex::Vector<amrex::DistributionMapping> dmaps;
  amrex::Vector<amrex::MultiFab> state(2);
  for (int lev = 0; lev < 2; ++lev) {
    grids[lev].maxSize(8);
    dmaps.emplace_back(grids[lev]);
    state[lev].define(grids[lev], dmaps[lev], 2, 0);
    fillSummaryFields(state[lev], geoms[lev]);
  }
  const auto statePtrs = amrex::GetVecOfConstPtrs(state);
  const amrex::Vector<std::string> vars{"f", "g"};

  amrex::ParmParse pp("summary_test");
  pp.add("int", 1);
  pp.addarr("integrals", amrex::Vector<std::string>{"f", "g"});
  pp.addarr("extrema", amrex::Vector<std::string>{"f"});
  pp.addarr("norms", amrex::Vector<std::string>{"g", "f"});
  const std::string file = "summary_test";
  std::remove((file + ".csv").c_str());

  AMREX_ALWAYS_ASSERT(DiagBase::create("DiagSummary") != nullptr);
  DiagSummary summary;
  summary.init("summary_test", file);
  summary.prepare(2, geoms, grids, dmaps, vars);
  const auto s = summary.compute(statePtrs, vars);

  // The midpoint rule integrates x + 2 exactly; the extrema are at the
  // centres of the outermost coarse cells.
  const amrex::Real h0 = 1.0 / 16.0;
  const amrex::Real h1 = 1.0 / 32.0;
  AMREX_ALWAYS_ASSERT(close(s.integrals[0], 2.5));
  AMREX_ALWAYS_ASSERT(close(s.integrals[1], -3.0));
  AMREX_ALWAYS_ASSERT(close(s.extrema[0].first, 2.0 + 0.5 * h0));
  AMREX_ALWAYS_ASSERT(close(s.extrema[0].second, 3.0 - 0.5 * h0));
  AMREX_ALWAYS_ASSERT(close(s.norms[0][0], 3.0));
  AMREX_ALWAYS_ASSERT(close(s.norms[0][1], 3.0));
  AMREX_ALWAYS_ASSERT(close(s.norms[0][2], 3.0));
  AMREX_ALWAYS_ASSERT(close(s.norms[1][0], 2.5));
  // The midpoint rule's error on (x + 2)^2 in a cell of width h is
  // h^2 / 12 times its volume: 19/3 less that, over each level's cells
  const amrex::Real fineVolume = std::pow(0.5, AMREX_SPACEDIM);
  const amrex::Real l2sq =
    19.0 / 3.0 - ((1.0 - fineVolume) * h0 * h0 + fineVolume * h1 * h1) / 12.0;
  AMREX_ALWAYS_ASSERT(close(s.norms[1][1], std::sqrt(l2sq)));
  AMREX_ALWAYS_ASSERT(close(s.norms[1][2], 3.0 - 0.5 * h0));

  // The file: a header, then the row, at full precision
  summary.processDiag(3, 0.5, statePtrs, vars);
  if (amrex::ParallelDescriptor::IOProcessor()) {
    std::ifstream in(file + ".csv");
    std::string header;
    std::string row;
    std::getline(in, header);
    std::getline(in, row);
    AMREX_ALWAYS_ASSERT(
      header == "iter,time,int_f,int_g,min_f,max_f,L1_g,L2_g,Linf_g,"
                "L1_f,L2_f,Linf_f");
    std::stringstream ss(row);
    std::string cell;
    amrex::Vector<amrex::Real> values;
    while (std::getline(ss, cell, ',')) {
      values.push_back(std::stod(cell));
    }
    AMREX_ALWAYS_ASSERT(values.size() == 12);
    AMREX_ALWAYS_ASSERT(values[0] == 3.0 && values[1] == 0.5);
    AMREX_ALWAYS_ASSERT(values[2] == s.integrals[0]);
    std::remove((file + ".csv").c_str());
  }

  // No cells (a filter on g > 0 rejects them all): NaN extrema and norms,
  // integrals 0
  {
    amrex::ParmParse ppe("summary_empty");
    ppe.add("int", 1);
    ppe.addarr("integrals", amrex::Vector<std::string>{"f"});
    ppe.addarr("extrema", amrex::Vector<std::string>{"f"});
    ppe.addarr("norms", amrex::Vector<std::string>{"f"});
    ppe.addarr("filters", amrex::Vector<std::string>{"positive"});
    amrex::ParmParse ppf("summary_empty.positive");
    ppf.add("field_name", std::string("g"));
    ppf.add("value_greater", 0.0);
    DiagSummary empty;
    empty.init("summary_empty", "summary_empty");
    empty.prepare(2, geoms, grids, dmaps, vars);
    const auto e = empty.compute(statePtrs, vars);
    AMREX_ALWAYS_ASSERT(e.integrals[0] == 0.0);
    AMREX_ALWAYS_ASSERT(std::isnan(e.extrema[0].first));
    AMREX_ALWAYS_ASSERT(std::isnan(e.extrema[0].second));
    AMREX_ALWAYS_ASSERT(std::isnan(e.norms[0][1]));
  }

  // A NaN in one coarse cell (amrex::min and max would drop it): NaN
  // integral, extrema and norms
  for (amrex::MFIter mfi(state[0]); mfi.isValid(); ++mfi) {
    if (mfi.validbox().contains(amrex::IntVect(0))) {
      amrex::Real nanValue = std::numeric_limits<amrex::Real>::quiet_NaN();
      amrex::Gpu::htod_memcpy(
        state[0].array(mfi).ptr(amrex::IntVect(0), 0), &nanValue,
        sizeof(amrex::Real));
    }
  }
  const auto n = summary.compute(statePtrs, vars);
  AMREX_ALWAYS_ASSERT(std::isnan(n.integrals[0]));
  AMREX_ALWAYS_ASSERT(close(n.integrals[1], -3.0));
  AMREX_ALWAYS_ASSERT(std::isnan(n.extrema[0].first));
  AMREX_ALWAYS_ASSERT(std::isnan(n.extrema[0].second));
  AMREX_ALWAYS_ASSERT(std::isnan(n.norms[1][2]));
  AMREX_ALWAYS_ASSERT(close(n.norms[0][2], 3.0));

  // "(*)" stands for each species; a bare '*' (CH2*) is part of a name
  amrex::Vector<std::string> species;
  CKSYMS_STR(species);
  const auto names =
    DiagSummary::expandSpecies({"T", "Y(*)", "X(*)_(*)", "Y(CH2*)"});
  AMREX_ALWAYS_ASSERT(names.size() == 2 + 2 * NUM_SPECIES);
  AMREX_ALWAYS_ASSERT(names[1] == "Y(" + species[0] + ")");
  AMREX_ALWAYS_ASSERT(
    names[1 + NUM_SPECIES] == "X(" + species[0] + ")_(" + species[0] + ")");
  AMREX_ALWAYS_ASSERT(names.back() == "Y(CH2*)");
}

// DiagAverage: the DiagSummary hierarchy, f = s (x + 2) on level 0 and
// f = s (10 + a_slope x) on level 1 (so that the coarse cells under it must
// take the fine values), g uniform
void
fillAverageFields(
  amrex::MultiFab& a_mf,
  const amrex::Geometry& a_geom,
  int a_lev,
  amrex::Real a_s,
  amrex::Real a_g,
  amrex::Real a_slope)
{
  const auto plo = a_geom.ProbLoArray();
  const auto dx = a_geom.CellSizeArray();
  auto const& arrs = a_mf.arrays();
  amrex::ParallelFor(
    a_mf, [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept {
      const amrex::Real x = plo[0] + (i + 0.5) * dx[0];
      arrs[box_no](i, j, k, 0) =
        a_lev == 0 ? a_s * (x + 2.0) : a_s * (10.0 + a_slope * x);
      arrs[box_no](i, j, k, 1) = a_g;
    });
  amrex::Gpu::streamSynchronize();
}

// Value of component a_comp of a_mf in cell a_iv (on every rank)
amrex::Real
cellValue(const amrex::MultiFab& a_mf, const amrex::IntVect& a_iv, int a_comp)
{
  amrex::Real v = 0.0;
  for (amrex::MFIter mfi(a_mf); mfi.isValid(); ++mfi) {
    if (mfi.validbox().contains(a_iv)) {
      amrex::Gpu::dtoh_memcpy(
        &v, a_mf.const_array(mfi).ptr(a_iv, a_comp), sizeof(amrex::Real));
    }
  }
  amrex::ParallelDescriptor::ReduceRealSum(v);
  return v;
}

void
testDiagAverage()
{
  const amrex::RealBox rb(
    {AMREX_D_DECL(0.0, 0.0, 0.0)}, {AMREX_D_DECL(1.0, 1.0, 1.0)});
  const amrex::Array<int, AMREX_SPACEDIM> notPeriodic{AMREX_D_DECL(0, 0, 0)};
  const amrex::Box dom0(amrex::IntVect(0), amrex::IntVect(15));
  const amrex::Vector<amrex::Geometry> geoms{
    amrex::Geometry(dom0, rb, amrex::CoordSys::cartesian, notPeriodic),
    amrex::Geometry(
      amrex::refine(dom0, 2), rb, amrex::CoordSys::cartesian, notPeriodic)};
  amrex::Vector<amrex::BoxArray> grids{
    amrex::BoxArray(dom0),
    amrex::BoxArray(amrex::Box(amrex::IntVect(8), amrex::IntVect(23)))};
  amrex::Vector<amrex::DistributionMapping> dmaps;
  amrex::Vector<amrex::MultiFab> state(2);
  for (int lev = 0; lev < 2; ++lev) {
    grids[lev].maxSize(8);
    dmaps.emplace_back(grids[lev]);
    state[lev].define(grids[lev], dmaps[lev], 2, 1);
  }
  const auto statePtrs = amrex::GetVecOfConstPtrs(state);
  const amrex::Vector<std::string> vars{"f", "g"};
  amrex::Real fineSlope = 0.0;
  auto fill = [&](amrex::Real a_s, amrex::Real a_g) {
    for (int lev = 0; lev < 2; ++lev) {
      fillAverageFields(state[lev], geoms[lev], lev, a_s, a_g, fineSlope);
    }
  };

  // Samples at t = 0 (starts the clock), 1 (s = 1, g = 1) and 3 (s = 2,
  // g = 4): weights 1 and 2
  auto setup = [&](const std::string& a_name) {
    amrex::ParmParse pp(a_name);
    pp.add("int", 3);
    pp.addarr("field_names", amrex::Vector<std::string>{"f"});
    pp.addarr("rms_field_names", amrex::Vector<std::string>{"g"});
    pp.addarr("covariances", amrex::Vector<std::string>{"f:g"});
    return pp;
  };
  auto run = [&](DiagAverage& a_diag, const std::string& a_name) {
    a_diag.init(a_name, a_name);
    a_diag.prepare(2, geoms, grids, dmaps, vars);
    fill(1.0, 1.0);
    a_diag.processDiag(0, 0.0, statePtrs, vars);
    a_diag.processDiag(1, 1.0, statePtrs, vars);
    fill(2.0, 4.0);
    a_diag.processDiag(3, 3.0, statePtrs, vars);
  };
  const amrex::Real meanScale = (1.0 + 2.0 * 2.0) / 3.0;
  const amrex::Real rmsG = std::sqrt(2.0); // <g> = 3, <g^2> = 11
  const amrex::Real h0 = 1.0 / 16.0;

  AMREX_ALWAYS_ASSERT(DiagBase::create("DiagAverage") != nullptr);
  {
    setup("avg_base");
    DiagAverage avg;
    run(avg, "avg_base");
    AMREX_ALWAYS_ASSERT(avg.numSamples() == 2);
    AMREX_ALWAYS_ASSERT(close(avg.windowLength(), 3.0));
    const auto names = avg.baseNames();
    AMREX_ALWAYS_ASSERT(
      names.size() == 4 && names[1] == "mean_g" && names[2] == "rms_g" &&
      names[3] == "cov_f_g");
    const amrex::MultiFab base = avg.baseAverages();
    // Outside the fine level, and under it (averaged down)
    AMREX_ALWAYS_ASSERT(close(
      cellValue(base, amrex::IntVect(0), 0), meanScale * (2.0 + 0.5 * h0)));
    AMREX_ALWAYS_ASSERT(
      close(cellValue(base, amrex::IntVect(8), 0), meanScale * 10.0));
    AMREX_ALWAYS_ASSERT(close(cellValue(base, amrex::IntVect(8), 1), 3.0));
    AMREX_ALWAYS_ASSERT(close(cellValue(base, amrex::IntVect(3), 2), rmsG));
    // <f g> - <f><g> = (17/3 - 5) (x + 2)
    AMREX_ALWAYS_ASSERT(close(
      cellValue(base, amrex::IntVect(0), 3), 2.0 / 3.0 * (2.0 + 0.5 * h0),
      1e-10));

    // Written at step 3 (int = 3), with its window
    if (amrex::ParallelDescriptor::IOProcessor()) {
      std::ifstream info("avg_base000003/AverageInfo");
      std::string key;
      amrex::Real window = 0.0;
      while (info >> key) {
        if (key == "window") {
          info >> window;
        }
      }
      AMREX_ALWAYS_ASSERT(close(window, 3.0));
    }
    amrex::ParallelDescriptor::Barrier();

    // Restart from it: one more sample at t = 4 (s = 2, g = 4)
    amrex::ParmParse pp = setup("avg_restart");
    pp.add("restart_file", std::string("avg_base000003"));
    DiagAverage again;
    again.init("avg_restart", "avg_restart");
    again.prepare(2, geoms, grids, dmaps, vars);
    again.processDiag(4, 3.0, statePtrs, vars); // restarts the clock
    again.processDiag(5, 4.0, statePtrs, vars);
    AMREX_ALWAYS_ASSERT(close(again.windowLength(), 4.0));
    AMREX_ALWAYS_ASSERT(close(again.windowStart(), 0.0));
    const amrex::MultiFab more = again.baseAverages();
    AMREX_ALWAYS_ASSERT(close(
      cellValue(more, amrex::IntVect(0), 0),
      (1.0 + 3.0 * 2.0) / 4.0 * (2.0 + 0.5 * h0), 1e-10));
    // <g> = 13/4, <g^2> = 49/4
    AMREX_ALWAYS_ASSERT(close(
      cellValue(more, amrex::IntVect(0), 2), std::sqrt(27.0) / 4.0, 1e-10));
    // <f g> = 25/4 (x + 2), <f><g> = 91/16 (x + 2)
    AMREX_ALWAYS_ASSERT(close(
      cellValue(more, amrex::IntVect(0), 3), 9.0 / 16.0 * (2.0 + 0.5 * h0),
      1e-10));
  }

  // The second moments of a covered cell are the fine cells' average: with
  // f = s (10 + x) on the fine level, rms_f^2 = avg <f_i^2> - (avg <f_i>)^2
  // = 2/9 X^2 + 3/4 h1^2 (X = 10 + x of the coarse cell; the children are
  // h1 / 2 either side of it in x), where the product of the averaged-down
  // f would give 2/9 X^2 only
  {
    amrex::ParmParse pp("avg_fine");
    pp.add("int", 3);
    pp.addarr("rms_field_names", amrex::Vector<std::string>{"f"});
    fineSlope = 1.0;
    DiagAverage avg;
    run(avg, "avg_fine");
    fineSlope = 0.0;
    const amrex::MultiFab base = avg.baseAverages();
    const amrex::Real X = 10.0 + 8.5 * h0;
    const amrex::Real h1 = 0.5 * h0;
    AMREX_ALWAYS_ASSERT(
      close(cellValue(base, amrex::IntVect(8), 0), meanScale * X));
    AMREX_ALWAYS_ASSERT(close(
      cellValue(base, amrex::IntVect(8), 1),
      std::sqrt(2.0 / 9.0 * X * X + 0.75 * h1 * h1), 1e-10));
  }

  // Favre, with g as the density: mass weights 1 and 8, and the Reynolds
  // stresses of f and g
  {
    amrex::ParmParse pp("avg_favre");
    pp.add("int", 3);
    pp.add("favre", 1);
    pp.add("density_name", std::string("g"));
    pp.addarr("reynolds_stress_fields", amrex::Vector<std::string>{"f", "g"});
    DiagAverage avg;
    run(avg, "avg_favre");
    const auto names = avg.baseNames();
    AMREX_ALWAYS_ASSERT(
      names.size() == 6 && names[0] == "mean_g" && names[1] == "favre_f" &&
      names[3] == "favre_rms_f" && names[5] == "favre_cov_f_g");
    const amrex::MultiFab base = avg.baseAverages();
    const amrex::Real x2 = 2.0 + 0.5 * h0;
    AMREX_ALWAYS_ASSERT(close(cellValue(base, amrex::IntVect(0), 0), 3.0));
    AMREX_ALWAYS_ASSERT(
      close(cellValue(base, amrex::IntVect(0), 1), 17.0 / 9.0 * x2));
    // {g} = <g g> / <g> = 11 / 3
    AMREX_ALWAYS_ASSERT(
      close(cellValue(base, amrex::IntVect(0), 2), 11.0 / 3.0));
    // {f f} - {f}^2 = (33/9 - 289/81) (x + 2)^2
    AMREX_ALWAYS_ASSERT(close(
      cellValue(base, amrex::IntVect(0), 3), std::sqrt(8.0) / 9.0 * x2, 1e-10));
  }

  // Averaged along every direction but x: a profile along x. The columns
  // through the fine level are covered by it over a fraction of their
  // volume.
  {
    amrex::ParmParse pp = setup("avg_line");
    amrex::Vector<int> dirs;
    for (int d = 1; d < AMREX_SPACEDIM; ++d) {
      dirs.push_back(d);
    }
    pp.addarr("average_directions", dirs);
    DiagAverage avg;
    run(avg, "avg_line");
    const auto red = avg.reduce();
    AMREX_ALWAYS_ASSERT(red.na == 16 && red.nb == 1);
    const amrex::Real frac = std::pow(0.5, AMREX_SPACEDIM - 1);
    for (int i = 0; i < 16; ++i) {
      const amrex::Real x = red.coordsA[i];
      const amrex::Real f =
        (i >= 4 && i < 12) ? frac * 10.0 + (1.0 - frac) * (x + 2.0) : x + 2.0;
      AMREX_ALWAYS_ASSERT(close(red.values[i], meanScale * f));
      AMREX_ALWAYS_ASSERT(close(red.values[16 + i], 3.0));
      AMREX_ALWAYS_ASSERT(close(red.values[32 + i], rmsG));
    }
    if (amrex::ParallelDescriptor::IOProcessor()) {
      std::ifstream dat("avg_line000003.dat");
      std::string line;
      int rows = 0;
      while (std::getline(dat, line)) {
        rows += (!line.empty() && line[0] != '#') ? 1 : 0;
      }
      AMREX_ALWAYS_ASSERT(rows == 16);
    }
  }

#if AMREX_SPACEDIM == 3
  // Averaged along z: an (x, y) plane, written as a 2D plotfile
  {
    amrex::ParmParse pp = setup("avg_plane");
    pp.addarr("average_directions", amrex::Vector<int>{2});
    DiagAverage avg;
    run(avg, "avg_plane");
    const auto red = avg.reduce();
    AMREX_ALWAYS_ASSERT(red.na == 16 && red.nb == 16);
    const auto at = [&](int n, int i, int j) {
      return red.values[n * 256 + i + 16 * j];
    };
    AMREX_ALWAYS_ASSERT(close(
      at(0, 8, 8), meanScale * (0.5 * 10.0 + 0.5 * red.coordsA[8] + 1.0)));
    AMREX_ALWAYS_ASSERT(close(at(0, 8, 0), meanScale * (red.coordsA[8] + 2.0)));
    AMREX_ALWAYS_ASSERT(close(at(2, 3, 12), rmsG));
    if (amrex::ParallelDescriptor::IOProcessor()) {
      std::ifstream header("avg_plane000003/Header");
      std::string version;
      int nvars = 0;
      int dim = 0;
      header >> version >> nvars;
      for (int n = 0; n < nvars; ++n) {
        header >> version;
      }
      header >> dim;
      AMREX_ALWAYS_ASSERT(nvars == 4 && dim == 2);
    }
  }

  // About the z axis through the centre: (r, z), every non-empty bin holds
  // the uniform g's mean and rms, and the volume-weighted bins f's mean
  {
    amrex::ParmParse pp = setup("avg_azim");
    pp.add("azimuthal_axis", 2);
    pp.addarr("center", amrex::Vector<amrex::Real>{0.5, 0.5, 0.0});
    pp.add("nr", 8);
    pp.add("rmax", 0.5);
    DiagAverage avg;
    run(avg, "avg_azim");
    const auto red = avg.reduce();
    AMREX_ALWAYS_ASSERT(red.na == 8 && red.nb == 16);
    AMREX_ALWAYS_ASSERT(close(red.coordsA[0], 1.0 / 32.0));
    int filled = 0;
    for (int b = 0; b < red.na * red.nb; ++b) {
      const amrex::Real g = red.values[red.na * red.nb + b];
      if (!std::isnan(g)) {
        ++filled;
        AMREX_ALWAYS_ASSERT(close(g, 3.0));
        AMREX_ALWAYS_ASSERT(close(red.values[2 * red.na * red.nb + b], rmsG));
      }
    }
    AMREX_ALWAYS_ASSERT(filled > red.na * red.nb / 2);
    // Each ring holds exactly its share of the domain: the annulus area
    // times the height (cell-centre binning is off by whole cells)
    for (int ir = 0; ir < red.na; ++ir) {
      amrex::Real vol = 0.0;
      for (int iz = 0; iz < red.nb; ++iz) {
        vol += red.volume[ir + red.na * iz];
      }
      const amrex::Real ro = (ir + 1) / 16.0;
      const amrex::Real ri = ir / 16.0;
      AMREX_ALWAYS_ASSERT(close(vol, M_PI * (ro * ro - ri * ri), 1e-10));
    }
    // Near the axis, in the fine level's z range: all fine
    AMREX_ALWAYS_ASSERT(close(red.values[1 + red.na * 8], meanScale * 10.0));
  }
#endif
}
} // namespace

int
main(int argc, char* argv[])
{
  amrex::Initialize(argc, argv);

  // Test table interpolation
  pele::physics::TabulatedFunctionParams tabfunc_par;
  tabfunc_par.host_only_parm().parm_parse_prefix = "test";
  tabfunc_par.initialize();
  pele::physics::TabulatedFunction tabfunc(
    static_cast<const pele::physics::TabulatedFunctionData*>(
      &tabfunc_par.host_parm()));
  amrex::Real outval;
  const amrex::GpuArray<amrex::Real, 2> invals{1.0, 1.0};
  const std::string varname = "T";
  const int idxT =
    pele::physics::get_var_index(varname.c_str(), &tabfunc_par.host_parm());
  tabfunc.get_value(idxT, invals.data(), outval);
  AMREX_ALWAYS_ASSERT(amrex::almostEqual(outval, amrex::Real(3.60)));
  tabfunc_par.deallocate();
  amrex::Print() << "TabulatedFunction Tests passed\n";

  // Test Unit Conversions
  AMREX_ALWAYS_ASSERT(m2c::Length(1.0) == 100.0);
  AMREX_ALWAYS_ASSERT(c2m::Length(1.0, 2) == amrex::Real(1.0e-4));
  AMREX_ALWAYS_ASSERT(m2c::Mass(c2m::Mass(1.0)) == 1.0);
  AMREX_ALWAYS_ASSERT(m2c::Mu(1.0) == m2c::Mass(1.0) / m2c::Length(1.0));
  amrex::Print() << "Unit Conversion Tests Passed\n";

  // Test locate function
  amrex::Array<amrex::Real, 5> sorted_data{0.0, 0.2, 0.5, 0.9, 1.0};
  int length = sorted_data.size();
  int idxlo = -1;
  amrex::Real x = -50.0;
  pele::physics::utilities::locate(sorted_data.data(), length, x, idxlo);
  AMREX_ALWAYS_ASSERT(idxlo == 0);
  x = 1.0;
  pele::physics::utilities::locate(sorted_data.data(), length, x, idxlo);
  AMREX_ALWAYS_ASSERT(idxlo == length - 1);
  x = 0.25;
  pele::physics::utilities::locate(sorted_data.data(), length, x, idxlo);
  AMREX_ALWAYS_ASSERT(idxlo == 1);
  amrex::Print() << "Locate Tests Passed\n";

  // Test rectangle circle intersection area
  // Quarter circle intersection
  amrex::Real x0 = 0.0;
  amrex::Real x1 = 1.0;
  amrex::Real y0 = 0.0;
  amrex::Real y1 = 1.0;
  amrex::Real cx = 1.0;
  amrex::Real cy = 1.0;
  amrex::Real r = 1.0;
  amrex::Real A1 = pele::physics::utilities::rectangle_circle_intersection_area(
    x0, x1, y0, y1, cx, cy, r);
  AMREX_ALWAYS_ASSERT(std::abs(A1 - 0.25 * M_PI) < 1e-14);
  // No intersection
  cx = 3.0;
  cy = 3.0;
  amrex::Real A2 = pele::physics::utilities::rectangle_circle_intersection_area(
    x0, x1, y0, y1, cx, cy, r);
  AMREX_ALWAYS_ASSERT(std::abs(A2) < 1e-14);
  // Square covered by circle
  r = 20.0;
  amrex::Real A3 = pele::physics::utilities::rectangle_circle_intersection_area(
    x0, x1, y0, y1, cx, cy, r);
  AMREX_ALWAYS_ASSERT(std::abs(A3 - 1.0) < 1e-14);
  amrex::Print() << "Intersection Area Tests Passed\n";

  testDiagSummary();
  amrex::Print() << "DiagSummary Tests Passed\n";

  testDiagAverage();
  amrex::Print() << "DiagAverage Tests Passed\n";

  amrex::Finalize();
  return 0;
}

// TurbForcing: the forcing term of addTurbVelForces(), on the boxes the codes
// pass it and on others.
//
// - The field, for a cubic domain, a 4:1 domain (with the symmetry-breaking
//   modes), hack_lz and other options, is the one the code gave before it
//   evaluated the field exactly: with ff_factor = 1, that code interpolated
//   the exact field from the cell corners to the centres, i.e. averaged the
//   8 corners, and its values at a few cells are the references here. The
//   random seed and the order in which the modes draw from it decide the
//   whole field, so a change to either changes these values by O(1).
// - The force does not depend on the boxes it is computed in: a whole
//   domain in one box, in 8^3 tiles and in boxes cut anywhere give the same
//   field; on ghost cells the field is the periodic image of the domain's.
// - A uniform density gives the incompressible force, and the force is
//   added to what the array holds; init() again gives the same field.
// - A 16:1 domain, with more modes in z than the fixed-size tables the
//   modes were once kept in could hold, gives a finite force.

#include <AMReX.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Geometry.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include <TurbForcing.H>

#include "TestCheck.H"

#include <cmath>
#include <iomanip>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

using pele::physics::turbforcing::TurbForcing;

constexpr int NX = 16;

// The turbforce options, defaults then a case's: ParmParse gives the last
// value added
void
set_options(const std::vector<std::pair<std::string, std::string>>& opts)
{
  amrex::ParmParse pp("turbforce");
  const std::vector<std::pair<std::string, std::string>> defaults = {
    {"v", "0"},
    {"urms", "1.0"},
    {"time_offset", "0.0"},
    {"hack_lz", "0"},
    {"force_scale_fudge", "1.0"},
    {"nmodes", "4"},
    {"forcing_epsilon", "0.1"},
    {"spectrum_type", "2"},
    {"moderate_zero_modes", "1"},
    {"mode_start", "0"}};
  for (const auto& kv : {defaults, opts}) {
    for (const auto& [k, v] : kv) {
      pp.add(k, v);
    }
  }
}

amrex::Geometry
geometry(const amrex::Real lz, const int nx, const int nz)
{
  const amrex::RealBox rb(
    {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)},
    {amrex::Real(1.0), amrex::Real(1.0), lz});
  const amrex::Box dom({0, 0, 0}, {nx - 1, nx - 1, nz - 1});
  return {dom, rb, 0, {1, 1, 1}};
}

std::unique_ptr<TurbForcing>
make_forcing(
  const amrex::Geometry& geom,
  const std::vector<std::pair<std::string, std::string>>& opts)
{
  set_options(opts);
  auto tf = std::make_unique<TurbForcing>();
  tf->init(geom.data());
  return tf;
}

// The force on the box `whole`, computed in each of `boxes` (which cover
// it), incompressible with density rho0 (or with the density field rho0
// when compressible)
amrex::FArrayBox
force(
  TurbForcing& tf,
  const amrex::Geometry& geom,
  const amrex::Box& whole,
  const amrex::BoxList& boxes,
  const amrex::Real time,
  const int incompressible = 1,
  const amrex::Real rho0 = 1.0)
{
  amrex::FArrayBox out(whole, 3, amrex::The_Pinned_Arena());
  for (const auto& bx : boxes) {
    amrex::FArrayBox f(bx, 3, amrex::The_Pinned_Arena());
    amrex::FArrayBox rho(bx, 1, amrex::The_Pinned_Arena());
    f.setVal<amrex::RunOn::Host>(0.0);
    rho.setVal<amrex::RunOn::Host>(rho0);
    tf.addTurbVelForces(
      geom.data(), bx, time, f.array(), rho.const_array(), incompressible,
      rho0);
    amrex::Gpu::streamSynchronize();
    out.copy<amrex::RunOn::Host>(f, bx);
  }
  return out;
}

// max |a - b| over the box, relative to max |b|
amrex::Real
max_diff(
  const amrex::FArrayBox& a, const amrex::FArrayBox& b, const amrex::Box& bx)
{
  const auto aa = a.const_array();
  const auto ba = b.const_array();
  amrex::Real diff = 0.0;
  amrex::Real scale = 0.0;
  amrex::LoopOnCpu(bx, 3, [&](int i, int j, int k, int n) {
    diff = amrex::max(diff, amrex::Math::abs(aa(i, j, k, n) - ba(i, j, k, n)));
    scale = amrex::max(scale, amrex::Math::abs(ba(i, j, k, n)));
  });
  return diff / scale;
}

// The boxes of `whole` cut at `cuts` (offsets from its low corner, the same
// in each direction)
amrex::BoxList
cut(const amrex::Box& whole, const std::vector<int>& cuts)
{
  amrex::BoxList bl(whole);
  for (int d = 0; d < AMREX_SPACEDIM; ++d) {
    amrex::BoxList next;
    for (const auto& b : bl) {
      int lo = b.smallEnd(d);
      for (const int c : cuts) {
        const int at = whole.smallEnd(d) + c;
        if (at > lo && at <= b.bigEnd(d)) {
          amrex::Box piece(b);
          piece.setSmall(d, lo);
          piece.setBig(d, at - 1);
          next.push_back(piece);
          lo = at;
        }
      }
      amrex::Box piece(b);
      piece.setSmall(d, lo);
      next.push_back(piece);
    }
    bl = next;
  }
  return bl;
}

amrex::BoxList
tiles(const amrex::Box& whole, const int size)
{
  amrex::BoxList bl(whole);
  bl.maxSize(size);
  return bl;
}

struct Reference
{
  amrex::IntVect cell;
  amrex::Real f[3];
};

// The force at t = 0.37, incompressible with density 1, averaged over the 8
// corners of each reference cell, against the values the code gave with
// ff_factor = 1 before it evaluated the field exactly (its coarse nodes
// were the cell corners), for 16 x 16 x nz cells on [0,1] x [0,1] x [0,lz].
// The corners are the cell centres of the same mesh shifted by half a cell.
void
check_reference(
  pele::testing::Checker& check,
  const std::string& name,
  const amrex::Real lz,
  const int nz,
  const std::vector<std::pair<std::string, std::string>>& opts,
  const std::vector<Reference>& refs)
{
  const auto geom = geometry(lz, NX, nz);
  const auto tf = make_forcing(geom, opts);
  const amrex::Real* dx = geom.CellSize();
  const amrex::RealBox shifted(
    {amrex::Real(-0.5) * dx[0], amrex::Real(-0.5) * dx[1],
     amrex::Real(-0.5) * dx[2]},
    {1 - amrex::Real(0.5) * dx[0], 1 - amrex::Real(0.5) * dx[1],
     lz - amrex::Real(0.5) * dx[2]});
  const amrex::Geometry corners(geom.Domain(), shifted, 0, {1, 1, 1});
  // the fields are O(1-100); the tolerance allows for other compilers' and
  // devices' sin and cos, the seed and the modes change them by O(1)
  amrex::Real scale = 0.0;
  for (const auto& r : refs) {
    for (const amrex::Real v : r.f) {
      scale = amrex::max(scale, amrex::Math::abs(v));
    }
  }
  amrex::Real err = 0.0;
  for (const auto& r : refs) {
    const amrex::Box cb(r.cell, r.cell + 1);
    const auto f = force(*tf, corners, cb, amrex::BoxList(cb), 0.37);
    for (int n = 0; n < 3; ++n) {
      amrex::Real avg = 0.0;
      amrex::LoopOnCpu(
        cb, [&](int i, int j, int k) { avg += f(amrex::IntVect(i, j, k), n); });
      avg /= 8.0;
      err = amrex::max(err, amrex::Math::abs(avg - r.f[n]) / scale);
    }
  }
  std::ostringstream what;
  what << name << ": the reference values (err " << std::scientific
       << std::setprecision(1) << err << ")";
  check(err < 1.0e-10, what.str());
}

} // namespace

int
main(int argc, char* argv[])
{
  amrex::Initialize(argc, argv);
  int status = 0;
  {
    pele::testing::Checker check;

    amrex::Print() << "Reference values (the seed and the modes)\n";
    check_reference(
      check, "cubic", 1.0, NX, {},
      {{{0, 0, 0}, {2.4461613111944267, 1.379095605417034, 5.3936913802480273}},
       {{5, 9, 13},
        {27.410711367394434, -16.814665104201886, -13.671801697390997}},
       {{15, 15, 15},
        {5.718091294240498, -3.4785775615176986, 28.242503325203657}}});
    check_reference(
      check, "4:1", 4.0, 4 * NX, {},
      {{{0, 0, 0},
        {15.039513271598707, 7.2488282264848802, 3.8345506253388462}},
       {{5, 9, 13},
        {29.282137374403391, -18.336075263631507, -13.412285511538593}},
       {{15, 15, 63},
        {19.631839806021343, 3.2971548770550072, 24.94943271659892}}});
    check_reference(
      check, "hack_lz = 3", 3.0, 3 * NX, {{"hack_lz", "3"}},
      {{{0, 0, 0}, {2.4461613111944267, 1.379095605417034, 5.3936913802480273}},
       {{5, 9, 13},
        {27.410711367394434, -16.814665104201886, -13.671801697390997}},
       {{15, 15, 47},
        {5.7180912942405051, -3.4785775615177359, 28.242503325203661}}});
    check_reference(
      check, "1:2", 0.5, NX / 2, {},
      {{{0, 0, 0},
        {0.82722867232347896, -0.1069805976576452, -2.0715543668378547}},
       {{5, 9, 5},
        {-1.3393179212922657, -0.82445203476576512, 7.8568973088129344}},
       {{15, 15, 7},
        {-0.45328335564900279, -0.67596969248449945, 8.518318719944288}}});
    // ff_factor is ignored now (with a warning)
    check_reference(
      check, "options", 1.0, NX,
      {{"mode_start", "1"},
       {"spectrum_type", "1"},
       {"moderate_zero_modes", "0"},
       {"ff_factor", "2"},
       {"time_offset", "0.3"},
       {"urms", "2.5"},
       {"force_scale_fudge", "1.3"}},
      {{{0, 0, 0},
        {-84.600251468642881, 256.16275477714316, -36.059254009082544}},
       {{5, 9, 13},
        {-105.66669586000917, 106.64138597939919, 33.798626329326126}},
       {{15, 15, 15},
        {-62.11447410708125, 178.7113310366932, 147.91185481101388}}});
    check_reference(
      check, "4:1, spectrum_type 3", 4.0, 4 * NX,
      {{"spectrum_type", "3"}, {"forcing_epsilon", "0.2"}},
      {{{0, 0, 0},
        {16.466481752283634, 32.173508217772742, 10.753015579575456}},
       {{5, 9, 13},
        {71.317009005157402, -121.36615097476142, 5.3234027610376344}},
       {{15, 15, 63},
        {128.41144180730538, -21.613821588869424, 10.029799969258374}}});

    amrex::Print() << "\nThe force does not depend on the boxes\n";
    constexpr amrex::Real tol = 1.0e-12;
    constexpr int N = 32;
    const auto geom = geometry(1.0, N, N);
    const amrex::Box& dom = geom.Domain();
    {
      const auto tf = make_forcing(geom, {});
      const amrex::Real t = 0.37;
      const auto whole = force(*tf, geom, dom, amrex::BoxList(dom), t);
      const auto tiled = force(*tf, geom, dom, tiles(dom, 8), t);
      check(max_diff(tiled, whole, dom) < tol, "8^3 tiles, as the whole");
      const auto unaligned = force(*tf, geom, dom, cut(dom, {5, 11, 22}), t);
      check(
        max_diff(unaligned, whole, dom) < tol,
        "boxes cut at 5, 11 and 22, as the whole");

      // A box at the domain's low corner with 3 ghost cells: on the ghost
      // cells, the periodic images of the domain's
      const amrex::Box corner({0, 0, 0}, {7, 7, 7});
      const amrex::Box grown = amrex::grow(corner, 3);
      const auto g = force(*tf, geom, grown, amrex::BoxList(grown), t);
      const auto ga = g.const_array();
      const auto wa = whole.const_array();
      amrex::Real diff = 0.0;
      amrex::Real scale = 0.0;
      amrex::LoopOnCpu(grown, 3, [&](int i, int j, int k, int n) {
        const auto per = [=](const int m) { return (m + N) % N; };
        const amrex::Real w = wa(per(i), per(j), per(k), n);
        diff = amrex::max(diff, amrex::Math::abs(ga(i, j, k, n) - w));
        scale = amrex::max(scale, amrex::Math::abs(w));
      });
      check(
        diff / scale < tol,
        "a box with ghost cells: the domain's periodic images");
    }

    amrex::Print() << "\nDensity, accumulation and init() again\n";
    {
      const auto tf = make_forcing(geom, {});
      const amrex::BoxList bl = tiles(dom, 8);
      const auto incomp = force(*tf, geom, dom, bl, 0.0, 1, 1.2);
      const auto comp = force(*tf, geom, dom, bl, 0.0, 0, 1.2);
      check(
        max_diff(comp, incomp, dom) == 0.0,
        "a uniform density gives the incompressible force");

      // twice into the same array: twice the force
      const amrex::Box bx({8, 0, 16}, {15, 7, 23});
      amrex::FArrayBox f(bx, 3, amrex::The_Pinned_Arena());
      amrex::FArrayBox rho(bx, 1, amrex::The_Pinned_Arena());
      f.setVal<amrex::RunOn::Host>(0.0);
      for (int rep = 0; rep < 2; ++rep) {
        tf->addTurbVelForces(
          geom.data(), bx, 0.0, f.array(), rho.const_array(), 1, 1.2);
      }
      amrex::Gpu::streamSynchronize();
      f.mult<amrex::RunOn::Host>(0.5);
      check(max_diff(f, incomp, bx) < tol, "the force is added to the array");

      const auto again = make_forcing(geom, {});
      const auto f2 = force(*again, geom, dom, bl, 0.0, 1, 1.2);
      check(
        max_diff(f2, incomp, dom) == 0.0, "init() again gives the same force");
    }

    amrex::Print() << "\nMore modes than the old tables held\n";
    {
      // 16:1: wavenumbers in z up to 64 (the tables held 32), with the
      // symmetry-breaking modes between them
      const auto long_geom = geometry(16.0, 8, 128);
      const auto tf = make_forcing(long_geom, {});
      const amrex::Box& ldom = long_geom.Domain();
      const auto f = force(*tf, long_geom, ldom, tiles(ldom, 8), 0.37);
      const auto fa = f.const_array();
      bool finite = true;
      amrex::Real fmax = 0.0;
      amrex::LoopOnCpu(ldom, 3, [&](int i, int j, int k, int n) {
        finite = finite && std::isfinite(fa(i, j, k, n));
        fmax = amrex::max(fmax, amrex::Math::abs(fa(i, j, k, n)));
      });
      check(finite && fmax > 0.0, "16:1: a finite, non-zero force");
    }

    status = check.summary("TurbForcing");
  }
  amrex::Finalize();
  return status;
}

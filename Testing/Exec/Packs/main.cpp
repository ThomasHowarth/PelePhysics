// Packs of cells (Source/PackMath.H): the functions CEPTR generates on packs,
// one operation for the pack's cells, against the same functions cell by
// cell. exp and log of packs against std::exp and std::log (within 1 ulp);
// the thermodynamics (the same polynomials, coefficients chosen lane by lane
// from each lane's T interval) and productionRate, at random states with
// lanes on both sides of the intervals' bounds, for packs of 2, 4 and 8.
//
// Packs need GCC or Clang on CPUs (PELE_HAS_PACKS); elsewhere the checks are
// skipped.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <sstream>
#include <string>

// Only the mechanism: the CMake build compiles this file with the
// mechanism's source alone
#include "mechanism.H"

#include <AMReX.H>

#include "TestCheck.H"

namespace {

std::string
sci(const double x)
{
  std::ostringstream s;
  s.precision(2);
  s << std::scientific << x;
  return s.str();
}

#ifdef PELE_HAS_PACKS

using pele::physics::pack::Pack;

// The distance in units in the last place between two doubles of the same
// sign (0 for equal values, including two NaNs and two equal infinities)
double
ulps(const double a, const double b)
{
  if (a == b || (std::isnan(a) && std::isnan(b))) {
    return 0.0;
  }
  if (std::isnan(a) || std::isnan(b) || std::signbit(a) != std::signbit(b)) {
    return std::numeric_limits<double>::infinity();
  }
  std::int64_t ia = 0;
  std::int64_t ib = 0;
  std::memcpy(&ia, &a, sizeof(a));
  std::memcpy(&ib, &b, sizeof(b));
  return static_cast<double>(ia > ib ? ia - ib : ib - ia);
}

// exp and log of packs of W, against std::exp and std::log: the worst
// distance in ulp over random arguments and the special values
template <int W>
double
worst_exp_log_ulps(std::mt19937_64& rng)
{
  using V = Pack<W>;
  std::uniform_real_distribution<double> ux(-745.0, 710.0);
  std::uniform_real_distribution<double> ue(-1074.0, 1024.0);
  const double special[] = {
    0.0,
    -0.0,
    1.0,
    -1.0,
    std::numeric_limits<double>::infinity(),
    -std::numeric_limits<double>::infinity(),
    std::numeric_limits<double>::quiet_NaN(),
    std::numeric_limits<double>::denorm_min(),
    std::numeric_limits<double>::min(),
    std::numeric_limits<double>::max(),
    709.78271289338397,
    -708.39641853226408};
  double worst = 0.0;
  auto compare = [&](const V& x) {
    const V e = exp(x);
    for (int l = 0; l < W; ++l) {
      const double ref = std::exp(x[l]);
      // exp gives 0 for a subnormal result
      const bool subnormal =
        ref != 0.0 && std::abs(ref) < std::numeric_limits<double>::min();
      if (!subnormal) {
        worst = std::max(worst, ulps(e[l], ref));
      } else if (e[l] != 0.0) {
        worst = std::numeric_limits<double>::infinity();
      }
    }
    const V lg = log(x);
    for (int l = 0; l < W; ++l) {
      worst = std::max(worst, ulps(lg[l], std::log(x[l])));
    }
  };
  for (int it = 0; it < 20000; ++it) {
    V x;
    for (int l = 0; l < W; ++l) {
      // half the lanes for exp's range, half positive over log's
      x[l] = (rng() & 1) != 0U ? ux(rng) : std::exp2(ue(rng));
    }
    compare(x);
  }
  constexpr int nspecial = sizeof(special) / sizeof(special[0]);
  for (int i = 0; i < nspecial; i += W) {
    V x;
    for (int l = 0; l < W; ++l) {
      x[l] = special[std::min(i + l, nspecial - 1)];
    }
    compare(x);
  }
  return worst;
}

// The worst difference of f on packs from f cell by cell, relative to the
// size of each cell's values (the largest |value|, at least 1), over
// random temperatures with lanes at and around 1000 K, the bound of most
// NASA7 intervals
template <int W, int NV, typename Packed, typename Scalar>
double
worst_difference(
  std::mt19937_64& rng,
  const bool concentrations,
  Packed packed,
  Scalar scalar)
{
  using V = Pack<W>;
  std::uniform_real_distribution<double> uT(250.0, 3500.0);
  std::uniform_real_distribution<double> ulog(-10.0, 1.0);
  double worst = 0.0;
  for (int it = 0; it < 2000; ++it) {
    V T;
    V sc[NUM_SPECIES];
    for (int l = 0; l < W; ++l) {
      const auto r = rng() % 8;
      T[l] = r == 0   ? 1000.0
             : r == 1 ? std::nextafter(1000.0, 0.0)
                      : uT(rng);
      for (int k = 0; k < NUM_SPECIES; ++k) {
        sc[k][l] = concentrations ? std::pow(10.0, ulog(rng)) : 0.0;
      }
    }
    V out[NV];
    packed(out, sc, T);
    for (int l = 0; l < W; ++l) {
      amrex::Real scl[NUM_SPECIES];
      for (int k = 0; k < NUM_SPECIES; ++k) {
        scl[k] = sc[k][l];
      }
      amrex::Real ref[NV];
      scalar(ref, scl, T[l]);
      double size = 1.0;
      double diff = 0.0;
      for (int k = 0; k < NV; ++k) {
        size = std::max(size, std::abs(ref[k]));
        const double d = std::abs(out[k][l] - ref[k]);
        diff = std::isnan(d) ? std::numeric_limits<double>::infinity()
                             : std::max(diff, d);
      }
      worst = std::max(worst, diff / size);
    }
  }
  return worst;
}

// The thermodynamics and productionRate on packs of W: the worst relative
// difference from cell by cell
template <int W>
double
worst_mechanism(std::mt19937_64& rng)
{
  using V = Pack<W>;
  double worst = 0.0;
#define PELE_THERMO(f)                                                         \
  worst = std::max(                                                            \
    worst, worst_difference<W, NUM_SPECIES>(                                   \
             rng, false, [](V* o, const V*, const V T) { f<V>(o, T); },        \
             [](amrex::Real* o, const amrex::Real*, const amrex::Real T) {     \
               f(o, T);                                                        \
             }));
  PELE_THERMO(cp_R)
  PELE_THERMO(cv_R)
  PELE_THERMO(gibbs)
  PELE_THERMO(helmholtz)
  PELE_THERMO(speciesEnthalpy)
  PELE_THERMO(speciesInternalEnergy)
  PELE_THERMO(speciesEntropy)
  PELE_THERMO(dcvpRdT)
#undef PELE_THERMO
  worst = std::max(
    worst, worst_difference<W, NUM_SPECIES>(
             rng, true,
             [](V* o, const V* sc, const V T) { productionRate<V>(o, sc, T); },
             [](amrex::Real* o, const amrex::Real* sc, const amrex::Real T) {
               productionRate(o, sc, T);
             }));
  return worst;
}

#endif

int
run()
{
  pele::testing::Checker check;
#ifdef PELE_HAS_PACKS
#ifdef PELE_EXP_BATCHES
  amrex::Print() << "productionRate's exps of T evaluated together "
                    "(PELE_BATCHED_EXP)\n";
#endif
  std::mt19937_64 rng(2027);
  const double ulp_worst = std::max(
    {worst_exp_log_ulps<2>(rng), worst_exp_log_ulps<4>(rng),
     worst_exp_log_ulps<8>(rng)});
  check(
    ulp_worst <= 1.0,
    "exp and log of packs of 2, 4 and 8 within 1 ulp of std::exp and "
    "std::log, special values included (worst " +
      sci(ulp_worst) + ")");
  const double worst = std::max(
    {worst_mechanism<2>(rng), worst_mechanism<4>(rng),
     worst_mechanism<8>(rng)});
  // rounding: exp and log within 1 ulp, and the compiler's contractions to
  // fused multiply-adds, which may differ between the two forms
  check(
    worst <= 1e-12,
    "thermodynamics and productionRate on packs of 2, 4 and 8 as cell by "
    "cell, to rounding (worst relative difference " +
      sci(worst) + ")");
#else
  check.skip(
    "packs of cells: need GCC or Clang on CPUs", "no vector extensions");
#endif
  return check.summary("Packs");
}

} // namespace

int
main(int argc, char* argv[])
{
  amrex::Initialize(argc, argv);
  const int status = run();
  amrex::Finalize();
  return status;
}

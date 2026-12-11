// Prototype CPU benchmark on AMReX's SIMD support: the generated
// productionRate per cell against ProductionRateKernel through
// amrex::ParallelForSIMD, at the native width and twice it.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

#include <AMReX_GpuLaunch.H>

#include "mechanism.H"
#include "production_kernel.H"

constexpr int NS = NUM_SPECIES;

__attribute__((noinline)) void
scalar(int n, const double* T, const double* sc, double* wdot)
{
  for (int i = 0; i < n; ++i) {
    double c[NS], w[NS];
    for (int k = 0; k < NS; ++k) c[k] = sc[k * n + i];
    productionRate(w, c, T[i]);
    for (int k = 0; k < NS; ++k) wdot[k * n + i] = w[k];
  }
}

template <int W>
__attribute__((noinline)) void
packed(int n, const double* T, const double* sc, double* wdot)
{
  using K = ProductionRateKernel<W>;
  amrex::ParallelForSIMD<K>(n, K{{}, n, T, sc, wdot});
}

int main()
{
  const int n = (1 << 14) + 3;  // a remainder for the SIMDindex<1> calls
  std::mt19937 rng(1);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  std::vector<double> T(n), sc(n * NS);
  for (int i = 0; i < n; ++i) T[i] = 300.0 + 2500.0 * u(rng);
  for (auto& c : sc) c = 10.0 * std::pow(10.0, -6.0 * u(rng));
  std::vector<double> ref(n * NS), out(n * NS);
  scalar(n, T.data(), sc.data(), ref.data());

  auto time = [&](const char* name, auto f) {
    f(n, T.data(), sc.data(), out.data());
    const int reps = 20;
    auto t0 = std::chrono::steady_clock::now();
    for (int r = 0; r < reps; ++r) f(n, T.data(), sc.data(), out.data());
    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    double worst = 0.0;
    for (int k = 0; k < NS; ++k) {
      double scale = 0.0;
      for (int i = 0; i < n; ++i) scale = std::max(scale, std::abs(ref[k * n + i]));
      if (scale == 0.0) continue;  // inert species
      for (int i = 0; i < n; ++i)
        worst = std::max(worst, std::abs(out[k * n + i] - ref[k * n + i]) / scale);
    }
    std::printf("%-34s %8.1f ns/cell   max diff %.1e\n", name, 1e9 * s / (reps * n), worst);
    return s;
  };
  constexpr int nat = amrex::simd::native_simd_size_real;
  std::printf("native SIMD width %d (AMREX_USE_SIMD %s)\n", nat,
#ifdef AMREX_USE_SIMD
              "on"
#else
              "off"
#endif
  );
  double s0 = time("generated, per cell", scalar);
  double s1 = time("ParallelForSIMD, native width", packed<nat>);
  double s2 = time("ParallelForSIMD, twice native", packed<2 * nat>);
  std::printf("speedup %.2fx (native), %.2fx (twice native)\n", s0 / s1, s0 / s2);
}

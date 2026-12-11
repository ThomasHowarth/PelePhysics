// Prototype benchmark: a generated productionRate per cell (scalar) against
// the same code as a template over the value type, per cell (double) and on
// packs of cells (simd, libmvec math). SoA inputs and outputs, as in Pele.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

#include "mechanism.H"
#include "mechanism_simd.H"
#include "chem_arrays.H"

using V = pele_simd::native;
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

__attribute__((noinline)) void
templ(int n, const double* T, const double* sc, double* wdot)
{
  for (int i = 0; i < n; ++i) {
    double c[NS], w[NS];
    for (int k = 0; k < NS; ++k) c[k] = sc[k * n + i];
    pele_simd::productionRate<double>(w, c, T[i]);
    for (int k = 0; k < NS; ++k) wdot[k * n + i] = w[k];
  }
}

__attribute__((noinline)) void
loops(int n, const double* T, const double* sc, double* wdot)
{
  for (int i = 0; i < n; ++i) {
    double c[NS], w[NS];
    for (int k = 0; k < NS; ++k) c[k] = sc[k * n + i];
    pele_arrays::productionRate(w, c, T[i]);
    for (int k = 0; k < NS; ++k) wdot[k * n + i] = w[k];
  }
}

__attribute__((noinline)) void
packed(int n, const double* T, const double* sc, double* wdot)
{
  namespace stdx = std::experimental;
  for (int i = 0; i < n; i += V::size()) {
    V c[NS], w[NS];
    for (int k = 0; k < NS; ++k) c[k].copy_from(&sc[k * n + i], stdx::element_aligned);
    pele_simd::productionRate<V>(w, c, V(&T[i], stdx::element_aligned));
    for (int k = 0; k < NS; ++k) w[k].copy_to(&wdot[k * n + i], stdx::element_aligned);
  }
}

int main()
{
  const int n = 1 << 14;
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
    // Difference relative to each species' largest rate over the cells
    double worst = 0.0;
    for (int k = 0; k < NS; ++k) {
      double scale = 0.0;
      for (int i = 0; i < n; ++i) scale = std::max(scale, std::abs(ref[k * n + i]));
      for (int i = 0; i < n; ++i)
        worst = std::max(worst, std::abs(out[k * n + i] - ref[k * n + i]) / scale);
    }
    std::printf("%-26s %8.1f ns/cell   max diff %.1e\n", name, 1e9 * s / (reps * n), worst);
    return s;
  };
  double s0 = time("scalar (generated)", scalar);
  time("template<double>", templ);
  time("loops over tables", loops);
  double s2 = time("template<simd>, libmvec", packed);
  std::printf("speedup %.2fx with %zu lanes\n", s0 / s2, V::size());
}

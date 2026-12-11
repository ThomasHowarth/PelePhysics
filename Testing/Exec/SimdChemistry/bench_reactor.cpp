// Reactor chemistry on the CPU: the e-reactor right-hand side (fKernelSpec)
// and the analytic Jacobian (RTY2JAC), generated scalar code per cell
// against the templates through amrex::ParallelForSIMD: one cell at a time
// (W = 1), and packs of 4 and 8 cells.
#include <chrono>

#include <AMReX_GpuLaunch.H>

#include "reactor_data.H"
#include "chem_kernels.H"

template <typename F>
double
seconds(F f, int reps)
{
  f();
  auto t0 = std::chrono::steady_clock::now();
  for (int r = 0; r < reps; ++r) f();
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / reps;
}

int main()
{
  const int n = (1 << 13) + 3;
  States s(n);
  std::vector<double> ydot_ref(size_t(n) * NS), Tdot_ref(n), ydot(ydot_ref.size()), Tdot(n);
  std::vector<double> J_ref(size_t(n) * NJ), J(J_ref.size());
  std::vector<int> iters(n);

  std::printf("%-28s %10s %9s %10s\n", "right-hand side", "ns/cell", "speedup", "max diff");
  auto rhs_ref = [&] {
    for (int i = 0; i < n; ++i)
      reference_rhs(i, n, s.rhoY.data(), s.Tguess.data(), s.rhoe.data(), s.rhoesrc.data(),
                    s.rYs.data(), ydot_ref.data(), Tdot_ref.data());
  };
  const double t_rhs = seconds(rhs_ref, 10);
  std::printf("%-28s %10.1f\n", "generated, per cell", 1e9 * t_rhs / n);
  auto rhs = [&]<int W, bool Poly = false>(std::integral_constant<int, W>,
                                           std::bool_constant<Poly> = {}) {
    using K = RhsKernel<W, Poly>;
    K k{{}, n, s.rhoY.data(), s.Tguess.data(), s.rhoe.data(), s.rhoesrc.data(), s.rYs.data(),
        ydot.data(), Tdot.data(), iters.data()};
    std::fill(iters.begin(), iters.end(), -1);
    const double t = seconds([&] { amrex::ParallelForSIMD<W>(n, k); }, 10);
    std::vector<double> out = ydot, ref = ydot_ref;
    out.insert(out.end(), Tdot.begin(), Tdot.end());
    ref.insert(ref.end(), Tdot_ref.begin(), Tdot_ref.end());
    double it = 0.0;
    int calls = 0;
    for (int i : iters) if (i >= 0) it += i, ++calls;
    char name[64];
    std::snprintf(name, sizeof name, "%s, %d cell(s) at once", Poly ? "mixture poly" : "template", W);
    std::printf("%-28s %10.1f %8.2fx %10.1e   Newton iterations per call %.2f\n", name,
                1e9 * t / n, t_rhs / t, max_diff(ref, out, n), it / calls);
  };
  rhs(std::integral_constant<int, 1>{});
  rhs(std::integral_constant<int, 4>{});
  rhs(std::integral_constant<int, 8>{});
  // The T solve on the mixture's polynomials: one NASA midpoint (species 0's)
  // for all species, apart from those with the same coefficients on both sides
  for (int k = 1; k < NS; ++k) {
    const bool same = std::equal(&pele_nasa_lo[7 * k], &pele_nasa_lo[7 * k + 7], &pele_nasa_hi[7 * k]);
    if (pele_tmid[k] != pele_tmid[0] && !same) {
      std::printf("species midpoints differ: no mixture-polynomial T solve\n");
      return 1;
    }
  }
  rhs(std::integral_constant<int, 1>{}, std::true_type{});
  rhs(std::integral_constant<int, 4>{}, std::true_type{});
  rhs(std::integral_constant<int, 8>{}, std::true_type{});

  for (int consP : {0, 1}) {
    std::printf("\nJacobian, consP = %d\n", consP);
    const double t_jac = seconds([&] {
      for (int i = 0; i < n; ++i)
        reference_jac(i, n, s.rho.data(), s.T.data(), s.Y.data(), J_ref.data(), consP);
    }, 5);
    std::printf("%-28s %10.1f\n", "generated, per cell", 1e9 * t_jac / n);
    auto jac = [&]<int W>(std::integral_constant<int, W>) {
      JacKernel<W> k{{}, n, s.rho.data(), s.T.data(), s.Y.data(), J.data(), consP};
      const double t = seconds([&] { amrex::ParallelForSIMD<W>(n, k); }, 5);
      char name[64];
      std::snprintf(name, sizeof name, "template, %d cell(s) at once", W);
      std::printf("%-28s %10.1f %8.2fx %10.1e\n", name, 1e9 * t / n, t_jac / t,
                  max_diff(J_ref, J, n));
    };
    jac(std::integral_constant<int, 1>{});
    jac(std::integral_constant<int, 4>{});
    jac(std::integral_constant<int, 8>{});
  }
}

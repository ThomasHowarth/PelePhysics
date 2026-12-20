// Benchmark of the sparse LU kernels of the custom CVODE solvers
// (Source/Reactions/SparseLU.H) on one core, for the full Jacobian's pattern
// (JacobianLU) and the preconditioner's (JacobianPrecondLU): the time per
// cell of a factorization of I - gamma J and of a solve, for random states of
// the mechanism, as the reactors form the matrix.
//   cell     one cell at a time (the CPU solvers today)
//   cell+r1  the same at constant volume, for a pattern with a rank-1 rest
//            (LU::rank1): the Sherman-Morrison formula's z after the
//            factors, and its update after each solve
//   pack W   W cells at a time: a vector of W values per entry (GCC and
//            Clang vector extensions), each operation on the W cells
//   dense    SUNDIALS' pivoted dense LU (denseAJ_direct), for scale
// Then productionRate, one cell at a time and on packs (Source/PackMath.H);
// built with PELE_BATCHED_EXP=TRUE, with its exps of T evaluated together.
// err: the largest difference of a cell's solution from the cell kernel's,
// relative to the largest unknown of the cell's (the packs do the same
// operations, lane by lane: 0).
//
// Usage: SparseLUBench [gamma (1e-7)] [cells (256, a multiple of 8)]

#include "mechanism.H"
#include "SparseLU.H"

#include <sundials/sundials_dense.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

namespace {

using Real = amrex::Real;
using pele::physics::reactions::sparse_lu_factor;
using pele::physics::reactions::sparse_lu_rank1_factor;
using pele::physics::reactions::sparse_lu_rank1_solve;
using pele::physics::reactions::sparse_lu_solve;

typedef double Pack2 __attribute__((vector_size(2 * sizeof(double))));
typedef double Pack4 __attribute__((vector_size(4 * sizeof(double))));
typedef double Pack8 __attribute__((vector_size(8 * sizeof(double))));

// the largest |x[i] - ref[i]| over the largest |ref[i]| of a cell's N unknowns
template <typename X>
double
cell_error(X x, const double* ref, const int N)
{
  double d = 0.0;
  double m = 0.0;
  for (int i = 0; i < N; ++i) {
    d = std::max(d, std::abs(x(i) - ref[i]));
    m = std::max(m, std::abs(ref[i]));
  }
  return m > 0.0 ? d / m : d;
}

// the best of 7 runs of f, in seconds
template <typename F>
double
best(F&& f)
{
  double m = 1e300;
  for (int k = 0; k < 7; ++k) {
    const auto t0 = std::chrono::steady_clock::now();
    f();
    m = std::min(
      m, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
           .count());
  }
  return m;
}

template <typename LU>
void
bench(const char* label, const Real gamma, const int ncell)
{
  constexpr int N = LU::n;
  // repetitions: about 0.2 s a variant
  const int reps = std::max(
    3, static_cast<int>(4e7 / (ncell * static_cast<double>(LU::nnz) * 30)));

  // the matrices, from LU::jacobian through jac_entry as the reactors form
  // them, at random states (10% of the species absent)
  std::mt19937_64 gen(12345);
  std::uniform_real_distribution<Real> uni(0.0, 1.0);
  const std::size_t nnz = LU::nnz;
  std::vector<Real> A0(ncell * nnz), rhs(static_cast<std::size_t>(ncell) * N);
  std::vector<Real> Jl(LU::njac);
  // gamma u, the rank-1 rest at constant volume (LU::rank1)
  std::vector<Real> u0(LU::rank1 ? static_cast<std::size_t>(ncell) * N : 0);
  std::vector<Real> Jr(LU::rank1 ? nnz : 0);
  for (int c = 0; c < ncell; ++c) {
    Real sc[NUM_SPECIES];
    for (auto& v : sc) {
      v = uni(gen) < 0.1 ? 0.0 : uni(gen) + 1e-6;
    }
    const Real T = 300.0 + 2500.0 * uni(gen);
    std::fill(Jl.begin(), Jl.end(), 0.0);
    LU::jacobian(Jl.data(), sc, T, 1);
    for (int i = 0; i < N; ++i) {
      for (int s = LU::row_ptr()[i]; s < LU::row_ptr()[i + 1]; ++s) {
        const int e = LU::jac_entry()[s];
        A0[c * nnz + s] =
          (LU::col_idx()[s] == i ? 1.0 : 0.0) - (e < 0 ? 0.0 : gamma * Jl[e]);
      }
    }
    if constexpr (LU::rank1) {
      LU::jacobian_lu(Jr.data(), u0.data() + c * N, sc, T, 0);
      for (int i = 0; i < N; ++i) {
        u0[c * N + i] *= gamma;
      }
    }
    for (int i = 0; i < N; ++i) {
      rhs[c * N + i] = uni(gen) - 0.5;
    }
  }

  std::printf(
    "\n%s: n %d, nnz %d (%.0f%% of dense), dense block %d, gamma %g, %d "
    "cells\n",
    label, N, LU::nnz, 100.0 * LU::nnz / (N * N), LU::dense_n, gamma, ncell);
  std::printf(
    "%-8s %11s %10s %12s %9s\n", "kernel", "factor_us", "solve_us",
    "f+3solves_us", "err");
  auto report = [&](const char* name, double tf, double ts, double err) {
    const double f = 1e6 * tf / (reps * static_cast<double>(ncell));
    const double s = 1e6 * ts / (reps * static_cast<double>(ncell));
    std::printf(
      "%-8s %11.3f %10.3f %12.3f %9.1e\n", name, f, s, f + 3 * s, err);
  };
  // the time of the copies that restore the matrices, to subtract: taken
  // before the factorizations, whose factors the solves then use
  auto copy_time = [&](auto& w, const auto& w0) {
    return best([&] {
      for (int r = 0; r < reps; ++r) {
        std::memcpy(w.data(), w0.data(), w0.size() * sizeof(w0[0]));
        asm volatile("" : : "r"(w.data()) : "memory");
      }
    });
  };

  // one cell at a time
  std::vector<Real> A(A0.size()), xref(rhs.size());
  {
    int fail = 0;
    const double tcopy = copy_time(A, A0);
    const double tf =
      best([&] {
        for (int r = 0; r < reps; ++r) {
          std::memcpy(A.data(), A0.data(), A0.size() * sizeof(Real));
          for (int c = 0; c < ncell; ++c) {
            fail |= sparse_lu_factor<LU>(A.data() + c * nnz);
          }
        }
      }) -
      tcopy;
    const double ts = best([&] {
      for (int r = 0; r < reps; ++r) {
        for (int c = 0; c < ncell; ++c) {
          sparse_lu_solve<LU>(
            A.data() + c * nnz, xref.data() + c * N, rhs.data() + c * N);
        }
      }
    });
    if (fail != 0) {
      std::printf("cell: zero pivot\n");
    }
    report("cell", tf, ts, 0.0);
  }
  if constexpr (LU::rank1) {
    // v: 1 in the species columns (the mechanism's variables)
    const auto v = [](const int i) { return i < NUM_SPECIES ? 1.0 : 0.0; };
    std::vector<Real> z(u0.size()), x(rhs.size());
    int fail = 0;
    const double tcopy = copy_time(A, A0) + copy_time(z, u0);
    const double tf =
      best([&] {
        for (int r = 0; r < reps; ++r) {
          std::memcpy(A.data(), A0.data(), A0.size() * sizeof(Real));
          std::memcpy(z.data(), u0.data(), u0.size() * sizeof(Real));
          for (int c = 0; c < ncell; ++c) {
            fail |= sparse_lu_factor<LU>(A.data() + c * nnz);
            fail |= sparse_lu_rank1_factor<LU>(
              A.data() + c * nnz, z.data() + c * N, v);
          }
        }
      }) -
      tcopy;
    const double ts = best([&] {
      for (int r = 0; r < reps; ++r) {
        for (int c = 0; c < ncell; ++c) {
          sparse_lu_solve<LU>(
            A.data() + c * nnz, x.data() + c * N, rhs.data() + c * N);
          sparse_lu_rank1_solve<LU>(z.data() + c * N, x.data() + c * N, v);
        }
      }
    });
    if (fail != 0) {
      std::printf("cell+r1: zero pivot\n");
    }
    report("cell+r1", tf, ts, 0.0);
  }

  // W cells at a time
  auto packs = [&](auto tag, const char* name) {
    using V = decltype(tag);
    constexpr int W = sizeof(V) / sizeof(double);
    const int npack = ncell / W;
    std::vector<V> P0(npack * nnz), P(P0.size());
    std::vector<V> b(static_cast<std::size_t>(npack) * N), x(b.size());
    for (int p = 0; p < npack; ++p) {
      for (int lane = 0; lane < W; ++lane) {
        const int c = p * W + lane;
        for (std::size_t s = 0; s < nnz; ++s) {
          P0[p * nnz + s][lane] = A0[c * nnz + s];
        }
        for (int i = 0; i < N; ++i) {
          b[p * N + i][lane] = rhs[c * N + i];
        }
      }
    }
    int fail = 0;
    const double tcopy = copy_time(P, P0);
    const double tf =
      best([&] {
        for (int r = 0; r < reps; ++r) {
          std::memcpy(P.data(), P0.data(), P0.size() * sizeof(V));
          for (int p = 0; p < npack; ++p) {
            fail |= sparse_lu_factor<LU>(P.data() + p * nnz);
          }
        }
      }) -
      tcopy;
    const double ts = best([&] {
      for (int r = 0; r < reps; ++r) {
        for (int p = 0; p < npack; ++p) {
          sparse_lu_solve<LU>(
            P.data() + p * nnz, x.data() + p * N, b.data() + p * N);
        }
      }
    });
    double err = 0.0;
    for (int p = 0; p < npack; ++p) {
      for (int lane = 0; lane < W; ++lane) {
        err = std::max(
          err, cell_error(
                 [&](int i) { return x[p * N + i][lane]; },
                 xref.data() + (p * W + lane) * N, N));
      }
    }
    if (fail != 0) {
      std::printf("%s: zero pivot\n", name);
    }
    report(name, tf, ts, err);
  };
  packs(Pack2{}, "pack 2");
  packs(Pack4{}, "pack 4");
  packs(Pack8{}, "pack 8");

  // SUNDIALS' pivoted dense LU, column-major
  {
    const std::size_t nn = static_cast<std::size_t>(N) * N;
    std::vector<Real> D0(ncell * nn, 0.0), D(D0.size());
    for (int c = 0; c < ncell; ++c) {
      for (int i = 0; i < N; ++i) {
        for (int s = LU::row_ptr()[i]; s < LU::row_ptr()[i + 1]; ++s) {
          D0[c * nn + LU::col_idx()[s] * N + i] = A0[c * nnz + s];
        }
      }
    }
    std::vector<Real*> cols(static_cast<std::size_t>(ncell) * N);
    for (int c = 0; c < ncell; ++c) {
      for (int k = 0; k < N; ++k) {
        cols[c * N + k] = D.data() + c * nn + static_cast<std::size_t>(k) * N;
      }
    }
    std::vector<sunindextype> piv(static_cast<std::size_t>(ncell) * N);
    std::vector<Real> x(rhs.size());
    const double tcopy = copy_time(D, D0);
    const double tf =
      best([&] {
        for (int r = 0; r < reps; ++r) {
          std::memcpy(D.data(), D0.data(), D0.size() * sizeof(Real));
          for (int c = 0; c < ncell; ++c) {
            SUNDlsMat_denseGETRF(cols.data() + c * N, N, N, piv.data() + c * N);
          }
        }
      }) -
      tcopy;
    const double ts = best([&] {
      for (int r = 0; r < reps; ++r) {
        for (int c = 0; c < ncell; ++c) {
          std::memcpy(x.data() + c * N, rhs.data() + c * N, N * sizeof(Real));
          SUNDlsMat_denseGETRS(
            cols.data() + c * N, N, piv.data() + c * N, x.data() + c * N);
        }
      }
    });
    double err = 0.0;
    for (int c = 0; c < ncell; ++c) {
      err = std::max(
        err, cell_error(
               [&](int i) { return x[c * N + i]; }, xref.data() + c * N, N));
    }
    report("dense", tf, ts, err);
  }
}

// productionRate (CEPTR) one cell at a time and on packs of W cells, at
// random states: the time per cell, and the largest difference from one
// cell at a time relative to the cell's largest rate (rounding: the packs'
// exp and log are within 1 ulp of std::exp and std::log)
template <int W>
void
rates_pack(
  const std::vector<Real>& sc,
  const std::vector<Real>& T,
  const std::vector<Real>& ref,
  const int ncell,
  const double tcell)
{
  using V = pele::physics::pack::Pack<W>;
  constexpr int NS = NUM_SPECIES;
  std::vector<V> scp(static_cast<std::size_t>(ncell / W) * NS);
  std::vector<V> Tp(ncell / W);
  std::vector<V> wp(scp.size());
  for (int c = 0; c < ncell; ++c) {
    Tp[c / W][c % W] = T[c];
    for (int k = 0; k < NS; ++k) {
      scp[(c / W) * NS + k][c % W] = sc[c * NS + k];
    }
  }
  const double t = best([&] {
    for (int p = 0; p < ncell / W; ++p) {
      productionRate<V>(&wp[p * NS], &scp[p * NS], Tp[p]);
    }
  });
  double err = 0.0;
  for (int c = 0; c < ncell; ++c) {
    err = std::max(
      err, cell_error(
             [&](int k) { return wp[(c / W) * NS + k][c % W]; },
             ref.data() + c * NS, NS));
  }
  std::printf(
    "  pack %d%s %10.3f us %7.2fx  err %.1e\n", W,
    W == pele::physics::pack::native_lanes ? "*" : " ", t / ncell * 1e6,
    tcell / t, err);
}

void
rates(const int ncell)
{
  constexpr int NS = NUM_SPECIES;
  std::mt19937_64 rng(11);
  std::uniform_real_distribution<double> uT(300.0, 2800.0);
  std::uniform_real_distribution<double> ulog(-8.0, 1.0);
  std::vector<Real> sc(static_cast<std::size_t>(ncell) * NS);
  std::vector<Real> T(ncell);
  std::vector<Real> ref(sc.size());
  for (int c = 0; c < ncell; ++c) {
    T[c] = uT(rng);
    for (int k = 0; k < NS; ++k) {
      sc[c * NS + k] = std::pow(10.0, ulog(rng));
    }
  }
  const double tcell = best([&] {
    for (int c = 0; c < ncell; ++c) {
      productionRate(&ref[c * NS], &sc[c * NS], T[c]);
    }
  });
  std::printf(
    "productionRate, %d species (time per cell; * the native width)\n", NS);
  std::printf("  cell   %10.3f us\n", tcell / ncell * 1e6);
  rates_pack<2>(sc, T, ref, ncell, tcell);
  rates_pack<4>(sc, T, ref, ncell, tcell);
  rates_pack<8>(sc, T, ref, ncell, tcell);
}

} // namespace

int
main(int argc, char* argv[])
{
  const Real gamma = argc > 1 ? std::atof(argv[1]) : 1e-7;
  const int ncell = argc > 2 ? std::atoi(argv[2]) : 256;
  if (ncell <= 0 || ncell % 8 != 0) {
    std::printf("cells must be a positive multiple of 8\n");
    return 1;
  }
  bench<JacobianLU>("JacobianLU", gamma, ncell);
  bench<JacobianPrecondLU>("JacobianPrecondLU", gamma, ncell);
  rates(ncell);
  return 0;
}

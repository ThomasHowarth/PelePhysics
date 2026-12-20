// The CSR Jacobians CEPTR generates (aJacobian_csr, aJacobian_precond_csr)
// against the dense ones, and the SPARSITY_* functions against their
// patterns, at random states with both consP. Also the patterns of the LU
// factors (JacobianLU, JacobianPrecondLU): their map from the Jacobian
// (jac_entry, each Jacobian entry used once), and the CEPTR solvers' sparse
// LU (Source/Reactions/SparseLU.H) on I - gamma J, assembled through that map,
// against a pivoted dense solve.

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <utility>

// Only the mechanism: the CMake build compiles this file with the
// mechanism's source alone
#include "mechanism.H"
#include "SparseLU.H"

#include <AMReX.H>
#include <AMReX_Vector.H>

#include "TestCheck.H"

namespace {

constexpr int N = NUM_SPECIES + 1;

struct Pattern
{
  amrex::Vector<int> row_ptr = amrex::Vector<int>(N + 1);
  amrex::Vector<int> col_idx;
};

// Well formed: increasing row pointers, sorted columns in range, and the
// diagonal, the temperature row and the temperature column present
bool
well_formed(const Pattern& p)
{
  if (p.row_ptr[0] != 0 || std::cmp_not_equal(p.row_ptr[N], p.col_idx.size())) {
    return false;
  }
  for (int m = 0; m < N; ++m) {
    const int begin = p.row_ptr[m];
    const int end = p.row_ptr[m + 1];
    if (end <= begin) {
      return false;
    }
    bool diagonal = false;
    for (int i = begin; i < end; ++i) {
      const int k = p.col_idx[i];
      if (k < 0 || k >= N || (i > begin && k <= p.col_idx[i - 1])) {
        return false;
      }
      diagonal = diagonal || k == m;
    }
    if (!diagonal || p.col_idx[end - 1] != N - 1) {
      return false;
    }
  }
  return p.row_ptr[N] - p.row_ptr[N - 1] == N;
}

// The CSR values match the dense matrix's entries, and the dense matrix is
// zero outside the pattern. The two can differ by rounding: a compiler may
// fuse multiplies and adds (FMA) differently in the CSR form's unrolled
// sums than in the dense form's loops, so each entry is compared within a
// few roundings of its row's largest entry.
template <typename Dense, typename Csr>
bool
matches(
  const Pattern& p,
  const amrex::Real* sc,
  const amrex::Real T,
  const int consP,
  Dense dense,
  Csr csr)
{
  amrex::Vector<amrex::Real> J(N * N);
  amrex::Vector<amrex::Real> Jv(p.col_idx.size());
  dense(J.data(), sc, T, consP);
  csr(Jv.data(), sc, T, consP);
  constexpr amrex::Real tol = 64 * std::numeric_limits<amrex::Real>::epsilon();
  amrex::Vector<char> in_pattern(N * N, 0);
  for (int m = 0; m < N; ++m) {
    amrex::Real row_max = 0.0;
    for (int k = 0; k < N; ++k) {
      row_max = std::max(row_max, std::abs(J[k * N + m]));
    }
    for (int i = p.row_ptr[m]; i < p.row_ptr[m + 1]; ++i) {
      const int k = p.col_idx[i];
      in_pattern[k * N + m] = 1;
      if (!(std::abs(Jv[i] - J[k * N + m]) <= tol * row_max)) {
        return false;
      }
    }
  }
  for (int i = 0; i < N * N; ++i) {
    if (!in_pattern[i] && J[i] != 0.0) {
      return false;
    }
  }
  return true;
}

// SPARSITY_PREPROC_SYST_CSR, in base 1 on two cells, and
// SPARSITY_PREPROC_CSC give the pattern
bool
sparsity_matches(const Pattern& p, const int consP)
{
  const int nnz = static_cast<int>(p.col_idx.size());
  int count = 0;
  SPARSITY_INFO_SYST(&count, &consP, 2);
  if (count != 2 * nnz) {
    return false;
  }
  amrex::Vector<int> col_vals(2 * nnz);
  amrex::Vector<int> row_ptr(2 * N + 1);
  SPARSITY_PREPROC_SYST_CSR(col_vals.data(), row_ptr.data(), &consP, 2, 1);
  // row r is row r % N of cell r / N (the last pointer, cell 2's first)
  for (int r = 0; r <= 2 * N; ++r) {
    if (row_ptr[r] != 1 + (r / N) * nnz + p.row_ptr[r % N]) {
      return false;
    }
  }
  for (int c = 0; c < 2; ++c) {
    for (int i = 0; i < nnz; ++i) {
      if (col_vals[c * nnz + i] != 1 + c * N + p.col_idx[i]) {
        return false;
      }
    }
  }
  // the CSC pattern, back to CSR
  amrex::Vector<int> row_vals(nnz);
  amrex::Vector<int> col_ptr(N + 1);
  SPARSITY_PREPROC_CSC(row_vals.data(), col_ptr.data(), &consP, 1);
  amrex::Vector<int> next(p.row_ptr.begin(), p.row_ptr.end() - 1);
  for (int k = 0; k < N; ++k) {
    for (int i = col_ptr[k]; i < col_ptr[k + 1]; ++i) {
      const int m = row_vals[i];
      if (next[m] >= p.row_ptr[m + 1] || p.col_idx[next[m]] != k) {
        return false;
      }
      ++next[m];
    }
  }
  return true;
}

// The pattern of the LU factors (JacobianLU, JacobianPrecondLU): order is a
// permutation with the temperature last; each row holds its columns in that
// order, with its diagonal at diag; it holds the Jacobian's pattern and is
// closed under the factorization (each lower entry (i, k) brings the upper
// part of row k into row i); and jac_entry maps each entry to the same entry
// of the CSR Jacobian, or -1 for fill-in, using each Jacobian entry once
template <typename LU>
bool
lu_pattern_ok(const Pattern& jac)
{
  static_assert(LU::n == N);
  std::vector<int> rank(N, -1);
  for (int t = 0; t < N; ++t) {
    const int i = LU::order()[t];
    if (i < 0 || i >= N || rank[i] >= 0) {
      return false;
    }
    rank[i] = t;
  }
  if (
    LU::order()[N - 1] != N - 1 || LU::row_ptr()[0] != 0 ||
    LU::row_ptr()[N] != LU::nnz) {
    return false;
  }
  std::vector<std::vector<int>> rows(N);
  for (int i = 0; i < N; ++i) {
    const int begin = LU::row_ptr()[i];
    const int end = LU::row_ptr()[i + 1];
    if (
      LU::diag()[i] < begin || LU::diag()[i] >= end ||
      LU::col_idx()[LU::diag()[i]] != i) {
      return false;
    }
    for (int s = begin; s < end; ++s) {
      const int k = LU::col_idx()[s];
      if (k < 0 || k >= N || (s > begin && rank[k] <= rank[rows[i].back()])) {
        return false;
      }
      rows[i].push_back(k);
    }
  }
  auto has = [&rows](const int i, const int k) {
    return std::find(rows[i].begin(), rows[i].end(), k) != rows[i].end();
  };
  // every entry of J, but with a rank-1 rest (LU::rank1: the
  // constant-pressure pattern) those of the species block it holds apart
  for (int m = 0; m < N; ++m) {
    for (int i = jac.row_ptr[m]; i < jac.row_ptr[m + 1]; ++i) {
      const bool apart =
        LU::rank1 && m < NUM_SPECIES && jac.col_idx[i] < NUM_SPECIES;
      if (!has(m, jac.col_idx[i]) && !apart) {
        return false;
      }
    }
  }
  for (int i = 0; i < N; ++i) {
    for (const int k : rows[i]) {
      if (rank[k] < rank[i]) {
        for (const int j : rows[k]) {
          if (rank[j] > rank[k] && !has(i, j)) {
            return false;
          }
        }
      }
    }
  }
  if (!LU::csr || LU::njac != jac.row_ptr[N]) {
    return false;
  }
  std::vector<int> used(LU::njac, 0);
  for (int i = 0; i < N; ++i) {
    for (int s = LU::row_ptr()[i]; s < LU::row_ptr()[i + 1]; ++s) {
      const int e = LU::jac_entry()[s];
      if (e < 0) {
        continue;
      }
      if (
        e < jac.row_ptr[i] || e >= jac.row_ptr[i + 1] ||
        jac.col_idx[e] != LU::col_idx()[s]) {
        return false;
      }
      ++used[e];
    }
  }
  for (int m = 0; m < N; ++m) {
    for (int e = jac.row_ptr[m]; e < jac.row_ptr[m + 1]; ++e) {
      const bool apart =
        LU::rank1 && m < NUM_SPECIES && jac.col_idx[e] < NUM_SPECIES;
      if (used[e] > 1 || (used[e] == 0 && !apart)) {
        return false;
      }
    }
  }
  return true;
}

// x solves the dense M x = b (M row-major), by Gaussian elimination with
// partial pivoting, in the precision F
template <typename F>
std::vector<amrex::Real>
dense_solve(
  const std::vector<long double>& M0, const std::vector<long double>& b0)
{
  std::vector<F> M(M0.begin(), M0.end());
  std::vector<F> b(b0.begin(), b0.end());
  for (int k = 0; k < N; ++k) {
    int piv = k;
    for (int i = k + 1; i < N; ++i) {
      if (std::abs(M[i * N + k]) > std::abs(M[piv * N + k])) {
        piv = i;
      }
    }
    for (int j = 0; j < N; ++j) {
      std::swap(M[k * N + j], M[piv * N + j]);
    }
    std::swap(b[k], b[piv]);
    for (int i = k + 1; i < N; ++i) {
      const F l = M[i * N + k] / M[k * N + k];
      for (int j = k; j < N; ++j) {
        M[i * N + j] -= l * M[k * N + j];
      }
      b[i] -= l * b[k];
    }
  }
  std::vector<amrex::Real> x(N);
  for (int i = N - 1; i >= 0; --i) {
    F s = b[i];
    for (int j = i + 1; j < N; ++j) {
      s -= M[i * N + j] * x[j];
    }
    x[i] = static_cast<amrex::Real>(s / M[i * N + i]);
  }
  return x;
}

// The reference solution of M x = b, for the error checks: the pivoted dense
// solve in long double where long double is wider than double (x86); where it
// is not (Apple arm64, MSVC), the pivoted solve in double, improved by
// iterative refinement with residuals in double-double arithmetic (exact
// products by fma, compensated sums), so that the reference stays more
// accurate than the solves it checks
std::vector<amrex::Real>
reference_solve(
  const std::vector<long double>& M, const std::vector<long double>& b)
{
  if constexpr (
    std::numeric_limits<long double>::digits >
    std::numeric_limits<double>::digits) {
    return dense_solve<long double>(M, b);
  } else {
    std::vector<amrex::Real> x = dense_solve<double>(M, b);
    std::vector<long double> r(N);
    for (int it = 0; it < 3; ++it) {
      for (int m = 0; m < N; ++m) {
        double hi = static_cast<double>(b[m]);
        double lo = 0.0;
        for (int k = 0; k < N; ++k) {
          const auto mk = static_cast<double>(M[m * N + k]);
          const double p = mk * x[k];
          const double p_err = std::fma(mk, x[k], -p);
          // hi - p, exactly, as s + s_err
          const double s = hi - p;
          const double t = s - hi;
          const double s_err = (hi - (s - t)) - (p + t);
          hi = s;
          lo += s_err - p_err;
        }
        r[m] = hi + lo;
      }
      const auto d = dense_solve<double>(M, r);
      for (int i = 0; i < N; ++i) {
        x[i] += d[i];
      }
    }
    return x;
  }
}

std::string
sci(const double v)
{
  std::ostringstream os;
  os.precision(2);
  os << std::scientific << v;
  return os.str();
}

struct LuResult
{
  bool ok = true;
  // the factors and solution in the GPUs' interleaved layout are the same
  bool interleaved_ok = true;
  // and with packs of cells (a vector type: one operation for the pack)
  bool pack_ok = true;
  // jacobian_lu writes, entry by entry, what jac_entry gathers (0 at fill-in;
  // with a rank-1 rest, J less u v^T, to rounding, and J is u v^T outside
  // the pattern)
  bool direct_ok = true;
  double worst_residual = 0.0;
  double worst_error = 0.0;
  double worst_ratio = 0.0;
};

// sparse_lu_factor and sparse_lu_solve, on the pattern LU, solve
// M x = b for M = I - gamma J: the residual relative to |M| |x| + |b|, and
// the error relative to the largest |x| of a pivoted dense solve in long
// double, stay small; solving in place (x is b) gives the same x. With a
// rank-1 rest (LU::rank1, consP 0), J = J_pattern + u v^T: the factors are
// I - gamma J_pattern's, and the Sherman-Morrison formula
// (sparse_lu_rank1_factor and sparse_lu_rank1_solve) adds the rest.
template <typename LU, typename Dense>
void
check_lu(
  LuResult& result,
  const amrex::Real* sc,
  const amrex::Real T,
  const int consP,
  const amrex::Real gamma,
  std::mt19937& gen,
  Dense dense)
{
  using pele::physics::reactions::sparse_lu_factor;
  using pele::physics::reactions::sparse_lu_rank1_factor;
  using pele::physics::reactions::sparse_lu_rank1_solve;
  using pele::physics::reactions::sparse_lu_solve;
  std::vector<amrex::Real> J(N * N);
  dense(J.data(), sc, T, consP);
  // the rank-1 rest's u (from jacobian_lu), and v: 1 in the species columns
  constexpr bool has_rank1 = LU::rank1;
  const bool rank1 = has_rank1 && consP == 0;
  const auto v = [](const int i) { return i < NUM_SPECIES ? 1.0 : 0.0; };
  std::vector<amrex::Real> u(N, 0.0);
  // M = I - gamma J, row-major, and in the LU layout
  std::vector<long double> M(N * N);
  for (int m = 0; m < N; ++m) {
    for (int k = 0; k < N; ++k) {
      M[m * N + k] = (m == k ? 1.0L : 0.0L) - gamma * J[k * N + m];
    }
  }
  // the same, from LU::jacobian through jac_entry, as the reactors form it
  std::vector<amrex::Real> Jl(LU::njac);
  // (from a copy: QSS's aJacobian takes the concentrations non-const)
  std::array<amrex::Real, NUM_SPECIES> c{};
  std::copy(sc, sc + NUM_SPECIES, c.begin());
  LU::jacobian(Jl.data(), c.data(), T, consP);
  if constexpr (LU::direct) {
    std::vector<amrex::Real> Jd(LU::nnz, -1.0);
    std::vector<amrex::Real> ud(N, -1.0);
    LU::jacobian_lu(Jd.data(), rank1 ? ud.data() : nullptr, c.data(), T, consP);
    if (rank1) {
      u = ud;
    }
    // each row's largest |J|, the scale of its rounding
    std::vector<double> jmax(N, 0.0);
    for (int m = 0; m < N; ++m) {
      for (int k = 0; k < N; ++k) {
        jmax[m] = std::max(jmax[m], std::abs(J[k * N + m]));
      }
    }
    for (int m = 0; m < N; ++m) {
      for (int s = LU::row_ptr()[m]; s < LU::row_ptr()[m + 1]; ++s) {
        const int e = LU::jac_entry()[s];
        const amrex::Real j = e < 0 ? 0.0 : Jl[e];
        if (
          rank1
            ? std::abs(Jd[s] + u[m] * v(LU::col_idx()[s]) - j) > 1e-13 * jmax[m]
            : Jd[s] != j) {
          result.direct_ok = false;
        }
      }
    }
    // outside the pattern, J is the rank-1 rest
    for (int m = 0; m < N; ++m) {
      for (int k = 0; k < N; ++k) {
        bool in = false;
        for (int s = LU::row_ptr()[m]; s < LU::row_ptr()[m + 1]; ++s) {
          in = in || LU::col_idx()[s] == k;
        }
        if (!in && std::abs(J[k * N + m] - u[m] * v(k)) > 1e-13 * jmax[m]) {
          result.direct_ok = false;
        }
      }
    }
    // the same as cell 1 of 3, interleaved (the GPUs' layout), leaving the
    // other cells' entries as they were
    std::vector<amrex::Real> Ji(static_cast<std::size_t>(LU::nnz) * 3, -1.0);
    std::vector<amrex::Real> ui(static_cast<std::size_t>(N) * 3, -1.0);
    LU::jacobian_lu(
      Ji.data() + 1, rank1 ? ui.data() + 1 : nullptr, c.data(), T, consP,
      amrex::Long{3});
    for (int s = 0; s < LU::nnz; ++s) {
      const std::size_t at = static_cast<std::size_t>(s) * 3;
      if (Ji[at + 1] != Jd[s] || Ji[at] != -1.0 || Ji[at + 2] != -1.0) {
        result.direct_ok = false;
      }
    }
    if (rank1) {
      for (int i = 0; i < N; ++i) {
        const std::size_t at = static_cast<std::size_t>(i) * 3;
        if (ui[at + 1] != u[i] || ui[at] != -1.0 || ui[at + 2] != -1.0) {
          result.direct_ok = false;
        }
      }
    }
  }
  // I - gamma J_pattern, J_pattern = J - u v^T, in the LU layout
  std::vector<amrex::Real> A(LU::nnz);
  for (int m = 0; m < N; ++m) {
    for (int i = LU::row_ptr()[m]; i < LU::row_ptr()[m + 1]; ++i) {
      const int k = LU::col_idx()[i];
      A[i] = static_cast<amrex::Real>(
        M[m * N + k] + static_cast<long double>(gamma * u[m] * v(k)));
    }
  }
  for (int m = 0; m < N; ++m) {
    double row_max = 0.0;
    for (int i = LU::row_ptr()[m]; i < LU::row_ptr()[m + 1]; ++i) {
      row_max = std::max(row_max, static_cast<double>(std::abs(A[i])));
    }
    for (int i = LU::row_ptr()[m]; i < LU::row_ptr()[m + 1]; ++i) {
      const int e = LU::jac_entry()[i];
      const int k = LU::col_idx()[i];
      const amrex::Real a = (k == m ? 1.0 : 0.0) -
                            (e < 0 ? 0.0 : gamma * Jl[e]) + gamma * u[m] * v(k);
      if (std::abs(a - A[i]) > 1e-13 * row_max) {
        result.ok = false;
      }
    }
  }
  // z of the Sherman-Morrison formula on the factors F (entry s at
  // F[s * st]): gamma u, then sparse_lu_rank1_factor's, in zs (st apart)
  const auto rank1_factor =
    [&](const amrex::Real* F, amrex::Real* zs, const auto st) {
      for (int i = 0; i < N; ++i) {
        zs[i * st] = gamma * u[i];
      }
      return sparse_lu_rank1_factor<LU>(F, zs, v, st);
    };
  std::vector<long double> b(N);
  std::vector<amrex::Real> br(N);
  for (int i = 0; i < N; ++i) {
    br[i] = static_cast<amrex::Real>(
      2.0 * static_cast<double>(gen()) /
        static_cast<double>(std::mt19937::max()) -
      1.0);
    b[i] = br[i];
  }
  // the same matrix as cell 1 of 3, interleaved (entry s at s * 3 + 1), as
  // the GPUs lay out the factors (sparse_lu_form_factor_cells)
  constexpr int nc = 3;
  const amrex::Long stride = nc;
  std::vector<amrex::Real> Ai(static_cast<std::size_t>(nc) * LU::nnz, 0.0);
  for (int s = 0; s < LU::nnz; ++s) {
    Ai[static_cast<std::size_t>(s) * nc + 1] = A[s];
  }
  // and as cell 2 of a pack of 4, whose other cells are the identity: the
  // kernels on packs (one operation for the pack's cells) as the CPUs would
  // run them, cell by cell
  typedef amrex::Real Pack4
    __attribute__((vector_size(4 * sizeof(amrex::Real))));
  std::vector<Pack4> Ap(LU::nnz);
  for (int s = 0; s < LU::nnz; ++s) {
    for (int lane = 0; lane < 4; ++lane) {
      Ap[s][lane] = 0.0;
    }
    Ap[s][2] = A[s];
  }
  for (int i = 0; i < N; ++i) {
    for (int lane = 0; lane < 4; ++lane) {
      if (lane != 2) {
        Ap[LU::diag()[i]][lane] = 1.0;
      }
    }
  }
  std::vector<amrex::Real> z(N);
  if (
    sparse_lu_factor<LU>(A.data()) != 0 ||
    (rank1 && rank1_factor(A.data(), z.data(), 1) != 0)) {
    result.ok = false;
    return;
  }
  std::vector<amrex::Real> x(N);
  sparse_lu_solve<LU>(A.data(), x.data(), br.data());
  if (rank1) {
    sparse_lu_rank1_solve<LU>(z.data(), x.data(), v);
  }
  std::vector<amrex::Real> xi(N);
  // and z interleaved as the factors, and x and b as they are on GPUs
  // with their unknowns interleaved too (unknown i of cell 1 at i * 3 + 1)
  std::vector<amrex::Real> zi(static_cast<std::size_t>(nc) * N, 0.0);
  std::vector<amrex::Real> bi(static_cast<std::size_t>(nc) * N, 0.0);
  std::vector<amrex::Real> xii(static_cast<std::size_t>(nc) * N, 0.0);
  for (int i = 0; i < N; ++i) {
    bi[static_cast<std::size_t>(i) * nc + 1] = br[i];
  }
  if (
    sparse_lu_factor<LU>(Ai.data() + 1, stride) != 0 ||
    (rank1 && rank1_factor(Ai.data() + 1, zi.data() + 1, stride) != 0)) {
    result.interleaved_ok = false;
  } else {
    sparse_lu_solve<LU>(Ai.data() + 1, xi.data(), br.data(), stride);
    sparse_lu_solve<LU>(
      Ai.data() + 1, xii.data() + 1, bi.data() + 1, stride, stride);
    if (rank1) {
      sparse_lu_rank1_solve<LU>(zi.data() + 1, xi.data(), v, stride);
      sparse_lu_rank1_solve<LU>(
        zi.data() + 1, xii.data() + 1, v, stride, stride);
    }
    for (int i = 0; i < N; ++i) {
      if (xii[static_cast<std::size_t>(i) * nc + 1] != x[i]) {
        result.interleaved_ok = false;
      }
    }
    for (int s = 0; s < LU::nnz; ++s) {
      if (Ai[static_cast<std::size_t>(s) * nc + 1] != A[s]) {
        result.interleaved_ok = false;
      }
    }
    if (xi != x) {
      result.interleaved_ok = false;
    }
  }
  std::vector<Pack4> bp(N);
  std::vector<Pack4> xpack(N);
  for (int i = 0; i < N; ++i) {
    for (int lane = 0; lane < 4; ++lane) {
      bp[i][lane] = br[i];
    }
  }
  // z: the other cells' rank-1 rest is 0
  std::vector<Pack4> zp(N);
  bool zp_ok = true;
  if (rank1) {
    for (int i = 0; i < N; ++i) {
      for (int lane = 0; lane < 4; ++lane) {
        zp[i][lane] = lane == 2 ? gamma * u[i] : 0.0;
      }
    }
  }
  if (
    sparse_lu_factor<LU>(Ap.data()) != 0 ||
    (rank1 && sparse_lu_rank1_factor<LU>(Ap.data(), zp.data(), v) != 0)) {
    zp_ok = false;
  }
  if (!zp_ok) {
    result.pack_ok = false;
  } else {
    sparse_lu_solve<LU>(Ap.data(), xpack.data(), bp.data());
    if (rank1) {
      sparse_lu_rank1_solve<LU>(zp.data(), xpack.data(), v);
    }
    for (int s = 0; s < LU::nnz; ++s) {
      if (Ap[s][2] != A[s]) {
        result.pack_ok = false;
      }
    }
    for (int i = 0; i < N; ++i) {
      // cell 2's solution; the identity's, b
      for (int lane = 0; lane < 4; ++lane) {
        if (xpack[i][lane] != (lane == 2 ? x[i] : br[i])) {
          result.pack_ok = false;
        }
      }
    }
  }
  std::vector<amrex::Real> y(br);
  sparse_lu_solve<LU>(A.data(), y.data(), y.data());
  if (rank1) {
    sparse_lu_rank1_solve<LU>(z.data(), y.data(), v);
  }
  if (x != y) {
    result.ok = false;
  }
  // residual of the double M (the matrix the factorization saw)
  double residual = 0.0;
  for (int m = 0; m < N; ++m) {
    long double r = b[m];
    long double scale = std::abs(b[m]);
    for (int k = 0; k < N; ++k) {
      const long double mk = static_cast<amrex::Real>(M[m * N + k]);
      r -= mk * x[k];
      scale += std::abs(mk * x[k]);
    }
    residual = std::max(residual, static_cast<double>(std::abs(r) / scale));
  }
  // against the reference solve (reference_solve), relative to the largest
  // |x|, and the same for a pivoted solve in double, for scale: the error
  // depends on the system's condition, the residual does not
  const auto xd = reference_solve(M, b);
  const auto xp = dense_solve<double>(M, b);
  double xmax = 0.0;
  double error = 0.0;
  for (int i = 0; i < N; ++i) {
    xmax = std::max(xmax, static_cast<double>(std::abs(xd[i])));
    if (!std::isfinite(x[i])) {
      result.ok = false;
    }
  }
  double pivoted = 0.0;
  for (int i = 0; i < N; ++i) {
    error = std::max(error, static_cast<double>(std::abs(x[i] - xd[i])) / xmax);
    pivoted =
      std::max(pivoted, static_cast<double>(std::abs(xp[i] - xd[i])) / xmax);
  }
  result.worst_residual = std::max(result.worst_residual, residual);
  result.worst_error = std::max(result.worst_error, error);
  constexpr double eps = std::numeric_limits<double>::epsilon();
  result.worst_ratio = std::max(result.worst_ratio, error / (pivoted + eps));
  // Without pivoting, large gamma costs digits: with these concentrations,
  // at gamma = 1e-3, residuals reach ~4e-11 and errors ~1e3 times a pivoted
  // solve's (LiDryer, grimech30, heptane_lu_88sk). The bounds are far below
  // what a Newton iteration needs.
  if (!(residual <= 1e-9) || !(error <= 1e4 * pivoted + 1e3 * eps)) {
    result.ok = false;
  }
}

int
run()
{
  pele::testing::Checker check;

  Pattern full;
  full.col_idx.resize(NUM_JAC_ENTRIES);
  aJacobian_csr_pattern(full.row_ptr.data(), full.col_idx.data());
  Pattern precond;
  precond.col_idx.resize(NUM_PRECOND_JAC_ENTRIES);
  aJacobian_precond_csr_pattern(precond.row_ptr.data(), precond.col_idx.data());
  check(well_formed(full), "aJacobian_csr_pattern is well formed");
  check(well_formed(precond), "aJacobian_precond_csr_pattern is well formed");

  check(
    lu_pattern_ok<JacobianLU>(full),
    "JacobianLU: the factors' pattern of aJacobian_csr_pattern, and its "
    "entries' positions in aJacobian_csr");
  check(
    lu_pattern_ok<JacobianPrecondLU>(precond),
    "JacobianPrecondLU: the factors' pattern of "
    "aJacobian_precond_csr_pattern, and its entries' positions in "
    "aJacobian_precond_csr");

  for (const int consP : {0, 1}) {
    const std::string tag = " (consP " + std::to_string(consP) + ")";
    check(
      sparsity_matches(full, consP),
      "SPARSITY_* give aJacobian_csr_pattern" + tag);
    int nnz = 0;
    SPARSITY_INFO_SYST_SIMPLIFIED(&nnz, &consP);
    check(
      nnz == NUM_PRECOND_JAC_ENTRIES,
      "SPARSITY_INFO_SYST_SIMPLIFIED gives NUM_PRECOND_JAC_ENTRIES" + tag);
  }

  // Random states, the same with every standard library (mt19937's output
  // is fixed, the distributions' are not): concentrations in (0, 1] mol/m^3
  // with some zero, and temperatures from 300 K to 2800 K
  std::mt19937 gen(42);
  auto uniform = [&gen] {
    return static_cast<double>(gen()) /
           static_cast<double>(std::mt19937::max());
  };
  bool full_ok = true;
  bool precond_ok = true;
  LuResult lu_full;
  LuResult lu_simplified;
  std::mt19937 rhs_gen(7);
  for (int state = 0; state < 20; ++state) {
    amrex::Real sc[NUM_SPECIES];
    for (auto& c : sc) {
      c = static_cast<amrex::Real>(uniform() < 0.1 ? 0.0 : uniform() + 1e-6);
    }
    const auto T = static_cast<amrex::Real>(300.0 + 2500.0 * uniform());
    for (const int consP : {0, 1}) {
      full_ok =
        full_ok && matches(full, sc, T, consP, aJacobian, aJacobian_csr);
      precond_ok = precond_ok && matches(
                                   precond, sc, T, consP, aJacobian_precond,
                                   aJacobian_precond_csr);
      // gamma = h l0 of CVODE, from small steps to large ones
      for (const amrex::Real gamma : {1e-9, 1e-7, 1e-5, 1e-3}) {
        check_lu<JacobianLU>(lu_full, sc, T, consP, gamma, rhs_gen, aJacobian);
        check_lu<JacobianPrecondLU>(
          lu_simplified, sc, T, consP, gamma, rhs_gen, aJacobian_precond);
      }
    }
  }
  check(full_ok, "aJacobian_csr matches aJacobian, zero outside the pattern");
  check(
    precond_ok, "aJacobian_precond_csr matches aJacobian_precond, zero outside "
                "the pattern");

  check(
    lu_full.ok, "sparse_lu_factor and sparse_lu_solve solve I - gamma "
                "aJacobian (residual " +
                  sci(lu_full.worst_residual) + ", against pivoted " +
                  sci(lu_full.worst_error) + ", " + sci(lu_full.worst_ratio) +
                  " times a pivoted solve's)");
  check(
    lu_simplified.ok,
    "sparse_lu_factor and sparse_lu_solve solve I - gamma aJacobian_precond "
    "(residual " +
      sci(lu_simplified.worst_residual) + ", against pivoted " +
      sci(lu_simplified.worst_error) + ", " + sci(lu_simplified.worst_ratio) +
      " times a pivoted solve's)");
  if (JacobianLU::direct && JacobianPrecondLU::direct) {
    check(
      lu_full.direct_ok && lu_simplified.direct_ok,
      "jacobian_lu writes, in the pattern of the factors, the values "
      "aJacobian_csr and aJacobian_precond_csr give (bit for bit; 0 where "
      "only the factorization fills in; at constant volume with a rank-1 "
      "rest, J less u v^T to rounding, and J is u v^T outside the pattern), "
      "also interleaved with other cells");
  } else {
    amrex::Print() << "  (jacobian_lu not generated: J is gathered)\n";
  }
  check(
    lu_full.pack_ok && lu_simplified.pack_ok,
    "sparse_lu_factor and sparse_lu_solve give the same, bit for bit, on "
    "packs of 4 cells (one operation for the pack's cells)");
  check(
    lu_full.interleaved_ok && lu_simplified.interleaved_ok,
    "sparse_lu_factor and sparse_lu_solve give the same, bit for bit, with "
    "the cells interleaved (the GPUs' layout), the vectors too");
  amrex::Print() << "LU nonzeros: " << JacobianLU::nnz << ", precond "
                 << JacobianPrecondLU::nnz << "\n";
  amrex::Print() << "nonzeros: aJacobian " << NUM_JAC_ENTRIES
                 << ", aJacobian_precond " << NUM_PRECOND_JAC_ENTRIES
                 << ", dense " << N * N << "\n";
  return check.summary("JacobianSparse");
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

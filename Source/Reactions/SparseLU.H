#ifndef PELE_SPARSELU_H
#define PELE_SPARSELU_H

// LU factorization and solve of one cell's system matrix (I - gamma J), for
// the custom linear solvers (solve_type custom_direct, precond_type
// custom_simplified_AJacobian), on the CPU and in GPU kernels.
//
// CEPTR writes the pattern of the factors in mechanism.H (JacobianLU for
// aJacobian, JacobianPrecondLU for aJacobian_precond): the matrix's pattern
// with the entries that the factorization fills in, in compressed sparse row
// (CSR) form (explained in Docs/sphinx/CvodeInPP.rst). The rows
// are eliminated in Pattern::order (the species in a fill-reducing order,
// the temperature last), and the columns of each row are stored in that
// order, so that a row holds its lower part, its diagonal (at Pattern::diag)
// and its upper part, in turn. There is no pivoting.

#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

namespace pele::physics::reactions {

// Factor A (the values of Pattern's layout) in place: the multipliers below
// the diagonal, the upper factor above it and the inverse of each pivot on
// it. Returns 0, or 1 when a pivot is zero. Each row is eliminated in a
// dense work row, so that each update indexes once.
template <typename Pattern>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE int
sparse_lu_factor(amrex::Real* AMREX_RESTRICT A) noexcept
{
  const int* row_ptr = Pattern::row_ptr();
  const int* col_idx = Pattern::col_idx();
  const int* diag = Pattern::diag();
  const int* order = Pattern::order();
  amrex::Real w[Pattern::n];
  for (int t = 0; t < Pattern::n; ++t) {
    const int i = order[t];
    for (int s = row_ptr[i]; s < row_ptr[i + 1]; ++s) {
      w[col_idx[s]] = A[s];
    }
    // eliminate the lower part, in order: each multiplier is final when
    // reached, and its row k is factored already
    for (int s = row_ptr[i]; s < diag[i]; ++s) {
      const int k = col_idx[s];
      const amrex::Real l = w[k] * A[diag[k]];
      w[k] = l;
      for (int u = diag[k] + 1; u < row_ptr[k + 1]; ++u) {
        w[col_idx[u]] -= l * A[u];
      }
    }
    for (int s = row_ptr[i]; s < row_ptr[i + 1]; ++s) {
      A[s] = w[col_idx[s]];
    }
    if (A[diag[i]] == 0.0) {
      return 1;
    }
    A[diag[i]] = 1.0 / A[diag[i]];
  }
  return 0;
}

// Solve A x = b with the factors of sparse_lu_factor; x may be b
template <typename Pattern>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
sparse_lu_solve(
  const amrex::Real* AMREX_RESTRICT A,
  amrex::Real* x,
  const amrex::Real* b) noexcept
{
  const int* row_ptr = Pattern::row_ptr();
  const int* col_idx = Pattern::col_idx();
  const int* diag = Pattern::diag();
  const int* order = Pattern::order();
  // forward: the unit lower factor
  for (int t = 0; t < Pattern::n; ++t) {
    const int i = order[t];
    amrex::Real s = b[i];
    for (int p = row_ptr[i]; p < diag[i]; ++p) {
      s -= A[p] * x[col_idx[p]];
    }
    x[i] = s;
  }
  // backward: the upper factor
  for (int t = Pattern::n - 1; t >= 0; --t) {
    const int i = order[t];
    amrex::Real s = x[i];
    for (int p = diag[i] + 1; p < row_ptr[i + 1]; ++p) {
      s -= A[p] * x[col_idx[p]];
    }
    x[i] = s * A[diag[i]];
  }
}

} // namespace pele::physics::reactions

#endif

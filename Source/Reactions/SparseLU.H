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
//
// The last Pattern::dense_n unknowns of the order form a dense block: each
// of their rows holds every column of the block, as its last dense_n
// entries. Pivots in the block are eliminated with contiguous row
// operations on those entries, which need no indices and vectorize; pivots
// before it, through the pattern. A pattern without dense_n has no block.

#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <type_traits>
#include <utility>

namespace pele::physics::reactions {

// The size of Pattern's dense block (0 for patterns that predate it)
template <typename Pattern>
constexpr int
sparse_lu_dense_n() noexcept
{
  if constexpr (requires { Pattern::dense_n; }) {
    return Pattern::dense_n;
  } else {
    return 0;
  }
}

// Whether Pattern gives the position of each update (update_pos), and the
// positions (nullptr if not)
template <typename Pattern>
constexpr bool
sparse_lu_has_update_pos() noexcept
{
  return requires { Pattern::update_pos(); };
}

template <typename Pattern>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE const auto*
sparse_lu_update_pos() noexcept
{
  if constexpr (sparse_lu_has_update_pos<Pattern>()) {
    return Pattern::update_pos();
  } else {
    return static_cast<const int*>(nullptr);
  }
}

// The stride between consecutive entries of one cell's values: 1 when each
// cell's values are contiguous (the CPUs); on GPUs, the number of cells when
// they are interleaved (entry s of cell c at s * ncells + c), so that
// neighbouring threads, one cell each, read neighbouring addresses.
using SparseLUContiguous = std::integral_constant<int, 1>;

// 1 in T's numbers: T's own, or its elements' for a vector type (a vector
// of floats does not take a double)
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE constexpr auto
sparse_lu_one() noexcept
{
  if constexpr (std::is_arithmetic_v<T>) {
    return T(1);
  } else {
    return std::remove_cv_t<
      std::remove_reference_t<decltype(std::declval<T>()[0])>>(1);
  }
}

// Whether x is zero: for a pack of cells (a vector type, T below), whether
// any of its cells' is
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
sparse_lu_any_zero(const T& x) noexcept
{
  if constexpr (std::is_arithmetic_v<T>) {
    return x == 0.0;
  } else {
    bool zero = false;
    for (int k = 0; k < static_cast<int>(sizeof(T) / sizeof(x[0])); ++k) {
      zero = zero || x[k] == 0.0;
    }
    return zero;
  }
}

// Factor A (the values of Pattern's layout, entry s at A[s * stride]) in
// place: the multipliers below the diagonal, the upper factor above it and
// the inverse of each pivot on it. Returns 0, or 1 when a pivot is zero.
// Each row is eliminated through the pattern in place, at the positions of
// Pattern::update_pos (patterns without them: in a dense work row, so that
// each update indexes once), then, in the dense block, with row operations
// on its contiguous entries.
//
// T is T, or a pack of cells: a vector type (GCC and Clang vector
// extensions) of W values, entry s of W cells, so that each operation does
// the W cells' (the patterns' indices are the same for all). A zero pivot in
// any of them is a zero pivot.
template <
  typename Pattern,
  typename T = amrex::Real,
  typename Stride = SparseLUContiguous>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE int
sparse_lu_factor(T* AMREX_RESTRICT A, const Stride stride = Stride{}) noexcept
{
  constexpr int nb = sparse_lu_dense_n<Pattern>();
  constexpr int start = Pattern::n - nb;
  const int* row_ptr = Pattern::row_ptr();
  const int* col_idx = Pattern::col_idx();
  const int* diag = Pattern::diag();
  const int* order = Pattern::order();
  // a dense work row, for patterns without update_pos
  [[maybe_unused]] T w[Pattern::n];
  [[maybe_unused]] const auto* update_pos = sparse_lu_update_pos<Pattern>();
  [[maybe_unused]] int next = 0;
  for (int t = 0; t < Pattern::n; ++t) {
    const int i = order[t];
    const int begin = row_ptr[i];
    const int end = row_ptr[i + 1];
    // the lower entries eliminated through the pattern: those of the pivots
    // before the block
    const int lower_end = t < start ? diag[i] : end - nb;
    if constexpr (sparse_lu_has_update_pos<Pattern>()) {
      // in place: update_pos gives the entry of row i each update changes
      for (int s = begin; s < lower_end; ++s) {
        const int k = col_idx[s];
        const T l = A[s * stride] * A[diag[k] * stride];
        A[s * stride] = l;
        const int u0 = diag[k] + 1;
        const int nu = row_ptr[k + 1] - u0;
        const T* AMREX_RESTRICT ak = A + u0 * stride;
        for (int u = 0; u < nu; ++u) {
          A[update_pos[next + u] * stride] -= l * ak[u * stride];
        }
        next += nu;
      }
    } else if (lower_end > begin) {
      for (int s = begin; s < end; ++s) {
        w[col_idx[s]] = A[s * stride];
      }
      // in order: each multiplier is final when reached, and its row k is
      // factored already
      for (int s = begin; s < lower_end; ++s) {
        const int k = col_idx[s];
        const T l = w[k] * A[diag[k] * stride];
        w[k] = l;
        for (int u = diag[k] + 1; u < row_ptr[k + 1]; ++u) {
          w[col_idx[u]] -= l * A[u * stride];
        }
      }
      for (int s = begin; s < end; ++s) {
        A[s * stride] = w[col_idx[s]];
      }
    }
    if constexpr (nb > 0) {
      if (t >= start) {
        // the pivots of the block, on the row's last nb entries (the block's
        // columns, in order) and those of the pivots' rows, four pivots at a
        // time: their multipliers are found in turn, on the 4x4 triangle,
        // then the rest of the row takes the four updates in one pass, which
        // loads and stores it once for four multiply-adds
        T* AMREX_RESTRICT ai = A + (end - nb) * stride;
        const int np = t - start;
        constexpr int R = 4;
        int p = 0;
        for (; p + R <= np; p += R) {
          const T* AMREX_RESTRICT a[R];
          T l[R];
          for (int r = 0; r < R; ++r) {
            a[r] = A + (row_ptr[order[start + p + r] + 1] - nb) * stride;
          }
          for (int r = 0; r < R; ++r) {
            T v = ai[(p + r) * stride];
            for (int m = 0; m < r; ++m) {
              v -= l[m] * a[m][(p + r) * stride];
            }
            l[r] = v * a[r][(p + r) * stride];
          }
          for (int r = 0; r < R; ++r) {
            ai[(p + r) * stride] = l[r];
          }
          for (int j = p + R; j < nb; ++j) {
            T v{};
            for (int r = 0; r < R; ++r) {
              v += l[r] * a[r][j * stride];
            }
            ai[j * stride] -= v;
          }
        }
        for (; p < np; ++p) {
          const T* AMREX_RESTRICT ak =
            A + (row_ptr[order[start + p] + 1] - nb) * stride;
          const T l = ai[p * stride] * ak[p * stride];
          ai[p * stride] = l;
          for (int j = p + 1; j < nb; ++j) {
            ai[j * stride] -= l * ak[j * stride];
          }
        }
      }
    }
    const auto d = diag[i] * stride;
    if (sparse_lu_any_zero(A[d])) {
      return 1;
    }
    A[d] = sparse_lu_one<T>() / A[d];
  }
  return 0;
}

// sum a[j * stride] * x[j] over j in [0, n), and the same with x indexed by
// idx, in four partial sums: one sum would chain each multiply-add to the
// last, at one per FMA latency
template <typename T, typename Stride>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE T
sparse_lu_dot(
  const T* AMREX_RESTRICT a,
  const Stride stride,
  const T* AMREX_RESTRICT x,
  const int n) noexcept
{
  T s0{}, s1{}, s2{}, s3{};
  int j = 0;
  for (; j + 4 <= n; j += 4) {
    s0 += a[j * stride] * x[j];
    s1 += a[(j + 1) * stride] * x[j + 1];
    s2 += a[(j + 2) * stride] * x[j + 2];
    s3 += a[(j + 3) * stride] * x[j + 3];
  }
  for (; j < n; ++j) {
    s0 += a[j * stride] * x[j];
  }
  return (s0 + s1) + (s2 + s3);
}

template <typename T, typename Stride>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE T
sparse_lu_dot(
  const T* AMREX_RESTRICT a,
  const Stride stride,
  const int* AMREX_RESTRICT idx,
  const T* x,
  const int n) noexcept
{
  T s0{}, s1{}, s2{}, s3{};
  int j = 0;
  for (; j + 4 <= n; j += 4) {
    s0 += a[j * stride] * x[idx[j]];
    s1 += a[(j + 1) * stride] * x[idx[j + 1]];
    s2 += a[(j + 2) * stride] * x[idx[j + 2]];
    s3 += a[(j + 3) * stride] * x[idx[j + 3]];
  }
  for (; j < n; ++j) {
    s0 += a[j * stride] * x[idx[j]];
  }
  return (s0 + s1) + (s2 + s3);
}

// Solve A x = b with the factors of sparse_lu_factor (entry s at
// A[s * stride]); x and b are contiguous, and x may be b. The unknowns of
// the dense block are kept in elimination order (xb), so that the block's
// sums are contiguous. T as sparse_lu_factor's: with packs of cells, x[i]
// and b[i] are unknown i of the pack's cells.
template <
  typename Pattern,
  typename T = amrex::Real,
  typename Stride = SparseLUContiguous>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
sparse_lu_solve(
  const T* AMREX_RESTRICT A,
  T* x,
  const T* b,
  const Stride stride = Stride{}) noexcept
{
  constexpr int nb = sparse_lu_dense_n<Pattern>();
  constexpr int start = Pattern::n - nb;
  const int* row_ptr = Pattern::row_ptr();
  const int* col_idx = Pattern::col_idx();
  const int* diag = Pattern::diag();
  const int* order = Pattern::order();
  T xb[nb > 0 ? nb : 1];
  // forward: the unit lower factor
  for (int t = 0; t < start; ++t) {
    const int i = order[t];
    const int begin = row_ptr[i];
    x[i] =
      b[i] - sparse_lu_dot(
               A + begin * stride, stride, col_idx + begin, x, diag[i] - begin);
  }
  if constexpr (nb > 0) {
    for (int t = start; t < Pattern::n; ++t) {
      const int i = order[t];
      const int begin = row_ptr[i];
      const int end = row_ptr[i + 1];
      const T* AMREX_RESTRICT ai = A + (end - nb) * stride;
      xb[t - start] =
        b[i] -
        sparse_lu_dot(
          A + begin * stride, stride, col_idx + begin, x, end - nb - begin) -
        sparse_lu_dot(ai, stride, xb, t - start);
    }
    // backward, in the block
    for (int t = Pattern::n - 1; t >= start; --t) {
      const int q = t - start;
      const int i = order[t];
      const T* AMREX_RESTRICT ai = A + (row_ptr[i + 1] - nb) * stride;
      xb[q] =
        (xb[q] -
         sparse_lu_dot(ai + (q + 1) * stride, stride, xb + q + 1, nb - q - 1)) *
        ai[q * stride];
      x[i] = xb[q];
    }
  }
  // backward: the upper factor
  for (int t = start - 1; t >= 0; --t) {
    const int i = order[t];
    const int u = diag[i] + 1;
    x[i] =
      (x[i] - sparse_lu_dot(
                A + u * stride, stride, col_idx + u, x, row_ptr[i + 1] - u)) *
      A[diag[i] * stride];
  }
}

} // namespace pele::physics::reactions

#endif

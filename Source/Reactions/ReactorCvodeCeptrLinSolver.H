#ifndef REACTORCVODECEPTRLINSOLVER_H
#define REACTORCVODECEPTRLINSOLVER_H

#include <AMReX_BLProfiler.H>
#include <AMReX_Gpu.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_REAL.H>
#include <string>
#include <type_traits>
#include <sundials/sundials_linearsolver.h>
#include <sundials/sundials_matrix.h>
#include <sundials/sundials_nvector.h>
#include "PelePhysics.H"
#include "ReactorCvodeOrdering.H"
#include "ReactorTypes.H"
#include "SparseLU.H"
#include "mechanism.H"

// The CEPTR solvers: solve_type ceptr_direct and precond_type
// ceptr_simplified_AJacobian. Each factors I - gamma J, cell by cell, with
// the sparse LU of SparseLU.H in the pattern CEPTR writes (JacobianLU and
// JacobianPrecondLU, mechanism.H). The same code runs on CPUs and on every
// GPU backend: kernels over the cells, one cell per thread. For each cell, J
// is kept, so that CVODE can reuse it, and the factors in their pattern
// (LU::nnz values). Where the mechanism writes J straight in the pattern of
// the factors (LU::direct), J has that layout too, and I - gamma J is formed
// entry by entry; otherwise J is kept as LU::jacobian writes it (LU::njac
// values) and gathered through LU::jac_entry.

namespace pele::physics::reactions::cvode {

// Stands in for the patterns of a mechanism that predates them, so that the
// CEPTR solvers compile; check_sparse_lu stops them before they use it
struct MissingSparseLU
{
  static constexpr int n = NUM_SPECIES + 1;
  static constexpr int nnz = 1;
  static constexpr int njac = 1;
  static constexpr int dense_n = 0;
  static constexpr bool available = false;
  static constexpr bool direct = false;
  static constexpr bool rank1 = false;
  AMREX_GPU_HOST_DEVICE static const int* row_ptr() noexcept
  {
    static constexpr int a[2] = {0, 1};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* col_idx() noexcept
  {
    static constexpr int a[1] = {0};
    return a;
  }
  AMREX_GPU_HOST_DEVICE static const int* diag() noexcept { return col_idx(); }
  AMREX_GPU_HOST_DEVICE static const int* order() noexcept { return col_idx(); }
  AMREX_GPU_HOST_DEVICE static const int* update_pos() noexcept
  {
    return col_idx();
  }
  AMREX_GPU_HOST_DEVICE static const int* jac_entry() noexcept
  {
    static constexpr int a[1] = {-1};
    return a;
  }
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void jacobian(
    amrex::Real* /*J*/,
    amrex::Real* /*sc*/,
    const amrex::Real /*T*/,
    const int /*consP*/) noexcept
  {
    amrex::Abort("The mechanism predates the CEPTR solvers' LU patterns");
  }
};

// The patterns of the CEPTR direct solver and of the CEPTR preconditioner.
// Mechanisms generated before CEPTR wrote them still build: the CEPTR
// solvers then compile against MissingSparseLU, and check_sparse_lu stops a
// run that asks for one.
#ifdef PELE_MECHANISM_HAS_SPARSE_LU
inline constexpr bool has_sparse_lu = true;
using SystemLU = ::JacobianLU;
using PrecondLU = ::JacobianPrecondLU;
#else
inline constexpr bool has_sparse_lu = false;
using SystemLU = MissingSparseLU;
using PrecondLU = MissingSparseLU;
#endif

// Stop if the mechanism or the EOS cannot give what a CEPTR solver needs
inline void
check_sparse_lu(const bool precond)
{
  const std::string option = precond
                               ? "cvode.precond_type=ceptr_simplified_AJacobian"
                               : "cvode.solve_type=ceptr_direct";
#if defined(AMREX_USE_HIP) && !defined(PELE_COMPILE_AJACOBIAN)
  amrex::Abort(
    option +
    " needs the mechanism's analytical Jacobian, which HIP builds compile"
    " only with PELE_COMPILE_AJACOBIAN (PELE_COMPILE_AJACOBIAN = TRUE in the"
    " GNUmakefile).");
#endif
  if (!has_sparse_lu) {
    amrex::Abort(
      option +
      " needs the pattern of the LU factors that CEPTR writes in mechanism.H"
      " (JacobianLU, JacobianPrecondLU). This mechanism predates them:"
      " regenerate it with CEPTR (Support/ceptr), or choose another solver.");
  }
  if (!(precond ? PrecondLU::available : SystemLU::available)) {
    amrex::Abort(
      option + " needs " + (precond ? "aJacobian_precond" : "aJacobian") +
      ", which this mechanism does not compute. With QSS species, "
      "aJacobian_precond never is, and aJacobian only if CEPTR generated it "
      "with -qsj; otherwise, the mechanism was generated without the "
      "Jacobian (-nj). Choose another solver, or regenerate the mechanism.");
  }
  // the mechanism's Jacobians are those of ideal gases
  if (pele::physics::PhysicsType::eos_type::identifier() != "Fuego") {
    amrex::Abort(option + " needs the Fuego EOS");
  }
}

// The data of a vector: on the device with a GPU backend
AMREX_FORCE_INLINE amrex::Real*
vector_data(N_Vector v)
{
#ifdef AMREX_USE_GPU
  return N_VGetDeviceArrayPointer(v);
#else
  return N_VGetArrayPointer(v);
#endif
}

// The scaling of entry (row, col) of J from the mechanism's d(wdot)/d[c] (SI
// concentrations) to the system's d(d(rho Y)/dt)/d(rho Y), with T last: as
// DWDOT, then the reactors' scaling by the molecular weights
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
jacobian_scale(const int row, const int col) noexcept
{
  if (row < NUM_SPECIES) {
    return col < NUM_SPECIES ? mw(row) * imw(col) : 1.0e-6 * mw(row);
  }
  return col < NUM_SPECIES ? 1.0e6 * imw(col) : 1.0;
}

// The rank-1 rest of the constant-volume J (LU::rank1), u v^T, in the
// system's variables: jacobian_scale(row, col) is the product of a row's
// factor, which scales u, and a column's, which scales v (1 in the species
// columns, 0 in T's): v's unknown i is imw(i), or 0 for T
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
jacobian_rank1_u_scale(const int row) noexcept
{
  return row < NUM_SPECIES ? mw(row) : 1.0e6;
}

struct JacobianRank1V
{
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
  operator()(const int i) const noexcept
  {
    return i < NUM_SPECIES ? imw(i) : 0.0;
  }
};

// J in the pattern of LU's factors (entry s at J[s * stride]), as
// LU::jacobian_lu writes it, scaled to the system's variables
// (jacobian_scale); with u (LU::rank1, at constant volume), the rank-1
// rest's u (unknown i at u[i * stride]) too. R: a number or a pack of cells.
template <typename LU, typename R, typename Stride>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
sparse_lu_scale_jacobian(
  R* AMREX_RESTRICT J, R* AMREX_RESTRICT u, const Stride stride) noexcept
{
  const int* row_ptr = LU::row_ptr();
  const int* col_idx = LU::col_idx();
  for (int i = 0; i < LU::n; ++i) {
    for (int s = row_ptr[i]; s < row_ptr[i + 1]; ++s) {
      J[s * stride] *= jacobian_scale(i, col_idx[s]);
    }
  }
  if (u != nullptr) {
    for (int i = 0; i < LU::n; ++i) {
      u[i * stride] *= jacobian_rank1_u_scale(i);
    }
  }
}

// The values of J kept per cell: in the pattern of the factors, or as
// LU::jacobian writes it
template <typename LU>
constexpr int
sparse_lu_jac_size() noexcept
{
  return LU::direct ? LU::nnz : LU::njac;
}

// The concentrations (SI, as DWDOT) of one cell from its state (rho Y then
// T); returns T
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
sparse_lu_concentrations(
  const amrex::Real* AMREX_RESTRICT yc, amrex::Real* AMREX_RESTRICT c) noexcept
{
  amrex::Real rho = 0.0;
  for (int k = 0; k < NUM_SPECIES; ++k) {
    rho += yc[k];
  }
  amrex::Real massfrac[NUM_SPECIES];
  for (int k = 0; k < NUM_SPECIES; ++k) {
    massfrac[k] = yc[k] / rho;
  }
  const amrex::Real T = yc[NUM_SPECIES];
  auto eos = pele::physics::PhysicsType::eos();
  eos.RTY2C(rho, T, massfrac, c);
  for (int k = 0; k < NUM_SPECIES; ++k) {
    c[k] *= 1.0e6;
  }
  return T;
}

// J of one cell in the pattern of the factors (LU::direct), entry s at
// J[s * stride], scaled; with u (LU::rank1, at constant volume), the rank-1
// rest's u, unknown i at u[i * stride], scaled
template <typename LU, typename Stride>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
sparse_lu_jacobian_direct(
  const amrex::Real* AMREX_RESTRICT yc,
  const int consP,
  amrex::Real* AMREX_RESTRICT J,
  amrex::Real* AMREX_RESTRICT u,
  const Stride stride) noexcept
{
  amrex::Real c[NUM_SPECIES];
  const amrex::Real T = sparse_lu_concentrations(yc, c);
  LU::jacobian_lu(J, u, c, T, consP, stride);
  sparse_lu_scale_jacobian<LU>(J, u, stride);
}

// The cells' values in one of two layouts, fixed by the build. On CPUs,
// contiguous: each cell's values together (entry s of cell c at
// c * size + s), the stride between a cell's entries a compile-time 1. On
// GPUs, interleaved: entry s of cell c at s * ncells + c, so that
// neighbouring threads, one cell each, touch neighbouring addresses.
#ifdef AMREX_USE_GPU
using SparseLUCellStride = amrex::Long;
#else
using SparseLUCellStride = SparseLUContiguous;
#endif

// The stride between a cell's entries: 1 (contiguous), or the number of
// cells (interleaved)
template <typename Stride>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Stride
sparse_lu_stride([[maybe_unused]] const int ncells) noexcept
{
  if constexpr (std::is_same_v<Stride, SparseLUContiguous>) {
    return Stride{};
  } else {
    return Stride{ncells};
  }
}

// Unknown i of cell icell in CVODE's vectors (cvode::VectorOrdering):
// x[i * xs], x the cell's first unknown, xs 1 with YCOrder (a cell's
// unknowns together), the number of cells with CYOrder (interleaved, as the
// factors are on GPUs, so that the threads' accesses coalesce)
inline constexpr bool sparse_lu_vectors_contiguous =
  std::is_same_v<VectorOrdering, utils::YCOrder>;
using SparseLUVectorStride = std::
  conditional_t<sparse_lu_vectors_contiguous, SparseLUContiguous, amrex::Long>;

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Long
sparse_lu_vector_offset(const int icell) noexcept
{
  return sparse_lu_vectors_contiguous
           ? static_cast<amrex::Long>(icell) * (NUM_SPECIES + 1)
           : static_cast<amrex::Long>(icell);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE SparseLUVectorStride
sparse_lu_vector_stride(const int ncells) noexcept
{
  return sparse_lu_stride<SparseLUVectorStride>(ncells);
}

// One cell's state from y, in its own contiguous array
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
sparse_lu_gather(
  const amrex::Real* AMREX_RESTRICT y,
  const int icell,
  const int ncells,
  amrex::Real* AMREX_RESTRICT yc) noexcept
{
  const amrex::Real* AMREX_RESTRICT y0 = y + sparse_lu_vector_offset(icell);
  const auto xs = sparse_lu_vector_stride(ncells);
  for (int i = 0; i < NUM_SPECIES + 1; ++i) {
    yc[i] = y0[i * xs];
  }
}

// J of each cell at y (rho Y then T, in VectorOrdering), scaled to the
// system's variables (jacobian_scale), so that forming I - gamma J, which
// CVODE asks for more often, needs no scaling. A J in the pattern of the
// factors (LU::direct) takes their layout; otherwise each cell's is kept
// contiguous, as LU::jacobian writes it. With u (LU::rank1, at constant
// volume), each cell's u in the same layout, n values a cell.
template <typename LU, typename Stride>
void
sparse_lu_jacobian(
  const int ncells,
  const int consP,
  const amrex::Real* AMREX_RESTRICT y,
  amrex::Real* AMREX_RESTRICT jac,
  amrex::Real* AMREX_RESTRICT u,
  const Stride stride)
{
  // The branches are outside the kernels: CUDA's device lambdas cannot first
  // capture a variable inside if constexpr
  if constexpr (LU::direct) {
    constexpr bool contiguous = std::is_same_v<Stride, SparseLUContiguous>;
    const amrex::Long cell_stride = contiguous ? LU::nnz : 1;
    const amrex::Long u_stride = contiguous ? LU::n : 1;
    amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int icell) noexcept {
      amrex::Real yc[NUM_SPECIES + 1];
      sparse_lu_gather(y, icell, ncells, yc);
      sparse_lu_jacobian_direct<LU>(
        yc, consP, jac + icell * cell_stride,
        u != nullptr ? u + icell * u_stride : nullptr, stride);
    });
  } else {
    amrex::ignore_unused(u);
    amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int icell) noexcept {
      amrex::Real yc[NUM_SPECIES + 1];
      sparse_lu_gather(y, icell, ncells, yc);
      amrex::Real c[NUM_SPECIES];
      const amrex::Real T = sparse_lu_concentrations(yc, c);
      amrex::Real* J = jac + static_cast<amrex::Long>(icell) * LU::njac;
      LU::jacobian(J, c, T, consP);
      const int* row_ptr = LU::row_ptr();
      const int* col_idx = LU::col_idx();
      const int* jac_entry = LU::jac_entry();
      for (int i = 0; i < LU::n; ++i) {
        for (int s = row_ptr[i]; s < row_ptr[i + 1]; ++s) {
          const int e = jac_entry[s];
          if (e >= 0) {
            J[e] *= jacobian_scale(i, col_idx[s]);
          }
        }
      }
    });
  }
}

// Form I - gamma J of one cell in the pattern of its factors (contiguous)
template <typename LU>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
sparse_lu_form(
  const amrex::Real gamma,
  const amrex::Real* AMREX_RESTRICT J,
  amrex::Real* AMREX_RESTRICT A) noexcept
{
  if constexpr (LU::direct) {
    for (int s = 0; s < LU::nnz; ++s) {
      A[s] = -gamma * J[s];
    }
  } else {
    const int* jac_entry = LU::jac_entry();
    for (int s = 0; s < LU::nnz; ++s) {
      const int e = jac_entry[s];
      A[s] = e < 0 ? 0.0 : -gamma * J[e];
    }
  }
  const int* diag = LU::diag();
  for (int i = 0; i < LU::n; ++i) {
    A[diag[i]] += 1.0;
  }
}

// Form and factor each cell's I - gamma J in place; sets *failed (left as
// it was otherwise) when a cell meets a zero pivot. Contiguous: each cell's
// matrix is factored as soon as it is formed, while it is in the cache.
// Interleaved: one entry per thread, in the order of lu, then the
// factorization, one cell per thread. With u (the rank-1 rest of J, as
// sparse_lu_jacobian's), z of the Sherman-Morrison formula for
// I - gamma J = (I - gamma J_pattern) - (gamma u) v^T, in u's layout.
template <typename LU, typename Stride>
void
sparse_lu_form_factor_cells(
  const int ncells,
  const amrex::Real gamma,
  const amrex::Real* AMREX_RESTRICT jac,
  amrex::Real* AMREX_RESTRICT lu,
  const amrex::Real* AMREX_RESTRICT u,
  amrex::Real* AMREX_RESTRICT z,
  int* failed,
  const Stride stride)
{
  // A flag rather than a reduction: a reduction evaluates several cells per
  // thread, which made the factorization ~4x slower on a GPU
  if constexpr (std::is_same_v<Stride, SparseLUContiguous>) {
    amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int icell) noexcept {
      amrex::Real* A = lu + static_cast<amrex::Long>(icell) * LU::nnz;
      sparse_lu_form<LU>(
        gamma, jac + static_cast<amrex::Long>(icell) * sparse_lu_jac_size<LU>(),
        A);
      if (sparse_lu_factor<LU>(A) != 0) {
        *failed = 1;
      } else if (z != nullptr) {
        const amrex::Long c0 = static_cast<amrex::Long>(icell) * LU::n;
        for (int i = 0; i < LU::n; ++i) {
          z[c0 + i] = gamma * u[c0 + i];
        }
        if (sparse_lu_rank1_factor<LU>(A, z + c0, JacobianRank1V{}) != 0) {
          *failed = 1;
        }
      }
    });
  } else {
    const amrex::Long nc = stride;
    if constexpr (LU::direct) {
      // J has the layout of the factors
      amrex::ParallelFor(
        nc * LU::nnz, [=] AMREX_GPU_DEVICE(amrex::Long t) noexcept {
          lu[t] = -gamma * jac[t];
        });
    } else {
      amrex::ParallelFor(
        nc * LU::nnz, [=] AMREX_GPU_DEVICE(amrex::Long t) noexcept {
          const int e = LU::jac_entry()[t / nc];
          lu[t] = e < 0 ? 0.0 : -gamma * jac[(t % nc) * LU::njac + e];
        });
    }
    amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int icell) noexcept {
      amrex::Real* A = lu + icell;
      for (int i = 0; i < LU::n; ++i) {
        A[LU::diag()[i] * nc] += 1.0;
      }
      if (sparse_lu_factor<LU>(A, nc) != 0) {
        *failed = 1;
      } else if (z != nullptr) {
        for (int i = 0; i < LU::n; ++i) {
          z[i * nc + icell] = gamma * u[i * nc + icell];
        }
        if (
          sparse_lu_rank1_factor<LU>(A, z + icell, JacobianRank1V{}, nc) != 0) {
          *failed = 1;
        }
      }
    });
  }
}

// Solve each cell's system with its factors, and with z (the rank-1 rest,
// sparse_lu_form_factor_cells') the Sherman-Morrison formula's: x and b may
// be the same
template <typename LU, typename Stride>
void
sparse_lu_solve_cells(
  const int ncells,
  const amrex::Real* lu,
  const amrex::Real* z,
  amrex::Real* x,
  const amrex::Real* b,
  const Stride stride)
{
  constexpr bool contiguous = std::is_same_v<Stride, SparseLUContiguous>;
  const amrex::Long cell_stride = contiguous ? LU::nnz : 1;
  const amrex::Long z_stride = contiguous ? LU::n : 1;
  amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int icell) noexcept {
    const amrex::Long v0 = sparse_lu_vector_offset(icell);
    const auto xs = sparse_lu_vector_stride(ncells);
    sparse_lu_solve<LU>(lu + icell * cell_stride, x + v0, b + v0, stride, xs);
    if (z != nullptr) {
      sparse_lu_rank1_solve<LU>(
        z + icell * z_stride, x + v0, JacobianRank1V{}, stride, xs);
    }
  });
}

// The CEPTR solvers' data: J and the factors of I - gamma J of each cell,
// interleaved on GPUs and contiguous on CPUs (SparseLUCellStride). The
// direct solver's matrix holds
// one, for JacobianLU; the user data another, for the preconditioner's
// JacobianPrecondLU.
template <typename LU>
class SparseLUCells
{
public:
  void define(const int ncells, const int reactor_type)
  {
    m_ncells = ncells;
    m_consP = static_cast<int>(reactor_type == ReactorTypes::h_reactor_type);
    m_jac.resize(static_cast<std::size_t>(ncells) * sparse_lu_jac_size<LU>());
    m_lu.resize(static_cast<std::size_t>(ncells) * LU::nnz);
    // the rank-1 rest of J at constant volume (LU::rank1)
    if (rank1()) {
      m_u.resize(static_cast<std::size_t>(ncells) * LU::n);
      m_z.resize(static_cast<std::size_t>(ncells) * LU::n);
    }
    m_failed.resize(1);
    constexpr int zero = 0;
    amrex::Gpu::htod_memcpy(m_failed.data(), &zero, sizeof(int));
  }

  // J of each cell at y
  void evaluate(const amrex::Real* y)
  {
    sparse_lu_jacobian<LU>(
      m_ncells, m_consP, y, m_jac.data(), rank1() ? m_u.data() : nullptr,
      stride());
  }

  // Form and factor each cell's I - gamma J; returns whether a cell met a
  // zero pivot
  bool factor(const amrex::Real gamma)
  {
    sparse_lu_form_factor_cells<LU>(
      m_ncells, gamma, m_jac.data(), m_lu.data(),
      rank1() ? m_u.data() : nullptr, rank1() ? m_z.data() : nullptr,
      m_failed.data(), stride());
    // the flag stays 0 until a failure, so that only then is it written
    int failed = 0;
    amrex::Gpu::dtoh_memcpy(&failed, m_failed.data(), sizeof(int));
    if (failed != 0) {
      constexpr int zero = 0;
      amrex::Gpu::htod_memcpy(m_failed.data(), &zero, sizeof(int));
    }
    return failed != 0;
  }

  // Solve each cell's system with its factors: x and b may be the same
  void solve(amrex::Real* x, const amrex::Real* b) const
  {
    sparse_lu_solve_cells<LU>(
      m_ncells, m_lu.data(), rank1() ? m_z.data() : nullptr, x, b, stride());
  }

private:
  // whether J has a rank-1 rest: at constant volume, with LU::rank1
  bool rank1() const { return LU::rank1 && m_consP == 0; }

  // the stride between a cell's entries: the number of cells, interleaved
  SparseLUCellStride stride() const
  {
    return sparse_lu_stride<SparseLUCellStride>(m_ncells);
  }

  int m_ncells = 0;
  int m_consP = 0;
  amrex::Gpu::DeviceVector<amrex::Real> m_jac;
  amrex::Gpu::DeviceVector<amrex::Real> m_lu;
  amrex::Gpu::DeviceVector<amrex::Real> m_u;
  amrex::Gpu::DeviceVector<amrex::Real> m_z;
  amrex::Gpu::DeviceVector<int> m_failed;
};

// ceptr_direct: the matrix, which holds the cells' J and factors and the
// gamma of the linear system; the linear system function CVODE calls in place
// of a Jacobian function (CVodeSetLinSysFn), which evaluates J and keeps
// gamma; and the linear solver, whose setup forms and factors I - gamma J and
// whose solve solves with the factors.
struct SparseLUMatrixContent
{
  SparseLUCells<SystemLU> cells;
  amrex::Real gamma = 0.0;
};

SUNMatrix SUNMatrix_SparseLU(int ncells, int reactor_type, SUNContext sunctx);

int cLinSys_SparseLU(
  amrex::Real t,
  N_Vector y,
  N_Vector fy,
  SUNMatrix A,
  sunbooleantype jok,
  sunbooleantype* jcur,
  amrex::Real gamma,
  void* user_data,
  N_Vector tmp1,
  N_Vector tmp2,
  N_Vector tmp3);

SUNLinearSolver SUNLinSol_SparseLU(SUNContext sunctx);

} // namespace pele::physics::reactions::cvode
#endif

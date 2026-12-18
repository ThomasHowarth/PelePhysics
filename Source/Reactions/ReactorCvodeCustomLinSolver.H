#ifndef REACTORCVODECUSTOMLINSOLVER_H
#define REACTORCVODECUSTOMLINSOLVER_H

#include <AMReX_BLProfiler.H>
#include <AMReX_Gpu.H>
#include <AMReX_REAL.H>
#include <string>
#include <type_traits>
#include <sundials/sundials_linearsolver.h>
#include <sundials/sundials_matrix.h>
#include <sundials/sundials_nvector.h>
#include "PelePhysics.H"
#include "ReactorTypes.H"
#include "SparseLU.H"
#include "mechanism.H"

// The custom solvers: solve_type custom_direct and precond_type
// custom_simplified_AJacobian. Each factors I - gamma J, cell by cell, with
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
// custom solvers compile; check_sparse_lu stops them before they use it
struct MissingSparseLU
{
  static constexpr int n = NUM_SPECIES + 1;
  static constexpr int nnz = 1;
  static constexpr bool csr = false;
  static constexpr int njac = 1;
  static constexpr bool available = false;
  static constexpr bool direct = false;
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
  AMREX_GPU_HOST_DEVICE static const int* jac_entry() noexcept
  {
    static constexpr int a[1] = {-1};
    return a;
  }
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void jacobian_lu(
    amrex::Real* /*A*/,
    const amrex::Real* /*sc*/,
    const amrex::Real /*T*/,
    const int /*consP*/) noexcept
  {
    amrex::Abort("The mechanism predates the custom solvers' LU patterns");
  }
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void jacobian(
    amrex::Real* /*J*/,
    amrex::Real* /*sc*/,
    const amrex::Real /*T*/,
    const int /*consP*/) noexcept
  {
    amrex::Abort("The mechanism predates the custom solvers' LU patterns");
  }
};

// The patterns of the custom direct solver and of the custom preconditioner.
// Mechanisms generated before CEPTR wrote them still build: the custom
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

// Stop if the mechanism predates the pattern a custom solver needs
inline void
check_sparse_lu(const bool precond)
{
  const std::string option =
    precond ? "cvode.precond_type=custom_simplified_AJacobian"
            : "cvode.solve_type=custom_direct";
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

// Whether LU's mechanism writes J straight in the pattern of the factors
// (false for mechanisms generated before it could)
template <typename LU, typename = void>
struct SparseLUDirect : std::false_type
{
};
template <typename LU>
struct SparseLUDirect<LU, std::void_t<decltype(LU::direct)>>
  : std::bool_constant<LU::direct>
{
};

// The values of J kept per cell: in the pattern of the factors, or as
// LU::jacobian writes it
template <typename LU>
constexpr int
sparse_lu_jac_size() noexcept
{
  return SparseLUDirect<LU>::value ? LU::nnz : LU::njac;
}

// The concentrations (SI, as DWDOT) of one cell from its state (rho Y then
// T); returns T
template <typename LU>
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
// J[s * stride], scaled
template <typename LU, typename Stride>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
sparse_lu_jacobian_direct(
  const amrex::Real* AMREX_RESTRICT yc,
  const int consP,
  amrex::Real* AMREX_RESTRICT J,
  const Stride stride) noexcept
{
  amrex::Real c[NUM_SPECIES];
  const amrex::Real T = sparse_lu_concentrations<LU>(yc, c);
  LU::jacobian_lu(J, c, T, consP, stride);
  const int* row_ptr = LU::row_ptr();
  const int* col_idx = LU::col_idx();
  for (int i = 0; i < LU::n; ++i) {
    for (int s = row_ptr[i]; s < row_ptr[i + 1]; ++s) {
      J[s * stride] *= jacobian_scale(i, col_idx[s]);
    }
  }
}

// Evaluate J of each cell at y (YCOrder: rho Y then T, cell by cell), scaled
// to the system's variables (jacobian_scale), so that forming I - gamma J,
// which CVODE asks for more often, needs no scaling. A J in the pattern of the
// factors (LU::direct) takes their layout: on GPUs, with interleaved, entry s
// of cell c at jac[s * ncells + c], so that the threads, one cell each, write
// neighbouring addresses; otherwise each cell's values are contiguous.
template <typename LU>
void
sparse_lu_jacobian(
  const int ncells,
  const int reactor_type,
  const amrex::Real* AMREX_RESTRICT y,
  amrex::Real* AMREX_RESTRICT jac,
  [[maybe_unused]] const bool interleaved)
{
  const int consP =
    static_cast<int>(reactor_type == ReactorTypes::h_reactor_type);
  // The branches are outside the kernels: CUDA's device lambdas cannot first
  // capture a variable inside if constexpr
  if constexpr (SparseLUDirect<LU>::value) {
#ifdef AMREX_USE_GPU
    if (interleaved) {
      const amrex::Long nc = ncells;
      amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int icell) noexcept {
        sparse_lu_jacobian_direct<LU>(
          y + static_cast<amrex::Long>(icell) * LU::n, consP, jac + icell, nc);
      });
      return;
    }
#endif
    amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int icell) noexcept {
      sparse_lu_jacobian_direct<LU>(
        y + static_cast<amrex::Long>(icell) * LU::n, consP,
        jac + static_cast<amrex::Long>(icell) * LU::nnz,
        std::integral_constant<int, 1>{});
    });
  } else {
    amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int icell) noexcept {
      amrex::Real c[NUM_SPECIES];
      const amrex::Real T = sparse_lu_concentrations<LU>(
        y + static_cast<amrex::Long>(icell) * LU::n, c);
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

// Form I - gamma J of one cell in the pattern of its factors
template <typename LU>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
sparse_lu_form(
  const amrex::Real gamma,
  const amrex::Real* AMREX_RESTRICT J,
  amrex::Real* AMREX_RESTRICT A) noexcept
{
  if constexpr (SparseLUDirect<LU>::value) {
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

// Form and factor each cell's I - gamma J in place. Returns whether a cell
// met a zero pivot. On GPUs, with interleaved, the cells' factors are
// interleaved (entry s of cell c at lu[s * ncells + c]), so that neighbouring
// threads, one cell each, touch neighbouring addresses; otherwise, and on
// CPUs, each cell's are contiguous (lu[c * nnz + s]). A J in the pattern of the
// factors (LU::direct) has the same layout (sparse_lu_jacobian); otherwise it
// is kept cell by cell (sparse_lu_jac_size values a cell).
template <typename LU>
bool
sparse_lu_form_factor_cells(
  const int ncells,
  const amrex::Real gamma,
  const amrex::Real* AMREX_RESTRICT jac,
  amrex::Real* AMREX_RESTRICT lu,
  [[maybe_unused]] const bool interleaved)
{
  // A flag rather than a reduction: a reduction evaluates several cells per
  // thread, which made the factorization ~4x slower on a GPU
  amrex::Gpu::DeviceScalar<int> failed(0);
  int* failed_p = failed.dataPtr();
#ifdef AMREX_USE_GPU
  // the stride between a cell's entries and between cells
  const amrex::Long nc = ncells;
  const amrex::Long stride = interleaved ? nc : 1;
  const amrex::Long cell_stride = interleaved ? 1 : LU::nnz;
  // One entry per thread, in the order of lu, then the factorization, one
  // cell per thread
  if constexpr (SparseLUDirect<LU>::value) {
    // J has the layout of the factors
    amrex::ParallelFor(
      nc * LU::nnz, [=] AMREX_GPU_DEVICE(amrex::Long t) noexcept {
        lu[t] = -gamma * jac[t];
      });
  } else {
    amrex::ParallelFor(
      nc * LU::nnz, [=] AMREX_GPU_DEVICE(amrex::Long t) noexcept {
        const amrex::Long icell = interleaved ? t % nc : t / LU::nnz;
        const int s = static_cast<int>(interleaved ? t / nc : t % LU::nnz);
        const int e = LU::jac_entry()[s];
        lu[t] = e < 0 ? 0.0 : -gamma * jac[icell * LU::njac + e];
      });
  }
  amrex::ParallelFor(nc * LU::n, [=] AMREX_GPU_DEVICE(amrex::Long t) noexcept {
    const amrex::Long icell = t % nc;
    const int i = static_cast<int>(t / nc);
    lu[icell * cell_stride + LU::diag()[i] * stride] += 1.0;
  });
  amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int icell) noexcept {
    if (sparse_lu_factor<LU>(lu + icell * cell_stride, stride) != 0) {
      *failed_p = 1;
    }
  });
#else
  // Each cell's matrix is factored as soon as it is formed, while it is in
  // the cache
  amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int icell) noexcept {
    amrex::Real* A = lu + static_cast<amrex::Long>(icell) * LU::nnz;
    sparse_lu_form<LU>(
      gamma, jac + static_cast<amrex::Long>(icell) * sparse_lu_jac_size<LU>(),
      A);
    if (sparse_lu_factor<LU>(A) != 0) {
      *failed_p = 1;
    }
  });
#endif
  return failed.dataValue() != 0;
}

// Solve each cell's system with its factors (laid out as
// sparse_lu_form_factor_cells leaves them): x and b may be the same
template <typename LU>
void
sparse_lu_solve_cells(
  const int ncells,
  const amrex::Real* lu,
  amrex::Real* x,
  const amrex::Real* b,
  [[maybe_unused]] const bool interleaved)
{
#ifdef AMREX_USE_GPU
  const amrex::Long stride = interleaved ? ncells : 1;
  const amrex::Long cell_stride = interleaved ? 1 : LU::nnz;
  amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int icell) noexcept {
    sparse_lu_solve<LU>(
      lu + icell * cell_stride, x + static_cast<amrex::Long>(icell) * LU::n,
      b + static_cast<amrex::Long>(icell) * LU::n, stride);
  });
#else
  amrex::ParallelFor(ncells, [=] AMREX_GPU_DEVICE(int icell) noexcept {
    sparse_lu_solve<LU>(
      lu + static_cast<amrex::Long>(icell) * LU::nnz,
      x + static_cast<amrex::Long>(icell) * LU::n,
      b + static_cast<amrex::Long>(icell) * LU::n);
  });
#endif
  amrex::Gpu::streamSynchronize();
}

// custom_direct: the matrix, which holds J and the factors of I - gamma J of
// each cell; the linear system function CVODE calls in place of a Jacobian
// function (CVodeSetLinSysFn), which evaluates J and keeps gamma; and the
// linear solver, whose setup forms and factors I - gamma J and whose solve
// solves with the factors.
struct SparseLUMatrixContent
{
  int ncells;
  int reactor_type;
  // GPUs: the cells' factors interleaved (sparse_lu_form_factor_cells)
  bool interleaved;
  amrex::Real gamma;
  amrex::Real* jac;
  amrex::Real* lu;
};

SUNMatrix SUNMatrix_SparseLU(
  int ncells, int reactor_type, bool interleaved, SUNContext sunctx);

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

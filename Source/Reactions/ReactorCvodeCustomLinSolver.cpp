#include "ReactorCvodeCustomLinSolver.H"

namespace pele::physics::reactions::cvode {

namespace {
SparseLUMatrixContent*
matrix_content(SUNMatrix A)
{
  return static_cast<SparseLUMatrixContent*>(A->content);
}

SUNMatrix_ID
matrix_id(SUNMatrix /*A*/)
{
  return SUNMATRIX_CUSTOM;
}

void
matrix_destroy(SUNMatrix A)
{
  if (A == nullptr) {
    return;
  }
  if (A->content != nullptr) {
    auto* content = matrix_content(A);
    amrex::The_Arena()->free(content->jac);
    amrex::The_Arena()->free(content->lu);
    delete content;
    A->content = nullptr;
  }
  SUNMatFreeEmpty(A);
}

SUNLinearSolver_Type
solver_type(SUNLinearSolver /*S*/)
{
  return SUNLINEARSOLVER_DIRECT;
}

SUNLinearSolver_ID
solver_id(SUNLinearSolver /*S*/)
{
  return SUNLINEARSOLVER_CUSTOM;
}

// Form and factor each cell's I - gamma J, with the gamma cLinSys_SparseLU
// was given: CVODE calls the setup right after it. A zero pivot is a
// recoverable failure: CVODE retries with a smaller step.
int
solver_setup(SUNLinearSolver /*S*/, SUNMatrix A)
{
  BL_PROFILE("Pele::ReactorCvode::SparseLUFactor()");
  auto* content = matrix_content(A);
  const bool failed = sparse_lu_form_factor_cells<SystemLU>(
    content->ncells, content->gamma, content->jac, content->lu,
    content->interleaved);
  return failed ? SUNLS_PACKAGE_FAIL_REC : SUN_SUCCESS;
}

int
solver_solve(
  SUNLinearSolver /*S*/,
  SUNMatrix A,
  N_Vector x,
  N_Vector b,
  amrex::Real /*tol*/)
{
  BL_PROFILE("Pele::ReactorCvode::SparseLUSolve()");
  auto* content = matrix_content(A);
  sparse_lu_solve_cells<SystemLU>(
    content->ncells, content->lu, vector_data(x), vector_data(b),
    content->interleaved);
  return SUN_SUCCESS;
}

int
solver_free(SUNLinearSolver S)
{
  SUNLinSolFreeEmpty(S);
  return SUN_SUCCESS;
}
} // namespace

SUNMatrix
SUNMatrix_SparseLU(
  const int ncells,
  const int reactor_type,
  const bool interleaved,
  SUNContext sunctx)
{
  SUNMatrix A = SUNMatNewEmpty(sunctx);
  if (A == nullptr) {
    return nullptr;
  }
  A->ops->getid = matrix_id;
  A->ops->destroy = matrix_destroy;
  auto* content = new SparseLUMatrixContent;
  content->ncells = ncells;
  content->reactor_type = reactor_type;
  content->interleaved = interleaved;
  content->gamma = 0.0;
  content->jac = static_cast<amrex::Real*>(amrex::The_Arena()->alloc(
    static_cast<std::size_t>(ncells) * sparse_lu_jac_size<SystemLU>() *
    sizeof(amrex::Real)));
  content->lu = static_cast<amrex::Real*>(amrex::The_Arena()->alloc(
    static_cast<std::size_t>(ncells) * SystemLU::nnz * sizeof(amrex::Real)));
  A->content = content;
  return A;
}

// Evaluate J again unless CVODE says it can be reused (jok), and keep gamma:
// the solver's setup, which CVODE calls next, forms I - gamma J as it factors
// it
int
cLinSys_SparseLU(
  amrex::Real /*t*/,
  N_Vector y,
  N_Vector /*fy*/,
  SUNMatrix A,
  sunbooleantype jok,
  sunbooleantype* jcur,
  amrex::Real gamma,
  void* /*user_data*/,
  N_Vector /*tmp1*/,
  N_Vector /*tmp2*/,
  N_Vector /*tmp3*/)
{
  BL_PROFILE("Pele::ReactorCvode::cLinSys_SparseLU()");
  auto* content = matrix_content(A);
  if (jok == SUNFALSE) {
    BL_PROFILE("Pele::ReactorCvode::cJacSparseLU()");
    sparse_lu_jacobian<SystemLU>(
      content->ncells, content->reactor_type, vector_data(y), content->jac,
      content->interleaved);
    *jcur = SUNTRUE;
  } else {
    *jcur = SUNFALSE;
  }
  content->gamma = gamma;
  return 0;
}

SUNLinearSolver
SUNLinSol_SparseLU(SUNContext sunctx)
{
  SUNLinearSolver S = SUNLinSolNewEmpty(sunctx);
  if (S == nullptr) {
    return nullptr;
  }
  S->ops->gettype = solver_type;
  S->ops->getid = solver_id;
  S->ops->setup = solver_setup;
  S->ops->solve = solver_solve;
  S->ops->free = solver_free;
  return S;
}

} // namespace pele::physics::reactions::cvode

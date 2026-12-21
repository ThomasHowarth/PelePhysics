#ifndef REACTORCVODEORDERING_H
#define REACTORCVODEORDERING_H

#include "ReactorUtils.H"

// The order of the unknowns in ReactorCvode's vectors. CYOrder (species
// first: unknown i of cell c at i * ncells + c) lets the threads of a GPU
// kernel, one cell each, read neighbouring addresses; YCOrder (cell first: at
// c * (NUM_SPECIES + 1) + i) keeps each cell's unknowns together, as CPUs and
// the batched GPU solvers of cuSolver and MAGMA need. GPU builds take CYOrder
// unless PELE_CVODE_FORCE_YCORDER is defined (or MAGMA is used); CPU builds
// take YCOrder unless PELE_CVODE_CYORDER is defined, to test CYOrder without
// a GPU. With CYOrder, GMRES, with or without the CEPTR preconditioner, and
// the CEPTR direct solver are available; the other solvers need YCOrder.
#if (                                                          \
  (!defined(AMREX_USE_GPU) && !defined(PELE_CVODE_CYORDER)) || \
  defined(PELE_USE_MAGMA)) &&                                  \
  !defined(PELE_CVODE_FORCE_YCORDER)
#define PELE_CVODE_FORCE_YCORDER
#endif

namespace pele::physics::reactions::cvode {
#ifdef PELE_CVODE_FORCE_YCORDER
using VectorOrdering = utils::YCOrder;
#else
using VectorOrdering = utils::CYOrder;
#endif
} // namespace pele::physics::reactions::cvode

#endif

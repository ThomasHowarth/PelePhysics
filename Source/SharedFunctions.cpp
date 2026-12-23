// The one copy of each function marked PELE_SHARED_DEVICE (see
// SharedFunctions.H). It must come before any include.
#define PELE_SHARED_FUNCTIONS_SOURCE
#include "SharedFunctions.H"

#if PELE_USE_SHARED_FUNCTIONS

#include "ReactorUtils.H"

namespace pele::physics::reactions::utils {

// The reactors' right-hand side (CVODE, ARKODE, BDF, RK64), in both orderings
template AMREX_GPU_DEVICE void fKernelSpec<YCOrder>(
  int,
  int,
  amrex::Real,
  int,
  const amrex::Real*,
  amrex::Real*,
  const amrex::Real*,
  const amrex::Real*,
  const amrex::Real*,
  const eos::EosParm<PhysicsType::eos_type>*);
template AMREX_GPU_DEVICE void fKernelSpec<CYOrder>(
  int,
  int,
  amrex::Real,
  int,
  const amrex::Real*,
  amrex::Real*,
  const amrex::Real*,
  const amrex::Real*,
  const amrex::Real*,
  const eos::EosParm<PhysicsType::eos_type>*);

} // namespace pele::physics::reactions::utils

#endif

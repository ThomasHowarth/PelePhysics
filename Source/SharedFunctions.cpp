// The one copy of each shared function (SharedFunctions.H): the mechanism's
// (mechanism.H) and PelePhysics'. Defined before any include.
#define PELE_SHARED_FUNCTIONS_SOURCE
#include "SharedFunctions.H"

#if PELE_USE_SHARED_FUNCTIONS

#include "mechanism.H"
#include "ReactorUtils.H"

namespace pele::physics::reactions::utils {

// The reactors' right-hand side (CVODE, ARKODE, BDF, RK64), in both orderings
#define PELE_FKERNELSPEC(Order)                                   \
  template AMREX_GPU_DEVICE void fKernelSpec<Order>(              \
    int, int, amrex::Real, int, const amrex::Real*, amrex::Real*, \
    const amrex::Real*, const amrex::Real*, const amrex::Real*,   \
    const eos::EosParm<PhysicsType::eos_type>*);
PELE_FKERNELSPEC(YCOrder)
PELE_FKERNELSPEC(CYOrder)
#undef PELE_FKERNELSPEC

} // namespace pele::physics::reactions::utils

#endif

#ifndef PELE_SHAREDFUNCTIONS_H
#define PELE_SHAREDFUNCTIONS_H

#include <AMReX_Config.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>

// Large functions compiled once, in SharedFunctions.cpp, instead of in every
// file that calls them: in GPU builds (CUDA, HIP) with relocatable device
// code, the device link joins the other files' calls to that copy. Elsewhere
// they stay inline.
//
// Only in builds that define PELE_BUILDS_SHARED_FUNCTIONS: they compile
// SharedFunctions.cpp, and every file with relocatable device code.
// Source/Make.package (unless PELE_SHARED_FUNCTIONS=FALSE) and
// pele_physics_lib define it.
//
// To share a function, mark it PELE_SHARED_DEVICE (PELE_SHARED_HOST_DEVICE,
// which CEPTR writes for the mechanism's) in place of AMREX_GPU_DEVICE
// AMREX_FORCE_INLINE, give it its body only #if PELE_SHARED_BODY (else ";"),
// include its header in SharedFunctions.cpp, and instantiate there each
// version of a template its callers use. A version left out shows as an
// undefined symbol when the GPU build links.

#if defined(PELE_BUILDS_SHARED_FUNCTIONS) && defined(AMREX_USE_GPU_RDC) && \
  (defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP))
#define PELE_USE_SHARED_FUNCTIONS 1
#define PELE_SHARED_INLINE AMREX_NO_INLINE
#else
#define PELE_USE_SHARED_FUNCTIONS 0
#define PELE_SHARED_INLINE AMREX_FORCE_INLINE
#endif

#define PELE_SHARED_DEVICE AMREX_GPU_DEVICE PELE_SHARED_INLINE
#define PELE_SHARED_HOST_DEVICE AMREX_GPU_HOST_DEVICE PELE_SHARED_INLINE

#if !PELE_USE_SHARED_FUNCTIONS || defined(PELE_SHARED_FUNCTIONS_SOURCE)
#define PELE_SHARED_BODY 1
#else
#define PELE_SHARED_BODY 0
#endif

#endif

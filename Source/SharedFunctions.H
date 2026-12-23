#ifndef PELE_SHAREDFUNCTIONS_H
#define PELE_SHAREDFUNCTIONS_H

#include <AMReX_Config.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>

// Functions compiled once, instead of in every file that calls them.
//
// A function that holds a mechanism's chemistry (its production rates,
// Jacobian, thermodynamics, transport fits) is large. Inline, every file
// that calls it compiles its own copy, and in GPU builds these copies take
// most of the compile time (ptxas). With relocatable device code
// (AMREX_USE_GPU_RDC: AMReX's default for CUDA, and for HIP without OpenMP),
// the functions marked here are compiled in one file, and the device link
// joins the other files' calls to that copy. Elsewhere (CPUs, GPU builds
// without relocatable device code, SYCL) they stay inline, as before;
// defining PELE_NO_SHARED_FUNCTIONS keeps them inline everywhere (with GNU
// Make, PELE_SHARED_FUNCTIONS=FALSE).
//
// Two sets, by the file that compiles them:
//
// - PELE_MECH_SHARED, the generated mechanism's functions (mechanism.H,
//   written by CEPTR): compiled in mechanism.cpp.
// - PELE_SHARED_DEVICE, PelePhysics' own device functions: compiled in
//   SharedFunctions.cpp.
//
// Only in a build that defines PELE_BUILDS_SHARED_FUNCTIONS: it compiles
// SharedFunctions.cpp, and compiles every file of PelePhysics, mechanism.cpp
// included, with relocatable device code. Source/Make.package (GNU Make, which
// compiles every file so) and pele_physics_lib
// (Support/cmake/PelePhysicsLib.cmake, setup_target_for_cuda_compilation) set
// it. A build that lists PelePhysics' sources itself (PeleC's and PeleLMeX's
// CMake builds, which compile their PelePhysics library without relocatable
// device code) keeps the functions inline until it does both.
//
// To share a function of PelePhysics:
//   1. Mark it PELE_SHARED_DEVICE, in place of AMREX_GPU_DEVICE
//      AMREX_FORCE_INLINE, and give it its body only where PELE_SHARED_BODY:
//
//        template <typename T>
//        PELE_SHARED_DEVICE void
//        f(const int i, T* x)
//      #if PELE_SHARED_BODY
//        {
//          ...
//        }
//      #else
//        ;
//      #endif
//
//   2. Include its header in SharedFunctions.cpp.
//   3. For a template, instantiate there each version its callers use.
//
// CEPTR marks a mechanism's functions the same way, with PELE_MECH_SHARED
// and PELE_MECH_BODY (Support/ceptr/ceptr/writer.py, share_bodies).
//
// A version that is not instantiated, or a signature that differs, shows as
// an undefined symbol when the GPU build links.
//
// SYCL: a function called from another file must also be SYCL_EXTERNAL, and
// AMReX's CMake does not define AMREX_USE_GPU_RDC for SYCL; left out until
// tried.

#if defined(PELE_BUILDS_SHARED_FUNCTIONS) && defined(AMREX_USE_GPU_RDC) && \
  !defined(PELE_NO_SHARED_FUNCTIONS) &&                                    \
  (defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP))
#define PELE_USE_SHARED_FUNCTIONS 1
#else
#define PELE_USE_SHARED_FUNCTIONS 0
#endif

// The mechanism's functions
#if PELE_USE_SHARED_FUNCTIONS
#define PELE_MECH_SHARED AMREX_GPU_HOST_DEVICE AMREX_NO_INLINE
#else
#define PELE_MECH_SHARED AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
#endif
// Whether their bodies are compiled here: inline in every file, or only in
// mechanism.cpp (PELE_MECHANISM_SOURCE)
#if !PELE_USE_SHARED_FUNCTIONS || defined(PELE_MECHANISM_SOURCE)
#define PELE_MECH_BODY 1
#else
#define PELE_MECH_BODY 0
#endif

// PelePhysics' functions
#if PELE_USE_SHARED_FUNCTIONS
#define PELE_SHARED_DEVICE AMREX_GPU_DEVICE AMREX_NO_INLINE
#else
#define PELE_SHARED_DEVICE AMREX_GPU_DEVICE AMREX_FORCE_INLINE
#endif
// Whether their bodies are compiled here: inline in every file, or only in
// SharedFunctions.cpp (PELE_SHARED_FUNCTIONS_SOURCE)
#if !PELE_USE_SHARED_FUNCTIONS || defined(PELE_SHARED_FUNCTIONS_SOURCE)
#define PELE_SHARED_BODY 1
#else
#define PELE_SHARED_BODY 0
#endif

#endif

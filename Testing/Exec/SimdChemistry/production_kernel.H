// One productionRate kernel for CPU packs of cells and for GPU threads, on
// AMReX's SIMD support. ParallelForSIMD calls it with a SIMDindex<W> (W cells
// at once: amrex::simd::SIMDReal<W> values, with AMREX_USE_SIMD) or a
// SIMDindex<1> for the remainder; ParallelFor (GPU, or no AMREX_USE_SIMD)
// calls it with an int, one cell of amrex::Real. SoA arrays, as in Pele.
#pragma once
#include <type_traits>

#include <AMReX_GpuLaunchFunctsSIMD.H>
#include <AMReX_SIMD.H>

#include "mechanism_amrex.H"

template <int W = amrex::simd::native_simd_size_real>
struct ProductionRateKernel : amrex::simd::Vectorized<W>
{
  int n;
  const amrex::Real* T;
  const amrex::Real* sc;
  amrex::Real* wdot;

  template <typename I>
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void operator()(I i) const
  {
    using amrex::simd::load_1d;
    // amrex::Real or a pack, from what load_1d gives for this index
    using R = std::decay_t<decltype(load_1d(T, i))>;
    R c[NUM_SPECIES], w[NUM_SPECIES];
    for (int k = 0; k < NUM_SPECIES; ++k) {
      c[k] = load_1d(sc + k * n, i);
    }
    pele_simd::productionRate<R>(w, c, load_1d(T, i));
    for (int k = 0; k < NUM_SPECIES; ++k) {
      store(w[k], wdot + k * n, i);
    }
  }

  template <typename R, typename I>
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void
  store(const R& v, amrex::Real* p, I i)
  {
    if constexpr (std::is_integral_v<I>) {
      p[i] = v;
    } else if constexpr (std::is_same_v<R, amrex::Real>) {
      p[i.index] = v;
    } else {
#ifdef AMREX_USE_SIMD
      v.copy_to(p + i.index, amrex::simd::stdx::element_aligned);
#endif
    }
  }
};

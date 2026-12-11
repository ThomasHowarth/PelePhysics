// Math for the SIMD chemistry prototype on AMReX's SIMD types
// (AMReX_SIMD.H): the same calls for amrex::Real (GPU, or a CPU build
// without AMREX_USE_SIMD) and for amrex::simd::SIMDReal<W> packs of cells.
// libstdc++'s simd exp/log, which vir-simd uses, call the scalar function per
// lane, so the pack overloads call glibc's libmvec on each native-width chunk
// (x86-64 AVX-512 or AVX2), without -ffast-math.
#pragma once
#include <cmath>

#include <AMReX_SIMD.H>
#ifdef AMREX_USE_SIMD
#include <immintrin.h>
#endif

namespace pele_simd {

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double vexp(double x) { return exp(x); }
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double vlog(double x) { return log(x); }
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double vlog10(double x) { return log10(x); }
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double
sel(bool m, double a, double b)
{
  return m ? a : b;
}
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
all_in(double x, double lo, double hi)
{
  return x >= lo && x <= hi;
}

#ifdef AMREX_USE_SIMD
namespace stdx = amrex::simd::stdx;

template <typename V>
requires stdx::is_simd_v<V>
AMREX_FORCE_INLINE V
sel(const typename V::mask_type& m, const V& a, const V& b)
{
  return stdx::select(m, a, b);
}
template <typename V>
requires stdx::is_simd_v<V>
AMREX_FORCE_INLINE bool
all_in(const V& x, double lo, double hi)
{
  return stdx::all_of(x >= lo && x <= hi);
}

#if defined(__AVX512F__)
using reg = __m512d;
#define PELE_MVEC(f) _ZGVeN8v_##f
#define PELE_LOAD _mm512_load_pd
#define PELE_STORE _mm512_store_pd
#elif defined(__AVX2__)
using reg = __m256d;
#define PELE_MVEC(f) _ZGVdN4v_##f
#define PELE_LOAD _mm256_load_pd
#define PELE_STORE _mm256_store_pd
#else
#error "simd_math_amrex.H: libmvec overloads for AVX-512 or AVX2 only"
#endif
extern "C" reg PELE_MVEC(exp)(reg);
extern "C" reg PELE_MVEC(log)(reg);
extern "C" reg PELE_MVEC(log10)(reg);
constexpr int mvec_lanes = sizeof(reg) / sizeof(double);

// Apply a libmvec function to a pack whose width is a multiple of the
// register's, through an aligned buffer (the compiler keeps it in registers)
template <typename V, typename F>
AMREX_FORCE_INLINE V
map_mvec(const V& x, F f)
{
  static_assert(V::size() % mvec_lanes == 0, "pack width: a multiple of the register's");
  alignas(64) double buf[V::size()];
  x.copy_to(buf, stdx::vector_aligned);
  for (int i = 0; i < int(V::size()); i += mvec_lanes) {
    PELE_STORE(&buf[i], f(PELE_LOAD(&buf[i])));
  }
  return V(buf, stdx::vector_aligned);
}

#define PELE_SIMD_FN(name, f)                                                  \
  template <typename V>                                                        \
  requires stdx::is_simd_v<V>                                                  \
  AMREX_FORCE_INLINE V name(const V& x)                                        \
  {                                                                            \
    return map_mvec(x, [](reg r) { return PELE_MVEC(f)(r); });                 \
  }
PELE_SIMD_FN(vexp, exp)
PELE_SIMD_FN(vlog, log)
PELE_SIMD_FN(vlog10, log10)
#undef PELE_SIMD_FN
#endif

} // namespace pele_simd

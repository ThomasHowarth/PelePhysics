// Math for the SIMD chemistry prototype: the same calls for double and for
// std::experimental::simd types. libstdc++'s simd exp/log call the scalar
// function per lane, so the simd overloads call glibc's libmvec directly
// (x86-64 AVX-512 and AVX2 variants), without -ffast-math.
#pragma once
#include <cmath>
#include <experimental/simd>
#include <immintrin.h>

#ifndef AMREX_GPU_HOST_DEVICE
#define AMREX_GPU_HOST_DEVICE
#endif
#ifndef AMREX_FORCE_INLINE
#define AMREX_FORCE_INLINE inline __attribute__((always_inline))
#endif

namespace pele_simd {
namespace stdx = std::experimental;

AMREX_FORCE_INLINE double vexp(double x) { return std::exp(x); }
AMREX_FORCE_INLINE double vlog(double x) { return std::log(x); }
AMREX_FORCE_INLINE double vlog10(double x) { return std::log10(x); }
AMREX_FORCE_INLINE double sel(bool m, double a, double b) { return m ? a : b; }
AMREX_FORCE_INLINE bool all_in(double x, double lo, double hi) { return x >= lo && x <= hi; }

template <typename V>
AMREX_FORCE_INLINE V
sel(const typename V::mask_type& m, V a, const V& b)
{
  stdx::where(!m, a) = b;
  return a;
}
template <typename V>
requires stdx::is_simd_v<V>
AMREX_FORCE_INLINE bool
all_in(const V& x, double lo, double hi)
{
  return stdx::all_of(x >= lo && x <= hi);
}

// The native ABI converts to and from the intrinsic register type
#if defined(__AVX512F__)
using native = stdx::native_simd<double>;
using reg = __m512d;
#define PELE_MVEC(f) _ZGVeN8v_##f
#elif defined(__AVX2__)
using native = stdx::native_simd<double>;
using reg = __m256d;
#define PELE_MVEC(f) _ZGVdN4v_##f
#endif

#ifdef PELE_MVEC
extern "C" reg PELE_MVEC(exp)(reg);
extern "C" reg PELE_MVEC(log)(reg);
extern "C" reg PELE_MVEC(log10)(reg);
static_assert(native::size() * sizeof(double) == sizeof(reg));
#define PELE_SIMD_FN(name, f)                                                  \
  AMREX_FORCE_INLINE native name(const native& x)                              \
  {                                                                            \
    return native(PELE_MVEC(f)(static_cast<reg>(x)));                        \
  }
PELE_SIMD_FN(vexp, exp)
PELE_SIMD_FN(vlog, log)
PELE_SIMD_FN(vlog10, log10)
#undef PELE_SIMD_FN
#endif
} // namespace pele_simd

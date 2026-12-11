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
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE double vabs(double x) { return fabs(x); }
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool all_true(bool m) { return m; }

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
template <typename V>
requires stdx::is_simd_v<V>
AMREX_FORCE_INLINE V
vabs(const V& x)
{
  return stdx::abs(x);
}
template <typename M>
requires stdx::is_simd_mask_v<M>
AMREX_FORCE_INLINE bool
all_true(const M& m)
{
  return stdx::all_of(m);
}

// libmvec's AVX2 (4 lanes) and AVX-512 (8 lanes) variants: the widest that
// divides the pack, scalar calls otherwise
#if !defined(__AVX2__)
#error "simd_math_amrex.H: libmvec variants for AVX2 or AVX-512 only"
#endif
extern "C" __m256d _ZGVdN4v_exp(__m256d);
extern "C" __m256d _ZGVdN4v_log(__m256d);
extern "C" __m256d _ZGVdN4v_log10(__m256d);
#if defined(__AVX512F__)
extern "C" __m512d _ZGVeN8v_exp(__m512d);
extern "C" __m512d _ZGVeN8v_log(__m512d);
extern "C" __m512d _ZGVeN8v_log10(__m512d);
#endif

// Apply a function to a pack through an aligned buffer (the compiler keeps
// it in registers)
template <typename V, typename F8, typename F4, typename F1>
AMREX_FORCE_INLINE V
map_mvec(const V& x, F8 f8, F4 f4, F1 f1)
{
  constexpr int n = V::size();
  alignas(64) double buf[n];
  x.copy_to(buf, stdx::vector_aligned);
#if defined(__AVX512F__)
  if constexpr (n % 8 == 0) {
    for (int i = 0; i < n; i += 8) {
      _mm512_store_pd(&buf[i], f8(_mm512_load_pd(&buf[i])));
    }
    return V(buf, stdx::vector_aligned);
  }
#endif
  if constexpr (n % 4 == 0) {
    for (int i = 0; i < n; i += 4) {
      _mm256_store_pd(&buf[i], f4(_mm256_load_pd(&buf[i])));
    }
  } else {
    for (int i = 0; i < n; ++i) {
      buf[i] = f1(buf[i]);
    }
  }
  return V(buf, stdx::vector_aligned);
}

#if defined(__AVX512F__)
#define PELE_F8(f) [](__m512d r) { return _ZGVeN8v_##f(r); }
#else
#define PELE_F8(f) [](auto r) { return r; }
#endif
#define PELE_SIMD_FN(name, f)                                                  \
  template <typename V>                                                        \
  requires stdx::is_simd_v<V>                                                  \
  AMREX_FORCE_INLINE V name(const V& x)                                        \
  {                                                                            \
    return map_mvec(                                                           \
      x, PELE_F8(f), [](__m256d r) { return _ZGVdN4v_##f(r); },              \
      [](double v) { return f(v); });                                          \
  }
PELE_SIMD_FN(vexp, exp)
PELE_SIMD_FN(vlog, log)
PELE_SIMD_FN(vlog10, log10)
#undef PELE_F8
#undef PELE_SIMD_FN
#endif

} // namespace pele_simd

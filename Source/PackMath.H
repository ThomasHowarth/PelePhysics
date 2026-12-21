#ifndef PACK_MATH_H
#define PACK_MATH_H

// Packs of cells for the functions CEPTR generates (mechanism.H).
//
// A pack holds one value of each of W cells (a GCC/Clang vector of W doubles),
// so that one operation acts on the W cells. The generated rates and
// thermodynamics are templates on their value type: with amrex::Real they act
// on one cell, as before; with a pack, on W cells at once, on CPUs.
//
// For both, this header gives max, the test that every lane holds (all) and
// the choice between two values lane by lane (select). For packs only (CPU
// builds with GCC or Clang), it gives the pack types and overloads of exp,
// log, pow and sqrt in the global namespace, where the generated code finds
// exp and log. exp and log are computed for the W lanes together, within 1
// ulp of std::exp and std::log; pow and sqrt lane by lane, with std::pow and
// std::sqrt. A value that would be subnormal comes out of exp as 0.

#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <type_traits>

namespace pele::physics::pack {

// The number of lanes of a pack type (0: not a pack)
template <typename T>
struct lanes : std::integral_constant<int, 0>
{
};

// whether T is a pack
template <typename T>
inline constexpr bool is_pack = lanes<T>::value > 0;

// T, in a parameter that does not deduce it (the temperature of the thermo
// functions, which take an int or a float as well with amrex::Real values)
template <typename T>
using identity_t = std::type_identity_t<T>;

// x as a value of R: for packs, in every lane
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE R
splat(const amrex::Real x) noexcept
{
  if constexpr (is_pack<R>) {
    return R{} + x;
  } else {
    return R(x);
  }
}

// Lane w of x: x itself when R is a number
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
lane(const R& x, [[maybe_unused]] const int w) noexcept
{
  if constexpr (is_pack<R>) {
    return x[w];
  } else {
    return x;
  }
}

// Set lane w of x to v (x itself when R is a number)
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
set_lane(R& x, [[maybe_unused]] const int w, const amrex::Real v) noexcept
{
  if constexpr (is_pack<R>) {
    x[w] = v;
  } else {
    x = v;
  }
}

// a < b ? b : a, lane by lane for packs (the order of amrex::max)
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE T
max(const T a, const T b) noexcept
{
  return a < b ? b : a;
}

// Whether a condition holds: for packs, in every lane
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool
all(const bool c) noexcept
{
  return c;
}

// mask ? a : b, lane by lane for packs
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE T
select(const bool mask, const T a, const T b) noexcept
{
  return mask ? a : b;
}

} // namespace pele::physics::pack

#if defined(__GNUC__) && !defined(AMREX_USE_GPU)
#define PELE_HAS_PACKS

namespace pele::physics::pack {

// The pack of W doubles, and the integer vector of the same size. Each is a
// typedef of its own: GCC drops a vector_size that depends on a template
// parameter.
template <int W>
struct pack_types;
template <>
struct pack_types<2>
{
  typedef double type __attribute__((vector_size(16)));
  typedef std::int64_t int_type __attribute__((vector_size(16)));
};
template <>
struct pack_types<4>
{
  typedef double type __attribute__((vector_size(32)));
  typedef std::int64_t int_type __attribute__((vector_size(32)));
};
template <>
struct pack_types<8>
{
  typedef double type __attribute__((vector_size(64)));
  typedef std::int64_t int_type __attribute__((vector_size(64)));
};
template <int W>
using Pack = typename pack_types<W>::type;
template <int W>
using PackInt = typename pack_types<W>::int_type;
using Pack2 = Pack<2>;
using Pack4 = Pack<4>;
using Pack8 = Pack<8>;

// The lanes of the target's vector registers: wider packs are split by the
// compiler, which GCC does poorly (its exp of Pack4 on 128-bit NEON is
// slower than std::exp)
#if defined(__AVX512F__)
inline constexpr int native_lanes = 8;
#elif defined(__AVX__)
inline constexpr int native_lanes = 4;
#else
inline constexpr int native_lanes = 2;
#endif
using PackNative = Pack<native_lanes>;

template <>
struct lanes<Pack2> : std::integral_constant<int, 2>
{
};
template <>
struct lanes<Pack4> : std::integral_constant<int, 4>
{
};
template <>
struct lanes<Pack8> : std::integral_constant<int, 8>
{
};

// The integer vector of a pack's size, and the bits of a pack as one
template <typename V>
using int_of = PackInt<lanes<V>::value>;

template <typename V>
inline int_of<V>
bits(const V x) noexcept
{
  int_of<V> i;
  std::memcpy(&i, &x, sizeof(x));
  return i;
}

template <typename V>
inline V
from_bits(const int_of<V> i) noexcept
{
  V x;
  std::memcpy(&x, &i, sizeof(i));
  return x;
}

// all, for the mask of a comparison of packs (a vector of integers, whose
// element type depends on the compiler)
template <
  typename M,
  std::enable_if_t<!std::is_arithmetic_v<M> && sizeof(M) % 8 == 0, int> = 0>
inline bool
all(const M mask) noexcept
{
  bool a = true;
  for (int k = 0; k < static_cast<int>(sizeof(M) / sizeof(mask[0])); ++k) {
    a = a && mask[k] != 0;
  }
  return a;
}

// select, for the mask of a comparison of packs, between packs or numbers
// (each broadcast to every lane)
template <
  typename M,
  typename A,
  typename B,
  std::enable_if_t<!std::is_arithmetic_v<M> && sizeof(M) % 8 == 0, int> = 0>
inline Pack<static_cast<int>(sizeof(M) / 8)>
select(const M mask, const A a, const B b) noexcept
{
  using V = Pack<static_cast<int>(sizeof(M) / 8)>;
  return mask ? V{} + a : V{} + b;
}

// exp(x) = 2^k exp(r), x = k ln2 + r, |r| <= ln2/2, exp(r) by its Taylor
// polynomial of degree 13 (truncation below 1e-17); 2^k as 2^k1 2^(k-k1),
// each a normal double over the whole range
template <int W>
inline Pack<W>
exp_lanes(const Pack<W> x) noexcept
{
  using V = Pack<W>;
  constexpr double log2e = 1.4426950408889634;
  constexpr double ln2_hi = 6.93147180369123816490e-01;
  constexpr double ln2_lo = 1.90821492927058770002e-10;
  // exp(lo) is the smallest normal double, exp(hi) the largest double
  constexpr double lo = -708.39641853226408;
  constexpr double hi = 709.78271289338397;
  // adding and subtracting 1.5 2^52 rounds to the nearest integer
  constexpr double shift = 0x1.8p52;
  const V xc = x < lo ? V{} + lo : (x > hi ? V{} + hi : x);
  const V t = xc * log2e + shift;
  const V k = t - shift;
  const V r = (xc - k * ln2_hi) - k * ln2_lo;
  // exp(r) = 1 + (r + r^2 P(r)), P of degree 11 by Estrin's scheme: a
  // chain of about 5 operations, not Horner's 13
  const V r2 = r * r;
  const V r4 = r2 * r2;
  const V r8 = r4 * r4;
  const V q0 = 1.0 / 2.0 + r * (1.0 / 6.0);
  const V q1 = 1.0 / 24.0 + r * (1.0 / 120.0);
  const V q2 = 1.0 / 720.0 + r * (1.0 / 5040.0);
  const V q3 = 1.0 / 40320.0 + r * (1.0 / 362880.0);
  const V q4 = 1.0 / 3628800.0 + r * (1.0 / 39916800.0);
  const V q5 = 1.0 / 479001600.0 + r * (1.0 / 6227020800.0);
  const V e0 = q0 + r2 * q1;
  const V e1 = q2 + r2 * q3;
  const V e2 = q4 + r2 * q5;
  const V pr = (e0 + r4 * e1) + r8 * e2;
  const V p = 1.0 + (r + r2 * pr);
  // the low bits of t hold k
  const PackInt<W> ki = bits(t) - bits(V{} + shift);
  const PackInt<W> k1 = ki >> 1;
  const V s1 = from_bits<V>((k1 + 1023) << 52);
  const V s2 = from_bits<V>(((ki - k1) + 1023) << 52);
  V y = (p * s1) * s2;
  // outside [lo, hi]: 0 below, inf above; NaN stays NaN
  y = x < lo ? V{} : y;
  y = x > hi ? V{} + HUGE_VAL : y;
  y = x != x ? x : y;
  return y;
}

// log(x) = e ln2 + log(m), m in [sqrt(1/2), sqrt(2)): with f = m - 1 and
// s = f / (2 + f), log(m) = f - f^2/2 + s (f^2/2 + R(s^2)), R the fdlibm
// polynomial (error below 2^-58.45). Subnormal x is first scaled by 2^54.
// Otherwise as std::log: 0 gives -inf, negative values and NaN give NaN, inf
// gives inf.
template <int W>
inline Pack<W>
log_lanes(const Pack<W> x) noexcept
{
  using V = Pack<W>;
  using I = PackInt<W>;
  constexpr double ln2_hi = 6.93147180369123816490e-01;
  constexpr double ln2_lo = 1.90821492927058770002e-10;
  constexpr double Lg1 = 6.666666666666735130e-01;
  constexpr double Lg2 = 3.999999999940941908e-01;
  constexpr double Lg3 = 2.857142874366239149e-01;
  constexpr double Lg4 = 2.222219843214978396e-01;
  constexpr double Lg5 = 1.818357216161805012e-01;
  constexpr double Lg6 = 1.531383769920937332e-01;
  constexpr double Lg7 = 1.479819860511658591e-01;
  constexpr double min_normal = 2.2250738585072014e-308;
  const auto subnormal = (x > 0.0) & (x < min_normal);
  const V xs = subnormal ? x * 0x1p54 : x;
  // the bits of sqrt(1/2): adding 1 - them moves the cut of the mantissa there
  constexpr std::int64_t sqrt_half = 0x3fe6a09e667f3bcdLL;
  const I hx = bits(xs) + (0x3ff0000000000000LL - sqrt_half);
  const I e = (hx >> 52) - 1023 - (subnormal ? I{} + 54 : I{});
  const V m = from_bits<V>((hx & 0x000fffffffffffffLL) + sqrt_half);
  const V f = m - 1.0;
  const V hfsq = 0.5 * f * f;
  const V s = f / (2.0 + f);
  const V z = s * s;
  const V w = z * z;
  const V t1 = w * (Lg2 + w * (Lg4 + w * Lg6));
  const V t2 = z * (Lg1 + w * (Lg3 + w * (Lg5 + w * Lg7)));
  const V dk = __builtin_convertvector(e, V);
  V y = dk * ln2_hi - ((hfsq - (s * (hfsq + (t2 + t1)) + dk * ln2_lo)) - f);
  y = x == 0.0 ? V{} - HUGE_VAL : y;
  y = x < 0.0 ? V{} + NAN : y;
  y = x == HUGE_VAL ? x : y;
  y = x != x ? x : y;
  return y;
}

template <int W, typename F>
inline Pack<W>
by_lane(const Pack<W> x, F f) noexcept
{
  Pack<W> y;
  for (int k = 0; k < W; ++k) {
    y[k] = f(x[k]);
  }
  return y;
}

} // namespace pele::physics::pack

// In the global namespace, as the generated code calls exp and log. exp and
// log out of line: a mechanism's rates call them a thousand times or more,
// and inlined there they made productionRate on packs 2.5 times slower
// (NUIGalway, Apple M3)
#define PELE_PACK_FUNCTIONS(W)                                       \
  __attribute__((noinline)) inline pele::physics::pack::Pack<W> exp( \
    const pele::physics::pack::Pack<W> x) noexcept                   \
  {                                                                  \
    return pele::physics::pack::exp_lanes<W>(x);                     \
  }                                                                  \
  __attribute__((noinline)) inline pele::physics::pack::Pack<W> log( \
    const pele::physics::pack::Pack<W> x) noexcept                   \
  {                                                                  \
    return pele::physics::pack::log_lanes<W>(x);                     \
  }                                                                  \
  inline pele::physics::pack::Pack<W> sqrt(                          \
    const pele::physics::pack::Pack<W> x) noexcept                   \
  {                                                                  \
    return pele::physics::pack::by_lane<W>(                          \
      x, [](const double v) { return std::sqrt(v); });               \
  }                                                                  \
  inline pele::physics::pack::Pack<W> pow(                           \
    const pele::physics::pack::Pack<W> x, const double n) noexcept   \
  {                                                                  \
    return pele::physics::pack::by_lane<W>(                          \
      x, [n](const double v) { return std::pow(v, n); });            \
  }
PELE_PACK_FUNCTIONS(2)
PELE_PACK_FUNCTIONS(4)
PELE_PACK_FUNCTIONS(8)
#undef PELE_PACK_FUNCTIONS

namespace pele::physics::pack {
// y[i] = exp(x[i]), i < n. For amrex::Real values, in the target's packs (the
// rest, fewer than a pack, with std::exp). Out of line: inlined in a large
// mechanism's productionRate, it was scheduled badly (NUIGalway, Apple M3:
// 6.3 us a cell, against 5.0 out of line and 5.5 with std::exp in place)
template <typename R>
__attribute__((noinline)) void
exp_array(const R* x, R* y, const int n) noexcept
{
  if constexpr (!is_pack<R>) {
    constexpr int W = native_lanes;
    int i = 0;
    for (; i + W <= n; i += W) {
      Pack<W> v;
      std::memcpy(&v, x + i, sizeof(v));
      v = exp_lanes<W>(v);
      std::memcpy(y + i, &v, sizeof(v));
    }
    for (; i < n; ++i) {
      y[i] = std::exp(x[i]);
    }
  } else {
    for (int i = 0; i < n; ++i) {
      y[i] = exp(x[i]);
    }
  }
}
} // namespace pele::physics::pack

#endif

// The exps of T in a mechanism's productionRate, PELE_KEXP(i, x): number i,
// x. With PELE_BATCHED_EXP, on CPUs with packs and one cell at a time, they
// are evaluated together (pack::exp_array), and each reaction reads its own;
// on packs of cells (whose arrays would outgrow the L1 cache) and otherwise,
// each where it is. Opt-in: on an Apple M3 (NUIGalway), productionRate alone
// took 10% less time, but each right-hand side of the CVODE solve 7% more,
// where the scalar exps overlap the work around them.
// The batches copy amrex::Real arrays into packs of doubles: not in single
// precision.
#if defined(PELE_HAS_PACKS) && defined(PELE_BATCHED_EXP) && \
  !defined(AMREX_USE_FLOAT)
#define PELE_EXP_BATCHES
#define PELE_KEXP(i, x) (pele::physics::pack::is_pack<R> ? exp(x) : kexp[i])
#else
#define PELE_KEXP(i, x) exp(x)
#endif

#endif

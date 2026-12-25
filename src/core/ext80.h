// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Extended precision in integers: numbers with a significand of 64 bits,
// each operation rounded to nearest, ties to even, which is what an x86
// long double does. R adds in long doubles, so its sum(), mean(), var() and
// cor() have the bits that x86's give; other machines' long doubles have 53
// bits (Arm on macOS and Windows) or 113 (Arm on Linux). stats_sum.c does
// the same additions with x80_t where the processor's own can't, and so
// gives the same results everywhere.
//
// Written from the definition of the arithmetic (IEEE 754's rounding).
// Unlike the x87's, the exponent has no bounds that sums, products or
// quotients of doubles could reach. NaNs carry no payload.

#ifndef MIECO_EXT80_H
#define MIECO_EXT80_H

#include "mieco_core.h"

// (-1)^neg * m * 2^e. m is 0 (zero) or has its top bit set; e of X80_INF
// is an infinity, e of X80_NAN no number (m is then not 0).
typedef struct { uint64_t m; int e; int neg; } x80_t;

#define X80_TOP  (UINT64_C(1) << 63)
#define X80_INF  1000000
#define X80_NAN  2000000

static inline x80_t x80_make (uint64_t m, int e, int neg) {
  x80_t r = { m, e, neg };
  return r;
}
static inline int x80_special (x80_t a) { return a.e >= X80_INF; }

// The number of zero bits above the first one of m, which is not 0.
static inline int x80_clz (uint64_t m) {
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_clzll(m);
#else
  int k = 0;
  while (!(m & X80_TOP)) { m <<= 1; k++; }
  return k;
#endif
}

// a b as 128 bits.
static inline void x80_mul64 (uint64_t a, uint64_t b, uint64_t *hi, uint64_t *lo) {
  uint64_t a0 = (uint32_t) a, a1 = a >> 32, b0 = (uint32_t) b, b1 = b >> 32;
  uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
  uint64_t mid = (p00 >> 32) + (uint32_t) p01 + (uint32_t) p10;
  *lo = (mid << 32) | (uint32_t) p00;
  *hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
}

// hi + lo / 2^64, with hi's top bit set, rounded to hi's 64 bits.
static inline x80_t x80_round (uint64_t hi, uint64_t lo, int e, int neg) {
  if (lo > X80_TOP || (lo == X80_TOP && (hi & 1))) {
    if (++hi == 0) { hi = X80_TOP; e++; }
  }
  return x80_make(hi, e, neg);
}

static inline x80_t x80_of (double x) {
  uint64_t u;
  memcpy(&u, &x, sizeof u);
  int      neg = (int) (u >> 63), E = (int) ((u >> 52) & 0x7FF);
  uint64_t f   = u & ((UINT64_C(1) << 52) - 1);
  if (E == 0x7FF) return x80_make(X80_TOP, f ? X80_NAN : X80_INF, neg);
  if (E == 0) {
    if (f == 0) return x80_make(0, 0, neg);
    int k = x80_clz(f);
    return x80_make(f << k, -1074 - k, neg);
  }
  return x80_make((f << 11) | X80_TOP, E - 1086, neg);
}

static inline double x80_double (x80_t a) {
  double r;
  if (a.e == X80_NAN) return NAN;
  if (a.e == X80_INF) return a.neg ? -INFINITY : INFINITY;
  if (a.m == 0)       return a.neg ? -0.0 : 0.0;
  int drop = 11, E = a.e + 63;                 // 2^E <= |a| < 2^(E + 1)
  if (E < -1022) drop += -1022 - E;            // Subnormal: fewer bits.
  if (drop > 64) return a.neg ? -0.0 : 0.0;
  if (E > 1023)  return a.neg ? -INFINITY : INFINITY;
  uint64_t q    = drop == 64 ? 0 : a.m >> drop;
  uint64_t rest = drop == 64 ? a.m : a.m << (64 - drop);
  if (rest > X80_TOP || (rest == X80_TOP && (q & 1))) q++;
  r = ldexp((double) q, a.e + drop);           // Exact, or an overflow.
  return a.neg ? -r : r;
}

static inline x80_t x80_add_special (x80_t a, x80_t b) {
  if (a.e == X80_NAN || b.e == X80_NAN)             return x80_make(X80_TOP, X80_NAN, 0);
  if (a.e == X80_INF && b.e == X80_INF && a.neg != b.neg) return x80_make(X80_TOP, X80_NAN, 0);
  return a.e == X80_INF ? a : b;
}

static inline x80_t x80_add (x80_t a, x80_t b) {
  if (x80_special(a) || x80_special(b)) return x80_add_special(a, b);
  if (a.m == 0) return b.m == 0 ? x80_make(0, 0, a.neg && b.neg) : b;
  if (b.m == 0) return a;
  if (a.e < b.e || (a.e == b.e && a.m < b.m)) { x80_t t = a; a = b; b = t; }

  // b's bits in the units of a.m (bh) and below them (bl); of what is lost
  // below those, only whether it is 0 matters.
  int      d = a.e - b.e;
  uint64_t bh, bl;
  if      (d == 0)  { bh = b.m;      bl = 0; }
  else if (d < 64)  { bh = b.m >> d; bl = b.m << (64 - d); }
  else if (d == 64) { bh = 0;        bl = b.m; }
  else if (d < 128) { bh = 0;        bl = (b.m >> (d - 64)) | ((b.m << (128 - d)) != 0); }
  else              { bh = 0;        bl = 1; }

  if (a.neg == b.neg) {
    uint64_t hi = a.m + bh;
    int      e  = a.e;
    if (hi < bh) {
      bl = (bl >> 1) | (bl & 1) | (hi << 63);
      hi = (hi >> 1) | X80_TOP;
      e++;
    }
    return x80_round(hi, bl, e, a.neg);
  }
  uint64_t lo = 0 - bl, hi = a.m - bh - (bl != 0);
  int      e  = a.e;
  if (hi == 0) {
    if (lo == 0) return x80_make(0, 0, 0);
    hi = lo; lo = 0; e -= 64;
  }
  int k = x80_clz(hi);
  if (k) {
    hi = (hi << k) | (lo >> (64 - k));
    lo <<= k;
    e  -= k;
  }
  return x80_round(hi, lo, e, a.neg);
}

static inline x80_t x80_sub (x80_t a, x80_t b) {
  b.neg = !b.neg;
  return x80_add(a, b);
}

static inline x80_t x80_mul (x80_t a, x80_t b) {
  int neg = a.neg != b.neg;
  if (x80_special(a) || x80_special(b)) {
    if (a.e == X80_NAN || b.e == X80_NAN || a.m == 0 || b.m == 0) return x80_make(X80_TOP, X80_NAN, 0);
    return x80_make(X80_TOP, X80_INF, neg);
  }
  if (a.m == 0 || b.m == 0) return x80_make(0, 0, neg);
  uint64_t hi, lo;
  x80_mul64(a.m, b.m, &hi, &lo);
  int e = a.e + b.e + 64;
  if (!(hi & X80_TOP)) { hi = (hi << 1) | (lo >> 63); lo <<= 1; e--; }
  return x80_round(hi, lo, e, neg);
}

static inline x80_t x80_div (x80_t a, x80_t b) {
  int neg = a.neg != b.neg;
  if (x80_special(a) || x80_special(b)) {
    if (a.e == X80_NAN || b.e == X80_NAN || (a.e == X80_INF && b.e == X80_INF)) return x80_make(X80_TOP, X80_NAN, 0);
    return a.e == X80_INF ? x80_make(X80_TOP, X80_INF, neg) : x80_make(0, 0, neg);
  }
  if (b.m == 0) return x80_make(X80_TOP, a.m == 0 ? X80_NAN : X80_INF, neg);
  if (a.m == 0) return x80_make(0, 0, neg);

  // 64 bits of the quotient, the first of them 1, and what remains.
  uint64_t r = a.m, q = 0;
  int      e = a.e - b.e - 63;
  int      top = 0;                            // r's 65th bit.
  if (r < b.m) { top = 1; r <<= 1; e--; }      // (a.m's top bit is set.)
  for (int i = 0; i < 64; i++) {
    q <<= 1;
    if (top || r >= b.m) { r -= b.m; q |= 1; }
    if (i < 63) { top = (int) (r >> 63); r <<= 1; }
  }
  // Up if the remainder is over half of b. (Half exactly can't be.)
  if (r > b.m - r && ++q == 0) { q = X80_TOP; e++; }
  return x80_make(q, e, neg);
}

static inline x80_t x80_sqrt (x80_t a) {
  if (a.m == 0 || a.e == X80_NAN) return a;
  if (a.neg)          return x80_make(X80_TOP, X80_NAN, 0);
  if (a.e == X80_INF) return a;
  // The root of a.m 2^64 or 2^63, whichever leaves an even exponent.
  int      odd = (a.e & 1) != 0;
  uint64_t hi  = odd ? a.m >> 1 : a.m, lo = odd ? a.m << 63 : 0;
  uint64_t r   = 0, ph, pl;
  for (int i = 63; i >= 0; i--) {
    uint64_t t = r | (UINT64_C(1) << i);
    x80_mul64(t, t, &ph, &pl);
    if (ph < hi || (ph == hi && pl <= lo)) r = t;
  }
  // Up if the rest is over r: (r + 1/2)^2 = r^2 + r + 1/4.
  x80_mul64(r, r, &ph, &pl);
  uint64_t rl = lo - pl, rh = hi - ph - (lo < pl);
  int      e  = (a.e - (odd ? 63 : 64)) / 2;
  if ((rh || rl > r) && ++r == 0) { r = X80_TOP; e++; }
  return x80_make(r, e, 0);
}

#endif

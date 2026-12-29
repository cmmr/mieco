// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// CORE-MATH's correctly rounded elementary functions (MIT; core_math.md of plans/), as
// port.sh makes them for mieco: this header stands before each of its files, and gives them,
// in portable C, what they ask of the compiler: a fused multiply-add and the nearest whole
// number. Round-to-nearest only, without errno and the exception flags.
//
// A value that is correctly rounded is the same whichever way it is computed, so on
// x86-64 each function is there twice, for processors with a fused multiply-add and for those
// without, and the results are the same bits.

#ifndef MIECO_CORE_MATH_H
#define MIECO_CORE_MATH_H

#include <math.h>
#include <stdint.h>
#include <string.h>

double cm_fma_slow (double x, double y, double z);   // Any arguments (cm_fma.c).

static inline uint64_t cm_bits (double x) { uint64_t u; memcpy(&u, &x, 8); return u; }

// x y + z, rounded once. Boldo and Melquiond (2008), "Emulation of a FMA and correctly
// rounded sums: proved algorithms using rounding to odd", IEEE Transactions on
// Computers 57:462, Figure 5; the exact product is Dekker's (1971).
static inline double cm_fma_soft (double x, double y, double z) {
  // All three from about 2^-450 to 2^450 (z may be 0): nothing below overflows, and no rest is lost.
  uint64_t ex = (cm_bits(x) >> 52) & 0x7ff, ey = (cm_bits(y) >> 52) & 0x7ff, ez = (cm_bits(z) >> 52) & 0x7ff;
  if (ex - 573 > 900 || ey - 573 > 900 || (ez - 100 > 1900 && z != 0)) return cm_fma_slow(x, y, z);
  double p  = x * y;
  double t  = 134217729.0 * x, xh = t - (t - x), xl = x - xh;
  double u  = 134217729.0 * y, yh = u - (u - y), yl = y - yh;
  double e  = ((xh * yh - p) + xh * yl + xl * yh) + xl * yl;   // x y = p + e.
  double s  = z + e, b = s - z, sl = (z - (s - b)) + (e - b);  // z + e = s + sl.
  double v  = p + s, c = v - p, vl = (p - (v - c)) + (s - c);  // p + s = v + vl.
  double w  = sl + vl, d = w - sl, wl = (sl - (w - d)) + (vl - d);
  if (wl != 0 && !(cm_bits(w) & 1)) {                          // w to odd.
    uint64_t o = cm_bits(w) + (((wl > 0) == (w > 0)) ? 1 : (uint64_t) -1);
    memcpy(&w, &o, 8);
  }
  return v + w;
}

#if defined(CM_HARDWARE_FMA) || defined(__FP_FAST_FMA) || defined(__FMA__) || defined(__aarch64__)   // (An instruction.)
#  define cm_fma(x, y, z) __builtin_fma(x, y, z)
#else
#  define cm_fma(x, y, z) cm_fma_soft(x, y, z)
#endif

// The nearest whole number, ties to the even one.
static inline double cm_roundeven (double x) {
  if (!(fabs(x) < 0x1p52)) return x;
  double t = (fabs(x) + 0x1p52) - 0x1p52;
  return x < 0 ? -t : t;
}

// Round-to-nearest, and no flags: what the files ask of <fenv.h>.
typedef int cm_flags_t;
#define fexcept_t cm_flags_t
#define fenv_t    cm_flags_t
enum { FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO, FE_INVALID = 0, FE_DIVBYZERO = 0, FE_OVERFLOW = 0, FE_UNDERFLOW = 0, FE_INEXACT = 0, FE_ALL_EXCEPT = 0 };
#define fegetround()          FE_TONEAREST
#define feraiseexcept(e)      ((void) 0)
#define feclearexcept(e)      ((void) 0)
#define fetestexcept(e)       0
#define fegetexceptflag(p, e) (*(p) = 0)
#define fesetexceptflag(p, e) ((void) (p))
#define feholdexcept(p)       (*(p) = 0)
#define feupdateenv(p)        ((void) (p))

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * exp(), log(), log2(), powf(), hypot(), atan2(), and the sine and cosine of a
 * turn, that give the same bits on every platform.
 *
 * C's maths library isn't the same everywhere: glibc's, Apple's and
 * Microsoft's exp() differ in the last bit for some arguments, and so do
 * two builds of glibc's (with and without fused multiply-adds). Nearly
 * every method shrugs that off. tsne() and umap() don't: their layouts
 * amplify a last-bit difference in an affinity or in the starting
 * coordinates, t-SNE's into another layout. mieco_core.h turns contraction
 * off, the starts come from mieco's own eigensolver (lanczos.c, which
 * needs only fx_hypot()), and everything else in the two is +, -, *, / and
 * sqrt(), which IEEE 754 rounds one way; so with these functions, their
 * coordinates are the same bits on every IEEE platform, but for the last
 * centering. Use them where a result feeds an iteration that amplifies
 * it, or where a choice turns on whether two of them are equal (the ranks of
 * TMM's log ratios, in size_factors.c); math.h's elsewhere.
 *
 * fx_exp(), fx_qlog() and fx_powf() are ports of exp() (math/exp.c,
 * math/exp_data.c), log() (math/log.c, math/log_data.c) and powf()
 * (math/powf.c, math/powf_log2_data.c, math/exp2f_data.c) from Arm's
 * Optimized Routines v24.01, the code that glibc's (2.28 on) and musl's come
 * from: fx_powf() and fx_qlog() are glibc's powf() and log() but for the few
 * arguments that a fused multiply-add rounds otherwise. They are restricted to
 * round-to-nearest, without errno; fx_powf() to positive arguments. The
 * errors are below 0.52, 0.53 and 0.82 ulp. Arm's code is distributed under
 * MIT OR Apache-2.0 WITH LLVM-exception, taken here under the former:
 *
 *   Copyright (c) 1999-2022, Arm Limited.
 *
 *   Permission is hereby granted, free of charge, to any person obtaining a copy
 *   of this software and associated documentation files (the "Software"), to deal
 *   in the Software without restriction, including without limitation the rights
 *   to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *   copies of the Software, and to permit persons to whom the Software is
 *   furnished to do so, subject to the following conditions:
 *
 *   The above copyright notice and this permission notice shall be included in all
 *   copies or substantial portions of the Software.
 *
 *   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *   IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *   FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *   AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *   LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *   OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *   SOFTWARE.
 *
 * fx_log(), fx_log2(), fx_hypot(), fx_sincos_turn() and fx_atan2() are mieco's
 * own: all but fx_hypot() are series, after reducing the argument. The largest
 * errors found (plans/core_math.md; against MPFR, 400,000 arguments each and
 * more near rounding boundaries), in ulp: fx_log() 0.74, fx_sincos_turn() 1.8,
 * fx_hypot() 1.9 (where it scales: above 1e150 and below 1e-140), fx_atan2()
 * 4.1 (above 1 for one argument in 13). fx_log2() gives the nearest
 * double but for arguments made to be hard, whose logarithm is within a
 * millionth of an ulp of halfway between two: then it can be the other one.
 *
 * Two don't do at the edges what C's do, and none of their callers (euler.c;
 * lanczos.c, dbrda.c) needs them to. fx_hypot() of two infinities, or of one and
 * a NaN, is NaN. fx_atan2() of two infinities is NaN, and it takes -0 for 0: it
 * gives pi for (-0, x < 0), not -pi, and 0 for (0, -0), not pi.
 */

#ifndef MIECO_FIXED_MATH_H
#define MIECO_FIXED_MATH_H

#include "mieco_core.h"

extern const uint64_t FX_EXP_TAB[256];
extern const uint64_t FX_LOG_TAB[512];
extern const double   FX_LOG2F_TAB[16][2];
extern const uint64_t FX_EXP2F_TAB[32];

static inline uint64_t fx_bits(double x)      { uint64_t u; memcpy(&u, &x, 8); return u; }
static inline double   fx_double(uint64_t u)  { double   x; memcpy(&x, &u, 8); return x; }
static inline uint32_t fx_bitsf(float x)      { uint32_t u; memcpy(&u, &x, 4); return u; }
static inline float    fx_float(uint32_t u)   { float    x; memcpy(&x, &u, 4); return x; }

double fx_exp_edge(double x);
double fx_log(double x);
double fx_log2(double x);
void   fx_sincos_turn(double u, double *s, double *c);
double fx_atan2(double y, double x);


//------------------------------------------------------
// 2^(k/128) exp(r) for exp(x), with |r| <= ln(2) / 256:
// returns the exponential's scale as bits, and in *tmp
// the rest: exp(x) = scale + scale * tmp.
//------------------------------------------------------
static inline uint64_t fx_exp_parts(double x, double *tmp, uint64_t *ki) {
  double   z  = 0x1.71547652b82fep0 * 128 * x;
  double   kd = z + 0x1.8p52;
  uint64_t k  = fx_bits(kd);
  kd -= 0x1.8p52;
  double   r  = x + kd * -0x1.62e42fefa0000p-8 + kd * -0x1.cf79abc9e3b3ap-47;
  uint64_t i  = 2 * (k % 128);
  double   r2 = r * r;
  *tmp = fx_double(FX_EXP_TAB[i]) + r + r2 * (0x1.ffffffffffdbdp-2 + r * 0x1.555555555543cp-3) + r2 * r2 * (0x1.55555cf172b91p-5 + r * 0x1.1111167a4d017p-7);
  *ki  = k;
  return FX_EXP_TAB[i + 1] + (k << (52 - 7));
}

// e^x.
static inline double fx_exp(double x) {
  uint32_t top = (uint32_t) (fx_bits(x) >> 52) & 0x7ff;
  // Not 2^-54 <= |x| < 512: tiny, huge, infinite or NaN.
  if (top - 0x3c9u >= 0x408u - 0x3c9u) return fx_exp_edge(x);
  double   tmp;
  uint64_t ki;
  double   scale = fx_double(fx_exp_parts(x, &tmp, &ki));
  return scale + scale * tmp;
}


//------------------------------------------------------
// log(x), three times as fast as fx_log() and, in the last
// bit, sometimes another number: for the random draws
// (random.c), where it is most of the time. (fx_log() stays
// for what was built on its bits.)
//------------------------------------------------------
static inline double fx_qlog(double x) {

  uint64_t ix = fx_bits(x);

  // 1 - 2^-4 <= x < 1 + 0x1.09p-4: a polynomial in x - 1.
  if (ix - 0x3fee000000000000 < 0x3ff1090000000000 - 0x3fee000000000000) {
    double r  = x - 1.0, r2 = r * r, r3 = r * r2;
    double y  = r3 * (0x1.5555555555577p-2 + r * -0x1.ffffffffffdcbp-3 + r2 * 0x1.999999995dd0cp-3
                + r3 * (-0x1.55555556745a7p-3 + r * 0x1.24924a344de3p-3 + r2 * -0x1.fffffa4423d65p-4
                + r3 * (0x1.c7184282ad6cap-4 + r * -0x1.999eb43b068ffp-4 + r2 * 0x1.78182f7afd085p-4 + r3 * -0x1.5521375d145cdp-4)));
    double w  = r * 0x1p27;
    double rh = r + w - w;
    double rl = r - rh;
    w         = rh * rh * -0.5;
    double hi = r + w;
    double lo = r - hi + w;
    lo += -0.5 * rl * (rh + r);
    y  += lo;
    return y + hi;
  }
  // Not a positive normal number.
  if (ix - 0x0010000000000000 >= 0x7ff0000000000000 - 0x0010000000000000) return fx_log(x);

  // x = 2^k z, z in [0.6875, 1.375) and near c: log(x) = log1p(z / c - 1) +
  // log(c) + k log(2).
  uint64_t tmp = ix - 0x3fe6000000000000;
  const uint64_t *t = FX_LOG_TAB + 4 * ((tmp >> (52 - 7)) % 128);
  double   k   = (double) ((int) (tmp >> 52) - ((tmp >> 63) ? 4096 : 0));
  double   z   = fx_double(ix - (tmp & ((uint64_t) 0xfff << 52)));
  double   r   = (z - fx_double(t[2]) - fx_double(t[3])) * fx_double(t[0]);
  double   w   = k * 0x1.62e42fefa3800p-1 + fx_double(t[1]);
  double   hi  = w + r;
  double   lo  = w - hi + r + k * 0x1.ef35793c76730p-45;
  double   r2  = r * r;
  return lo + r2 * -0x1.0000000000001p-1 + r * r2 * (0x1.555555551305bp-2 + r * -0x1.fffffffeb459p-3 + r2 * (0x1.999b324f10111p-3 + r * -0x1.55575e506c89fp-3)) + hi;
}


//------------------------------------------------------
// x^y in single precision, for normal x > 0 (or infinite or
// NaN) and finite y > 0.
//------------------------------------------------------
static inline float fx_powf(float x, float y) {

  // log2(x), in double precision.
  uint32_t ix   = fx_bitsf(x);
  if (ix >= 0x7f800000u) return x;  // Infinite or NaN.
  uint32_t t    = ix - 0x3f330000u;
  int      i    = (int) ((t >> (23 - 4)) % 16);
  uint32_t top  = t & 0xff800000u;
  int      k    = (int) (top >> 23);   // 9 bits, in two's complement:
  if (k >= 256) k -= 512;
  double   z    = (double) fx_float(ix - top);
  double   r    = z * FX_LOG2F_TAB[i][0] - 1;
  double   y0   = FX_LOG2F_TAB[i][1] + (double) k;
  double   r2   = r * r;
  double   v    = 0x1.27616c9496e0bp-2 * r + -0x1.71969a075c67ap-2;
  double   p    = 0x1.ec70a6ca7baddp-2 * r + -0x1.7154748bef6c8p-1;
  double   q    = 0x1.71547652ab82bp0 * r + y0;
  q = p * r2 + q;
  double   e    = y * (v * (r2 * r2) + q);

  if (e >  0x1.fffffffd1d571p+6) return INFINITY;
  if (e <= -150.0)               return 0;

  // 2^e.
  double   kd = e + 0x1.8p52 / 32;
  uint64_t ki = fx_bits(kd);
  kd -= 0x1.8p52 / 32;
  r  = e - kd;
  double   s  = fx_double(FX_EXP2F_TAB[ki % 32] + (ki << (52 - 5)));
  z  = 0x1.c6af84b912394p-5 * r + 0x1.ebfce50fac4f3p-3;
  v  = 0x1.62e42ff0c52d6p-1 * r + 1;
  v  = z * (r * r) + v;
  return (float) (v * s);
}

//------------------------------------------------------
// sqrt(x^2 + y^2), without overflow or underflow.
//------------------------------------------------------
static inline double fx_hypot(double x, double y) {
  double a = fabs(x), b = fabs(y);
  if (b > a) { double t = a; a = b; b = t; }
  if (a < 1e150 && b > 1e-140) return sqrt(a * a + b * b);
  if (a == 0) return 0;
  b /= a;
  return a * sqrt(1 + b * b);
}

#endif

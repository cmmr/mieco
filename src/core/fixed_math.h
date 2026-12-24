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
 * fx_exp() and fx_powf() are ports of exp() (math/exp.c, math/exp_data.c)
 * and powf() (math/powf.c, math/powf_log2_data.c, math/exp2f_data.c) from
 * Arm's Optimized Routines v24.01, the code that glibc's (2.28 on) and
 * musl's come from: fx_powf() is glibc's powf() but for the few arguments
 * that a fused multiply-add rounds otherwise. They are restricted to
 * round-to-nearest, without errno; fx_powf() to positive arguments. The
 * errors are below 0.52 and 0.82 ulp. Arm's code is distributed under MIT
 * OR Apache-2.0 WITH LLVM-exception, taken here under the former:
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
 * own: all but fx_hypot() are series, after reducing the argument. The errors
 * are about 1 ulp at most (fx_atan2()'s, 3); fx_log2()'s is 0.5, the correct
 * rounding.
 */

#ifndef MIECO_FIXED_MATH_H
#define MIECO_FIXED_MATH_H

#include "mieco_core.h"

extern const uint64_t FX_EXP_TAB[256];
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

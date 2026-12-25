// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Long sums in doubles: compensated, and so the same on every platform and
// at least as accurate as the extended precision (x86's 80 bits) that R
// adds in where the machine has it. The core has no `long double`: it is
// 80 bits on x86, 128 on Arm Linux and 64 on Arm Macs, and each gives other
// last bits (plans/core_doubles.md).
//
//   mi_sum_t s = { 0, 0 };
//   for (int i = 0; i < n; i++) mi_sum_add(&s, x[i]);
//   total = mi_sum_get(s);  mean = mi_sum_div(s, n);
//
// Neumaier's variant of Kahan's summation (A. Neumaier, 1974,
// "Rundungsfehleranalyse einiger Verfahren zur Summation endlicher Summen",
// ZAMM 54:39-51): what each addition loses to rounding is added up beside
// the sum, and added to it at the end. Neumaier finds that loss by
// comparing the two terms; Knuth's formula for it (The Art of Computer
// Programming, volume 2, section 4.2.2, theorem B) gives the same number,
// which is exact either way, without a branch. The sum's error is then at
// most about a unit of rounding of the sum itself, plus n^2 2^-106 of the
// sum of the terms' sizes. Written from those definitions; no code ported.
//
// A product added is rounded first: mi_sum_add(&s, x[i] * y[i]) loses half
// a unit of each term, as R's BLAS does, but not n times that.
//
// A sum that overflows, or that meets an infinity or a NaN, is what plain
// addition gives.
//
// Short sums (over a design's coefficients, a group's two means) are plain
// doubles: there is nothing for the compensation to win.
//
// This needs each operation rounded once, to a double, and none reordered:
// no -ffast-math, and no fused multiply-adds (mieco_core.h).
// test_core.c's test_sums() fails where a compiler took the liberty.
//
// Included by mieco_core.h.

#ifndef MIECO_SUM_H
#define MIECO_SUM_H

// Where the processor computes in wider registers (32-bit x86 without SSE2),
// a sum passes through memory, which rounds it to a double.
#if defined(FLT_EVAL_METHOD) && (FLT_EVAL_METHOD < 0 || FLT_EVAL_METHOD == 2)
typedef volatile double mi_rounded_t;
#else
typedef double mi_rounded_t;
#endif

typedef struct {
  double s;  // The sum, as plain addition gives it.
  double c;  // What it lost.
} mi_sum_t;

static inline void mi_sum_add (mi_sum_t *a, double x) {
  mi_rounded_t t = a->s + x;
  mi_rounded_t z = t - a->s;
  mi_rounded_t y = t - z;
  a->c += (a->s - y) + (x - z);
  a->s  = t;
}

static inline double mi_sum_get (mi_sum_t a) {
  return mi_isfinite(a.c) ? a.s + a.c : a.s;
}

// The sum over n: once rounded, so that the mean of equal values is that
// value. (Rounding the sum and then the quotient would miss it at times:
// 49 times 1/49 isn't 1.)
static inline double mi_sum_div (mi_sum_t a, double n) {
  mi_rounded_t s = mi_sum_get(a), q = s / n;
  // (Beyond these, the product below could overflow or lose bits.)
  if (!(fabs(s) < 1e290 && fabs(s) > 1e-270 && fabs(q) < 1e290 && fabs(q) > 1e-270 && n < 1e15 && n > 1e-15)) return q;
  // q n = p + e exactly: Veltkamp's split of each into two halves (Dekker,
  // 1971, Numerische Mathematik 18:224-242).
  mi_rounded_t p = q * n;
  mi_rounded_t t = 134217729.0 * q, qh = t - (t - q), ql = q - qh;
  mi_rounded_t u = 134217729.0 * n, nh = u - (u - n), nl = n - nh;
  mi_rounded_t e = ((qh * nh - p) + qh * nl + ql * nh) + ql * nl;
  mi_rounded_t r = q + (((a.s - p) - e) + a.c) / n;
  return r;
}

// n sums from mi_alloc(), each 0.
static inline mi_sum_t *mi_alloc_sums (size_t n) {
  mi_sum_t *s = (mi_sum_t *) mi_alloc(n + 1, sizeof(mi_sum_t));
  for (size_t i = 0; i < n; i++) s[i] = (mi_sum_t) { 0, 0 };
  return s;
}

// The sum of x's products with y.
static inline double mi_dot (const double *x, const double *y, size_t n) {
  mi_sum_t s = { 0, 0 };
  for (size_t i = 0; i < n; i++) mi_sum_add(&s, x[i] * y[i]);
  return mi_sum_get(s);
}

#endif

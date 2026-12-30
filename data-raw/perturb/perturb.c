// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * C's maths library with its last bits moved, for finding results that hang on
 * them (plans/perturbation.md). Written from nothing but C's and GNU ld's manuals.
 *
 * A shared library of its own. mieco linked with `-Wl,--wrap=exp,...` (perturb.syms
 * has the names; build.sh and CMake's MIECO_PERTURB do it) calls __wrap_exp(), here,
 * in place of exp(). In mode 0 that is exp(). In the others:
 *
 *   1 - 4  the last bit up in a quarter of the calls, down in another, by a hash
 *          of the function, its arguments and the mode
 *   5, 6   up in every call; down in every call
 *   7      the other neighbour of the true value, where that is more than 0.375
 *          units of the last place from the double nearest to it, and no change
 *          elsewhere: what a good library may give, whose errors are below 0.625.
 *          What moves here will most likely be seen between real platforms.
 *   8      no function moved, but qsort() leaves ties in the opposite order: C says
 *          nothing of their order, and the C libraries differ
 *   9      no last bit moved, but a function of a missing value gives a NaN that is not
 *          NA, as R 3.6 on Windows does: sqrt() too, which its GCC 4.9 leaves to the
 *          library for a NaN (later ones don't, so build.sh has -fno-builtin-sqrt)
 *
 * What every library gets right never moves: a true value that is a double or is
 * within 1/16 of a unit of one (exp(0), log(1), pow(x, 1), log10(1000), exp(1e-20)),
 * 0, Inf, NaN, and a sine beyond 1. The true value is that of the long double
 * function, so this is for x86-64, whose long double has 11 more bits.
 *
 * The mode is the environment variable MIECO_PERTURB when the library is loaded, and
 * perturb_mode()'s from then on, for any thread. For finding the one call that
 * matters (`where.r`): perturb_range() has only the calls from number `lo` up to `hi`
 * moved, which needs one thread, and perturb_count(), perturb_at() say how many there
 * were and from where the last one moved came.
 *
 * perturb_x87() has nothing to do with the above: it sets the x87's precision to that
 * of a double (1) or a long double (0), for mieco built with -mfpmath=387. Its sums are
 * then SSE's, and differ in one thing: of NA + NaN, SSE gives the first, the x87 the
 * one with the larger payload, R's NA.
 */

#define _GNU_SOURCE
#include <execinfo.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int      mode   = 0;
static int      ranged = 0;
static uint64_t lo = 0, hi = 0, calls = 0;
static void    *stack[24];
static int      depth  = 0;
static char     moved[128];

__attribute__((constructor)) static void start (void) {
  const char *m = getenv("MIECO_PERTURB");
  if (m) mode = atoi(m);
}

// Each with pointers, as R's .C() has them.
__attribute__((visibility("default"))) void perturb_mode  (int *m) { mode = *m; ranged = 0; }
__attribute__((visibility("default"))) void perturb_range (double *from, double *to) {
  lo = (uint64_t) *from; hi = (uint64_t) *to; calls = 0; depth = 0; moved[0] = 0; ranged = 1;
}
__attribute__((visibility("default"))) void perturb_count (double *n) { *n = (double) calls; }
__attribute__((visibility("default"))) void perturb_at    (double *address, int *n, char **what) {
  for (int i = 0; i < *n; i++) address[i] = i < depth ? (double) (uintptr_t) stack[i] : 0;
  memcpy(what[0], moved, sizeof moved);
}
__attribute__((visibility("default"))) void perturb_x87   (int *on) {
#if defined(__x86_64__) || defined(__i386__)
  unsigned short cw;
  __asm__ __volatile__ ("fnstcw %0" : "=m" (cw));
  cw = (unsigned short) ((cw & ~0x0300) | (*on ? 0x0200 : 0x0300));
  __asm__ __volatile__ ("fldcw %0" : : "m" (cw));
#else
  (void) on;
#endif
}


static uint64_t bits (double x) { uint64_t u; memcpy(&u, &x, 8); return u; }

static uint64_t mix (uint64_t z) {   // splitmix64's last step.
  z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
  return z ^ (z >> 31);
}

// `r`, the library's value of function `id` at x (and y), whose true value is `t`;
// none is beyond `top` (1 for a sine).
static double nudge (const char *name, double r, long double t, int id, double x, double y, double top) {
  int m = mode;
  if (m == 0 || m > 7 || !isfinite(r) || !isfinite((double) t) || fabs(r) < DBL_MIN) return r;
  if (ranged) {
    uint64_t at = calls++;
    if (at < lo || at >= hi) return r;
  }
  double      size = fabs(r);
  double      ulp  = nextafter(size, HUGE_VAL) - size;
  long double off  = (t - (long double) r) / (long double) ulp;   // The true value from here.
  if (fabsl(off) < 0.0625L) return r;
  int up = 0;
  if      (m == 5) up =  1;
  else if (m == 6) up = -1;
  else if (m == 7) up = off > 0.375L ? 1 : off < -0.375L ? -1 : 0;
  else {
    uint64_t h = mix(mix(mix(bits(x) + (uint64_t) m * UINT64_C(0x9e3779b97f4a7c15)) ^ bits(y)) + (uint64_t) id);
    up = (h >> 62) == 0 ? 1 : (h >> 62) == 1 ? -1 : 0;
  }
  if (!up) return r;
  double v = nextafter(r, up > 0 ? HUGE_VAL : -HUGE_VAL);
  if (fabs(v) > top) return r;
  if (ranged) {
    depth = backtrace(stack, 24);
    snprintf(moved, sizeof moved, "%s(%.17g, %.17g) = %.17g", name, x, y, r);
  }
  return v;
}

// Mode 9's: r, or a plain NaN where that is one of a missing argument.
static double plain (double r, double x, double y) {
  return mode == 9 && isnan(r) && (isnan(x) || isnan(y)) ? (double) NAN : r;
}

#define EXPORT __attribute__((visibility("default")))
#define ONE(fn, id, top) \
  EXPORT double __wrap_##fn (double x) { \
    double r = fn(x); \
    return mode ? nudge(#fn, plain(r, x, 0), fn##l((long double) x), id, x, 0, top) : r; \
  }
#define TWO(fn, id, top) \
  EXPORT double __wrap_##fn (double x, double y) { \
    double r = fn(x, y); \
    return mode ? nudge(#fn, plain(r, x, y), fn##l((long double) x, (long double) y), id, x, y, top) : r; \
  }

EXPORT double __wrap_exp (double x) {   // (Not beyond 1 below 0, nor below 1 above.)
  double r = exp(x);
  if (!mode) return r;
  double v = nudge("exp", plain(r, x, 0), expl((long double) x), 1, x, 0, HUGE_VAL);
  return (x < 0 && v > 1) || (x > 0 && v < 1) ? r : v;
}
EXPORT double __wrap_sqrt (double x) { return plain(sqrt(x), x, 0); }
ONE(exp2,   2,  HUGE_VAL)
ONE(expm1,  3,  HUGE_VAL)
ONE(log,    4,  HUGE_VAL)
ONE(log2,   5,  HUGE_VAL)
ONE(log10,  6,  HUGE_VAL)
ONE(log1p,  7,  HUGE_VAL)
ONE(sin,    8,  1)
ONE(cos,    9,  1)
ONE(tan,    10, HUGE_VAL)
ONE(asin,   11, M_PI_2)
ONE(acos,   12, M_PI)
ONE(atan,   13, M_PI_2)
ONE(sinh,   14, HUGE_VAL)
ONE(cosh,   15, HUGE_VAL)
ONE(tanh,   16, 1)
ONE(asinh,  17, HUGE_VAL)
ONE(acosh,  18, HUGE_VAL)
ONE(atanh,  19, HUGE_VAL)
ONE(cbrt,   20, HUGE_VAL)
ONE(lgamma, 21, HUGE_VAL)
ONE(tgamma, 22, HUGE_VAL)
ONE(erf,    23, 1)
ONE(erfc,   24, 2)
TWO(pow,    25, HUGE_VAL)
TWO(hypot,  26, HUGE_VAL)
TWO(atan2,  27, M_PI)

// (GCC makes one call of a sine and a cosine of the same angle.)
EXPORT void __wrap_sincos (double x, double *s, double *c) {
  *s = __wrap_sin(x);
  *c = __wrap_cos(x);
}


// Sorted by merging, which keeps ties in order, from the elements turned round.
static void merge_sort (char *a, char *b, size_t n, size_t size, int (*cmp) (const void *, const void *)) {
  if (n < 2) return;
  size_t h = n / 2, i = 0, j = h, k = 0;
  merge_sort(a, b, h, size, cmp);
  merge_sort(a + h * size, b, n - h, size, cmp);
  while (i < h && j < n) {
    size_t at = cmp(a + j * size, a + i * size) < 0 ? j++ : i++;
    memcpy(b + k++ * size, a + at * size, size);
  }
  while (i < h) memcpy(b + k++ * size, a + i++ * size, size);
  while (j < n) memcpy(b + k++ * size, a + j++ * size, size);
  memcpy(a, b, n * size);
}

EXPORT void __wrap_qsort (void *base, size_t n, size_t size, int (*cmp) (const void *, const void *)) {
  char *a = base, *b = mode == 8 && n > 1 ? malloc(n * size) : NULL;
  if (!b) { qsort(base, n, size, cmp); return; }
  for (size_t i = 0; i < n; i++) memcpy(b + i * size, a + (n - 1 - i) * size, size);
  memcpy(a, b, n * size);
  merge_sort(a, b, n, size, cmp);
  free(b);
}

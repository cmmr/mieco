// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Evaluates an elementary function of one of three libraries over a file of arguments
// (inputs.py): `eval <set> <fn> <in> <out>`, or, with a number of repeats in place of
// <out>, prints the nanoseconds of a call. Sets: sys, the C library's; fx, those of
// src/core/fixed_math.h; cm, CORE-MATH's as port.sh makes them; cr, its own files (without CM_ONLY). plans/core_math.md.

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "fixed_math.h"

typedef double (*one_t) (double);
typedef double (*two_t) (double, double);

#define ONES(X) X(exp) X(expm1) X(exp2) X(log) X(log1p) X(log2) X(log10) X(sin) X(cos) X(tan) X(asin) X(acos) X(atan) \
  X(sinh) X(cosh) X(tanh) X(asinh) X(acosh) X(atanh) X(cbrt) X(lgamma) X(tgamma) X(erf) X(erfc)
#define TWOS(X) X(pow) X(atan2) X(hypot)

#define PORTED1(X) X(exp) X(expm1) X(exp2) X(log) X(log1p) X(log2) X(log10) X(sin) X(cos) X(tan) X(asin) X(atan) X(sinh) X(cosh) X(tanh) X(asinh) X(atanh) X(cbrt) X(lgamma)

#ifdef FX_ONLY   // (The C library's and fixed_math.h's alone.)
#  define CR(f) f
#  define SET "sys"
#elif defined(CM_ONLY)
#  undef ONES
#  define ONES PORTED1
#  define CR(f) cm_##f
#  define SET "cm"
#else
#  define CR(f) cr_##f
#  define SET "cr"
#endif

#define DECLARE1(f) double CR(f) (double);
#define DECLARE2(f) double CR(f) (double, double);
#ifndef FX_ONLY
ONES(DECLARE1) TWOS(DECLARE2)
#endif

static double w_exp    (double x) { return fx_exp(x); }
static double w_qlog   (double x) { return fx_qlog(x); }
static double w_sin    (double x) { double s, c; fx_sincos_turn(x, &s, &c); return s; }
static double w_cos    (double x) { double s, c; fx_sincos_turn(x, &s, &c); return c; }
static double w_powf   (double x, double y) { return fx_powf((float) x, (float) y); }
static double w_hypot  (double x, double y) { return fx_hypot(x, y); }
static double s_powf   (double x, double y) { return powf((float) x, (float) y); }

typedef struct { const char *set, *name; one_t one; two_t two; } entry_t;
#define ROW1(f) { "sys", #f, f, NULL }, { SET, #f, CR(f), NULL },
#define ROW2(f) { "sys", #f, NULL, f }, { SET, #f, NULL, CR(f) },
static const entry_t ALL[] = {
  ONES(ROW1) TWOS(ROW2)
  { "fx", "exp", w_exp, NULL }, { "fx", "log", fx_log, NULL }, { "fx", "qlog", w_qlog, NULL }, { "fx", "log2", fx_log2, NULL },
  { "fx", "sin_turn", w_sin, NULL }, { "fx", "cos_turn", w_cos, NULL },
  { "fx", "powf", NULL, w_powf }, { "fx", "hypot", NULL, w_hypot }, { "fx", "atan2", NULL, fx_atan2 }, { "sys", "powf", NULL, s_powf },
};

static double now (void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

int main (int argc, char **argv) {
  if (argc < 5) return 2;
  const entry_t *e = NULL;
  for (size_t i = 0; i < sizeof ALL / sizeof *ALL; i++) if (!strcmp(ALL[i].set, argv[1]) && !strcmp(ALL[i].name, argv[2])) e = ALL + i;
  if (!e) return 3;
  FILE *f = fopen(argv[3], "rb");
  if (!f) return 4;
  size_t  most = 1 << 21, n;
  double *x = malloc(most * sizeof(double)), *y = malloc(most * sizeof(double));
  n = fread(x, sizeof(double), most, f);
  fclose(f);
  if (e->two) n /= 2;
  int reps = atoi(argv[4]);
  if (reps > 0) {   // The best of `reps` runs.
    double best = 1e9, sum = 0;
    for (int r = 0; r < reps; r++) {
      double t = now();
      if (e->one) for (size_t i = 0; i < n; i++) sum += e->one(x[i]);
      else        for (size_t i = 0; i < n; i++) sum += e->two(x[2 * i], x[2 * i + 1]);
      t = now() - t;
      if (t < best) best = t;
    }
    printf("%.2f\n", 1e9 * best / n);
    return sum == 0.12345;
  }
  if (e->one) for (size_t i = 0; i < n; i++) y[i] = e->one(x[i]);
  else        for (size_t i = 0; i < n; i++) y[i] = e->two(x[2 * i], x[2 * i + 1]);
  for (size_t i = 0; i < n; i++) if (isnan(y[i])) y[i] = NAN;   // (Its sign says nothing.)
  f = fopen(argv[4], "wb");
  if (!f) return 5;
  fwrite(y, sizeof(double), n, f);
  return fclose(f);
}

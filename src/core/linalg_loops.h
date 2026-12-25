// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The loops of the reference BLAS (level 1) that linalg*.c are built on:
// sums in index order, in doubles. la_nrm2() is a port of the reference
// BLAS's dnrm2 as of LAPACK 3.10 to 3.12 (dnrm2.f90, by Edward Anderson,
// after Blue 1978, ACM TOMS 4:15-23 and Anderson 2017, ACM TOMS 44:12;
// under LAPACK's modified BSD license, in linalg_solve.c's header).

#ifndef MIECO_LINALG_LOOPS_H
#define MIECO_LINALG_LOOPS_H

#include "linalg.h"

static inline double la_dot (int n, const double *x, const double *y) {
  double s = 0;
  for (int i = 0; i < n; i++) s += x[i] * y[i];
  return s;
}

// y += a x
static inline void la_axpy (int n, double a, const double *x, double *y) {
  for (int i = 0; i < n; i++) y[i] += a * x[i];
}

static inline void la_scal (int n, double a, double *x) {
  for (int i = 0; i < n; i++) x[i] *= a;
}

static inline void la_swap (int n, double *x, double *y) {
  for (int i = 0; i < n; i++) { double t = x[i]; x[i] = y[i]; y[i] = t; }
}

// The first element of the largest magnitude.
static inline int la_imax (int n, const double *x) {
  int k = 0;
  for (int i = 1; i < n; i++) if (fabs(x[i]) > fabs(x[k])) k = i;
  return k;
}

// The Euclidean norm. Values too large or too small to square are summed
// apart, scaled.
#define LA_TSML 1.4916681462400413e-154   // 2^-511
#define LA_TBIG 1.997919072202235e+146    // 2^486
#define LA_SSML 4.49891379454319638e+161  // 2^537
#define LA_SBIG 1.11137937474253874e-162  // 2^-538

static inline double la_nrm2 (int n, const double *x) {
  double small = 0, mid = 0, big = 0;
  int    not_big = 1;
  for (int i = 0; i < n; i++) {
    double a = fabs(x[i]);
    if      (a > LA_TBIG) { big += (a * LA_SBIG) * (a * LA_SBIG); not_big = 0; }
    else if (a < LA_TSML) { if (not_big) small += (a * LA_SSML) * (a * LA_SSML); }
    else                    mid += a * a;
  }
  if (big > 0) {
    if (mid > 0 || mi_isnan(mid)) big += (mid * LA_SBIG) * LA_SBIG;
    return 1 / LA_SBIG * sqrt(big);
  }
  if (small > 0) {
    if (mid > 0 || mi_isnan(mid)) {
      mid   = sqrt(mid);
      small = sqrt(small) / LA_SSML;
      double hi = small > mid ? small : mid, lo = small > mid ? mid : small;
      return sqrt(hi * hi * (1 + (lo / hi) * (lo / hi)));
    }
    return 1 / LA_SSML * sqrt(small);
  }
  return sqrt(mid);
}

static inline int la_finite (const double *x, size_t n) {
  for (size_t i = 0; i < n; i++) if (!mi_isfinite(x[i])) return 0;
  return 1;
}

#endif

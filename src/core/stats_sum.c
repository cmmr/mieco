// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Sums, means, variances and Pearson's correlations: what R's sum(), mean(),
// var(), sd(), cov(), cor(), weighted.mean(), scale(), cumsum(), colSums(),
// rowSums(), colMeans() and rowMeans() define, in compensated sums of
// doubles (sum.h), so the same bits on every platform. R adds in long
// doubles where the machine has them, so its last bit may differ.
//
// Written from the definitions and from R's help pages (scale()'s root of
// the sum of squares over n - 1; weights of 0 left out, ?weighted.mean); no
// code was ported.
//
// R's mean() makes a second pass over the values, which adds back what the
// first sum lost. Here the sum has not lost it: mi_sum_div() rounds the
// exact mean once.

#include "stats.h"

// The sum of x's n values, `by` apart. `skip`: without the missing ones.
static mi_sum_t add_up (const double *x, size_t n, size_t by, int skip) {
  mi_sum_t s = { 0, 0 };
  if (!skip) for (size_t i = 0; i < n; i++) mi_sum_add(&s, x[i * by]);
  else       for (size_t i = 0; i < n; i++) if (!mi_isnan(x[i * by])) mi_sum_add(&s, x[i * by]);
  return s;
}

// How many of x's values are numbers.
static size_t count_values (const double *x, size_t n, size_t by) {
  size_t k = 0;
  for (size_t i = 0; i < n; i++) k += (size_t) !mi_isnan(x[i * by]);
  return k;
}

static double mean_of (const double *x, size_t n) {
  return mi_sum_div(add_up(x, n, 1, 0), (double) n);
}

// The sum of (x - mx) (y - my).
static mi_sum_t cross (const double *x, double mx, const double *y, double my, size_t n, int skip) {
  mi_sum_t s = { 0, 0 };
  for (size_t i = 0; i < n; i++) {
    if (skip && mi_isnan(x[i])) continue;
    mi_sum_add(&s, (x[i] - mx) * (y[i] - my));
  }
  return s;
}

// Pearson's r from the sums of squares and products of n pairs. (The root of
// the product, not the product of the roots, so that a column's r with
// itself is 1; two pairs are on a line whatever the rounding.)
static double r_of (double sxy, double sxx, double syy, size_t n) {
  if (sxx == 0 || syy == 0) return MI_NA_REAL;
  if (n == 2 && !mi_isnan(sxy)) return sxy < 0 ? -1 : 1;
  double p = sxx * syy;
  double r = sxy / (p > 1e-290 && p < 1e290 ? sqrt(p) : sqrt(sxx) * sqrt(syy));
  return r > 1 ? 1 : (r < -1 ? -1 : r);
}


// A result r of x's values: where it is a NaN, NA if x has one, wherever.
// (Which of two an addition would keep differs by processor.)
static double or_missing (double r, const double *x, size_t n, size_t by) {
  if (!mi_isnan(r)) return r;
  for (size_t i = 0; i < n; i++) if (mi_is_na(x[i * by])) return MI_NA_REAL;
  return mi_is_na(r) ? r : NAN;
}

// The same for var(), cov() and cor(), which give NA whatever is missing.
static double or_na (double r, const double *x, const double *y, size_t n) {
  if (!mi_isnan(r)) return r;
  for (size_t i = 0; i < n; i++) if (mi_isnan(x[i]) || mi_isnan(y[i])) return MI_NA_REAL;
  return r;
}


double mi_sum (const double *x, size_t n, int na_rm) {
  return or_missing(mi_sum_get(add_up(x, n, 1, na_rm)), x, na_rm ? 0 : n, 1);
}

// The mean (or sum) of n values `by` apart.
static double total (const double *x, size_t n, size_t by, int mean, int na_rm) {
  mi_sum_t s = add_up(x, n, by, na_rm);
  double   r = mean ? mi_sum_div(s, (double) (na_rm ? count_values(x, n, by) : n)) : mi_sum_get(s);
  return or_missing(r, x, na_rm ? 0 : n, by);
}

double mi_mean (const double *x, size_t n, int na_rm) {
  return total(x, n, 1, 1, na_rm);
}

double mi_var (const double *x, size_t n, int na_rm) {
  size_t k = na_rm ? count_values(x, n, 1) : n;
  if (k < 2) return MI_NA_REAL;
  double m = mi_sum_div(add_up(x, n, 1, na_rm), (double) k);
  return or_na(mi_sum_div(cross(x, m, x, m, n, na_rm), (double) k - 1), x, x, na_rm ? 0 : n);
}

double mi_sd (const double *x, size_t n, int na_rm) {
  double v = mi_var(x, n, na_rm);
  return mi_isnan(v) ? v : sqrt(v);
}

// The sums of x * w and of w, leaving out weights of 0, and (na_rm) missing x.
double mi_weighted_mean (const double *x, const double *w, size_t n, int na_rm) {
  mi_sum_t s = { 0, 0 }, t = { 0, 0 };
  for (size_t i = 0; i < n; i++) {
    if (na_rm && mi_isnan(x[i])) continue;
    mi_sum_add(&t, w[i]);
    if (w[i] != 0) mi_sum_add(&s, x[i] * w[i]);
  }
  double r = or_missing(mi_sum_get(s) / mi_sum_get(t), w, n, 1);
  return na_rm ? r : or_missing(r, x, n, 1);
}

double mi_cov (const double *x, const double *y, size_t n) {
  if (n < 2) return MI_NA_REAL;
  return or_na(mi_sum_div(cross(x, mean_of(x, n), y, mean_of(y, n), n, 0), (double) n - 1), x, y, n);
}

double mi_cor (const double *x, const double *y, size_t n) {
  if (n < 2) return MI_NA_REAL;
  double mx = mean_of(x, n), my = mean_of(y, n);
  double r  = r_of(mi_sum_get(cross(x, mx, y, my, n, 0)), mi_sum_get(cross(x, mx, x, mx, n, 0)),
                   mi_sum_get(cross(y, my, y, my, n, 0)), n);
  return or_na(r, x, y, n);
}

void mi_cumsum (const double *x, size_t n, double *out) {
  // (From a missing value on, that value; from an NA on, NA.)
  mi_sum_t s = { 0, 0 };
  size_t   k = 0;
  for (; k < n && !mi_isnan(x[k]); k++) {
    mi_sum_add(&s, x[k]);
    out[k] = mi_sum_get(s);
  }
  double na = k < n ? x[k] : 0;
  for (; k < n; k++) out[k] = na = mi_plus(na, x[k]);
}

void mi_col_sums (const double *x, size_t n, size_t p, int mean, int na_rm, double *out) {
  for (size_t j = 0; j < p; j++) out[j] = total(x + j * n, n, 1, mean, na_rm);
}

void mi_row_sums (const double *x, size_t n, size_t p, int mean, int na_rm, double *out) {
  for (size_t i = 0; i < n; i++) out[i] = total(x + i, p, n, mean, na_rm);
}


void mi_cov_matrix (const double *x, size_t n, size_t p, double *out, double *work) {
  for (size_t j = 0; j < p && n >= 2; j++) work[j] = mean_of(x + j * n, n);
  for (size_t j = 0; j < p; j++)
    for (size_t i = 0; i <= j; i++) {
      const double *a = x + i * n, *b = x + j * n;
      out[i + j * p] = out[j + i * p] = n < 2 ? MI_NA_REAL :
        or_na(mi_sum_div(cross(a, work[i], b, work[j], n, 0), (double) n - 1), a, b, n);
    }
}

// (A column's correlation with itself is 1, whatever it holds, as in R.)
void mi_cor_matrix (const double *x, size_t n, size_t p, double *out, double *work) {
  double *ss = work + p;
  for (size_t j = 0; j < p && n >= 2; j++) {
    work[j] = mean_of(x + j * n, n);
    ss[j]   = mi_sum_get(cross(x + j * n, work[j], x + j * n, work[j], n, 0));
  }
  for (size_t j = 0; j < p; j++) {
    for (size_t i = 0; i < j; i++) {
      const double *a = x + i * n, *b = x + j * n;
      out[i + j * p] = out[j + i * p] = n < 2 ? MI_NA_REAL :
        or_na(r_of(mi_sum_get(cross(a, work[i], b, work[j], n, 0)), ss[i], ss[j], n), a, b, n);
    }
    out[j + j * p] = n < 2 ? MI_NA_REAL : 1;
  }
}

static double pair_cor (const double *x, const double *y, size_t n) {
  mi_sum_t mx = { 0, 0 }, my = { 0, 0 }, sxx = { 0, 0 }, syy = { 0, 0 }, sxy = { 0, 0 };
  size_t   k  = 0;
  for (size_t i = 0; i < n; i++) {
    if (mi_isnan(x[i]) || mi_isnan(y[i])) continue;
    mi_sum_add(&mx, x[i]);
    mi_sum_add(&my, y[i]);
    k++;
  }
  if (k < 2) return MI_NA_REAL;
  double mean_x = mi_sum_div(mx, (double) k), mean_y = mi_sum_div(my, (double) k);
  for (size_t i = 0; i < n; i++) {
    if (mi_isnan(x[i]) || mi_isnan(y[i])) continue;
    double a = x[i] - mean_x, b = y[i] - mean_y;
    mi_sum_add(&sxx, a * a);
    mi_sum_add(&syy, b * b);
    mi_sum_add(&sxy, a * b);
  }
  return r_of(mi_sum_get(sxy), mi_sum_get(sxx), mi_sum_get(syy), k);
}

void mi_cor_pairwise (const double *x, size_t n, size_t p, double *out) {
  for (size_t j = 0; j < p; j++)
    for (size_t i = 0; i <= j; i++)
      out[i + j * p] = out[j + i * p] = pair_cor(x + i * n, x + j * n, n);
}


void mi_scale (const double *x, size_t n, size_t p, int center, int scale,
               double *out, double *centers, double *scales) {
  for (size_t j = 0; j < p; j++) {
    const double *a = x + j * n;
    double       *b = out + j * n;
    if (center) centers[j] = mi_mean(a, n, 1);
    for (size_t i = 0; i < n; i++) b[i] = center ? a[i] - centers[j] : a[i];
    if (!scale) continue;
    // The root of the sum of squares over k - 1 (at least 1).
    mi_sum_t s = { 0, 0 };
    size_t   k = 0;
    for (size_t i = 0; i < n; i++) if (!mi_isnan(b[i])) { mi_sum_add(&s, b[i] * b[i]); k++; }
    scales[j] = sqrt(mi_sum_div(s, k > 2 ? (double) (k - 1) : 1));
    for (size_t i = 0; i < n; i++) b[i] /= scales[j];
  }
}

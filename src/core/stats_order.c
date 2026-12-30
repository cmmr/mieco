// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What depends on the order of the values, with R's results: median(),
// quantile() (type 7), mad(), mean(trim = ), bw.nrd0(), rank(), order(),
// tabulate(), rowsum() and findInterval().
//
// Written from their definitions; no code was ported, and R's source was
// not read:
//   quantile() type 7: Hyndman & Fan (1996, "Sample quantiles in
//     statistical packages", The American Statistician 50:361-365): the
//     value at 1 + (n - 1) p among the sorted ones, interpolated linearly
//     as (1 - h) a + h b. That form, and no tolerance for a position just
//     off a whole number, are what gave the bits of R 3.6.3, 4.3.3 and
//     4.5.2.
//   mad(): 1.4826 times the median distance from the median (?mad).
//   bw.nrd0(): Silverman's (1986, "Density Estimation", page 48, eqn 3.31)
//     rule of thumb, 0.9 min(sd, IQR / 1.34) n^(-1/5), and where that is 0,
//     what ?bw.nrd0 says stands in.
//   The rest: R's help pages.
// The orders are a merge sort, which keeps ties in place.

#include "stats.h"
#include "select.h"
#include "dist_dd.h"
#include "fixed_math.h"


// x's values without the missing ones, into work; their number, or -1 if
// some are missing and may not be left out.
static int take_values (const double *x, int n, int na_rm, double *work) {
  int k = 0;
  for (int i = 0; i < n; i++) {
    if (!mi_isnan(x[i])) work[k++] = x[i];
    else if (!na_rm) return -1;
  }
  return k;
}

// The median of x's n values, which are moved about.
static double median_of (double *x, int n) {
  int half = (n + 1) / 2;
  select_kth(x, n, half - 1);
  double a = x[half - 1];
  if (n % 2 == 1) return a;
  double pair[2] = { a, x[half] };
  for (int i = half + 1; i < n; i++) if (x[i] < pair[1]) pair[1] = x[i];
  return mi_mean(pair, 2, 0);
}

double mi_median (const double *x, int n, int na_rm, double *work) {
  int k = take_values(x, n, na_rm, work);
  if (k < 1) return MI_NA_REAL;
  return median_of(work, k);
}

double mi_mad (const double *x, int n, double *work) {
  double m = mi_median(x, n, 0, work);
  if (mi_isnan(m)) return MI_NA_REAL;
  for (int i = 0; i < n; i++) work[i] = fabs(x[i] - m);
  return 1.4826 * mi_median(work, n, 0, work);
}

// The values left are added in increasing order (R's are in the order that
// a partial sort leaves, so its last bit can differ).
double mi_mean_trim (const double *x, int n, double trim, double *work) {
  if (!(trim > 0)) return mi_mean(x, (size_t) (n > 0 ? n : 0), 0);
  int k = take_values(x, n, 0, work);
  if (k < 0) return MI_NA_REAL;
  if (k == 0) return trim >= 0.5 ? MI_NA_REAL : NAN;
  if (trim >= 0.5) return median_of(work, k);
  int cut = (int) floor(k * trim);
  sort_values(work, k);
  return mi_mean(work + cut, (size_t) (k - 2 * cut), 0);
}


// The type 7 quantile of n >= 1 sorted values: h of the way from the k-th
// (from 0) to the next.
int mi_quantile_place (int n, double p, double *h) {
  double at = 1 + (double) (n - 1) * p, lo = floor(at);
  *h = at - lo;
  return (int) lo - 1;
}
double mi_quantile_between (double a, double b, double h) {
  return a == b ? a : (1 - h) * a + h * b;
}
double mi_quantile_sorted (const double *x, int n, double p) {
  double h;
  int    k = mi_quantile_place(n, p, &h);
  return h == 0 ? x[k] : mi_quantile_between(x[k], x[k + 1], h);
}

void mi_quantile (const double *x, int n, const double *probs, int np, double *out, double *work) {
  int k = take_values(x, n, 0, work);
  if (k > 0) sort_values(work, k);
  for (int j = 0; j < np; j++)
    out[j] = k > 0 && probs[j] >= 0 && probs[j] <= 1 ? mi_quantile_sorted(work, k, probs[j]) : MI_NA_REAL;
}

double mi_bw_nrd0 (const double *x, int n, double *work) {
  if (n < 2 || take_values(x, n, 0, work) < 0) return NAN;
  sort_values(work, n);
  double sd    = mi_sd(x, (size_t) n, 0);
  double iqr   = (mi_quantile_sorted(work, n, 0.75) - mi_quantile_sorted(work, n, 0.25)) / 1.34;
  double width = iqr < sd ? iqr : sd;
  if (width == 0) width = sd != 0 ? sd : (x[0] != 0 ? fabs(x[0]) : 1);
  // n^(-0.2), rounded once on every platform (C's pow() is not the same):
  // an approximation, less its relative error by its logarithm.
  dd_t   e = dd_mul(dd_log(dd_set(n, 0)), dd_set(-0.2, 0));
  double r = fx_exp(e.h);
  r += r * dd_sub(e, dd_log(dd_set(r, 0))).h;
  return 0.9 * width * r;
}


//======================================================
// order()
//======================================================
static int compare_key (const mi_key_t *k, int i, int j) {
  int c;
  if (k->d) {
    double x = k->d[i], y = k->d[j];
    if (mi_isnan(x) || mi_isnan(y)) return mi_isnan(x) - mi_isnan(y);
    c = (x > y) - (x < y);
  } else {
    const char *x = k->s[i], *y = k->s[j];
    if (!x || !y) return !x - !y;
    c = strcmp(x, y);
  }
  return k->decreasing ? -c : c;
}

static int is_after (const mi_key_t *keys, int n_keys, int i, int j) {
  for (int k = 0; k < n_keys; k++) {
    int c = compare_key(keys + k, i, j);
    if (c) return c > 0;
  }
  return 0;
}

void mi_order (const mi_key_t *keys, int n_keys, int n, int *out, int *work) {
  for (int i = 0; i < n; i++) out[i] = i;
  int *src = out, *dst = work;
  for (size_t w = 1; w < (size_t) n; w *= 2) {
    for (size_t lo = 0; lo < (size_t) n; lo += 2 * w) {
      size_t mid = lo + w < (size_t) n ? lo + w : (size_t) n;
      size_t hi  = lo + 2 * w < (size_t) n ? lo + 2 * w : (size_t) n;
      size_t i = lo, j = mid, k = lo;
      // (Runs already in order are copied without looking further.)
      if (mid < hi && is_after(keys, n_keys, src[mid - 1], src[mid]))
        while (i < mid && j < hi) dst[k++] = is_after(keys, n_keys, src[i], src[j]) ? src[j++] : src[i++];
      while (i < mid) dst[k++] = src[i++];
      while (j < hi)  dst[k++] = src[j++];
    }
    int *t = src; src = dst; dst = t;
  }
  if (src != out) memcpy(out, src, (size_t) n * sizeof(int));
}


void mi_snap (double *x, int n, double within, double *work) {
  int k = take_values(x, n, 1, work), near = 0;
  if (k < 2) return;
  sort_values(work, k);
  if (work[0] < 0) {
    double top = fmax(fabs(work[0]), fabs(work[k - 1]));
    if (mi_isfinite(top) && 1e-13 * top > within) within = 1e-13 * top;
  }
  // (work: each value's stand-in, still in order, and so found by its place.)
#define SAME(a, b) ((b) - (a) <= within || (b) - (a) <= 1e-13 * fabs(b))
  for (int i = 1; i < k && !near; i++) near = work[i] != work[i - 1] && SAME(work[i - 1], work[i]);
  if (!near) return;
  for (int i = 0; i < n; i++) {
    if (mi_isnan(x[i])) continue;
    int lo = 0, hi = k - 1;                // The first value that is not below x[i] ...
    while (lo < hi) { int mid = (lo + hi) / 2; if (work[mid] < x[i]) lo = mid + 1; else hi = mid; }
    while (lo > 0 && SAME(work[lo - 1], work[lo])) lo--;   // ... and the first of its run.
    x[i] = work[lo];
  }
#undef SAME
}


double mi_rank (const double *x, int n, int ties, double *out, int *work) {
  mi_key_t key = { x, NULL, 0 };
  int     *o   = work;
  double   sum = 0;
  mi_order(&key, 1, n, o, work + n);
  for (int i = 0; i < n; ) {
    int j = i + 1;                       // (A NaN equals nothing: a run of its own.)
    while (j < n && x[o[j]] == x[o[i]]) j++;
    for (int k = i; k < j; k++) out[o[k]] = ties == MI_TIES_FIRST ? k + 1 : ((double) i + 1 + j) / 2;
    double t = j - i;
    sum += t * t * t - t;
    i = j;
  }
  return sum;
}


//======================================================
// Counts and sums by group.
//======================================================
void mi_tabulate (const int *x, size_t n, int n_bins, int *out) {
  for (int k = 0; k < n_bins; k++) out[k] = 0;
  for (size_t i = 0; i < n; i++) if (x[i] >= 1 && x[i] <= n_bins) out[x[i] - 1]++;
}

void mi_group_sums (const double *x, size_t n, size_t p, const int *group, int n_groups, double *out) {
  for (size_t k = 0; k < p * (size_t) n_groups; k++) out[k] = 0;
  for (size_t j = 0; j < p; j++) {
    double *s = out + j * (size_t) n_groups;
    for (size_t i = 0; i < n; i++) s[group[i]] += x[i + j * n];
  }
}

int mi_find_interval (double x, const double *breaks, int nb, int left_open, int closed, int inside) {
  if (mi_isnan(x)) return MI_NA_INT;
  int lo = 0, hi = nb;                   // breaks[< lo] are at or below x, breaks[>= hi] above.
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (left_open ? breaks[mid] < x : breaks[mid] <= x) lo = mid + 1;
    else hi = mid;
  }
  if (closed && nb > 1) {                // The outermost interval has both its ends.
    if (!left_open && lo == nb && x == breaks[nb - 1]) lo = nb - 1;
    if (left_open  && lo == 0  && x == breaks[0])      lo = 1;
  }
  if (inside) lo = lo < 1 ? 1 : (lo > nb - 1 ? nb - 1 : lo);
  return lo;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The eigenvalues behind assoc_rmt()'s random-matrix-theory threshold,
// written from the papers of Luo et al. (2006, 2007) and Deng et al.
// (2012); MENAP and iNAP publish no code, and RMThreshold (GPL) was run for
// its outputs only. See plans/network_null_models.md and R/assoc_rmt.r.
//
// For each cutoff t, the matrix of absolute associations |r_ij| with the
// values below t (and the zeros) set to 0 and 1 on the diagonal, over the
// features with at least one value left off the diagonal, and its
// eigenvalues (lz_sym_eigenvalues(), lanczos.c: dense, O(k^3) for k
// features). The unfolding and the tests of the
// spacings are below: rmt_spacings() and rmt_chisq(), ported from mieco's own R
// code (MIT, the owner's), R/assoc_rmt.r, which calls them now.
//
// Threads: one task per cutoff, each writing its own result vector, so
// results are identical for any number of threads.
//
// Luo, F., Yang, Y., Zhong, J., et al. (2007). Constructing gene
//   co-expression networks and predicting functions of unknown genes by
//   random matrix theory. BMC Bioinformatics, 8, 299.
// Fritsch, F. N., & Carlson, R. E. (1980). Monotone piecewise cubic
//   interpolation. SIAM Journal on Numerical Analysis, 17, 238-246.
// Deng, Y., Jiang, Y.-H., Yang, Y., He, Z., Luo, F., & Zhou, J. (2012).
//   Molecular ecological network analyses. BMC Bioinformatics, 13, 113.

#include "assoc_rmt.h"
#include "select.h"
#include "stats.h"

#include <math.h>


static const double *rm_v;      // p(p - 1)/2: |r| of the pairs, packed by column.
static int           rm_p;      // Features.
static const double *rm_t;      // The cutoffs.
static int           rm_nt;     // ... how many.
static const int    *rm_k;      // Features kept at each cutoff.
static double      **rm_out;    // Each cutoff's eigenvalues (k of them).
static char         *rm_work;   // Per-thread workspace ...
static size_t        rm_wlen;   // ... of this many bytes.
static int           rm_failed;


static void *rm_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int p         = rm_p;

  char   *w    = rm_work + (size_t) thread_i * rm_wlen;
  int    *idx  = (int *) w;      w += (size_t) p * sizeof(int);
  double *tmp  = (double *) w;   w += 2 * (size_t) p * sizeof(double);
  double *A    = (double *) w;

  for (int c = thread_i; c < rm_nt; c += n_threads) {

    int k = rm_k[c];
    if (k < 2) continue;
    double t = rm_t[c];

    // The kept features' local indices.
    for (int i = 0; i < p; i++) idx[i] = -1;
    size_t x = 0;
    for (int j = 0; j < p; j++)
      for (int i = j + 1; i < p; i++, x++)
        if (rm_v[x] > 0 && rm_v[x] >= t) idx[i] = idx[j] = 0;
    int kk = 0;
    for (int i = 0; i < p; i++) if (idx[i] == 0) idx[i] = kk++;

    // The thresholded matrix, lower triangle (column-major).
    memset(A, 0, (size_t) k * k * sizeof(double));
    for (int i = 0; i < k; i++) A[(size_t) i * k + i] = 1;
    x = 0;
    for (int j = 0; j < p; j++) {
      for (int i = j + 1; i < p; i++, x++) {
        double v = rm_v[x];
        if (v > 0 && v >= t) A[(size_t) idx[j] * k + idx[i]] = v;
      }
    }

    // A is read (lower triangle) as it is copied into
    // itself, so it can be its own workspace.
    if (lz_sym_eigenvalues(A, k, rm_out[c], A, tmp)) rm_failed = 1; // # nocov
  }

  return NULL;
}


//======================================================
// For each of nt cutoffs t: the features with an edge (a
// pair with |r| >= t and |r| > 0) into k, and the edges into
// e.
//
// v:     |r| of every pair, packed by column as in a
//        dist (p(p - 1)/2 values, none NA).
// p:     features.
//======================================================
void assoc_rmt_count(const double *v, int p, const double *t, int nt, int *k, double *e) {

  // Each feature's largest |r|, which says whether it is
  // kept at a cutoff.
  double *vmax = (double *) mi_alloc((size_t) p, sizeof(double));
  for (int i = 0; i < p; i++) vmax[i] = 0;
  size_t x = 0;
  for (int j = 0; j < p; j++)
    for (int i = j + 1; i < p; i++, x++) {
      if (v[x] > vmax[i]) vmax[i] = v[x];
      if (v[x] > vmax[j]) vmax[j] = v[x];
    }

  for (int c = 0; c < nt; c++) {
    int kc = 0;
    for (int i = 0; i < p; i++) if (vmax[i] > 0 && vmax[i] >= t[c]) kc++;
    double ec = 0;
    size_t len = (size_t) p * (p - 1) / 2;
    for (size_t y = 0; y < len; y++) if (v[y] > 0 && v[y] >= t[c]) ec++;
    k[c] = kc;
    e[c] = ec;
  }
}


//======================================================
// The eigenvalues of the k[c] features' matrix at each
// cutoff (assoc_rmt_count()), decreasing, into out[c] (k[c]
// values; not read for fewer than 2 features).
//======================================================
void assoc_rmt_eigenvalues(
    const double *v, int p, const double *t, int nt, const int *k, int cpus,
    double **out ) {

  int    kmax = 0;
  double work = 0;
  for (int c = 0; c < nt; c++) {
    int kc = k[c];
    if (kc >= 2) {
      if (kc > kmax) kmax = kc;
      work += (double) kc * kc * kc;
    }
  }

  if (kmax >= 2) {
    rm_v  = v;
    rm_p  = p;
    rm_t  = t;
    rm_nt = nt;
    rm_k  = k;
    rm_out = out;
    rm_failed = 0;

    rm_wlen = (size_t) p * sizeof(int) + 2 * (size_t) p * sizeof(double) +
              (size_t) kmax * kmax * sizeof(double);
    rm_wlen = (rm_wlen + 15) / 16 * 16;

    int n_thr = threads_for(cpus, work, 2e6);
    if (n_thr > nt) n_thr = nt;
    rm_work = mi_alloc((size_t) n_thr * rm_wlen, 1);

    run_parallel(rm_worker, n_thr, n_thr > 1 ? 100 : 1);

    if (rm_failed) mi_warning("An eigenvalue did not converge."); // # nocov
  }
}


//======================================================
// The spacings.
//======================================================
double mi_round_even (double x) {
  double f = floor(x), r = x - f;
  return r > 0.5 || (r == 0.5 && fmod(f, 2) != 0) ? f + 1 : f;
}

// The monotone cubic through n points of increasing x (Fritsch & Carlson 1980):
// the slopes at the points are the means of the secants on either side, or 0
// beside a flat one, and shortened together, onto a circle of radius 3 of the
// secant, where they would make the curve turn. Its values at the m increasing
// `at`, all within the points, into `y`.
static void monotone_cubic (const double *x, const double *f, int n, const double *at, int m, double *y, double *work) {
  double *slope = work, *sec = work + n;
  for (int i = 0; i < n - 1; i++) sec[i] = (f[i + 1] - f[i]) / (x[i + 1] - x[i]);
  slope[0] = sec[0];
  slope[n - 1] = sec[n - 2];
  for (int i = 1; i < n - 1; i++) slope[i] = (sec[i - 1] + sec[i]) / 2;
  for (int i = 0; i < n - 1; i++) {
    if (sec[i] == 0) { slope[i] = slope[i + 1] = 0; continue; }
    double a = slope[i] / sec[i], b = slope[i + 1] / sec[i], p = 2 * a + b - 3, q = a + 2 * b - 3;
    if (p > 0 && q > 0 && a * (p + q) < p * p) {
      double t = 3 * sec[i] / sqrt(a * a + b * b);
      slope[i] = t * a;
      slope[i + 1] = t * b;
    }
  }
  for (int k = 0, i = 0; k < m; k++) {
    while (i < n - 2 && at[k] >= x[i + 1]) i++;
    double h = x[i + 1] - x[i], t = (at[k] - x[i]) / h, u = t - 1, h01 = t * t * (3 - 2 * t);
    y[k] = (1 - h01) * f[i] + h * slope[i] * (t * u * u) + h01 * f[i + 1] + h * slope[i + 1] * (t * t * u);
  }
}

int rmt_spacings (const double *ev, int n, int gaussian, double *s, int *n_out) {

  static const double Q[2] = { 0.25, 0.75 };
  size_t  N = (size_t) n + 1;
  double *v = (double *) mi_alloc(N, sizeof(double)), *e = (double *) mi_alloc(N, sizeof(double)), *work = (double *) mi_alloc(2 * N, sizeof(double)), q[2];
  int     k = 0;

  // Outliers: beyond Tukey's fences, 1.5 interquartile ranges from the
  // quartiles.
  memcpy(v, ev, (size_t) n * sizeof(double));
  sort_values(v, n);
  for (int j = 0; j < 2; j++) q[j] = n ? mi_quantile_sorted(v, n, Q[j]) : 0;
  double lo = q[0] - 1.5 * (q[1] - q[0]), hi = q[1] + 1.5 * (q[1] - q[0]);
  for (int i = 0; i < n; i++) if (!(v[i] < lo || v[i] > hi)) v[k++] = v[i];
  *n_out = n - k;
  if (k < 11) return 0;

  if (!gaussian) {
    // Equal eigenvalues at two ranks: one point, at their mean rank.
    int     m = (int) ceil(k / 20.) + 1, p = 0, c = 0, last = 0;
    double *x = (double *) mi_alloc((size_t) k + 1, sizeof(double)), *y = (double *) mi_alloc((size_t) k + 1, sizeof(double)), sum = 0;
    if (m < 4) m = 4;
    if (m > k) m = k;   // # nocov
    for (int i = 0; i < m; i++) {
      int j = (int) mi_round_even(1 + (k - 1) * (double) i / (m - 1));
      if (j == last) continue; // # nocov
      last = j;
      if (!p || v[j - 1] != x[p - 1]) { x[p++] = v[j - 1]; sum = c = 0; }
      sum += j;
      y[p - 1] = sum / ++c;
    }
    if (p < 2) return 0;
    monotone_cubic(x, y, p, v, k, e, work);
  }
  else {
    // The cumulative count of the kernel density.
    double h = mi_bw_nrd0(v, k, work);
    for (int i = 0; i < k; i++) {
      mi_sum_t sum = { 0, 0 };
      for (int j = 0; j < k; j++) mi_sum_add(&sum, mi_pnorm((v[i] - v[j]) / h, 0, 1, 1, 0));
      e[i] = mi_sum_get(sum);
    }
  }

  // (Both curves increase: a step down is rounding's, between two eigenvalues that
  // are the same but for theirs, and would be in no bin of the test.)
  for (int i = 0; i < k - 1; i++) s[i] = e[i + 1] > e[i] ? e[i + 1] - e[i] : 0;
  if (!(mi_sum(s, (size_t) k - 1, 0) > 0)) return 0;
  double mean = mi_mean(s, (size_t) k - 1, 0);
  for (int i = 0; i < k - 1; i++) s[i] /= mean;
  return k - 1;
}

// On K bins equally likely under the distribution.
void rmt_chisq (const double *s, int n, int goe, double out[3]) {
  int K = (int) ceil(2 * pow(n, 0.4)), most = n / 5;
  if (K > most) K = most;
  if (K < 2) K = 2;
  double *brk = (double *) mi_alloc((size_t) K + 1, sizeof(double)), *obs = (double *) mi_alloc((size_t) K + 1, sizeof(double)), ex = (double) n / K;
  for (int b = 0; b < K; b++) {
    double l = log1p(-((double) b / K));
    brk[b] = b == 0 ? 0 : goe ? sqrt(-4 * l / 3.14159265358979323846) : -l;
    obs[b] = 0;
  }
  brk[K] = INFINITY;
  for (int i = 0; i < n; i++) { int b = mi_find_interval(s[i], brk, K + 1, 0, 0, 0); if (b >= 1 && b <= K) obs[b - 1]++; }
  for (int b = 0; b < K; b++) obs[b] = (obs[b] - ex) * (obs[b] - ex);
  out[0] = mi_sum(obs, (size_t) K, 0) / ex;
  out[1] = K - 1;
  out[2] = mi_pchisq(out[0], K - 1, 0, 0);
}

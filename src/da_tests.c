// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The per-feature statistics of da_wilcoxon() and da_ttest(), and the
// normalized table by feature that they and da_lm() (alpha_tests.c) read.
//
// da_table_init() normalizes the table per sample (normalize.c, without a
// dense copy), then transposes the non-zero values to feature order: each
// task fills one feature's column, of every sample, from its stored values
// and each sample's value for a zero (0, the clr's or log's value of the
// pseudocount, or NaN for rclr, whose zeros are missing).
//
// The statistics are what base R's wilcox.test() and t.test() compute from
// them: Wilcoxon's rank sum W (average ranks for ties by exact equality),
// the ties' sum of t^3 - t, and each side's median; or each side's mean and
// variance, by R's own algorithms (mean() and var(), with long double
// sums). The p-values are computed in R, on the main thread. Each feature
// depends only on its own column, so results are identical for any number
// of threads.
//
// The same columns (an alpha_ test's values, or a da_ test's normalized
// table, ysrc_t) feed three more kernels:
//
//   C_strat_tests   The stratified (blocked) rank-sum test: the ranks of
//                   all the values, with their permutation mean and
//                   variance within each block summed (as coin's blocked
//                   wilcox_test()); or ranks within each block, each
//                   block's Mann-Whitney U, its mean and variance given the
//                   block's ties, summed over the blocks with weights 1 or
//                   1 / (N_b + 1) (van Elteren 1960).
//   C_paired_tests  The paired tests, of the differences between the two
//                   samples of each subject: Wilcoxon's signed rank V, with
//                   its exact p-values (also given ties and zeros, as
//                   wilcox.test() from R 4.6.0: the permutation
//                   distribution of the signs, Streitberg & Rohmel 1986), or
//                   the differences' mean and variance (the paired t-test).
//   C_da_gfc        The generalized fold change (Wirbel et al. 2019): the
//                   mean over quantiles (R's type 7) of the difference
//                   between the two sides' quantiles.

#include "mieco.h"
#include <float.h>    // DBL_EPSILON

#define NORM_NONE 0
#define NORM_CLR  2
#define NORM_RCLR 5
#define NORM_LOG  7


//======================================================
// The normalized table by feature.
//======================================================
void da_table_init(
    SEXP sexp_counts, SEXP sexp_margin, int norm, double pc, int n_threads,
    da_table_t *t ) {

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  if (norm != NORM_NONE) normalize(em, norm, n_threads, pc, NULL);

  int n   = em->n_samples;
  int D   = em->n_otus;
  int nnz = em->nnz;

  int    *fpos = (int *)    R_alloc((size_t) D + 1,   sizeof(int));
  int    *fsam = (int *)    R_alloc((size_t) nnz + 1, sizeof(int));
  double *fval = (double *) R_alloc((size_t) nnz + 1, sizeof(double));
  double *z0   = (double *) R_alloc((size_t) n + 1,   sizeof(double));

  // A stable counting sort by feature keeps each feature's
  // samples in order.
  memset(fpos, 0, ((size_t) D + 1) * sizeof(int));
  for (int e = 0; e < nnz; e++) fpos[em->otu_vec[e] + 1]++;
  for (int f = 0; f < D; f++)   fpos[f + 1] += fpos[f];

  int *fill = (int *) R_alloc((size_t) D + 1, sizeof(int));
  memcpy(fill, fpos, ((size_t) D + 1) * sizeof(int));
  for (int s = 0; s < n; s++)
    for (int e = em->pos_vec[s]; e < em->pos_vec[s + 1]; e++) {
      int d = fill[em->otu_vec[e]]++;
      fsam[d] = s;
      fval[d] = em->val_vec[e];
    }

  for (int s = 0; s < n; s++) {
    if      (norm == NORM_RCLR) z0[s] = R_NaN;
    else if ((norm == NORM_CLR || norm == NORM_LOG) && em->clr_vec)
      z0[s] = em->clr_vec[s];
    else    z0[s] = 0;
  }

  free_all();

  t->n    = n;
  t->D    = D;
  t->fpos = fpos;
  t->fsam = fsam;
  t->fval = fval;
  t->z0   = z0;
}


// Feature f's value in every sample, in table order.
void da_table_column(const da_table_t *t, int f, double *y) {
  memcpy(y, t->z0, (size_t) t->n * sizeof(double));
  for (int e = t->fpos[f]; e < t->fpos[f + 1]; e++) y[t->fsam[e]] = t->fval[e];
}



//======================================================
// The columns of the per-column models (alpha_tests.c):
// an n x m matrix, or a counts table normalized by
// da_table_init(), given from R as list(counts, margin,
// norm, pseudocount). The da_ tests run the alpha_
// tests' models on the second, without a dense copy.
//======================================================
void ysrc_init(SEXP sexp_Y, int n_threads, ysrc_t *s) {
  if (TYPEOF(sexp_Y) == VECSXP) {
    da_table_init(
      VECTOR_ELT(sexp_Y, 0), VECTOR_ELT(sexp_Y, 1), asInteger(VECTOR_ELT(sexp_Y, 2)),
      asReal(VECTOR_ELT(sexp_Y, 3)), n_threads, &s->tab );
    s->Y = NULL;
    s->n = s->tab.n;
    s->m = s->tab.D;
  }
  else {
    s->Y = REAL(sexp_Y);
    s->n = nrows(sexp_Y);
    s->m = ncols(sexp_Y);
  }
}


// Column c: a pointer into the matrix, or the table's
// column written to buf (n doubles).
const double *ysrc_column(const ysrc_t *s, int c, double *buf) {
  if (s->Y) return s->Y + (size_t) s->n * c;
  da_table_column(&s->tab, c, buf);
  return buf;
}



//======================================================
// The tests' shared state.
//======================================================
typedef struct { double v; int side; } dt_pair_t;

static const da_table_t *dt_tab;
static int           dt_test;   // 1 Wilcoxon, 2 t-test
static const int    *dt_side;   // per sample: 1, 2, or 0 (left out)
static double       *dt_buf;    // per thread: n + 2 * m doubles
static dt_pair_t     *dt_pairs;  // per thread: m + 1 (value, side) pairs
static int           dt_m;      // samples in the contrast
static double       *dt_out;    // D x 8, column-major
static double       *dt_dp;     // per thread: DT_DP doubles, for exact tie p-values

// The exact conditional distribution with ties is computed when both
// sides have fewer than 50 values: then N < 99, so a subset of at most
// 49 doubled ranks sums to at most 49 * 2 * 98.
#define DT_MAX_SIDE 49
#define DT_SMAX     (DT_MAX_SIDE * 2 * 98)
#define DT_DP       ((size_t) (DT_MAX_SIDE + 1) * (DT_SMAX + 1) + DT_MAX_SIDE + 1)


static int cmp_pair (const void *a, const void *b) {
  double x = ((const dt_pair_t *) a)->v, y = ((const dt_pair_t *) b)->v;
  return (x > y) - (x < y);
}


// R's mean(): the long double mean, refined by the mean of the residuals.
static double r_mean (const double *x, int n) {
  long double s = 0;
  for (int i = 0; i < n; i++) s += x[i];
  s /= n;
  if (R_FINITE((double) s)) {
    long double t = 0;
    for (int i = 0; i < n; i++) t += (x[i] - s);
    s += t / n;
  }
  return (double) s;
}


// R's var(), with its own (long double) mean.
static double r_var (const double *x, int n) {
  if (n < 2) return R_NaN;
  long double sum = 0;
  for (int i = 0; i < n; i++) sum += x[i];
  long double tmp = sum / n;
  if (R_FINITE((double) tmp)) {
    sum = 0;
    for (int i = 0; i < n; i++) sum += (x[i] - tmp);
    tmp = tmp + sum / n;
  }
  double xm = (double) tmp;
  sum = 0;
  for (int i = 0; i < n; i++) sum += (x[i] - xm) * (x[i] - xm);
  return (double) (sum / (n - 1));
}


static int gcd_int (int a, int b) {
  while (b) { int t = a % b; a = b; b = t; }
  return a;
}


// The exact null distribution of Wilcoxon's rank sum given the ties: the
// treatment's ranks are a random n1-subset of the N pooled (average) ranks,
// every subset equally likely (the permutation distribution; Streitberg &
// Rohmel 1986). `pr` holds the N sorted pairs (value, side). Counts the
// subsets by their sum of doubled ranks, shifted by the smallest and
// divided by their greatest common divisor, one rank at a time (the shift
// algorithm), for the smaller side. Writes P(W <= w) and P(W >= w); R's
// wilcox.test() (4.6.0 on) takes twice the smaller, at most 1, as the
// two-sided p-value (checked against its output).
static void wilcox_exact_ties (
    const dt_pair_t *pr, int N, int n1, double *dp, double *out3 ) {

  int n2 = N - n1;
  int m  = n1 <= n2 ? n1 : n2;
  int sm = n1 <= n2 ? 1 : 2;           // the side whose sum is counted

  // Doubled average ranks, as integers.
  int *c = (int *) (dp + (size_t) (DT_MAX_SIDE + 1) * (DT_SMAX + 1));
  int  amin = 2, g = 0;
  for (int i = 0; i < N; ) {
    int j = i + 1;
    while (j < N && pr[j].v == pr[i].v) j++;
    for (int e = i; e < j; e++) c[e] = i + 1 + j;
    i = j;
  }
  amin = c[0];
  for (int i = 0; i < N; i++) { c[i] -= amin; g = gcd_int(g, c[i]); }

  long obs = 0, total = 0;
  for (int i = 0; i < N; i++) {
    total += c[i];
    if (pr[i].side == sm) obs += c[i];
  }

  if (g == 0) {                        // all tied: W is constant
    out3[0] = out3[1] = 1;
    return;
  }
  for (int i = 0; i < N; i++) c[i] /= g;
  total /= g;
  obs   /= g;

  // The largest sum of m values (c is sorted).
  int smax = 0;
  for (int i = N - m; i < N; i++) smax += c[i];
  int w = smax + 1;

  int maxs[DT_MAX_SIDE + 1];
  for (int k = 0; k <= m; k++) {
    maxs[k] = -1;
    memset(dp + (size_t) k * w, 0, (size_t) w * sizeof(double));
  }
  dp[0]   = 1;
  maxs[0] = 0;

  for (int i = 0; i < N; i++) {
    int ci = c[i];
    for (int k = (i + 1 < m ? i + 1 : m); k >= 1; k--) {
      if (maxs[k - 1] < 0) continue;
      const double *src = dp + (size_t) (k - 1) * w;
      double       *dst = dp + (size_t) k * w + ci;
      for (int s = 0; s <= maxs[k - 1]; s++) dst[s] += src[s];
      if (maxs[k - 1] + ci > maxs[k]) maxs[k] = maxs[k - 1] + ci;
    }
  }

  // Counts of the treatment's sums: x = sum (sm == 1) or total - sum.
  const double *cnt = dp + (size_t) m * w;
  long   x_obs = (sm == 1) ? obs : total - obs;

  long double all = 0, lo = 0, hi = 0;
  for (int s = 0; s <= maxs[m]; s++) {
    double v = cnt[s];
    if (v == 0) continue;
    long   x = (sm == 1) ? s : total - s;
    all += v;
    if (x <= x_obs) lo += v;
    if (x >= x_obs) hi += v;
  }
  out3[0] = (double) (lo / all);
  out3[1] = (double) (hi / all);
}


// R's median() of sorted values.
static double sorted_median (const double *x, int n) {
  if (n == 0) return R_NaN;
  int half = (n + 1) / 2;
  if (n % 2 == 1) return x[half - 1];
  double a = x[half - 1], b = x[half];
  long double s = ((long double) a + b) / 2;
  if (R_FINITE((double) s)) s += ((a - s) + (b - s)) / 2;
  return (double) s;
}


static void *dt_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;

  const da_table_t *tab = dt_tab;
  int n = tab->n, D = tab->D, m = dt_m;

  double    *y    = dt_buf + (size_t) thread_i * ((size_t) n + 3 * (size_t) m + 2);
  double    *a    = y + n;          // treatment side's values
  double    *b    = a + m + 1;      // reference side's values
  dt_pair_t *pr   = dt_pairs + (size_t) thread_i * ((size_t) m + 1);

  for (int f = thread_i; f < D; f += n_threads) {

    da_table_column(tab, f, y);

    int n1 = 0, n2 = 0;
    for (int s = 0; s < n; s++) {
      int sd = dt_side[s];
      if (!sd || ISNAN(y[s])) continue;
      if (sd == 1) a[n1++] = y[s]; else b[n2++] = y[s];
    }

    double *out = dt_out + f;
    out[0]             = n1;
    out[(size_t) D]    = n2;

    if (dt_test == 1) {

      // The mean of both sides' values together (before the ranking
      // reorders them).
      memcpy(a + n1, b, (size_t) n2 * sizeof(double));
      out[8 * (size_t) D] = (n1 + n2) ? r_mean(a, n1 + n2) : R_NaN;

      // Wilcoxon: ranks of the pooled values, ties averaged.
      int k = 0;
      for (int i = 0; i < n1; i++) { pr[k].v = a[i]; pr[k++].side = 1; }
      for (int i = 0; i < n2; i++) { pr[k].v = b[i]; pr[k++].side = 2; }
      qsort(pr, (size_t) k, sizeof(dt_pair_t), cmp_pair);

      double r1 = 0, ties = 0;
      int i1 = 0, i2 = 0;
      for (int i = 0; i < k; ) {
        int j = i + 1;
        while (j < k && pr[j].v == pr[i].v) j++;
        double rank = (i + 1 + j) / 2.0;
        double tt   = j - i;
        if (tt > 1) ties += tt * tt * tt - tt;
        for (int e = i; e < j; e++) {
          if (pr[e].side == 1) { r1 += rank; a[i1++] = pr[e].v; }
          else                 {             b[i2++] = pr[e].v; }
        }
        i = j;
      }

      // With ties and both sides under 50: the exact conditional
      // p-values (R >= 4.6.0's wilcox.test()).
      double ex[2] = { R_NaN, R_NaN };
      if (ties > 0 && n1 > 0 && n2 > 0 && n1 <= DT_MAX_SIDE && n2 <= DT_MAX_SIDE)
        wilcox_exact_ties(pr, k, n1, dt_dp + (size_t) thread_i * DT_DP, ex);

      out[2 * (size_t) D] = r1 - (double) n1 * (n1 + 1) / 2;
      out[3 * (size_t) D] = ties;
      out[4 * (size_t) D] = sorted_median(a, n1);
      out[5 * (size_t) D] = sorted_median(b, n2);
      out[6 * (size_t) D] = ex[0];
      out[7 * (size_t) D] = ex[1];
    }
    else {

      out[2 * (size_t) D] = n1 ? r_mean(a, n1) : R_NaN;
      out[3 * (size_t) D] = n2 ? r_mean(b, n2) : R_NaN;
      out[4 * (size_t) D] = r_var(a, n1);
      out[5 * (size_t) D] = r_var(b, n2);

      // The mean of both sides' values together.
      memcpy(a + n1, b, (size_t) n2 * sizeof(double));
      out[6 * (size_t) D] = (n1 + n2) ? r_mean(a, n1 + n2) : R_NaN;
      out[7 * (size_t) D] = R_NaN;
      out[8 * (size_t) D] = out[6 * (size_t) D];
    }
  }

  return NULL;
}



//======================================================
// R interface: da_wilcoxon() (test 1) and da_ttest()
// (test 2). Returns a D x 9 matrix: n1, n2 (the values
// on each side), then
//   Wilcoxon: W, sum(t^3 - t) over ties, median1,
//             median2, and with ties and both sides under
//             50 the exact P(W <= w) and P(W >= w) (else
//             NaN);
//   t-test:   mean1, mean2, var1, var2, mean of both, NaN;
// and last, the mean of both sides' values (both tests).
//======================================================
SEXP C_da_tests(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_pseudocount,
    SEXP sexp_side, SEXP sexp_test, SEXP sexp_n_threads ) {

  int    norm  = asInteger(sexp_norm);
  double pc    = asReal(sexp_pseudocount);
  int    n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, norm, pc, n_thr, &tab);
  int n = tab.n, D = tab.D;

  if (LENGTH(sexp_side) != n) error("`side` must have one value per sample.");  // # nocov

  int m = 0;
  for (int s = 0; s < n; s++) if (INTEGER(sexp_side)[s]) m++;

  // Threads only for enough work: about 20 ns per value.
  int nt = threads_for(n_thr, (double) D * (n + m) * 20, 1e6);

  SEXP result = PROTECT(allocMatrix(REALSXP, D, 9));

  dt_tab  = &tab;
  dt_test = asInteger(sexp_test);
  dt_side = INTEGER(sexp_side);
  dt_m    = m;
  dt_out  = REAL(result);
  dt_buf  = (double *) R_alloc((size_t) nt * ((size_t) n + 3 * (size_t) m + 2), sizeof(double));
  dt_pairs = (dt_pair_t *) R_alloc((size_t) nt * ((size_t) m + 1), sizeof(dt_pair_t));

  // Room for the exact tie distribution (about 4 MB a thread): with rclr,
  // any feature's sides may be small enough to need it.
  dt_dp = (dt_test == 1) ? (double *) R_alloc((size_t) nt * DT_DP, sizeof(double)) : NULL;

  run_parallel(dt_worker, nt, D < 100 ? 100 : D);

  UNPROTECT(1);
  return result;
}



//======================================================
// Helpers of the kernels below.
//======================================================
static int cmp_dbl (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}


// R's quantile(x, p, type = 7) of n >= 1 sorted values, with its default
// fuzz (4 * DBL_EPSILON) on the lower index.
static double quantile7 (const double *x, int n, double p) {
  double index = 1 + (double) (n - 1) * p;
  double lo    = floor(index * (1 + 4 * DBL_EPSILON));
  double hi    = ceil(index);
  double qs    = x[(int) lo - 1];
  if (index > lo && x[(int) hi - 1] != qs) {
    double h = index - lo;
    qs = (1 - h) * qs + h * x[(int) hi - 1];
  }
  return qs;
}


// The generalized fold change of sorted sides a and b: the mean over
// probs of their quantiles' difference (NaN when a side is empty).
static double gfc_value (
    const double *a, int na, const double *b, int nb, const double *probs, int np ) {
  if (na < 1 || nb < 1 || np < 1) return R_NaN;
  long double s = 0;
  for (int k = 0; k < np; k++) s += quantile7(a, na, probs[k]) - quantile7(b, nb, probs[k]);
  return (double) (s / np);
}



//======================================================
// The generalized fold change of each column, between
// the samples of side 1 and side 2.
//======================================================
static ysrc_t        gf_src;
static const int    *gf_side;
static const double *gf_probs;
static int           gf_np;
static double       *gf_buf;    // per thread: 3 n + 3 doubles
static double       *gf_out;

static void *gf_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = gf_src.n, m = gf_src.m;

  double *buf = gf_buf + (size_t) thread_i * (3 * (size_t) n + 3);
  double *a   = buf + n + 1;
  double *b   = a + n + 1;

  for (int c = thread_i; c < m; c += n_threads) {
    const double *y = ysrc_column(&gf_src, c, buf);
    int na = 0, nb = 0;
    for (int s = 0; s < n; s++) {
      if (ISNAN(y[s])) continue;
      if      (gf_side[s] == 1) a[na++] = y[s];
      else if (gf_side[s] == 2) b[nb++] = y[s];
    }
    qsort(a, (size_t) na, sizeof(double), cmp_dbl);
    qsort(b, (size_t) nb, sizeof(double), cmp_dbl);
    gf_out[c] = gfc_value(a, na, b, nb, gf_probs, gf_np);
  }

  return NULL;
}


//======================================================
// R interface. Y: the columns (an n x m matrix, or
// list(counts, margin, norm, pseudocount)). side: per
// sample, 1, 2 or 0. probs: the quantiles. Returns the
// m generalized fold changes.
//======================================================
SEXP C_da_gfc(SEXP sexp_Y, SEXP sexp_side, SEXP sexp_probs, SEXP sexp_n_threads) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  ysrc_init(sexp_Y, n_thr, &gf_src);
  int n = gf_src.n, m = gf_src.m;
  if (LENGTH(sexp_side) != n) error("`side` must have one value per sample.");  // # nocov

  SEXP result = PROTECT(allocVector(REALSXP, m));

  int nt = threads_for(n_thr, (double) m * n * 30, 1e6);

  gf_side  = INTEGER(sexp_side);
  gf_probs = REAL(sexp_probs);
  gf_np    = LENGTH(sexp_probs);
  gf_out   = REAL(result);
  gf_buf   = (double *) R_alloc((size_t) nt * (3 * (size_t) n + 3), sizeof(double));

  run_parallel(gf_worker, nt, m < 100 ? 100 : m);

  UNPROTECT(1);
  return result;
}



//======================================================
// The stratified rank-sum test.
//======================================================
typedef struct { double v; double gr; int side; int block; } st_rec_t;

static int cmp_st_rec (const void *a, const void *b) {
  const st_rec_t *x = (const st_rec_t *) a, *y = (const st_rec_t *) b;
  if (x->block != y->block) return (x->block > y->block) - (x->block < y->block);
  return (x->v > y->v) - (x->v < y->v);
}

static int cmp_st_value (const void *a, const void *b) {
  const st_rec_t *x = (const st_rec_t *) a, *y = (const st_rec_t *) b;
  return (x->v > y->v) - (x->v < y->v);
}

static ysrc_t     st_src;
static const int *st_side;
static const int *st_block;   // per sample: its block, 0-based
static int        st_wmode;   // 0: coin's (ranks of all values); ranks
                              // within blocks, weighted 1 (1) or
                              // 1 / (N_b + 1) (2)
static double    *st_buf;     // per thread: 4 n + 4 doubles
static st_rec_t  *st_recs;    // per thread: n + 1 records
static double    *st_out;     // m x 11

static void *st_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = st_src.n, m = st_src.m;

  double   *buf = st_buf + (size_t) thread_i * (4 * (size_t) n + 4);
  double   *a   = buf + n + 1;           // side 1's values
  double   *b   = a + n + 1;             // side 2's values
  double   *ab  = b + n + 1;             // both, side 1's first
  st_rec_t *rec = st_recs + (size_t) thread_i * ((size_t) n + 1);

  for (int c = thread_i; c < m; c += n_threads) {

    const double *y = ysrc_column(&st_src, c, buf);
    int na = 0, nb = 0, k = 0;
    for (int s = 0; s < n; s++) {
      int sd = st_side[s];
      if (!sd || ISNAN(y[s])) continue;
      if (sd == 1) a[na++] = y[s]; else b[nb++] = y[s];
      rec[k].v = y[s]; rec[k].side = sd; rec[k].block = st_block[s];
      k++;
    }

    double *out = st_out + c;
    for (int j = 0; j < 11; j++) out[(size_t) m * j] = R_NaN;
    out[0]          = na;
    out[(size_t) m] = nb;

    // The mean of both sides' values (side 1's first, as da_wilcoxon()).
    memcpy(ab, a, (size_t) na * sizeof(double));
    memcpy(ab + na, b, (size_t) nb * sizeof(double));
    out[(size_t) m * 9] = (na + nb) ? r_mean(ab, na + nb) : R_NaN;

    qsort(a, (size_t) na, sizeof(double), cmp_dbl);
    qsort(b, (size_t) nb, sizeof(double), cmp_dbl);
    out[(size_t) m * 7] = sorted_median(a, na);
    out[(size_t) m * 8] = sorted_median(b, nb);

    // coin's: the ranks of all the values (ties averaged), whose sum over
    // side 1 less n1 (n1 + 1) / 2 is the unstratified W.
    double W = 0, E = 0, V = 0, usum = 0, n12 = 0, used = 0;
    if (st_wmode == 0) {
      qsort(rec, (size_t) k, sizeof(st_rec_t), cmp_st_value);
      for (int i = 0; i < k; ) {
        int j = i + 1;
        while (j < k && rec[j].v == rec[i].v) j++;
        double rank = (i + 1 + j) / 2.0;
        for (int e = i; e < j; e++) {
          rec[e].gr = rank;
          if (rec[e].side == 1) W += rank;
        }
        i = j;
      }
      W -= (double) na * (na + 1) / 2;
      E  = -(double) na * (na + 1) / 2;
    }

    // Each block: ranks within it (ties averaged), and its U; for coin's,
    // its share of the ranks' permutation mean and variance.
    qsort(rec, (size_t) k, sizeof(st_rec_t), cmp_st_rec);
    for (int i0 = 0; i0 < k; ) {
      int i1 = i0 + 1;
      while (i1 < k && rec[i1].block == rec[i0].block) i1++;

      double r1 = 0, ties = 0, n1 = 0, gs = 0;
      for (int i = i0; i < i1; ) {
        int j = i + 1;
        while (j < i1 && rec[j].v == rec[i].v) j++;
        double rank = (i - i0 + 1 + j - i0) / 2.0;
        double tt   = j - i;
        if (tt > 1) ties += tt * tt * tt - tt;
        for (int e = i; e < j; e++) {
          gs += rec[e].gr;
          if (rec[e].side == 1) { r1 += rank; n1++; }
        }
        i = j;
      }
      double N  = i1 - i0;
      double n2 = N - n1;

      if (st_wmode == 0) {
        double gm = gs / N, ss = 0;
        for (int e = i0; e < i1; e++) ss += (rec[e].gr - gm) * (rec[e].gr - gm);
        E += n1 * gm;
        if (N > 1) V += n1 * n2 / (N * (N - 1)) * ss;
      }
      i0 = i1;
      if (n1 == 0 || n2 == 0) continue;     // one side only: nothing to compare

      double U = r1 - n1 * (n1 + 1) / 2;
      if (st_wmode != 0) {
        double wb = st_wmode == 2 ? 1 / (N + 1) : 1;
        double vb = n1 * n2 / 12 * ((N + 1) - ties / (N * (N - 1)));
        W += wb * U;
        E += wb * n1 * n2 / 2;
        V += wb * wb * vb;
      }
      usum += U;
      n12  += n1 * n2;
      used += 1;
    }

    out[(size_t) m * 2]  = W;
    out[(size_t) m * 3]  = E;
    out[(size_t) m * 4]  = V;
    out[(size_t) m * 5]  = usum;
    out[(size_t) m * 6]  = n12;
    out[(size_t) m * 10] = used;
  }

  return NULL;
}


//======================================================
// R interface. Y: the columns, as C_da_gfc(). side: per
// sample, 1, 2 or 0. blocks: per sample, its block
// (0-based). method: 0 coin's (the ranks of all the
// values), 1 ranks within blocks, 2 the same weighted
// 1 / (N_b + 1) (van Elteren's). Returns an m x 11
// matrix: n1, n2, the statistic (coin's: the
// unstratified W; else the blocks' U, weighted and
// summed), its mean and variance,
// the unweighted sum of U, the sum of n1_b n2_b, the
// sides' medians, the mean of both sides' values, and
// the number of blocks with both sides.
//======================================================
SEXP C_strat_tests(
    SEXP sexp_Y, SEXP sexp_side, SEXP sexp_blocks, SEXP sexp_method,
    SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  ysrc_init(sexp_Y, n_thr, &st_src);
  int n = st_src.n, m = st_src.m;
  if (LENGTH(sexp_side) != n || LENGTH(sexp_blocks) != n)
    error("`side` and `blocks` must have one value per sample.");  // # nocov

  SEXP result = PROTECT(allocMatrix(REALSXP, m, 11));

  int nt = threads_for(n_thr, (double) m * n * 40, 1e6);

  st_side  = INTEGER(sexp_side);
  st_block = INTEGER(sexp_blocks);
  st_wmode = asInteger(sexp_method);
  st_out   = REAL(result);
  st_buf   = (double *)   R_alloc((size_t) nt * (4 * (size_t) n + 4), sizeof(double));
  st_recs  = (st_rec_t *) R_alloc((size_t) nt * ((size_t) n + 1), sizeof(st_rec_t));

  run_parallel(st_worker, nt, m < 100 ? 100 : m);

  UNPROTECT(1);
  return result;
}



//======================================================
// The paired tests.
//======================================================

// The exact distribution is computed for fewer than 50 differences: their
// doubled ranks then sum to at most 49 * 50.
#define PD_MAX  49
#define PD_SMAX (PD_MAX * (PD_MAX + 1))

typedef struct { double v; int i; } pd_pair_t;

static int cmp_pd_pair (const void *a, const void *b) {
  const pd_pair_t *x = (const pd_pair_t *) a, *y = (const pd_pair_t *) b;
  if (x->v < y->v) return -1;
  if (x->v > y->v) return  1;
  return (x->i > y->i) - (x->i < y->i);
}

static ysrc_t        pd_src;
static const int    *pd_i1, *pd_i2;  // the pairs' samples, 0-based
static int           pd_P, pd_test, pd_np;
static const double *pd_probs;       // NULL: no gfc
static double       *pd_buf;         // per thread: pd_doubles()
static pd_pair_t    *pd_pairs;       // per thread: P + 1
static double       *pd_out;         // m x 14

static size_t pd_doubles (int n, int P) {
  return (size_t) n + 1 + 5 * ((size_t) P + 1) + PD_SMAX + 1;
}

static void *pd_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = pd_src.n, m = pd_src.m, P = pd_P;

  double    *buf = pd_buf + (size_t) thread_i * pd_doubles(n, P);
  double    *a   = buf + n + 1;          // side 1's value of each pair
  double    *b   = a + P + 1;            // side 2's
  double    *d   = b + P + 1;            // their differences
  double    *t2  = d + P + 1;            // 2 (P + 1): work
  double    *f   = t2 + 2 * ((size_t) P + 1);
  pd_pair_t *pr  = pd_pairs + (size_t) thread_i * ((size_t) P + 1);

  for (int c = thread_i; c < m; c += n_threads) {

    const double *y = ysrc_column(&pd_src, c, buf);

    // The complete pairs.
    int k = 0;
    for (int p = 0; p < P; p++) {
      double ya = y[pd_i1[p]], yb = y[pd_i2[p]];
      if (ISNAN(ya) || ISNAN(yb)) continue;
      a[k] = ya;
      b[k] = yb;
      d[k] = ya - yb;
      k++;
    }

    double *out = pd_out + c;
    for (int j = 0; j < 14; j++) out[(size_t) m * j] = R_NaN;
    out[0] = k;

    // The mean of both sides' values (side 1's first).
    memcpy(t2, a, (size_t) k * sizeof(double));
    memcpy(t2 + k, b, (size_t) k * sizeof(double));
    out[(size_t) m * 11] = k ? r_mean(t2, 2 * k) : R_NaN;

    if (pd_test == 2) {
      out[(size_t) m]     = k ? r_mean(d, k) : R_NaN;
      out[(size_t) m * 2] = r_var(d, k);
      out[(size_t) m * 3] = k ? r_mean(a, k) : R_NaN;
      out[(size_t) m * 4] = k ? r_mean(b, k) : R_NaN;
      continue;
    }

    // The median of the differences, and their ties (equal values).
    memcpy(t2, d, (size_t) k * sizeof(double));
    qsort(t2, (size_t) k, sizeof(double), cmp_dbl);
    out[(size_t) m * 9] = sorted_median(t2, k);
    double tied = 0;
    for (int i = 0; i < k; ) {
      int j = i + 1;
      while (j < k && t2[j] == t2[i]) j++;
      double tt = j - i;
      if (tt > 1) tied += tt * tt * tt - tt;
      i = j;
    }
    out[(size_t) m * 10] = tied;

    // Ranks of |d| among all the differences, zeros included (Pratt's,
    // which R >= 4.6.0's exact test uses), doubled to integers; the zeros
    // are the first run. Wilcoxon's ranks (zeros dropped) are these less
    // the number of zeros.
    for (int i = 0; i < k; i++) { pr[i].v = fabs(d[i]); pr[i].i = i; }
    qsort(pr, (size_t) k, sizeof(pd_pair_t), cmp_pd_pair);

    int    nz = 0, any_tie = 0, ns = 0;
    long   q2 = 0, ssum = 0;
    double vp = 0, vw = 0, ties_nz = 0;
    int   *sc = (int *) t2;                // the nonzero ones' doubled ranks
    for (int i = 0; i < k; ) {
      int j = i + 1;
      while (j < k && pr[j].v == pr[i].v) j++;
      int    r2 = i + 1 + j;               // the doubled average rank
      double tt = j - i;
      if (tt > 1) any_tie = 1;
      if (pr[i].v == 0) nz = j - i;
      else {
        if (tt > 1) ties_nz += tt * tt * tt - tt;
        for (int e = i; e < j; e++) {
          sc[ns++] = r2;
          ssum    += r2;
          if (d[pr[e].i] > 0) {
            q2 += r2;
            vp += r2 / 2.0;
            vw += (r2 - 2 * nz) / 2.0;
          }
        }
      }
      i = j;
    }

    out[(size_t) m]     = k - nz;
    out[(size_t) m * 2] = vp;
    out[(size_t) m * 3] = vw;
    out[(size_t) m * 4] = ties_nz;
    out[(size_t) m * 5] = (any_tie || nz > 0) ? 1 : 0;
    out[(size_t) m * 8] = ssum / 2.0;

    // Exact: P(V <= v) and P(V >= v), each subset of the signs equally
    // likely, counted by the doubled ranks' sum.
    if (k >= 1 && k <= PD_MAX) {
      long top = 0;
      f[0] = 1;
      for (int e = 0; e < ns; e++) {
        long s0 = sc[e];
        for (long s = top + 1; s <= top + s0; s++) f[s] = 0;
        for (long s = top + s0; s >= s0; s--) f[s] += f[s - s0];
        top += s0;
      }
      long double all = 0, lo = 0, hi = 0;
      for (long s = 0; s <= top; s++) {
        all += f[s];
        if (s <= q2) lo += f[s];
        if (s >= q2) hi += f[s];
      }
      out[(size_t) m * 6] = (double) (lo / all);
      out[(size_t) m * 7] = (double) (hi / all);
    }

    if (pd_probs) {
      qsort(a, (size_t) k, sizeof(double), cmp_dbl);
      qsort(b, (size_t) k, sizeof(double), cmp_dbl);
      out[(size_t) m * 12] = gfc_value(a, k, b, k, pd_probs, pd_np);
    }
  }

  return NULL;
}


//======================================================
// R interface. Y: the columns, as C_da_gfc(). i1, i2:
// the samples (0-based) of each pair, side 1's and side
// 2's. test: 1 signed rank, 2 paired t. probs: the gfc's
// quantiles, or NULL. Returns an m x 14 matrix, column 0
// the number of complete pairs k; then
//   signed rank: 1 the nonzero differences, 2 V of the
//     ranks with zeros (Pratt's), 3 V without them
//     (Wilcoxon's), 4 the nonzero ties' sum of t^3 - t,
//     5 whether there are ties or zeros, 6-7 the exact
//     P(V <= v) and P(V >= v) of V with zeros (k < 50;
//     else NaN), 8 the nonzero differences' rank sum
//     (with zeros), 9 the median difference, 10 the
//     differences' ties (equal values), 11 the mean of
//     both sides' values, 12 the gfc;
//   paired t: 1 the mean difference, 2 its variance, 3-4
//     each side's mean, 11 the mean of both.
//======================================================
SEXP C_paired_tests(
    SEXP sexp_Y, SEXP sexp_i1, SEXP sexp_i2, SEXP sexp_test, SEXP sexp_probs,
    SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  ysrc_init(sexp_Y, n_thr, &pd_src);
  int n = pd_src.n, m = pd_src.m;
  int P = LENGTH(sexp_i1);
  if (LENGTH(sexp_i2) != P) error("`i1` and `i2` must have the same length.");  // # nocov
  for (int p = 0; p < P; p++) {
    int u = INTEGER(sexp_i1)[p], v = INTEGER(sexp_i2)[p];
    if (u < 0 || u >= n || v < 0 || v >= n) error("A pair's sample is out of range.");  // # nocov
  }

  SEXP result = PROTECT(allocMatrix(REALSXP, m, 14));

  int nt = threads_for(n_thr, (double) m * (n + 4.0 * P) * 30, 1e6);

  pd_i1    = INTEGER(sexp_i1);
  pd_i2    = INTEGER(sexp_i2);
  pd_P     = P;
  pd_test  = asInteger(sexp_test);
  pd_probs = isNull(sexp_probs) ? NULL : REAL(sexp_probs);
  pd_np    = isNull(sexp_probs) ? 0 : LENGTH(sexp_probs);
  pd_out   = REAL(result);
  pd_buf   = (double *)    R_alloc((size_t) nt * pd_doubles(n, P), sizeof(double));
  pd_pairs = (pd_pair_t *) R_alloc((size_t) nt * ((size_t) P + 1), sizeof(pd_pair_t));

  run_parallel(pd_worker, nt, m < 100 ? 100 : m);

  UNPROTECT(1);
  return result;
}

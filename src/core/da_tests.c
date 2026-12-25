// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The per-feature statistics of da_wilcoxon() and da_ttest(), and the
// normalized table by feature that they and da_lm() (alpha_tests.c) read.
//
// da_table_set() normalizes the table per sample (normalize.c, without a
// dense copy), then transposes the non-zero values to feature order: each
// task fills one feature's column, of every sample, from its stored values
// and each sample's value for a zero (0, the clr's or log's value of the
// pseudocount, or NaN for rclr, whose zeros are missing).
//
// The statistics are Wilcoxon's W with its p-value (stats_tests.c, which
// says what the test is) and each side's median; or each side's mean and
// variance, from which R's t.test() is made in R. Each feature depends only
// on its own column, so results are identical for any number of threads.
//
// The same columns (an alpha_ test's values, or a da_ test's normalized
// table, ysrc_t) feed three more kernels:
//
//   strat_tests()   The stratified (blocked) rank-sum test: the ranks of
//                   all the values, with their permutation mean and
//                   variance within each block summed (as coin's blocked
//                   wilcox_test()); or ranks within each block, each
//                   block's Mann-Whitney U, its mean and variance given the
//                   block's ties, summed over the blocks with weights 1 or
//                   1 / (N_b + 1) (van Elteren 1960). The p-value is the
//                   normal one, without a continuity correction.
//   paired_tests()  The paired tests, of the differences between the two
//                   samples of each subject: Wilcoxon's signed rank V with
//                   its p-value (stats_tests.c), or the differences' mean
//                   and variance (the paired t-test).
//   da_gfc()        The generalized fold change (Wirbel et al. 2019): the
//                   mean over quantiles (R's type 7) of the difference
//                   between the two sides' quantiles.

#include "da_tests.h"
#include "stats.h"
#include <float.h>    // DBL_EPSILON


//======================================================
// The normalized table by feature, of the count table em,
// whose values are changed. t's memory is mi_alloc()'s:
// em may be freed after the call.
//======================================================
void da_table_set(ecomatrix_t *em, int norm, double pc, int n_threads, da_table_t *t) {

  if (norm != NORM_NONE) normalize(em, norm, n_threads, pc, NULL);

  int n   = em->n_samples;
  int D   = em->n_otus;
  int nnz = em->nnz;

  int    *fpos = (int *)    mi_alloc((size_t) D + 1,   sizeof(int));
  int    *fsam = (int *)    mi_alloc((size_t) nnz + 1, sizeof(int));
  double *fval = (double *) mi_alloc((size_t) nnz + 1, sizeof(double));
  double *z0   = (double *) mi_alloc((size_t) n + 1,   sizeof(double));

  // A stable counting sort by feature keeps each feature's
  // samples in order.
  memset(fpos, 0, ((size_t) D + 1) * sizeof(int));
  for (int e = 0; e < nnz; e++) fpos[em->otu_vec[e] + 1]++;
  for (int f = 0; f < D; f++)   fpos[f + 1] += fpos[f];

  int *fill = (int *) mi_alloc((size_t) D + 1, sizeof(int));
  memcpy(fill, fpos, ((size_t) D + 1) * sizeof(int));
  for (int s = 0; s < n; s++)
    for (int e = em->pos_vec[s]; e < em->pos_vec[s + 1]; e++) {
      int d = fill[em->otu_vec[e]]++;
      fsam[d] = s;
      fval[d] = em->val_vec[e];
    }

  for (int s = 0; s < n; s++) {
    if      (norm == NORM_RCLR) z0[s] = NAN;
    else if ((norm == NORM_CLR || norm == NORM_LOG) && em->clr_vec)
      z0[s] = em->clr_vec[s];
    else    z0[s] = 0;
  }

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
// da_table_set(). The da_ tests run the alpha_
// tests' models on the second, without a dense copy.
//======================================================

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
static const da_table_t *dt_tab;
static int           dt_test;   // 1 Wilcoxon, 2 t-test
static const int    *dt_side;   // per sample: 1, 2, or 0 (left out)
static double       *dt_buf;    // per thread: dt_doubles
static size_t        dt_doubles;
static int           dt_m;      // samples in the contrast
static double       *dt_out;    // D x 9, column-major


// The variance of x, NaN if it has fewer than two values.
static double r_var (const double *x, int n) {
  return n < 2 ? NAN : mi_var(x, (size_t) n, 0);
}


// R's median() of sorted values.
static double sorted_median (const double *x, int n) {
  if (n == 0) return NAN;
  int half = (n + 1) / 2;
  if (n % 2 == 1) return x[half - 1];
  double a = x[half - 1], b = x[half];
  return (a + b) / 2;
}


static void *dt_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;

  const da_table_t *tab = dt_tab;
  int n = tab->n, D = tab->D, m = dt_m;

  double *y    = dt_buf + (size_t) thread_i * dt_doubles;
  double *a    = y + n;             // treatment side's values
  double *b    = a + m + 1;         // reference side's values
  double *keep = b + 2 * (size_t) m + 1;
  double *work = keep + MI_RANKSUM_KEEP;
  keep[0] = 0;

  for (int f = thread_i; f < D; f += n_threads) {

    da_table_column(tab, f, y);

    int n1 = 0, n2 = 0;
    for (int s = 0; s < n; s++) {
      int sd = dt_side[s];
      if (!sd || mi_isnan(y[s])) continue;
      if (sd == 1) a[n1++] = y[s]; else b[n2++] = y[s];
    }

    double *out = dt_out + f;
    out[0]             = n1;
    out[(size_t) D]    = n2;

    if (dt_test == 1) {

      mi_test_t t;
      mi_ranksum_test(a, n1, b, n2, 0, 1, 1, MI_TWO_SIDED, keep, work, &t);
      out[2 * (size_t) D] = t.statistic;
      out[3 * (size_t) D] = t.p_value;
      out[4 * (size_t) D] = n1 ? mi_median(a, n1, 0, work) : NAN;
      out[5 * (size_t) D] = n2 ? mi_median(b, n2, 0, work) : NAN;
      out[6 * (size_t) D] = t.exact && !t.tied;
      out[7 * (size_t) D] = NAN;

      // The mean of both sides' values together.
      memcpy(a + n1, b, (size_t) n2 * sizeof(double));
      out[8 * (size_t) D] = (n1 + n2) ? mi_mean(a, (size_t) (n1 + n2), 0) : NAN;
    }
    else {

      out[2 * (size_t) D] = n1 ? mi_mean(a, (size_t) n1, 0) : NAN;
      out[3 * (size_t) D] = n2 ? mi_mean(b, (size_t) n2, 0) : NAN;
      out[4 * (size_t) D] = r_var(a, n1);
      out[5 * (size_t) D] = r_var(b, n2);

      // The mean of both sides' values together.
      memcpy(a + n1, b, (size_t) n2 * sizeof(double));
      out[6 * (size_t) D] = (n1 + n2) ? mi_mean(a, (size_t) (n1 + n2), 0) : NAN;
      out[7 * (size_t) D] = NAN;
      out[8 * (size_t) D] = out[6 * (size_t) D];
    }
  }

  return NULL;
}



//======================================================
// da_wilcoxon() (test 1) and da_ttest() (test 2). side:
// per sample, 1, 2 or 0. Fills out, D x 9: n1, n2 (the values
// on each side), then
//   Wilcoxon: W, its p-value (both NaN if a side has no
//             values), median1, median2, 1 if the p-value
//             is exact and no values tie (else 0), NaN;
//   t-test:   mean1, mean2, var1, var2, mean of both, NaN;
// and last, the mean of both sides' values (both tests).
//======================================================
void da_tests(
    const da_table_t *tab, const int *side, int test, int n_thr, double *out ) {

  int n = tab->n, D = tab->D;

  int m = 0, m1 = 0;
  for (int s = 0; s < n; s++) if (side[s]) { m++; m1 += side[s] == 1; }

  // Threads only for enough work: about 20 ns per value.
  int nt = threads_for(n_thr, (double) D * (n + m) * 20, 1e6);

  dt_tab  = tab;
  dt_test = test;
  dt_side = side;
  dt_m    = m;
  dt_out  = out;

  // (Its scratch is up to 4 MB, for the exact distribution given ties.)
  dt_doubles = (size_t) n + 3 * (size_t) m + 2 + MI_RANKSUM_KEEP + (test == 1 ? mi_ranksum_wlen(m1, m - m1) : 0);
  dt_buf     = (double *) mi_alloc((size_t) nt * dt_doubles, sizeof(double));

  run_parallel(dt_worker, nt, D < 100 ? 100 : D);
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
  if (na < 1 || nb < 1 || np < 1) return NAN;
  mi_sum_t s = { 0, 0 };
  for (int k = 0; k < np; k++) mi_sum_add(&s, quantile7(a, na, probs[k]) - quantile7(b, nb, probs[k]));
  return mi_sum_div(s, np);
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
      if (mi_isnan(y[s])) continue;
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
// src: the columns. side: per sample, 1, 2 or 0. probs:
// the np quantiles. Fills out: the m generalized fold
// changes.
//======================================================
void da_gfc(
    const ysrc_t *src, const int *side, const double *probs, int np,
    int n_thr, double *out ) {

  gf_src = *src;
  int n = gf_src.n, m = gf_src.m;

  int nt = threads_for(n_thr, (double) m * n * 30, 1e6);

  gf_side  = side;
  gf_probs = probs;
  gf_np    = np;
  gf_out   = out;
  gf_buf   = (double *) mi_alloc((size_t) nt * (3 * (size_t) n + 3), sizeof(double));

  run_parallel(gf_worker, nt, m < 100 ? 100 : m);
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
static double    *st_out;     // m x 10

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
      if (!sd || mi_isnan(y[s])) continue;
      if (sd == 1) a[na++] = y[s]; else b[nb++] = y[s];
      rec[k].v = y[s]; rec[k].side = sd; rec[k].block = st_block[s];
      k++;
    }

    double *out = st_out + c;
    for (int j = 0; j < 10; j++) out[(size_t) m * j] = NAN;
    out[0]          = na;
    out[(size_t) m] = nb;

    // The mean of both sides' values (side 1's first, as da_wilcoxon()).
    memcpy(ab, a, (size_t) na * sizeof(double));
    memcpy(ab + na, b, (size_t) nb * sizeof(double));
    out[(size_t) m * 9] = (na + nb) ? mi_mean(ab, (size_t) (na + nb), 0) : NAN;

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

    // No p-value without a block of both sides; 1 if every block's values
    // all tie.
    out[(size_t) m * 5] = usum;
    out[(size_t) m * 6] = n12;
    if (used == 0) continue;
    double z = V > 0 ? (W - E) / sqrt(V) : NAN;
    out[(size_t) m * 2] = W;
    out[(size_t) m * 3] = z;
    out[(size_t) m * 4] = V > 0 ? 2 * mi_pnorm(-fabs(z), 0, 1, 1, 0) : 1;
  }

  return NULL;
}


//======================================================
// src: the columns. side: per sample, 1, 2 or 0. blocks:
// per sample, its block
// (0-based). method: 0 coin's (the ranks of all the
// values), 1 ranks within blocks, 2 the same weighted
// 1 / (N_b + 1) (van Elteren's). Fills out, m x 10:
// n1, n2, the statistic (coin's: the unstratified W; else
// the blocks' U, weighted and summed), its z and p-value
// (these three NaN if no block has both sides; z alone if
// every block's values all tie), the unweighted sum of U,
// the sum of n1_b n2_b, the sides' medians, and the mean of
// both sides' values.
//======================================================
void strat_tests(
    const ysrc_t *src, const int *side, const int *blocks, int method,
    int n_thr, double *out ) {

  st_src = *src;
  int n = st_src.n, m = st_src.m;

  int nt = threads_for(n_thr, (double) m * n * 40, 1e6);

  st_side  = side;
  st_block = blocks;
  st_wmode = method;
  st_out   = out;
  st_buf   = (double *)   mi_alloc((size_t) nt * (4 * (size_t) n + 4), sizeof(double));
  st_recs  = (st_rec_t *) mi_alloc((size_t) nt * ((size_t) n + 1), sizeof(st_rec_t));

  run_parallel(st_worker, nt, m < 100 ? 100 : m);
}



//======================================================
// The paired tests.
//======================================================

static ysrc_t        pd_src;
static const int    *pd_i1, *pd_i2;  // the pairs' samples, 0-based
static int           pd_P, pd_test, pd_np;
static const double *pd_probs;       // NULL: no gfc
static double       *pd_buf;         // per thread: pd_doubles()
static double       *pd_out;         // m x 8

static size_t pd_doubles (int n, int P) {
  return (size_t) n + 1 + 5 * ((size_t) P + 1) + mi_signrank_wlen(P);
}

static void *pd_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = pd_src.n, m = pd_src.m, P = pd_P;

  double *buf  = pd_buf + (size_t) thread_i * pd_doubles(n, P);
  double *a    = buf + n + 1;            // side 1's value of each pair
  double *b    = a + P + 1;              // side 2's
  double *d    = b + P + 1;              // their differences
  double *t2   = d + P + 1;              // 2 (P + 1): work
  double *work = t2 + 2 * ((size_t) P + 1);

  for (int c = thread_i; c < m; c += n_threads) {

    const double *y = ysrc_column(&pd_src, c, buf);

    // The complete pairs.
    int k = 0;
    for (int p = 0; p < P; p++) {
      double ya = y[pd_i1[p]], yb = y[pd_i2[p]];
      if (mi_isnan(ya) || mi_isnan(yb)) continue;
      a[k] = ya;
      b[k] = yb;
      d[k] = ya - yb;
      k++;
    }

    double *out = pd_out + c;
    for (int j = 0; j < 8; j++) out[(size_t) m * j] = NAN;
    out[0] = k;

    // The mean of both sides' values (side 1's first).
    memcpy(t2, a, (size_t) k * sizeof(double));
    memcpy(t2 + k, b, (size_t) k * sizeof(double));
    out[(size_t) m * 6] = k ? mi_mean(t2, (size_t) (2 * k), 0) : NAN;

    if (pd_test == 2) {
      out[(size_t) m]     = k ? mi_mean(d, (size_t) k, 0) : NAN;
      out[(size_t) m * 2] = r_var(d, k);
      out[(size_t) m * 3] = k ? mi_mean(a, (size_t) k, 0) : NAN;
      out[(size_t) m * 4] = k ? mi_mean(b, (size_t) k, 0) : NAN;
      continue;
    }

    mi_test_t t;
    mi_signrank_test(a, b, k, 0, 1, 1, MI_TWO_SIDED, work, &t);
    out[(size_t) m]     = t.statistic;
    out[(size_t) m * 2] = t.p_value;
    out[(size_t) m * 3] = t.exact && !t.tied;
    out[(size_t) m * 4] = k ? mi_median(d, k, 0, t2) : NAN;
    out[(size_t) m * 5] = t.ties;

    if (pd_probs) {
      qsort(a, (size_t) k, sizeof(double), cmp_dbl);
      qsort(b, (size_t) k, sizeof(double), cmp_dbl);
      out[(size_t) m * 7] = gfc_value(a, k, b, k, pd_probs, pd_np);
    }
  }

  return NULL;
}


//======================================================
// src: the columns. i1, i2 (P): the samples (0-based) of
// each pair, side 1's and side 2's. test: 1 signed rank,
// 2 paired t. probs: the gfc's np quantiles, or NULL.
// Fills out, m x 8, column 0 the number of complete pairs k; then
//   signed rank: 1 V, 2 its p-value, 3 whether that is
//     exact and there are neither ties nor zeros, 4 the
//     median difference, 5 the differences' ties (the sum
//     of t^3 - t), 6 the mean of both sides' values, 7 the
//     gfc;
//   paired t: 1 the mean difference, 2 its variance, 3-4
//     each side's mean, 6 the mean of both.
//======================================================
void paired_tests(
    const ysrc_t *src, const int *i1, const int *i2, int P, int test,
    const double *probs, int np, int n_thr, double *out ) {

  pd_src = *src;
  int n = pd_src.n, m = pd_src.m;

  for (int p = 0; p < P; p++) {
    int u = i1[p], v = i2[p];
    if (u < 0 || u >= n || v < 0 || v >= n) mi_error("A pair's sample is out of range.");  // # nocov
  }

  int nt = threads_for(n_thr, (double) m * (n + 4.0 * P) * 30, 1e6);

  pd_i1    = i1;
  pd_i2    = i2;
  pd_P     = P;
  pd_test  = test;
  pd_probs = probs;
  pd_np    = probs ? np : 0;
  pd_out   = out;
  pd_buf   = (double *) mi_alloc((size_t) nt * pd_doubles(n, P), sizeof(double));

  run_parallel(pd_worker, nt, m < 100 ? 100 : m);
}

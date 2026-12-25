// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The two-group tests of many columns at once (two_sample.h). Ported from
// mieco's own R code (MIT, the owner's), operation by operation, so that the
// numbers are the same bits: two_sample_stats(), alpha_hodges_lehmann(),
// paired_t_values(), strat_values(), paired_hodges_lehmann(),
// signrank_ci_rank(), alpha_adjust() and kw_stat() of R/alpha_tests.r;
// da_ttest_values() and wilcox_ci_rank() of R/da_tests.r.

#include "two_sample.h"
#include "alpha_tests.h"
#include "da_tests.h"
#include "stats.h"
#include "wilcox_dist.h"

static double *numbers (int m) { return (double *) mi_alloc((size_t) m + 1, sizeof(double)); }

static void start (mi_two_sample_t *r, int m) {
  r->m = m;
  double **all[] = { &r->n1, &r->n2, &r->mean1, &r->mean2, &r->diff, &r->w, &r->auc, &r->median_diff, &r->shift, &r->ci_lower,
                     &r->ci_upper, &r->stat, &r->dof, &r->sd, &r->cohen_d, &r->p_value, &r->mean };
  for (size_t k = 0; k < sizeof(all) / sizeof(all[0]); k++) {
    *all[k] = numbers(m);
    for (int j = 0; j < m; j++) (*all[k])[j] = NAN;
  }
}


//======================================================
// t-tests.
//======================================================
static void keep_t (const mi_test_t *t, int j, mi_two_sample_t *r) {
  r->stat[j]     = t->statistic;
  r->dof[j]      = t->df;
  r->p_value[j]  = t->p_value;
  r->ci_lower[j] = t->conf[0];
  r->ci_upper[j] = t->conf[1];
}

void mi_t_unpaired (const da_table_t *tab, const int *side, int var_equal, double conf_level, int n_thr, mi_two_sample_t *r) {
  int     m   = tab->D;
  double *res = (double *) mi_alloc((size_t) m * 9 + 1, sizeof(double));
#define RES(c) res[(size_t) m * (c) + (size_t) j]
  da_tests(tab, side, 2, n_thr, res);
  start(r, m);
  for (int j = 0; j < m; j++) {
    double    m1 = RES(0), m2 = RES(1);
    mi_test_t t;
    mi_t_test2(m1, RES(2), RES(4), m2, RES(3), RES(5), 0, var_equal, MI_TWO_SIDED, conf_level, &t);
    keep_t(&t, j, r);
    if (mi_isnan(r->stat[j])) r->dof[j] = NAN;
    double q1 = m1 > 1 ? (m1 - 1) * RES(4) : 0, q2 = m2 > 1 ? (m2 - 1) * RES(5) : 0;
    r->sd[j]      = m1 + m2 > 2 ? sqrt((q1 + q2) / (m1 + m2 - 2)) : NAN;
    r->n1[j]      = m1;
    r->n2[j]      = m2;
    r->mean1[j]   = RES(2);
    r->mean2[j]   = RES(3);
    r->diff[j]    = RES(2) - RES(3);
    r->cohen_d[j] = r->diff[j] / r->sd[j];
    r->mean[j]    = RES(6);
  }
}

void mi_t_paired (const ysrc_t *src, const int *i1, const int *i2, int pairs, double conf_level, int n_thr, mi_two_sample_t *r) {
  int     m   = src->m;
  double *res = (double *) mi_alloc((size_t) m * 8 + 1, sizeof(double));
  paired_tests(src, i1, i2, pairs, 2, NULL, 0, n_thr, res);
  start(r, m);
  for (int j = 0; j < m; j++) {
    mi_test_t t;
    mi_t_test1(RES(0), RES(1), RES(2), 0, MI_TWO_SIDED, conf_level, &t);
    keep_t(&t, j, r);
    r->n1[j]      = RES(0);
    r->diff[j]    = RES(1);
    r->sd[j]      = sqrt(RES(2));
    r->mean1[j]   = RES(3);
    r->mean2[j]   = RES(4);
    r->cohen_d[j] = r->diff[j] / r->sd[j];
    r->mean[j]    = RES(6);
  }
}


//======================================================
// The intervals of the rank tests: which of the sorted
// differences (or Walsh averages) are their ends.
//======================================================

// The smallest q whose P(W <= q) reaches a2, and one more when it is a2
// itself, both to 10 eps.
static double ci_rank (const double *p, size_t n, double a2) {
  double   eps = 10 * DBL_EPSILON;
  mi_sum_t s   = { 0, 0 };
  size_t   q   = 0;
  double   cdf = 0;
  for (; q < n; q++) {
    mi_sum_add(&s, p[q]);
    cdf = mi_sum_get(s);
    if (cdf >= a2 - eps) break;
  }
  return (double) q + (cdf <= a2 + eps);
}

double mi_ranksum_ci_rank (double a2, int m, int n) {
  size_t  len = (size_t) m * (size_t) n + 1;
  double *p   = (double *) mi_alloc(len, sizeof(double));
  wilcox_dist(1, &m, &n, wilcox_dist_max(1, &m, &n), &p);
  return ci_rank(p, len, a2);
}

double mi_signrank_ci_rank (double a2, int n) {
  size_t  len = (size_t) n * ((size_t) n + 1) / 2 + 1;
  double *p   = (double *) mi_alloc(len, sizeof(double));
  signrank_dist(1, &n, signrank_dist_max(1, &n), &p);
  return ci_rank(p, len, a2);
}

// The estimate and the ends of ranks `kl` and N + 1 - kl, into r. Where no
// interval reaches the level (rank 0), it is the whole line.
static double *rank_pairs (const double *kl, const double *N, int m) {
  double *k = (double *) mi_alloc(2 * (size_t) m + 1, sizeof(double));
  for (int j = 0; j < m; j++) { k[j] = kl[j]; k[m + j] = N[j] + 1 - kl[j]; }
  return k;
}

static void keep_interval (const double *out, const double *kl, const double *N, mi_two_sample_t *r) {
  int m = r->m;
  for (int j = 0; j < m; j++) {
    int all = !mi_isnan(kl[j]) && kl[j] < 1 && N[j] > 0;
    r->shift[j]    = out[j];
    r->ci_lower[j] = all ? -INFINITY : out[m + j];
    r->ci_upper[j] = all ?  INFINITY : out[2 * (size_t) m + (size_t) j];
  }
}

// alpha_hodges_lehmann()
static void rank_interval (const double *x, int n, const int *side, const char *exact, double conf_level, int n_thr, mi_two_sample_t *r) {

  int     m  = r->m, approx = 0;
  double  a2 = (1 - conf_level) / 2, *kl = numbers(m), *N = numbers(m);
  for (int j = 0; j < m; j++) {
    N[j]  = r->n1[j] * r->n2[j];
    kl[j] = NAN;
    if (exact[j]) {
      int k = 0;   // (Of the same sizes: worked out once.)
      while (k < j && !(exact[k] && r->n1[k] == r->n1[j] && r->n2[k] == r->n2[j])) k++;
      kl[j] = k < j ? kl[k] : mi_ranksum_ci_rank(a2, (int) r->n1[j], (int) r->n2[j]);
    }
    else approx |= N[j] > 0;
  }
  if (approx) {
    double *t[2], *cnt = numbers(m), *sum = numbers(m), z = mi_qnorm(1 - a2, 0, 1, 1, 0);
    int    *on = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    for (int s = 0; s < 2; s++) {
      t[s] = numbers(m);
      for (int i = 0; i < n; i++) on[i] = side[i] == s + 1;
      alpha_ranks(n, m, x, on, 1, n_thr, cnt, sum, t[s]);
    }
    for (int j = 0; j < m; j++) if (!exact[j] && N[j] > 0) {
      double m1 = r->n1[j], m2 = r->n2[j], nt = m1 + m2;
      double sg = sqrt(m1 * m2 / 12 * ((nt + 1) - (t[0][j] + t[1][j]) / (nt * (nt - 1))));
      double k  = ceil(N[j] / 2 - z * sg - 0.5);
      kl[j] = k < N[j] ? k : N[j];
    }
  }
  double *out = (double *) mi_alloc(3 * (size_t) m + 1, sizeof(double));
  alpha_hl(n, m, x, side, rank_pairs(kl, N, m), n_thr, out);
  keep_interval(out, kl, N, r);
}

// paired_hodges_lehmann()
static void walsh_interval (const double *x, int n, const int *i1, const int *i2, int pairs, const char *exact, const double *ties,
                            double conf_level, int n_thr, mi_two_sample_t *r) {
  int     m  = r->m;
  double  a2 = (1 - conf_level) / 2, *kl = numbers(m), *N = numbers(m), z = mi_qnorm(1 - a2, 0, 1, 1, 0);
  for (int j = 0; j < m; j++) {
    double k = r->n1[j];
    N[j]  = k * (k + 1) / 2;
    kl[j] = NAN;
    if (exact[j]) {
      int i = 0;
      while (i < j && !(exact[i] && r->n1[i] == k)) i++;
      kl[j] = i < j ? kl[i] : mi_signrank_ci_rank(a2, (int) k);
    }
    else if (k > 0) {
      double sg = sqrt(k * (k + 1) * (2 * k + 1) / 24 - ties[j] / 48);
      double q  = ceil(N[j] / 2 - z * sg - 0.5);
      kl[j] = q < N[j] ? q : N[j];
    }
  }
  double *out = (double *) mi_alloc(3 * (size_t) m + 1, sizeof(double));
  paired_hl(n, m, x, pairs, i1, i2, rank_pairs(kl, N, m), n_thr, out);
  keep_interval(out, kl, N, r);
}


//======================================================
// Wilcoxon's tests.
//======================================================
void mi_rank_unpaired (const da_table_t *tab, const double *x, const int *side, double conf_level, int n_thr, mi_two_sample_t *r) {
  int     m     = tab->D;
  double *res   = (double *) mi_alloc((size_t) m * 9 + 1, sizeof(double));
  char   *exact = (char *) mi_alloc((size_t) m + 1, 1);
  da_tests(tab, side, 1, n_thr, res);
  start(r, m);
  for (int j = 0; j < m; j++) {
    r->n1[j]          = RES(0);
    r->n2[j]          = RES(1);
    r->w[j]           = RES(2);
    r->auc[j]         = RES(2) / (RES(0) * RES(1));
    r->p_value[j]     = RES(3);
    r->median_diff[j] = RES(4) - RES(5);
    r->mean[j]        = RES(8);
    exact[j]          = RES(6) == 1;
  }
  if (x) rank_interval(x, tab->n, side, exact, conf_level, n_thr, r);
}

void mi_rank_paired (const ysrc_t *src, const double *x, const int *i1, const int *i2, int pairs, double conf_level, int n_thr, mi_two_sample_t *r) {
  int     m     = src->m;
  double *res   = (double *) mi_alloc((size_t) m * 8 + 1, sizeof(double)), *ties = numbers(m);
  char   *exact = (char *) mi_alloc((size_t) m + 1, 1);
  paired_tests(src, i1, i2, pairs, 1, NULL, 0, n_thr, res);
  start(r, m);
  for (int j = 0; j < m; j++) {
    r->n1[j]          = RES(0);
    r->w[j]           = RES(1);
    r->p_value[j]     = RES(2);
    r->median_diff[j] = RES(4);
    r->mean[j]        = RES(6);
    exact[j]          = RES(3) == 1;
    ties[j]           = RES(5);
  }
  if (x) walsh_interval(x, src->n, i1, i2, pairs, exact, ties, conf_level, n_thr, r);
}

void mi_rank_strata (const ysrc_t *src, const int *side, const int *block, int method, int n_thr, mi_two_sample_t *r) {
  int     m   = src->m;
  double *res = (double *) mi_alloc((size_t) m * 10 + 1, sizeof(double));
  strat_tests(src, side, block, method, n_thr, res);
  start(r, m);
  for (int j = 0; j < m; j++) {
    r->n1[j]          = RES(0);
    r->n2[j]          = RES(1);
    r->w[j]           = RES(2);
    r->stat[j]        = RES(3);
    r->p_value[j]     = RES(4);
    r->auc[j]         = RES(5) / RES(6);
    r->median_diff[j] = RES(7) - RES(8);
    r->mean[j]        = RES(9);
  }
#undef RES
}


//======================================================
// Shared with other tests.
//======================================================
typedef struct { int by, at; } family_t;

static int cmp_family (const void *a, const void *b) {
  const family_t *x = (const family_t *) a, *y = (const family_t *) b;
  if (x->by != y->by) return x->by < y->by ? -1 : 1;
  return (x->at > y->at) - (x->at < y->at);
}

void mi_adjust_by (const double *p, const int *by, int n, const char *method, double *out) {
  int       code = mi_p_adjust_method(method), m = 0;
  family_t *f    = (family_t *) mi_alloc((size_t) n + 1, sizeof(family_t));
  double   *q    = numbers(n), *work = (double *) mi_alloc(mi_p_adjust_wlen(n), sizeof(double));
  for (int i = 0; i < n; i++) {
    out[i] = p[i];
    if (!mi_isnan(p[i])) { f[m].by = by[i]; f[m++].at = i; }
  }
  qsort(f, (size_t) m, sizeof(family_t), cmp_family);
  for (int a = 0, b; a < m; a = b) {
    for (b = a; b < m && f[b].by == f[a].by; b++) q[b - a] = p[f[b].at];
    mi_p_adjust(q, b - a, code, b - a, q, work);
    for (int k = a; k < b; k++) out[f[k].at] = q[k - a];
  }
}

void mi_kruskal_h (int m, int G, const double *cnt, const double *sum, const double *ties, double *n, double *k, double *h, double *p) {
  for (int j = 0; j < m; j++) {
    double   N = 0, K = 0;
    mi_sum_t S = { 0, 0 };
    for (int g = 0; g < G; g++) {
      double c = cnt[(size_t) g * (size_t) m + (size_t) j], s = sum[(size_t) g * (size_t) m + (size_t) j];
      N += c;
      K += c > 0;
      if (c > 0) mi_sum_add(&S, s * s / c);
    }
    n[j] = N;
    k[j] = K;
    h[j] = K < 2 ? NAN : (12 * mi_sum_get(S) / (N * (N + 1)) - 3 * (N + 1)) / (1 - ties[j] / (N * N * N - N));
    p[j] = mi_pchisq(h[j], K - 1, 0, 0);
  }
}

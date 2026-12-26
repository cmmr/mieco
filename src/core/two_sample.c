// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The two-group tests of many columns at once (two_sample.h). Ported from
// mieco's own R code (MIT, the owner's), operation by operation, so that the
// numbers are the same bits: two_sample_stats(), alpha_hodges_lehmann(),
// paired_t_values(), strat_values(), paired_hodges_lehmann(),
// signrank_ci_rank(), alpha_adjust(), kw_stat(), two_sample_mode(),
// paired_index(), strata_index() and two_sample_name() of R/alpha_tests.r;
// da_ttest_values() and wilcox_ci_rank() of R/da_tests.r.

#include "two_sample.h"
#include "alpha_tests.h"
#include "da_tests.h"
#include "stats.h"
#include "wilcox_dist.h"

//======================================================
// Which test the arguments ask for, and its samples.
//======================================================
const char *const MI_STRATA_METHODS[] = { "coin", "within", "van_elteren" };

// two_sample_mode(): which test the arguments ask for.
int mi_two_sample_mode (const mi_frame_t *f, int *method) {

  const mi_node *subjects = mi_frame_value(f, "subjects"), *strata = mi_frame_value(f, "strata"), *sm = mi_frame_value(f, "strata_method");
  int by_subject = subjects && subjects->type != MI_T_NULL, by_stratum = strata && strata->type != MI_T_NULL;
  if (by_subject && by_stratum)
    mi_input_error(NULL, NULL, "Give `subjects` (a paired test) or `strata` (a stratified test), not both: neither test takes the other.");

  *method = 0;
  if (sm) {
    static const char *const BAD = "`strata_method` must be 'coin', 'within' or 'van_elteren'.";
    if (sm->type != MI_T_STRING || !sm->n || mi_any_missing(sm)) mi_input_error("strata_method", NULL, "%s", BAD);
    // The start of one of the names will do.
    char  *s   = (char *) mi_text("%s", sm->v.s[0]);
    int    hit = -1;
    size_t len = strlen(s);
    for (size_t k = 0; k < len; k++) if (s[k] >= 'A' && s[k] <= 'Z') s[k] = (char) (s[k] - 'A' + 'a');
    for (int k = 0; k < 3 && len; k++) if (strncmp(MI_STRATA_METHODS[k], s, len) == 0) hit = k;
    if (hit < 0) mi_input_error("strata_method", NULL, "%s", BAD);
    if (mi_given(f, "strata_method") && !by_stratum) mi_input_error("strata_method", NULL, "`strata_method` is only used with `strata`.");
    *method = hit;
  }
  return by_subject ? MI_PAIRED : by_stratum ? MI_STRATA : MI_UNPAIRED;
}

// The label of a comparison's second side, for messages (NULL: all others).
static const char *side_label (const char *g2) { return g2 ? mi_text("\"%s\"", g2) : "the other groups"; }

// paired_index(): each subject with a sample on each side, in the subjects'
// order: the samples i1 and i2, from 0. Returns how many.
int mi_paired_index (const int *side, const mi_factor_t *subj, const char *g1, const char *g2, int *i1, int *i2) {

  int K = subj->n_levels, *at[2], P = 0, lone = 0;
  for (int s = 0; s < 2; s++) {
    at[s] = (int *) mi_alloc((size_t) K + 1, sizeof(int));
    for (int k = 0; k < K; k++) at[s][k] = -1;
    for (int i = 0; i < subj->n; i++) if (side[i] == s + 1 && subj->code[i] >= 0) {
      int k = subj->code[i];
      if (at[s][k] >= 0)
        mi_input_error("subjects", NULL, "Subject \"%s\" has more than one sample in %s: a paired test takes one sample per subject in each group.",
                       subj->levels[k], s == 0 ? mi_text("\"%s\"", g1) : side_label(g2));
      at[s][k] = i;
    }
  }
  for (int k = 0; k < K; k++) {
    if (at[0][k] >= 0 && at[1][k] >= 0) { i1[P] = at[0][k]; i2[P++] = at[1][k]; }
    else lone += at[0][k] >= 0 || at[1][k] >= 0;
  }
  if (lone)
    mi_note("%d subject%s with a sample in only one of \"%s\" and %s %s left out of the paired test.", lone, lone > 1 ? "s" : "", g1, side_label(g2),
            lone > 1 ? "were" : "was");
  if (!P)
    mi_input_error("subjects", NULL, "No subject has a sample in both \"%s\" and %s: a paired test needs subjects sampled in both groups.", g1, side_label(g2));
  return P;
}

// strata_index(): the strata with samples of one side alone are counted in a
// message.
void mi_strata_check (const int *side, const mi_factor_t *strata, const char *g1, const char *g2) {
  int  K = strata->n_levels, lone = 0, both = 0;
  char *has = (char *) mi_alloc((size_t) K + 1, 1);
  memset(has, 0, (size_t) K + 1);
  for (int i = 0; i < strata->n; i++) if (side[i] && strata->code[i] >= 0) has[strata->code[i]] |= (char) side[i];
  for (int k = 0; k < K; k++) { both += has[k] == 3; lone += has[k] == 1 || has[k] == 2; }
  if (lone)
    mi_note("%d strat%s with samples of only one of \"%s\" and %s %s left out of the stratified test.", lone, lone > 1 ? "a" : "um", g1, side_label(g2),
            lone > 1 ? "were" : "was");
  if (!both)
    mi_input_error("strata", NULL, "No stratum has samples of both \"%s\" and %s: a stratified test compares the groups within strata.", g1, side_label(g2));
}

const char *mi_two_sample_name (int ttest, int mode, int method) {
  static const char *const STRATIFIED[] = { "Stratified Wilcoxon Rank-Sum Test", "Stratified Wilcoxon Rank-Sum Test (Ranks Within Strata)", "van Elteren Test" };
  if (mode == MI_PAIRED) return ttest ? "Paired t-test" : "Wilcoxon Signed-Rank Test";
  return mode == MI_STRATA ? STRATIFIED[method] : NULL;
}


//======================================================
// The numbers.
//======================================================
static double *numbers (int m) { return (double *) mi_alloc((size_t) m + 1, sizeof(double)); }

static void start (mi_two_sample_t *r, int m) {
  r->m = m;
  double **all[] = { &r->n1, &r->n2, &r->mean1, &r->mean2, &r->diff, &r->w, &r->auc, &r->median_diff, &r->shift, &r->ci_lower,
                     &r->ci_upper, &r->stat, &r->dof, &r->sd, &r->cohen_d, &r->p_value, &r->mean, &r->gfc };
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

void mi_rank_paired (const ysrc_t *src, const double *x, const int *i1, const int *i2, int pairs, const double *probs, int np,
                     double conf_level, int n_thr, mi_two_sample_t *r) {
  int     m     = src->m;
  double *res   = (double *) mi_alloc((size_t) m * 8 + 1, sizeof(double)), *ties = numbers(m);
  char   *exact = (char *) mi_alloc((size_t) m + 1, 1);
  paired_tests(src, i1, i2, pairs, 1, probs, np, n_thr, res);
  start(r, m);
  for (int j = 0; j < m; j++) {
    r->n1[j]          = RES(0);
    r->w[j]           = RES(1);
    r->p_value[j]     = RES(2);
    r->median_diff[j] = RES(4);
    r->mean[j]        = RES(6);
    r->gfc[j]         = np ? RES(7) : NAN;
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

void mi_sidak (const double *p, int n, double *out) {
  for (int k = 0; k < n; k++) {
    double q = 1 - p[k];
    out[k] = mi_isnan(q) ? MI_NA_REAL : 1 - (n == 1 ? q : n == 2 ? q * q : pow(q, n));
  }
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
    if (code < 0) mi_sidak(q, b - a, q); else mi_p_adjust(q, b - a, code, b - a, q, work);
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

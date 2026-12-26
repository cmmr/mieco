// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// fastancom() and ancom() by name (plans/core_call.md, "Family B6, as built").
// Ported from mieco's own R code (MIT, the owner's): R/fastancom.r, and R/ancom.r,
// whose cutoff follows scikit-bio's (BSD-3; its notice is in ancom.c). The
// numbers are fastancom.c's and ancom.c's.

#include "da_model.h"
#include "call.h"
#include "ancom.h"
#include "da_tests.h"
#include "dist.h"
#include "fastancom.h"
#include "linalg.h"
#include "stats.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }

static double share_above (const double *W, int D, double cut, int strict) {
  int n = 0;
  for (int j = 0; j < D; j++) n += strict ? W[j] > cut : W[j] >= cut;
  return (double) n / D;
}


//======================================================
// fastancom() (fastancom_fit()).
//======================================================

// fastancom_detect(): the original ANCOM's empirical cutoff (Mandal et al.
// 2015), as fastANCOM applies it: the smallest W detected, or NaN when nothing
// is (fewer than 10 features, or max(W) / D below 0.26).
static double detect (const double *W, int D) {
  double most = -INFINITY, pc[5], cut[5], del[4], up = INFINITY;
  for (int j = 0; j < D; j++) if (W[j] > most) most = W[j];
  most /= D;
  if (D < 10 || !(most >= 0.26)) return NAN;
  static const double STEP[] = { 0.05, 0.10, 0.15, 0.20, 0.25 };
  for (int k = 0; k < 5; k++) { cut[k] = most - STEP[k]; pc[k] = share_above(W, D, D * cut[k], 0); }
  for (int k = 0; k < 4; k++) del[k] = fabs(pc[k + 1] - pc[k]);
  int    late = del[1] < 0.02 && del[2] < 0.02;
  double nu   = late ? cut[del[0] >= 0.02] : cut[del[1] >= 0.02 && del[2] < 0.02 && del[3] < 0.02 ? 2 : 3];
  for (int j = 0; j < D; j++) if (W[j] >= nu * D && W[j] < up) up = W[j];
  return up;
}

// One comparison for the term of interest (fastancom_comparisons()).
typedef struct { const char *name; int q; double *L; } comparison_t;

static comparison_t *add_comparison (comparison_t *c, const char *name, int P, int q) {
  c->name = name;
  c->q    = q;
  c->L    = doubles((size_t) P * (size_t) q);
  for (int i = 0; i < P * q; i++) c->L[i] = 0;
  return c;
}

static mi_node *run_fastancom (const mi_node *args) {

  mi_frame_t    f;
  mi_da_input_t in;
  mi_da_model_t m;
  mi_da_rows_t  r;
  double        ref_rate, pc0;
  mi_frame_begin(&f, "fastancom", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);
  mi_zeros_arg(&f);
  if (!mi_is_auto(mi_frame_value(&f, "pseudocount")))
    MI_DA_NUMBER(&f, "pseudocount", pc0, mi_isfinite(pc0) && pc0 >= 0, "`pseudocount` must be \"auto\" or a single non-negative number.");
  mi_da_log_input(&f, "fastANCOM", 1, &in);
  size_t        n_vals, nonzero = 0;
  const double *vals = mi_table_values(&f.counts, &n_vals);
  for (size_t k = 0; k < n_vals; k++) nonzero += vals[k] != 0;
  if (f.pseudocount == 0 && nonzero < (size_t) in.n * (size_t) in.D)
    mi_input_error("counts", NULL, "`counts` has zeros, and `pseudocount = 0` leaves their logs undefined.");
  in.alpha = mi_da_fraction(&f, "alpha");
  double detect_rate = mi_da_fraction(&f, "detect_rate");
  MI_DA_NUMBER(&f, "ref_rate", ref_rate, ref_rate > 0 && ref_rate <= 0.5, "`ref_rate` must be a single number above 0 and at most 0.5.");
  in.p_adjust = mi_pairwise_method(&f, 1, 1);


  //--------------------------------------------------------
  // The design and the term of interest.
  //--------------------------------------------------------
  mi_da_formula(&f, 0, &m);
  mi_da_model(&f, &in, "fastANCOM", 0, &m);
  if (m.lm.d.deficient)
    mi_input_error("formula", NULL, "The design is rank deficient: some of its columns are combinations of others. Remove the redundant terms from `formula`.");
  if (m.intercept < 0)
    mi_input_error("formula", NULL, "fastANCOM needs a model with an intercept: `formula` must not remove it (`- 1` or `+ 0`).");
  const mi_terms_t *t = &m.lm.d.terms;
  const char      **labels = (const char **) mi_alloc((size_t) t->n_terms + 1, sizeof(char *));
  int               P = m.P, D = in.D, n = in.n, which = -1, q = 0, C = 0, *col = (int *) mi_alloc((size_t) P + 1, sizeof(int));
  for (int k = 0; k < t->n_terms; k++) {   // (Without backticks.)
    char *s = (char *) mi_text("%s", t->terms[k].label), *o = s;
    for (const char *c = s; *c; c++) if (*c != '`') *o++ = *c;
    *o = '\0';
    labels[k] = s;
  }
  if (!t->n_terms) mi_input_error("formula", NULL, "`formula` must have at least one term besides the intercept.");
  if (!m.lm.groups) {
    const char **own = (const char **) mi_alloc((size_t) t->n_terms + 1, sizeof(char *));
    for (int k = 0; k < t->n_terms; k++) own[k] = t->terms[k].label;
    if (t->n_terms != 1)
      mi_input_error("groups", NULL, "`groups` is required when `formula` has more than one term: give the term of interest, one of %s.", mi_name_list(own, t->n_terms));
    m.lm.groups = labels[0];
  }
  for (int k = t->n_terms - 1; k >= 0; k--) if (strcmp(labels[k], m.lm.groups) == 0) which = k + 1;
  for (int j = 0; j < P; j++) if (m.lm.d.x.assign[j] == which) col[q++] = j;

  // The comparisons. One column: itself. A factor of more than two levels: the
  // global test of its columns, each column (a level against the reference),
  // then each other pair of levels. Others: the global test only.
  const mi_node *lev = mi_node_get(mi_node_attr(m.node, "xlevels"), m.lm.groups);
  comparison_t  *cmp = (comparison_t *) mi_alloc((size_t) (q * (q + 1) / 2 + 2), sizeof(comparison_t));
  if (q == 1) add_comparison(&cmp[C++], m.columns[col[0]], P, 1)->L[col[0]] = 1;
  else {
    double *L = add_comparison(&cmp[C++], m.lm.groups, P, q)->L;
    for (int k = 0; k < q; k++) L[col[k] + k * P] = 1;
    if (lev && lev->n == (size_t) q + 1) {
      for (int k = 0; k < q; k++) add_comparison(&cmp[C++], m.columns[col[k]], P, 1)->L[col[k]] = 1;
      for (int a = 0; a < q; a++) for (int b = a + 1; b < q; b++) {
        L = add_comparison(&cmp[C++], mi_text("%s - %s", m.columns[col[b]], m.columns[col[a]]), P, 1)->L;
        L[col[b]] = 1;
        L[col[a]] = -1;
      }
    }
  }

  // Each comparison's inverse covariance factor and F critical value.
  la_qr_t q0;
  int     at, dof = n - P;
  double *V = doubles((size_t) P * (size_t) P), *xtxi = doubles((size_t) P * (size_t) P), *crit = doubles((size_t) C), rcond;
  const double **Ls = (const double **) mi_alloc((size_t) C, sizeof(double *)), **As = (const double **) mi_alloc((size_t) C, sizeof(double *));
  int           *qs = (int *) mi_alloc((size_t) C, sizeof(int)), **ref = (int **) mi_alloc((size_t) C, sizeof(int *));
  la_qr_new(&q0, m.X, n, P, 1e-7);
  la_chol2inv(q0.qr, n, P, V, &at);
  for (int a = 0; a < P; a++) for (int b = 0; b < P; b++) xtxi[q0.pivot[a] + q0.pivot[b] * P] = V[a + b * P];
  double x    = ref_rate * D;     // (The count of 1:x, whose `:` adds a fuzz.)
  int    nref = (int) (fabs(x - 1) + 1e-10) + 1;
  if (nref > D) nref = D;
  for (int c = 0; c < C; c++) {
    int     k = cmp[c].q;
    double *XL = doubles((size_t) P * (size_t) k), *W = doubles((size_t) k * (size_t) k), *A = doubles((size_t) k * (size_t) k);
    la_matmul(xtxi, P, P, cmp[c].L, k, XL);
    la_crossprod(cmp[c].L, P, k, XL, k, W);
    la_inverse(W, k, DBL_EPSILON, A, &rcond, &at);
    Ls[c]   = cmp[c].L;
    As[c]   = A;
    qs[c]   = k;
    crit[c] = mi_qf(1 - in.alpha, k, dof, 1, 0);
    ref[c]  = (int *) mi_alloc((size_t) nref, sizeof(int));
  }

  size_t     M = (size_t) D * (size_t) C;
  double    *coef = doubles((size_t) D * (size_t) P), *est = doubles(M), *se = doubles(M), *stat = doubles(M), *mean = doubles((size_t) D), *p = doubles(M), *padj = doubles(M);
  double    *Wd = doubles((size_t) D), *cut = doubles((size_t) C);
  int       *W = (int *) mi_alloc(M + 1, sizeof(int));
  da_table_t tab;
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&f.counts, f.margin), NORM_NONE, 0, f.cpus, &tab);
  free_all();
  fastancom_fit(&tab, f.pseudocount, m.X, P, m.intercept, C, qs, Ls, As, crit, nref, f.cpus, coef, W, est, se, stat, ref, mean);

  // p-values and decisions (fastancom_reject()): W >= detect_rate * D, or
  // detected by ANCOM's cutoff with W >= D / 2.
  mi_node     *wide = mi_node_new(mi_result_pool(), MI_T_INTEGER, M), *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, M);
  mi_node     *refs = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) C);
  const char **names = (const char **) mi_alloc((size_t) C + 1, sizeof(char *)), **of = (const char **) mi_alloc((size_t) nref + 1, sizeof(char *));
  double       thr = detect_rate * D;
  for (int c = 0; c < C; c++) {
    size_t o = (size_t) c * (size_t) D;
    for (int j = 0; j < D; j++) Wd[j] = W[o + (size_t) j];
    double up = detect(Wd, D);
    cut[c]   = thr;
    names[c] = cmp[c].name;
    if (!mi_isnan(up)) { double b = up > 0.5 * D ? up : 0.5 * D; if (b < thr) cut[c] = b; }
    for (int j = 0; j < D; j++) {
      size_t i = o + (size_t) j, e = (size_t) j * (size_t) C + (size_t) c;
      p[i]           = cmp[c].q == 1 ? 2 * mi_pt(-fabs(stat[i]), dof, 1, 0) : mi_pf(stat[i], cmp[c].q, dof, 0, 0);
      wide->v.i[e]   = W[i];
      reject->v.i[e] = Wd[j] >= thr || (!mi_isnan(up) && Wd[j] >= up && Wd[j] >= 0.5 * D);
    }
    for (int k = 0; k < nref; k++) of[k] = in.features[ref[c][k] - 1];
    refs->v.list[c] = mi_strings(of, nref);
  }
  mi_adjust_runs(p, C, D, D, 1, in.p_adjust, padj);

  mi_da_rows(&r, &in, names, C);
  mi_node *out = r.df;
  mi_da_add(&r, "log2_fc",    est);
  mi_da_add(&r, "se",         se);
  mi_da_add(&r, "statistic",  stat);
  mi_df_add(out, "w",         wide);
  mi_da_add(&r, "p_value",    p);
  mi_da_add(&r, "p_adjusted", padj);
  mi_df_add(out, "reject",    reject);
  mi_df_built(out);
  mi_set(refs, "names", mi_strings(names, C));
#define SET(name, value) mi_set(out, name, value)
  mi_da_set_model(&f, out, &m);
  SET("alpha",       mi_dbl(in.alpha));
  SET("detect_rate", mi_dbl(detect_rate));
  SET("ref_rate",    mi_dbl(ref_rate));
  SET("p_adjust",    mi_string(in.p_adjust));
  SET("pseudocount", mi_dbl(f.pseudocount));
  SET("log_base",    mi_dbl(2));
  SET("dof",         mi_int(dof));
  SET("cutoff",      mi_named_dbls(cut, C, names));
  SET("reference",   refs);
  SET("coef",        mi_matrix(coef, D, P, mi_strings(in.features, D), mi_strings(m.columns, P)));
  SET("mean",        mi_da_by_feature(mean, &in));
  SET("n_samples",   mi_int(n));
  mi_da_end(&f, out, f.fn, NULL);
  return out;
}


//======================================================
// ancom() (ancom_fit()).
//======================================================
static mi_node *run_ancom (const mi_node *args) {

  static const char *const METHODS[] = { "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none" };
  static const int         CODES[] = { 2, -1, -1, 1, 3, 4, 3, 0 };   // of ancom_pairs()
  static const char *const SIG[] = { "anova", "kruskal" };
  mi_frame_t    f;
  mi_da_input_t in;
  mi_da_rows_t  r;
  mi_variable_t v;
  mi_factor_t   g;
  mi_frame_begin(&f, "ancom", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_zeros_arg(&f);
  mi_da_log_input(&f, "ANCOM", 0, &in);
  in.alpha = mi_da_fraction(&f, "alpha");
  double tau = mi_da_fraction(&f, "tau"), theta = mi_da_fraction(&f, "theta");

  // (pairwise_method()'s names, but for those that ANCOM can't adjust by.)
  const mi_node *x = mi_frame_value(&f, "p_adjust"), *s = mi_frame_value(&f, "sig_test");
  int hit = -1, hits = 0, whole = 0, sig = 0;
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && *x->v.s[0]) for (int k = 0; k < 8 && !whole; k++) if (strncmp(x->v.s[0], METHODS[k], strlen(x->v.s[0])) == 0) {
    whole = strcmp(x->v.s[0], METHODS[k]) == 0;
    hits  = whole ? 1 : hits + 1;
    hit   = k;
  }
  if (hits != 1 || CODES[hit] < 0)
    mi_input_error("p_adjust", NULL, "`p_adjust` must be one of 'holm', 'bonferroni', 'BH', 'BY', 'none' (or 'fdr', the same as 'BH').");
  if (hit == 6) hit = 4;
  if (s->type == MI_T_STRING && s->n == 1 && s->v.s[0]) while (sig < 2 && !mi_starts(s->v.s[0], SIG[sig])) sig++;
  else sig = 2;
  if (sig == 2 && s->type == MI_T_STRING && s->n == 1 && s->v.s[0] && strlen(s->v.s[0]) == 8 && mi_starts(s->v.s[0], "f_oneway")) sig = 0;
  if (sig == 2) mi_input_error("sig_test", NULL, "`sig_test` must be 'anova' or 'kruskal'.");

  mi_test_groups(&f, in.samples ? in.samples->v.s : NULL, in.n, "`counts`", &v);
  mi_groups_read(v.values, "groups", &g);
  if (g.n_levels < 2) mi_input_error("groups", NULL, "`groups` must have at least two different values.");
  if (g.n_levels == in.n)
    mi_input_error("groups", NULL, "Every sample is in a group of its own: ANCOM needs replicates within at least one group.");

  int     D = in.D, *W = (int *) mi_alloc((size_t) D + 1, sizeof(int));
  double *by_q = NULL, *Wd = doubles((size_t) D);
  if (CODES[hit] == 4) {   // BY's sum(1 / (1:m)) for a family of m.
    double *inv = doubles((size_t) D);
    by_q = doubles((size_t) D);
    for (int j = 0; j < D; j++) inv[j] = 1.0 / (j + 1);
    mi_cumsum(inv, (size_t) D, by_q);
  }
  init_n_ptrs(20);
  ancom_pairs(mi_table_matrix(&f.counts, f.margin), g.code, g.n_levels, sig + 1, CODES[hit], by_q, in.alpha, f.pseudocount, f.cpus, W, NULL, NULL, NULL);
  free_all();

  // ancom_cutoff(): scikit-bio's choice from the W; NA when the largest is
  // below theta * D.
  double top = 0, nu = MI_NA_REAL, cut[5], prop[5], del[5];
  for (int j = 0; j < D; j++) { Wd[j] = W[j]; if (Wd[j] > top) top = Wd[j]; }
  top /= D;
  if (!(top < theta)) {
    // numpy.linspace(0.05, 0.25, 5): its third value is not 0.15.
    for (int k = 0; k < 5; k++) { cut[k] = top - (k == 4 ? 0.25 : k * ((0.25 - 0.05) / 4) + 0.05); prop[k] = share_above(Wd, D, D * cut[k], 1); }
    for (int k = 0; k < 5; k++) del[k] = k == 4 ? 0 : fabs(prop[k] - prop[k + 1]);
    nu = del[1] < tau && del[2] < tau ? cut[del[0] < tau ? 1 : 2] : cut[del[1] >= tau && del[2] < tau && del[3] < tau ? 3 : 4];
  }
  mi_node *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) D);
  for (int j = 0; j < D; j++) reject->v.i[j] = !mi_isnan(nu) && Wd[j] >= nu * D;

  mi_da_rows(&r, &in, NULL, 1);
  mi_node *out = r.df;
  mi_df_add(out, "W",      mi_ints(W, D));
  mi_df_add(out, "reject", reject);
  mi_df_built(out);
  SET("method",      mi_string(f.fn));
  SET("groups",      mi_strings(g.levels, g.n_levels));
  SET("sig_test",    mi_string(SIG[sig]));
  SET("p_adjust",    mi_string(METHODS[hit]));
  SET("alpha",       mi_dbl(in.alpha));
  SET("tau",         mi_dbl(tau));
  SET("theta",       mi_dbl(theta));
  SET("cutoff",      mi_dbl(nu));
  SET("pseudocount", mi_dbl(f.pseudocount));
  SET("n_samples",   mi_int(in.n));
#undef SET
  mi_da_end(&f, out, f.fn, NULL);
  return out;
}

static const mi_arg_t ARGS_FASTANCOM[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_INT("margin", 1),
  MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("zeros"), MI_ARG_DBL("alpha", 0.05), MI_ARG_DBL("detect_rate", 0.7), MI_ARG_DBL("ref_rate", 0.05),
  MI_ARG_STR("p_adjust", "BH"), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_ANCOM[] = {
  MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("zeros"),
  MI_ARG_DBL("alpha", 0.05), MI_ARG_DBL("tau", 0.02), MI_ARG_DBL("theta", 0.1), MI_ARG_STR("p_adjust", "BH"), MI_ARG_STR("sig_test", "anova"),
  MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_FASTANCOM[] = {
  { "fastancom", run_fastancom, ARGS_FASTANCOM },
  { "ancom",     run_ancom,     ARGS_ANCOM },
  { NULL, NULL, NULL }
};

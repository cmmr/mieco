// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// ancombc(), ancombc2(), their post-hoc tests and structural_zeros() by name
// (plans/core_call.md, "Family B6, as built"). Ported from mieco's R code
// (R/ancombc.r, R/ancombc_posthoc.r), which is itself a port of scikit-bio's
// ancombc() and struc_zero() (BSD-3), derived from the R package ANCOMBC
// (Artistic License 2.0): their notices are in ancombc.c, whose numbers these
// are, and in inst/COPYRIGHTS.

#include "da_model.h"
#include "call.h"
#include "call_tables.h"
#include "ancombc.h"
#include "dist.h"
#include "select.h"

#define EULER 2.71828182845904523536   // exp(1)

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }

#define SET(name, value) mi_set(out, name, value)

// `[[<-` of a data frame puts its class after its other attributes.
static void class_last (mi_node *x) {
  mi_node *cls = mi_node_attr(x, "class");
  mi_node_set_attr(mi_result_pool(), x, "class", NULL);
  mi_node_set_attr(mi_result_pool(), x, "class", cls);
}

// `passed_ss` and `reject_robust`, of the decisions that are the same in every
// fit of the sensitivity analysis.
static void add_passed (mi_node *out, const char *passed) {
  const mi_node *reject = mi_node_get(out, "reject");
  mi_node *a = mi_node_new(mi_result_pool(), MI_T_LOGICAL, reject->n), *b = mi_node_new(mi_result_pool(), MI_T_LOGICAL, reject->n);
  for (size_t i = 0; i < reject->n; i++) { a->v.i[i] = passed[i]; b->v.i[i] = passed[i] && reject->v.i[i]; }
  mi_df_add(out, "passed_ss",     a);
  mi_df_add(out, "reject_robust", b);
  class_last(out);
}

// numpy.nanquantile(x, q), including its form of the interpolation, which
// differs from quantile(type = 7) by a rounding step (np_quantile()).
static double np_quantile (const double *x, int n, double q, double *y) {
  int m = 0;
  for (int i = 0; i < n; i++) if (!mi_isnan(x[i])) y[m++] = x[i];
  if (!m) return NAN;
  sort_values(y, m);
  double at = (m - 1) * q;
  if (at >= m - 1) return y[m - 1];
  int    lo = (int) floor(at);
  double t = at - lo, d = y[lo + 1] - y[lo];
  return t >= 0.5 ? y[lo + 1] - d * (1 - t) : y[lo] + d * t;
}


//======================================================
// `bias_counts` (ancombc_bias_input()): the table that the
// biases come from, read with the `margin` of the call
// (`first`: its frame before `counts` set its own). `kept` marks, among n_kept
// samples, those that the rule for missing metadata left in `counts`, or is NULL.
//======================================================
typedef struct { const mi_node *node; mi_table_t t; int margin, *idx; } bias_t;

static int digits_only (const char *s) {
  for (const char *c = s; *c; c++) if (*c < '0' || *c > '9') return 0;
  return *s != 0;
}

static void read_bias (const mi_frame_t *first, const mi_da_input_t *in, const char *kept, int n_kept, bias_t *b) {

  mi_frame_t f = *first;
  b->node = mi_frame_value(first, "bias_counts");
  mi_table_read(b->node, &b->t);
  if (b->t.form == MI_TABLE_NONE) mi_input_error("bias_counts", NULL, "`bias_counts` must be a valid numeric matrix, with at least one sample and one feature.");
  f.counts = b->t;
  mi_check_arg(&f, "margin");
  b->margin = f.margin;
  const mi_node *x = b->t.values;
  int finite = 1, negative = 0;
  if (x->type != MI_T_DOUBLE && !(x->type == MI_T_INTEGER && mi_is_numeric(x)) && !(x->type == MI_T_LOGICAL && b->t.form == MI_TABLE_DENSE))
    mi_input_error("bias_counts", NULL, "`bias_counts` must be numeric.");
  for (size_t k = 0; k < x->n; k++) {
    finite   &= !mi_is_missing(x, k) && (x->type != MI_T_DOUBLE || mi_isfinite(x->v.d[k]));
    negative |= x->type == MI_T_DOUBLE ? x->v.d[k] < 0 : x->v.i[k] < 0;
  }
  if (!finite)  mi_input_error("bias_counts", NULL, "`bias_counts` must not contain NA, NaN, or infinite values.");
  if (negative) mi_input_error("bias_counts", NULL, "`bias_counts` must not contain negative values.");
  int            D = b->margin == 1 ? b->t.n_cols : b->t.n_rows, n = b->margin == 1 ? b->t.n_rows : b->t.n_cols;
  const mi_node *names = mi_table_names(&b->t, b->margin);
  if (D < 2) mi_input_error("bias_counts", NULL, "`bias_counts` must have at least 2 features for ANCOM-BC2.");

  // By position, the samples that the rule left out of `counts` go too.
  int named = in->samples && names;
  if (named) {
    int *at, all = 1;
    for (int i = 0; i < n; i++) all &= names->v.s[i] && digits_only(names->v.s[i]);
    named = !all || !mi_match_names(in->samples->v.s, in->n, names->v.s, n, &at);
  }
  if (!named && kept && n == n_kept) {
    mi_samples_t s = { b->node, MI_S_TABLE, n, NULL, b->margin, NULL };
    b->node = mi_samples_keep(&s, kept);
    mi_table_read(b->node, &b->t);
    names = mi_table_names(&b->t, b->margin);
    n     = b->margin == 1 ? b->t.n_rows : b->t.n_cols;
  }
  mi_formula_err_t err = { 0 };
  if (mi_match_rows(in->samples ? in->samples->v.s : NULL, in->n, names ? names->v.s : NULL, n, "`counts`", "`bias_counts`", "sample", &b->idx, &err)) mi_formula_raise(&err);
  for (int i = 0; i < in->n; i++) b->idx[i]++;
}


//======================================================
// The sensitivity analysis (ancombc_sensitivity()): the
// same call at each pseudocount.
//======================================================
typedef struct { const char *fn; mi_node *args, *result; } again_t;
static void run_again (void *arg) { again_t *a = (again_t *) arg; a->result = mi_call(a->fn, a->args, mi_result_pool()); }

static void sensitivity (const mi_frame_t *f, mi_node *out, const mi_da_model_t *m, const bias_t *bias, const double *pcs, int n_pcs, mi_names_t *stuck) {

  static const char *const PASSED[] = { "formula", "data", "max_iters", "tol", "alpha", "p_adjust", "var_quantile" };
  size_t   N = mi_node_get(out, "reject")->n;
  char    *passed = (char *) mi_alloc(N + 1, 1);
  mi_node *fits   = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) n_pcs);
  memset(passed, 1, N);
  for (int k = 0; k < n_pcs; k++) {
    mi_node *args = NULL;
    const mi_node *counts = mi_frame_value(f, "counts");
    int            turned = mi_table_turned(counts);
#define ADD(name, value) args = mi_da_with(args, name, value)
    ADD("counts", mi_da_bare_table(counts));
    ADD("margin", turned ? mi_frame_value(f, "margin") : mi_int(f->margin));
    for (int a = 0; a < 7; a++) if (mi_frame_value(f, PASSED[a])) ADD(PASSED[a], a == 1 ? mi_da_bare_table(mi_frame_value(f, "data")) : mi_frame_value(f, PASSED[a]));
    ADD("sensitivity", mi_flag(0));
    ADD("cpus",        mi_int(f->cpus));
    if (bias) {
      mi_node *b = mi_da_bare_table(bias->node);
      mi_node_set_attr(mi_result_pool(), b, ".margin", mi_int(bias->margin));
      ADD("bias_counts", b);
    }
    // (`groups` is the term of interest: `term` with a formula.)
    const mi_node *g = mi_frame_value(f, "groups");
    if (g && g->type != MI_T_NULL) ADD(m->lm.given ? "term" : "groups", g);
    ADD("pseudocount", mi_dbl(pcs[k]));
#undef ADD
    again_t      a = { f->fn, args, NULL };
    mi_outcome_t o;
    int          status = mi_try(run_again, &a, &o);
    if (status == MI_ERROR)       mi_error("%s", o.error.text);
    if (status == MI_INPUT_ERROR) mi_raise(&o.error);
    // The main fit has already warned about its design; which covariates' EMs
    // stopped is said once.
    for (const mi_said_t *s = o.said; s; s = s->next) {
      if (s->is_message) mi_message(&s->message);
      else if (s->warning.cls && strcmp(s->warning.cls, "mieco_not_converged") == 0)
        for (size_t j = 0; j < s->warning.columns->n; j++) mi_names_add(stuck, s->warning.columns->v.s[j]);
    }
    const mi_node *was = mi_node_get(out, "reject"), *now = mi_node_get(a.result, "reject");
    for (size_t i = 0; i < N; i++) passed[i] &= was->v.i[i] == now->v.i[i];
    fits->v.list[k] = a.result;
  }
  add_passed(out, passed);
  mi_set(out, "sensitivity", mi_list(2, "pseudocounts", mi_dbls(pcs, n_pcs), "fits", fits));
}

// ancombc_stopped_warning(): one warning a call for the covariates whose EM
// stopped before it converged, of the fit itself, and of the analysis's fits.
static void stopped_warning (const char *what, const mi_names_t *stuck, const mi_names_t *sens, int max_iters, double tol) {
  mi_names_t more = { NULL, 0, 0 };
  for (int k = 0; k < sens->n; k++) if (mi_names_find(stuck, sens->s[k]) < 0) mi_names_add(&more, sens->s[k]);
  const char *where = "";
#define COVARIATES(x) mi_text("covariate%s %s", (x)->n > 1 ? "s" : "", mi_name_list((x)->s, (x)->n))
  if (stuck->n) where = mi_text("for %s%s", COVARIATES(stuck), sens->n && !more.n ? " (in the sensitivity analysis too)" : "");
  if (more.n)   where = mi_text("%s%sin the sensitivity analysis for %s", where, stuck->n ? ", and " : "", COVARIATES(&more));
#undef COVARIATES
  mi_names_t all = { NULL, 0, 0 };
  for (int k = 0; k < stuck->n; k++) mi_names_add(&all, stuck->s[k]);
  for (int k = 0; k < more.n; k++)   mi_names_add(&all, more.s[k]);
  mi_condition_t c;
  memset(&c, 0, sizeof(c));
  c.cls     = "mieco_not_converged";
  c.columns = mi_strings(all.s, all.n);
  c.text    = mi_text("%s's EM stopped at `max_iters` = %d before it converged, %s. The bias can then be far from the one it was approaching, and `log_fc` and the "
                      "p-values with it. Raise `max_iters` (10000 is usually enough), or raise `tol` (%s) to accept a less exact bias.", what, max_iters, where, mi_format(tol));
  mi_warn(&c);
}


//======================================================
// ancombc() and ancombc2() (ancombc_fit()).
//======================================================
static mi_node *fit (const char *fn, const mi_node *args, int v2) {

  static const double PCS[] = { 0.1, 0.5, 1 };
  mi_frame_t    f, first;
  mi_da_input_t in;
  mi_da_model_t m;
  mi_da_rows_t  r;
  bias_t        bias;
  const char   *what = v2 ? "ANCOM-BC2" : "ANCOM-BC";
  double        pc, iters, tol, quantile = 0;
  mi_frame_begin(&f, fn, args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);
  const mi_node *zeros = mi_frame_value(&f, "zeros"), *of = mi_frame_value(&f, "bias_counts"), *sens;
  int            has_bias = of && of->type != MI_T_NULL;
  if (zeros->type != MI_T_NULL && has_bias)
    mi_input_error("bias_counts", NULL, "`zeros` closes each sample of `counts` to proportions, which puts it on another scale than `bias_counts`: give one of them.");
  mi_zeros_arg(&f);

  // ancombc_zeros(): without zeros, there is nothing for a pseudocount to patch.
  if (zeros->type != MI_T_NULL) {
    sens = mi_frame_value(&f, "sensitivity");
    if (mi_given(&f, "sensitivity") && !(sens->type == MI_T_LOGICAL && sens->n == 1 && sens->v.i[0] == 0))
      mi_input_error("sensitivity", NULL, "`sensitivity` refits with pseudocounts, which `zeros` replaces: give one of them.");
    mi_frame_replace(&f, "sensitivity", mi_flag(0));
  }
  if (v2) MI_DA_NUMBER(&f, "pseudocount", pc, mi_isfinite(pc) && pc >= 0, "`pseudocount` must be a single non-negative number.");
  first = f;
  const char *kept = mi_da_log_input(&f, what, 1, &in);
  if (has_bias) {
    mi_table_t t;
    mi_table_read(mi_frame_value(&first, "counts"), &t);
    read_bias(&first, &in, kept, f.margin == 1 ? t.n_rows : t.n_cols, &bias);
  }
  MI_DA_NUMBER(&f, "max_iters", iters, mi_isfinite(iters) && iters >= 1 && iters == floor(iters) && iters <= INT_MAX, "`max_iters` must be a single positive integer.");
  MI_DA_NUMBER(&f, "tol", tol, mi_isfinite(tol) && tol > 0, "`tol` must be a single positive number.");
  in.alpha = mi_da_fraction(&f, "alpha");
  if (v2) MI_DA_NUMBER(&f, "var_quantile", quantile, quantile >= 0 && quantile <= 1, "`var_quantile` must be a single number between 0 and 1.");
  in.p_adjust = mi_pairwise_method(&f, 1, 1);

  // ancombc_sensitivity_arg()
  sens = mi_frame_value(&f, "sensitivity");
  int           flag = sens->type == MI_T_LOGICAL && sens->n == 1 && sens->v.i[0] != MI_NA_INT ? sens->v.i[0] : -1, n_pcs = 0;
  const double *pcs  = PCS;
  if (flag == 1) n_pcs = 3;
  else if (flag != 0 && sens->type != MI_T_NULL) {
    int ok = mi_is_numeric(sens) && sens->n >= 1;
    pcs   = ok ? mi_doubles(sens) : NULL;
    n_pcs = (int) sens->n;
    for (int k = 0; k < n_pcs && ok; k++) ok = mi_isfinite(pcs[k]) && pcs[k] > 0;
    if (!ok) mi_input_error("sensitivity", NULL, "`sensitivity` must be TRUE, FALSE, or a vector of positive pseudocounts.");
  }

  // The default pseudocounts are on the scale of counts.
  if (flag == 1) {
    size_t        n_vals;
    const double *v = mi_table_values(&f.counts, &n_vals);
    int           whole = 1, other = 1;
    for (size_t k = 0; k < n_vals; k++) whole &= v[k] == nearbyint(v[k]);
    if (whole && has_bias) {
      v = mi_table_values(&bias.t, &n_vals);
      for (size_t k = 0; k < n_vals; k++) other &= v[k] == nearbyint(v[k]);
    }
    if (!whole || !other)
      mi_warning("`%s` are not whole numbers, but the sensitivity analysis's pseudocounts (0.1, 0.5, 1) are on the scale of counts: give `sensitivity` pseudocounts on "
                 "the scale of your data, or `sensitivity = FALSE`.", whole ? "bias_counts" : "counts");
  }


  //--------------------------------------------------------
  // The design, and the fits.
  //--------------------------------------------------------
  mi_da_formula(&f, 0, &m);
  mi_da_model(&f, &in, what, 1, &m);
  int     n = in.n, D = in.D, P = m.P, n_fac = m.lm.d.n_factors;
  size_t  N = (size_t) D * (size_t) P;
  double *Xinv = doubles((size_t) n * (size_t) P), *gsum = doubles((size_t) P);
  int     rank = ancombc_pinv(m.X, n, P, Xinv, gsum);
  const int **factors = (const int **) mi_alloc((size_t) n_fac + 1, sizeof(int *));
  for (int k = 0; k < n_fac; k++) {
    const mi_da_factor_t *g = &m.lm.d.factors[k];
    int *x = ints((size_t) (3 + g->n_levels + n));
    x[0] = g->standard;
    x[1] = g->rebase;
    x[2] = g->n_levels;
    memcpy(x + 3,               g->column, (size_t) g->n_levels * sizeof(int));
    memcpy(x + 3 + g->n_levels, g->code,   (size_t) n * sizeof(int));
    factors[k] = x;
  }
  ancombc_fit_t o;
  memset(&o, 0, sizeof(o));
  o.beta      = doubles(N);
  o.var       = doubles(N);
  o.vcov      = doubles(N * (size_t) P);
  o.rss       = doubles((size_t) D);
  o.mean      = doubles((size_t) D);
  o.bias      = doubles(3 * (size_t) P);
  o.n_iters   = ints((size_t) P);
  o.converged = ints((size_t) P);
  o.n_used    = ints((size_t) P);
  o.theta     = doubles((size_t) n);
  init_n_ptrs(60);
  ecomatrix_t *em  = mi_table_matrix(&f.counts, f.margin), *bem = has_bias ? mi_table_matrix(&bias.t, bias.margin) : NULL;
  const char  *msg = ancombc_fit(em, bem, has_bias ? bias.idx : NULL, f.pseudocount, v2, m.X, P, Xinv, gsum, factors, n_fac, m.intercept, (int) iters, tol, f.cpus, &o);
  if (msg) mi_error("%s", msg);
  free_all();

  mi_names_t bad = { NULL, 0, 0 }, stuck = { NULL, 0, 0 }, sens_stuck = { NULL, 0, 0 };
  for (int p = 0; p < P; p++) { if (!o.n_used[p]) mi_names_add(&bad, m.columns[p]); if (!o.converged[p]) mi_names_add(&stuck, m.columns[p]); }
  if (bad.n)
    mi_input_error(NULL, NULL, "No estimable features remain for covariate %s. Consider a simpler model or a positive `pseudocount`.", mi_name_list(bad.s, bad.n));

  // The biases come from how the features vary around the model: when none does,
  // there is nothing to estimate them from. (R/ancombc.r has the reasons.)
  double *delta_em = o.bias, *var_delta = o.bias + 2 * P, noise = 1;
  int     none = n > P;
  for (size_t i = 0; i < N; i++) if (o.beta[i] * o.beta[i] > noise) noise = o.beta[i] * o.beta[i];
  noise *= 1e-14;
  for (int p = 0; p < P && none; p++) none = mi_isnan(delta_em[p]) || var_delta[p] < noise;
  if (none) {
    const char *table = has_bias ? "bias_counts" : "counts";
    mi_input_error(table, NULL, "No feature of `%s` varies among samples that are alike in the model, apart from the samples' totals, so %s cannot estimate the bias of "
                   "each sample from it. Give a table of measured counts, not one of group means or repeated values.", table, what);
  }


  //--------------------------------------------------------
  // Bias correction, variances, degrees of freedom, and
  // the statistics.
  //--------------------------------------------------------
  double *coef = o.beta, *var = o.var, *dof = NULL, *work = doubles((size_t) D), *lfc = doubles(N), *se = doubles(N), *w = doubles(N), *pv = doubles(N), *padj = doubles(N);
  double *sd = doubles((size_t) D);
  if (v2) dof = doubles((size_t) D);
  for (int j = 0; j < D; j++) {
    int n_obs = o.has_missing ? n - o.n_missing[j] : n, rk = o.has_missing ? o.rank[j] : rank;
    if (v2) dof[j] = o.has_missing ? (n_obs > rk ? n_obs - rk : NAN) : n > P ? n - P : NAN;
    sd[j] = n_obs > rk ? sqrt(o.rss[j] / (n_obs - rk)) : NAN;
  }
  for (int p = 0; p < P; p++) {
    size_t c = (size_t) p * (size_t) D;
    double root = sqrt(var_delta[p]), more = 0;
    for (int j = 0; j < D; j++) {
      if (!v2) coef[c + (size_t) j] -= delta_em[p];
      else { double s = sqrt(var[c + (size_t) j]) + root; var[c + (size_t) j] = s * s; }
    }
    if (v2 && quantile > 0) {
      more = np_quantile(var + c, D, quantile, work);
      for (int j = 0; j < D; j++) var[c + (size_t) j] += more;
    }
    for (int j = 0; j < D; j++) {
      size_t i  = c + (size_t) j;
      int    ok = !o.valid || o.valid[j];
      o.vcov[(size_t) j + (size_t) D * ((size_t) p + (size_t) P * (size_t) p)] = var[i];
      lfc[i] = ok ? coef[i] : NAN;
      se[i]  = ok ? sqrt(var[i]) : NAN;
      w[i]   = lfc[i] / se[i];
      pv[i]  = !ok ? 1 : v2 ? 2 * mi_pt(fabs(w[i]), dof[j], 0, 0) : 2 * mi_pnorm(fabs(w[i]), 0, 1, 0, 0);
    }
  }
  mi_adjust_runs(pv, P, D, D, 1, in.p_adjust, padj);
  mi_da_rows(&r, &in, m.columns, P);
  mi_da_add(&r, "log_fc", lfc);
  mi_da_add(&r, "se",     se);
  mi_da_add(&r, "w",      w);
  mi_da_tests(&r, pv, &in);
  mi_node *out = r.df;
  mi_df_built(out);

  static const char *const BIAS[] = { "delta_em", "delta_wls", "var_delta" };
  mi_node *features = mi_strings(in.features, D), *covs = mi_strings(m.columns, P), *estimable = NULL;
  if (o.valid) {
    estimable = mi_matrix(NULL, D, P, features, covs);
    mi_node *flags = mi_node_new(mi_result_pool(), MI_T_LOGICAL, N);
    for (size_t i = 0; i < N; i++) flags->v.i[i] = o.valid[i % (size_t) D] != 0;
    mi_set(flags, "dim",      mi_node_attr(estimable, "dim"));
    mi_set(flags, "dimnames", mi_node_attr(estimable, "dimnames"));
    estimable = flags;
  }
  SET("method",       mi_string(fn));
  SET("formula",      mi_lm_formula_node(&m.lm));
  SET("term",         m.lm.groups ? mi_string(m.lm.groups) : NULL);
  SET("alpha",        mi_dbl(in.alpha));
  SET("p_adjust",     mi_string(in.p_adjust));
  SET("log_base",     mi_dbl(EULER));
  SET("max_iters",    mi_int((int) iters));
  SET("tol",          mi_dbl(tol));
  SET("var_quantile", v2 ? mi_dbl(quantile) : NULL);
  SET("pseudocount",  mi_dbl(f.pseudocount));
  SET("coef",         mi_matrix(coef, D, P, features, covs));
  SET("var",          mi_matrix(var, D, P, features, covs));
  SET("vcov",         mi_da_covariances(o.vcov, &in, P, m.columns));
  SET("dof",          v2 ? mi_da_by_feature(dof, &in) : NULL);
  SET("estimable",    estimable);
  SET("design",       m.node);
  SET("bias",         mi_matrix(o.bias, P, 3, covs, mi_strings(BIAS, 3)));
  SET("n_iters",      mi_named_ints(o.n_iters, P, m.columns));
  SET("resid_sd",     mi_da_by_feature(mi_da_nan(sd, D), &in));
  SET("mean",         mi_da_by_feature(mi_da_nan(o.mean, D), &in));
  SET("sample_fractions", v2 && o.has_theta ? mi_da_by_sample(o.theta, &in) : NULL);
  SET("n_samples",    mi_int(n));
  mi_da_end(&f, out, "ancombc", NULL);

  if (n_pcs) sensitivity(&f, out, &m, has_bias ? &bias : NULL, pcs, n_pcs, &sens_stuck);
  if (stuck.n || sens_stuck.n) stopped_warning(what, &stuck, &sens_stuck, (int) iters, tol);
  return out;
}


//======================================================
// The post-hoc tests (posthoc_setup()).
//======================================================
typedef struct {
  const mi_frame_t *f;
  const mi_node    *fit, *sens;       // The fit, and its sensitivity analysis or NULL.
  const char       *test, *groups, *p_adjust;
  int               D, k, *valid;     // valid: D, or NULL: all are.
  const char *const *features, **levels, **labels;
  double           *beta, *var, *vcov, *dof, alpha;   // dof: NULL for ancombc()'s
  int               n_boot;           // 0 for a test without
} posthoc_t;

static void setup (const mi_frame_t *f, const mi_node *fit, const char *test, int boot, posthoc_t *h) {

  memset(h, 0, sizeof(*h));
  const mi_node *kind = mi_node_get(mi_node_attr(fit, ".mieco"), "kind"), *coef = mi_node_attr(fit, "coef"), *design = mi_node_attr(fit, "design");
  const mi_node *xlev = mi_node_attr(design, "xlevels"), *terms = mi_node_attr(design, "term.labels"), *groups = mi_frame_value(f, "groups"), *lev = NULL;
  int            is_fit = 0;
  for (size_t k = 0; kind && kind->type == MI_T_STRING && k < kind->n; k++) is_fit |= strcmp(kind->v.s[k], "ancombc") == 0;
  if (!fit) mi_error("argument \"fit\" is missing, with no default");
  if (!is_fit || !coef || !xlev) mi_input_error("fit", NULL, "`fit` must be a result of ancombc() or ancombc2().");
  mi_check_arg((mi_frame_t *) f, "cpus");
  if (groups->type == MI_T_NULL)
    mi_input_error("groups", NULL, "`groups` is required: the fit was made without one, so name a categorical variable of its formula.");
  if (groups->type != MI_T_STRING || groups->n != 1 || !groups->v.s[0])
    mi_input_error("groups", NULL, "`groups` must be the name of a variable in the fit's formula.");
  h->f      = f;
  h->fit    = fit;
  h->test   = test;
  h->groups = groups->v.s[0];
  int term = 0;
  while (term < (int) terms->n && strcmp(mi_label_column(terms->v.s[term]), h->groups) != 0) term++;
  if (term == (int) terms->n) mi_input_error("groups", NULL, "`groups` must be a term in the fit's formula: %s is not.", mi_name_list(&h->groups, 1));
  if (xlev->n) lev = mi_node_get(xlev, h->groups);
  if (!lev)       mi_input_error("groups", NULL, "`groups` (%s) must be categorical.", mi_name_list(&h->groups, 1));
  if (lev->n < 3) mi_input_error("groups", NULL, "`groups` must have at least three observed levels.");

  // The columns: the levels after the first, each against the first, or in
  // full coding every level, as itself.
  const mi_node *asg = mi_node_attr(design, "assign"), *est = mi_node_attr(fit, "estimable"), *var = mi_node_attr(fit, "var"), *vcov = mi_node_attr(fit, "vcov");
  int            L = (int) lev->n, P = mi_int_of(mi_node_attr(coef, "dim"), 1), *col = ints((size_t) P), k = 0;
  h->D = mi_int_of(mi_node_attr(coef, "dim"), 0);
  for (int j = 0; j < P; j++) if (mi_int_of(asg, (size_t) j) == term + 1) col[k++] = j;
  h->k      = k;
  h->levels = (const char **) mi_alloc((size_t) L + 1, sizeof(char *));
  h->labels = (const char **) mi_alloc((size_t) L + 1, sizeof(char *));
  int full = k != L - 1;
  for (int j = 0; j < k && j < L; j++) {
    h->levels[j] = lev->v.s[full ? j : j + 1];
    h->labels[j] = full ? lev->v.s[j] : mi_text("%s - %s", lev->v.s[j + 1], lev->v.s[0]);
  }
  h->alpha    = mi_da_fraction(f, "alpha");
  h->p_adjust = mi_pairwise_method(f, 1, 1);

  // Features whose coefficients are not estimable, or not finite, are left out.
  size_t D = (size_t) h->D, K = (size_t) k;
  h->beta  = doubles(D * K);
  h->var   = doubles(D * K);
  h->vcov  = doubles(D * K * K);
  h->valid = ints(D);
  int all  = 1;
  for (size_t j = 0; j < D; j++) h->valid[j] = 1;
  for (size_t a = 0; a < K; a++) for (size_t j = 0; j < D; j++) {
    size_t i = (size_t) col[a] * D + j;
    h->beta[a * D + j] = coef->v.d[i];
    h->var[a * D + j]  = var->v.d[i];
    if (!mi_isfinite(coef->v.d[i]) || (est && est->v.i[i] != 1)) h->valid[j] = all = 0;
    for (size_t b = 0; b < K; b++) h->vcov[j + D * (a + K * b)] = vcov->v.d[j + D * ((size_t) col[a] + (size_t) P * (size_t) col[b])];
  }
  if (all) h->valid = NULL;
  h->features = mi_node_attr(coef, "dimnames")->v.list[0]->v.s;
  h->dof      = mi_node_attr(fit, "dof") ? (double *) mi_node_attr(fit, "dof")->v.d : NULL;
  h->sens     = mi_node_attr(fit, "sensitivity");
  if (boot) {
    double B;
    MI_DA_NUMBER(f, "n_bootstraps", B, mi_isfinite(B) && B >= 1 && B == floor(B) && B <= INT_MAX, "`n_bootstraps` must be a single positive integer.");
    mi_check_arg((mi_frame_t *) f, "seed");
    h->n_boot = (int) B;
  }
}

// posthoc_result()
static void finish (const posthoc_t *h, mi_node *out) {
  static const char *const BASE[] = { "data.frame", NULL };
  const mi_node *seed = mi_frame_value(h->f, "seed");
  mi_df_built(out);
  SET("method",       mi_result_node(mi_node_attr(h->fit, "method")));
  SET("term",         mi_kept(h->f, "groups"));
  SET("alpha",        mi_dbl(h->alpha));
  SET("p_adjust",     mi_string(h->p_adjust));
  SET("log_base",     mi_node_get(out, "log_fc") ? mi_dbl(EULER) : NULL);
  if (h->n_boot) {
    SET("n_bootstraps", mi_int(h->n_boot));
    SET("seed",         seed->type == MI_T_INTEGER ? mi_kept(h->f, "seed") : mi_int(h->f->seed));
  }
  const char *kind[] = { mi_pool_string(mi_result_pool(), h->f->fn), NULL };
  mi_stamp_t  s = { kind, BASE, NULL, NULL, NULL, NULL };
  mi_stamp(h->f, out, &s);
}

// posthoc_adjust_global(): p-values adjusted over the features, NaN as 1, and
// the decisions.
static double *adjust_global (const double *p, int D, const char *method, double alpha, int *reject) {
  double *q = doubles((size_t) D);
  mi_adjust_runs(p, 1, D, D, 1, method, q);
  for (int j = 0; j < D; j++) { if (mi_isnan(q[j])) q[j] = 1; reject[j] = q[j] <= alpha; }
  return q;
}

// posthoc_global_stats()
static void global_stats (const posthoc_t *h, double *W, double *p) {
  ancombc_global(h->beta, h->vcov, h->valid, h->D, h->k, h->f->cpus, W);
  for (int j = 0; j < h->D; j++) {
    double lo = h->dof ? mi_pf(W[j], h->k, h->dof[j], 1, 0) : mi_pchisq(W[j], h->k, 1, 0), hi = h->dof ? mi_pf(W[j], h->k, h->dof[j], 0, 0) : mi_pchisq(W[j], h->k, 0, 0);
    p[j] = mi_isnan(lo) || mi_isnan(hi) ? NAN : 2 * (lo < hi ? lo : hi);
    if (h->valid && !h->valid[j]) p[j] = 1;
  }
}

static mi_node *flags (const int *x, size_t n) {
  mi_node *v = mi_node_new(mi_result_pool(), MI_T_LOGICAL, n);
  for (size_t i = 0; i < n; i++) v->v.i[i] = x[i];
  return v;
}

static mi_node *test_global (const posthoc_t *h, int *reject) {
  double *W = doubles((size_t) h->D), *p = doubles((size_t) h->D);
  int    *own = reject ? reject : ints((size_t) h->D);
  global_stats(h, W, p);
  double *q = adjust_global(p, h->D, h->p_adjust, h->alpha, own);
  if (reject) return NULL;
  mi_node *out = mi_df_new(h->D);
  mi_df_add(out, "feature",    mi_strings(h->features, h->D));
  mi_df_add(out, "w",          mi_dbls(W, h->D));
  mi_df_add(out, "p_value",    mi_dbls(p, h->D));
  mi_df_add(out, "p_adjusted", mi_dbls(q, h->D));
  mi_df_add(out, "reject",     flags(own, (size_t) h->D));
  return out;
}

// posthoc_mdfdr(): the mdFDR step shared by the pairwise and Dunnett's tests,
// and their table: m comparisons (D x m), of the features that `screen` marks.
static mi_node *mdfdr (const posthoc_t *h, const double *beta, const double *var, int m, const char *const *labels, const int *screen, int *reject) {
  int     D = h->D, R = 0, code = mi_p_adjust_method(h->p_adjust), *rej = reject ? reject : ints((size_t) D * (size_t) m);
  size_t  N = (size_t) D * (size_t) m;
  double *lfc = doubles(N), *se = doubles(N), *W = doubles(N), *p = doubles(N), *q = doubles(N), *work = doubles(mi_p_adjust_wlen(m));
  const char **feature = (const char **) mi_alloc(N + 1, sizeof(char *)), **label = (const char **) mi_alloc(N + 1, sizeof(char *));
  for (int j = 0; j < D; j++) R += screen[j];
  for (int j = 0; j < D; j++) {
    size_t o = (size_t) j * (size_t) m;
    for (int c = 0; c < m; c++) {
      size_t i = o + (size_t) c, at = (size_t) c * (size_t) D + (size_t) j;
      double v = var[at];
      lfc[i] = beta[at];
      se[i]  = sqrt(v < 0 ? 0 : v);
      W[i]   = lfc[i] / se[i];
      p[i]   = (h->dof ? 2 * mi_pt(fabs(W[i]), h->dof[j], 0, 0) : 2 * mi_pnorm(fabs(W[i]), 0, 1, 0, 0)) * screen[j];
      if (mi_isnan(p[i]) || p[i] == 0) p[i] = 1;
      q[i]       = 1;
      feature[i] = h->features[j];
      label[i]   = labels[c];
    }
    if (R) mi_p_adjust(p + o, m, code, (double) m * D / R, q + o, work);
  }
  for (size_t i = 0; i < N; i++) rej[i] = q[i] <= h->alpha;
  if (reject) return NULL;
  mi_node *out = mi_df_new((int) N);
  mi_df_add(out, "feature",    mi_strings(feature, (int) N));
  mi_df_add(out, "comparison", mi_strings(label, (int) N));
  mi_df_add(out, "log_fc",     mi_dbls(lfc, (int) N));
  mi_df_add(out, "se",         mi_dbls(se, (int) N));
  mi_df_add(out, "w",          mi_dbls(W, (int) N));
  mi_df_add(out, "p_value",    mi_dbls(p, (int) N));
  mi_df_add(out, "p_adjusted", mi_dbls(q, (int) N));
  mi_df_add(out, "reject",     flags(rej, N));
  return out;
}

static void blank_invalid (const posthoc_t *h, double *x, int m) {
  for (int c = 0; c < m && h->valid; c++) for (int j = 0; j < h->D; j++) if (!h->valid[j]) x[(size_t) c * (size_t) h->D + (size_t) j] = NAN;
}

// ancombc_pairwise(): each level against the reference, then each pair (b, a),
// a < b: b_b - b_a.
static int pairs_of (const posthoc_t *h) { return h->k * (h->k + 1) / 2; }

static mi_node *test_pairwise (const posthoc_t *h, int *reject) {
  size_t  D = (size_t) h->D, k = (size_t) h->k, m = (size_t) pairs_of(h), c = k;
  double *beta = doubles(D * m), *var = doubles(D * m), *W = doubles(D), *p = doubles(D);
  int    *screen = ints(D);
  const char **labels = (const char **) mi_alloc(m + 1, sizeof(char *));
  memcpy(beta, h->beta, D * k * sizeof(double));
  memcpy(var,  h->var,  D * k * sizeof(double));
  for (size_t a = 0; a < k; a++) labels[a] = h->labels[a];
  for (size_t a = 0; a < k; a++) for (size_t b = a + 1; b < k; b++, c++) {
    for (size_t j = 0; j < D; j++) {
      beta[c * D + j] = h->beta[b * D + j] - h->beta[a * D + j];
      var[c * D + j]  = h->vcov[j + D * (b + k * b)] + h->vcov[j + D * (a + k * a)] - 2 * h->vcov[j + D * (b + k * a)];
    }
    labels[c] = mi_text("%s - %s", h->levels[b], h->levels[a]);
  }
  blank_invalid(h, beta, (int) m);
  blank_invalid(h, var,  (int) m);
  global_stats(h, W, p);
  adjust_global(p, h->D, "BH", h->alpha, screen);
  return mdfdr(h, beta, var, (int) m, labels, screen, reject);
}

static mi_node *test_dunnett (const posthoc_t *h, int *reject) {
  size_t  D = (size_t) h->D, N = D * (size_t) h->k;
  double *beta = doubles(N), *var = doubles(N), *W = doubles(N), *p = doubles(D);
  int    *above = ints(D), *screen = ints(D);
  memcpy(beta, h->beta, N * sizeof(double));
  memcpy(var,  h->var,  N * sizeof(double));
  blank_invalid(h, beta, h->k);
  blank_invalid(h, var,  h->k);
  for (size_t i = 0; i < N; i++) W[i] = beta[i] / sqrt(var[i] < 0 ? 0 : var[i]);
  ancombc_dunnett(W, h->dof, h->D, h->k, h->n_boot, h->f->seed, NULL, h->f->cpus, above);
  for (size_t j = 0; j < D; j++) p[j] = h->valid && !h->valid[j] ? 1 : (double) above[j] / h->n_boot;
  adjust_global(p, h->D, "BH", h->alpha, screen);
  return mdfdr(h, beta, var, h->k, h->labels, screen, reject);
}

// posthoc_sensitivity(): the same test on the fit at each pseudocount.
static void robust (const posthoc_t *h, mi_node *out, mi_node *(*test)(const posthoc_t *h, int *reject), int m, const int *main) {
  if (!h->sens) return;
  const mi_node *fits = mi_node_get(h->sens, "fits");
  size_t         N = (size_t) h->D * (size_t) m;
  int           *now = ints(N);
  char          *passed = (char *) mi_alloc(N + 1, 1);
  memset(passed, 1, N);
  for (size_t k = 0; k < fits->n; k++) {
    posthoc_t own;
    setup(h->f, fits->v.list[k], h->test, h->n_boot > 0, &own);
    test(&own, now);
    for (size_t i = 0; i < N; i++) passed[i] &= now[i] == main[i];
  }
  add_passed(out, passed);
  SET("sensitivity", mi_result_node(mi_node_get(h->sens, "pseudocounts")));
}

static mi_node *posthoc (const char *fn, const mi_node *args, mi_node *(*test)(const posthoc_t *h, int *reject), int boot) {
  mi_frame_t f;
  posthoc_t  h;
  mi_frame_begin(&f, fn, args);
  setup(&f, mi_frame_value(&f, "fit"), fn, boot, &h);
  mi_node *out = test(&h, NULL);
  finish(&h, out);
  robust(&h, out, test, test == test_pairwise ? pairs_of(&h) : test == test_dunnett ? h.k : 1, mi_node_get(out, "reject")->v.i);
  return out;
}

static mi_node *run_global   (const mi_node *args) { return posthoc("ancombc_global",   args, test_global,   0); }
static mi_node *run_pairwise (const mi_node *args) { return posthoc("ancombc_pairwise", args, test_pairwise, 0); }
static mi_node *run_dunnett  (const mi_node *args) { return posthoc("ancombc_dunnett",  args, test_dunnett,  1); }


//======================================================
// ancombc_trend() (ancombc_trend_fit()).
//======================================================
static mi_node *run_trend (const mi_node *args) {

  mi_frame_t f;
  posthoc_t  h;
  mi_frame_begin(&f, "ancombc_trend", args);
  setup(&f, mi_frame_value(&f, "fit"), "ancombc_trend", 1, &h);
  int            D = h.D, k = h.k;
  const mi_node *given = mi_frame_value(&f, "patterns"), *nodes = mi_frame_value(&f, "nodes"), *names = NULL;
  mi_node       *patterns;

  // The patterns, and the coefficient at which each is most.
  if (given->type == MI_T_NULL) {
    static const char *const WAYS[] = { "increasing", "decreasing" };
    patterns = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
    for (int w = 0; w < 2; w++) {
      mi_node *x = mi_matrix(NULL, k, k, NULL, NULL);
      for (int i = 0; i < k; i++) { x->v.d[i + i * k] = 1; if (i) x->v.d[i + (i - 1) * k] = -1; }
      for (int i = 0; i < k * k && w; i++) x->v.d[i] = -x->v.d[i];
      patterns->v.list[w] = x;
    }
    names = mi_strings(WAYS, 2);
  }
  else {
    const mi_node *dim = mi_node_attr(given, "dim"), *one[1] = { given };
    int            single = dim && dim->n == 2;
    size_t         n = single ? 1 : given->type == MI_T_LIST ? given->n : 0;
    if (!n) mi_input_error("patterns", NULL, "`patterns` must be a list of constraint matrices.");
    if (!single) names = mi_node_attr(given, "names");
    patterns = mi_node_new(mi_result_pool(), MI_T_LIST, n);
    for (size_t t = 0; t < n; t++) {
      const mi_node *x = single ? one[0] : given->v.list[t], *d = mi_node_attr(x, "dim");
      int ok = mi_is_numeric(x) && d && d->n == 2 && mi_int_of(d, 1) == k && mi_int_of(d, 0) >= 1;
      for (size_t i = 0; ok && i < x->n; i++) ok = mi_isfinite(mi_doubles(x)[i]) && !mi_is_missing(x, i);
      if (!ok) mi_input_error(NULL, NULL, "Each of `patterns` must be a numeric matrix with one column per coefficient of `groups` (%d).", k);
      patterns->v.list[t] = mi_matrix(mi_doubles(x), mi_int_of(d, 0), k, NULL, NULL);
    }
  }
  int            T = (int) patterns->n;
  const char   **nms = (const char **) mi_alloc((size_t) T + 1, sizeof(char *));
  const double **pat = (const double **) mi_alloc((size_t) T, sizeof(double *)), *at = NULL;
  int           *pm = ints((size_t) T), *node = ints((size_t) T), ok = 1;
  for (int t = 0; t < T; t++) {
    nms[t] = names && names->v.s[t] && *names->v.s[t] ? names->v.s[t] : mi_text("pattern%d", t + 1);
    pat[t] = patterns->v.list[t]->v.d;
    pm[t]  = mi_int_of(mi_node_attr(patterns->v.list[t], "dim"), 0);
  }
  mi_set(patterns, "names", mi_strings(nms, T));
  if (nodes->type != MI_T_NULL) {
    const mi_node *own = mi_node_attr(nodes, "names");
    int           *to  = NULL;
    if (own && !mi_match_names(own->v.s, (int) own->n, nms, T, &to)) mi_match_names(nms, T, own->v.s, (int) own->n, &to);
    else { to = NULL; ok = nodes->n == (size_t) T; }
    ok = ok && mi_is_numeric(nodes);
    at = ok ? mi_doubles(nodes) : NULL;
    for (int t = 0; t < T && ok; t++) {
      int i = to ? to[t] : t;
      ok = i >= 0 && at[i] >= 1 && at[i] <= k && at[i] == floor(at[i]);
      if (ok) node[t] = (int) at[i];
    }
    if (!ok) mi_input_error("nodes", NULL, "`nodes` must give each pattern a coefficient between 1 and %d.", k);
  }
  else for (int t = 0; t < T; t++) node[t] = k;

  int    *index = ints((size_t) T), *counts = ints(2 * (size_t) D), *reject = ints((size_t) D);
  double *W = doubles((size_t) D), *beta = doubles((size_t) D * (size_t) k), *p = doubles((size_t) D);
  for (int t = 0; t < T; t++) index[t] = node[t] - 1;
  ancombc_trend(h.beta, h.var, h.vcov, h.valid, D, k, T, pat, pm, index, h.n_boot, f.seed, NULL, f.cpus, W, counts, beta);
  const char **which = (const char **) mi_alloc((size_t) D + 1, sizeof(char *));
  for (int j = 0; j < D; j++) {
    p[j]     = h.valid && !h.valid[j] ? 1 : (double) counts[j] / h.n_boot;
    which[j] = counts[D + j] >= 1 && counts[D + j] <= T ? nms[counts[D + j] - 1] : NULL;
  }
  double  *q   = adjust_global(p, D, h.p_adjust, h.alpha, reject);
  mi_node *out = mi_df_new(D);
  mi_df_add(out, "feature",    mi_strings(h.features, D));
  mi_df_add(out, "pattern",    mi_strings(which, D));
  mi_df_add(out, "w",          mi_dbls(W, D));
  mi_df_add(out, "p_value",    mi_dbls(p, D));
  mi_df_add(out, "p_adjusted", mi_dbls(q, D));
  mi_df_add(out, "reject",     flags(reject, (size_t) D));
  finish(&h, out);

  // The sensitivity analysis uses the global test's decisions, as ANCOMBC's (its
  // trend test is random).
  if (h.sens) {
    test_global(&h, reject);
    robust(&h, out, test_global, 1, reject);
  }
  SET("p_value_bound", mi_dbl(1.0 / h.n_boot));
  SET("patterns",      patterns);
  SET("nodes",         mi_named_ints(node, T, nms));
  SET("coef",          mi_matrix(beta, D, k, mi_strings(h.features, D), mi_strings(h.labels, k)));
  return out;
}


//======================================================
// structural_zeros(): which features are absent from
// which groups.
//======================================================
static mi_node *run_structural (const mi_node *args) {
  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", NULL };
  mi_frame_t    f;
  mi_da_input_t in;
  mi_variable_t v;
  mi_factor_t   g;
  memset(&in, 0, sizeof(in));
  mi_frame_begin(&f, "structural_zeros", args);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_na_rule(&f, COUNTS, VARS, 0);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  int neg_lb = mi_flag_arg(&f, "neg_lb");
  mi_check_values(&f, MI_V_NUMERIC | MI_V_FINITE);
  mi_da_names(&f, &in);
  mi_test_groups(&f, in.samples ? in.samples->v.s : NULL, in.n, "`counts`", &v);
  mi_groups_read(v.values, "groups", &g);
  int  D = in.D, G = g.n_levels, *count = ints((size_t) D * (size_t) G), *size = ints((size_t) G);
  init_n_ptrs(20);
  ancombc_nonzero(mi_table_matrix(&f.counts, f.margin), g.code, G, count);
  free_all();
  for (int l = 0; l < G; l++) size[l] = 0;
  for (int i = 0; i < in.n; i++) size[g.code[i]]++;
  mi_node *shape = mi_matrix(NULL, D, G, mi_strings(in.features, D), mi_strings(g.levels, G)), *out = mi_node_new(mi_result_pool(), MI_T_LOGICAL, shape->n);
  for (int l = 0; l < G; l++) for (int j = 0; j < D; j++) {
    size_t i = (size_t) l * (size_t) D + (size_t) j;
    double p = (double) count[i] / size[l];
    if (neg_lb) p = p - 1.96 * sqrt(p * (1 - p) / size[l]);
    out->v.i[i] = p <= 0;
  }
  SET("dim",      mi_node_attr(shape, "dim"));
  SET("dimnames", mi_node_attr(shape, "dimnames"));
  return out;
}
#undef SET


//======================================================
// The arguments.
//======================================================
static const mi_arg_t ARGS_BC[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_INT("margin", 1),
  MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("zeros"), MI_ARG_INT("max_iters", 100), MI_ARG_DBL("tol", 1e-5), MI_ARG_DBL("alpha", 0.05),
  MI_ARG_STR("p_adjust", "BH"), MI_ARG_LGL("sensitivity", 0), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_BC2[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_INT("margin", 1),
  MI_ARG_DBL("pseudocount", 0), MI_ARG_NULL("zeros"), MI_ARG_NULL("bias_counts"), MI_ARG_DBL("var_quantile", 0.05), MI_ARG_INT("max_iters", 100),
  MI_ARG_DBL("tol", 1e-5), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"), MI_ARG_LGL("sensitivity", 1), MI_ARG_NULL("split"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

#define OF_FIT MI_ARG("fit"), MI_ARG_OF_FIRST("groups", "term"), MI_ARG_OF_FIRST("alpha", "alpha"), MI_ARG_OF_FIRST("p_adjust", "p_adjust")
static const mi_arg_t ARGS_POSTHOC[] = { OF_FIT, MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_DUNNETT[] = { OF_FIT, MI_ARG_INT("n_bootstraps", 100), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_TREND[]   = { OF_FIT, MI_ARG_NULL("patterns"), MI_ARG_NULL("nodes"), MI_ARG_INT("n_bootstraps", 100), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_ZEROS[]   = { MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_LGL("neg_lb", 0), MI_ARGS_END };

static mi_node *run_bc  (const mi_node *args) { return fit("ancombc",  args, 0); }
static mi_node *run_bc2 (const mi_node *args) { return fit("ancombc2", args, 1); }

const mi_fn_t FNS_ANCOMBC[] = {
  { "ancombc",          run_bc,         ARGS_BC },
  { "ancombc2",         run_bc2,        ARGS_BC2 },
  { "ancombc_global",   run_global,     ARGS_POSTHOC },
  { "ancombc_pairwise", run_pairwise,   ARGS_POSTHOC },
  { "ancombc_dunnett",  run_dunnett,    ARGS_DUNNETT },
  { "ancombc_trend",    run_trend,      ARGS_TREND },
  { "structural_zeros", run_structural, ARGS_ZEROS },
  { NULL, NULL, NULL }
};

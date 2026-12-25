// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The tests of alpha diversity between groups by name (plans/core_call.md).
// Ported from mieco's own R code (MIT, the owner's): alpha_wilcoxon(),
// alpha_ttest(), alpha_kruskal(), alpha_cor() and their helpers,
// R/alpha_tests.r. The numbers are two_sample.c's and the kernels'.

#include "frame_data.h"
#include "call.h"
#include "two_sample.h"
#include "alpha_tests.h"
#include "da_tests.h"

static const char *const BASE[] = { "data.frame", NULL };


//======================================================
// `x` (alpha_values()): n x m numbers, NaN where one is
// not finite.
//======================================================
typedef struct {
  int                 n, m;
  double             *x;
  const char        **metrics;
  const char *const  *samples;   // Or NULL.
} alpha_x_t;

static void read_values (const mi_frame_t *f, alpha_x_t *v) {

  static const char *const BAD =
    "`x` must be a numeric vector with one value per sample, or a numeric matrix or data frame with a row per sample and a column per metric.";
  const mi_node *x = mi_frame_value(f, "x"), *dim = mi_node_attr(x, "dim"), *metrics = NULL;
  memset(v, 0, sizeof(*v));
  if (!x) mi_input_error("x", NULL, "%s", BAD);

  if (x->type == MI_T_LIST && mi_node_inherits(x, "data.frame")) {
    mi_data_t        d;
    mi_formula_err_t err;
    if (mi_data_read(x, &d, &err)) mi_formula_raise(&err); // # nocov
    int ok = x->n > 0;
    for (size_t j = 0; j < x->n && ok; j++) ok = mi_is_numeric(x->v.list[j]) && x->v.list[j]->n == (size_t) d.n;
    if (!ok) mi_input_error("x", NULL, "%s", BAD);
    v->n       = d.n;
    v->m       = (int) x->n;
    v->samples = d.rows;
    metrics    = mi_node_attr(x, "names");
    v->x       = (double *) mi_alloc((size_t) v->n * (size_t) v->m + 1, sizeof(double));
    for (int j = 0; j < v->m; j++) if (v->n) memcpy(v->x + (size_t) j * (size_t) v->n, mi_doubles(x->v.list[j]), (size_t) v->n * sizeof(double));
  }
  else if ((dim && dim->n != 2) || !mi_is_numeric(x)) mi_input_error("x", NULL, "%s", BAD);
  else {
    v->n = dim ? mi_int_of(dim, 0) : (int) x->n;
    v->m = dim ? mi_int_of(dim, 1) : 1;
    v->x = (double *) mi_alloc(x->n + 1, sizeof(double));
    if (x->n) memcpy(v->x, mi_doubles(x), x->n * sizeof(double));
    const mi_node *dn = dim ? mi_node_attr(x, "dimnames") : NULL, *rows = dim ? (dn ? dn->v.list[0] : NULL) : mi_node_attr(x, "names");
    if (rows && rows->type == MI_T_STRING) v->samples = rows->v.s;
    // The values of alpha_div() and the metrics name their metric; another
    // vector is named for its variable, which the binding knows.
    if (dim) metrics = dn && dn->v.list[1]->type == MI_T_STRING ? dn->v.list[1] : NULL;
    else {
      const mi_node *kind = mi_node_get(mi_node_attr(x, ".mieco"), "kind"), *label = mi_node_attr(x, ".label");
      int alpha = 0;
      for (size_t k = 0; kind && kind->type == MI_T_STRING && k < kind->n; k++) alpha |= kind->v.s[k] && strcmp(kind->v.s[k], "alpha") == 0;
      metrics = alpha ? mi_node_attr(x, "method") : label ? label : mi_node_string(NULL, "x");
    }
  }

  if (v->m < 1) mi_input_error("x", NULL, "`x` must have at least one metric (column).");
  if (v->n < 2) mi_input_error("x", NULL, "`x` must have at least two samples.");
  v->metrics = (const char **) mi_alloc((size_t) v->m + 1, sizeof(char *));
  for (int j = 0; j < v->m; j++) {
    const char *s = metrics && metrics->type == MI_T_STRING && (size_t) j < metrics->n ? metrics->v.s[j] : NULL;
    v->metrics[j] = s && *s ? s : mi_text("%d", j + 1);
  }
  if (v->samples) {
    int none = 0, twice = 0, *at;
    mi_match_names(v->samples, v->n, v->samples, v->n, &at);
    for (int i = 0; i < v->n; i++) { none += at[i] < 0; twice |= at[i] >= 0 && at[i] != i; }
    if (twice || none > 1) mi_input_error("x", NULL, "`x` has duplicate sample names.");
    if (none) v->samples = NULL;
  }
  for (size_t k = 0; k < (size_t) v->n * (size_t) v->m; k++) if (!mi_isfinite(v->x[k])) v->x[k] = NAN;
}


//======================================================
// The values and their groups (alpha_group_input()).
//======================================================
typedef struct {
  alpha_x_t      x;
  mi_factor_t    g;
  const double  *y;         // Or numbers, of a correlation.
  const char    *column;    // The groups' column of `data`, or NULL.
  mi_factor_t    extra;     // `subjects` or `strata`.
} alpha_input_t;

static void read_input (mi_frame_t *f, const char *extra, int categorical, alpha_input_t *in) {

  static const char *const X[] = { "x", NULL };
  const char *const vars[] = { "groups", extra, NULL };
  mi_variable_t v;
  mi_check_arg(f, "cpus");
  mi_na_rule(f, X, vars, 0);
  read_values(f, &in->x);
  mi_variable_read(f, "groups", in->x.samples, in->x.n, "`x`", &v);
  in->column = v.column;
  if (extra) mi_factor_read(mi_sample_values(f, extra, in->x.samples, in->x.n, "`x`"), extra, &in->extra);

  in->y = NULL;
  if (categorical) {
    mi_factor_read(v.values, "groups", &in->g);
    if (in->g.n_levels < 2) mi_input_error("groups", NULL, "`groups` must have at least two different values.");
  }
  else if (mi_is_numeric(v.values)) in->y = mi_doubles(v.values);
  else
    mi_input_error("groups", NULL, "`groups` must be numeric for a correlation; for categorical groups, use alpha_wilcoxon(), alpha_kruskal(), or alpha_lm().");

  for (int j = 0; j < in->x.m; j++) {
    int m = 0;
    for (int i = 0; i < in->x.n; i++) m += mi_isnan(in->x.x[(size_t) j * (size_t) in->x.n + (size_t) i]);
    if (m) mi_warning("Metric \"%s\": %d sample%s with a missing or non-finite value (NA, NaN, or Inf) %s left out of its test.",
                      in->x.metrics[j], m, m > 1 ? "s" : "", m > 1 ? "were" : "was");
  }
}

// The value as many times as there are metrics.
static mi_node *each (const char *s, int m) {
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) m);
  for (int j = 0; j < m; j++) x->v.s[j] = mi_pool_string(mi_result_pool(), s);
  return x;
}

static mi_node *whole (const double *v, int m) {
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) m);
  for (int j = 0; j < m; j++) x->v.i[j] = mi_isnan(v[j]) ? MI_NA_INT : (int) v[j];
  return x;
}

// p_adjusted, over the comparisons of each metric.
static void add_adjusted (mi_node *df, int per_metric, const char *method) {
  int     n  = mi_df_rows(df), *by = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  double *q  = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  for (int i = 0; i < n; i++) by[i] = i / per_metric;
  mi_adjust_by(mi_node_get(df, "p_value")->v.d, by, n, method, q);
  mi_df_add(df, "p_adjusted", mi_dbls(q, n));
}

// alpha_result(): `name` is the test's, `effects` the column of effects of the
// pairs `pairs`, whose forest plot needs one that is finite.
static mi_node *finish (const mi_frame_t *f, mi_node *out, const alpha_input_t *in, const char *name, const mi_node *pairs, const char *effects) {

  const char *kind[] = { f->fn, "alpha_test", NULL }, *plots[] = { in->y ? "scatter" : "box", NULL, NULL };
  mi_set(out, "values", mi_list(3, "x", mi_matrix(in->x.x, in->x.n, in->x.m, NULL, mi_strings(in->x.metrics, in->x.m)),
                                "groups", in->y ? mi_dbls(in->y, in->x.n) : mi_factor_node(&in->g), "name", in->column ? mi_string(in->column) : NULL));
  const mi_node *e = pairs && effects ? mi_node_get(pairs, effects) : NULL, *metric = pairs ? mi_node_get(pairs, "metric") : NULL;
  for (size_t k = 0; e && k < e->n; k++) if (mi_isfinite(e->v.d[k]) && strcmp(metric->v.s[k], in->x.metrics[0]) == 0) plots[1] = "forest";

  const char *names = "";
  for (int j = 0; j < in->x.m; j++) names = mi_text("%s%s%s", names, j ? ", " : "", mi_value_title(in->x.metrics[j]));
  mi_stamp_t s = { kind, BASE, NULL, mi_title_of(name, names), plots, NULL };
  mi_stamp(f, out, &s);
  return out;
}


//======================================================
// alpha_wilcoxon() and alpha_ttest().
//======================================================
static mi_node *two_sample (mi_frame_t *f, int ttest) {

  double      conf      = mi_conf_level(f);
  int         pairwise  = mi_flag_arg(f, "pairwise"), var_equal = 0, method;
  const char *p_method  = mi_pairwise_method(f, pairwise, mi_given(f, "p_adjust"));
  if (ttest) var_equal = mi_flag_arg(f, "var_equal");
  int mode = mi_two_sample_mode(f, &method);
  if (ttest && mode == MI_PAIRED && var_equal)
    mi_input_error("var_equal", NULL, "`var_equal` is for two independent groups: a paired t-test has one variance, of the differences.");

  alpha_input_t in;
  read_input(f, mode == MI_PAIRED ? "subjects" : mode == MI_STRATA ? "strata" : NULL, 1, &in);
  int n = in.x.n, m = in.x.m, G = in.g.n_levels, n_cmp = 1;
  const char *const *lev = in.g.levels;
  const mi_node *contrast = mi_frame_value(f, "contrast");

  // The comparisons: each a side per sample.
  if (pairwise) {
    if (contrast->type != MI_T_NULL) mi_input_error(NULL, NULL, "Give `contrast` or `pairwise = TRUE`, not both.");
    n_cmp = G * (G - 1) / 2;
  }
  else if (contrast->type == MI_T_NULL && G > 2)
    mi_input_error("groups", NULL, "`groups` has %d groups: give `contrast = c(group1, group2)` to compare two of them, or `pairwise = TRUE` to compare "
                   "every pair, or test them all with alpha_kruskal().", G);

  ysrc_t     src;
  da_table_t tab;
  memset(&src, 0, sizeof(src));
  src.n = n;
  src.m = m;
  src.Y = in.x.x;
  if (mode == MI_UNPAIRED) {
    em_values_t v = { in.x.x, NULL };
    init_n_ptrs(10);
    da_table_set(ecomatrix_from_dense(v, n * m, n, m, 1), NORM_NONE, 0, f->cpus, &tab);
    free_all();
  }

  int *side = (int *) mi_alloc((size_t) n + 1, sizeof(int)), *i1 = (int *) mi_alloc((size_t) n + 1, sizeof(int)), *i2 = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  const mi_node **parts  = (const mi_node **) mi_alloc((size_t) n_cmp + 1, sizeof(mi_node *));
  mi_names_t      warned = { NULL, 0, 0 };
  const char     *g1 = NULL, *g2 = NULL;
  int             a = 0, b = 0;

  for (int k = 0; k < n_cmp; k++) {

    if (pairwise) {
      if (++b == G) b = ++a + 1;
      mi_contrast_sides(&in.g, NULL, &a, &b, side);
    }
    else { b = 1; mi_contrast_sides(&in.g, contrast, &a, &b, side); }
    g1 = lev[a];
    g2 = b < 0 ? NULL : lev[b];

    mi_node *df = mi_df_new(m);
    mi_df_add(df, "metric", mi_strings(in.x.metrics, m));
    mi_df_add(df, "group1", each(g1, m));
    mi_df_add(df, "group2", each(g2, m));
    mi_two_sample_t r;
#define COL(name, field) mi_df_add(df, name, mi_dbls(r.field, m))
#define COUNT(name, field) mi_df_add(df, name, whole(r.field, m))

    if (mode == MI_STRATA) {
      mi_strata_check(side, &in.extra, g1, g2);
      mi_rank_strata(&src, side, in.extra.code, method, f->cpus, &r);
      COUNT("n1", n1); COUNT("n2", n2); COL("w", w); COL("z", stat);
      COL("auc", auc); COL("median_diff", median_diff); COL("p_value", p_value);
    }
    else if (mode == MI_PAIRED) {
      int P = mi_paired_index(side, &in.extra, g1, g2, i1, i2);
      if (ttest) {
        mi_t_paired(&src, i1, i2, P, conf, f->cpus, &r);
        COUNT("n_pairs", n1); COL("mean1", mean1); COL("mean2", mean2); COL("diff", diff); COL("ci_lower", ci_lower); COL("ci_upper", ci_upper);
        COL("t", stat); COL("dof", dof); COL("cohen_d", cohen_d); COL("p_value", p_value);
      }
      else {
        mi_rank_paired(&src, in.x.x, i1, i2, P, NULL, 0, conf, f->cpus, &r);
        COUNT("n_pairs", n1); COL("v", w); COL("median_diff", median_diff); COL("pseudo_median", shift);
        COL("ci_lower", ci_lower); COL("ci_upper", ci_upper); COL("p_value", p_value);
      }
    }
    else if (ttest) {
      mi_t_unpaired(&tab, side, var_equal, conf, f->cpus, &r);
      for (int s = 1; s <= 2 && !var_equal; s++) {
        const char *lab = s == 1 ? g1 : g2 ? g2 : "NA";
        int alone = 0, was = warned.n;
        for (int i = 0; i < n; i++) alone += side[i] == s;
        if (alone != 1) continue;
        mi_names_add(&warned, lab);
        if (warned.n > was) mi_warning("Group \"%s\" has a single sample, so no variance: Welch's `t`, p-values and intervals with it are NaN.", lab);
      }
      COUNT("n1", n1); COUNT("n2", n2); COL("mean1", mean1); COL("mean2", mean2); COL("diff", diff); COL("ci_lower", ci_lower);
      COL("ci_upper", ci_upper); COL("t", stat); COL("dof", dof); COL("cohen_d", cohen_d); COL("p_value", p_value);
    }
    else {
      mi_rank_unpaired(&tab, in.x.x, side, conf, f->cpus, &r);
      COUNT("n1", n1); COUNT("n2", n2); COL("w", w); COL("auc", auc); COL("median_diff", median_diff); COL("location_shift", shift);
      COL("ci_lower", ci_lower); COL("ci_upper", ci_upper); COL("p_value", p_value);
    }
#undef COL
#undef COUNT
    parts[k] = df;
  }

  mi_node *out = mi_df_by_row(parts, n_cmp);
  if (pairwise) add_adjusted(out, n_cmp, p_method);

  mi_node *pair = NULL;
  if (!pairwise) {
    static const char *const NAMES[] = { "group1", "group2", NULL };
    const char *const two[] = { g1, g2 };
    pair = mi_strings(two, 2);
    mi_set(pair, "names", mi_words(NAMES));
  }
  mi_set(out, "method",        mi_string(f->fn));
  mi_set(out, "n_samples",     mi_int(n));
  mi_set(out, "contrast",      pair);
  mi_set(out, "var_equal",     ttest && mode != MI_PAIRED ? mi_result_node(mi_frame_value(f, "var_equal")) : NULL);
  mi_set(out, "paired",        mode == MI_PAIRED ? mi_flag(1) : NULL);
  mi_set(out, "strata_method", mode == MI_STRATA ? mi_string(MI_STRATA_METHODS[method]) : NULL);
  mi_set(out, "conf_level",    mode != MI_STRATA ? mi_dbl(conf) : NULL);
  mi_set(out, "p_adjust",      p_method ? mi_string(p_method) : NULL);

  const char *name = mi_two_sample_name(ttest, mode, method);
  if (!name) name = ttest ? "Welch t-test" : "Wilcoxon Rank-Sum Test";
  return finish(f, out, &in, name, out, ttest ? "diff" : mode == MI_PAIRED ? "pseudo_median" : mode == MI_STRATA ? "median_diff" : "location_shift");
}

static const mi_arg_t ARGS_WILCOXON[] = {
  MI_ARG("x"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("contrast"), MI_ARG_LGL("pairwise", 0), MI_ARG_NULL("subjects"), MI_ARG_NULL("strata"),
  MI_ARG_CHOICES("strata_method", "coin within van_elteren"), MI_ARG_STR("p_adjust", "holm"), MI_ARG_DBL("conf_level", 0.95), MI_ARG_NULL("split"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_wilcoxon (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "alpha_wilcoxon", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  return two_sample(&f, 0);
}

static const mi_arg_t ARGS_TTEST[] = {
  MI_ARG("x"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("contrast"), MI_ARG_LGL("var_equal", 0), MI_ARG_LGL("pairwise", 0), MI_ARG_NULL("subjects"),
  MI_ARG_STR("p_adjust", "holm"), MI_ARG_DBL("conf_level", 0.95), MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_ttest (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "alpha_ttest", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  return two_sample(&f, 1);
}


//======================================================
// alpha_kruskal().
//======================================================
static const mi_arg_t ARGS_KRUSKAL[] = {
  MI_ARG("x"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_LGL("pairwise", 0), MI_ARG_STR("posthoc", "dunn"), MI_ARG_STR("p_adjust", "holm"),
  MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_kruskal (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "alpha_kruskal", args);
  if (mi_split_given(&f)) return mi_split_run(&f);

  int            pairwise = mi_flag_arg(&f, "pairwise");
  const char    *p_method = mi_pairwise_method(&f, pairwise, mi_given(&f, "p_adjust"));
  const mi_node *ph       = mi_frame_value(&f, "posthoc");
  const char    *posthoc  = ph->type == MI_T_STRING && ph->n == 1 && ph->v.s[0] ? ph->v.s[0] : "";
  if (strcmp(posthoc, "dunn") != 0 && strcmp(posthoc, "kruskal") != 0)
    mi_input_error("posthoc", NULL, "`posthoc` must be 'dunn' or 'kruskal'.");
  if (!pairwise && mi_given(&f, "posthoc"))
    mi_input_error("posthoc", NULL, "`posthoc` is only used with `pairwise = TRUE`.");

  alpha_input_t in;
  read_input(&f, NULL, 1, &in);
  int     n = in.x.n, m = in.x.m, G = in.g.n_levels;
  size_t  M = (size_t) m;
  double *cnt = (double *) mi_alloc(M * (size_t) G + 1, sizeof(double)), *sum = (double *) mi_alloc(M * (size_t) G + 1, sizeof(double));
  double *v[12];
  for (int k = 0; k < 12; k++) v[k] = (double *) mi_alloc(M + 1, sizeof(double));
  double *ties = v[0], *N = v[1], *K = v[2], *h = v[3], *p = v[4], *dof = v[5], *eps = v[6];
  int    *code = (int *) mi_alloc((size_t) n + 1, sizeof(int));

  for (int i = 0; i < n; i++) code[i] = in.g.code[i] + 1;
  alpha_ranks(n, m, in.x.x, code, G, f.cpus, cnt, sum, ties);
  mi_kruskal_h(m, G, cnt, sum, ties, N, K, h, p);
  for (int j = 0; j < m; j++) {
    dof[j] = K[j] - 1;
    eps[j] = h[j] * (N[j] + 1) / (N[j] * N[j] - 1);
  }
  mi_node *out = mi_df_new(m);
  mi_df_add(out, "metric",          mi_strings(in.x.metrics, m));
  mi_df_add(out, "n",               whole(N, m));
  mi_df_add(out, "n_groups",        whole(K, m));
  mi_df_add(out, "h",               mi_dbls(h, m));
  mi_df_add(out, "dof",             mi_dbls(dof, m));
  mi_df_add(out, "epsilon_squared", mi_dbls(eps, m));
  mi_df_add(out, "p_value",         mi_dbls(p, m));

  // Pairs: Dunn's z on the overall ranks, or Kruskal-Wallis on each pair's
  // samples.
  mi_node *pairs = NULL;
  int      dunn  = strcmp(posthoc, "dunn") == 0;
  if (pairwise) {
    int             n_cmp = G * (G - 1) / 2, k = 0;
    const mi_node **parts = (const mi_node **) mi_alloc((size_t) n_cmp + 1, sizeof(mi_node *));
    double *r1 = v[7], *r2 = v[8], *z = v[9], *q = v[10], *none = v[11];
    double *cnt2 = (double *) mi_alloc(2 * M + 1, sizeof(double)), *sum2 = (double *) mi_alloc(2 * M + 1, sizeof(double));
    for (int a = 0; a < G; a++) for (int b = a + 1; b < G; b++) {
      const double *na = cnt + M * (size_t) a, *nb = cnt + M * (size_t) b;
      mi_node *df = mi_df_new(m);
      mi_df_add(df, "metric", mi_strings(in.x.metrics, m));
      mi_df_add(df, "group1", each(in.g.levels[a], m));
      mi_df_add(df, "group2", each(in.g.levels[b], m));
      mi_df_add(df, "n1",     whole(na, m));
      mi_df_add(df, "n2",     whole(nb, m));
      if (dunn) {
        for (int j = 0; j < m; j++) {
          double s2 = N[j] * (N[j] + 1) / 12 - ties[j] / (12 * (N[j] - 1));
          r1[j] = sum[M * (size_t) a + (size_t) j] / na[j];
          r2[j] = sum[M * (size_t) b + (size_t) j] / nb[j];
          z[j]  = na[j] > 0 && nb[j] > 0 ? (r1[j] - r2[j]) / sqrt(s2 * (1 / na[j] + 1 / nb[j])) : NAN;
          q[j]  = 2 * mi_pnorm(-fabs(z[j]), 0, 1, 1, 0);
        }
        mi_df_add(df, "mean_rank1", mi_dbls(r1, m));
        mi_df_add(df, "mean_rank2", mi_dbls(r2, m));
        mi_df_add(df, "z",          mi_dbls(z, m));
      }
      else {
        for (int i = 0; i < n; i++) code[i] = in.g.code[i] == a ? 1 : in.g.code[i] == b ? 2 : 0;
        alpha_ranks(n, m, in.x.x, code, 2, f.cpus, cnt2, sum2, r1);
        mi_kruskal_h(m, 2, cnt2, sum2, r1, r2, none, z, q);
        mi_df_add(df, "h", mi_dbls(z, m));
      }
      mi_df_add(df, "p_value", mi_dbls(q, m));
      parts[k++] = df;
    }
    pairs = mi_df_by_row(parts, n_cmp);
    add_adjusted(pairs, n_cmp, p_method);
  }

  mi_set(out, "method",    mi_string(f.fn));
  mi_set(out, "n_samples", mi_int(n));
  mi_set(out, "posthoc",   pairwise ? mi_string(posthoc) : NULL);
  mi_set(out, "p_adjust",  p_method ? mi_string(p_method) : NULL);
  mi_set(out, "pairwise",  pairs);
  return finish(&f, out, &in, "Kruskal-Wallis Test", pairs, dunn ? "z" : NULL);
}

//======================================================
// alpha_cor().
//======================================================
static const mi_arg_t ARGS_COR[] = {
  MI_ARG("x"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_STR("method", "spearman"), MI_ARG_DBL("conf_level", 0.95), MI_ARG_STR("p_adjust", "holm"),
  MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_cor (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "alpha_cor", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  if (mi_given(&f, "p_adjust")) mi_input_error("p_adjust", NULL, "`p_adjust` is only used with `split`.");

  double         conf   = mi_conf_level(&f);
  const mi_node *how    = mi_frame_value(&f, "method");
  const char    *method = how->type == MI_T_STRING && how->n == 1 && how->v.s[0] ? how->v.s[0] : "";
  int            pearson = strcmp(method, "pearson") == 0;
  if (!pearson && strcmp(method, "spearman") != 0) mi_input_error("method", NULL, "`method` must be 'spearman' or 'pearson'.");

  alpha_input_t in;
  read_input(&f, NULL, 0, &in);
  int n = in.x.n, m = in.x.m;
  for (int i = 0; i < n; i++) if (!mi_isfinite(in.y[i])) mi_input_error("groups", NULL, "`groups` must not have infinite values.");

  size_t  M   = (size_t) m;
  int    *n_x = (int *) mi_alloc(M + 1, sizeof(int)), few = 0, two = 0, beyond = 0;
  double *v[6], zq = mi_qnorm((1 + conf) / 2, 0, 1, 1, 0);
  for (int k = 0; k < 6; k++) v[k] = (double *) mi_alloc(M + 1, sizeof(double));
  double *r = v[0], *stat = v[1], *dof = v[2], *lo = v[3], *hi = v[4], *p = v[5];
  alpha_cor_fits(n, m, in.x.x, in.y, !pearson, f.cpus, n_x, r);

  for (int j = 0; j < m; j++) {
    double N = n_x[j], t;
    if (N < 3) r[j] = NAN;
    dof[j] = N - 2;
    lo[j]  = hi[j] = NAN;
    few   |= N < 2;
    two   |= N < 3;
    if (pearson) {
      stat[j] = t = sqrt(dof[j]) * r[j] / sqrt(1 - r[j] * r[j]);
      if (N > 3) {
        double z = atanh(r[j]), se = 1 / sqrt(N - 3);
        lo[j] = tanh(z - zq * se);
        hi[j] = tanh(z + zq * se);
      }
    }
    else {
      stat[j] = (N * N * N - N) * (1 - r[j]) / 6;
      double rr = 1 - 6 * stat[j] / (N * (N * N - 1)), s2 = (1 - rr * rr) / dof[j];
      beyond |= s2 < 0;
      t = rr / sqrt(s2);
    }
    double a = mi_pt(t, dof[j], 1, 0), b = mi_pt(t, dof[j], 0, 0);
    p[j] = mi_isnan(a) || mi_isnan(b) ? NAN : 2 * (a < b ? a : b);
    if (p[j] > 1) p[j] = 1;
  }
  // (R's sqrt() says so, once for each of its two: of n - 2, and of n - 3.)
  if (pearson && few) mi_warning("NaNs produced");
  if (pearson ? two : beyond) mi_warning("NaNs produced");

  mi_node *out = mi_df_new(m);
  mi_df_add(out, "metric",    mi_strings(in.x.metrics, m));
  mi_df_add(out, "n",         mi_ints(n_x, m));
  mi_df_add(out, "estimate",  mi_dbls(r, m));
  mi_df_add(out, "statistic", mi_dbls(stat, m));
  mi_df_add(out, "dof",       mi_dbls(dof, m));
  mi_df_add(out, "ci_lower",  mi_dbls(lo, m));
  mi_df_add(out, "ci_upper",  mi_dbls(hi, m));
  mi_df_add(out, "p_value",   mi_dbls(p, m));
  mi_set(out, "method",      mi_string(f.fn));
  mi_set(out, "n_samples",   mi_int(n));
  mi_set(out, "correlation", mi_string(method));
  mi_set(out, "conf_level",  mi_dbl(conf));
  return finish(&f, out, &in, "Correlation Test", NULL, NULL);
}


const mi_fn_t FNS_ALPHA_TESTS[] = {
  { "alpha_wilcoxon", run_wilcoxon, ARGS_WILCOXON },
  { "alpha_ttest",    run_ttest,    ARGS_TTEST },
  { "alpha_kruskal",  run_kruskal,  ARGS_KRUSKAL },
  { "alpha_cor",      run_cor,      ARGS_COR },
  { NULL, NULL, NULL }
};

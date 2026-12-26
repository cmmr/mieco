// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The tests of distances between groups by name (plans/core_call.md):
// permanova(), anosim(), mrpp() and permdisp(), ported from mieco's own R code
// (MIT, the owner's), R/permanova.r, R/anosim.r, R/mrpp.r and R/permdisp.r,
// with the whole plots of R/design.r; and dist_test() (R/stat_tests.r). The
// statistics are the kernels' (permanova.c, ...).

#include "dist_tests.h"
#include "call.h"
#include "stats.h"
#include "permanova.h"
#include "anosim.h"
#include "mrpp.h"
#include "permdisp.h"

static const char *const DM[] = { "dm", NULL }, *const BY_GROUP[] = { "groups", "strata", NULL };

static mi_node *text_or_null (const char *s) { return s ? mi_string(s) : NULL; }

// What anosim(), mrpp() and permdisp() begin with, after their own arguments'
// checks: the samples, and each one's group and stratum.
static void validate (mi_frame_t *f) { mi_check_arg(f, "seed"); mi_check_arg(f, "cpus"); }

static const char *pairs_method (const mi_frame_t *f) { return mi_pairwise_method(f, mi_flag_arg(f, "pairwise"), mi_given(f, "p_adjust")); }


//======================================================
// anosim()
//======================================================
#define ARGS_SPLIT MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END

static const mi_arg_t ARGS_ANOSIM[] = {
  MI_ARG("dm"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_LGL("pairwise", 0), MI_ARG_STR("p_adjust", "holm"), MI_ARG_INT("permutations", 999),
  MI_ARG_NULL("strata"), MI_ARG_INT("seed", 0), ARGS_SPLIT };

static mi_node *run_anosim (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "anosim", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  validate(&f);
  const char *p_adjust = pairs_method(&f);
  mi_na_rule(&f, DM, BY_GROUP, 0);
  dt_dist_t   d;
  mi_factor_t g;
  dt_perm_t   pm;
  dt_dm(&f, 2, &d);
  const int *strata = dt_groups(&f, &d, &g);
  dt_perm_matrix(&f, d.n, &pm);
  dt_not_both(&pm, strata);

  int     n = d.n, K = g.n_levels, B = pm.n_perm;
  double  within = 0, M = (double) d.N, *size = dt_doubles((size_t) K);
  memset(size, 0, (size_t) K * sizeof(double));
  for (int i = 0; i < n; i++) size[g.code[i]]++;
  for (int k = 0; k < K; k++) within += size[k] * (size[k] - 1) / 2;
  if (K < 2)       mi_input_error("groups", NULL, "`groups` must have at least 2 different values.");
  if (within == 0) mi_input_error("groups", NULL, "Every group has only one sample: ANOSIM needs groups with replicates.");
  if (d.N > (size_t) UINT32_MAX) mi_error("`dm` has too many samples for anosim()."); // # nocov

  double *rk = dt_doubles(d.N), *r = dt_doubles((size_t) B + 1), *sw = dt_doubles((size_t) B + 1), *gsw = dt_doubles((size_t) K), *pairs = dt_doubles((size_t) K + 1), *mean = dt_doubles((size_t) K + 1);
  anosim_ranks(d.dm, d.N, rk);
  mi_check_interrupt();
  perm_source_t ps = dt_source(&pm, n, strata, f.seed);
  anosim_stats(n, rk, g.code, K, &ps, B, f.cpus, r, sw, gsw, pairs + 1);

  // The mean rank of each class.
  const char **names = (const char **) mi_alloc((size_t) K + 1, sizeof(char *));
  names[0] = "Between";
  // ("Between groups" where a group is called "Between".)
  for (int j = 0; j < 1000; j++) {
    int taken = 0;
    for (int k = 0; k < K; k++) taken |= strcmp(g.levels[k], names[0]) == 0;
    if (!taken) break;
    names[0] = j ? mi_text("Between groups.%d", j) : "Between groups";
  }
  pairs[0] = M - within;
  mean[0]  = (M * (M + 1) - sw[0]) / 2 / pairs[0];
  for (int k = 0; k < K; k++) { names[k + 1] = g.levels[k]; mean[k + 1] = pairs[k + 1] > 0 ? gsw[k] / 2 / pairs[k + 1] : MI_NA_REAL; }
  mi_node *ranks = mi_df_new(K + 1);
  mi_df_add(ranks, "pairs",     dt_nums(pairs, (size_t) K + 1));
  mi_df_add(ranks, "mean_rank", dt_nums(mean,  (size_t) K + 1));
  dt_row_names(ranks, names);
  mi_df_built(ranks);

  static const dt_pairs_t PAIRS = { "R", NULL, "strata", NULL, NULL };
  dt_test_t t = { "anosim", "Analysis of similarities (ANOSIM)", d.title, "R", r[0], dt_perm_p(r[0], r + 1, B, DT_GREATER, DT_TOL), dt_perm_z(r[0], r + 1, B),
                  B, n, r + 1, B, dt_how(&pm, strata), NULL };
  return dt_result(&f, &t, mi_list(3, "ranks", ranks,
    "pairwise", p_adjust ? dt_pairwise(&f, &d, &g, strata ? mi_ints(strata, n) : NULL, &pm, p_adjust, &PAIRS) : NULL,
    "p_adjust", text_or_null(p_adjust)));
}


//======================================================
// mrpp()
//======================================================
static const mi_arg_t ARGS_MRPP[] = {
  MI_ARG("dm"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_STR("weights", "n"), MI_ARG_LGL("pairwise", 0), MI_ARG_STR("p_adjust", "holm"),
  MI_ARG_INT("permutations", 999), MI_ARG_NULL("strata"), MI_ARG_INT("seed", 0), ARGS_SPLIT };

static const char *const WEIGHTS[] = { "n", "n-1", "n(n-1)" };

// mrpp_weights(): also vegan's weight.type (1, 2, 3) and "n(n-1)/2".
static int mrpp_weights (const mi_node *x) {
  double v;
  if (mi_one_number(x, &v) && (v == 1 || v == 2 || v == 3)) return (int) v - 1;
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0]) {
    char *s = (char *) mi_text("%s", x->v.s[0]), *to = s;
    for (const char *c = s; *c; c++) if (*c != ' ') *to++ = *c;
    *to = '\0';
    if (strcmp(s, "n(n-1)/2") == 0) return 2;
    for (int k = 0; k < 3; k++) if (strcmp(s, WEIGHTS[k]) == 0) return k;
  }
  mi_input_error("weights", NULL, "`weights` must be 'n', 'n-1', or 'n(n-1)' (or 1, 2, or 3).");
}

static mi_node *run_mrpp (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "mrpp", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  validate(&f);
  const char *p_adjust = pairs_method(&f);
  int         wt       = mrpp_weights(mi_frame_value(&f, "weights"));
  mi_na_rule(&f, DM, BY_GROUP, 0);
  dt_dist_t   d;
  mi_factor_t g;
  dt_perm_t   pm;
  dt_dm(&f, 2, &d);
  dt_perm_matrix(&f, d.n, &pm);
  const int *strata = dt_groups(&f, &d, &g);
  dt_not_both(&pm, strata);

  // delta = sum_g c_g S_g, over groups with 2+ samples.
  int     n = d.n, K = g.n_levels, B = pm.n_perm, any = 0, *size = (int *) mi_alloc((size_t) K + 1, sizeof(int));
  double *pairs = dt_doubles((size_t) K), *coef = dt_doubles((size_t) K), *sum = dt_doubles((size_t) K), *delta = dt_doubles((size_t) B + 1), all = 0;
  memset(size, 0, (size_t) K * sizeof(int));
  for (int i = 0; i < n; i++) size[g.code[i]]++;
  for (int k = 0; k < K; k++) {
    double m = size[k];
    pairs[k] = m * (m - 1) / 2;
    coef[k]  = wt == 0 ? m : wt == 1 ? m - 1 : pairs[k];
    if (m >= 2) { all += coef[k]; any = 1; }
  }
  for (int k = 0; k < K; k++) coef[k] = size[k] >= 2 ? coef[k] / (all * pairs[k]) : 0;
  if (!any)        mi_warning("No group has two or more samples, so delta is undefined.");
  else if (K == 1) mi_warning("All samples are in one group, so there is nothing to test.");

  perm_source_t ps = dt_source(&pm, n, strata, f.seed);
  mrpp_deltas(n, d.dm, g.code, K, coef, &ps, B, f.cpus, delta, sum);
  for (int b = 0; b <= B && !any; b++) delta[b] = MI_NA_REAL;
  for (int k = 0; k < K; k++) sum[k] = size[k] >= 2 ? sum[k] / pairs[k] : MI_NA_REAL;

  double expected = mi_mean(d.dm, d.N, 0), A = expected > 0 ? 1 - delta[0] / expected : MI_NA_REAL;
  if (mi_isnan(delta[0])) A = MI_NA_REAL;
  if (expected == 0) mi_warning("All distances are 0, so there is nothing to test.");

  // delta has the distances' units, so ties are judged relative to its scale.
  double tol = DT_TOL * (fabs(delta[0]) > expected ? fabs(delta[0]) : expected);
  mi_node *class_n = mi_ints(size, K);
  mi_set(class_n, "names", mi_strings(g.levels, K));
  dt_pairs_t how = { "delta A", "A", "strata", "weights", mi_node_string(NULL, WEIGHTS[wt]) };
  mi_node   *pw  = p_adjust ? dt_pairwise(&f, &d, &g, strata ? mi_ints(strata, n) : NULL, &pm, p_adjust, &how) : NULL;
  dt_test_t  t   = { "mrpp", "Multi-response permutation procedure (MRPP)", d.title, "delta", delta[0], dt_perm_p(delta[0], delta + 1, B, DT_LESS, tol),
                     dt_perm_z(delta[0], delta + 1, B), B, n, delta + 1, B, dt_how(&pm, strata), NULL };
  return dt_result(&f, &t, mi_list(7, "expected_delta", mi_dbl(expected), "A", mi_dbl(A), "class_delta", dt_named(sum, K, g.levels), "class_n", class_n,
                                   "weights", mi_string(WEIGHTS[wt]), "pairwise", pw, "p_adjust", text_or_null(p_adjust)));
}


//======================================================
// permdisp()
//======================================================
static const mi_arg_t ARGS_PERMDISP[] = {
  MI_ARG("dm"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_STR("type", "centroid"), MI_ARG_LGL("bias_adjust", 0), MI_ARG_LGL("pairwise", 0),
  MI_ARG_STR("p_adjust", "holm"), MI_ARG_INT("permutations", 999), MI_ARG_NULL("strata"), MI_ARG_INT("seed", 0), ARGS_SPLIT };

// The anova table's class, last among its attributes; `heading` and `f_perm`,
// permanova()'s.
static mi_node *anova_table (mi_node *df, mi_node *heading, mi_node *f_perm) {
  static const char *const ANOVA[] = { "anova", "data.frame", NULL };
  mi_node_set_attr(mi_result_pool(), df, "class", mi_words(ANOVA));
  mi_df_built(df);
  mi_set(df, "heading", heading);
  mi_set(df, "f_perm",  f_perm);
  return df;
}

// The t tests of each pair of groups, as permutest(pairwise = TRUE): of the
// distances `z`, with the permuted statistics `perm` (pairs x B).
static mi_node *t_tests (const mi_factor_t *g, const double *z, const double *perm, int B, const char *p_adjust, mi_node **t_perm) {

  int     n = g->n, K = g->n_levels, P = K * (K - 1) / 2, k = 0;
  double *v[6], *x = dt_doubles((size_t) n), *y = dt_doubles((size_t) n), *all = dt_doubles((size_t) P * (size_t) B);
  int    *n_of = (int *) mi_alloc((size_t) P, sizeof(int)), *n_perm = (int *) mi_alloc((size_t) P, sizeof(int)), *small = (int *) mi_alloc((size_t) P, sizeof(int));
  const char **labs = dt_pair_names(g);
  enum { T, DF, Z, PV, PP };
  for (int j = 0; j < 6; j++) v[j] = dt_doubles((size_t) P);

  for (int a = 0; a < K; a++) for (int b = a + 1; b < K; b++, k++) {
    int m = 0, l = 0;
    double top = 0;
    for (int i = 0; i < n; i++) {
      if (g->code[i] == a) x[m++] = z[i]; else if (g->code[i] == b) y[l++] = z[i]; else continue;
      if (fabs(z[i]) > top) top = fabs(z[i]);
    }
    double df = m + l - 2, pooled = sqrt(((m - 1) * mi_var(x, (size_t) m, 0) + (l - 1) * mi_var(y, (size_t) l, 0)) / df);
    small[k] = m < 2 || l < 2;
    // No variance within the two groups beyond rounding: t is undefined.
    v[T][k]  = pooled > 1e-12 * top ? (mi_mean(x, (size_t) m, 0) - mi_mean(y, (size_t) l, 0)) / (pooled * sqrt(1. / m + 1. / l)) : MI_NA_REAL;
    if (mi_isnan(v[T][k])) v[T][k] = MI_NA_REAL;
    double *own = all + (size_t) k * (size_t) B;
    for (int j = 0; j < B; j++) {
      own[j] = perm[(size_t) j * (size_t) P + (size_t) k];
      if (small[k] || mi_isnan(own[j])) own[j] = MI_NA_REAL;
    }
    v[DF][k]  = df;
    v[Z][k]   = dt_perm_z(v[T][k], own, B);
    v[PV][k]  = mi_isnan(v[T][k]) ? MI_NA_REAL : 2 * mi_pt(-fabs(v[T][k]), df, 1, 0);
    v[PP][k]  = dt_perm_p(v[T][k], own, B, DT_TWO_SIDED, DT_TOL);
    n_of[k]   = m + l;
    n_perm[k] = B;
  }

  *t_perm = dt_matrix(all, B, P, labs);
  mi_node *out = mi_df_new(P);
  mi_df_add(out, "t",               dt_nums(v[T],  (size_t) P));
  mi_df_add(out, "Df",              dt_nums(v[DF], (size_t) P));
  mi_df_add(out, "z",               dt_nums(v[Z],  (size_t) P));
  mi_df_add(out, "n",               mi_ints(n_of, P));
  mi_df_add(out, "n_perm",          mi_ints(n_perm, P));
  mi_df_add(out, "p_value",         dt_nums(v[PV], (size_t) P));
  mi_df_add(out, "p_value_perm",    dt_nums(v[PP], (size_t) P));
  mi_df_add(out, "p_adjusted",      dt_p_adjust(v[PV], P, p_adjust));
  mi_df_add(out, "p_adjusted_perm", dt_p_adjust(v[PP], P, p_adjust));
  dt_row_names(out, labs);
  mi_df_built(out);

  // One warning for each reason, naming its pairs.
  for (int s = 1; s >= 0; s--) {
    const char *who = "";
    int m = 0;
    for (k = 0; k < P; k++) if (mi_isnan(v[T][k]) && small[k] == s) who = mi_text("%s%s%s", who, m++ ? ", " : "", labs[k]);
    if (m) dt_warning(mi_text("%s %s could not be tested: %s", m == 1 ? "Pair" : "Pairs", who,
                      s ? "a group has only one sample, so it has no variance." : "the distances to the group centres do not vary within the two groups."));
  }
  return out;
}

static mi_node *run_permdisp (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "permdisp", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  validate(&f);
  int         median   = dt_choice(&f, "type", "centroid median"), bias = mi_flag_arg(&f, "bias_adjust");
  const char *p_adjust = pairs_method(&f);
  mi_na_rule(&f, DM, BY_GROUP, 0);
  dt_dist_t   d;
  mi_factor_t g;
  dt_perm_t   pm;
  dt_dm(&f, 2, &d);
  const int *strata = dt_groups(&f, &d, &g);
  dt_perm_matrix(&f, d.n, &pm);
  dt_not_both(&pm, strata);

  // Distances to the group centres.
  int     n = d.n, K = g.n_levels, B = pm.n_perm, real, imaginary, converged, below = 0, *size = (int *) mi_alloc((size_t) K + 1, sizeof(int));
  double *z = dt_doubles((size_t) n), *res = dt_doubles((size_t) n), *own = dt_doubles((size_t) n), *disp = dt_doubles((size_t) K), top = 0;
  memset(size, 0, (size_t) K * sizeof(int));
  for (int i = 0; i < n; i++) size[g.code[i]]++;
  permdisp_dist(n, d.dm, g.code, K, median, f.cpus, z, &real, &imaginary, &converged);
  if (!converged) mi_warning("A spatial median did not converge in 1000 iterations.");
  for (int i = 0; i < n; i++) if (fabs(z[i]) > top) top = fabs(z[i]);
  for (int i = 0; i < n; i++) below |= z[i] < -1e-12 * top;
  if (below) mi_warning("Some squared distances to group centres are negative, and were set to 0.");
  for (int i = 0; i < n; i++) {
    double m = size[g.code[i]];
    z[i] = sqrt(z[i] > 0 ? z[i] : 0);
    if (bias && m > 1) z[i] = z[i] * sqrt(m / (m - 1));
  }
  for (int k = 0; k < K; k++) {
    int m = 0;
    for (int i = 0; i < n; i++) if (g.code[i] == k) own[m++] = z[i];
    disp[k] = mi_mean(own, (size_t) m, 0);
  }

  // One-way ANOVA of the distances.
  double   mean = mi_mean(z, (size_t) n, 0), df_g = K - 1, df_r = n - K;
  mi_sum_t s1 = { 0, 0 }, s2 = { 0, 0 };
  for (int i = 0; i < n; i++) {
    double a = disp[g.code[i]] - mean;
    res[i] = z[i] - disp[g.code[i]];
    mi_sum_add(&s1, a * a);
    mi_sum_add(&s2, res[i] * res[i]);
  }
  double ss_g = mi_sum_get(s1), ss_r = mi_sum_get(s2), F = (ss_g / df_g) / (ss_r / df_r);

  // Degenerate fits: sums of squares within about 1e-12 of the total are
  // rounding.
  const char *why = K < 2 ? "`groups` has only one group, so there is nothing to test."
    : df_r < 1 ? "Every group has only one sample, so there is nothing to test."
    : !(ss_g + ss_r > 0) ? "Every sample is as far from its group centre as every other, so there is nothing to test." : NULL;
  if (why) F = MI_NA_REAL;
  else if (ss_r <= 1e-12 * (ss_g + ss_r)) {
    F   = INFINITY;
    why = "The samples of each group are all equally far from its centre (no residual variation), so F is infinite and cannot be tested.";
  }
  if (why) mi_warning("%s", why);

  int     P = p_adjust ? K * (K - 1) / 2 : 0;
  double *perm = dt_doubles((size_t) B), *t_perm = dt_doubles((size_t) P * (size_t) B);
  perm_source_t ps = dt_source(&pm, n, strata, f.seed);
  permdisp_perm(n, res, z, g.code, K, &ps, B, p_adjust != NULL, f.cpus, perm, p_adjust ? t_perm : NULL);
  for (int b = 0; b < B && !mi_isfinite(F); b++) perm[b] = MI_NA_REAL;
  double   p  = mi_isfinite(F) ? dt_perm_p(F, perm, B, DT_GREATER, DT_TOL) : MI_NA_REAL;
  mi_node *tp = NULL, *pw = P ? t_tests(&g, z, t_perm, B, p_adjust, &tp) : NULL;

  // The table.
  static const char *const ROWS[] = { "Groups", "Residuals" };
  mi_node *tbl = mi_df_new(2);
  const struct { const char *name; double a, b; } COLS[] = {
    { "Df", df_g, df_r }, { "Sum Sq", ss_g, ss_r }, { "Mean Sq", ss_g / df_g, ss_r / df_r }, { "F", F, MI_NA_REAL }, { "N.Perm", B, MI_NA_REAL }, { "Pr(>F)", p, MI_NA_REAL } };
  for (int j = 0; j < 6; j++) { double two[] = { COLS[j].a, COLS[j].b }; mi_df_add(tbl, COLS[j].name, dt_nums(two, 2)); }
  mi_df_row_names(tbl, ROWS);

  dt_test_t t = { "permdisp", "Homogeneity of multivariate dispersions (PERMDISP)", d.title, "F", F, p, dt_perm_z(F, perm, B), B, n, perm, B, dt_how(&pm, strata), NULL };
  mi_node *out = dt_result(&f, &t, mi_list(7, "table", anova_table(tbl, NULL, NULL), "distances", dt_named(z, n, d.labels), "dispersions", dt_named(disp, K, g.levels),
    "type", mi_string(median ? "median" : "centroid"), "bias_adjust", mi_result_node(mi_frame_value(&f, "bias_adjust")), "pairwise", pw, "p_adjust", text_or_null(p_adjust)));
  mi_set(out, "t_perm", tp);
  return out;
}


//======================================================
// permanova()
//======================================================
static const mi_arg_t ARGS_PERMANOVA[] = {
  MI_ARG("dm"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_STR("by", "overall"), MI_ARG_LGL("pairwise", 0),
  MI_ARG_STR("p_adjust", "holm"), MI_ARG_INT("permutations", 999), MI_ARG_NULL("strata"), MI_ARG_NULL("plots"), MI_ARG_INT("seed", 0), ARGS_SPLIT };

static const char FORMULA_MSG[] = "`formula` must be a formula, such as `~ treatment + ph`.";

// formula_dm() (R/ord_utils.r): `dm ~ a + b` as the distances, which the
// binding has looked up (`.left`; or `.error`), and a formula.
void dt_formula_dm (mi_frame_t *f) {
  const mi_node   *dm = mi_frame_value(f, "dm"), *lhs = mi_node_attr(dm, ".left"), *error = mi_node_attr(dm, ".error");
  mi_formula_t     fo;
  mi_formula_err_t err;
  if (dm->type != MI_T_FORMULA || mi_formula_parse(dm->v.s[0], &fo, &err) || !fo.lhs) return;
  if (mi_frame_value(f, "formula")->type != MI_T_NULL)
    mi_input_error(NULL, NULL, "Give either a formula with the distances on its left-hand side (`dm`), or `dm` and `formula`, not both.");
  if (error) mi_error("%s", error->v.s[0]);
  if (!lhs)  mi_not_native("dm", "`dm` is a formula, whose left side only R can look up: give the distances as `dm`, and the terms as `formula`.");
  fo.lhs = NULL;
  dt_assign(f, "formula", dt_formula(mi_formula_text(&fo)));
  dt_assign(f, "dm", lhs);
  const mi_node *info = mi_node_attr(lhs, ".mieco"), *history = mi_node_get(info, "history");
  if (info && !f->prior && !f->prior_norm) {
    f->prior      = history && history->n ? history : NULL;
    f->prior_norm = mi_node_get(info, "norm");
  }
}

// Whether two values, neither missing, are the same.
static int same_value (const mi_node *x, int i, int j) {
  return x->type == MI_T_STRING ? strcmp(x->v.s[i], x->v.s[j]) == 0 : x->type == MI_T_DOUBLE ? x->v.d[i] == x->v.d[j] : x->v.i[i] == x->v.i[j];
}

// The first sample (from 0) of a plot in which `x` has another value than in
// the first of its samples, or -1 (changed_within()); *text: how.
static int changed_within (const mi_node *x, const mi_node *plots, const char **text) {
  int          n = (int) x->n, bad = -1, first = -1;
  const char **label = mi_labels(x), **plot = mi_labels(plots);
#define THERE(i) (!mi_is_missing(x, (size_t) (i)) && !mi_is_missing(plots, (size_t) (i)))
  for (int i = 0; i < n && bad < 0; i++) {
    if (!THERE(i)) continue;
    for (first = 0; !THERE(first) || !same_value(plots, first, i); first++) ;
    if (!same_value(x, first, i)) bad = i;
  }
  if (bad < 0) return -1;
  mi_names_t v = { NULL, 0, 0 };
  for (int i = 0; i < n; i++) if (THERE(i) && same_value(plots, i, bad)) mi_names_add(&v, label[i] ? label[i] : "NA");   // (A factor's level NA.)
#undef THERE
  const char *all = "";
  for (int k = 0; k < v.n && k < 3; k++) all = mi_text("%s%s\"%s\"", all, k ? ", " : "", v.s[k]);
  *text = mi_text(" changes within plot \"%s\" (%s%s)", plot[bad] ? plot[bad] : "NA", all, v.n > 3 ? ", ..." : "");
  return bad;
}

// check_whole_plots(): the variables of the terms tested must be the same in
// all of a plot. `rows`: of `data`, by sample. `groups`: they were given
// so (1; 2: as the name of a column).
static void check_whole_plots (const mi_model_design_t *des, const mi_node *data, const int *rows, int n, const mi_node *plots, int groups) {

  const mi_terms_t *t = &des->terms;
  mi_names_t        cols = { NULL, 0, 0 }, bad = { NULL, 0, 0 };
  const char      **how;
  int               first = -1, many = 0;
  mi_terms_names(t, &cols);
  for (int i = 0; i < n && !many; i++) many = !same_value(plots, 0, i);
  if (!many) return;
  how = (const char **) mi_alloc((size_t) cols.n + 1, sizeof(char *));
  for (int k = 0; k < cols.n; k++) {
    const char *text;
    if (changed_within(mi_take(mi_data_column(data, cols.s[k]), rows, n), plots, &text) >= 0) { how[bad.n] = text; mi_names_add(&bad, cols.s[k]); }
  }
  // (Of a formula: those of the terms made only of variables that change.)
  if (groups) first = bad.n ? 0 : -1;
  for (int k = 0; !groups && k < t->n_terms && first < 0; k++) {
    mi_names_t own = { NULL, 0, 0 };
    int        all = 1;
    for (int j = 0; j < t->terms[k].order; j++) mi_expr_names(t->vars[t->terms[k].var[j]].expr, &own);
    for (int j = 0; j < own.n; j++) all &= mi_names_find(&bad, own.s[j]) >= 0;
    if (own.n && all) first = mi_names_find(&bad, own.s[0]);
  }
  if (first < 0) return;
  mi_input_error(groups ? "groups" : "formula", NULL,
    "With `plots`, whole plots are exchanged, so what is tested must be the same in all the samples of a plot. %s%s. "
    "To test it, permute the samples within each plot: give `strata` in place of `plots`.%s",
    groups == 1 ? "`groups`" : mi_text("\"%s\"", bad.s[first]), how[first],
    groups ? "" : " If it is not what you test, only something to account for, put it in `Condition()` (with `dist_test()`, in `given`).");
}

// plot_perms() and block_perms(): each plot's samples go, in their order, to
// the places of another's of as many.
static void plot_perms (const mi_node *plots, int seed, dt_perm_t *pm) {

  mi_factor_t g;
  mi_factor_read(plots, "plots", &g);
  int  n = g.n, K = g.n_levels, B = pm->n_perm, alone = 0, sizes = 0;
  int *size = (int *) mi_alloc((size_t) K + 1, sizeof(int)), *of = (int *) mi_alloc((size_t) n + 2, sizeof(int));
  if (K < 2) mi_input_error("plots", NULL, "`plots` must have at least two plots to permute.");
  memset(size, 0, ((size_t) K + 1) * sizeof(int));
  memset(of,   0, ((size_t) n + 2) * sizeof(int));
  for (int i = 0; i < n; i++) size[g.code[i]]++;
  for (int k = 0; k < K; k++) sizes += of[size[k]]++ == 0;
  for (int k = 0; k < K; k++) alone += of[size[k]] == 1;
  if (alone == K)
    mi_input_error("plots", NULL, "No two of the %d `plots` have the same number of samples, so none can change places.", K);
  if (sizes > 1)
    mi_warning("The `plots` differ in their numbers of samples, and only those with the same number change places%s: the test has less power.",
               alone ? mi_text(" (%d of %d can't)", alone, K) : "");
  pm->perms = NULL;
  if (!B) return;

  // The plots by size, and each one's samples.
  int *plot = (int *) mi_alloc((size_t) K, sizeof(int)), *cls = (int *) mi_alloc((size_t) K, sizeof(int)), *beg = (int *) mi_alloc((size_t) K + 1, sizeof(int));
  int *mem  = (int *) mi_alloc((size_t) n + 1, sizeof(int)), *p = (int *) mi_alloc((size_t) K, sizeof(int)), m = 0, c = -1;
  for (int s = 1; s <= n; s++) if (of[s]) { c++; for (int k = 0; k < K; k++) if (size[k] == s) { plot[m] = k; cls[m++] = c; } }
  beg[0] = 0;
  for (int r = 0, q = 0; r < K; r++) {
    for (int i = 0; i < n; i++) if (g.code[i] == plot[r]) mem[q++] = i;
    beg[r + 1] = q;
  }
  int *perms = (int *) mi_alloc((size_t) n * (size_t) B, sizeof(int));
  perm_source_t ps;
  perm_source_set(&ps, K, NULL, sizes > 1 ? cls : NULL, seed);
  for (int b = 0; b < B; b++) {
    perm_source_get(&ps, b + 1, p);
    for (int r = 0; r < K; r++) for (int j = 0; j < beg[r + 1] - beg[r]; j++) perms[(size_t) b * (size_t) n + (size_t) mem[beg[r] + j]] = mem[beg[p[r]] + j];
  }
  pm->perms = perms;
}

// The sums, by permutation, of the rows of `ss` (m x B1) that `in` marks among
// those from `from` on (NULL: all of them).
static double *sums_of (const double *ss, int m, int B1, int from, int n, const int *in, int which) {
  double *out = dt_doubles((size_t) B1);
  for (int b = 0; b < B1; b++) {
    const double *x = ss + (size_t) b * (size_t) m + from;
    mi_sum_t      s = { 0, 0 };
    for (int j = 0; j < n; j++) if (!in || in[j] == which) mi_sum_add(&s, x[j]);
    out[b] = mi_sum_get(s);
  }
  return out;
}

// The strata of `data`'s rows as model_design() takes them: a column's name,
// or a value per row.
static const mi_node *row_strata (const mi_node *strata, const mi_data_t *data) {
  if (strata->type == MI_T_NULL) return NULL;
  const mi_node *col = strata->type == MI_T_STRING && strata->n == 1 && strata->v.s[0] ? mi_data_column(data->node, strata->v.s[0]) : NULL;
  if (!col && (strata->n != (size_t) data->n || mi_node_attr(strata, "dim")))
    mi_input_error("strata", NULL, "`strata` must be the name of a column of `data`, or have one value per row of `data` (%d).", data->n);
  return col ? col : strata;
}

static mi_node *run_permanova (const mi_node *args) {

  mi_frame_t       f;
  mi_formula_err_t err;
  mi_frame_begin(&f, "permanova", args);
  const mi_node *fo = mi_frame_value(&f, "formula"), *none = mi_node_null(NULL);

  // The second argument takes a formula or, as shorthand, one variable.
  if (mi_given(&f, "formula") && fo->type != MI_T_FORMULA && !(fo->type == MI_T_NULL && mi_given(&f, "groups"))) {
    if (fo->type == MI_T_STRING && fo->n == 1 && fo->v.s[0] && strchr(fo->v.s[0], '~')) {
      mi_formula_t   own;
      const mi_node *data = mi_frame_value(&f, "data");
      if (mi_formula_parse(fo->v.s[0], &own, &err)) {
        mi_data_t d;
        int       table = !(mi_is_atomic(data) && !mi_node_attr(data, "dim")) && !mi_data_read(data, &d, &err) && d.node;
        mi_input_error("formula", NULL, "%s%s", FORMULA_MSG, table ? mi_backtick_hint(fo->v.s[0], d.node, "") : "");
      }
      mi_frame_replace(&f, "formula", dt_formula(mi_formula_text(&own)));
    }
    else {
      if (mi_given(&f, "groups")) mi_input_error(NULL, NULL, "Give `groups` or `formula`, not both.");
      dt_assign(&f, "groups", fo);
      dt_assign(&f, "formula", none);
    }
  }
  validate(&f);
  dt_assign(&f, "seed", mi_int(f.seed));
  enum { OVERALL, TERMS, MARGIN, ONEDF };
  int            by = dt_choice(&f, "by", "overall terms margin onedf"), no_groups = !mi_given(&f, "groups");
  const mi_node *dm = mi_frame_value(&f, "dm"), *groups = mi_frame_value(&f, "groups");
  if (!dm) mi_error("argument \"dm\" is missing, with no default");   // (R's own words.)

  // adonis2()'s style, permanova(dm ~ terms, data): the metadata may come
  // second, where `groups` is.
  mi_formula_t two;
  int lhs = dm->type == MI_T_FORMULA && !mi_formula_parse(dm->v.s[0], &two, &err) && two.lhs;
  if (lhs && !no_groups && mi_frame_value(&f, "data")->type == MI_T_NULL && mi_node_inherits(groups, "data.frame")) {
    dt_assign(&f, "data", groups);
    no_groups = 1;
  }
  if (no_groups) dt_assign(&f, "groups", none);
  if (mi_frame_value(&f, "data")->type == MI_T_FORMULA || mi_frame_value(&f, "groups")->type == MI_T_FORMULA)
    mi_input_error(NULL, NULL, "The formula comes before the data: permanova(dm, ~ a + b, data = meta), or one variable: permanova(dm, groups = \"a\", data = meta).");
  dt_formula_dm(&f);
  dt_assign(&f, "dm",      mi_frame_value(&f, "dm"));
  dt_assign(&f, "formula", mi_frame_value(&f, "formula"));

  if (mi_split_given(&f)) return mi_split_run(&f);
  const char *p_adjust = pairs_method(&f);
  static const char *const VARS[] = { "groups", "formula", "strata", "plots", NULL };
  mi_na_rule(&f, DM, VARS, 0);
  dt_dist_t d;
  dt_dm(&f, 2, &d);
  int n = d.n;

  const mi_node *plots = mi_frame_value(&f, "plots"), *dim = mi_node_attr(mi_frame_value(&f, "permutations"), "dim");
  if (plots->type == MI_T_NULL) plots = NULL;
  else {
    if (mi_frame_value(&f, "strata")->type != MI_T_NULL || (dim && dim->n == 2))
      mi_input_error("plots", NULL, "Give only one of `strata`, `plots` and a `permutations` matrix.");
    plots = mi_sample_values(&f, "plots", d.labels, n, "`dm`");
  }

  //--------------------------------------------------------
  // The model: `groups` is ~ groups; else `formula`.
  //--------------------------------------------------------
  const mi_node *data, *by_row, *strata_v = NULL;
  const char    *text;
  mi_data_t      table;
  int           *rows = NULL, *strata = NULL, one = 0;
  groups = mi_frame_value(&f, "groups");
  fo     = mi_frame_value(&f, "formula");
  if (groups->type != MI_T_NULL) {
    if (fo->type != MI_T_NULL) mi_input_error(NULL, NULL, "Give `groups` or `formula`, not both.");
    mi_variable_t v;
    const char   *col;
    mi_test_groups(&f, d.labels, n, "`dm`", &v);
    strata_v = mi_sample_values(&f, "strata", d.labels, n, "`dm`");
    data     = dt_data(&f, &d, &v, &col);
    text     = mi_text("~ %s", mi_name_code(col));
    one      = groups->n == 1 ? 2 : 1;
    rows     = (int *) mi_alloc((size_t) n, sizeof(int));
    for (int i = 0; i < n; i++) rows[i] = i;
  }
  else {
    if (fo->type == MI_T_NULL)
      mi_input_error(NULL, NULL, "%sOr give `data` and a `formula`, such as `formula = ~ a + b`.", no_groups
        ? "`groups` is required: one value per sample, or a column name of `data`. " : "`groups` is NULL (a misspelled column, such as meta$tretment?). ");
    if (mi_frame_value(&f, "data")->type == MI_T_NULL) mi_input_error("data", NULL, "`data` is required with `formula`: the sample metadata.");
    if (mi_data_read(mi_frame_value(&f, "data"), &table, &err)) mi_formula_raise(&err);
    by_row = row_strata(mi_frame_value(&f, "strata"), &table);
    if (mi_match_rows(d.labels, n, table.rows, table.n, "`dm`", "`data`", "row", &rows, &err)) mi_formula_raise(&err);
    if (by_row) strata_v = mi_take(by_row, rows, n);
    data = table.node;
    text = fo->v.s[0];
  }
  if (strata_v && mi_level_codes(strata_v, "x", &strata, &err)) mi_formula_raise(&err);
  mi_model_design_t des;
  if (mi_model_design(text, data, NULL, rows, n, 0, &des, &err)) mi_formula_raise(&err);

  dt_perm_t pm;
  dt_perm_matrix(&f, n, &pm);
  dt_not_both(&pm, strata);
  if (plots) {
    check_whole_plots(&des, data, rows, n, plots, one);
    plot_perms(plots, f.seed, &pm);
  }
  int B = pm.n_perm, B1 = B + 1, T = des.terms.n_terms;

  // The one categorical variable: whose groups are compared (pairwise), and
  // which has a faster kernel.
  const mi_node *v = T == 1 ? mi_data_column(data, mi_label_column(des.terms.terms[0].label)) : NULL;
  mi_factor_t    g;
  int            factor = v && (mi_node_inherits(v, "factor") || v->type == MI_T_STRING || v->type == MI_T_LOGICAL);
  if (factor) mi_factor_read(mi_take(v, rows, n), "groups", &g);
  if (p_adjust && (!factor || des.has_z))
    mi_input_error("pairwise", NULL, "`pairwise = TRUE` compares the groups of one categorical variable: give it as `groups`, or as the only term of `formula`, "
                   "with no `Condition()`.");

  //--------------------------------------------------------
  // Bases for the full model and, for by = 'margin', each
  // model without one of its droppable terms.
  //--------------------------------------------------------
  int         X = des.x.p, S = 1, m = 0;
  mi_basis_t  cond, *set = (mi_basis_t *) mi_alloc((size_t) T + 1, sizeof(mi_basis_t));
  char       *can = (char *) mi_alloc((size_t) T + 1, 1);
  int        *scope = (int *) mi_alloc((size_t) T + 1, sizeof(int));
  mi_condition_basis(des.has_z ? des.z.x : NULL, n, des.has_z ? des.z.p : 0, &cond);
  if (!cond.rank) mi_condition_basis(NULL, n, 0, &cond);
  mi_design_basis(des.x.x, n, X, &cond, &set[0]);
  int  rz = cond.rank, rank = set[0].rank, *ass = (int *) mi_alloc((size_t) rank + 1, sizeof(int));
  for (int j = 0; j < rank; j++) ass[j] = des.x.assign[set[0].keep[j]];
  if (by == MARGIN && rank) {
    mi_terms_droppable(&des.terms, can);
    for (int k = 0; k < T; k++) {
      int in = 0, p = 0;
      for (int j = 0; j < rank; j++) in |= ass[j] == k + 1;
      if (!can[k] || !in) continue;
      double *less = dt_doubles((size_t) n * (size_t) X);
      for (int j = 0; j < X; j++) if (des.x.assign[j] != k + 1) memcpy(less + (size_t) n * (size_t) p++, des.x.x + (size_t) n * (size_t) j, (size_t) n * sizeof(double));
      scope[S] = k;
      mi_design_basis(less, n, p, &cond, &set[S++]);
    }
  }

  // The table has rows of its own.
  static const char *const OWN[] = { "Conditional", "Residual", "Total" };
  for (int o = rz ? 0 : 1; o < 3 && rank; o++) {
    int taken = 0;
    for (int k = 0; k < T && by == TERMS; k++)       taken |= strcmp(des.terms.terms[k].label, OWN[o]) == 0;
    for (int s = 1; s < S && by == MARGIN; s++)      taken |= strcmp(des.terms.terms[scope[s]].label, OWN[o]) == 0;
    for (int j = 0; j < rank && by == ONEDF; j++)    taken |= strcmp(des.x.columns[set[0].keep[j]], OWN[o]) == 0;
    if (!taken) continue;
    mi_condition_t c = { mi_text("A term of the model is called \"%s\", as a row of the result's own is. Give the column of `data` another name.", OWN[o]),
                         NULL, "data", NULL, mi_node_string(NULL, OWN[o]), 0, 0 };
    mi_raise(&c);
  }

  //--------------------------------------------------------
  // Sums of squares for the identity and each permutation.
  //--------------------------------------------------------
  int      quick = factor && !rz && by != ONEDF && rank;
  double   total, ss_z = 0, *ss, **set_ss = (double **) mi_alloc((size_t) S, sizeof(double *));
  perm_source_t ps = dt_source(&pm, n, strata, f.seed), still = ps;
  if (quick) {
    ss = dt_doubles((size_t) B1);
    permanova_ss(n, d.dm, g.code, NULL, 0, NULL, NULL, 0, &ps, B, f.cpus, ss, &total);
    set_ss[0] = ss;
    for (int s = 1; s < S; s++) { set_ss[s] = dt_doubles((size_t) B1); memset(set_ss[s], 0, (size_t) B1 * sizeof(double)); }
  }
  else {
    for (int s = 0; s < S; s++) m += set[s].rank;
    double *cols = dt_doubles((size_t) n * (size_t) m);
    int    *of   = (int *) mi_alloc((size_t) m + 1, sizeof(int)), q = 0;
    for (int s = 0; s < S; s++) {
      if (set[s].rank) memcpy(cols + (size_t) n * (size_t) q, set[s].cols, (size_t) n * (size_t) set[s].rank * sizeof(double));
      for (int j = 0; j < set[s].rank; j++) of[q++] = s + 1;
    }
    ss = dt_doubles((size_t) m * (size_t) B1);
    permanova_ss(n, d.dm, NULL, cols, m, of, rz && rank ? cond.cols : NULL, rank ? rz : 0, &ps, rank ? B : 0, f.cpus, ss, &total);
    q = 0;
    for (int s = 0; s < S; s++) { set_ss[s] = sums_of(ss, m, B1, q, set[s].rank, NULL, 0); q += set[s].rank; if (!rank) break; }
  }
  if (rz) {   // The conditions' (observed only).
    double *own = dt_doubles((size_t) rz), again;
    int    *of  = (int *) mi_alloc((size_t) rz, sizeof(int));
    for (int j = 0; j < rz; j++) of[j] = 1;
    permanova_ss(n, d.dm, NULL, cond.cols, rz, of, NULL, 0, &still, 0, f.cpus, own, &again);
    ss_z = mi_sum(own, (size_t) rz, 0);
  }
  int     df_res  = n - 1 - rz - rank;
  double *ss_full = set_ss[0], *ss_res = dt_doubles((size_t) B1);
  for (int b = 0; b < B1; b++) ss_res[b] = total - ss_z - ss_full[b];

  //--------------------------------------------------------
  // Numerators: one per test, by permutation.
  //--------------------------------------------------------
  int           Q = 0, *df = (int *) mi_alloc((size_t) rank + (size_t) T + 2, sizeof(int));
  double      **num  = (double **) mi_alloc((size_t) rank + (size_t) T + 2, sizeof(double *));
  const char  **name = (const char **) mi_alloc((size_t) rank + (size_t) T + 2, sizeof(char *));
#define TEST(label, ss, d) { name[Q] = label; num[Q] = ss; df[Q++] = d; }
  if (!rank) ;
  else if (by == OVERALL) TEST("Model", ss_full, rank)
  else if (by == TERMS && quick) TEST(des.terms.terms[0].label, ss_full, rank)
  else if (by == TERMS) {
    for (int j = 0; j < rank; j++) {
      int seen = 0, own = 0;
      for (int k = 0; k < rank; k++) { if (k < j) seen |= ass[k] == ass[j]; own += ass[k] == ass[j]; }
      if (!seen) TEST(des.terms.terms[ass[j] - 1].label, sums_of(ss, m, B1, 0, rank, ass, ass[j]), own)
    }
  }
  else if (by == ONEDF) {
    for (int j = 0; j < rank; j++) TEST(des.x.columns[set[0].keep[j]], sums_of(ss, m, B1, j, 1, NULL, 0), 1)
  }
  else for (int s = 1; s < S; s++) {
    double *own = dt_doubles((size_t) B1);
    for (int b = 0; b < B1; b++) own[b] = ss_full[b] - set_ss[s][b];
    TEST(des.terms.terms[scope[s]].label, own, rank - set[s].rank)
  }
#undef TEST

  // Untestable: no residual degrees of freedom, no variation at all, or a term
  // with no degrees of freedom left (aliased).
  int untestable = total <= 0 || df_res <= 0;
  if (total <= 0)       mi_warning("All distances are 0, so there is nothing to test.");
  else if (df_res <= 0) mi_warning("The model has no residual degrees of freedom, so it cannot be tested.");
  else if (!rank)       mi_warning("No terms to test: every column of the model is constant or aliased.");
  double *F = dt_doubles((size_t) Q * (size_t) B1), *f_prm = dt_doubles((size_t) Q * (size_t) B), *model = dt_doubles((size_t) B1);
  for (int q = 0; q < Q; q++) for (int b = 0; b < B1; b++) {
    double x = untestable || !df[q] ? MI_NA_REAL : num[q][b] / df[q] / (ss_res[b] / df_res);
    F[(size_t) q * (size_t) B1 + (size_t) b] = x;
    if (b) f_prm[(size_t) q * (size_t) B + (size_t) b - 1] = x;
  }

  //--------------------------------------------------------
  // The table.
  //--------------------------------------------------------
  int          R = Q + 2 + (rz > 0), r = 0;
  double      *col[5];
  const char **row = (const char **) mi_alloc((size_t) R, sizeof(char *));
  for (int j = 0; j < 5; j++) col[j] = dt_doubles((size_t) R);
#define ROW(label, d, s, stat, p) { row[r] = label; col[0][r] = d; col[1][r] = s; col[2][r] = total > 0 ? (s) / total : MI_NA_REAL; col[3][r] = stat; col[4][r++] = p; }
  if (rz) ROW("Conditional", rz, ss_z, MI_NA_REAL, MI_NA_REAL)
  for (int q = 0; q < Q; q++) {
    double stat = F[(size_t) q * (size_t) B1];
    ROW(name[q], df[q], num[q][0], stat, dt_perm_p(stat, f_prm + (size_t) q * (size_t) B, B, DT_GREATER, DT_TOL))
  }
  ROW("Residual", df_res, ss_res[0], MI_NA_REAL, MI_NA_REAL)
  ROW("Total",    n - 1,  total,     MI_NA_REAL, MI_NA_REAL)
#undef ROW
  static const char *const COLS[] = { "Df", "SumOfSqs", "R2", "F", "Pr(>F)" };
  static const char *const TESTED[] = {
    "Model tested as a whole", "Terms added sequentially (first to last)", "Marginal effects of terms", "Sequential test for contrasts" };
  mi_node *tbl = mi_df_new(R);
  for (int j = 0; j < 5; j++) mi_df_add(tbl, COLS[j], dt_nums(col[j], (size_t) R));
  dt_row_names(tbl, row);
  const char *permutation = plots ? "whole plots" : dt_how(&pm, strata);
  mi_node    *heading     = mi_string(mi_text("Permutation test for PERMANOVA\n%s\nPermutation: %s%s\nNumber of permutations: %d\n", TESTED[by],
                                              strcmp(permutation, "within strata") == 0 ? "free, " : "", permutation, B));
  tbl = anova_table(tbl, heading, dt_matrix(f_prm, B, Q, name));

  // The model as a whole, whatever `by` is; and each pair of groups.
  for (int b = 0; b < B1; b++) model[b] = rank && !untestable ? ss_full[b] / rank / (ss_res[b] / df_res) : MI_NA_REAL;
  dt_pairs_t how   = { "F R2", "r2", plots ? "plots" : "strata", NULL, NULL };
  dt_perm_t  count = { B, plots ? NULL : pm.perms };
  mi_node   *pw    = p_adjust ? dt_pairwise(&f, &d, &g, plots ? plots : strata ? mi_ints(strata, n) : NULL, &count, p_adjust, &how) : NULL;
  dt_test_t  t   = { "permanova", "Permutational multivariate analysis of variance (PERMANOVA)", d.title, "F", model[0],
                     dt_perm_p(model[0], model + 1, B, DT_GREATER, DT_TOL), dt_perm_z(model[0], model + 1, B), B, n, model + 1, B, permutation, NULL };
  return dt_result(&f, &t, mi_list(5, "r2", mi_dbl(total > 0 ? ss_full[0] / total : MI_NA_REAL), "table", tbl, "by", mi_result_node(mi_frame_value(&f, "by")),
                                   "pairwise", pw, "p_adjust", text_or_null(p_adjust)));
}


//======================================================
// dist_test(): a test by its name, with the arguments
// that every test has (R/stat_tests.r; wrapper_design(),
// R/wrappers.r).
//======================================================
static const mi_arg_t ARGS_DIST_TEST[] = {
  MI_ARG("dm"), MI_ARG("test"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("given"), MI_ARG("..."), MI_ARG_NULL("formula"), MI_ARG_NULL("split"), MI_ARGS_END };

// DIST_TESTS' columns `groups` (what it tests: categories, numbers) and
// `design` (1: a model).
static const struct { const char *id; int categories, numbers, model; } TESTS[] = {
  { "anosim", 1, 0, 0 }, { "mantel", 0, 1, 0 }, { "mantel_partial", 0, 1, 1 }, { "mirkat", 1, 1, 1 }, { "mrpp", 1, 0, 0 }, { "permanova", 1, 1, 1 },
  { "permdisp", 1, 0, 0 } };
#define N_TESTS ((int) (sizeof(TESTS) / sizeof(TESTS[0])))

static const char *no_dist_test (const char *needle) {
  int da = mi_is_method("DA_TESTS", needle), alpha = mi_is_method("ALPHA_TESTS", needle);
  return da && alpha ? "a test of a count table (use da_test()) or of alpha diversity values (use alpha_test())."
    : da    ? "a differential abundance test of a count table: use da_test()."
    : alpha ? "a test of alpha diversity values: use alpha_test()." : NULL;
}

// test_group_type(): whether `groups` is of a kind that test `t` tests.
static void check_type (const mi_node *groups, const mi_node *data, int t, int split) {

  mi_data_t        d;
  mi_formula_err_t err;
  const mi_node   *v = NULL;
  const char      *what = "`groups`", *type, *col = groups->type == MI_T_STRING && groups->n == 1 ? groups->v.s[0] : NULL, *others = "";
  int              one = groups->type == MI_T_STRING && groups->n == 1, table = 0;
  if (data->type == MI_T_NULL) { if (mi_is_atomic(groups) && !one) v = groups; }
  else {
    if (mi_data_read(data, &d, &err)) return;
    table = !mi_is_atomic(data) || mi_node_attr(data, "dim");
    if (table && col && mi_data_column(d.node, col)) {
      v    = mi_data_column(d.node, col);
      what = mi_text("`data` column %s", mi_name_list(&col, 1));
    }
    else if (mi_is_atomic(groups) && groups->n == (size_t) d.n) v = groups;
  }
  if (!v) return;

  const mi_node *cls = mi_node_attr(v, "class");
  int categories = mi_node_inherits(v, "factor") || v->type == MI_T_STRING || v->type == MI_T_LOGICAL, numbers = !categories && mi_is_numeric(v), k = 0;
  if (categories) {
    mi_names_t   u = { NULL, 0, 0 };
    const char **s = mi_labels(v);
    for (size_t i = 0; i < v->n; i++) if (s[i]) mi_names_add(&u, s[i]);
    k = u.n;
  }
  if (strcmp(TESTS[t].id, "mirkat") == 0 && categories && !split && k != 2)
    mi_input_error("test", NULL, "`test = \"mirkat\"` tests numeric values or a binary outcome (two categories), but %s has %d categories.", what, k);
  if ((categories && TESTS[t].categories) || (numbers && TESTS[t].numbers)) return;

  type = categories ? "categorical" : numbers ? "numeric" : cls && cls->type == MI_T_STRING ? cls->v.s[0] : "list";
  for (int j = 0; j < N_TESTS; j++)
    if (((categories && TESTS[j].categories) || (numbers && TESTS[j].numbers)) && !(categories && k != 2 && strcmp(TESTS[j].id, "mirkat") == 0))
      others = mi_text("%s%s%s", others, *others ? ", " : "", TESTS[j].id);
  mi_input_error("test", NULL, "`test = \"%s\"` tests %s%s%s, but %s is %s%s.%s", TESTS[t].id,
    TESTS[t].categories ? "categorical groups (a factor, character, or logical vector)" : "", TESTS[t].categories && TESTS[t].numbers ? " or " : "",
    TESTS[t].numbers ? "numeric values" : "", what, categories || numbers ? "" : "of class ", type, *others ? mi_text(" For %s values, use: %s.", type, others) : "");
}

// The names of columns of `data` in `x`, the argument `arg`, once each, added
// to `out`.
static void column_names (const mi_node *x, const char *arg, const mi_data_t *d, mi_names_t *out) {
  mi_names_t lost = { NULL, 0, 0 };
  int        text = x->type == MI_T_STRING && !mi_node_inherits(x, "factor"), ok = text && d->node, na = text && mi_any_missing(x);
  const char *not_found = "";
  for (size_t k = 0; text && !na && d->node && k < x->n; k++) if (!mi_data_column(d->node, x->v.s[k])) { ok = 0; mi_names_add(&lost, x->v.s[k]); }
  for (int k = 0; k < lost.n; k++) not_found = mi_text("%s%s%s", not_found, k ? ", " : " Not found: ", lost.s[k]);
  if (!ok || na)
    mi_input_error(NULL, NULL, "%s must name columns of `data`.%s%s", strcmp(arg, "given") == 0 ? "`given`" : "With `given` or several `groups`, `groups`", not_found,
                   lost.n ? "." : text && d->node && !na ? " Not found: ." : "");
  for (size_t k = 0; k < x->n; k++) {
    if (strchr(x->v.s[k], '`')) mi_input_error(NULL, NULL, "Column names with a backtick can't be used in `%s`.", arg);
    mi_names_add(out, x->v.s[k]);
  }
}

static const char *sum_text (const mi_names_t *x) {
  const char *s = "";
  for (int k = 0; k < x->n; k++) s = mi_text("%s%s%s", s, k ? " + " : "", mi_name_code(x->s[k]));
  return s;
}

static mi_node *run_dist_test (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "dist_test", args);
  const mi_node *x = mi_frame_value(&f, "test"), *dm = mi_frame_value(&f, "dm"), *groups = mi_frame_value(&f, "groups"), *data = mi_frame_value(&f, "data"),
                *given = mi_frame_value(&f, "given"), *formula = mi_frame_value(&f, "formula"), *split = mi_frame_value(&f, "split"), *none = mi_node_null(NULL);
  if (!x) mi_error("argument \"test\" is missing, with no default");   // (R's own words.)
  const char *id = mi_match_test(x, "DIST_TESTS", no_dist_test), *y = "groups", *design = NULL;
  int         t  = 0, own_given = 0, is_split = split->type != MI_T_NULL;
  while (strcmp(TESTS[t].id, id) != 0) t++;
#define GIVEN(v) ((v)->type != MI_T_NULL)

  // mantel() and mantel_partial() call the variable `y`; the latter's `given`
  // is distances, or a column, in any form it takes.
  if (strncmp(id, "mantel", 6) == 0) {
    if (GIVEN(formula)) mi_input_error(NULL, NULL, "`%s` takes one variable, as `groups`, not a `formula`.", id);
    if (!TESTS[t].model && GIVEN(given)) mi_input_error("mantel", NULL, "`mantel` takes no `given`: `mantel_partial` does.");
    y         = "y";
    own_given = 1;
  }
  else {
    if (given->type == MI_T_FORMULA || (given->type == MI_T_STRING && given->n == 1 && given->v.s[0] && strchr(given->v.s[0], '~')))
      mi_input_error("given", NULL, "`given` names columns of `data`, such as `given = c(\"age\", \"sex\")`. Give a formula by name: `formula = ~ ...`.");
    if (!TESTS[t].model) {
      if (GIVEN(given))
        mi_input_error(id, NULL, "`%s` takes one variable, `groups`, and no `given`. The methods whose `design` is \"model\" take both.", id);
      if (GIVEN(formula)) mi_input_error(id, NULL, "`%s` takes one variable, as `groups`, not a `formula`.", id);
    }
    else {
      mi_data_t        d;
      mi_formula_err_t err;
      mi_names_t       g = { NULL, 0, 0 }, c = { NULL, 0, 0 };
      const mi_node   *dim = mi_node_attr(data, "dim"), *dn = mi_node_attr(data, "dimnames");
      memset(&d, 0, sizeof(d));
      if (GIVEN(data) && !(mi_is_atomic(data) && !dim) && !(dim && !(dn && dn->v.list[1]->type != MI_T_NULL))) mi_data_read(data, &d, &err);
      int several = groups->type == MI_T_STRING && groups->n > 1 && d.node;
      for (size_t k = 0; several && k < groups->n; k++) several = groups->v.s[k] && mi_data_column(d.node, groups->v.s[k]);
      if (GIVEN(given) || several) {
        if (GIVEN(formula)) mi_input_error(NULL, NULL, "Give `formula`, or column names as `groups` and `given`, not both.");
        if (GIVEN(given)) column_names(given, "given", &d, &c);
        // mirkat(): `groups` stays the outcome, in any form it takes.
        if (strcmp(id, "mirkat") == 0) {
          if (!c.n) mi_error("attempt to use zero-length variable name");   // (R's own words, of a formula without a term.)
          design = mi_text("~%s", sum_text(&c));
        }
        else {
          if (GIVEN(groups)) column_names(groups, "groups", &d, &g);
          mi_names_t both = { NULL, 0, 0 };
          const char *all = "";
          for (int k = 0; k < g.n; k++) if (mi_names_find(&c, g.s[k]) >= 0) { mi_names_add(&both, g.s[k]); all = mi_text("%s%s%s", all, *all ? ", " : "", g.s[k]); }
          if (both.n) mi_input_error(NULL, NULL, "In both `groups` and `given`: %s.", all);
          design = mi_text("~%s%s%s", sum_text(&g), g.n && c.n ? " + " : "", c.n ? mi_text("Condition(%s)", sum_text(&c)) : "");
          groups = none;
        }
        formula = dt_formula(design);
      }
    }
  }
  if (GIVEN(groups)) check_type(groups, data, t, is_split);

  // The method's own call: what it has been given, and the arguments in `...`.
  const struct { const char *name; const mi_node *value; } OWN[] = {
    { "dm", dm }, { y, groups }, { "given", own_given ? given : none }, { "data", data }, { "formula", own_given ? none : formula }, { "split", split } };
  size_t   n = 0, n_dots = f.dots ? f.dots->n : 0;
  mi_node *call = mi_node_new(NULL, MI_T_LIST, n_dots + 6);
  for (int k = 0; k < 5; k++) if (OWN[k].value && GIVEN(OWN[k].value)) mi_node_set(NULL, call, n++, OWN[k].name, (mi_node *) OWN[k].value);
  for (size_t k = 0; k < n_dots; k++) mi_node_set(NULL, call, n++, mi_node_attr(f.dots, "names")->v.s[k], f.dots->v.list[k]);
  if (is_split) mi_node_set(NULL, call, n++, "split", (mi_node *) split);
  call->n = n;
  if (n) mi_node_attr(call, "names")->n = n;
#undef GIVEN
  return mi_call(id, call, NULL);
}


const mi_fn_t FNS_DIST_TESTS[] = {
  { "dist_test", run_dist_test, ARGS_DIST_TEST },
  { "permanova", run_permanova, ARGS_PERMANOVA },
  { "anosim",    run_anosim,    ARGS_ANOSIM },
  { "mrpp",      run_mrpp,      ARGS_MRPP },
  { "permdisp",  run_permdisp,  ARGS_PERMDISP },
  { NULL, NULL, NULL }
};

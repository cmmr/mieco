// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// rademu() by name (plans/core_call.md, "Family B10, as built"). Ported from
// mieco's own R code (MIT, the owner's): R/rademu.r. The numbers are rademu.c's.

#include "da_model.h"
#include "call.h"
#include "call_tables.h"
#include "corncob.h"
#include "da_tests.h"
#include "deseq2.h"
#include "dist.h"
#include "assoc.h"
#include "eco.h"
#include "linalg.h"
#include "rademu.h"
#include "stats.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }

static double *all_na (size_t n) {
  double *x = doubles(n);
  for (size_t i = 0; i < n; i++) x[i] = MI_NA_REAL;
  return x;
}

// rademu_tests(): which features (D) of which covariates (K) are tested.
static int *read_tests (const mi_frame_t *f, const mi_da_input_t *in, const mi_da_model_t *m) {

  const mi_node *x = mi_frame_value(f, "score_tests"), *covariate = NULL, *feature = NULL;
  int            D = in->D, K = m->P - 1, *out = ints((size_t) D * (size_t) K);
  const char   **covs = (const char **) m->columns + 1;
  memset(out, 0, (size_t) D * (size_t) K * sizeof(int));
  if (x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] != MI_NA_INT) {
    for (int i = 0; i < D * K; i++) out[i] = x->v.i[0];
    return out;
  }
  int words = x->type == MI_T_STRING && x->n && !mi_any_missing(x);
  if (!words && mi_node_inherits(x, "data.frame") && mi_df_rows(x)) {
    covariate = mi_data_column(x, "covariate");
    feature   = mi_data_column(x, "feature");
  }
  if (!words && !(covariate && feature))
    mi_input_error("score_tests", NULL, "`score_tests` must be TRUE, FALSE, the names of covariates to test, or a data frame with the columns `covariate` and `feature`.");

  // The columns that each name stands for: a column's own, or a term's.
  const char       **name = words ? x->v.s : mi_labels(covariate);
  const mi_terms_t  *t    = &m->lm.d.terms;
  int                n    = (int) (words ? x->n : covariate->n), *hit = ints((size_t) n * (size_t) K);
  mi_names_t         bad  = { NULL, 0, 0 }, terms = bad;
  for (int i = 0; i < n; i++) {
    const char *nm = name[i] ? name[i] : "NA";
    int         own = 0, any = 0;
    for (int k = 0; k < K; k++) own |= hit[i * K + k] = strcmp(covs[k], nm) == 0;
    for (int k = 0; k < K; k++) {
      if (!own) hit[i * K + k] = strcmp(mi_label_column(t->terms[m->lm.d.x.assign[k + 1] - 1].label), mi_label_column(nm)) == 0;
      any |= hit[i * K + k];
    }
    if (!any) mi_names_add(&bad, nm);
  }
  if (bad.n) {
    for (int k = 0; k < K; k++) mi_names_add(&terms, mi_label_column(t->terms[m->lm.d.x.assign[k + 1] - 1].label));
    mi_input_error("score_tests", NULL, "`score_tests` must name covariates of the model (%s) or its terms (%s), not %s.", mi_name_list(covs, K),
                   mi_name_list(terms.s, terms.n), mi_name_list(bad.s, bad.n));
  }
  int *at = NULL;
  if (!words) {
    const char **of = mi_labels(feature);
    if (mi_match_names(of, n, in->features, D, &at)) {
      for (int i = 0; i < n; i++) if (at[i] < 0) mi_names_add(&bad, of[i] ? of[i] : "NA");
      mi_input_error("score_tests", NULL, "`score_tests` has features that are not in `counts`: %s.", mi_name_list(bad.s, bad.n));
    }
  }
  for (int i = 0; i < n; i++) for (int k = 0; k < K; k++) if (hit[i * K + k])
    for (int j = words ? 0 : at[i]; j < (words ? D : at[i] + 1); j++) out[k * D + j] = 1;
  return out;
}

// rademu_zero_comparisons(): the comparisons of two groups that both lack the feature.
static int *zero_comparisons (const da_table_t *tab, const mi_da_model_t *m) {
  const int *asg = m->lm.d.x.assign;
  int        n = m->n, P = m->P, D = tab->D, *out = ints((size_t) D * (size_t) P);
  double    *W = doubles((size_t) n * (size_t) (P + 1)), *sums = doubles((size_t) D * (size_t) (P + 1));
  memset(out, 0, (size_t) D * (size_t) P * sizeof(int));
  for (int from = 1, to; from < P; from = to) {
    int plain = 1;
    for (to = from + 1; to < P && asg[to] == asg[from]; to++);
    if (to - from < 2) continue;
    memcpy(W + n, m->X + (size_t) from * (size_t) n, (size_t) (to - from) * (size_t) n * sizeof(double));
    for (int i = 0; i < n && plain; i++) {
      double all = 0;
      for (int k = 1; k <= to - from; k++) { double w = W[(size_t) k * (size_t) n + (size_t) i]; plain &= w == 0 || w == 1; all += w; }
      plain &= !(all > 1);
      W[i] = all == 0;
    }
    if (!plain) continue;
    rademu_group_sums(tab, W, to - from + 1, sums);
    for (int k = from; k < to; k++) for (int j = 0; j < D; j++) out[(k - 1) * D + j] = sums[j] == 0 && sums[(size_t) (k - from + 1) * (size_t) D + (size_t) j] == 0;
  }
  return out;
}

static mi_node *run_rademu (const mi_node *args) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", "formula", "subjects", NULL };
  mi_frame_t    f;
  mi_da_input_t in;
  mi_da_model_t m;
  mi_da_rows_t  r;
  mi_frame_begin(&f, "rademu", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);
  memset(&in, 0, sizeof(in));
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_na_rule(&f, COUNTS, VARS, 0);
  mi_check_arg(&f, "cpus");
  mi_check_arg(&f, "counts");   // (Those of the samples kept.)
  mi_check_arg(&f, "margin");
  mi_check_values(&f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG);
  mi_da_names(&f, &in);
  int    penalize  = mi_flag_arg(&f, "penalize");
  in.alpha         = mi_limits(&f, "alpha",      0, 1, MI_LO_X | MI_HI_X);
  in.conf_level    = mi_limits(&f, "conf_level", 0, 1, MI_LO_X | MI_HI_X);
  double max_iters = mi_limits(&f, "max_iters",  1, 10000, MI_WHOLE), tol = mi_limits(&f, "tol", 1e-8, 1, 0), max_abs = mi_limits(&f, "max_abs_coef", 10, 1000, 0),
         param     = mi_limits(&f, "constraint_param", 0.001, 1000, 0), ctl[5] = { param, tol, max_abs, max_iters, penalize };
  in.p_adjust      = mi_pairwise_method(&f, 1, 1);

  int          D = in.D, n = in.n, J = 0, k_none = 0, *feats = ints((size_t) D);
  da_table_t   tab;
  double      *depth = doubles((size_t) n), *total = doubles((size_t) D);
  const char **none  = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&f.counts, f.margin), NORM_NONE, 0, f.cpus, &tab);
  free_all();
  deseq2_sample_totals(&tab, depth);
  for (int i = 0; i < n; i++) if (depth[i] == 0) none[k_none++] = in.samples ? in.samples->v.s[i] : mi_text("%d", i + 1);
  if (k_none) mi_input_error("counts", NULL, "Every sample needs counts: %s %s none.", mi_name_list(none, k_none), k_none == 1 ? "has" : "have");
  for (int j = 0; j < D; j++) {
    total[j] = 0;
    for (int a = tab.fpos[j]; a < tab.fpos[j + 1]; a++) total[j] += tab.fval[a];
    if (total[j] > 0) feats[J++] = j + 1;
  }
  if (J < 2) mi_input_error("counts", NULL, "rademu() compares each feature with the others: `counts` needs at least two features with counts.");


  //--------------------------------------------------------
  // The design, its distinct rows, and the subjects.
  //--------------------------------------------------------
  mi_da_formula(&f, 1, &m);
  if (m.lm.rnd.found)
    mi_input_error("formula", NULL, "rademu() fits fixed effects only: `formula` must not have `(1 | ...)`. For repeated measures, name the subjects in `subjects`.");
  mi_da_model(&f, &in, "rademu", 0, &m);
  int p = m.P, K = p - 1, G = 0, *grp = ints((size_t) n), moved = 0;
  if (mi_da_rank(m.X, n, p) < p)
    mi_input_error("formula", NULL, "The design of `formula` is rank deficient: some of its columns are combinations of others. Remove the redundant terms.");
  if (m.intercept != 0) mi_input_error("formula", NULL, "`formula` must keep its intercept: remove `0` or `- 1`.");
  if (p < 2) mi_input_error("formula", NULL, "`formula` must have at least one term besides the intercept.");
  if (p > 64) mi_input_error("formula", NULL, "rademu() fits designs of at most 64 columns; this one has %d.", p);

  // A covariate far from 0 (a year) would need intercepts beyond `max_abs_coef`:
  // such columns are centred, and the intercept is put back below.
  double *shift = doubles((size_t) p), *Xg = doubles((size_t) p * (size_t) n);
  mi_col_sums(m.X, (size_t) n, (size_t) p, 1, 0, shift);
  shift[0] = 0;
  for (int j = 0; j < p; j++) {
    if (fabs(shift[j]) <= 100 * mi_sd(m.X + (size_t) j * (size_t) n, (size_t) n, 0)) shift[j] = 0;
    moved |= shift[j] != 0;
  }
  for (int i = 0; i < n; i++) {
    double *row = Xg + (size_t) G * (size_t) p;
    int     g   = 0;
    for (int j = 0; j < p; j++) row[j] = m.X[(size_t) j * (size_t) n + (size_t) i] - shift[j];
    for (; g < G; g++) {
      int same = 1;
      for (int j = 0; j < p && same; j++) same = Xg[(size_t) g * (size_t) p + (size_t) j] == row[j];
      if (same) break;
    }
    G     += g == G;
    grp[i] = g;
  }
  int     *clust = NULL;
  mi_node *subjects = NULL;
  if (mi_frame_value(&f, "subjects")->type != MI_T_NULL) {
    const char **who = mi_labels(mi_sample_values(&f, "subjects", in.samples ? in.samples->v.s : NULL, n, "`counts`"));
    int          k   = 0;
    clust = ints((size_t) n);
    for (int i = 0; i < n; i++) {   // (A factor's level NA is one of them.)
      int a = 0;
      while (a < i && !(who[a] && who[i] ? strcmp(who[a], who[i]) == 0 : who[a] == who[i])) a++;
      clust[i] = a < i ? clust[a] : k++;
    }
    if (k < 2) mi_input_error("subjects", NULL, "`subjects` must have at least two different values.");
    subjects = mi_strings(who, n);
    if (in.samples) mi_set(subjects, "names", mi_strings(in.samples->v.s, n));
  }


  //--------------------------------------------------------
  // The fit and the score tests.
  //--------------------------------------------------------
  const char *const *covs = m.columns + 1;
  const mi_node     *given = mi_frame_value(&f, "score_tests");
  const int         *asked = read_tests(&f, &in, &m);
  int                score = !(given->type == MI_T_LOGICAL && given->n == 1 && given->v.i[0] == 0), T = 0;
  for (int k = 0; k < K; k++) for (int j = 0; j < J; j++) T += asked[k * D + feats[j] - 1];
  int *tests = ints(2 * (size_t) T);
  for (int k = 0, t = 0; k < K; k++) for (int j = 0; j < J; j++) if (asked[k * D + feats[j] - 1]) { tests[t] = k + 1; tests[T + t++] = j; }
  rademu_fit_t fit;
  size_t       N = (size_t) D * (size_t) K;
  memset(&fit, 0, sizeof(fit));
  fit.B              = doubles((size_t) p * (size_t) J);
  fit.z              = doubles((size_t) n);
  fit.se             = doubles((size_t) J * (size_t) K);
  fit.stat           = doubles((size_t) T);
  fit.null_converged = ints((size_t) T);
  fit.null_iters     = ints((size_t) T);
  fit.algorithm      = ints((size_t) T);
  rademu_fit(&tab, J, feats, p, G, Xg, grp, clust, ctl, T, tests, f.cpus, &fit);

  if (!fit.converged) mi_warning("The estimates did not converge in %d iterations: raise `max_iters`.", (int) max_iters);
  const char **names = (const char **) mi_alloc((size_t) (J + T) + 1, sizeof(char *));
  int          open  = 0, lost = 0;
  double       most  = 0;
  for (int j = 0; j < J; j++) {
    int bad = 0;
    for (int k = 0; k < K; k++) bad |= !mi_isfinite(fit.se[(size_t) k * (size_t) J + (size_t) j]);
    if (bad) names[open++] = in.features[feats[j] - 1];
    for (int i = 0; i < p; i++) if (fabs(fit.B[(size_t) j * (size_t) p + (size_t) i]) > most) most = fabs(fit.B[(size_t) j * (size_t) p + (size_t) i]);
  }
  if (open)
    mi_warning("No finite estimate for %s, and so no standard error or test. Without the penalty, that is so for any feature absent from a group.", mi_name_list(names, open));
  else if (most >= 0.9 * max_abs) mi_warning("Some coefficients are within 10%% of `max_abs_coef`, the largest allowed: raise it.");
  for (int t = 0; t < T; t++) if (!fit.null_converged[t])
    names[lost++] = mi_text(p > 2 ? "%s (%s)" : "%s", in.features[feats[tests[T + t]] - 1], covs[tests[t] - 1]);
  if (lost) {   // rademu_lost_text()
    int one = lost == 1;
    mi_warning("%d of the %d score tests %s approximate, as the fit of the model without the difference tested did not settle. Don't rely on %s where close to "
               "`alpha` (%s): %s. In R, the attribute `converged` of the result marks them all.", lost, T, one ? "is" : "are", one ? "its p-value" : "their p-values",
               mi_as_character(in.alpha), mi_name_list(names, lost));
  }


  //--------------------------------------------------------
  // Matrices, a row per feature and a column per covariate.
  //--------------------------------------------------------
  double *est = all_na(N), *se = all_na(N), *stat = all_na(N), *pval = doubles(N), *padj = doubles(N), *lo = doubles(N), *hi = doubles(N);
  int    *zero = zero_comparisons(&tab, &m), *conv = ints(N);
  for (int k = 0; k < K; k++) for (int j = 0; j < J; j++) {
    size_t at = (size_t) k * (size_t) D + (size_t) feats[j] - 1;
    double s  = fit.se[(size_t) k * (size_t) J + (size_t) j];
    est[at] = fit.B[(size_t) j * (size_t) p + (size_t) k + 1];
    if (mi_isfinite(s)) se[at] = s;
  }
  for (size_t i = 0; i < N; i++) conv[i] = MI_NA_INT;
  for (int t = 0; t < T; t++) {
    size_t at = (size_t) (tests[t] - 1) * (size_t) D + (size_t) feats[tests[T + t]] - 1;
    if (mi_isfinite(fit.stat[t])) stat[at] = fit.stat[t];
    conv[at] = fit.null_converged[t];
  }
  double q = mi_qnorm((1 + in.conf_level) / 2, 0, 1, 1, 0);
  for (size_t i = 0; i < N; i++) {
    int no = mi_isnan(se[i]);
    if (!score && !no) { double z = est[i] / se[i]; stat[i] = z * z; }
    pval[i] = mi_isnan(stat[i]) ? stat[i] : mi_pchisq(stat[i], 1, 0, 0);
    if (zero[i] && pval[i] <= 0.01) pval[i] = MI_NA_REAL;
    lo[i] = no ? MI_NA_REAL : est[i] - q * se[i];
    hi[i] = no ? MI_NA_REAL : est[i] + q * se[i];
  }
  mi_adjust_runs(pval, K, D, D, 1, in.p_adjust, padj);

  static const char *const NAMES[] = { "estimate", "se", "ci_lower", "ci_upper", "statistic", "p_value", "p_adjusted" };
  const double *const from[] = { est, se, lo, hi, stat, pval, padj };
  mi_da_rows(&r, &in, covs, K);
  for (int c = 0; c < 7; c++) mi_da_add_as(&r, NAMES[c], from[c]);
  mi_node *out = r.df, *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, N), *both = mi_node_new(mi_result_pool(), MI_T_LOGICAL, N),
          *done = mi_node_new(mi_result_pool(), MI_T_LOGICAL, N), *dn;
  for (int j = 0, i = 0; j < D; j++) for (int k = 0; k < K; k++, i++) {
    size_t at = (size_t) k * (size_t) D + (size_t) j;
    reject->v.i[i] = !mi_isnan(padj[at]) && padj[at] <= in.alpha;
    both->v.i[i]   = zero[at];
  }
  mi_df_add(out, "reject", reject);
  mi_df_add(out, "zero_comparison", both);

  double *coef = all_na((size_t) p * (size_t) D), *lc = doubles((size_t) D), *mean = doubles((size_t) D);
  for (int j = 0; j < J; j++) memcpy(coef + (size_t) p * (size_t) (feats[j] - 1), fit.B + (size_t) p * (size_t) j, (size_t) p * sizeof(double));
  if (moved) {
    double *b0 = doubles((size_t) J), g0;
    la_matmul(shift, 1, p, fit.B, J, b0);
    for (int j = 0; j < J; j++) b0[j] = fit.B[(size_t) p * (size_t) j] - b0[j];
    g0 = rademu_center(b0, J, param);
    for (int j = 0; j < J; j++) coef[(size_t) p * (size_t) (feats[j] - 1)] = b0[j] - g0;
    for (int i = 0; i < n; i++) fit.z[i] += g0;
  }
  corncob_summary(&tab, depth, lc, mean);
  for (int j = 0; j < D; j++) mean[j] = mean[j] > 0 ? log10(mean[j]) : NAN;

  const int dim[] = { D, K };
  mi_node  *features = mi_strings(in.features, D);
  for (size_t i = 0; i < N; i++) done->v.i[i] = conv[i];
  dn = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
  dn->v.list[0] = features;
  dn->v.list[1] = mi_strings(covs, K);
  mi_set(done, "dim", mi_ints(dim, 2));
  mi_set(done, "dimnames", dn);

#define SET(name, value) mi_set(out, name, value)
  mi_da_set_model(&f, out, &m);
  SET("test",             mi_string(score ? "score" : "wald"));
  SET("penalize",         mi_kept(&f, "penalize"));
  SET("constraint_param", mi_kept_number(&f, "constraint_param"));
  SET("conf_level",       mi_kept_number(&f, "conf_level"));
  SET("subjects",         subjects);
  SET("alpha",            mi_kept_number(&f, "alpha"));
  SET("p_adjust",         mi_string(in.p_adjust));
  SET("log_base",         mi_dbl(2.71828182845904523536));
  SET("coef",             mi_named_matrix(coef, p, D, mi_strings(m.columns, p), features));
  SET("sample_effects",   mi_da_by_sample(fit.z, &in));
  SET("fit_converged",    mi_flag(fit.converged));
  SET("converged",        done);
  SET("mean",             mi_da_by_feature(mean, &in));
  SET("n_samples",        mi_int(n));
#undef SET
  mi_da_end(&f, out, f.fn, NULL);
  return out;
}

static const mi_arg_t ARGS_RADEMU[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_NULL("subjects"),
  MI_ARG_LGL("penalize", 1), MI_ARG_LGL("score_tests", 1), MI_ARG_DBL("constraint_param", 0.1), MI_ARG_INT("margin", 1), MI_ARG_DBL("alpha", 0.05),
  MI_ARG_STR("p_adjust", "BH"), MI_ARG_DBL("conf_level", 0.95), MI_ARG_INT("max_iters", 1000), MI_ARG_DBL("tol", 1e-4), MI_ARG_DBL("max_abs_coef", 250),
  MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_RADEMU[] = {
  { "rademu", run_rademu, ARGS_RADEMU },
  { NULL, NULL, NULL }
};

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// maaslin2() and maaslin3() by name (plans/core_call.md, "Family B6, as
// built"). Ported from mieco's own R code around its ports of MaAsLin (MIT, the
// owner's): R/maaslin2.r and R/maaslin3.r, whose functions are named at each
// part. The numbers are maaslin2.c's and maaslin3.c's, whose notices are there.

#include "da_model.h"
#include "call.h"
#include "call_tables.h"
#include "da_tests.h"
#include "dist.h"
#include "maaslin2.h"
#include "maaslin3.h"
#include "stats.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }

// The design, with an optional random intercept, and the covariates tested.
typedef struct { mi_da_model_t m; int K, *codes, J; const char **covs; } model_t;

static void read_model (mi_frame_t *f, const mi_da_input_t *in, int standardize, const char *msg, model_t *d) {
  mi_da_formula(f, 1, &d->m);
  d->m.lm.standardize = standardize;
  mi_da_model(f, in, mi_text("%s()", f->fn), 1, &d->m);
  d->K    = d->J = 0;
  d->covs = (const char **) mi_alloc((size_t) d->m.P + 1, sizeof(char *));
  for (int j = 0; j < d->m.P; j++) if (j != d->m.intercept) d->covs[d->K++] = d->m.columns[j];
  if (!d->K) mi_input_error("formula", NULL, "`formula` must have at least one term besides the intercept.");
  d->codes = mi_da_random(&d->m, msg);
  for (int i = 0; d->codes && i < in->n; i++) if (d->codes[i] > d->J) d->J = d->codes[i];
}

// The columns of x (D x P) but the intercept's, moved to the front.
static void drop_intercept (double *x, int D, const mi_da_model_t *m) {
  if (m->intercept < 0) return;
  memmove(x + (size_t) m->intercept * (size_t) D, x + (size_t) (m->intercept + 1) * (size_t) D, (size_t) (m->P - m->intercept - 1) * (size_t) D * sizeof(double));
}

// p.adjust() of all p-values that aren't missing, together.
static double *adjust_all (const double *p, size_t n, const char *method) {
  double *q = doubles(n);
  mi_adjust_runs(p, 1, 1, (int) n, 1, method, q);
  return q;
}

// Text, D x K by covariate, as a column.
static mi_node *text_column (const char *const *x, int D, int K) {
  mi_node *v = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) D * (size_t) K);
  for (int j = 0, i = 0; j < D; j++) for (int k = 0; k < K; k++) v->v.s[i++] = x[(size_t) k * (size_t) D + (size_t) j];
  return v;
}
static mi_node *flag_column (const char *x, int D, int K) {
  mi_node *v = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) D * (size_t) K);
  for (int j = 0, i = 0; j < D; j++) for (int k = 0; k < K; k++) v->v.i[i++] = x[(size_t) k * (size_t) D + (size_t) j];
  return v;
}
static mi_node *count_column (const int *x, int D, int K) {
  mi_node *v = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) D * (size_t) K);
  for (int j = 0, i = 0; j < D; j++) for (int k = 0; k < K; k++) v->v.i[i++] = x[j];
  return v;
}

#define SET(name, value) mi_set(out, name, value)


//======================================================
// maaslin2()
//======================================================
typedef struct {
  const da_table_t *tab;
  double     min_ab, min_smp, min_var;
  int        norm, transform, cpus;
  const model_t *d;
  double    *coef, *se, *df, *var, *mean, *rsd, *theta;
  int       *status, *nonzero, *above;
} m2_t;

static void m2_run (void *arg) {
  m2_t *a = (m2_t *) arg;
  maaslin2_fit(a->tab, a->min_ab, a->min_smp, a->min_var, a->norm, a->transform, a->d->m.X, a->d->m.P, a->d->codes, a->cpus,
               a->coef, a->se, a->df, a->status, a->nonzero, a->above, a->var, a->mean, a->rsd, a->theta);
}

static mi_node *run_maaslin2 (const mi_node *args) {

  static const char *const NORMS = "percent clr css tmm none", *const TRANSFORMS = "log logit ast none";
  static const int         N_CODE[] = { 1, 2, 3, 4, 0 }, T_CODE[] = { 1, 2, 3, 0 };
  enum { PERCENT, CLR, CSS, TMM, NONE };
  enum { LOG, LOGIT, AST, PLAIN };
  mi_frame_t    f;
  mi_da_input_t in;
  model_t       d;
  mi_da_rows_t  r;
  mi_frame_begin(&f, "maaslin2", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);
  mi_zeros_arg(&f);
  int norm = mi_da_word(&f, "norm", NORMS, NULL);
  mi_frame_norm(&f, NORM_NONE);
  mi_da_input(&f, &in);
  int            how = mi_da_word(&f, "transform", TRANSFORMS, NULL);
  const mi_node *am  = mi_frame_value(&f, "analysis_method");
  static const char *const COUNTS[] = { "cplm", "negbin", "zinb" };
  for (int k = 0; k < 3; k++) if (am->type == MI_T_STRING && am->n == 1 && am->v.s[0] && strlen(am->v.s[0]) == strlen(COUNTS[k]) && mi_starts(am->v.s[0], COUNTS[k]))
    mi_input_error("analysis_method", NULL, "`analysis_method = '%s'`: of MaAsLin 2's models, mieco has the linear model ('lm') only. Its count models inflated the "
                   "false discovery rate in its own benchmark (Mallick et al. 2021).", am->v.s[0]);
  mi_da_word(&f, "analysis_method", "lm", NULL);
  const char *transform = mi_word(TRANSFORMS, how);
  if ((how == LOGIT || how == AST) && norm != PERCENT && norm != NONE)
    mi_input_error("transform", NULL, "`transform = '%s'` can only be used with `norm = 'percent'` or `'none'`, as in MaAsLin 2.", transform);
  if (norm == CLR && how == LOG)
    mi_input_error("transform", NULL, "`transform = 'log'` needs positive values, and clr values are logs already (with negative values): use `transform = 'none'`.");
  size_t        n_vals;
  const double *vals = mi_table_values(&f.counts, &n_vals);
  double        lo = 0, hi = 0;
  for (size_t k = 0; k < n_vals; k++) { if (vals[k] < lo) lo = vals[k]; if (vals[k] > hi) hi = vals[k]; }
  if (lo < 0 && (norm != NONE || how == LOG || how == LOGIT))
    mi_input_error("counts", NULL, "`counts` must not contain negative values%s.", norm == NONE ? " (except with norm = 'none' and transform = 'none' or 'ast')" : "");
  if (norm == NONE && how == LOGIT && hi > 1)
    mi_input_error("transform", NULL, "`transform = 'logit'` needs proportions, values between 0 and 1: use `norm = 'percent'`.");
  if (norm == NONE && how == AST && (hi > 1 || lo < -1))
    mi_input_error("transform", NULL, "AST transform is only valid for values between -1 and 1. Please select an appropriate normalization option or normalize your data "
                   "prior to running.");
  m2_t a;
  double prevalence;
  memset(&a, 0, sizeof(a));
  MI_DA_NUMBER(&f, "min_abundance",  a.min_ab,  mi_isfinite(a.min_ab),  "`min_abundance` must be a single finite number.");
  MI_DA_NUMBER(&f, "min_variance",   a.min_var, mi_isfinite(a.min_var), "`min_variance` must be a single finite number.");
  MI_DA_NUMBER(&f, "min_prevalence", prevalence, prevalence >= 0 && prevalence <= 1, "`min_prevalence` must be a single number between 0 and 1.");
  int standardize = mi_flag_arg(&f, "standardize");
  read_model(&f, &in, standardize, "With a random intercept, the design must be of full rank: no column may be a combination of others.", &d);

  // The fits, whose errors of a sample are said here (m2_sample_error()).
  int        D = in.D, n = in.n, P = d.m.P, K = d.K;
  size_t     N = (size_t) D * (size_t) P, M = (size_t) D * (size_t) K;
  da_table_t tab;
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&f.counts, f.margin), NORM_NONE, 0, f.cpus, &tab);
  free_all();
  a.tab     = &tab;
  a.min_smp = n * prevalence;
  a.norm    = N_CODE[norm];
  a.transform = T_CODE[how];
  a.cpus    = f.cpus;
  a.d       = &d;
  a.coef    = doubles(N);
  a.se      = doubles(N);
  a.df      = doubles(N);
  a.var     = doubles((size_t) D);
  a.mean    = doubles((size_t) D);
  a.rsd     = doubles((size_t) D);
  a.theta   = doubles((size_t) D);
  a.status  = ints((size_t) D);
  a.nonzero = ints((size_t) D);
  a.above   = ints((size_t) D);
  mi_outcome_t o;
  int          status = mi_try(m2_run, &a, &o);
  if (status != MI_OK) {
    const char *m = strstr(o.error.text, "m2_sample ");
    if (!m) { if (status == MI_ERROR) mi_error("%s", o.error.text); mi_raise(&o.error); }  // # nocov
    int         s    = atoi(m + 12);
    const char *name = in.samples ? mi_text("'%s'", in.samples->v.s[s - 1]) : mi_text("%d", s);
    if (m[10] == '1')
      mi_input_error("min_prevalence", NULL, "Sample %s has no counts in the features kept by the filters; MaAsLin 2's %s normalization needs some. Remove it, or lower "
                     "`min_abundance`, `min_prevalence` or `min_variance`.", name, norm == CSS ? "CSS" : "TMM");
    mi_input_error("norm", NULL, "Sample %s's values are too small for CSS normalization (its factor is not positive). Scale them up, or choose another `norm`.", name);
  }
  int kept = 0;
  for (int j = 0; j < D; j++) kept += a.status[j] != 1 && a.status[j] != 2;
  if (!kept)
    mi_input_error("min_prevalence", NULL, "No feature passes the filters (min_abundance = %s, min_prevalence = %s, min_variance = %s): lower them.",
                   mi_as_character(a.min_ab), mi_as_character(prevalence), mi_as_character(a.min_var));

  static const char *const FLAGS[] = { NULL, "Filtered: min_prevalence", "Filtered: min_variance", "All values are the same", "The mixed model did not converge", NULL };
  const char **flag = (const char **) mi_alloc(M + 1, sizeof(char *));
  char        *reject = (char *) mi_alloc(M + 1, 1);
  double      *p = doubles(M), *random = doubles((size_t) D), *share = doubles((size_t) D);
  drop_intercept(a.coef, D, &d.m);
  drop_intercept(a.se,   D, &d.m);
  drop_intercept(a.df,   D, &d.m);
  for (int k = 0; k < K; k++) for (int j = 0; j < D; j++) {
    size_t i = (size_t) k * (size_t) D + (size_t) j;
    p[i]    = 2 * mi_pt(-fabs(a.coef[i] / a.se[i]), a.df[i], 1, 0);
    flag[i] = FLAGS[a.status[j]] ? FLAGS[a.status[j]] : mi_isnan(a.coef[i]) ? "Aliased: a combination of other design columns" : NULL;
  }
  double *q = adjust_all(p, M, in.p_adjust);
  for (size_t i = 0; i < M; i++) reject[i] = q[i] <= in.alpha;
  for (int j = 0; j < D; j++) { random[j] = a.theta[j] * a.rsd[j]; share[j] = (double) a.nonzero[j] / n; a.above[j] = n; }

  mi_da_rows(&r, &in, d.covs, K);
  mi_node *out = r.df;
  mi_da_add(&r, "coef", a.coef);
  mi_da_add(&r, "se",   a.se);
  mi_da_add(&r, "dof",  a.df);
  mi_df_add(out, "n",         count_column(a.above, D, K));
  mi_df_add(out, "n_nonzero", count_column(a.nonzero, D, K));
  mi_da_add(&r, "p_value",    p);
  mi_da_add(&r, "p_adjusted", q);
  mi_df_add(out, "reject",    flag_column(reject, D, K));
  mi_df_add(out, "flag",      text_column(flag, D, K));
  mi_df_built(out);

  static const char *const FILTERS[] = { "min_abundance", "min_prevalence", "min_variance" };
  const double filters[] = { a.min_ab, prevalence, a.min_var };
  mi_da_set_model(&f, out, &d.m);
  SET("random",          d.codes ? mi_string(d.m.lm.rnd.group) : NULL);
  SET("norm",            mi_string(mi_word(NORMS, norm)));
  SET("transform",       mi_string(transform));
  SET("analysis_method", mi_string("lm"));
  SET("alpha",           mi_dbl(in.alpha));
  SET("p_adjust",        mi_string(in.p_adjust));
  SET("filters",         mi_named_dbls(filters, 3, FILTERS));
  SET("log_base",        mi_dbl(how == LOG ? 2 : how == LOGIT || (norm == CLR && how == PLAIN) ? 2.71828182845904523536 : MI_NA_REAL));
  SET("mean",            mi_da_by_feature(mi_da_nan(a.mean, D), &in));
  SET("prevalence",      mi_da_by_feature(share, &in));
  SET("resid_sd",        mi_da_by_feature(mi_da_nan(a.rsd, D), &in));
  SET("random_sd",       d.codes ? mi_da_by_feature(mi_da_nan(random, D), &in) : NULL);
  SET("n_samples",       mi_int(n));
  mi_da_end(&f, out, f.fn, mi_word(NORMS, norm));
  return out;
}


//======================================================
// maaslin3() (maaslin3_fit())
//======================================================

// M3_TEXT, maaslin3's error texts, in the order of the kernel's status from 1.
enum { E_NONE, E_SAME, E_BASELINE, E_ONE_GROUP, E_MANY_GROUPS, E_FAILED, E_NO_CONV, E_ONE_LEVEL, E_NO_VARIANCE, E_SEPARATED,
       E_SAME_PREVALENCE, E_GLM_CONV, E_GLM_01, E_NA_P, E_MEDIAN, E_RARE, E_COMMON, E_INDUCED, E_SMALL };
static const char *const M3_TEXT[] = {
  NULL,
  "All linear values are the same",
  "No data points have the baseline factor level",
  "grouping factors must have > 1 sampled level",
  "number of levels of each grouping factor must be < number of observations",
  "The model could not be fitted",
  "The mixed model did not converge",
  "contrasts can be applied only to factors with 2 or more levels",
  "Too few samples to tell the random intercept from the other terms and the residuals",
  "The covariates separate presence from absence, so the mixed model has no finite estimate: consider setting small_random_effects=TRUE",
  "All logistic values are the same",
  "glm.fit: algorithm did not converge",
  "glm.fit: fitted probabilities numerically 0 or 1 occurred",
  "Fitting error (NA p-value returned from fitting procedure)",
  "P-value became NA in median comparison, try rerunning without the median comparison",
  "A large coefficient (>15 in absolute value) or small p-value (< 10^-10) was obtained from a feature present in <5% of samples. Check this is intended.",
  "A large coefficient (>15 in absolute value) or small p-value (< 10^-10) was obtained from a feature present in >95% of samples. Check this is intended.",
  "Prevalence association possibly induced by stronger abundance association",
  "<4 average observations per random effect group often inflates coefficients and deflates p-values: consider setting small_random_effects=TRUE and see tutorial" };

// One model's fits (m3_table()): the first four, `q`, `null` and xsd are D x K.
typedef struct {
  double *coef, *se, *df, *p, *q, *null, *xsd, *n_obs, *mean, *rsd, *theta;
  int    *error;
} fits_t;

typedef struct { const da_table_t *tab; int norm, logs, cpus; const mi_da_model_t *m; int K; } m3_t;

static void m3_fit (const m3_t *a, const double *X, int P, int model, const int *codes, const int *base, int n_base, double aug, fits_t *t) {
  size_t D = (size_t) a->tab->D, N = D * (size_t) P;
  int   *status = ints(D), *warn = ints(D);
  t->coef  = doubles(N); t->se = doubles(N); t->df = doubles(N); t->xsd = doubles(N);
  t->p     = doubles(N); t->null = doubles(N);
  t->n_obs = doubles(D); t->mean = doubles(D); t->rsd = doubles(D); t->theta = doubles(D);
  t->error = ints(N);
  maaslin3_fit(a->tab, a->norm, a->logs, X, P, model, codes, base, n_base, aug, a->cpus, t->coef, t->se, t->df, t->xsd, status, warn, t->n_obs, t->mean, t->rsd, t->theta);
  double *all[] = { t->coef, t->se, t->df, t->xsd };
  mi_da_model_t whole = *a->m;
  whole.P = P;
  for (int k = 0; k < 4; k++) drop_intercept(all[k], (int) D, &whole);
  for (int k = 0; k < a->K; k++) for (size_t j = 0; j < D; j++) {
    size_t i = (size_t) k * D + j;
    int    s = status[j];
    t->p[i]     = 2 * mi_pt(-fabs(t->coef[i] / t->se[i]), t->df[i], 1, 0);
    t->null[i]  = 0;
    t->error[i] = warn[j] & 2 ? E_GLM_01 : warn[j] == 1 ? E_GLM_CONV : s == E_SAME && model ? E_SAME_PREVALENCE : s;
    if (!t->error[i] && mi_isnan(t->p[i])) t->error[i] = E_NA_P;
    // (A failed fit has no estimates.)
    if (s) t->coef[i] = t->se[i] = t->df[i] = t->p[i] = NAN;
  }
}

// m3_adjust(): the p-values of two models together, those with an error left out.
static double *m3_adjust (const fits_t *a, const fits_t *b, size_t M, const char *method) {
  double *p = doubles(2 * M);
  for (size_t i = 0; i < M; i++) { p[i] = a->error[i] ? NAN : a->p[i]; p[M + i] = b->error[i] ? NAN : b->p[i]; }
  return adjust_all(p, 2 * M, method);
}

// m3_median(): each covariate's coefficients against their median over the
// features whose p-value is below 0.95, allowing for the median's own variance
// and its covariance with each.
static void m3_median (fits_t *t, int D, int K, double threshold, int subtract, int n_draws, int seed, int model, int cpus) {
  double *b = doubles((size_t) D), *s = doubles((size_t) D), *cov = doubles((size_t) D), *x = doubles((size_t) D), *work = doubles((size_t) D), *medians = doubles((size_t) n_draws);
  int    *ok = ints((size_t) D), *use = ints((size_t) D);
  for (int k = 0; k < K; k++) {
    size_t o = (size_t) k * (size_t) D;
    int    m = 0, u = 0;
    for (int j = 0; j < D; j++) {
      t->null[o + (size_t) j] = NAN;
      if (t->error[o + (size_t) j]) continue;
      ok[m]  = j;
      b[m]   = t->coef[o + (size_t) j];
      s[m]   = t->se[o + (size_t) j];
      use[m] = t->p[o + (size_t) j] < 0.95;
      if (use[m]) x[u++] = b[m];
      m++;
    }
    if (!m) continue;
    double med = u ? mi_median(x, u, 0, work) : NAN, sd = NAN;
    if (!mi_isnan(med)) {
      sd = sqrt(0.25 * 2 * 3.14159265358979323846 * mi_var(x, (size_t) u, 0) / u);
      maaslin3_median(m, b, s, use, n_draws, seed, model * 65536 + k + 1, NULL, med, cpus, cov, medians);
    }
    for (int e = 0; e < m; e++) {
      size_t i  = o + (size_t) ok[e];
      double pn = NAN, was = t->p[i], xsd = t->xsd[i], ss = s[e] * s[e];
      if (!mi_isnan(med)) {
        double offset = fabs(med - b[e]) * sqrt(ss / (ss + sd * sd - 2 * cov[e])) + b[e];
        pn = 2 * mi_pt(-fabs((b[e] - offset) / s[e]), t->df[i], 1, 0);
        if (fabs(b[e] - med) < (mi_isnan(xsd) ? threshold : threshold / xsd)) pn = 1;
        if (mi_isnan(b[e])) pn = NAN;
        if (subtract) t->coef[i] = b[e] - med;
      }
      if (mi_isnan(pn) && !mi_isnan(was)) t->error[i] = E_MEDIAN;
      t->p[i]    = pn;
      t->null[i] = med;
    }
  }
}

// (A coefficient that is 0 but for rounding, with as many samples of each group
// having the feature, has no sign.)
static int sign_of (const fits_t *t, size_t i) { return !(fabs(t->coef[i]) > 1e-6 * t->se[i]) ? 0 : t->coef[i] > 0 ? 1 : -1; }

static mi_node *run_maaslin3 (const mi_node *args) {

  enum { PERCENT, RCLR, NONE };
  static const char *const NORMS = "percent rclr none";
  static const int         N_CODE[] = { 1, 2, 0 };
  enum { STANDARDIZE, AUGMENT, MEDIAN_AB, MEDIAN_PR, SUBTRACT, WARN, SMALL, N_FLAGS };
  static const char *const FLAGS[N_FLAGS] = { "standardize", "augment", "median_comparison_abundance", "median_comparison_prevalence", "subtract_median",
                                              "warn_prevalence", "small_random_effects" };
  mi_frame_t    f;
  mi_da_input_t in;
  model_t       d;
  mi_da_rows_t  r;
  double        cut_ab, cut_pr, draws;
  int           flag[N_FLAGS];
  mi_frame_begin(&f, "maaslin3", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_lm_term(&f);
  mi_frame_norm(&f, NORM_NONE);
  mi_da_input(&f, &in);
  mi_check_values(&f, MI_V_NONNEG | MI_V_SUMMED);
  int norm = mi_da_word(&f, "norm", NORMS, NULL), logs = mi_da_word(&f, "transform", "log none", NULL) == 0;
  if (norm == RCLR && logs)
    mi_input_error("transform", NULL, "`transform = 'log'` needs positive values, and rclr values are logs already (with negative values): use `transform = 'none'`.");
  const mi_node *w = mi_frame_value(&f, "warn_prevalence");
  if (w->type == MI_T_LOGICAL && w->n == 1 && w->v.i[0] == 1 && (norm == RCLR || !logs))
    mi_input_error("warn_prevalence", NULL, "`warn_prevalence = TRUE` compares with the abundance model of log2 proportions, so it needs `transform = 'log'` (and not "
                   "`norm = 'rclr'`), as in maaslin3: set `warn_prevalence = FALSE`.");
  for (int k = 0; k < N_FLAGS; k++) flag[k] = mi_flag_arg(&f, FLAGS[k]);
  MI_DA_NUMBER(&f, "median_comparison_abundance_threshold",  cut_ab, cut_ab >= 0, "`median_comparison_abundance_threshold` must be a single non-negative number.");
  MI_DA_NUMBER(&f, "median_comparison_prevalence_threshold", cut_pr, cut_pr >= 0, "`median_comparison_prevalence_threshold` must be a single non-negative number.");
  MI_DA_NUMBER(&f, "n_draws", draws, draws >= 2 && draws <= 1e7 && draws == floor(draws), "`n_draws` must be a whole number from 2 to 10,000,000.");
  mi_check_arg(&f, "seed");
  read_model(&f, &in, flag[STANDARDIZE], NULL, &d);
  if (!d.codes && flag[SMALL])
    mi_input_error("small_random_effects", NULL, "`small_random_effects = TRUE` needs a random intercept, `(1 | id)`, in `formula`.");

  // The prevalence model's design: with small_random_effects, the grouping as a
  // fixed effect, as maaslin3's.
  int           n = in.n, D = in.D, P = d.m.P, K = d.K, more = flag[SMALL] ? d.J - 1 : 0;
  const double *Xp = d.m.X;
  if (more) {
    double *x = doubles((size_t) n * (size_t) (P + more));
    memcpy(x, d.m.X, (size_t) n * (size_t) P * sizeof(double));
    for (int j = 0; j < more; j++) for (int i = 0; i < n; i++) x[(size_t) (P + j) * (size_t) n + (size_t) i] = d.codes[i] == j + 2;
    Xp = x;
  }
  // Each factor's levels (1: the reference), for maaslin3's check that a feature
  // is present in some sample at the reference level.
  mi_names_t names = { NULL, 0, 0 };
  mi_terms_names(&d.m.lm.d.terms, &names);
  int *base = ints((size_t) n * (size_t) names.n), n_base = 0;
  for (int k = 0; k < names.n; k++) {
    const mi_node *x = mi_lm_column(&d.m.lm, names.s[k]);
    if (x && mi_node_inherits(x, "factor")) memcpy(base + (size_t) n_base++ * (size_t) n, x->v.i, (size_t) n * sizeof(int));
  }


  //--------------------------------------------------------
  // The fits.
  //--------------------------------------------------------
  da_table_t tab;
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&f.counts, f.margin), NORM_NONE, 0, f.cpus, &tab);
  free_all();
  size_t M = (size_t) D * (size_t) K;
  m3_t   a = { &tab, N_CODE[norm], logs, f.cpus, &d.m, K };
  fits_t ab, pr, nab;
  m3_fit(&a, d.m.X, P, 0, d.codes, n_base ? base : NULL, n_base, 0, &ab);
  m3_fit(&a, Xp, P + more, 1, more ? NULL : d.codes, NULL, 0, flag[AUGMENT] ? (P + more - 1) / (2.0 * n) : 0, &pr);
  if (flag[WARN]) {   // (The abundance model as percent + log, without a median comparison.)
    a.norm = 1;
    a.logs = 1;
    m3_fit(&a, d.m.X, P, 0, d.codes, n_base ? base : NULL, n_base, 0, &nab);
  }
  if (flag[MEDIAN_AB]) m3_median(&ab, D, K, cut_ab, flag[SUBTRACT], (int) draws, f.seed, 0, f.cpus);
  if (flag[MEDIAN_PR]) m3_median(&pr, D, K, cut_pr, flag[SUBTRACT], (int) draws, f.seed, 1, f.cpus);

  // Prevalence fits that look like misfits: a feature in under 5% (or over 95%)
  // of the samples, and fewer than 50 of them.
  for (size_t i = 0; i < M; i++) {
    double nz = ab.n_obs[i % (size_t) D];
    if (pr.error[i] || !(fabs(pr.coef[i]) > 15 || pr.p[i] < 1e-10)) continue;
    if (nz < 50 && nz / n < 0.05)          pr.error[i] = E_RARE;
    else if (n - nz < 50 && nz / n > 0.95) pr.error[i] = E_COMMON;
  }
  ab.q = m3_adjust(&ab, &pr, M, in.p_adjust);
  pr.q = ab.q + M;

  // Prevalence associations that a stronger abundance association may have
  // induced.
  if (flag[WARN]) {
    double *nq = m3_adjust(&nab, &pr, M, in.p_adjust);
    for (size_t i = 0; i < M; i++)
      if (!pr.error[i] && !nab.error[i] && !mi_isnan(pr.p[i]) && !mi_isnan(nab.p[i]) && nq[i] < in.alpha && sign_of(&pr, i) == sign_of(&nab, i) &&
          fabs(nab.coef[i]) > fabs(pr.coef[i])) pr.error[i] = E_INDUCED;
  }

  // The joint p-value: the smaller of the two, as the minimum of two independent
  // uniforms, or the one without an error.
  double *p = doubles(M);
  for (size_t i = 0; i < M; i++) {
    int bad_ab = ab.error[i] || mi_isnan(ab.p[i]), bad_pr = pr.error[i] || mi_isnan(pr.p[i]);
    p[i] = bad_ab ? (bad_pr ? NAN : pr.p[i]) : bad_pr ? ab.p[i] : mi_pbeta(ab.p[i] < pr.p[i] ? ab.p[i] : pr.p[i], 1, 2, 1, 0);
  }
  double *q = adjust_all(p, M, in.p_adjust);
  char   *rej = (char *) mi_alloc(M + 1, 1), *rej_ab = (char *) mi_alloc(M + 1, 1), *rej_pr = (char *) mi_alloc(M + 1, 1);
  const char **said_ab = (const char **) mi_alloc(M + 1, sizeof(char *)), **said_pr = (const char **) mi_alloc(M + 1, sizeof(char *));
  int     few = d.codes && !flag[SMALL] && (double) n / d.J < 4;
  for (size_t i = 0; i < M; i++) {
    if (few && !pr.error[i]) pr.error[i] = E_SMALL;
    rej_ab[i]  = !ab.error[i] && ab.q[i] <= in.alpha;
    rej_pr[i]  = (!pr.error[i] || pr.error[i] == E_SMALL) && pr.q[i] <= in.alpha;
    rej[i]     = q[i] <= in.alpha || rej_ab[i] || rej_pr[i];
    said_ab[i] = M3_TEXT[ab.error[i]];
    said_pr[i] = M3_TEXT[pr.error[i]];
  }

  int    *nonzero = ints((size_t) D);
  double *share = doubles((size_t) D), *random = doubles((size_t) D);
  for (int j = 0; j < D; j++) { nonzero[j] = (int) ab.n_obs[j]; share[j] = ab.n_obs[j] / n; random[j] = ab.theta[j] * ab.rsd[j]; }
  mi_da_rows(&r, &in, d.covs, K);
  mi_node *out = r.df;
  mi_da_add(&r, "coef_abundance",  ab.coef);
  mi_da_add(&r, "se_abundance",    ab.se);
  mi_da_add(&r, "dof_abundance",   ab.df);
  mi_da_add(&r, "null_abundance",  ab.null);
  mi_da_add(&r, "p_abundance",     ab.p);
  mi_da_add(&r, "q_abundance",     ab.q);
  mi_da_add(&r, "coef_prevalence", pr.coef);
  mi_da_add(&r, "se_prevalence",   pr.se);
  mi_da_add(&r, "null_prevalence", pr.null);
  mi_da_add(&r, "p_prevalence",    pr.p);
  mi_da_add(&r, "q_prevalence",    pr.q);
  mi_df_add(out, "n_nonzero",       count_column(nonzero, D, K));
  mi_df_add(out, "flag_abundance",  text_column(said_ab, D, K));
  mi_df_add(out, "flag_prevalence", text_column(said_pr, D, K));
  mi_da_add(&r, "p_value",    p);
  mi_da_add(&r, "p_adjusted", q);
  mi_df_add(out, "reject",            flag_column(rej, D, K));
  mi_df_add(out, "reject_abundance",  flag_column(rej_ab, D, K));
  mi_df_add(out, "reject_prevalence", flag_column(rej_pr, D, K));
  mi_df_built(out);

  mi_da_set_model(&f, out, &d.m);
  SET("random",     d.codes ? mi_string(d.m.lm.rnd.group) : NULL);
  SET("norm",       mi_string(mi_word(NORMS, norm)));
  SET("transform",  mi_string(logs ? "log" : "none"));
  SET("alpha",      mi_dbl(in.alpha));
  SET("p_adjust",   mi_string(in.p_adjust));
  SET("log_base",   mi_dbl(logs ? 2 : norm == RCLR ? 2.71828182845904523536 : MI_NA_REAL));
  SET("mean",       mi_da_by_feature(mi_da_nan(ab.mean, D), &in));
  SET("prevalence", mi_da_by_feature(share, &in));
  SET("resid_sd",   mi_da_by_feature(mi_da_nan(ab.rsd, D), &in));
  SET("random_sd",  d.codes ? mi_da_by_feature(mi_da_nan(random, D), &in) : NULL);
  SET("n_samples",  mi_int(n));
#undef SET
  mi_da_end(&f, out, f.fn, mi_word(NORMS, norm));
  return out;
}

static const mi_arg_t ARGS_MAASLIN2[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_INT("margin", 1), MI_ARG_NULL("zeros"),
  MI_ARG_STR("norm", "percent"), MI_ARG_STR("transform", "log"), MI_ARG_STR("analysis_method", "lm"), MI_ARG_DBL("min_abundance", 0),
  MI_ARG_DBL("min_prevalence", 0.1), MI_ARG_DBL("min_variance", 0), MI_ARG_LGL("standardize", 1), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"),
  MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_MAASLIN3[] = {
  MI_ARG("counts"), MI_ARG_NULL("formula"), MI_ARG_NULL("data"), MI_ARG_NULL("groups"), MI_ARG_NULL("term"), MI_ARG_INT("margin", 1),
  MI_ARG_STR("norm", "percent"), MI_ARG_STR("transform", "log"), MI_ARG_LGL("standardize", 1), MI_ARG_LGL("augment", 1),
  MI_ARG_LGL("median_comparison_abundance", 1), MI_ARG_LGL("median_comparison_prevalence", 0), MI_ARG_DBL("median_comparison_abundance_threshold", 0),
  MI_ARG_DBL("median_comparison_prevalence_threshold", 0), MI_ARG_LGL("subtract_median", 0), MI_ARG_LGL("warn_prevalence", 1),
  MI_ARG_LGL("small_random_effects", 0), MI_ARG_INT("n_draws", 10000), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"), MI_ARG_INT("seed", 0),
  MI_ARG_NULL("split"), MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_MAASLIN[] = {
  { "maaslin2", run_maaslin2, ARGS_MAASLIN2 },
  { "maaslin3", run_maaslin3, ARGS_MAASLIN3 },
  { NULL, NULL, NULL }
};

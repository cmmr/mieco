// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The fits of one design to every column, and the tables of their tests
// (lm_model.h). Ported from mieco's own R code (MIT, the owner's), operation by
// operation: lm_models(), the checks of its arguments and
// random_effects_table() of R/alpha_tests.r; lm_emm_args(), lm_grid(),
// lm_contrast(), lm_tstats(), lm_zstats() and lm_emm_tables() of R/lm_grid.r.
// The fits are alpha_tests.c's and lmm_slopes.c's; the tests, lm_tests.c's.

#include "lm_model.h"
#include "lm_tests.h"
#include "alpha_tests.h"
#include "lmm_slopes.h"
#include "linalg.h"
#include "stats.h"
#include "dist.h"
#include "call.h"

const char *const MI_LM_BY[]         = { "terms", "margin", "joint", "overall", "onedf", "random", NULL };
const char *const MI_LM_STATISTICS[] = { "f", "lrt", "wald", NULL };
const char *const MI_LM_SIDES[]      = { "two.sided", "less", "greater", NULL };

static double *dbls (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }


//======================================================
// The arguments.
//======================================================
static int one_of (const mi_node *x, const char *const *words) {
  if (x && x->type == MI_T_STRING && x->n == 1 && x->v.s[0])
    for (int k = 0; words[k]; k++) if (strcmp(words[k], x->v.s[0]) == 0) return k;
  return -1;
}

int mi_lm_by (const mi_frame_t *f) {
  int by = one_of(mi_frame_value(f, "by"), MI_LM_BY);
  if (by < 0) mi_input_error("by", NULL, "`by` must be 'terms', 'margin', 'joint', 'overall', 'onedf', or 'random'.");
  return by;
}

int mi_lm_statistic (const mi_frame_t *f) {
  const mi_node *x = mi_frame_value(f, "statistic");
  int k = 0, s = one_of(x, MI_LM_STATISTICS);
  if (x->type == MI_T_STRING && x->n == 3 && !x->n_attr) while (k < 3 && x->v.s[k] && strcmp(x->v.s[k], MI_LM_STATISTICS[k]) == 0) k++;
  if (k == 3) return 0;
  if (s < 0) mi_input_error("statistic", NULL, "`statistic` must be 'f', 'lrt', or 'wald'.");
  return s;
}

static int all_finite (const mi_node *x) {
  const double *v = mi_doubles(x);
  for (size_t k = 0; k < x->n; k++) if (!mi_isfinite(v[k])) return 0;
  return 1;
}

void mi_lm_emm_args (const mi_frame_t *f, mi_lm_opts_t *o) {

  static const char *const AT = "`at` must be a numeric vector of positions, such as `at = c(7, 28)`, or a list naming variables, such as "
                                "`at = list(day = c(7, 28))`.";
  const mi_node *at = mi_frame_value(f, "at"), *trend = mi_frame_value(f, "trend");
  o->at    = NULL;
  o->trend = NULL;
  if (at->type == MI_T_LIST && !mi_node_inherits(at, "data.frame")) {
    const mi_node *names = mi_node_attr(at, "names");
    int ok = at->n && names && names->type == MI_T_STRING;
    for (size_t k = 0; ok && k < names->n; k++) {
      ok = names->v.s[k] && *names->v.s[k];
      for (size_t j = 0; ok && j < k; j++) ok = strcmp(names->v.s[j], names->v.s[k]) != 0;
    }
    if (!ok) mi_input_error("at", NULL, "%s", AT);
    for (size_t k = 0; k < at->n; k++) {
      const mi_node *a = at->v.list[k];
      if (!mi_is_atomic(a) || mi_node_attr(a, "dim") || !a->n || mi_any_missing(a))
        mi_input_error("at", NULL, "`at$%s` must be a vector of values, without NA.", names->v.s[k]);
    }
    o->at = at;
  }
  else if (at->type != MI_T_NULL) {
    if (!mi_is_numeric(at) || mi_node_attr(at, "dim") || !at->n || !all_finite(at)) mi_input_error("at", NULL, "%s", AT);
    o->at = at;
  }

  if (trend->type != MI_T_NULL) {
    if (trend->type != MI_T_STRING || trend->n != 1 || !trend->v.s[0] || !*trend->v.s[0])
      mi_input_error("trend", NULL, "`trend` must be the name of a numeric variable of `formula`, such as `trend = \"day\"`.");
    o->trend = trend->v.s[0];
  }
  if (!mi_one_number(mi_frame_value(f, "mu"), &o->mu) || !mi_isfinite(o->mu)) mi_input_error("mu", NULL, "`mu` must be a single finite number.");
  o->side = one_of(mi_frame_value(f, "alternative"), MI_LM_SIDES);
  if (o->side < 0) mi_input_error("alternative", NULL, "`alternative` must be 'two.sided', 'less', or 'greater'.");
}

void mi_lm_by_mixed (const mi_lm_opts_t *o, int mixed) {
  if (!mixed) {
    if (o->by == MI_BY_RANDOM)
      mi_input_error("by", NULL, "`by = 'random'` tests the random effects of a mixed model, and `formula` has none (such as `(1 | subject)`).");
    return;
  }
  if (o->by == MI_BY_TERMS && o->statistic == MI_LM_WALD)
    mi_input_error("by", NULL, "Wald tests of a mixed model are of terms in the full model (`by = 'margin'` or 'joint', as car::Anova()); its sequential "
                   "(type I) tests are likelihood-ratio tests of nested fits: `statistic = 'lrt'` (as lme4's anova(m0, m1, ...)).");
  if ((o->by == MI_BY_TERMS || o->by == MI_BY_OVERALL) && o->statistic == MI_LM_F)
    mi_input_error("by", NULL, "`by = '%s'` isn't available for mixed models (with a random intercept): use 'margin', 'joint', 'onedf', or 'random', or "
                   "`statistic = 'lrt'`%s for chi-square tests.", MI_LM_BY[o->by], o->by == MI_BY_TERMS ? "" : " or 'wald'");
}

// lm_statistic_check() and lm_mu_check().
void mi_lm_uses_check (const mi_lm_opts_t *o) {
  int means = o->pairwise || o->at || o->trend;
  if (o->statistic == MI_LM_LRT && (o->by == MI_BY_ONEDF || means))
    mi_input_error("statistic", NULL, "`statistic = 'lrt'` tests whole terms, refitting the model without them (`by = 'margin'`, 'terms', 'joint' or "
                   "'overall'); it has no test of single coefficients (`by = 'onedf'`) or of the model's means and their pairs (`pairwise`, `at`, "
                   "`trend`). Use `statistic = 'wald'` for z-tests of those, or 'f' for t-tests.");
  if (o->statistic == MI_LM_WALD && o->by == MI_BY_RANDOM)
    mi_input_error("statistic", NULL, "`by = 'random'` tests the random effects by likelihood ratios, as lmerTest's ranova(); there is no Wald test of "
                   "them. Use `statistic = 'lrt'` (or the default).");
  if ((o->mu != 0 || o->side) && o->by != MI_BY_ONEDF && !means)
    mi_input_error(o->mu != 0 ? "mu" : "alternative", NULL, "`mu` and `alternative` apply to %s-tests: of the coefficients (`by = 'onedf'`), and of the "
                   "model's means and their pairs (`pairwise`, `at`, `trend`). This call has %s only.", o->statistic == MI_LM_WALD ? "z" : "t",
                   o->statistic == MI_LM_F ? "F-tests" : "tests of whole terms");
}


//======================================================
// The random term.
//======================================================
static int rank_of (const double *x, int n, int p) {
  la_qr_t q;
  la_qr_new(&q, x, n, p, 1e-7);
  return q.rank;
}

void mi_lm_random (const mi_lm_t *lm, const mi_lm_opts_t *o, mi_lm_random_t *r) {

  memset(r, 0, sizeof(*r));
  if (!lm->rnd.found) return;
  r->mixed = 1;
  const char    *v = lm->rnd.group, *term = mi_lm_random_text(lm);
  const mi_node *x = mi_lm_column(lm, v);
  size_t         n = (size_t) lm->n;
  int            P = lm->d.x.p;
  if (!x) mi_input_error("formula", NULL, "Not found in `data`: %s", mi_name_list(&v, 1));
  int J = r->J = mi_lm_codes(x, v, &r->code);
  if (J < 2) mi_input_error("formula", NULL, "The random intercept's `%s` must have at least two values.", v);
  if (J >= lm->n)
    mi_input_error("formula", NULL, "The random intercept's `%s` must have fewer values than there are samples (%d values, %d samples).", v, J, lm->n);
  if (rank_of(lm->d.x.x, lm->n, P) < P) mi_input_error("formula", NULL, "A mixed model needs a design of full rank.");
  double *both = dbls(n * (size_t) (P + J));
  memset(both, 0, n * (size_t) (P + J) * sizeof(double));
  memcpy(both, lm->d.x.x, n * (size_t) P * sizeof(double));
  for (size_t i = 0; i < n; i++) both[i + n * (size_t) (P + r->code[i] - 1)] = 1;
  if (rank_of(both, lm->n, P + J) == P)
    mi_input_error("formula", NULL, "The random intercept's `%s` is confounded with the fixed effects (they fix each of its values' mean), so its "
                   "variance can't be estimated.", v);
  if (!lm->rnd.slopes) return;

  mi_formula_err_t err = { 0 };
  if (mi_random_slopes(&lm->rnd, lm->data, NULL, 0, &r->z, &err)) mi_formula_raise(&err);
  int q = r->z.p;
  if (lm->n <= J * q)
    mi_input_error("formula", NULL, "Random slopes `%s` need more samples than random effects (%d subjects x %d = %d; %d samples).", term, J, q, J * q, lm->n);
  if (!o->reml && o->statistic == MI_LM_F && (o->by != MI_BY_RANDOM || o->pairwise || o->at || o->trend))
    mi_input_error("reml", NULL, "With random slopes, F- and t-tests use Kenward & Roger's degrees of freedom, which are defined for REML fits only (as "
                   "lmerTest's `ddf = 'Kenward-Roger'`, which refuses a fit with `REML = FALSE`). Use `reml = TRUE`, `by = 'random'` for "
                   "likelihood-ratio tests of the random effects, or `statistic = 'lrt'` or 'wald' for chi-square tests of the fixed effects.");
  if (o->by == MI_BY_RANDOM && lm->rnd.diag && q > 2)
    mi_input_error("by", NULL, "`by = 'random'` with `||` takes one variable's slope, such as `(day || subject)`: lme4 writes `%s` as other terms than "
                   "these fits.", term);
}


//======================================================
// The fits.
//======================================================
typedef struct {
  const ysrc_t         *y;
  const char *const    *labels;
  const mi_lm_t        *lm;
  const mi_lm_random_t *r;
  const mi_lm_opts_t   *o;
  int     n, m, P, slopes;
  size_t  M;
  double *coef, *V;           // m x P, m x P x P
  double *dfres, *s2, *sd;    // Of linear models; the residual sd of any.
  double *dev;                // By column: -2 log-likelihood (or REML's),
  double *npar;               // and the number of parameters.
  alpha_lm_result_t   l;      // The full model's, by its kind.
  alpha_lmm_result_t  i;
  lmm_slopes_result_t s;
} fits_t;

static alpha_lm_result_t fit_lm (const fits_t *f, const double *X, int p) {
  size_t mp = f->M * (size_t) p;
  alpha_lm_result_t res = { dbls(mp), dbls(mp), dbls(mp * (size_t) p), dbls(f->M), ints(f->M), ints(f->M), dbls(f->M) };
  alpha_lm_fits(f->y, p, X, 1e-7, f->o->cpus, &res);
  return res;
}

static alpha_lmm_result_t fit_lmm (const fits_t *f, const double *X, int p, int reml) {
  size_t M = f->M, mp = M * (size_t) p;
  alpha_lmm_result_t res = { dbls(mp), dbls(mp), dbls(mp * (size_t) p), dbls(mp * (size_t) p), dbls(3 * M), dbls(M), dbls(M), ints(M), ints(M), dbls(M),
                             dbls(M), dbls(M) };
  alpha_lmm_fits(f->y, p, X, f->r->code, reml, f->o->cpus, &res);
  return res;
}

static int n_theta (int q, int diag) { return diag ? q : q * (q + 1) / 2; }

static lmm_slopes_result_t fit_slopes (const fits_t *f, const double *X, int p, const double *Z, int q, int diag, int reml) {
  size_t M = f->M, mp = M * (size_t) p, mpp = mp * (size_t) p, K = (size_t) n_theta(q, diag) + 1;
  lmm_slopes_result_t res = { dbls(mp), dbls(mpp), dbls(mpp), dbls(mpp * K), dbls(M * K * K), dbls(M * K), dbls(M * (size_t) (q * q)), dbls(M), dbls(M),
                              ints(M), ints(M), ints(M), dbls(M) };
  lmm_slopes(f->y, p, X, f->r->code, q, Z, diag, NULL, reml, f->o->cpus, &res);
  return res;
}

// log-likelihoods of linear models, times -2.
static void lm_deviance (const fits_t *f, const alpha_lm_result_t *l, double *dev, double *npar) {
  for (size_t j = 0; j < f->M; j++) {
    double n = l->n[j];
    dev[j]   = n * (log(2 * 3.14159265358979323846) + 1 + log(l->rss[j] / n));
    npar[j]  = l->rank[j] + 1.0;
  }
}

static void fit_all (fits_t *f, mi_lm_fits_t *out) {

  const mi_lm_opts_t *o = f->o;
  size_t        M  = f->M;
  const double *X  = f->lm->d.x.x;
  const int    *n_used;
  f->dev  = dbls(M);
  f->npar = dbls(M);
  f->V    = NULL;

  if (f->r->mixed) {
    int q = f->r->z.p;
    if (f->slopes) {
      f->s    = fit_slopes(f, X, f->P, f->r->z.x, q, f->lm->rnd.diag, o->reml);
      f->coef = f->s.coef; f->sd = f->s.sigma; n_used = f->s.n; out->mean = f->s.mean;
      // Var(b) as Kenward and Roger adjust it, but for tests that car's are.
      f->V    = !o->reml || o->statistic != MI_LM_F ? f->s.vcov : f->s.vcov_adj;
      memcpy(f->dev, f->s.deviance, M * sizeof(double));
    }
    else {
      f->i    = fit_lmm(f, X, f->P, o->reml);
      f->coef = f->i.coef; f->sd = f->i.sigma; n_used = f->i.n; out->mean = f->i.mean; f->V = f->i.vcov;
      out->theta = f->i.theta;
      memcpy(f->dev, f->i.deviance, M * sizeof(double));
    }
    out->sigma = f->sd;
    const char **bad = (const char **) mi_alloc(M + 1, sizeof(char *));
    int n_bad = 0;
    for (size_t j = 0; j < M; j++) {
      f->npar[j] = f->P + (f->slopes ? n_theta(q, f->lm->rnd.diag) : 1) + 1.0;
      if (!mi_isfinite(f->sd[j])) bad[n_bad++] = f->labels[j] ? f->labels[j] : "NA";
    }
    if (n_bad)
      mi_warning("The mixed model could not be fitted to %s%s %s (too few values, or too few subjects, left): its results are NaN.", o->unit,
                 n_bad > 1 ? "s" : "", mi_name_list(bad, n_bad));
  }
  else {
    size_t pp = (size_t) f->P * (size_t) f->P;
    int    icpt = f->lm->d.intercept >= 0;
    f->l     = fit_lm(f, X, f->P);
    f->coef  = f->l.coef; n_used = f->l.n; out->mean = f->l.mean; out->rss = f->l.rss;
    f->dfres = out->dfres = dbls(M);
    f->s2    = dbls(M);
    f->sd    = dbls(M);
    f->V     = dbls(M * pp);
    out->r2     = dbls(M);
    out->adj_r2 = dbls(M);
    double *e2 = dbls(M * (size_t) f->P), *all = dbls(M);
    for (size_t k = 0; k < M * (size_t) f->P; k++) e2[k] = mi_isnan(f->l.effects[k]) ? 0 : f->l.effects[k] * f->l.effects[k];
    mi_row_sums(e2, M, (size_t) f->P, 0, 0, all);
    for (size_t j = 0; j < M; j++) {
      int    df  = f->l.n[j] - f->l.rank[j];
      double mss = all[j] - (icpt ? e2[j] : 0);
      f->dfres[j] = df > 0 ? df : NAN;
      f->s2[j]    = f->l.rss[j] / f->dfres[j];
      f->sd[j]    = sqrt(f->s2[j]);
      for (size_t k = 0; k < pp; k++) f->V[j + M * k] = f->l.xtxi[j + M * k] * f->s2[j];
      out->r2[j]     = mss / (mss + f->l.rss[j]);
      out->adj_r2[j] = 1 - (1 - out->r2[j]) * ((f->l.n[j] - icpt) / f->dfres[j]);
    }
    lm_deviance(f, &f->l, f->dev, f->npar);
  }

  // lme4's logLik() (of a REML fit, -REMLcrit / 2), or logLik(lm)'s.
  out->log_lik = dbls(M); out->aic = dbls(M); out->bic = dbls(M);
  out->n_params = ints(M);
  for (size_t j = 0; j < M; j++) {
    if (!mi_isfinite(f->dev[j])) f->dev[j] = NAN;
    out->log_lik[j]  = -f->dev[j] / 2;
    out->n_params[j] = (int) f->npar[j];
    out->aic[j]      = f->dev[j] + 2 * f->npar[j];
    out->bic[j]      = f->dev[j] + log((double) n_used[j]) * f->npar[j];
  }
}


//======================================================
// Rows of the tables: one for each column of values.
//======================================================
static mi_node *each (const char *s, int m) {
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) m);
  const char *own = mi_pool_string(mi_result_pool(), s);
  for (int j = 0; j < m; j++) x->v.s[j] = own;
  return x;
}

// `term` NULL: no such column.
static mi_node *row_new (const fits_t *f, const char *term) {
  mi_node *df = mi_df_new(f->m);
  mi_df_add(df, "metric", mi_strings(f->labels, f->m));
  if (term) mi_df_add(df, "term", each(term, f->m));
  return df;
}

static mi_node *f_row (const fits_t *f, const char *term, const int *df, double *ss, const double *F, const double *den) {
  double *ms = dbls(f->M), *p = dbls(f->M);
  for (size_t j = 0; j < f->M; j++) {
    ms[j] = ss[j] / df[j];
    p[j]  = mi_pf(F[j], df[j], den[j], 0, 0);
  }
  mi_node *out = row_new(f, term);
  mi_df_add(out, "df",      mi_ints(df, f->m));
  mi_df_add(out, "sum_sq",  mi_dbls(ss, f->m));
  mi_df_add(out, "mean_sq", mi_dbls(ms, f->m));
  mi_df_add(out, "f",       mi_dbls(F, f->m));
  mi_df_add(out, "den_df",  mi_dbls(den, f->m));
  mi_df_add(out, "p_value", mi_dbls(p, f->m));
  return out;
}

// The F-test of a change of rank `df` and of residual sum of squares `ss`.
static mi_node *change_row (const fits_t *f, const char *term, const int *df, double *ss) {
  double *F = dbls(f->M);
  for (size_t j = 0; j < f->M; j++) {
    if (!df[j]) ss[j] = NAN;
    F[j] = (ss[j] / df[j]) / f->s2[j];
  }
  return f_row(f, term, df, ss, F, f->dfres);
}

static mi_node *chisq_row (const fits_t *f, const char *term, const int *df, double *chisq) {
  double *p = dbls(f->M);
  for (size_t j = 0; j < f->M; j++) {
    if (!(df[j] > 0)) chisq[j] = NAN;
    p[j] = mi_pchisq(chisq[j], df[j], 0, 0);
  }
  mi_node *out = row_new(f, term);
  mi_df_add(out, "df",      mi_ints(df, f->m));
  mi_df_add(out, "chisq",   mi_dbls(chisq, f->m));
  mi_df_add(out, "p_value", mi_dbls(p, f->m));
  return out;
}

// A likelihood-ratio test's row, as lmerTest's ranova() and lme4's drop1():
// the smaller model (0) and the larger. `none`: the row of the whole model.
// The statistic is 0 where only the rounding of the two deviances tells them
// apart (a variance estimated as 0).
static mi_node *lr_row (const fits_t *f, const char *term, const double *dev0, const double *npar0, const double *dev1, const double *npar1) {
  size_t  M = f->M;
  int    *np = ints(M), *df = ints(M), none = !dev1;
  double *v[4];
  for (int k = 0; k < 4; k++) v[k] = dbls(M);
  for (size_t j = 0; j < M; j++) {
    double d0 = mi_isfinite(dev0[j]) ? dev0[j] : NAN, d = none ? 0 : npar1[j] - npar0[j];
    np[j]   = (int) npar0[j];
    df[j]   = none ? MI_NA_INT : (int) d;
    v[0][j] = -d0 / 2;
    v[1][j] = d0 + 2 * npar0[j];
    v[2][j] = d > 0 ? d0 - dev1[j] : NAN;
    if (d > 0 && fabs(v[2][j]) <= 1e-12 * (1 + fabs(d0) + fabs(dev1[j]))) v[2][j] = 0;
    v[3][j] = none ? NAN : mi_pchisq(v[2][j], d, 0, 0);
  }
  mi_node *out = row_new(f, term);
  mi_df_add(out, "n_params", mi_ints(np, f->m));
  mi_df_add(out, "log_lik",  mi_dbls(v[0], f->m));
  mi_df_add(out, "aic",      mi_dbls(v[1], f->m));
  mi_df_add(out, "lrt",      mi_dbls(v[2], f->m));
  mi_df_add(out, "df",       mi_ints(df, f->m));
  mi_df_add(out, "p_value",  mi_dbls(v[3], f->m));
  return out;
}


//======================================================
// The terms tested.
//======================================================
// The columns of the design whose term `in` marks (0: the intercept), or, with
// `but`, the others. Returns how many; *X gets them.
static int columns (const fits_t *f, const char *in, int but, double **X) {
  const mi_design_t *d = &f->lm->d.x;
  size_t n = (size_t) f->n;
  int    p = 0;
  *X = dbls(n * (size_t) f->P);
  for (int j = 0; j < f->P; j++) if ((in[d->assign[j]] != 0) != but) memcpy(*X + n * (size_t) p++, d->x + n * (size_t) j, n * sizeof(double));
  return p;
}

// The test that the coefficients of the terms `in` are all zero: a linear
// model's, by the model without them; a mixed model's, lmerTest's F-test
// (Kenward and Roger's with random slopes), or car's chi-square.
static mi_node *drop_test (const fits_t *f, const char *label, const char *in) {

  size_t  M = f->M, P = (size_t) f->P;
  int    *df = ints(M);
  double *ss = dbls(M);
  if (!f->r->mixed) {
    double *X;
    int     p = columns(f, in, 1, &X);
    alpha_lm_result_t r = fit_lm(f, X, p);
    for (size_t j = 0; j < M; j++) {
      df[j] = f->l.rank[j] - r.rank[j];
      ss[j] = r.rss[j] - f->l.rss[j];
    }
    return change_row(f, label, df, ss);
  }

  int q = 0, K = f->slopes ? n_theta(f->r->z.p, f->lm->rnd.diag) + 1 : 0, wald = f->o->statistic == MI_LM_WALD;
  for (int j = 0; j < f->P; j++) q += in[f->lm->d.x.assign[j]] != 0;
  double *L = dbls((size_t) q * P), *b = dbls(P), *a[5], *work = dbls(lm_test_wlen(q, f->P, K));
  double *F = dbls(M), *den = dbls(M), *PP = dbls(P * P * (size_t) K), *W = dbls((size_t) (K * K));
  int    *iwork = ints(2 * P);
  for (int k = 0; k < 5; k++) a[k] = dbls(P * P);
  memset(L, 0, (size_t) q * P * sizeof(double));
  for (int j = 0, k = 0; j < f->P; j++) if (in[f->lm->d.x.assign[j]]) L[k++ + q * j] = 1;
#define MODEL(to, from, size) for (size_t c = 0; c < (size); c++) (to)[c] = (from)[j + M * c]
  for (size_t j = 0; j < M; j++) {
    double r[2];
    df[j] = q;
    MODEL(b, f->coef, P);
    MODEL(a[0], f->V, P * P);
    if (wald) { ss[j] = lm_wald(L, q, f->P, b, a[0], work, iwork); continue; }
    if (f->slopes) {
      MODEL(a[1], f->s.vcov, P * P);
      MODEL(PP,   f->s.kr_p, P * P * (size_t) K);
      MODEL(W,    f->s.kr_w, (size_t) (K * K));
      lm_ftest_kr(L, q, f->P, b, a[1], a[0], PP, K, W, work, iwork, r);
    }
    else {
      double A[3];
      MODEL(a[1], f->i.dvdt, P * P);
      MODEL(A, f->i.amat, (size_t) 3);
      lm_ftest(L, q, f->P, b, a[0], a[1], A, f->sd[j], work, r);
    }
    F[j]   = r[0];
    den[j] = r[1];
    ss[j]  = r[0] * (f->sd[j] * f->sd[j]) * q;
  }
#undef MODEL
  return wald ? chisq_row(f, label, df, ss) : f_row(f, label, df, ss, F, den);
}

// The deviance of the maximum likelihood fit of a model of some of the terms,
// each fitted once.
typedef struct ml ml_t;
struct ml { ml_t *next; char *in; double *dev, *npar; };

static const ml_t *ml_fit (const fits_t *f, ml_t **cache, const char *in) {
  size_t T = (size_t) f->lm->d.terms.n_terms + 1;
  for (ml_t *c = *cache; c; c = c->next) if (memcmp(c->in, in, T) == 0) return c;
  ml_t *c = (ml_t *) mi_alloc(1, sizeof(ml_t));
  c->in   = (char *) mi_alloc(T, 1);
  c->dev  = dbls(f->M);
  c->npar = dbls(f->M);
  c->next = *cache;
  *cache  = c;
  memcpy(c->in, in, T);
  double *X;
  int     p = columns(f, in, 0, &X), whole = p == f->P, q = f->r->z.p, diag = f->lm->rnd.diag;
  if (!f->r->mixed) {
    alpha_lm_result_t l = whole ? f->l : fit_lm(f, X, p);
    lm_deviance(f, &l, c->dev, c->npar);
  }
  else {
    const double *dev = whole && !f->o->reml ? f->dev
      : f->slopes ? fit_slopes(f, X, p, f->r->z.x, q, diag, 0).deviance : fit_lmm(f, X, p, 0).deviance;
    for (size_t j = 0; j < f->M; j++) {
      c->dev[j]  = dev[j];
      c->npar[j] = p + (f->slopes ? n_theta(q, diag) : 1) + 1.0;
    }
  }
  for (size_t j = 0; j < f->M; j++) if (!mi_isfinite(c->dev[j])) c->dev[j] = NAN;
  return c;
}

static mi_node *lr_test (const fits_t *f, ml_t **cache, const char *label, const char *small, const char *large) {
  const ml_t *a = ml_fit(f, cache, small), *b = ml_fit(f, cache, large);
  return lr_row(f, label, a->dev, a->npar, b->dev, b->npar);
}

// Those of by = "random": (1 | g) removed; (f | g) reduced to (1 | g); (f || g),
// lme4's (1 | g) + (0 + f | g), each part tested. Of the same criterion.
static int random_tests (const fits_t *f, mi_node **parts) {
  const mi_random_t *r = &f->lm->rnd;
  const char *one = mi_text("(1 | %s)", r->group), *rhs = "";
  double     *npar = dbls(f->M);
  for (size_t j = 0; j < f->M; j++) npar[j] = f->P + (f->slopes ? 2 : 1);
  if (!f->slopes) {
    parts[0] = lr_row(f, one, f->i.deviance0, npar, f->dev, f->npar);
    return 1;
  }
  mi_formula_t      g;
  mi_terms_t        t;
  mi_formula_opts_t own;
  mi_formula_err_t  err = { 0 };
  memset(&g, 0, sizeof(g));
  g.rhs = (mi_expr_t *) r->slopes;
  mi_formula_own(&own, NULL, 0);
  if (mi_formula_terms(&g, NULL, &own, &t, &err)) mi_formula_raise(&err); // # nocov: mi_formula_random() has read them
  for (int k = 0; k < t.n_terms; k++) rhs = mi_text("%s%s%s", rhs, k ? " + " : "", t.terms[k].label);
  const double *ri = fit_lmm(f, f->lm->d.x.x, f->P, f->o->reml).deviance;
  if (!r->diag) {
    parts[0] = lr_row(f, mi_text("%s in %s", rhs, mi_lm_random_text(f->lm)), ri, npar, f->dev, f->npar);
    return 1;
  }
  const double *sl = fit_slopes(f, f->lm->d.x.x, f->P, f->r->z.x + f->n, f->r->z.p - 1, 1, f->o->reml).deviance;
  parts[0] = lr_row(f, one, sl, npar, f->dev, f->npar);
  parts[1] = lr_row(f, mi_text("%s in (0 + %s | %s)", rhs, rhs, r->group), ri, npar, f->dev, f->npar);
  return 2;
}

// Estimate +- its interval, and the test against `mu`: t's, or z's (`dof`
// NULL). The quantiles of the last degrees of freedom are kept.
typedef struct { double dof, q[2]; int known; } quantiles_t;

static void test_of (const mi_lm_opts_t *o, double est, double se, const double *dof, quantiles_t *w, double *out) {
  double a = o->side ? o->conf_level : (1 - o->conf_level) / 2, t = (est - o->mu) / se;
  if (!w->known || (dof && *dof != w->dof)) {
    w->known = 1;
    w->dof   = dof ? *dof : 0;
    for (int k = 0; k < (o->side ? 1 : 2); k++) w->q[k] = dof ? mi_qt(k ? 1 - a : a, *dof, 1, 0) : mi_qnorm(k ? 1 - a : a, 0, 1, 1, 0);
  }
#define P_OF(x, lower) (dof ? mi_pt(x, *dof, lower, 0) : mi_pnorm(x, 0, 1, lower, 0))
  out[0] = t;
  switch (o->side) {
    case 0:  out[1] = est + se * w->q[0]; out[2] = est + se * w->q[1]; out[3] = 2 * P_OF(-fabs(t), 1); break;
    case 1:  out[1] = est * 0 - INFINITY; out[2] = est + se * w->q[0]; out[3] = P_OF(t, 1); break;
    default: out[1] = est - se * w->q[0]; out[2] = est * 0 + INFINITY; out[3] = P_OF(t, 0);
  }
#undef P_OF
}

// Standard errors of variances. A near-singular mixed model can have a
// negative one, of which R's sqrt() warns, once a vector.
static void roots (double *v, size_t n) {
  int negative = 0;
  for (size_t k = 0; k < n; k++) {
    negative |= v[k] < 0;
    v[k]      = v[k] < 0 ? NAN : sqrt(v[k]);
  }
  if (negative) mi_warning("NaNs produced");
}

// The coefficients: by column of values, then coefficient.
static mi_node *coefficients (const fits_t *f) {

  size_t  M = f->M, P = (size_t) f->P, N = M * P;
  int     z = f->o->statistic == MI_LM_WALD;
  double *v[7], *kr = f->slopes && !z ? dbls(N) : NULL, *l = dbls(P);
  for (int k = 0; k < 7; k++) v[k] = dbls(N);
  if (kr) for (size_t c = 0; c < P; c++) {
    memset(l, 0, P * sizeof(double));
    l[c] = 1;
    lm_kenward_df(l, f->m, f->P, f->s.vcov, f->s.kr_p, n_theta(f->r->z.p, f->lm->rnd.diag) + 1, f->s.kr_w, kr + M * c);
  }
  mi_node    *metric = mi_node_new(mi_result_pool(), MI_T_STRING, N), *name = mi_node_new(mi_result_pool(), MI_T_STRING, N);
  mi_node    *labels = mi_strings(f->labels, f->m), *cols = mi_strings(f->lm->d.x.columns, f->P);
  quantiles_t w = { 0, { 0, 0 }, 0 };
  for (size_t j = 0; j < M; j++) for (size_t c = 0; c < P; c++) v[1][j * P + c] = f->V[j + M * (c + P * c)];
  roots(v[1], N);
  for (size_t j = 0; j < M; j++) for (size_t c = 0; c < P; c++) {
    size_t k = j * P + c, at = j + M * c;
    double r[4];
    metric->v.s[k] = labels->v.s[j];
    name->v.s[k]   = cols->v.s[c];
    v[0][k] = f->coef[at];
    v[2][k] = kr ? kr[at] : f->r->mixed ? (f->slopes ? NAN : f->i.df[at]) : f->dfres[j];
    test_of(f->o, v[0][k], v[1][k], z ? NULL : &v[2][k], &w, r);
    for (int s = 0; s < 4; s++) v[3 + s][k] = r[s];
  }
  mi_node *out = mi_df_new((int) N);
  mi_df_add(out, "metric",    metric);
  mi_df_add(out, "covariate", name);
  static const char *const NAMES[] = { "estimate", "se", "dof", NULL, "ci_lower", "ci_upper", "p_value" };
  static const int         ORDER[] = { 0, 1, 3, 2, 4, 5, 6 };
  for (int s = 0; s < 7; s++) {
    int k = ORDER[s];
    if (k == 2 && z) continue;
    mi_df_add(out, k == 3 ? (z ? "z" : "t") : NAMES[k], mi_dbls(v[k], (int) N));
  }
  return out;
}

static mi_node *tests_table (const fits_t *f) {

  static const char *const NO_TERMS = "`formula` has no terms to test.";
  const mi_da_design_t *d = &f->lm->d;
  const mi_terms_t     *t = &d->terms;
  const mi_lm_opts_t   *o = f->o;
  size_t    M  = f->M;
  int       T  = t->n_terms, lrt = o->statistic == MI_LM_LRT && o->by != MI_BY_RANDOM, n = 0;
  mi_node **parts = (mi_node **) mi_alloc((size_t) T + 3, sizeof(mi_node *)), *out = NULL;
  char     *in = (char *) mi_alloc((size_t) T + 1, 1), *all = (char *) mi_alloc((size_t) T + 1, 1);
  ml_t     *cache = NULL;
  if (o->by == MI_BY_ONEDF) return coefficients(f);
  memset(all, 1, (size_t) T + 1);
  memset(in,  0, (size_t) T + 1);

  if (lrt)                       { const ml_t *w = ml_fit(f, &cache, all); parts[n++] = lr_row(f, "<none>", w->dev, w->npar, NULL, NULL); }
  if (o->by == MI_BY_RANDOM)     parts[n++] = lr_row(f, "<none>", f->dev, f->npar, NULL, NULL);
  if (!T && (o->by == MI_BY_MARGIN || o->by == MI_BY_JOINT || (o->by == MI_BY_OVERALL && (lrt || f->r->mixed)) || (o->by == MI_BY_TERMS && lrt)))
    mi_input_error("formula", NULL, "%s", NO_TERMS);

  switch (o->by) {

    case MI_BY_RANDOM: n += random_tests(f, parts + n); break;

    case MI_BY_TERMS:
      for (int k = 1; k <= T; k++) {
        if (lrt) {
          char *small = (char *) mi_alloc((size_t) T + 1, 1);
          for (int j = 0; j <= T; j++) { small[j] = j < k; in[j] = j <= k; }
          parts[n++] = lr_test(f, &cache, t->terms[k - 1].label, small, in);
          continue;
        }
        int    *df = ints(M);
        double *ss = dbls(M), *e2 = dbls(M * (size_t) f->P);
        size_t  c  = 0;
        memset(df, 0, M * sizeof(int));
        for (int j = 0; j < f->P; j++) if (d->x.assign[j] == k) {
          for (size_t i = 0; i < M; i++) {
            double e = f->l.effects[i + M * (size_t) j];
            df[i]        += !mi_isnan(e);
            e2[i + M * c] = mi_isnan(e) ? 0 : e * e;
          }
          c++;
        }
        mi_row_sums(e2, M, c, 0, 0, ss);
        parts[n++] = change_row(f, t->terms[k - 1].label, df, ss);
      }
      if (!lrt && (o->statistic != MI_LM_WALD || !T)) {
        int    *df = ints(M);
        double *none = dbls(M);
        for (size_t j = 0; j < M; j++) { df[j] = f->l.n[j] - f->l.rank[j]; none[j] = NAN; }
        parts[n] = f_row(f, "Residuals", df, f->l.rss, none, none);
        double *ms = mi_node_get(parts[n++], "mean_sq")->v.d;
        for (size_t j = 0; j < M; j++) ms[j] = f->l.rss[j] / f->dfres[j];
      }
      break;

    // Each term that no other contains.
    case MI_BY_MARGIN: {
      char *can = (char *) mi_alloc((size_t) T + 1, 1);
      if (!mi_terms_droppable(t, can)) mi_input_error("formula", NULL, "%s", NO_TERMS); // # nocov: some term is in no other
      for (int k = 1; k <= T; k++) if (can[k - 1]) {
        memset(in, lrt, (size_t) T + 1);
        in[k] = !lrt;
        parts[n++] = lrt ? lr_test(f, &cache, t->terms[k - 1].label, in, all) : drop_test(f, t->terms[k - 1].label, in);
      }
      break;
    }

    // The term of interest (or the first), and every term with its variables.
    case MI_BY_JOINT: {
      const mi_term_t *own = &t->terms[d->term < 0 ? 0 : d->term];
      const char *label = "";
      memset(in, lrt, (size_t) T + 1);
      for (int k = 0; k < T; k++) {
        int found = 0;
        for (int a = 0; a < own->order; a++) for (int b = 0; b < t->terms[k].order; b++) found += own->var[a] == t->terms[k].var[b];
        if (found < own->order) continue;
        in[k + 1] = !lrt;
        label     = mi_text("%s%s%s", label, *label ? " + " : "", t->terms[k].label);
      }
      parts[n++] = lrt ? lr_test(f, &cache, label, in, all) : drop_test(f, label, in);
      break;
    }

    // Every coefficient but the intercept.
    default: {
      memset(in, 1, (size_t) T + 1);
      in[0] = 0;
      if (lrt) { memset(in, 0, (size_t) T + 1); in[0] = 1; return lr_test(f, &cache, NULL, in, all); }
      if (f->r->mixed) return drop_test(f, NULL, in);
      int    *df = ints(M), icpt = d->intercept >= 0;
      double *F  = dbls(M), *p = dbls(M), *e2 = dbls(M * (size_t) f->P), *sum = dbls(M);
      for (size_t k = 0; k < M * (size_t) f->P; k++) e2[k] = mi_isnan(f->l.effects[k]) ? 0 : f->l.effects[k] * f->l.effects[k];
      mi_row_sums(e2, M, (size_t) f->P, 0, 0, sum);
      for (size_t j = 0; j < M; j++) {
        df[j] = f->l.rank[j] - icpt;
        F[j]  = df[j] ? ((sum[j] - (icpt ? e2[j] : 0)) / df[j]) / f->s2[j] : NAN;
        p[j]  = mi_pf(F[j], df[j], f->dfres[j], 0, 0);
      }
      out = row_new(f, NULL);
      mi_df_add(out, "df",      mi_ints(df, f->m));
      mi_df_add(out, "den_df",  mi_dbls(f->dfres, f->m));
      mi_df_add(out, "f",       mi_dbls(F, f->m));
      mi_df_add(out, "p_value", mi_dbls(p, f->m));
    }
  }
  if (n) out = mi_df_by_row((const mi_node *const *) parts, n);

  // A linear model's Wald tests are its F-tests times their degrees of freedom.
  if (o->statistic == MI_LM_WALD && !f->r->mixed) {
    // (Of `~ 1` by = "terms": none.)
    int            some = T || o->by != MI_BY_TERMS, N = some ? mi_df_rows(out) : 0;
    if (!some) for (size_t c = 0; c < out->n; c++) out->v.list[c] = mi_take(out->v.list[c], NULL, 0);
    const mi_node *df = mi_node_get(out, "df"), *F = mi_node_get(out, "f"), *term = mi_node_get(out, "term");
    double        *x  = dbls((size_t) N), *p = dbls((size_t) N);
    for (int i = 0; i < N; i++) {
      x[i] = F->v.d[i] * df->v.i[i];
      p[i] = mi_pchisq(x[i], df->v.i[i], 0, 0);
    }
    mi_node *chi = mi_df_new(N);
    mi_df_add(chi, "metric", mi_node_get(out, "metric"));
    if (term) mi_df_add(chi, "term", (mi_node *) term);
    mi_df_add(chi, "df",      (mi_node *) df);
    mi_df_add(chi, "chisq",   mi_dbls(x, N));
    mi_df_add(chi, "p_value", mi_dbls(p, N));
    return chi;
  }
  return out;
}


//======================================================
// The model's means, or slopes, at chosen values of the
// other variables: emmeans' reference grid (lm_grid()).
//======================================================
typedef struct {
  int                 n;        // Points,
  mi_names_t          vars;     // and the variables that set them, with their
  mi_node           **value;    // values (numbers, or labels), by point.
  const char *const  *levels;   // The levels compared, or NULL.
  int                 K;        // (1 without)
  double             *R;        // (n K) x P design rows: by point, then level.
} grid_t;

// The distinct variables of the terms with `v` in them, without it.
static mi_names_t partners (const mi_terms_t *t, const mi_names_t *of, const char *v) {
  mi_names_t out = { NULL, 0, 0 };
  char *in = (char *) mi_alloc((size_t) t->n_vars + 1, 1);
  memset(in, 0, (size_t) t->n_vars + 1);
  for (int k = 0; k < t->n_terms; k++) {
    int has = 0;
    for (int a = 0; a < t->terms[k].order; a++) has |= mi_names_find(&of[t->terms[k].var[a]], v) >= 0;
    if (has && t->terms[k].order > 1) for (int a = 0; a < t->terms[k].order; a++) in[t->terms[k].var[a]] = 1;
  }
  for (int r = 0; r < t->n_vars; r++) for (int a = 0; in[r] && a < of[r].n; a++) if (strcmp(of[r].s[a], v) != 0) mi_names_add(&out, of[r].s[a]);
  return out;
}

// Those of `x` that are numbers (or categories) of the model, but not in
// `but` nor `one`.
static mi_names_t those (const mi_lm_t *lm, const mi_names_t *vars, const mi_names_t *x, int numbers, const mi_names_t *but, const char *one) {
  mi_names_t out = { NULL, 0, 0 };
  for (int k = 0; k < x->n; k++)
    if (mi_names_find(vars, x->s[k]) >= 0 && (mi_lm_frame_factor(lm, x->s[k]) < 0) == numbers && !(but && mi_names_find(but, x->s[k]) >= 0) &&
        !(one && strcmp(one, x->s[k]) == 0)) mi_names_add(&out, x->s[k]);
  return out;
}

static double median_of (const mi_node *x) {
  return mi_median(mi_doubles(x), (int) x->n, 0, dbls(x->n));
}

// as.double(unique(a))
static mi_node *unique_numbers (const mi_node *a) {
  const double *v = mi_doubles(a);
  double       *u = dbls(a->n);
  int           n = 0;
  for (size_t k = 0; k < a->n; k++) {
    int j = 0;
    while (j < n && u[j] != v[k]) j++;
    if (j == n) u[n++] = v[k];
  }
  return mi_dbls(u, n);
}

static void grid_set (grid_t *g, const char *name, mi_node *value) {
  mi_names_add(&g->vars, name);
  g->value[g->vars.n - 1] = value;
}

// The design rows of the N rows `nd` of the variables.
static double *design_rows (const mi_lm_t *lm, const mi_node *nd, const mi_node *levels, const mi_node *fit) {
  mi_formula_opts_t o;
  mi_formula_err_t  err = { 0 };
  mi_model_frame_t  mf;
  mi_design_t       d;
  mi_formula_own(&o, NULL, 0);
  o.xlevels = levels;
  o.fit     = fit;
  if (mi_model_frame(&lm->d.terms, nd, &o, &mf, &err) || mi_model_matrix(&lm->d.terms, &mf, &o, &d, &err)) mi_formula_raise(&err);
  if (d.p != lm->d.x.p) mi_input_error("formula", NULL, "The model means could not be computed for `formula`."); // # nocov
  return d.x;
}

static void grid_make (const mi_lm_t *lm, const mi_lm_opts_t *o, grid_t *g) {

  const mi_terms_t *t = &lm->d.terms;
  const char       *group = lm->groups;
  mi_names_t        vars = { NULL, 0, 0 }, p;
  mi_names_t       *of = (mi_names_t *) mi_alloc((size_t) t->n_vars + 1, sizeof(mi_names_t));
  mi_terms_names(t, &vars);
  for (int k = 0; k < t->n_vars; k++) {
    memset(&of[k], 0, sizeof(mi_names_t));
    mi_expr_names(t->vars[k].expr, &of[k]);
  }
  memset(g, 0, sizeof(*g));
  g->value = (mi_node **) mi_alloc((size_t) vars.n + 1, sizeof(mi_node *));
  int at_group = group ? mi_lm_frame_factor(lm, group) : -1;
  g->K = 1;
  if (at_group >= 0) {
    g->levels = lm->d.frame.col[at_group].levels;
    g->K      = lm->d.frame.col[at_group].n_levels;
  }
#define COMPARED(numbers, but) (p = partners(t, of, group), those(lm, &vars, &p, numbers, but, NULL))
#define LEVELS(v)              (&lm->d.frame.col[mi_lm_frame_factor(lm, v)])

  if (o->trend) {
    if (mi_names_find(&vars, o->trend) < 0)
      mi_input_error("trend", NULL, "`trend` must be a variable of `formula`: %s is not.", mi_name_list(&o->trend, 1));
    if (mi_lm_frame_factor(lm, o->trend) >= 0)
      mi_input_error("trend", NULL, "`trend` must be a numeric variable: `%s` is categorical.", o->trend);
  }


  //--------------------------------------------------------
  // What `at` sets.
  //--------------------------------------------------------
  if (o->at && o->at->type == MI_T_LIST) {
    const mi_node *names = mi_node_attr(o->at, "names");
    mi_names_t     bad = { NULL, 0, 0 };
    for (size_t k = 0; k < names->n; k++) if (mi_names_find(&vars, names->v.s[k]) < 0) mi_names_add(&bad, names->v.s[k]);
    if (bad.n) mi_input_error("at", NULL, "`at` must name variables of `formula`; %s is not one.", mi_name_list(bad.s, bad.n));
    for (size_t k = 0; k < names->n && g->levels; k++) if (strcmp(names->v.s[k], group) == 0)
      mi_input_error("at", NULL, "`at` can't fix `%s`, the term of interest: its levels are the ones compared.", group);
    for (size_t k = 0; k < names->n; k++) {
      const char    *v = names->v.s[k];
      const mi_node *a = o->at->v.list[k];
      if (mi_lm_frame_factor(lm, v) < 0) {
        if (!mi_is_numeric(a) || !all_finite(a)) mi_input_error("at", NULL, "`at$%s` must be numbers, as `%s` is numeric.", v, v);
        grid_set(g, v, unique_numbers(a));
        continue;
      }
      const mi_column_t *c = LEVELS(v);
      mi_names_t has = { NULL, 0, 0 }, lev = has;
      const char **s = mi_labels(a);
      for (int j = 0; j < c->n_levels; j++) mi_names_add(&lev, c->levels[j]);
      for (size_t j = 0; j < a->n; j++) mi_names_add(&has, s[j]);
      bad.n = 0;
      for (int j = 0; j < has.n; j++) if (mi_names_find(&lev, has.s[j]) < 0) mi_names_add(&bad, has.s[j]);
      if (bad.n)
        mi_input_error("at", NULL, "`at$%s` must be levels of `%s` (%s); %s is not.", v, v, mi_name_list(lev.s, lev.n), mi_name_list(bad.s, bad.n));
      grid_set(g, v, mi_strings(has.s, has.n));
    }
  }
  // Positions along the one numeric variable that they can be of.
  else if (o->at) {
    const char *axis = o->trend ? o->trend : group && !g->levels ? group : NULL;
    if (!axis) {
      mi_names_t x = { NULL, 0, 0 };
      if (g->levels) x = COMPARED(1, NULL);
      if (!x.n)      x = those(lm, &vars, &vars, 1, NULL, group);
      if (x.n > 1)
        mi_input_error("at", NULL, "`at` gives positions along one numeric variable, but `formula` has several (%s): name it, as in "
                       "`at = list(%s = c(...))`.", mi_name_list(x.s, x.n), x.s[0]);
      if (!x.n) mi_input_error("at", NULL, "`at` gives positions along a numeric variable, but `formula` has none.");
      axis = x.s[0];
    }
    grid_set(g, axis, unique_numbers(o->at));
  }


  //--------------------------------------------------------
  // What the comparison depends on, when `at` doesn't say.
  //--------------------------------------------------------
  if (o->trend) {
    int bent = 0;
    for (int k = 0; k < t->n_vars; k++) bent |= mi_names_find(&of[k], o->trend) >= 0 && t->vars[k].expr->op != MI_E_NAME;
    if (bent && mi_names_find(&g->vars, o->trend) < 0) {
      double m = median_of(mi_lm_column(lm, o->trend));
      grid_set(g, o->trend, mi_dbls(&m, 1));
    }
  }
  else if (g->levels) {
    mi_names_t x = COMPARED(1, &g->vars);
    if (x.n > 1)
      mi_input_error("at", NULL, "`%s` is in interactions with several numeric variables (%s), so the differences between its levels depend on all of "
                     "them: say where to compare, as in `at = list(%s = ..., %s = ...)`.", group, mi_name_list(x.s, x.n), x.s[0], x.s[1]);
    if (x.n) {
      double m = median_of(mi_lm_column(lm, x.s[0]));
      grid_set(g, x.s[0], mi_dbls(&m, 1));
    }
  }
  if (g->levels) {
    mi_names_t x = COMPARED(0, &g->vars);
    if (x.n)
      mi_input_error("at", NULL, "`%s` is in an interaction with %s, so the differences between its levels depend on %s: choose %s with `at`, as in "
                     "`at = list(%s = '%s')`.", group, mi_name_list(x.s, x.n), x.n > 1 ? "their levels" : "its level", x.n > 1 ? "them" : "it", x.s[0],
                     LEVELS(x.s[0])->levels[0]);
  }


  //--------------------------------------------------------
  // Every combination of grid point (the first variable
  // fastest), level, and the levels of the categorical
  // variables averaged over; other numbers at their mean.
  //--------------------------------------------------------
  int nv = g->vars.n;
  g->n = 1;
  for (int v = 0; v < nv; v++) {
    mi_node *all = g->value[v];
    int      len = (int) all->n, before = g->n;
    g->n *= len;
    for (int w = 0; w <= v; w++) {
      const mi_node *x  = g->value[w];
      int           *at = ints((size_t) g->n);
      for (int i = 0; i < g->n; i++) at[i] = w < v ? i % before : i / before;
      g->value[w] = mi_take(x, at, g->n);
    }
  }
  mi_names_t avg = those(lm, &vars, &vars, 0, &g->vars, g->levels ? group : NULL);
  int        cells = g->n * g->K, N = cells, P = lm->d.x.p;
  for (int k = 0; k < avg.n; k++) N *= LEVELS(avg.s[k])->n_levels;
  mi_node *nd = mi_df_new(N);
  double  *along = NULL, h = 0;
  for (int v = 0; v < vars.n; v++) {
    const char *nm = vars.s[v];
    int set = mi_names_find(&g->vars, nm), f = mi_lm_frame_factor(lm, nm);
    if (f < 0) {
      const mi_node *x = mi_lm_column(lm, nm);
      double        *y = dbls((size_t) N), mean = set < 0 ? mi_mean(mi_doubles(x), x->n, 0) : 0;
      for (int i = 0; i < N; i++) y[i] = set < 0 ? mean : g->value[set]->v.d[i % g->n];
      mi_node *col = mi_node_wrap(NULL, MI_T_DOUBLE, y, (size_t) N);
      mi_df_add(nd, nm, col);
      if (o->trend && strcmp(o->trend, nm) == 0) {
        const double *z  = mi_doubles(x);
        double        lo = z[0], hi = z[0];
        for (size_t i = 1; i < x->n; i++) { lo = z[i] < lo ? z[i] : lo; hi = z[i] > hi ? z[i] : hi; }
        h     = (hi - lo) * 1e-3;
        along = y;
      }
      continue;
    }
    const mi_column_t *c = &lm->d.frame.col[f];
    int *code = ints((size_t) N), every = cells;
    if (set < 0 && !(g->levels && strcmp(nm, group) == 0))
      for (int k = 0; strcmp(avg.s[k], nm) != 0; k++) every *= LEVELS(avg.s[k])->n_levels;
    for (int i = 0; i < N; i++) {
      if (set >= 0) {
        code[i] = 0;
        while (strcmp(c->levels[code[i]], g->value[set]->v.s[i % g->n]) != 0) code[i]++;
      }
      else code[i] = g->levels && strcmp(nm, group) == 0 ? i / g->n % g->K : i / every % c->n_levels;
    }
    mi_factor_t one = { N, code, c->n_levels, c->levels, 0, NULL, -1 };
    mi_df_add(nd, nm, mi_factor_node(&one));
  }

  const mi_node *levels = mi_lm_levels(lm), *fit = mi_fit_node(NULL, &lm->d.frame);
  double        *X;
  if (!o->trend) X = design_rows(lm, nd, levels, fit);
  else {
    // The derivative along `trend`, by Richardson's extrapolation of central
    // differences: exact (to rounding) within a cubic piece of a spline.
    static const int STEP[] = { 1, -1, 2, -2 };
    double *x[4], *x0 = dbls((size_t) N);
    memcpy(x0, along, (size_t) N * sizeof(double));
    for (int k = 0; k < 4; k++) {
      for (int i = 0; i < N; i++) along[i] = x0[i] + STEP[k] * h;
      x[k] = design_rows(lm, nd, levels, fit);
    }
    X = dbls((size_t) N * (size_t) P);
    for (size_t k = 0; k < (size_t) N * (size_t) P; k++) X[k] = (8 * (x[0][k] - x[1][k]) - (x[2][k] - x[3][k])) / (12 * h);
  }
  int *cell = ints((size_t) N), times = N / cells;
  for (int i = 0; i < N; i++) cell[i] = i % g->n * g->K + i / g->n % g->K;
  g->R = dbls((size_t) cells * (size_t) P);
  mi_group_sums(X, (size_t) N, (size_t) P, cell, cells, g->R);
  for (size_t k = 0; k < (size_t) cells * (size_t) P; k++) g->R[k] /= times;
#undef COMPARED
#undef LEVELS
}


// The test of the contrast l of the coefficients, at point `at` of the grid:
// of a mean (`b` NULL), or of a pair.
static mi_node *mean_row (const fits_t *f, const grid_t *g, int at, const char *a, const char *b, const double *l) {

  size_t  M = f->M;
  int     z = f->o->statistic == MI_LM_WALD;
  double *est = dbls(M), *var = dbls(M), *dof = dbls(M), *v[6];
  for (int k = 0; k < 6; k++) v[k] = dbls(M);
  lm_along(l, f->m, f->P, f->coef, est);
  lm_quad(l, f->m, f->P, f->V, var);
  if (z) dof = NULL;
  else if (f->slopes) lm_kenward_df(l, f->m, f->P, f->s.vcov, f->s.kr_p, n_theta(f->r->z.p, f->lm->rnd.diag) + 1, f->s.kr_w, dof);
  else if (f->r->mixed) lm_satterthwaite_df(l, f->m, f->P, var, f->i.dvdt, f->i.amat, f->sd, dof);
  else dof = f->dfres;
  quantiles_t w = { 0, { 0, 0 }, 0 };
  v[0] = var;
  roots(var, M);
  for (size_t j = 0; j < M; j++) {
    double r[4];
    test_of(f->o, est[j], v[0][j], dof ? &dof[j] : NULL, &w, r);
    for (int k = 0; k < 4; k++) v[1 + k][j] = r[k];
    v[5][j] = est[j] / f->sd[j];
  }

  mi_node *out = row_new(f, NULL);
  for (int k = 0; k < g->vars.n; k++) {
    const mi_node *x = g->value[k];
    int *same = ints(M);
    for (size_t j = 0; j < M; j++) same[j] = at;
    mi_df_add(out, g->vars.s[k], mi_take(x, same, f->m));
  }
  if (a) mi_df_add(out, b ? "group1" : "group", each(a, f->m));
  if (b) mi_df_add(out, "group2", each(b, f->m));
  mi_df_add(out, "estimate", mi_dbls(est, f->m));
  mi_df_add(out, "se",       mi_dbls(v[0], f->m));
  if (!z) mi_df_add(out, "dof", mi_dbls(dof, f->m));
  mi_df_add(out, z ? "z" : "t", mi_dbls(v[1], f->m));
  mi_df_add(out, "ci_lower", mi_dbls(v[2], f->m));
  mi_df_add(out, "ci_upper", mi_dbls(v[3], f->m));
  if (b) mi_df_add(out, "cohen_d", mi_dbls(v[5], f->m));
  mi_df_add(out, "p_value",  mi_dbls(v[4], f->m));
  return out;
}

static void means_tables (const fits_t *f, mi_lm_fits_t *out) {

  static const char *const OWN[] = { "metric", "group", "group1", "group2", "estimate", "se", "dof", "t", "z", "ci_lower", "ci_upper", "cohen_d",
                                     "p_value", "p_adjusted" };
  const mi_lm_t *lm = f->lm;
  if (f->o->pairwise && !lm->groups) mi_input_error("pairwise", NULL, "`pairwise = TRUE` needs `groups`: the factor whose levels to compare.");
  if (f->o->pairwise && mi_lm_frame_factor(lm, lm->groups) < 0)
    mi_input_error("pairwise", NULL, "`pairwise = TRUE` compares the levels of a categorical `groups`, but `%s` is numeric.", lm->groups);
  grid_t g;
  grid_make(lm, f->o, &g);
  mi_names_t hit = { NULL, 0, 0 };
  for (int k = 0; k < g.vars.n; k++) for (size_t j = 0; j < sizeof(OWN) / sizeof(OWN[0]); j++)
    if (strcmp(OWN[j], g.vars.s[k]) == 0) mi_names_add(&hit, g.vars.s[k]);
  if (hit.n)
    mi_input_error("at", NULL, "A variable `at` sets is named %s, a column name of the result: rename that column of `data`.", mi_name_list(hit.s, hit.n));

  int       cells = g.n * g.K, pairs = g.n * (g.K * (g.K - 1) / 2), n = 0;
  size_t    P     = (size_t) f->P;
  mi_node **parts = (mi_node **) mi_alloc((size_t) (cells > pairs ? cells : pairs) + 1, sizeof(mi_node *));
  double   *l     = dbls(P);
#define ROW(k, c) g.R[(size_t) (k) + (size_t) cells * (c)]
  for (int at = 0; at < g.n; at++) for (int k = 0; k < g.K; k++) {
    for (size_t c = 0; c < P; c++) l[c] = ROW(at * g.K + k, c);
    parts[n++] = mean_row(f, &g, at, g.levels ? g.levels[k] : NULL, NULL, l);
  }
  out->means = mi_df_by_row((const mi_node *const *) parts, n);
  if (!f->o->pairwise) return;
  n = 0;
  for (int at = 0; at < g.n; at++) for (int a = 0; a < g.K; a++) for (int b = a + 1; b < g.K; b++) {
    for (size_t c = 0; c < P; c++) l[c] = ROW(at * g.K + a, c) - ROW(at * g.K + b, c);
    parts[n++] = mean_row(f, &g, at, g.levels[a], g.levels[b], l);
  }
#undef ROW
  out->pairwise = mi_df_by_row((const mi_node *const *) parts, n);
  int     N = mi_df_rows(out->pairwise);
  double *q = dbls((size_t) N);
  mi_adjust_runs(mi_node_get(out->pairwise, "p_value")->v.d, f->m, n, n, 1, f->o->p_method, q);
  mi_df_add(out->pairwise, "p_adjusted", mi_dbls(q, N));
}


//======================================================
// The random slopes' standard deviations and
// correlations, as lme4's as.data.frame(VarCorr()).
//======================================================
static mi_node *random_effects (const fits_t *f) {

  int     q = f->r->z.p, n = 0, *at;
  size_t  M = f->M, most = (size_t) (q * (q + 1) / 2) * M;
  mi_node *lab[3], *cols = mi_strings(f->r->z.columns, q), *labels = mi_strings(f->labels, f->m), *singular;
  double *v = dbls(most);
  int    *s = ints(most);
  for (int k = 0; k < 3; k++) lab[k] = mi_node_new(mi_result_pool(), MI_T_STRING, most);
  // (Rows of columns of one name stand together.)
  mi_match_names(f->labels, f->m, f->labels, f->m, &at);
  for (int j = 0; j < f->m; j++) if (at[j] < 0) { at[j] = j; for (int i = 0; i < j; i++) if (!f->labels[i]) { at[j] = i; break; } }
#define PSI(j, a, b) f->s.psi[(size_t) (j) + M * (size_t) ((a) + q * (b))]
  for (int first = 0; first < f->m; first++) {
    if (at[first] != first) continue;
    for (int pass = 0; pass < (f->lm->rnd.diag ? 1 : 2); pass++) for (int a = 0; a < q; a++) for (int b = pass ? a + 1 : a; b < (pass ? q : a + 1); b++)
      for (int j = first; j < f->m; j++) if (at[j] == first) {
        double va = PSI(j, a, a), vb = PSI(j, b, b);
        lab[0]->v.s[n] = labels->v.s[j];
        lab[1]->v.s[n] = cols->v.s[a];
        lab[2]->v.s[n] = pass ? cols->v.s[b] : NULL;
        v[n]   = !pass ? sqrt(va < 0 ? 0 : va) : va > 0 && vb > 0 ? PSI(j, a, b) / sqrt(va * vb) : NAN;
        s[n++] = f->s.singular[j];
      }
  }
#undef PSI
  for (int k = 0; k < 3; k++) lab[k]->n = (size_t) n;
  mi_node *out = mi_df_new(n);
  mi_df_add(out, f->o->unit, lab[0]);
  mi_df_add(out, "var1",     lab[1]);
  mi_df_add(out, "var2",     lab[2]);
  mi_df_add(out, "sd_cor",   mi_dbls(v, n));
  singular       = mi_ints(s, n);
  singular->type = MI_T_LOGICAL;
  mi_df_add(out, "singular", singular);
  return out;
}


//======================================================
// lm_models()
//======================================================
void mi_lm_models (const ysrc_t *y, const char *const *labels, const mi_lm_t *lm, const mi_lm_random_t *r, const mi_lm_opts_t *o, mi_lm_fits_t *fits) {
  fits_t f;
  memset(&f, 0, sizeof(f));
  memset(fits, 0, sizeof(*fits));
  f.y = y; f.labels = labels; f.lm = lm; f.r = r; f.o = o;
  f.n      = lm->n;
  f.m      = y->m;
  f.M      = (size_t) y->m;
  f.P      = lm->d.x.p;
  f.slopes = r->mixed && r->z.p > 0;
  fit_all(&f, fits);
  fits->out = tests_table(&f);
  if (o->pairwise || o->at || o->trend) means_tables(&f, fits);
  if (f.slopes) fits->random_effects = random_effects(&f);
}

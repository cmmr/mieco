// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Penalized regressions by name (plans/core_call.md, "Family B10, as built"):
// elastic_net(), coda_lasso() and coda_lasso_pairwise(). Ported from mieco's
// own R code (MIT, the owner's): R/coda_lasso.r and R/elastic_net.r. The numbers
// are coda_lasso.c's and coda_lasso_pairwise.c's.

#include "learn.h"
#include "assoc.h"
#include "call.h"
#include "dist_tests.h"
#include "eco.h"
#include "linalg.h"
#include "lm_model.h"
#include "stats.h"
#include "normalize.h"
#include "coda_lasso.h"
#include "coda_lasso_pairwise.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *) mi_alloc(n + 1, sizeof(int)); }
static double *cells   (int n, int p) { return doubles((size_t) n * (size_t) p); }
static int is_null (const mi_node *x) { return !x || x->type == MI_T_NULL; }

enum { ZERO_SUM, PAIRWISE, PLAIN };


//======================================================
// `given`, covariates (cl_given(), cl_given_matrix()).
//======================================================
typedef struct {
  int            q;         // 0: none
  double        *x;         // n x q: the design, without its intercept
  const char   **names;
  mi_node       *model;     // The attribute `given_model`.
} given_t;

static int names_dot (const mi_expr_t *e) {
  mi_names_t s = { NULL, 0, 0 };
  mi_expr_names(e, &s);
  for (int k = 0; k < s.n; k++) if (strcmp(s.s[k], ".") == 0) return 1;
  return 0;
}

static void read_given (const mi_frame_t *f, const mi_rows_t *r, const char *const *ids, int n, given_t *g) {

  const mi_node   *x = mi_frame_value(f, "given"), *data = r->d.node, *cols = NULL;
  const char      *text = NULL;
  const int       *rows = r->at;
  mi_formula_err_t err = { 0 };
  memset(g, 0, sizeof(*g));
  if (is_null(x)) return;

  if (x->type == MI_T_FORMULA) {
    mi_formula_t two;
    if (!data) mi_input_error("given", NULL, "`given` is a formula, but `data` is not given.");
    text = x->v.s[0];
    if (!mi_formula_parse(text, &two, &err)) {
      if (two.lhs) mi_input_error("given", NULL, "`given` must be a one-sided formula, such as ~ age + sex.");
      if (names_dot(two.rhs)) cols = NULL;
    }
  }
  else if (x->type == MI_T_STRING && !mi_node_inherits(x, "factor") && !mi_node_attr(x, "dim")) {
    mi_names_t lost = { NULL, 0, 0 };
    if (!data) mi_input_error("given", NULL, "`given` names columns, but `data` is not given.");
    for (size_t k = 0; k < x->n; k++) if (!x->v.s[k] || !mi_data_column(data, x->v.s[k])) mi_names_add(&lost, x->v.s[k] ? x->v.s[k] : "NA");
    if (lost.n) mi_input_error("given", NULL, "`given` names %s, not column%s of `data`.", mi_name_list(lost.s, lost.n), lost.n > 1 ? "s" : "");
    // data[, given]: a name given twice is a column more.
    const char *const *own = mi_make_unique(x->v.s, (int) x->n);
    mi_node           *df  = mi_df_new(r->d.n);
    for (size_t k = 0; k < x->n; k++) mi_df_add(df, own[k], (mi_node *) mi_data_column(data, x->v.s[k]));
    cols = x;
    data = df;
  }
  else {
    mi_data_t      d;
    const mi_node *dim = mi_node_attr(x, "dim");
    if (!mi_node_inherits(x, "data.frame") && !(dim && dim->n == 2))
      mi_input_error("given", NULL, "`given` must be a formula, column names of `data`, or a data frame with one row per sample.");
    if (mi_data_read(x, &d, &err)) mi_formula_raise(&err);
    const char *const *rn = d.rows;
    int               *at;
    if (rn) {
      int bad = 0;
      for (int i = 0; i < d.n; i++) bad |= !rn[i];
      if (!bad) { mi_match_names(rn, d.n, rn, d.n, &at); for (int i = 0; i < d.n; i++) bad |= at[i] != i; }
      if (bad) rn = NULL;
    }
    if (mi_match_rows(ids, n, rn, d.n, "`counts`", "`given`", "row", &at, &err)) mi_formula_raise(&err);
    data = d.node;
    rows = at;
    cols = mi_node_attr(data, "names");
  }

  mi_given_t      des;
  const mi_node  *none = mi_node_new(mi_result_pool(), MI_T_NULL, 0);
  if (mi_given_design(text, data, NULL, rows, n, NULL, &des, &err)) {
    mi_formula_say(&err, "`given`", "given");
    mi_formula_raise(&err);
  }
  g->q     = des.x.p;
  g->x     = des.x.x;
  g->names = des.x.columns;
  if (!g->q) mi_input_error("given", NULL, "`given` has no covariates.");
  mi_formula_t own;
  int          as_given = text && !mi_formula_parse(text, &own, &err) && !names_dot(own.rhs), k = 0;
  mi_node     *lev, *fit = mi_fit_node(mi_result_pool(), &des.frame);
  for (int v = 0; v < des.terms.n_vars; v++) k += des.frame.col[v].category;
  lev = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) k);
  if (k) mi_node_set_attr(mi_result_pool(), lev, "names", mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) k));
  k = 0;
  for (int v = 0; v < des.terms.n_vars; v++) if (des.frame.col[v].category)
    mi_node_set(mi_result_pool(), lev, (size_t) k++, des.terms.vars[v].text, mi_strings(des.frame.col[v].levels, des.frame.col[v].n_levels));
  g->model = mi_list(4, "formula", mi_string(as_given ? text : mi_terms_text(&des.terms, NULL)), "xlevels", lev, "fit", fit ? fit : none,
                     "cols", cols ? mi_result_node(cols) : none);
}

// The rows `keep` of the design, without the columns that the others make.
static void keep_given (given_t *g, const int *keep, int n0, int n) {
  double *z = cells(n, g->q), *one = cells(n, g->q + 1);
  for (int j = 0; j < g->q; j++) for (int i = 0; i < n; i++) z[i + (size_t) j * n] = one[i + (size_t) (j + 1) * n] = g->x[keep[i] + (size_t) j * n0];
  for (int i = 0; i < n; i++) one[i] = 1;
  la_qr_t q;
  la_qr_new(&q, one, n, g->q + 1, 1e-7);
  if (q.rank < g->q + 1) {
    char        *in = (char *) mi_alloc((size_t) g->q + 1, 1);
    const char **lost = (const char **) mi_alloc((size_t) g->q + 1, sizeof(char *));
    int          m = 0, l = 0;
    memset(in, 0, (size_t) g->q + 1);
    for (int k = 0; k < q.rank; k++) if (q.pivot[k] > 0) in[q.pivot[k] - 1] = 1;
    for (int j = 0; j < g->q; j++) {
      if (!in[j]) { lost[l++] = g->names[j]; continue; }
      if (m < j) memmove(z + (size_t) m * n, z + (size_t) j * n, (size_t) n * sizeof(double));
      g->names[m++] = g->names[j];
    }
    mi_warning("Dropped `given` covariate%s %s: linear combination%s of the others.", l > 1 ? "s" : "", mi_name_list(lost, l), l > 1 ? "s" : "");
    g->q = m;
  }
  g->x = z;
}

// cbind(1, Z)
static double *with_one (const given_t *g, int n) {
  double *d = cells(n, g->q + 1);
  for (int i = 0; i < n; i++) d[i] = 1;
  if (g->q) memcpy(d + n, g->x, (size_t) n * (size_t) g->q * sizeof(double));
  return d;
}

// la_logistic_fit(): coefficients and fitted values.
static void logistic (const double *x, int n, int p, const double *y, const double *offset, double *coef, double *mu) {
  la_glm_t g;
  memset(&g, 0, sizeof(g));
  g.family  = &la_binomial_logit;
  g.x       = x;
  g.y       = y;
  g.offset  = offset;
  g.n       = n;
  g.p       = p;
  g.epsilon = 1e-8;
  g.maxit   = 25;
  g.alias   = MI_NA_REAL;
  g.coef    = coef;
  g.mu      = mu;
  g.eta     = doubles((size_t) n);
  int status = la_glm_fit(&g, doubles(la_glm_wlen(n, p)), ints((size_t) p));
  if (status) mi_error("glm.fit: no fit (status %d)", status); // # nocov
}

static void linear (const double *x, int n, int p, const double *y, double *coef, double *resid) {
  la_qr_t q;
  la_qr_new(&q, x, n, p, 1e-7);
  la_lm_fit(&q, y, MI_NA_REAL, coef, doubles((size_t) n), resid, doubles((size_t) n));
}


//======================================================
// Scores of the fits.
//======================================================
// (Scores that are the same but for rounding are tied.)
static void same_scores (double *s, int n) {
  double top = 0;
  for (int i = 0; i < n; i++) if (fabs(s[i]) > top) top = fabs(s[i]);
  mi_snap(s, n, 1e-10 * top, doubles((size_t) n));
}

static double auc (const double *score, const double *y, int n, const int *at) {   // cl_auc(), of the n samples `at`
  double *s = doubles((size_t) n), *r = doubles((size_t) n), sum = 0, n1 = 0, n0 = 0;
  for (int i = 0; i < n; i++) { s[i] = score[at[i]]; n1 += y[at[i]] == 1; n0 += y[at[i]] == 0; }
  if (n1 == 0 || n0 == 0) return MI_NA_REAL;
  same_scores(s, n);
  mi_rank(s, n, MI_TIES_AVERAGE, r, ints(2 * (size_t) n));
  for (int i = 0; i < n; i++) if (y[at[i]] == 1) sum += r[i];
  return (sum - n1 * (n1 + 1) / 2) / (n1 * n0);
}

static double ap (const double *score, const double *y, int n, const int *at) {   // cl_ap()
  double    *s = doubles((size_t) n), *t = doubles((size_t) n);
  mi_curve_t c;
  for (int i = 0; i < n; i++) { s[i] = score[at[i]]; t[i] = y[at[i]]; }
  same_scores(s, n);
  mi_pr_curve(t, s, n, &c);
  return mi_average_precision(&c);
}

static int members (const int *fold, int n, int f, int *at) {
  int m = 0;
  for (int i = 0; i < n; i++) if (fold[i] == f) at[m++] = i;
  return m;
}

// cl_fold_summary(): of the folds' values (K x L), weighted by their sizes.
static void fold_summary (const double *fm, const int *fold, int n, int K, int L, double *mean, double *se) {
  double *w = doubles((size_t) K), *e = doubles((size_t) K);
  memset(w, 0, ((size_t) K + 1) * sizeof(double));
  for (int i = 0; i < n; i++) w[fold[i] - 1]++;
  for (int l = 0; l < L; l++) {
    const double *v = fm + (size_t) l * K;
    mean[l] = mi_weighted_mean(v, w, (size_t) K, 1);
    for (int k = 0; k < K; k++) { double d = v[k] - mean[l]; e[k] = d * d; }
    se[l] = sqrt(mi_weighted_mean(e, w, (size_t) K, 1) / (K - 1));
  }
}

// cl_fold_auc() of one lambda.
static void fold_auc (const double *link, const double *y, const int *fold, int n, int K, double (*fun)(const double *, const double *, int, const int *), double *mean, double *se) {
  double *fm = doubles((size_t) K);
  int    *at = ints((size_t) n);
  for (int k = 0; k < K; k++) { int m = members(fold, n, k + 1, at); fm[k] = fun(link, y, m, at); }
  fold_summary(fm, fold, n, K, 1, mean, se);
}


//======================================================
// The fits: cl_zerosum() and cl_pairwise().
//======================================================
typedef struct {
  int           how, n, p, K, binom, one_se, max_iters, cpus, standardize;
  const double *L, *y;     // n x p, n
  const int    *fold;      // from 1
  given_t       given;
  double        alpha, tol, lmr;   // lmr: NaN for "auto"
  int           n_lambdas, own;    // own: lambda was given
  double       *lambda;
} problem_t;

typedef struct {
  int           nl, sel, n_cov;
  double       *lambda, *beta, *intercept, *cov, *link, *cv_error, *cv_se, *cv_link;   // beta: p x nl; cv_link: n x nl or NULL
  const char  **cov_names, *measure;
  int           n_pairs, *num, *den;
  double       *pair;
} fit_t;

static int constant_y (const problem_t *q) {
  if (q->binom) return 0;
  for (int i = 1; i < q->n; i++) if (q->y[i] != q->y[0]) return 0;
  mi_warning("`y` is constant, so every coefficient is 0.");
  return 1;
}

// Whether an error (or an area) is below another by more than rounding: of two lambdas
// that are as good, the larger is chosen.
static int below (double a, double b, const problem_t *q) {
  double yy = 0;
  if (!q->binom) for (int i = 0; i < q->n; i++) yy += q->y[i] * q->y[i] / q->n;
  return a < b - 1e-11 * fabs(b) - 1e-20 * yy;
}

// The residuals of `y` on the covariates: all 0 where these leave nothing but rounding
// errors, which no feature is there to explain.
static void left_of_y (const problem_t *q, double *res) {
  double r2 = 0, y2 = 0;
  for (int i = 0; i < q->n; i++) { r2 += res[i] * res[i]; y2 += q->y[i] * q->y[i]; }
  if (r2 > 1e-24 * y2) return;
  for (int i = 0; i < q->n; i++) res[i] = 0;
  if (q->given.q) mi_warning("The covariates explain all of `y`, so every coefficient is 0.");
}

static double range_of (const double *x, int n) {
  double lo = x[0], hi = x[0];
  for (int j = 1; j < n; j++) { if (x[j] < lo) lo = x[j]; if (x[j] > hi) hi = x[j]; }
  return hi - lo;
}

// exp(seq(log(lmax), log(lmax * lmr), length.out = n))
static void lambda_path (mi_frame_t *f, problem_t *q, double lmax, double m) {
  double lmr = q->lmr;
  int    n = q->n_lambdas;
  if (!(lmax > 0) || !mi_isfinite(lmax)) lmax = 1; // # nocov
  if (mi_isnan(lmr)) {
    lmr = q->n < m ? 0.01 : 1e-4;
    mi_say_chosen(f, "lambda_min_ratio", mi_text("lambda_min_ratio = %s: %d samples, %s %s coefficients.", mi_format(lmr), q->n, q->n < m ? "fewer than" : "at least", mi_big_number(m)), mi_dbl(lmr));
  }
  double from = log(lmax), to = log(lmax * lmr), by = (to - from) / (n - 1);
  q->lambda = doubles((size_t) n);
  for (int l = 0; l < n; l++) q->lambda[l] = exp(from + l * by);
  // (The ends themselves: exp(log(lmax)) can be a bit below lmax, and then the first fit has a feature.)
  q->lambda[n - 1] = lmax * lmr;
  q->lambda[0]     = lmax;
}

// Each column minus its mean, and the mean of its squares.
static double *centred (const double *x, int n, int p, double *msq) {
  size_t  len = (size_t) n * (size_t) p;
  double *m = doubles((size_t) p), *c = doubles(len), *sq = doubles(len);
  mi_col_sums(x, (size_t) n, (size_t) p, 1, 0, m);
  for (int j = 0; j < p; j++) for (int i = 0; i < n; i++) { size_t e = i + (size_t) j * n; c[e] = x[e] - m[j]; sq[e] = c[e] * c[e]; }
  mi_col_sums(sq, (size_t) n, (size_t) p, 1, 0, msq);
  return c;
}

static double zs_lambda_max (const problem_t *q) {   // cl_zs_lambda_max()
  int     n = q->n, p = q->p;
  double *res = doubles((size_t) n), *g = doubles((size_t) p), *v = doubles((size_t) p), a = q->alpha == 0 ? 0.01 : q->alpha, top = 0;
  if (!q->given.q) { double m = mi_mean(q->y, (size_t) n, 0); for (int i = 0; i < n; i++) res[i] = q->y[i] - m; }
  else if (q->binom) {
    logistic(with_one(&q->given, n), n, q->given.q + 1, q->y, NULL, doubles((size_t) q->given.q + 1), res);
    for (int i = 0; i < n; i++) res[i] = q->y[i] - res[i];
  }
  else linear(with_one(&q->given, n), n, q->given.q + 1, q->y, doubles((size_t) q->given.q + 1), res);
  left_of_y(q, res);
  for (int i = 0; i < n; i++) res[i] /= n;
  la_crossprod(q->L, n, p, res, 1, g);
  for (int j = 0; j < p; j++) v[j] = 1;
  if (q->standardize) { (void) centred(q->L, n, p, v); for (int j = 0; j < p; j++) v[j] = sqrt(v[j]); }
  if (q->how == PLAIN) {
    for (int j = 0; j < p; j++) {
      int differ = 0;
      for (int i = 1; i < n && !differ; i++) differ = q->L[i + (size_t) j * n] != q->L[(size_t) j * n];
      double e = fabs(g[j]) / (a * v[j]);
      if (v[j] > 0 && differ && e > top) top = e;
    }
    return top;
  }
  if (!q->standardize) return range_of(g, p) / (2 * a);
  for (int j = 0; j < p - 1; j++) for (int k = j + 1; k < p; k++) if (v[j] + v[k] > 0) { double e = fabs(g[j] - g[k]) / (a * (v[j] + v[k])); if (e > top) top = e; }
  return top;
}

static void fill (double *x, size_t n, double v) { for (size_t i = 0; i < n; i++) x[i] = v; }

static double *no_folds (int n) { double *x = doubles((size_t) n); fill(x, (size_t) n, MI_NA_REAL); return x; }

static void fit_zerosum (mi_frame_t *f, problem_t *q, fit_t *o) {

  int     n = q->n, p = q->p, z = q->given.q, P = p + z, constant = constant_y(q), nl;
  double *X = cells(n, P), *u = doubles((size_t) P), *v = doubles((size_t) P);
  memcpy(X, q->L, (size_t) n * (size_t) p * sizeof(double));
  if (z) memcpy(X + (size_t) n * (size_t) p, q->given.x, (size_t) n * (size_t) z * sizeof(double));
  for (int j = 0; j < P; j++) { v[j] = j < p; u[j] = q->how == PLAIN || j < p; }
  if (!q->own) lambda_path(f, q, constant ? 1 : zs_lambda_max(q), P);
  nl = q->n_lambdas;

  double *beta = cells(P, nl);
  o->lambda    = q->lambda;
  o->intercept = doubles((size_t) nl);
  o->cv_error  = doubles((size_t) nl);
  o->cv_se     = doubles((size_t) nl);
  o->cv_link   = cells(n, nl);
  if (constant) {
    memset(beta, 0, (size_t) P * (size_t) nl * sizeof(double));
    fill(o->intercept, (size_t) nl, q->y[0]);
    fill(o->cv_error,  (size_t) nl, 0);
    fill(o->cv_se,     (size_t) nl, 0);
    fill(o->cv_link,   (size_t) n * (size_t) nl, q->y[0]);
  }
  else {
    int *one = ints((size_t) n), hit = 0;
    for (int i = 0; i < n; i++) one[i] = 1;
    coda_lasso_in_t in  = { n, P, q->K, nl, X, q->y, q->K >= 2 ? q->fold : one, q->binom, q->alpha, q->lambda, u, v, q->standardize, q->tol, q->max_iters, 1, q->how != PLAIN };
    coda_lasso_t    out = { beta, o->intercept, o->cv_error, o->cv_se, doubles((size_t) nl), cells(q->K + 1, nl), o->cv_link, ints((size_t) q->K + 1), 0 };
    coda_lasso(&in, q->cpus, &out);
    if (out.n_fit < nl) {
      for (int k = 0; k <= q->K; k++) hit |= out.maxit[k] != 0;
      if (out.n_fit < 1) {
        if (hit) mi_input_error("max_iters", NULL, "`max_iters` was reached at the first `lambda`.");
        mi_stop("The fit failed at the first `lambda`."); // # nocov
      }
      mi_warning(hit ? "`max_iters` was reached at lambda %d of %d; the path stops there." : "The fit diverged at lambda %d of %d; the path stops there.", out.n_fit + 1, nl);
      nl = out.n_fit;
    }
  }
  o->nl  = nl;
  o->sel = 0;
  if (q->K >= 2) {
    int low = -1, best = -1;
    for (int l = 0; l < nl; l++) if (!mi_isnan(o->cv_error[l]) && (low < 0 || below(o->cv_error[l], o->cv_error[low], q))) low = l;
    if (low < 0) low = 0; // # nocov
    if (q->one_se) {
      double at = o->cv_error[low] + o->cv_se[low];
      for (int l = 0; l <= low; l++) { double d = fabs(o->cv_error[l] - at); if (!mi_isnan(d) && (best < 0 || below(d, fabs(o->cv_error[best] - at), q))) best = l; }
    }
    o->sel = best < 0 ? low : best;
  }
  else o->cv_error = o->cv_se = no_folds(nl);
  const double *own = beta + (size_t) o->sel * P;
  o->beta = cells(p, nl);
  for (int l = 0; l < nl; l++) memcpy(o->beta + (size_t) l * p, beta + (size_t) l * P, (size_t) p * sizeof(double));
  o->n_cov = z;
  o->cov   = doubles((size_t) z);
  memcpy(o->cov, own + p, (size_t) z * sizeof(double));
  o->cov_names = q->given.names;
  o->link = doubles((size_t) n);
  la_matmul(X, n, P, own, 1, o->link);
  for (int i = 0; i < n; i++) o->link[i] += o->intercept[o->sel];
  o->measure = q->binom ? "deviance" : "mse";
}

static double pw_lambda_max (const problem_t *q, const double *off) {   // cl_pw_lambda_max()
  int     n = q->n, p = q->p;
  double *r = doubles((size_t) n), *g = doubles((size_t) p), *dv = doubles((size_t) p), a = q->alpha > 1e-3 ? q->alpha : 1e-3, top = 0;
  if (q->binom) {
    double b, *one = doubles((size_t) n);
    fill(one, (size_t) n, 1);
    logistic(one, n, 1, q->y, off, &b, doubles((size_t) n));
    for (int i = 0; i < n; i++) r[i] = q->y[i] - mi_plogis(off[i] + b, 0, 1, 1, 0);
  }
  else {
    for (int i = 0; i < n; i++) r[i] = q->y[i] - off[i];
    double m = mi_mean(r, (size_t) n, 0);
    for (int i = 0; i < n; i++) r[i] -= m;
  }
  left_of_y(q, r);
  const double *Lc = centred(q->L, n, p, dv);
  la_crossprod(Lc, n, p, r, 1, g);
  for (int j = 0; j < p; j++) g[j] /= n;
  if (!q->standardize) return range_of(g, p) / a;
  double *cj = doubles((size_t) p);
  for (int j = 0; j < p - 1; j++) {
    int m = p - j - 1;
    la_crossprod(Lc + (size_t) (j + 1) * n, n, m, Lc + (size_t) j * n, 1, cj);
    for (int k = 0; k < m; k++) {
      double d = dv[j] + dv[j + 1 + k] - 2 * (cj[k] / n), sd = d > 1e-12 * (dv[j] + dv[j + 1 + k]) ? sqrt(d) : 0;   // (A constant ratio: coda_lasso_pairwise.c)
      if (sd > 0) { double e = fabs(g[j] - g[j + 1 + k]) / sd; if (e > top) top = e; }
    }
  }
  return top / a;
}

static void fit_pairwise (mi_frame_t *f, problem_t *q, fit_t *o) {

  int     n = q->n, p = q->p, K = q->K, z = q->given.q, nl, nf, *w = ints((size_t) K);
  double *off = doubles((size_t) n);
  fill(off, (size_t) n, 0);
  if (z) {
    const double *D = with_one(&q->given, n);
    o->n_cov     = z + 1;
    o->cov       = doubles((size_t) z + 1);
    o->cov_names = (const char **) mi_alloc((size_t) z + 2, sizeof(char *));
    o->cov_names[0] = "(Intercept)";
    for (int j = 0; j < z; j++) o->cov_names[j + 1] = q->given.names[j];
    if (q->binom) logistic(D, n, z + 1, q->y, NULL, o->cov, doubles((size_t) n));
    else          linear(D, n, z + 1, q->y, o->cov, doubles((size_t) n));
    la_matmul(D, n, z + 1, o->cov, 1, off);
  }
  int constant = constant_y(q);
  if (!q->own) lambda_path(f, q, constant ? 1 : pw_lambda_max(q, off), (double) p * (p - 1) / 2);
  nl = q->n_lambdas;
  o->lambda    = q->lambda;
  o->beta      = cells(p, nl);
  o->intercept = doubles((size_t) nl);
  o->cv_link   = cells(n, nl);
  coda_pairwise_t out;
  memset(&out, 0, sizeof(out));
  out.beta      = o->beta;
  out.intercept = o->intercept;
  out.dev_ratio = doubles((size_t) nl);
  out.cv_link   = o->cv_link;
  out.n_done    = ints((size_t) K + 1);
  out.maxit     = ints((size_t) K + 1);
  if (constant) {
    memset(o->beta, 0, (size_t) p * (size_t) nl * sizeof(double));
    fill(o->intercept, (size_t) nl, q->y[0]);
    fill(o->cv_link,   (size_t) n * (size_t) nl, q->y[0]);
    for (int k = 0; k <= K; k++) { out.n_done[k] = nl; out.maxit[k] = 0; }
  }
  else {
    int *one = ints((size_t) n);
    for (int i = 0; i < n; i++) one[i] = 1;
    coda_pairwise_in_t in = { n, p, K, nl, q->L, q->y, off, K >= 2 ? q->fold : one, q->binom, q->alpha, q->lambda, q->standardize, q->tol, q->max_iters, !q->own };
    coda_lasso_pairwise(&in, q->cpus, &out);
  }
  int hit = 0;
  for (int k = 0; k <= K; k++) hit |= out.maxit[k] > 0;
  if (hit) mi_warning("`max_iters` was reached before convergence; the path stops there.");
  nf = o->nl = out.n_done[K];
  if (nf < 1) mi_input_error("max_iters", NULL, "`max_iters` was reached at the first `lambda`.");

  o->cv_error = no_folds(nf);
  o->cv_se    = no_folds(nf);
  if (K >= 2) {
    enum { MSE, DEVIANCE, AUC };
    static const char *const MEASURE[] = { "mse", "deviance", "auc" };
    int     by = !q->binom ? MSE : n / (double) K < 10 ? DEVIANCE : AUC, *at = ints((size_t) n), low = -1, any = 0;
    double *fm = cells(K, nf), *part = cells(n, nf), *mean = doubles((size_t) nf);
    if (by == DEVIANCE) mi_warning("Fewer than 10 samples per fold: lambda is chosen by the binomial deviance instead of the AUC, as glmnet does.");
    for (int k = 0; k < K; k++) {
      int m = w[k] = members(q->fold, n, k + 1, at);
      for (int l = 0; l < nf; l++) {
        const double *link = o->cv_link + (size_t) l * n;
        if (by == AUC) { fm[k + (size_t) l * K] = auc(link, q->y, m, at); continue; }
        for (int i = 0; i < m; i++) {
          double y = q->y[at[i]], e = y - link[at[i]];
          if (by == MSE) e = e * e;
          else {
            double pp = mi_plogis(link[at[i]], 0, 1, 1, 0);
            if (pp < 1e-5) pp = 1e-5;
            if (pp > 1 - 1e-5) pp = 1 - 1e-5;
            e = -2 * (y * log(pp) + (1 - y) * log(1 - pp));
          }
          part[i + (size_t) l * m] = e;
        }
      }
      if (by != AUC) {
        mi_col_sums(part, (size_t) m, (size_t) nf, 1, 0, mean);
        for (int l = 0; l < nf; l++) fm[k + (size_t) l * K] = mean[l];
      }
    }
    fold_summary(fm, q->fold, n, K, nf, o->cv_error, o->cv_se);
    const double *cvm = o->cv_error, *cvse = o->cv_se;
    for (int l = 0; l < nf; l++) {
      any |= mi_isfinite(cvm[l]);
      if (!mi_isnan(cvm[l]) && (low < 0 || (by == AUC ? below(cvm[low], cvm[l], q) : below(cvm[l], cvm[low], q)))) low = l;
    }
    if (!any) mi_input_error("max_iters", NULL, "`max_iters` was reached in every cross-validation fold before any `lambda` could be compared: raise `max_iters`."); // # nocov
    o->sel = low;
    if (q->one_se) for (int l = 0; l < nf; l++) if (by == AUC ? !below(cvm[l], cvm[low] - cvse[low], q) : !below(cvm[low] + cvse[low], cvm[l], q)) { o->sel = l; break; }
    o->measure = MEASURE[by];
  }
  o->num  = ints(out.n_pairs);
  o->den  = ints(out.n_pairs);
  o->pair = doubles(out.n_pairs);
  for (size_t e = 0; e < out.n_pairs; e++) if (out.pair_l[e] == o->sel + 1) { o->num[o->n_pairs] = out.pair_j[e] - 1; o->den[o->n_pairs] = out.pair_k[e] - 1; o->pair[o->n_pairs++] = out.pair_t[e]; }
  o->link = doubles((size_t) n);
  la_matmul(q->L, n, p, o->beta + (size_t) o->sel * p, 1, o->link);
  for (int i = 0; i < n; i++) o->link[i] = o->link[i] + o->intercept[o->sel] + off[i];
}


//======================================================
// The outcome: `y`, as numbers and as the result keeps it.
//======================================================
static int count_of (const mi_frame_t *f, const char *arg, int lo) {   // cl_count()
  double v;
  if (!mi_one_number(mi_frame_value(f, arg), &v) || !mi_isfinite(v) || floor(v) != v || v < lo)
    mi_input_error(arg, NULL, "`%s` must be a whole number%s.", arg, lo > 0 ? mi_text(" of at least %d", lo) : "");
  return v > INT_MAX ? INT_MAX : (int) v;
}

typedef struct { int binom; double *y; mi_node *shown; int *code; const char *second; } outcome_t;

static void read_y (mi_frame_t *f, const mi_node *yv, int n, outcome_t *o) {
  const mi_node *fam = mi_frame_value(f, "family");
  int            chosen = is_null(fam) || mi_is_auto(fam), family = chosen ? -1 : dt_choice(f, "family", "gaussian binomial");
  mi_factor_t    g;
  o->y    = doubles((size_t) n);
  o->code = ints((size_t) n);
  o->binom = 1;
  if (mi_node_inherits(yv, "factor") || yv->type == MI_T_STRING || yv->type == MI_T_LOGICAL) {
    mi_factor_read(yv, "y", &g);
    if (g.n_levels > 2) mi_input_error("y", NULL, "`y` has %d classes; only two are supported (binomial).", g.n_levels);
    if (g.n_levels < 2) mi_input_error("y", NULL, "`y` must have two classes.");
    if (family == 0) mi_input_error("family", NULL, "`family = 'gaussian'` needs a numeric `y`.");
  }
  else if (mi_is_numeric(yv)) {
    int two[2] = { 0, 0 }, other = 0;
    for (int i = 0; i < n; i++) {
      double v = o->y[i] = yv->type == MI_T_DOUBLE ? yv->v.d[i] : yv->v.i[i];
      if (!mi_isfinite(v)) mi_input_error("y", NULL, "`y` must be finite.");
      if (v == 0 || v == 1) two[(int) v] = 1; else other = 1;
    }
    if (family != 1) {
      o->binom = 0;
      o->shown = mi_numbers(o->y, n, NULL);
    }
    else {
      static const char *LEVELS[] = { "0", "1" };
      if (other) mi_input_error("family", NULL, "`family = 'binomial'` needs `y` of two classes, or 0 and 1.");
      if (!two[0] || !two[1]) mi_input_error("y", NULL, "`y` must have two classes.");
      mi_factor_t own = { n, ints((size_t) n), 2, LEVELS, 0, mi_node_attr(yv, "names"), -1 };
      for (int i = 0; i < n; i++) own.code[i] = (int) o->y[i];
      g = own;
    }
  }
  else mi_input_error("y", NULL, "`y` must be numeric, or a factor, character or logical vector.");
  if (o->binom) {
    for (int i = 0; i < n; i++) { o->code[i] = g.code[i]; o->y[i] = g.code[i]; }
    if (g.na_level >= 0) {
      const char **lev = (const char **) mi_alloc(3, sizeof(char *));
      for (int l = 0; l < 2; l++) lev[l] = l == g.na_level ? NULL : g.levels[l];
      g.levels = lev;
    }
    o->shown  = mi_factor_node(&g);
    o->second = g.levels[1];
  }
  if (chosen)
    mi_say_chosen(f, "family", mi_text("family = %s: %s.", o->binom ? "binomial" : "gaussian", o->binom ? "`y` has two classes" : "`y` is numeric"), mi_string(o->binom ? "binomial" : "gaussian"));
}


//======================================================
// cl_run()
//======================================================
static const mi_node *kept_values (const mi_node *x, const int *keep, int n, int n0) { return !x || n == n0 ? x : mi_take(x, keep, n); }

static mi_node *flags (const int *x, int n) {
  mi_node *v = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) n);
  for (int i = 0; i < n; i++) v->v.i[i] = x[i];
  return v;
}

static mi_node *run (const mi_node *args, const char *fn, int how) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "y", "folds", "given", NULL }, *const FAMILIES[] = { "gaussian", "binomial" }, *const SELECT[] = { "min", "1se" };
  mi_frame_t f;
  mi_dims_t  d;
  problem_t  q;
  fit_t      o;
  double     v;
  memset(&q, 0, sizeof(q));
  memset(&o, 0, sizeof(o));
  mi_frame_begin(&f, fn, args);
  mi_na_rule(&f, COUNTS, VARS, 0);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  mi_check_arg(&f, "seed");
  if (how == PLAIN) {
    mi_check_arg(&f, "norm");
    mi_check_arg(&f, "pseudocount");
    if (f.norm == NORM_CHISQ || f.norm >= NORM_CSS)
      mi_input_error("norm", NULL, "`norm = '%s'` depends on the whole table, so new samples could not be normalized as the training ones; choose another `norm`.", mi_norm_id(f.norm));
  }
  mi_dims_read(&f, &d);
  int n0 = d.n, p = d.p;
  if (n0 < 3) mi_input_error("counts", NULL, "`counts` must have at least three samples.");
  if (p < 2)  mi_input_error("counts", NULL, "`counts` must have at least two features.");
  const char *const *ids = d.samples ? d.samples->v.s : NULL;
  const char       **feats = (const char **) mi_alloc((size_t) p + 1, sizeof(char *));
  for (int j = 0; j < p; j++) feats[j] = d.features ? d.features->v.s[j] : mi_pool_string(mi_result_pool(), mi_text("F%d", j + 1));

  if (!mi_one_number(mi_frame_value(&f, "l1_ratio"), &q.alpha) || !(q.alpha >= 0 && q.alpha <= 1)) mi_input_error("l1_ratio", NULL, "`l1_ratio` must be a number from 0 to 1.");
  q.standardize = mi_flag_arg(&f, "standardize");
  q.one_se      = dt_choice(&f, "select", how == PAIRWISE ? "1se min" : "min 1se") == (how != PAIRWISE);
  if (!mi_one_number(mi_frame_value(&f, "tol"), &q.tol) || !mi_isfinite(q.tol) || q.tol <= 0) mi_input_error("tol", NULL, "`tol` must be a positive number.");
  q.max_iters = count_of(&f, "max_iters", 1);
  q.n_lambdas = mi_at_most(count_of(&f, "n_lambdas", 1), "n_lambdas", 10000);
  const mi_node *lmr = mi_frame_value(&f, "lambda_min_ratio"), *lam = mi_frame_value(&f, "lambda");
  q.lmr = NAN;
  if (!is_null(lmr) && !mi_is_auto(lmr)) {
    if (!mi_one_number(lmr, &v) || !(v > 0 && v < 1)) mi_input_error("lambda_min_ratio", NULL, "`lambda_min_ratio` must be a number between 0 and 1.");
    q.lmr = v;
  }
  if (!is_null(lam)) {
    int ok = mi_is_numeric(lam) && lam->n > 0;
    q.own    = 1;
    q.lambda = doubles(ok ? lam->n : 0);
    double  *x = doubles(ok ? lam->n : 0);
    for (size_t l = 0; ok && l < lam->n; l++) { x[l] = lam->type == MI_T_DOUBLE ? lam->v.d[l] : lam->v.i[l] == MI_NA_INT ? MI_NA_REAL : lam->v.i[l]; ok = mi_isfinite(x[l]) && x[l] >= 0; }
    if (!ok) mi_input_error("lambda", NULL, "`lambda` must be non-negative numbers.");
    int     *at = ints(lam->n);
    mi_key_t key = { x, NULL, 1 };
    q.n_lambdas = (int) lam->n;
    mi_order(&key, 1, q.n_lambdas, at, ints(lam->n));
    for (int l = 0; l < q.n_lambdas; l++) q.lambda[l] = x[at[l]];
  }

  // The outcome, the folds and the covariates, of the samples that have them all.
  mi_rows_t        r;
  mi_formula_err_t err = { 0 };
  const mi_node   *yn = mi_frame_value(&f, "y"), *fn_ = mi_frame_value(&f, "folds"), *yv, *fv = NULL;
  mi_rows_read(&f, ids, n0, &r);
  if (is_null(yn)) mi_input_error("y", NULL, "`y` is required: one value per sample, or a column name of `data`.");
  if (mi_per_sample(yn, "y", &r.d, r.at, ids, n0, "`counts`", &yv, &err)) mi_formula_raise(&err);
  if (!is_null(fn_) && mi_per_sample(fn_, "folds", &r.d, r.at, ids, n0, "`counts`", &fv, &err)) mi_formula_raise(&err);
  read_given(&f, &r, ids, n0, &q.given);
  int *keep = ints((size_t) n0), n = 0, lost = 0, has_given = q.given.q > 0;
  for (int i = 0; i < n0; i++) if (!mi_is_missing(yv, (size_t) i)) keep[n++] = i;
  if (n < n0) mi_warning("Left out %d sample%s whose `y` is NA.", n0 - n, n0 - n == 1 ? "" : "s");
  for (int k = 0; has_given && k < n; k++) {
    int bad = 0;
    for (int j = 0; j < q.given.q && !bad; j++) bad = mi_isnan(q.given.x[keep[k] + (size_t) j * n0]);
    if (bad) lost++; else keep[k - lost] = keep[k];
  }
  if (lost) mi_warning("Left out %d sample%s with NA in `given`.", lost, lost == 1 ? "" : "s");
  n -= lost;
  if (n < 3) mi_input_error(NULL, NULL, "Fewer than three samples are left to fit."); // # nocov
  yv = kept_values(yv, keep, n, n0);
  fv = kept_values(fv, keep, n, n0);
  if (fv && mi_any_missing(fv)) mi_input_error("folds", NULL, "`folds` must not contain NAs."); // # nocov
  const char **sams = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) sams[i] = ids ? ids[keep[i]] : mi_pool_string(mi_result_pool(), mi_text("%d", keep[i] + 1));

  outcome_t y;
  memset(&y, 0, sizeof(y));
  read_y(&f, yv, n, &y);

  int K, *fold = ints((size_t) n);
  if (fv) {
    mi_factor_t b;
    mi_factor_read(fv, "folds", &b);
    if (mi_node_inherits(fv, "factor") && (size_t) b.n_levels < mi_node_attr(fv, "levels")->n) mi_input_error("folds", NULL, "Every fold in `folds` must have samples.");
    K = b.n_levels;
    if (K < 2) mi_input_error("folds", NULL, "`folds` must have at least two folds.");
    for (int i = 0; i < n; i++) fold[i] = b.code[i] + 1;
  }
  else {
    const mi_node *k = mi_frame_value(&f, "n_folds");
    K = is_null(k) || mi_is_auto(k) ? mi_default_folds(&f, 10, y.binom ? y.code : NULL, n, 2, "class") : count_of(&f, "n_folds", 0);
    if (K == 1) K = 0;
    if (K > n) mi_input_error("n_folds", NULL, "`n_folds` (%d) is larger than the number of samples (%d).", K, n);
    memset(fold, 0, ((size_t) n + 1) * sizeof(int));
    if (K >= 2) mi_folds_new(y.binom ? y.code : NULL, n, 2, K, f.seed, fold);
  }
  if (K >= 2) for (int k = 1; k <= K; k++) {
    int m = 0, one[2] = { 0, 0 };
    for (int i = 0; i < n; i++) if (fold[i] != k) { m++; if (y.binom) one[y.code[i]] = 1; }
    if (m < 2) mi_input_error("n_folds", NULL, "Each fold must leave at least two samples to train on.");
    if (y.binom && !(one[0] && one[1])) mi_input_error("n_folds", NULL, "The training samples of fold %d all have one class; use fewer folds.", k);
  }
  else if (!q.own || q.n_lambdas > 1)
    mi_input_error("lambda", NULL, "Choosing `lambda` needs cross-validation (`n_folds` of 2 or more), or give a single `lambda`.");

  // The table: logs of the counts, or the normalized ones.
  double  pc = how == PLAIN ? f.pseudocount : mi_log_pseudocount(&f, mi_frame_value(&f, "pseudocount"), "log-contrast regression", 0);
  double *L0 = cells(n0, p), *L = cells(n, p);
  init_n_ptrs(10);
  ecomatrix_t *em = mi_table_matrix(&f.counts, f.margin);
  int norm = how == PLAIN ? f.norm : NORM_NONE;
  if (norm) normalize(em, norm, f.cpus, pc, NULL);
  ecomatrix_dense(em, 1, norm == NORM_CLR || norm == NORM_LOG ? em->clr_vec : NULL, L0);
  free_all();
  for (int j = 0; j < p; j++) for (int i = 0; i < n; i++) {
    double e = L0[keep[i] + (size_t) j * n0];
    if (how != PLAIN) e = log(e + pc);
    if (!mi_isfinite(e)) {
      if (how == PLAIN) mi_input_error("counts", NULL, "The normalized `counts` contain NA, NaN, or infinite values.");
      mi_stop("The log `counts` contain NA, NaN, or infinite values."); // # nocov
    }
    L[i + (size_t) j * n] = e;
  }
  if (has_given) keep_given(&q.given, keep, n0, n);

  q.how = how; q.n = n; q.p = p; q.K = K; q.binom = y.binom; q.cpus = f.cpus; q.L = L; q.y = y.y; q.fold = fold;
  if (how == PAIRWISE) fit_pairwise(&f, &q, &o); else fit_zerosum(&f, &q, &o);

  // The result.
  int            s = o.sel, nl = o.nl, *in = ints((size_t) p), *count = ints((size_t) nl), m = 0;
  const mi_node *names = mi_strings(feats, p);
  mi_node       *res = mi_df_new(p), *fitted = mi_df_new(n), *path = mi_df_new(nl), *prc = NULL, *perf;
  const double  *beta = o.beta + (size_t) s * p;
  double        *cvl = no_folds(n), *sel = doubles((size_t) nl), any_cv = 0;
  for (int j = 0; j < p; j++) in[j] = beta[j] != 0;
  mi_df_add(res, "feature",     mi_result_node(names));
  mi_df_add(res, "coefficient", mi_numbers(beta, p, NULL));
  mi_df_add(res, "selected",    flags(in, p));
  mi_df_built(res);
  if (K >= 2) memcpy(cvl, o.cv_link + (size_t) s * n, (size_t) n * sizeof(double));
  mi_df_add(fitted, "sample", mi_strings(sams, n));
  mi_df_add(fitted, "link",   mi_numbers(o.link, n, NULL));
  if (y.binom) {
    double *pr = doubles((size_t) n), se[2], at[2];
    int    *all = ints((size_t) n);
    for (int i = 0; i < n; i++) { pr[i] = mi_plogis(o.link[i], 0, 1, 1, 0); all[i] = i; }
    mi_df_add(fitted, "probability", mi_numbers(pr, n, NULL));
    double x[6] = { auc(o.link, y.y, n, all), MI_NA_REAL, MI_NA_REAL, ap(o.link, y.y, n, all), MI_NA_REAL, MI_NA_REAL };
    static const char *const PERF[] = { "auc", "cv_auc", "cv_auc_se", "auprc", "cv_auprc", "cv_auprc_se" };
    if (K >= 2) {
      mi_curve_t c;
      fold_auc(cvl, y.y, fold, n, K, auc, &at[0], &se[0]);
      fold_auc(cvl, y.y, fold, n, K, ap,  &at[1], &se[1]);
      x[1] = at[0]; x[2] = se[0]; x[4] = at[1]; x[5] = se[1];
      double *s = doubles((size_t) n);
      memcpy(s, cvl, (size_t) n * sizeof(double));
      same_scores(s, n);
      mi_pr_curve(y.y, s, n, &c);
      double share = mi_mean(y.y, (size_t) n, 0);
      prc = mi_curves_node(&c, &y.second, 1, "recall", "precision");
      mi_set(prc, "prevalence", mi_named_numbers(&share, &y.second, 1));
    }
    perf = mi_named_numbers(x, PERF, 6);
  }
  else {
    mi_df_built(fitted);
    double x[3] = { 0, MI_NA_REAL, MI_NA_REAL };
    static const char *const PERF[] = { "r_squared", "cv_mse", "cv_mse_se" };
    if (mi_sd(o.link, (size_t) n, 0) > 0) { double c = mi_cor(o.link, y.y, (size_t) n); x[0] = c * c; }
    if (K >= 2) { x[1] = o.cv_error[s]; x[2] = o.cv_se[s]; }
    perf = mi_named_numbers(x, PERF, 3);
  }
  for (int l = 0; l < nl; l++) {
    count[l] = 0;
    for (int j = 0; j < p; j++) count[l] += o.beta[j + (size_t) l * p] != 0;
    sel[l] = count[l];
    any_cv += !mi_isnan(o.cv_error[l]);
  }
  mi_df_add(path, "lambda",     mi_numbers(o.lambda, nl, NULL));
  mi_df_add(path, "cv_error",   mi_numbers(o.cv_error, nl, NULL));
  mi_df_add(path, "cv_se",      mi_numbers(o.cv_se, nl, NULL));
  mi_df_add(path, "n_selected", mi_numbers(sel, nl, NULL));
  mi_df_built(path);

  mi_set(res, "method",      mi_string(fn));
  mi_set(res, "intercept",   mi_dbl(o.intercept[s]));
  mi_set(res, "lambda",      mi_dbl(o.lambda[s]));
  mi_set(res, "select",      mi_string(SELECT[q.one_se]));
  mi_set(res, "family",      mi_string(FAMILIES[y.binom]));
  mi_set(res, "l1_ratio",    mi_dbl(q.alpha));
  if (how == PLAIN) mi_set(res, "norm", mi_string(mi_norm_id(f.norm)));
  mi_set(res, "pseudocount", mi_dbl(pc));
  if (how == PLAIN) mi_set(res, "standardize", mi_flag(q.standardize));
  if (o.n_cov)      mi_set(res, "covariates",  mi_named_numbers(o.cov, o.cov_names, o.n_cov));
  if (K >= 2) {
    mi_set(res, "folds", mi_ints(fold, n));
  }
  mi_set(res, "path",        path);
  if (K >= 2) mi_set(res, "cv_measure", mi_string(o.measure));
  mi_set(res, "coef_path",   mi_named_matrix(o.beta, p, nl, names, NULL));
  mi_set(res, "fitted",      fitted);
  if (K >= 2) mi_set(res, "cv_link", mi_numbers(cvl, n, NULL));
  mi_set(res, "pr",          prc);
  mi_set(res, "performance", perf);
  mi_set(res, "y",           y.shown);
  if (how == PAIRWISE) {
    const char **side[2];
    mi_node     *pairs = mi_df_new(o.n_pairs);
    for (int e = 0; e < 2; e++) {
      side[e] = (const char **) mi_alloc((size_t) o.n_pairs + 1, sizeof(char *));
      for (int k = 0; k < o.n_pairs; k++) side[e][k] = feats[(e ? o.den : o.num)[k]];
      mi_df_add(pairs, e ? "denominator" : "numerator", mi_strings(side[e], o.n_pairs));
    }
    mi_df_add(pairs, "coefficient", mi_numbers(o.pair, o.n_pairs, NULL));
    mi_df_built(pairs);
    mi_set(res, "pairs", pairs);
  }
  if (has_given) mi_set(res, "given_model", q.given.model);
  const char *kind[] = { fn, "model", "features", NULL }, *plots[5];
  static const char *const BASE[] = { "data.frame", NULL };
  plots[m++] = "signature";
  if (nl >= 2)           plots[m++] = "path";
  if (K >= 2 && any_cv)  plots[m++] = "cv";
  if (prc)               plots[m++] = "pr";
  plots[m] = NULL;
  mi_stamp_t st = { kind, BASE, NULL, NULL, plots, how == PLAIN && f.norm ? mi_norm_id(f.norm) : NULL };
  mi_stamp(&f, res, &st);
  return res;
}

static mi_node *run_elastic_net         (const mi_node *args) { return run(args, "elastic_net",         PLAIN); }
static mi_node *run_coda_lasso          (const mi_node *args) { return run(args, "coda_lasso",          ZERO_SUM); }
static mi_node *run_coda_lasso_pairwise (const mi_node *args) { return run(args, "coda_lasso_pairwise", PAIRWISE); }


//======================================================
// The functions.
//======================================================
#define FIRST_ARGS MI_ARG("counts"), MI_ARG("y"), MI_ARG_NULL("data"), MI_ARG_NULL("given"), MI_ARG_STR("family", "auto"), MI_ARG_INT("margin", 1)
#define PATH_ARGS  MI_ARG_NULL("lambda"), MI_ARG_INT("n_lambdas", 100), MI_ARG_STR("lambda_min_ratio", "auto")
#define FOLD_ARGS  MI_ARG_STR("n_folds", "auto"), MI_ARG_NULL("folds")
static const mi_arg_t ARGS_ELASTIC_NET[] = {
  FIRST_ARGS, MI_ARG_STR("norm", "log"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_DBL("l1_ratio", 1), PATH_ARGS, MI_ARG_LGL("standardize", 1), FOLD_ARGS, MI_ARG_CHOICES("select", "min 1se"),
  MI_ARG_DBL("tol", 1e-8), MI_ARG_INT("max_iters", 100000), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_CODA_LASSO[] = {
  FIRST_ARGS, MI_ARG_STR("pseudocount", "auto"), MI_ARG_DBL("l1_ratio", 1), PATH_ARGS, MI_ARG_LGL("standardize", 0), FOLD_ARGS, MI_ARG_CHOICES("select", "min 1se"),
  MI_ARG_DBL("tol", 1e-8), MI_ARG_INT("max_iters", 100), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_CODA_LASSO_PAIRWISE[] = {
  FIRST_ARGS, MI_ARG_STR("pseudocount", "auto"), MI_ARG_DBL("l1_ratio", 0.9), PATH_ARGS, MI_ARG_LGL("standardize", 1), FOLD_ARGS, MI_ARG_CHOICES("select", "1se min"),
  MI_ARG_DBL("tol", 1e-7), MI_ARG_INT("max_iters", 100000), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_LASSO[] = {
  { "elastic_net",         run_elastic_net,         ARGS_ELASTIC_NET },
  { "coda_lasso",          run_coda_lasso,          ARGS_CODA_LASSO },
  { "coda_lasso_pairwise", run_coda_lasso_pairwise, ARGS_CODA_LASSO_PAIRWISE },
  { NULL, NULL, NULL } };

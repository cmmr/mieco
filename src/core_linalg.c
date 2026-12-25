// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// R's way to the core's linear algebra, model fits and searches
// (core/linalg.h): for R/linalg.r, and for the tests that compare them with
// R's own functions (test-core_linalg.r).

#include "mieco.h"
#include "linalg.h"

#define ARG(i) VECTOR_ELT(args, i)
#define NUM(i) REAL(ARG(i))

// A list with names, and matrices for it. Protected by the caller's count.
static SEXP named (int n, const char *const *names) {
  SEXP res = PROTECT(allocVector(VECSXP, n));
  SEXP nm  = PROTECT(allocVector(STRSXP, n));
  for (int i = 0; i < n; i++) SET_STRING_ELT(nm, i, mkChar(names[i]));
  setAttrib(res, R_NamesSymbol, nm);
  UNPROTECT(2);
  return res;
}
static double *put_num (SEXP res, int i, R_xlen_t n) {
  SEXP x = allocVector(REALSXP, n);
  SET_VECTOR_ELT(res, i, x);
  return REAL(x);
}
static double *put_mat (SEXP res, int i, int n, int p) {
  SEXP x = allocMatrix(REALSXP, n, p);
  SET_VECTOR_ELT(res, i, x);
  return REAL(x);
}
static int *put_int (SEXP res, int i, R_xlen_t n) {
  SEXP x = allocVector(INTSXP, n);
  SET_VECTOR_ELT(res, i, x);
  return INTEGER(x);
}

static double *copy_of (SEXP x) {
  size_t  n = (size_t) XLENGTH(x);
  double *y = (double *) R_alloc(n + 1, sizeof(double));
  memcpy(y, REAL(x), n * sizeof(double));
  return y;
}

// The failures that R's own functions word: the same words.
static void stop_on (int status, int at) {
  switch (status) {
    case LA_OK:          return;
    case LA_NOT_FINITE:  error("NA/NaN/Inf in a matrix to decompose");
    case LA_SINGULAR:    error("the matrix is exactly singular (diagonal element %d)", at);
    case LA_RCOND:       error("the system is computationally singular");
    case LA_NOT_POSDEF:  error("the leading minor of order %d is not positive", at);
    default:             error("the iteration did not converge"); // # nocov
  }
}


//======================================================
// qr() and what follows from it. A decomposition is the
// list that qr() returns: qr, rank, qraux, pivot.
//======================================================
static SEXP qr_list (const double *x, int n, int p, double tol) {
  static const char *const names[] = { "qr", "rank", "qraux", "pivot" };
  SEXP    res = PROTECT(named(4, names));
  la_qr_t q;
  q.n     = n;
  q.p     = p;
  q.qr    = put_mat(res, 0, n, p);
  int *rank = put_int(res, 1, 1);
  q.qraux = put_num(res, 2, p);
  q.pivot = put_int(res, 3, p);
  memcpy(q.qr, x, (size_t) n * p * sizeof(double));
  stop_on(la_qr(&q, tol, (double *) R_alloc(la_qr_wlen(p) + 1, sizeof(double))), 0);
  *rank = q.rank;
  for (int j = 0; j < p; j++) q.pivot[j]++;
  UNPROTECT(1);
  return res;
}

static la_qr_t qr_of (SEXP list) {
  la_qr_t q;
  q.n     = nrows(VECTOR_ELT(list, 0));
  q.p     = ncols(VECTOR_ELT(list, 0));
  q.rank  = INTEGER(VECTOR_ELT(list, 1))[0];
  q.qr    = REAL(VECTOR_ELT(list, 0));
  q.qraux = REAL(VECTOR_ELT(list, 2));
  q.pivot = (int *) R_alloc((size_t) q.p + 1, sizeof(int));
  for (int j = 0; j < q.p; j++) q.pivot[j] = INTEGER(VECTOR_ELT(list, 3))[j] - 1;
  return q;
}

static SEXP fn_qr (SEXP args) {
  return qr_list(NUM(0), nrows(ARG(0)), ncols(ARG(0)), asReal(ARG(1)));
}

static SEXP fn_rank (SEXP args) {
  la_qr_t q;
  stop_on(la_qr_new(&q, NUM(0), nrows(ARG(0)), ncols(ARG(0)), asReal(ARG(1))), 0);
  return ScalarInteger(q.rank);
}

// qr_y(list, y (a matrix), what): 0 coef, 1 qty, 2 qy, 3 resid, 4 fitted.
static SEXP fn_qr_y (SEXP args) {
  la_qr_t q    = qr_of(ARG(0));
  int     m    = ncols(ARG(1)), what = asInteger(ARG(2)), n = q.n;
  SEXP    res  = PROTECT(allocMatrix(REALSXP, what ? n : q.p, m));
  double *tmp  = (double *) R_alloc((size_t) n + 1, sizeof(double));
  for (int j = 0; j < m; j++) {
    const double *y   = NUM(1) + (size_t) n * j;
    double       *out = REAL(res) + (size_t) nrows(res) * j;
    double       *use = what == 1 || what == 2 ? out : tmp;
    memcpy(use, y, (size_t) n * sizeof(double));
    if (what == 0) { stop_on(la_qr_coef(&q, tmp, NA_REAL, out), 0); continue; }
    if (what == 2) la_qr_qy(&q, q.rank, out);
    else           la_qr_qty(&q, q.rank, use);
    if (what == 3) la_qr_resid(&q, tmp, out, NULL);
    if (what == 4) la_qr_resid(&q, tmp, NULL, out);
  }
  UNPROTECT(1);
  return res;
}

static SEXP fn_qr_q (SEXP args) {
  la_qr_t q   = qr_of(ARG(0));
  SEXP    res = PROTECT(allocMatrix(REALSXP, q.n, asInteger(ARG(1))));
  la_qr_q(&q, ncols(res), REAL(res));
  UNPROTECT(1);
  return res;
}

static SEXP fn_qr_r (SEXP args) {
  la_qr_t q   = qr_of(ARG(0));
  SEXP    res = PROTECT(allocMatrix(REALSXP, asInteger(ARG(1)), asInteger(ARG(2))));
  la_qr_r(&q, nrows(res), ncols(res), REAL(res));
  UNPROTECT(1);
  return res;
}

static SEXP fn_lm_fit (SEXP args) {
  static const char *const names[] = { "coefficients", "residuals", "effects", "rank", "fitted.values", "qr" };
  int  n = nrows(ARG(0)), p = ncols(ARG(0));
  SEXP res = PROTECT(named(6, names));
  SET_VECTOR_ELT(res, 5, qr_list(NUM(0), n, p, asReal(ARG(2))));
  la_qr_t q = qr_of(VECTOR_ELT(res, 5));
  double *coef = put_num(res, 0, p), *resid = put_num(res, 1, n), *effects = put_num(res, 2, n);
  double *fitted = put_num(res, 4, n);
  put_int(res, 3, 1)[0] = q.rank;
  stop_on(la_lm_fit(&q, NUM(1), NA_REAL, coef, effects, resid, fitted), 0);
  UNPROTECT(1);
  return res;
}


//======================================================
// Products, chol(), solve(), eigen(), svd().
//======================================================
static SEXP fn_matmul (SEXP args) {
  int  how = asInteger(ARG(2)), an = nrows(ARG(0)), ap = ncols(ARG(0)), bn = nrows(ARG(1)), bp = ncols(ARG(1));
  SEXP res = PROTECT(allocMatrix(REALSXP, how == 1 ? ap : an, how == 2 ? bn : bp));
  if (how == 0) la_matmul(NUM(0), an, ap, NUM(1), bp, REAL(res));
  if (how == 1) la_crossprod(NUM(0), an, ap, NUM(1), bp, REAL(res));
  if (how == 2) la_tcrossprod(NUM(0), an, ap, NUM(1), bn, REAL(res));
  UNPROTECT(1);
  return res;
}

static SEXP fn_chol (SEXP args) {
  SEXP res = PROTECT(duplicate(ARG(0)));
  int  at  = 0, status = la_chol(REAL(res), nrows(res), &at);
  stop_on(status, at);
  UNPROTECT(1);
  return res;
}

static SEXP fn_chol2inv (SEXP args) {
  int  k = asInteger(ARG(1)), at = 0;
  SEXP res = PROTECT(allocMatrix(REALSXP, k, k));
  int  status = la_chol2inv(NUM(0), nrows(ARG(0)), k, REAL(res), &at);
  stop_on(status, at);
  UNPROTECT(1);
  return res;
}

// backsolve(r, x, k, upper, transpose), x with k rows.
static SEXP fn_backsolve (SEXP args) {
  SEXP res = PROTECT(duplicate(ARG(1)));
  int  at  = 0;
  int  status = la_backsolve(NUM(0), nrows(ARG(0)), asInteger(ARG(2)), REAL(res), nrows(res), ncols(res),
                             asLogical(ARG(3)), asLogical(ARG(4)), &at);
  stop_on(status, at);
  UNPROTECT(1);
  return res;
}

// solve(a, b, tol), b a matrix. The result's "rcond" is the estimate, and
// a status other than LA_OK is returned as an integer: solve_status.
static SEXP fn_solve (SEXP args) {
  static const char *const names[] = { "x", "rcond", "status", "at" };
  int  n = nrows(ARG(0)), at = 0;
  SEXP res = PROTECT(named(4, names));
  SET_VECTOR_ELT(res, 0, duplicate(ARG(1)));
  double *rc = put_num(res, 1, 1);
  int    *st = put_int(res, 2, 1);
  *rc = NA_REAL;
  *st = la_solve(copy_of(ARG(0)), n, REAL(VECTOR_ELT(res, 0)), ncols(ARG(1)), asReal(ARG(2)), rc,
                 (double *) R_alloc(4 * (size_t) n + 1, sizeof(double)),
                 (int *) R_alloc(2 * (size_t) n + 1, sizeof(int)), &at);
  put_int(res, 3, 1)[0] = at;
  UNPROTECT(1);
  return res;
}

static SEXP fn_eigenvalues (SEXP args) {
  int  n = nrows(ARG(0));
  SEXP res = PROTECT(allocVector(REALSXP, n));
  stop_on(la_eigenvalues(copy_of(ARG(0)), n, REAL(res),
                         (double *) R_alloc(la_eigenvalues_wlen(n), sizeof(double))), 0);
  UNPROTECT(1);
  return res;
}

static SEXP fn_eigen (SEXP args) {
  static const char *const names[] = { "values", "vectors" };
  int     n = nrows(ARG(0));
  SEXP    res = PROTECT(named(2, names));
  double *values = put_num(res, 0, n), *vectors = put_mat(res, 1, n, n);
  stop_on(la_eigen(NUM(0), n, values, vectors,
                   (double *) R_alloc((size_t) n * n + 2 * (size_t) n + 1, sizeof(double))), 0);
  UNPROTECT(1);
  return res;
}

static SEXP fn_svd (SEXP args) {
  static const char *const names[] = { "d", "u", "v" };
  int     n = nrows(ARG(0)), p = ncols(ARG(0)), m = n < p ? n : p;
  SEXP    res = PROTECT(named(3, names));
  double *d = put_num(res, 0, m), *u = put_mat(res, 1, n, m), *v = put_mat(res, 2, p, m);
  stop_on(la_svd(NUM(0), n, p, d, u, v), 0);
  UNPROTECT(1);
  return res;
}

static SEXP fn_sum (SEXP args) { return ScalarReal(la_sum(NUM(0), (size_t) XLENGTH(ARG(0)))); }


//======================================================
// glm.fit(): x, y, weights, offset, start (each of the
// last three may be NULL), epsilon, maxit, family (0
// binomial, 1 Gamma with the identity link).
//======================================================
static SEXP fn_glm (SEXP args) {
  static const char *const names[] = {
    "status", "coefficients", "fitted.values", "linear.predictors", "residuals", "weights",
    "deviance", "iter", "converged", "boundary", "rank", "non_integer", "fitted_01", "effective_qr", "pivot" };
  int      n = nrows(ARG(0)), p = ncols(ARG(0));
  SEXP     res = PROTECT(named(15, names));
  la_glm_t g;
  memset(&g, 0, sizeof g);
  g.family  = asInteger(ARG(7)) ? &la_gamma_identity : &la_binomial_logit;
  g.x       = NUM(0);
  g.y       = NUM(1);
  g.weights = isNull(ARG(2)) ? NULL : NUM(2);
  g.offset  = isNull(ARG(3)) ? NULL : NUM(3);
  g.start   = isNull(ARG(4)) ? NULL : NUM(4);
  g.epsilon = asReal(ARG(5));
  g.maxit   = asInteger(ARG(6));
  g.n       = n;
  g.p       = p;
  g.alias   = NA_REAL;
  g.coef    = put_num(res, 1, p);
  g.mu      = put_num(res, 2, n);
  g.eta     = put_num(res, 3, n);
  g.resid   = put_num(res, 4, n);
  g.w       = put_num(res, 5, n);
  int status = la_glm_fit(&g, (double *) R_alloc(la_glm_wlen(n, p), sizeof(double)),
                          (int *) R_alloc((size_t) p + 1, sizeof(int)));
  put_int(res, 0, 1)[0] = status;
  put_num(res, 6, 1)[0] = g.deviance;
  const int ints[] = { g.iter, g.converged, g.boundary, g.rank, g.non_integer, g.fitted_01 };
  for (int i = 0; i < 6; i++) put_int(res, 7 + i, 1)[0] = ints[i];
  if (status == LA_OK) {
    double *a = put_mat(res, 13, g.qr.n, p);
    memcpy(a, g.qr.qr, (size_t) g.qr.n * p * sizeof(double));
    int *pv = put_int(res, 14, p);
    for (int j = 0; j < p; j++) pv[j] = g.qr.pivot[j] + 1;
  }
  UNPROTECT(1);
  return res;
}


//======================================================
// uniroot(f, lower, upper, f_lower, f_upper, tol,
// maxiter) and optimize(f, lower, upper, tol), f an R
// function.
//======================================================
static double call_r (double x, void *ctx) {
  SEXP arg = PROTECT(ScalarReal(x));
  SEXP cl  = PROTECT(lang2((SEXP) ctx, arg));
  double y = asReal(eval(cl, R_GlobalEnv));
  UNPROTECT(2);
  return y;
}

static SEXP fn_uniroot (SEXP args) {
  static const char *const names[] = { "root", "iter", "estim.prec" };
  la_root_t r;
  la_uniroot(call_r, (void *) ARG(0), asReal(ARG(1)), asReal(ARG(2)), asReal(ARG(3)), asReal(ARG(4)),
             asReal(ARG(5)), asInteger(ARG(6)), &r);
  SEXP res = PROTECT(named(3, names));
  put_num(res, 0, 1)[0] = r.root;
  put_int(res, 1, 1)[0] = r.iter;
  put_num(res, 2, 1)[0] = r.estim_prec;
  UNPROTECT(1);
  return res;
}

static SEXP fn_optimize (SEXP args) {
  return ScalarReal(la_optimize(call_r, (void *) ARG(0), asReal(ARG(1)), asReal(ARG(2)), asReal(ARG(3))));
}


static const struct { const char *name; SEXP (*f)(SEXP); } FNS[] = {
  { "qr", fn_qr }, { "rank", fn_rank }, { "qr_y", fn_qr_y }, { "qr_q", fn_qr_q }, { "qr_r", fn_qr_r },
  { "lm_fit", fn_lm_fit }, { "matmul", fn_matmul }, { "chol", fn_chol }, { "chol2inv", fn_chol2inv },
  { "backsolve", fn_backsolve }, { "solve", fn_solve }, { "eigenvalues", fn_eigenvalues },
  { "eigen", fn_eigen }, { "svd", fn_svd }, { "sum", fn_sum }, { "glm", fn_glm },
  { "uniroot", fn_uniroot }, { "optimize", fn_optimize } };

// sexp_fn: one of the names above. sexp_args: a list of its arguments,
// numbers as doubles.
SEXP C_core_linalg(SEXP sexp_fn, SEXP sexp_args) {
  const char *fn = CHAR(asChar(sexp_fn));
  for (size_t i = 0; i < sizeof FNS / sizeof FNS[0]; i++)
    if (strcmp(fn, FNS[i].name) == 0) return FNS[i].f(sexp_args);
  error("core_linalg: no function '%s'", fn); // # nocov
  return R_NilValue;                          // # nocov
}

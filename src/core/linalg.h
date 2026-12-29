// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Linear algebra, model fits and one-dimensional searches, as R's functions
// of the same names give them, for every binding (plans/core_linalg.md has
// what each was written from and how close it is to R's).
//
// Matrices are column-major with no gap between columns, unless a leading
// dimension is asked for. Nothing here has state. The functions that take
// scratch from the caller, or none, allocate nothing and raise nothing, so
// worker threads may call them; those marked (main thread) use mi_alloc().
// A function that can fail returns LA_OK or one of the codes below: the
// caller words the error.
//
// The arithmetic is that of the reference BLAS (every sum in order, in
// doubles, no fused multiply-add), whatever BLAS R itself runs on. R's own
// results are the same bits where it uses the reference BLAS on x86-64, and
// differ in the last bits elsewhere: the core's are the definition.

#ifndef MIECO_LINALG_H
#define MIECO_LINALG_H

#include "mieco_core.h"

#define LA_OK          0
#define LA_SINGULAR    1   // Exactly singular: a zero on the diagonal.
#define LA_RCOND       2   // Singular to working precision (solve()'s tol).
#define LA_NOT_POSDEF  3   // chol(): a leading minor isn't positive.
#define LA_NO_CONV     4   // An iteration that should end did not.
#define LA_NOT_FINITE  5   // A NaN or infinite value in the input.


/* --- linalg_qr.c: qr(), lm.fit() ------------------------------------------ */

// qr(x)'s components, for an n x p matrix.
typedef struct {
  int     n, p, rank;
  double *qr;       // n x p: R above the diagonal, the reflections below.
  double *qraux;    // p
  int    *pivot;    // p: the columns of x in qr's order, from 0.
} la_qr_t;

// qr(x, tol): x is in q->qr, and replaced; n, p and the arrays are set by
// the caller. `work`: p doubles.
int    la_qr(la_qr_t *q, double tol, double *work);
size_t la_qr_wlen(int p);

// The same, of a copy of x, with everything from mi_alloc() (main thread).
int    la_qr_new(la_qr_t *q, const double *x, int n, int p, double tol);

// Q'y and Q y, each in place, for a y of n. `k` reflections: q->rank for
// qr.qty() and qr.qy().
void   la_qr_qty(const la_qr_t *q, int k, double *y);
void   la_qr_qy(const la_qr_t *q, int k, double *y);
void   la_qr_qy_cols(const la_qr_t *q, int k, int cols, double *Y);   // Of each column of Y (n x cols).

// qr.coef(q, y): p coefficients in x's column order, those of the aliased
// columns `alias` (R: NA_real_). `qty` (n): y on entry, Q'y on return.
int    la_qr_coef(const la_qr_t *q, double *qty, double alias, double *coef);
int    la_qr_back(const la_qr_t *q, const double *qty, double alias, double *coef);   // Its second half: from Q'y.

// qr.resid(q, y), qr.fitted(q, y), from Q'y (qty, n), either NULL.
void   la_qr_resid(const la_qr_t *q, const double *qty, double *resid, double *fitted);

// The first `m` columns of qr.Q(q) (n x m; m <= n: qr.Q(complete = TRUE)
// has n); the k x p' leading block of qr.R(q) with zeros below the
// diagonal, for k and p' as the caller has them.
void   la_qr_q(const la_qr_t *q, int m, double *Q);
void   la_qr_r(const la_qr_t *q, int k, int cols, double *R);

// lm.fit(x, y) for one response (`resid` and `fitted` may be NULL); lm.wfit() is that of sqrt(w) x and
// sqrt(w) y, residuals divided by sqrt(w). The decomposition is the
// caller's (la_qr() with tol 1e-7).
int    la_lm_fit(const la_qr_t *q, const double *y, double alias, double *coef,
                 double *effects, double *resid, double *fitted);


/* --- linalg_solve.c: products, chol(), chol2inv(), solve(), eigen(values) - */

// C = A B, A' B, A B' (`C`: rows of the first by columns of the second).
void   la_matmul(const double *A, int n, int k, const double *B, int m, double *C);
void   la_crossprod(const double *A, int k, int n, const double *B, int m, double *C);
void   la_tcrossprod(const double *A, int n, int k, const double *B, int m, double *C);

// backsolve(r, x, k, upper.tri, transpose), in x (ldx rows, nrhs columns).
// *at: the first zero on the diagonal (from 1), when LA_SINGULAR.
int    la_backsolve(const double *r, int ldr, int k, double *x, int ldx, int nrhs,
                    int upper, int transpose, int *at);

// chol(a), in place: R of a = R'R, from a's upper triangle; zeros below.
// *at: the order of the first minor that isn't positive (LA_NOT_POSDEF).
int    la_chol(double *a, int n, int *at);

// chol2inv(r): (R'R)^-1 of the leading k x k block of r (ldr rows), k x k.
int    la_chol2inv(const double *r, int ldr, int k, double *out, int *at);

// solve(a, b): b (n x nrhs) is replaced by a^-1 b, and a is used up. `tol`
// as solve()'s (.Machine$double.eps); 0 skips the estimate of the condition
// number. *rcond (or NULL) gets that estimate. `work`: 4 n doubles;
// `iwork`: 2 n. *at: the zero pivot (LA_SINGULAR).
int    la_solve(double *a, int n, double *b, int nrhs, double tol, double *rcond,
                double *work, int *iwork, int *at);

// solve(a) into inv, a kept (main thread).
int    la_inverse(const double *a, int n, double tol, double *inv, double *rcond, int *at);

// eigen(a, symmetric = TRUE, only.values = TRUE)$values, from a's lower
// triangle, which is overwritten. `work`: la_eigenvalues_wlen(n) doubles.
int    la_eigenvalues(double *a, int n, double *values, double *work);
size_t la_eigenvalues_wlen(int n);


/* --- linalg_eigen.c: eigen() and svd() with vectors ----------------------- */

// eigen(a, symmetric = TRUE): values, decreasing, and unit vectors (n x n),
// each with the sign that la_sign() gives it, which LAPACK's (R's) don't
// have. `work`: n * n + 2 n doubles.
int    la_eigen(const double *a, int n, double *values, double *vectors, double *work);

// svd(x): d (min(n, p), decreasing), u (n x min) and v (p x min), either
// NULL. Signs by la_sign() of v's columns. (Main thread.)
int    la_svd(const double *x, int n, int p, double *d, double *u, double *v);

// -1 if x's first element within 1e-8 (relative) of the largest in
// magnitude is negative, else 1: the sign that makes it positive.
double la_sign(const double *x, int n);


/* --- linalg_glm.c: glm.fit() ---------------------------------------------- */

typedef struct {
  double (*linkinv)(double eta);
  double (*mu_eta)(double eta);
  double (*variance)(double mu);
  double (*linkfun)(double mu);
  // One unit's deviance, 2 w (...).
  double (*dev_resid)(double y, double mu, double w);
  // The starting value of mu.
  double (*mustart)(double y, double w);
  int    (*valid_mu)(double mu);   // NULL: every one is.
  int    binomial;                 // 1: the checks of counts and of probabilities
} la_family_t;

extern const la_family_t la_binomial_logit;   // binomial()
extern const la_family_t la_gamma_identity;   // Gamma(link = "identity")

typedef struct {

  // In. Any of these but x, y and family may be NULL or 0.
  const la_family_t *family;
  const double *x;          // n x p
  const double *y;          // n
  const double *weights;    // n: prior weights (1)
  const double *offset;     // n
  const double *start;      // p: starting coefficients
  int     n, p;
  double  epsilon;          // glm.control()'s (0: 1e-8)
  int     maxit;            // (0: 25)
  double  alias;            // What an aliased column's coefficient is.
  double  both;             // Binomial, no prior weights or offset: each sample stands for two more
                            // of this weight, a success and a failure (0: not), in the same row.

  // Out: arrays of the caller's, NULL for those not wanted but coef, mu,
  // and eta.
  double *coef;             // p
  double *mu, *eta;         // n: fitted.values, linear.predictors
  double *resid;            // n: the working residuals
  double *w;                // n: the working weights of the last fit
  double  deviance;
  int     iter, converged, boundary, rank;
  int     non_integer;      // R's "non-integer #successes in a binomial glm!"
  int     fitted_01;        // "fitted probabilities numerically 0 or 1 occurred"
  la_qr_t qr;               // Of the last weighted design (in `work`).
} la_glm_t;

#define LA_GLM_NO_START 10   // No valid starting values (R: "cannot find valid starting values").
#define LA_GLM_NO_OBS   11   // "no observations informative at iteration".
#define LA_GLM_START    12   // The first step has no valid fit, and nothing to go back to.
#define LA_GLM_VAR      13   // NAs or 0s in V(mu)
#define LA_GLM_RANK     14   // More coefficients than usable samples.

int    la_glm_fit(la_glm_t *g, double *work, int *iwork);
size_t la_glm_wlen(int n, int p);     // doubles; and p ints


/* --- root_min.c: uniroot(), optimize() ------------------------------------ */

typedef double (*la_fn1_t)(double x, void *ctx);

typedef struct {
  double root;
  double estim_prec;   // The width of the last interval.
  int    iter;         // -1 where maxiter was reached.
} la_root_t;

// uniroot(f, c(lower, upper), f.lower, f.upper, tol, maxiter), whose f.root
// is f(root). f_lower and f_upper must have opposite signs (or be 0).
void   la_uniroot(la_fn1_t f, void *ctx, double lower, double upper,
                  double f_lower, double f_upper, double tol, int maxiter, la_root_t *out);

// optimize(f, c(lower, upper), tol)'s $minimum, whose $objective is f of it.
// For a maximum, give -f.
double la_optimize(la_fn1_t f, void *ctx, double lower, double upper, double tol);

#endif

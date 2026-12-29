// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Least squares fits of one design to many responses (features), for
// alpha_lm() and da_lm() (alpha_tests.c), and planned for linda(),
// fastancom() and dirmult_lm(): a pivoted Householder QR of the design,
// once, and per feature the coefficients, the residual sum of squares, and
// classical, HC0 or HC3 standard errors.
// Features with missing values (NaN) get their own QR of the design's rows
// that they were observed in (a "masked" design), as lm() with na.omit.
//
// The QR is the core's one, la_qr() (linalg_qr.c), with lm()'s rule: a
// column whose norm, after the reflections so far, is below `tol` (1e-7, as
// lm()) times its original norm is moved to the end and left out of the fit
// (aliased: lm()'s NA coefficients).
//
// No BLAS: plain loops in a fixed order, so that worker threads can call
// every function here, and results are the same for any number of them.

#include "feature_lm.h"
#include "linalg.h"


//======================================================
// Workspace: doubles (and p ints) for an n x p design.
//======================================================
size_t flm_doubles(int n, int p, int want_q1) {
  size_t np = (size_t) n * p;
  size_t sz = np + (size_t) p + (size_t) p * p + la_qr_wlen(p);
  if (want_q1) sz += np + (size_t) n;
  return sz;
}


void flm_init(flm_t *q, double *mem, int *imem, int n, int p, int want_q1) {
  size_t np = (size_t) n * p;
  q->n     = n;
  q->p     = p;
  q->rank  = 0;
  q->a     = mem;           mem += np;
  q->qraux = mem;           mem += p;
  q->rinv  = mem;           mem += (size_t) p * p;
  q->work  = mem;           mem += la_qr_wlen(p);
  q->q1    = NULL;
  q->h     = NULL;
  if (want_q1) {
    q->q1 = mem;            mem += np;
    q->h  = mem;
  }
  q->pivot = imem;
}


// The same decomposition, for linalg_qr.c's functions.
static la_qr_t qr_of (const flm_t *q) {
  la_qr_t d = { q->n, q->p, q->rank, q->a, q->qraux, q->pivot };
  return d;
}


//======================================================
// The QR of rows `rows` (n of them; NULL: the first n)
// of the design X (ldx rows, p columns, column-major). A
// design with a missing or infinite value has rank 0.
//======================================================
void flm_decompose(
    flm_t *q, const double *X, int ldx, const int *rows, int n, int p, double tol ) {

  q->n = n;
  q->p = p;

  for (int j = 0; j < p; j++) {
    const double *x = X + (size_t) ldx * j;
    double       *c = q->a + (size_t) n * j;
    if (rows) for (int i = 0; i < n; i++) c[i] = x[rows[i]];
    else      memcpy(c, x, (size_t) n * sizeof(double));
    q->pivot[j] = j;
  }

  la_qr_t d = qr_of(q);
  la_qr(&d, tol, q->work);
  int rank = q->rank = d.rank;

  // R's inverse (upper triangular, rank x rank, in p x p).
  for (int j = 0; j < rank; j++) {
    double *r = q->rinv + (size_t) p * j;
    for (int i = 0; i < p; i++) r[i] = i == j;
  }
  int at;
  la_backsolve(q->a, n, rank, q->rinv, p, rank, 1, 0, &at);

  // Q's first rank columns and the leverages, for HC standard errors.
  if (q->q1) {
    la_qr_q(&d, rank, q->q1);
    for (int i = 0; i < n; i++) {
      double s = 0;
      for (int k = 0; k < rank; k++) { double v = q->q1[i + (size_t) n * k]; s += v * v; }
      q->h[i] = s;
    }
  }
}


//======================================================
// Q'y (n), the coefficients (p, in the design's column
// order, NaN where aliased), and the residual sum of
// squares, for a response y of the decomposed rows. One
// that is fitted exactly has a sum of 0: its residuals
// are the rounding errors of y (1e-32 of its squares),
// which have a variance, and a logarithm, all the same. As
// flm_resid(), it changes nothing of q's: threads can
// share it.
//======================================================
#define FLM_EXACT 1e-26

void flm_fit(const flm_t *q, const double *y, double *qty, double *coef, double *rss) {

  la_qr_t d = qr_of(q);
  memcpy(qty, y, (size_t) q->n * sizeof(double));
  la_qr_qty(&d, q->rank, qty);

  mi_sum_t ss = { 0, 0 };
  double   fitted = 0;
  for (int i = 0; i < q->rank; i++) fitted += qty[i] * qty[i];
  for (int i = q->rank; i < q->n; i++) mi_sum_add(&ss, qty[i] * qty[i]);
  *rss = mi_sum_get(ss);
  if (*rss <= FLM_EXACT * fitted) {
    // (And so have the effects that are as small: over a variance of 0 they would be infinite.)
    *rss = 0;
    for (int i = 0; i < q->n; i++) if (i >= q->rank || qty[i] * qty[i] <= FLM_EXACT * fitted) qty[i] = 0;
  }
  la_qr_back(&d, qty, NAN, coef);
}


//======================================================
// The residuals (n): Q (0, (Q'y)[rank + 1:n]), from flm_fit()'s
// Q'y.
//======================================================
void flm_resid(const flm_t *q, const double *qty, double *resid) {
  la_qr_t d = qr_of(q);
  la_qr_resid(&d, qty, resid, NULL);
}


//======================================================
// Standard errors (p, NaN where aliased or without
// residual degrees of freedom): se_type 0 classical,
// 1 HC0, 2 HC3 (these need q1). `resid` (n) gets the
// residuals for HC0 / HC3.
//======================================================
void flm_se(
    const flm_t *q, const double *y, const double *qty, double rss,
    int se_type, double *se, double *resid ) {

  (void) y;
  int n = q->n, p = q->p, rank = q->rank;
  const double *ri = q->rinv;

  for (int j = 0; j < p; j++) se[j] = NAN;
  if (n - rank <= 0 && se_type == 0) return;

  if (se_type == 0) {
    double s2 = rss / (n - rank);
    for (int k = 0; k < rank; k++) {
      double s = 0;
      for (int m = k; m < rank; m++) { double v = ri[k + (size_t) p * m]; s += v * v; }
      se[q->pivot[k]] = sqrt(s2 * s);
    }
    return;
  }

  flm_resid(q, qty, resid);

  // Var(b_k) = sum_j A_kj^2 w_j, A = R^-1 Q1'.
  for (int k = 0; k < rank; k++) {
    mi_sum_t v = { 0, 0 };
    for (int j = 0; j < n; j++) {
      double akj = 0;
      for (int m = k; m < rank; m++)
        akj += ri[k + (size_t) p * m] * q->q1[j + (size_t) n * m];
      double e = resid[j];
      double w = e * e;
      if (se_type == 2) { double d = 1 - q->h[j]; w /= d * d; }
      mi_sum_add(&v, akj * akj * w);
    }
    se[q->pivot[k]] = sqrt(mi_sum_get(v));
  }
}


//======================================================
// For the tests of the kernel: the fit of each column of Y
// (n x m, NaN for missing) to X (n x p). Fills s_coef and
// s_se (m x p), s_rss and s_rank (m), and s_resid (n x m,
// NaN where missing; HC only).
//======================================================
void feature_lm_fits(
    int n, int p, int m, const double *X, const double *Y, double tol, int se_type,
    double *s_coef, double *s_se, double *s_rss, int *s_rank, double *s_resid ) {

  double *mem  = (double *) mi_alloc(flm_doubles(n, p, se_type > 0), sizeof(double));
  int    *imem = (int *)    mi_alloc((size_t) p + 1, sizeof(int));
  int    *rows = (int *)    mi_alloc((size_t) n + 1, sizeof(int));
  double *yo   = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  double *qty  = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  double *res  = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  double *coef = (double *) mi_alloc((size_t) p + 1, sizeof(double));
  double *se   = (double *) mi_alloc((size_t) p + 1, sizeof(double));

  flm_t q;
  flm_init(&q, mem, imem, n, p, se_type > 0);

  for (int c = 0; c < m; c++) {
    const double *y = Y + (size_t) n * c;
    int n_obs = 0;
    for (int i = 0; i < n; i++) if (!mi_isnan(y[i])) { rows[n_obs] = i; yo[n_obs++] = y[i]; }

    flm_decompose(&q, X, n, rows, n_obs, p, tol);
    double rss;
    flm_fit(&q, yo, qty, coef, &rss);
    flm_se(&q, yo, qty, rss, se_type, se, res);

    for (int j = 0; j < p; j++) {
      s_coef[c + (size_t) m * j] = coef[j];
      s_se[c + (size_t) m * j]   = se[j];
    }
    s_rss[c]     = rss;
    s_rank[c] = q.rank;
    double *r = s_resid + (size_t) n * c;
    for (int i = 0; i < n; i++) r[i] = NAN;
    if (se_type > 0) for (int i = 0; i < n_obs; i++) r[rows[i]] = res[i];
  }
}

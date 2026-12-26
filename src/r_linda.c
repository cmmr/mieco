// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/linda.c.

#include "mieco.h"
#include "linda.h"


// Returns list(depth (the totals), depth_w (winsorized totals), min_nz (per
// feature, Inf if none), n_zero (per feature, after winsorization)). Totals of counts are exact (whole numbers).
SEXP C_linda_prep(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_is_count, SEXP sexp_outlier_pct,
    SEXP sexp_n_threads ) {

  int    is_count = asLogical(sexp_is_count);
  double pct      = asReal(sexp_outlier_pct);
  int    n_thr    = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;

  const char *nms[] = { "depth", "depth_w", "min_nz", "n_zero", "" };
  SEXP result  = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_depth = allocVector(REALSXP, n); SET_VECTOR_ELT(result, 0, s_depth);
  SEXP s_dw    = allocVector(REALSXP, n); SET_VECTOR_ELT(result, 1, s_dw);
  SEXP s_mn    = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 2, s_mn);
  SEXP s_nz    = allocVector(INTSXP, D);  SET_VECTOR_ELT(result, 3, s_nz);

  linda_prep(
    &tab, is_count, pct, n_thr, REAL(s_depth), REAL(s_dw), REAL(s_mn), INTEGER(s_nz) );

  UNPROTECT(1);
  return result;
}


// Returns list(coef, se (D x P), rss, mean (each feature's mean centred
// log2 value), rank (of the design)). With `groups` (1-based group codes,
// or NULL), each feature gets a random-intercept model (feature_lmm.c)
// instead, and the list adds df (D x P, Satterthwaite's), theta and vcov
// (D x P x P); rss is then the residual standard deviation.
SEXP C_linda_fit(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_is_count, SEXP sexp_outlier_pct,
    SEXP sexp_depth, SEXP sexp_depth_w, SEXP sexp_zero_mode, SEXP sexp_pc,
    SEXP sexp_X, SEXP sexp_tol, SEXP sexp_groups, SEXP sexp_n_threads ) {

  int    is_count = asLogical(sexp_is_count);
  double pct      = asReal(sexp_outlier_pct);
  int    zmode    = asInteger(sexp_zero_mode);
  double pc       = asReal(sexp_pc);
  double tol      = asReal(sexp_tol);
  int    n_thr    = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;

  SEXP dims = getAttrib(sexp_X, R_DimSymbol);
  if (INTEGER(dims)[0] != n) error("The design must have one row per sample.");  // # nocov
  int P = INTEGER(dims)[1];

  int mixed = !isNull(sexp_groups);
  const char *nms[] = { "coef", "se", "rss", "mean", "rank", "df", "theta", "vcov", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_coef = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 0, s_coef);
  SEXP s_se   = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 1, s_se);
  SEXP s_rss  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 2, s_rss);
  SEXP s_mean = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 3, s_mean);

  double *df = NULL, *theta = NULL, *vcov = NULL;
  if (mixed) {
    SEXP s_df = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 5, s_df);
    SEXP s_th = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 6, s_th);
    SEXP s_vc = PROTECT(allocVector(REALSXP, (R_xlen_t) D * P * P));
    SEXP dim  = PROTECT(allocVector(INTSXP, 3));
    INTEGER(dim)[0] = D; INTEGER(dim)[1] = P; INTEGER(dim)[2] = P;
    setAttrib(s_vc, R_DimSymbol, dim);
    SET_VECTOR_ELT(result, 7, s_vc);
    UNPROTECT(2);
    df    = REAL(s_df);
    theta = REAL(s_th);
    vcov  = REAL(s_vc);
  }

  int rank = linda_fit(
    &tab, is_count, pct, REAL(sexp_depth), REAL(sexp_depth_w), zmode, pc,
    REAL(sexp_X), P, tol, mixed ? INTEGER(sexp_groups) : NULL, n_thr,
    REAL(s_coef), REAL(s_se), REAL(s_rss), REAL(s_mean), df, theta, vcov );
  SET_VECTOR_ELT(result, 4, ScalarInteger(rank));

  UNPROTECT(1);
  return result;
}


//======================================================
// The mode of each column of B (D x P) by the mean shift
// algorithm with a Gaussian kernel: from start[j], with
// bandwidth h[j], x <- sum w b / sum w, w = exp(-((x -
// b) / h)^2 / 2), until a step is smaller than
// tol |x| (then the point before it is the mode) or
// max_iters steps. NaN coefficients are left out.
// Returns list(mode, n_iters).
//======================================================
SEXP C_linda_mode(SEXP sexp_B, SEXP sexp_start, SEXP sexp_h, SEXP sexp_tol, SEXP sexp_max_iters) {

  int D = nrows(sexp_B), P = ncols(sexp_B);
  double tol   = asReal(sexp_tol);
  int    max_i = asInteger(sexp_max_iters);

  const char *nms[] = { "mode", "n_iters", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_mode = allocVector(REALSXP, P); SET_VECTOR_ELT(result, 0, s_mode);
  SEXP s_it   = allocVector(INTSXP, P);  SET_VECTOR_ELT(result, 1, s_it);

  linda_mode(
    REAL(sexp_B), D, P, REAL(sexp_start), REAL(sexp_h), tol, max_i,
    REAL(s_mode), INTEGER(s_it) );

  UNPROTECT(1);
  return result;
}


// The steps around the fits, by number: 0, the shorth of x; 1, the least p-value
// of all but the first coefficient of y on x; 2, the modes of x's columns.
SEXP C_linda_steps(SEXP sexp_step, SEXP sexp_x, SEXP sexp_y) {
  int step = asInteger(sexp_step), m = LENGTH(sexp_x);
  if (step == 0) {
    double *x = (double *) R_alloc((size_t) m + 1, sizeof(double));
    if (m) memcpy(x, REAL(sexp_x), (size_t) m * sizeof(double));
    return ScalarReal(linda_shorth(x, m));
  }
  if (step == 1) return ScalarReal(linda_lm_least_p(REAL(sexp_x), REAL(sexp_y), nrows(sexp_x), ncols(sexp_x)));
  SEXP out = PROTECT(allocVector(REALSXP, ncols(sexp_x)));
  linda_modes(REAL(sexp_x), nrows(sexp_x), ncols(sexp_x), REAL(out));
  UNPROTECT(1);
  return out;
}

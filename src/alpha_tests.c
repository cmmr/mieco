// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/alpha_tests.c.

#include "mieco.h"
#include "alpha_tests.h"


//======================================================
// R interface. x: n x m values (NaN missing). codes:
// each sample's group, 1..G (0 or NA: left out).
// Returns list(n (m x G), rank_sum (m x G), ties (m)).
//======================================================
SEXP C_alpha_ranks(SEXP sexp_x, SEXP sexp_codes, SEXP sexp_G, SEXP sexp_n_threads) {

  int n = nrows(sexp_x), m = ncols(sexp_x), G = asInteger(sexp_G);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (LENGTH(sexp_codes) != n) error("`codes` must have one value per sample.");  // # nocov

  const char *nms[] = { "n", "rank_sum", "ties", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SET_VECTOR_ELT(result, 0, allocMatrix(REALSXP, m, G));
  SET_VECTOR_ELT(result, 1, allocMatrix(REALSXP, m, G));
  SET_VECTOR_ELT(result, 2, allocVector(REALSXP, m));

  alpha_ranks(
    n, m, REAL(sexp_x), INTEGER(sexp_codes), G, n_thr,
    REAL(VECTOR_ELT(result, 0)), REAL(VECTOR_ELT(result, 1)), REAL(VECTOR_ELT(result, 2)) );

  UNPROTECT(1);
  return result;
}


//======================================================
// R interface. x: n x m values (NaN missing). side: each
// sample's side, 1, 2, or 0 (left out). k: m x 2 ranks
// (1-based) of the interval's ends among each metric's
// differences, or NaN. Returns an m x 3 matrix: the
// median difference, and the differences of ranks k.
//======================================================
SEXP C_alpha_hl(SEXP sexp_x, SEXP sexp_side, SEXP sexp_k, SEXP sexp_n_threads) {

  int n = nrows(sexp_x), m = ncols(sexp_x);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (LENGTH(sexp_side) != n) error("`side` must have one value per sample.");  // # nocov

  SEXP result = PROTECT(allocMatrix(REALSXP, m, 3));

  alpha_hl(n, m, REAL(sexp_x), INTEGER(sexp_side), REAL(sexp_k), n_thr, REAL(result));

  UNPROTECT(1);
  return result;
}


//======================================================
// R interface. x: n x m values (NaN missing). i1, i2:
// the samples (0-based) of each pair. k: m x 2 ranks
// (1-based) of the interval's ends among each metric's
// Walsh averages, or NaN. Returns an m x 3 matrix: the
// pseudo-median, and the Walsh averages of ranks k.
//======================================================
SEXP C_paired_hl(SEXP sexp_x, SEXP sexp_i1, SEXP sexp_i2, SEXP sexp_k, SEXP sexp_n_threads) {

  int n = nrows(sexp_x), m = ncols(sexp_x);
  int P = LENGTH(sexp_i1);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  SEXP result = PROTECT(allocMatrix(REALSXP, m, 3));

  paired_hl(
    n, m, REAL(sexp_x), P, INTEGER(sexp_i1), INTEGER(sexp_i2), REAL(sexp_k), n_thr,
    REAL(result) );

  UNPROTECT(1);
  return result;
}


//======================================================
// R interface. X: n x p design; Y: n x m (NaN missing),
// or a counts table as list(counts, margin, norm,
// pseudocount) (ysrc_init()). Returns list(coef (m x p),
// effects (m x p: Q'y of each estimable column, by
// design column), xtxi (m x p x p), rss, rank, n, mean
// (of the observed values; m each)); NaN where aliased.
//======================================================
SEXP C_alpha_lm(SEXP sexp_X, SEXP sexp_Y, SEXP sexp_tol, SEXP sexp_n_threads) {

  int n = nrows(sexp_X), p = ncols(sexp_X);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  ysrc_t src;
  ysrc_init(sexp_Y, n_thr, &src);
  int m = src.m;
  if (src.n != n) error("`Y` must have a row per sample.");  // # nocov

  const char *nms[] = { "coef", "effects", "xtxi", "rss", "rank", "n", "mean", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SET_VECTOR_ELT(result, 0, allocMatrix(REALSXP, m, p));
  SET_VECTOR_ELT(result, 1, allocMatrix(REALSXP, m, p));
  SEXP s_vc = allocVector(REALSXP, (R_xlen_t) m * p * p);
  SET_VECTOR_ELT(result, 2, s_vc);
  SEXP dim  = PROTECT(allocVector(INTSXP, 3));
  INTEGER(dim)[0] = m; INTEGER(dim)[1] = p; INTEGER(dim)[2] = p;
  setAttrib(s_vc, R_DimSymbol, dim);
  SET_VECTOR_ELT(result, 3, allocVector(REALSXP, m));
  SET_VECTOR_ELT(result, 4, allocVector(INTSXP, m));
  SET_VECTOR_ELT(result, 5, allocVector(INTSXP, m));
  SET_VECTOR_ELT(result, 6, allocVector(REALSXP, m));

  alpha_lm_result_t res = {
    REAL(VECTOR_ELT(result, 0)), REAL(VECTOR_ELT(result, 1)), REAL(s_vc),
    REAL(VECTOR_ELT(result, 3)), INTEGER(VECTOR_ELT(result, 4)),
    INTEGER(VECTOR_ELT(result, 5)), REAL(VECTOR_ELT(result, 6)) };

  alpha_lm_fits(&src, p, REAL(sexp_X), asReal(sexp_tol), n_thr, &res);

  UNPROTECT(2);
  return result;
}


// An m x p x p array, as list element `i` of `result`.
static double *amm_array (SEXP result, int i, int m, int p) {
  SEXP a   = PROTECT(allocVector(REALSXP, (R_xlen_t) m * p * p));
  SEXP dim = PROTECT(allocVector(INTSXP, 3));
  INTEGER(dim)[0] = m; INTEGER(dim)[1] = p; INTEGER(dim)[2] = p;
  setAttrib(a, R_DimSymbol, dim);
  SET_VECTOR_ELT(result, i, a);
  UNPROTECT(2);
  return REAL(a);
}


//======================================================
// R interface. X: n x p design (full rank); Y: n x m
// (NaN missing); groups: each sample's random-intercept
// group, 1..J. Y may be a counts table, as for
// C_alpha_lm(). reml: TRUE for REML, FALSE for maximum
// likelihood. Each metric is fitted to its observed
// rows (and their groups). Returns list(coef, df (m x p:
// Satterthwaite's, per coefficient), vcov, dvdt (m x p x
// p: Var(b) and its derivative in theta), amat (m x 3:
// 2 Hess^-1 in (theta, sigma), as tt, ts, ss), theta,
// sigma, n, n_groups, mean, deviance (the REML criterion
// or -2 log-likelihood), deviance0 (the same without the
// random intercept) (m each)).
//======================================================
SEXP C_alpha_lmm(SEXP sexp_X, SEXP sexp_Y, SEXP sexp_groups, SEXP sexp_reml, SEXP sexp_n_threads) {

  int n = nrows(sexp_X), p = ncols(sexp_X);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  ysrc_t src;
  ysrc_init(sexp_Y, n_thr, &src);
  int m = src.m;
  if (src.n != n || LENGTH(sexp_groups) != n) error("Dimensions don't match.");  // # nocov

  const char *nms[] = { "coef", "df", "vcov", "dvdt", "amat", "theta", "sigma", "n", "n_groups", "mean",
                        "deviance", "deviance0", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SET_VECTOR_ELT(result, 0, allocMatrix(REALSXP, m, p));
  SET_VECTOR_ELT(result, 1, allocMatrix(REALSXP, m, p));
  double *vcov = amm_array(result, 2, m, p);
  double *dvdt = amm_array(result, 3, m, p);
  SET_VECTOR_ELT(result, 4, allocMatrix(REALSXP, m, 3));
  SET_VECTOR_ELT(result, 5, allocVector(REALSXP, m));
  SET_VECTOR_ELT(result, 6, allocVector(REALSXP, m));
  SET_VECTOR_ELT(result, 7, allocVector(INTSXP, m));
  SET_VECTOR_ELT(result, 8, allocVector(INTSXP, m));
  SET_VECTOR_ELT(result, 9, allocVector(REALSXP, m));
  SET_VECTOR_ELT(result, 10, allocVector(REALSXP, m));
  SET_VECTOR_ELT(result, 11, allocVector(REALSXP, m));

  alpha_lmm_result_t res = {
    REAL(VECTOR_ELT(result, 0)), REAL(VECTOR_ELT(result, 1)), vcov, dvdt,
    REAL(VECTOR_ELT(result, 4)), REAL(VECTOR_ELT(result, 5)), REAL(VECTOR_ELT(result, 6)),
    INTEGER(VECTOR_ELT(result, 7)), INTEGER(VECTOR_ELT(result, 8)),
    REAL(VECTOR_ELT(result, 9)), REAL(VECTOR_ELT(result, 10)), REAL(VECTOR_ELT(result, 11)) };

  alpha_lmm_fits(
    &src, p, REAL(sexp_X), INTEGER(sexp_groups), asLogical(sexp_reml) != FALSE, n_thr, &res );

  UNPROTECT(1);
  return result;
}


//======================================================
// R interface. x: n x m (NaN missing); y: n (NaN
// missing); spearman: TRUE to correlate average ranks.
// Returns list(n, r) (m each).
//======================================================
SEXP C_alpha_cor(SEXP sexp_x, SEXP sexp_y, SEXP sexp_spearman, SEXP sexp_n_threads) {

  int n = nrows(sexp_x), m = ncols(sexp_x);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (LENGTH(sexp_y) != n) error("`y` must have one value per sample.");  // # nocov

  const char *nms[] = { "n", "r", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SET_VECTOR_ELT(result, 0, allocVector(INTSXP, m));
  SET_VECTOR_ELT(result, 1, allocVector(REALSXP, m));

  alpha_cor_fits(
    n, m, REAL(sexp_x), REAL(sexp_y), asLogical(sexp_spearman) == TRUE, n_thr,
    INTEGER(VECTOR_ELT(result, 0)), REAL(VECTOR_ELT(result, 1)) );

  UNPROTECT(1);
  return result;
}

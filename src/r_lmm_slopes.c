// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/lmm_slopes.c.

#include "mieco.h"
#include "lmm_slopes.h"


// A REALSXP array of dims d (nd of them), as list element i of result.
static double *als_array (SEXP result, int i, const int *d, int nd) {
  R_xlen_t len = 1;
  for (int a = 0; a < nd; a++) len *= d[a];
  SEXP x   = PROTECT(allocVector(REALSXP, len));
  SEXP dim = PROTECT(allocVector(INTSXP, nd));
  for (int a = 0; a < nd; a++) INTEGER(dim)[a] = d[a];
  setAttrib(x, R_DimSymbol, dim);
  SET_VECTOR_ELT(result, i, x);
  UNPROTECT(2);
  return REAL(x);
}


//======================================================
// R interface. X: n x p design (full rank); Y: n x m
// (NaN missing), or a counts table as for C_alpha_lm();
// groups: each sample's subject, 1..J; Z: n x q, the
// random columns (the first all ones); diag: TRUE for
// `||`; theta: NULL to fit, or m x Kt (lme4's theta) to
// evaluate there (for the tests); reml: TRUE for REML,
// FALSE for maximum likelihood. Each metric is fitted
// to its observed rows. Returns list(coef (m x p), vcov,
// vcov_adj (m x p x p: Phi, Kenward-Roger's Phi_A),
// kr_p (m x p x p x K: Phi P_k Phi), kr_w (m x K x K: W),
// theta (m x Kt), psi (m x q x q: Var(u_j)), sigma,
// deviance (REMLcrit, or -2 log-likelihood), singular,
// n, n_groups, mean). The Kenward-Roger pieces are NaN
// for ML fits.
//======================================================
SEXP C_alpha_lmm_slopes(SEXP sexp_X, SEXP sexp_Y, SEXP sexp_groups, SEXP sexp_Z,
                        SEXP sexp_diag, SEXP sexp_theta, SEXP sexp_reml, SEXP sexp_n_threads) {

  int n = nrows(sexp_X), p = ncols(sexp_X), q = ncols(sexp_Z);
  int diag = asLogical(sexp_diag) == TRUE;
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (q < 1 || q > LS_QMAX || nrows(sexp_Z) != n) error("`Z` must have 1 to 4 columns, a row per sample.");  // # nocov
  ysrc_t src;
  ysrc_init(sexp_Y, n_thr, &src);
  int m = src.m;
  if (src.n != n || LENGTH(sexp_groups) != n) error("Dimensions don't match.");  // # nocov

  // Entries of theta: L's lower triangle, or its diagonal.
  int Kt = diag ? q : q * (q + 1) / 2;
  int K  = Kt + 1;
  if (!isNull(sexp_theta) && (nrows(sexp_theta) != m || ncols(sexp_theta) != Kt))
    error("`theta` must be m x %d.", Kt);  // # nocov

  const char *nms[] = { "coef", "vcov", "vcov_adj", "kr_p", "kr_w", "theta", "psi", "sigma",
                        "deviance", "singular", "n", "n_groups", "mean", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  int d2[2] = { m, p }, d3[3] = { m, p, p }, d4[4] = { m, p, p, K }, dw[3] = { m, K, K },
      dt[2] = { m, Kt }, dq[3] = { m, q, q };
  lmm_slopes_result_t res;
  res.coef     = als_array(result, 0, d2, 2);
  res.vcov     = als_array(result, 1, d3, 3);
  res.vcov_adj = als_array(result, 2, d3, 3);
  res.kr_p     = als_array(result, 3, d4, 4);
  res.kr_w     = als_array(result, 4, dw, 3);
  res.theta    = als_array(result, 5, dt, 2);
  res.psi      = als_array(result, 6, dq, 3);
  SET_VECTOR_ELT(result, 7,  allocVector(REALSXP, m));
  SET_VECTOR_ELT(result, 8,  allocVector(REALSXP, m));
  SET_VECTOR_ELT(result, 9,  allocVector(LGLSXP, m));
  SET_VECTOR_ELT(result, 10, allocVector(INTSXP, m));
  SET_VECTOR_ELT(result, 11, allocVector(INTSXP, m));
  SET_VECTOR_ELT(result, 12, allocVector(REALSXP, m));

  res.sigma    = REAL(VECTOR_ELT(result, 7));
  res.deviance = REAL(VECTOR_ELT(result, 8));
  res.singular = LOGICAL(VECTOR_ELT(result, 9));
  res.n        = INTEGER(VECTOR_ELT(result, 10));
  res.n_groups = INTEGER(VECTOR_ELT(result, 11));
  res.mean     = REAL(VECTOR_ELT(result, 12));

  lmm_slopes(
    &src, p, REAL(sexp_X), INTEGER(sexp_groups), q, REAL(sexp_Z), diag,
    isNull(sexp_theta) ? NULL : REAL(sexp_theta), asLogical(sexp_reml) != FALSE,
    n_thr, &res );

  UNPROTECT(1);
  return result;
}

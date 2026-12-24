// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/feature_lmm.c.

#include "mieco.h"
#include "feature_lmm.h"


//======================================================
// R interface, for the tests and linda()'s adaptive
// choice: each column of Y (n x m) fitted to X (n x p)
// with random intercepts by `groups` (1-based codes),
// at the REML estimates, or at `theta` (one per column)
// if not NULL. Returns list(coef, se, df (m x p),
// theta, sigma, vcov (m x p x p), deviance).
//======================================================
SEXP C_feature_lmm(SEXP sexp_X, SEXP sexp_Y, SEXP sexp_groups, SEXP sexp_theta) {

  int n = nrows(sexp_X), p = ncols(sexp_X), m = ncols(sexp_Y);

  const char *nms[] = { "coef", "se", "df", "theta", "sigma", "vcov", "deviance", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_coef = allocMatrix(REALSXP, m, p); SET_VECTOR_ELT(result, 0, s_coef);
  SEXP s_se   = allocMatrix(REALSXP, m, p); SET_VECTOR_ELT(result, 1, s_se);
  SEXP s_df   = allocMatrix(REALSXP, m, p); SET_VECTOR_ELT(result, 2, s_df);
  SEXP s_th   = allocVector(REALSXP, m);    SET_VECTOR_ELT(result, 3, s_th);
  SEXP s_sg   = allocVector(REALSXP, m);    SET_VECTOR_ELT(result, 4, s_sg);
  SEXP s_vc   = PROTECT(allocVector(REALSXP, (R_xlen_t) m * p * p));
  SEXP dim    = PROTECT(allocVector(INTSXP, 3));
  INTEGER(dim)[0] = m; INTEGER(dim)[1] = p; INTEGER(dim)[2] = p;
  setAttrib(s_vc, R_DimSymbol, dim);
  SET_VECTOR_ELT(result, 5, s_vc);
  SEXP s_dev  = allocVector(REALSXP, m);    SET_VECTOR_ELT(result, 6, s_dev);

  feature_lmm_fits(
    n, p, m, REAL(sexp_X), REAL(sexp_Y), INTEGER(sexp_groups),
    isNull(sexp_theta) ? NULL : REAL(sexp_theta),
    REAL(s_coef), REAL(s_se), REAL(s_df), REAL(s_th), REAL(s_sg), REAL(s_vc), REAL(s_dev) );

  UNPROTECT(3);
  return result;
}

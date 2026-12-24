// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/feature_lm.c.

#include "mieco.h"
#include "feature_lm.h"


//======================================================
// R interface, for the tests of the kernel: the fit of
// each column of Y (n x m, NaN for missing) to X (n x p).
// Returns list(coef, se (m x p), rss, rank, resid (n x m,
// NaN where missing; HC only)).
//======================================================
SEXP C_feature_lm(SEXP sexp_X, SEXP sexp_Y, SEXP sexp_tol, SEXP sexp_se_type) {

  int n = nrows(sexp_X), p = ncols(sexp_X), m = ncols(sexp_Y);
  double tol     = asReal(sexp_tol);
  int    se_type = asInteger(sexp_se_type);

  const char *nms[] = { "coef", "se", "rss", "rank", "resid", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_coef  = allocMatrix(REALSXP, m, p); SET_VECTOR_ELT(result, 0, s_coef);
  SEXP s_se    = allocMatrix(REALSXP, m, p); SET_VECTOR_ELT(result, 1, s_se);
  SEXP s_rss   = allocVector(REALSXP, m);    SET_VECTOR_ELT(result, 2, s_rss);
  SEXP s_rank  = allocVector(INTSXP, m);     SET_VECTOR_ELT(result, 3, s_rank);
  SEXP s_resid = allocMatrix(REALSXP, n, m); SET_VECTOR_ELT(result, 4, s_resid);

  feature_lm_fits(
    n, p, m, REAL(sexp_X), REAL(sexp_Y), tol, se_type,
    REAL(s_coef), REAL(s_se), REAL(s_rss), INTEGER(s_rank), REAL(s_resid) );

  UNPROTECT(1);
  return result;
}

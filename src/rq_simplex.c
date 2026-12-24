// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/rq_simplex.c.

#include "mieco.h"
#include "rq_simplex.h"


//======================================================
// R interface (for tests): coefficients at each tau
// (p x K), warm-started from the previous tau's vertex.
//======================================================
SEXP C_rq_simplex (SEXP sexp_X, SEXP sexp_y, SEXP sexp_taus, SEXP sexp_lam, SEXP sexp_warm) {
  int warm = asLogical(sexp_warm);
  int n = INTEGER(getAttrib(sexp_X, R_DimSymbol))[0];
  int p = INTEGER(getAttrib(sexp_X, R_DimSymbol))[1];
  int K = LENGTH(sexp_taus);
  const double *lam = isNull(sexp_lam) ? NULL : REAL(sexp_lam);
  SEXP res   = PROTECT(allocMatrix(REALSXP, p, K));
  SEXP steps = PROTECT(allocVector(INTSXP, K));
  rqs_path(n, p, REAL(sexp_X), REAL(sexp_y), K, REAL(sexp_taus), lam, warm,
           REAL(res), INTEGER(steps));
  setAttrib(res, install("steps"), steps);
  UNPROTECT(2);
  return res;
}

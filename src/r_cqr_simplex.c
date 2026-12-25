// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/cqr_simplex.c.

#include "mieco.h"


// R interface (for tests): c(beta, b) and the steps.
SEXP C_cqr_composite (SEXP sexp_Z, SEXP sexp_W, SEXP sexp_taus, SEXP sexp_lambda) {
  int n = INTEGER(getAttrib(sexp_Z, R_DimSymbol))[0];
  int p = INTEGER(getAttrib(sexp_Z, R_DimSymbol))[1];
  int K = LENGTH(sexp_taus);
  double *work  = (double *) R_alloc(cqr_work_doubles(n, p, K), sizeof(double));
  int    *iwork = (int *)    R_alloc(cqr_work_ints(n, p, K), sizeof(int));
  SEXP res = PROTECT(allocVector(REALSXP, p + K));
  int st = cqr_fit_composite(n, p, REAL(sexp_Z), REAL(sexp_W), K, REAL(sexp_taus),
                             asReal(sexp_lambda), REAL(res), work, iwork);
  SEXP steps = PROTECT(ScalarInteger(st));
  setAttrib(res, install("steps"), steps);
  UNPROTECT(2);
  return res;
}

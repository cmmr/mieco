// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/lowess.c.

#include "mieco.h"


// R entry, for the tests: lowess() of x (sorted) and y.
SEXP C_lowess (SEXP sexp_x, SEXP sexp_y, SEXP sexp_f, SEXP sexp_iter, SEXP sexp_delta) {
  int n = length(sexp_x);
  SEXP ys = PROTECT(allocVector(REALSXP, n));
  double *buf = (double *) R_alloc((size_t) 4 * n + 1, sizeof(double));
  lowess(REAL(sexp_x), REAL(sexp_y), n, asReal(sexp_f), asInteger(sexp_iter),
         asReal(sexp_delta), REAL(ys), buf, buf + n, buf + 2 * (size_t) n);
  UNPROTECT(1);
  return ys;
}

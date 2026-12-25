// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The M-step of ancombc()'s bias EM (core/ancombc.h), for the tests that
// check its maximum (test-core_ancombc.r).

#include "mieco.h"
#include "ancombc.h"

// sexp_var, sexp_sq, sexp_resp: doubles of one length. sexp_x0: the starts.
SEXP C_core_ancombc_kappa (SEXP sexp_var, SEXP sexp_sq, SEXP sexp_resp, SEXP sexp_x0) {
  int  n   = LENGTH(sexp_x0);
  SEXP res = PROTECT(allocVector(REALSXP, n));
  for (int i = 0; i < n; i++)
    REAL(res)[i] = ancombc_kappa(
      REAL(sexp_var), REAL(sexp_sq), REAL(sexp_resp), LENGTH(sexp_var), REAL(sexp_x0)[i] );
  UNPROTECT(1);
  return res;
}

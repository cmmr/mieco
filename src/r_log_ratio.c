// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/log_ratio.c.

#include "mieco.h"
#include "log_ratio.h"


//======================================================
// R interface for log_ratio(). sexp_num and sexp_den:
// the 0-based features of each side, increasing.
//======================================================
SEXP C_log_ratio(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_num,
    SEXP sexp_den, SEXP sexp_pseudocount ) {

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  SEXP result = PROTECT(allocVector(REALSXP, em->n_samples));

  log_ratio(
    em, INTEGER(sexp_num), length(sexp_num), INTEGER(sexp_den), length(sexp_den),
    asReal(sexp_pseudocount), REAL(result) );

  free_all();
  UNPROTECT(1);
  return result;
}


//======================================================
// R interface for balance(). sexp_feat and sexp_coef:
// the basis row's non-zero entries (0-based features,
// increasing, and their values), as ilr_basis()'s CSR.
//======================================================
SEXP C_balance(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_feat,
    SEXP sexp_coef, SEXP sexp_pseudocount ) {

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  SEXP result = PROTECT(allocVector(REALSXP, em->n_samples));

  log_ratio_balance(
    em, INTEGER(sexp_feat), REAL(sexp_coef), length(sexp_feat),
    asReal(sexp_pseudocount), REAL(result) );

  free_all();
  UNPROTECT(1);
  return result;
}

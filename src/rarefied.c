// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/rarefied.c.

#include "mieco.h"
#include "rarefied.h"


SEXP C_row_medians (SEXP sexp_mtx, SEXP sexp_n_threads) {

  int n_row = nrows(sexp_mtx);

  int n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  SEXP sexp_res = PROTECT(allocVector(REALSXP, n_row));

  row_medians(REAL(sexp_mtx), n_row, ncols(sexp_mtx), n_threads, REAL(sexp_res));

  UNPROTECT(1);
  return sexp_res;
}


SEXP C_medoid_accum (SEXP sexp_mtx, SEXP sexp_acc, SEXP sexp_n_threads) {

  int n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  SEXP sexp_res = PROTECT(duplicate(sexp_acc));

  medoid_accum(REAL(sexp_mtx), nrows(sexp_mtx), ncols(sexp_mtx), n_threads, REAL(sexp_res));

  UNPROTECT(1);
  return sexp_res;
}

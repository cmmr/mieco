// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/coda_diagnostics.c.

#include "mieco.h"
#include "coda_diagnostics.h"


//======================================================
// R interface for zero_pattern().
//
// Returns a list:
//   group     per sample (n): its pattern, 1-based, the
//             patterns numbered by their first sample.
//   n_nonzero per feature (D): samples where it is not 0.
//   patterns  logical, patterns x features: TRUE = zero.
//======================================================
SEXP C_zero_pattern(SEXP sexp_counts, SEXP sexp_margin) {

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int n = em->n_samples;
  int D = em->n_otus;

  SEXP sexp_group = PROTECT(allocVector(INTSXP, n));
  SEXP sexp_nnz   = PROTECT(allocVector(INTSXP, D));
  int *first;
  int  n_runs = zero_pattern(em, INTEGER(sexp_group), INTEGER(sexp_nnz), &first);

  SEXP sexp_pat = PROTECT(allocMatrix(LGLSXP, n_runs, D));
  zero_pattern_table(em, n_runs, first, LOGICAL(sexp_pat));

  SEXP result = PROTECT(allocVector(VECSXP, 3));
  SEXP names  = PROTECT(allocVector(STRSXP, 3));
  SET_VECTOR_ELT(result, 0, sexp_group);
  SET_VECTOR_ELT(result, 1, sexp_nnz);
  SET_VECTOR_ELT(result, 2, sexp_pat);
  SET_STRING_ELT(names, 0, mkChar("group"));
  SET_STRING_ELT(names, 1, mkChar("n_nonzero"));
  SET_STRING_ELT(names, 2, mkChar("patterns"));
  setAttrib(result, R_NamesSymbol, names);

  free_all();
  UNPROTECT(5);
  return result;
}

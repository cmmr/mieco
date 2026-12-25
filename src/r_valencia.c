// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/valencia.c.

#include "mieco.h"
#include "valencia.h"


//======================================================
// R interface.
//
// sexp_col:    for each feature, its 1-based centroid column, or 0.
// sexp_cents:  the centroids (n_cents x n_taxa, doubles).
// sexp_totals: each sample's total, or NULL to sum its counts.
//
// Returns list(scores (n_samples x n_cents), best (1-based or NA),
// matched).
//======================================================

SEXP C_valencia (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_col,
                 SEXP sexp_cents, SEXP sexp_totals, SEXP sexp_n_threads) {

  init_n_ptrs(20);

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  int n = em->n_samples;
  int K = nrows(sexp_cents);

  SEXP sexp_scores  = PROTECT(allocMatrix(REALSXP, n, K));
  SEXP sexp_best    = PROTECT(allocVector(INTSXP, n));
  SEXP sexp_matched = PROTECT(allocVector(REALSXP, n));

  valencia(
    em, INTEGER(sexp_col), REAL(sexp_cents), K, ncols(sexp_cents),
    isNull(sexp_totals) ? NULL : REAL(sexp_totals), n_threads,
    REAL(sexp_scores), INTEGER(sexp_best), REAL(sexp_matched) );

  free_all();

  SEXP sexp_result = PROTECT(allocVector(VECSXP, 3));
  SET_VECTOR_ELT(sexp_result, 0, sexp_scores);
  SET_VECTOR_ELT(sexp_result, 1, sexp_best);
  SET_VECTOR_ELT(sexp_result, 2, sexp_matched);

  UNPROTECT(4);
  return sexp_result;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/proportionality.c.

#include "mieco.h"
#include "proportionality.h"


//======================================================
// R interface for vlr(), rho_p() and phi_s(): the packed
// lower triangle over the kept features, as a `dist`.
//
// sexp_method: 1 vlr, 2 rho_p, 3 phi_s, 4 vlr with
//              attribute `mean_log`: each feature's mean
//              log over the samples (variation_array()).
// sexp_ref:    0-based features whose mean log is the
//              reference g, or NULL for all (the clr).
//              Unused by vlr.
// sexp_keep:   0-based features in the result, increasing.
// sexp_labels: their names, or NULL.
//======================================================
SEXP C_proportionality(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_method, SEXP sexp_ref,
    SEXP sexp_keep, SEXP sexp_labels, SEXP sexp_pseudocount,
    SEXP sexp_n_threads ) {

  int    method = asInteger(sexp_method);
  double pc     = asReal(sexp_pseudocount);
  int    n_thr  = asInteger(sexp_n_threads);

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int n   = em->n_samples;
  int D   = em->n_otus;
  int nnz = em->nnz;

  if (pc == 0 && (double) nnz < (double) n * D) {
    free_all();
    errorcall(R_NilValue, "`counts` has zeros, and `pseudocount = 0` leaves their logs undefined. Use `pseudocount = NULL` or a positive pseudocount, or replace_zeros() first.");
  }

  int    K      = length(sexp_keep);
  size_t n_dist = (size_t) K * (K - 1) / 2;

  SEXP sexp_means = PROTECT(allocVector(REALSXP, method == PROP_VARIATION ? D : 0));
  SEXP result     = PROTECT(allocVector(REALSXP, (R_xlen_t) n_dist));

  proportionality(
    em, method, pc,
    isNull(sexp_ref) ? NULL : INTEGER(sexp_ref), isNull(sexp_ref) ? D : length(sexp_ref),
    INTEGER(sexp_keep), K, n_thr, REAL(sexp_means), REAL(result) );

  // Each value protected while install() may allocate (rchk).
  SEXP sexp_size  = PROTECT(ScalarInteger(K));
  SEXP sexp_diag  = PROTECT(ScalarLogical(0));
  SEXP sexp_upper = PROTECT(ScalarLogical(0));
  SEXP sexp_class = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(sexp_class, 0, mkChar("mieco"));
  SET_STRING_ELT(sexp_class, 1, mkChar("dist"));

  setAttrib(result, install("Size"),   sexp_size);
  setAttrib(result, install("Labels"), sexp_labels);
  setAttrib(result, install("Diag"),   sexp_diag);
  setAttrib(result, install("Upper"),  sexp_upper);
  setAttrib(result, R_ClassSymbol,     sexp_class);
  if (method == PROP_VARIATION) setAttrib(result, install("mean_log"), sexp_means);

  free_all();
  UNPROTECT(6);
  return result;
}

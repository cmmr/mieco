// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/ternary_plot.c.

#include "mieco.h"
#include "ternary_plot.h"


//======================================================
// R interface: each sample's sum over the features of
// each of the three parts.
//
// sexp_part: for each feature, its 0-based part (0, 1 or
//            2), or -1 for none.
//
// Returns an n x 3 matrix.
//======================================================
SEXP C_ternary_sums (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_part) {

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  SEXP sexp_result = PROTECT(allocMatrix(REALSXP, em->n_samples, 3));

  ternary_sums(em, INTEGER(sexp_part), REAL(sexp_result));

  free_all();
  UNPROTECT(1);
  return sexp_result;
}



//======================================================
// R interface: each feature's mean relative abundance in
// each of three groups of samples, and over all of them.
// Each sample is closed over every feature first; samples
// whose total is not above 0 are left out.
//
// sexp_group: for each sample, its 0-based group (0, 1 or
//             2), or -1 for none.
//
// Returns list(means (p x 3), overall (p), totals (n),
// sizes (3): the samples used in each group).
//======================================================
SEXP C_ternary_means (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_group) {

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int n = em->n_samples, p = em->n_otus;

  SEXP sexp_means   = PROTECT(allocMatrix(REALSXP, p, 3));
  SEXP sexp_overall = PROTECT(allocVector(REALSXP, p));
  SEXP sexp_totals  = PROTECT(allocVector(REALSXP, n));
  SEXP sexp_sizes   = PROTECT(allocVector(INTSXP, 3));

  ternary_means(
    em, INTEGER(sexp_group), REAL(sexp_means), REAL(sexp_overall),
    REAL(sexp_totals), INTEGER(sexp_sizes) );

  free_all();

  SEXP sexp_result = PROTECT(allocVector(VECSXP, 4));
  SEXP sexp_names  = PROTECT(allocVector(STRSXP, 4));
  SET_VECTOR_ELT(sexp_result, 0, sexp_means);   SET_STRING_ELT(sexp_names, 0, mkChar("means"));
  SET_VECTOR_ELT(sexp_result, 1, sexp_overall); SET_STRING_ELT(sexp_names, 1, mkChar("overall"));
  SET_VECTOR_ELT(sexp_result, 2, sexp_totals);  SET_STRING_ELT(sexp_names, 2, mkChar("totals"));
  SET_VECTOR_ELT(sexp_result, 3, sexp_sizes);   SET_STRING_ELT(sexp_names, 3, mkChar("sizes"));
  setAttrib(sexp_result, R_NamesSymbol, sexp_names);

  UNPROTECT(6);
  return sexp_result;
}

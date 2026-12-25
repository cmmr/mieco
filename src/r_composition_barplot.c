// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/composition_barplot.c.

#include "mieco.h"
#include "composition_barplot.h"


//======================================================
// R interface: each sample's total, and each feature's
// mean proportion over the samples whose total is above
// 0 (NaN when there are none). The proportions are summed
// in the samples' order.
//
// Returns list(totals, means).
//======================================================
SEXP C_comp_bar_means (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_n_threads) {

  init_n_ptrs(20);

  int n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  SEXP sexp_totals = PROTECT(allocVector(REALSXP, em->n_samples));
  SEXP sexp_means  = PROTECT(allocVector(REALSXP, em->n_otus));

  comp_bar_means(em, n_threads, REAL(sexp_totals), REAL(sexp_means));

  free_all();

  SEXP sexp_result = PROTECT(allocVector(VECSXP, 2));
  SEXP sexp_names  = PROTECT(allocVector(STRSXP, 2));
  SET_VECTOR_ELT(sexp_result, 0, sexp_totals); SET_STRING_ELT(sexp_names, 0, mkChar("totals"));
  SET_VECTOR_ELT(sexp_result, 1, sexp_means);  SET_STRING_ELT(sexp_names, 1, mkChar("means"));
  setAttrib(sexp_result, R_NamesSymbol, sexp_names);

  UNPROTECT(4);
  return sexp_result;
}



//======================================================
// R interface: the segments' proportions in each drawn
// sample, and the clr of the heatmap's features.
//
// sexp_seg:     for each feature, its 0-based segment, or
//               -1 (in `other`, or not drawn).
// sexp_other:   the 0-based segment that is 1 minus the
//               others, or -1.
// sexp_samples: the 0-based samples to draw, in order;
//               each must have a total above 0.
// sexp_row:     for each feature, its 0-based heatmap row,
//               or -1; NULL for no heatmap.
//
// Returns list(proportions (n_seg x m), clr (n_rows x m,
// or NULL)).
//======================================================
SEXP C_comp_bar_segments (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_seg, SEXP sexp_n_seg,
    SEXP sexp_other, SEXP sexp_samples, SEXP sexp_row, SEXP sexp_n_rows,
    SEXP sexp_pseudocount, SEXP sexp_n_threads ) {

  init_n_ptrs(20);

  int n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int  n_seg  = asInteger(sexp_n_seg);
  int  m      = LENGTH(sexp_samples);
  int *row    = isNull(sexp_row) ? NULL : INTEGER(sexp_row);
  int  n_rows = row ? asInteger(sexp_n_rows) : 0;

  SEXP sexp_prop = PROTECT(allocMatrix(REALSXP, n_seg, m));
  SEXP sexp_clr  = PROTECT(row ? allocMatrix(REALSXP, n_rows, m) : R_NilValue);

  comp_bar_segments(
    em, INTEGER(sexp_seg), n_seg, asInteger(sexp_other), INTEGER(sexp_samples), m,
    row, n_rows, asReal(sexp_pseudocount), n_threads, REAL(sexp_prop),
    row ? REAL(sexp_clr) : NULL );

  free_all();

  SEXP sexp_result = PROTECT(allocVector(VECSXP, 2));
  SEXP sexp_names  = PROTECT(allocVector(STRSXP, 2));
  SET_VECTOR_ELT(sexp_result, 0, sexp_prop); SET_STRING_ELT(sexp_names, 0, mkChar("proportions"));
  SET_VECTOR_ELT(sexp_result, 1, sexp_clr);  SET_STRING_ELT(sexp_names, 1, mkChar("clr"));
  setAttrib(sexp_result, R_NamesSymbol, sexp_names);

  UNPROTECT(4);
  return sexp_result;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/rarefaction_curve.c.

#include "mieco.h"
#include "rarefaction_curve.h"


// counts, margin: the table. row_pos: n + 1 offsets into depths (whole
// numbers from 1 to the sample's total), sample by sample. Returns
// list(value, sd, coverage), one value per depth.
SEXP C_rarefaction_curve (SEXP sexp_counts, SEXP sexp_margin,
                          SEXP sexp_row_pos, SEXP sexp_depths,
                          SEXP sexp_n_threads) {

  init_n_ptrs(20);
  int n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int n_samples = em->n_samples;
  int n_rows    = LENGTH(sexp_depths);

  if (LENGTH(sexp_row_pos) != n_samples + 1 || INTEGER(sexp_row_pos)[n_samples] != n_rows) {
    free_all();                                 // # nocov
    error("Rows don't match the samples.");     // # nocov
  }

  SEXP sexp_value = PROTECT(allocVector(REALSXP, n_rows));
  SEXP sexp_sd    = PROTECT(allocVector(REALSXP, n_rows));
  SEXP sexp_cov   = PROTECT(allocVector(REALSXP, n_rows));

  rarefaction_curve(
    em, INTEGER(sexp_row_pos), INTEGER(sexp_depths), n_rows, n_threads,
    REAL(sexp_value), REAL(sexp_sd), REAL(sexp_cov) );

  SEXP sexp_result = PROTECT(allocVector(VECSXP, 3));
  SET_VECTOR_ELT(sexp_result, 0, sexp_value);
  SET_VECTOR_ELT(sexp_result, 1, sexp_sd);
  SET_VECTOR_ELT(sexp_result, 2, sexp_cov);
  SEXP sexp_names = PROTECT(allocVector(STRSXP, 3));
  SET_STRING_ELT(sexp_names, 0, mkChar("value"));
  SET_STRING_ELT(sexp_names, 1, mkChar("sd"));
  SET_STRING_ELT(sexp_names, 2, mkChar("coverage"));
  setAttrib(sexp_result, R_NamesSymbol, sexp_names);

  free_all();
  UNPROTECT(5);
  return sexp_result;
}



// The smallest depth (1 .. N) whose expected coverage is at least
// `coverage`, for each sample; the sample's total plus one where even the
// whole sample's estimated coverage falls short.
SEXP C_coverage_depth (SEXP sexp_counts, SEXP sexp_margin,
                       SEXP sexp_coverage, SEXP sexp_n_threads) {

  init_n_ptrs(20);
  int n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  SEXP sexp_result = PROTECT(allocVector(INTSXP, em->n_samples));

  coverage_depth(em, asReal(sexp_coverage), n_threads, INTEGER(sexp_result));

  free_all();
  UNPROTECT(1);
  return sexp_result;
}

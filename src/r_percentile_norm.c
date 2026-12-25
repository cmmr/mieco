// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/percentile_norm.c.

#include "mieco.h"
#include "percentile_norm.h"


//======================================================
// R interface. For a table of n samples and D features
// (`margin` as in ecomatrix.c), with `batch` (one integer
// per sample, 0 .. n_batches - 1, every batch with at
// least one control), `ctrl` (one integer per sample, 1
// for a control), `min_prevalence` (in [0, 1]), `seed`,
// and `draws` (NULL, or an n x D matrix of uniforms on
// (0, 1) to use for the zeros, sample by sample):
//
// Returns list(
//   adjusted       double n x D: the percentiles, NA in
//                  the batches that don't keep a feature;
//   kept           logical D x B;
//   means_before   double D x B: each batch's mean
//                  percentile against the pooled controls;
//   means_after    double D x B: against its own;
//   overall        double D: the mean pooled percentile
//                  over the batches that keep the feature;
//   zero_scale     double B: m, the zeros are below m / 10).
//======================================================
SEXP C_percentile_norm(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_batch, SEXP sexp_ctrl,
    SEXP sexp_n_batches, SEXP sexp_min_prevalence, SEXP sexp_seed,
    SEXP sexp_draws, SEXP sexp_n_threads ) {

  int B     = asInteger(sexp_n_batches);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (B < 1) error("No batches.");  // # nocov

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, NORM_PERCENT, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;

  if (LENGTH(sexp_batch) != n || LENGTH(sexp_ctrl) != n)
    error("`batch` and `ctrl` must have one value per sample.");  // # nocov
  if (!isNull(sexp_draws) && (size_t) XLENGTH(sexp_draws) != (size_t) n * D)
    error("`draws` must be an n x D matrix.");  // # nocov

  SEXP sexp_out     = PROTECT(allocMatrix(REALSXP, n, D));
  SEXP sexp_kept    = PROTECT(allocMatrix(LGLSXP, D, B));
  SEXP sexp_before  = PROTECT(allocMatrix(REALSXP, D, B));
  SEXP sexp_after   = PROTECT(allocMatrix(REALSXP, D, B));
  SEXP sexp_overall = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_scale   = PROTECT(allocVector(REALSXP, B));

  percentile_norm(
    &tab, INTEGER(sexp_batch), INTEGER(sexp_ctrl), B,
    asReal(sexp_min_prevalence), (uint64_t) (int64_t) asInteger(sexp_seed),
    isNull(sexp_draws) ? NULL : REAL(sexp_draws), n_thr, REAL(sexp_out),
    LOGICAL(sexp_kept), REAL(sexp_before), REAL(sexp_after),
    REAL(sexp_overall), REAL(sexp_scale) );

  SEXP result = PROTECT(allocVector(VECSXP, 6));
  SET_VECTOR_ELT(result, 0, sexp_out);
  SET_VECTOR_ELT(result, 1, sexp_kept);
  SET_VECTOR_ELT(result, 2, sexp_before);
  SET_VECTOR_ELT(result, 3, sexp_after);
  SET_VECTOR_ELT(result, 4, sexp_overall);
  SET_VECTOR_ELT(result, 5, sexp_scale);

  SEXP names = PROTECT(allocVector(STRSXP, 6));
  SET_STRING_ELT(names, 0, mkChar("adjusted"));
  SET_STRING_ELT(names, 1, mkChar("kept"));
  SET_STRING_ELT(names, 2, mkChar("means_before"));
  SET_STRING_ELT(names, 3, mkChar("means_after"));
  SET_STRING_ELT(names, 4, mkChar("overall"));
  SET_STRING_ELT(names, 5, mkChar("zero_scale"));
  setAttrib(result, R_NamesSymbol, names);

  UNPROTECT(8);
  return result;
}

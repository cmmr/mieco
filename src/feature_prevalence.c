// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/feature_prevalence.c.

#include "mieco.h"
#include "feature_prevalence.h"


//======================================================
// R interface. For a table of n samples and D features
// (`margin` as in ecomatrix.c), normalized by `norm`
// (NORM_NONE or NORM_PERCENT: each sample's share of its
// total), with `group` (one integer per sample: 0 .. G - 1,
// or -1 to leave the sample out), G, `detections` (T
// numbers, in any order) and `probs` (Q numbers in [0, 1],
// possibly none):
//
// Returns list(
//   n_present  integer G x D x T: samples with value > detections[t];
//                (zeros count only when detections[t] < 0)
//   sum        double  G x D: the sum of the values, in sample order;
//   median     double  G x D: R's median(), zeros included;
//   max        double  G x D: the largest value (0 if none is above 0);
//   quantiles  double  G x D x Q: R's quantile(type = 7) at `probs`;
//   n_samples  integer G: the samples in each group).
// Order statistics are NaN for a group with no samples.
//======================================================
SEXP C_feature_prevalence(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_group,
    SEXP sexp_n_groups, SEXP sexp_detections, SEXP sexp_probs,
    SEXP sexp_n_threads ) {

  int G     = asInteger(sexp_n_groups);
  int norm  = asInteger(sexp_norm);
  int n_thr = asInteger(sexp_n_threads);
  int T     = LENGTH(sexp_detections);
  int Q     = LENGTH(sexp_probs);
  if (n_thr < 1) n_thr = 1;
  if (G < 1) error("No groups.");  // # nocov
  if (norm != NORM_NONE && norm != NORM_PERCENT)
    error("`norm` must be 'none' or 'percent'.");  // # nocov
  for (int q = 0; q < Q; q++)
    if (!(REAL(sexp_probs)[q] >= 0 && REAL(sexp_probs)[q] <= 1))
      error("`probs` must be in [0, 1].");  // # nocov

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, norm, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;

  if (LENGTH(sexp_group) != n)
    error("`group` must have one value per sample.");  // # nocov

  SEXP sexp_ng      = PROTECT(allocVector(INTSXP, G));
  SEXP sexp_present = PROTECT(alloc3DArray(INTSXP,  G, D, T));
  SEXP sexp_sum     = PROTECT(allocMatrix(REALSXP, G, D));
  SEXP sexp_median  = PROTECT(allocMatrix(REALSXP, G, D));
  SEXP sexp_max     = PROTECT(allocMatrix(REALSXP, G, D));
  SEXP sexp_quant   = PROTECT(alloc3DArray(REALSXP, G, D, Q));

  feature_prevalence(
    &tab, INTEGER(sexp_group), G, REAL(sexp_detections), T, REAL(sexp_probs), Q,
    n_thr, INTEGER(sexp_ng), INTEGER(sexp_present), REAL(sexp_sum),
    REAL(sexp_median), REAL(sexp_max), REAL(sexp_quant) );

  SEXP result = PROTECT(allocVector(VECSXP, 6));
  SET_VECTOR_ELT(result, 0, sexp_present);
  SET_VECTOR_ELT(result, 1, sexp_sum);
  SET_VECTOR_ELT(result, 2, sexp_median);
  SET_VECTOR_ELT(result, 3, sexp_max);
  SET_VECTOR_ELT(result, 4, sexp_quant);
  SET_VECTOR_ELT(result, 5, sexp_ng);

  SEXP names = PROTECT(allocVector(STRSXP, 6));
  SET_STRING_ELT(names, 0, mkChar("n_present"));
  SET_STRING_ELT(names, 1, mkChar("sum"));
  SET_STRING_ELT(names, 2, mkChar("median"));
  SET_STRING_ELT(names, 3, mkChar("max"));
  SET_STRING_ELT(names, 4, mkChar("quantiles"));
  SET_STRING_ELT(names, 5, mkChar("n_samples"));
  setAttrib(result, R_NamesSymbol, names);

  UNPROTECT(8);
  return result;
}

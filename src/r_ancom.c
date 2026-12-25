// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/ancom.c.

#include "mieco.h"
#include "ancom.h"


//======================================================
// R interface for ancom().
//
// sexp_groups:   0-based group of each sample.
// sexp_n_groups: the number of groups (each non-empty).
// sexp_test:     1 anova, 2 kruskal.
// sexp_adjust:   0 none, 1 bonferroni, 2 holm, 3 BH, 4 BY.
// sexp_by_q:     BY: cumsum(1 / (1:D)), R's sums (in long
//                double only if R has it), else NULL.
// sexp_details:  TRUE also returns the statistics and the
//                raw and adjusted p-value matrices (tests).
//======================================================
SEXP C_ancom(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_groups, SEXP sexp_n_groups,
    SEXP sexp_test, SEXP sexp_adjust, SEXP sexp_by_q, SEXP sexp_alpha,
    SEXP sexp_pseudocount, SEXP sexp_details, SEXP sexp_n_threads ) {

  int    k       = asInteger(sexp_n_groups);
  int    test    = asInteger(sexp_test);
  int    adjust  = asInteger(sexp_adjust);
  double alpha   = asReal(sexp_alpha);
  double pc      = asReal(sexp_pseudocount);
  int    details = asLogical(sexp_details);
  int    n_thr   = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int n   = em->n_samples;
  int D   = em->n_otus;
  int nnz = em->nnz;

  if (pc == 0 && (double) nnz < (double) n * D) {  // # nocov start: R refuses pseudocount = 0
    free_all();
    errorcall(R_NilValue, "`counts` has zeros, and `pseudocount = 0` leaves their logs undefined.");
  }  // # nocov end

  size_t n_pairs = (size_t) D * (D - 1) / 2;

  SEXP sexp_W    = PROTECT(allocVector(INTSXP, D));
  SEXP sexp_stat = PROTECT(details ? allocVector(REALSXP, (R_xlen_t) n_pairs) : R_NilValue);
  SEXP sexp_pval = PROTECT(details ? allocVector(REALSXP, (R_xlen_t) n_pairs) : R_NilValue);
  SEXP sexp_padj = PROTECT(details ? allocMatrix(REALSXP, D, D) : R_NilValue);

  ancom_pairs(
    em, INTEGER(sexp_groups), k, test, adjust,
    isNull(sexp_by_q) ? NULL : REAL(sexp_by_q), alpha, pc, n_thr,
    INTEGER(sexp_W),
    details ? REAL(sexp_stat) : NULL,
    details ? REAL(sexp_pval) : NULL,
    details ? REAL(sexp_padj) : NULL );

  SEXP result;
  if (!details) {
    result = sexp_W;
  }
  else {
    result = PROTECT(allocVector(VECSXP, 4));
    SET_VECTOR_ELT(result, 0, sexp_W);
    SET_VECTOR_ELT(result, 1, sexp_stat);
    SET_VECTOR_ELT(result, 2, sexp_pval);
    SET_VECTOR_ELT(result, 3, sexp_padj);
    SEXP nms = PROTECT(allocVector(STRSXP, 4));
    SET_STRING_ELT(nms, 0, mkChar("W"));
    SET_STRING_ELT(nms, 1, mkChar("statistic"));
    SET_STRING_ELT(nms, 2, mkChar("p_value"));
    SET_STRING_ELT(nms, 3, mkChar("p_adjusted"));
    setAttrib(result, R_NamesSymbol, nms);
    UNPROTECT(2);
  }

  free_all();
  UNPROTECT(4);
  return result;
}

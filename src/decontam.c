// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/decontam.c.

#include "mieco.h"
#include "decontam.h"


//======================================================
// R interface. For a table of n samples and D features:
//
//   norm   0 (none) or 1 (percent; each sample over its
//          total)
//   batch  per sample: its batch, 0 .. B - 1, or -1 to
//          leave the sample out (an empty sample)
//   neg    per sample: 1 a negative control, 0 not, -1
//          unknown (left out of both tests)
//   logc   per sample: log of the DNA concentration, or
//          NULL for no frequency test
//
// Returns list(freq, prev, k, ss0, ss1, prev_neg,
// prev_pos): each feature's sum of normalized values and
// number of samples it is present in (over the samples not
// left out); and B x D matrices of, per batch and feature,
// the non-controls with the feature present (k) and the
// two residual sums of squares over them, and the controls
// and non-controls with the feature present.
//
// Each feature's sums run over its samples in order, so
// the results are the same for any number of threads.
//======================================================
SEXP C_decontam(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_batch,
    SEXP sexp_n_batches, SEXP sexp_neg, SEXP sexp_logc, SEXP sexp_n_threads ) {

  int norm  = asInteger(sexp_norm);
  int B     = asInteger(sexp_n_batches);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (B < 1) error("No batches.");  // # nocov

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, norm, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;

  if (LENGTH(sexp_batch) != n || LENGTH(sexp_neg) != n)
    error("`batch` and `neg` must have one value per sample.");  // # nocov
  if (!isNull(sexp_logc) && LENGTH(sexp_logc) != n)
    error("`logc` must have one value per sample.");  // # nocov

  SEXP sexp_freq = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_prev = PROTECT(allocVector(INTSXP,  D));
  SEXP sexp_k    = PROTECT(allocMatrix(INTSXP,  B, D));
  SEXP sexp_ss0  = PROTECT(allocMatrix(REALSXP, B, D));
  SEXP sexp_ss1  = PROTECT(allocMatrix(REALSXP, B, D));
  SEXP sexp_pneg = PROTECT(allocMatrix(INTSXP,  B, D));
  SEXP sexp_ppos = PROTECT(allocMatrix(INTSXP,  B, D));

  decontam_sums(
    &tab, INTEGER(sexp_batch), B, INTEGER(sexp_neg),
    isNull(sexp_logc) ? NULL : REAL(sexp_logc), n_thr,
    REAL(sexp_freq), INTEGER(sexp_prev), INTEGER(sexp_k),
    REAL(sexp_ss0), REAL(sexp_ss1), INTEGER(sexp_pneg), INTEGER(sexp_ppos) );

  SEXP result = PROTECT(allocVector(VECSXP, 7));
  SET_VECTOR_ELT(result, 0, sexp_freq);
  SET_VECTOR_ELT(result, 1, sexp_prev);
  SET_VECTOR_ELT(result, 2, sexp_k);
  SET_VECTOR_ELT(result, 3, sexp_ss0);
  SET_VECTOR_ELT(result, 4, sexp_ss1);
  SET_VECTOR_ELT(result, 5, sexp_pneg);
  SET_VECTOR_ELT(result, 6, sexp_ppos);

  SEXP names = PROTECT(allocVector(STRSXP, 7));
  const char *nm[7] = { "freq", "prev", "k", "ss0", "ss1", "prev_neg", "prev_pos" };
  for (int i = 0; i < 7; i++) SET_STRING_ELT(names, i, mkChar(nm[i]));
  setAttrib(result, R_NamesSymbol, names);

  UNPROTECT(9);
  return result;
}

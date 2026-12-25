// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/batch_conqur.c.

#include "mieco.h"
#include "batch_conqur.h"


//======================================================
// R interface.
//
//   counts, margin   the table.
//   X                n x P design: intercept, covariates, batch indicators.
//   bcol, zcol       the batch columns (1-based); columns that may be
//                    dropped when 0 on the non-zero samples (indicators).
//   taus             the quantile levels (increasing).
//   pio, pic         n x J presence probabilities (NaN: the lasso's, here).
//   Zl, Zlc          n x q: the lasso's standardised design without
//                    intercept, and with the batch columns at 0 (or NULL).
//   opts             c(qtype (-1 simple, 0, 1, 2), interp, libsize,
//                    lambda_kind (0: 2p/n, 1: 2p/log n), seed, n_folds).
//   delta, L         interpolation; library sizes.
//   hook_U, hook_fold  per taxon draws (or NULL).
//======================================================
SEXP C_batch_conqur (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_X, SEXP sexp_bcol,
    SEXP sexp_zcol, SEXP sexp_taus, SEXP sexp_pio, SEXP sexp_pic,
    SEXP sexp_Zl, SEXP sexp_Zlc, SEXP sexp_opts, SEXP sexp_delta, SEXP sexp_L,
    SEXP sexp_hook_U, SEXP sexp_hook_fold, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, NORM_NONE, 0, n_thr, &tab);
  int n = tab.n, J = tab.D;
  int P = INTEGER(getAttrib(sexp_X, R_DimSymbol))[1];
  int K = LENGTH(sexp_taus);

  SEXP s_pio = PROTECT(duplicate(sexp_pio));
  SEXP s_pic = PROTECT(duplicate(sexp_pic));

  SEXP s_out = PROTECT(allocMatrix(REALSXP, n, J));
  SEXP s_fit = PROTECT(allocVector(INTSXP, J));

  // The tests' draws, per taxon.
  const double **hook_U    = NULL;
  const int    **hook_fold = NULL;
  if (!isNull(sexp_hook_fold) && !isNull(sexp_Zl)) {
    hook_fold = (const int **) R_alloc((size_t) J + 1, sizeof(int *));
    for (int j = 0; j < J; j++) hook_fold[j] = INTEGER(VECTOR_ELT(sexp_hook_fold, j));
  }
  if (!isNull(sexp_hook_U)) {
    hook_U = (const double **) R_alloc((size_t) J + 1, sizeof(double *));
    for (int j = 0; j < J; j++) hook_U[j] = REAL(VECTOR_ELT(sexp_hook_U, j));
  }

  batch_conqur_in_t in = {
    &tab, REAL(sexp_X), P, INTEGER(sexp_bcol), LENGTH(sexp_bcol),
    LOGICAL(sexp_zcol), REAL(sexp_taus), K,
    isNull(sexp_Zl) ? NULL : REAL(sexp_Zl),
    isNull(sexp_Zl) ? NULL : REAL(sexp_Zlc),
    isNull(sexp_Zl) ? 0    : INTEGER(getAttrib(sexp_Zl, R_DimSymbol))[1],
    REAL(sexp_opts), asReal(sexp_delta),
    isNull(sexp_L)  ? NULL : REAL(sexp_L), hook_U, hook_fold
  };
  int status = batch_conqur(
    &in, n_thr, REAL(s_pio), REAL(s_pic), REAL(s_out), INTEGER(s_fit) );

  const char *nms[] = { "adjusted", "fitted", "pio", "pic", "status", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, nms));
  SET_VECTOR_ELT(res, 0, s_out);
  SET_VECTOR_ELT(res, 1, s_fit);
  SET_VECTOR_ELT(res, 2, s_pio);
  SET_VECTOR_ELT(res, 3, s_pic);
  SET_VECTOR_ELT(res, 4, ScalarInteger(status));
  UNPROTECT(5);
  return res;
}

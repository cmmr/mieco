// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/batch_mmuphin.c.

#include "mieco.h"
#include "batch_mmuphin.h"


//======================================================
// R interface, for batch_mmuphin().
//
//   counts, margin   The table.
//   batch            n: each sample's batch, 0-based.
//   X                n x (B + q): the batch indicators, then the
//                    covariates (no intercept).
//   n_batches        B.
//   zero_inflation   0 or 1.
//   pseudocount      Added to every value before TSS.
//   round            Round the result (counts in, counts out).
//   tol, max_iters   it_sol()'s conv and maxit.
//
// Returns list(adjusted (n x D), ind (D x B logical), gamma_hat,
// gamma_star, delta_hat, delta_star (D x B), n_iters (B), status
// (0: ok; 1: every feature is single-batch; 2: some batches can't be
// adjusted, see `bad`; 3: a batch's iteration didn't converge, see
// `which`; 4: a shrunken scale is NA, see `which`), bad (B logical),
// which (batch, feature, 1-based), means_before, means_after (D x B),
// overall (D)).
//======================================================
SEXP C_batch_mmuphin(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_batch, SEXP sexp_X,
    SEXP sexp_n_batches, SEXP sexp_zero_inflation, SEXP sexp_pseudocount,
    SEXP sexp_round, SEXP sexp_tol, SEXP sexp_max_iters, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;

  int B = asInteger(sexp_n_batches);
  SEXP dims = getAttrib(sexp_X, R_DimSymbol);
  if (INTEGER(dims)[0] != n) error("The design must have one row per sample.");  // # nocov
  int p = INTEGER(dims)[1];
  if (LENGTH(sexp_batch) != n) error("`batch` must have one value per sample.");  // # nocov

  const char *nms[] = {
    "adjusted", "ind", "gamma_hat", "gamma_star", "delta_hat", "delta_star",
    "n_iters", "status", "bad", "which", "means_before", "means_after",
    "overall", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_out  = allocMatrix(REALSXP, n, D); SET_VECTOR_ELT(result, 0, s_out);
  SEXP s_ind  = allocMatrix(LGLSXP, D, B);  SET_VECTOR_ELT(result, 1, s_ind);
  SEXP s_gh   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 2, s_gh);
  SEXP s_gs   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 3, s_gs);
  SEXP s_dh   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 4, s_dh);
  SEXP s_ds   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 5, s_ds);
  SEXP s_it   = allocVector(INTSXP, B);     SET_VECTOR_ELT(result, 6, s_it);
  SEXP s_bad  = allocVector(LGLSXP, B);     SET_VECTOR_ELT(result, 8, s_bad);
  SEXP s_wh   = allocVector(INTSXP, 2);     SET_VECTOR_ELT(result, 9, s_wh);
  SEXP s_m0   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 10, s_m0);
  SEXP s_m1   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 11, s_m1);
  SEXP s_ov   = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 12, s_ov);

  batch_mmuphin_in_t in = {
    &tab, INTEGER(sexp_batch), REAL(sexp_X), B, p,
    asLogical(sexp_zero_inflation), asReal(sexp_pseudocount),
    asLogical(sexp_round), asReal(sexp_tol), asInteger(sexp_max_iters)
  };
  batch_mmuphin_t out = {
    REAL(s_out), LOGICAL(s_ind), REAL(s_gh), REAL(s_gs), REAL(s_dh),
    REAL(s_ds), INTEGER(s_it), LOGICAL(s_bad), INTEGER(s_wh), REAL(s_m0),
    REAL(s_m1), REAL(s_ov)
  };
  int status = batch_mmuphin(&in, n_thr, &out);

  SET_VECTOR_ELT(result, 7, ScalarInteger(status));
  UNPROTECT(1);
  return result;
}

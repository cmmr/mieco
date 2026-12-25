// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/batch_combat.c.

#include "mieco.h"
#include "batch_combat.h"


//======================================================
// R interface, for batch_combat().
//
//   counts, margin, norm, pseudocount   The table, as normalize().
//   batch          n: each sample's batch, 0-based.
//   X              n x (B + q): the batch indicators (the reference
//                  batch's column all ones), then the covariates.
//   n_batches      B.
//   ref            The reference batch, 0-based, or -1.
//   parametric     1: it.sol(); 0: int.eprior().
//   mean_only      1: no scale adjustment.
//   tol, max_iters it.sol()'s tolerance, and a cap on its iterations.
//
// Returns list(adjusted (n x D), keep (D logical), gamma_hat, gamma_star,
// delta_hat, delta_star (D x B), n_iters (B), status (0: ok; 1: fewer
// than two features vary within every batch; 2: a batch's iteration
// didn't converge, see `which`; 3: NaN in a batch's iteration, see
// `which`; 4: a non-parametric estimate had no weight, see `which`;
// 5: the design is rank deficient), which (batch, feature, 1-based),
// means_before, means_after (D x B), overall (D)).
//======================================================
SEXP C_batch_combat(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_pseudocount,
    SEXP sexp_batch, SEXP sexp_X, SEXP sexp_n_batches, SEXP sexp_ref,
    SEXP sexp_parametric, SEXP sexp_mean_only, SEXP sexp_tol,
    SEXP sexp_max_iters, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, asInteger(sexp_norm), asReal(sexp_pseudocount), n_thr, &tab);
  int n = tab.n, D = tab.D;

  int B = asInteger(sexp_n_batches);
  SEXP dims = getAttrib(sexp_X, R_DimSymbol);
  if (INTEGER(dims)[0] != n) error("The design must have one row per sample.");  // # nocov
  int p = INTEGER(dims)[1];
  if (LENGTH(sexp_batch) != n) error("`batch` must have one value per sample.");  // # nocov

  const char *nms[] = {
    "adjusted", "keep", "gamma_hat", "gamma_star", "delta_hat", "delta_star",
    "n_iters", "status", "which", "means_before", "means_after", "overall", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_out  = allocMatrix(REALSXP, n, D); SET_VECTOR_ELT(result, 0, s_out);
  SEXP s_keep = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 1, s_keep);
  SEXP s_gh   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 2, s_gh);
  SEXP s_gs   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 3, s_gs);
  SEXP s_dh   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 4, s_dh);
  SEXP s_ds   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 5, s_ds);
  SEXP s_it   = allocVector(INTSXP, B);     SET_VECTOR_ELT(result, 6, s_it);
  SEXP s_wh   = allocVector(INTSXP, 2);     SET_VECTOR_ELT(result, 8, s_wh);
  SEXP s_m0   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 9, s_m0);
  SEXP s_m1   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 10, s_m1);
  SEXP s_ov   = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 11, s_ov);

  batch_combat_in_t in = {
    &tab, INTEGER(sexp_batch), REAL(sexp_X), B, p, asInteger(sexp_ref),
    asLogical(sexp_parametric), asLogical(sexp_mean_only), asReal(sexp_tol),
    asInteger(sexp_max_iters)
  };
  batch_combat_t out = {
    REAL(s_out), LOGICAL(s_keep), REAL(s_gh), REAL(s_gs), REAL(s_dh),
    REAL(s_ds), INTEGER(s_it), INTEGER(s_wh), REAL(s_m0), REAL(s_m1),
    REAL(s_ov)
  };
  int status = batch_combat(&in, n_thr, &out);

  SET_VECTOR_ELT(result, 7, ScalarInteger(status));
  UNPROTECT(1);
  return result;
}

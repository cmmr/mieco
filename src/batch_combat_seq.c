// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/batch_combat_seq.c.

#include "mieco.h"
#include "batch_combat_seq.h"


//======================================================
// R interface.
//
//   counts, margin   the table (whole numbers, checked in R).
//   batch            n: 0-based batch codes.
//   X                n x p: batch indicators, then covariates.
//   n_batches        B.
//   bdesigns         list of B designs, one per batch (its samples' rows,
//                    in order): cbind(1, covariates), or a column of ones.
//   bfull            B logicals: estimate genewise dispersions.
//   grid             the log2 grid of the genewise dispersions.
//   shrink, shrink_disp, n_sub (0: every other feature), seed.
//   details          also return mu_hat.
//======================================================
SEXP C_batch_combat_seq(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_batch, SEXP sexp_X,
    SEXP sexp_n_batches, SEXP sexp_bdesigns, SEXP sexp_bfull, SEXP sexp_grid,
    SEXP sexp_shrink, SEXP sexp_shrink_disp, SEXP sexp_n_sub, SEXP sexp_seed,
    SEXP sexp_details, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, NORM_NONE, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;
  int B = asInteger(sexp_n_batches);
  int p = INTEGER(getAttrib(sexp_X, R_DimSymbol))[1];
  int details = asLogical(sexp_details);

  const double **bdesigns = (const double **) R_alloc((size_t) B + 1, sizeof(double *));
  int           *pb       = (int *)           R_alloc((size_t) B + 1, sizeof(int));
  for (int b = 0; b < B; b++) {
    SEXP Xb     = VECTOR_ELT(sexp_bdesigns, b);
    bdesigns[b] = REAL(Xb);
    pb[b]       = INTEGER(getAttrib(Xb, R_DimSymbol))[1];
  }

  const char *nms[] = {
    "adjusted", "keep", "gamma_hat", "gamma_star", "delta_hat", "delta_star",
    "dispersion", "common", "status", "which", "means_before", "means_after",
    "overall", "mu_hat", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_out  = allocMatrix(REALSXP, n, D); SET_VECTOR_ELT(result, 0, s_out);
  SEXP s_keep = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 1, s_keep);
  SEXP s_gh   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 2, s_gh);
  SEXP s_gs   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 3, s_gs);
  SEXP s_ph   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 4, s_ph);
  SEXP s_ps   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 5, s_ps);
  SEXP s_disp = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 6, s_disp);
  SEXP s_cd   = allocVector(REALSXP, B);    SET_VECTOR_ELT(result, 7, s_cd);
  SEXP s_wh   = allocVector(INTSXP, 1);     SET_VECTOR_ELT(result, 9, s_wh);
  SEXP s_m0   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 10, s_m0);
  SEXP s_m1   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 11, s_m1);
  SEXP s_ov   = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 12, s_ov);
  SEXP s_mu   = PROTECT(details ? allocMatrix(REALSXP, n, D) : R_NilValue);

  batch_combat_seq_in_t in = {
    &tab, INTEGER(sexp_batch), REAL(sexp_X), B, p, bdesigns, pb,
    LOGICAL(sexp_bfull), REAL(sexp_grid), LENGTH(sexp_grid),
    asLogical(sexp_shrink), asLogical(sexp_shrink_disp),
    asInteger(sexp_n_sub), asInteger(sexp_seed)
  };
  batch_combat_seq_t out = {
    REAL(s_out), LOGICAL(s_keep), REAL(s_gh), REAL(s_gs), REAL(s_ph),
    REAL(s_ps), REAL(s_disp), REAL(s_cd), INTEGER(s_wh), REAL(s_m0),
    REAL(s_m1), REAL(s_ov), details ? REAL(s_mu) : NULL
  };
  int status = batch_combat_seq(&in, n_thr, &out);

  if (status != 1 && status != 2) SET_VECTOR_ELT(result, 13, s_mu);
  SET_VECTOR_ELT(result, 8, ScalarInteger(status));
  UNPROTECT(2);
  return result;
}


//======================================================
// For tests: glmFit(prior.count = 1e-4) of each row of Y
// (G x n) on X with dispersions phi (G x n) and offsets
// off (n): list(coefficients (G x p, prior counts),
// fitted (G x n, without)).
//======================================================
SEXP C_combat_seq_glm (SEXP sexp_Y, SEXP sexp_X, SEXP sexp_phi, SEXP sexp_off) {
  int G = INTEGER(getAttrib(sexp_Y, R_DimSymbol))[0];
  int n = INTEGER(getAttrib(sexp_Y, R_DimSymbol))[1];
  int p = INTEGER(getAttrib(sexp_X, R_DimSymbol))[1];
  SEXP co = PROTECT(allocMatrix(REALSXP, G, p));
  SEXP fi = PROTECT(allocMatrix(REALSXP, G, n));
  combat_seq_glm(
    REAL(sexp_Y), G, n, REAL(sexp_X), p, REAL(sexp_phi), REAL(sexp_off),
    REAL(co), REAL(fi) );
  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(res, 0, co);
  SET_VECTOR_ELT(res, 1, fi);
  UNPROTECT(3);
  return res;
}

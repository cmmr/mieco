// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/alpha_clme.c.

#include "mieco.h"
#include "alpha_clme.h"


//======================================================
// R interface.
//
//   Y       n x M values (NaN: missing).
//   lev     n levels of the term, 0-based (dims[0] = K of them).
//   X2      n x p2 covariates (no intercept).
//   sub     n subjects, 0-based (dims[1] of them), or NULL.
//   vg      n residual variance groups, 0-based (dims[2]), or NULL.
//   pats    Patterns: list(A = r x 2, B = b x 2) each, 0-based
//           (lesser, greater).
//   stat    0: LRT type; 1: Williams type.
//   B, seed Bootstrap samples (0: none); PCG seed.
//   index   NULL, or (Q + n) x B 1-based resampling indices (a single
//           metric without missing values): the random effects', then
//           the residuals'.
//   valid   M logicals: which metrics to fit.
//======================================================
SEXP C_alpha_clme (
    SEXP sexp_Y, SEXP sexp_lev, SEXP sexp_X2, SEXP sexp_sub, SEXP sexp_vg,
    SEXP sexp_dims, SEXP sexp_pats, SEXP sexp_stat, SEXP sexp_B, SEXP sexp_seed,
    SEXP sexp_index, SEXP sexp_valid, SEXP sexp_n_threads ) {

  alpha_clme_args_t arg;
  arg.n         = nrows(sexp_Y);
  arg.M         = ncols(sexp_Y);
  arg.Y         = REAL(sexp_Y);
  arg.K         = INTEGER(sexp_dims)[0];
  arg.lev       = INTEGER(sexp_lev);
  arg.p2        = ncols(sexp_X2);
  arg.X2        = REAL(sexp_X2);
  arg.Q         = INTEGER(sexp_dims)[1];
  arg.sub       = isNull(sexp_sub) ? NULL : INTEGER(sexp_sub);
  arg.kv        = INTEGER(sexp_dims)[2];
  arg.vg        = isNull(sexp_vg) ? NULL : INTEGER(sexp_vg);
  arg.stat      = asInteger(sexp_stat);
  arg.B         = asInteger(sexp_B);
  arg.seed      = asInteger(sexp_seed);
  arg.index     = isNull(sexp_index) ? NULL : INTEGER(sexp_index);
  arg.valid     = LOGICAL(sexp_valid);
  arg.n_threads = asInteger(sexp_n_threads);

  // Patterns.
  arg.n_pat = length(sexp_pats);
  alpha_clme_pattern_t *pats = (alpha_clme_pattern_t *)
    R_alloc((size_t) arg.n_pat, sizeof(alpha_clme_pattern_t));
  int rmax = 1;
  for (int t = 0; t < arg.n_pat; t++) {
    SEXP pt = VECTOR_ELT(sexp_pats, t);
    SEXP A = VECTOR_ELT(pt, 0), Bm = VECTOR_ELT(pt, 1);
    pats[t].r = nrows(A);  pats[t].A = INTEGER(A);
    pats[t].b = nrows(Bm); pats[t].B = INTEGER(Bm);
    if (pats[t].r > rmax) rmax = pats[t].r;
  }
  arg.pats = pats;

  int M = arg.M, P = arg.K + arg.p2, kv = arg.kv;

  // Outputs: each is put in the result as it is made, which protects it, so
  // that the count below is a constant (rchk can't follow one that is computed).
  const char *names[] = { "theta", "unconstrained", "null", "se", "ssq", "tsq", "minque",
                          "stat", "ind", "iterations", "winner", "boot_stat", "boot_ind", "ok" };
  enum { N_PARTS = 14 };
  SEXP res = PROTECT(allocVector(VECSXP, N_PARTS));
  SEXP nms = PROTECT(allocVector(STRSXP, N_PARTS));
  for (int i = 0; i < N_PARTS; i++)
    SET_STRING_ELT(nms, i, mkChar(names[i]));
  setAttrib(res, R_NamesSymbol, nms);

  SEXP r_theta = SET_VECTOR_ELT(res,  0, allocMatrix(REALSXP, M, P));
  SEXP r_unc   = SET_VECTOR_ELT(res,  1, allocMatrix(REALSXP, M, P));
  SEXP r_null  = SET_VECTOR_ELT(res,  2, allocMatrix(REALSXP, M, P));
  SEXP r_se    = SET_VECTOR_ELT(res,  3, allocMatrix(REALSXP, M, P));
  SEXP r_ssq   = SET_VECTOR_ELT(res,  4, allocMatrix(REALSXP, M, kv));
  SEXP r_tsq   = SET_VECTOR_ELT(res,  5, allocVector(REALSXP, M));
  SEXP r_mq    = SET_VECTOR_ELT(res,  6, allocVector(REALSXP, M));
  SEXP r_stat  = SET_VECTOR_ELT(res,  7, allocMatrix(REALSXP, M, arg.n_pat));
  SEXP r_wind  = SET_VECTOR_ELT(res,  8, allocMatrix(REALSXP, M, rmax));
  SEXP r_iter  = SET_VECTOR_ELT(res,  9, allocVector(INTSXP, M));
  SEXP r_win   = SET_VECTOR_ELT(res, 10, allocVector(INTSXP, M));
  SEXP r_bstat = SET_VECTOR_ELT(res, 11, allocMatrix(REALSXP, M, arg.B));
  SEXP r_bind  = SET_VECTOR_ELT(res, 12, alloc3DArray(REALSXP, M, arg.B, rmax));
  SEXP r_ok    = SET_VECTOR_ELT(res, 13, allocVector(LGLSXP, M));   // Which metrics were fitted.

  alpha_clme_result_t out = {
    REAL(r_theta), REAL(r_unc), REAL(r_null), REAL(r_se), REAL(r_ssq), REAL(r_tsq),
    REAL(r_mq), REAL(r_stat), REAL(r_wind), INTEGER(r_iter), INTEGER(r_win),
    REAL(r_bstat), REAL(r_bind), LOGICAL(r_ok) };

  alpha_clme(&arg, &out);

  UNPROTECT(2);
  return res;
}

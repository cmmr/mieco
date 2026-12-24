// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/rademu.c.

#include "mieco.h"
#include "rademu.h"


//======================================================
// feats: the features to fit, 1-based (those with
// counts); X: p x G, the distinct design rows; grp, clust:
// 0-based (clust NULL for none); ctl: c(constraint_param,
// tol, max_abs_coef, max_iters, penalize); tests: a T x 2
// integer matrix (design column, position in feats),
// 0-based. Returns list(B (p x J), z (n), se (J x (p -
// 1)), converged, iters, stat, null_converged, null_iters,
// algorithm (T: 0 augmented Lagrangian, 1 discrete, 2
// constraint sandwich)).
//======================================================
SEXP C_rademu (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_feats, SEXP sexp_X, SEXP sexp_grp,
    SEXP sexp_clust, SEXP sexp_ctl, SEXP sexp_tests, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);

  int n = tab.n, J = length(sexp_feats), p = nrows(sexp_X), G = ncols(sexp_X);
  if (length(sexp_grp) != n) error("Unexpected design.");  // # nocov

  int T = nrows(sexp_tests);
  const char *nms[] = {
    "B", "z", "se", "converged", "iters", "stat", "null_converged", "null_iters", "algorithm", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_B  = allocMatrix(REALSXP, p, J);     SET_VECTOR_ELT(result, 0, s_B);
  SEXP s_z  = allocVector(REALSXP, n);        SET_VECTOR_ELT(result, 1, s_z);
  SEXP s_se = allocMatrix(REALSXP, J, p - 1); SET_VECTOR_ELT(result, 2, s_se);
  SEXP s_st = allocVector(REALSXP, T);        SET_VECTOR_ELT(result, 5, s_st);
  SEXP s_nc = allocVector(LGLSXP, T);         SET_VECTOR_ELT(result, 6, s_nc);
  SEXP s_ni = allocVector(INTSXP, T);         SET_VECTOR_ELT(result, 7, s_ni);
  SEXP s_al = allocVector(INTSXP, T);         SET_VECTOR_ELT(result, 8, s_al);

  rademu_fit_t out;
  out.B              = REAL(s_B);
  out.z              = REAL(s_z);
  out.se             = REAL(s_se);
  out.stat           = REAL(s_st);
  out.null_converged = LOGICAL(s_nc);
  out.null_iters     = INTEGER(s_ni);
  out.algorithm      = INTEGER(s_al);

  rademu_fit(
    &tab, J, INTEGER(sexp_feats), p, G, REAL(sexp_X), INTEGER(sexp_grp),
    sexp_clust == R_NilValue ? NULL : INTEGER(sexp_clust), REAL(sexp_ctl), T,
    INTEGER(sexp_tests), n_thr, &out );

  SET_VECTOR_ELT(result, 3, ScalarLogical(out.converged));
  SET_VECTOR_ELT(result, 4, ScalarInteger(out.iters));

  UNPROTECT(1);
  return result;
}


// The smoothed median of x.
SEXP C_rademu_center (SEXP sexp_x, SEXP sexp_d) {
  return ScalarReal(rademu_center(REAL(sexp_x), length(sexp_x), asReal(sexp_d)));
}


// Each feature's sum over the samples of each column of W, an n x k matrix
// of 0 and 1: D x k.
SEXP C_rademu_group_sums (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_W) {
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  int k = ncols(sexp_W);
  SEXP out = PROTECT(allocMatrix(REALSXP, tab.D, k));
  rademu_group_sums(&tab, REAL(sexp_W), k, REAL(out));
  UNPROTECT(1);
  return out;
}

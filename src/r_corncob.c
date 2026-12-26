// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/corncob.c.

#include "mieco.h"
#include "corncob.h"


SEXP C_corncob_scan (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_M, SEXP sexp_X, SEXP sexp_Z,
    SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);
  int D = tab.D, n = tab.n;
  if (nrows(sexp_X) != n || nrows(sexp_Z) != n || length(sexp_M) != n)  // # nocov start
    error("The designs and totals must have one row per sample.");      // # nocov end

  SEXP out = PROTECT(allocVector(INTSXP, D));
  corncob_scan(
    &tab, REAL(sexp_M), REAL(sexp_X), ncols(sexp_X), REAL(sexp_Z), ncols(sexp_Z),
    n_thr, INTEGER(out) );
  UNPROTECT(1);
  return out;
}


// tests: T x 2 integer matrix (model: 0 abundance, 1 variability; column,
// 0-based); ctl: c(max_iters, tol); skip: per feature. Returns list(coef
// (D x (p + q)), se, loglik, converged, iters, stat (D x T: Wald z or the
// likelihood ratio), converged0 (the null fits), n_ge, n_ok (the
// bootstrap's draws at least as extreme, and usable; NULL without)).
SEXP C_corncob (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_M, SEXP sexp_X, SEXP sexp_Z,
    SEXP sexp_skip, SEXP sexp_tests, SEXP sexp_lrt, SEXP sexp_ctl,
    SEXP sexp_n_draws, SEXP sexp_seed, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);
  int D = tab.D, n = tab.n;
  int p = ncols(sexp_X), q = ncols(sexp_Z), k = p + q;
  int T = nrows(sexp_tests);
  int n_draws = asInteger(sexp_n_draws);
  int lrt = asLogical(sexp_lrt);

  if (nrows(sexp_X) != n || nrows(sexp_Z) != n || length(sexp_M) != n)  // # nocov start
    error("The designs and totals must have one row per sample.");      // # nocov end

  const char *nms[] = {
    "coef", "se", "loglik", "converged", "iters", "stat", "converged0", "n_ge", "n_ok", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s;
  corncob_fit_t c;
  memset(&c, 0, sizeof(c));
  s = allocMatrix(REALSXP, D, k); SET_VECTOR_ELT(result, 0, s); c.coef   = REAL(s);
  s = allocMatrix(REALSXP, D, k); SET_VECTOR_ELT(result, 1, s); c.se     = REAL(s);
  s = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 2, s); c.loglik = REAL(s);
  s = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 3, s); c.converged  = LOGICAL(s);
  s = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 4, s); c.iters  = INTEGER(s);
  s = allocMatrix(REALSXP, D, T); SET_VECTOR_ELT(result, 5, s); c.stat   = REAL(s);
  s = allocMatrix(LGLSXP, D, T);  SET_VECTOR_ELT(result, 6, s); c.converged0 = LOGICAL(s);
  if (n_draws > 0) {
    s = allocMatrix(REALSXP, D, T); SET_VECTOR_ELT(result, 7, s); c.n_ge = REAL(s);
    s = allocMatrix(REALSXP, D, T); SET_VECTOR_ELT(result, 8, s); c.n_ok = REAL(s);
  }

  corncob_fit(
    &tab, REAL(sexp_M), REAL(sexp_X), p, REAL(sexp_Z), q, INTEGER(sexp_skip),
    T, INTEGER(sexp_tests), lrt, REAL(sexp_ctl), n_draws,
    asInteger(sexp_seed), n_thr, &c );

  UNPROTECT(1);
  return result;
}


// Per feature: the sum over samples of log choose(M_i, W_i), and the mean
// relative abundance W_i / M_i. Returns list(lchoose, mean).
SEXP C_corncob_summary (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_M) {
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  int D = tab.D, n = tab.n;
  if (length(sexp_M) != n) error("The totals must have one value per sample.");  // # nocov

  const char *nms[] = { "lchoose", "mean", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_l = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 0, s_l);
  SEXP s_m = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 1, s_m);
  corncob_summary(&tab, REAL(sexp_M), REAL(s_l), REAL(s_m));
  UNPROTECT(1);
  return result;
}


// corncob_separated(w, M, X, variability); with NA for that, corncob_nnls(X, w).
SEXP C_corncob_separated (SEXP sexp_w, SEXP sexp_M, SEXP sexp_X, SEXP sexp_variability) {
  int n = nrows(sexp_X), P = ncols(sexp_X), v = asLogical(sexp_variability);
  if (v == NA_LOGICAL) return ScalarReal(corncob_nnls(REAL(sexp_X), n, P, REAL(sexp_w)));
  return ScalarLogical(corncob_separated(REAL(sexp_w), REAL(sexp_M), REAL(sexp_X), n, P, v));
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/rpca.c.

#include "mieco.h"
#include "rpca.h"


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


// A row-major n x r matrix as R's.
static SEXP row_major(const double *x, int n, int r) {
  SEXP m = allocMatrix(REALSXP, n, r);
  for (int k = 0; k < n; k++) for (int a = 0; a < r; a++)
    REAL(m)[(size_t) a * n + k] = x[(size_t) k * r + a];
  return m;
}


//======================================================
// A copy of the named list `x` with `k` more elements,
// `vals`, named `names`.
//======================================================
SEXP rpca_list_append(SEXP x, const char **names, SEXP *vals, int k) {

  int  n0  = length(x);
  SEXP res = PROTECT(allocVector(VECSXP, n0 + k));
  SEXP nms = PROTECT(allocVector(STRSXP, n0 + k));
  SEXP old = getAttrib(x, R_NamesSymbol);

  for (int i = 0; i < n0; i++) {
    SET_VECTOR_ELT(res, i, VECTOR_ELT(x, i));
    SET_STRING_ELT(nms, i, STRING_ELT(old, i));
  }
  for (int i = 0; i < k; i++) {
    SET_VECTOR_ELT(res, n0 + i, vals[i]);
    SET_STRING_ELT(nms, n0 + i, mkChar(names[i]));
  }
  setAttrib(res, R_NamesSymbol, nms);

  UNPROTECT(2);
  return res;
}


//------------------------------------------------------
// Euclidean distances between the rows of U (n x r,
// row-major), as a dist object's values (rpca_dists()).
//------------------------------------------------------
SEXP rpca_dist(const double *U, int n, int r, int n_threads) {
  SEXP sexp_dist = PROTECT(allocVector(REALSXP, (R_xlen_t) n * (n - 1) / 2));
  rpca_dists(U, n, r, n_threads, REAL(sexp_dist));
  UNPROTECT(1);
  return sexp_dist;
}


//======================================================
// rpca_fit() of an n x m table of robust clr values, given
// as CSR (see the kernel; rval is rescaled in place).
//
// Returns list(scores, loadings, eig, k, cost, n_iters,
// dist, u0, v0, u, s, v, ss, lanczos_steps,
// lanczos_converged, threads): scores n x r (u * s),
// loadings m x r (v), eig the r values s^2 (largest
// first), the rank r, the fit error after each
// iteration, and the robust clr values' sum of squares.
// dist, u0, v0, u, s and v are NULL unless asked for.
//======================================================
SEXP rpca_core(
    int n, int m, int *rpos, int *ridx, double *rval,
    int r, int max_iter, double tol, int want_dm, int debug,
    double step, int n_threads, const char *no_var ) {

  rpca_fit_t fit;
  rpca_fit(
    n, m, rpos, ridx, rval, r, max_iter, tol, debug, step, n_threads, no_var,
    &fit );

  const char *names[] = {
    "scores", "loadings", "eig", "k", "cost", "n_iters", "dist",
    "u0", "v0", "u", "s", "v", "ss", "lanczos_steps", "lanczos_converged",
    "threads", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(res,  0, copy_real(allocMatrix(REALSXP, n, r), fit.scores));
  SET_VECTOR_ELT(res,  1, copy_real(allocMatrix(REALSXP, m, r), fit.loadings));
  SET_VECTOR_ELT(res,  2, copy_real(allocVector(REALSXP, r), fit.eig));
  SET_VECTOR_ELT(res,  3, ScalarInteger(r));
  SET_VECTOR_ELT(res,  4, copy_real(allocVector(REALSXP, fit.n_iters + 1), fit.cost));
  SET_VECTOR_ELT(res,  5, ScalarInteger(fit.n_iters));
  // gemelli's distances: between rows of OptSpace's U.
  if (want_dm) SET_VECTOR_ELT(res, 6, rpca_dist(fit.u, n, r, n_threads));
  if (debug) {
    SET_VECTOR_ELT(res,  7, row_major(fit.u0, n, r));
    SET_VECTOR_ELT(res,  8, row_major(fit.v0, m, r));
    SET_VECTOR_ELT(res,  9, row_major(fit.u, n, r));
    SET_VECTOR_ELT(res, 10, row_major(fit.s, r, r));
    SET_VECTOR_ELT(res, 11, row_major(fit.v, m, r));
  }
  SET_VECTOR_ELT(res, 12, ScalarReal(fit.ss));
  SET_VECTOR_ELT(res, 13, ScalarInteger(fit.lz_steps));
  SET_VECTOR_ELT(res, 14, ScalarLogical(fit.lz_conv));
  SET_VECTOR_ELT(res, 15, ScalarInteger(fit.n_threads));

  UNPROTECT(1);
  return res;
}


//======================================================
// rpca().
//
// `sexp_counts`/`sexp_margin`: anything new_ecomatrix()
// takes. `sexp_k`: rank. `sexp_iters`, `sexp_tol`:
// OptSpace's maximum iterations and tol. `sexp_msc`,
// `sexp_mfc`, `sexp_mff`: gemelli's table filters.
// `sexp_dm`: also return distances. `sexp_debug`: also
// return the intermediate results that the tests check
// against gemelli's. `sexp_step`: OptSpace's step_size.
//
// Returns rpca_core()'s list, followed by samples,
// features, single, rclr: the kept samples and features
// (1-based), the samples dropped for having a single
// non-zero feature, and (with `sexp_debug`) the robust
// clr values in the order of the non-zero counts by
// sample.
//======================================================
SEXP C_rpca(
    SEXP sexp_counts, SEXP sexp_margin,  SEXP sexp_k,
    SEXP sexp_iters,  SEXP sexp_tol,     SEXP sexp_msc,
    SEXP sexp_mfc,    SEXP sexp_mff,     SEXP sexp_dm,
    SEXP sexp_debug,  SEXP sexp_step,    SEXP sexp_n_threads ) {

  int    k_req     = asInteger(sexp_k);
  int    max_iter  = asInteger(sexp_iters);
  double tol       = asReal(sexp_tol);
  double msc       = asReal(sexp_msc);
  double mfc       = asReal(sexp_mfc);
  double mff       = asReal(sexp_mff);
  int    want_dm   = asLogical(sexp_dm);
  int    debug     = asLogical(sexp_debug);
  int    n_threads = asInteger(sexp_n_threads);
  double step      = asReal(sexp_step);

  if (k_req < 1 || k_req > RPCA_MAX_K || max_iter < 1 || n_threads < 1 || !(step > 0))
    error("Invalid arguments to C_rpca()."); // # nocov

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  rpca_table_t tab;
  rpca_table(em, k_req, msc, mfc, mff, n_threads, &tab);
  int n = tab.n, m = tab.m;

  // Before rpca_core(), which rescales the values.
  SEXP sexp_rclr = PROTECT(debug
    ? copy_real(allocVector(REALSXP, tab.rpos[n]), tab.rval) : R_NilValue );

  SEXP core = PROTECT(rpca_core(
    n, m, tab.rpos, tab.ridx, tab.rval, tab.r, max_iter, tol, want_dm, debug,
    step, n_threads,
    "There is no variation to ordinate: every sample's non-zero counts are equal." ));

  SEXP sexp_sam    = PROTECT(allocVector(INTSXP, n));
  SEXP sexp_fea    = PROTECT(allocVector(INTSXP, m));
  SEXP sexp_single = PROTECT(allocVector(INTSXP, tab.n_single));
  for (int k = 0; k < n; k++)            INTEGER(sexp_sam)[k]    = tab.samples[k] + 1;
  for (int l = 0; l < m; l++)            INTEGER(sexp_fea)[l]    = tab.features[l] + 1;
  for (int i = 0; i < tab.n_single; i++) INTEGER(sexp_single)[i] = tab.single[i] + 1;

  const char *names[] = { "samples", "features", "single", "rclr" };
  SEXP        vals[]  = { sexp_sam, sexp_fea, sexp_single, sexp_rclr };
  SEXP        res     = rpca_list_append(core, names, vals, 4);

  UNPROTECT(5);
  return res;
}

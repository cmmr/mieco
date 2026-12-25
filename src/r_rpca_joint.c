// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/rpca_joint.c.

#include "mieco.h"
#include "rpca_joint.h"


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


static SEXP copy_int(SEXP to, const int *x) {
  if (XLENGTH(to) > 0) memcpy(INTEGER(to), x, (size_t) XLENGTH(to) * sizeof(int));
  return to;
}


// A row-major n x r matrix as R's.
static SEXP row_major(const double *x, int n, int r) {
  SEXP m = allocMatrix(REALSXP, n, r);
  for (int k = 0; k < n; k++) for (int a = 0; a < r; a++)
    REAL(m)[(size_t) a * n + k] = x[(size_t) k * r + a];
  return m;
}


// Frees new_ecomatrix()'s allocations, then raises an R error.
#define STOP(...) do { free_all(); error(__VA_ARGS__); } while (0)


//======================================================
// One table, for rpca_joint(): read, restricted to the
// samples `rows` (1-based, in that order; NULL: all)
// and the features `cols` (logical; NULL: all), and
// filtered as rpca()'s, dropping samples with a
// single non-zero feature. With `sexp_rclr` TRUE (1),
// also the robust clr values of the kept samples and
// features (with 2, for ctf(), their counts instead),
// as CSR (row k's entries at rpos[k] .. rpos[k+1]-1, at
// 0-based columns ridx, values rval).
//
// Returns list(samples, features, single, n0, rpos,
// ridx, rval): the kept samples and the samples with a
// single non-zero feature (1-based positions in the
// table), the kept features (1-based), and the
// table's number of samples.
//======================================================
SEXP C_rpca_joint_table(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_rows, SEXP sexp_cols,
    SEXP sexp_msc, SEXP sexp_mfc, SEXP sexp_mff, SEXP sexp_rclr,
    SEXP sexp_n_threads ) {

  double msc       = asReal(sexp_msc);
  double mfc       = asReal(sexp_mfc);
  double mff       = asReal(sexp_mff);
  int    want_rclr = asInteger(sexp_rclr); // 0, 1 (rclr) or 2 (counts)
  int    n_threads = asInteger(sexp_n_threads);

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int N0 = em->n_samples;

  if (!isNull(sexp_cols) && length(sexp_cols) != em->n_otus)
    STOP("Invalid cols in C_rpca_joint_table()."); // # nocov
  const int *cols = isNull(sexp_cols) ? NULL : LOGICAL(sexp_cols);

  int  N    = isNull(sexp_rows) ? N0 : length(sexp_rows);
  int *rows = (int *) R_alloc(N > 0 ? N : 1, sizeof(int));
  for (int i = 0; i < N; i++) {
    rows[i] = isNull(sexp_rows) ? i : INTEGER(sexp_rows)[i] - 1;
    if (rows[i] < 0 || rows[i] >= N0) STOP("Invalid rows in C_rpca_joint_table()."); // # nocov
  }

  rj_table_t tab;
  rpca_joint_table(em, rows, N, cols, msc, mfc, mff, want_rclr, n_threads, &tab);
  int n = tab.n, m = tab.m;

  const char *names[] = { "samples", "features", "single", "n0", "rpos", "ridx", "rval", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  SEXP sexp_sam    = allocVector(INTSXP, n);            SET_VECTOR_ELT(res, 0, sexp_sam);
  SEXP sexp_fea    = allocVector(INTSXP, m);            SET_VECTOR_ELT(res, 1, sexp_fea);
  SEXP sexp_single = allocVector(INTSXP, tab.n_single); SET_VECTOR_ELT(res, 2, sexp_single);
  for (int k = 0; k < n; k++)            INTEGER(sexp_sam)[k]    = rows[tab.samples[k]] + 1;
  for (int l = 0; l < m; l++)            INTEGER(sexp_fea)[l]    = tab.features[l] + 1;
  for (int i = 0; i < tab.n_single; i++) INTEGER(sexp_single)[i] = rows[tab.single[i]] + 1;
  SET_VECTOR_ELT(res, 3, ScalarInteger(N0));
  if (want_rclr) {
    int nnz = tab.rpos[n];
    SET_VECTOR_ELT(res, 4, copy_int(allocVector(INTSXP, n + 1), tab.rpos));
    SET_VECTOR_ELT(res, 5, copy_int(allocVector(INTSXP, nnz), tab.ridx));
    SET_VECTOR_ELT(res, 6, copy_real(allocVector(REALSXP, nnz), tab.rval));
  }

  UNPROTECT(1);
  return res;
}


//======================================================
// A table given from R as list(rpos, ridx, rval, m): n
// rows (length(rpos) - 1), m columns.
//======================================================
static rj_in_t rj_in(SEXP x) {
  rj_in_t t;
  SEXP rpos = VECTOR_ELT(x, 0);
  t.n    = length(rpos) - 1;
  t.m    = asInteger(VECTOR_ELT(x, 3));
  t.rpos = INTEGER(rpos);
  t.ridx = INTEGER(VECTOR_ELT(x, 1));
  t.rval = REAL(VECTOR_ELT(x, 2));
  return t;
}


//======================================================
// rpca() of one table given as list(rpos, ridx, rval,
// m), for the automatic test samples: rpca_core() with
// gemelli's OptSpace defaults (5 iterations, tol 1e-5).
//======================================================
SEXP C_rpca_joint_split(SEXP sexp_tab, SEXP sexp_k, SEXP sexp_step, SEXP sexp_n_threads) {

  rj_in_t t   = rj_in(sexp_tab);
  int     all = t.n;
  int    *w   = (int *) R_alloc(all > 0 ? all : 1, sizeof(int));
  for (int k = 0; k < all; k++) w[k] = k;

  int *rpos, *ridx; double *rval;
  rj_rows(&t, w, all, 0, &rpos, &ridx, &rval);

  return rpca_core(
    t.n, t.m, rpos, ridx, rval, asInteger(sexp_k), 5, 1e-5, 0, 0,
    asReal(sexp_step), asInteger(sexp_n_threads),
    "There is no variation in the first table to choose test samples by: "
    "every sample's non-zero counts are equal." );
}


//======================================================
// rpca_joint().
//
// `sexp_tabs`: the T tables, each list(rpos, ridx, rval,
// m) over the same n samples (rows), with robust clr
// (or given) values at the observed entries.
// `sexp_test`: logical, n, the test samples. `sexp_k`:
// rank. `sexp_iters`: iterations. `sexp_step`:
// OptSpace's step_size. `sexp_dm`: also return the
// distances. `sexp_debug`: also return intermediate
// results for the tests.
//
// Returns list(scores, loadings, eig, k, cv, cv_sd,
// n_iters, dist, ss, lanczos_steps, lanczos_converged,
// threads, sv, debug): scores n x r (u * s for
// training samples; gemelli's projection times s for
// test samples), loadings m x r (v, the tables'
// features stacked), eig (s^2), the cross-validation
// error's mean and sd over the tables after each
// iteration, the training values' sum of squares, and
// gemelli's singular values s.
//======================================================
SEXP C_rpca_joint(
    SEXP sexp_tabs, SEXP sexp_test, SEXP sexp_k, SEXP sexp_iters,
    SEXP sexp_step, SEXP sexp_dm, SEXP sexp_debug, SEXP sexp_n_threads ) {

  int    T         = length(sexp_tabs);
  int    n_all     = length(sexp_test);
  int    r         = asInteger(sexp_k);
  int    max_iter  = asInteger(sexp_iters);
  double step      = asReal(sexp_step);
  int    want_dm   = asLogical(sexp_dm);
  int    debug     = asLogical(sexp_debug);
  int    n_threads = asInteger(sexp_n_threads);

  if (T < 1 || r < 1 || r > RJ_MAX_K || max_iter < 1 || n_threads < 1 || !(step > 0))
    error("Invalid arguments to C_rpca_joint()."); // # nocov

  rj_in_t *in = (rj_in_t *) R_alloc(T, sizeof(rj_in_t));
  int      m  = 0;
  for (int t = 0; t < T; t++) {
    in[t] = rj_in(VECTOR_ELT(sexp_tabs, t));
    m    += in[t].m;
  }

  SEXP sexp_scores   = PROTECT(allocMatrix(REALSXP, n_all, r));
  SEXP sexp_loadings = PROTECT(allocMatrix(REALSXP, m, r));
  SEXP sexp_eig      = PROTECT(allocVector(REALSXP, r));
  SEXP sexp_cv       = PROTECT(allocVector(REALSXP, max_iter));
  SEXP sexp_cv_sd    = PROTECT(allocVector(REALSXP, max_iter));
  SEXP sexp_cv_t     = PROTECT(allocMatrix(REALSXP, T, max_iter));

  rj_fit_t fit = {
    .scores    = REAL(sexp_scores),
    .loadings  = REAL(sexp_loadings),
    .eig       = REAL(sexp_eig),
    .cv        = REAL(sexp_cv),
    .cv_sd     = REAL(sexp_cv_sd),
    .cv_tables = REAL(sexp_cv_t) };

  rpca_joint_fit(
    in, T, LOGICAL(sexp_test), n_all, r, max_iter, step, debug, n_threads, &fit );

  const char *names[] = {
    "scores", "loadings", "eig", "k", "cv", "cv_sd", "n_iters", "dist", "ss",
    "lanczos_steps", "lanczos_converged", "threads", "sv", "debug", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(res,  0, sexp_scores);
  SET_VECTOR_ELT(res,  1, sexp_loadings);
  SET_VECTOR_ELT(res,  2, sexp_eig);
  SET_VECTOR_ELT(res,  3, ScalarInteger(r));
  SET_VECTOR_ELT(res,  4, sexp_cv);
  SET_VECTOR_ELT(res,  5, sexp_cv_sd);
  SET_VECTOR_ELT(res,  6, ScalarInteger(max_iter));
  if (want_dm) SET_VECTOR_ELT(res, 7, rpca_dist(fit.gemelli, n_all, r, n_threads));
  SET_VECTOR_ELT(res,  8, ScalarReal(fit.ss));
  SET_VECTOR_ELT(res,  9, ScalarInteger(fit.lz_steps));
  SET_VECTOR_ELT(res, 10, ScalarLogical(fit.lz_conv));
  SET_VECTOR_ELT(res, 11, ScalarInteger(fit.n_threads));
  SET_VECTOR_ELT(res, 12, copy_real(allocVector(REALSXP, r), fit.sv));

  if (debug) {
    int n = fit.n;
    const char *dn[] = { "u0", "v0", "s0", "sv0", "u", "s", "v", "gemelli", "cv_tables", "" };
    SEXP dbg = PROTECT(mkNamed(VECSXP, dn));
    SEXP d   = allocVector(REALSXP, r);
    SET_VECTOR_ELT(dbg, 3, d);
    for (int a = 0; a < r; a++) REAL(d)[a] = fit.sv0[r - 1 - a];
    SET_VECTOR_ELT(dbg, 0, row_major(fit.u0, n, r));
    SET_VECTOR_ELT(dbg, 1, row_major(fit.v0, m, r));
    SET_VECTOR_ELT(dbg, 2, row_major(fit.s0, r, r));
    SET_VECTOR_ELT(dbg, 4, row_major(fit.u, n, r));
    SET_VECTOR_ELT(dbg, 5, row_major(fit.s, r, r));
    SET_VECTOR_ELT(dbg, 6, row_major(fit.v, m, r));
    SET_VECTOR_ELT(dbg, 7, row_major(fit.gemelli, n_all, r));
    SET_VECTOR_ELT(dbg, 8, sexp_cv_t);
    SET_VECTOR_ELT(res, 13, dbg);
    UNPROTECT(1);
  }

  UNPROTECT(7);
  return res;
}

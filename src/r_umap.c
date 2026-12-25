// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/umap.c.

#include "mieco.h"
#include "umap.h"


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


//======================================================
// Returns list(idx, dist, sigma, rho,
// n_failures, p, j, x, n_components): the n x k
// neighbour indices (1-based) and distances, each point's
// sigma and rho, and the symmetric fuzzy graph by rows
// (0-based p and j). `sexp_dbl` is c(local_connectivity,
// bandwidth, set_op_mix_ratio).
//======================================================
SEXP C_umap_graph(SEXP sexp_dist, SEXP sexp_n, SEXP sexp_k, SEXP sexp_dbl, SEXP sexp_n_threads) {

  int n         = asInteger(sexp_n);
  int k         = asInteger(sexp_k);
  int n_threads = asInteger(sexp_n_threads);

  if (n < 2 || k < 2 || k > n || n_threads < 1 ||
      (size_t) XLENGTH(sexp_dist) != (size_t) n * (n - 1) / 2 ||
      (size_t) n * k > INT_MAX)
    error("Invalid arguments to C_umap_graph()."); // # nocov

  SEXP sexp_idx   = PROTECT(allocMatrix(INTSXP,  n, k));
  SEXP sexp_ndist = PROTECT(allocMatrix(REALSXP, n, k));
  SEXP sexp_sigma = PROTECT(allocVector(REALSXP, n));
  SEXP sexp_rho   = PROTECT(allocVector(REALSXP, n));

  const double *dbl = REAL(sexp_dbl);
  umap_graph_t  g;
  umap_graph(
    REAL(sexp_dist), n, k, dbl[0], dbl[1], dbl[2], n_threads,
    INTEGER(sexp_idx), REAL(sexp_ndist), REAL(sexp_sigma), REAL(sexp_rho), &g );

  int  nnz    = g.p[n];
  SEXP sexp_p = PROTECT(allocVector(INTSXP, n + 1));
  SEXP sexp_j = PROTECT(allocVector(INTSXP, nnz));
  SEXP sexp_x = PROTECT(copy_real(allocVector(REALSXP, nnz), g.x));
  memcpy(INTEGER(sexp_p), g.p, ((size_t) n + 1) * sizeof(int));
  if (nnz > 0) memcpy(INTEGER(sexp_j), g.j, (size_t) nnz * sizeof(int));

  const char *names[] = {
    "idx", "dist", "sigma", "rho", "n_failures", "p", "j", "x", "n_components", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_idx);
  SET_VECTOR_ELT(sexp_result, 1, sexp_ndist);
  SET_VECTOR_ELT(sexp_result, 2, sexp_sigma);
  SET_VECTOR_ELT(sexp_result, 3, sexp_rho);
  SET_VECTOR_ELT(sexp_result, 4, ScalarInteger(g.n_failures));
  SET_VECTOR_ELT(sexp_result, 5, sexp_p);
  SET_VECTOR_ELT(sexp_result, 6, sexp_j);
  SET_VECTOR_ELT(sexp_result, 7, sexp_x);
  SET_VECTOR_ELT(sexp_result, 8, ScalarInteger(g.n_components));

  UNPROTECT(8);
  return sexp_result;
}


//======================================================
// `sexp_graph` is C_umap_graph()'s result.
// Returns list(vectors, values, converged): the n x k
// unit eigenvectors of L for its 2nd to (k + 1)th
// smallest eigenvalues, in that order, and those
// eigenvalues. Each vector's largest coordinate in
// absolute value is positive.
//======================================================
SEXP C_umap_spectral(SEXP sexp_graph, SEXP sexp_k, SEXP sexp_n_threads) {

  SEXP sexp_p = VECTOR_ELT(sexp_graph, 5);
  int  n         = (int) XLENGTH(sexp_p) - 1;
  int  nev       = asInteger(sexp_k);
  int  n_threads = asInteger(sexp_n_threads);

  if (n < 3 || nev < 1 || nev > n - 2 || n_threads < 1)
    error("Invalid arguments to C_umap_spectral()."); // # nocov

  SEXP sexp_vec = PROTECT(allocMatrix(REALSXP, n, nev));
  SEXP sexp_val = PROTECT(allocVector(REALSXP, nev));

  int converged = umap_spectral(
    INTEGER(sexp_p), INTEGER(VECTOR_ELT(sexp_graph, 6)),
    REAL(VECTOR_ELT(sexp_graph, 7)), n, nev, n_threads, REAL(sexp_vec),
    REAL(sexp_val) );

  const char *names[] = { "vectors", "values", "converged", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_vec);
  SET_VECTOR_ELT(sexp_result, 1, sexp_val);
  SET_VECTOR_ELT(sexp_result, 2, ScalarLogical(converged));

  UNPROTECT(3);
  return sexp_result;
}


//======================================================
// What C_umap_sgd() and C_largevis_sgd() share: elements
// `at`, at + 1 and at + 2 of the list `sexp_graph` are the
// symmetric graph by rows (0-based offsets, column indices,
// and weights).
//======================================================
static SEXP sgd_layout(
    int largevis, SEXP sexp_graph, int at, SEXP sexp_init, SEXP sexp_n_epochs,
    const double *dbl, SEXP sexp_seeds, SEXP sexp_n_threads ) {

  SEXP sexp_p = VECTOR_ELT(sexp_graph, at);
  SEXP sexp_j = VECTOR_ELT(sexp_graph, at + 1);
  SEXP sexp_x = VECTOR_ELT(sexp_graph, at + 2);

  int n         = (int) XLENGTH(sexp_p) - 1;
  int n_epochs  = asInteger(sexp_n_epochs);
  int n_threads = asInteger(sexp_n_threads);
  int ndim      = (n > 0) ? (int) (XLENGTH(sexp_init) / n) : 0;

  if (n < 1 || ndim < 1 || n_epochs < 0 || n_threads < 1 ||
      (size_t) XLENGTH(sexp_init) != (size_t) n * ndim ||
      (isReal(sexp_seeds) && (size_t) XLENGTH(sexp_seeds) != 2 * (size_t) n * n_epochs))
    error("Invalid arguments to sgd_layout()."); // # nocov

  const double *given = isReal(sexp_seeds) ? REAL(sexp_seeds) : NULL;
  int           seed  = given ? 0 : asInteger(sexp_seeds);

  SEXP sexp_result = PROTECT(allocMatrix(REALSXP, n, ndim));

  if (largevis)
    largevis_sgd(
      INTEGER(sexp_p), INTEGER(sexp_j), REAL(sexp_x), n, REAL(sexp_init), ndim,
      n_epochs, (float) dbl[0], dbl + 1, seed, given, n_threads,
      REAL(sexp_result) );
  else
    umap_sgd(
      INTEGER(sexp_p), INTEGER(sexp_j), REAL(sexp_x), n, REAL(sexp_init), ndim,
      n_epochs, (float) dbl[0], (float) dbl[1], (float) dbl[2], dbl + 3, seed,
      given, n_threads, REAL(sexp_result) );

  UNPROTECT(1);
  return sexp_result;
}


//======================================================
// `sexp_graph` is C_umap_graph()'s result,
// `sexp_init` the n x k starting coordinates, `sexp_dbl`
// c(a, b, gamma, learning_rate, negative_sample_rate,
// beta1, beta2, eps) (the last three for Adam),
// `sexp_seeds` either an integer seed or the
// 2 * n * n_epochs per-vertex seeds (doubles in
// [0, 2^32)), epoch by epoch. Returns the n x k
// coordinates (not centered).
//======================================================
SEXP C_umap_sgd(
    SEXP sexp_graph, SEXP sexp_init, SEXP sexp_n_epochs, SEXP sexp_dbl,
    SEXP sexp_seeds, SEXP sexp_n_threads ) {
  return sgd_layout(
    0, sexp_graph, 5, sexp_init, sexp_n_epochs, REAL(sexp_dbl), sexp_seeds,
    sexp_n_threads );
}


//======================================================
// LargeVis's layout: as C_umap_sgd(), but
// `sexp_graph` is C_tsne_p()'s sparse affinities, and
// `sexp_dbl` c(gamma, learning_rate, negative_sample_rate,
// beta1, beta2, eps).
//======================================================
SEXP C_largevis_sgd(
    SEXP sexp_graph, SEXP sexp_init, SEXP sexp_n_epochs, SEXP sexp_dbl,
    SEXP sexp_seeds, SEXP sexp_n_threads ) {
  return sgd_layout(
    1, sexp_graph, 0, sexp_init, sexp_n_epochs, REAL(sexp_dbl), sexp_seeds,
    sexp_n_threads );
}


// A copy of the matrix `sexp_x`, each column centred and
// scaled to standard deviation `sexp_sdev` (umap_scale()).
// No column may be constant.
SEXP C_umap_scale(SEXP sexp_x, SEXP sexp_sdev) {

  int n = nrows(sexp_x), k = ncols(sexp_x);

  SEXP sexp_result = PROTECT(allocMatrix(REALSXP, n, k));
  umap_scale(REAL(sexp_x), n, k, asReal(sexp_sdev), REAL(sexp_result));

  UNPROTECT(1);
  return sexp_result;
}


// `len` deviates from PCG stream `seed`: uniform on
// [-10, 10) for kind 0, standard normal for kind 1.
SEXP C_umap_rand(SEXP sexp_len, SEXP sexp_kind, SEXP sexp_seed) {

  R_xlen_t len = (R_xlen_t) asReal(sexp_len);

  SEXP sexp_result = PROTECT(allocVector(REALSXP, len));
  umap_rand(len, asInteger(sexp_kind), asInteger(sexp_seed), REAL(sexp_result));

  UNPROTECT(1);
  return sexp_result;
}


// c(a, b) for `spread` and `min_dist`, both positive and
// finite (checked in R).
SEXP C_umap_ab(SEXP sexp_spread, SEXP sexp_min_dist) {

  SEXP sexp_ab = PROTECT(allocVector(REALSXP, 2));
  umap_ab(asReal(sexp_spread), asReal(sexp_min_dist), REAL(sexp_ab), REAL(sexp_ab) + 1);

  UNPROTECT(1);
  return sexp_ab;
}

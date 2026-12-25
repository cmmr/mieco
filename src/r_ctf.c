// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/ctf.c.

#include "mieco.h"
#include "ctf.h"


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


// A row-major n x R matrix as an R matrix (n x R), its columns in `ord`
// (NULL: as they are).
static SEXP ctf_matrix(const double *M, int n, int R, const int *ord) {
  SEXP x = PROTECT(allocMatrix(REALSXP, n, R));
  for (int q = 0; q < R; q++)
    for (int i = 0; i < n; i++)
      REAL(x)[(size_t) q * n + i] = M[(size_t) i * R + (ord ? ord[q] : q)];
  UNPROTECT(1);
  return x;
}


//======================================================
// CTF of the tensor with observed entries (ei, ej, ek,
// ev) (0-based, sorted by subject), I x J x K, at rank
// R. With `debug`, also the power method's factors and
// eigenvalues (in gemelli's component order).
//
// Returns list(lambda, A, B, C, scores, loadings, eig,
// n_iters, cost, threads[, lambda0, A0, B0, C0]):
// lambda the eigenvalues, decreasing, with the factors'
// columns in that order (I x R, J x R, K x R); scores
// (I x R) and loadings (J x R) of the PCA of A diag(
// lambda) B', with eig (s^2, largest first); the ALS
// iterations run, and the relative error after each.
//======================================================
SEXP C_ctf(
    SEXP sexp_ei, SEXP sexp_ej, SEXP sexp_ek, SEXP sexp_ev, SEXP sexp_dims,
    SEXP sexp_R, SEXP sexp_max_iters, SEXP sexp_max_power_iters,
    SEXP sexp_n_starts, SEXP sexp_tol, SEXP sexp_debug, SEXP sexp_n_threads ) {

  int    I = INTEGER(sexp_dims)[0], J = INTEGER(sexp_dims)[1], K = INTEGER(sexp_dims)[2];
  int    R          = asInteger(sexp_R);
  int    max_iters  = asInteger(sexp_max_iters);
  int    max_pit    = asInteger(sexp_max_power_iters);
  int    n_starts   = asInteger(sexp_n_starts);
  double tol        = asReal(sexp_tol);
  int    debug      = asLogical(sexp_debug);
  int    n_threads  = asInteger(sexp_n_threads);
  int    nnz        = length(sexp_ev);

  if (R < 1 || R > CTF_MAX_K || I < 1 || J < 1 || K < 1 || nnz < 1)
    error("Invalid arguments to C_ctf()."); // # nocov

  ctf_fit_t fit;
  ctf_fit(
    INTEGER(sexp_ei), INTEGER(sexp_ej), INTEGER(sexp_ek), REAL(sexp_ev), nnz,
    I, J, K, R, max_iters, max_pit, n_starts, tol, debug, n_threads, &fit );

  const char *names[] = {
    "lambda", "A", "B", "C", "scores", "loadings", "eig", "n_iters", "cost",
    "threads", "lambda0", "A0", "B0", "C0", "" };
  SEXP res      = PROTECT(mkNamed(VECSXP, names));
  SEXP sexp_lam = allocVector(REALSXP, R);
  SET_VECTOR_ELT(res, 0, sexp_lam);
  for (int q = 0; q < R; q++) REAL(sexp_lam)[q] = fit.lambda[fit.ord[q]];
  SET_VECTOR_ELT(res, 1, ctf_matrix(fit.A, I, R, fit.ord));
  SET_VECTOR_ELT(res, 2, ctf_matrix(fit.B, J, R, fit.ord));
  SET_VECTOR_ELT(res, 3, ctf_matrix(fit.C, K, R, fit.ord));
  SET_VECTOR_ELT(res, 4, copy_real(allocMatrix(REALSXP, I, R), fit.scores));
  SET_VECTOR_ELT(res, 5, copy_real(allocMatrix(REALSXP, J, R), fit.loadings));
  SET_VECTOR_ELT(res, 6, copy_real(allocVector(REALSXP, R), fit.eig));
  SET_VECTOR_ELT(res, 7, ScalarInteger(fit.n_iters));
  SET_VECTOR_ELT(res, 8, copy_real(allocVector(REALSXP, fit.n_iters), fit.cost));
  SET_VECTOR_ELT(res, 9, ScalarInteger(fit.n_threads));
  if (debug) {
    SET_VECTOR_ELT(res, 10, copy_real(allocVector(REALSXP, R), fit.lambda0));
    SET_VECTOR_ELT(res, 11, ctf_matrix(fit.A0, I, R, NULL));
    SET_VECTOR_ELT(res, 12, ctf_matrix(fit.B0, J, R, NULL));
    SET_VECTOR_ELT(res, 13, ctf_matrix(fit.C0, K, R, NULL));
  }

  UNPROTECT(1);
  return res;
}


//======================================================
// Euclidean distances between the rows of x (an n x r
// matrix), as a dist object's values.
//======================================================
SEXP C_ctf_dist(SEXP sexp_x, SEXP sexp_n_threads) {
  int     n = nrows(sexp_x), r = ncols(sexp_x);
  double *U = (double *) R_alloc((size_t) n * r + 1, sizeof(double));
  for (int i = 0; i < n; i++)
    for (int a = 0; a < r; a++)
      U[(size_t) i * r + a] = REAL(sexp_x)[(size_t) a * n + i];
  return rpca_dist(U, n, r, asInteger(sexp_n_threads));
}

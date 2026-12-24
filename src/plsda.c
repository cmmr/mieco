// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/plsda.c.

#include "mieco.h"
#include "plsda.h"


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


//======================================================
// PLS regression of the n x g matrix Y
// (centred and, if `scale`, scaled, by the caller) on
// the table, as pca_table_init() reads it.
//
// Returns list(scores (n x k), weights (p x k),
// loadings (p x k), y_loadings (g x k), eig (k), total,
// sv (k)), where k is the number of components fitted
// (at most sexp_k): eig is each component's variance of
// X, |t|^2 |p|^2 / (n - 1); total the squared Frobenius
// norm of A (so trace = total / (n - 1)); sv the top
// singular value of X_a' Y_a.
//======================================================
SEXP C_plsda(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm,
    SEXP sexp_pseudocount, SEXP sexp_scale, SEXP sexp_y,
    SEXP sexp_k, SEXP sexp_n_threads ) {

  int    norm        = asInteger(sexp_norm);
  double pseudocount = asReal(sexp_pseudocount);
  int    scale       = asLogical(sexp_scale) == TRUE;
  int    max_k       = asInteger(sexp_k);
  int    n_threads   = asInteger(sexp_n_threads);
  int    g           = ncols(sexp_y);

  if (max_k < 1 || n_threads < 1 || g < 1 || !isReal(sexp_y))
    error("Invalid arguments to C_plsda()."); // # nocov

  init_n_ptrs(10);

  pca_table_t tbl;
  double total = pca_table_init(
    sexp_counts, sexp_margin, norm, pseudocount, scale, n_threads, &tbl );

  int n = tbl.n, p = tbl.p;

  if (nrows(sexp_y) != n) {
    free_all();                                 // # nocov
    error("Invalid arguments to C_plsda().");   // # nocov
  }

  pls_fit_t fit;
  pls_fit(&tbl, REAL(sexp_y), g, max_k, n_threads, &fit);
  int k = fit.k;

  free_all();

  const char *names[] = {
    "scores", "weights", "loadings", "y_loadings", "eig", "total", "sv", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, copy_real(allocMatrix(REALSXP, n, k), fit.scores));
  SET_VECTOR_ELT(sexp_result, 1, copy_real(allocMatrix(REALSXP, p, k), fit.weights));
  SET_VECTOR_ELT(sexp_result, 2, copy_real(allocMatrix(REALSXP, p, k), fit.loadings));
  SET_VECTOR_ELT(sexp_result, 3, copy_real(allocMatrix(REALSXP, g, k), fit.y_loadings));
  SET_VECTOR_ELT(sexp_result, 4, copy_real(allocVector(REALSXP, k), fit.eig));
  SET_VECTOR_ELT(sexp_result, 5, ScalarReal(total));
  SET_VECTOR_ELT(sexp_result, 6, copy_real(allocVector(REALSXP, k), fit.sv));

  UNPROTECT(1);
  return sexp_result;
}

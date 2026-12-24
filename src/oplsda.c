// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/oplsda.c.

#include "mieco.h"
#include "oplsda.h"


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


//======================================================
// O-PLS of the n-vector y (centred and, if
// `scale`, scaled, by the caller) on the table, as
// pca_table_init() reads it, with up to sexp_k
// orthogonal components.
//
// Returns list(scores (n x (1 + k)), weights, loadings
// (p x (1 + k)), y_loading, eig (1 + k), total), where
// k is the number of orthogonal components fitted and
// column 1 is the predictive component; or NULL if
// A'y is 0, beyond rounding error (no predictive
// component).
//======================================================
SEXP C_oplsda(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm,
    SEXP sexp_pseudocount, SEXP sexp_scale, SEXP sexp_y,
    SEXP sexp_k, SEXP sexp_n_threads ) {

  int    norm        = asInteger(sexp_norm);
  double pseudocount = asReal(sexp_pseudocount);
  int    scale       = asLogical(sexp_scale) == TRUE;
  int    max_k       = asInteger(sexp_k);
  int    n_threads   = asInteger(sexp_n_threads);

  if (max_k < 0 || n_threads < 1 || !isReal(sexp_y))
    error("Invalid arguments to C_oplsda()."); // # nocov

  init_n_ptrs(10);

  pca_table_t tbl;
  double total = pca_table_init(
    sexp_counts, sexp_margin, norm, pseudocount, scale, n_threads, &tbl );

  int n = tbl.n, p = tbl.p;

  if (length(sexp_y) != n) {
    free_all();                                 // # nocov
    error("Invalid arguments to C_oplsda().");  // # nocov
  }

  opls_fit_t fit;
  int found = opls_fit(&tbl, total, REAL(sexp_y), max_k, n_threads, &fit);

  free_all();
  if (!found) return R_NilValue;

  int kk = fit.k;

  const char *names[] = {
    "scores", "weights", "loadings", "y_loading", "eig", "total", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, copy_real(allocMatrix(REALSXP, n, kk), fit.scores));
  SET_VECTOR_ELT(sexp_result, 1, copy_real(allocMatrix(REALSXP, p, kk), fit.weights));
  SET_VECTOR_ELT(sexp_result, 2, copy_real(allocMatrix(REALSXP, p, kk), fit.loadings));
  SET_VECTOR_ELT(sexp_result, 3, ScalarReal(fit.y_loading));
  SET_VECTOR_ELT(sexp_result, 4, copy_real(allocVector(REALSXP, kk), fit.eig));
  SET_VECTOR_ELT(sexp_result, 5, ScalarReal(total));

  UNPROTECT(1);
  return sexp_result;
}

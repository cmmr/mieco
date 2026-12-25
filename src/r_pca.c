// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/pca.c.

#include "mieco.h"
#include "pca.h"


//======================================================
// pca_table_set() on a table of R's. The caller must call
// init_n_ptrs() first (each table uses a few safe_malloc
// slots; 10 is ample for one) and free_all() when done
// with the products.
//======================================================
double pca_table_init(
    SEXP sexp_counts, SEXP sexp_margin, int norm, double pseudocount,
    int scale, int n_threads, pca_table_t *t ) {

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  return pca_table_set(em, norm, pseudocount, scale, n_threads, t);
}


//======================================================
// Returns list(scores, loadings, eig, total,
// steps, converged, resid): scores n x k (U * S), loadings
// p x k (V), eig the k values s^2, and total the sum of
// all s^2 (squared Frobenius norm of A). Axes with s^2 <= 0
// have scores and loadings of 0.
//======================================================
SEXP C_pca(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm,
    SEXP sexp_pseudocount, SEXP sexp_k, SEXP sexp_scale,
    SEXP sexp_n_threads ) {

  int    norm        = asInteger(sexp_norm);
  double pseudocount = asReal(sexp_pseudocount);
  int    k           = asInteger(sexp_k);
  int    scale       = asLogical(sexp_scale);
  int    n_threads   = asInteger(sexp_n_threads);

  init_n_ptrs(10);

  pca_table_t tbl;
  double total = pca_table_init(
    sexp_counts, sexp_margin, norm, pseudocount, scale, n_threads, &tbl );

  int n = tbl.n, p = tbl.p;

  if (k < 1 || k > n - 1 || k > p) {
    free_all();                                       // # nocov
    error("Invalid arguments to C_pca().");           // # nocov
  }

  SEXP sexp_scores   = PROTECT(allocMatrix(REALSXP, n, k));
  SEXP sexp_loadings = PROTECT(allocMatrix(REALSXP, p, k));
  SEXP sexp_eig      = PROTECT(allocVector(REALSXP, k));
  SEXP sexp_res      = PROTECT(allocVector(REALSXP, k));

  int steps, converged;
  pca_axes(
    &tbl, total, k, n_threads, REAL(sexp_scores), REAL(sexp_loadings),
    REAL(sexp_eig), REAL(sexp_res), &steps, &converged );

  free_all();

  const char *names[] = {
    "scores", "loadings", "eig", "total", "steps", "converged", "resid", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_scores);
  SET_VECTOR_ELT(sexp_result, 1, sexp_loadings);
  SET_VECTOR_ELT(sexp_result, 2, sexp_eig);
  SET_VECTOR_ELT(sexp_result, 3, ScalarReal(total));
  SET_VECTOR_ELT(sexp_result, 4, ScalarInteger(steps));
  SET_VECTOR_ELT(sexp_result, 5, ScalarLogical(converged));
  SET_VECTOR_ELT(sexp_result, 6, sexp_res);

  UNPROTECT(5);
  return sexp_result;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/splsda.c.

#include "mieco.h"
#include "splsda.h"


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


//======================================================
// The fit. Y (n x g) is the centred (and, if `scale`,
// scaled) dummy matrix; keep (length k) the features kept
// per component.
//
// Returns list(scores (n x k'), weights (p x k'),
// loadings (p x k'), y_loadings (g x k'), eig (k'),
// total, n_iters (k'), converged (k'), center (p),
// weight (p)), for the k' <= k components fitted. eig,
// total: as C_plsda(). center, weight: each feature's
// mean and 1 / sd (pca_table_stats()).
//======================================================
SEXP C_splsda(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm,
    SEXP sexp_pseudocount, SEXP sexp_scale, SEXP sexp_y, SEXP sexp_keep,
    SEXP sexp_max_iters, SEXP sexp_tol, SEXP sexp_n_threads ) {

  int    norm        = asInteger(sexp_norm);
  double pseudocount = asReal(sexp_pseudocount);
  int    scale       = asLogical(sexp_scale) == TRUE;
  int    max_k       = length(sexp_keep);
  int    max_iters   = asInteger(sexp_max_iters);
  double tol         = asReal(sexp_tol);
  int    n_threads   = asInteger(sexp_n_threads);
  int    g           = ncols(sexp_y);

  if (max_k < 1 || n_threads < 1 || g < 1 || !isReal(sexp_y) ||
      !isInteger(sexp_keep) || max_iters < 1)
    error("Invalid arguments to C_splsda()."); // # nocov

  const int *keep = INTEGER(sexp_keep);

  init_n_ptrs(10);

  pca_table_t tbl;
  double total = pca_table_init(
    sexp_counts, sexp_margin, norm, pseudocount, scale, n_threads, &tbl );

  int n = tbl.n, p = tbl.p;

  if (nrows(sexp_y) != n) {
    free_all();                                 // # nocov
    error("Invalid arguments to C_splsda().");  // # nocov
  }

  spls_fit_t fit;
  splsda_fit(&tbl, REAL(sexp_y), g, keep, max_k, max_iters, tol, n_threads, &fit);
  int k = fit.k;

  SEXP sexp_mu = PROTECT(allocVector(REALSXP, p));
  SEXP sexp_wf = PROTECT(allocVector(REALSXP, p));
  pca_table_stats(&tbl, REAL(sexp_mu), REAL(sexp_wf));

  free_all();

  const char *names[] = {
    "scores", "weights", "loadings", "y_loadings", "eig", "total",
    "n_iters", "converged", "center", "weight", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, copy_real(allocMatrix(REALSXP, n, k), fit.scores));
  SET_VECTOR_ELT(sexp_result, 1, copy_real(allocMatrix(REALSXP, p, k), fit.weights));
  SET_VECTOR_ELT(sexp_result, 2, copy_real(allocMatrix(REALSXP, p, k), fit.loadings));
  SET_VECTOR_ELT(sexp_result, 3, copy_real(allocMatrix(REALSXP, g, k), fit.y_loadings));
  SET_VECTOR_ELT(sexp_result, 4, copy_real(allocVector(REALSXP, k), fit.eig));
  SET_VECTOR_ELT(sexp_result, 5, ScalarReal(total));
  SEXP sexp_its = allocVector(INTSXP, k); SET_VECTOR_ELT(sexp_result, 6, sexp_its);
  SEXP sexp_cvg = allocVector(LGLSXP, k); SET_VECTOR_ELT(sexp_result, 7, sexp_cvg);
  for (int a = 0; a < k; a++) {
    INTEGER(sexp_its)[a] = fit.n_iters[a];
    LOGICAL(sexp_cvg)[a] = fit.converged[a];
  }
  SET_VECTOR_ELT(sexp_result, 8, sexp_mu);
  SET_VECTOR_ELT(sexp_result, 9, sexp_wf);

  UNPROTECT(3);
  return sexp_result;
}



//======================================================
// Scores of new samples. `counts` is any table (samples
// by `margin`) with the fit's features in order; norm and pseudocount as the fit's; center,
// weight from C_splsda(); Ws (p x k) the rotations
// W (P'W)^-1. Returns the n x k scores.
//======================================================
SEXP C_splsda_project(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm,
    SEXP sexp_pseudocount, SEXP sexp_center, SEXP sexp_weight,
    SEXP sexp_ws, SEXP sexp_n_threads ) {

  int    norm        = asInteger(sexp_norm);
  double pseudocount = asReal(sexp_pseudocount);
  int    n_threads   = asInteger(sexp_n_threads);
  int    p           = length(sexp_center);
  int    k           = ncols(sexp_ws);

  if (n_threads < 1 || nrows(sexp_ws) != p || length(sexp_weight) != p)
    error("Invalid arguments to C_splsda_project()."); // # nocov

  init_n_ptrs(10);

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  spls_new_table(em, norm, pseudocount, n_threads);
  if (em->n_otus != p) {
    free_all();                                         // # nocov
    error("Invalid arguments to C_splsda_project().");  // # nocov
  }

  int     n = em->n_samples;
  double *a = (double *) R_alloc(((size_t) p + 2) * (k > 0 ? k : 1), sizeof(double));

  SEXP sexp_out = PROTECT(allocMatrix(REALSXP, n, k));
  spls_project(em, REAL(sexp_center), REAL(sexp_weight), REAL(sexp_ws), p, k, REAL(sexp_out), a);

  free_all();
  UNPROTECT(1);
  return sexp_out;
}



//======================================================
// One cross-validation fold of splsda_tune(), for component h = length(keep_prev) + 1.
// Fits components 1..h-1 to the training table with
// keep_prev, then component h once for each number of
// features in `cand`, and gives the scores of the test
// samples for each. Both tables are triplets with
// samples in rows (margin 1), with the same features.
//
// Returns list(k (components 1..h-1 fitted), t_prev
// (n x (h-1) training scores), q_prev (g x (h-1)),
// t (n x m: component h's training scores per
// candidate), q (g x m), test (n_test x h x m: the test
// scores per candidate), fitted (m, logical)). When
// fewer than h - 1 components could be fitted, or
// component h for a candidate, its test scores are NA.
//======================================================
SEXP C_splsda_cv(
    SEXP sexp_train, SEXP sexp_test, SEXP sexp_norm,
    SEXP sexp_pseudocount, SEXP sexp_scale, SEXP sexp_y,
    SEXP sexp_keep_prev, SEXP sexp_cand,
    SEXP sexp_max_iters, SEXP sexp_tol, SEXP sexp_n_threads ) {

  int    norm        = asInteger(sexp_norm);
  double pseudocount = asReal(sexp_pseudocount);
  int    scale       = asLogical(sexp_scale) == TRUE;
  int    h1          = length(sexp_keep_prev);  // h - 1
  int    h           = h1 + 1;
  int    m           = length(sexp_cand);
  int    max_iters   = asInteger(sexp_max_iters);
  double tol         = asReal(sexp_tol);
  int    n_threads   = asInteger(sexp_n_threads);
  int    g           = ncols(sexp_y);

  if (m < 1 || n_threads < 1 || g < 1 || !isReal(sexp_y) || max_iters < 1 ||
      !isInteger(sexp_keep_prev) || !isInteger(sexp_cand))
    error("Invalid arguments to C_splsda_cv()."); // # nocov

  const int *keep_prev = INTEGER(sexp_keep_prev);
  const int *cand      = INTEGER(sexp_cand);
  SEXP       one       = PROTECT(ScalarInteger(1));

  init_n_ptrs(20);

  // The test table first: pca_table_init() keeps pointers
  // into its own ecomatrix, which this one doesn't touch.
  ecomatrix_t *te = new_ecomatrix(sexp_test, one);
  spls_new_table(te, norm, pseudocount, n_threads);

  pca_table_t tbl;
  pca_table_init(sexp_train, one, norm, pseudocount, scale, n_threads, &tbl);

  int n = tbl.n, p = tbl.p, nt = te->n_samples;

  if (nrows(sexp_y) != n || te->n_otus != p) {
    free_all();                                    // # nocov
    error("Invalid arguments to C_splsda_cv().");  // # nocov
  }

  SEXP sexp_tprev = PROTECT(allocMatrix(REALSXP, n, h1));
  SEXP sexp_qprev = PROTECT(allocMatrix(REALSXP, g, h1));
  SEXP sexp_t     = PROTECT(allocMatrix(REALSXP, n, m));
  SEXP sexp_q     = PROTECT(allocMatrix(REALSXP, g, m));
  SEXP sexp_tst   = PROTECT(alloc3DArray(REALSXP, nt, h, m));
  SEXP sexp_fit   = PROTECT(allocVector(LGLSXP, m));

  spls_cv_t res;
  res.t_prev = REAL(sexp_tprev);
  res.q_prev = REAL(sexp_qprev);
  res.t      = REAL(sexp_t);
  res.q      = REAL(sexp_q);
  res.test   = REAL(sexp_tst);
  res.fitted = LOGICAL(sexp_fit);
  int k = splsda_cv_fold(
    &tbl, te, REAL(sexp_y), g, keep_prev, h1, cand, m, max_iters, tol,
    n_threads, &res );

  free_all();

  const char *names[] = { "k", "t_prev", "q_prev", "t", "q", "test", "fitted", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, ScalarInteger(k));
  SET_VECTOR_ELT(sexp_result, 1, sexp_tprev);
  SET_VECTOR_ELT(sexp_result, 2, sexp_qprev);
  SET_VECTOR_ELT(sexp_result, 3, sexp_t);
  SET_VECTOR_ELT(sexp_result, 4, sexp_q);
  SET_VECTOR_ELT(sexp_result, 5, sexp_tst);
  SET_VECTOR_ELT(sexp_result, 6, sexp_fit);

  UNPROTECT(8);
  return sexp_result;
}

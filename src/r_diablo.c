// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/diablo.c.

#include "mieco.h"
#include "diablo.h"
#include "splsda.h" // spls_new_table()


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


//======================================================
// Reading the R arguments.
//======================================================
static void read_blocks(
    diablo_blocks_t *b, SEXP sexp_counts, SEXP sexp_margins, SEXP sexp_norms,
    SEXP sexp_pcs, SEXP sexp_scales, int n_threads ) {

  int Q = length(sexp_counts);
  b->Q     = Q;
  b->tbl   = (pca_table_t *) R_alloc(Q, sizeof(pca_table_t));
  b->p     = (int *)         R_alloc(Q, sizeof(int));
  b->total = (double *)      R_alloc(Q, sizeof(double));

  for (int q = 0; q < Q; q++) {
    SEXP m = PROTECT(ScalarInteger(INTEGER(sexp_margins)[q]));
    b->total[q] = pca_table_init(
      VECTOR_ELT(sexp_counts, q), m, INTEGER(sexp_norms)[q],
      REAL(sexp_pcs)[q], LOGICAL(sexp_scales)[q] == TRUE, n_threads, b->tbl + q );
    UNPROTECT(1);
    b->p[q] = b->tbl[q].p;
  }
}

static int args_ok(SEXP counts, SEXP margins, SEXP norms, SEXP pcs, SEXP scales) {
  int Q = length(counts);
  return Q >= 1 && isNewList(counts) && isInteger(margins) && isInteger(norms) &&
         isReal(pcs) && isLogical(scales) && length(margins) == Q &&
         length(norms) == Q && length(pcs) == Q && length(scales) == Q;
}


//======================================================
// The fit. counts: a list of the Q blocks (any table type);
// margins, norms, pseudocounts, scales: one per block; Y
// (n x g) the centred (and scaled) dummy matrix; keep: Q x k
// integer matrix; design: (Q + 1) x (Q + 1).
//
// Returns list(blocks, y_weights (g x k'), y_scores
// (n x k'), n_iters (k'), converged (k')), blocks being
// a list with, per block, list(scores (n x k'),
// weights (p x k'), loadings (p x k'), eig (k'), total,
// center (p), weight (p), ss (p: each column's sum of
// squares in the centred, scaled table), y_cross (p x g:
// the table's cross-product with Y)), for the k' <= k components
// fitted. Each component's signs follow the first
// block's largest score (positive), for every block
// and Y together.
//======================================================
SEXP C_diablo(
    SEXP sexp_counts, SEXP sexp_margins, SEXP sexp_norms, SEXP sexp_pcs,
    SEXP sexp_scales, SEXP sexp_y, SEXP sexp_keep, SEXP sexp_design,
    SEXP sexp_max_iters, SEXP sexp_tol, SEXP sexp_n_threads ) {

  int    max_iters = asInteger(sexp_max_iters);
  double tol       = asReal(sexp_tol);
  int    n_threads = asInteger(sexp_n_threads);
  int    Q         = length(sexp_counts);
  int    J         = Q + 1;
  int    g         = ncols(sexp_y);
  int    max_k     = ncols(sexp_keep);

  if (!args_ok(sexp_counts, sexp_margins, sexp_norms, sexp_pcs, sexp_scales) ||
      !isReal(sexp_y) || !isInteger(sexp_keep) || nrows(sexp_keep) != Q ||
      max_k < 1 || !isReal(sexp_design) || nrows(sexp_design) != J ||
      ncols(sexp_design) != J || g < 1 || max_iters < 1 || n_threads < 1)
    error("Invalid arguments to C_diablo()."); // # nocov

  init_n_ptrs(10 * Q + 10);

  diablo_blocks_t b;
  read_blocks(&b, sexp_counts, sexp_margins, sexp_norms, sexp_pcs, sexp_scales, n_threads);
  int n = b.tbl[0].n;
  for (int q = 1; q < Q; q++)
    if (b.tbl[q].n != n) { free_all(); error("Invalid arguments to C_diablo()."); } // # nocov
  if (nrows(sexp_y) != n) { free_all(); error("Invalid arguments to C_diablo()."); } // # nocov

  diablo_fit_t fit;
  diablo_fit(
    &b, REAL(sexp_y), g, INTEGER(sexp_keep), max_k, REAL(sexp_design),
    max_iters, tol, n_threads, &fit );
  int k = fit.k;

  SEXP sexp_blocks = PROTECT(allocVector(VECSXP, Q));
  const char *bnames[] = {
    "scores", "weights", "loadings", "eig", "total", "center", "weight",
    "ss", "y_cross", "" };

  for (int q = 0; q < Q; q++) {

    int p = b.p[q];
    SEXP sexp_b = PROTECT(mkNamed(VECSXP, bnames));
    SET_VECTOR_ELT(sexp_blocks, q, sexp_b);
    UNPROTECT(1);

    SET_VECTOR_ELT(sexp_b, 0, copy_real(allocMatrix(REALSXP, n, k), fit.scores[q]));
    SET_VECTOR_ELT(sexp_b, 1, copy_real(allocMatrix(REALSXP, p, k), fit.weights[q]));
    SET_VECTOR_ELT(sexp_b, 2, copy_real(allocMatrix(REALSXP, p, k), fit.loadings[q]));
    SET_VECTOR_ELT(sexp_b, 3, copy_real(allocVector(REALSXP, k), fit.eig[q]));
    SET_VECTOR_ELT(sexp_b, 4, ScalarReal(b.total[q]));
    SEXP s_mu  = allocVector(REALSXP, p);    SET_VECTOR_ELT(sexp_b, 5, s_mu);
    SEXP s_wf  = allocVector(REALSXP, p);    SET_VECTOR_ELT(sexp_b, 6, s_wf);
    SEXP s_ss  = allocVector(REALSXP, p);    SET_VECTOR_ELT(sexp_b, 7, s_ss);
    SEXP s_yx  = allocMatrix(REALSXP, p, g); SET_VECTOR_ELT(sexp_b, 8, s_yx);

    pca_table_stats(b.tbl + q, REAL(s_mu), REAL(s_wf));
    pca_table_ss(b.tbl + q, REAL(s_ss));
    pca_cross(b.tbl + q, REAL(sexp_y), g, REAL(s_yx), n_threads);
  }

  SEXP sexp_ay  = PROTECT(copy_real(allocMatrix(REALSXP, g, k), fit.y_weights));
  SEXP sexp_u   = PROTECT(copy_real(allocMatrix(REALSXP, n, k), fit.y_scores));
  SEXP sexp_its = PROTECT(allocVector(INTSXP, k));
  SEXP sexp_cvg = PROTECT(allocVector(LGLSXP, k));
  for (int h = 0; h < k; h++) {
    INTEGER(sexp_its)[h] = fit.n_iters[h];
    LOGICAL(sexp_cvg)[h] = fit.converged[h];
  }

  free_all();

  const char *names[] = { "blocks", "y_weights", "y_scores", "n_iters", "converged", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_blocks);
  SET_VECTOR_ELT(sexp_result, 1, sexp_ay);
  SET_VECTOR_ELT(sexp_result, 2, sexp_u);
  SET_VECTOR_ELT(sexp_result, 3, sexp_its);
  SET_VECTOR_ELT(sexp_result, 4, sexp_cvg);

  UNPROTECT(6);
  return sexp_result;
}



//======================================================
// One fold of diablo_tune(), for component h =
// ncol(keep_prev) + 1. train, test: lists of the Q blocks'
// triplet tables (samples in rows, the same features);
// norms, pseudocounts, scales: per block; Y (n x g);
// keep_prev: Q x (h-1); combos: Q x m; design.
//
// Returns list(k (components 1..h-1 fitted), t_prev
// (list: n x (h-1) per block), u_prev (n x (h-1)),
// t (list: n x m per block), u (n x m), test (list:
// nt x h x m per block), fitted (m)).
//======================================================
SEXP C_diablo_cv(
    SEXP sexp_train, SEXP sexp_test, SEXP sexp_norms, SEXP sexp_pcs,
    SEXP sexp_scales, SEXP sexp_y, SEXP sexp_keep_prev, SEXP sexp_combos,
    SEXP sexp_design, SEXP sexp_max_iters, SEXP sexp_tol, SEXP sexp_n_threads ) {

  int    max_iters = asInteger(sexp_max_iters);
  double tol       = asReal(sexp_tol);
  int    n_threads = asInteger(sexp_n_threads);
  int    Q         = length(sexp_train);
  int    J         = Q + 1;
  int    g         = ncols(sexp_y);
  int    h1        = ncols(sexp_keep_prev);
  int    h         = h1 + 1;
  int    m         = ncols(sexp_combos);

  SEXP margins = PROTECT(allocVector(INTSXP, Q));
  for (int q = 0; q < Q; q++) INTEGER(margins)[q] = 1;

  if (!args_ok(sexp_train, margins, sexp_norms, sexp_pcs, sexp_scales) ||
      !isNewList(sexp_test) || length(sexp_test) != Q || !isReal(sexp_y) ||
      !isInteger(sexp_keep_prev) || nrows(sexp_keep_prev) != Q ||
      !isInteger(sexp_combos) || nrows(sexp_combos) != Q || m < 1 ||
      !isReal(sexp_design) || nrows(sexp_design) != J || ncols(sexp_design) != J ||
      g < 1 || max_iters < 1 || n_threads < 1)
    error("Invalid arguments to C_diablo_cv()."); // # nocov

  init_n_ptrs(20 * Q + 10);

  // Test tables first (pca_table_init() keeps pointers
  // into its own ecomatrix).
  ecomatrix_t **te = (ecomatrix_t **) R_alloc(Q, sizeof(ecomatrix_t *));
  SEXP one = PROTECT(ScalarInteger(1));
  for (int q = 0; q < Q; q++) {
    te[q] = new_ecomatrix(VECTOR_ELT(sexp_test, q), one);
    spls_new_table(te[q], INTEGER(sexp_norms)[q], REAL(sexp_pcs)[q], n_threads);
  }

  diablo_blocks_t b;
  read_blocks(&b, sexp_train, margins, sexp_norms, sexp_pcs, sexp_scales, n_threads);
  int n = b.tbl[0].n, nt = te[0]->n_samples;
  for (int q = 0; q < Q; q++)
    if (b.tbl[q].n != n || te[q]->n_samples != nt || te[q]->n_otus != b.p[q]) {
      free_all();                                     // # nocov
      error("Invalid arguments to C_diablo_cv().");   // # nocov
    }
  if (nrows(sexp_y) != n) { free_all(); error("Invalid arguments to C_diablo_cv()."); } // # nocov

  SEXP sexp_tprev = PROTECT(allocVector(VECSXP, Q));
  SEXP sexp_uprev = PROTECT(allocMatrix(REALSXP, n, h1));
  for (int q = 0; q < Q; q++) SET_VECTOR_ELT(sexp_tprev, q, allocMatrix(REALSXP, n, h1));

  SEXP sexp_t   = PROTECT(allocVector(VECSXP, Q));
  SEXP sexp_tst = PROTECT(allocVector(VECSXP, Q));
  SEXP sexp_u   = PROTECT(allocMatrix(REALSXP, n, m));
  SEXP sexp_fit = PROTECT(allocVector(LGLSXP, m));
  for (int q = 0; q < Q; q++) {
    SET_VECTOR_ELT(sexp_t,   q, allocMatrix(REALSXP, n, m));
    SET_VECTOR_ELT(sexp_tst, q, alloc3DArray(REALSXP, nt, h, m));
  }

  diablo_cv_t res;
  res.t_prev = (double **) R_alloc(Q, sizeof(double *));
  res.t      = (double **) R_alloc(Q, sizeof(double *));
  res.test   = (double **) R_alloc(Q, sizeof(double *));
  for (int q = 0; q < Q; q++) {
    res.t_prev[q] = REAL(VECTOR_ELT(sexp_tprev, q));
    res.t[q]      = REAL(VECTOR_ELT(sexp_t, q));
    res.test[q]   = REAL(VECTOR_ELT(sexp_tst, q));
  }
  res.u_prev = REAL(sexp_uprev);
  res.u      = REAL(sexp_u);
  res.fitted = LOGICAL(sexp_fit);
  int k = diablo_cv_fold(
    &b, te, REAL(sexp_y), g, INTEGER(sexp_keep_prev), h1, INTEGER(sexp_combos),
    m, REAL(sexp_design), max_iters, tol, n_threads, &res );

  free_all();

  const char *names[] = { "k", "t_prev", "u_prev", "t", "u", "test", "fitted", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, ScalarInteger(k));
  SET_VECTOR_ELT(sexp_result, 1, sexp_tprev);
  SET_VECTOR_ELT(sexp_result, 2, sexp_uprev);
  SET_VECTOR_ELT(sexp_result, 3, sexp_t);
  SET_VECTOR_ELT(sexp_result, 4, sexp_u);
  SET_VECTOR_ELT(sexp_result, 5, sexp_tst);
  SET_VECTOR_ELT(sexp_result, 6, sexp_fit);

  UNPROTECT(9);
  return sexp_result;
}

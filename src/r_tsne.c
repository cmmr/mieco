// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/tsne.c.

#include "mieco.h"
#include "tsne.h"


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


//======================================================
// Joint probabilities P from a dist vector
// for n >= 2 samples. `sexp_K` is the number of nearest
// neighbors (1 to n - 1), or 0 for all samples (dense).
// `sexp_f32` rounds squared distances to single precision
// as scikit-learn does; tsne() passes FALSE, and only the
// tests, which compare P with scikit-learn's, pass TRUE.
// Either rounds the perplexity to single precision, as
// scikit-learn does; NA, from largevis(), doesn't.
// Each distance is first
// multiplied by `sexp_scale`, a power of 2, so that the
// largest is about 1. Returns the packed lower triangle of
// P (dense), or list(ptr, col, val), a CSR matrix with
// 0-based indices (sparse).
//======================================================
SEXP C_tsne_p(SEXP sexp_dist, SEXP sexp_n, SEXP sexp_perplexity,
              SEXP sexp_K, SEXP sexp_f32, SEXP sexp_scale, SEXP sexp_n_threads) {

  int    n          = asInteger(sexp_n);
  int    K          = asInteger(sexp_K);
  double perplexity = asReal(sexp_perplexity);
  int    n_threads  = asInteger(sexp_n_threads);

  if (n < 2 || K < 0 || K > n - 1 || !(perplexity > 0) || n_threads < 1 ||
      XLENGTH(sexp_dist) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_tsne_p()."); // # nocov

  int    f32   = asLogical(sexp_f32); // NA_LOGICAL is MI_NA_INT.
  double scale = asReal(sexp_scale);

  if (K == 0) {
    SEXP sexp_p = PROTECT(allocVector(REALSXP, XLENGTH(sexp_dist)));
    tsne_p(REAL(sexp_dist), n, perplexity, K, f32, scale, n_threads, REAL(sexp_p), NULL);
    UNPROTECT(1);
    return sexp_p;
  }

  tsne_csr_t sp;
  tsne_p(REAL(sexp_dist), n, perplexity, K, f32, scale, n_threads, NULL, &sp);

  int  nnz      = sp.ptr[n];
  SEXP sexp_ptr = PROTECT(allocVector(INTSXP, (R_xlen_t) n + 1));
  SEXP sexp_col = PROTECT(allocVector(INTSXP, nnz));
  SEXP sexp_val = PROTECT(copy_real(allocVector(REALSXP, nnz), sp.val));
  memcpy(INTEGER(sexp_ptr), sp.ptr, ((size_t) n + 1) * sizeof(int));
  if (nnz > 0) memcpy(INTEGER(sexp_col), sp.col, (size_t) nnz * sizeof(int));

  const char *names[] = { "ptr", "col", "val", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_ptr);
  SET_VECTOR_ELT(sexp_result, 1, sexp_col);
  SET_VECTOR_ELT(sexp_result, 2, sexp_val);

  UNPROTECT(4);
  return sexp_result;
}


//======================================================
// Runs the optimization, with P from
// C_tsne_p() (dense: exact gradient; sparse: Barnes-Hut).
//
//   sexp_init: the n x k starting layout, or NULL for a
//              random one.
//   sexp_iopt: n, k, max_iters, exaggeration iterations,
//              threads, iterations between checks,
//              iterations without progress, whether to
//              center the result, how to start, and the
//              seed. Starts:
//                0 = sexp_init as given;
//                1 = sexp_init scaled so that its first
//                    column has standard deviation 1e-4
//                    (the PCoA start);
//                2 = random, from the seed (see
//                    random_start()).
//   sexp_dopt: theta, early exaggeration, learning rate,
//              min gradient norm, momentum (early phase),
//              momentum (late phase).
//
// Returns list(points, kl, n_iter, diverged, grad): the
// final embedding, its KL divergence, the number of
// iterations run, whether the layout diverged (a
// coordinate became NaN or beyond +-1e100; the run stops
// then), and the gradient at the final embedding (without
// exaggeration). With max_iters = 0, they are the start's
// KL divergence and gradient, which the tests compare with
// scikit-learn's.
//======================================================
SEXP C_tsne_run(SEXP sexp_p, SEXP sexp_init, SEXP sexp_iopt, SEXP sexp_dopt) {

  if (TYPEOF(sexp_iopt) != INTSXP || XLENGTH(sexp_iopt) != 10 ||
      TYPEOF(sexp_dopt) != REALSXP || XLENGTH(sexp_dopt) != 6)
    error("Invalid arguments to C_tsne_run()."); // # nocov

  int    *iopt = INTEGER(sexp_iopt);
  double *dopt = REAL(sexp_dopt);

  tsne_opts_t o = {
    .n            = iopt[0],
    .k            = iopt[1],
    .max_iters    = iopt[2],
    .exag_iter    = iopt[3],
    .n_threads    = iopt[4],
    .n_iter_check = iopt[5],
    .no_progress  = iopt[6],
    .center       = iopt[7],
    .start        = iopt[8],
    .seed         = iopt[9],
    .theta        = dopt[0],
    .exaggeration = dopt[1],
    .lr           = dopt[2],
    .min_grad     = dopt[3],
    .momentum     = { dopt[4], dopt[5] } };

  int n = o.n, k = o.k;

  if (n < 2 || k < 1 || o.max_iters < 0 || o.n_iter_check < 1 || o.start < 0 || o.start > 2 ||
      (double) n * k > INT_MAX)
    error("Invalid arguments to C_tsne_run()."); // # nocov

  if (o.start < 2 && (TYPEOF(sexp_init) != REALSXP || !isMatrix(sexp_init) ||
                      nrows(sexp_init) != n || ncols(sexp_init) != k))
    error("Invalid start for C_tsne_run()."); // # nocov

  const double *dense = NULL;
  tsne_csr_t    sp    = { NULL, NULL, NULL };

  if (TYPEOF(sexp_p) == REALSXP) {
    if (XLENGTH(sexp_p) != (R_xlen_t) n * (n - 1) / 2)
      error("Invalid P for C_tsne_*()."); // # nocov
    dense = REAL(sexp_p);
  }
  else {
    if (TYPEOF(sexp_p) != VECSXP || XLENGTH(sexp_p) != 3 || k > 3 ||
        XLENGTH(VECTOR_ELT(sexp_p, 0)) != (R_xlen_t) n + 1)
      error("Invalid P for C_tsne_*()."); // # nocov
    sp.ptr = INTEGER(VECTOR_ELT(sexp_p, 0));
    sp.col = INTEGER(VECTOR_ELT(sexp_p, 1));
    sp.val = REAL(VECTOR_ELT(sexp_p, 2));
  }

  SEXP sexp_points = PROTECT(allocMatrix(REALSXP, n, k));
  SEXP sexp_grad   = PROTECT(allocMatrix(REALSXP, n, k));

  tsne_result_t res = { .points = REAL(sexp_points), .grad = REAL(sexp_grad) };
  tsne_run(&o, dense, &sp, (o.start < 2) ? REAL(sexp_init) : NULL, &res);

  const char *names[] = { "points", "kl", "n_iter", "diverged", "grad", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_points);
  SET_VECTOR_ELT(sexp_result, 1, ScalarReal(res.kl));
  SET_VECTOR_ELT(sexp_result, 2, ScalarInteger(res.n_iter));
  SET_VECTOR_ELT(sexp_result, 3, ScalarLogical(res.diverged));
  SET_VECTOR_ELT(sexp_result, 4, sexp_grad);

  UNPROTECT(3);
  return sexp_result;
}

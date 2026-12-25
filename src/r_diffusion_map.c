// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/diffusion_map.c.

#include "mieco.h"
#include "diffusion_map.h"


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


//------------------------------------------------------
// `sexp_kernel` is 1 (gaussian) or 2
// (adaptive); `sexp_eps` is the gaussian's eps, or NA to
// choose it by BGH. Returns list(p, j, x, epsilon,
// dimension, sigma): the kernel by rows (0-based p and j,
// ascending columns), the eps used (NA for adaptive),
// BGH's estimate of the intrinsic dimension (NA unless
// chosen by BGH), and the adaptive kernel's sigmas (NULL
// for gaussian).
//------------------------------------------------------
SEXP C_diffmap_kernel(
    SEXP sexp_dist, SEXP sexp_n, SEXP sexp_k, SEXP sexp_kernel,
    SEXP sexp_eps, SEXP sexp_n_threads ) {

  int    n         = asInteger(sexp_n);
  int    k         = asInteger(sexp_k);
  int    kernel    = asInteger(sexp_kernel);
  double eps       = asReal(sexp_eps);
  int    n_threads = asInteger(sexp_n_threads);

  if (n < 2 || k < 1 || k > n - 1 || n_threads < 1 ||
      (kernel != KERNEL_GAUSSIAN && kernel != KERNEL_ADAPTIVE) ||
      (size_t) XLENGTH(sexp_dist) != (size_t) n * (n - 1) / 2 ||
      (size_t) n * (k + 1) > INT_MAX / 2)
    error("Invalid arguments to C_diffmap_kernel()."); // # nocov

  int  adaptive = (kernel == KERNEL_ADAPTIVE);
  SEXP sexp_sig = PROTECT(adaptive ? allocVector(REALSXP, n) : R_NilValue);

  diffmap_kernel_t kr;
  diffmap_kernel(
    REAL(sexp_dist), n, k, kernel, eps, n_threads,
    adaptive ? REAL(sexp_sig) : NULL, &kr );

  int  nnz    = kr.p[n];
  SEXP sexp_p = PROTECT(allocVector(INTSXP, n + 1));
  SEXP sexp_j = PROTECT(allocVector(INTSXP, nnz));
  SEXP sexp_x = PROTECT(copy_real(allocVector(REALSXP, nnz), kr.x));
  memcpy(INTEGER(sexp_p), kr.p, ((size_t) n + 1) * sizeof(int));
  if (nnz > 0) memcpy(INTEGER(sexp_j), kr.j, (size_t) nnz * sizeof(int));

  const char *names[] = { "p", "j", "x", "epsilon", "dimension", "sigma", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_p);
  SET_VECTOR_ELT(sexp_result, 1, sexp_j);
  SET_VECTOR_ELT(sexp_result, 2, sexp_x);
  SET_VECTOR_ELT(sexp_result, 3, ScalarReal(kr.epsilon));
  SET_VECTOR_ELT(sexp_result, 4, ScalarReal(kr.dimension));
  SET_VECTOR_ELT(sexp_result, 5, sexp_sig);

  UNPROTECT(5);
  return sexp_result;
}


//------------------------------------------------------
// A symmetric kernel by rows (0-based p and
// j, ascending columns, values x), alpha, the number of
// non-trivial eigenpairs wanted (k <= n - 1), and threads.
// Returns list(values, vectors, components, membership,
// converged): eigenvalues of the transition matrix,
// largest first, excluding the trivial 1; its right
// eigenvectors psi (n x k), with sum_i pi_i psi_i^2 = 1,
// signs not fixed; the number of connected components;
// each sample's component (1-based, numbered in order of
// first sample); and whether Lanczos converged.
//------------------------------------------------------
SEXP C_diffmap_eigen(
    SEXP sexp_p, SEXP sexp_j, SEXP sexp_x, SEXP sexp_alpha,
    SEXP sexp_k, SEXP sexp_n_threads ) {

  int    n         = (int) XLENGTH(sexp_p) - 1;
  double alpha     = asReal(sexp_alpha);
  int    k         = asInteger(sexp_k);
  int    n_threads = asInteger(sexp_n_threads);

  if (n < 2 || k < 1 || k > n - 1 || n_threads < 1 || !R_FINITE(alpha) ||
      XLENGTH(sexp_j) != XLENGTH(sexp_x) ||
      XLENGTH(sexp_j) != INTEGER(sexp_p)[n])
    error("Invalid arguments to C_diffmap_eigen()."); // # nocov

  SEXP sexp_memb = PROTECT(allocVector(INTSXP, n));

  diffmap_eigen_t eg;
  diffmap_eigen(
    INTEGER(sexp_p), INTEGER(sexp_j), REAL(sexp_x), n, alpha, k, n_threads,
    INTEGER(sexp_memb), &eg );

  SEXP sexp_val = PROTECT(copy_real(allocVector(REALSXP, eg.k), eg.values));
  SEXP sexp_vec = PROTECT(copy_real(allocMatrix(REALSXP, n, eg.k), eg.vectors));

  const char *names[] = {
    "values", "vectors", "components", "membership", "converged", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_val);
  SET_VECTOR_ELT(sexp_result, 1, sexp_vec);
  SET_VECTOR_ELT(sexp_result, 2, ScalarInteger(eg.components));
  SET_VECTOR_ELT(sexp_result, 3, sexp_memb);
  SET_VECTOR_ELT(sexp_result, 4, ScalarLogical(eg.converged));

  UNPROTECT(4);
  return sexp_result;
}

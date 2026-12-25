// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/dpcoa.c.

#include "mieco.h"
#include "dpcoa.h"


// Frees new_ecomatrix()'s allocations, then raises an R error.
#define STOP(...) do { free_all(); error(__VA_ARGS__); } while (0)


//======================================================
// sexp_counts, sexp_margin: the count table (taxa in the
//   order of the tree's tip ids / taxa_dm's rows).
// sexp_epar, sexp_echd, sexp_elen: the tree's edges in
//   preorder, from C_philr_tree() (0-based ids: tips are
//   the taxa, the root is D), or NULL.
// sexp_dist: taxa_dm's packed lower triangle, or NULL.
// sexp_k: axes wanted (0 to min(n, D) - 1).
//
// Returns list(points, taxa, eig, rao, trace, steps,
// converged, empty, neg). If some samples are empty,
// only `empty` (their 1-based indices) is set. If taxa_dm
// is not Euclidean, only `neg` (K's smallest eigenvalue,
// relative to trace(K)) is set.
//======================================================
SEXP C_dpcoa(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_epar, SEXP sexp_echd,
    SEXP sexp_elen, SEXP sexp_dist, SEXP sexp_k, SEXP sexp_n_threads ) {

  int k         = asInteger(sexp_k);
  int n_threads = asInteger(sexp_n_threads);
  int tree      = !isNull(sexp_epar);

  const char *names[] = {
    "points", "taxa", "eig", "rao", "trace", "steps", "converged",
    "empty", "neg", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, names));

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int n = em->n_samples, D = em->n_otus;

  if (k < 0 || k > n - 1 || k > D - 1 || n_threads < 1)
    STOP("Invalid arguments to C_dpcoa()."); // # nocov
  if (tree && (XLENGTH(sexp_epar) != 2 * (R_xlen_t) D - 2 ||
               XLENGTH(sexp_echd) != XLENGTH(sexp_epar) ||
               XLENGTH(sexp_elen) != XLENGTH(sexp_epar)))
    STOP("Invalid arguments to C_dpcoa()."); // # nocov
  if (!tree && XLENGTH(sexp_dist) != (R_xlen_t) D * (D - 1) / 2)
    STOP("Invalid arguments to C_dpcoa()."); // # nocov

  SEXP sexp_points = PROTECT(allocMatrix(REALSXP, n, k));
  SEXP sexp_taxa   = PROTECT(allocMatrix(REALSXP, D, k));
  SEXP sexp_eig    = PROTECT(allocVector(REALSXP, k));
  SEXP sexp_rao    = PROTECT(allocVector(REALSXP, n));

  dpcoa_t res;
  int status = dpcoa_solve(
    em,
    tree ? INTEGER(sexp_epar) : NULL,
    tree ? INTEGER(sexp_echd) : NULL,
    tree ? REAL(sexp_elen)    : NULL,
    tree ? NULL : REAL(sexp_dist),
    k, n_threads, REAL(sexp_points), REAL(sexp_taxa), REAL(sexp_eig),
    REAL(sexp_rao), &res );

  if (status == DPCOA_EMPTY) {
    SEXP sexp_empty = allocVector(INTSXP, res.n_empty);
    memcpy(INTEGER(sexp_empty), res.empty, (size_t) res.n_empty * sizeof(int));
    SET_VECTOR_ELT(result, 7, sexp_empty);
  }
  else if (status == DPCOA_NOT_EUCLIDEAN) {
    SET_VECTOR_ELT(result, 8, ScalarReal(res.neg));
  }
  else {
    SET_VECTOR_ELT(result, 0, sexp_points);
    SET_VECTOR_ELT(result, 1, sexp_taxa);
    SET_VECTOR_ELT(result, 2, sexp_eig);
    SET_VECTOR_ELT(result, 3, sexp_rao);
    SET_VECTOR_ELT(result, 4, ScalarReal(res.trace));
    SET_VECTOR_ELT(result, 5, ScalarInteger(res.steps));
    SET_VECTOR_ELT(result, 6, ScalarLogical(res.converged));
  }

  UNPROTECT(5);
  return result;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/mantel.c.

#include "mieco.h"
#include "mantel.h"


//======================================================
// R interface.
//
// x:       Pearson: standardized packed x (double).
//          Kendall: x's pairs in x's order (0-based pair
//          indices, sorted by value; integer).
// targets: List of 1 or 2 targets, in pair order.
//          Pearson: standardized (double). Kendall: codes
//          0 .. K - 1 of the distinct values (integer).
// groups:  Kendall: x's tie group starts in x's order
//          (integer, groups + 1, ending in N); else NULL.
// ties:    Kendall: c(n1, n2[, n2']) tied pairs in x and
//          the targets; else NULL.
// perms:   n x n_perm integer matrix of 0-based
//          permutations, or NULL for random ones.
// strata:  Each sample's stratum, 0 .. n_strata - 1, or NULL.
// opts:    c(n, method, n_perm, seed, n_threads).
//
// Returns an m x (n_perm + 1) matrix of correlations,
// column 1 for the observed samples.
//======================================================
SEXP C_mantel(
    SEXP sexp_x, SEXP sexp_targets, SEXP sexp_groups, SEXP sexp_ties,
    SEXP sexp_perms, SEXP sexp_strata, SEXP sexp_opts ) {

  int n         = INTEGER(sexp_opts)[0];
  int method    = INTEGER(sexp_opts)[1];
  int n_perm    = INTEGER(sexp_opts)[2];
  int seed      = INTEGER(sexp_opts)[3];
  int n_threads = INTEGER(sexp_opts)[4];
  int m         = LENGTH(sexp_targets);

  size_t N = (size_t) n * (size_t) (n - 1) / 2;

  if (n < 2 || n_perm < 0 || n_threads < 1 || m < 1 || m > 2 ||
      (size_t) XLENGTH(sexp_x) != N || N > INT_MAX)
    error("Invalid arguments to C_mantel()."); // # nocov

  // The targets, and Kendall's tie groups.
  const double *t[2]  = { NULL, NULL };
  const int    *tc[2] = { NULL, NULL };
  int           pearson = method == MT_PEARSON;
  for (int c = 0; c < m; c++) {
    SEXP target = VECTOR_ELT(sexp_targets, c);
    if (pearson) t[c]  = REAL(target);
    else         tc[c] = INTEGER(target);
  }

  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, sexp_strata, seed);

  SEXP sexp_r = PROTECT(allocMatrix(REALSXP, m, n_perm + 1));

  mantel_perm(
    n, method, m,
    pearson ? REAL(sexp_x) : NULL, t,
    pearson ? NULL : INTEGER(sexp_x), tc,
    pearson ? NULL : INTEGER(sexp_groups),
    pearson ? 0    : LENGTH(sexp_groups) - 1,
    pearson ? NULL : REAL(sexp_ties),
    &ps, n_perm, n_threads, REAL(sexp_r) );

  UNPROTECT(1);
  return sexp_r;
}


//======================================================
// R interface.
//
// v:       dm's packed values: double (Pearson, Spearman)
//          or integer (Kendall: 2 * midrank - N - 1).
// cls:     Each packed y pair's class, 0 .. t - 1, or -1
//          for pairs in no tested class (integer).
// perms:   n x n_perm integer matrix of 0-based
//          permutations, or NULL for random ones.
// strata:  Each sample's stratum, 0 .. n_strata - 1, or NULL.
// opts:    c(n, t, n_perm, seed, n_threads).
//
// Returns a t x (n_perm + 1) matrix of sums, column 1 for
// the observed samples.
//======================================================
SEXP C_mantel_classes(
    SEXP sexp_v, SEXP sexp_cls, SEXP sexp_perms, SEXP sexp_strata,
    SEXP sexp_opts ) {

  int n         = INTEGER(sexp_opts)[0];
  int t         = INTEGER(sexp_opts)[1];
  int n_perm    = INTEGER(sexp_opts)[2];
  int seed      = INTEGER(sexp_opts)[3];
  int n_threads = INTEGER(sexp_opts)[4];

  size_t N = (size_t) n * (size_t) (n - 1) / 2;

  if (n < 2 || t < 1 || n_perm < 0 || n_threads < 1 || N > INT_MAX ||
      (size_t) XLENGTH(sexp_v) != N || (size_t) XLENGTH(sexp_cls) != N)
    error("Invalid arguments to C_mantel_classes()."); // # nocov

  int is_int = isInteger(sexp_v);

  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, sexp_strata, seed);

  SEXP sexp_s = PROTECT(allocMatrix(REALSXP, t, n_perm + 1));

  mantel_class_sums(
    n, t, is_int ? NULL : REAL(sexp_v), is_int ? INTEGER(sexp_v) : NULL,
    INTEGER(sexp_cls), &ps, n_perm, n_threads, REAL(sexp_s) );

  UNPROTECT(1);
  return sexp_s;
}


//======================================================
// R interface.
//
// y:       The response's packed values (double).
// q:       N x m orthonormal basis of the centred
//          explanatory distances (double).
// perms:   n x n_perm integer matrix of 0-based
//          permutations, or NULL for random ones.
// strata:  Each sample's stratum, 0 .. n_strata - 1, or NULL.
// opts:    c(n, m, n_perm, seed, n_threads).
//
// Returns an m x (n_perm + 1) matrix of products Q'y,
// column 1 for the observed samples.
//======================================================
SEXP C_mantel_regression(
    SEXP sexp_y, SEXP sexp_q, SEXP sexp_perms, SEXP sexp_strata,
    SEXP sexp_opts ) {

  int n         = INTEGER(sexp_opts)[0];
  int m         = INTEGER(sexp_opts)[1];
  int n_perm    = INTEGER(sexp_opts)[2];
  int seed      = INTEGER(sexp_opts)[3];
  int n_threads = INTEGER(sexp_opts)[4];

  size_t N = (size_t) n * (size_t) (n - 1) / 2;

  if (n < 2 || m < 1 || n_perm < 0 || n_threads < 1 || N > INT_MAX ||
      (size_t) XLENGTH(sexp_y) != N || (size_t) XLENGTH(sexp_q) != N * m)
    error("Invalid arguments to C_mantel_regression()."); // # nocov

  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, sexp_strata, seed);

  SEXP sexp_u = PROTECT(allocMatrix(REALSXP, m, n_perm + 1));

  mantel_regression_perm(
    n, m, REAL(sexp_y), REAL(sexp_q), &ps, n_perm, n_threads, REAL(sexp_u) );

  UNPROTECT(1);
  return sexp_u;
}


//======================================================
// Euclidean distances between the rows of x (n x p, double,
// finite), as stats::dist(x)'s, in its order: see
// coord_dist().
//======================================================
SEXP C_coord_dist(SEXP sexp_x) {

  int    n = nrows(sexp_x), p = ncols(sexp_x);
  double N = (double) n * (n - 1) / 2;

  SEXP sexp_d = PROTECT(allocVector(REALSXP, (R_xlen_t) N));
  coord_dist(n, p, REAL(sexp_x), REAL(sexp_d));

  UNPROTECT(1);
  return sexp_d;
}

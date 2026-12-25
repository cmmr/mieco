// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/permanova.c.

#include "mieco.h"
#include "permanova.h"


//======================================================
// R interface.
//
// dm:     packed lower triangle of D (double).
// n:      number of samples.
// x:      n x m design columns (double), or NULL. Without
//         qz, each set of columns must be orthonormal and
//         centred; with qz, centred.
// set:    integer set id of each column (non-decreasing).
// qz:     n x pz orthonormal, centred basis of the
//         conditions, or NULL.
// grp:    one factor instead of x: each sample's group,
//         0 .. g - 1, or NULL.
// perms:  n x n_perm integer matrix of 0-based permutations,
//         or NULL for random ones.
// strata: each sample's stratum, 0 .. n_strata - 1, or NULL.
// opts:   c(n_perm, seed, n_threads).
//
// Returns list(ss, total): ss is m x (n_perm + 1) (1 row for
// one factor), column 1 for the identity; total = trace(G).
//======================================================
SEXP C_permanova(
    SEXP sexp_dm, SEXP sexp_n, SEXP sexp_x, SEXP sexp_set, SEXP sexp_qz,
    SEXP sexp_grp, SEXP sexp_perms, SEXP sexp_strata, SEXP sexp_opts ) {

  int n         = asInteger(sexp_n);
  int n_perm    = INTEGER(sexp_opts)[0];
  int seed      = INTEGER(sexp_opts)[1];
  int n_threads = INTEGER(sexp_opts)[2];

  if (n < 2 || n_perm < 0 || n_threads < 1 ||
      XLENGTH(sexp_dm) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_permanova()."); // # nocov

  // The design: one factor, or columns.
  const int    *grp = NULL, *set = NULL;
  const double *x   = NULL, *qz  = NULL;
  int           m   = 0,     pz  = 0;

  if (!isNull(sexp_grp)) {
    grp = INTEGER(sexp_grp);
  }
  else {
    x   = REAL(sexp_x);
    m   = ncols(sexp_x);
    set = INTEGER(sexp_set);
    if (!isNull(sexp_qz)) {
      qz = REAL(sexp_qz);
      pz = ncols(sexp_qz);
    }
  }

  // Permuted row a is original row p[a], as vegan's G[p, p].
  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, sexp_strata, seed);

  SEXP   sexp_ss = PROTECT(allocMatrix(REALSXP, grp ? 1 : m, n_perm + 1));
  double total;

  permanova_ss(
    n, REAL(sexp_dm), grp, x, m, set, qz, pz,
    &ps, n_perm, n_threads, REAL(sexp_ss), &total );

  const char *names[] = { "ss", "total", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_ss);
  SET_VECTOR_ELT(sexp_result, 1, ScalarReal(total));

  UNPROTECT(2);
  return sexp_result;
}

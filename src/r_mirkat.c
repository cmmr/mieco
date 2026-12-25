// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/mirkat.c.

#include "mieco.h"
#include "mirkat.h"


//======================================================
// R interface.
//
// kern:   m packed lower triangles of the kernels, with
//         their diagonals: column j holds rows j .. n - 1,
//         as K[lower.tri(K, diag = TRUE)] (double).
// r:      residuals (double, length n).
// perms:  n x n_perm integer matrix of 0-based permutations,
//         or NULL for random ones.
// strata: each sample's stratum, 0 .. n_strata - 1, or NULL.
// opts:   c(n_perm, seed, n_threads).
//
// Returns an (n_perm + 1) x m matrix of Q = r' K[p, p] r,
// the observed one first.
//======================================================
SEXP C_mirkat_perm(
    SEXP sexp_kern, SEXP sexp_r, SEXP sexp_perms, SEXP sexp_strata,
    SEXP sexp_opts ) {

  int n         = LENGTH(sexp_r);
  int n_perm    = INTEGER(sexp_opts)[0];
  int seed      = INTEGER(sexp_opts)[1];
  int n_threads = INTEGER(sexp_opts)[2];
  size_t klen   = (size_t) n * (n + 1) / 2;

  if (n < 1 || n_perm < 0 || n_threads < 1 ||
      XLENGTH(sexp_kern) < (R_xlen_t) klen || XLENGTH(sexp_kern) % klen != 0)
    error("Invalid arguments to C_mirkat_perm()."); // # nocov

  int m = (int) (XLENGTH(sexp_kern) / klen);

  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, sexp_strata, seed);

  SEXP sexp_out = PROTECT(allocMatrix(REALSXP, n_perm + 1, m));

  mirkat_perm(
    n, m, REAL(sexp_kern), REAL(sexp_r), &ps, n_perm, n_threads, REAL(sexp_out) );

  UNPROTECT(1);
  return sexp_out;
}


//======================================================
// R interface.
//
// w: weights (double), non-zero.
// h: degrees of freedom (double), > 0, same length.
//
// Returns c(p, ok): p = P(sum_j w_j X_j > 0), ok = 1 if the
// integral converged.
//======================================================
SEXP C_mirkat_qf(SEXP sexp_w, SEXP sexp_h) {

  int r = LENGTH(sexp_w);
  if (LENGTH(sexp_h) != r) error("Invalid arguments to C_mirkat_qf()."); // # nocov

  int ok;
  double p = mirkat_qf(REAL(sexp_w), REAL(sexp_h), r, &ok);

  SEXP sexp_res = PROTECT(allocVector(REALSXP, 2));
  REAL(sexp_res)[0] = p;
  REAL(sexp_res)[1] = ok;
  UNPROTECT(1);
  return sexp_res;
}

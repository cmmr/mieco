// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/power.c.

#include "mieco.h"
#include "power.h"


//======================================================
// R interface: the subjects of studies k = s * n_draws +
// b + 1, b = 0 .. n_draws - 1, for one size s. For
// alpha_power()'s draws, and for tests.
//
// grp:    each pilot sample's group, 0 .. G - 1.
// size:   subjects per group (length G).
// opts:   c(s, n_draws, seed, replace).
//
// Returns an N x n_draws integer matrix of 1-based sample
// indices, N = sum(size).
//======================================================
SEXP C_power_draws(SEXP sexp_grp, SEXP sexp_size, SEXP sexp_opts) {

  int        n       = length(sexp_grp);
  int        G       = length(sexp_size);
  const int *grp     = INTEGER(sexp_grp);
  const int *size    = INTEGER(sexp_size);
  int        s       = INTEGER(sexp_opts)[0];
  int        n_draws = INTEGER(sexp_opts)[1];
  int        seed    = INTEGER(sexp_opts)[2];
  int        replace = INTEGER(sexp_opts)[3];

  int N = 0;
  for (int c = 0; c < G; c++) N += size[c];

  SEXP res = PROTECT(allocMatrix(INTSXP, N, n_draws));
  power_draws(n, grp, G, size, s, n_draws, seed, replace, INTEGER(res));

  UNPROTECT(1);
  return res;
}


//======================================================
// R interface for permanova_power().
//
// dm:     the pilot's packed lower triangle (double).
// grp:    each pilot sample's group, 0 .. G - 1.
// sizes:  n_sizes x G integer matrix of subjects per group.
// opts:   c(n_draws, n_perm, seed, replace, n_threads).
//
// Returns list(p, f, r2, omega2), each n_draws x n_sizes:
// each study's p-value, pseudo-F, R^2 and omega^2 (NA
// where it can't be tested: no residual degrees of
// freedom, or all distances 0).
//======================================================
SEXP C_permanova_power(SEXP sexp_dm, SEXP sexp_grp, SEXP sexp_sizes, SEXP sexp_opts) {

  int n         = length(sexp_grp);
  int n_sizes   = nrows(sexp_sizes);
  int G         = ncols(sexp_sizes);
  int n_draws   = INTEGER(sexp_opts)[0];
  int n_perm    = INTEGER(sexp_opts)[1];
  int n_threads = INTEGER(sexp_opts)[4];

  if (n < 2 || G < 2 || n_draws < 1 || n_perm < 0 || n_threads < 1 ||
      XLENGTH(sexp_dm) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_permanova_power()."); // # nocov

  const char *names[] = { "p", "f", "r2", "omega2", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  for (int i = 0; i < 4; i++)
    SET_VECTOR_ELT(res, i, allocMatrix(REALSXP, n_draws, n_sizes));

  permanova_power(
    n, REAL(sexp_dm), INTEGER(sexp_grp), G, n_sizes, INTEGER(sexp_sizes),
    n_draws, n_perm, INTEGER(sexp_opts)[2], INTEGER(sexp_opts)[3], n_threads,
    REAL(VECTOR_ELT(res, 0)), REAL(VECTOR_ELT(res, 1)),
    REAL(VECTOR_ELT(res, 2)), REAL(VECTOR_ELT(res, 3)) );

  UNPROTECT(1);
  return res;
}

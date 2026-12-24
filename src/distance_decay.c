// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/distance_decay.c.

#include "mieco.h"
#include "distance_decay.h"


//======================================================
// One fit, for the observed pairs.
//
// x, y:  the pairs' (transformed) distances and
//        responses.
// fit:   0 least squares, 1 GLM with a log link.
//
// Returns c(a, b, r2, status, iterations).
//======================================================
SEXP C_decay_fit (SEXP sexp_x, SEXP sexp_y, SEXP sexp_fit) {

  if (!isReal(sexp_x) || !isReal(sexp_y) || XLENGTH(sexp_x) != XLENGTH(sexp_y))
    error("Invalid arguments to C_decay_fit()."); // # nocov

  SEXP res = PROTECT(allocVector(REALSXP, 5));
  decay_fit(REAL(sexp_x), REAL(sexp_y), (size_t) XLENGTH(sexp_x), asInteger(sexp_fit), REAL(res));

  UNPROTECT(1);
  return res;
}


//======================================================
// R interface.
//
// x, y:   the n samples' packed pairs: (transformed)
//         distances and responses.
// perms:  mode 0: n x n_perm integer matrix of 0-based
//         permutations, or NULL for random ones.
// strata: mode 0: 0-based stratum codes, or NULL.
// opts:   c(n, fit, mode, n_tasks, seed, n_threads):
//         mode 0 permutations, n_tasks = n_perm, and the
//         result starts with the observed slope; mode 1
//         bootstrap draws, n_tasks = n_draws.
//
// Returns the slopes (NA where a fit failed).
//======================================================
SEXP C_decay_refit (SEXP sexp_x, SEXP sexp_y, SEXP sexp_perms, SEXP sexp_strata,
                    SEXP sexp_opts) {

  int n         = INTEGER(sexp_opts)[0];
  int fit       = INTEGER(sexp_opts)[1];
  int mode      = INTEGER(sexp_opts)[2];
  int n_tasks   = INTEGER(sexp_opts)[3];
  int seed      = INTEGER(sexp_opts)[4];
  int n_threads = INTEGER(sexp_opts)[5];

  if (!isReal(sexp_x) || !isReal(sexp_y) || n < 2 || n_tasks < 0 || n_threads < 1 ||
      XLENGTH(sexp_x) != (R_xlen_t) n * (n - 1) / 2 || XLENGTH(sexp_y) != XLENGTH(sexp_x))
    error("Invalid arguments to C_decay_refit()."); // # nocov

  perm_source_t ps;
  if (mode == 0) perm_source_init(&ps, n, sexp_perms, sexp_strata, seed);

  SEXP sexp_out = PROTECT(allocVector(REALSXP, (mode == 0) ? n_tasks + 1 : n_tasks));

  decay_refit(
    n, REAL(sexp_x), REAL(sexp_y), fit, mode, (mode == 0) ? &ps : NULL,
    n_tasks, seed, n_threads, REAL(sexp_out) );

  UNPROTECT(1);
  return sexp_out;
}

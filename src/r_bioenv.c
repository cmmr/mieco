// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/bioenv.c.

#include "mieco.h"
#include "bioenv.h"


//======================================================
// R interface.
//
// z:        n x p matrix of the standardized variables.
// targets:  List of 1 or 2 targets, in dist order.
//           Pearson / Spearman: standardized values or
//           ranks (double). Kendall: codes 0 .. K - 1 of
//           the distinct values (integer).
// ties:     Kendall: tied pairs in each target; else NULL.
// rxz:      With 2 targets, their correlation.
// opts:     c(method, metric, max_vars, n_threads).
//
// Returns list(r, best): the best correlation of each
// size, and a max_vars x max_vars integer matrix whose
// column k holds that size's subset (1-based variable
// indices, NA padded). Sizes with no correlation (every
// subset undefined) have r NA and an NA subset.
//======================================================
SEXP C_bioenv(SEXP sexp_z, SEXP sexp_targets, SEXP sexp_ties, SEXP sexp_rxz, SEXP sexp_opts) {

  int n         = nrows(sexp_z);
  int p         = ncols(sexp_z);
  int method    = INTEGER(sexp_opts)[0];
  int metric    = INTEGER(sexp_opts)[1];
  int max_vars  = INTEGER(sexp_opts)[2];
  int n_threads = INTEGER(sexp_opts)[3];
  int m         = LENGTH(sexp_targets);

  size_t N = (size_t) n * (size_t) (n - 1) / 2;

  if (n < 3 || p < 1 || max_vars < 1 || max_vars > p || n_threads < 1 ||
      m < 1 || m > 2 || N > INT_MAX / 3)
    error("Invalid arguments to C_bioenv()."); // # nocov

  const double *t[2]  = { NULL, NULL };
  const int    *tc[2] = { NULL, NULL };
  for (int c = 0; c < m; c++) {
    SEXP target = VECTOR_ELT(sexp_targets, c);
    if ((size_t) XLENGTH(target) != N) error("Invalid arguments to C_bioenv()."); // # nocov
    if (method == BE_KENDALL) tc[c] = INTEGER(target);
    else                      t[c]  = REAL(target);
  }

  SEXP sexp_r    = PROTECT(allocVector(REALSXP, max_vars));
  SEXP sexp_best = PROTECT(allocMatrix(INTSXP, max_vars, max_vars));

  bioenv_search(
    n, p, REAL(sexp_z), method, metric, max_vars, m, t, tc,
    (method == BE_KENDALL) ? REAL(sexp_ties) : NULL,
    (m == 2) ? asReal(sexp_rxz) : 0,
    n_threads, REAL(sexp_r), INTEGER(sexp_best) );

  SEXP sexp_out = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(sexp_out, 0, sexp_r);
  SET_VECTOR_ELT(sexp_out, 1, sexp_best);

  UNPROTECT(3);
  return sexp_out;
}

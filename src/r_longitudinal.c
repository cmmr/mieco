// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/longitudinal.c.

#include "mieco.h"
#include "longitudinal.h"


//======================================================
// R interface for nmit().
//
// sexp_subj:    each sample's subject, 0 .. S - 1 (S =
//               sexp_n_subj), or -1 to leave it out.
// sexp_method:  1 Pearson, 2 Spearman, 3 Kendall.
// sexp_mnorm:   1 Frobenius, 2 nuclear.
// Returns the packed distances, S (S - 1) / 2 values in
// the order of a `dist`.
//======================================================
SEXP C_nmit (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_pseudocount,
    SEXP sexp_subj, SEXP sexp_n_subj, SEXP sexp_method, SEXP sexp_mnorm,
    SEXP sexp_n_threads ) {

  int norm  = asInteger(sexp_norm);
  int S     = asInteger(sexp_n_subj);

  size_t n_dist = (size_t) S * (S - 1) / 2;
  SEXP   result = PROTECT(allocVector(REALSXP, (R_xlen_t) n_dist));

  init_n_ptrs(20);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  nmit_dist(   // Releases em.
    em, norm, asReal(sexp_pseudocount), INTEGER(sexp_subj), S,
    asInteger(sexp_method), asInteger(sexp_mnorm), asInteger(sexp_n_threads),
    REAL(result) );

  UNPROTECT(1);
  return result;
}


//======================================================
// R interface for volatility(): Vega's bootstrapCI() for
// each cell (a group at a state) of values.
//
// sexp_vals:  the values, cell after cell.
// sexp_pos:   n_cells + 1 offsets into sexp_vals.
// sexp_args:  n_resamples, seed.
// sexp_alpha: 1 - conf_level.
//
// For each cell (stream = its 0-based index): n_resamples
// means of n values drawn with replacement (index
// floor(u n), u from rng_unif()), each summed in draw
// order; sorted; then d3's (type 7) quantiles at alpha / 2
// and 1 - alpha / 2. A cell of no values gives NA.
// Returns a 2 x n_cells matrix: lower, upper.
//======================================================
SEXP C_volatility_ci (SEXP sexp_vals, SEXP sexp_pos, SEXP sexp_args, SEXP sexp_alpha) {

  const double *vals  = REAL(sexp_vals);
  const int    *pos   = INTEGER(sexp_pos);
  int           cells = length(sexp_pos) - 1;
  int           m     = INTEGER(sexp_args)[0];
  int           seed  = INTEGER(sexp_args)[1];
  double        alpha = asReal(sexp_alpha);

  // Cell c draws from PCG stream base + c; base is args[2] * 2^32 when
  // given (feature_volatility(): one cell per feature, group and state),
  // else 0 (volatility()).
  uint64_t base = length(sexp_args) > 2 ? ((uint64_t) INTEGER(sexp_args)[2]) << 32 : 0;

  SEXP result = PROTECT(allocMatrix(REALSXP, 2, cells));
  volatility_ci(cells, vals, pos, m, seed, base, alpha, REAL(result));

  UNPROTECT(1);
  return result;
}

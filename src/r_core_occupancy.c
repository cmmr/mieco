// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/core_occupancy.c.

#include "mieco.h"
#include "core_occupancy.h"


//======================================================
// R interface. For a table of n samples and D features
// (`margin` as in ecomatrix.c) of values of at least 0,
// normalized by `norm` (NORM_NONE or NORM_PERCENT), and
// `use` (one integer per sample: -1 to leave it out):
//
// Returns a double vector of D: each feature's sum over
// the pairs of used samples of |x_i - x_j|.
//======================================================
SEXP C_occupancy_bc(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_use,
    SEXP sexp_n_threads ) {

  int norm  = asInteger(sexp_norm);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (norm != NORM_NONE && norm != NORM_PERCENT)
    error("`norm` must be 'none' or 'percent'.");  // # nocov

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, norm, 0, n_thr, &tab);

  if (LENGTH(sexp_use) != tab.n)
    error("`use` must have one value per sample.");  // # nocov

  SEXP sexp_out = PROTECT(allocVector(REALSXP, tab.D));

  occupancy_bc(&tab, INTEGER(sexp_use), n_thr, REAL(sexp_out));

  UNPROTECT(1);
  return sexp_out;
}


SEXP C_occupancy_depths(SEXP sexp_counts, SEXP sexp_margin) {
  init_n_ptrs(10);
  const ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  SEXP out = PROTECT(allocVector(REALSXP, em->n_samples));
  occupancy_depths(em, REAL(out));
  free_all();
  UNPROTECT(1);
  return out;
}

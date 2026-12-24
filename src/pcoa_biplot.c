// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/pcoa_biplot.c.

#include "mieco.h"
#include "pcoa_biplot.h"


//======================================================
// counts:  A table in any form mieco's counts take
//          (dense, Matrix, slam).
// margin, norm, pseudocount: as for counts elsewhere.
// P:       n x k projection matrix (see the kernel).
// map:     For each sample of counts, its row in the
//          ordination (0-based), or -1 to leave it out.
//          Every row must be some sample's.
// n_threads
//
// Returns the m x k scores.
//======================================================
SEXP C_pcoa_biplot(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_pseudocount,
    SEXP sexp_P, SEXP sexp_map, SEXP sexp_n_threads ) {

  int    n           = nrows(sexp_P);
  int    k           = ncols(sexp_P);
  int    norm        = asInteger(sexp_norm);
  double pseudocount = asReal(sexp_pseudocount);
  int    n_threads   = asInteger(sexp_n_threads);

  if (n < 1 || k < 1 || n_threads < 1)
    error("Invalid arguments to C_pcoa_biplot()."); // # nocov

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  if (XLENGTH(sexp_map) != em->n_samples) {
    free_all();                                      // # nocov
    error("Invalid arguments to C_pcoa_biplot()."); // # nocov
  }

  SEXP sexp_out = PROTECT(allocMatrix(REALSXP, em->n_otus, k));
  pcoa_biplot_scores(
    em, norm, pseudocount, REAL(sexp_P), n, k, INTEGER(sexp_map), n_threads,
    REAL(sexp_out) );

  UNPROTECT(1);
  return sexp_out;
}

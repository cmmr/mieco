// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/dmm.c.

#include "mieco.h"
#include "dmm.h"


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


//======================================================
// sexp_types:  the numbers of types to fit (integers).
// sexp_init:   NULL, or an n x K matrix of starting
//              weights z (for a single K; replaces the
//              k-means starts).
//
// Returns, for each number of types, a list(status,
// nle, log_det, n_iters, converged, start, alpha (K x S),
// pi, z (n x K)); types in decreasing pi. status 0: no
// start could fill K clusters.
//======================================================
SEXP C_dmm (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_types,
            SEXP sexp_n_starts, SEXP sexp_max_iters, SEXP sexp_tol,
            SEXP sexp_seed, SEXP sexp_eta, SEXP sexp_nu, SEXP sexp_init,
            SEXP sexp_n_threads) {

  init_n_ptrs(40);

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int  n = em->n_samples, S = em->n_otus;
  int  n_types = length(sexp_types);
  int *types   = INTEGER(sexp_types);

  dmm_fit_t *fits = (dmm_fit_t *) R_alloc((size_t) n_types + 1, sizeof(dmm_fit_t));
  dmm_fit(
    em, types, n_types, asInteger(sexp_n_starts), asInteger(sexp_max_iters),
    asReal(sexp_tol), asInteger(sexp_seed), asReal(sexp_eta), asReal(sexp_nu),
    isNull(sexp_init) ? NULL : REAL(sexp_init), asInteger(sexp_n_threads), fits );

  SEXP sexp_result = PROTECT(allocVector(VECSXP, n_types));

  for (int t = 0; t < n_types; t++) {

    const dmm_fit_t *fit = fits + t;
    int              K   = types[t];

    SEXP sexp_fit = allocVector(VECSXP, 9);
    SET_VECTOR_ELT(sexp_result, t, sexp_fit);
    SET_VECTOR_ELT(sexp_fit, 0, ScalarInteger(fit->status));
    if (!fit->status) continue;

    SET_VECTOR_ELT(sexp_fit, 1, ScalarReal(fit->nle));
    SET_VECTOR_ELT(sexp_fit, 2, ScalarReal(fit->log_det));
    SET_VECTOR_ELT(sexp_fit, 3, ScalarInteger(fit->n_iters));
    SET_VECTOR_ELT(sexp_fit, 4, ScalarLogical(fit->converged));
    SET_VECTOR_ELT(sexp_fit, 5, ScalarInteger(fit->start));
    SET_VECTOR_ELT(sexp_fit, 6, copy_real(allocMatrix(REALSXP, K, S), fit->alpha));
    SET_VECTOR_ELT(sexp_fit, 7, copy_real(allocVector(REALSXP, K), fit->pi));
    SET_VECTOR_ELT(sexp_fit, 8, copy_real(allocMatrix(REALSXP, n, K), fit->z));
  }

  UNPROTECT(1);
  return sexp_result;
}

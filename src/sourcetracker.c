// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/sourcetracker.c.

#include "mieco.h"
#include "sourcetracker.h"


//======================================================
// R interface: collapse the source samples by
// environment, with the mean, truncated to a whole
// number (SourceTracker2's collapse_source_data(...,
// 'mean'), then astype(int32)).
//
// sexp_env: each sample's environment, 0 .. E - 1, or
//           -1 (not a source).
// Returns the E x F matrix.
//======================================================
SEXP C_st_collapse (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_env, SEXP sexp_n_envs) {

  int E = asInteger(sexp_n_envs);

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  SEXP sexp_res = PROTECT(allocMatrix(REALSXP, E, em->n_otus));
  st_collapse(em, INTEGER(sexp_env), E, REAL(sexp_res));
  free_all();

  UNPROTECT(1);
  return sexp_res;
}


//======================================================
// R interface: the sampler.
//
// sexp_src:        The E x F collapsed sources.
// sexp_sink_rows:  The sinks' rows of `counts` (0-based);
//                  ignored with `loo`.
// sexp_depth,      Rarefaction depths of the sources and
// sexp_sink_depth: sinks; 0 for none.
// sexp_pass_rec:   One per pass: 1 if a draw is taken
//                  after it.
//
// Returns list(draws, features, sources, sinks):
//   draws     V x (n_restarts x draws) x n_sinks counts of
//             reads per state, restart by restart.
//   features  NULL, or per sink the V x F reads per state
//             and feature, summed over the draws.
//   sources   The rarefied E x F sources.
//   sinks     NULL, or (with `details`) the rarefied sinks,
//             n_sinks x F.
//======================================================
SEXP C_sourcetracker (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_sink_rows, SEXP sexp_src,
    SEXP sexp_depth, SEXP sexp_sink_depth, SEXP sexp_alpha1, SEXP sexp_alpha2,
    SEXP sexp_beta, SEXP sexp_n_restarts, SEXP sexp_pass_rec, SEXP sexp_loo,
    SEXP sexp_features, SEXP sexp_seed, SEXP sexp_details, SEXP sexp_cpus ) {

  int E          = nrows(sexp_src);
  int F          = ncols(sexp_src);
  int n_restarts = asInteger(sexp_n_restarts);
  int n_passes   = length(sexp_pass_rec);
  int loo        = asLogical(sexp_loo);
  int features   = asLogical(sexp_features);
  int details    = asLogical(sexp_details);
  int n_thr      = asInteger(sexp_cpus);
  if (n_thr < 1) n_thr = 1;

  const int *pass_rec = INTEGER(sexp_pass_rec);
  int n_draws = 0;
  for (int p = 0; p < n_passes; p++) n_draws += pass_rec[p] != 0;

  int V = loo ? E : E + 1;
  int n_sinks = loo ? E : length(sexp_sink_rows);

  SEXP sexp_sources = PROTECT(allocMatrix(REALSXP, E, F));
  memcpy(REAL(sexp_sources), REAL(sexp_src), (size_t) E * F * sizeof(double));

  SEXP sexp_draws = PROTECT(alloc3DArray(INTSXP, V, n_restarts * n_draws, n_sinks));

  SEXP sexp_feat = PROTECT(features ? allocVector(VECSXP, n_sinks) : R_NilValue);
  double **feat  = NULL;
  if (features) {
    feat = (double **) R_alloc((size_t) n_sinks + 1, sizeof(double *));
    for (int j = 0; j < n_sinks; j++) {
      SEXP m = allocMatrix(REALSXP, V, F);
      SET_VECTOR_ELT(sexp_feat, j, m);
      feat[j] = REAL(m);
    }
  }

  SEXP sexp_sinks = PROTECT(details ? allocMatrix(REALSXP, n_sinks, F) : R_NilValue);

  ecomatrix_t *em = NULL;
  if (!loo) {
    init_n_ptrs(10);
    em = new_ecomatrix(sexp_counts, sexp_margin);
  }

  sourcetracker_in_t in = {
    em, loo ? NULL : INTEGER(sexp_sink_rows), n_sinks, E, F,
    asInteger(sexp_depth), asInteger(sexp_sink_depth), asReal(sexp_alpha1),
    asReal(sexp_alpha2), asReal(sexp_beta), n_restarts, pass_rec, n_passes,
    loo, asInteger(sexp_seed)
  };
  sourcetracker_t out = {
    INTEGER(sexp_draws), feat, details ? REAL(sexp_sinks) : NULL
  };
  sourcetracker(&in, n_thr, REAL(sexp_sources), &out);

  SEXP sexp_res = PROTECT(allocVector(VECSXP, 4));
  SET_VECTOR_ELT(sexp_res, 0, sexp_draws);
  SET_VECTOR_ELT(sexp_res, 1, sexp_feat);
  SET_VECTOR_ELT(sexp_res, 2, sexp_sources);
  SET_VECTOR_ELT(sexp_res, 3, sexp_sinks);
  SEXP nms = PROTECT(allocVector(STRSXP, 4));
  SET_STRING_ELT(nms, 0, mkChar("draws"));
  SET_STRING_ELT(nms, 1, mkChar("features"));
  SET_STRING_ELT(nms, 2, mkChar("sources"));
  SET_STRING_ELT(nms, 3, mkChar("sinks"));
  setAttrib(sexp_res, R_NamesSymbol, nms);

  UNPROTECT(6);
  return sexp_res;
}


//======================================================
// R interface, for the tests: SourceTracker2's
// ConditionalProbability(alpha1, alpha2, beta, src),
// set_n(n), precalculate(), then
// calculate_cp_slice(xi, m_xiV, m_V, n_vnoti), with its
// denominator n - 1 + beta V. `xi` is 0-based.
//======================================================
SEXP C_st_cond_prob (
    SEXP sexp_src, SEXP sexp_alpha1, SEXP sexp_alpha2, SEXP sexp_beta,
    SEXP sexp_n, SEXP sexp_xi, SEXP sexp_m_xiV, SEXP sexp_m_V, SEXP sexp_c ) {

  int    E = nrows(sexp_src), F = ncols(sexp_src);

  SEXP sexp_res = PROTECT(allocVector(REALSXP, E + 1));
  st_cond_prob(
    REAL(sexp_src), E, F, asReal(sexp_alpha1), asReal(sexp_alpha2),
    asReal(sexp_beta), asReal(sexp_n), asInteger(sexp_xi),
    asReal(sexp_m_xiV), asReal(sexp_m_V), INTEGER(sexp_c), REAL(sexp_res) );
  UNPROTECT(1);
  return sexp_res;
}

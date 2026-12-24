// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/composition_power.c.

#include "mieco.h"
#include "composition_power.h"


//======================================================
// R interface: each simulated study's Xmcupo.
//
// pi:     J x G matrix of each group's mean proportions.
// theta:  each group's overdispersion, 0 <= theta < 1.
// depth:  the depths to recycle, group by group.
// doff:   group g's depths are depth[doff[g] + 1 ..
//         doff[g + 1]] (length G + 1, from 0).
// sizes:  n_sizes x G integer matrix of samples per group.
// opts:   c(n_draws, seed, n_threads).
//
// Returns an n_draws x n_sizes matrix.
//======================================================
SEXP C_composition_power(
    SEXP sexp_pi, SEXP sexp_theta, SEXP sexp_depth, SEXP sexp_doff,
    SEXP sexp_sizes, SEXP sexp_opts ) {

  int J         = nrows(sexp_pi);
  int G         = ncols(sexp_pi);
  int n_sizes   = nrows(sexp_sizes);
  int n_draws   = INTEGER(sexp_opts)[0];
  int n_threads = INTEGER(sexp_opts)[2];

  if (J < 2 || G < 2 || ncols(sexp_sizes) != G || length(sexp_theta) != G ||
      length(sexp_doff) != G + 1 || n_draws < 1 || n_threads < 1)
    error("Invalid arguments to C_composition_power()."); // # nocov

  SEXP res = PROTECT(allocMatrix(REALSXP, n_draws, n_sizes));

  composition_power(
    J, G, REAL(sexp_pi), REAL(sexp_theta), REAL(sexp_depth), INTEGER(sexp_doff),
    n_sizes, INTEGER(sexp_sizes), n_draws, INTEGER(sexp_opts)[1], n_threads,
    REAL(res) );

  UNPROTECT(1);
  return res;
}


//======================================================
// R interface: HMP's estimates and statistic for given
// counts, for the pilot (Xmcupo.sevsample(): replace =
// FALSE) and for tests (Xmcupo.statistics.Hnull.Ha()'s
// steps on given simulated counts: replace = TRUE).
//
// counts: n x J (double); grp: each sample's group, 0 ..
// G - 1.
//
// Returns list(statistic, pi (J x G), theta (G)).
//======================================================
SEXP C_xmcupo(SEXP sexp_counts, SEXP sexp_grp, SEXP sexp_G, SEXP sexp_replace) {

  int n = nrows(sexp_counts);
  int J = ncols(sexp_counts);
  int G = asInteger(sexp_G);

  const char *names[] = { "statistic", "pi", "theta", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(res, 1, allocMatrix(REALSXP, J, G));
  SET_VECTOR_ELT(res, 2, allocVector(REALSXP, G));

  double stat = composition_xmcupo(
    n, J, G, REAL(sexp_counts), INTEGER(sexp_grp), asLogical(sexp_replace),
    REAL(VECTOR_ELT(res, 1)), REAL(VECTOR_ELT(res, 2)) );

  SET_VECTOR_ELT(res, 0, ScalarReal(stat));
  UNPROTECT(1);
  return res;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/composition_power.c.

#include "mieco.h"
#include "composition_power.h"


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

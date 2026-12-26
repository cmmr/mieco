// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/neutral_model.c.

#include "mieco.h"
#include "neutral_model.h"


//======================================================
// R interface. For a count table of n samples and D
// features (`margin` as in ecomatrix.c), `group` (one
// integer per sample: 0 .. G - 1, or -1 to leave the
// sample out) and G:
//
// Returns list(total, occ): G x D matrices of each
// feature's total count, and the number of samples it is
// present in (count > 0), in each group.
//======================================================
SEXP C_neutral_stats(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_group, SEXP sexp_n_groups,
    SEXP sexp_n_threads ) {

  int G     = asInteger(sexp_n_groups);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (G < 1) error("No groups.");  // # nocov

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, NORM_NONE, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;

  if (LENGTH(sexp_group) != n)
    error("`group` must have one value per sample.");  // # nocov

  SEXP sexp_total = PROTECT(allocMatrix(REALSXP, G, D));
  SEXP sexp_occ   = PROTECT(allocMatrix(INTSXP,  G, D));

  neutral_stats(
    &tab, INTEGER(sexp_group), G, n_thr, REAL(sexp_total), INTEGER(sexp_occ) );

  SEXP result = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(result, 0, sexp_total);
  SET_VECTOR_ELT(result, 1, sexp_occ);

  SEXP names = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(names, 0, mkChar("total"));
  SET_STRING_ELT(names, 1, mkChar("occ"));
  setAttrib(result, R_NamesSymbol, names);

  UNPROTECT(4);
  return result;
}


// neutral_fit() of the abundances and occurrences: list(curves (K x 5),
// partition (1 .. 3), stats (m, its interval and error, gof), flags).
SEXP C_neutral_fit(SEXP sexp_p, SEXP sexp_occ, SEXP sexp_N, SEXP sexp_n, SEXP sexp_conf) {

  int  K      = LENGTH(sexp_p);
  SEXP result = PROTECT(allocVector(VECSXP, 4));
  SEXP curves = allocMatrix(REALSXP, K, 5);  SET_VECTOR_ELT(result, 0, curves);
  SEXP part   = allocVector(INTSXP, K);      SET_VECTOR_ELT(result, 1, part);
  SEXP stats  = allocVector(REALSXP, 16);    SET_VECTOR_ELT(result, 2, stats);
  SEXP flags  = allocVector(INTSXP, 4);      SET_VECTOR_ELT(result, 3, flags);

  double       *x = REAL(curves);
  neutral_fit_t f = { x, x + K, x + 2 * (size_t) K, x + 3 * (size_t) K, x + 4 * (size_t) K, INTEGER(part), 0, 0, 0, 0, { 0 }, 0, 0, 0, 0 };
  neutral_fit(REAL(sexp_p), REAL(sexp_occ), K, asReal(sexp_N), asReal(sexp_n), asReal(sexp_conf), &f);

  for (int k = 0; k < K; k++) INTEGER(part)[k]++;
  double one[] = { f.m, f.lower, f.upper, f.se };
  int    said[] = { f.several, f.edge, f.exact, f.flat };
  memcpy(REAL(stats), one, sizeof(one));
  memcpy(REAL(stats) + 4, f.gof, sizeof(f.gof));
  memcpy(INTEGER(flags), said, sizeof(said));
  UNPROTECT(1);
  return result;
}

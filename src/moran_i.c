// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/moran_i.c.

#include "mieco.h"
#include "moran_i.h"


//======================================================
// The weights.
//
// w:      the raw weights: an n x n matrix (any diagonal,
//         which is ignored), or, with `inverse`, packed
//         distances (a dist's lower triangle, all > 0)
//         whose weights are 1 / d.
// style:  0 row-standardised, 1 binary, 2 variance-
//         stabilising, 3 none.
//
// Returns list(S, s = c(s0, s1, s2), islands): S the
// packed lower triangle of (W + W') / 2 after the
// transformation; s0 = sum(W), s1 = sum((W + W')^2) / 2,
// s2 = sum((rowSums(W) + colSums(W))^2), as libpysal's;
// and the number of samples whose raw weights are all 0.
//======================================================
SEXP C_moran_weights(SEXP sexp_w, SEXP sexp_n, SEXP sexp_inverse, SEXP sexp_style) {

  int n       = asInteger(sexp_n);
  int inverse = asLogical(sexp_inverse);
  int style   = asInteger(sexp_style);

  if (!isReal(sexp_w) || n < 2 || style < 0 || style > 3 ||
      XLENGTH(sexp_w) != (inverse ? (R_xlen_t) n * (n - 1) / 2 : (R_xlen_t) n * n))
    error("Invalid arguments to C_moran_weights()."); // # nocov

  SEXP sexp_S = PROTECT(allocVector(REALSXP, (R_xlen_t) n * (n - 1) / 2));
  SEXP sexp_s = PROTECT(allocVector(REALSXP, 3));

  int islands = moran_weights(
    REAL(sexp_w), n, inverse, style, REAL(sexp_S), REAL(sexp_s) );

  SEXP res = PROTECT(allocVector(VECSXP, 3));
  SET_VECTOR_ELT(res, 0, sexp_S);
  SET_VECTOR_ELT(res, 1, sexp_s);
  SET_VECTOR_ELT(res, 2, ScalarInteger(islands));

  SEXP nms = PROTECT(allocVector(STRSXP, 3));
  SET_STRING_ELT(nms, 0, mkChar("S"));
  SET_STRING_ELT(nms, 1, mkChar("s"));
  SET_STRING_ELT(nms, 2, mkChar("islands"));
  setAttrib(res, R_NamesSymbol, nms);

  UNPROTECT(4);
  return res;
}


//======================================================
// R interface.
//
// S:      packed lower triangle (C_moran_weights()'s S).
// z:      n centred values.
// perms:  n x n_perm integer matrix of 0-based
//         permutations, or NULL for random ones.
// opts:   c(n_perm, seed, n_threads).
//
// Returns z' S z for the observed values, then for each
// permutation (length n_perm + 1).
//======================================================
SEXP C_moran_perm(SEXP sexp_S, SEXP sexp_z, SEXP sexp_perms, SEXP sexp_opts) {

  int n         = length(sexp_z);
  int n_perm    = INTEGER(sexp_opts)[0];
  int seed      = INTEGER(sexp_opts)[1];
  int n_threads = INTEGER(sexp_opts)[2];

  if (!isReal(sexp_S) || !isReal(sexp_z) || n < 2 || n_perm < 0 || n_threads < 1 ||
      XLENGTH(sexp_S) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_moran_perm()."); // # nocov

  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, R_NilValue, seed);

  SEXP sexp_out = PROTECT(allocVector(REALSXP, n_perm + 1));
  moran_perm(n, REAL(sexp_S), REAL(sexp_z), &ps, n_perm, n_threads, REAL(sexp_out));

  UNPROTECT(1);
  return sexp_out;
}

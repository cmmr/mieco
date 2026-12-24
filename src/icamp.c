// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/icamp.c.

#include "mieco.h"
#include "icamp.h"


//======================================================
// R interface.
//
// edge      E x 2 integer matrix (1-based node numbers).
// len       E branch lengths.
// ntip      T.
// ds        the distance limit (>= 0).
// min_size  the smallest bin (>= 1).
//
// Returns list(label, strict, diameter, cut): each tip's
// bin label and strict bin label (1-based node numbers),
// the tree's diameter and the cut's depth.
//======================================================
SEXP C_icamp_bins (SEXP sexp_edge, SEXP sexp_len, SEXP sexp_ntip, SEXP sexp_ds, SEXP sexp_min_size) {

  int    E   = nrows(sexp_edge);
  int    T   = asInteger(sexp_ntip);
  double ds  = asReal(sexp_ds);
  int    lim = asInteger(sexp_min_size);

  if (T < 1 || XLENGTH(sexp_len) != E)
    error("Invalid arguments to C_icamp_bins()."); // # nocov

  const char *names[] = { "label", "strict", "diameter", "cut", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, names));
  SEXP s_lab  = PROTECT(allocVector(INTSXP, T));
  SEXP s_str  = PROTECT(allocVector(INTSXP, T));
  double diam, cut;

  icamp_bins(
    E, INTEGER(sexp_edge), REAL(sexp_len), T, ds, lim,
    INTEGER(s_lab), INTEGER(s_str), &diam, &cut );

  SET_VECTOR_ELT(result, 0, s_lab);
  SET_VECTOR_ELT(result, 1, s_str);
  SET_VECTOR_ELT(result, 2, ScalarReal(diam));
  SET_VECTOR_ELT(result, 3, ScalarReal(cut));
  UNPROTECT(3);
  return result;
}

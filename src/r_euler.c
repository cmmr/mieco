// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/euler.c's areas and places, for the tests: what draws a diagram
// (core/plot_sets.c) calls them itself.

#include "mieco.h"
#include "euler.h"


// The areas of the regions of the ellipses (x, y, a, b, angle in radians), by
// mask from 1.
SEXP C_euler_areas (SEXP sexp_shapes) {
  int  k   = nrows(sexp_shapes);
  SEXP out = PROTECT(allocVector(REALSXP, (1 << k) - 1));
  euler_shape_areas(REAL(sexp_shapes), k, REAL(out));
  UNPROTECT(1);
  return out;
}


// For each region of `masks`, the point where a label of half-width `w` and
// half-height `h` has the most room, and that room: at least 1 when the
// label fits. A region too thin for the search gets the middle of its
// longest arc, and a room of 0. Returns a matrix: x, y, room.
SEXP C_euler_place (SEXP sexp_shapes, SEXP sexp_masks, SEXP sexp_w, SEXP sexp_h) {

  int  n   = length(sexp_masks);
  SEXP out = PROTECT(allocMatrix(REALSXP, n, 3));
  euler_place(
    REAL(sexp_shapes), nrows(sexp_shapes), INTEGER(sexp_masks), n, REAL(sexp_w),
    REAL(sexp_h), REAL(out) );
  UNPROTECT(1);
  return out;
}

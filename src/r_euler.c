// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/euler.c.

#include "mieco.h"
#include "euler.h"


// want: the regions' areas, by mask from 1; more than 2^-32 of their sum in
// every set. The fit's add up to 1. ellipse:
// whether to fit ellipses. venn: a matrix of the k ellipses (x, y, a, b,
// angle in radians) of a Venn diagram, to start from, or NULL. n_starts: how
// many more starts there are, for ellipses; five times as many for circles.
// loss: LOSS_*. Returns the ellipses, by row, and the loss.
SEXP C_euler_fit (SEXP sexp_want, SEXP sexp_ellipse, SEXP sexp_venn, SEXP sexp_n_starts, SEXP sexp_loss) {

  int  m   = length(sexp_want), k = euler_n_sets(m);
  SEXP out = PROTECT(allocVector(VECSXP, 2));
  SEXP mat = PROTECT(allocMatrix(REALSXP, k, 5));
  double loss = euler_fit(
    REAL(sexp_want), m, asLogical(sexp_ellipse),
    isNull(sexp_venn) ? NULL : REAL(sexp_venn), asInteger(sexp_n_starts),
    asInteger(sexp_loss), REAL(mat) );
  SET_VECTOR_ELT(out, 0, mat);
  SET_VECTOR_ELT(out, 1, ScalarReal(loss));
  UNPROTECT(2);
  return out;
}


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

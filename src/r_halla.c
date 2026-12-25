// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/halla.c.

#include "mieco.h"
#include "halla.h"


//======================================================
// R interface: C_halla_linkage(dists, method, cpus).
//
// dists:  a list of condensed distance vectors (any
//         number of trees; each of n (n - 1) / 2 values).
// method: SciPy's code: 0 single, 1 complete, 2 average,
//         6 weighted.
//
// Returns a list of SciPy linkage matrices (n - 1 x 4:
// left, right, height, size; ids 0-based).
//======================================================
SEXP C_halla_linkage (SEXP sexp_dists, SEXP sexp_method, SEXP sexp_cpus) {

  int ntree = LENGTH(sexp_dists);

  int           *n = (int *)           R_alloc(ntree, sizeof(int));
  const double **D = (const double **) R_alloc(ntree, sizeof(double *));
  double       **Z = (double **)       R_alloc(ntree, sizeof(double *));

  SEXP res = PROTECT(allocVector(VECSXP, ntree));
  for (int t = 0; t < ntree; t++) {
    SEXP d  = VECTOR_ELT(sexp_dists, t);
    n[t]    = halla_n_points((int64_t) XLENGTH(d));
    D[t]    = REAL(d);
    SEXP Zt = allocMatrix(REALSXP, n[t] > 1 ? n[t] - 1 : 0, 4);
    SET_VECTOR_ELT(res, t, Zt);
    Z[t]    = REAL(Zt);
  }

  halla_linkage(asInteger(sexp_method), ntree, n, D, Z, asInteger(sexp_cpus));

  UNPROTECT(1);
  return res;
}


//======================================================
// R interface: C_halla_pairwise(Y, method, min, cpus).
//
// Y:      n x q double matrix, with NAs.
// method: 0 Pearson, 1 Spearman.
// min:    the fewest samples a pair needs.
//
// Returns the correlations of every pair of columns, in a
// `dist`'s order, each on the samples where both are
// present; NaN for fewer than `min` samples or a column
// constant over them.
//======================================================
SEXP C_halla_pairwise (SEXP sexp_Y, SEXP sexp_method, SEXP sexp_min, SEXP sexp_cpus) {

  int    n   = nrows(sexp_Y), q = ncols(sexp_Y);
  size_t len = (size_t) q * (q - 1) / 2;
  SEXP   res = PROTECT(allocVector(REALSXP, len));

  halla_pairwise(
    n, q, REAL(sexp_Y), asInteger(sexp_method), asInteger(sexp_min), asInteger(sexp_cpus),
    REAL(res) );

  UNPROTECT(1);
  return res;
}


//======================================================
// R interface: C_halla_blocks(R, xl, xr, xlo, xhi, xroot,
// yl, yr, ylo, yhi, yroot, fnr, gini).
//
// R:    p x q integer matrix (0/1), the reject flags with
//       rows in x's tree pre-order and columns in y's.
// xl, xr: each node's children (-1 for leaves), by node
//       id (SciPy's: leaves 0 .. p - 1, then the merges).
// xlo, xhi: each node's leaves, as pre-order positions
//       [lo, hi).
// xroot: the root's id. Likewise for y.
// fnr, gini: fnr_thresh, gini_uncertainty_level.
//
// Returns an integer matrix of the blocks found (x node,
// y node), in HAllA's order of discovery.
//======================================================
SEXP C_halla_blocks (
    SEXP sexp_R, SEXP sexp_xl, SEXP sexp_xr, SEXP sexp_xlo, SEXP sexp_xhi, SEXP sexp_xroot,
    SEXP sexp_yl, SEXP sexp_yr, SEXP sexp_ylo, SEXP sexp_yhi, SEXP sexp_yroot,
    SEXP sexp_fnr, SEXP sexp_gini ) {

  halla_tree_t x = {
    INTEGER(sexp_xl), INTEGER(sexp_xr), INTEGER(sexp_xlo), INTEGER(sexp_xhi),
    asInteger(sexp_xroot) };
  halla_tree_t y = {
    INTEGER(sexp_yl), INTEGER(sexp_yr), INTEGER(sexp_ylo), INTEGER(sexp_yhi),
    asInteger(sexp_yroot) };

  int *found;
  int  nb = halla_blocks(
    nrows(sexp_R), ncols(sexp_R), INTEGER(sexp_R), &x, &y,
    asReal(sexp_fnr), asReal(sexp_gini), &found );

  SEXP res = PROTECT(allocMatrix(INTSXP, nb, 2));
  for (int k = 0; k < nb; k++) {
    INTEGER(res)[k]      = found[2 * k];
    INTEGER(res)[nb + k] = found[2 * k + 1];
  }
  UNPROTECT(1);
  return res;
}

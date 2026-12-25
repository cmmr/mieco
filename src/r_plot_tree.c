// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/plot_tree.c.

#include "mieco.h"
#include "plot_tree.h"


// edge: E x 2 integer matrix (parent, child), 1-based node numbers 1..N,
// tips 1..ntip; len: E branch lengths, or NULL; root_len: the root edge's
// length (0 for none). Every node but one is a child exactly once (checked
// in R by tree_check()). Returns list(
//   pre:    the nodes in preorder (1-based),
//   parent: each node's parent (0 for the root),
//   edge:   the row of `edge` leading to each node (0 for the root),
//   y:      tips Ntip..1 in preorder, internal nodes the midpoint of their
//           first and last child,
//   lo, hi: the smallest and largest tip y below each node,
//   depth:  edges from the root,
//   height: 0 for tips, 1 + the largest child's for internal nodes,
//   x:      root_len plus the summed branch lengths from the root (NULL
//           without `len`),
//   first, last: each node's first and last child (0 for tips) ).
SEXP C_tree_layout (SEXP sexp_edge, SEXP sexp_len, SEXP sexp_N, SEXP sexp_root_len) {

  int N       = asInteger(sexp_N);
  int has_len = !isNull(sexp_len);

  SEXP sexp_pre    = PROTECT(allocVector(INTSXP,  N));
  SEXP sexp_parent = PROTECT(allocVector(INTSXP,  N));
  SEXP sexp_erow   = PROTECT(allocVector(INTSXP,  N));
  SEXP sexp_y      = PROTECT(allocVector(REALSXP, N));
  SEXP sexp_lo     = PROTECT(allocVector(REALSXP, N));
  SEXP sexp_hi     = PROTECT(allocVector(REALSXP, N));
  SEXP sexp_depth  = PROTECT(allocVector(INTSXP,  N));
  SEXP sexp_height = PROTECT(allocVector(INTSXP,  N));
  SEXP sexp_x      = PROTECT(has_len ? allocVector(REALSXP, N) : R_NilValue);
  SEXP sexp_first  = PROTECT(allocVector(INTSXP,  N));
  SEXP sexp_last   = PROTECT(allocVector(INTSXP,  N));

  tree_layout_t out = {
    .pre    = INTEGER(sexp_pre),
    .parent = INTEGER(sexp_parent),
    .erow   = INTEGER(sexp_erow),
    .depth  = INTEGER(sexp_depth),
    .height = INTEGER(sexp_height),
    .first  = INTEGER(sexp_first),
    .last   = INTEGER(sexp_last),
    .y      = REAL(sexp_y),
    .lo     = REAL(sexp_lo),
    .hi     = REAL(sexp_hi),
    .x      = has_len ? REAL(sexp_x) : NULL
  };
  tree_layout(
    INTEGER(sexp_edge), nrows(sexp_edge), has_len ? REAL(sexp_len) : NULL, N,
    asReal(sexp_root_len), &out );

  const char *nms[] = {
    "pre", "parent", "edge", "y", "lo", "hi", "depth", "height", "x",
    "first", "last", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, nms));
  SET_VECTOR_ELT(res, 0,  sexp_pre);
  SET_VECTOR_ELT(res, 1,  sexp_parent);
  SET_VECTOR_ELT(res, 2,  sexp_erow);
  SET_VECTOR_ELT(res, 3,  sexp_y);
  SET_VECTOR_ELT(res, 4,  sexp_lo);
  SET_VECTOR_ELT(res, 5,  sexp_hi);
  SET_VECTOR_ELT(res, 6,  sexp_depth);
  SET_VECTOR_ELT(res, 7,  sexp_height);
  SET_VECTOR_ELT(res, 8,  sexp_x);
  SET_VECTOR_ELT(res, 9,  sexp_first);
  SET_VECTOR_ELT(res, 10, sexp_last);
  UNPROTECT(12);
  return res;
}

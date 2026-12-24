// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/root_midpoint.c.

#include "mieco.h"
#include "root_midpoint.h"


/*
 * Midpoint rooting.
 *
 * sexp_edge:        integer edge matrix (validated in R: one root, every
 *                   other node a child once, tips 1 .. T never parents).
 * sexp_len:         finite edge lengths.
 * sexp_ntip:        T.
 * sexp_edge_labels: FALSE, node labels stay with their nodes; TRUE, each
 *                   label belongs to the branch above its node and moves
 *                   with it (scikit-bio's branch_attrs = ["name"]).
 *
 * Returns list(edge, edge.length, Nnode, node_src, case) where node_src[i]
 * is the input node (1-based) whose label internal node T + 1 + i takes, or
 * 0 for none, and case is 1 (the root is an existing node) or 2 (a node was
 * inserted on a branch).
 */
SEXP C_root_midpoint (SEXP sexp_edge, SEXP sexp_len, SEXP sexp_ntip, SEXP sexp_edge_labels) {

  midpoint_tree_t mt;
  root_midpoint(
    INTEGER(sexp_edge), nrows(sexp_edge), REAL(sexp_len), asInteger(sexp_ntip),
    asLogical(sexp_edge_labels), &mt );

  int m = mt.n_edges, n_int = mt.n_int;

  SEXP sexp_res   = PROTECT(allocVector(VECSXP, 5));
  SEXP sexp_edges = PROTECT(allocMatrix(INTSXP, m, 2));
  SEXP sexp_elen  = PROTECT(allocVector(REALSXP, m));
  SEXP sexp_src   = PROTECT(allocVector(INTSXP, n_int));
  memcpy(INTEGER(sexp_edges), mt.edge,     2 * (size_t) m * sizeof(int));
  memcpy(REAL(sexp_elen),     mt.len,      (size_t) m * sizeof(double));
  memcpy(INTEGER(sexp_src),   mt.node_src, (size_t) n_int * sizeof(int));

  SET_VECTOR_ELT(sexp_res, 0, sexp_edges);
  SET_VECTOR_ELT(sexp_res, 1, sexp_elen);
  SET_VECTOR_ELT(sexp_res, 2, ScalarInteger(n_int));
  SET_VECTOR_ELT(sexp_res, 3, sexp_src);
  SET_VECTOR_ELT(sexp_res, 4, ScalarInteger(mt.rm_case));

  UNPROTECT(4);
  return sexp_res;
}


/*
 * How the root that mieco's tree walks use (node T + 1) sits in the tree:
 * c(children, u1, u2), where u1 >= u2 are the two largest distances from
 * the root to a tip through different children (u2 = NA for one child).
 * A root with three or more children and u1 > u2 looks unrooted; one with
 * u1 == u2 is at the tree's midpoint.
 */
SEXP C_root_balance (SEXP sexp_edge, SEXP sexp_len, SEXP sexp_ntip) {

  double res[3];
  if (root_balance(INTEGER(sexp_edge), nrows(sexp_edge), REAL(sexp_len), asInteger(sexp_ntip), res))
    return R_NilValue;  // # nocov

  SEXP sexp_res = PROTECT(allocVector(REALSXP, 3));
  for (int i = 0; i < 3; i++) REAL(sexp_res)[i] = res[i];
  UNPROTECT(1);
  return sexp_res;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/prune_tree.c.

#include "mieco.h"
#include "prune_tree.h"


/*
 * sexp_edge:      integer edge matrix, checked in R by tree_check(): one
 *                 root, every other node a child once, tips 1 .. T never
 *                 parents, every internal node a parent.
 * sexp_len:       the branch lengths (double), or NULL.
 * sexp_ntip:      T.
 * sexp_keep:      logical, one per tip: whether to keep it (at least one).
 * sexp_keep_root: TRUE to keep the old root.
 *
 * Returns list(edge, edge.length (or NULL), Nnode, tips, nodes): `tips` the
 * input numbers of the kept tips (in the result's order), `nodes` the input
 * number of each internal node of the result (whose label it takes).
 */
SEXP C_prune_tree (SEXP sexp_edge, SEXP sexp_len, SEXP sexp_ntip, SEXP sexp_keep, SEXP sexp_keep_root) {

  int        E         = nrows(sexp_edge);
  const int *edge      = INTEGER(sexp_edge);
  int        T         = asInteger(sexp_ntip);
  const int *keep      = LOGICAL(sexp_keep);
  int        keep_root = asLogical(sexp_keep_root);
  int        N         = E + 1;
  const double *elen   = isNull(sexp_len) ? NULL : REAL(sexp_len);

  if (T < 1 || T > N || XLENGTH(sexp_keep) != T || (elen && XLENGTH(sexp_len) != E))
    error("Internal error in C_prune_tree()."); // # nocov

  pruned_tree_t pt;
  prune_tree(edge, E, elen, T, keep, keep_root, &pt);

  int n_edges = pt.n_edges, K = pt.n_tips, n_int = pt.n_int;
  SEXP sexp_res   = PROTECT(allocVector(VECSXP, 5));
  SEXP sexp_oedge = PROTECT(allocMatrix(INTSXP, n_edges, 2));
  SEXP sexp_olen  = PROTECT(elen ? allocVector(REALSXP, n_edges) : R_NilValue);
  SEXP sexp_tips  = PROTECT(allocVector(INTSXP, K));
  SEXP sexp_nodes = PROTECT(allocVector(INTSXP, n_int));
  memcpy(INTEGER(sexp_oedge), pt.edge, 2 * (size_t) n_edges * sizeof(int));
  if (elen) memcpy(REAL(sexp_olen), pt.len, (size_t) n_edges * sizeof(double));
  memcpy(INTEGER(sexp_tips),  pt.tips,  (size_t) K * sizeof(int));
  memcpy(INTEGER(sexp_nodes), pt.nodes, (size_t) n_int * sizeof(int));

  SET_VECTOR_ELT(sexp_res, 0, sexp_oedge);
  SET_VECTOR_ELT(sexp_res, 1, sexp_olen);
  SET_VECTOR_ELT(sexp_res, 2, ScalarInteger(n_int));
  SET_VECTOR_ELT(sexp_res, 3, sexp_tips);
  SET_VECTOR_ELT(sexp_res, 4, sexp_nodes);
  UNPROTECT(5);
  return sexp_res;
}

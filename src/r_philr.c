// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/philr.c.

#include "mieco.h"
#include "philr.h"


// Frees new_ecomatrix()'s allocations, then raises an R error.
#define STOP(...) do { free_all(); error(__VA_ARGS__); } while (0)


static SEXP int_vec(const int *x, int n) {
  SEXP v = allocVector(INTSXP, n);
  memcpy(INTEGER(v), x, (size_t) n * sizeof(int));
  return v;
}

static SEXP dbl_vec(const double *x, int n) {
  SEXP v = allocVector(REALSXP, n);
  memcpy(REAL(v), x, (size_t) n * sizeof(double));
  return v;
}


//======================================================
// R interface: the tree that philr() uses.
//
// sexp_edge:     the phylo edge matrix (integer, E x 2).
// sexp_len:      its edge lengths (double, E), or NULL.
// sexp_ntip:     the number of tips (length(tip.label)).
// sexp_tip_feat: for each tip, its feature's 0-based
//                index in the count table, or -1 if
//                the table doesn't have it.
//
// Every feature has one tip (R checks), so the D kept
// tips give a tree with D - 1 internal nodes after:
//
//   1. dropping the tips that aren't features, and the
//      internal nodes left without kept tips;
//   2. collapsing each node left with one child into
//      that child, adding their branch lengths (a root
//      with one child is dropped, with its length);
//   3. resolving each node with k > 2 children c_1 ..
//      c_k into a ladder, as ape::multi2di(random =
//      FALSE) does: the node gets c_1 and a new node
//      (branch length 0), which gets c_2 and the next,
//      ..., the last getting c_{k-1} and c_k.
//
// Internal nodes are numbered k = 0 .. D - 2 in
// preorder (first child first; the root is 0); node k
// has id D + k, and a tip has its feature's index.
//
// Returns a list:
//   c1, c2:     each node's first ("+") and second
//               ("-") child (ids);
//   orig:       each node's ape number in the input
//               tree, or 0 for a node added in step 3;
//   ladder:     for an added node, the ape number of
//               the node it resolves, else 0;
//   rung:       for an added node, its place in the
//               ladder (1, 2, ...), else 0;
//   edge_par, edge_child, edge_len: the edges, in
//               preorder (the cladewise order);
//   blw:        sum of the two child branch lengths,
//               zero-length tip branches given the
//               smallest positive branch length;
//   md:         blw plus each child's mean distance to
//               its tips (with the same lengths);
//   n_poly:     the number of nodes resolved in step 3;
//   modified:   whether any of steps 1-3 changed the
//               tree.
// blw and md are NA when a branch length is missing,
// or when no branch length is positive.
//======================================================
SEXP C_philr_tree(SEXP sexp_edge, SEXP sexp_len, SEXP sexp_ntip, SEXP sexp_tip_feat) {

  if (!isInteger(sexp_edge) || !isMatrix(sexp_edge) || ncols(sexp_edge) != 2)
    error("`tree` is not a valid phylo object: malformed edge matrix.");  // # nocov: philr_tree() checks it

  int        E      = nrows(sexp_edge);
  const int *edge   = INTEGER(sexp_edge);
  int        n_tips = asInteger(sexp_ntip);
  const int *tfeat  = INTEGER(sexp_tip_feat);
  int        N      = E + 1;

  const double *elen = isNull(sexp_len) ? NULL : REAL(sexp_len);
  if (elen && XLENGTH(sexp_len) != E)
    error("`tree` is not a valid phylo object: it has %d edges but %d edge lengths.",
          E, (int) XLENGTH(sexp_len));

  if (n_tips < 2 || n_tips > N || XLENGTH(sexp_tip_feat) != n_tips)
    error("`tree` is not a valid phylo object."); // # nocov

  philr_tree_t t;
  philr_tree(edge, E, elen, n_tips, tfeat, &t);

  const char *nms[] = {
    "c1", "c2", "orig", "ladder", "rung", "edge_par", "edge_child", "edge_len",
    "blw", "md", "n_poly", "modified", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, nms));
  SET_VECTOR_ELT(res,  0, int_vec(t.c1,       t.ni));
  SET_VECTOR_ELT(res,  1, int_vec(t.c2,       t.ni));
  SET_VECTOR_ELT(res,  2, int_vec(t.orig,     t.ni));
  SET_VECTOR_ELT(res,  3, int_vec(t.ladder,   t.ni));
  SET_VECTOR_ELT(res,  4, int_vec(t.rung,     t.ni));
  SET_VECTOR_ELT(res,  5, int_vec(t.edge_par, 2 * t.ni));
  SET_VECTOR_ELT(res,  6, int_vec(t.edge_chd, 2 * t.ni));
  SET_VECTOR_ELT(res,  7, dbl_vec(t.edge_len, 2 * t.ni));
  SET_VECTOR_ELT(res,  8, dbl_vec(t.blw,      t.ni));
  SET_VECTOR_ELT(res,  9, dbl_vec(t.md,       t.ni));
  SET_VECTOR_ELT(res, 10, ScalarInteger(t.n_poly));
  SET_VECTOR_ELT(res, 11, ScalarLogical(t.modified));

  UNPROTECT(1);
  return res;
}


//======================================================
// R interface: per-feature sums over the samples of
// x = value + pseudocount, for the part weights. A
// D x 4 matrix with columns: sum of x, sum of x^2,
// mean of log(x), and sum of (log(x) - that mean)^2.
// Stored values are summed in sample order, then the
// unstored zeros' share.
//======================================================
SEXP C_philr_stats(SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_pseudocount) {

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  SEXP result = PROTECT(allocMatrix(REALSXP, em->n_otus, 4));

  philr_stats(em, asReal(sexp_pseudocount), REAL(result));

  free_all();
  UNPROTECT(1);
  return result;
}


//======================================================
// R interface: the coordinates as a dense matrix in
// the input's orientation (samples x coordinates for
// margin 1). sexp_c1, sexp_c2: C_philr_tree()'s;
// sexp_col: each node's 0-based column; sexp_p: the
// part weights, per feature; sexp_f: the ILR weights,
// per node (in C_philr_tree()'s order).
//======================================================
SEXP C_philr_coords(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_c1, SEXP sexp_c2,
    SEXP sexp_col, SEXP sexp_p, SEXP sexp_f, SEXP sexp_pseudocount,
    SEXP sexp_n_threads ) {

  int margin = asInteger(sexp_margin);
  int n_thr  = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int ns = em->n_samples;
  int D  = em->n_otus;
  int ni = D - 1;

  if (LENGTH(sexp_c1) != ni || LENGTH(sexp_c2) != ni || LENGTH(sexp_col) != ni ||
      LENGTH(sexp_p) != D || LENGTH(sexp_f) != ni)
    STOP("Invalid arguments to C_philr_coords()."); // # nocov

  SEXP result = PROTECT(margin == 1 ? allocMatrix(REALSXP, ns, ni) : allocMatrix(REALSXP, ni, ns));

  philr_coords(
    em, margin, INTEGER(sexp_c1), INTEGER(sexp_c2), INTEGER(sexp_col),
    REAL(sexp_p), REAL(sexp_f), asReal(sexp_pseudocount), n_thr, REAL(result) );

  free_all();
  UNPROTECT(1);
  return result;
}

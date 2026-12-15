// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * prune_tree(): a phylo tree cut down to some of its tips, in O(N).
 *
 * Written for mieco from first principles (ape is GPL: its documentation
 * and outputs were used to check the results, not its code). Every array
 * is R_alloc()ed, so an error() frees it.
 *
 * 1. Each node's kept tips and kept children (those with a kept tip below
 *    them) are counted, children before parents.
 * 2. The new root: with `keep_root` FALSE, the most recent common ancestor
 *    of the kept tips (follow the root down while it has one kept child);
 *    with TRUE, the old root, which then keeps one child when the kept tips
 *    are all on one side of it.
 * 3. The tree is written out in preorder (children in their input order),
 *    as read_tree() and ape number trees: tips 1 .. K in their input order,
 *    the root K + 1, the other internal nodes K + 2, ... as they are met,
 *    edges in the same order. Each kept child is followed down its chain of
 *    nodes with one kept child, adding the branch lengths, and the node at
 *    the end of the chain stands for the whole chain.
 *
 * One kept tip: with `keep_root` TRUE, the old root with one branch down to
 * the tip (the tip's depth); with FALSE, as ape::keep.tip() returns it, the
 * tip's parent with the tip's own branch.
 */

#include "mieco.h"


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

  size_t  Nz    = (size_t) N;
  int    *par   = (int *)    R_alloc(Nz, sizeof(int));
  double *blen  = (double *) R_alloc(Nz, sizeof(double));
  int    *first = (int *)    R_alloc(Nz, sizeof(int));
  int    *last  = (int *)    R_alloc(Nz, sizeof(int));
  int    *next  = (int *)    R_alloc(Nz, sizeof(int));

  for (int v = 0; v < N; v++) {
    par[v] = -1; blen[v] = 0; first[v] = last[v] = next[v] = -1;
  }

  // Nodes are 0-based input numbers; children in edge order.
  for (int e = 0; e < E; e++) {
    int p = edge[e] - 1, c = edge[E + e] - 1;
    par[c]  = p;
    blen[c] = elen ? elen[e] : 0;
    if (last[p] >= 0) next[last[p]] = c; else first[p] = c;
    last[p] = c;
  }

  int root = T;
  while (root < N && par[root] >= 0) root++;
  if (root >= N) error("Internal error in C_prune_tree()."); // # nocov


  //________________________________________________________
  // Preorder, which also checks that every node hangs from
  // the root (tree_check() can't see a detached cycle).
  //________________________________________________________
  int *pre   = (int *) R_alloc(Nz, sizeof(int));
  int *stack = (int *) R_alloc(Nz, sizeof(int));
  int  n_pre = 0, top = 0;
  stack[top++] = root;
  while (top > 0 && n_pre < N) {
    int v = stack[--top];
    pre[n_pre++] = v;
    for (int c = first[v]; c >= 0 && top < N; c = next[c]) stack[top++] = c;
  }
  if (n_pre != N)
    error("`tree` is not a valid phylo object: not every node descends from the root.");


  //________________________________________________________
  // 1. Kept tips and kept children under each node.
  //________________________________________________________
  int *nk  = (int *) R_alloc(Nz, sizeof(int));
  int *nkc = (int *) R_alloc(Nz, sizeof(int));
  int  K   = 0;
  for (int v = 0; v < N; v++) nk[v] = nkc[v] = 0;
  for (int t = 0; t < T; t++)
    if (keep[t] == TRUE) { nk[t] = 1; K++; }
  for (int a = N - 1; a > 0; a--) {
    int v = pre[a];
    if (nk[v] > 0) { nk[par[v]] += nk[v]; nkc[par[v]]++; }
  }
  if (K < 1 || nk[root] != K) error("Internal error in C_prune_tree()."); // # nocov

  // The first kept child of a node.
  #define KEPT_CHILD(v, out) do { int c_ = first[v]; while (nk[c_] == 0) c_ = next[c_]; out = c_; } while (0)


  //________________________________________________________
  // 2. The new root, and the first node below it when the
  //    root has one child: the end of the chain down from
  //    its kept child.
  //________________________________________________________
  int    top_node  = root;
  int    one_child = -1;     // the root's only child, if it has one
  double one_len   = 0;

  if (K == 1 && !keep_root) {
    int t = 0;
    while (keep[t] != TRUE) t++;
    top_node  = par[t];
    one_child = t;
    one_len   = blen[t];
  }
  else {
    if (!keep_root)
      while (top_node >= T && nkc[top_node] == 1) KEPT_CHILD(top_node, top_node);
    if (nkc[top_node] == 1) {
      int c;
      KEPT_CHILD(top_node, c);
      one_len = blen[c];
      while (c >= T && nkc[c] == 1) { KEPT_CHILD(c, c); one_len += blen[c]; }
      one_child = c;
    }
  }


  //________________________________________________________
  // 3. Write out the tree in preorder.
  //________________________________________________________
  // Internal nodes written: the root, and every node below it with two or
  // more kept children (parents come before children in `pre`).
  int *below = (int *) R_alloc(Nz, sizeof(int));
  int  n_int = 1;
  for (int a = 0; a < N; a++) {
    int v = pre[a];
    below[v] = (par[v] >= 0 && (below[par[v]] || par[v] == top_node));
    if (v >= T && below[v] && nkc[v] >= 2) n_int++;
  }

  int n_edges = K + n_int - 1;
  SEXP sexp_res   = PROTECT(allocVector(VECSXP, 5));
  SEXP sexp_oedge = PROTECT(allocMatrix(INTSXP, n_edges, 2));
  SEXP sexp_olen  = PROTECT(elen ? allocVector(REALSXP, n_edges) : R_NilValue);
  SEXP sexp_tips  = PROTECT(allocVector(INTSXP, K));
  SEXP sexp_nodes = PROTECT(allocVector(INTSXP, n_int));
  int    *oe    = INTEGER(sexp_oedge);
  double *ol    = elen ? REAL(sexp_olen) : NULL;
  int    *otips = INTEGER(sexp_tips);
  int    *onode = INTEGER(sexp_nodes);

  // Tips keep their input order.
  int *tip_id = (int *) R_alloc((size_t) T, sizeof(int));
  for (int t = 0, k = 0; t < T; t++) {
    tip_id[t] = 0;
    if (keep[t] == TRUE) { otips[k] = t + 1; tip_id[t] = ++k; }
  }

  // Stack items: a node to write (the end of its chain), its parent's new
  // number and its branch length (the chain's).
  int    *st_v = stack;
  int    *st_p = (int *)    R_alloc(Nz, sizeof(int));
  double *st_l = (double *) R_alloc(Nz, sizeof(double));
  int    *kids = (int *)    R_alloc(Nz, sizeof(int));
  double *klen = (double *) R_alloc(Nz, sizeof(double));

  int next_id = K + 1, n_e = 0;
  onode[0] = top_node + 1;
  int root_id = next_id++;
  top = 0;

  if (one_child >= 0) {
    st_v[top] = one_child; st_p[top] = root_id; st_l[top] = one_len; top++;
  }
  else {
    st_v[top] = top_node; st_p[top] = 0; st_l[top] = 0; top++;
  }

  while (top > 0) {
    top--;
    int    v = st_v[top], p = st_p[top];
    double l = st_l[top];

    int id;
    if (p == 0) {
      id = root_id;
    }
    else {
      if (v < T) {
        id = tip_id[v];
      }
      else {
        if (next_id > K + n_int) error("Internal error in C_prune_tree()."); // # nocov
        id = next_id++;
        onode[id - K - 1] = v + 1;
      }
      if (n_e >= n_edges) error("Internal error in C_prune_tree()."); // # nocov
      oe[n_e]           = p;
      oe[n_edges + n_e] = id;
      if (ol) ol[n_e]   = l;
      n_e++;
    }
    if (v < T) continue;

    // The kept children, each followed down its chain, pushed in reverse
    // so that the first is written first.
    int nkid = 0;
    for (int c = first[v]; c >= 0; c = next[c]) {
      if (nk[c] == 0) continue;
      int    u  = c;
      double ul = blen[c];
      while (u >= T && nkc[u] == 1) { KEPT_CHILD(u, u); ul += blen[u]; }
      kids[nkid] = u; klen[nkid] = ul; nkid++;
    }
    for (int i = nkid - 1; i >= 0; i--) {
      if (top >= N) error("Internal error in C_prune_tree()."); // # nocov
      st_v[top] = kids[i]; st_p[top] = id; st_l[top] = klen[i]; top++;
    }
  }
  #undef KEPT_CHILD

  if (n_e != n_edges || next_id != K + n_int + 1)
    error("Internal error in C_prune_tree()."); // # nocov

  SET_VECTOR_ELT(sexp_res, 0, sexp_oedge);
  SET_VECTOR_ELT(sexp_res, 1, sexp_olen);
  SET_VECTOR_ELT(sexp_res, 2, ScalarInteger(n_int));
  SET_VECTOR_ELT(sexp_res, 3, sexp_tips);
  SET_VECTOR_ELT(sexp_res, 4, sexp_nodes);
  UNPROTECT(5);
  return sexp_res;
}

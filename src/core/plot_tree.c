// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The rectangular layout of a rooted tree, for plot_tree() (R/plot_tree.r).
// Written from first principles (the textbook construction: tips evenly
// spaced in traversal order, each internal node at the midpoint of its
// first and last child, x by summed branch lengths or by height); no other
// package's code was read.
//
// Children are taken in the order of the edge matrix's rows, so that order
// sets the tips' order, as ape's "cladewise" order does. The walk uses an
// explicit stack, so deep trees (a 100,000-tip caterpillar) need no
// recursion.

#include "mieco_core.h"
#include "plot_tree.h"


// edge: E x 2 integer matrix (parent, child), 1-based node numbers 1..N,
// tips 1..ntip; len: E branch lengths, or NULL; root_len: the root edge's
// length (0 for none). Every node but one is a child exactly once (checked
// by the caller: R's tree_check()). Fills `out`, N values each:
//   pre:    the nodes in preorder (1-based),
//   parent: each node's parent (0 for the root),
//   erow:   the row of `edge` leading to each node (0 for the root),
//   y:      tips Ntip..1 in preorder, internal nodes the midpoint of their
//           first and last child,
//   lo, hi: the smallest and largest tip y below each node,
//   depth:  edges from the root,
//   height: 0 for tips, 1 + the largest child's for internal nodes,
//   x:      root_len plus the summed branch lengths from the root (left
//           alone without `len`),
//   first, last: each node's first and last child (0 for tips).
void tree_layout (const int *edge, int E, const double *len, int N, double root_len,
                  const tree_layout_t *out) {

  const int *par = edge;
  const int *chd = par + E;

  // Children in edge order: a counting sort of the rows by parent.
  int *start = (int *) mi_alloc((size_t) N + 2, sizeof(int));
  int *kids  = (int *) mi_alloc((size_t) E + 1, sizeof(int));   // edge rows
  memset(start, 0, ((size_t) N + 2) * sizeof(int));
  for (int e = 0; e < E; e++) start[par[e] + 1]++;
  for (int v = 0; v <= N; v++) start[v + 1] += start[v];
  int *fill = (int *) mi_alloc((size_t) N + 1, sizeof(int));
  memcpy(fill, start, ((size_t) N + 1) * sizeof(int));
  for (int e = 0; e < E; e++) kids[fill[par[e]]++] = e;

  int    *pre = out->pre,   *parent = out->parent;
  int    *erow = out->erow, *depth  = out->depth;
  int    *height = out->height;
  int    *first = out->first, *last = out->last;
  double *y = out->y, *lo = out->lo, *hi = out->hi;
  double *x = len ? out->x : NULL;

  for (int v = 0; v < N; v++) { parent[v] = 0; erow[v] = 0; }
  for (int e = 0; e < E; e++) { parent[chd[e] - 1] = par[e]; erow[chd[e] - 1] = e + 1; }

  int root = 0;
  for (int v = 1; v <= N; v++) if (!erow[v - 1]) { root = v; break; }

  // Preorder: pop a node, append it, push its children in reverse.
  int *stack = (int *) mi_alloc((size_t) N + 1, sizeof(int));
  int  top = 0, n_pre = 0;
  if (root) stack[top++] = root;
  while (top > 0 && n_pre < N) {
    int v = stack[--top];
    pre[n_pre++] = v;
    for (int k = start[v + 1] - 1; k >= start[v]; k--) {
      if (top >= N) break;   // # nocov: only a cycle could fill the stack
      stack[top++] = chd[kids[k]];
    }
  }
  if (n_pre != N || top != 0) {
    mi_error("`tree` is not a valid rooted tree: its edges don't reach every node exactly once from the root.");
  }

  // Top-down: depth and x.
  for (int i = 0; i < N; i++) {
    int v = pre[i];
    if (v == root) {
      depth[v - 1] = 0;
      if (x) x[v - 1] = root_len;
    } else {
      int p = parent[v - 1];
      depth[v - 1] = depth[p - 1] + 1;
      if (x) x[v - 1] = x[p - 1] + len[erow[v - 1] - 1];
    }
  }

  // Tips in preorder: y = Ntip, ..., 1.
  int ntip = 0;
  for (int v = 1; v <= N; v++) if (start[v + 1] == start[v]) ntip++;
  int yt = ntip;
  for (int i = 0; i < N; i++) {
    int v = pre[i];
    if (start[v + 1] == start[v]) y[v - 1] = yt--;
  }

  // Bottom-up: internal y, tip ranges and heights.
  for (int i = N - 1; i >= 0; i--) {
    int v = pre[i];
    int a = start[v], b = start[v + 1];
    if (a == b) {
      lo[v - 1] = hi[v - 1] = y[v - 1];
      height[v - 1] = 0;
      first[v - 1] = last[v - 1] = 0;
      continue;
    }
    int fc = chd[kids[a]], lc = chd[kids[b - 1]];
    first[v - 1] = fc;
    last[v - 1]  = lc;
    y[v - 1] = (y[fc - 1] + y[lc - 1]) / 2;
    double l = INFINITY, h = (-INFINITY);
    int    hh = 0;
    for (int k = a; k < b; k++) {
      int c = chd[kids[k]];
      if (lo[c - 1] < l) l = lo[c - 1];
      if (hi[c - 1] > h) h = hi[c - 1];
      if (height[c - 1] + 1 > hh) hh = height[c - 1] + 1;
    }
    lo[v - 1] = l;
    hi[v - 1] = h;
    height[v - 1] = hh;
  }
}

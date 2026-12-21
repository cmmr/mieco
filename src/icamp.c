// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// iCAMP (Ning et al. 2020): community assembly by phylogenetic bin, for
// icamp(). Written from the paper, iCAMP's documentation and its outputs
// (iCAMP is GPL; none of its source was read); see plans/icamp.md.
//
//
// Phylogenetic bins (C_icamp_bins)
// --------------------------------
// With D the tree's largest patristic distance (its diameter) and ds the
// distance limit, the tree is cut at depth d = (D - ds) / 2 from the root
// (iCAMP's d.cut.method "maxpd"). Each node at depth >= d whose parent is
// above the cut (depth < d) roots a strict bin, its clade; a tip above the
// cut is a strict bin of its own. Then, bottom-up (postorder) over the
// nodes above the cut, each node v sees, from each child, either one open
// group (a strict bin, or open groups united below, of fewer than
// `min_size` taxa) or closed bins (of at least `min_size`):
//
//   - only closed bins: passed up;
//   - only open groups: united, labelled v; closed if the union has
//     `min_size` taxa or more, else passed up open;
//   - both: each open group joins the closed bin (from v's subtree) whose
//     label node is nearest its own label node (the patristic distance
//     between the two nodes, which meet at v: so the label of least depth;
//     ties to the smallest label).
//
// An open group left at the root is a bin, labelled by the root. A bin's
// label is the node it was closed at (a strict bin's clade, or the node of
// the union). This reproduced iCAMP 1.9.1's taxa.binphy.big() on every
// tree tried, its "bin.id.united" labels included.
//
// Nodes are numbered as ape numbers them (tips 1 .. T, then the internal
// nodes); the edge matrix need not be in any order.

#include "mieco.h"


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

  int        E    = nrows(sexp_edge);
  const int *edge = INTEGER(sexp_edge);
  const double *elen = REAL(sexp_len);
  int        T    = asInteger(sexp_ntip);
  double     ds   = asReal(sexp_ds);
  int        lim  = asInteger(sexp_min_size);
  int        N    = E + 1;

  if (T < 1 || T > N || XLENGTH(sexp_len) != E || !R_FINITE(ds) || lim < 1)
    error("Invalid arguments to C_icamp_bins()."); // # nocov

  size_t  Nz    = (size_t) N;
  int    *par   = (int *)    R_alloc(Nz, sizeof(int));
  double *blen  = (double *) R_alloc(Nz, sizeof(double));
  int    *first = (int *)    R_alloc(Nz, sizeof(int));
  int    *last  = (int *)    R_alloc(Nz, sizeof(int));
  int    *next  = (int *)    R_alloc(Nz, sizeof(int));
  for (int v = 0; v < N; v++) { par[v] = -1; blen[v] = 0; first[v] = last[v] = next[v] = -1; }
  for (int e = 0; e < E; e++) {
    int p = edge[e] - 1, c = edge[E + e] - 1;
    if (p < 0 || p >= N || c < 0 || c >= N) error("Invalid arguments to C_icamp_bins()."); // # nocov
    par[c]  = p;
    blen[c] = elen[e];
    if (last[p] >= 0) next[last[p]] = c; else first[p] = c;
    last[p] = c;
  }
  int root = T < N ? T : 0;
  while (root < N && par[root] >= 0) root++;
  if (root >= N) error("Invalid arguments to C_icamp_bins()."); // # nocov

  // Preorder (parents before children).
  int *pre   = (int *) R_alloc(Nz, sizeof(int));
  int *stack = (int *) R_alloc(Nz, sizeof(int));
  int  n_pre = 0, top = 0;
  stack[top++] = root;
  while (top > 0) {
    int v = stack[--top];
    pre[n_pre++] = v;
    for (int c = first[v]; c >= 0; c = next[c]) stack[top++] = c;
  }
  if (n_pre != N) error("Invalid arguments to C_icamp_bins()."); // # nocov

  // Depths; heights (the two longest paths down, through different
  // children; lengths are not negative); the diameter.
  double *dep = (double *) R_alloc(Nz, sizeof(double));
  double *hgt = (double *) R_alloc(Nz, sizeof(double));
  double *h2  = (double *) R_alloc(Nz, sizeof(double));  // second longest, through another child
  dep[root] = 0;
  for (int a = 1; a < N; a++) { int v = pre[a]; dep[v] = dep[par[v]] + blen[v]; }
  for (int v = 0; v < N; v++) hgt[v] = h2[v] = 0;
  double diam = 0;
  for (int a = N - 1; a >= 0; a--) {
    int v = pre[a];
    if (first[v] >= 0 && hgt[v] + h2[v] > diam) diam = hgt[v] + h2[v];
    if (a == 0) break;
    int p = par[v];
    double h = hgt[v] + blen[v];
    if (h > hgt[p])      { h2[p] = hgt[p]; hgt[p] = h; }
    else if (h > h2[p])  { h2[p] = h; }
  }
  double cut = (diam - ds) / 2;

  // Strict bins: each node's strict root (-1 above the cut).
  int *sroot = (int *) R_alloc(Nz, sizeof(int));
  for (int a = 0; a < N; a++) {
    int v = pre[a];
    if (v == root) sroot[v] = dep[v] >= cut ? v : -1;
    else           sroot[v] = sroot[par[v]] >= 0 ? sroot[par[v]] : (dep[v] >= cut ? v : -1);
  }

  // Sizes of the strict bins (at their roots), and tips above the cut.
  int *ssize = (int *) R_alloc(Nz, sizeof(int));
  for (int v = 0; v < N; v++) ssize[v] = 0;
  for (int t = 0; t < T; t++) {
    if (first[t] >= 0) error("Invalid arguments to C_icamp_bins()."); // # nocov
    ssize[sroot[t] >= 0 ? sroot[t] : t]++;
  }

  // The merge. Per node (as a child of its parent), its result:
  //   kind 1, open: onode (label), osize, and a list of strict bins
  //           (heads by ohead/otail, linked by link[]);
  //   kind 2, closed: best (the closed label of least depth, ties to the
  //           smallest label).
  // fin[s]: the label each strict bin s (by its root) ends in; open lists
  // are resolved when they close or join.
  int *kind  = (int *) R_alloc(Nz, sizeof(int));
  int *onode = (int *) R_alloc(Nz, sizeof(int));
  int *osize = (int *) R_alloc(Nz, sizeof(int));
  int *ohead = (int *) R_alloc(Nz, sizeof(int));
  int *otail = (int *) R_alloc(Nz, sizeof(int));
  int *link  = (int *) R_alloc(Nz, sizeof(int));
  int *best  = (int *) R_alloc(Nz, sizeof(int));
  int *fin   = (int *) R_alloc(Nz, sizeof(int));
  for (int v = 0; v < N; v++) { kind[v] = 0; link[v] = -1; fin[v] = -1; best[v] = -1; }

  #define CLOSER(a, b) ((b) < 0 || dep[a] < dep[b] || (dep[a] == dep[b] && (a) < (b)))
  #define SET_ALL(h, lab) do { for (int s_ = (h); s_ >= 0; s_ = link[s_]) fin[s_] = (lab); } while (0)

  for (int a = N - 1; a >= 0; a--) {
    int v = pre[a];
    int is_leaf = (sroot[v] == v) || (first[v] < 0 && sroot[v] < 0);
    if (sroot[v] >= 0 && !is_leaf) continue;   // inside a strict bin
    if (is_leaf) {
      if (ssize[v] >= lim) { kind[v] = 2; best[v] = v; fin[v] = v; }
      else { kind[v] = 1; onode[v] = v; osize[v] = ssize[v]; ohead[v] = otail[v] = v; }
      continue;
    }
    // Above the cut: gather the children's results.
    int cbest = -1, n_open = 0, usize = 0, uhead = -1, utail = -1;
    for (int c = first[v]; c >= 0; c = next[c]) {
      if (kind[c] == 2) { if (CLOSER(best[c], cbest)) cbest = best[c]; }
      else if (kind[c] == 1) {
        n_open++;
        usize += osize[c];
        if (uhead < 0) uhead = ohead[c]; else link[utail] = ohead[c];
        utail = otail[c];
      }
    }
    if (n_open == 0) { kind[v] = 2; best[v] = cbest; continue; }
    if (cbest < 0) {
      if (usize >= lim) { SET_ALL(uhead, v); kind[v] = 2; best[v] = v; }
      else { kind[v] = 1; onode[v] = v; osize[v] = usize; ohead[v] = uhead; otail[v] = utail; }
      continue;
    }
    // Each open group joins the nearest closed bin: the open groups'
    // label nodes all meet the closed labels at v, so the nearest is the
    // closed label of least depth, for every one of them.
    SET_ALL(uhead, cbest);
    kind[v] = 2; best[v] = cbest;
  }
  if (kind[root] == 1) SET_ALL(ohead[root], root);

  const char *names[] = { "label", "strict", "diameter", "cut", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, names));
  SEXP s_lab  = PROTECT(allocVector(INTSXP, T));
  SEXP s_str  = PROTECT(allocVector(INTSXP, T));
  for (int t = 0; t < T; t++) {
    int s = sroot[t] >= 0 ? sroot[t] : t;
    INTEGER(s_str)[t] = s + 1;
    INTEGER(s_lab)[t] = fin[s] + 1;
  }
  SET_VECTOR_ELT(result, 0, s_lab);
  SET_VECTOR_ELT(result, 1, s_str);
  SET_VECTOR_ELT(result, 2, ScalarReal(diam));
  SET_VECTOR_ELT(result, 3, ScalarReal(cut));
  UNPROTECT(3);
  return result;
}

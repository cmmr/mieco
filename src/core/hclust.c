// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Hierarchical clustering with the merges, heights and leaf order of R's
// stats::hclust(), to the last bit, where no two clusters are as far apart as
// two others; and by a rule of its own where some are (below).
//
// A modified C port of fastcluster 1.3.0: generic_linkage(), with its list
// of active nodes and update formulas (src/fastcluster.cpp), and
// generate_R_dendrogram() and order_nodes() (src/fastcluster_R.cpp). Those
// files are covered by this license (2-clause BSD):
//
//   Copyright:
//     * Until package version 1.1.23: © 2011 Daniel Müllner
//       <https://danifold.net>
//     * All changes from version 1.1.24 on: © Google Inc.
//       <https://www.google.com>
//   All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are
//   met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//     * Redistributions in binary form must reproduce the above copyright
//       notice, this list of conditions and the following disclaimer in the
//       documentation and/or other materials provided with the
//       distribution.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
//   "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
//   LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
//   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
//   HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
//   SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
//   LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
//   DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
//   THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
//   (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
//   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// fastcluster leaves open which of several equal distances is merged first,
// and its last digits are not hclust()'s. What was changed (the changes are the
// mieco authors', under the MIT license above):
//
//   - the rows' nearest neighbours are kept exact, as in Anderberg's (1973)
//     algorithm, instead of lazily with a heap: a row looks for its
//     neighbour again when that one was merged;
//   - the new cluster takes the place of the lower of the two rows, so that a
//     row is the first point of its cluster;
//   - the formulas' order of operations, which was found from the second height
//     that hclust() returns for 3 points (R 3.6.3, 4.3.3 and 4.5.2);
//   - ties, which hclust() leaves to the last bit of the distances. Here a merge
//     whose distance is within HC_TIED of the largest distance of the shortest
//     one ties with it. Of merges that tie, the one with the lowest first
//     point goes first (the cluster of two that begins earlier), and of those the
//     one whose other cluster begins earliest. Merges one after another whose
//     heights tie with the first of them have its height, so that a cut at a
//     height keeps all of them or none.
//
// R's source is GPL and was not read.
// (fastcluster_R.cpp also has distance functions that are R's own code:
// nothing was taken from those.) plans/core_hclust.md has the details.

#include "hclust.h"

// Rounding was seen to part distances that are the same by up to 3e-14 of the largest, and the
// heights of trees of them by 1e-13 (data-raw/perturb/ties_linkage.r; plans/core_hclust.md, "Ties").
#define HC_TIED 1e-12

int hclust_method (const char *name) {
  static const char *const NAMES[] = {
    "single", "complete", "average", "mcquitty", "ward.D", "centroid", "median", "ward.D2" };
  for (int k = 0; k < (int) (sizeof(NAMES) / sizeof(NAMES[0])); k++)
    if (strcmp(name, NAMES[k]) == 0) return k;
  return -1;
}


const char *hclust_problem (int status) {
  switch (status) {
    case HCLUST_NOT_FINITE: return "The distances to cluster have missing or infinite values.";
    case HCLUST_TOO_LARGE:  return "The distances are too large to cluster; rescale them.";
    case HCLUST_NOT_SORTED: return "The tree has a merge lower than the one before it, so it can't be cut at a height.";
    default:                return "A tree is cut into 1 to as many groups as it has points, or at a height.";
  }
}


//------------------------------------------------------
// The distance of cluster k to the new one, of clusters
// 1 and 2 that were c apart: k was d1 and d2 from them.
// n1, n2, nk: the clusters' sizes.
//------------------------------------------------------
static inline double hc_update (int method, double d1, double d2, double c, double n1, double n2, double nk) {
  switch (method) {
    case HCLUST_SINGLE:   return d2 < d1 ? d2 : d1;
    case HCLUST_COMPLETE: return d2 > d1 ? d2 : d1;
    case HCLUST_AVERAGE:  return (n1 * d1 + n2 * d2) / (n1 + n2);
    case HCLUST_MCQUITTY: return (d1 + d2) * 0.5;
    case HCLUST_CENTROID: return (n1 * d1 + n2 * d2 - n1 * n2 * c / (n1 + n2)) / (n1 + n2);
    case HCLUST_MEDIAN:   return ((d1 + d2) - c * 0.5) * 0.5;
    default:              return ((nk + n1) * d1 + (nk + n2) * d2 - nk * c) / (n1 + n2 + nk);
  }
}


//------------------------------------------------------
// order_nodes(): the leaves from left to right.
//
// order: out, n: the points, from 1.
// size:  the leaves under each merge.
// stack: 2 * (n / 2) ints.
//------------------------------------------------------
void hclust_order (int n, const int *merge, const int *size, int *order, int *stack) {
  
  int top = 1;
  stack[0] = 0;       // The first place of a merge's leaves
  stack[1] = n - 2;   // ... and the merge.
  
  while (top > 0) {
    top--;
    int pos = stack[2 * top], node = stack[2 * top + 1];
    for (int side = 0; side < 2; side++) {
      int child = merge[side * (n - 1) + node];
      if (child < 0) order[pos++] = -child;
      else {
        stack[2 * top]     = pos;
        stack[2 * top + 1] = child - 1;
        top++;
        pos += size[child - 1];
      }
    }
  }
}


// Pair (i, j), i < j, of the condensed distances: D[ROW_(i) + j].
#define ROW_(i)  (((ptrdiff_t) 2 * n - 3 - (i)) * (i) / 2 - 1)
#define D_(i, j) D[ROW_(i) + (j)]


//======================================================
// The tree of n >= 2 points.
//
// d:       their distances, n (n - 1) / 2, in a `dist`'s
//          order: (1, 2), (1, 3), ..., (2, 3), ...
// members: how many observations each point stands for, or
//          NULL for one each.
// merge:   out, (n - 1) x 2 by column: at each step, the
//          two that were merged, -i for point i (from 1) or
//          k for the cluster of step k.
// height:  out, n - 1: how far apart they were.
// order:   out, n: the points (from 1), as a plot of the
//          tree has them.
//
// Returns HCLUST_OK, or why there is no tree. Its own copy
// of the distances is freed before it returns. The time is
// of order n^2 as a rule, and n^3 at worst.
//======================================================
int hclust_tree (
    const double *d, int n, int method, const double *members,
    int *merge, double *height, int *order ) {
  
  size_t n_dist = (size_t) n * ((size_t) n - 1) / 2;
  for (size_t k = 0; k < n_dist; k++)
    if (!mi_isfinite(d[k])) return HCLUST_NOT_FINITE;
  
  void   *mark    = mi_mark();
  double *D       = (double *) mi_alloc(n_dist, sizeof(double));
  double *weight  = (double *) mi_alloc((size_t) n, sizeof(double));
  double *mindist = (double *) mi_alloc((size_t) n, sizeof(double));  // Each row's nearest later one:
  int    *nghbr   = (int *)    mi_alloc((size_t) n, sizeof(int));     // how far, and which (-1: none).
  int    *succ    = (int *)    mi_alloc((size_t) n + 1, sizeof(int)); // The rows still there, as a list
  int    *pred    = (int *)    mi_alloc((size_t) n + 1, sizeof(int)); // from 0, which is never dropped.
  int    *node    = (int *)    mi_alloc((size_t) n, sizeof(int));     // Which cluster a row is, as in `merge`.
  int    *size    = (int *)    mi_alloc((size_t) n, sizeof(int));     // The points of each step's cluster.
  int    *stack   = (int *)    mi_alloc((size_t) n, sizeof(int));
  
  double tied = 0, run = 0;   // What ties; and the height that the running merges have.
  if (method == HCLUST_WARD_D2) for (size_t k = 0; k < n_dist; k++) D[k] = d[k] * d[k];
  else                          memcpy(D, d, n_dist * sizeof(double));
  
  for (int i = 0; i < n; i++) {
    weight[i] = members ? members[i] : 1;
    node[i]   = -(i + 1);
    succ[i]   = i + 1;
    pred[i]   = i - 1;
  }
  
  for (size_t k = 0; k < n_dist; k++) if (fabs(D[k]) > tied) tied = fabs(D[k]);
  tied *= HC_TIED;
  
  // The nearest later row of row i.
  #define HC_NEAREST(i) do {                                      \
    double    min_ = INFINITY;                                    \
    int       at_  = -1;                                          \
    ptrdiff_t row_ = ROW_(i);                                     \
    for (int j_ = succ[i]; j_ < n; j_ = succ[j_])                 \
      if (D[row_ + j_] < min_) { min_ = D[row_ + j_]; at_ = j_; } \
    mindist[i] = min_;                                            \
    nghbr[i]   = at_;                                             \
  } while (0)
  
  for (int i = 0; i < n; i++) HC_NEAREST(i);
  
  int status = HCLUST_OK;
  
  for (int step = 0; step < n - 1; step++) {
    
    if (step % 256 == 255) mi_check_interrupt();
    
    // The closest two, the first of those that tie: i1 < i2.
    int    i1 = 0, i2;
    double c  = INFINITY;
    for (int i = 0; i < n; i = succ[i]) if (mindist[i] < c) c = mindist[i];
    if (!(c < INFINITY)) { status = HCLUST_TOO_LARGE; break; }
    while (!(mindist[i1] <= c + tied)) i1 = succ[i1];
    for (i2 = succ[i1]; !(D_(i1, i2) <= c + tied); i2 = succ[i2]) {}
    c = D_(i1, i2);
    if (step == 0 || !(fabs(c - run) <= tied)) run = c;
    
    // A point goes left of a cluster, and the earlier of two clusters left
    // of the later. (Of two points, i1 is the earlier.)
    int a = node[i1], b = node[i2];
    int swap = a > 0 && a > b;
    merge[step]         = swap ? b : a;
    merge[step + n - 1] = swap ? a : b;
    height[step]        = method == HCLUST_WARD_D2 ? sqrt(run) : run;
    size[step]          = (a < 0 ? 1 : size[a - 1]) + (b < 0 ? 1 : size[b - 1]);
    
    // i2 goes; i1 is the new cluster.
    double n1 = weight[i1], n2 = weight[i2];
    weight[i1]     = n1 + n2;
    node[i1]       = step + 1;
    succ[pred[i2]] = succ[i2];
    pred[succ[i2]] = pred[i2];
    
    // The rows before i1, ...
    int k = 0;
    for (; k < i1; k = succ[k]) {
      double *x = &D_(k, i1);
      *x = hc_update(method, *x, D_(k, i2), c, n1, n2, weight[k]);
      if (nghbr[k] == i1 || nghbr[k] == i2) HC_NEAREST(k);
      else if (*x < mindist[k]) { mindist[k] = *x; nghbr[k] = i1; }
    }
    // ... between the two, ...
    double min = INFINITY;
    int    at  = -1;
    for (k = succ[i1]; k < i2; k = succ[k]) {
      double *x = &D_(i1, k);
      *x = hc_update(method, *x, D_(k, i2), c, n1, n2, weight[k]);
      if (*x < min) { min = *x; at = k; }
      if (nghbr[k] == i2) HC_NEAREST(k);
    }
    // ... and after i2.
    for (; k < n; k = succ[k]) {
      double *x = &D_(i1, k);
      *x = hc_update(method, *x, D_(i2, k), c, n1, n2, weight[k]);
      if (*x < min) { min = *x; at = k; }
    }
    mindist[i1] = min;
    nghbr[i1]   = at;
  }
  
  if (status == HCLUST_OK) hclust_order(n, merge, size, order, stack);
  mi_release(mark);
  return status;
}

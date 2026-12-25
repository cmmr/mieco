// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What is done with a tree of hclust_tree(): cut into groups, the distances
// that it stands for, and its leaves in another order.
//
// Written from the help pages of R's stats::cutree(), cophenetic() and
// reorder.dendrogram(), and, for what those leave open (how groups are
// numbered, a merge at the very height of the cut, equal weights), from what
// the functions return (R 3.6.3, 4.3.3 and 4.5.2). R's source is GPL and was
// not read.
//
// One difference: cut at an infinite height, a tree is one group here, and
// each point its own in cutree().

#include "hclust.h"


//======================================================
// The groups of a tree of n points, cut into k of them,
// or where k is 0 at height h: a merge at h is kept.
//
// group: out, n: each point's group, from 1, numbered as
//        they come among the points.
//
// Returns HCLUST_OK; HCLUST_NO_CUT for a k that is not
// from 1 to n, or an h that is NaN; HCLUST_NOT_SORTED
// for a cut at a height where a merge is lower than the
// one before it (as those of centroid and median can be).
//======================================================
int hclust_cut (const int *merge, const double *height, int n, int k, double h, int *group) {
  
  if (k < 0 || k > n || (k == 0 && mi_isnan(h))) return HCLUST_NO_CUT;
  
  int kept = n - k;   // The first merges, which stay.
  if (k == 0) {
    for (int s = 1; s < n - 1; s++) if (height[s] < height[s - 1]) return HCLUST_NOT_SORTED;
    for (kept = 0; kept < n - 1 && height[kept] <= h; kept++) {}
  }
  
  void *mark   = mi_mark();
  int  *top    = (int *) mi_alloc((size_t) n, sizeof(int));  // The last merge kept above each merge,
  int  *number = (int *) mi_alloc((size_t) n, sizeof(int));  // and its group's number (0: none yet).
  for (int s = 0; s < n; s++) { top[s] = s; number[s] = 0; }
  
  // From the top: `group` holds a point's last merge until it has a number.
  for (int i = 0; i < n; i++) group[i] = -1;
  for (int s = kept - 1; s >= 0; s--)
    for (int side = 0; side < 2; side++) {
      int child = merge[side * (n - 1) + s];
      if (child < 0) group[-child - 1] = top[s];
      else           top[child - 1]    = top[s];
    }
  
  int n_groups = 0;
  for (int i = 0; i < n; i++) {
    if (group[i] < 0) group[i] = ++n_groups;
    else {
      int *x = &number[group[i]];
      if (*x == 0) *x = ++n_groups;
      group[i] = *x;
    }
  }
  mi_release(mark);
  return HCLUST_OK;
}


//------------------------------------------------------
// The leaves under each merge.
//------------------------------------------------------
static void count_leaves (const int *merge, int n, int *size) {
  for (int s = 0; s < n - 1; s++) {
    int a = merge[s], b = merge[s + n - 1];
    size[s] = (a < 0 ? 1 : size[a - 1]) + (b < 0 ? 1 : size[b - 1]);
  }
}


//======================================================
// The cophenetic distances of a tree of n points: the
// height at which two are first in one cluster.
//
// d: out, n (n - 1) / 2, in a `dist`'s order.
//======================================================
void hclust_cophenetic (const int *merge, const double *height, int n, double *d) {
  
  void *mark  = mi_mark();
  int  *size  = (int *) mi_alloc((size_t) n, sizeof(int));
  int  *first = (int *) mi_alloc((size_t) n, sizeof(int));   // Each merge's first place in
  int  *order = (int *) mi_alloc((size_t) n, sizeof(int));   // ... the order of the leaves.
  int  *stack = (int *) mi_alloc((size_t) n, sizeof(int));
  count_leaves(merge, n, size);
  hclust_order(n, merge, size, order, stack);
  
  // The leaves of a merge are side by side: those of its left branch, then
  // those of its right one.
  first[n - 2] = 0;
  for (int s = n - 2; s >= 0; s--) {
    int a = merge[s], b = merge[s + n - 1];
    int mid = first[s] + (a < 0 ? 1 : size[a - 1]), end = first[s] + size[s];
    if (a > 0) first[a - 1] = first[s];
    if (b > 0) first[b - 1] = mid;
    for (int p = first[s]; p < mid; p++)
      for (int q = mid; q < end; q++) {
        size_t lo = (size_t) (order[p] < order[q] ? order[p] : order[q]) - 1;
        size_t hi = (size_t) (order[p] < order[q] ? order[q] : order[p]) - 1;
        d[lo * (2 * (size_t) n - lo - 1) / 2 + hi - lo - 1] = height[s];
      }
  }
  mi_release(mark);
}


//======================================================
// The leaves of a tree of n points, turned at each merge
// so that the branch of the lower weight is on the left;
// of equal weights, as they were. (A NaN is the highest.)
//
// weight: each point's. A branch's is the sum of its two
//         branches', or with `mean` half of that: not the
//         mean of its points.
// order:  out, n: the points, from 1.
//======================================================
void hclust_reorder (const int *merge, int n, const double *weight, int mean, int *order) {
  
  void   *mark   = mi_mark();
  int    *turned = (int *)    mi_alloc(2 * (size_t) n, sizeof(int));
  int    *size   = (int *)    mi_alloc((size_t) n, sizeof(int));
  int    *stack  = (int *)    mi_alloc((size_t) n, sizeof(int));
  double *branch = (double *) mi_alloc((size_t) n, sizeof(double));
  
  for (int s = 0; s < n - 1; s++) {
    int    a = merge[s], b = merge[s + n - 1];
    double x = a < 0 ? weight[-a - 1] : branch[a - 1];
    double y = b < 0 ? weight[-b - 1] : branch[b - 1];
    int turn = y < x || (mi_isnan(x) && !mi_isnan(y));
    turned[s]         = turn ? b : a;
    turned[s + n - 1] = turn ? a : b;
    branch[s]         = mean ? (x + y) / 2 : x + y;
  }
  count_leaves(turned, n, size);
  hclust_order(n, turned, size, order, stack);
  mi_release(mark);
}

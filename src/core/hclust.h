// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/hclust.c gives its callers: hierarchical clustering, with the
// results of R's stats::hclust() but for ties, which have a rule of their own. And core/hclust_cut.c: what R's cutree(),
// cophenetic() and reorder.dendrogram() do with such a tree.

#ifndef MIECO_HCLUST_H
#define MIECO_HCLUST_H

#include "mieco_core.h"

enum {
  HCLUST_SINGLE, HCLUST_COMPLETE, HCLUST_AVERAGE, HCLUST_MCQUITTY,
  HCLUST_WARD_D, HCLUST_CENTROID, HCLUST_MEDIAN,  HCLUST_WARD_D2
};

// The method that hclust() names so ("ward.D2"), or -1.
int hclust_method(const char *name);

// What hclust_tree() and hclust_cut() return.
#define HCLUST_OK         0
#define HCLUST_NOT_FINITE 1   // A distance is NaN (or missing) or infinite.
#define HCLUST_TOO_LARGE  2   // The clusters' distances overflowed.
#define HCLUST_NOT_SORTED 3   // To cut at a height: a merge is lower than the one before.
#define HCLUST_NO_CUT     4   // No such number of groups, or height.

// ... in words, for an error.
const char *hclust_problem(int status);

int hclust_tree(const double *d, int n, int method, const double *members,
                int *merge, double *height, int *order);

// The leaves of `merge` from left to right.
void hclust_order(int n, const int *merge, const int *size, int *order, int *stack);

// Of a tree of n >= 2 points, `merge` and `height` as hclust_tree() has them:
// its groups (k of them, or for k = 0 those at height h), the distances it
// stands for, and its leaves ordered by weight.
int  hclust_cut(const int *merge, const double *height, int n, int k, double h, int *group);
void hclust_cophenetic(const int *merge, const double *height, int n, double *d);
void hclust_reorder(const int *merge, int n, const double *weight, int mean, int *order);

#endif

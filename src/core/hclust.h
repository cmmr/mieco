// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/hclust.c gives its callers: hierarchical clustering, with the
// results of R's stats::hclust().

#ifndef MIECO_HCLUST_H
#define MIECO_HCLUST_H

#include "mieco_core.h"

enum {
  HCLUST_SINGLE, HCLUST_COMPLETE, HCLUST_AVERAGE, HCLUST_MCQUITTY,
  HCLUST_WARD_D, HCLUST_CENTROID, HCLUST_MEDIAN,  HCLUST_WARD_D2
};

// The method that hclust() names so ("ward.D2"), or -1.
int hclust_method(const char *name);

// What hclust_tree() returns.
#define HCLUST_OK         0
#define HCLUST_NOT_FINITE 1   // A distance is NaN (or missing) or infinite.
#define HCLUST_TOO_LARGE  2   // The clusters' distances overflowed.

// ... in words, for an error.
const char *hclust_problem(int status);

int hclust_tree(const double *d, int n, int method, const double *members,
                int *merge, double *height, int *order);

#endif

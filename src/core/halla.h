// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What halla.c's kernel gives its bindings.

#ifndef MIECO_HALLA_H
#define MIECO_HALLA_H

#include "mieco_core.h"

#define HL_SINGLE   0
#define HL_COMPLETE 1
#define HL_AVERAGE  2
#define HL_WEIGHTED 6

// A tree, by node id (SciPy's: the leaves, then the merges).
typedef struct {
  const int *left, *right;   // Each node's children (-1 for leaves).
  const int *lo, *hi;        // Its leaves, as pre-order positions [lo, hi).
  int        root;
} halla_tree_t;

int  halla_n_points(int64_t len);
void halla_linkage(int method, int ntree, const int *n_points, const double *const *dists,
                   double **Z, int n_threads);
void halla_pairwise(int n, int q, const double *Y, int method, int min_n, int n_threads, double *r);
int  halla_blocks(int p, int q, const int *R, const halla_tree_t *x, const halla_tree_t *y,
                  double fnr, double gini, int **blocks);

#endif

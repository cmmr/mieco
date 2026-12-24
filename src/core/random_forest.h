// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What random_forest.c's kernel gives its bindings.

#ifndef MIECO_RANDOM_FOREST_H
#define MIECO_RANDOM_FOREST_H

#include "mieco_core.h"

#define RF_LEAF (-1)   // left[] of a leaf.

// The table, n samples x p features: dense (n x p, column-major), or NULL
// and by column (CSC): feature f's values are val[col_ptr[f]] ..
// val[col_ptr[f + 1] - 1], of the 0-based rows row[...].
typedef struct {
  int           n, p;
  const double *dense;
  const int    *row, *col_ptr;
  const double *val;
} rf_table_t;

typedef struct {
  int           k;                  // Classes; 0 for regression.
  int           n_trees, max_features, min_samples_leaf, min_samples_split;
  int           max_depth;          // Or MI_NA_INT: none.
  int           criterion;          // 0 gini, 1 entropy, 2 mse.
  int           balanced_subsample;
  const double *max_samples;        // NULL, or (type, value): type 1 a count,
                                    //   2 a fraction.
  const double *class_w;            // NULL, or per training row: class weight
                                    //   (drives a weighted bootstrap).
  int           seed;
  uint64_t      stream_base;        // PCG stream of tree 0.
  const int    *numpy_seeds;        // NULL, or per tree (parity mode).
} rf_params_t;

// A grown tree, in malloc()'d memory (rf_trees_free()).
typedef struct {
  int     n_nodes, cap, k;
  int    *left, *right, *feature, *n_samples;
  double *threshold, *impurity, *wn, *value;
} rf_tree_t;

// A forest, its trees one after the other: tree t's nodes are off[t] ..
// off[t + 1] - 1, and left and right are relative to off[t].
typedef struct {
  int n_trees, k;
  const int *off, *left, *right, *feature;
  const double *threshold, *value;
  const int *inbag; int n_inbag;   // n_inbag x n_trees, or NULL.
} rf_forest_t;

rf_tree_t *rf_grow(const rf_table_t *tab, const int *rows, int n_rows, const double *y,
                   const rf_params_t *par, int n_threads, int *inbag);
int  rf_trees_nodes(const rf_tree_t *trees, int n_trees);
void rf_trees_copy(const rf_tree_t *trees, int n_trees, int k, int *off, int *lft, int *rgt, int *fea,
                   double *thr, double *val, double *imp, int *nns, double *wnn);
void rf_trees_free(rf_tree_t *trees, int n_trees);

void rf_predict(const rf_forest_t *F, const rf_table_t *tab, const int *rows, int n_rows,
                int oob, int n_threads, double *value, int *n_used);
void rf_importance(const rf_forest_t *F, const double *imp, const double *wn, int p, double *out);
void rf_permutation(const rf_forest_t *F, const rf_table_t *tab, const int *rows, int n_rows,
                    const double *y, int cls, int seed, int n_threads, double *m, double *s);

void   rf_shuffle(int *v, int n, uint64_t seed, uint64_t stream);
void   rf_rng_test(int kind, uint32_t seed, double n, int count, double *out);
double rf_sum(const double *a, int n);

#endif

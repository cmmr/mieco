// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/diablo.c gives its bindings (R's: src/r_diablo.c).

#ifndef MIECO_DIABLO_H
#define MIECO_DIABLO_H

#include "mieco_core.h"

// The X blocks, each a table of pca.c's (pca_table_set()).
typedef struct {
  int          Q;
  pca_table_t *tbl;     // Q
  int         *p;       // Q: each block's features
  double      *total;   // Q: what pca_table_set() returned
} diablo_blocks_t;

// A fit: mi_alloc()'s memory.
typedef struct {
  int      k;           // Components fitted.
  double **scores;      // Q: n x k
  double **weights;     // Q: p x k
  double **loadings;    // Q: p x k
  double **eig;         // Q: k
  double  *y_weights;   // g x k
  double  *y_scores;    // n x k
  int     *n_iters;     // k
  int     *converged;   // k
} diablo_fit_t;

void diablo_fit(
    const diablo_blocks_t *b, const double *y_in, int g, const int *keep,
    int max_k, const double *design, int max_iters, double tol, int n_threads,
    diablo_fit_t *fit );

// Where diablo_cv_fold()'s results go: the caller's memory. NA for what
// could not be fitted.
typedef struct {
  double **t_prev;      // Q: n x (h - 1): training scores of components 1..h-1
  double  *u_prev;      // n x (h - 1): Y's
  double **t;           // Q: n x m: component h's per combination
  double  *u;           // n x m: Y's
  double **test;        // Q: n_test x h x m: the test scores
  int     *fitted;      // m
} diablo_cv_t;

int diablo_cv_fold(
    const diablo_blocks_t *b, ecomatrix_t **te, const double *y_in, int g,
    const int *keep_prev, int h1, const int *combos, int m,
    const double *design, int max_iters, double tol, int n_threads,
    diablo_cv_t *res );

#endif

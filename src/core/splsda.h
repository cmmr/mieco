// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/splsda.c gives its bindings (R's: src/r_splsda.c), and
// core/diablo.c.

#ifndef MIECO_SPLSDA_H
#define MIECO_SPLSDA_H

#include "mieco_core.h"

// A sparse PLS fit, each component flipped so that its largest score is
// positive: mi_alloc()'s memory.
typedef struct {
  int     k;           // Components fitted.
  double *scores;      // n x k
  double *weights;     // p x k
  double *loadings;    // p x k
  double *y_loadings;  // g x k
  double *eig;         // k: as pls_fit_t's (plsda.h)
  int    *n_iters;     // k
  int    *converged;   // k
} spls_fit_t;

void splsda_fit(
    const pca_table_t *tbl, const double *y_in, int g, const int *keep,
    int max_k, int max_iters, double tol, int n_threads, spls_fit_t *fit );

void spls_new_table(ecomatrix_t *em, int norm, double pseudocount, int n_threads);

// Where splsda_cv_fold()'s results go: the caller's memory. When fewer than
// h - 1 components could be fitted, or component h for a candidate, its
// scores are NA.
typedef struct {
  double *t_prev;      // n x (h - 1): training scores of components 1..h-1
  double *q_prev;      // g x (h - 1): their Y loadings
  double *t;           // n x m: component h's training scores per candidate
  double *q;           // g x m: and its Y loadings
  double *test;        // n_test x h x m: the test scores per candidate
  int    *fitted;      // m
} spls_cv_t;

int splsda_cv_fold(
    const pca_table_t *tbl, const ecomatrix_t *te, const double *y_in, int g,
    const int *keep_prev, int h1, const int *cand, int m, int max_iters,
    double tol, int n_threads, spls_cv_t *res );

#endif

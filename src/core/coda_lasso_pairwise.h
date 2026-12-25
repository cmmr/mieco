// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/coda_lasso_pairwise.c gives its bindings (R's: src/r_coda_lasso_pairwise.c).

#ifndef MIECO_CODA_LASSO_PAIRWISE_H
#define MIECO_CODA_LASSO_PAIRWISE_H

#include "mieco_core.h"

typedef struct {
  int           n, p, K, L;      // samples, features, folds, lambdas
  const double *x;               // n x p log abundances
  const double *y, *offset;      // n
  const int    *foldid;          // n, 1..K
  int           family;          // 0 gaussian, 1 binomial
  double        alpha;
  const double *lambdas;         // L
  int           standardize;
  double        tol;
  int           maxit, early_stop;
} coda_pairwise_in_t;

// Where the results go: the caller's memory, but for the pairs, which are
// mi_alloc()'s.
typedef struct {
  double *beta;                  // p x L
  double *intercept, *dev_ratio; // L
  double *cv_link;               // n x L
  int    *n_done;                // K + 1: lambdas fitted; the full fit last
  int    *maxit;                 // K + 1: maxit reached
  size_t  n_pairs;               // the full fit's pairs, by lambda:
  int    *pair_l, *pair_j, *pair_k;  // lambda, features (1-based)
  double *pair_t;                    // coefficient
} coda_pairwise_t;

void coda_lasso_pairwise (const coda_pairwise_in_t *in, int n_threads, coda_pairwise_t *out);

#endif

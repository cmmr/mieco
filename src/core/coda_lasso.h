// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/coda_lasso.c gives its bindings (R's: src/r_coda_lasso.c).

#ifndef MIECO_CODA_LASSO_H
#define MIECO_CODA_LASSO_H

#include "mieco_core.h"

typedef struct {
  int           n, P, K, L;      // samples, columns of x, folds, lambdas
  const double *x;               // n x P (log abundances, then covariates)
  const double *y;               // n: values (gaussian), or 0 / 1 (binomial)
  const int    *foldid;          // n, 1..K (ignored when K = 0)
  int           family;          // 0 gaussian, 1 binomial
  double        alpha;
  const double *lambdas;         // L, decreasing
  const double *u, *v;           // P: zero-sum weights and penalty factors
  int           standardize;
  double        precision;
  int           max_steps;       // zeroSum's outer steps for each lambda;
                                 // without the constraint, the sweeps of each
                                 // training set along the whole path
                                 // (glmnet's maxit)
  int           polish, zero_sum;
} coda_lasso_in_t;

// Where the results go: the caller's memory, but for n_fit.
typedef struct {
  double *beta;                  // P x L
  double *intercept;             // L
  double *cv_error, *cv_sd;      // L
  double *train_error;           // L
  double *fold_error;            // (K + 1) x L
  double *cv_link;               // n x L
  int    *maxit;                 // K + 1: 1 where max_steps ran out
  int     n_fit;                 // lambdas every fit reached
} coda_lasso_t;

void coda_lasso (const coda_lasso_in_t *in, int n_threads, coda_lasso_t *out);

#endif

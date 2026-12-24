// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/plsda.c gives its binding.

#ifndef MIECO_PLSDA_H
#define MIECO_PLSDA_H

#include "mieco_core.h"

// A PLS fit, each component flipped so that its largest score is positive.
typedef struct {
  int     k;           // Components fitted.
  double *scores;      // n x k
  double *weights;     // p x k
  double *loadings;    // p x k
  double *y_loadings;  // g x k
  double *eig;         // k: each component's variance of X,
                       //   |t|^2 |p|^2 / (n - 1).
  double *sv;          // k: the top singular value of X_a' Y_a.
} pls_fit_t;

void pls_fit(const pca_table_t *tbl, const double *y_in, int g, int max_k,
             int n_threads, pls_fit_t *fit);

#endif

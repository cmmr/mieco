// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/oplsda.c gives its binding.

#ifndef MIECO_OPLSDA_H
#define MIECO_OPLSDA_H

#include "mieco_core.h"

// An O-PLS fit, each component flipped so that its largest score is positive.
typedef struct {
  int     k;          // Components: 1 + the orthogonal ones fitted; the first
                      //   is the predictive component.
  double *scores;     // n x k
  double *weights;    // p x k
  double *loadings;   // p x k
  double  y_loading;
  double *eig;        // k
} opls_fit_t;

int opls_fit(const pca_table_t *tbl, double total, const double *y, int max_k,
             int n_threads, opls_fit_t *fit);

#endif

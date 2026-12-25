// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/feast.c gives its bindings (R's: src/r_feast.c).

#ifndef MIECO_FEAST_H
#define MIECO_FEAST_H

#include "mieco_core.h"

// Where the results go: the caller's memory.
typedef struct {
  double *alpha;       // n_sinks x (K + 1)
  int    *n_iters;     // n_sinks
  int    *converged;   // n_sinks
  double *log_lik;     // n_sinks
  double *trace;       // NULL, or (max_iters + 1) x n_sinks: the log-likelihood
                       // at every iteration
} feast_t;

void feast (
    const ecomatrix_t *em, const int *src, int K, const int *rows,
    int n_sinks, int max_iters, double tol, int n_thr, const feast_t *out );

#endif

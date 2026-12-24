// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/dmm.c gives its binding.

#ifndef MIECO_DMM_H
#define MIECO_DMM_H

#include "mieco_core.h"

// The fit of one number of types K, over n samples and S features; types in
// decreasing pi.
typedef struct {
  int     status;     // 0: no start could fill K clusters, and nothing else
                      //   is set.
  double  nle;        // The negative log posterior.
  double  log_det;    // log|H|
  int     n_iters, converged;
  int     start;      // The best start (1-based).
  double *alpha;      // K x S, column-major.
  double *pi;         // K
  double *z;          // n x K, column-major.
} dmm_fit_t;

void dmm_fit(ecomatrix_t *em, const int *types, int n_types, int n_starts,
             int max_iters, double tol, int seed_in, double eta, double nu,
             const double *init, int n_threads, dmm_fit_t *fits);

#endif

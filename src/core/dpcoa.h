// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/dpcoa.c gives its binding.

#ifndef MIECO_DPCOA_H
#define MIECO_DPCOA_H

#include "mieco_core.h"

#define DPCOA_OK            0
#define DPCOA_EMPTY         1
#define DPCOA_NOT_EUCLIDEAN 2

typedef struct {
  double trace;      // DPCOA_OK: total inertia,
  int    steps;      //   Lanczos's steps, and whether it
  int    converged;  //   converged.
  int    n_empty;    // DPCOA_EMPTY: the empty samples (1-based;
  int   *empty;      //   mi_alloc()'d).
  double neg;        // DPCOA_NOT_EUCLIDEAN: K's smallest eigenvalue, relative
                     //   to trace(K).
} dpcoa_t;

int dpcoa_solve(ecomatrix_t *em, const int *epar, const int *echd,
                const double *elen, const double *dist, int k, int n_threads,
                double *points, double *taxa, double *eig, double *rao,
                dpcoa_t *res);

#endif

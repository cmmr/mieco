// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/diffusion_map.c gives its binding.

#ifndef MIECO_DIFFUSION_MAP_H
#define MIECO_DIFFUSION_MAP_H

#include "mieco_core.h"

#define KERNEL_GAUSSIAN 1
#define KERNEL_ADAPTIVE 2

// A kernel by rows (0-based p and j, ascending columns).
typedef struct {
  int    *p, *j;      // n + 1; p[n]
  double *x;          // p[n]
  double  epsilon;    // The eps used (NA for adaptive).
  double  dimension;  // BGH's estimate of the intrinsic dimension (NA unless
                      //   eps was chosen by BGH).
} diffmap_kernel_t;

void diffmap_kernel(const double *dist, int n, int k, int kernel, double eps,
                    int n_threads, double *sigma, diffmap_kernel_t *res);

typedef struct {
  int     k;          // Eigenpairs found.
  double *values;     // Of the transition matrix, largest first, excluding
                      //   the trivial 1;
  double *vectors;    //   its right eigenvectors psi (n x k), with
                      //   sum_i pi_i psi_i^2 = 1, signs not fixed.
  int     components; // Connected components.
  int     converged;  // Did Lanczos converge?
} diffmap_eigen_t;

void diffmap_eigen(const int *p, const int *j_in, const double *x_in, int n,
                   double alpha, int k, int n_threads, int *memb,
                   diffmap_eigen_t *res);

#endif

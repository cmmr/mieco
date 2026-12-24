// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/nmds.c gives its binding.

#ifndef MIECO_NMDS_H
#define MIECO_NMDS_H

#include "mieco_core.h"

// Largest number of samples for non-metric MDS: indices must fit
// in 16 bits.
#define NMDS_MAX_N 65536

typedef struct {
  int           n, k;       // Samples; dimensions, 1 .. n - 1.
  const double *dist;       // Packed lower triangle, with no NA, negative, or
                            //   infinite values, and at least one value > 0.
  const double *init;       // n * k * m0: m0 given starting configurations,
  int           m0;         //   column-major, in the units of dist * dscale.
  int           tries;      // Random starts, which follow the given ones.
  int           seed;
  int           maxit;
  int           n_threads;
  int           detail;     // Fill x_all and trace?
  int           primary;    // Primary approach to ties?
  double        par_mem;    // Bytes for starts run at once.
  int           relax;
  int           metric;
  double        check;      // Pairs of work between interrupt checks (and the
                            //   most for running several starts at once).
  double        par_min;    // Fewest pairs for threads within a start.
  double        eps;
  double        dscale;
} nmds_opts_t;

// The caller's buffers, for the m = m0 + tries starts.
typedef struct {
  double *points;               // n x k: the best start's.
  double *stress_all, *raw_all; // m
  int    *iters_all, *converged_all;
  double *x_all;                // With `detail`: n x k x m, unrotated, in the
                                //   units of dist * dscale,
  double *trace;                //   and maxit x m, NA after a start stops.
  int     best;                 // Out: 0-based.
  double  n_zero, n_groups;     // Out.
} nmds_result_t;

double *nmds_sample(const double *dist, int n, int metric, int *n_sample_out);
void    nmds_run(const nmds_opts_t *o, const double *sample, nmds_result_t *res);

#endif

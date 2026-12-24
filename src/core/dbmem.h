// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/dbmem.c gives its binding.

#ifndef MIECO_DBMEM_H
#define MIECO_DBMEM_H

#include "mieco_core.h"

// Which eigenvalues' maps to keep.
#define AUTOCOR_POSITIVE 0
#define AUTOCOR_NEGATIVE 1
#define AUTOCOR_NONNULL  2
#define AUTOCOR_ALL      3

typedef struct {
  double  threshold, mst, n_pairs;
  int     k;               // Maps kept.
  double *vectors;         // n x k
  double *values, *moran;  // k
  int     islands;         // Samples with no neighbour.
  int     converged;
} dbmem_t;

void dbmem_maps(const double *d, int n, double threshold, int autocor,
                int n_threads, dbmem_t *res);

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/dca.c gives its bindings (R's: src/r_dca.c).

#ifndef MIECO_DCA_H
#define MIECO_DCA_H

#include "mieco_core.h"

// What dca_fit() finds: mi_alloc()'s memory.
typedef struct {
  int           n, p;       // samples, features
  int          *empty;      // n: samples without observations
  int           m;          // axes found
  int           converged;
  double       *scores;     // n x m, with their weighted mean at 0
  double       *loadings;   // p x m: the species' scores
  double       *stats;      // 4 x m: the eigenvalue of the detrended
                            //   averaging; the ratio of the samples' to the
                            //   species' dispersion on the finished axis;
                            //   the origin, from the first sample; and the
                            //   gradient's length, NA where no sample has
                            //   any variance within it (the axis is only a
                            //   partition of the samples)
  const double *w;          // n: sqrt(r)
  const double *down;       // p: the species' downweights, or NULL
} dca_fit_t;

int dca_fit(
    ecomatrix_t *em, int k, int segments, int n_rescales, int downweight,
    int n_threads, dca_fit_t *out );

#endif

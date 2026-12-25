// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/rademu.c gives its bindings (R's: src/r_rademu.c).

#ifndef MIECO_RADEMU_H
#define MIECO_RADEMU_H

#include "mieco_core.h"

// Where rademu_fit()'s results go: vectors of the caller's, and numbers.
typedef struct {
  double *B;                // p x J: the coefficients
  double *z;                // n: the samples' effects
  double *se;               // J x (p - 1): robust standard errors
  int     converged, iters;
  double *stat;             // T: the tests' statistics
  int    *null_converged;   // T
  int    *null_iters;       // T
  int    *algorithm;        // T: 0 augmented Lagrangian, 1 discrete, 2
                            //    constraint sandwich
} rademu_fit_t;

void rademu_fit(
    const da_table_t *tab, int J, const int *feats, int p, int G, double *X,
    const int *grp, const int *clust, const double *ctl, int T,
    const int *tests, int n_thr, rademu_fit_t *out );
double rademu_center(const double *x, int n, double d);
void   rademu_group_sums(const da_table_t *tab, const double *W, int k, double *out);

#endif

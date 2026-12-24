// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What longitudinal.c's kernel gives its bindings.

#ifndef MIECO_LONGITUDINAL_H
#define MIECO_LONGITUDINAL_H

#include "mieco_core.h"

#define NMIT_PEARSON  1
#define NMIT_SPEARMAN 2
#define NMIT_KENDALL  3

#define NMIT_FROBENIUS 1
#define NMIT_NUCLEAR   2

void nmit_dist(ecomatrix_t *em, int norm, double pseudocount, const int *subj, int S,
               int method, int mnorm, int n_thr, double *out);
void volatility_ci(int cells, const double *vals, const int *pos, int m, int seed,
                   uint64_t base, double alpha, double *out);

#endif

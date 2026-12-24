// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What bioenv.c's kernel gives its bindings.

#ifndef MIECO_BIOENV_H
#define MIECO_BIOENV_H

#include "mieco_core.h"

#define BE_PEARSON  0
#define BE_SPEARMAN 1
#define BE_KENDALL  2

#define BE_EUCLIDEAN   0
#define BE_MANHATTAN   1
#define BE_GOWER       2
#define BE_MAHALANOBIS 3

void bioenv_search(int n, int p, const double *zc, int method, int metric, int max_vars,
                   int m, const double *const *t, const int *const *tcodes,
                   const double *ties, double rxz, int n_threads, double *out_r, int *best);

#endif

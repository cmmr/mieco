// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/pca.c gives its binding.

#ifndef MIECO_PCA_H
#define MIECO_PCA_H

#include "mieco_core.h"

// The table of pca_table_t (mieco_core.h) from counts already read.
double pca_table_set(ecomatrix_t *em, int norm, double pseudocount, int scale,
                     int n_threads, pca_table_t *t);

void pca_axes(const pca_table_t *tbl, double total, int k, int n_threads,
              double *scores, double *loadings, double *eig, double *res,
              int *steps, int *converged);

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/cca.c gives its binding.

#ifndef MIECO_CCA_H
#define MIECO_CCA_H

#include "mieco_core.h"

// cca.c's table (mieco_core.h) from counts already read.
double cca_table_set(ecomatrix_t *em, int n_threads, int *n_out, int *p_out,
                     int **empty, int downweight, double **down);

// Allocates the products' scratch for up to m vectors, before a caller's
// first mi_mark().
void cca_reserve(int m);

#endif

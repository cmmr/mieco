// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/rarefied.c gives its bindings (R's: src/r_rarefied.c).

#ifndef MIECO_RAREFIED_H
#define MIECO_RAREFIED_H

#include "mieco_core.h"

void row_medians(const double *mtx, int nrow, int ncol, int n_threads, double *res);
void medoid_accum(const double *mtx, int nrow, int ncol, int n_threads, double *acc);

#endif

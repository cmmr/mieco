// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/valencia.c gives its bindings (R's: src/r_valencia.c).

#ifndef MIECO_VALENCIA_H
#define MIECO_VALENCIA_H

#include "mieco_core.h"

void valencia(const ecomatrix_t *em, const int *col_in, double *cents, int K,
              int T, double *totals, int n_threads, double *scores, int *best,
              double *matched);

#endif

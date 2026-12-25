// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/coda_diagnostics.c gives its bindings (R's: src/r_coda_diagnostics.c).

#ifndef MIECO_CODA_DIAGNOSTICS_H
#define MIECO_CODA_DIAGNOSTICS_H

#include "mieco_core.h"

int  zero_pattern(const ecomatrix_t *em, int *group, int *nnz, int **first_out);
void zero_pattern_table(const ecomatrix_t *em, int n_runs, const int *first, int *pat);

#endif

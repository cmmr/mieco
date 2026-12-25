// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/normalize.c gives its bindings (R's: src/r_normalize.c).

#ifndef MIECO_NORMALIZE_H
#define MIECO_NORMALIZE_H

#include "mieco_core.h"

// normalize() itself is declared in mieco_core.h.
void ecomatrix_dense(
    const ecomatrix_t *em, int margin, const double *z0, double *out );
void ecomatrix_triplets(
    const ecomatrix_t *em, int margin, int *ri, int *rj, double *rx );
void qmp_scale(ecomatrix_t *em, const double *load, int n_thr, double *totals);

#endif

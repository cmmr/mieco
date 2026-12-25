// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/rarefaction_curve.c gives its bindings (R's: src/r_rarefaction_curve.c).

#ifndef MIECO_RAREFACTION_CURVE_H
#define MIECO_RAREFACTION_CURVE_H

#include "mieco_core.h"

void rarefaction_curve(ecomatrix_t *em, int *row_pos_, int *depths, int n_rows,
                       int n_threads, double *value, double *sd, double *cov);
void coverage_depth(ecomatrix_t *em, double coverage, int n_threads, int *depth);

#endif

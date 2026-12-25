// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/percentile_norm.c gives its bindings (R's: src/r_percentile_norm.c).

#ifndef MIECO_PERCENTILE_NORM_H
#define MIECO_PERCENTILE_NORM_H

#include "mieco_core.h"

void percentile_norm(
    const da_table_t *tab, const int *batch, const int *ctrl, int B,
    double min_prevalence, uint64_t seed, const double *draws, int n_thr,
    double *out, int *kept, double *before, double *after, double *overall,
    double *m );

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/feature_prevalence.c gives its bindings (R's: src/r_feature_prevalence.c).

#ifndef MIECO_FEATURE_PREVALENCE_H
#define MIECO_FEATURE_PREVALENCE_H

#include "mieco_core.h"

void feature_prevalence(
    const da_table_t *tab, const int *group, int G, const double *det, int T,
    const double *probs, int Q, int n_thr, int *ng, int *present, double *sum,
    double *median, double *max, double *quant );

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/maaslin2.c gives its bindings (R's: src/r_maaslin2.c).

#ifndef MIECO_MAASLIN2_H
#define MIECO_MAASLIN2_H

#include "mieco_core.h"

void maaslin2_fit(
    const da_table_t *tab, double min_ab, double min_smp, double min_var,
    int norm, int transform, const double *X, int P, const int *groups,
    int n_thr, double *coef, double *se, double *df, int *status,
    int *n_nonzero, int *n_above, double *variance, double *mean,
    double *rsd, double *theta );

#endif

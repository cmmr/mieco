// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/maaslin3.c gives its bindings (R's: src/r_maaslin3.c).

#ifndef MIECO_MAASLIN3_H
#define MIECO_MAASLIN3_H

#include "mieco_core.h"

void maaslin3_fit(
    const da_table_t *tab, int norm, int log2_values, const double *X, int P,
    int model, const int *groups, const int *base, int K, double a,
    int n_thr, double *coef, double *se, double *df, double *xsd,
    int *status, int *warn, double *n_obs, double *mean, double *rsd,
    double *theta );
void maaslin3_median(
    int nc, const double *coef, const double *se, const int *use, int n_sims,
    int seed, int key, const double *sims, double center, int n_thr,
    double *cov, double *medians );

#endif

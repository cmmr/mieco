// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/linda.c gives its bindings (R's: src/r_linda.c).

#ifndef MIECO_LINDA_H
#define MIECO_LINDA_H

#include "mieco_core.h"

void linda_prep(
    const da_table_t *tab, int is_count, double pct, int n_thr,
    double *depth, double *dw, double *min_nz, int *n_zero );
int linda_fit(
    const da_table_t *tab, int is_count, double pct, const double *depth,
    const double *depth_w, int zmode, double pc, const double *X, int P,
    double tol, const int *groups, int n_thr, double *coef, double *se,
    double *rss, double *mean, double *df, double *theta, double *vcov );
void linda_mode(
    const double *B, int D, int P, const double *start, const double *hs,
    double tol, int max_i, double *mode, int *n_iters );

#endif

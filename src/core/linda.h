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

// The shorth: the mean of the shortest interval holding ceiling(m / 2) of the m
// values x (sorted here); among equally short ones, the one starting at the
// (rounded down) mean of their positions. MicrobiomeStat's start for the mean
// shift (modeest's shorth(), whose results this matches).
double linda_shorth(double *x, int m);
// The least p-value of the t-tests of all but the first of the p coefficients
// of y on X (n x p), aliased ones left out; Inf without any.
double linda_lm_least_p(const double *X, const double *y, int n, int p);
// The modes of the columns of B (D x K), from there.
void   linda_modes(const double *B, int D, int K, double *mode);

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/limma.c gives its bindings (R's: src/r_limma.c).

#ifndef MIECO_LIMMA_H
#define MIECO_LIMMA_H

#include "mieco_core.h"

// lim_prepare() (R's) for a count table of the core's.
void lim_prepare_table (
    const ecomatrix_t *em, int norm, const double *Xd, int P, int filter,
    int n_thr, lim_prep_t *pp );

int limma_fit(
    const da_table_t *tab, const double *X, int P, int n_thr, double *coef,
    double *sdu, double *sigma, double *df, double *amean );

// voom's mean-variance curve: its points (kept features with counts), and
// the curve through them, by increasing x.
typedef struct {
  double  span;             // lowess()'s
  int     m;
  double *x, *y;            // m: the points
  int    *i;                // m: their features, 1-based among the kept
  double *line_x, *line_y;  // m
} voom_curve_t;

int limma_voom_fit(
    const lim_prep_t *pp, const double *X, int P, double span, int n_thr,
    double *coef, double *sdu, double *sigma, double *df, double *amean,
    double *w, voom_curve_t *cv );

#endif

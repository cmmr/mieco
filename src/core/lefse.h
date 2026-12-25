// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/lefse.c gives its bindings (R's: src/r_lefse.c).

#ifndef MIECO_LEFSE_H
#define MIECO_LEFSE_H

#include "mieco_core.h"

// `total` below: one value (n_total 1), NaN to take the values as given or
// the total each sample is rescaled to; or one multiplier per sample.
void lefse_kw (
    const da_table_t *tab, const double *total, int n_total, const int *cls,
    int k, int n_thr, double *stat, double *means );
void lefse_columns (
    const da_table_t *tab, const double *total, int n_total,
    const int *feat, int p, double *x );
void lefse_wilcoxon (
    const da_table_t *tab, const double *total, int n_total,
    const int *feat, int nf, const int *sub, int nsub, const int *pa,
    const int *pb, int np, int n_thr, double *w, double *ties, double *med1,
    double *med2, int *same );
void lefse_lda (
    double *X, int n, int p, const int *feat, int jittered, const int *cls,
    int k, const int *pa, const int *pb, int np, int n_boots, int m,
    int min_cl, const int *boots, int seed, int n_thr, double *means,
    int *drawn );

// A sparse table as triplets.
typedef struct {
  int     nnz;
  int    *i, *j;   // nnz, 1-based
  double *v;
} lefse_clades_t;

void lefse_clades (
    const ecomatrix_t *em, const int *clade, int R, int C, const int *rank1,
    int n1, int n_thr, lefse_clades_t *out, double *div );

#endif

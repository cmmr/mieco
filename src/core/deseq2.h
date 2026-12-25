// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/deseq2.c gives its bindings (R's: src/r_deseq2.c).

#ifndef MIECO_DESEQ2_H
#define MIECO_DESEQ2_H

#include "mieco_core.h"

// What every pass reads.
typedef struct {
  const da_table_t *tab;    // the counts, by feature (not normalized)
  const double     *sf;     // n: the size factors
  const double     *X;      // n x P: the design
  int               P;
  const double     *ctl;    // min_disp, max_disp, minmu, lam, beta_tol,
                            // maxit, linear_mu
} deseq2_data_t;

// Where deseq2_fit()'s results go: the caller's memory.
typedef struct {
  double *disp_map, *dispersion;                // D
  int    *disp_outlier;                         // D
  double *beta, *se;                            // D x P
  double *contrast, *contrast_se;               // D x K
  double *deviance;                             // D
  int    *converged, *iter;                     // D
  double *max_cooks;                            // D
  int    *n_replace;                            // D
  double *deviance0;  int *converged0;          // D, with X0
  double *cooks;                                // n x D, with want_cooks
  int    *iter_map, *n_above;                   // D
} deseq2_fit_t;

void deseq2_gene (
    const deseq2_data_t *d, int n_thr, double *base_mean, double *base_var,
    double *disp_gene, int *all_zero, double *disp_init, int *iter );
void deseq2_fit (
    const deseq2_data_t *d, const double *disp, const double *log_trend,
    int fixed, const double *prior, const double *X0, int P0,
    const double *C, int K, int n_thr, const deseq2_fit_t *out );
void deseq2_columns (const da_table_t *tab, const int *idx, int m, double *out);
void deseq2_nonzero (const da_table_t *tab, const int *use, int *out);
void deseq2_shrink (
    const deseq2_data_t *d, const double *mle, const double *disp, int coef,
    double scale, int n_thr, double *map, double *sd );
void deseq2_iterate_sf (
    const da_table_t *tab, const double *sf, const double *a,
    const double *q, double quant, double *out );
void deseq2_sample_totals (const da_table_t *tab, double *t);
void deseq2_cr (const deseq2_data_t *d, const double *disp, double *value, double *slope);

#endif

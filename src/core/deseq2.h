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

/* --- deseq2_steps.c: what comes between the passes --- */

// The trend of the dispersions `disp` on the means `m`, of the D features but
// those that are `zero`: a0 + a1 / m (coef), or with `mean`, or where that
// can't be fitted, a constant (coef[0]). Fills values (D; NaN for zero ones).
// NONE: every dispersion is below 1e-7.
enum { DESEQ2_TREND_PARAMETRIC, DESEQ2_TREND_MEAN, DESEQ2_TREND_NONE };
int    deseq2_trend(const double *disp, const double *m, const int *zero, int D, int mean, double *coef, double *values);
double deseq2_trend_at(const double *coef, int mean, double m);

// The prior on the log dispersions: the squared MAD of the log gene-wise ones
// (>= 1e-6) about the trend, and that less the expected sampling variance
// trigamma(df / 2), at least 0.25. With 3 or fewer residual degrees of freedom
// df, where that approximation fails, Love et al. (2014) choose the variance
// by simulation; here it is the maximum likelihood one under their model.
void   deseq2_prior(const double *disp, const double *trend, const int *zero, int D, int df, double *var_log, double *prior_var);

// Independent filtering: padj (D; NA below *threshold), the thetas tried (n of
// them, returned; 0: every p-value is missing), the rejections at each, and
// which was taken. method: MI_PADJ_*.
#define DESEQ2_THETAS 50
int    deseq2_filter(const double *p, const double *m, int D, double alpha, int method, double *padj, double *threshold, double *theta, double *rej, int *at);

// The scale of the Cauchy prior for the estimates b with standard errors s.
double deseq2_prior_scale(const double *b, const double *s, int D);

#endif

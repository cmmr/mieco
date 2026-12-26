// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/ancombc.c gives its bindings (R's: src/r_ancombc.c).

#ifndef MIECO_ANCOMBC_H
#define MIECO_ANCOMBC_H

#include "mieco_core.h"

// Where ancombc_fit()'s results go: the caller's memory, but for valid,
// rank and n_missing.
typedef struct {
  double *beta;        // D x P coefficients before bias correction (initial
                       // fit for ANCOM-BC; final fit for ANCOM-BC2)
  double *var;         // D x P variances (unadjusted)
  double *vcov;        // D x P x P covariances
  double *rss;         // D residual sums of squares of the fit whose variances
                       // these are (NaN for failed fits)
  double *mean;        // D mean clr values (rclr with missing values)
  double *bias;        // P x 3: delta_em, delta_wls, var_delta
  int    *n_iters;     // P: EM iterations
  int    *converged;   // P: 1, or 0 where the EM stopped at max_iters
  int    *n_used;      // P: features in each covariate's EM
  double *theta;       // n sampling fractions (ANCOM-BC2)
  int     has_theta;   // 0: theta not set
  int     counts_fit;  // 0: beta, var, vcov, rss and mean are not em's, whose
                       // final fit had no biases (with bem, some n_used 0)
  int     has_missing; // 1: with missing values, and then:
  const int *valid;    // D (1/0), or NULL when every fit succeeded
  const int *rank;     // D masked-design ranks
  const int *n_missing;// D
} ancombc_fit_t;

const char *ancombc_fit (
    ecomatrix_t *em, ecomatrix_t *bem, const int *bias_idx, double pc,
    int v2, const double *X, int P, const double *Xinv, const double *gsum,
    const int **factors, int n_fac, int intercept, int max_iters,
    double tol, int n_thr, ancombc_fit_t *out );
void ancombc_global (
    const double *beta, const double *vcov, const int *valid, int D, int k,
    int n_thr, double *W );
void ancombc_dunnett (
    const double *W, const double *dof, int D, int k, int B, int seed,
    const double *draws, int n_thr, int *exceed );
void ancombc_trend (
    const double *beta, const double *var, const double *vcov,
    const int *valid, int D, int k, int n_pat, const double **patterns,
    const int *pm, const int *nodes, int B, int seed, const double *draws,
    int n_thr, double *W, int *counts, double *beta2 );
// The EM's M-step for one component's variance (for tests): the x >= 0 that
// minimises 0.5 sum_i resp_i (sq_i / (var_i + x) + log(var_i + x)), from x0.
double ancombc_kappa (
    const double *var, const double *sq, const double *resp, int m, double x0 );
void ancombc_nonzero (const ecomatrix_t *em, const int *g, int G, int *out);
int  ancombc_pinv (const double *X, int n, int P, double *Xinv, double *gsum);

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What alpha_tests.c's kernel gives its bindings.

#ifndef MIECO_ALPHA_TESTS_H
#define MIECO_ALPHA_TESTS_H

#include "mieco_core.h"

// The results of alpha_lm_fits() and alpha_lmm_fits(), in memory that the
// caller gives (m responses, p columns of the design; column-major).
typedef struct {
  double *coef;      // m x p
  double *effects;   // m x p: Q'y of each estimable column, by design column
  double *xtxi;      // m x p x p
  double *rss;       // m each, from here
  int    *rank;
  int    *n;
  double *mean;      // of the observed values
} alpha_lm_result_t;

typedef struct {
  double *coef;      // m x p
  double *df;        // m x p: Satterthwaite's, per coefficient
  double *vcov;      // m x p x p: Var(b) ...
  double *dvdt;      // m x p x p: ... and its derivative in theta
  double *amat;      // m x 3: 2 Hess^-1 in (theta, sigma), as tt, ts, ss
  double *theta;     // m each, from here
  double *sigma;
  int    *n;
  int    *n_groups;
  double *mean;
  double *deviance;  // the REML criterion or -2 log-likelihood ...
  double *deviance0; // ... and the same without the random intercept
} alpha_lmm_result_t;

void alpha_ranks(int n, int m, const double *x, const int *codes, int G, int n_thr,
                 double *cnt, double *sum, double *ties);
void alpha_hl(int n, int m, const double *x, const int *side, const double *k, int n_thr,
              double *out);
void paired_hl(int n, int m, const double *x, int P, const int *i1, const int *i2,
               const double *k, int n_thr, double *out);
void alpha_lm_fits(const ysrc_t *src, int p, const double *X, double tol, int n_thr,
                   alpha_lm_result_t *res);
void alpha_lmm_fits(const ysrc_t *src, int p, const double *X, const int *groups, int reml, int n_thr,
                    alpha_lmm_result_t *res);
void alpha_cor_fits(int n, int m, const double *x, const double *y, int spearman, int n_thr,
                    int *n_obs, double *r);

#endif

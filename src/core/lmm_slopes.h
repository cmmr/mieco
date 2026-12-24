// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What lmm_slopes.c's kernel gives its bindings.

#ifndef MIECO_LMM_SLOPES_H
#define MIECO_LMM_SLOPES_H

#include "mieco_core.h"

#define LS_QMAX 4   // Random columns, at most.

// lmm_slopes()'s results, in memory that its caller gives (m responses, p
// columns of X, q of Z, Kt entries of theta, K = Kt + 1; column-major).
typedef struct {
  double *coef;       // m x p
  double *vcov;       // m x p x p: Phi
  double *vcov_adj;   // m x p x p: Kenward-Roger's Phi_A
  double *kr_p;       // m x p x p x K: Phi P_k Phi
  double *kr_w;       // m x K x K: W
  double *theta;      // m x Kt
  double *psi;        // m x q x q: Var(u_j)
  double *sigma;      // m each, from here
  double *deviance;   // REMLcrit, or -2 log-likelihood
  int    *singular;
  int    *n;
  int    *n_groups;
  double *mean;
} lmm_slopes_result_t;

void lmm_slopes(const ysrc_t *src, int p, const double *X, const int *groups, int q, const double *Z,
                int diag, const double *theta, int reml, int n_thr, lmm_slopes_result_t *res);

#endif

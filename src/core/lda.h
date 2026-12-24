// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/lda.c gives its binding.

#ifndef MIECO_LDA_H
#define MIECO_LDA_H

#include "mieco_core.h"

typedef struct {
  double *means;    // g x p group means.
  double *xbar;     // p: the weighted centre.
  double *scaling;  // p x r coefficients.
  double *sv;       // r between-group singular values D_b.
  double  sv_sum2;  // sum of all D_b^2.
  int     r;        // Discriminant axes kept.
  double  w_min_sv; // The smallest singular value of Z.
} lda_fit_t;

int  lda_fit(const double *X, int n, int p, const int *grp, int g,
             const double *prior, int n_threads, lda_fit_t *fit);
void lda_scores(const double *X, int n, int p, const lda_fit_t *fit,
                int n_threads, double *out);
void lda_loo(const double *X, int n, int p, const int *grp, int g,
             const double *prior, int n_threads, int *cls, double *post);

#endif

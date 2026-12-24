// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What alpha_clme.c's kernel gives its bindings.

#ifndef MIECO_ALPHA_CLME_H
#define MIECO_ALPHA_CLME_H

#include "mieco_core.h"

// A pattern: its r constraints (A, r x 2) and b Williams contrasts (B, b x
// 2), column-major pairs of levels, 0-based (lesser, greater).
typedef struct {
  int        r;
  const int *A;
  int        b;
  const int *B;
} alpha_clme_pattern_t;

typedef struct {
  int           n, M;     // Samples; metrics.
  const double *Y;        // n x M values (NaN: missing).
  int           K;        // Levels of the term:
  const int    *lev;      //   n, 0-based.
  int           p2;       // Covariates (no intercept):
  const double *X2;       //   n x p2.
  int           Q;        // Subjects:
  const int    *sub;      //   n, 0-based, or NULL.
  int           kv;       // Residual variance groups:
  const int    *vg;       //   n, 0-based, or NULL.
  int           n_pat;
  const alpha_clme_pattern_t *pats;
  int           stat;     // 0: LRT type; 1: Williams type.
  int           B, seed;  // Bootstrap samples (0: none); PCG seed.
  const int    *index;    // NULL, or (Q + n) x B 1-based resampling indices
                          //   (a single metric without missing values): the
                          //   random effects', then the residuals'.
  const int    *valid;    // M: which metrics to fit.
  int           n_threads;
} alpha_clme_args_t;

// The results, in memory that the caller gives (P = K + p2; rmax: the most
// constraints of a pattern, at least 1; column-major).
typedef struct {
  double *theta, *unconstrained, *null, *se;   // M x P
  double *ssq;                                 // M x kv
  double *tsq, *minque;                        // M
  double *stat;                                // M x n_pat
  double *ind;                                 // M x rmax
  int    *iterations, *winner;                 // M
  double *boot_stat;                           // M x B
  double *boot_ind;                            // M x B x rmax
  int    *ok;                                  // M: which metrics were fitted
} alpha_clme_result_t;

void alpha_clme(const alpha_clme_args_t *arg, alpha_clme_result_t *res);

#endif

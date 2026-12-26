// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/batch_conqur.c gives its bindings (R's: src/r_batch_conqur.c).

#ifndef MIECO_BATCH_CONQUR_H
#define MIECO_BATCH_CONQUR_H

#include "mieco_core.h"

typedef struct {
  const da_table_t *tab;     // the counts by feature: n samples, J features
  const double *X;           // n x P: intercept, covariates, batch indicators
  int           P;
  const int    *bcol;        // nb: the batch columns (1-based)
  int           nb;
  const double *taus;        // K: the quantile levels (increasing)
  int           K;
  const double *Zl, *Zlc;    // n x q: the lasso's standardised design without
  int           q;           // intercept, and with the batch columns at 0; or
                             // NULL for no lasso
  const double *opts;        // {qtype (-1 simple, 0, 1, 2), interp, libsize,
                             // lambda_kind (0: 2p/n, 1: 2p/log n), seed,
                             // n_folds}
  double        delta;       // interpolation
  const double *L;           // n: library sizes, or NULL
  const double **hook_U;     // J: per feature draws, or NULL (the tests)
  const int    **hook_fold;  // J: per feature folds, or NULL (the tests)
} batch_conqur_in_t;

// The presence probabilities of rule 1, which the caller then gives to
// batch_conqur(): of in's tab, X, bcol and opts. It sets in's L, and, where
// `logistic_lasso` asks for the lasso of some features, whose probabilities
// batch_conqur() finds, Zl, Zlc and q. pio, pic: n x J.
void conqur_presence (batch_conqur_in_t *in, int logistic_lasso, double *pio, double *pic);

int batch_conqur (
    const batch_conqur_in_t *in, int n_thr, double *pio, double *pic,
    double *out, int *fitted );

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/corncob.c gives its bindings (R's: src/r_corncob.c).

#ifndef MIECO_CORNCOB_H
#define MIECO_CORNCOB_H

#include "mieco_core.h"

// Where corncob_fit()'s results go: the caller's memory.
typedef struct {
  double *coef, *se;               // D x (p + q)
  double *loglik;                  // D
  int    *converged, *iters;       // D
  double *stat;                    // D x T: Wald z or the likelihood ratio
  int    *converged0;              // D x T: the null fits
  double *n_ge, *n_ok;             // D x T: the bootstrap's draws at least as
                                   // extreme, and usable (with n_draws > 0)
} corncob_fit_t;

void corncob_scan (
    const da_table_t *tab, const double *M, const double *X, int p,
    const double *Z, int q, int n_thr, int *out );
void corncob_fit (
    const da_table_t *tab, const double *M, const double *X, int p,
    const double *Z, int q, const int *skip, int T, const int *tests,
    int lrt, const double *ctl, int n_draws, int seed, int n_thr,
    const corncob_fit_t *out );
void corncob_summary (const da_table_t *tab, const double *M, double *lc, double *mn);

#endif

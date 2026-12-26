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

/* --- corncob_separated.c --- */

// Whether a feature (counts w, totals M, n) is separated in the design X (n x
// P): whether some direction d of the coefficients leaves the fit of the samples
// with 0 < w < M unchanged (X_int d = 0) and moves the others one way, without
// bound: the mean down where w = 0 and up where w = M, or with `variability`
// the over-dispersion up at both, each of which raises their likelihood. With N
// a basis of X_int's null space and V the other samples' rows of X N (signs as
// above), that is d = N e with V e <= 0, not all 0, which exists unless some y >
// 0 has V'y = 0 (Stiemke's lemma): whether min over z >= 0 of |V'(1 + z)| is
// positive. X has full rank.
int    corncob_separated(const double *w, const double *M, const double *X, int n, int P, int variability);
// The residual norm |A z - b| of the non-negative least squares fit z >= 0 (A: n x m).
double corncob_nnls(const double *A, int n, int m, const double *b);

#endif

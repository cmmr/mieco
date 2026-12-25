// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/edger.c gives its bindings (R's: src/r_edger.c).

#ifndef MIECO_EDGER_H
#define MIECO_EDGER_H

#include "mieco_core.h"

// Where edger_fit()'s results go: the caller's memory, but for the numbers.
typedef struct {
  double *ave_log_cpm;                   // G
  double *s2, *df, *deviance;            // G
  double *coef;                          // G x p, natural log, with prior counts
  double *lr;                            // G x K
  double *unit_dev, *unit_df;            // G x n, or NULL
  double *leverage, *fitted;             // G x n, or NULL
  double  dispersion, average_ql;
  int     n_top;                         // features used for the dispersion
} edger_out_t;

void edger_fit(
    const lim_prep_t *pp, const double *X, int p, int K,
    const double **Xred, const int *p_red, double disp, int n_thr,
    edger_out_t *out );
void edger_moments(const double *m, int n, double phi, int table, double *out);

#endif

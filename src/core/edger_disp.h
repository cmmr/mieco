// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/edger_disp.c gives its bindings (R's: src/r_edger_disp.c).

#ifndef MIECO_EDGER_DISP_H
#define MIECO_EDGER_DISP_H

#include "mieco_core.h"

// Where edger_disp()'s results go: the caller's memory, but for the numbers
// and what it allocates (sq_var, sq_df: mi_alloc()).
typedef struct {
  double *ave_log_cpm;              // G, at the common dispersion
  double *trended, *tagwise;        // G
  double *lr, *coef, *deviance;     // glmLRT(): G x K, G x p, G; or NULL
  double *p_value, *log_fc;         // exactTest(): G; or NULL
  int    *used;                     // G: 1 if used (at least 5 counts)
  double  common, prior_df, prior_n, span;
  int     n_used;
  double *sq_var, *sq_df;           // n_used: what squeezeVar() was given
} edger_disp_out_t;

void edger_disp(
    const lim_prep_t *pp, const double *X, int p, int K,
    const double **Xred, const int *p_red, const int *grp, const int *pair,
    int n_thr, edger_disp_out_t *out );

#endif

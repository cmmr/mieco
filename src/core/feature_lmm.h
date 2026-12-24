// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What feature_lmm.c's kernel gives its bindings (lmm_design_t and
// lmm_fit(), which other kernels use, are in mieco_core.h).

#ifndef MIECO_FEATURE_LMM_H
#define MIECO_FEATURE_LMM_H

#include "mieco_core.h"

void feature_lmm_fits(int n, int p, int m, const double *X, const double *Y, const int *groups,
                      const double *theta, double *s_coef, double *s_se, double *s_df, double *s_th,
                      double *s_sg, double *s_vc, double *s_dev);

#endif

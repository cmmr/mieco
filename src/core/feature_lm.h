// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What feature_lm.c's kernel gives its bindings (flm_t and its functions,
// which other kernels use, are in mieco_core.h).

#ifndef MIECO_FEATURE_LM_H
#define MIECO_FEATURE_LM_H

#include "mieco_core.h"

void feature_lm_fits(int n, int p, int m, const double *X, const double *Y, double tol, int se_type,
                     double *s_coef, double *s_se, double *s_rss, int *s_rank, double *s_resid);

#endif

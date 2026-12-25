// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/log_ratio.c gives its bindings (R's: src/r_log_ratio.c).

#ifndef MIECO_LOG_RATIO_H
#define MIECO_LOG_RATIO_H

#include "mieco_core.h"

void log_ratio(
    const ecomatrix_t *em, const int *num, int nn, const int *den, int nd,
    double pc, double *out );
void log_ratio_balance(
    const ecomatrix_t *em, const int *feat, const double *coef, int nf,
    double pc, double *out );

#endif

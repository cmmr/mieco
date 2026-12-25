// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/replace_zeros.c gives its bindings (R's: src/r_replace_zeros.c).

#ifndef MIECO_REPLACE_ZEROS_H
#define MIECO_REPLACE_ZEROS_H

#include "mieco_core.h"

void   zero_counts(const ecomatrix_t *em, int *sz, int *fn);
double mult_default_delta(int D);
void   replace_zeros_mult(
    const ecomatrix_t *em, int margin, const double *delta, int n_delta,
    double *out );
double replace_zeros_cmult(
    const ecomatrix_t *em, int margin, int code, double frac, double threshold,
    int adjust, double *out, double *kept );

#endif

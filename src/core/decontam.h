// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/decontam.c gives its bindings (R's: src/r_decontam.c).

#ifndef MIECO_DECONTAM_H
#define MIECO_DECONTAM_H

#include "mieco_core.h"

void decontam_sums(
    const da_table_t *tab, const int *batch, int B, const int *neg,
    const double *logc, int n_thr, double *freq, int *prev, int *k,
    double *ss0, double *ss1, int *pneg, int *ppos );

double decontam_prev_score(double a, double n1, double c, double n2);
double decontam_combine(const double *p, int B, int how);

#endif

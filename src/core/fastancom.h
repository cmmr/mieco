// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/fastancom.c gives its bindings (R's: src/r_fastancom.c).

#ifndef MIECO_FASTANCOM_H
#define MIECO_FASTANCOM_H

#include "mieco_core.h"

void fastancom_fit(
    const da_table_t *tab, double pc, const double *X, int P, int icol,
    int m, const int *q, const double **Ls, const double **As,
    const double *crit, int nref, int n_thr, double *coef, int *W,
    double *est, double *se, double *stat, int **ref, double *mean );

#endif

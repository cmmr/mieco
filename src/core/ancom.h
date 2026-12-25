// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/ancom.c gives its bindings (R's: src/r_ancom.c).

#ifndef MIECO_ANCOM_H
#define MIECO_ANCOM_H

#include "mieco_core.h"

void ancom_pairs(
    const ecomatrix_t *em, const int *grp, int k, int test, int adjust,
    const double *by_q, double alpha, double pc, int n_thr, int *W,
    double *stat_out, double *pval_out, double *padj_out );

#endif

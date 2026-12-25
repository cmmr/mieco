// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/da_tests.c gives its bindings (R's: src/r_da_tests.c).

#ifndef MIECO_DA_TESTS_H
#define MIECO_DA_TESTS_H

#include "mieco_core.h"

// The count table em, normalized and by feature (da_table_t).
void da_table_set(ecomatrix_t *em, int norm, double pc, int n_threads, da_table_t *t);

void da_tests(
    const da_table_t *tab, const int *side, int test, int n_thr, double *out );
void da_gfc(
    const ysrc_t *src, const int *side, const double *probs, int np,
    int n_thr, double *out );
void strat_tests(
    const ysrc_t *src, const int *side, const int *blocks, int method,
    int n_thr, double *out );
void paired_tests(
    const ysrc_t *src, const int *i1, const int *i2, int P, int test,
    const double *probs, int np, int n_thr, double *out );

#endif

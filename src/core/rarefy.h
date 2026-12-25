// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/rarefy.c gives its bindings (R's: src/r_rarefy.c).

#ifndef MIECO_RAREFY_H
#define MIECO_RAREFY_H

#include "mieco_core.h"

void rarefy_matrix(
    uint32_t *target, int n_target, uint64_t seed_, int margin_, double *val,
    double *res, int n_samples, int n_features, int n_threads );
void rarefy_triplets(
    uint32_t *target, int n_target, uint64_t seed_, int base, int *sam,
    double *val, double *res, int n_values, int n_samples, int n_threads );
void rarefy_by_sample(
    uint32_t *target, int n_target, uint64_t seed_, int *pos, double *val,
    double *res, int n_samples, int n_threads );

int  count_nonzero(const double *v, int n_all);
void compact_triplets(
    const int *i, const int *j, const double *v, int n_all,
    int *new_i, int *new_j, double *new_v );
void compact_columns(
    int *p, const int *i, const double *x, int ncol, int *new_i, double *new_x );

#endif

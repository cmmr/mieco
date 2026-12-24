// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What assoc_cohesion.c's kernel gives its bindings.

#ifndef MIECO_ASSOC_COHESION_H
#define MIECO_ASSOC_COHESION_H

#include "mieco_core.h"

void feature_rel_stats(const da_table_t *t, double *mu, int *prs, double *tot);
void feature_rel_dense(const da_table_t *t, const int *keep, int k, double *x);
void cohesion_null(int n, int p, const double *x, int model, int D, int seed, int trace, int cpus,
                   double *out, int *perms);

#endif

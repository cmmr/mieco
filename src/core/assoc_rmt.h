// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What assoc_rmt.c's kernel gives its bindings.

#ifndef MIECO_ASSOC_RMT_H
#define MIECO_ASSOC_RMT_H

#include "mieco_core.h"

void assoc_rmt_count(const double *v, int p, const double *t, int nt, int *k, double *e);
void assoc_rmt_eigenvalues(const double *v, int p, const double *t, int nt, const int *k, int cpus,
                           double **out);

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What mrpp.c's kernel gives its bindings.

#ifndef MIECO_MRPP_H
#define MIECO_MRPP_H

#include "mieco_core.h"

void mrpp_deltas(int n, const double *dm, const int *grp, int g, const double *coef,
                 const perm_source_t *ps, int n_perm, int n_threads,
                 double *delta, double *cs);

#endif

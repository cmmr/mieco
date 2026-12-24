// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What mirkat.c's kernel gives its bindings.

#ifndef MIECO_MIRKAT_H
#define MIECO_MIRKAT_H

#include "mieco_core.h"

void   mirkat_perm(int n, int m, const double *kern, const double *r,
                   const perm_source_t *ps, int n_perm, int n_threads, double *out);
double mirkat_qf(const double *w, const double *h, int r, int *ok);

#endif

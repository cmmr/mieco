// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What moran_i.c's kernel gives its bindings.

#ifndef MIECO_MORAN_I_H
#define MIECO_MORAN_I_H

#include "mieco_core.h"

int  moran_weights(const double *w, int n, int inverse, int style, double *S, double sums[3]);
void moran_perm(int n, const double *S, const double *z, const perm_source_t *ps,
                int n_perm, int n_threads, double *out);

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/procrustes.c gives its binding.

#ifndef MIECO_PROCRUSTES_H
#define MIECO_PROCRUSTES_H

#include "mieco_core.h"

void procrustes_protest(const double *x, const double *y, int k, int n,
                        const perm_source_t *ps, int n_perm, int n_threads,
                        double *out);

#endif

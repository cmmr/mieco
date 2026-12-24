// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/capda.c gives its binding.

#ifndef MIECO_CAPDA_H
#define MIECO_CAPDA_H

#include "mieco_core.h"

void capda_trace(const double *Q, int n, int m, const int *grp, int g,
                 const perm_source_t *ps, int n_perm, int n_threads,
                 double *out);

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/coinertia.c gives its binding.

#ifndef MIECO_COINERTIA_H
#define MIECO_COINERTIA_H

#include "mieco_core.h"

void coinertia_rv(const double *fa, const double *fb, int ra, int rb,
                  const double *ga, const double *gb, int n,
                  const perm_source_t *ps, int n_perm, int n_threads,
                  double *out);

#endif

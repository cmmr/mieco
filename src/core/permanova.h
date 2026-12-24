// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What permanova.c's kernel gives its bindings (permanova_factor_block(),
// which power.c shares, is in mieco_core.h).

#ifndef MIECO_PERMANOVA_H
#define MIECO_PERMANOVA_H

#include "mieco_core.h"

void permanova_ss(int n, const double *dm, const int *grp, const double *x, int n_x,
                  const int *set, const double *qz, int pz,
                  const perm_source_t *ps, int n_perm, int n_threads,
                  double *ss_out, double *total_out);

#endif

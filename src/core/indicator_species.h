// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What indicator_species.c's kernel gives its bindings.

#ifndef MIECO_INDICATOR_SPECIES_H
#define MIECO_INDICATOR_SPECIES_H

#include "mieco_core.h"

void indicator_species(const da_table_t *tab, const int *grp, int K, const int *mask, int nc,
                       int index, int negative, const perm_source_t *ps, int n_perm, int n_threads,
                       int *best, double *stat, double *A_out, double *B_out, int *cnt,
                       double *means, double *str);

#endif

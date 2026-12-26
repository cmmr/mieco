// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/core_occupancy.c gives its bindings (R's: src/r_core_occupancy.c).

#ifndef MIECO_CORE_OCCUPANCY_H
#define MIECO_CORE_OCCUPANCY_H

#include "mieco_core.h"

// Each sample's total.
void occupancy_depths(const ecomatrix_t *em, double *out);
void occupancy_bc(const da_table_t *tab, const int *use, int n_thr, double *out);

#endif

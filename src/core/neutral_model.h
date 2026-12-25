// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/neutral_model.c gives its bindings (R's: src/r_neutral_model.c).

#ifndef MIECO_NEUTRAL_MODEL_H
#define MIECO_NEUTRAL_MODEL_H

#include "mieco_core.h"

void neutral_stats(
    const da_table_t *tab, const int *group, int G, int n_thr,
    double *total, int *occ );

#endif

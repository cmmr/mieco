// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/icamp.c gives its bindings (R's: src/r_icamp.c).

#ifndef MIECO_ICAMP_H
#define MIECO_ICAMP_H

#include "mieco_core.h"

void icamp_bins (
    int E, const int *edge, const double *elen, int T, double ds, int lim,
    int *label, int *strict, double *diameter, double *cut_depth );

#endif

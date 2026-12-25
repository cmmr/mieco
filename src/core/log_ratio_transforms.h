// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/log_ratio_transforms.c gives its bindings (R's: src/r_log_ratio_transforms.c).

#ifndef MIECO_LOG_RATIO_TRANSFORMS_H
#define MIECO_LOG_RATIO_TRANSFORMS_H

#include "mieco_core.h"

void helmert_basis(int D, double *out);
void log_ratio_coords(
    ecomatrix_t *em, int margin, int den, const int *bp, const int *bi,
    const double *bx, int nc, double pc, int n_thr, double *out );

#endif

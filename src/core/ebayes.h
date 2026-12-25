// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/ebayes.c gives its bindings (R's: src/r_ebayes.c), beside the
// functions that other kernels share (mieco_core.h).

#ifndef MIECO_EBAYES_H
#define MIECO_EBAYES_H

#include "mieco_core.h"

void eb_moderated_f_all(
    int G, int q, const int *cols, const double *t, const double *chol, double *f );

#endif

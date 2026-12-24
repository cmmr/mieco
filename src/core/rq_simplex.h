// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What rq_simplex.c's kernel gives its bindings (rqs_fit() is in mieco_core.h).

#ifndef MIECO_RQ_SIMPLEX_H
#define MIECO_RQ_SIMPLEX_H

#include "mieco_core.h"

void rqs_path(int n, int p, const double *X, const double *y, int K, const double *taus,
              const double *lam, int warm, double *res, int *steps);

#endif

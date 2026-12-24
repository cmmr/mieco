// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/envfit.c gives its binding.

#ifndef MIECO_ENVFIT_H
#define MIECO_ENVFIT_H

#include "mieco_core.h"

void envfit_stats(const double *xc, int n, int kx, const double *q, int r,
                  ecomatrix_t *em, int norm, double pseudocount,
                  const int *map, const int *grp, int n_fac, const int *nlev,
                  const perm_source_t *ps, int n_perm, int n_threads,
                  double *r2v, double *r2f, double *qtv, double *mean,
                  double *ss, int *constant);

#endif

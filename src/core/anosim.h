// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What anosim.c's kernel gives its bindings.

#ifndef MIECO_ANOSIM_H
#define MIECO_ANOSIM_H

#include "mieco_core.h"

void anosim_ranks(const double *d, size_t M, double *rk);
int  anosim_n_groups(int n, const int *grp);
void anosim_stats(int n, const double *rk, const int *grp, int g,
                  const perm_source_t *ps, int n_perm, int n_threads,
                  double *r, double *sw_out, double *gsw, double *gnp);

#endif

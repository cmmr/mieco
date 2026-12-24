// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What permdisp.c's kernel gives its bindings.

#ifndef MIECO_PERMDISP_H
#define MIECO_PERMDISP_H

#include "mieco_core.h"

void permdisp_dist(int n, const double *dm, const int *grp, int ng, int median, int n_threads,
                   double *z2, int *n_pos_out, int *n_neg_out, int *converged_out);
void permdisp_perm(int n, const double *res, const double *z, const int *grp, int ng,
                   const perm_source_t *ps, int n_perm, int pairwise, int n_threads,
                   double *f_out, double *t_out);
void permdisp_median(const double *Yc, const double *wt, int m, int r, double *med);

#endif

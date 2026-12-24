// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/pacmap.c gives its binding.

#ifndef MIECO_PACMAP_H
#define MIECO_PACMAP_H

#include "mieco_core.h"

// Candidates drawn for each mid-near pair.
#define PM_MN_CAND 6

void pacmap_pairs(const double *dist, int n, int nb, int ke, int mn, int fp,
                  int seed, const int *buf_mn, const int *buf_fp, int buf_len,
                  int n_threads, int *nb_out, int *mn_out, int *fp_out);

void pacmap_layout(const int *const pairs[3], const int counts[3],
                   const double *init, int n, int dim, int ph1, int ph2,
                   int total, double lr, int n_threads, double *res);

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What mantel.c's kernel gives its bindings (kendall_sort_count() and
// kendall_tied_sorted(), which bioenv.c shares, are in mieco_core.h).

#ifndef MIECO_MANTEL_H
#define MIECO_MANTEL_H

#include "mieco_core.h"

#define MT_PEARSON 0
#define MT_KENDALL 1

void mantel_perm(int n, int method, int m, const double *x, const double *const *t,
                 const int *xord, const int *const *tcodes, const int *gbeg, int ng,
                 const double *ties, const perm_source_t *ps, int n_perm, int n_threads,
                 double *out);
void mantel_class_sums(int n, int t, const double *v, const int *vi, const int *cls,
                       const perm_source_t *ps, int n_perm, int n_threads, double *out);
void mantel_regression_perm(int n, int m, const double *y, const double *qr,
                            const perm_source_t *ps, int n_perm, int n_threads, double *out);
void coord_dist(int n, int p, const double *x, double *d);

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What assoc_rmt.c's kernel gives its bindings.

#ifndef MIECO_ASSOC_RMT_H
#define MIECO_ASSOC_RMT_H

#include "mieco_core.h"

void assoc_rmt_count(const double *v, int p, const double *t, int nt, int *k, double *e);
void assoc_rmt_eigenvalues(const double *v, int p, const double *t, int nt, const int *k, int cpus,
                           double **out);

// The unfolded spacings of n eigenvalues, without the *n_out outliers, rescaled
// to a mean of 1 (see ?assoc_rmt), into `s` (n): how many, or 0 when fewer than
// 11 eigenvalues are left, or they can't be unfolded (every one the same).
int  rmt_spacings(const double *ev, int n, int gaussian, double *s, int *n_out);

// Pearson's chi-square test of n spacings against the Poisson's distribution, or
// the GOE's: the statistic, its degrees of freedom and p-value.
void rmt_chisq(const double *s, int n, int goe, double out[3]);

// x rounded to a whole number, halves to the even one (R's round()).
double mi_round_even(double x);

#endif

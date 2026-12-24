// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/pcoa.c gives its binding.

#ifndef MIECO_PCOA_H
#define MIECO_PCOA_H

#include "mieco_core.h"

double pcoa_axes(const double *dist, int n, int k, int n_threads,
                 double *points, double *eig, double *res, int *steps_out,
                 int *converged_out);

// Negative eigenvalue corrections.
#define PCOA_LINGOES  1
#define PCOA_CAILLIEZ 2
double pcoa_correct(const double *dist, int n, int k, int correction,
                    int n_threads, double *points, double *eig, double *res,
                    int *steps_out, int *converged_out, double *constant_out,
                    int *checked_out);

#endif

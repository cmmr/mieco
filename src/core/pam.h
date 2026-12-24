// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/pam.c gives its binding.

#ifndef MIECO_PAM_H
#define MIECO_PAM_H

#include "mieco_core.h"

int    pam_cluster(const double *d, int n, int k, int n_threads, int *medoids,
                   int *clustering, double *objective);
void   silhouettes(const double *d, int n, const int *cl_in, int k,
                   int n_threads, double *out, int *nbr);
double calinski_harabasz(const double *d, int n, const int *cl, int k,
                         int form, const double *x, int p);

#endif

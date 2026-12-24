// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/phate.c gives its binding.

#ifndef MIECO_PHATE_H
#define MIECO_PHATE_H

#include "mieco_core.h"

// PHATE's potential distances, in stages that share the core's state: call
// phate_init(), phate_bandwidths(), phate_kernel(), phate_time() (only to
// choose the diffusion time) and phate_potential(), in this order.
//
// What phate_bandwidths() and phate_time() mi_alloc() is not used once they
// return (the latter n x n doubles), so a binding whose memory can be
// released before the call ends may release it then.
void   phate_init(const double *dist, int n, double alpha, double h);
void   phate_bandwidths(int k, int n_threads);
void   phate_kernel(int n_threads, int *membership);
int    phate_time(int t_max, int n_threads, double *entropy, int *vne_ok);
double phate_potential(int t, int n_threads, double *out);

#endif

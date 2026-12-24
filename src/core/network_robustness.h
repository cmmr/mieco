// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What network_robustness.c's kernel gives its bindings.

#ifndef MIECO_NETWORK_ROBUSTNESS_H
#define MIECO_NETWORK_ROBUSTNESS_H

#include "mieco_core.h"

void   network_natconn(const nw_graph_t *g, int binary, double out[2]);
double network_efficiency(const nw_graph_t *g, int hops, int cpus, double *without);
void   network_robustness(const nw_graph_t *g, const double *b, const int *k, int nf, const int *orders,
                          int draws, int seed, int cpus, double *surv, double *lcc, double *natc);

#endif

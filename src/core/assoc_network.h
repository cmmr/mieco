// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What assoc_network.c's kernel gives its bindings (nw_graph_t and
// nw_greedy_core(), which other kernels use, are in mieco_core.h).

#ifndef MIECO_ASSOC_NETWORK_H
#define MIECO_ASSOC_NETWORK_H

#include "mieco_core.h"

void   nw_graph_set(nw_graph_t *g, int n, int m, const int *from, const int *to, const double *val);
void   network_paths(const nw_graph_t *g, int cpus, double *bc, double *harm, double *dsum, int *reach);
int    network_greedy(const nw_graph_t *g, int *mem, double *q);
void   network_barrat(const nw_graph_t *g, double *cc);
double network_eigen(const nw_graph_t *g, double *ev);

#endif

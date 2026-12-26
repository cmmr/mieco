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

/* --- network_analyze.c: assoc_network()'s analysis --- */

// Each node's component, as the smallest node in it (from 0).
void network_components(int n, int m, const int *from, const int *to, int *comp);

// Zi-Pi (network_roles()): each node's within-module degree z-score and
// participation coefficient, and its role, 1 to 4 (0: no links). `cluster`
// from 1; each node of cluster 0 is a module of its own.
void network_roles(int n, int m, const int *from, const int *to, const double *w, const int *cluster,
                   const double *cutoffs, double *z, double *p, int *role);

// above_quantile(): which of `v` are above its quantile `q` by more than
// rounding.
void network_above(const double *v, int n, double q, int *above);

#define NW_GLOBAL 11
extern const char *const NW_GLOBAL_NAMES[NW_GLOBAL];
enum { NW_DEGREE, NW_BETWEENNESS, NW_CLOSENESS, NW_EIGENVECTOR, NW_WITHIN, NW_PARTICIPATION, NW_NUMBERS };

// Of n nodes and m edges of lengths d: a column of n for each of NW_NUMBERS;
// clusters, roles, hubs, and the largest component; and the whole network's
// properties. In: `greedy`, whether there are clusters; `hubs`, by which of the
// first four; cutoffs of the roles.
typedef struct {
  int           greedy, hubs[4], weighted_degree, cpus;
  double        hub_quantile, cutoffs[2], positive_fraction;
  double       *number[NW_NUMBERS];
  int          *cluster, *role, *hub, *in_lcc;
  double        global[NW_GLOBAL];
} nw_analysis_t;
void network_analyze(int n, int m, const int *from, const int *to, const double *d, nw_analysis_t *a);

#endif

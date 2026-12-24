// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What titan.c's kernel gives its bindings.

#ifndef MIECO_TITAN_H
#define MIECO_TITAN_H

#include "mieco_core.h"

// titan()'s results, in memory that its caller gives (n samples, D taxa,
// K = n - 2 ms + 1 splits, B bootstraps; matrices column-major).
typedef struct {
  int    *npres;   // D: samples present (taxa in fewer than 3 are left
                   //    out, with missing results).
  int    *order;   // n: the observed arrangement, 1-based samples along the
  double *x;       //    gradient, and its sorted values (n).
  double *iv;      // D x K profiles: IndVal, the group (1: left, 2: right),
  int    *grp;     //    z and p of each taxon at each split.
  double *z;
  double *p;
  int    *best;    // D: each taxon's change point (1-based split).
  double *bcp;     // D x B: the bootstraps' change points, and the groups,
  int    *bgrp;    //    z and p there.
  double *bz;
  double *bp;
  int    *ind;     // D: indicator group (0: not one; 1: z-; 2: z+).
  double *bsum;    // B x 4: positions of the bootstraps' sum(z-), sum(z+),
                   //    and filtered sum(z-) and sum(z+) maxima (missing
                   //    for a group without indicators).
} titan_result_t;

void titan(const da_table_t *tab, const double *grad, int ms, int total, int by_z,
           int split, const perm_source_t *ps, int seed, int n_perm, int n_boot,
           double alpha, double min_pur, double min_rel, double store_max,
           int n_threads, titan_result_t *res);

#endif

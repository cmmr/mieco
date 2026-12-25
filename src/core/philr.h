// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/philr.c gives its bindings (R's: src/r_philr.c).

#ifndef MIECO_PHILR_H
#define MIECO_PHILR_H

#include "mieco_core.h"

// See philr_tree(). ni values each; 2 ni for the edges.
typedef struct {
  int     ni;
  int    *c1, *c2, *orig, *ladder, *rung;
  int    *edge_par, *edge_chd;
  double *edge_len;
  double *blw, *md;
  int     n_poly, modified;
} philr_tree_t;

void philr_tree(const int *edge, int E, const double *elen, int n_tips,
                const int *tfeat, philr_tree_t *out);
void philr_stats(const ecomatrix_t *em, double pc, double *sx);
void philr_coords(
    ecomatrix_t *em, int margin, const int *c1, const int *c2, const int *col,
    const double *p, const double *f, double pc, int n_thr, double *out );

#endif

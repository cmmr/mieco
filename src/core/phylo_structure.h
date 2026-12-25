// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/phylo_structure.c gives its bindings (R's: src/r_phylo_structure.c).

#ifndef MIECO_PHYLO_STRUCTURE_H
#define MIECO_PHYLO_STRUCTURE_H

#include "mieco_core.h"

#define PS_NONE        0
#define PS_TAXA_LABELS 1
#define PS_RICHNESS    2
#define PS_FREQUENCY   3
#define PS_SAMPLE_POOL 4
#define PS_PHYLO_POOL  5
#define PS_IND_SWAP    6
#define PS_TRIAL_SWAP  7
#define PS_EXACT       8
#define PS_SUPPLIED    9

// A table by row, its non-zero values only.
typedef struct {
  int     n, D, nnz;   // rows, columns, values
  int    *pos, *idx;   // row i's values are val[pos[i] .. pos[i + 1] - 1]
  double *val;         //   of columns idx[..]
  int     smax;        // supplied tables: the most values in a row
} ps_table_t;

void phylo_structure_table(const ecomatrix_t *em, int T, ps_table_t *out);
void phylo_structure_supplied(const ecomatrix_t *sm, int T, int n, int n_draws,
                              ps_table_t *out);
int  phylo_structure(
    const ps_table_t *tab, const ps_table_t *sup,
    const int *epar, const int *echd, const double *elen, const double *dm, int T,
    int stat, int weighted, int model, int n_draws, int n_swaps, uint64_t seed,
    int n_threads, int *ntaxa, double *obs, double *mean, double *sd,
    double *rank, int *nused );

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What simper.c's kernel gives its bindings.

#ifndef MIECO_SIMPER_H
#define MIECO_SIMPER_H

#include "mieco_core.h"

// The normalized table: sample s's non-zero values are val[pos[s]] ..
// val[pos[s + 1] - 1], of the taxa otu[...].
typedef struct {
  int           n, p;   // Samples, taxa.
  const int    *pos, *otu;
  const double *val;
} simper_table_t;

void simper_table(ecomatrix_t *em, int norm, int n_threads, simper_table_t *tab);
void simper_means(const simper_table_t *tab, const int *grp, int g, double *tot, double *means);
void simper_pair(const simper_table_t *tab, const double *tot, int m, const int *idx,
                 const int *lab, const perm_source_t *ps, int n_perm, int n_threads,
                 double *S, double *ss, int *cnt);

#endif

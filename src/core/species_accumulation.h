// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/species_accumulation.c gives its bindings (R's: src/r_species_accumulation.c).

#ifndef MIECO_SPECIES_ACCUMULATION_H
#define MIECO_SPECIES_ACCUMULATION_H

#include "mieco_core.h"

const int *species_setup(const ecomatrix_t *em, const int *grp, int G);

// Columns of species_pool()'s result.
#define SP_COLS 14

void species_pool(int small, int bc, int cut, int n_threads, double *res);
void species_closed(int method, int cond, double *gamma, int n_threads,
                    double *rich, double *sd);

// The columns of species_random()'s result for a group of N samples.
int  species_random_cols(int mode, int min, int N);
void species_random(const int *perms, int n_perm, int seed, int mode, int first,
                    int min, int small, int bc, int cut, int n_threads,
                    double **out);

void species_summary(const double *x, int n, int c, const double *probs,
                     int n_threads, double *out);
void species_pooled(const ecomatrix_t *em, const int *grp, int G, double *x);

#endif

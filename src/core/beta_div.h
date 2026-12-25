// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/beta_div.c gives its bindings (R's: src/r_beta_div.c).

#ifndef MIECO_BETA_DIV_H
#define MIECO_BETA_DIV_H

#include "mieco_core.h"

#define BDIV_BHATTACHARYYA  1
#define BDIV_BRAY           2
#define BDIV_CANBERRA       3
#define BDIV_CHEBYSHEV      4
#define BDIV_CLARK          6
#define BDIV_DIVERGENCE     7
#define BDIV_EUCLIDEAN      8
#define BDIV_GOWER          9
#define BDIV_HAMMING       10
#define BDIV_HORN          11
#define BDIV_JACCARD       12
#define BDIV_JSD           13
#define BDIV_LORENTZIAN    14
#define BDIV_MANHATTAN     15
#define BDIV_MINKOWSKI     16
#define BDIV_MORISITA      17
#define BDIV_MOTYKA        18
#define BDIV_OCHIAI        19
#define BDIV_SOERGEL       20
#define BDIV_SORENSEN      21
#define BDIV_SQUARED_CHISQ 22
#define BDIV_SQUARED_CHORD 23
#define BDIV_WAVE_HEDGES   24

// Baselga's partition of beta diversity: one component of one family.
#define BDIV_SORENSEN_TURNOVER   25
#define BDIV_SORENSEN_NESTEDNESS 26
#define BDIV_JACCARD_TURNOVER    27
#define BDIV_JACCARD_NESTEDNESS  28
#define BDIV_BRAY_BALANCED       29
#define BDIV_BRAY_GRADIENT       30
#define BDIV_SOERGEL_BALANCED    31
#define BDIV_SOERGEL_GRADIENT    32

// The vegdist() metrics (plans/vegdist_metrics.md). Written from vegan's
// documentation, the papers and vegan's outputs only.
#define BDIV_KULCZYNSKI   33
#define BDIV_MOUNTFORD    34
#define BDIV_RAUP_CRICK   35
#define BDIV_BINOMIAL     36
#define BDIV_CHAO_JACCARD 37
#define BDIV_CAO          38
#define BDIV_MAHALANOBIS  39
#define BDIV_ALT_GOWER    40

// The families of beta_partition() and beta_partition_multi().
#define PART_SORENSEN 1
#define PART_JACCARD  2
#define PART_BRAY     3
#define PART_RUZICKA  4

void beta_div(
    int algorithm, ecomatrix_t *em, int norm, double pseudocount, int *pairs,
    int n_pairs_, int n_threads, double power, double *out );
void beta_partition(
    int index, ecomatrix_t *em, int norm, int *pairs, int n_pairs_,
    int n_threads, double *out_tu, double *out_ne, double *out_tot );
void beta_multi(
    int index, ecomatrix_t *em, int norm, int n_sites, int n_draws, int seed,
    int n_threads, double *out );

#endif

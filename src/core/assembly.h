// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/assembly.c gives its bindings (R's: src/r_assembly.c).

#ifndef MIECO_ASSEMBLY_H
#define MIECO_ASSEMBLY_H

#include "mieco_core.h"

// A table by sample, its non-zero values only.
typedef struct {
  int     n, D, nnz;
  int    *rpos, *ridx;
  double *rval;
} asm_csr_t;

// Pairs of samples, pi[p] < pj[p]; pd[p] their 0-based position in the
// distance triangle.
typedef struct {
  int     P;
  int    *pi, *pj;
  double *pd;      // positions as doubles (n_dist can pass 2^31)
} asm_pairs_t;

void assembly_table(const ecomatrix_t *em, asm_csr_t *x);
void assembly_whole(const asm_csr_t *x);
void assembly_pairs(const double *v, int P, int n, asm_pairs_t *pr);

void assembly_beta_phylo(
    const asm_csr_t *x, const asm_pairs_t *pr,
    const int *epar, const int *echd, const double *elen, const double *dm,
    int stat, int weighted, int n_draws, double seed_d, int n_threads,
    const int *perms, double *obs, double *mean, double *sd, int *used );

void assembly_raup_crick(
    const asm_csr_t *x, const asm_pairs_t *pr, int mode, int n_draws,
    double seed_d, int n_threads, const asm_csr_t *sup,
    double *obs, int *lt, int *eq, int *gt );

// What assembly_icamp() finds beside the pairs' importances: mi_alloc()'s
// memory.
typedef struct {
  int      n_groups, n_bins;   // G + 1, K (at least 1)
  double  *bins;       // n_groups x n_bins x 7: per group, then all pairs: sum
                       //   w, sum w by class (5), and the number of pairs
  // With detail, every slot (a pair and a bin that either sample holds):
  int64_t  n_slots;
  int     *pair, *bin;                       // 1-based
  double  *w;                                // the bin's weight in the pair
  double  *mpd_obs, *mpd_mean, *mpd_sd;
  int     *mpd_lt, *mpd_gt;
  double  *mpd_index;
  double  *bc_obs, *bc_mean;
  int     *bc_lt, *bc_gt;
  double  *bc_index;
  int     *cls;                              // 1 .. 5, or NA
} asm_icamp_t;

#define IC_NPROC 5     // processes: the columns of `imp`

void assembly_icamp(
    const asm_csr_t *x, const asm_pairs_t *pr, const int *bin,
    const int *epar, const int *echd, const double *elen, const double *dm,
    const int *pgroup, int index, const double *cuts, int n_draws,
    double seed_d, int n_threads, int detail, double *imp,
    asm_icamp_t *out );

#endif

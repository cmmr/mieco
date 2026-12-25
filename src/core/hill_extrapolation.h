// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/hill_extrapolation.c gives its bindings (R's: src/r_hill_extrapolation.c).

#ifndef MIECO_HILL_EXTRAPOLATION_H
#define MIECO_HILL_EXTRAPOLATION_H

#include "mieco_core.h"

// n assemblages: a table's samples, or groups of them (incidence data).
typedef struct {
  int           n;           // Assemblages.
  const int    *groups;      // Each sample's group, 0 .. n - 1; NULL: abundances.
  int          *size_pos;    // Assemblage s's sizes are size_depth[size_pos[s]
  double       *size_depth;  //   .. size_pos[s + 1] - 1], n_rows in all;
  int           n_rows;
  int          *cov_pos;     // its coverages cov_level[cov_pos[s] ..
  const double *cov_level;   //   cov_pos[s + 1] - 1], n_cov in all, each with
  double       *cov_given;   //   its value in cov_given.
  int           n_cov;
  const int    *need;        // 3: whether q = 0, 1, 2 is wanted.
  int           n_boot;
  uint64_t      seed;
  double      **boot;        // NULL, or each assemblage's replicate counts to
  const int    *boot_nrow;   //   use (boot_nrow[s] x n_boot at least; NULL if
                             //   they aren't numbers).
} hill_ext_in_t;

typedef struct {
  double *size;       // 4 x n_rows: q0, q1, q2, coverage
  double *cov_depth;  // n_cov: the depth of each coverage row
  double *cov;        // 4 x n_cov: q0, q1, q2, coverage reached
  double *asy;        // 3 x n
  double *info;       // 14 x n: N, U, S, Chat, f1 .. f10
  double *sd;         // hill_ext_n_sd() values, with n_boot > 0
  int    *val_pos;    // n + 1: assemblage s's values in sd
  double *cov_level;  // n_cov: the coverages used
} hill_ext_out_t;

// The number of standard deviations: 4 per size, 3 per coverage, 3 per
// assemblage.
static inline int hill_ext_n_sd (const hill_ext_in_t *in) {
  return 4 * (in->size_pos[in->n] - in->size_pos[0]) +
         3 * (in->cov_pos[in->n] - in->cov_pos[0]) + 3 * in->n;
}

void hill_ext(ecomatrix_t *em, const hill_ext_in_t *in, int n_threads,
              const hill_ext_out_t *out);

#endif

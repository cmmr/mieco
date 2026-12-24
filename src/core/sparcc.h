// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What sparcc.c's kernel gives its bindings.

#ifndef MIECO_SPARCC_H
#define MIECO_SPARCC_H

#include "mieco_core.h"

// Why a draw's exclusion loop stopped.
#define SP_STOP_MAX       1  // max_exclusions made
#define SP_STOP_THRESHOLD 2  // no pair left above the threshold
#define SP_STOP_THREE     3  // fewer than 4 components left
#define SP_STOP_SINGULAR  4  // the next exclusion made M singular (undone)

// sparcc()'s results, in memory that its caller gives (D features, P = D
// (D - 1) / 2 pairs, packed as a `dist`; Kmax at most P).
typedef struct {
  double *rho;             // P: medians over the draws.
  double *variances;       // D: each feature's median over the draws.
  double *p_value;         // P, with B > 0.
  int     n_nonpos;        // Variances not above 0, over features and
  int     n_draws_nonpos;  //   draws, and the draws that had any.
  double *draw_variances;  // D x n_draws.
  int    *n_exclusions;    // n_draws.
  int    *stop;            // n_draws: SP_STOP_*.
  // With `details`:
  double *draw_rho;        // n_draws x P.
  int    *exclusions;      // max(Kmax, 1) x n_draws: 1-based packed pairs.
  double *null_rho;        // P x B, with B > 0: the null datasets' medians.
} sparcc_result_t;

void sparcc(const ecomatrix_t *em, int n_draws, int Kmax, double thresh, int B, int seed,
            const double *given, size_t block, int details, int n_thr, sparcc_result_t *res);

#endif

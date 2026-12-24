// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/rpca.c gives its binding.

#ifndef MIECO_RPCA_H
#define MIECO_RPCA_H

#include "mieco_core.h"

// Largest rank. Re-fitting S takes time in proportion to r^4 per sample.
#define RPCA_MAX_K      10

// A filtered table of robust clr values, as CSR: row k's observed entries
// are rpos[k] .. rpos[k + 1] - 1.
typedef struct {
  int     n, m;       // Samples and features kept.
  int     r;          // The rank asked for, or the most the table allows.
  int    *rpos, *ridx;
  double *rval;
  int    *samples;    // n: the kept samples (0-based),
  int    *features;   // m: and features.
  int     n_single;   // Samples dropped for having a single non-zero feature
  int    *single;     //   (0-based).
} rpca_table_t;

void rpca_table(ecomatrix_t *em, int k_req, double msc, double mfc, double mff,
                int n_threads, rpca_table_t *tab);

typedef struct {
  int     n, m, r;
  double *scores;     // n x r (u * s), column-major.
  double *loadings;   // m x r (v), column-major.
  double *eig;        // r: s^2, largest first.
  int     n_iters;
  double *cost;       // n_iters + 1: the fit error after each iteration.
  double *u, *v;      // OptSpace's factors, row-major (n x r, m x r),
  double  s[RPCA_MAX_K * RPCA_MAX_K];  // r x r, row-major,
  double *u0, *v0;    //   and the ones it started from (or NULL).
  double  ss;         // The robust clr values' sum of squares.
  int     lz_steps, lz_conv;
  int     n_threads;  // The most threads a pass over the table takes.
} rpca_fit_t;

void rpca_fit(int n, int m, int *rpos, int *ridx, double *rval, int r,
              int max_iter, double tol, int debug, double step, int n_threads,
              const char *no_var, rpca_fit_t *fit);

void rpca_dists(const double *U, int n, int r, int n_threads, double *out);

#endif

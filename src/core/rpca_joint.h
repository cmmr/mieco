// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/rpca_joint.c gives its binding.

#ifndef MIECO_RPCA_JOINT_H
#define MIECO_RPCA_JOINT_H

#include "mieco_core.h"

#define RJ_MAX_K       10

// One table, filtered.
typedef struct {
  int     n, m;         // Samples and features kept.
  int    *samples;      // n: the kept samples (0-based positions in `rows`),
  int    *features;     // m: and features (0-based).
  int     n_single;     // Samples dropped for having a single non-zero
  int    *single;       //   feature (positions in `rows`).
  int    *rpos, *ridx;  // Its values, if asked for (else NULL): row k's
  double *rval;         //   entries at rpos[k] .. rpos[k + 1] - 1.
} rj_table_t;

void rpca_joint_table(ecomatrix_t *em, const int *rows, int N, const int *cols,
                      double msc, double mfc, double mff, int want_rclr,
                      int n_threads, rj_table_t *tab);

// A table of values as CSR: n rows, m columns.
typedef struct {
  int           n, m;
  const int    *rpos, *ridx;
  const double *rval;
} rj_in_t;

void rj_rows(const rj_in_t *t, const int *which, int n_which, int off,
             int **rpos, int **ridx, double **rval);

typedef struct {
  // The caller's buffers, for n_all samples, m features (the tables'
  // stacked) and T tables. Matrices are column-major.
  double *scores;       // n_all x r: u * s for training samples; gemelli's
                        //   projection times s for test samples.
  double *loadings;     // m x r (v)
  double *eig;          // r: s^2
  double *cv, *cv_sd;   // max_iter: the cross-validation error's mean and sd
                        //   over the tables after each iteration.
  double *cv_tables;    // T x max_iter: each table's.

  // Set by rpca_joint_fit(). Matrices are row-major.
  int     n;            // Training samples.
  double *u, *v;        // OptSpace's factors (n x r, m x r),
  double  s[RJ_MAX_K * RJ_MAX_K];   // r x r;
  double *u0, *v0;      //   those it started from (with `debug`, else NULL),
  double  s0[RJ_MAX_K * RJ_MAX_K];
  double  sv0[RJ_MAX_K];  // r: the stack's singular values, largest first.
  double *gemelli;      // n_all x r: every sample in gemelli's units.
  double  sv[RJ_MAX_K]; // r: gemelli's singular values s.
  double  ss;           // The training values' sum of squares.
  int     lz_steps, lz_conv;
  int     n_threads;    // The most threads a pass over the stack takes.
} rj_fit_t;

void rpca_joint_fit(const rj_in_t *in, int T, const int *is_test, int n_all,
                    int r, int max_iter, double step, int debug, int n_threads,
                    rj_fit_t *res);

#endif

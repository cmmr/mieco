// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What spiec_easi.c's kernel gives its bindings.

#ifndef MIECO_SPIEC_EASI_H
#define MIECO_SPIEC_EASI_H

#include "mieco_core.h"

#define SE_GLASSO 0
#define SE_MB     1

typedef struct {
  int           n, D;
  const double *Z;          // n x D clr values.
  int           L;
  const double *lambda;     // The path (decreasing).
  int           B, m;       // Subsamples, and their size:
  const int    *subs;       //   m x B 0-based sample indices, or NULL to
  int           seed;       //   draw them with PCG from `seed`.
  int           estimator;  // SE_GLASSO or SE_MB.
  int           rule_and, pen_diag, max_iter;
  double        tol;
  double        cap;        // StARS's cap: stop after the first lambda whose
                            //   monotonized instability is above it (unless
  int           full;       //   `full`: fit the whole path, for the tests).
  double        state_bytes;  // The most memory for the subsamples' saved
                              //   states, to run by rounds.
  int           n_threads;
} spiec_easi_args_t;

typedef struct {
  int *counts;       // npairs x L edge counts (the caller's memory, as are
  int *subsamples;   // m x B                    the next two)
  int *nonconv;      // L: fits that hit max_iter at each lambda.
  int  n_fit;        // The lambdas fitted on every subsample; counts and
                     //   nonconv are 0 after them.
  int  stop;         // 0: the end of the path, 1: the cap, 2: a fit failed
                     //   at lambda n_fit + 1.
  int  fail;         // 1: memory.
} spiec_easi_result_t;

double spiec_easi_lambda_max(int n, int D, const double *Z, int *n_const);
void   spiec_easi_path(double lmax, double ratio, int L, double *lp);
void   spiec_easi_stars(const spiec_easi_args_t *arg, spiec_easi_result_t *res);
int    spiec_easi_fit(int n, int D, const double *Z, const double *lambda, int L, int estimator,
                      int rule_and, int pen_diag, int max_iter, double tol, double *wt, int *constant,
                      int *nonconv, double *path, double *cov);

int    spiec_easi_glasso(int D, const double *S, double alpha, int pen_diag, int max_iter, double tol,
                         double enet_tol, const double *cov_init, double *cov, double *prec, int *n_nonconv);
void   spiec_easi_lasso_gram(int p, const double *Q, const double *q, double y_norm2, double alpha,
                             int max_iter, double tol, double *w);

#endif

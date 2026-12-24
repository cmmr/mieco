// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/ctf.c gives its binding.

#ifndef MIECO_CTF_H
#define MIECO_CTF_H

#include "mieco_core.h"

#define CTF_MAX_K       10

typedef struct {
  double *lambda;       // R eigenvalues, and the factors (row-major: I x R,
  double *A, *B, *C;    //   J x R, K x R), in the order they were found in;
  int    *ord;          //   ord: R, the components by decreasing eigenvalue.
  double *scores;       // I x R and J x R, column-major, of the PCA of
  double *loadings;     //   A diag(lambda) B',
  double *eig;          //   with eig (s^2, largest first).
  int     n_iters;      // The ALS iterations run,
  double *cost;         //   and the relative error after each.
  int     n_threads;    // The most threads a pass takes.
  double *lambda0;      // With `debug` (else NULL): the power method's
  double *A0, *B0, *C0; //   eigenvalues and factors.
} ctf_fit_t;

void ctf_fit(const int *ei, const int *ej, const int *ek, const double *ev,
             int nnz, int I, int J, int K, int R, int max_iters, int max_pit,
             int n_starts, double tol, int debug, int n_threads,
             ctf_fit_t *res);

#endif

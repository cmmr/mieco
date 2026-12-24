// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/tsne.c gives its binding.

#ifndef MIECO_TSNE_H
#define MIECO_TSNE_H

#include "mieco_core.h"

// A sparse P, by rows, with 0-based columns.
typedef struct {
  int    *ptr;   // n + 1
  int    *col;   // ptr[n]
  double *val;   // ptr[n]
} tsne_csr_t;

void tsne_p(const double *dist, int n, double perplexity, int K, int f32,
            double scale, int n_threads, double *dense, tsne_csr_t *sp);

typedef struct {
  int    n, k;
  int    max_iters;
  int    exag_iter;     // Exaggeration iterations.
  int    n_threads;
  int    n_iter_check;  // Iterations between checks.
  int    no_progress;   // Iterations without progress.
  int    center;        // Center the result?
  int    start;         // 0: `init` as given; 1: `init` scaled so that its
                        //   first column has standard deviation 1e-4 (the
                        //   PCoA start); 2: random, from the seed.
  int    seed;
  double theta;
  double exaggeration;  // Early exaggeration.
  double lr;            // Learning rate.
  double min_grad;      // Min gradient norm.
  double momentum[2];   // Early phase, late phase.
} tsne_opts_t;

typedef struct {
  double *points;       // The caller's, n x k: the final embedding,
  double *grad;         //   and the gradient there (without exaggeration).
  double  kl;           // Its KL divergence.
  int     n_iter;       // Iterations run.
  int     diverged;     // Did the layout diverge? (A coordinate became NaN or
                        //   beyond +-1e100; the run stops then.)
} tsne_result_t;

// With P from tsne_p(): `dense` (the exact gradient), or, if that is NULL,
// `sp` (Barnes-Hut; k <= 3). init: n x k, column-major, or NULL when
// start = 2. With max_iters = 0, the results are the start's KL divergence
// and gradient, which the tests compare with scikit-learn's.
void tsne_run(const tsne_opts_t *o, const double *dense, const tsne_csr_t *sp,
              const double *init, tsne_result_t *res);

#endif

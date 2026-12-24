// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/umap.c gives its binding.

#ifndef MIECO_UMAP_H
#define MIECO_UMAP_H

#include "mieco_core.h"

// The symmetric fuzzy graph, by rows (0-based p and j).
typedef struct {
  int    *p, *j;         // n + 1; p[n]
  double *x;             // p[n]
  int     n_failures;    // Points whose search for sigma failed.
  int     n_components;  // Connected components.
} umap_graph_t;

void umap_graph(const double *dist, int n, int k, double local_connectivity,
                double bandwidth, double set_op_mix_ratio, int n_threads,
                int *idx_out, double *ndist, double *sigma, double *rho,
                umap_graph_t *g);

int  umap_spectral(const int *p, const int *j, const double *x, int n, int nev,
                   int n_threads, double *vec, double *val);

void umap_sgd(const int *gp, const int *gj, const double *gx, int n,
              const double *init, int ndim, int n_epochs, float a, float b,
              float gamma, const double *opt, int seed, const double *given,
              int n_threads, double *res);
void largevis_sgd(const int *gp, const int *gj, const double *gx, int n,
                  const double *init, int ndim, int n_epochs, float gamma,
                  const double *opt, int seed, const double *given,
                  int n_threads, double *res);

void umap_scale(const double *x, int n, int k, double sdev, double *res);
void umap_rand(ptrdiff_t len, int kind, int seed, double *res);
void umap_ab(double spread, double min_dist, double *a_out, double *b_out);

#endif

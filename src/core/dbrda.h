// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/dbrda.c gives its binding.

#ifndef MIECO_DBRDA_H
#define MIECO_DBRDA_H

#include "mieco_core.h"

// The design: its columns centred (Xc), and orthonormalized in order into
// Q = [Qz, Qx], without the aliased ones. The first nz of the p columns are
// conditions, the rest constraints.
typedef struct {
  int     n, p, nz;
  int     rz, rx, rq;  // Kept condition / constraint columns.
  double *Xc, *Q;      // n x p, n x rq.
  int    *kept;        // p: 1 if not aliased.
  const double *w;     // cca(): sqrt(r), the square roots of the
                       // row weights (summing to 1), or NULL.
} cord_design_t;

// A constrained ordination. The arrays are mi_alloc()'d.
typedef struct {
  int     n, m;         // Samples; axes, constrained and not.
  double *scores;       // n x m: wa scores for constrained axes, unit
                        //   eigenvectors for unconstrained ones.
  double *eig;          // m eigenvalues, times adj.
  int     n_con;        // How many of the m axes are constrained.
  int     n_con_eig;
  double *con_eig;      // All non-zero constrained eigenvalues.
  double  total, conditional, constrained;  // Inertia.
  int     p;
  int    *kept;         // p: per design column, 1 if not aliased.
  int     n_biplot;     // Kept constraint columns.
  double *biplot;       // n_biplot x n_con.
  int     n_u;          // Positive constrained axes.
  double *u;            // n x n_u unit eigenvectors (lc scores, unscaled).
  int     steps, converged;
  double  real;         // trace(G+) times adj (= total for G).
  double  imaginary;    // The sum of G's negative eigenvalues times adj, for
                        //   capscale() (else 0).
  int     dense;        // 1 if G+ was found by a full eigendecomposition (G
                        //   had a negative one).
} cord_result_t;

void dbrda_solve(const double *dist, int n, const double *x, int p, int nz,
                 int k, double adj, int positive, int n_threads,
                 cord_result_t *res);

void rda_solve(const pca_table_t *tbl, double trace_g, const double *x, int px,
               int nz, int k, int n_threads, cord_result_t *res);
void rda_loadings(const pca_table_t *tbl, const cord_result_t *res,
                  int n_threads, double *loadings);

void cca_solve(double trace_g, int n, const double *x, int px, int nz, int k,
               int n_threads, cord_design_t *des, cord_result_t *res);
void cca_loadings(const cord_result_t *res, double *loadings);
void cca_perms(const cord_design_t *des, const double *x, int fixed,
               perm_source_t *ps, int n_perm, double *inertia, double *cond);

double *cord_center(const double *x, int n, int m);
double  cord_cross_dist(const double *dist, const double *Xc, int n, int m,
                        int block, int n_threads, double *cross);
void    cord_cross_table(const pca_table_t *tbl, const double *Xc, int n,
                         int m, int block, int n_threads, double *cross);

#endif

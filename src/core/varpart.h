// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Variance partitioning (varpart(), varpart_hierarchical(), forward_select()):
// what varpart.c's kernel gives its bindings. A union of sets of explanatory
// variables is a bit mask, 1 .. 2^k - 1.

#ifndef MIECO_VARPART_H
#define MIECO_VARPART_H

#include "mieco_core.h"

// The inertia that the `nc` columns `cols` (from 0) of the centred design X
// (n x m) explain, trace(Q' B Q) for an orthonormal basis Q of them, from the
// cross products X' B X (m x m). `kept` (nc) gets the columns of the basis.
// Returns its rank.
int  vp_inertia(const double *X, int n, int m, const int *cols, int nc, const double *cross, double *inertia, int *kept);

// The same of every union of k sets (`owner`: each column's set, from 0), for
// q matrices of cross products side by side (m^2 x q): `inertia` is
// (2^k - 1) x q, and `rank` each union's. M: vp_reduce()'s, `rows` x m.
void vp_unions(const double *M, int rows, int m, const int *owner, int k, const double *cross, int q, double *inertia, int *rank);

// The R of a QR decomposition of X without pivoting (min(n, m) x m), whose
// columns have the lengths and inner products of X's. Returns its rows.
int  vp_reduce(const double *X, int n, int m, double *M);

// Ezekiel's adjusted R-squared of a model of `rank` columns; NA without
// residual degrees of freedom.
double vp_adjusted(double r2, int n, int rank);

// The fraction that exactly the sets of each union share, and each set's
// importance: the sum of its fractions, each divided among those that share
// it. `v` and `out` have q columns: of 2^k - 1 rows, and of k.
void vp_commonality(const double *v, int k, int q, double *out);
void vp_individual(const double *comm, int k, int q, double *out);

#endif

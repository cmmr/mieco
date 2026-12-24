// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What wilcox_dist.c's kernel gives its bindings.

#ifndef MIECO_WILCOX_DIST_H
#define MIECO_WILCOX_DIST_H

#include "mieco_core.h"

int  wilcox_dist_max(int np, const int *M, const int *Nn);
void wilcox_dist_total(int np, const int *M, const int *Nn, int N, double **out);
int  signrank_dist_max(int np, const int *N);
void signrank_dist(int np, const int *N, int nmax, double **out);

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What secom.c's kernel gives its bindings.

#ifndef MIECO_SECOM_H
#define MIECO_SECOM_H

#include "mieco_core.h"

#define SC_PEARSON  0
#define SC_SPEARMAN 1
#define SC_DCOR     2

int  secom_bias(ecomatrix_t *eb, double *sb);
void secom_logs(ecomatrix_t *em, double pc, double *y);
int  secom_correct(int n, const double *sb, double *yf, double *wf, double *cs,
                   double *srt, double *xs, double *ys);
void secom_winsorise(int n, double *wf, const double *srt, int m, double p1, double p2);

void secom_assoc(int n, int D, const double *w, int kind, int perms, int seed, int n_thr,
                 double *r, int *np, int *hits);
void secom_cv(int n, int D, const double *w, int kind, const double *grid, int T,
              const int *splits, int ns, int n1, int seed_, int n_thr, double *loss, int *spl);
void secom_perms(int m, int np, int seed, int pair, int *p);

#endif

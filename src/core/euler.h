// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/euler.c gives its bindings (R's: src/r_euler.c).

#ifndef MIECO_EULER_H
#define MIECO_EULER_H

#include "mieco_core.h"

int    euler_n_sets(int m);
double euler_fit(const double *want, int m, int ellipse, const double *venn,
                 int n_starts, int loss, double *mat);
void   euler_shape_areas(const double *shapes, int k, double *out);
void   euler_place(const double *shapes, int k, const int *masks, int n,
                   const double *half_w, const double *half_h, double *res);

#endif

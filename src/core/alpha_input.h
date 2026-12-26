// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The input of the tests of alpha diversity (alpha_group_input(),
// R/alpha_tests.r): `x`, values of the samples, and `groups`.

#ifndef MIECO_ALPHA_INPUT_H
#define MIECO_ALPHA_INPUT_H

#include "frame_data.h"

// `x` (alpha_values()): n x m numbers, NaN where one is not finite.
typedef struct {
  int                 n, m;
  double             *x;
  const char        **metrics;
  const char *const  *samples;   // Or NULL.
} mi_alpha_x_t;
void mi_alpha_values(const mi_frame_t *f, mi_alpha_x_t *v);

// A warning of each metric with missing values; and the default title of a
// result: "Linear Model of Shannon Diversity Index".
void        mi_alpha_missing(const mi_alpha_x_t *x);
const char *mi_alpha_title(const char *name, const char *const *metrics, int m);

// The values and their groups, or numbers (`categorical` 0), and those of one
// more argument, `extra` ("subjects", "strata"; NULL: none), of the samples
// without a missing value; with a warning of each metric that has some.
typedef struct {
  mi_alpha_x_t   x;
  mi_factor_t    g;
  const double  *y;         // Or numbers, of a correlation.
  const char    *column;    // The groups' column of `data`, or NULL.
  mi_factor_t    extra;     // `subjects` or `strata`.
} mi_alpha_input_t;
void mi_alpha_input(mi_frame_t *f, const char *extra, int categorical, mi_alpha_input_t *in);

#endif

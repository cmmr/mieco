// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The input of the tests of features (da_input(), R/da_tests.r): `counts` and
// the arguments that they share. In call_da_tests.c.

#ifndef MIECO_DA_INPUT_H
#define MIECO_DA_INPUT_H

#include "frame_data.h"

typedef struct {
  int            D, n;
  const char   **features;   // Their names, or numbers.
  const mi_node *samples;    // Their names, or NULL.
  double         alpha;
  double         conf_level; // NaN for a function without it.
  const char    *p_adjust;
} mi_da_input_t;

// da_input(): the arguments, checked in its order, and the samples with a
// missing value left out. The norm is mi_frame_norm()'s, where that was called.
void mi_da_input(mi_frame_t *f, mi_da_input_t *in);

// da_source(): the normalized table, by feature.
void mi_da_source(const mi_frame_t *f, const mi_da_input_t *in, ysrc_t *src);

#endif

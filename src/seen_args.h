// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// For a function of one to four numbers evaluated at each of many arguments
// (core_math.c, core_stats.c): where the same ones came before. Thousands of
// features often share their degrees of freedom, and so a quantile of t,
// which takes 2 microseconds.

#ifndef MIECO_SEEN_ARGS_H
#define MIECO_SEEN_ARGS_H

#include "mieco.h"

#define SEEN_SLOTS 256

typedef struct {
  R_xlen_t at[SEEN_SLOTS];         // 1 + the last element of each slot; 0: none.
  double   args[SEEN_SLOTS][4];
} seen_t;

// The element, before element i, that had these arguments (bit for bit), or
// -1: not one of the last few hundred others.
static inline R_xlen_t seen_args (seen_t *s, const double *args, int n, R_xlen_t i) {
  uint64_t h = 0;
  for (int k = 0; k < n; k++) {
    uint64_t b;
    memcpy(&b, &args[k], sizeof b);
    h = (h ^ b) * 0x9e3779b97f4a7c15u;
    h ^= h >> 32;
  }
  int j = (int) (h % SEEN_SLOTS);
  if (s->at[j] && memcmp(s->args[j], args, (size_t) n * sizeof(double)) == 0) return s->at[j] - 1;
  s->at[j] = i + 1;
  memcpy(s->args[j], args, (size_t) n * sizeof(double));
  return -1;
}

#endif

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/size_factors.c gives its bindings (R's: src/r_size_factors.c).

#ifndef MIECO_SIZE_FACTORS_H
#define MIECO_SIZE_FACTORS_H

#include "mieco_core.h"

// sf_compute(), tmm_factors() and sf_info_t are in mieco_core.h.

// How an error names a sample: `fn` gives sample s's name, or NULL if it has
// none, and then, as without `fn`, its position is given. A binding calls
// this once, as it loads (R's: init_r_hooks(), src/r_hooks.c).
void sf_set_sample_name(const char *(*fn)(const ecomatrix_t *em, int s));

#endif

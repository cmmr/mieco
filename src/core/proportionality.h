// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What proportionality.c's kernel gives its bindings.

#ifndef MIECO_PROPORTIONALITY_H
#define MIECO_PROPORTIONALITY_H

#include "mieco_core.h"

#define PROP_VLR   1
#define PROP_RHO_P 2
#define PROP_PHI_S 3
#define PROP_VARIATION 4   // vlr, plus each feature's mean log (variation_array())

void proportionality(const ecomatrix_t *em, int method, double pc, const int *ref, int n_ref,
                     const int *keep, int K, int n_thr, double *means, double *out);

#endif

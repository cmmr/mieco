// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/ecotree.c gives its bindings (R's: src/r_ecotree.c).

#ifndef MIECO_ECOTREE_H
#define MIECO_ECOTREE_H

#include "mieco_core.h"

ecotree_t* ecotree_build(const int *edge_mtx, int n_edges, double *edge_lengths, int n_internal);

#endif

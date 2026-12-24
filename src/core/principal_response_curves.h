// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/principal_response_curves.c gives its binding.

#ifndef MIECO_PRINCIPAL_RESPONSE_CURVES_H
#define MIECO_PRINCIPAL_RESPONSE_CURVES_H

#include "mieco_core.h"

double prc_perm(const pca_table_t *tbl, const double *x, int m,
                const double *qz, int pz, const perm_source_t *ps, int n_perm,
                int n_threads, double *out);

#endif

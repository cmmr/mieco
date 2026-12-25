// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/phylo_signal.c gives its bindings (R's: src/r_phylo_signal.c).

#ifndef MIECO_PHYLO_SIGNAL_H
#define MIECO_PHYLO_SIGNAL_H

#include "mieco_core.h"

void ps_optima(const ecomatrix_t *em, const double *env, int k, double *opt, double *w);
void patristic(int T, const int *epar, const int *echd, const double *elen,
               int cpus, double *out);

#endif

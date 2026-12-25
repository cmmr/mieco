// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/select.c gives the other kernels.

#ifndef MIECO_SELECT_H
#define MIECO_SELECT_H

// Reorders x (n values) so that x[k] is the one that a full sort would put
// there (0 <= k < n), with none larger before it and none smaller after it.
void select_kth(double *x, int n, int k);

// Sorts x (n values) in increasing order, NaNs (NA among them) last.
void sort_values(double *x, int n);

#endif

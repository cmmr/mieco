// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/cca.c.

#include "mieco.h"
#include "cca.h"


//======================================================
// Reads the table, checks it, and sets up the products.
// Returns the total inertia, or -1 if some samples have
// no observations: then empty[i] is 1 for each of them
// (*n_out is set either way).
//======================================================
double cca_table_init(
    SEXP sexp_counts, SEXP sexp_margin, int n_threads, int *n_out,
    int *p_out, int **empty ) {
  double *down;
  return cca_table_init_down(sexp_counts, sexp_margin, n_threads, n_out, p_out, empty, 0, &down);
}


// The same, for dca(), with the downweighting of rare
// features (see cca_table_set()).
double cca_table_init_down(
    SEXP sexp_counts, SEXP sexp_margin, int n_threads, int *n_out,
    int *p_out, int **empty, int downweight, double **down ) {

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  return cca_table_set(em, n_threads, n_out, p_out, empty, downweight, down);
}

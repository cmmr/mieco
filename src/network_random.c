// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/network_random.c.

#include "mieco.h"
#include "network_random.h"


//======================================================
// R interface.
//
// n:        nodes (each with an edge).
// from, to: the m edges, 0-based, no loops or duplicates.
// model:    0 rewire, 1 G(n, m).
// n_random: random graphs.
// n_swaps:  iterations per edge (rewire).
// connected: logical (rewire).
// seed, cpus.
// edges:    logical: also return each graph's edges.
//
// Returns list(props, edges): props a (1 + n_random) x 4
// matrix (modularity, clustering, transitivity, path
// length), row 1 the observed graph's; edges NULL or a
// list of m x 2 integer matrices (1-based), the observed
// graph's first.
//======================================================
SEXP C_network_random(SEXP sexp_n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_model,
                      SEXP sexp_nrand, SEXP sexp_swaps, SEXP sexp_connected,
                      SEXP sexp_seed, SEXP sexp_cpus, SEXP sexp_edges) {

  int n     = asInteger(sexp_n);
  int m     = LENGTH(sexp_from);
  int nrand = asInteger(sexp_nrand);
  int cpus  = asInteger(sexp_cpus);
  if (n < 2 || m < 1 || LENGTH(sexp_to) != m || nrand < 0 || cpus < 1)
    error("Invalid arguments to C_network_random()."); // # nocov

  int  graphs = nrand + 1;
  SEXP res    = PROTECT(allocVector(VECSXP, 2));
  SEXP props  = PROTECT(allocMatrix(REALSXP, graphs, 4));
  SET_VECTOR_ELT(res, 0, props);

  int **edges = NULL;
  if (asLogical(sexp_edges)) {
    SEXP el = PROTECT(allocVector(VECSXP, graphs));
    SET_VECTOR_ELT(res, 1, el);
    UNPROTECT(1);
    edges = (int **) R_alloc((size_t) graphs, sizeof(int *));
    for (int b = 0; b < graphs; b++) {
      SEXP mb = allocMatrix(INTSXP, m, 2);
      SET_VECTOR_ELT(el, b, mb);
      edges[b] = INTEGER(mb);
    }
  }

  network_random(
    n, m, INTEGER(sexp_from), INTEGER(sexp_to), asInteger(sexp_model), nrand,
    asInteger(sexp_swaps), asLogical(sexp_connected), asInteger(sexp_seed), cpus,
    REAL(props), edges );

  UNPROTECT(2);
  return res;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/assoc_network.c.

#include "mieco.h"
#include "assoc_network.h"


//------------------------------------------------------
// A graph (nw_graph_t) from its edges' 0-based ends and
// values: see nw_graph_set().
//------------------------------------------------------
void nw_build(nw_graph_t *g, int n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_val) {

  int m = LENGTH(sexp_from);
  if (LENGTH(sexp_to) != m || LENGTH(sexp_val) != m)
    error("Invalid arguments to the network functions."); // # nocov

  nw_graph_set(g, n, m, INTEGER(sexp_from), INTEGER(sexp_to), REAL(sexp_val));
}


//======================================================
// R interface.
//
// n:     nodes.
// from, to: 0-based ends of each edge (integer).
// len:   each edge's length (double, positive).
// cpus:  threads.
//
// Returns list(betweenness, harmonic, dist_sum, reached).
// betweenness is Brandes' sum over ordered pairs, halved
// (each unordered pair once), not normalised.
//======================================================
SEXP C_network_paths(SEXP sexp_n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_len, SEXP sexp_cpus) {

  int n    = asInteger(sexp_n);
  int cpus = asInteger(sexp_cpus);
  if (n < 1 || cpus < 1) error("Invalid arguments to C_network_paths()."); // # nocov

  nw_graph_t g;
  nw_build(&g, n, sexp_from, sexp_to, sexp_len);

  SEXP res = PROTECT(allocVector(VECSXP, 4));
  SEXP sb  = PROTECT(allocVector(REALSXP, n)); SET_VECTOR_ELT(res, 0, sb);
  SEXP sh  = PROTECT(allocVector(REALSXP, n)); SET_VECTOR_ELT(res, 1, sh);
  SEXP sd  = PROTECT(allocVector(REALSXP, n)); SET_VECTOR_ELT(res, 2, sd);
  SEXP sr  = PROTECT(allocVector(INTSXP,  n)); SET_VECTOR_ELT(res, 3, sr);

  network_paths(&g, cpus, REAL(sb), REAL(sh), REAL(sd), INTEGER(sr));

  UNPROTECT(5);
  return res;
}


//======================================================
// R interface to network_greedy(): n, from, to (0-based),
// w (positive). Returns list(membership (0-based, by
// smallest member), modularity of each step, from 0
// merges).
//======================================================
SEXP C_network_greedy(SEXP sexp_n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_w) {

  int n = asInteger(sexp_n);
  if (n < 1) error("Invalid arguments to C_network_greedy()."); // # nocov

  nw_graph_t g;
  nw_build(&g, n, sexp_from, sexp_to, sexp_w);

  SEXP res  = PROTECT(allocVector(VECSXP, 2));
  SEXP smem = PROTECT(allocVector(INTSXP, n));
  SET_VECTOR_ELT(res, 0, smem);

  double *q     = (double *) R_alloc((size_t) n, sizeof(double));
  int     steps = network_greedy(&g, INTEGER(smem), q);

  SEXP sq = PROTECT(allocVector(REALSXP, steps + 1));
  for (int t = 0; t <= steps; t++) REAL(sq)[t] = q[t];
  SET_VECTOR_ELT(res, 1, sq);

  UNPROTECT(3);
  return res;
}


//======================================================
// Barrat's weighted local clustering coefficient: n, from,
// to (0-based), w. Returns C (n).
//======================================================
SEXP C_network_barrat(SEXP sexp_n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_w) {

  int n = asInteger(sexp_n);
  if (n < 1) error("Invalid arguments to C_network_barrat()."); // # nocov

  nw_graph_t g;
  nw_build(&g, n, sexp_from, sexp_to, sexp_w);

  SEXP res = PROTECT(allocVector(REALSXP, n));
  network_barrat(&g, REAL(res));

  UNPROTECT(1);
  return res;
}


//======================================================
// The leading eigenvector of the weighted adjacency matrix
// of a connected graph, scaled to a largest value of 1, with
// its eigenvalue as attribute "value": n, from, to (0-based),
// w, cpus.
//======================================================
SEXP C_network_eigen(SEXP sexp_n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_w, SEXP sexp_cpus) {

  int n    = asInteger(sexp_n);
  int cpus = asInteger(sexp_cpus);
  if (n < 1 || cpus < 1) error("Invalid arguments to C_network_eigen()."); // # nocov

  nw_graph_t g;
  nw_build(&g, n, sexp_from, sexp_to, sexp_w);

  SEXP   res = PROTECT(allocVector(REALSXP, n));
  double val = network_eigen(&g, REAL(res));

  SEXP sval = PROTECT(ScalarReal(val));
  setAttrib(res, install("value"), sval);
  UNPROTECT(2);
  return res;
}

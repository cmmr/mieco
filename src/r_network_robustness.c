// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/network_robustness.c.

#include "mieco.h"
#include "network_robustness.h"


//======================================================
// R interface: n, from, to (0-based), w (weights),
// binary (logical). Returns c(natural connectivity,
// normalised), over all n nodes, of the adjacency matrix
// with 1 on its diagonal (NetCoMi's).
//======================================================
SEXP C_network_natconn(SEXP sexp_n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_w, SEXP sexp_binary) {

  int n      = asInteger(sexp_n);
  int binary = asLogical(sexp_binary);
  if (n < 1) error("Invalid arguments to C_network_natconn()."); // # nocov

  nw_graph_t g;
  nw_build(&g, n, sexp_from, sexp_to, sexp_w);

  SEXP res = PROTECT(allocVector(REALSXP, 2));
  network_natconn(&g, binary, REAL(res));

  UNPROTECT(1);
  return res;
}


//======================================================
// R interface.
//
// n:     nodes (each with at least one edge).
// from, to: 0-based ends of each edge.
// len:   each edge's length (positive), used unless `hops`.
// hops:  logical: every edge has length 1.
// cpus:  threads.
//
// Returns list(sum, sum_without): the sum of 1 / d over
// the ordered pairs of distinct nodes (0 for pairs not
// connected), of the whole graph, and of the graph without
// node i, for each i.
//======================================================
SEXP C_network_efficiency(SEXP sexp_n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_len,
                          SEXP sexp_hops, SEXP sexp_cpus) {

  int n    = asInteger(sexp_n);
  int cpus = asInteger(sexp_cpus);
  if (n < 1 || cpus < 1) error("Invalid arguments to C_network_efficiency()."); // # nocov

  nw_graph_t g;
  nw_build(&g, n, sexp_from, sexp_to, sexp_len);

  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SEXP s1  = PROTECT(allocVector(REALSXP, 1)); SET_VECTOR_ELT(res, 0, s1);
  SEXP s2  = PROTECT(allocVector(REALSXP, n)); SET_VECTOR_ELT(res, 1, s2);

  REAL(s1)[0] = network_efficiency(&g, asLogical(sexp_hops), cpus, REAL(s2));

  UNPROTECT(3);
  return res;
}


//======================================================
// R interface.
//
// n:       nodes.
// from, to: 0-based ends of each edge; r: its association.
// b:       each node's weight (mean relative abundance, or 1).
// k:       the numbers of nodes removed, increasing, from
//          0 to n.
// orders:  an n x draws integer matrix of removal orders
//          (0-based), or NULL for random ones.
// draws, seed: random orders and their seed.
// nc:      logical: compute natural connectivity.
// cpus:    threads.
//
// Returns list(surviving, lcc, natural) of length(k) x
// draws matrices (natural is NULL without nc). Natural
// connectivity is Wu et al.'s, unnormalised, of the binary
// adjacency matrix (0 on the diagonal) of the remaining
// nodes (as ggClusterNet's nc()); NaN when none remain.
//======================================================
SEXP C_network_robustness(SEXP sexp_n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_r,
                          SEXP sexp_b, SEXP sexp_k, SEXP sexp_orders, SEXP sexp_draws,
                          SEXP sexp_seed, SEXP sexp_nc, SEXP sexp_cpus) {

  int n     = asInteger(sexp_n);
  int cpus  = asInteger(sexp_cpus);
  int draws = asInteger(sexp_draws);
  if (n < 1 || cpus < 1 || draws < 1 || LENGTH(sexp_b) != n)
    error("Invalid arguments to C_network_robustness()."); // # nocov

  int        nf     = LENGTH(sexp_k);
  const int *orders = isNull(sexp_orders) ? NULL : INTEGER(sexp_orders);
  if (orders && XLENGTH(sexp_orders) != (R_xlen_t) n * draws)
    error("Invalid arguments to C_network_robustness()."); // # nocov

  nw_graph_t g;
  nw_build(&g, n, sexp_from, sexp_to, sexp_r);

  SEXP res = PROTECT(allocVector(VECSXP, 3));
  SEXP s1  = PROTECT(allocMatrix(REALSXP, nf, draws)); SET_VECTOR_ELT(res, 0, s1);
  SEXP s2  = PROTECT(allocMatrix(REALSXP, nf, draws)); SET_VECTOR_ELT(res, 1, s2);
  double *natc = NULL;
  if (asLogical(sexp_nc)) {
    SEXP s3 = PROTECT(allocMatrix(REALSXP, nf, draws));
    SET_VECTOR_ELT(res, 2, s3);
    UNPROTECT(1);
    natc = REAL(s3);
  }

  network_robustness(
    &g, REAL(sexp_b), INTEGER(sexp_k), nf, orders, draws, asInteger(sexp_seed), cpus,
    REAL(s1), REAL(s2), natc );

  UNPROTECT(3);
  return res;
}

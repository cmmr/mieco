// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/isomap.c.

#include "mieco.h"
#include "isomap.h"


//======================================================
// `sexp_dist` is a double vector holding a
// dist object's packed lower triangle for `sexp_n`
// samples (n >= 2), checked by dist_vector(). Neighbors
// are the `sexp_k` nearest (1 <= k <= n - 1), or, if
// sexp_k is 0, all within `sexp_radius`. `sexp_join` is
// c(bytes, ratio, floor): the per-thread tables of
// closest pairs between components may take `bytes` in
// all, with fewer threads scanning past that (but at
// least one, whose table is always made); and joining c
// components, which adds c(c - 1) / 2 edges, is refused
// with an R error when that is more than `ratio` times
// the neighbor graph's own edges and more than `floor`.
// If `sexp_graph` is TRUE, also returns the final graph's
// edges. Returns list(geo, membership, components, max,
// edges, weights): the geodesics as a dist vector; each
// sample's component (1-based) and the number of
// components before joining; the largest geodesic; and,
// if asked for, each undirected edge (i < j, 1-based)
// with its weight, joining edges included.
//======================================================
SEXP C_isomap(
    SEXP sexp_dist, SEXP sexp_n, SEXP sexp_k, SEXP sexp_radius,
    SEXP sexp_n_threads, SEXP sexp_join, SEXP sexp_graph ) {

  int    n          = asInteger(sexp_n);
  int    K          = asInteger(sexp_k);
  double radius     = asReal(sexp_radius);
  int    n_threads  = asInteger(sexp_n_threads);
  int    join_ok    = TYPEOF(sexp_join) == REALSXP && XLENGTH(sexp_join) == 3;
  double join_bytes = join_ok ? REAL(sexp_join)[0] : -1;
  double join_ratio = join_ok ? REAL(sexp_join)[1] : -1;
  double join_floor = join_ok ? REAL(sexp_join)[2] : -1;
  int    want_graph = asLogical(sexp_graph) == 1;

  if (n < 2 || K < 0 || K > n - 1 || n_threads < 1 ||
      (K == 0 && !(radius >= 0)) || TYPEOF(sexp_dist) != REALSXP ||
      !(join_bytes >= 0) || !(join_ratio >= 0) || !(join_floor >= 0) ||
      XLENGTH(sexp_dist) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_isomap()."); // # nocov

  SEXP sexp_mem = PROTECT(allocVector(INTSXP, n));
  SEXP sexp_geo = PROTECT(allocVector(REALSXP, XLENGTH(sexp_dist)));

  isomap_t iso;
  isomap_geodesics(
    REAL(sexp_dist), n, K, radius, n_threads, join_bytes, join_ratio,
    join_floor, want_graph, REAL(sexp_geo), INTEGER(sexp_mem), &iso );

  SEXP sexp_edges = R_NilValue, sexp_wts = R_NilValue;

  if (want_graph) {
    size_t m   = iso.n_edges;
    sexp_edges = PROTECT(allocMatrix(INTSXP, (int) m, 2));
    sexp_wts   = PROTECT(allocVector(REALSXP, (R_xlen_t) m));
    if (m > 0) {
      memcpy(INTEGER(sexp_edges), iso.edges, 2 * m * sizeof(int));
      memcpy(REAL(sexp_wts), iso.weights, m * sizeof(double));
    }
  }
  else {
    PROTECT(sexp_edges);
    PROTECT(sexp_wts);
  }

  const char *names[] = { "geo", "membership", "components", "max", "edges", "weights", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_geo);
  SET_VECTOR_ELT(sexp_result, 1, sexp_mem);
  SET_VECTOR_ELT(sexp_result, 2, ScalarInteger(iso.components));
  SET_VECTOR_ELT(sexp_result, 3, ScalarReal(iso.max));
  SET_VECTOR_ELT(sexp_result, 4, sexp_edges);
  SET_VECTOR_ELT(sexp_result, 5, sexp_wts);

  UNPROTECT(5);
  return sexp_result;
}

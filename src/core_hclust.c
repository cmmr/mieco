// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/hclust.c, for dist_clust_order() (R/dist_clust.r)
// and the tests that hold it to stats::hclust()
// (tests/full/{build,validation}/test-core_hclust.r).

#include "mieco.h"
#include "hclust.h"


//======================================================
// sexp_dist:    the values of a dist object (double).
// sexp_n:       its samples, 2 or more.
// sexp_method:  a linkage method, as hclust() names it.
// sexp_members: NULL, or each sample's observations
//               (double).
//
// Returns list(merge, height, order), those of the object
// that stats::hclust() returns.
//======================================================
SEXP C_core_hclust (SEXP sexp_dist, SEXP sexp_n, SEXP sexp_method, SEXP sexp_members) {

  int         n      = asInteger(sexp_n);
  const char *name   = CHAR(asChar(sexp_method));
  int         method = hclust_method(name);

  if (method < 0) error("invalid clustering method %s", name);
  if (n < 2 || !isReal(sexp_dist) || XLENGTH(sexp_dist) != (R_xlen_t) n * (n - 1) / 2 ||
      (sexp_members != R_NilValue && (!isReal(sexp_members) || LENGTH(sexp_members) != n)))
    error("Invalid arguments to C_core_hclust()."); // # nocov

  const char *names[] = { "merge", "height", "order", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(res, 0, allocMatrix(INTSXP, n - 1, 2));
  SET_VECTOR_ELT(res, 1, allocVector(REALSXP, n - 1));
  SET_VECTOR_ELT(res, 2, allocVector(INTSXP, n));

  int status = hclust_tree(
    REAL(sexp_dist), n, method, sexp_members == R_NilValue ? NULL : REAL(sexp_members),
    INTEGER(VECTOR_ELT(res, 0)), REAL(VECTOR_ELT(res, 1)), INTEGER(VECTOR_ELT(res, 2)) );

  if (status != HCLUST_OK) error("%s", hclust_problem(status));

  UNPROTECT(1);
  return res;
}

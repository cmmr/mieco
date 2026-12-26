// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/clust.c, for dist_clust_order() (R/dist_clust.r); of
// core/hclust.c, for hclust_core() (the same file) and the
// tests that hold it to stats::hclust()
// (tests/full/{build,validation}/test-core_hclust.r); and of
// core/hclust_cut.c, for the tests alone.

#include "mieco.h"
#include "hclust.h"
#include "clust.h"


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


//======================================================
// The order that clust = 'pcoa' gives the samples of a
// dist object, 3 or more (sexp_dist and sexp_n as above).
//======================================================
SEXP C_core_clust_pcoa (SEXP sexp_dist, SEXP sexp_n, SEXP sexp_cpus) {

  int n = asInteger(sexp_n);
  if (n < 3 || !isReal(sexp_dist) || XLENGTH(sexp_dist) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_core_clust_pcoa()."); // # nocov

  SEXP res = PROTECT(allocVector(INTSXP, n));
  clust_by_pcoa(REAL(sexp_dist), n, asInteger(sexp_cpus), INTEGER(res));
  UNPROTECT(1);
  return res;
}


//======================================================
// Of a tree's `merge` and `height`, for the tests:
// stats::cutree() (sexp_k: 0 to cut at height sexp_h),
// the values of stats::cophenetic(), and the order of
// stats::reorder() by sexp_weight (sexp_mean: agglo.FUN
// is mean(), not sum()).
//======================================================
SEXP C_core_hclust_cut (SEXP sexp_merge, SEXP sexp_height, SEXP sexp_k, SEXP sexp_h) {
  int  n      = LENGTH(sexp_height) + 1;
  SEXP res    = PROTECT(allocVector(INTSXP, n));
  int  status = hclust_cut(
    INTEGER(sexp_merge), REAL(sexp_height), n, asInteger(sexp_k), asReal(sexp_h), INTEGER(res) );
  if (status != HCLUST_OK) error("%s", hclust_problem(status));
  UNPROTECT(1);
  return res;
}

SEXP C_core_hclust_cophenetic (SEXP sexp_merge, SEXP sexp_height) {
  int  n   = LENGTH(sexp_height) + 1;
  SEXP res = PROTECT(allocVector(REALSXP, (R_xlen_t) n * (n - 1) / 2));
  hclust_cophenetic(INTEGER(sexp_merge), REAL(sexp_height), n, REAL(res));
  UNPROTECT(1);
  return res;
}

SEXP C_core_hclust_reorder (SEXP sexp_merge, SEXP sexp_weight, SEXP sexp_mean) {
  int  n   = LENGTH(sexp_weight);
  SEXP res = PROTECT(allocVector(INTSXP, n));
  hclust_reorder(INTEGER(sexp_merge), n, REAL(sexp_weight), asLogical(sexp_mean), INTEGER(res));
  UNPROTECT(1);
  return res;
}

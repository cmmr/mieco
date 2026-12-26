// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/varpart.c, for R/varpart.r (and forward_select()) and
// R/varpart_hierarchical.r.

#include "mieco.h"
#include "varpart.h"

static SEXP put (SEXP list, int i, SEXP x) {
  SET_VECTOR_ELT(list, i, x);
  return x;
}

//======================================================
// sexp_what, and sexp_args, a list:
//   "inertia"      the centred design X, its columns (from
//                  1), the cross products: list(inertia,
//                  rank, kept).
//   "unions"       M, each column's set (from 1), k, the
//                  cross products (m^2 x q): list(inertia
//                  ((2^k - 1) x q), rank).
//   "commonality"  (2^k - 1) x q values, k: the same.
//   "individual"   these, k: k x q.
//======================================================
SEXP C_varpart (SEXP sexp_what, SEXP sexp_args) {

  const char *what = CHAR(asChar(sexp_what));
  SEXP        x = VECTOR_ELT(sexp_args, 0), y = VECTOR_ELT(sexp_args, 1), res;
  int         n = nrows(x), m = ncols(x);

  if (strcmp(what, "inertia") == 0 || strcmp(what, "unions") == 0) {
    int  len = LENGTH(y), *at = (int *) R_alloc((size_t) len + 1, sizeof(int));
    for (int j = 0; j < len; j++) at[j] = INTEGER(y)[j] - 1;
    if (*what == 'i') {
      const char *names[] = { "inertia", "rank", "kept", "" };
      int *kept = (int *) R_alloc((size_t) len + 1, sizeof(int));
      res = PROTECT(mkNamed(VECSXP, names));
      int r = vp_inertia(REAL(x), n, m, at, len, REAL(VECTOR_ELT(sexp_args, 2)), REAL(put(res, 0, allocVector(REALSXP, 1))), kept);
      put(res, 1, ScalarInteger(r));
      int *out = INTEGER(put(res, 2, allocVector(INTSXP, r)));
      for (int j = 0; j < r; j++) out[j] = kept[j] + 1;
    }
    else {
      const char *names[] = { "inertia", "rank", "" };
      SEXP cross = VECTOR_ELT(sexp_args, 3);
      int  k = asInteger(VECTOR_ELT(sexp_args, 2)), all = (1 << k) - 1, q = ncols(cross);
      res = PROTECT(mkNamed(VECSXP, names));
      double *inertia = REAL(put(res, 0, allocMatrix(REALSXP, all, q)));
      vp_unions(REAL(x), n, m, at, k, REAL(cross), q, inertia, INTEGER(put(res, 1, allocVector(INTSXP, all))));
    }
  }
  else {
    int k = asInteger(y), common = strcmp(what, "commonality") == 0;
    res = PROTECT(allocMatrix(REALSXP, common ? n : k, m));
    (common ? vp_commonality : vp_individual)(REAL(x), k, m, REAL(res));
  }
  UNPROTECT(1);
  return res;
}

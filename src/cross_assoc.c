// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/cross_assoc.c.

#include "mieco.h"
#include "cross_assoc.h"


//======================================================
// R interface.
//
// sexp_x:     list(n, p, dense (n x p double, or NULL),
//             starts, samples, values (sparse; when dense
//             is NULL)).
// sexp_pats:  list of patterns: list(rows, cols, Y, codes,
//             ystat, Q, perms, strata, seed), see ca_pattern_t;
//             rows and cols 0-based; perms an m x n_perm
//             integer matrix of 0-based permutations or
//             NULL; strata 0-based codes or NULL.
// sexp_q:     columns of y.
// sexp_nperm: permutations.
// sexp_tri:   TRUE within one table: y is x (q = p, one
//             pattern, its columns 0 .. p - 1), and only
//             the pairs j < f are computed.
//
// Returns list(r, z, hits): p x q (feature-major) vectors,
// or, with tri, p (p - 1) / 2 (a `dist`'s order); z only
// for Kendall, hits only with permutations.
//======================================================
SEXP C_cross_assoc(
    SEXP sexp_x, SEXP sexp_pats, SEXP sexp_method, SEXP sexp_q,
    SEXP sexp_nperm, SEXP sexp_tri, SEXP sexp_cpus ) {

  int method    = asInteger(sexp_method);
  int tri       = asLogical(sexp_tri) == TRUE;
  int q         = asInteger(sexp_q);
  int n_perm    = asInteger(sexp_nperm);
  int n_threads = asInteger(sexp_cpus);

  ca_table_t x = { 0, 0, NULL, NULL, NULL, NULL };
  x.n = asInteger(VECTOR_ELT(sexp_x, 0));
  x.p = asInteger(VECTOR_ELT(sexp_x, 1));
  SEXP dense = VECTOR_ELT(sexp_x, 2);
  if (!isNull(dense)) {
    x.dense = REAL(dense);
  }
  else {
    x.start  = INTEGER(VECTOR_ELT(sexp_x, 3));
    x.sample = INTEGER(VECTOR_ELT(sexp_x, 4));
    x.val    = REAL(VECTOR_ELT(sexp_x, 5));
  }

  int            n_pat = LENGTH(sexp_pats);
  ca_pattern_t  *pats  = (ca_pattern_t *)  R_alloc(n_pat > 0 ? n_pat : 1, sizeof(ca_pattern_t));
  perm_source_t *ps    = (perm_source_t *) R_alloc(n_pat > 0 ? n_pat : 1, sizeof(perm_source_t));

  for (int g = 0; g < n_pat; g++) {
    SEXP          sp = VECTOR_ELT(sexp_pats, g);
    ca_pattern_t *P  = pats + g;
    SEXP rows = VECTOR_ELT(sp, 0), cols = VECTOR_ELT(sp, 1);
    SEXP Y    = VECTOR_ELT(sp, 2), codes = VECTOR_ELT(sp, 3);
    SEXP ys   = VECTOR_ELT(sp, 4), Q = VECTOR_ELT(sp, 5);
    P->m     = LENGTH(rows);
    P->rows  = INTEGER(rows);
    P->qp    = LENGTH(cols);
    P->cols  = INTEGER(cols);
    P->Y     = isNull(Y)     ? NULL : REAL(Y);
    P->codes = isNull(codes) ? NULL : INTEGER(codes);
    P->ystat = isNull(ys)    ? NULL : REAL(ys);
    P->kq    = isNull(Q)     ? 0    : ncols(Q);
    P->Q     = isNull(Q)     ? NULL : REAL(Q);
    P->ps    = NULL;
    if (n_perm > 0) {
      perm_source_init(ps + g, P->m, VECTOR_ELT(sp, 6), VECTOR_ELT(sp, 7),
                       asInteger(VECTOR_ELT(sp, 8)));
      P->ps = ps + g;
    }
  }

  size_t pq = tri ? (size_t) x.p * (x.p - 1) / 2 : (size_t) x.p * q;
  SEXP sexp_r = PROTECT(allocVector(REALSXP, pq));
  SEXP sexp_z = PROTECT(method == CA_KENDALL ? allocVector(REALSXP, pq) : R_NilValue);
  SEXP sexp_h = PROTECT(n_perm > 0 ? allocVector(INTSXP, pq) : R_NilValue);

  cross_assoc(
    &x, pats, n_pat, method, q, n_perm, tri, n_threads, REAL(sexp_r),
    isNull(sexp_z) ? NULL : REAL(sexp_z), isNull(sexp_h) ? NULL : INTEGER(sexp_h) );

  SEXP res = PROTECT(allocVector(VECSXP, 3));
  SET_VECTOR_ELT(res, 0, sexp_r);
  SET_VECTOR_ELT(res, 1, sexp_z);
  SET_VECTOR_ELT(res, 2, sexp_h);
  UNPROTECT(4);
  return res;
}

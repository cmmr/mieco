// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/cross_assoc.c and core/cross_patterns.c.

#include "mieco.h"
#include "cross_assoc.h"


//======================================================
// R interface: cross_correlate().
//
// x:       list(n, p, dense, start, sample, val): a dense
//          matrix (then the others are NULL), or a sparse
//          table by feature.
// ym:      The other table: the samples `used` (from 1) of x,
//          by column.
// G:       Covariates of these samples, or NULL.
// perm:    list(n_perm, perms), of perm_matrix().
// strata:  Codes from 0, or NULL.
// tri:     TRUE: ym is x itself; the packed lower triangle.
//
// Returns list(r, statistic, p_value, n, df, why): a value
// of each pair, x's features each with every column of ym;
// then each column's samples and degrees of freedom, and 1
// if it is constant, 2 if it has too few samples.
//======================================================
SEXP C_cross_assoc(
    SEXP sexp_x, SEXP sexp_ym, SEXP sexp_used, SEXP sexp_G, SEXP sexp_method,
    SEXP sexp_min, SEXP sexp_perm, SEXP sexp_strata, SEXP sexp_seed, SEXP sexp_tri,
    SEXP sexp_cpus ) {

  ca_table_t x = { asInteger(VECTOR_ELT(sexp_x, 0)), asInteger(VECTOR_ELT(sexp_x, 1)), NULL, NULL, NULL, NULL };
  if (!isNull(VECTOR_ELT(sexp_x, 2))) x.dense = REAL(VECTOR_ELT(sexp_x, 2));
  else {
    x.start  = INTEGER(VECTOR_ELT(sexp_x, 3));
    x.sample = INTEGER(VECTOR_ELT(sexp_x, 4));
    x.val    = REAL(VECTOR_ELT(sexp_x, 5));
  }

  int    n    = nrows(sexp_ym), q = ncols(sexp_ym), tri = asLogical(sexp_tri) == TRUE;
  size_t len  = tri ? (size_t) q * (q - 1) / 2 : (size_t) x.p * q;
  int   *used = (int *) R_alloc((size_t) n + 1, sizeof(int));
  for (int i = 0; i < n; i++) used[i] = INTEGER(sexp_used)[i] - 1;
  SEXP perms = VECTOR_ELT(sexp_perm, 1);

  const char *names[] = { "r", "statistic", "p_value", "n", "df", "why", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  for (int k = 0; k < 3; k++) SET_VECTOR_ELT(res, k, allocVector(REALSXP, len));
  SET_VECTOR_ELT(res, 3, allocVector(INTSXP,  q));
  SET_VECTOR_ELT(res, 4, allocVector(REALSXP, q));
  SET_VECTOR_ELT(res, 5, allocVector(INTSXP,  q));

  ca_columns_t c;
  cross_correlate(
    &x, REAL(sexp_ym), n, q, used, isNull(sexp_G) ? NULL : REAL(sexp_G), isNull(sexp_G) ? 0 : ncols(sexp_G),
    asInteger(sexp_method), asInteger(sexp_min), asInteger(VECTOR_ELT(sexp_perm, 0)), isNull(perms) ? NULL : INTEGER(perms),
    isNull(sexp_strata) ? NULL : INTEGER(sexp_strata), asInteger(sexp_seed), tri, asInteger(sexp_cpus), &c,
    REAL(VECTOR_ELT(res, 0)), REAL(VECTOR_ELT(res, 1)), REAL(VECTOR_ELT(res, 2)) );
  for (int j = 0; j < q; j++) {
    INTEGER(VECTOR_ELT(res, 3))[j] = c.n[j];
    REAL(VECTOR_ELT(res, 4))[j]    = c.df[j];
    INTEGER(VECTOR_ELT(res, 5))[j] = c.why[j];
  }
  UNPROTECT(1);
  return res;
}

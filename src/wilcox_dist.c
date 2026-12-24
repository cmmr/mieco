// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/wilcox_dist.c.

#include "mieco.h"
#include "wilcox_dist.h"


//======================================================
// R interface. m, n: integer vectors of sample sizes
// (pairs). Returns a list with, for each pair, the
// numeric vector P(W = 0 .. m n).
//======================================================
SEXP C_wilcox_dist(SEXP sexp_m, SEXP sexp_n) {

  int        np = length(sexp_m);
  const int *M  = INTEGER(sexp_m);
  const int *Nn = INTEGER(sexp_n);

  int Nmax = wilcox_dist_max(np, M, Nn);

  SEXP     res = PROTECT(allocVector(VECSXP, np));
  double **out = (double **) R_alloc((size_t) np + 1, sizeof(double *));
  for (int j = 0; j < np; j++) {
    SEXP p = allocVector(REALSXP, (R_xlen_t) (M[j] * Nn[j]) + 1);
    SET_VECTOR_ELT(res, j, p);
    out[j] = REAL(p);
  }

  for (int N = 0; N <= Nmax; N++) {
    const void *vmax = vmaxget();
    wilcox_dist_total(np, M, Nn, N, out);
    vmaxset(vmax);
  }

  UNPROTECT(1);
  return res;
}


//======================================================
// P(V = 0 .. n (n + 1) / 2) of Wilcoxon's signed rank
// statistic, for each n of `sexp_n`, as a list with one
// numeric vector per n.
//======================================================
SEXP C_signrank_dist(SEXP sexp_n) {

  int        np = length(sexp_n);
  const int *N  = INTEGER(sexp_n);

  int nmax = signrank_dist_max(np, N);

  SEXP     res = PROTECT(allocVector(VECSXP, np));
  double **out = (double **) R_alloc((size_t) np + 1, sizeof(double *));
  for (int j = 0; j < np; j++) {
    SEXP p = allocVector(REALSXP, (R_xlen_t) ((size_t) N[j] * (N[j] + 1) / 2) + 1);
    SET_VECTOR_ELT(res, j, p);
    out[j] = REAL(p);
  }

  signrank_dist(np, N, nmax, out);

  UNPROTECT(1);
  return res;
}

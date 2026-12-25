// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/lm_tests.c, for lm_contrast() and lmm_kr_df()
// (R/lm_grid.r) and lmm_ftest(), lmm_ftest_kr() and lmm_wald()
// (R/alpha_tests.r).

#include "mieco.h"
#include "lm_tests.h"

#define ARG(k)  REAL(VECTOR_ELT(sexp_args, k))

//======================================================
// sexp_what: "along", "quad", "df" or "kr_df", of one
//   contrast and m models: list(l, the matrices (their
//   first dimension m), and for "df" the variances,
//   A and sigma, for "kr_df" P and W);
//   "ftest", "ftest_kr" or "wald", of the contrasts L of
//   one model: list(L, b, and the function's matrices).
//======================================================
SEXP C_lm_tests (SEXP sexp_what, SEXP sexp_args) {

  const char *what = CHAR(asChar(sexp_what));
  SEXP        L    = VECTOR_ELT(sexp_args, 0), first = VECTOR_ELT(sexp_args, 1), res;

  if (strcmp(what, "along") == 0 || strcmp(what, "quad") == 0 || strcmp(what, "df") == 0 || strcmp(what, "kr_df") == 0) {
    int p = LENGTH(L), m = INTEGER(getAttrib(first, R_DimSymbol))[0];
    res = PROTECT(allocVector(REALSXP, m));
    if      (strcmp(what, "along") == 0) lm_along(REAL(L), m, p, REAL(first), REAL(res));
    else if (strcmp(what, "quad")  == 0) lm_quad(REAL(L), m, p, REAL(first), REAL(res));
    else if (strcmp(what, "df")    == 0) lm_satterthwaite_df(REAL(L), m, p, ARG(2), REAL(first), ARG(3), ARG(4), REAL(res));
    else lm_kenward_df(REAL(L), m, p, REAL(first), ARG(2), INTEGER(getAttrib(VECTOR_ELT(sexp_args, 3), R_DimSymbol))[1], ARG(3), REAL(res));
    UNPROTECT(1);
    return res;
  }

  int     l     = nrows(L), p = ncols(L), K = 0;
  int     kr    = strcmp(what, "ftest_kr") == 0;
  if (kr) while (K * K < LENGTH(VECTOR_ELT(sexp_args, 5))) K++;
  double *work  = (double *) R_alloc(lm_test_wlen(l, p, K), sizeof(double));
  int    *iwork = (int *) R_alloc((size_t) (2 * (l > p ? l : p)), sizeof(int));
  if (strcmp(what, "wald") == 0) return ScalarReal(lm_wald(REAL(L), l, p, REAL(first), ARG(2), work, iwork));
  res = PROTECT(allocVector(REALSXP, 2));
  if (kr) lm_ftest_kr(REAL(L), l, p, REAL(first), ARG(2), ARG(3), ARG(4), K, ARG(5), work, iwork, REAL(res));
  else    lm_ftest(REAL(L), l, p, REAL(first), ARG(2), ARG(3), ARG(4), asReal(VECTOR_ELT(sexp_args, 5)), work, REAL(res));
  UNPROTECT(1);
  return res;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/lda.c.

#include "mieco.h"
#include "lda.h"


// Groups 1..g as 0..g-1.
static int *read_groups(SEXP sexp_grp, int n, int g, const char *fun) {
  int *grp = (int *) R_alloc(n, sizeof(int));
  for (int i = 0; i < n; i++) {
    grp[i] = INTEGER(sexp_grp)[i] - 1;
    if (grp[i] < 0 || grp[i] >= g) error("Invalid arguments to %s().", fun); // # nocov
  }
  return grp;
}


//======================================================
// lda() on the dense n x p `x`, with groups
// `grp` (1..g) and `prior` (g). Returns list(scores =
// n x r, scaling = p x r, means = g x p, sv = r between
// singular values, sv_sum2, rank = rank of Z, min_sv).
// With rank < p, only `rank` and `min_sv` are set.
//======================================================
SEXP C_lda(SEXP sexp_x, SEXP sexp_grp, SEXP sexp_g, SEXP sexp_prior, SEXP sexp_n_threads) {

  int n = nrows(sexp_x), p = ncols(sexp_x);
  int g = asInteger(sexp_g);
  int n_threads = asInteger(sexp_n_threads);

  if (!isReal(sexp_x) || !isInteger(sexp_grp) || LENGTH(sexp_grp) != n ||
      !isReal(sexp_prior) || LENGTH(sexp_prior) != g || g < 2 || n <= g ||
      p < 1 || n_threads < 1)
    error("Invalid arguments to C_lda()."); // # nocov

  const double *X   = REAL(sexp_x);
  const int    *grp = read_groups(sexp_grp, n, g, "C_lda");

  lda_fit_t fit;
  int rank = lda_fit(X, n, p, grp, g, REAL(sexp_prior), n_threads, &fit);

  const char *names[] = { "scores", "scaling", "means", "sv", "sv_sum2", "rank", "min_sv", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(res, 5, ScalarInteger(rank));
  SET_VECTOR_ELT(res, 6, ScalarReal(fit.w_min_sv));

  if (rank == p) {
    int r = fit.r;
    SEXP scores  = allocMatrix(REALSXP, n, r); SET_VECTOR_ELT(res, 0, scores);
    SEXP scaling = allocMatrix(REALSXP, p, r); SET_VECTOR_ELT(res, 1, scaling);
    SEXP means   = allocMatrix(REALSXP, g, p); SET_VECTOR_ELT(res, 2, means);
    SEXP sv      = allocVector(REALSXP, r);    SET_VECTOR_ELT(res, 3, sv);
    SET_VECTOR_ELT(res, 4, ScalarReal(fit.sv_sum2));

    if (r > 0) memcpy(REAL(scaling), fit.scaling, (size_t) p * r * sizeof(double));
    memcpy(REAL(means), fit.means, (size_t) g * p * sizeof(double));
    if (r > 0) memcpy(REAL(sv), fit.sv, (size_t) r * sizeof(double));

    lda_scores(X, n, p, &fit, n_threads, REAL(scores));
  }

  UNPROTECT(1);
  return res;
}


//======================================================
// Leave-one-out classes for the dense n x p
// `x`, groups `grp` (1..g) and `prior` (g). Returns
// list(class = n x p integer matrix, column m for the
// first m columns of x, NA where that fit is singular;
// posterior = n x g for all p columns).
//======================================================
SEXP C_lda_loo(SEXP sexp_x, SEXP sexp_grp, SEXP sexp_g, SEXP sexp_prior, SEXP sexp_n_threads) {

  int n = nrows(sexp_x), p = ncols(sexp_x);
  int g = asInteger(sexp_g);
  int n_threads = asInteger(sexp_n_threads);

  if (!isReal(sexp_x) || !isInteger(sexp_grp) || LENGTH(sexp_grp) != n ||
      !isReal(sexp_prior) || LENGTH(sexp_prior) != g || g < 2 || n <= g ||
      p < 1 || n_threads < 1)
    error("Invalid arguments to C_lda_loo()."); // # nocov

  const int *grp = read_groups(sexp_grp, n, g, "C_lda_loo");

  const char *names[] = { "class", "posterior", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  SEXP cls  = allocMatrix(INTSXP,  n, p); SET_VECTOR_ELT(res, 0, cls);
  SEXP post = allocMatrix(REALSXP, n, g); SET_VECTOR_ELT(res, 1, post);

  lda_loo(
    REAL(sexp_x), n, p, grp, g, REAL(sexp_prior), n_threads, INTEGER(cls),
    REAL(post) );

  UNPROTECT(1);
  return res;
}

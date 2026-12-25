// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/pacmap.c.

#include "mieco.h"
#include "pacmap.h"


//======================================================
// `sexp_counts` is c(n_neighbors, extra
// neighbours to rank (n_neighbors + 50, at most n - 1),
// mid-near pairs, further pairs) per sample. With
// `sexp_draws` NULL, draws come from PCG and `sexp_seed`;
// otherwise it is list(mn, fp), each an integer vector of
// n x L draws (sample-major, 0-based) for the tests.
// Returns list(nb, mn, fp): each sample's partners,
// sample-major and 0-based.
//======================================================
SEXP C_pacmap_pairs (
    SEXP sexp_dist, SEXP sexp_n, SEXP sexp_counts, SEXP sexp_seed,
    SEXP sexp_draws, SEXP sexp_n_threads ) {

  int n         = asInteger(sexp_n);
  int n_threads = asInteger(sexp_n_threads);
  int nb        = INTEGER(sexp_counts)[0];
  int ke        = INTEGER(sexp_counts)[1];
  int mn        = INTEGER(sexp_counts)[2];
  int fp        = INTEGER(sexp_counts)[3];

  if (n < 2 || nb < 1 || ke < nb || ke > n - 1 || mn < 0 || fp < 0 ||
      (mn > 0 && mn > n - PM_MN_CAND) || fp > n - 1 - nb || n_threads < 1)
    error("Invalid arguments to C_pacmap_pairs()."); // # nocov

  const int *buf_mn = NULL, *buf_fp = NULL;
  int        buf_len = 0;

  if (!isNull(sexp_draws)) {
    SEXP bmn = VECTOR_ELT(sexp_draws, 0);
    SEXP bfp = VECTOR_ELT(sexp_draws, 1);
    buf_len = (int) (XLENGTH(bmn) / n);
    if ((size_t) XLENGTH(bmn) != (size_t) n * buf_len ||
        XLENGTH(bfp) != XLENGTH(bmn))
      error("Invalid draws for C_pacmap_pairs()."); // # nocov
    buf_mn = INTEGER(bmn);
    buf_fp = INTEGER(bfp);
  }

  SEXP sexp_result = PROTECT(allocVector(VECSXP, 3));
  SEXP sexp_names  = PROTECT(allocVector(STRSXP, 3));
  SET_STRING_ELT(sexp_names, 0, mkChar("nb"));
  SET_STRING_ELT(sexp_names, 1, mkChar("mn"));
  SET_STRING_ELT(sexp_names, 2, mkChar("fp"));
  setAttrib(sexp_result, R_NamesSymbol, sexp_names);
  SET_VECTOR_ELT(sexp_result, 0, allocVector(INTSXP, (R_xlen_t) n * nb));
  SET_VECTOR_ELT(sexp_result, 1, allocVector(INTSXP, (R_xlen_t) n * mn));
  SET_VECTOR_ELT(sexp_result, 2, allocVector(INTSXP, (R_xlen_t) n * fp));

  pacmap_pairs(
    REAL(sexp_dist), n, nb, ke, mn, fp, asInteger(sexp_seed), buf_mn, buf_fp,
    buf_len, n_threads, INTEGER(VECTOR_ELT(sexp_result, 0)),
    INTEGER(VECTOR_ELT(sexp_result, 1)), INTEGER(VECTOR_ELT(sexp_result, 2)) );

  UNPROTECT(2);
  return sexp_result;
}


//======================================================
// `sexp_pairs` is C_pacmap_pairs()'s result,
// `sexp_init` the n x dim start (column-major), `sexp_iters`
// c(phase 1, phase 2, phase 3, total to run), `sexp_lr`
// the learning rate. Returns the n x dim layout.
//======================================================
SEXP C_pacmap_layout (
    SEXP sexp_pairs, SEXP sexp_init, SEXP sexp_iters, SEXP sexp_lr,
    SEXP sexp_n_threads ) {

  int n         = nrows(sexp_init);
  int dim       = ncols(sexp_init);
  int n_threads = asInteger(sexp_n_threads);
  int ph1       = INTEGER(sexp_iters)[0];
  int ph2       = INTEGER(sexp_iters)[1];
  int total     = INTEGER(sexp_iters)[3];
  double lr     = asReal(sexp_lr);

  if (n < 1 || dim < 1 || n_threads < 1 || total < 0)
    error("Invalid arguments to C_pacmap_layout()."); // # nocov

  const int *pairs[3];
  int        counts[3];
  for (int kind = 0; kind < 3; kind++) {
    SEXP v = VECTOR_ELT(sexp_pairs, kind);
    counts[kind] = (int) (XLENGTH(v) / n);
    pairs[kind]  = INTEGER(v);
    if ((size_t) XLENGTH(v) != (size_t) n * counts[kind])
      error("Invalid pairs for C_pacmap_layout()."); // # nocov
  }

  SEXP sexp_result = PROTECT(allocMatrix(REALSXP, n, dim));
  pacmap_layout(
    pairs, counts, REAL(sexp_init), n, dim, ph1, ph2, total, lr, n_threads,
    REAL(sexp_result) );

  UNPROTECT(1);
  return sexp_result;
}

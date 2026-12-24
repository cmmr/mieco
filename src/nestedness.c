// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/nestedness.c.

#include "mieco.h"
#include "nestedness.h"


static void nd_read (SEXP sexp_counts, SEXP sexp_margin, nodf_table_t *t) {
  init_n_ptrs(20);
  nodf_table_set(new_ecomatrix(sexp_counts, sexp_margin), t);
}


//======================================================
// R interface: the observed statistics. counts, margin
// (as ecomatrix.c), weighted, order, wbinary. Returns
// list(stat = c(nodf, samples, features), row_fill,
// col_fill, row_total, col_total, cell_row, cell_col,
// cell_val) with the cells 1-based, by row.
//======================================================
SEXP C_nodf (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_weighted, SEXP sexp_order,
             SEXP sexp_wbinary) {

  nodf_table_t t;
  nd_read(sexp_counts, sexp_margin, &t);
  int n = t.n, D = t.D, F = t.F;

  SEXP result = PROTECT(allocVector(VECSXP, 8));
  SEXP stat   = allocVector(REALSXP, 3);
  SET_VECTOR_ELT(result, 0, stat);
  SEXP rf = allocVector(INTSXP, n);  SET_VECTOR_ELT(result, 1, rf);
  SEXP cf = allocVector(INTSXP, D);  SET_VECTOR_ELT(result, 2, cf);
  SEXP rt = allocVector(REALSXP, n); SET_VECTOR_ELT(result, 3, rt);
  SEXP ct = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 4, ct);
  SEXP ci = allocVector(INTSXP, F);  SET_VECTOR_ELT(result, 5, ci);
  SEXP cj = allocVector(INTSXP, F);  SET_VECTOR_ELT(result, 6, cj);
  SEXP cx = allocVector(REALSXP, F); SET_VECTOR_ELT(result, 7, cx);

  nodf_t out = {
    REAL(stat), INTEGER(rf), INTEGER(cf), REAL(rt), REAL(ct), INTEGER(ci),
    INTEGER(cj), REAL(cx)
  };
  nodf(
    &t, asLogical(sexp_weighted), !asLogical(sexp_order),
    asLogical(sexp_wbinary), &out );

  SEXP names = PROTECT(allocVector(STRSXP, 8));
  const char *nms[] = { "stat", "row_fill", "col_fill", "row_total", "col_total",
                        "cell_row", "cell_col", "cell_val" };
  for (int k = 0; k < 8; k++) SET_STRING_ELT(names, k, mkChar(nms[k]));
  setAttrib(result, R_NamesSymbol, names);
  UNPROTECT(2);
  return result;
}


//======================================================
// R interface: the test. counts, margin, weighted,
// order, wbinary; model (BNULL_*), shuffle (SHUF_*, used
// when weighted), n_draws, n_swaps (< 0: the model's
// default), seed, cpus; tables: NULL or a list of
// n_draws numeric n x D null tables used instead.
// Returns list(obs, null (n_draws x 3), n_swaps, nested,
// n_failed, n_greedy).
//======================================================
SEXP C_nodf_test (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_weighted, SEXP sexp_order,
    SEXP sexp_wbinary, SEXP sexp_model, SEXP sexp_shuffle, SEXP sexp_n_draws,
    SEXP sexp_n_swaps, SEXP sexp_seed, SEXP sexp_cpus, SEXP sexp_tables ) {

  int model   = asInteger(sexp_model);
  int R       = asInteger(sexp_n_draws);
  int n_swaps = asInteger(sexp_n_swaps);
  int n_thr   = asInteger(sexp_cpus);
  if (n_thr < 1) n_thr = 1;
  if (R < 1 || model < BNULL_R00 || model > BNULL_TRIAL_SWAP)
    error("Invalid arguments to C_nodf_test().");  // # nocov

  nodf_table_t t;
  nd_read(sexp_counts, sexp_margin, &t);
  int n = t.n, D = t.D;

  // Supplied tables.
  const double **tab_ptr = NULL;
  if (!isNull(sexp_tables)) {
    if (LENGTH(sexp_tables) != R) error("`tables` must hold n_draws tables.");  // # nocov
    tab_ptr = (const double **) R_alloc((size_t) R, sizeof(double *));
    for (int r = 0; r < R; r++) {
      SEXP x = VECTOR_ELT(sexp_tables, r);
      if (TYPEOF(x) != REALSXP || XLENGTH(x) != (R_xlen_t) n * D)
        error("Each null table must be a numeric matrix of the table's size.");  // # nocov
      tab_ptr[r] = REAL(x);
    }
  }

  SEXP result = PROTECT(allocVector(VECSXP, 6));
  SEXP obs    = allocVector(REALSXP, 3);
  SET_VECTOR_ELT(result, 0, obs);
  SEXP null   = allocMatrix(REALSXP, R, 3);
  SET_VECTOR_ELT(result, 1, null);

  nodf_test_t out;
  out.obs  = REAL(obs);
  out.null = REAL(null);
  nodf_test(
    &t, asLogical(sexp_weighted), !asLogical(sexp_order),
    asLogical(sexp_wbinary), model, asInteger(sexp_shuffle), R, n_swaps,
    asInteger(sexp_seed), n_thr, tab_ptr, &out );

  SET_VECTOR_ELT(result, 2, ScalarInteger(out.n_swaps));
  SET_VECTOR_ELT(result, 3, ScalarLogical(out.nested));
  SET_VECTOR_ELT(result, 4, ScalarInteger(out.n_failed));
  SET_VECTOR_ELT(result, 5, ScalarInteger(out.n_greedy));
  SEXP names = PROTECT(allocVector(STRSXP, 6));
  const char *nms[] = { "obs", "null", "n_swaps", "nested", "n_failed", "n_greedy" };
  for (int k = 0; k < 6; k++) SET_STRING_ELT(names, k, mkChar(nms[k]));
  setAttrib(result, R_NamesSymbol, names);
  UNPROTECT(2);
  return result;
}


//======================================================
// R interface: null tables, for the tests. As
// C_nodf_test()'s first arguments, and stall (> 0: the
// quasiswap's proposals before greedy steps); returns a
// list of n_draws n x D numeric matrices (0/1, or the
// values dealt when weighted), with attribute "greedy":
// how many took greedy steps.
//======================================================
SEXP C_nodf_null_tables (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_weighted, SEXP sexp_model,
    SEXP sexp_shuffle, SEXP sexp_n_draws, SEXP sexp_n_swaps, SEXP sexp_seed,
    SEXP sexp_stall ) {

  int R = asInteger(sexp_n_draws);

  nodf_table_t t;
  nd_read(sexp_counts, sexp_margin, &t);

  SEXP result = PROTECT(allocVector(VECSXP, R));
  double **out = (double **) R_alloc((size_t) (R > 0 ? R : 0) + 1, sizeof(double *));
  for (int r = 0; r < R; r++) {
    SEXP m = allocMatrix(REALSXP, t.n, t.D);
    SET_VECTOR_ELT(result, r, m);
    out[r] = REAL(m);
  }
  int n_greedy = nodf_null_tables(
    &t, asLogical(sexp_weighted), asInteger(sexp_model),
    asInteger(sexp_shuffle), R, asInteger(sexp_n_swaps),
    asInteger(sexp_seed), asReal(sexp_stall), out );

  SEXP greedy = PROTECT(ScalarInteger(n_greedy));
  setAttrib(result, install("greedy"), greedy);
  UNPROTECT(2);
  return result;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/niche_breadth.c.

#include "mieco.h"
#include "niche_breadth.h"


//======================================================
// R interface: observed indices. For a table of n
// samples and D features (`margin` as in ecomatrix.c),
// `state` (one integer per sample: 0 .. K - 1, or -1 to
// leave it out), K, `resources` (NULL, or K values
// summing to 1) and `norm` (NB_* code):
//
// Returns list(total, levins, levins_std, shannon,
// hurlbert, feinsinger, occurrence), each of length D.
//======================================================
SEXP C_niche_breadth(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_state,
    SEXP sexp_K, SEXP sexp_resources, SEXP sexp_cpus ) {

  int nt = asInteger(sexp_cpus);
  if (nt < 1) nt = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, nt, &tab);
  if (LENGTH(sexp_state) != tab.n) error("`state` must have one value per sample.");  // # nocov

  int D = tab.D;

  SEXP result = PROTECT(allocVector(VECSXP, 1 + NB_N_INDEX));
  SEXP total  = PROTECT(allocVector(REALSXP, D));
  SEXP vals   = PROTECT(allocMatrix(REALSXP, D, NB_N_INDEX));

  niche_breadth(
    &tab, asInteger(sexp_norm), INTEGER(sexp_state), asInteger(sexp_K),
    isNull(sexp_resources) ? NULL : REAL(sexp_resources), nt, REAL(total),
    REAL(vals) );

  SET_VECTOR_ELT(result, 0, total);
  const char *nms[] = { "total", "levins", "levins_std", "shannon", "hurlbert",
                        "feinsinger", "occurrence" };
  SEXP names = PROTECT(allocVector(STRSXP, 1 + NB_N_INDEX));
  SET_STRING_ELT(names, 0, mkChar(nms[0]));
  for (int k = 0; k < NB_N_INDEX; k++) {
    SEXP v = allocVector(REALSXP, D);
    SET_VECTOR_ELT(result, k + 1, v);
    memcpy(REAL(v), REAL(vals) + (size_t) k * D, (size_t) D * sizeof(double));
    SET_STRING_ELT(names, k + 1, mkChar(nms[k + 1]));
  }
  setAttrib(result, R_NamesSymbol, names);

  UNPROTECT(4);
  return result;
}


//======================================================
// R interface: the test. As C_niche_breadth(), for a
// table of whole numbers, with:
//   index      NB_* index code (one index).
//   model      CNULL_* code.
//   n_draws, seed.
//   tables     NULL, or a list of n_draws null tables
//              (numeric n x D matrices, samples x
//              features), used instead of drawing.
//   probs      c(lower, upper): the interval's quantiles.
//   mem_limit  Bytes for the n_draws x D null values;
//              above it, features go in blocks.
//   keep       TRUE: also return the null values.
//
// Returns list(obs, null_mean, null_sd, lower, upper,
// n_ge, n_le, n_used, n_failed, null), where n_ge and
// n_le count null values >= and <= the observed (within
// a relative 1e-12), and null is an n_draws x D matrix
// (keep) or NULL.
//======================================================
SEXP C_niche_breadth_test(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_state,
    SEXP sexp_K, SEXP sexp_resources, SEXP sexp_index, SEXP sexp_model,
    SEXP sexp_n_draws, SEXP sexp_seed, SEXP sexp_tables, SEXP sexp_probs,
    SEXP sexp_mem_limit, SEXP sexp_keep, SEXP sexp_cpus ) {

  int    n_thr   = asInteger(sexp_cpus);
  int    index   = asInteger(sexp_index);
  int    model   = asInteger(sexp_model);
  int    R       = asInteger(sexp_n_draws);
  int    keep    = asLogical(sexp_keep);
  double mem_lim = asReal(sexp_mem_limit);
  if (n_thr < 1) n_thr = 1;
  if (R < 1 || index < 0 || index >= NB_N_INDEX) error("Bad arguments.");  // # nocov

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);
  if (LENGTH(sexp_state) != tab.n) error("`state` must have one value per sample.");  // # nocov

  int D = tab.D;

  // Supplied tables.
  const double **tab_ptr = NULL;
  if (!isNull(sexp_tables)) {
    if (LENGTH(sexp_tables) != R) error("`tables` must hold n_draws tables.");  // # nocov
    tab_ptr = (const double **) R_alloc((size_t) R, sizeof(double *));
    for (int r = 0; r < R; r++) {
      SEXP t = VECTOR_ELT(sexp_tables, r);
      if (TYPEOF(t) != REALSXP || XLENGTH(t) != (R_xlen_t) tab.n * D)
        error("Each null table must be a numeric matrix of the table's size.");  // # nocov
      tab_ptr[r] = REAL(t);
    }
  }

  SEXP result = PROTECT(allocVector(VECSXP, 10));
  const char *nms[] = { "obs", "null_mean", "null_sd", "lower", "upper",
                        "n_ge", "n_le", "n_used", "n_failed", "null" };
  SEXP res_v[8];
  for (int k = 0; k < 8; k++) {
    res_v[k] = allocVector(REALSXP, D);
    SET_VECTOR_ELT(result, k, res_v[k]);
  }
  SEXP sexp_null = R_NilValue;
  if (keep) {
    sexp_null = allocMatrix(REALSXP, R, D);
    SET_VECTOR_ELT(result, 9, sexp_null);
  }

  niche_test_t out = {
    REAL(res_v[0]), REAL(res_v[1]), REAL(res_v[2]), REAL(res_v[3]),
    REAL(res_v[4]), REAL(res_v[5]), REAL(res_v[6]), REAL(res_v[7]),
    keep ? REAL(sexp_null) : NULL
  };
  int n_failed = niche_breadth_test(
    &tab, asInteger(sexp_norm), INTEGER(sexp_state), asInteger(sexp_K),
    isNull(sexp_resources) ? NULL : REAL(sexp_resources), index, model, R,
    asInteger(sexp_seed), tab_ptr, REAL(sexp_probs), mem_lim, n_thr, &out );
  SET_VECTOR_ELT(result, 8, ScalarInteger(n_failed));

  SEXP names = PROTECT(allocVector(STRSXP, 10));
  for (int k = 0; k < 10; k++) SET_STRING_ELT(names, k, mkChar(nms[k]));
  setAttrib(result, R_NamesSymbol, names);

  UNPROTECT(2);
  return result;
}


//======================================================
// R interface: null tables, for the tests. For a table
// of whole numbers (samples x features, `margin` as in
// ecomatrix.c), the CNULL_* model, n_draws and seed:
// returns a list of n_draws dense n x D matrices.
//======================================================
SEXP C_count_null_tables(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_model, SEXP sexp_n_draws,
    SEXP sexp_seed ) {

  int R = asInteger(sexp_n_draws);

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  int n = tab.n, D = tab.D;

  SEXP result = PROTECT(allocVector(VECSXP, R));
  int **out = (int **) R_alloc((size_t) (R > 0 ? R : 0) + 1, sizeof(int *));
  for (int r = 0; r < R; r++) {
    SEXP m = allocMatrix(INTSXP, n, D);
    SET_VECTOR_ELT(result, r, m);
    out[r] = INTEGER(m);
  }
  count_null_tables(&tab, asInteger(sexp_model), R, asInteger(sexp_seed), out);
  UNPROTECT(1);
  return result;
}


//======================================================
// R interface: community breadth. For a table (`margin`
// as in ecomatrix.c) and b (one breadth per feature, NA
// to leave a feature out): per sample, the mean of b over
// its features with a value > 0, weighted by the values
// (weighted = 1) or not. NA for a sample with none.
//======================================================
SEXP C_niche_breadth_community(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_b, SEXP sexp_weighted ) {

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  if (LENGTH(sexp_b) != tab.D) error("`b` must have one value per feature.");  // # nocov

  SEXP result = PROTECT(allocVector(REALSXP, tab.n));
  niche_breadth_community(&tab, REAL(sexp_b), asLogical(sexp_weighted), REAL(result));
  UNPROTECT(1);
  return result;
}


// Hypergeometric draws, for the sampler's tests: n_draws values of
// Hypergeometric(good, bad, sample), from stream 0 of seed.
SEXP C_rng_hypergeom (SEXP sexp_n_draws, SEXP sexp_good, SEXP sexp_bad, SEXP sexp_sample,
                      SEXP sexp_seed) {
  int  nd = asInteger(sexp_n_draws);
  SEXP out = PROTECT(allocVector(REALSXP, nd));
  rng_t rng;
  rng_seed(&rng, (uint64_t) (int64_t) asInteger(sexp_seed), 0);
  int64_t good = (int64_t) asReal(sexp_good), bad = (int64_t) asReal(sexp_bad);
  int64_t smp  = (int64_t) asReal(sexp_sample);
  for (int i = 0; i < nd; i++) REAL(out)[i] = (double) rng_hypergeom(&rng, good, bad, smp);
  UNPROTECT(1);
  return out;
}

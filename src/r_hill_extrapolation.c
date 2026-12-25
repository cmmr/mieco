// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/hill_extrapolation.c.

#include "mieco.h"
#include "hill_extrapolation.h"


// counts, margin: the table (whole numbers). size_pos, size_depth: n + 1
// offsets and each size row's depth (>= 1, or Inf). cov_pos, cov_level,
// cov_given: n + 1 offsets, each coverage row's level (0, 1], and the
// depth of its point estimate if known (else NaN, to solve for). A NaN
// level is the coverage at the given depth; below N, the depth is then
// solved for too: the smallest whole depth with that coverage (coverage can
// be flat over a range of depths). need:
// which of q = 0, 1, 2 to compute (q = 1 is the costly one). n_boot, seed:
// the bootstrap; boot: NULL, or a list with one numeric matrix per sample
// (rows: the assemblage's species; columns: replicates) to use instead of
// drawing (for testing).
SEXP C_hill_ext (SEXP sexp_counts, SEXP sexp_margin,
                 SEXP sexp_size_pos, SEXP sexp_size_depth,
                 SEXP sexp_cov_pos, SEXP sexp_cov_level, SEXP sexp_cov_given,
                 SEXP sexp_need, SEXP sexp_n_boot, SEXP sexp_seed,
                 SEXP sexp_boot, SEXP sexp_groups, SEXP sexp_n_groups,
                 SEXP sexp_n_threads) {

  init_n_ptrs(48);
  int n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int inc_mode  = (sexp_groups != R_NilValue);
  int n_samples = inc_mode ? asInteger(sexp_n_groups) : em->n_samples;
  if (inc_mode && (LENGTH(sexp_groups) != em->n_samples || n_samples < 1)) {
    free_all();                                   // # nocov
    error("Groups don't match the samples.");     // # nocov
  }

  hill_ext_in_t in = {
    .n          = n_samples,
    .groups     = inc_mode ? INTEGER(sexp_groups) : NULL,
    .size_pos   = INTEGER(sexp_size_pos),
    .size_depth = REAL(sexp_size_depth),
    .n_rows     = LENGTH(sexp_size_depth),
    .cov_pos    = INTEGER(sexp_cov_pos),
    .cov_level  = REAL(sexp_cov_level),
    .cov_given  = REAL(sexp_cov_given),
    .n_cov      = LENGTH(sexp_cov_level),
    .need       = INTEGER(sexp_need),
    .n_boot     = asInteger(sexp_n_boot),
    .seed       = (uint64_t) asInteger(sexp_seed),
    .boot       = NULL,
    .boot_nrow  = NULL
  };

  if (LENGTH(sexp_size_pos) != n_samples + 1 || in.size_pos[n_samples] != in.n_rows ||
      LENGTH(sexp_cov_pos)  != n_samples + 1 || in.cov_pos[n_samples]  != in.n_cov) {
    free_all();                               // # nocov
    error("Rows don't match the samples.");   // # nocov
  }

  // Replicates given, not drawn: a matrix per sample.
  if (in.n_boot > 0 && sexp_boot != R_NilValue) {
    double **boot = (double **) R_alloc((size_t) n_samples, sizeof(double *));
    int     *nrow = (int *)     R_alloc((size_t) n_samples, sizeof(int));
    for (int s = 0; s < n_samples; s++) {
      SEXP hm = VECTOR_ELT(sexp_boot, s);
      int  ok = isReal(hm) && isMatrix(hm) && ncols(hm) >= in.n_boot;
      boot[s] = ok ? REAL(hm)  : NULL;
      nrow[s] = ok ? nrows(hm) : 0;
    }
    in.boot      = boot;
    in.boot_nrow = nrow;
  }

  SEXP sexp_size   = PROTECT(allocMatrix(REALSXP, 4, in.n_rows));
  SEXP sexp_cdepth = PROTECT(allocVector(REALSXP, in.n_cov));
  SEXP sexp_cov    = PROTECT(allocMatrix(REALSXP, 4, in.n_cov));
  SEXP sexp_asy    = PROTECT(allocMatrix(REALSXP, 3, n_samples));
  SEXP sexp_info   = PROTECT(allocMatrix(REALSXP, 14, n_samples));
  SEXP sexp_sd     = PROTECT(allocVector(REALSXP, (in.n_boot > 0) ? hill_ext_n_sd(&in) : 0));
  SEXP sexp_vpos   = PROTECT(allocVector(INTSXP, n_samples + 1));
  SEXP sexp_clevel = PROTECT(allocVector(REALSXP, in.n_cov));

  hill_ext_out_t out = {
    .size      = REAL(sexp_size),
    .cov_depth = REAL(sexp_cdepth),
    .cov       = REAL(sexp_cov),
    .asy       = REAL(sexp_asy),
    .info      = REAL(sexp_info),
    .sd        = REAL(sexp_sd),
    .val_pos   = INTEGER(sexp_vpos),
    .cov_level = REAL(sexp_clevel)
  };
  hill_ext(em, &in, n_threads, &out);

  const char *nms[] = {"size", "cov_depth", "cov", "asy", "info", "sd", "val_pos", "cov_level"};
  SEXP sexp_result = PROTECT(allocVector(VECSXP, 8));
  SEXP sexp_names  = PROTECT(allocVector(STRSXP, 8));
  SET_VECTOR_ELT(sexp_result, 0, sexp_size);
  SET_VECTOR_ELT(sexp_result, 1, sexp_cdepth);
  SET_VECTOR_ELT(sexp_result, 2, sexp_cov);
  SET_VECTOR_ELT(sexp_result, 3, sexp_asy);
  SET_VECTOR_ELT(sexp_result, 4, sexp_info);
  SET_VECTOR_ELT(sexp_result, 5, sexp_sd);
  SET_VECTOR_ELT(sexp_result, 6, sexp_vpos);
  SET_VECTOR_ELT(sexp_result, 7, sexp_clevel);
  for (int j = 0; j < 8; j++) SET_STRING_ELT(sexp_names, j, mkChar(nms[j]));
  setAttrib(sexp_result, R_NamesSymbol, sexp_names);

  free_all();
  UNPROTECT(10);
  return sexp_result;
}


// Binomial draws, for the sampler's tests: n_draws values of Bin(n, p).
SEXP C_rng_binom (SEXP sexp_n_draws, SEXP sexp_n, SEXP sexp_p, SEXP sexp_seed) {
  int  nd = asInteger(sexp_n_draws);
  SEXP out = PROTECT(allocVector(REALSXP, nd));
  rng_t rng;
  rng_seed(&rng, (uint64_t) asInteger(sexp_seed), 0);
  int64_t n = (int64_t) asReal(sexp_n);
  double  p = asReal(sexp_p);
  for (int i = 0; i < nd; i++) REAL(out)[i] = (double) rng_binom(&rng, n, p);
  UNPROTECT(1);
  return out;
}


// Multinomial draws, for the sampler's tests: n_draws columns of
// Multinom(n, p), each from its own stream (seed, draw).
SEXP C_rng_multinom (SEXP sexp_n_draws, SEXP sexp_n, SEXP sexp_p, SEXP sexp_seed) {
  int     nd = asInteger(sexp_n_draws), d = LENGTH(sexp_p);
  SEXP    out = PROTECT(allocMatrix(REALSXP, d, nd));
  int64_t *cnt = (int64_t *) R_alloc((size_t) (d > 0 ? d : 1), sizeof(int64_t));
  for (int b = 0; b < nd; b++) {
    rng_t rng;
    rng_seed(&rng, (uint64_t) asInteger(sexp_seed), (uint64_t) b);
    rng_multinom(&rng, (int64_t) asReal(sexp_n), REAL(sexp_p), d, cnt);
    for (int i = 0; i < d; i++) REAL(out)[(size_t) b * d + i] = (double) cnt[i];
  }
  UNPROTECT(1);
  return out;
}

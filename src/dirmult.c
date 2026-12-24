// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/dirmult.c.

#include "mieco.h"
#include "dirmult.h"


//======================================================
// R interface for dirmult_ttest().
//
// sexp_side:    per sample of the table: 1 treatment,
//               2 reference, 0 not in the contrast.
// sexp_prob:    the t quantile of the interval (0.975 for
//               a 95% interval).
// sexp_scale:   the scale model's sd, in log2 units (0 for
//               none), negative to negate the shifts (when
//               the reference group sorts first).
// sexp_given:   NULL, or n x D x n_draws Gamma draws to use
//               instead of sampling (tests).
// sexp_details: TRUE also returns each draw's difference,
//               se, dof, t, tail probability, bounds,
//               pooled sd and mean (n_draws x D matrices,
//               natural logs), and each draw's scale shift.
//
// Returns list(t, log2_fc, ci_lower, ci_upper, p_value,
// pooled_sd, mean, effect[, draws, shift]).
//======================================================
SEXP C_dirmult_ttest(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_side, SEXP sexp_pseudocount,
    SEXP sexp_n_draws, SEXP sexp_prob, SEXP sexp_scale, SEXP sexp_seed,
    SEXP sexp_given, SEXP sexp_details, SEXP sexp_n_threads ) {

  double pc      = asReal(sexp_pseudocount);
  int    n_draws = asInteger(sexp_n_draws);
  double prob    = asReal(sexp_prob);
  double sc_sd   = asReal(sexp_scale);
  int    details = asLogical(sexp_details);
  int    n_thr   = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  // The table, copied out of the ecomatrix into R's memory, so that an
  // interrupt between draws leaks nothing.
  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int n   = em->n_samples;
  int D   = em->n_otus;
  int nnz = em->nnz;

  int    *pos = (int *)    R_alloc((size_t) n + 1,   sizeof(int));
  int    *otu = (int *)    R_alloc((size_t) nnz + 1, sizeof(int));
  double *val = (double *) R_alloc((size_t) nnz + 1, sizeof(double));
  memcpy(pos, em->pos_vec, ((size_t) n + 1) * sizeof(int));
  if (nnz) {
    memcpy(otu, em->otu_vec, (size_t) nnz * sizeof(int));
    memcpy(val, em->val_vec, (size_t) nnz * sizeof(double));
  }
  free_all();

  SEXP sexp_t     = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_delta = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_lower = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_upper = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_pval  = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_psd   = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_mean  = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_eff   = PROTECT(allocVector(REALSXP, D));

  dirmult_ttest_t out;
  memset(&out, 0, sizeof(out));
  out.t         = REAL(sexp_t);
  out.log2_fc   = REAL(sexp_delta);
  out.ci_lower  = REAL(sexp_lower);
  out.ci_upper  = REAL(sexp_upper);
  out.p_value   = REAL(sexp_pval);
  out.pooled_sd = REAL(sexp_psd);
  out.mean      = REAL(sexp_mean);
  out.effect    = REAL(sexp_eff);

  SEXP sexp_draws = R_NilValue;
  if (details) {
    sexp_draws = allocVector(VECSXP, 9);
    PROTECT(sexp_draws);
    const char *nms[] = {
      "diff", "se", "dof", "t", "p_tail", "lower", "upper", "pooled_sd", "mean" };
    SEXP names = PROTECT(allocVector(STRSXP, 9));
    for (int k = 0; k < 9; k++) {
      SEXP mat = allocMatrix(REALSXP, n_draws, D);
      SET_VECTOR_ELT(sexp_draws, k, mat);
      out.draws[k] = REAL(mat);
      SET_STRING_ELT(names, k, mkChar(nms[k]));
    }
    setAttrib(sexp_draws, R_NamesSymbol, names);
    UNPROTECT(1);
  }
  else {
    PROTECT(sexp_draws);
  }

  SEXP sexp_shift = PROTECT(allocVector(REALSXP, n_draws));
  out.shift = REAL(sexp_shift);

  dirmult_ttest(
    n, D, pos, otu, val, INTEGER(sexp_side), pc, n_draws, prob, sc_sd,
    asInteger(sexp_seed), isNull(sexp_given) ? NULL : REAL(sexp_given), n_thr,
    &out );

  int  n_out  = details ? 10 : 8;
  SEXP result = PROTECT(allocVector(VECSXP, n_out));
  SEXP names  = PROTECT(allocVector(STRSXP, n_out));
  SET_VECTOR_ELT(result, 0, sexp_t);     SET_STRING_ELT(names, 0, mkChar("t"));
  SET_VECTOR_ELT(result, 1, sexp_delta); SET_STRING_ELT(names, 1, mkChar("log2_fc"));
  SET_VECTOR_ELT(result, 2, sexp_lower); SET_STRING_ELT(names, 2, mkChar("ci_lower"));
  SET_VECTOR_ELT(result, 3, sexp_upper); SET_STRING_ELT(names, 3, mkChar("ci_upper"));
  SET_VECTOR_ELT(result, 4, sexp_pval);  SET_STRING_ELT(names, 4, mkChar("p_value"));
  SET_VECTOR_ELT(result, 5, sexp_psd);   SET_STRING_ELT(names, 5, mkChar("pooled_sd"));
  SET_VECTOR_ELT(result, 6, sexp_mean);  SET_STRING_ELT(names, 6, mkChar("mean"));
  SET_VECTOR_ELT(result, 7, sexp_eff);   SET_STRING_ELT(names, 7, mkChar("effect"));
  if (details) {
    SET_VECTOR_ELT(result, 8, sexp_draws);
    SET_STRING_ELT(names, 8, mkChar("draws"));
    SET_VECTOR_ELT(result, 9, sexp_shift);
    SET_STRING_ELT(names, 9, mkChar("shift"));
  }
  setAttrib(result, R_NamesSymbol, names);

  UNPROTECT(12);
  return result;
}

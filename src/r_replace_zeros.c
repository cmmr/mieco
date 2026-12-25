// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/replace_zeros.c.

#include "mieco.h"
#include "replace_zeros.h"


//======================================================
// R interface: the zeros of a table, for the checks that
// every zero replacement shares. A list of
//   sample_zeros:     the number of zeros in each sample;
//   feature_nonzeros: the number of samples in which each
//                     feature is non-zero.
//======================================================
SEXP C_zero_counts(SEXP sexp_counts, SEXP sexp_margin) {

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int ns = em->n_samples;
  int D  = em->n_otus;

  SEXP sexp_sz = PROTECT(allocVector(INTSXP, ns));
  SEXP sexp_fn = PROTECT(allocVector(INTSXP, D));

  zero_counts(em, INTEGER(sexp_sz), INTEGER(sexp_fn));

  SEXP result = PROTECT(allocVector(VECSXP, 2));
  SEXP names  = PROTECT(allocVector(STRSXP, 2));
  SET_VECTOR_ELT(result, 0, sexp_sz);
  SET_VECTOR_ELT(result, 1, sexp_fn);
  SET_STRING_ELT(names, 0, mkChar("sample_zeros"));
  SET_STRING_ELT(names, 1, mkChar("feature_nonzeros"));
  setAttrib(result, R_NamesSymbol, names);

  free_all();
  UNPROTECT(4);
  return result;
}


//======================================================
// R interface: multi_replace()'s default delta,
// (1.0 / D) ** 2. Python's ** calls the C library's
// pow(), which is not always x * x (R's ^2), so it is
// called here; `two` is volatile so that the compiler
// can't turn pow(x, 2) into x * x.
//======================================================
SEXP C_mult_default_delta(SEXP sexp_D) {
  return ScalarReal(mult_default_delta(asInteger(sexp_D)));
}


//======================================================
// R interface for replace_zeros_mult(): scikit-bio's
// multi_replace() of every sample,
//
//   x = counts / sum(counts)          (closure)
//   r = delta                         where x == 0
//   r = (1 - n_zeros * delta) * x     elsewhere
//
// sexp_delta: one value, or one per sample. R has
// checked that 1 - n_zeros * delta > 0 and that no
// sample is all zeros.
//
// Returns a dense matrix in the input's orientation:
// samples x features for margin 1, features x samples
// for margin 2.
//======================================================
SEXP C_replace_zeros_mult(SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_delta) {

  int margin = asInteger(sexp_margin);

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int ns = em->n_samples;
  int D  = em->n_otus;

  SEXP result = PROTECT(margin == 1 ? allocMatrix(REALSXP, ns, D) : allocMatrix(REALSXP, D, ns));

  replace_zeros_mult(em, margin, REAL(sexp_delta), length(sexp_delta), REAL(result));

  free_all();
  UNPROTECT(1);
  return result;
}


//======================================================
// R interface for replace_zeros_czm(), _bl(), _sq() and
// _gbm(). With c the counts, n_i = sum_j c_ij the depth
// of sample i and x_ij = c_ij / n_i:
//
//   T_ij = sum_{k != i} c_kj / sum_{k != i} n_k
//          (the other samples' pooled proportion)
//
//   code 0, CZM:  r_ij = frac * threshold / n_i
//   code 1, BL:   r_ij = s_i T_ij / (n_i + s_i), s_i = D
//   code 2, SQ:   ... s_i = sqrt(n_i)
//   code 3, GBM:  ... s_i = 1 / exp(mean_j log T_ij)
//
// for every zero; with `adjust`, an r_ij above
// m_j = min_{k: c_kj > 0} x_kj (strictly) becomes
// frac * m_j. The non-zero parts are x_ij * (1 - the
// sample's sum of r_ij).
//
// R has checked that no sample is all zeros and, for
// the Bayesian codes, that there are at least two
// samples and no feature is zero everywhere (and, for
// GBM, that every feature is non-zero in at least two
// samples, so T_ij > 0).
//
// Every sample is expanded into a dense vector before
// it is summed, so dense and sparse input give the same
// bits. Returns a list of
//   result:     the dense matrix in the input's
//               orientation (samples x features for
//               margin 1, features x samples for 2);
//   kept:       each sample's 1 - sum of r_ij, the
//               factor of its non-zero parts;
//   n_adjusted: the number of imputed values adjusted.
//======================================================
SEXP C_replace_zeros_cmult(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_code,
    SEXP sexp_frac,   SEXP sexp_threshold, SEXP sexp_adjust ) {

  int    margin    = asInteger(sexp_margin);
  int    code      = asInteger(sexp_code);
  double frac      = asReal(sexp_frac);
  double threshold = asReal(sexp_threshold);
  int    adjust    = asLogical(sexp_adjust);

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int ns = em->n_samples;
  int D  = em->n_otus;

  SEXP sexp_res  = PROTECT(margin == 1 ? allocMatrix(REALSXP, ns, D) : allocMatrix(REALSXP, D, ns));
  SEXP sexp_kept = PROTECT(allocVector(REALSXP, ns));

  double n_adjusted = replace_zeros_cmult(
    em, margin, code, frac, threshold, adjust, REAL(sexp_res), REAL(sexp_kept) );

  SEXP result = PROTECT(allocVector(VECSXP, 3));
  SEXP names  = PROTECT(allocVector(STRSXP, 3));
  SET_VECTOR_ELT(result, 0, sexp_res);
  SET_VECTOR_ELT(result, 1, sexp_kept);
  SET_VECTOR_ELT(result, 2, ScalarReal(n_adjusted));
  SET_STRING_ELT(names, 0, mkChar("result"));
  SET_STRING_ELT(names, 1, mkChar("kept"));
  SET_STRING_ELT(names, 2, mkChar("n_adjusted"));
  setAttrib(result, R_NamesSymbol, names);

  free_all();
  UNPROTECT(4);
  return result;
}

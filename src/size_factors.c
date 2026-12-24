// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/size_factors.c.

#include "mieco.h"
#include "norm_css.h"  // CSS_FAST, CSS_STAT
#include "size_factors.h"


//======================================================
// R interface, for size_factors(): the factors, named by
// sample, with attributes "norm_factors" (CSS, TMM),
// "quantile" (CSS), "lib_size" and "reference" (TMM;
// 1-based). css_variant: CSS_FAST, or CSS_STAT for
// cumNormStat()'s rules (css_size_factors_stat()).
//======================================================
SEXP C_size_factors(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_n_threads,
    SEXP sexp_css_variant ) {

  int norm  = asInteger(sexp_norm);
  int n_thr = asInteger(sexp_n_threads);

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int ns = em->n_samples;

  SEXP sexp_sf = PROTECT(allocVector(REALSXP, ns));
  SEXP sexp_nf = PROTECT(allocVector(REALSXP, ns));
  SEXP sexp_ls = PROTECT(allocVector(REALSXP, ns));

  sf_info_t info;
  info.css_variant  = asInteger(sexp_css_variant);
  info.quantile     = NA_REAL;
  info.reference    = -1;
  info.norm_factors = REAL(sexp_nf);
  info.lib_size     = REAL(sexp_ls);

  sf_compute(em, norm, n_thr, NULL, REAL(sexp_sf), &info);

  SEXP names = em->sample_names;
  setAttrib(sexp_sf, R_NamesSymbol, names);

  if (norm == NORM_CSS || norm == NORM_TMM) {
    setAttrib(sexp_nf, R_NamesSymbol, names);
    setAttrib(sexp_sf, install("norm_factors"), sexp_nf);
  }
  if (norm == NORM_CSS) {
    SEXP q = PROTECT(ScalarReal(info.quantile));
    setAttrib(sexp_sf, install("quantile"), q);
    UNPROTECT(1);
  }
  if (norm == NORM_TMM) {
    setAttrib(sexp_ls, R_NamesSymbol, names);
    setAttrib(sexp_sf, install("lib_size"), sexp_ls);
    SEXP r = PROTECT(ScalarInteger(info.reference + 1));
    setAttrib(sexp_sf, install("reference"), r);
    UNPROTECT(1);
  }

  free_all();
  UNPROTECT(3);
  return sexp_sf;
}

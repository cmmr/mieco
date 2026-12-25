// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/metagenomeseq.c.

#include "mieco.h"
#include "metagenomeseq.h"


//======================================================
// metagenomeseq(): the whole of fitFeatureModel().
//
//   counts, margin  The table.
//   norm            A size-factor norm code (CSS by default).
//   use             Per sample, 1 to keep (contrast), 0 to
//                   drop before normalization.
//   x               Per kept sample, 1 treatment, 0 reference.
//   shrink_pos,     spos, szero.
//   shrink_zero
//   v_post          NULL, or the D positive variances to use
//                   in place of squeezeVar()'s (the tests).
//
// Returns list(log_fc, se, adj_factor, n_pos (D x 2),
// mean_log, exclude, zero_exclude, fallback, fitln (D x 4),
// fitzero (D x 5), smode_pos, smode_zero, tau_pos, tau_zero,
// df_prior, s2_prior, fb_df_prior, fb_s2_prior, flags,
// size_factors, norm_factors, quantile, glm_warn).
//======================================================
SEXP C_metagenomeseq(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_use,
    SEXP sexp_x, SEXP sexp_shrink_pos, SEXP sexp_shrink_zero, SEXP sexp_v_post,
    SEXP sexp_n_threads ) {

  int norm   = asInteger(sexp_norm);
  int n_thr  = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int D = em->n_otus;
  const int *use = sexp_use == R_NilValue ? NULL : INTEGER(sexp_use);

  const char *nms[] = {
    "log_fc", "se", "adj_factor", "n_pos", "mean_log", "exclude",
    "zero_exclude", "fallback", "fitln", "fitzero", "smode_pos", "smode_zero",
    "tau_pos", "tau_zero", "df_prior", "s2_prior", "fb_df_prior", "fb_s2_prior",
    "flags", "size_factors", "norm_factors", "quantile", "glm_warn", "scaling", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_lfc = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 0, s_lfc);
  SEXP s_se  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 1, s_se);
  SEXP s_adj = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 2, s_adj);
  SEXP s_np  = allocMatrix(INTSXP, D, 2);  SET_VECTOR_ELT(result, 3, s_np);
  SEXP s_ml  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 4, s_ml);
  SEXP s_ex  = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 5, s_ex);
  SEXP s_zx  = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 6, s_zx);
  SEXP s_fb  = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 7, s_fb);
  SEXP s_fl  = allocMatrix(REALSXP, D, 4); SET_VECTOR_ELT(result, 8, s_fl);
  SEXP s_fz  = allocMatrix(REALSXP, D, 5); SET_VECTOR_ELT(result, 9, s_fz);
  SEXP s_gw  = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 22, s_gw);

  mgs_ffm_t out;
  out.log_fc       = REAL(s_lfc);
  out.se           = REAL(s_se);
  out.adj_factor   = REAL(s_adj);
  out.n_pos        = INTEGER(s_np);
  out.mean_log     = REAL(s_ml);
  out.exclude      = LOGICAL(s_ex);
  out.zero_exclude = LOGICAL(s_zx);
  out.fallback     = LOGICAL(s_fb);
  out.fitln        = REAL(s_fl);
  out.fitzero      = REAL(s_fz);
  out.glm_warn     = INTEGER(s_gw);

  metagenomeseq_ffm(
    em, norm, use, REAL(sexp_x), asLogical(sexp_shrink_pos),
    asLogical(sexp_shrink_zero),
    sexp_v_post == R_NilValue ? NULL : REAL(sexp_v_post), n_thr, &out );

  SET_VECTOR_ELT(result, 10, ScalarReal(out.smode_pos));
  SET_VECTOR_ELT(result, 11, ScalarReal(out.smode_zero));
  SET_VECTOR_ELT(result, 12, ScalarReal(out.tau_pos));
  SET_VECTOR_ELT(result, 13, ScalarReal(out.tau_zero));
  SET_VECTOR_ELT(result, 14, ScalarReal(out.df_prior));
  SET_VECTOR_ELT(result, 15, ScalarReal(out.s2_prior));
  SET_VECTOR_ELT(result, 16, ScalarReal(out.fb_df_prior));
  SET_VECTOR_ELT(result, 17, ScalarReal(out.fb_s2_prior));
  SET_VECTOR_ELT(result, 18, ScalarInteger(out.flags));

  size_t n = (size_t) out.n;
  SEXP s_sf = allocVector(REALSXP, out.n);  SET_VECTOR_ELT(result, 19, s_sf);
  SEXP s_nf = allocVector(REALSXP, out.n);  SET_VECTOR_ELT(result, 20, s_nf);
  SEXP s_sc = allocVector(REALSXP, out.n);  SET_VECTOR_ELT(result, 23, s_sc);
  memcpy(REAL(s_sf), out.size_factors, n * sizeof(double));
  memcpy(REAL(s_nf), out.norm_factors, n * sizeof(double));
  memcpy(REAL(s_sc), out.scaling,      n * sizeof(double));
  SET_VECTOR_ELT(result, 21, ScalarReal(out.quantile));

  UNPROTECT(1);
  return result;
}


//======================================================
// metagenomeseq_zig(): the EM of .do_fitZig(), with the
// default zero model ~ 1 + log(libSize).
//
//   X            n x P count design (with the scaling
//                column when css_offset).
//   df_modified  dfMethod = "modified".
//   max_iters    maxit; tol: tol.
//   want_z       1: return z too (the tests).
//
// Returns list(coef, stdev_unscaled (D x P), sigma, df,
// amean, n_effective, active, zero_coef, zero_sigma,
// n_iters, lib_size, z (n x D, or NULL), nll).
//======================================================
SEXP C_metagenomeseq_zig(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_X, SEXP sexp_df_modified,
    SEXP sexp_max_iters, SEXP sexp_tol, SEXP sexp_n_threads, SEXP sexp_want_z ) {

  int    n_thr     = asInteger(sexp_n_threads);
  int    max_iters = asInteger(sexp_max_iters);
  double tol       = asReal(sexp_tol);
  if (n_thr < 1) n_thr = 1;

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int n = em->n_samples, D = em->n_otus;
  SEXP dims = getAttrib(sexp_X, R_DimSymbol);
  if (INTEGER(dims)[0] != n) { free_all(); error("The design must have one row per sample."); }  // # nocov
  int P = INTEGER(dims)[1];

  // The samples' names, for a message.
  const char **names = NULL;
  SEXP nm = em->sample_names;
  if (nm != R_NilValue && TYPEOF(nm) == STRSXP) {
    names = (const char **) R_alloc((size_t) n + 1, sizeof(char *));
    for (int s = 0; s < n; s++)
      names[s] = STRING_ELT(nm, s) != NA_STRING ? CHAR(STRING_ELT(nm, s)) : NULL;
  }

  const char *nms[] = {
    "coef", "stdev_unscaled", "sigma", "df", "amean", "n_effective", "active",
    "zero_coef", "zero_sigma", "n_iters", "lib_size", "z", "nll", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_cf  = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 0, s_cf);
  SEXP s_sdu = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 1, s_sdu);
  SEXP s_sig = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 2, s_sig);
  SEXP s_df  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 3, s_df);
  SEXP s_am  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 4, s_am);
  SEXP s_ne  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 5, s_ne);
  SEXP s_act = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 6, s_act);
  SEXP s_zc  = allocVector(REALSXP, 2);    SET_VECTOR_ELT(result, 7, s_zc);
  SEXP s_lib = allocVector(REALSXP, n);    SET_VECTOR_ELT(result, 10, s_lib);
  SEXP s_nll = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 12, s_nll);

  mgs_zig_t out;
  out.coef        = REAL(s_cf);
  out.sdu         = REAL(s_sdu);
  out.sigma       = REAL(s_sig);
  out.df          = REAL(s_df);
  out.amean       = REAL(s_am);
  out.n_effective = REAL(s_ne);
  out.active      = LOGICAL(s_act);
  out.nll         = REAL(s_nll);
  out.zero_coef   = REAL(s_zc);
  out.lib_size    = REAL(s_lib);

  metagenomeseq_zig(
    em, names, REAL(sexp_X), P, asLogical(sexp_df_modified), max_iters, tol,
    n_thr, &out );

  SET_VECTOR_ELT(result, 8, ScalarReal(out.zero_sigma));
  SET_VECTOR_ELT(result, 9, ScalarInteger(out.n_iters));
  if (asLogical(sexp_want_z)) {
    SEXP s_z = allocMatrix(REALSXP, n, D);
    SET_VECTOR_ELT(result, 11, s_z);
    memcpy(REAL(s_z), out.z, (size_t) n * D * sizeof(double));
  }

  UNPROTECT(1);
  return result;
}


//======================================================
// For the tests: mgs_density_mode() of x, c(mode, bw).
//======================================================
SEXP C_mgs_density_mode (SEXP sexp_x) {
  double bw, mode = mgs_density_mode(REAL(sexp_x), LENGTH(sexp_x), &bw);
  SEXP res = PROTECT(allocVector(REALSXP, 2));
  REAL(res)[0] = mode;
  REAL(res)[1] = bw;
  UNPROTECT(1);
  return res;
}

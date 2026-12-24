// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/dirmult_lm.c.

#include "mieco.h"
#include "dirmult_lm.h"


// p.adjust() of one design column's tails, through R: `call` is
// sexp_padj(in).
typedef struct { SEXP in, call; } dl_padj_t;

static void dl_padj (const double *p, int D, double *out, void *ctx) {
  const dl_padj_t *pj = (const dl_padj_t *) ctx;
  memcpy(REAL(pj->in), p, (size_t) D * sizeof(double));
  SEXP r = eval(pj->call, R_GlobalEnv);
  if (TYPEOF(r) != REALSXP || XLENGTH(r) != D) error("p.adjust() failed.");  // # nocov
  memcpy(out, REAL(r), (size_t) D * sizeof(double));
}


//======================================================
// R interface for dirmult_lm().
//
// sexp_X:       n x P design (full rank).
// sexp_se_type: 0 classical, 1 HC0, 2 HC3.
// sexp_mode:    0 clr, 1 tss, 2 load, 3 given scale.
// sexp_sd:      gamma (clr, tss), in log2 units.
// sexp_mu:      log2 load per sample (load), or NULL.
// sexp_lsd:     load_sd per sample (load), or NULL.
// sexp_groups:  1-based random-intercept groups, or NULL.
// sexp_padj:    function(p) of the adjusted p-values, or
//               NULL for none.
// sexp_given:   NULL, or n x D x n_draws Gamma draws.
// sexp_gscale:  NULL, or n x n_draws log2 scales (mode 3).
// sexp_details: TRUE also returns each draw's estimate,
//               se, df, p_lower, p_upper (P x D x n_draws),
//               scale (n x n_draws, log2: Y - log2 comp)
//               and shift (P or n x n_draws: L, or the
//               load's normal deviates times load_sd).
//
// Returns list(estimate, se, df (P x D), p_value,
// p_adjusted (P x D), resid_sd, mean (D)[, details]).
//======================================================
SEXP C_dirmult_lm(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_pseudocount, SEXP sexp_n_draws,
    SEXP sexp_X, SEXP sexp_se_type, SEXP sexp_mode, SEXP sexp_sd, SEXP sexp_mu,
    SEXP sexp_lsd, SEXP sexp_groups, SEXP sexp_padj, SEXP sexp_seed,
    SEXP sexp_given, SEXP sexp_gscale, SEXP sexp_details, SEXP sexp_n_threads ) {

  double pc      = asReal(sexp_pseudocount);
  int    n_draws = asInteger(sexp_n_draws);
  int    se_type = asInteger(sexp_se_type);
  int    mode    = asInteger(sexp_mode);
  double gam     = asReal(sexp_sd);
  int    details = asLogical(sexp_details);
  int    n_thr   = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  // The table, copied out of the ecomatrix into R's memory.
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

  int P = ncols(sexp_X);
  if (nrows(sexp_X) != n) error("The design must have one row per sample.");  // # nocov
  const double *X = REAL(sexp_X);

  const char *nms[] = {
    "estimate", "se", "df", "p_value", "p_adjusted", "resid_sd", "mean", "details", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_est  = allocMatrix(REALSXP, P, D); SET_VECTOR_ELT(result, 0, s_est);
  SEXP s_se   = allocMatrix(REALSXP, P, D); SET_VECTOR_ELT(result, 1, s_se);
  SEXP s_df   = allocMatrix(REALSXP, P, D); SET_VECTOR_ELT(result, 2, s_df);
  SEXP s_p    = allocMatrix(REALSXP, P, D); SET_VECTOR_ELT(result, 3, s_p);
  SEXP s_padj = allocMatrix(REALSXP, P, D); SET_VECTOR_ELT(result, 4, s_padj);
  SEXP s_rsd  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 5, s_rsd);
  SEXP s_mean = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 6, s_mean);

  dirmult_lm_t out;
  memset(&out, 0, sizeof(out));
  out.estimate   = REAL(s_est);
  out.se         = REAL(s_se);
  out.df         = REAL(s_df);
  out.p_value    = REAL(s_p);
  out.p_adjusted = REAL(s_padj);
  out.resid_sd   = REAL(s_rsd);
  out.mean       = REAL(s_mean);
  size_t PD = (size_t) P * D;

  int n_shift = mode == 2 ? n : P;
  if (details) {
    const char *dn[] = { "estimate", "se", "df", "p_lower", "p_upper", "scale", "shift", "" };
    SEXP det = mkNamed(VECSXP, dn);
    SET_VECTOR_ELT(result, 7, det);
    SEXP dim = PROTECT(allocVector(INTSXP, 3));
    INTEGER(dim)[0] = P; INTEGER(dim)[1] = D; INTEGER(dim)[2] = n_draws;
    double **ptr[] = {
      &out.d_estimate, &out.d_se, &out.d_df, &out.d_p_lower, &out.d_p_upper };
    for (int k = 0; k < 5; k++) {
      SEXP a = allocVector(REALSXP, (R_xlen_t) PD * n_draws);
      SET_VECTOR_ELT(det, k, a);
      setAttrib(a, R_DimSymbol, dim);
      *ptr[k] = REAL(a);
    }
    SEXP a = allocMatrix(REALSXP, n, n_draws);       SET_VECTOR_ELT(det, 5, a); out.d_scale = REAL(a);
    SEXP b = allocMatrix(REALSXP, n_shift, n_draws); SET_VECTOR_ELT(det, 6, b); out.d_shift = REAL(b);
    UNPROTECT(1);
  }

  // p.adjust() of one design column's tails, through R.
  dl_padj_t pj;
  int  n_prot  = 1;
  if (!isNull(sexp_padj)) {
    pj.in   = PROTECT(allocVector(REALSXP, D));
    pj.call = PROTECT(lang2(sexp_padj, pj.in));
    n_prot   += 2;
  }

  dirmult_lm_args_t a = {
    n, D, pos, otu, val, pc, n_draws, X, P, se_type, mode, gam,
    isNull(sexp_mu)     ? NULL : REAL(sexp_mu),
    isNull(sexp_lsd)    ? NULL : REAL(sexp_lsd),
    isNull(sexp_groups) ? NULL : INTEGER(sexp_groups),
    asInteger(sexp_seed),
    isNull(sexp_given)  ? NULL : REAL(sexp_given),
    isNull(sexp_gscale) ? NULL : REAL(sexp_gscale),
    isNull(sexp_padj)   ? NULL : dl_padj, &pj
  };
  dirmult_lm(&a, n_thr, &out);

  UNPROTECT(n_prot);
  return result;
}

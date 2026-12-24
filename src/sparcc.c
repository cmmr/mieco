// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/sparcc.c.

#include "mieco.h"
#include "sparcc.h"


//======================================================
// R interface for sparcc().
//
// sexp_given:   n x D x n_draws log abundances, or NULL.
// sexp_block:   pairs per stored block (0: from SP_STORE_MAX).
// sexp_details: also return every draw's rho, exclusions
//               and variances, and the nulls' medians.
//======================================================
SEXP C_sparcc(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_n_draws, SEXP sexp_max_excl,
    SEXP sexp_thresh, SEXP sexp_perms, SEXP sexp_seed, SEXP sexp_given,
    SEXP sexp_block, SEXP sexp_details, SEXP sexp_n_threads ) {

  int n_draws = asInteger(sexp_n_draws);
  int Kmax    = asInteger(sexp_max_excl);
  int B       = asInteger(sexp_perms);
  int details = asLogical(sexp_details);
  int n_thr   = asInteger(sexp_n_threads);

  init_n_ptrs(30);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int D = em->n_otus;
  size_t P = (size_t) D * (D - 1) / 2;
  if ((size_t) Kmax > P) Kmax = (int) P;   // no more pairs to exclude

  SEXP sexp_rho  = PROTECT(allocVector(REALSXP, (R_xlen_t) P));
  SEXP sexp_w2   = PROTECT(allocMatrix(REALSXP, D, n_draws));
  SEXP sexp_nex  = PROTECT(allocVector(INTSXP, n_draws));
  SEXP sexp_stop = PROTECT(allocVector(INTSXP, n_draws));
  SEXP sexp_all  = PROTECT(details ? allocMatrix(REALSXP, n_draws, (int) P) : allocVector(REALSXP, 0));
  SEXP sexp_exc  = PROTECT(details ? allocMatrix(INTSXP, Kmax > 0 ? Kmax : 1, n_draws) : allocVector(INTSXP, 0));
  SEXP sexp_pval = PROTECT(allocVector(REALSXP, B > 0 ? (R_xlen_t) P : 0));
  SEXP sexp_null = PROTECT(details && B > 0 ? allocMatrix(REALSXP, (int) P, B) : allocVector(REALSXP, 0));
  SEXP sexp_var  = PROTECT(allocVector(REALSXP, D));

  sparcc_result_t res;
  res.rho            = REAL(sexp_rho);
  res.variances      = REAL(sexp_var);
  res.p_value        = REAL(sexp_pval);
  res.draw_variances = REAL(sexp_w2);
  res.n_exclusions   = INTEGER(sexp_nex);
  res.stop           = INTEGER(sexp_stop);
  res.draw_rho       = REAL(sexp_all);
  res.exclusions     = INTEGER(sexp_exc);
  res.null_rho       = REAL(sexp_null);

  sparcc(   // Releases em.
    em, n_draws, Kmax, asReal(sexp_thresh), B, asInteger(sexp_seed),
    isNull(sexp_given) ? NULL : REAL(sexp_given), (size_t) asReal(sexp_block),
    details, n_thr, &res );

  const char *nm[] = { "rho", "variances", "p_value", "n_nonpos", "n_draws_nonpos",
                       "draw_variances", "n_exclusions", "draw_rho", "exclusions", "null_rho",
                       "stop" };
  SEXP out   = PROTECT(allocVector(VECSXP, 11));
  SEXP names = PROTECT(allocVector(STRSXP, 11));
  SET_VECTOR_ELT(out, 0, sexp_rho);
  SET_VECTOR_ELT(out, 1, sexp_var);
  SET_VECTOR_ELT(out, 2, sexp_pval);
  SET_VECTOR_ELT(out, 3, ScalarInteger(res.n_nonpos));
  SET_VECTOR_ELT(out, 4, ScalarInteger(res.n_draws_nonpos));
  SET_VECTOR_ELT(out, 5, sexp_w2);
  SET_VECTOR_ELT(out, 6, sexp_nex);
  SET_VECTOR_ELT(out, 7, sexp_all);
  SET_VECTOR_ELT(out, 8, sexp_exc);
  SET_VECTOR_ELT(out, 9, sexp_null);
  SET_VECTOR_ELT(out, 10, sexp_stop);
  for (int k = 0; k < 11; k++) SET_STRING_ELT(names, k, mkChar(nm[k]));
  setAttrib(out, R_NamesSymbol, names);

  UNPROTECT(11);
  return out;
}

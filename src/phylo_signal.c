// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/phylo_signal.c.

#include "mieco.h"
#include "phylo_signal.h"


//======================================================
// R interface: the optima.
//
//   sexp_counts, sexp_margin  The table (any type that
//                             new_ecomatrix() reads).
//   sexp_env                  n x k double matrix, the
//                             variables, one row per sample.
//
// Returns list(optima = p x k matrix (NaN for a taxon
// absent from every sample), weight = p sums of relative
// abundances).
//======================================================
SEXP C_ps_optima (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_env) {

  init_n_ptrs(20);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int n = em->n_samples, p = em->n_otus, k = ncols(sexp_env);
  if (nrows(sexp_env) != n) { free_all(); error("`env` must have one row per sample."); } // # nocov

  SEXP sexp_opt = PROTECT(allocMatrix(REALSXP, p, k));
  SEXP sexp_w   = PROTECT(allocVector(REALSXP, p));

  ps_optima(em, REAL(sexp_env), k, REAL(sexp_opt), REAL(sexp_w));

  free_all();

  SEXP sexp_res = PROTECT(allocVector(VECSXP, 2));
  SEXP sexp_nms = PROTECT(allocVector(STRSXP, 2));
  SET_VECTOR_ELT(sexp_res, 0, sexp_opt); SET_STRING_ELT(sexp_nms, 0, mkChar("optima"));
  SET_VECTOR_ELT(sexp_res, 1, sexp_w);   SET_STRING_ELT(sexp_nms, 1, mkChar("weight"));
  setAttrib(sexp_res, R_NamesSymbol, sexp_nms);

  UNPROTECT(4);
  return sexp_res;
}



//======================================================
// R interface: the patristic distances among the T tips
// of a binary tree (C_philr_tree()'s edges: tips 0 ..
// T - 1, internal nodes T .. 2T - 2), as a packed lower
// triangle (T >= 2).
//======================================================
SEXP C_patristic (SEXP sexp_epar, SEXP sexp_echd, SEXP sexp_elen,
                  SEXP sexp_T, SEXP sexp_cpus) {

  int T = asInteger(sexp_T), cpus = asInteger(sexp_cpus);
  if (T < 2 || length(sexp_epar) != 2 * T - 2 || length(sexp_echd) != 2 * T - 2 ||
      length(sexp_elen) != 2 * T - 2)
    error("Invalid arguments to C_patristic()."); // # nocov

  size_t N = (size_t) T * (T - 1) / 2;
  SEXP sexp_d = PROTECT(allocVector(REALSXP, (R_xlen_t) N));

  patristic(T, INTEGER(sexp_epar), INTEGER(sexp_echd), REAL(sexp_elen), cpus, REAL(sexp_d));

  UNPROTECT(1);
  return sexp_d;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/assoc_rmt.c.

#include "mieco.h"
#include "assoc_rmt.h"


//======================================================
// R interface.
//
// v:     |r| of every pair, packed by column as in a
//        dist (p(p - 1)/2 values, none NA).
// p:     features.
// t:     the cutoffs.
// cpus:  threads.
//
// Returns list(n_nodes, n_edges, eigenvalues): for each
// cutoff, the features with an edge (a pair with
// |r| >= t and |r| > 0), the edges, and the eigenvalues
// of their matrix (decreasing; none below 2 features).
//======================================================
SEXP C_assoc_rmt(SEXP sexp_v, SEXP sexp_p, SEXP sexp_t, SEXP sexp_cpus) {

  int p    = asInteger(sexp_p);
  int cpus = asInteger(sexp_cpus);
  int nt   = LENGTH(sexp_t);
  if (p < 2 || cpus < 1 || (double) LENGTH(sexp_v) != (double) p * (p - 1) / 2)
    error("Invalid arguments to C_assoc_rmt()."); // # nocov

  const double *v = REAL(sexp_v);
  const double *t = REAL(sexp_t);

  SEXP res = PROTECT(allocVector(VECSXP, 3));
  SEXP sk  = PROTECT(allocVector(INTSXP,  nt)); SET_VECTOR_ELT(res, 0, sk);
  SEXP se  = PROTECT(allocVector(REALSXP, nt)); SET_VECTOR_ELT(res, 1, se);
  SEXP sev = PROTECT(allocVector(VECSXP,  nt)); SET_VECTOR_ELT(res, 2, sev);
  int *k = INTEGER(sk);

  assoc_rmt_count(v, p, t, nt, k, REAL(se));

  double **out = (double **) R_alloc((size_t) nt > 0 ? (size_t) nt : 1, sizeof(double *));
  for (int c = 0; c < nt; c++) {
    SEXP ev = allocVector(REALSXP, k[c] >= 2 ? k[c] : 0);
    SET_VECTOR_ELT(sev, c, ev);
    out[c] = REAL(ev);
  }

  assoc_rmt_eigenvalues(v, p, t, nt, k, cpus, out);

  UNPROTECT(4);
  return res;
}


//======================================================
// rmt_spacings(): the spacings, with their attribute
// n_outliers, or NULL; and rmt_chisq().
//======================================================
SEXP C_rmt_spacings (SEXP sexp_ev, SEXP sexp_gaussian) {
  int     n = LENGTH(sexp_ev), n_out;
  double *s = (double *) R_alloc((size_t) n + 1, sizeof(double));
  int     m = rmt_spacings(REAL(sexp_ev), n, asLogical(sexp_gaussian), s, &n_out);
  if (!m) return R_NilValue;
  SEXP res = PROTECT(allocVector(REALSXP, m));
  memcpy(REAL(res), s, (size_t) m * sizeof(double));
  SEXP out = PROTECT(ScalarInteger(n_out));
  setAttrib(res, install("n_outliers"), out);
  UNPROTECT(2);
  return res;
}

SEXP C_rmt_chisq (SEXP sexp_s, SEXP sexp_goe) {
  SEXP res = PROTECT(allocVector(REALSXP, 3));
  rmt_chisq(REAL(sexp_s), LENGTH(sexp_s), asLogical(sexp_goe), REAL(res));
  UNPROTECT(1);
  return res;
}

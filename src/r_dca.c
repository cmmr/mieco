// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/dca.c.

#include "mieco.h"
#include "dca.h"


//======================================================
//   sexp_counts, sexp_margin   The table.
//   sexp_k                     Axes wanted, at most
//                              min(n, p) - 1.
//   sexp_segments              Segments for detrending.
//   sexp_rescales              Rescaling cycles; 0 for none.
//   sexp_downweight            Downweight rare species?
//
// Returns list(empty) when samples have no observations;
// else list(scores, loadings, eig, eig_final, origin, length,
// w, v, converged): m axes, fewer than asked for when no
// others are left; scores and species scores with their
// weighted mean at 0, which is `origin` from the first
// sample; the eigenvalues of the detrended averaging, and the
// ratio of the samples' to the species' dispersion on the
// finished axes; the gradients' lengths, NA where no sample
// has any variance within it (the axis is only a partition of
// the samples); sqrt(r); and the species' downweights.
//======================================================
SEXP C_dca(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_k, SEXP sexp_segments,
    SEXP sexp_rescales, SEXP sexp_downweight, SEXP sexp_n_threads ) {

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  dca_fit_t s;
  int ok = dca_fit(
    em, asInteger(sexp_k), asInteger(sexp_segments), asInteger(sexp_rescales),
    asLogical(sexp_downweight) == TRUE, asInteger(sexp_n_threads), &s );
  int n = s.n, p = s.p;

  if (!ok) {
    int ne = 0;
    for (int i = 0; i < n; i++) ne += s.empty[i];
    SEXP rows = PROTECT(allocVector(INTSXP, ne));
    for (int i = 0, a = 0; i < n; i++) if (s.empty[i]) INTEGER(rows)[a++] = i + 1;
    const char *names[] = { "empty", "" };
    SEXP out = PROTECT(mkNamed(VECSXP, names));
    SET_VECTOR_ELT(out, 0, rows);
    UNPROTECT(2);
    return out;
  }
  int m = s.m;

  const char *names[] = {
    "scores", "loadings", "eig", "eig_final", "origin", "length", "w", "v",
    "converged", "" };
  SEXP out = PROTECT(mkNamed(VECSXP, names));

  SET_VECTOR_ELT(out, 0, allocMatrix(REALSXP, n, m));
  SET_VECTOR_ELT(out, 1, allocMatrix(REALSXP, p, m));
  memcpy(REAL(VECTOR_ELT(out, 0)), s.scores, (size_t) n * m * sizeof(double));
  memcpy(REAL(VECTOR_ELT(out, 1)), s.loadings, (size_t) p * m * sizeof(double));
  for (int l = 0; l < 4; l++) {
    SET_VECTOR_ELT(out, 2 + l, allocVector(REALSXP, m));
    for (int j = 0; j < m; j++) REAL(VECTOR_ELT(out, 2 + l))[j] = s.stats[(size_t) 4 * j + l];
  }
  SET_VECTOR_ELT(out, 6, allocVector(REALSXP, n));
  memcpy(REAL(VECTOR_ELT(out, 6)), s.w, (size_t) n * sizeof(double));
  if (s.down) {
    SET_VECTOR_ELT(out, 7, allocVector(REALSXP, p));
    memcpy(REAL(VECTOR_ELT(out, 7)), s.down, (size_t) p * sizeof(double));
  }
  SET_VECTOR_ELT(out, 8, ScalarLogical(s.converged));

  UNPROTECT(1);
  return out;
}

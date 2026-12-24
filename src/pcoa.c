// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/pcoa.c.

#include "mieco.h"
#include "pcoa.h"


//======================================================
// `sexp_dist` is a double vector holding a dist object's
// packed lower triangle for `sexp_n` samples (n >= 2).
// Returns list(points, eig, trace, steps, converged,
// resid), with points an n x k matrix of eigenvectors
// scaled by sqrt(eig), or 0 where eig <= 0.
//======================================================
SEXP C_pcoa(SEXP sexp_dist, SEXP sexp_n, SEXP sexp_k, SEXP sexp_n_threads) {

  int n         = asInteger(sexp_n);
  int k         = asInteger(sexp_k);
  int n_threads = asInteger(sexp_n_threads);
  int dims      = n - 1; // B's rank is at most n - 1.

  if (n < 2 || k < 1 || k > dims || n_threads < 1 ||
      XLENGTH(sexp_dist) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_pcoa()."); // # nocov

  SEXP sexp_points = PROTECT(allocMatrix(REALSXP, n, k));
  SEXP sexp_eig    = PROTECT(allocVector(REALSXP, k));
  SEXP sexp_res    = PROTECT(allocVector(REALSXP, k));

  int    steps, converged;
  double trace = pcoa_axes(
    REAL(sexp_dist), n, k, n_threads, REAL(sexp_points), REAL(sexp_eig),
    REAL(sexp_res), &steps, &converged );

  const char *names[] = { "points", "eig", "trace", "steps", "converged", "resid", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_points);
  SET_VECTOR_ELT(sexp_result, 1, sexp_eig);
  SET_VECTOR_ELT(sexp_result, 2, ScalarReal(trace));
  SET_VECTOR_ELT(sexp_result, 3, ScalarInteger(steps));
  SET_VECTOR_ELT(sexp_result, 4, ScalarLogical(converged));
  SET_VECTOR_ELT(sexp_result, 5, sexp_res);

  UNPROTECT(4);
  return sexp_result;
}


//======================================================
// As C_pcoa(), with a negative eigenvalue correction:
// `sexp_correction` 1 (Lingoes) or 2 (Cailliez). Returns
// list(points, eig, trace, steps, converged, resid,
// constant, checked): eig and trace are those of the
// corrected matrix; constant is c1 (Lingoes) or c2
// (Cailliez), or 0 if B had no eigenvalue below
// -sqrt(eps) * trace(B), in which case the rest is exactly
// as from C_pcoa(). `checked` is FALSE if c2 failed its
// check (see the kernel).
//======================================================
SEXP C_pcoa_correct(
    SEXP sexp_dist, SEXP sexp_n, SEXP sexp_k, SEXP sexp_correction,
    SEXP sexp_n_threads ) {

  int n          = asInteger(sexp_n);
  int k          = asInteger(sexp_k);
  int correction = asInteger(sexp_correction);
  int n_threads  = asInteger(sexp_n_threads);
  int dims       = n - 1;

  if (n < 2 || k < 1 || k > dims || n_threads < 1 ||
      (correction != PCOA_LINGOES && correction != PCOA_CAILLIEZ) ||
      XLENGTH(sexp_dist) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_pcoa_correct()."); // # nocov

  SEXP sexp_points = PROTECT(allocMatrix(REALSXP, n, k));
  SEXP sexp_eig    = PROTECT(allocVector(REALSXP, k));
  SEXP sexp_res    = PROTECT(allocVector(REALSXP, k));

  int    steps, converged, checked;
  double constant;
  double trace = pcoa_correct(
    REAL(sexp_dist), n, k, correction, n_threads, REAL(sexp_points),
    REAL(sexp_eig), REAL(sexp_res), &steps, &converged, &constant, &checked );

  const char *names[] = {
    "points", "eig", "trace", "steps", "converged", "resid", "constant", "checked", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_points);
  SET_VECTOR_ELT(sexp_result, 1, sexp_eig);
  SET_VECTOR_ELT(sexp_result, 2, ScalarReal(trace));
  SET_VECTOR_ELT(sexp_result, 3, ScalarInteger(steps));
  SET_VECTOR_ELT(sexp_result, 4, ScalarLogical(converged));
  SET_VECTOR_ELT(sexp_result, 5, sexp_res);
  SET_VECTOR_ELT(sexp_result, 6, ScalarReal(constant));
  SET_VECTOR_ELT(sexp_result, 7, ScalarLogical(checked));

  UNPROTECT(4);
  return sexp_result;
}

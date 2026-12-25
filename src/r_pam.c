// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/pam.c.

#include "mieco.h"
#include "pam.h"


//======================================================
// PAM.
//
// dm:   packed lower triangle (double), checked in R.
// n:    number of samples.
// k:    number of medoids, 1 .. n.
// cpus: threads.
//
// Returns list(medoids, clustering, objective, n_swaps):
// medoids (1-based, ascending); each sample's cluster,
// 1 .. k, numbered in the order of the medoids; the mean
// distance to the nearest medoid after BUILD and after
// SWAP; and the number of swaps made.
//======================================================
SEXP C_pam(SEXP sexp_dm, SEXP sexp_n, SEXP sexp_k, SEXP sexp_cpus) {

  int n         = asInteger(sexp_n);
  int k         = asInteger(sexp_k);
  int n_threads = asInteger(sexp_cpus);

  if (n < 1 || k < 1 || k > n || n_threads < 1 ||
      XLENGTH(sexp_dm) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_pam()."); // # nocov

  SEXP sexp_med = PROTECT(allocVector(INTSXP,  k));
  SEXP sexp_cl  = PROTECT(allocVector(INTSXP,  n));
  SEXP sexp_obj = PROTECT(allocVector(REALSXP, 2));
  SEXP sexp_res = PROTECT(allocVector(VECSXP,  4));

  int n_swaps = pam_cluster(
    REAL(sexp_dm), n, k, n_threads, INTEGER(sexp_med), INTEGER(sexp_cl),
    REAL(sexp_obj) );

  SET_VECTOR_ELT(sexp_res, 0, sexp_med);
  SET_VECTOR_ELT(sexp_res, 1, sexp_cl);
  SET_VECTOR_ELT(sexp_res, 2, sexp_obj);
  SET_VECTOR_ELT(sexp_res, 3, ScalarInteger(n_swaps));

  UNPROTECT(4);
  return sexp_res;
}


//======================================================
// Silhouettes.
//
// cl: each sample's cluster, 1 .. k (integer).
// Returns list(silhouette, neighbor).
//======================================================
SEXP C_silhouette(SEXP sexp_dm, SEXP sexp_n, SEXP sexp_cl, SEXP sexp_k, SEXP sexp_cpus) {

  int n         = asInteger(sexp_n);
  int k         = asInteger(sexp_k);
  int n_threads = asInteger(sexp_cpus);

  if (n < 1 || k < 1 || n_threads < 1 || LENGTH(sexp_cl) != n ||
      XLENGTH(sexp_dm) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_silhouette()."); // # nocov

  SEXP sexp_s   = PROTECT(allocVector(REALSXP, n));
  SEXP sexp_nb  = PROTECT(allocVector(INTSXP,  n));
  SEXP sexp_res = PROTECT(allocVector(VECSXP,  2));

  silhouettes(
    REAL(sexp_dm), n, INTEGER(sexp_cl), k, n_threads, REAL(sexp_s),
    INTEGER(sexp_nb) );

  SET_VECTOR_ELT(sexp_res, 0, sexp_s);
  SET_VECTOR_ELT(sexp_res, 1, sexp_nb);
  UNPROTECT(3);
  return sexp_res;
}


//======================================================
// The Calinski-Harabasz index (see the kernel).
//
// cl:   each sample's cluster, 1 .. k (integer).
// form: 0 for the centroid form, 1 for the medoid form.
// x:    for the medoid form, an n x p matrix (double) of the
//       samples' coordinates, or NULL to use the distances.
//======================================================
SEXP C_calinski(SEXP sexp_dm, SEXP sexp_n, SEXP sexp_cl, SEXP sexp_k, SEXP sexp_form, SEXP sexp_x) {

  int n    = asInteger(sexp_n);
  int k    = asInteger(sexp_k);
  int form = asInteger(sexp_form);

  if (n < 2 || k < 2 || k >= n || LENGTH(sexp_cl) != n ||
      XLENGTH(sexp_dm) != (R_xlen_t) n * (n - 1) / 2 ||
      (!isNull(sexp_x) && (!isReal(sexp_x) || !isMatrix(sexp_x) || nrows(sexp_x) != n)))
    error("Invalid arguments to C_calinski()."); // # nocov

  return ScalarReal(calinski_harabasz(
    REAL(sexp_dm), n, INTEGER(sexp_cl), k, form,
    isNull(sexp_x) ? NULL : REAL(sexp_x),
    isNull(sexp_x) ? 0    : ncols(sexp_x) ));
}

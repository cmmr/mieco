// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/phate.c.

#include "mieco.h"
#include "phate.h"


//======================================================
// dist:      packed distances (double; no NA or < 0).
// n:         samples (n >= 2).
// k:         neighbours, 1 .. n - 1.
// alpha:     the kernel's decay.
// t:         diffusion time, or 0 to choose it.
// t_max:     the largest time tried (>= 3).
// h:         (1 - gamma) / 2.
// n_threads: threads.
//
// Returns list(potential = packed potential distances,
// t, entropy = H(1 .. t_max) or NULL, membership = each
// sample's connected component, top = the largest
// potential in absolute value, vne_ok).
//======================================================
SEXP C_phate(
    SEXP sexp_dist, SEXP sexp_n, SEXP sexp_k, SEXP sexp_alpha, SEXP sexp_t,
    SEXP sexp_t_max, SEXP sexp_h, SEXP sexp_n_threads ) {

  int n         = asInteger(sexp_n);
  int k         = asInteger(sexp_k);
  int t         = asInteger(sexp_t);
  int t_max     = asInteger(sexp_t_max);
  int n_threads = asInteger(sexp_n_threads);

  if (!isReal(sexp_dist) || n < 2 || k < 1 || k > n - 1 || t < 0 || t_max < 3 ||
      n_threads < 1 || XLENGTH(sexp_dist) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_phate()."); // # nocov

  phate_init(REAL(sexp_dist), n, asReal(sexp_alpha), asReal(sexp_h));

  // R_alloc()'d memory is given back as soon as it can be: it is n x n.
  {
    void *top = vmaxget();
    phate_bandwidths(k, n_threads);
    vmaxset(top);
  }

  SEXP sexp_part = PROTECT(allocVector(INTSXP, n));
  phate_kernel(n_threads, INTEGER(sexp_part));

  SEXP sexp_entropy = PROTECT(t ? R_NilValue : allocVector(REALSXP, t_max));
  int  vne_ok       = 1;
  if (!t) {
    void *top = vmaxget();
    t = phate_time(t_max, n_threads, REAL(sexp_entropy), &vne_ok);
    vmaxset(top);
  }

  SEXP   sexp_out = PROTECT(allocVector(REALSXP, XLENGTH(sexp_dist)));
  double big      = phate_potential(t, n_threads, REAL(sexp_out));

  const char *names[] = { "potential", "t", "entropy", "membership", "top", "vne_ok", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_out);
  SET_VECTOR_ELT(sexp_result, 1, ScalarInteger(t));
  SET_VECTOR_ELT(sexp_result, 2, sexp_entropy);
  SET_VECTOR_ELT(sexp_result, 3, sexp_part);
  SET_VECTOR_ELT(sexp_result, 4, ScalarReal(big));
  SET_VECTOR_ELT(sexp_result, 5, ScalarLogical(vne_ok));

  UNPROTECT(4);
  return sexp_result;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/random.c: draws from one stream, for the few that R
// code asks for (a random start, a random replicate) and for the tests.

#include "mieco.h"


//======================================================
// n draws from stream `stream` of `seed`.
//
// sexp_dist:  1 uniform, 2 normal, 3 gamma, 4 log gamma,
//             5 exponential, 6 Poisson.
// sexp_param: the gamma's shape or the Poisson's mean
//             (ignored otherwise).
//======================================================
SEXP C_rng_dist (
    SEXP sexp_n, SEXP sexp_dist, SEXP sexp_param, SEXP sexp_seed,
    SEXP sexp_stream ) {

  int    n     = asInteger(sexp_n);
  int    dist  = asInteger(sexp_dist);
  double param = asReal(sexp_param);

  rng_t r;
  rng_seed(&r, (uint64_t) asInteger(sexp_seed), (uint64_t) asReal(sexp_stream));

  SEXP    result = PROTECT(allocVector(REALSXP, n));
  double *x      = REAL(result);

  for (int i = 0; i < n; i++)
    switch (dist) {
      case 1:  x[i] = rng_unif(&r);             break;
      case 2:  x[i] = rng_norm(&r);             break;
      case 3:  x[i] = rng_gamma(&r, param);     break;
      case 5:  x[i] = rng_exp(&r);              break;
      case 6:  x[i] = (double) rng_pois(&r, param); break;
      default: x[i] = rng_log_gamma(&r, param); break;
    }

  UNPROTECT(1);
  return result;
}


//======================================================
// For the tests: n_draws samples of k of 1 .. n without
// replacement, in the order picked, as a k x n_draws
// matrix: draw b from stream b of `seed`.
//
// sexp_w: n weights, or NULL for equal chances. (Fewer
//         than k above 0: the rest is NA.)
//======================================================
SEXP C_rng_sample (
    SEXP sexp_n, SEXP sexp_k, SEXP sexp_w, SEXP sexp_n_draws, SEXP sexp_seed ) {

  int     n = asInteger(sexp_n), k = asInteger(sexp_k), nd = asInteger(sexp_n_draws);
  SEXP    result = PROTECT(allocMatrix(INTSXP, k, nd));
  int    *v      = (int *)    R_alloc((size_t) n + k, sizeof(int));
  double *key    = (double *) R_alloc((size_t) k + 1, sizeof(double));

  for (int b = 0; b < nd; b++) {
    int *col = INTEGER(result) + (size_t) b * k, m = k;
    rng_t r;
    rng_seed(&r, (uint64_t) asInteger(sexp_seed), (uint64_t) b);
    if (isNull(sexp_w)) {
      for (int a = 0; a < n; a++) v[a] = a;
      pcg32_sample(&r.pcg, v, n, k);
    }
    else m = rng_sample_weighted(&r, REAL(sexp_w), n, k, v, key);
    for (int e = 0; e < k; e++) col[e] = (e < m) ? v[e] + 1 : NA_INTEGER;
  }

  UNPROTECT(1);
  return result;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/rng_dist.c.

#include "mieco.h"


//======================================================
// R interface, for the tests: n draws from one stream.
//
// sexp_dist:  1 uniform, 2 normal, 3 gamma, 4 log gamma.
// sexp_param: the gamma's shape (ignored otherwise).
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
      default: x[i] = rng_log_gamma(&r, param); break;
    }

  UNPROTECT(1);
  return result;
}

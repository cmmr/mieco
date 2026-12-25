// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/fixed_math.c: for its tests.

#include "mieco.h"
#include "fixed_math.h"


//======================================================
// R interface, for the tests alone: the function `which`
// (0 fx_exp(), 1 fx_log(), 2 fx_powf(), 3 fx_hypot(),
// 4 and 5 fx_sincos_turn()'s sine and cosine, 6 fx_log2(), 7 fx_atan2(),
// 8 fx_qlog()) of
// each of `x` and, for 2, 3 and 7, `y`.
//======================================================
SEXP C_fixed_math(SEXP sexp_which, SEXP sexp_x, SEXP sexp_y) {

  int           which = asInteger(sexp_which);
  R_xlen_t      n     = XLENGTH(sexp_x);
  const double *x     = REAL(sexp_x);
  const double *y     = REAL(sexp_y);
  SEXP          sexp_r = PROTECT(allocVector(REALSXP, n));
  double       *r     = REAL(sexp_r);

  for (R_xlen_t i = 0; i < n; i++) {
    double s, c;
    switch (which) {
      case 0:  r[i] = fx_exp(x[i]); break;
      case 1:  r[i] = fx_log(x[i]); break;
      case 2:  r[i] = fx_powf((float) x[i], (float) y[i]); break;
      case 3:  r[i] = fx_hypot(x[i], y[i]); break;
      case 6:  r[i] = fx_log2(x[i]); break;
      case 7:  r[i] = fx_atan2(x[i], y[i]); break;
      case 8:  r[i] = fx_qlog(x[i]); break;
      default: fx_sincos_turn(x[i], &s, &c); r[i] = (which == 4) ? s : c;
    }
  }

  UNPROTECT(1);
  return sexp_r;
}

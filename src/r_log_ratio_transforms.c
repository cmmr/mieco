// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/log_ratio_transforms.c.

#include "mieco.h"
#include "log_ratio_transforms.h"


//======================================================
// R interface: the default ILR basis, (D - 1) x D, as
// scikit-bio's _gram_schmidt_basis(D).
//======================================================
SEXP C_helmert_basis(SEXP sexp_D) {

  int D = asInteger(sexp_D);

  SEXP result = PROTECT(allocMatrix(REALSXP, D - 1, D));

  helmert_basis(D, REAL(result));

  UNPROTECT(1);
  return result;
}

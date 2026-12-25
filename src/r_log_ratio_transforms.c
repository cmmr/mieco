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


//======================================================
// R interface for alr() and ilr(). The coordinates as a
// dense matrix in the input's orientation: samples x
// coordinates for margin 1, coordinates x samples for
// margin 2.
//
// sexp_den:   alr: the 0-based denominator; ilr: -1.
// sexp_basis: ilr: list(p, i, x), the basis's non-zero
//             entries by row (0-based), or NULL for the
//             Helmert basis.
//======================================================
SEXP C_log_ratio_coords(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_den,
    SEXP sexp_basis, SEXP sexp_pseudocount, SEXP sexp_n_threads ) {

  int margin = asInteger(sexp_margin);
  int n_thr  = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int ns  = em->n_samples;
  int nc  = em->n_otus - 1;
  int den = asInteger(sexp_den);

  const int    *bp = NULL, *bi = NULL;
  const double *bx = NULL;
  if (den < 0 && !isNull(sexp_basis)) {
    bp = INTEGER(VECTOR_ELT(sexp_basis, 0));
    bi = INTEGER(VECTOR_ELT(sexp_basis, 1));
    bx = REAL(VECTOR_ELT(sexp_basis, 2));
    nc = length(VECTOR_ELT(sexp_basis, 0)) - 1;
  }

  SEXP result = PROTECT(margin == 1 ? allocMatrix(REALSXP, ns, nc) : allocMatrix(REALSXP, nc, ns));

  log_ratio_coords(
    em, margin, den, bp, bi, bx, nc, asReal(sexp_pseudocount), n_thr, REAL(result) );

  free_all();
  UNPROTECT(1);
  return result;
}

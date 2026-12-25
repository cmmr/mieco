// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/normalize.c.

#include "mieco.h"
#include "normalize.h"


//======================================================
// An ecomatrix as a table in the input's orientation
// (samples in rows for margin 1, in columns for margin 2),
// for normalize() and qmp_scale().
//
// dense = 1: an n_rows x n_cols double matrix, with zeros
//            (or, with z0, each sample's value for zero).
// dense = 0: list(i, j, x), the non-zero entries' 0-based
//            row and column, and value, in column-major
//            order.
//======================================================
static SEXP ecomatrix_table(
    ecomatrix_t *em, int margin, int dense, const double *z0 ) {

  int  ns  = em->n_samples;
  int  no  = em->n_otus;
  int  nnz = em->nnz;
  SEXP result;

  if (dense) {
    result = PROTECT(margin == 1 ? allocMatrix(REALSXP, ns, no) : allocMatrix(REALSXP, no, ns));
    ecomatrix_dense(em, margin, z0, REAL(result));
  }
  else {
    const char *names[] = { "i", "j", "x", "" };
    result = PROTECT(mkNamed(VECSXP, names));
    SEXP sexp_i = allocVector(INTSXP,  nnz); SET_VECTOR_ELT(result, 0, sexp_i);
    SEXP sexp_j = allocVector(INTSXP,  nnz); SET_VECTOR_ELT(result, 1, sexp_j);
    SEXP sexp_x = allocVector(REALSXP, nnz); SET_VECTOR_ELT(result, 2, sexp_x);
    ecomatrix_triplets(em, margin, INTEGER(sexp_i), INTEGER(sexp_j), REAL(sexp_x));
  }

  UNPROTECT(1);
  return result;
}


//======================================================
// R interface, for normalize(): the normalized table
// (see ecomatrix_table()).
//======================================================
SEXP C_normalize(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm,
    SEXP sexp_pseudocount, SEXP sexp_dense, SEXP sexp_n_threads ) {

  int    margin = asInteger(sexp_margin);
  int    norm   = asInteger(sexp_norm);
  double pc     = asReal(sexp_pseudocount);
  int    dense  = asLogical(sexp_dense);
  int    n_thr  = asInteger(sexp_n_threads);

  init_n_ptrs(10);

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  if (norm) normalize(em, norm, n_thr, pc, NULL);

  const double *z0 = (norm == NORM_CLR || norm == NORM_LOG) ? em->clr_vec : NULL;
  SEXP result = PROTECT(ecomatrix_table(em, margin, dense, z0));

  free_all();
  UNPROTECT(1);
  return result;
}


//======================================================
// R interface, for qmp_scale() and qmp_rarefy(): the
// scaled table (see ecomatrix_table()), with attribute
// "totals", each sample's total before scaling.
//======================================================
SEXP C_qmp_scale(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_load,
    SEXP sexp_dense, SEXP sexp_n_threads ) {

  int margin = asInteger(sexp_margin);
  int dense  = asLogical(sexp_dense);
  int n_thr  = asInteger(sexp_n_threads);

  init_n_ptrs(10);

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  if (LENGTH(sexp_load) != em->n_samples) {
    free_all();                                                    // # nocov
    error("`load` must have one value per sample.");               // # nocov
  }

  SEXP sexp_totals = PROTECT(allocVector(REALSXP, em->n_samples));

  qmp_scale(em, REAL(sexp_load), n_thr, REAL(sexp_totals));

  SEXP result = PROTECT(ecomatrix_table(em, margin, dense, NULL));
  setAttrib(result, install("totals"), sexp_totals);

  free_all();
  UNPROTECT(2);
  return result;
}

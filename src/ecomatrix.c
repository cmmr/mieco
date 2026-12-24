// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/ecomatrix.c: R's matrices, those of the Matrix
// package and slam's, unpacked into the arrays that the core reads.

#include "mieco.h"
#include "ecomatrix.h"


//=========================================================
// Accept double, integer, or logical values.
//=========================================================

static em_values_t values_of (SEXP x) {
  em_values_t v = { NULL, NULL };
  if      (isReal(x))                    v.d = REAL(x);
  else if (isInteger(x) || isLogical(x)) v.i = INTEGER(x);
  return v;
}

static em_index_t index_of (SEXP x) {
  em_index_t v = { NULL, (size_t) XLENGTH(x) };
  if (TYPEOF(x) == INTSXP) v.v = INTEGER(x);
  return v;
}

// The names of the samples, from a matrix's dimnames (or NULL).
static SEXP names_of (SEXP dimnames, int margin) {
  return isNull(dimnames) ? R_NilValue : VECTOR_ELT(dimnames, margin == 1 ? 0 : 1);
}



//=========================================================
// A matrix object from base R.
//=========================================================

static ecomatrix_t* parse_matrix (SEXP x, int margin) {
  
  ecomatrix_t *em  = ecomatrix_from_dense(values_of(x), length(x), nrows(x), ncols(x), margin);
  em->sample_names = names_of(getAttrib(x, R_DimNamesSymbol), margin);
  return em;
}



//=========================================================
// A dense matrix from the Matrix package.
//=========================================================

static ecomatrix_t* parse_dgeMatrix (SEXP m, int margin) {
  
  SEXP x   = PROTECT(R_do_slot(m, install("x")));
  SEXP dim = PROTECT(R_do_slot(m, install("Dim")));
  
  ecomatrix_t *em  = ecomatrix_from_dense(values_of(x), length(x), INTEGER(dim)[0], INTEGER(dim)[1], margin);
  em->sample_names = names_of(R_do_slot(m, install("Dimnames")), margin);
  
  UNPROTECT(2);
  return em;
}



//=========================================================
// A simple_triplet_matrix from the slam package. Its
// indices are 1-based.
//=========================================================

static ecomatrix_t* parse_slam (SEXP m, int margin) {
  
  SEXP i = get(m, "i");
  SEXP j = get(m, "j");
  SEXP v = get(m, "v");
  
  ecomatrix_t *em = ecomatrix_from_triplets(
    index_of(i), index_of(j), values_of(v), length(v), 1,
    asInteger(get(m, "nrow")), asInteger(get(m, "ncol")), margin );
  em->sample_names = names_of(get(m, "dimnames"), margin);
  return em;
}



//=========================================================
// A sparse triplet matrix from the Matrix package.
//=========================================================

static ecomatrix_t* parse_dgTMatrix (SEXP m, int margin) {
  
  SEXP i   = PROTECT(R_do_slot(m, install("i")));
  SEXP j   = PROTECT(R_do_slot(m, install("j")));
  SEXP x   = PROTECT(R_do_slot(m, install("x")));
  SEXP dim = PROTECT(R_do_slot(m, install("Dim")));
  
  ecomatrix_t *em = ecomatrix_from_triplets(
    index_of(i), index_of(j), values_of(x), length(x), 0,
    INTEGER(dim)[0], INTEGER(dim)[1], margin );
  em->sample_names = names_of(R_do_slot(m, install("Dimnames")), margin);
  
  UNPROTECT(4);
  return em;
}



//=========================================================
// A compressed sparse matrix from the Matrix package.
//=========================================================

static ecomatrix_t* parse_dgCMatrix (SEXP m, int margin) {
  
  SEXP i   = PROTECT(R_do_slot(m, install("i")));
  SEXP p   = PROTECT(R_do_slot(m, install("p")));
  SEXP x   = PROTECT(R_do_slot(m, install("x")));
  SEXP dim = PROTECT(R_do_slot(m, install("Dim")));
  
  ecomatrix_t *em = ecomatrix_from_csc(
    index_of(i), index_of(p), values_of(x), length(x),
    INTEGER(dim)[0], INTEGER(dim)[1], margin );
  em->sample_names = names_of(R_do_slot(m, install("Dimnames")), margin);
  
  UNPROTECT(4);
  return em;
}



//=========================================================
// The count table of any of these. The table points into
// R's object, which the caller protects.
//=========================================================
ecomatrix_t* new_ecomatrix(SEXP sexp_matrix, SEXP sexp_margin) {
  
  int margin = asInteger(sexp_margin);
  
  if (isMatrix(sexp_matrix))                          return parse_matrix(sexp_matrix, margin);
  if (inherits(sexp_matrix, "simple_triplet_matrix")) return parse_slam(sexp_matrix, margin);
  if (inherits(sexp_matrix, "dgCMatrix"))             return parse_dgCMatrix(sexp_matrix, margin);
  if (inherits(sexp_matrix, "dgTMatrix"))             return parse_dgTMatrix(sexp_matrix, margin);
  if (inherits(sexp_matrix, "dgeMatrix"))             return parse_dgeMatrix(sexp_matrix, margin);
  error("Unrecognized matrix format."); // # nocov
}

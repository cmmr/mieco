// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/unifrac.c.

#include "mieco.h"
#include "unifrac.h"


//======================================================
// R interface. sexp_pairs_vec: the wanted pairs, or NULL
// for all; sexp_extra_args: alpha, for generalized UniFrac.
//======================================================
SEXP C_unifrac(
    SEXP sexp_algorithm, SEXP sexp_otu_mtx,   SEXP sexp_phylo_tree, 
    SEXP sexp_margin,    SEXP sexp_pairs_vec, SEXP sexp_n_threads,  
    SEXP sexp_extra_args ) {
  
  int algorithm = asInteger(sexp_algorithm);
  int n_threads = asInteger(sexp_n_threads);
  init_n_ptrs(n_threads + 10);
  
  ecomatrix_t *em    = new_ecomatrix(sexp_otu_mtx, sexp_margin);
  ecotree_t   *et    = new_ecotree(sexp_phylo_tree);
  double       alpha = (algorithm == G_UNIFRAC) ? asReal(sexp_extra_args) : 0;
  
  
  // Create the dist object to return
  int  n_samples        = em->n_samples;
  int  n_dist           = dist_length(n_samples, "counts");
  SEXP sexp_result_dist = PROTECT(allocVector(REALSXP, n_dist));
  
  SEXP sexp_dist_class = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(sexp_dist_class, 0, mkChar("mieco"));
  SET_STRING_ELT(sexp_dist_class, 1, mkChar("dist"));
  SEXP sexp_size_val   = PROTECT(ScalarInteger(n_samples));
  SEXP sexp_diag_val   = PROTECT(ScalarLogical(0));
  SEXP sexp_upper_val  = PROTECT(ScalarLogical(0));
  
  setAttrib(sexp_result_dist, R_ClassSymbol, sexp_dist_class);
  setAttrib(sexp_result_dist, install("Size"), sexp_size_val);
  setAttrib(sexp_result_dist, install("Diag"), sexp_diag_val);
  setAttrib(sexp_result_dist, install("Upper"), sexp_upper_val);
  setAttrib(sexp_result_dist, install("Labels"), em->sample_names);
  
  
  // NULL for the common all-vs-all case
  int  some      = !isNull(sexp_pairs_vec);
  int *pairs_vec = some ? INTEGER(sexp_pairs_vec) : NULL;
  int  n_pairs   = some ? LENGTH(sexp_pairs_vec)  : 0;
  
  unifrac(
    algorithm, em, et, pairs_vec, n_pairs, n_threads, alpha,
    REAL(sexp_result_dist) );
  
  free_all();
  UNPROTECT(5);
  return sexp_result_dist;
}

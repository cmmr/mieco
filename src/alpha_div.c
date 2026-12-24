// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/alpha_div.c.

#include "mieco.h"
#include "alpha_div.h"


//======================================================
// R interface. sexp_extra_args: the metric's own argument (a
// number, a tree, or list(tree, number)), or NULL.
//======================================================
SEXP C_alpha_div(
    SEXP sexp_algorithm, SEXP sexp_otu_mtx, 
    SEXP sexp_margin,    SEXP sexp_norm, 
    SEXP sexp_n_threads, SEXP sexp_extra_args ) {
  
  init_n_ptrs(16);
  
  int algorithm = asInteger(sexp_algorithm);
  int norm      = asInteger(sexp_norm);
  int n_threads = asInteger(sexp_n_threads);
  
  ecomatrix_t *em    = new_ecomatrix(sexp_otu_mtx, sexp_margin);
  ecotree_t   *et    = NULL;
  double       param = 0;
  
  switch (algorithm) {
    case ADIV_ACE:
    case ADIV_FISHER:
      param = asInteger(sexp_extra_args);
      break;
    case ADIV_CHAO1:
      param = asLogical(sexp_extra_args);
      break;
    case ADIV_HILL:
    case ADIV_RENYI:
    case ADIV_TSALLIS:
      param = asReal(sexp_extra_args);
      break;
    case ADIV_FAITH:
      et = new_ecotree(sexp_extra_args);
      break;
    case ADIV_HILL_PHYLO:
    case ADIV_SHANNON_PHYLO:
    case ADIV_BWPD:
      et    = new_ecotree(VECTOR_ELT(sexp_extra_args, 0));
      param = asReal(VECTOR_ELT(sexp_extra_args, 1));
      break;
  }
  
  
  // Create the diversity vector to return
  SEXP sexp_result_vec = PROTECT(allocVector(REALSXP, em->n_samples));
  setAttrib(sexp_result_vec, R_NamesSymbol, em->sample_names);
  
  alpha_div(algorithm, em, norm, n_threads, param, et, REAL(sexp_result_vec));
  
  free_all();
  UNPROTECT(1);
  return sexp_result_vec;
}

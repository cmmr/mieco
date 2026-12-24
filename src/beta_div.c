// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/beta_div.c.

#include "mieco.h"
#include "beta_div.h"


//======================================================
// A dist object of `em`'s samples, its distances not yet set. Unprotected.
//======================================================
static SEXP new_dist(ecomatrix_t *em) {

  int  n_samples = em->n_samples;
  SEXP d = PROTECT(allocVector(REALSXP, dist_length(n_samples, "counts")));

  SEXP cls = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(cls, 0, mkChar("mieco"));
  SET_STRING_ELT(cls, 1, mkChar("dist"));
  setAttrib(d, R_ClassSymbol,     cls);
  setAttrib(d, install("Size"),   PROTECT(ScalarInteger(n_samples)));
  setAttrib(d, install("Diag"),   PROTECT(ScalarLogical(0)));
  setAttrib(d, install("Upper"),  PROTECT(ScalarLogical(0)));
  setAttrib(d, install("Labels"), em->sample_names);

  UNPROTECT(5);
  return d;
}


//======================================================
// R interface. sexp_pairs_vec: the wanted pairs, or NULL
// for all; sexp_extra_args: Minkowski's power.
//======================================================
SEXP C_beta_div(
    SEXP sexp_algorithm,   SEXP sexp_otu_mtx,   
    SEXP sexp_margin,      SEXP sexp_norm, 
    SEXP sexp_pairs_vec,   SEXP sexp_n_threads, 
    SEXP sexp_pseudocount, SEXP sexp_extra_args ) {
  
  int    algorithm   = asInteger(sexp_algorithm);
  int    norm        = asInteger(sexp_norm);
  double pseudocount = asReal(sexp_pseudocount);
  int    n_threads   = asInteger(sexp_n_threads);
  double power       = (algorithm == BDIV_MINKOWSKI) ? asReal(sexp_extra_args) : 0;
  init_n_ptrs(10);
  
  ecomatrix_t *em   = new_ecomatrix(sexp_otu_mtx, sexp_margin);
  SEXP         dist = PROTECT(new_dist(em));
  
  // NULL for the common all-vs-all case
  int  some      = !isNull(sexp_pairs_vec);
  int *pairs_vec = some ? INTEGER(sexp_pairs_vec) : NULL;
  int  n_pairs   = some ? LENGTH(sexp_pairs_vec)  : 0;
  
  beta_div(
    algorithm, em, norm, pseudocount, pairs_vec, n_pairs, n_threads, power,
    REAL(dist) );
  
  free_all();
  UNPROTECT(1);
  return dist;
}


//======================================================
// beta_partition(): the turnover (balanced), nestedness (gradient) and
// total dissimilarity matrices of family `index`, in one pass over the
// pairs. Returns a list of the three dist objects.
//======================================================
SEXP C_beta_partition(
    SEXP sexp_index,     SEXP sexp_otu_mtx,  SEXP sexp_margin,
    SEXP sexp_norm,      SEXP sexp_pairs_vec, SEXP sexp_n_threads ) {

  int n_threads = asInteger(sexp_n_threads);
  init_n_ptrs(16);
  ecomatrix_t *em = new_ecomatrix(sexp_otu_mtx, sexp_margin);

  int some = !isNull(sexp_pairs_vec);

  SEXP res = PROTECT(allocVector(VECSXP, 3));
  for (int k = 0; k < 3; k++) SET_VECTOR_ELT(res, k, new_dist(em));

  beta_partition(
    asInteger(sexp_index), em, asInteger(sexp_norm),
    some ? INTEGER(sexp_pairs_vec) : NULL, some ? LENGTH(sexp_pairs_vec) : 0,
    n_threads, REAL(VECTOR_ELT(res, 0)), REAL(VECTOR_ELT(res, 1)),
    REAL(VECTOR_ELT(res, 2)) );

  free_all();
  UNPROTECT(1);
  return res;
}


//======================================================
// beta_partition_multi(): the multiple-site turnover (balanced),
// nestedness (gradient) and total dissimilarity of family `index`. With
// n_sites = 0, of all the sites: a 1 x 3 matrix. Otherwise, of n_draws
// random sets of n_sites sites: an n_draws x 3 matrix.
//======================================================
SEXP C_beta_multi(
    SEXP sexp_index,   SEXP sexp_otu_mtx, SEXP sexp_margin,
    SEXP sexp_norm,    SEXP sexp_n_sites, SEXP sexp_n_draws,
    SEXP sexp_seed,    SEXP sexp_n_threads ) {

  int n_threads = asInteger(sexp_n_threads);
  int n_sites   = asInteger(sexp_n_sites);
  int n_draws   = n_sites ? asInteger(sexp_n_draws) : 1;

  init_n_ptrs(16);
  ecomatrix_t *em = new_ecomatrix(sexp_otu_mtx, sexp_margin);

  SEXP res = PROTECT(allocMatrix(REALSXP, n_draws, 3));

  beta_multi(
    asInteger(sexp_index), em, asInteger(sexp_norm), n_sites, n_draws,
    asInteger(sexp_seed), n_threads, REAL(res) );

  free_all();
  UNPROTECT(1);
  return res;
}

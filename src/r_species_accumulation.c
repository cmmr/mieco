// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/species_accumulation.c.

#include "mieco.h"
#include "species_accumulation.h"


// Gives the kernels the table and its groups. Returns the groups' offsets
// (species_setup()).
static const int *read_groups (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_grp, int G) {
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  if (LENGTH(sexp_grp) != em->n_samples) {
    free_all();                                   // # nocov
    error("Groups don't match the samples.");     // # nocov
  }
  return species_setup(em, INTEGER(sexp_grp), G);
}


// The pool estimates of each group: a G x SP_COLS matrix.
SEXP C_species_pool (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_grp,
                     SEXP sexp_n_grp, SEXP sexp_small, SEXP sexp_bc,
                     SEXP sexp_cutoff, SEXP sexp_n_threads) {

  init_n_ptrs(40);
  int G = asInteger(sexp_n_grp), small = asLogical(sexp_small), bc = asLogical(sexp_bc);
  int cut = asInteger(sexp_cutoff), n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  read_groups(sexp_counts, sexp_margin, sexp_grp, G);

  SEXP sexp_res = PROTECT(allocMatrix(REALSXP, G, SP_COLS));

  species_pool(small, bc, cut, n_threads, REAL(sexp_res));

  free_all();
  UNPROTECT(1);
  return sexp_res;
}


// species_accumulation(method = 'exact' or 'coleman'): list(richness, sd)
// at m = 1 .. N samples, per group.
SEXP C_species_closed (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_grp,
                       SEXP sexp_n_grp, SEXP sexp_method, SEXP sexp_cond,
                       SEXP sexp_gamma, SEXP sexp_n_threads) {

  init_n_ptrs(40);
  int G = asInteger(sexp_n_grp), n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  const int *gpos = read_groups(sexp_counts, sexp_margin, sexp_grp, G);
  if (LENGTH(sexp_gamma) < G) {
    free_all();                                 // # nocov
    error("`gamma` doesn't match the groups."); // # nocov
  }

  SEXP sexp_rich = PROTECT(allocVector(REALSXP, gpos[G]));
  SEXP sexp_sd   = PROTECT(allocVector(REALSXP, gpos[G]));

  species_closed(
    asInteger(sexp_method), asLogical(sexp_cond), REAL(sexp_gamma), n_threads,
    REAL(sexp_rich), REAL(sexp_sd) );

  SEXP sexp_result = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(sexp_result, 0, sexp_rich);
  SET_VECTOR_ELT(sexp_result, 1, sexp_sd);

  free_all();
  UNPROTECT(3);
  return sexp_result;
}



// Random orders of the samples (or the given order): a matrix per group,
// one row per order.
SEXP C_species_random (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_grp,
                       SEXP sexp_n_grp, SEXP sexp_perms, SEXP sexp_n_perm,
                       SEXP sexp_seed, SEXP sexp_mode, SEXP sexp_first,
                       SEXP sexp_min, SEXP sexp_small, SEXP sexp_bc,
                       SEXP sexp_cutoff, SEXP sexp_n_threads) {

  init_n_ptrs(40);
  int G = asInteger(sexp_n_grp), n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;
  int n_perm = asInteger(sexp_n_perm);
  int mode   = asInteger(sexp_mode);
  int min    = asInteger(sexp_min);

  const int *gpos = read_groups(sexp_counts, sexp_margin, sexp_grp, G);

  if (!isNull(sexp_perms) && (G != 1 || nrows(sexp_perms) != gpos[1] - gpos[0] || ncols(sexp_perms) != n_perm)) {
    free_all();                                         // # nocov
    error("The permutations don't match the samples."); // # nocov
  }

  SEXP     sexp_result = PROTECT(allocVector(VECSXP, G));
  double **out = (double **) R_alloc((size_t) G, sizeof(double *));
  for (int g = 0; g < G; g++) {
    SEXP m = allocMatrix(REALSXP, n_perm, species_random_cols(mode, min, gpos[g + 1] - gpos[g]));
    SET_VECTOR_ELT(sexp_result, g, m);
    out[g] = REAL(m);
  }

  species_random(
    isNull(sexp_perms) ? NULL : INTEGER(sexp_perms), n_perm, asInteger(sexp_seed),
    mode, asInteger(sexp_first), min, asLogical(sexp_small), asLogical(sexp_bc),
    asInteger(sexp_cutoff), n_threads, out );

  free_all();
  UNPROTECT(1);
  return sexp_result;
}


// Each column's mean, sd and quantiles at two probabilities: a 4-row matrix.
SEXP C_species_summary (SEXP sexp_x, SEXP sexp_probs, SEXP sexp_n_threads) {
  init_n_ptrs(5);
  int n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;
  int n_col = ncols(sexp_x);
  SEXP res  = PROTECT(allocMatrix(REALSXP, 4, n_col));
  species_summary(REAL(sexp_x), nrows(sexp_x), n_col, REAL(sexp_probs), n_threads, REAL(res));
  free_all();
  UNPROTECT(1);
  return res;
}


// Each group's pooled reads per feature: a G x D matrix.
SEXP C_species_pooled (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_grp,
                       SEXP sexp_n_grp) {
  init_n_ptrs(10);
  int G = asInteger(sexp_n_grp);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  SEXP res = PROTECT(allocMatrix(REALSXP, G, em->n_otus));
  species_pooled(em, INTEGER(sexp_grp), G, REAL(res));
  free_all();
  UNPROTECT(1);
  return res;
}

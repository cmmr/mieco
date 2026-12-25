// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/phylo_structure.c.

#include "mieco.h"
#include "phylo_structure.h"


//======================================================
// R interface.
//
// counts     samples x D features (features are tips
//            0 .. D - 1 of the tree / rows of dm).
// epar, echd, elen: a binary tree over T tips (ids
//            0 .. T - 1), or NULL with dm (packed, T).
// stat       0 MPD, 1 MNTD.
// model      PS_* code; n_draws, n_swaps, seed.
// supplied   with PS_SUPPLIED: a table of n_draws x n
//            rows (draw-major) and T columns.
//
// Returns list(n_taxa, obs, mean, sd, rank, n_used,
//              nested).
//======================================================
SEXP C_phylo_structure (
    SEXP sexp_counts, SEXP sexp_margin,
    SEXP sexp_epar, SEXP sexp_echd, SEXP sexp_elen, SEXP sexp_dm, SEXP sexp_T,
    SEXP sexp_stat, SEXP sexp_weighted, SEXP sexp_model, SEXP sexp_n_draws,
    SEXP sexp_n_swaps, SEXP sexp_seed, SEXP sexp_cpus, SEXP sexp_supplied ) {

  int T         = asInteger(sexp_T);
  int stat      = asInteger(sexp_stat);
  int weighted  = asLogical(sexp_weighted);
  int model     = asInteger(sexp_model);
  int n_draws   = asInteger(sexp_n_draws);
  int n_swaps   = asInteger(sexp_n_swaps);
  int n_threads = asInteger(sexp_cpus);
  double seed_d = asReal(sexp_seed);
  int tree      = !isNull(sexp_epar);

  if (T < 2 || stat < 0 || stat > 1 || weighted == NA_LOGICAL || model < 0 ||
      model > PS_SUPPLIED || n_draws < 0 || n_swaps < 0 || n_threads < 1 ||
      !R_FINITE(seed_d))
    error("Invalid arguments to C_phylo_structure()."); // # nocov
  if (tree && (XLENGTH(sexp_epar) != 2 * (R_xlen_t) T - 2 ||
               XLENGTH(sexp_echd) != XLENGTH(sexp_epar) ||
               XLENGTH(sexp_elen) != XLENGTH(sexp_epar)))
    error("Invalid arguments to C_phylo_structure()."); // # nocov
  if (!tree && XLENGTH(sexp_dm) != (R_xlen_t) T * (T - 1) / 2)
    error("Invalid arguments to C_phylo_structure()."); // # nocov

  ps_table_t tab, sup;
  init_n_ptrs(20);
  phylo_structure_table(new_ecomatrix(sexp_counts, sexp_margin), T, &tab);
  free_all();
  int n = tab.n;

  // Supplied null tables.
  if (model == PS_SUPPLIED) {
    SEXP sexp_one = PROTECT(ScalarInteger(1));
    init_n_ptrs(20);
    phylo_structure_supplied(new_ecomatrix(sexp_supplied, sexp_one), T, n, n_draws, &sup);
    free_all();
    UNPROTECT(1);
  }

  const char *names[] = { "n_taxa", "obs", "mean", "sd", "rank", "n_used", "nested", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, names));
  SEXP sexp_ntaxa = PROTECT(allocVector(INTSXP, n));
  SEXP sexp_obs   = PROTECT(allocVector(REALSXP, n));
  SEXP sexp_mean  = PROTECT(allocVector(REALSXP, n));
  SEXP sexp_sd    = PROTECT(allocVector(REALSXP, n));
  SEXP sexp_rank  = PROTECT(allocVector(REALSXP, n));
  SEXP sexp_nused = PROTECT(allocVector(INTSXP, n));

  int nested = phylo_structure(
    &tab, (model == PS_SUPPLIED) ? &sup : NULL,
    tree ? INTEGER(sexp_epar) : NULL, tree ? INTEGER(sexp_echd) : NULL,
    tree ? REAL(sexp_elen) : NULL, tree ? NULL : REAL(sexp_dm), T, stat, weighted,
    model, n_draws, n_swaps, (uint64_t) (int64_t) seed_d, n_threads,
    INTEGER(sexp_ntaxa), REAL(sexp_obs), REAL(sexp_mean), REAL(sexp_sd),
    REAL(sexp_rank), INTEGER(sexp_nused) );

  SET_VECTOR_ELT(result, 0, sexp_ntaxa);
  SET_VECTOR_ELT(result, 1, sexp_obs);
  SET_VECTOR_ELT(result, 2, sexp_mean);
  SET_VECTOR_ELT(result, 3, sexp_sd);
  SET_VECTOR_ELT(result, 4, sexp_rank);
  SET_VECTOR_ELT(result, 5, sexp_nused);
  SET_VECTOR_ELT(result, 6, ScalarLogical(nested));
  UNPROTECT(7);
  return result;
}

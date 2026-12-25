// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/indicator_species.c.

#include "mieco.h"
#include "indicator_species.h"


//======================================================
// R interface.
//
// counts, margin: the table (any type ecomatrix reads).
// grp:      each sample's group, 0 .. K - 1 (integer).
// n_grp:    K (at most 30).
// masks:    the combinations considered, as bit masks
//           (integer; bit k: group k).
// index:    0 IndVal, 1 IndVal.g, 2 r, 3 r.g.
// negative: whether negative values count (r, r.g).
// perms:    n x n_perm 0-based permutations, or NULL.
// strata:   0-based stratum codes (n), or NULL.
// seed, n_perm: integers.
// keep_str: whether to return every combination's value.
// n_threads: integer.
//
// Returns list(best, stat, a, b, count, means, str):
// each feature's best combination (1-based position in
// masks, NA if none), its value, A and B (NA for r and
// r.g), the number of permutations whose largest score is
// at least the observed one (NA: not tested, as when the
// best combination is all K groups), the groups' means
// (D x K), and the D x nc values (NULL unless keep_str).
//======================================================
SEXP C_indicator_species(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_grp, SEXP sexp_n_grp,
    SEXP sexp_masks, SEXP sexp_index, SEXP sexp_negative, SEXP sexp_perms,
    SEXP sexp_strata, SEXP sexp_seed, SEXP sexp_n_perm, SEXP sexp_keep_str,
    SEXP sexp_n_threads ) {

  int K         = asInteger(sexp_n_grp);
  int nc        = LENGTH(sexp_masks);
  int index     = asInteger(sexp_index);
  int negative  = asLogical(sexp_negative) == TRUE;
  int n_perm    = asInteger(sexp_n_perm);
  int keep_str  = asLogical(sexp_keep_str) == TRUE;
  int n_threads = asInteger(sexp_n_threads);

  if (K < 1 || K > 30 || nc < 1 || index < 0 || index > 3 || n_perm < 0)
    error("Invalid arguments to C_indicator_species()."); // # nocov

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_threads, &tab);
  int n = tab.n, D = tab.D;

  if (LENGTH(sexp_grp) != n) error("Invalid arguments to C_indicator_species()."); // # nocov

  perm_source_t ps;
  if (n_perm > 0) perm_source_init(&ps, n, sexp_perms, sexp_strata, asInteger(sexp_seed));

  SEXP sexp_means = PROTECT(allocMatrix(REALSXP, D, K));
  SEXP sexp_best  = PROTECT(allocVector(INTSXP,  D));
  SEXP sexp_stat  = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_A     = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_B     = PROTECT(allocVector(REALSXP, D));
  SEXP sexp_cnt   = PROTECT(allocVector(INTSXP,  D));
  SEXP sexp_str   = PROTECT(keep_str ? allocMatrix(REALSXP, D, nc) : R_NilValue);

  indicator_species(
    &tab, INTEGER(sexp_grp), K, INTEGER(sexp_masks), nc, index, negative,
    (n_perm > 0) ? &ps : NULL, n_perm, n_threads,
    INTEGER(sexp_best), REAL(sexp_stat), REAL(sexp_A), REAL(sexp_B),
    INTEGER(sexp_cnt), REAL(sexp_means), keep_str ? REAL(sexp_str) : NULL );

  const char *names[] = { "best", "stat", "a", "b", "count", "means", "str", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_best);
  SET_VECTOR_ELT(sexp_result, 1, sexp_stat);
  SET_VECTOR_ELT(sexp_result, 2, sexp_A);
  SET_VECTOR_ELT(sexp_result, 3, sexp_B);
  SET_VECTOR_ELT(sexp_result, 4, sexp_cnt);
  SET_VECTOR_ELT(sexp_result, 5, sexp_means);
  SET_VECTOR_ELT(sexp_result, 6, sexp_str);

  UNPROTECT(8);
  return sexp_result;
}

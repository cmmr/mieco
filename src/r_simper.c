// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/simper.c.

#include "mieco.h"
#include "simper.h"


//======================================================
// R interface.
//
// counts, margin: the table (any type ecomatrix reads).
// norm:   normalization code (none, percent, chord,
//         hellinger or binary), applied first.
// grp:    each sample's group, 0 .. g - 1 (integer).
// n_grp:  g.
// pairs:  a list with one element per pair of groups, each
//         list(idx, lab, perms, strata, seed, n_perm):
//           idx:    the pair's samples, 0-based, increasing;
//           lab:    each one's label, 0 (group a) or 1 (b);
//           perms:  m x n_perm 0-based permutations, or NULL;
//           strata: 0-based stratum codes (m), or NULL;
//           seed, n_perm: integers.
// n_threads: integer.
//
// Returns list(means, totals, pairs): means is the p x g
// matrix of group means, totals each sample's total, and
// pairs a list of list(sum, ss, count) (empty if any
// sample's total is 0): each taxon's sum of
// contributions over the pair's n_a n_b sample pairs, sum
// of squared deviations from their mean, and number of
// permutations exceeding the observed sum.
//======================================================
SEXP C_simper(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_grp,
    SEXP sexp_n_grp, SEXP sexp_pairs, SEXP sexp_n_threads ) {

  int norm      = asInteger(sexp_norm);
  int g         = asInteger(sexp_n_grp);
  int n_threads = asInteger(sexp_n_threads);

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  simper_table_t tab;
  simper_table(em, norm, n_threads, &tab);   // Releases em.

  int n = tab.n, p = tab.p;

  if (LENGTH(sexp_grp) != n || g < 1)
    error("Invalid arguments to C_simper().");   // # nocov

  SEXP sexp_tot   = PROTECT(allocVector(REALSXP, n));
  SEXP sexp_means = PROTECT(allocMatrix(REALSXP, p, g));
  double *tot = REAL(sexp_tot);
  simper_means(&tab, INTEGER(sexp_grp), g, tot, REAL(sexp_means));


  //--------------------------------------------------
  // Each pair of groups.
  //--------------------------------------------------
  // An empty sample makes Bray-Curtis 0 / 0; R reports it.
  int  n_pairs    = LENGTH(sexp_pairs);
  for (int s = 0; s < n; s++) if (tot[s] == 0) n_pairs = 0;
  SEXP sexp_pres  = PROTECT(allocVector(VECSXP, n_pairs));

  for (int q = 0; q < n_pairs; q++) {

    SEXP pr     = VECTOR_ELT(sexp_pairs, q);
    SEXP sidx   = VECTOR_ELT(pr, 0);
    int  m      = LENGTH(sidx);
    int  seed   = asInteger(VECTOR_ELT(pr, 4));
    int  n_perm = asInteger(VECTOR_ELT(pr, 5));

    if (LENGTH(VECTOR_ELT(pr, 1)) != m || m < 2 || n_perm < 0)
      error("Invalid arguments to C_simper()."); // # nocov

    SEXP sexp_S   = PROTECT(allocVector(REALSXP, p));
    SEXP sexp_ss  = PROTECT(allocVector(REALSXP, p));
    SEXP sexp_cnt = PROTECT(allocVector(INTSXP,  p));

    perm_source_t ps;
    if (n_perm > 0)
      perm_source_init(&ps, m, VECTOR_ELT(pr, 2), VECTOR_ELT(pr, 3), seed);

    simper_pair(
      &tab, tot, m, INTEGER(sidx), INTEGER(VECTOR_ELT(pr, 1)),
      (n_perm > 0) ? &ps : NULL, n_perm, n_threads,
      REAL(sexp_S), REAL(sexp_ss), INTEGER(sexp_cnt) );

    const char *names[] = { "sum", "ss", "count", "" };
    SEXP sexp_r = PROTECT(mkNamed(VECSXP, names));
    SET_VECTOR_ELT(sexp_r, 0, sexp_S);
    SET_VECTOR_ELT(sexp_r, 1, sexp_ss);
    SET_VECTOR_ELT(sexp_r, 2, sexp_cnt);
    SET_VECTOR_ELT(sexp_pres, q, sexp_r);
    UNPROTECT(4);
  }

  const char *names[] = { "means", "totals", "pairs", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_means);
  SET_VECTOR_ELT(sexp_result, 1, sexp_tot);
  SET_VECTOR_ELT(sexp_result, 2, sexp_pres);

  UNPROTECT(4);
  return sexp_result;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/titan.c.

#include "mieco.h"
#include "titan.h"


//======================================================
// R interface.
//
// counts, margin: the table (any type ecomatrix reads).
// grad:      each sample's gradient value (double, no NA).
// min_split: the fewest samples on either side.
// total:     TRUE for IndVal, FALSE for IndVal.g.
// by_z:      change points by z (TRUE) or IndVal.
// split:     permute each split apart (TRUE, TITAN2's) or
//            the samples along the gradient (FALSE).
// perms:     n x n_perm 0-based permutations, or NULL.
// seed, n_perm, n_boot: integers.
// alpha, min_purity, min_reliability: the indicators'
//            criteria (doubles).
// store_max: the most bytes of z profiles to keep (below).
// n_threads: integer.
//
// Returns list(npres, order, x, iv, grp, z, p, best, bcp,
// bgrp, bz, bp, ind, bsum): each taxon's number of
// samples present (those in fewer than 3 are left out,
// with NA results), the observed arrangement (1-based
// samples along the gradient) and its sorted values, the
// D x K profiles, each taxon's change point (1-based
// split), the D x B bootstrap change points and groups,
// z and p there, each taxon's indicator group (0: not an
// indicator; 1: z-; 2: z+), and the B x 4 positions of
// the bootstraps' sum(z-), sum(z+), and filtered sum(z-)
// and sum(z+) maxima (NA for a group without indicators).
//
// The filtered sums need the indicators, known only after
// every bootstrap: the bootstraps' z profiles are kept
// when they take at most store_max bytes (256 MB unless
// the option mieco.titan_store says otherwise: the tests
// set 0 to check that both ways agree), and the
// bootstraps are otherwise run again (the same streams)
// for the indicator taxa alone. Both give the same sums,
// added in the same order.
//======================================================
SEXP C_titan(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_grad, SEXP sexp_min_split,
    SEXP sexp_total, SEXP sexp_by_z, SEXP sexp_split, SEXP sexp_perms,
    SEXP sexp_seed, SEXP sexp_n_perm, SEXP sexp_n_boot, SEXP sexp_alpha,
    SEXP sexp_min_purity, SEXP sexp_min_rel, SEXP sexp_store_max, SEXP sexp_n_threads ) {

  int    ms        = asInteger(sexp_min_split);
  int    n_perm    = asInteger(sexp_n_perm);
  int    n_boot    = asInteger(sexp_n_boot);
  int    n_threads = asInteger(sexp_n_threads);
  int    seed      = asInteger(sexp_seed);
  double alpha     = asReal(sexp_alpha);
  double min_pur   = asReal(sexp_min_purity);
  double min_rel   = asReal(sexp_min_rel);

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_threads, &tab);
  int n = tab.n, D = tab.D;

  if (ms < 1 || n < 2 * ms || n_perm < 2 || n_boot < 0 || LENGTH(sexp_grad) != n)
    error("Invalid arguments to C_titan()."); // # nocov

  int K     = n - 2 * ms + 1;
  int split = asLogical(sexp_split) == TRUE;

  perm_source_t ps;
  if (!split) perm_source_init(&ps, n, sexp_perms, R_NilValue, seed);

  const char *names[] = {
    "npres", "order", "x", "iv", "grp", "z", "p", "best", "bcp", "bgrp", "bz", "bp", "ind", "bsum", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0,  allocVector(INTSXP,  D));
  SET_VECTOR_ELT(sexp_result, 1,  allocVector(INTSXP,  n));
  SET_VECTOR_ELT(sexp_result, 2,  allocVector(REALSXP, n));
  SET_VECTOR_ELT(sexp_result, 3,  allocMatrix(REALSXP, D, K));
  SET_VECTOR_ELT(sexp_result, 4,  allocMatrix(INTSXP,  D, K));
  SET_VECTOR_ELT(sexp_result, 5,  allocMatrix(REALSXP, D, K));
  SET_VECTOR_ELT(sexp_result, 6,  allocMatrix(REALSXP, D, K));
  SET_VECTOR_ELT(sexp_result, 7,  allocVector(INTSXP,  D));
  SET_VECTOR_ELT(sexp_result, 8,  allocMatrix(REALSXP, D, n_boot));
  SET_VECTOR_ELT(sexp_result, 9,  allocMatrix(INTSXP,  D, n_boot));
  SET_VECTOR_ELT(sexp_result, 10, allocMatrix(REALSXP, D, n_boot));
  SET_VECTOR_ELT(sexp_result, 11, allocMatrix(REALSXP, D, n_boot));
  SET_VECTOR_ELT(sexp_result, 12, allocVector(INTSXP,  D));
  SET_VECTOR_ELT(sexp_result, 13, allocMatrix(REALSXP, n_boot, 4));

  titan_result_t res = {
    INTEGER(VECTOR_ELT(sexp_result, 0)),
    INTEGER(VECTOR_ELT(sexp_result, 1)),
    REAL(VECTOR_ELT(sexp_result, 2)),
    REAL(VECTOR_ELT(sexp_result, 3)),
    INTEGER(VECTOR_ELT(sexp_result, 4)),
    REAL(VECTOR_ELT(sexp_result, 5)),
    REAL(VECTOR_ELT(sexp_result, 6)),
    INTEGER(VECTOR_ELT(sexp_result, 7)),
    REAL(VECTOR_ELT(sexp_result, 8)),
    INTEGER(VECTOR_ELT(sexp_result, 9)),
    REAL(VECTOR_ELT(sexp_result, 10)),
    REAL(VECTOR_ELT(sexp_result, 11)),
    INTEGER(VECTOR_ELT(sexp_result, 12)),
    REAL(VECTOR_ELT(sexp_result, 13)) };

  titan(
    &tab, REAL(sexp_grad), ms, asLogical(sexp_total) == TRUE, asLogical(sexp_by_z) == TRUE,
    split, split ? NULL : &ps, seed, n_perm, n_boot, alpha, min_pur, min_rel,
    asReal(sexp_store_max), n_threads, &res );

  UNPROTECT(1);
  return sexp_result;
}

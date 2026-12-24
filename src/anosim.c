// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/anosim.c.

#include "mieco.h"
#include "anosim.h"


//======================================================
// R interface.
//
// dm:     packed lower triangle of D (double), with no NA.
// n:      number of samples.
// grp:    each sample's group, 0 .. g - 1 (integer).
// perms:  n x n_perm integer matrix of 0-based permutations,
//         or NULL for random ones.
// strata: each sample's stratum, 0 .. n_strata - 1, or NULL.
// opts:   c(n_perm, seed, n_threads).
//
// Returns list(sw, group_sw, group_pairs): sw is the doubled
// sum of within-group ranks for the identity, then each
// permutation; group_sw and group_pairs are the observed
// doubled rank sum and number of pairs within each group.
//======================================================
SEXP C_anosim(
    SEXP sexp_dm, SEXP sexp_n, SEXP sexp_grp, SEXP sexp_perms,
    SEXP sexp_strata, SEXP sexp_opts ) {

  int n         = asInteger(sexp_n);
  int n_perm    = INTEGER(sexp_opts)[0];
  int seed      = INTEGER(sexp_opts)[1];
  int n_threads = INTEGER(sexp_opts)[2];
  size_t M      = (size_t) n * (size_t) (n - 1) / 2;

  if (n < 2 || n_perm < 0 || n_threads < 1 ||
      XLENGTH(sexp_dm) != (R_xlen_t) M || XLENGTH(sexp_grp) != n)
    error("Invalid arguments to C_anosim()."); // # nocov

  if (M > (size_t) UINT32_MAX)
    error("`dm` has too many samples for anosim()."); // # nocov

  // Doubled ranks of the distances, whose scratch space is
  // released at once.
  double *rk = (double *) R_alloc(M, sizeof(double));
  const void *vmax = vmaxget();
  anosim_ranks(REAL(sexp_dm), M, rk);
  vmaxset(vmax);

  R_CheckUserInterrupt();

  int g = anosim_n_groups(n, INTEGER(sexp_grp));

  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, sexp_strata, seed);

  SEXP sexp_gsw = PROTECT(allocVector(REALSXP, g));
  SEXP sexp_gnp = PROTECT(allocVector(REALSXP, g));
  SEXP sexp_sw  = PROTECT(allocVector(REALSXP, n_perm + 1));
  SEXP sexp_r   = PROTECT(allocVector(REALSXP, n_perm + 1));

  anosim_stats(
    n, rk, INTEGER(sexp_grp), g, &ps, n_perm, n_threads,
    REAL(sexp_r), REAL(sexp_sw), REAL(sexp_gsw), REAL(sexp_gnp) );

  const char *names[] = { "r", "sw", "group_sw", "group_pairs", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_r);
  SET_VECTOR_ELT(sexp_result, 1, sexp_sw);
  SET_VECTOR_ELT(sexp_result, 2, sexp_gsw);
  SET_VECTOR_ELT(sexp_result, 3, sexp_gnp);

  UNPROTECT(5);
  return sexp_result;
}

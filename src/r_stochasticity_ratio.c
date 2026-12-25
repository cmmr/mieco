// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/stochasticity_ratio.c.

#include "mieco.h"
#include "stochasticity_ratio.h"


static void sr_read (SEXP sexp_x, SEXP sexp_margin, sr_csr_t *x) {
  init_n_ptrs(20);
  ecomatrix_t *em = new_ecomatrix(sexp_x, sexp_margin);
  stochasticity_table_set(em, x);
  free_all();
}


//======================================================
// R interface.
//
// counts    the table (any type), with margin.
// group     integer, n: each sample's group, 0 .. G - 1.
// opts      integer: metric (0 jaccard, 1 bray), weighted,
//           model (0 pf, 1 pe, 2 ff), n_draws, n_boot,
//           cpus, G, and tables: if above 0, only the first
//           `tables` null tables are returned (for tests), as
//           a list of n x D matrices; and the most draws in a
//           round (0: by memory; for tests).
// seed      double.
// supplied  NULL, or a table of n_draws x n null
//           communities (rows (draw, sample)).
// boot      NULL, or integer: for each group, n_boot x q
//           0-based members, replicate by replicate.
//
// Returns list(i, j, sim, mean, st, mst, sw, s_st, s_mst,
// s_xi, s_xid, mn): i, j 1-based samples of each pair (by
// group, then as in a dist); the last six per (group,
// replicate), replicate 0 the observed samples.
//======================================================
SEXP C_stochasticity_ratio (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_group, SEXP sexp_opts,
    SEXP sexp_seed, SEXP sexp_supplied, SEXP sexp_boot ) {

  if (TYPEOF(sexp_opts) != INTSXP || XLENGTH(sexp_opts) != 9)
    error("Invalid arguments to C_stochasticity_ratio()."); // # nocov
  const int *opt = INTEGER(sexp_opts);
  int B = opt[4], G = opt[6], n_tables = opt[7];
  if (G < 1 || B < 0 || n_tables < 0)
    error("Invalid arguments to C_stochasticity_ratio()."); // # nocov

  sr_csr_t x, sup;
  sr_read(sexp_counts, sexp_margin, &x);
  if (XLENGTH(sexp_group) != x.n) error("Invalid arguments to C_stochasticity_ratio()."); // # nocov
  const int *grp  = INTEGER(sexp_group);
  const int *boot = isNull(sexp_boot) ? NULL : INTEGER(sexp_boot);
  double     seed = asReal(sexp_seed);

  // Supplied null tables.
  const sr_csr_t *supplied = NULL;
  if (!isNull(sexp_supplied)) {
    SEXP one = PROTECT(ScalarInteger(1));
    sr_read(sexp_supplied, one, &sup);
    UNPROTECT(1);
    supplied = &sup;
  }

  // Tests: the first null tables, as they are drawn.
  if (n_tables > 0) {
    SEXP out = PROTECT(allocVector(VECSXP, n_tables));
    double **tables = (double **) R_alloc((size_t) n_tables, sizeof(double *));
    for (int r = 0; r < n_tables; r++) {
      SEXP m = allocMatrix(REALSXP, x.n, x.D);
      SET_VECTOR_ELT(out, r, m);
      tables[r] = REAL(m);
    }
    stochasticity_ratio(&x, grp, opt, seed, supplied, boot, tables, NULL);
    UNPROTECT(1);
    return out;
  }

  int P  = stochasticity_pairs(grp, x.n, G);
  int NB = G * (B + 1);
  const char *names[] = { "i", "j", "sim", "mean", "st", "mst",
                          "sw", "s_st", "s_mst", "s_xi", "s_xid", "mn", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, names));
  SEXP s_i   = PROTECT(allocVector(INTSXP, P));
  SEXP s_j   = PROTECT(allocVector(INTSXP, P));
  SEXP s_sim = PROTECT(allocVector(REALSXP, P));
  SEXP s_mn  = PROTECT(allocVector(REALSXP, P));
  SEXP s_st  = PROTECT(allocVector(REALSXP, P));
  SEXP s_mst = PROTECT(allocVector(REALSXP, P));
  SEXP v_sw  = PROTECT(allocVector(REALSXP, NB));
  SEXP v_sst = PROTECT(allocVector(REALSXP, NB));
  SEXP v_sms = PROTECT(allocVector(REALSXP, NB));
  SEXP v_sxi = PROTECT(allocVector(REALSXP, NB));
  SEXP v_sxd = PROTECT(allocVector(REALSXP, NB));
  SEXP v_mn  = PROTECT(allocVector(REALSXP, NB));

  sr_out_t out = {
    INTEGER(s_i), INTEGER(s_j), REAL(s_sim), REAL(s_mn), REAL(s_st),
    REAL(s_mst), REAL(v_sw), REAL(v_sst), REAL(v_sms), REAL(v_sxi),
    REAL(v_sxd), REAL(v_mn)
  };
  stochasticity_ratio(&x, grp, opt, seed, supplied, boot, NULL, &out);

  SEXP parts[] = { s_i, s_j, s_sim, s_mn, s_st, s_mst, v_sw, v_sst, v_sms, v_sxi, v_sxd, v_mn };
  for (int k = 0; k < 12; k++) SET_VECTOR_ELT(result, k, parts[k]);
  UNPROTECT(13);
  return result;
}

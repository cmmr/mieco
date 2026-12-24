// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/assembly.c.

#include "mieco.h"
#include "assembly.h"


// assembly_table() of a table of R's.
static void read_csr (SEXP sexp_counts, SEXP sexp_margin, asm_csr_t *x) {
  init_n_ptrs(20);
  assembly_table(new_ecomatrix(sexp_counts, sexp_margin), x);
}

// assembly_pairs() of NULL, or of sorted positions.
static void read_pairs (SEXP sexp_pairs, int n, asm_pairs_t *pr) {
  if (isNull(sexp_pairs)) assembly_pairs(NULL, 0, n, pr);
  else assembly_pairs(REAL(sexp_pairs), LENGTH(sexp_pairs), n, pr);
}

// Vectors of R's, filled from x.
static SEXP int_vec (const int *x, R_xlen_t n) {
  SEXP v = allocVector(INTSXP, n);
  if (n > 0) memcpy(INTEGER(v), x, (size_t) n * sizeof(int));
  return v;
}

static SEXP real_vec (const double *x, R_xlen_t n) {
  SEXP v = allocVector(REALSXP, n);
  if (n > 0) memcpy(REAL(v), x, (size_t) n * sizeof(double));
  return v;
}


//======================================================
// counts     samples x D taxa; taxa are tips 0 .. D - 1.
// epar, echd, elen: a binary tree over T = D tips, or
//            NULL with dm (packed, T = D).
// stat       0 MPD, 1 MNTD.
// pairs      NULL, or sorted 1-based positions (double).
// n_draws    shuffles (0: observed only); seed.
// perms      NULL, or an integer n_draws x D matrix of
//            0-based tips (row r: draw r), used instead.
//
// Returns list(obs, mean, sd, n_used), each over the
// whole triangle (NA where not computed).
//======================================================
SEXP C_beta_phylo (
    SEXP sexp_counts, SEXP sexp_margin,
    SEXP sexp_epar, SEXP sexp_echd, SEXP sexp_elen, SEXP sexp_dm,
    SEXP sexp_stat, SEXP sexp_weighted, SEXP sexp_pairs,
    SEXP sexp_n_draws, SEXP sexp_seed, SEXP sexp_cpus, SEXP sexp_perms ) {

  int stat      = asInteger(sexp_stat);
  int weighted  = asLogical(sexp_weighted);
  int n_draws   = asInteger(sexp_n_draws);
  int n_threads = asInteger(sexp_cpus);
  double seed_d = asReal(sexp_seed);
  int tree      = !isNull(sexp_epar);

  if (stat < 0 || stat > 1 || weighted == NA_LOGICAL || n_draws < 0 ||
      n_threads < 1 || !R_FINITE(seed_d))
    error("Invalid arguments to C_beta_phylo()."); // # nocov

  asm_csr_t x;
  read_csr(sexp_counts, sexp_margin, &x);
  int n = x.n, D = x.D, T = D;

  if (D < 1) error("Invalid arguments to C_beta_phylo()."); // # nocov
  if (tree && (XLENGTH(sexp_epar) != 2 * (R_xlen_t) T - 2 ||
               XLENGTH(sexp_echd) != XLENGTH(sexp_epar) ||
               XLENGTH(sexp_elen) != XLENGTH(sexp_epar)))
    error("Invalid arguments to C_beta_phylo()."); // # nocov
  if (!tree && XLENGTH(sexp_dm) != (R_xlen_t) T * (T - 1) / 2)
    error("Invalid arguments to C_beta_phylo()."); // # nocov
  if (!isNull(sexp_perms) && (TYPEOF(sexp_perms) != INTSXP ||
      XLENGTH(sexp_perms) != (R_xlen_t) n_draws * D))
    error("Invalid arguments to C_beta_phylo()."); // # nocov

  asm_pairs_t pr;
  read_pairs(sexp_pairs, n, &pr);

  // Results over the whole triangle.
  R_xlen_t ND = (R_xlen_t) ((double) n * (n - 1) / 2);
  const char *names[] = { "obs", "mean", "sd", "n_used", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, names));
  SEXP s_obs  = PROTECT(allocVector(REALSXP, ND));
  SEXP s_mean = PROTECT(allocVector(REALSXP, ND));
  SEXP s_sd   = PROTECT(allocVector(REALSXP, ND));
  SEXP s_used = PROTECT(allocVector(INTSXP, ND));

  assembly_beta_phylo(
    &x, &pr, tree ? INTEGER(sexp_epar) : NULL, tree ? INTEGER(sexp_echd) : NULL,
    tree ? REAL(sexp_elen) : NULL, tree ? NULL : REAL(sexp_dm),
    stat, weighted, n_draws, seed_d, n_threads,
    isNull(sexp_perms) ? NULL : INTEGER(sexp_perms),
    REAL(s_obs), REAL(s_mean), REAL(s_sd), INTEGER(s_used) );

  SET_VECTOR_ELT(result, 0, s_obs);
  SET_VECTOR_ELT(result, 1, s_mean);
  SET_VECTOR_ELT(result, 2, s_sd);
  SET_VECTOR_ELT(result, 3, s_used);
  UNPROTECT(5);
  return result;
}



//======================================================
// counts    samples x D taxa (mode 0: whole numbers).
// mode      0 raup_crick_bray(), 1 raup_crick_null().
// pairs     NULL, or sorted 1-based positions (double).
// supplied  NULL, or a table of null communities,
//           n_draws x n rows (draw, sample).
//
// Returns list(obs, lt, eq, gt) over the whole triangle.
//======================================================
SEXP C_raup_crick (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_mode, SEXP sexp_pairs,
    SEXP sexp_n_draws, SEXP sexp_seed, SEXP sexp_cpus, SEXP sexp_supplied ) {

  int mode      = asInteger(sexp_mode);
  int n_draws   = asInteger(sexp_n_draws);
  int n_threads = asInteger(sexp_cpus);
  double seed_d = asReal(sexp_seed);
  if (mode < 0 || mode > 1 || n_draws < 0 || n_threads < 1 || !R_FINITE(seed_d))
    error("Invalid arguments to C_raup_crick()."); // # nocov

  asm_csr_t x;
  read_csr(sexp_counts, sexp_margin, &x);
  int n = x.n, D = x.D;
  if (mode == 0) assembly_whole(&x);

  asm_pairs_t pr;
  read_pairs(sexp_pairs, n, &pr);

  // Supplied null communities.
  asm_csr_t s;
  int supplied = !isNull(sexp_supplied);
  if (supplied) {
    SEXP sexp_one = PROTECT(ScalarInteger(1));
    read_csr(sexp_supplied, sexp_one, &s);
    UNPROTECT(1);
    size_t rows = (size_t) n_draws * n;
    if (s.D != D || (size_t) s.n != rows) error("Invalid arguments to C_raup_crick()."); // # nocov
  }

  R_xlen_t ND = (R_xlen_t) ((double) n * (n - 1) / 2);
  const char *names[] = { "obs", "lt", "eq", "gt", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, names));
  SEXP s_obs  = PROTECT(allocVector(REALSXP, ND));
  SEXP s_lt   = PROTECT(allocVector(INTSXP, ND));
  SEXP s_eq   = PROTECT(allocVector(INTSXP, ND));
  SEXP s_gt   = PROTECT(allocVector(INTSXP, ND));

  assembly_raup_crick(
    &x, &pr, mode, n_draws, seed_d, n_threads, supplied ? &s : NULL,
    REAL(s_obs), INTEGER(s_lt), INTEGER(s_eq), INTEGER(s_gt) );

  SET_VECTOR_ELT(result, 0, s_obs);
  SET_VECTOR_ELT(result, 1, s_lt);
  SET_VECTOR_ELT(result, 2, s_eq);
  SET_VECTOR_ELT(result, 3, s_gt);
  UNPROTECT(5);
  return result;
}



//======================================================
// counts    samples x D taxa, whole numbers.
// bin       D integers: each taxon's bin, 0 .. K - 1
//           (-1: none; only for taxa absent from every
//           sample).
// epar, echd, elen: a binary tree over tips 0 .. D - 1,
//           or NULL with dm (packed, D x D).
// pairs     NULL, or sorted 1-based positions (double).
// pgroup    one 0-based group per pair (G groups), or
//           NULL (one group).
// index     0 confidence, 1 ses_rc; nti, rc, conf.
// detail    also return every slot's values.
//
// Returns list(importance (P x 5, NA for a pair with an
// empty sample), bins ((G + 1) x K x 7: per group, then
// all pairs: sum w, sum w by class (5), and the number of
// pairs), and with detail, the slots: pair, bin, w,
// mpd_obs, mpd_mean, mpd_sd, mpd_lt, mpd_gt, mpd_index,
// bc_obs, bc_mean, bc_lt, bc_gt, bc_index, class).
//======================================================
SEXP C_icamp (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_bin,
    SEXP sexp_epar, SEXP sexp_echd, SEXP sexp_elen, SEXP sexp_dm,
    SEXP sexp_pairs, SEXP sexp_pgroup, SEXP sexp_index, SEXP sexp_cuts,
    SEXP sexp_n_draws, SEXP sexp_seed, SEXP sexp_cpus, SEXP sexp_detail ) {

  int index     = asInteger(sexp_index);
  int n_draws   = asInteger(sexp_n_draws);
  int n_threads = asInteger(sexp_cpus);
  double seed_d = asReal(sexp_seed);
  int detail    = asLogical(sexp_detail);
  int tree      = !isNull(sexp_epar);

  if (index < 0 || index > 1 || n_draws < 1 || n_threads < 1 || !R_FINITE(seed_d) ||
      XLENGTH(sexp_cuts) != 3 || detail == NA_LOGICAL)
    error("Invalid arguments to C_icamp()."); // # nocov

  asm_csr_t x;
  read_csr(sexp_counts, sexp_margin, &x);
  int n = x.n, D = x.D;
  if (D < 1 || XLENGTH(sexp_bin) != D) error("Invalid arguments to C_icamp()."); // # nocov
  assembly_whole(&x);
  if (tree && (XLENGTH(sexp_epar) != 2 * (R_xlen_t) D - 2 ||
               XLENGTH(sexp_echd) != XLENGTH(sexp_epar) || XLENGTH(sexp_elen) != XLENGTH(sexp_epar)))
    error("Invalid arguments to C_icamp()."); // # nocov
  if (!tree && XLENGTH(sexp_dm) != (R_xlen_t) D * (D - 1) / 2)
    error("Invalid arguments to C_icamp()."); // # nocov

  asm_pairs_t pr;
  read_pairs(sexp_pairs, n, &pr);
  int P = pr.P;
  const int *pgroup = isNull(sexp_pgroup) ? NULL : INTEGER(sexp_pgroup);
  if (pgroup && XLENGTH(sexp_pgroup) != P) error("Invalid arguments to C_icamp()."); // # nocov

  SEXP s_imp = PROTECT(allocMatrix(REALSXP, P > 0 ? P : 0, IC_NPROC));

  asm_icamp_t s;
  assembly_icamp(
    &x, &pr, INTEGER(sexp_bin),
    tree ? INTEGER(sexp_epar) : NULL, tree ? INTEGER(sexp_echd) : NULL,
    tree ? REAL(sexp_elen) : NULL, tree ? NULL : REAL(sexp_dm),
    pgroup, index, REAL(sexp_cuts), n_draws, seed_d, n_threads, detail,
    REAL(s_imp), &s );

  SEXP s_bins = PROTECT(alloc3DArray(REALSXP, s.n_groups, s.n_bins, 7));
  memcpy(REAL(s_bins), s.bins, (size_t) XLENGTH(s_bins) * sizeof(double));

  SEXP s_det = R_NilValue;
  if (detail) {
    R_xlen_t ND = (R_xlen_t) s.n_slots;
    const char *dnames[] = {
      "pair", "bin", "w", "mpd_obs", "mpd_mean", "mpd_sd", "mpd_lt", "mpd_gt", "mpd_index",
      "bc_obs", "bc_mean", "bc_lt", "bc_gt", "bc_index", "class", "" };
    s_det = PROTECT(mkNamed(VECSXP, dnames));
    SET_VECTOR_ELT(s_det,  0, int_vec(s.pair, ND));
    SET_VECTOR_ELT(s_det,  1, int_vec(s.bin, ND));
    SET_VECTOR_ELT(s_det,  2, real_vec(s.w, ND));
    SET_VECTOR_ELT(s_det,  3, real_vec(s.mpd_obs, ND));
    SET_VECTOR_ELT(s_det,  4, real_vec(s.mpd_mean, ND));
    SET_VECTOR_ELT(s_det,  5, real_vec(s.mpd_sd, ND));
    SET_VECTOR_ELT(s_det,  6, int_vec(s.mpd_lt, ND));
    SET_VECTOR_ELT(s_det,  7, int_vec(s.mpd_gt, ND));
    SET_VECTOR_ELT(s_det,  8, real_vec(s.mpd_index, ND));
    SET_VECTOR_ELT(s_det,  9, real_vec(s.bc_obs, ND));
    SET_VECTOR_ELT(s_det, 10, real_vec(s.bc_mean, ND));
    SET_VECTOR_ELT(s_det, 11, int_vec(s.bc_lt, ND));
    SET_VECTOR_ELT(s_det, 12, int_vec(s.bc_gt, ND));
    SET_VECTOR_ELT(s_det, 13, real_vec(s.bc_index, ND));
    SET_VECTOR_ELT(s_det, 14, int_vec(s.cls, ND));
    UNPROTECT(1);
  }
  PROTECT(s_det);

  const char *names[] = { "importance", "bins", "detail", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(result, 0, s_imp);
  SET_VECTOR_ELT(result, 1, s_bins);
  SET_VECTOR_ELT(result, 2, s_det);
  UNPROTECT(4);
  return result;
}

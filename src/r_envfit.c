// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/envfit.c.

#include "mieco.h"
#include "envfit.h"


//======================================================
// q:       n x r orthonormal basis of the centred
//          coordinates, or NULL if there are no vectors.
// counts:  The vectors: a table in any form mieco's
//          counts take (dense, Matrix, slam), or NULL.
// margin, norm, pseudocount: as for counts elsewhere.
// map:     For each sample of counts, its row in the
//          ordination (0-based), or -1 to leave it out.
// xc:      n x k centred coordinates, for factors.
// grp:     n x f integer matrix of 0-based level codes, or
//          NULL if there are no factors.
// nlev:    Levels of each factor.
// perms:   n x n_perm 0-based permutations, or NULL.
// strata:  Each sample's stratum, 0-based, or NULL.
// opts:    c(n_perm, seed, n_threads).
//
// Returns list(r2v, r2f, qtv, mean, ss, const):
//   r2v    (n_perm + 1) x m r^2 of each vector, row 1
//          observed.
//   r2f    (n_perm + 1) x f r^2 of each factor.
//   qtv    r x m: Q' v_c, observed.
//   mean, ss, const: each vector's mean, ||v_c||^2, and
//          whether it is constant.
//======================================================
SEXP C_envfit(
    SEXP sexp_q, SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm,
    SEXP sexp_pseudocount, SEXP sexp_map, SEXP sexp_xc, SEXP sexp_grp,
    SEXP sexp_nlev, SEXP sexp_perms, SEXP sexp_strata, SEXP sexp_opts ) {

  int n_perm    = INTEGER(sexp_opts)[0];
  int seed      = INTEGER(sexp_opts)[1];
  int n_threads = INTEGER(sexp_opts)[2];
  int n         = nrows(sexp_xc);
  int kx        = ncols(sexp_xc);

  if (n < 2 || n_perm < 0 || n_threads < 1 || kx < 1)
    error("Invalid arguments to C_envfit()."); // # nocov

  // Vectors.
  const double *q    = NULL;
  const int    *map  = NULL;
  ecomatrix_t  *em   = NULL;
  int           r    = 0, m = 0, norm = 0;
  double        pseudocount = 0;

  if (!isNull(sexp_counts)) {

    q = REAL(sexp_q);
    r = ncols(sexp_q);
    if (nrows(sexp_q) != n || r < 1)
      error("Invalid arguments to C_envfit()."); // # nocov

    norm        = asInteger(sexp_norm);
    pseudocount = asReal(sexp_pseudocount);

    init_n_ptrs(10);
    em  = new_ecomatrix(sexp_counts, sexp_margin);
    m   = em->n_otus;
    map = INTEGER(sexp_map);

    if (XLENGTH(sexp_map) != em->n_samples) {
      free_all();                                 // # nocov
      error("Invalid arguments to C_envfit()."); // # nocov
    }
  }

  // Factors.
  int        n_fac = isNull(sexp_grp) ? 0    : ncols(sexp_grp);
  const int *grp   = isNull(sexp_grp) ? NULL : INTEGER(sexp_grp);
  const int *nlev  = isNull(sexp_grp) ? NULL : INTEGER(sexp_nlev);

  perm_source_t ps;
  perm_source_init(&ps, n, sexp_perms, sexp_strata, seed);

  SEXP sexp_mean  = PROTECT(allocVector(REALSXP, m));
  SEXP sexp_ss    = PROTECT(allocVector(REALSXP, m));
  SEXP sexp_const = PROTECT(allocVector(LGLSXP,  m));
  SEXP sexp_qtv   = PROTECT(allocMatrix(REALSXP, r, m));
  SEXP sexp_r2v   = PROTECT(allocMatrix(REALSXP, n_perm + 1, m));
  SEXP sexp_r2f   = PROTECT(allocMatrix(REALSXP, n_perm + 1, n_fac));

  envfit_stats(
    REAL(sexp_xc), n, kx, q, r, em, norm, pseudocount, map, grp, n_fac, nlev,
    &ps, n_perm, n_threads, REAL(sexp_r2v), REAL(sexp_r2f), REAL(sexp_qtv),
    REAL(sexp_mean), REAL(sexp_ss), LOGICAL(sexp_const) );

  const char *names[] = { "r2v", "r2f", "qtv", "mean", "ss", "const", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_r2v);
  SET_VECTOR_ELT(sexp_result, 1, sexp_r2f);
  SET_VECTOR_ELT(sexp_result, 2, sexp_qtv);
  SET_VECTOR_ELT(sexp_result, 3, sexp_mean);
  SET_VECTOR_ELT(sexp_result, 4, sexp_ss);
  SET_VECTOR_ELT(sexp_result, 5, sexp_const);

  UNPROTECT(7);
  return sexp_result;
}

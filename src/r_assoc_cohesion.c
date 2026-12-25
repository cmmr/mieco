// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/assoc_cohesion.c.

#include "mieco.h"
#include "assoc_cohesion.h"


// R interface: counts, margin, cpus. Returns
// list(mean, n_present, totals).
SEXP C_feature_rel_stats(SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_cpus) {

  int cpus = asInteger(sexp_cpus);
  da_table_t t;
  da_table_init(sexp_counts, sexp_margin, NORM_NONE, 0, cpus < 1 ? 1 : cpus, &t);

  SEXP res  = PROTECT(allocVector(VECSXP, 3));
  SEXP smu  = PROTECT(allocVector(REALSXP, t.D)); SET_VECTOR_ELT(res, 0, smu);
  SEXP sprs = PROTECT(allocVector(INTSXP,  t.D)); SET_VECTOR_ELT(res, 1, sprs);
  SEXP stot = PROTECT(allocVector(REALSXP, t.n)); SET_VECTOR_ELT(res, 2, stot);

  feature_rel_stats(&t, REAL(smu), INTEGER(sprs), REAL(stot));

  UNPROTECT(4);
  return res;
}


// R interface: counts, margin, keep (0-based features),
// cpus. Returns the n x length(keep) matrix of relative
// abundances (0 in samples with a total of 0).
SEXP C_feature_rel_dense(SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_keep, SEXP sexp_cpus) {

  int cpus = asInteger(sexp_cpus);
  da_table_t t;
  da_table_init(sexp_counts, sexp_margin, NORM_NONE, 0, cpus < 1 ? 1 : cpus, &t);

  int  k   = LENGTH(sexp_keep);
  SEXP res = PROTECT(allocMatrix(REALSXP, t.n, k));
  feature_rel_dense(&t, INTEGER(sexp_keep), k, REAL(res));

  UNPROTECT(1);
  return res;
}


//======================================================
// R interface.
//
// x:        the n x p matrix of relative abundances.
// model:    1 taxa shuffle, 2 row shuffle.
// draws:    draws per focal feature.
// seed:     the seed.
// trace:    a focal feature (0-based) whose permutations to
//           return, or -1.
// cpus:     threads.
//
// Returns the p x p matrix E, E[j, i] the expected
// correlation of feature j with focal feature i (diagonal
// 1). With trace >= 0, attribute "perms" holds that focal's
// permutations (0-based): for the taxa shuffle, an n x p x
// draws array, [s, j, d] the sample whose value of j sample
// s takes in draw d (column i unused); for the row shuffle,
// p x n x draws, [j, s, d] the feature whose value j takes
// in sample s (j itself where the value is 0; row i
// unused).
//======================================================
SEXP C_cohesion_null(SEXP sexp_x, SEXP sexp_model, SEXP sexp_draws, SEXP sexp_seed,
                     SEXP sexp_trace, SEXP sexp_cpus) {

  int n    = nrows(sexp_x);
  int p    = ncols(sexp_x);
  int D    = asInteger(sexp_draws);
  int cpus = asInteger(sexp_cpus);
  if (n < 2 || p < 2 || D < 1 || cpus < 1) error("Invalid arguments to C_cohesion_null()."); // # nocov

  int   trace = asInteger(sexp_trace);
  int  *perms = NULL;
  SEXP  res   = PROTECT(allocMatrix(REALSXP, p, p));
  if (trace >= 0) {
    SEXP sp = PROTECT(allocVector(INTSXP, (R_xlen_t) n * p * D));
    setAttrib(res, install("perms"), sp);
    UNPROTECT(1);
    perms = INTEGER(sp);
  }

  cohesion_null(
    n, p, REAL(sexp_x), asInteger(sexp_model), D, asInteger(sexp_seed), trace, cpus,
    REAL(res), perms );

  UNPROTECT(1);
  return res;
}

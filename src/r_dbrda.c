// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/dbrda.c.

#include "mieco.h"
#include "dbrda.h"


// A vector or matrix of R's, filled from x.
static SEXP copy_real(SEXP to, const double *x) {
  if (XLENGTH(to) > 0) memcpy(REAL(to), x, (size_t) XLENGTH(to) * sizeof(double));
  return to;
}


// The columns of a design for n samples.
static int design_cols(SEXP sexp_x, int n) {
  int p = (n > 0) ? (int) (XLENGTH(sexp_x) / n) : 0;
  if (!isReal(sexp_x) || XLENGTH(sexp_x) != (R_xlen_t) n * p)
    error("Invalid design."); // # nocov
  return p;
}


// The list that C_dbrda() documents, with n_more elements
// after its own, for the caller to fill and name.
#define CORD_LEN 15

static SEXP cord_list(const cord_result_t *r, int n_more, const char **more) {

  const char *own[CORD_LEN] = {
    "scores", "eig", "n_con", "con_eig", "total", "conditional",
    "constrained", "kept", "biplot", "u", "steps", "converged",
    "real", "imaginary", "dense" };

  SEXP res   = PROTECT(allocVector(VECSXP, CORD_LEN + n_more));
  SEXP names = PROTECT(allocVector(STRSXP, CORD_LEN + n_more));
  for (int i = 0; i < CORD_LEN + n_more; i++)
    SET_STRING_ELT(names, i, mkChar(i < CORD_LEN ? own[i] : more[i - CORD_LEN]));
  setAttrib(res, R_NamesSymbol, names);

  SEXP sexp_kept = allocVector(LGLSXP, r->p);
  SET_VECTOR_ELT(res,  7, sexp_kept);
  for (int c = 0; c < r->p; c++) LOGICAL(sexp_kept)[c] = r->kept[c];

  SET_VECTOR_ELT(res,  0, copy_real(allocMatrix(REALSXP, r->n, r->m), r->scores));
  SET_VECTOR_ELT(res,  1, copy_real(allocVector(REALSXP, r->m), r->eig));
  SET_VECTOR_ELT(res,  2, ScalarInteger(r->n_con));
  SET_VECTOR_ELT(res,  3, copy_real(allocVector(REALSXP, r->n_con_eig), r->con_eig));
  SET_VECTOR_ELT(res,  4, ScalarReal(r->total));
  SET_VECTOR_ELT(res,  5, ScalarReal(r->conditional));
  SET_VECTOR_ELT(res,  6, ScalarReal(r->constrained));
  SET_VECTOR_ELT(res,  8, copy_real(allocMatrix(REALSXP, r->n_biplot, r->n_con), r->biplot));
  SET_VECTOR_ELT(res,  9, copy_real(allocMatrix(REALSXP, r->n, r->n_u), r->u));
  SET_VECTOR_ELT(res, 10, ScalarInteger(r->steps));
  SET_VECTOR_ELT(res, 11, ScalarLogical(r->converged));
  SET_VECTOR_ELT(res, 12, ScalarReal(r->real));
  SET_VECTOR_ELT(res, 13, ScalarReal(r->imaginary));
  SET_VECTOR_ELT(res, 14, ScalarLogical(r->dense));

  UNPROTECT(2);
  return res;
}


//======================================================
//   sexp_dist   Packed lower triangle of D (double),
//               for n >= 2 samples.
//   sexp_x      n x p design matrix (double): the first
//               `nz` columns are conditioning variables,
//               the rest constraints. Centred here.
//   sexp_k      Axes wanted (>= 1).
//   sexp_adj    Multiplier for G (vegan's 1/(n-1) for
//               "mean squared distances", else 1).
//   sexp_pos    1 for capscale(): analyze G+, not G.
//
// Returns list(
//   scores        n x m: wa scores for constrained axes,
//                 unit eigenvectors for unconstrained ones,
//   eig           m eigenvalues, times adj,
//   n_con         how many of the m axes are constrained,
//   con_eig       all non-zero constrained eigenvalues,
//   total, conditional, constrained   inertia,
//   kept          per design column, 1 if not aliased,
//   biplot        (kept constraint columns) x n_con,
//   u             n x (positive constrained axes) unit
//                 eigenvectors (lc scores, unscaled),
//   steps, converged,
//   real          trace(G+) times adj (= total for G),
//   imaginary     the sum of G's negative eigenvalues
//                 times adj, for capscale() (else 0),
//   dense         TRUE if G+ was found by a full eigen-
//                 decomposition (G had a negative one) )
//======================================================
SEXP C_dbrda(
    SEXP sexp_dist, SEXP sexp_n, SEXP sexp_x, SEXP sexp_nz,
    SEXP sexp_k, SEXP sexp_adj, SEXP sexp_pos, SEXP sexp_n_threads ) {

  int    n         = asInteger(sexp_n);
  int    nz        = asInteger(sexp_nz);
  int    k         = asInteger(sexp_k);
  double adj       = asReal(sexp_adj);
  int    positive  = asLogical(sexp_pos) == TRUE;
  int    n_threads = asInteger(sexp_n_threads);
  int    p         = (n > 0) ? (int) (XLENGTH(sexp_x) / n) : 0;

  if (n < 2 || k < 1 || n_threads < 1 || nz < 0 || nz > p ||
      !isReal(sexp_x) || XLENGTH(sexp_x) != (R_xlen_t) n * p ||
      XLENGTH(sexp_dist) != (R_xlen_t) n * (n - 1) / 2 || !(adj > 0))
    error("Invalid arguments to C_dbrda()."); // # nocov

  cord_result_t res;
  dbrda_solve(
    REAL(sexp_dist), n, REAL(sexp_x), p, nz, k, adj, positive, n_threads, &res );

  return cord_list(&res, 0, NULL);
}


//======================================================
//   sexp_counts, sexp_margin, sexp_norm, sexp_pseudocount,
//   sexp_scale   as for C_pca();
//   sexp_x, sexp_nz, sexp_k   as for C_dbrda().
//
// Returns C_dbrda()'s list, plus
//   loadings   p x m: A' u for each axis's unit
//              eigenvector u (lc scores, unscaled), in
//              the axes' (fixed) signs.
//======================================================
SEXP C_rda(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm,
    SEXP sexp_pseudocount, SEXP sexp_scale, SEXP sexp_x, SEXP sexp_nz,
    SEXP sexp_k, SEXP sexp_n_threads ) {

  int    norm        = asInteger(sexp_norm);
  double pseudocount = asReal(sexp_pseudocount);
  int    scale       = asLogical(sexp_scale) == TRUE;
  int    nz          = asInteger(sexp_nz);
  int    k           = asInteger(sexp_k);
  int    n_threads   = asInteger(sexp_n_threads);

  if (k < 1 || n_threads < 1)
    error("Invalid arguments to C_rda()."); // # nocov

  init_n_ptrs(10);

  pca_table_t tbl;
  double trace_g = pca_table_init(
    sexp_counts, sexp_margin, norm, pseudocount, scale, n_threads, &tbl );

  cord_result_t res;
  int           px = design_cols(sexp_x, tbl.n);
  rda_solve(&tbl, trace_g, REAL(sexp_x), px, nz, k, n_threads, &res);

  SEXP sexp_load = PROTECT(allocMatrix(REALSXP, tbl.p, res.m));
  rda_loadings(&tbl, &res, n_threads, REAL(sexp_load));

  free_all();

  const char *more[] = { "loadings" };
  SEXP out = PROTECT(cord_list(&res, 1, more));
  SET_VECTOR_ELT(out, CORD_LEN, sexp_load);

  UNPROTECT(2);
  return out;
}


//======================================================
//   sexp_counts, sexp_margin   the table, as for C_pca();
//   sexp_x, sexp_nz, sexp_k    as for C_dbrda();
//   sexp_perms   n x n_perm 0-based permutations, or NULL;
//   sexp_n_perm  permutations for the adjusted R-squared
//                (0 for none);
//   sexp_seed    their seed, when sexp_perms is NULL;
//   sexp_fixed   TRUE to permute Qbar's rows against the
//                fixed design even without conditions
//                (varpart(chisquare = TRUE), as vegan's).
//
// Returns C_dbrda()'s list, plus
//   loadings      p x m: vegan's species scores, scaling 2;
//   w             sqrt(r), n;
//   perm_inertia  the constrained inertia for each
//                 permutation (n_perm): with conditions
//                 (or sexp_fixed), that of conditions and constraints
//                 together, with Qbar's rows permuted
//                 against the fixed design;
//   perm_cond     ... and of the conditions alone (only
//                 with conditions; else 0s).
// or, if some samples have no observations, list(empty =
// their 1-based indices).
//======================================================
SEXP C_cca(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_x, SEXP sexp_nz,
    SEXP sexp_k, SEXP sexp_perms, SEXP sexp_n_perm, SEXP sexp_seed,
    SEXP sexp_fixed, SEXP sexp_n_threads ) {

  int fixed     = asLogical(sexp_fixed) == TRUE;
  int nz        = asInteger(sexp_nz);
  int k         = asInteger(sexp_k);
  int n_perm    = asInteger(sexp_n_perm);
  int n_threads = asInteger(sexp_n_threads);

  if (k < 1 || n_threads < 1 || n_perm < 0)
    error("Invalid arguments to C_cca()."); // # nocov

  init_n_ptrs(10);

  int    n, p, *empty;
  double trace_g = cca_table_init(sexp_counts, sexp_margin, n_threads, &n, &p, &empty);

  if (trace_g < 0) {
    int ne = 0;
    for (int i = 0; i < n; i++) ne += empty[i];
    SEXP idx = PROTECT(allocVector(INTSXP, ne));
    for (int i = 0, a = 0; i < n; i++) if (empty[i]) INTEGER(idx)[a++] = i + 1;
    const char *names[] = { "empty", "" };
    SEXP out = PROTECT(mkNamed(VECSXP, names));
    SET_VECTOR_ELT(out, 0, idx);
    UNPROTECT(2);
    return out;
  }

  if (n < 2) error("Invalid arguments to C_cca()."); // # nocov

  cord_design_t des;
  cord_result_t res;
  int           px = design_cols(sexp_x, n);
  cca_solve(trace_g, n, REAL(sexp_x), px, nz, k, n_threads, &des, &res);

  SEXP sexp_load = PROTECT(allocMatrix(REALSXP, p, res.m));
  cca_loadings(&res, REAL(sexp_load));

  SEXP sexp_w  = PROTECT(copy_real(allocVector(REALSXP, n), cca_sqrt_r()));
  SEXP sexp_pi = PROTECT(allocVector(REALSXP, n_perm));
  SEXP sexp_pc = PROTECT(allocVector(REALSXP, n_perm));
  if (n_perm > 0) {
    perm_source_t ps;
    perm_source_init(&ps, n, sexp_perms, R_NilValue, asInteger(sexp_seed));
    cca_perms(&des, REAL(sexp_x), fixed, &ps, n_perm, REAL(sexp_pi), REAL(sexp_pc));
  }

  const char *more[] = { "loadings", "w", "perm_inertia", "perm_cond" };
  SEXP out = PROTECT(cord_list(&res, 4, more));
  SET_VECTOR_ELT(out, CORD_LEN,     sexp_load);
  SET_VECTOR_ELT(out, CORD_LEN + 1, sexp_w);
  SET_VECTOR_ELT(out, CORD_LEN + 2, sexp_pi);
  SET_VECTOR_ELT(out, CORD_LEN + 3, sexp_pc);

  UNPROTECT(5);
  return out;
}


//======================================================
// varpart() (and forward_select()): list(total, cross), as
// cord_cross_dist() and cord_cross_table() describe.
//
//   sexp_mode        0: sexp_y is a packed lower triangle
//                    of distances, for sexp_n samples;
//                    1: sexp_y is a count table, read with
//                    sexp_margin, sexp_norm, sexp_pseudocount
//                    as for C_pca() (no scaling).
//   sexp_x           n x m design (double), centred here.
//   sexp_block       Columns per block (0 for m).
//======================================================
SEXP C_cord_cross(
    SEXP sexp_mode, SEXP sexp_y, SEXP sexp_n, SEXP sexp_margin,
    SEXP sexp_norm, SEXP sexp_pseudocount, SEXP sexp_x,
    SEXP sexp_block, SEXP sexp_n_threads ) {

  int mode      = asInteger(sexp_mode);
  int n_threads = asInteger(sexp_n_threads);

  if ((mode != 0 && mode != 1) || n_threads < 1 || !isReal(sexp_x) || !isMatrix(sexp_x))
    error("Invalid arguments to C_cord_cross()."); // # nocov

  int n = nrows(sexp_x), m = ncols(sexp_x);
  int block = asInteger(sexp_block);
  if (block == 0) block = m;

  if (n < 2 || block < 0 || (m > 0 && (block < 1 || m % block)))
    error("Invalid arguments to C_cord_cross()."); // # nocov

  SEXP    sexp_cross = PROTECT(allocMatrix(REALSXP, block, m));
  double *cross      = REAL(sexp_cross);
  double *Xc         = cord_center(REAL(sexp_x), n, m);
  double  total;

  if (mode == 0) {

    if (asInteger(sexp_n) != n || XLENGTH(sexp_y) != (R_xlen_t) n * (n - 1) / 2 || !isReal(sexp_y))
      error("Invalid arguments to C_cord_cross()."); // # nocov

    total = cord_cross_dist(REAL(sexp_y), Xc, n, m, block, n_threads, cross);
  }

  else {

    init_n_ptrs(10);

    pca_table_t tbl;
    total = pca_table_init(
      sexp_y, sexp_margin, asInteger(sexp_norm), asReal(sexp_pseudocount),
      0, n_threads, &tbl );

    if (tbl.n != n) {  // # nocov start: R passes the table it measured
      free_all();
      error("Invalid arguments to C_cord_cross().");
    }                  // # nocov end

    cord_cross_table(&tbl, Xc, n, m, block, n_threads, cross);
  }

  const char *names[] = { "total", "cross", "" };
  SEXP out = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(out, 0, ScalarReal(total));
  SET_VECTOR_ELT(out, 1, sexp_cross);

  UNPROTECT(2);
  return out;
}

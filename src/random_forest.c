// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/random_forest.c.

#include "mieco.h"
#include "random_forest.h"


// The table: a dense double matrix (n x p), or list(i, p, x, n) with a CSC
// table (0-based row indices i, column pointers p, values x, n rows).
static rf_table_t rf_table (SEXP sexp_x) {
  rf_table_t tab = { 0, 0, NULL, NULL, NULL, NULL };
  if (isMatrix(sexp_x)) {
    tab.n     = nrows(sexp_x);
    tab.p     = ncols(sexp_x);
    tab.dense = REAL(sexp_x);
  }
  else {
    tab.row     = INTEGER(VECTOR_ELT(sexp_x, 0));
    tab.col_ptr = INTEGER(VECTOR_ELT(sexp_x, 1));
    tab.val     = REAL(VECTOR_ELT(sexp_x, 2));
    tab.n       = asInteger(VECTOR_ELT(sexp_x, 3));
    tab.p       = length(VECTOR_ELT(sexp_x, 1)) - 1;
  }
  return tab;
}


// The forest as an R list.
static SEXP forest_sexp (const rf_tree_t *trees, int n_trees, int k, SEXP inbag) {

  int total = rf_trees_nodes(trees, n_trees);

  const char *names[] = {
    "offsets", "left", "right", "feature", "threshold", "value",
    "impurity", "n_node_samples", "weighted_n_node_samples", "inbag", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  SEXP off = allocVector(INTSXP,  n_trees + 1);        SET_VECTOR_ELT(res, 0, off);
  SEXP lft = allocVector(INTSXP,  total);              SET_VECTOR_ELT(res, 1, lft);
  SEXP rgt = allocVector(INTSXP,  total);              SET_VECTOR_ELT(res, 2, rgt);
  SEXP fea = allocVector(INTSXP,  total);              SET_VECTOR_ELT(res, 3, fea);
  SEXP thr = allocVector(REALSXP, total);              SET_VECTOR_ELT(res, 4, thr);
  SEXP val = allocMatrix(REALSXP, k, total);           SET_VECTOR_ELT(res, 5, val);
  SEXP imp = allocVector(REALSXP, total);              SET_VECTOR_ELT(res, 6, imp);
  SEXP nns = allocVector(INTSXP,  total);              SET_VECTOR_ELT(res, 7, nns);
  SEXP wnn = allocVector(REALSXP, total);              SET_VECTOR_ELT(res, 8, wnn);
  SET_VECTOR_ELT(res, 9, inbag);

  rf_trees_copy(
    trees, n_trees, k, INTEGER(off), INTEGER(lft), INTEGER(rgt), INTEGER(fea),
    REAL(thr), REAL(val), REAL(imp), INTEGER(nns), REAL(wnn) );

  UNPROTECT(1);
  return res;
}


//======================================================
// C_rf_grow(x, rows, y, k, params, class_w, seed,
//           stream_base, numpy_seeds, n_threads)
//
//   x            dense double matrix, or CSC list (see rf_table())
//   rows         0-based training rows, increasing
//   y            per training row: class code 0 .. k-1, or value
//   k            the number of classes; 0 for regression
//   params       integer: n_trees, max_features, min_samples_leaf,
//                min_samples_split, max_depth (NA: none), criterion
//                (0 gini, 1 entropy, 2 mse), balanced_subsample (0/1)
//   max_samples  NULL, or c(type, value): type 1 a count, 2 a fraction
//   class_w      NULL, or per training row: class weight (drives a
//                weighted bootstrap)
//   seed         integer
//   stream_base  double: PCG stream of tree 0
//   numpy_seeds  NULL, or integer per tree (parity mode)
//======================================================
SEXP C_rf_grow (
    SEXP sexp_x, SEXP sexp_rows, SEXP sexp_y, SEXP sexp_k, SEXP sexp_params,
    SEXP sexp_max_samples, SEXP sexp_class_w, SEXP sexp_seed,
    SEXP sexp_stream_base, SEXP sexp_numpy_seeds, SEXP sexp_n_threads ) {

  int  n_rows = length(sexp_rows);
  int *par    = INTEGER(sexp_params);
  int  k      = asInteger(sexp_k);

  rf_table_t  tab = rf_table(sexp_x);
  rf_params_t rf;
  rf.k                  = k;
  rf.n_trees            = par[0];
  rf.max_features       = par[1];
  rf.min_samples_leaf   = par[2];
  rf.min_samples_split  = par[3];
  rf.max_depth          = par[4];
  rf.criterion          = par[5];
  rf.balanced_subsample = par[6];
  rf.max_samples        = isNull(sexp_max_samples) ? NULL : REAL(sexp_max_samples);
  rf.class_w            = isNull(sexp_class_w) ? NULL : REAL(sexp_class_w);
  rf.seed               = asInteger(sexp_seed);
  rf.stream_base        = (uint64_t) asReal(sexp_stream_base);
  rf.numpy_seeds        = isNull(sexp_numpy_seeds) ? NULL : INTEGER(sexp_numpy_seeds);

  SEXP inbag = PROTECT(allocMatrix(INTSXP, n_rows, rf.n_trees));

  rf_tree_t *trees = rf_grow(
    &tab, INTEGER(sexp_rows), n_rows, REAL(sexp_y), &rf, asInteger(sexp_n_threads),
    INTEGER(inbag) );

  SEXP res = PROTECT(forest_sexp(trees, rf.n_trees, k > 0 ? k : 1, inbag));
  rf_trees_free(trees, rf.n_trees);

  UNPROTECT(2);
  return res;
}


// The forest from R.
static void read_forest (SEXP f, rf_forest_t *F) {
  SEXP off = VECTOR_ELT(f, 0);
  F->n_trees   = length(off) - 1;
  F->off       = INTEGER(off);
  F->left      = INTEGER(VECTOR_ELT(f, 1));
  F->right     = INTEGER(VECTOR_ELT(f, 2));
  F->feature   = INTEGER(VECTOR_ELT(f, 3));
  F->threshold = REAL(VECTOR_ELT(f, 4));
  F->value     = REAL(VECTOR_ELT(f, 5));
  F->k         = nrows(VECTOR_ELT(f, 5));
  SEXP ib      = VECTOR_ELT(f, 9);
  F->inbag     = isNull(ib) ? NULL : INTEGER(ib);
  F->n_inbag   = isNull(ib) ? 0 : nrows(ib);
}


//======================================================
// C_rf_predict(forest, x, rows, oob, n_threads): the
// mean of the trees' leaf values (k per row). With oob, row
// i is row i of the forest's training set, and only trees
// whose bootstrap missed it count; the second element gives
// how many did.
//======================================================
SEXP C_rf_predict (
    SEXP sexp_forest, SEXP sexp_x, SEXP sexp_rows, SEXP sexp_oob,
    SEXP sexp_n_threads ) {

  rf_forest_t F;
  read_forest(sexp_forest, &F);
  int n_rows = length(sexp_rows);
  int oob    = asLogical(sexp_oob);

  const char *names[] = { "value", "n_trees", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  SEXP val = allocMatrix(REALSXP, F.k, n_rows);  SET_VECTOR_ELT(res, 0, val);
  SEXP nu  = allocVector(INTSXP, n_rows);        SET_VECTOR_ELT(res, 1, nu);

  rf_table_t tab = rf_table(sexp_x);
  rf_predict(
    &F, &tab, INTEGER(sexp_rows), n_rows, oob, asInteger(sexp_n_threads),
    REAL(val), INTEGER(nu) );

  UNPROTECT(1);
  return res;
}


//======================================================
// C_rf_importance(forest, p): impurity importances,
// as BaseForest.feature_importances_.
//======================================================
SEXP C_rf_importance (SEXP sexp_forest, SEXP sexp_p) {

  rf_forest_t F;
  read_forest(sexp_forest, &F);
  int p = asInteger(sexp_p);
  const double *imp = REAL(VECTOR_ELT(sexp_forest, 6));
  const double *wn  = REAL(VECTOR_ELT(sexp_forest, 8));

  SEXP res = PROTECT(allocVector(REALSXP, p));
  rf_importance(&F, imp, wn, p, REAL(res));

  UNPROTECT(1);
  return res;
}


//======================================================
// C_rf_permutation(forest, x, rows, y, k, seed,
// n_threads): out-of-bag permutation importance. Returns
// the mean and SD over trees, per feature.
//======================================================
SEXP C_rf_permutation (
    SEXP sexp_forest, SEXP sexp_x, SEXP sexp_rows, SEXP sexp_y, SEXP sexp_k,
    SEXP sexp_seed, SEXP sexp_n_threads ) {

  rf_forest_t F;
  read_forest(sexp_forest, &F);
  int n_rows = length(sexp_rows);
  rf_table_t tab = rf_table(sexp_x);
  int p = tab.p;

  const char *names[] = { "mean", "sd", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  SEXP mn = allocVector(REALSXP, p); SET_VECTOR_ELT(res, 0, mn);
  SEXP sd = allocVector(REALSXP, p); SET_VECTOR_ELT(res, 1, sd);

  rf_permutation(
    &F, &tab, INTEGER(sexp_rows), n_rows, REAL(sexp_y), asInteger(sexp_k) > 0,
    asInteger(sexp_seed), asInteger(sexp_n_threads), REAL(mn), REAL(sd) );

  UNPROTECT(1);
  return res;
}


//======================================================
// C_rf_shuffle(x, seed, stream): Fisher-Yates on a PCG
// stream (the CV folds' shuffles).
//======================================================
SEXP C_rf_shuffle (SEXP sexp_x, SEXP sexp_seed, SEXP sexp_stream) {
  SEXP res = PROTECT(duplicate(sexp_x));
  rf_shuffle(INTEGER(res), length(res), (uint64_t) asInteger(sexp_seed), (uint64_t) asReal(sexp_stream));
  UNPROTECT(1);
  return res;
}


//======================================================
// C_rf_rng_test(kind, seed, n, count): for the tests.
//   kind 0  RandomState(seed).random_sample(count)
//   kind 1  RandomState(seed).randint(0, n, count)
//   kind 2  our_rand_r() count times from state `seed`
//   kind 3  the forest's tree seeds: RandomState(seed)
//           .randint(2^31 - 1), count times
//   kind 4  np.sum() of the doubles in `n` (pairwise)
//   kind 5  RandomState(seed).permutation(n), 0-based
//           (count must be n): the legacy shuffle,
//           j = random_interval(i) for i = n - 1, ..., 1,
//           which train_test_split() draws from
//======================================================
SEXP C_rf_rng_test (SEXP sexp_kind, SEXP sexp_seed, SEXP sexp_n, SEXP sexp_count) {
  int kind  = asInteger(sexp_kind);
  int count = asInteger(sexp_count);
  if (kind == 4) return ScalarReal(rf_sum(REAL(sexp_n), length(sexp_n)));
  SEXP res = PROTECT(allocVector(REALSXP, count));
  rf_rng_test(kind, (uint32_t) asReal(sexp_seed), asReal(sexp_n), count, REAL(res));
  UNPROTECT(1);
  return res;
}

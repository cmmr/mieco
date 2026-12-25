// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/lefse.c.

#include "mieco.h"
#include "lefse.h"


// `sexp_total` is NA (values as given), a single total, or (for clade
// tables, whose sample totals are not their columns' sums) one multiplier
// per sample, already total / divisor.
static const double *lf_total (SEXP sexp_total, int n) {
  if (LENGTH(sexp_total) > 1) {
    if (LENGTH(sexp_total) != n) error("`total` must have one multiplier per sample.");  // # nocov
    return REAL(sexp_total);
  }
  double *total = (double *) R_alloc(1, sizeof(double));
  total[0] = asReal(sexp_total);
  return total;
}


// cls: 0-based class of each sample; k classes, none empty.
// Returns list(stat = D values of H, means = k x D).
SEXP C_lefse_kw (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_total, SEXP sexp_cls,
    SEXP sexp_k, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);
  int n = tab.n, D = tab.D, k = asInteger(sexp_k);
  const double *total = lf_total(sexp_total, n);
  if (LENGTH(sexp_cls) != n) error("`cls` must have one value per sample.");  // # nocov

  SEXP stat  = PROTECT(allocVector(REALSXP, D));
  SEXP means = PROTECT(allocMatrix(REALSXP, k, D));

  lefse_kw(
    &tab, total, LENGTH(sexp_total), INTEGER(sexp_cls), k, n_thr, REAL(stat),
    REAL(means) );

  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SEXP nms = PROTECT(allocVector(STRSXP, 2));
  SET_VECTOR_ELT(res, 0, stat);  SET_STRING_ELT(nms, 0, mkChar("stat"));
  SET_VECTOR_ELT(res, 1, means); SET_STRING_ELT(nms, 1, mkChar("means"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(4);
  return res;
}


//======================================================
// The rescaled values of some features, dense (n x p),
// for the LDA.
//======================================================
SEXP C_lefse_columns (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_total, SEXP sexp_feat,
    SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);
  int n = tab.n, p = LENGTH(sexp_feat);
  const double *total = lf_total(sexp_total, n);

  SEXP x = PROTECT(allocMatrix(REALSXP, n, p));
  lefse_columns(&tab, total, LENGTH(sexp_total), INTEGER(sexp_feat), p, REAL(x));
  UNPROTECT(1);
  return x;
}


// feat: 0-based features; sub: 0-based subgroup of each sample (-1: none),
// nsub subgroups; pa, pb: the pairs of subgroups to compare. Returns
// list(w, ties, med1, med2, same), each n_feat x n_pairs.
SEXP C_lefse_wilcoxon (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_total, SEXP sexp_feat,
    SEXP sexp_sub, SEXP sexp_nsub, SEXP sexp_pa, SEXP sexp_pb, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);
  int nsub = asInteger(sexp_nsub);
  int nf = LENGTH(sexp_feat), np = LENGTH(sexp_pa);
  const double *total = lf_total(sexp_total, tab.n);

  const char *names[5] = { "w", "ties", "med1", "med2", "same" };
  SEXP res = PROTECT(allocVector(VECSXP, 5));
  SEXP nms = PROTECT(allocVector(STRSXP, 5));
  for (int j = 0; j < 5; j++) {
    SET_VECTOR_ELT(res, j, allocMatrix(j == 4 ? LGLSXP : REALSXP, nf, np));
    SET_STRING_ELT(nms, j, mkChar(names[j]));
  }
  setAttrib(res, R_NamesSymbol, nms);

  lefse_wilcoxon(
    &tab, total, LENGTH(sexp_total), INTEGER(sexp_feat), nf,
    INTEGER(sexp_sub), nsub, INTEGER(sexp_pa), INTEGER(sexp_pb), np, n_thr,
    REAL(VECTOR_ELT(res, 0)), REAL(VECTOR_ELT(res, 1)),
    REAL(VECTOR_ELT(res, 2)), REAL(VECTOR_ELT(res, 3)),
    LOGICAL(VECTOR_ELT(res, 4)) );

  UNPROTECT(2);
  return res;
}


// x: n x p dense values of the features to score (already jittered when
// `jittered` is TRUE); feat: their 0-based indices in the table (for the
// jitter's streams); cls: 0-based classes (k); pa, pb: the pairs of
// classes; m samples per bootstrap; boots: NULL or m x n_boots 0-based
// samples. Returns list(means = p x n_pairs (each pair's effect, averaged
// over the bootstraps), x = the jittered values, boots = the samples
// drawn, m x n_boots, 0-based).
SEXP C_lefse_lda (
    SEXP sexp_x, SEXP sexp_feat, SEXP sexp_jittered, SEXP sexp_cls, SEXP sexp_k,
    SEXP sexp_pa, SEXP sexp_pb, SEXP sexp_n_boots, SEXP sexp_m, SEXP sexp_min_cl,
    SEXP sexp_boots, SEXP sexp_seed, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  int n = nrows(sexp_x), p = ncols(sexp_x), k = asInteger(sexp_k);
  int n_boots = asInteger(sexp_n_boots), m = asInteger(sexp_m);
  int np = LENGTH(sexp_pa);

  SEXP x = PROTECT(duplicate(sexp_x));
  SEXP means = PROTECT(allocMatrix(REALSXP, p, np));
  SEXP drawn = PROTECT(allocMatrix(INTSXP, m, n_boots));

  lefse_lda(
    REAL(x), n, p, INTEGER(sexp_feat), asLogical(sexp_jittered),
    INTEGER(sexp_cls), k, INTEGER(sexp_pa), INTEGER(sexp_pb), np, n_boots, m,
    asInteger(sexp_min_cl), isNull(sexp_boots) ? NULL : INTEGER(sexp_boots),
    asInteger(sexp_seed), n_thr, REAL(means), INTEGER(drawn) );

  SEXP res = PROTECT(allocVector(VECSXP, 3));
  SEXP nms = PROTECT(allocVector(STRSXP, 3));
  SET_VECTOR_ELT(res, 0, means); SET_STRING_ELT(nms, 0, mkChar("means"));
  SET_VECTOR_ELT(res, 1, x);     SET_STRING_ELT(nms, 1, mkChar("x"));
  SET_VECTOR_ELT(res, 2, drawn); SET_STRING_ELT(nms, 2, mkChar("boots"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(5);
  return res;
}


// clade: D x R, each feature's 0-based clade at each rank (-1 past the end
// of its lineage); n_clades clades; rank1: the rank-1 clades, 0-based, in
// the order their sums enter each sample's divisor. Each clade's sum adds
// its features' values in table order. Returns list(i, j, v, div): the
// samples x clades table as triplets (1-based, by sample then clade) and
// each sample's divisor for rescaling.
SEXP C_lefse_clades (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_clade, SEXP sexp_n_clades,
    SEXP sexp_rank1, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int n = em->n_samples, D = em->n_otus, C = asInteger(sexp_n_clades);
  int R = (D > 0) ? LENGTH(sexp_clade) / D : 0;

  SEXP div = PROTECT(allocVector(REALSXP, n));
  lefse_clades_t out;
  lefse_clades(
    em, INTEGER(sexp_clade), R, C, INTEGER(sexp_rank1), LENGTH(sexp_rank1),
    n_thr, &out, REAL(div) );
  free_all();

  SEXP si  = PROTECT(allocVector(INTSXP, out.nnz));
  SEXP sj  = PROTECT(allocVector(INTSXP, out.nnz));
  SEXP sv  = PROTECT(allocVector(REALSXP, out.nnz));
  memcpy(INTEGER(si), out.i, (size_t) out.nnz * sizeof(int));
  memcpy(INTEGER(sj), out.j, (size_t) out.nnz * sizeof(int));
  memcpy(REAL(sv),    out.v, (size_t) out.nnz * sizeof(double));

  SEXP res = PROTECT(allocVector(VECSXP, 4));
  SEXP nms = PROTECT(allocVector(STRSXP, 4));
  SET_VECTOR_ELT(res, 0, si);  SET_STRING_ELT(nms, 0, mkChar("i"));
  SET_VECTOR_ELT(res, 1, sj);  SET_STRING_ELT(nms, 1, mkChar("j"));
  SET_VECTOR_ELT(res, 2, sv);  SET_STRING_ELT(nms, 2, mkChar("v"));
  SET_VECTOR_ELT(res, 3, div); SET_STRING_ELT(nms, 3, mkChar("div"));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(6);
  return res;
}

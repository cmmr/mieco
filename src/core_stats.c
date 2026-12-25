// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// R's entry points to the core's versions of R's own statistics
// (core/stats.h, core/dist_finite.c, core/dist_noncentral.c): for
// R/core_stats.r, whose functions stand in for R's, and for the tests that
// compare them with R's (test-core_stats.r, test-core_noncentral.r).

#include "mieco.h"
#include "stats.h"
#include "seen_args.h"

static double *scratch (size_t n) {
  return (double *) R_alloc(n + 1, sizeof(double));
}

static SEXP named (int n, const char *const *names) {
  SEXP res = PROTECT(allocVector(VECSXP, n)), nm = PROTECT(allocVector(STRSXP, n));
  for (int i = 0; i < n; i++) SET_STRING_ELT(nm, i, mkChar(names[i]));
  setAttrib(res, R_NamesSymbol, nm);
  UNPROTECT(2);
  return res;
}

// order()'s keys: a list of double and character vectors.
static SEXP order_of (SEXP keys, const double *decreasing) {
  int       nk = LENGTH(keys), n = LENGTH(VECTOR_ELT(keys, 0));
  mi_key_t *k  = (mi_key_t *) R_alloc((size_t) nk, sizeof(mi_key_t));
  for (int j = 0; j < nk; j++) {
    SEXP v = VECTOR_ELT(keys, j);
    k[j].d = isReal(v) ? REAL(v) : NULL;
    k[j].s = NULL;
    k[j].decreasing = decreasing[j] != 0;
    if (!isReal(v)) {
      const char **s = (const char **) R_alloc((size_t) n + 1, sizeof(char *));
      for (int i = 0; i < n; i++) s[i] = STRING_ELT(v, i) == NA_STRING ? NULL : CHAR(STRING_ELT(v, i));
      k[j].s = s;
    }
  }
  SEXP res = PROTECT(allocVector(INTSXP, n));
  mi_order(k, nk, n, INTEGER(res), (int *) R_alloc((size_t) n + 1, sizeof(int)));
  for (int i = 0; i < n; i++) INTEGER(res)[i]++;
  UNPROTECT(1);
  return res;
}


//======================================================
// sexp_fn:   the function (R's name for it, but for those
//            of matrices: "cov_matrix", "cor_pairwise").
// sexp_x:    a double vector or matrix (order: a list;
//            tabulate: integers).
// sexp_y:    a second one, or NULL: weights, probs, breaks,
//            groups (integers from 0).
// sexp_opts: doubles: na.rm first where there is one, or
//            what the branch below says.
//======================================================
SEXP C_core_stats (SEXP sexp_fn, SEXP sexp_x, SEXP sexp_y, SEXP sexp_opts) {

  const char   *fn = CHAR(asChar(sexp_fn));
  const double *o  = REAL(sexp_opts);
#define IS(name) (strcmp(fn, name) == 0)

  if (IS("order")) return order_of(sexp_x, o);
  if (IS("tabulate")) {
    SEXP res = PROTECT(allocVector(INTSXP, (int) o[0]));
    mi_tabulate(INTEGER(sexp_x), (size_t) XLENGTH(sexp_x), LENGTH(res), INTEGER(res));
    UNPROTECT(1);
    return res;
  }

  const double *x = REAL(sexp_x), *y = isReal(sexp_y) ? REAL(sexp_y) : NULL;
  size_t len = (size_t) XLENGTH(sexp_x);
  int    n   = isMatrix(sexp_x) ? nrows(sexp_x) : (int) len, p = isMatrix(sexp_x) ? ncols(sexp_x) : 1;
  size_t N   = (size_t) n, P = (size_t) p;
  if (len > INT_MAX && !IS("sum") && !IS("mean")) error("Too many values.");

  // One number.
  if (IS("sum"))           return ScalarReal(mi_sum(x, len, o[0] != 0));
  if (IS("mean"))          return ScalarReal(mi_mean(x, len, o[0] != 0));
  if (IS("var"))           return ScalarReal(mi_var(x, len, o[0] != 0));
  if (IS("sd"))            return ScalarReal(mi_sd(x, len, o[0] != 0));
  if (IS("weighted.mean")) return ScalarReal(mi_weighted_mean(x, y, len, o[0] != 0));
  if (IS("cov"))           return ScalarReal(mi_cov(x, y, len));
  if (IS("cor"))           return ScalarReal(mi_cor(x, y, len));
  if (IS("median"))        return ScalarReal(mi_median(x, n, o[0] != 0, scratch(N)));
  if (IS("mad"))           return ScalarReal(mi_mad(x, n, scratch(N)));
  if (IS("bw.nrd0"))       return ScalarReal(mi_bw_nrd0(x, n, scratch(N)));
  if (IS("mean_trim"))     return ScalarReal(mi_mean_trim(x, n, o[0], scratch(N)));

  if (IS("scale")) {                                       // center, scale
    static const char *const NAMES[] = { "x", "center", "scale" };
    SEXP res = PROTECT(named(3, NAMES));
    SET_VECTOR_ELT(res, 0, allocMatrix(REALSXP, n, p));
    SET_VECTOR_ELT(res, 1, allocVector(REALSXP, o[0] != 0 ? p : 0));
    SET_VECTOR_ELT(res, 2, allocVector(REALSXP, o[1] != 0 ? p : 0));
    mi_scale(x, N, P, o[0] != 0, o[1] != 0, REAL(VECTOR_ELT(res, 0)), REAL(VECTOR_ELT(res, 1)), REAL(VECTOR_ELT(res, 2)));
    UNPROTECT(1);
    return res;
  }
  if (IS("t_tests")) {                                     // conf.level, var.equal
    // A test per row: n, mean, variance, of one side or (6 columns) of both.
    SEXP    res = PROTECT(allocMatrix(REALSXP, n, 5));
    double *r   = REAL(res);
    for (size_t i = 0; i < N; i++) {
#define X(j) x[i + N * (j)]
      mi_test_t t;
      if (p == 3) mi_t_test1(X(0), X(1), X(2), 0, MI_TWO_SIDED, o[0], &t);
      else        mi_t_test2(X(0), X(1), X(2), X(3), X(4), X(5), 0, o[1] != 0, MI_TWO_SIDED, o[0], &t);
#undef X
      const double out[5] = { t.statistic, t.df, t.p_value, t.conf[0], t.conf[1] };
      for (size_t j = 0; j < 5; j++) r[i + N * j] = out[j];
    }
    UNPROTECT(1);
    return res;
  }
  if (IS("findInterval")) {                                // left.open, rightmost.closed, all.inside
    SEXP res = PROTECT(allocVector(INTSXP, n));
    for (int i = 0; i < n; i++)
      INTEGER(res)[i] = mi_find_interval(x[i], y, LENGTH(sexp_y), o[0] != 0, o[1] != 0, o[2] != 0);
    UNPROTECT(1);
    return res;
  }

  // Vectors and matrices of doubles.
  SEXP res;
  if (IS("quantile")) {
    res = PROTECT(allocVector(REALSXP, LENGTH(sexp_y)));
    mi_quantile(x, n, y, LENGTH(sexp_y), REAL(res), scratch(N));
  }
  else if (IS("cumsum")) {
    res = PROTECT(allocVector(REALSXP, (R_xlen_t) len));
    mi_cumsum(x, len, REAL(res));
  }
  else if (IS("rank")) {                                   // MI_TIES_*
    res = PROTECT(allocVector(REALSXP, n));
    (void) mi_rank(x, n, (int) o[0], REAL(res), (int *) scratch(N));
  }
  else if (IS("colSums") || IS("colMeans")) {
    res = PROTECT(allocVector(REALSXP, p));
    mi_col_sums(x, N, P, IS("colMeans"), o[0] != 0, REAL(res));
  }
  else if (IS("rowSums") || IS("rowMeans")) {
    res = PROTECT(allocVector(REALSXP, n));
    mi_row_sums(x, N, P, IS("rowMeans"), o[0] != 0, REAL(res));
  }
  else if (IS("cov_matrix") || IS("cor_matrix") || IS("cor_pairwise")) {
    res = PROTECT(allocMatrix(REALSXP, p, p));
    if      (IS("cov_matrix")) mi_cov_matrix(x, N, P, REAL(res), scratch(2 * P));
    else if (IS("cor_matrix")) mi_cor_matrix(x, N, P, REAL(res), scratch(2 * P));
    else                       mi_cor_pairwise(x, N, P, REAL(res));
  }
  else if (IS("rowsum")) {                                 // The number of groups.
    res = PROTECT(allocMatrix(REALSXP, (int) o[0], p));
    mi_group_sums(x, N, P, INTEGER(sexp_y), (int) o[0], REAL(res));
  }
  else error("The core has no function \"%s\".", fn);  // # nocov
#undef IS

  UNPROTECT(1);
  return res;
}


//======================================================
// The tests. sexp_y: the second sample, or NULL; for
// "kruskal" the groups (integers from 0). sexp_opts:
//   t:       alternative, conf.level, mu, paired, var.equal
//   wilcox:  alternative, exact, correct, mu, paired
//   kruskal: the number of groups
//   pearson, spearman, kendall:
//            alternative, conf.level, exact
//   fisher:  alternative (sexp_x: the table's 4 counts)
// Returns the mi_test_t as a list, with its status.
//======================================================
SEXP C_core_test (SEXP sexp_fn, SEXP sexp_x, SEXP sexp_y, SEXP sexp_opts) {

  const char   *fn = CHAR(asChar(sexp_fn));
  const double *o  = REAL(sexp_opts), *x = REAL(sexp_x), *y = isReal(sexp_y) ? REAL(sexp_y) : NULL;
  int           n  = LENGTH(sexp_x), m = LENGTH(sexp_y), status = 0;
  mi_test_t     t;
  memset(&t, 0, sizeof t);

  if (strcmp(fn, "t") == 0)
    status = mi_t_test(x, n, y, m, o[3] != 0, o[2], o[4] != 0, (int) o[0], o[1], scratch((size_t) n), &t);
  else if (strcmp(fn, "wilcox") == 0)
    status = mi_wilcox_test(x, n, y, m, o[4] != 0, o[3], (int) o[1], o[2] != 0, (int) o[0],
                            scratch(mi_wilcox_test_wlen(n, m)), &t);
  else if (strcmp(fn, "kruskal") == 0)
    status = mi_kruskal_test(x, INTEGER(sexp_y), n, (int) o[0], scratch(mi_kruskal_test_wlen(n, (int) o[0])), &t);
  else if (strcmp(fn, "fisher") == 0)
    t.p_value = mi_fisher_p(x[0], x[1], x[2], x[3], (int) o[0]);
  else {
    int method = strcmp(fn, "pearson") == 0 ? MI_PEARSON : strcmp(fn, "spearman") == 0 ? MI_SPEARMAN : MI_KENDALL;
    status = mi_cor_test(x, y, n, method, (int) o[2], (int) o[0], o[1], scratch(mi_cor_test_wlen(n, method)), &t);
  }

  static const char *const NAMES[] = { "statistic", "df", "p_value", "estimate", "std_err", "conf", "exact", "status", "tied", "ties" };
  SEXP res = PROTECT(named(10, NAMES));
  SET_VECTOR_ELT(res, 0, ScalarReal(t.statistic));
  SET_VECTOR_ELT(res, 1, ScalarReal(t.df));
  SET_VECTOR_ELT(res, 2, ScalarReal(t.p_value));
  SET_VECTOR_ELT(res, 3, allocVector(REALSXP, 2));
  SET_VECTOR_ELT(res, 4, ScalarReal(t.std_err));
  SET_VECTOR_ELT(res, 5, allocVector(REALSXP, 2));
  SET_VECTOR_ELT(res, 6, ScalarLogical(t.exact));
  SET_VECTOR_ELT(res, 7, ScalarInteger(status));
  SET_VECTOR_ELT(res, 8, ScalarLogical(t.tied));
  SET_VECTOR_ELT(res, 9, ScalarReal(t.ties));
  for (int i = 0; i < 2; i++) {
    REAL(VECTOR_ELT(res, 3))[i] = t.estimate[i];
    REAL(VECTOR_ELT(res, 5))[i] = t.conf[i];
  }
  UNPROTECT(1);
  return res;
}


//======================================================
// dist_finite.c's and dist_noncentral.c's distributions,
// and the two others that C_core_math() has not. sexp_args: a list of vectors of
// one length, R's arguments in R's order.
//======================================================
SEXP C_core_dist (SEXP sexp_fn, SEXP sexp_args, SEXP sexp_lower, SEXP sexp_log) {

  const char *fn = CHAR(asChar(sexp_fn));
  int lower = asLogical(sexp_lower), lg = asLogical(sexp_log), na = LENGTH(sexp_args);
  int n = LENGTH(VECTOR_ELT(sexp_args, 0));
  const double *a[4] = { NULL, NULL, NULL, NULL };
  for (int k = 0; k < na; k++) a[k] = REAL(VECTOR_ELT(sexp_args, k));

  SEXP    res = PROTECT(allocVector(REALSXP, n));
  double *r   = REAL(res);
  seen_t  seen;
  memset(seen.at, 0, sizeof seen.at);
#define IS(name) (strcmp(fn, name) == 0)
  for (int i = 0; i < n; i++) {
    double v[4];
    for (int k = 0; k < na && k < 4; k++) v[k] = a[k][i];
    R_xlen_t before = seen_args(&seen, v, na, i);
    if (before >= 0) { r[i] = r[before]; continue; }
    const void *top = vmaxget();
    if      (IS("pbinom"))    r[i] = mi_pbinom(a[0][i], a[1][i], a[2][i], lower, lg);
    else if (IS("dhyper"))    r[i] = mi_dhyper(a[0][i], a[1][i], a[2][i], a[3][i], lg);
    else if (IS("phyper"))    r[i] = mi_phyper(a[0][i], a[1][i], a[2][i], a[3][i], lower, lg);
    else if (IS("pcauchy"))   r[i] = mi_pcauchy(a[0][i], a[1][i], a[2][i], lower, lg);
    else if (IS("pt_nc"))     r[i] = mi_pt_nc(a[0][i], a[1][i], a[2][i], lower, lg);
    else if (IS("pchisq_nc")) r[i] = mi_pchisq_nc(a[0][i], a[1][i], a[2][i], lower, lg);
    else if (IS("pf_nc"))     r[i] = mi_pf_nc(a[0][i], a[1][i], a[2][i], a[3][i], lower, lg);
    else if (IS("pbeta_nc"))  r[i] = mi_pbeta_nc(a[0][i], a[1][i], a[2][i], a[3][i], lower, lg);
    else if (IS("dchisq"))    r[i] = mi_dchisq(a[0][i], a[1][i], lg);
    else if (IS("pwilcox"))   r[i] = mi_pwilcox(a[0][i], a[1][i], a[2][i], lower, lg, scratch(mi_pwilcox_wlen(a[1][i], a[2][i])));
    else if (IS("pkendall"))  r[i] = mi_pkendall(a[0][i], (int) a[1][i], lower, scratch(mi_pkendall_wlen((int) a[1][i])));
    else if (IS("pspearman")) r[i] = mi_pspearman(a[0][i], (int) a[1][i], lower, scratch(mi_pspearman_wlen((int) a[1][i])));
    else error("The core has no distribution \"%s\".", fn);  // # nocov
    vmaxset(top);
  }
#undef IS
  UNPROTECT(1);
  return res;
}

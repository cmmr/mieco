// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The core's own versions of R's functions (core/dist.h, core/select.h):
// for R/core_stats.r, whose functions stand in for R's, and for the tests
// that compare them with R's (test-core_math.r).

#include "mieco.h"
#include "select.h"
#include "seen_args.h"
#include <string.h>
#include "two_sample.h"   // mi_sidak()

typedef double (*fn1_t)(double);
typedef double (*fn2_t)(double, double);
typedef double (*fn2f_t)(double, double, int, int);
typedef double (*fn3f_t)(double, double, double, int, int);
typedef double (*fn3d_t)(double, double, double, int);

static const struct { const char *name; fn1_t f; } FN1[] = {
  { "lgamma", mi_lgammafn }, { "digamma", mi_digamma }, { "trigamma", mi_trigamma } };

static const struct { const char *name; fn2_t f; } FN2[] = {
  { "choose", mi_choose }, { "lchoose", mi_lchoose }, { "pow", pow } };   // (pow(): the C library's, as the core calls it.)

static const struct { const char *name; fn2f_t f; } FN2F[] = {
  { "pt",     mi_pt     }, { "qt",     mi_qt     },
  { "pchisq", mi_pchisq }, { "qchisq", mi_qchisq } };

static const struct { const char *name; fn3f_t f; } FN3F[] = {
  { "pnorm",      mi_pnorm      }, { "qnorm",      mi_qnorm      },
  { "pgamma",     mi_pgamma     }, { "qgamma",     mi_qgamma     },
  { "pbeta",      mi_pbeta      }, { "qbeta",      mi_qbeta      },
  { "pf",         mi_pf         }, { "qf",         mi_qf         },
  { "pnbinom",    mi_pnbinom    }, { "qnbinom",    mi_qnbinom    },
  { "pnbinom_mu", mi_pnbinom_mu }, { "qnbinom_mu", mi_qnbinom_mu },
  { "plogis",     mi_plogis     } };

static const struct { const char *name; fn3d_t f; } FN3D[] = {
  { "dnorm", mi_dnorm }, { "df", mi_df } };

#define COUNT(t) ((int) (sizeof(t) / sizeof(t[0])))


//======================================================
// sexp_fn:   the function's name in R (pgamma's third
//            argument is the scale; "pnbinom_mu" and
//            "qnbinom_mu" take the mean).
// sexp_args: list of its one to three numeric arguments,
//            recycled to the longest.
// sexp_lower, sexp_log: lower.tail, and log.p (or log).
//======================================================
SEXP C_core_math (SEXP sexp_fn, SEXP sexp_args, SEXP sexp_lower, SEXP sexp_log) {

  const char *fn = CHAR(asChar(sexp_fn));
  int lower = asLogical(sexp_lower), lg = asLogical(sexp_log);
  int na    = length(sexp_args);

  const double *x[3];
  R_xlen_t len[3], n = 0;
  for (int k = 0; k < 3; k++) {
    SEXP a = VECTOR_ELT(sexp_args, k < na ? k : 0);
    x[k]   = REAL(a);
    len[k] = XLENGTH(a);
    if (len[k] > n) n = len[k];
  }

  SEXP    res = PROTECT(allocVector(REALSXP, n));
  double *r   = REAL(res), v[3];
  int     hit = 0;
  seen_t  seen;
  memset(seen.at, 0, sizeof seen.at);

// r[i] = f(v[0], ...), or where the arguments came before, that.
#define EACH(value)                                                            \
  hit = 1;                                                                     \
  for (R_xlen_t i = 0; i < n; i++) {                                           \
    for (int k = 0; k < na; k++) v[k] = x[k][len[k] == n ? i : i % len[k]];    \
    R_xlen_t before = seen_args(&seen, v, na, i);                              \
    r[i] = before < 0 ? (value) : r[before];                                   \
  }

  for (int j = 0; j < COUNT(FN1); j++)
    if (na == 1 && strcmp(fn, FN1[j].name) == 0)  { EACH(FN1[j].f(v[0])) }
  for (int j = 0; j < COUNT(FN2); j++)
    if (na == 2 && strcmp(fn, FN2[j].name) == 0)  { EACH(FN2[j].f(v[0], v[1])) }
  for (int j = 0; j < COUNT(FN2F); j++)
    if (na == 2 && strcmp(fn, FN2F[j].name) == 0) { EACH(FN2F[j].f(v[0], v[1], lower, lg)) }
  for (int j = 0; j < COUNT(FN3F); j++)
    if (na == 3 && strcmp(fn, FN3F[j].name) == 0) { EACH(FN3F[j].f(v[0], v[1], v[2], lower, lg)) }
  for (int j = 0; j < COUNT(FN3D); j++)
    if (na == 3 && strcmp(fn, FN3D[j].name) == 0) { EACH(FN3D[j].f(v[0], v[1], v[2], lg)) }
  if (na == 2 && strcmp(fn, "psignrank") == 0) {
    size_t w = 1;
    for (R_xlen_t i = 0; i < len[1]; i++) {
      size_t l = mi_psignrank_wlen(x[1][i]);
      if (l > w) w = l;
    }
    double *work = (double *) R_alloc(w, sizeof(double));
    EACH(mi_psignrank(v[0], v[1], lower, lg, work))
  }
#undef EACH
  if (!hit) error("The core has no function \"%s\" of %d arguments.", fn, na);

  UNPROTECT(1);
  return res;
}


// sexp_p:      p-values (double).
// sexp_method: one of p.adjust.methods.
// sexp_n:      the number of comparisons, or 0 for p.adjust()'s default.
SEXP C_core_p_adjust (SEXP sexp_p, SEXP sexp_method, SEXP sexp_n) {
  int    len    = LENGTH(sexp_p);
  // Sidak's, 1 - (1 - p)^n: the core's, since R's `^` is not the same from
  // one version of R to the next in its last bit.
  if (strcmp(CHAR(asChar(sexp_method)), "sidak") == 0) {
    SEXP out = PROTECT(allocVector(REALSXP, len));
    mi_sidak(REAL(sexp_p), len, REAL(out));
    UNPROTECT(1);
    return out;
  }
  int    method = mi_p_adjust_method(CHAR(asChar(sexp_method)));
  if (method < 0) error("Unknown method.");
  SEXP   res    = PROTECT(allocVector(REALSXP, len));
  double *work  = (double *) R_alloc(mi_p_adjust_wlen(len), sizeof(double));
  mi_p_adjust(REAL(sexp_p), len, method, asReal(sexp_n), REAL(res), work);
  UNPROTECT(1);
  return res;
}


SEXP C_core_sort (SEXP sexp_x) {
  SEXP res = PROTECT(duplicate(sexp_x));
  sort_values(REAL(res), LENGTH(res));
  UNPROTECT(1);
  return res;
}


//======================================================
// signif(x, digits) as the core rounds (mi_fprec()), for
// auto_pseudocount(): R's functions and the core's then
// choose the same pseudocount, whatever the size of x.
//======================================================
SEXP C_core_fprec (SEXP sexp_x, SEXP sexp_digits) {
  return ScalarReal(mi_fprec(asReal(sexp_x), asReal(sexp_digits)));
}

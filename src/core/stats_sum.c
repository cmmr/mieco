// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Sums, means, variances and Pearson's correlations with R's results, bit
// for bit, as R gives them on x86: sum(), mean(), var(), sd(), cov(), cor(),
// weighted.mean(), scale(), cumsum(), colSums(), rowSums(), colMeans() and
// rowMeans().
//
// Written from the definitions and from R's help pages (that R adds in long
// doubles "if available", ?sum; that mean() makes a second pass, ?mean;
// scale()'s root of the sum of squares over n - 1; weights of 0 left out,
// ?weighted.mean); no code was ported. Where each result is rounded, which
// the help doesn't say, was found by trying the possible orders against the
// results of R 3.6.3, 4.3.3 and 4.5.2 on random data: of about ten per
// function, one gives the same bits every time. R's source was not read.
//
// The arithmetic is 64 bits' on every platform (ext80.h says why). The
// processor's own is used where it has it, asked anew by each call: the
// x87 can be set to fewer bits (Windows starts a program at 53, and
// valgrind has no more), and then, and on every other processor, the
// integers' take over, at five to ten times the time.

#include "stats.h"
#include "ext80.h"

static inline double within_one (double r) {
  return r > 1 ? 1 : (r < -1 ? -1 : r);
}

typedef struct {
  double (*total)(const double *x, size_t n, size_t by, int mean, int skip);
  double (*mean)(const double *x, size_t n, size_t k, int skip);
  double (*var)(const double *x, size_t n, size_t k, int skip);
  double (*cov)(const double *x, double mx, const double *y, double my, size_t n);
  double (*cor)(const double *x, const double *y, size_t n);
  double (*pair_cor)(const double *x, const double *y, size_t n);
  double (*weighted)(const double *x, const double *w, size_t n, int skip);
  double (*spread)(const double *x, size_t n);
  void   (*running)(const double *x, size_t n, double *out);
} sums_t;

#define ACC(f)     soft_ ## f
#define ACC_T      x80_t
#define OF(x)      x80_of(x)
#define TO(a)      x80_double(a)
#define ADD(a, b)  x80_add(a, b)
#define SUB(a, b)  x80_sub(a, b)
#define MUL(a, b)  x80_mul(a, b)
#define DIV(a, b)  x80_div(a, b)
#define ROOT(a)    x80_sqrt(a)
#define IS_ZERO(a) ((a).m == 0)
#include "stats_acc.h"

#if LDBL_MANT_DIG == 64
#undef ACC
#undef ACC_T
#undef OF
#undef TO
#undef ADD
#undef SUB
#undef MUL
#undef DIV
#undef ROOT
#undef IS_ZERO
#define ACC(f)     x87_ ## f
#define ACC_T      long double
#define OF(x)      ((long double) (x))
#define TO(a)      ((double) (a))
#define ADD(a, b)  ((a) + (b))
#define SUB(a, b)  ((a) - (b))
#define MUL(a, b)  ((a) * (b))
#define DIV(a, b)  ((a) / (b))
#define ROOT(a)    sqrtl(a)
#define IS_ZERO(a) ((a) == 0)
#include "stats_acc.h"

int mi_sums_native (void) {
  volatile long double one = 1, bit = LDBL_EPSILON, two = one + bit;
  return two != one;
}
static const sums_t *sums (void) { return mi_sums_native() ? &x87_sums : &soft_sums; }
#else
int mi_sums_native (void) { return 0; }
static const sums_t *sums (void) { return &soft_sums; }
#endif


// How many of x's values are numbers.
static size_t count_values (const double *x, size_t n) {
  size_t k = 0;
  for (size_t i = 0; i < n; i++) k += (size_t) !mi_isnan(x[i]);
  return k;
}

// A result r of x's values: a NaN is x's first missing value's, if it has
// one. (Which one an addition of two would keep differs by processor.)
static double or_missing (double r, const double *x, size_t n, size_t by) {
  if (!mi_isnan(r)) return r;
  for (size_t i = 0; i < n; i++) if (mi_isnan(x[i * by])) return x[i * by];
  return mi_is_na(r) ? r : NAN;
}


// The same for var(), cov() and cor(), which give NA whatever is missing.
static double or_na (double r, const double *x, const double *y, size_t n) {
  if (!mi_isnan(r)) return r;
  for (size_t i = 0; i < n; i++) if (mi_isnan(x[i]) || mi_isnan(y[i])) return MI_NA_REAL;
  return r;
}


double mi_sum (const double *x, size_t n, int na_rm) {
  return or_missing(sums()->total(x, n, 1, 0, na_rm), x, na_rm ? 0 : n, 1);
}

double mi_mean (const double *x, size_t n, int na_rm) {
  size_t k = na_rm ? count_values(x, n) : n;
  if (k == 0) return NAN;
  return or_missing(sums()->mean(x, n, k, na_rm), x, na_rm ? 0 : n, 1);
}

double mi_var (const double *x, size_t n, int na_rm) {
  size_t k = na_rm ? count_values(x, n) : n;
  if (k < 2) return MI_NA_REAL;
  return or_na(sums()->var(x, n, k, na_rm), x, x, na_rm ? 0 : n);
}

double mi_sd (const double *x, size_t n, int na_rm) {
  double v = mi_var(x, n, na_rm);
  return mi_isnan(v) ? v : sqrt(v);
}

double mi_weighted_mean (const double *x, const double *w, size_t n, int na_rm) {
  double r = or_missing(sums()->weighted(x, w, n, na_rm), w, n, 1);
  return na_rm ? r : or_missing(r, x, n, 1);
}

double mi_cov (const double *x, const double *y, size_t n) {
  if (n < 2) return MI_NA_REAL;
  const sums_t *s = sums();
  return or_na(s->cov(x, s->mean(x, n, n, 0), y, s->mean(y, n, n, 0), n), x, y, n);
}

double mi_cor (const double *x, const double *y, size_t n) {
  if (n < 2) return MI_NA_REAL;
  return or_na(sums()->cor(x, y, n), x, y, n);
}

void mi_cumsum (const double *x, size_t n, double *out) {
  // (From a missing value on, that value.)
  size_t k = 0;
  while (k < n && !mi_isnan(x[k])) k++;
  double na = k < n ? x[k] : 0;
  sums()->running(x, k, out);
  for (; k < n; k++) out[k] = na;
}

void mi_col_sums (const double *x, size_t n, size_t p, int mean, int na_rm, double *out) {
  const sums_t *s = sums();
  for (size_t j = 0; j < p; j++)
    out[j] = or_missing(s->total(x + j * n, n, 1, mean, na_rm), x + j * n, na_rm ? 0 : n, 1);
}

void mi_row_sums (const double *x, size_t n, size_t p, int mean, int na_rm, double *out) {
  const sums_t *s = sums();
  for (size_t i = 0; i < n; i++)
    out[i] = or_missing(s->total(x + i, p, n, mean, na_rm), x + i, na_rm ? 0 : p, n);
}


void mi_cov_matrix (const double *x, size_t n, size_t p, double *out, double *work) {
  const sums_t *s = sums();
  for (size_t j = 0; j < p && n >= 2; j++) work[j] = s->mean(x + j * n, n, n, 0);
  for (size_t j = 0; j < p; j++)
    for (size_t i = 0; i <= j; i++) {
      const double *a = x + i * n, *b = x + j * n;
      out[i + j * p] = out[j + i * p] =
        n < 2 ? MI_NA_REAL : or_na(s->cov(a, work[i], b, work[j], n), a, b, n);
    }
}

static double column_cor (double cov, double sx, double sy) {
  return sx == 0 || sy == 0 ? MI_NA_REAL : within_one(cov / (sx * sy));
}

// (A column's correlation with itself is 1, whatever it holds, as in R.)
void mi_cor_matrix (const double *x, size_t n, size_t p, double *out, double *work) {
  const sums_t *s = sums();
  double *sd = work + p;
  for (size_t j = 0; j < p && n >= 2; j++) {
    work[j] = s->mean(x + j * n, n, n, 0);
    sd[j]   = sqrt(s->cov(x + j * n, work[j], x + j * n, work[j], n));
  }
  for (size_t j = 0; j < p; j++) {
    for (size_t i = 0; i < j; i++) {
      const double *a = x + i * n, *b = x + j * n;
      out[i + j * p] = out[j + i * p] =
        n < 2 ? MI_NA_REAL : or_na(column_cor(s->cov(a, work[i], b, work[j], n), sd[i], sd[j]), a, b, n);
    }
    out[j + j * p] = n < 2 ? MI_NA_REAL : 1;
  }
}

void mi_cor_pairwise (const double *x, size_t n, size_t p, double *out) {
  const sums_t *s = sums();
  for (size_t j = 0; j < p; j++)
    for (size_t i = 0; i <= j; i++)
      out[i + j * p] = out[j + i * p] = s->pair_cor(x + i * n, x + j * n, n);
}


void mi_scale (const double *x, size_t n, size_t p, int center, int scale,
               double *out, double *centers, double *scales) {
  const sums_t *s = sums();
  for (size_t j = 0; j < p; j++) {
    const double *a = x + j * n;
    double       *b = out + j * n;
    if (center) centers[j] = s->total(a, n, 1, 1, 1);
    for (size_t i = 0; i < n; i++) b[i] = center ? a[i] - centers[j] : a[i];
    if (!scale) continue;
    scales[j] = s->spread(b, n);
    for (size_t i = 0; i < n; i++) b[i] /= scales[j];
  }
}


double mi_sums_try (int soft, int what, const double *x, const double *y, size_t n) {
  const sums_t *s = soft ? &soft_sums : sums();
  switch (what) {
    case MI_TRY_SUM:  return s->total(x, n, 1, 0, 0);
    case MI_TRY_MEAN: return s->mean(x, n, n, 0);
    case MI_TRY_VAR:  return s->var(x, n, n, 0);
    case MI_TRY_COV:  return s->cov(x, s->mean(x, n, n, 0), y, s->mean(y, n, n, 0), n);
    case MI_TRY_COR:  return s->cor(x, y, n);
    case MI_TRY_PAIR: return s->pair_cor(x, y, n);
    case MI_TRY_WMEAN: return s->weighted(x, y, n, 0);
    case MI_TRY_SPREAD: return s->spread(x, n);
    case MI_TRY_SKIP:  return s->total(x, n, 1, 1, 1);
    default: {
      double r = 0;
      if (n > 0) s->running(x, 1, &r);
      return r;
    }
  }
}

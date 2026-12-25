// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The loops of stats_sum.c, which includes this file twice: with ACC_T a
// long double and with it an x80_t (ext80.h). ACC(f) names each function;
// ADD, SUB, MUL, DIV, ROOT and IS_ZERO are ACC_T's arithmetic, OF() makes one
// from a double, and TO() rounds one to a double.
//
// What is rounded where is what gave R's bits (see stats_sum.c).

// The sum of x's n values, `by` apart. `skip`: without the missing ones.
static ACC_T ACC(add_up) (const double *x, size_t n, size_t by, int skip) {
  ACC_T s = OF(0);
  if (!skip) for (size_t i = 0; i < n; i++) s = ADD(s, OF(x[i * by]));
  else       for (size_t i = 0; i < n; i++) if (!mi_isnan(x[i * by])) s = ADD(s, OF(x[i * by]));
  return s;
}

// x's mean, of the k values that `skip` leaves: the sum over k, and then
// refined by the mean of what is left of each value.
static ACC_T ACC(mean) (const double *x, size_t n, size_t k, int skip) {
  ACC_T N = OF((double) k), t = OF(0);
  ACC_T s = DIV(ACC(add_up)(x, n, 1, skip), N);
  if (!mi_isfinite(TO(s))) return s;
  for (size_t i = 0; i < n; i++) {
    if (skip && mi_isnan(x[i])) continue;
    t = ADD(t, SUB(OF(x[i]), s));
  }
  return ADD(s, DIV(t, N));
}

// The sum of (x - mx) (y - my).
static ACC_T ACC(cross) (const double *x, double mx, const double *y, double my, size_t n, int skip) {
  ACC_T s = OF(0), a = OF(mx), b = OF(my);
  for (size_t i = 0; i < n; i++) {
    if (skip && mi_isnan(x[i])) continue;
    s = ADD(s, MUL(SUB(OF(x[i]), a), SUB(OF(y[i]), b)));
  }
  return s;
}

static double ACC(var) (const double *x, size_t n, size_t k, int skip) {
  double m = TO(ACC(mean)(x, n, k, skip));
  return TO(DIV(ACC(cross)(x, m, x, m, n, skip), OF((double) k - 1)));
}

static double ACC(sd) (const double *x, double mx, size_t n) {
  return TO(ROOT(DIV(ACC(cross)(x, mx, x, mx, n, 0), OF((double) n - 1))));
}

// cor(x, y). (The standard deviations are rounded after their roots are
// taken; cor(x) of a matrix's columns rounds before: mi_cor_matrix().)
static double ACC(cor) (const double *x, const double *y, size_t n) {
  double mx = TO(ACC(mean)(x, n, n, 0)), my = TO(ACC(mean)(y, n, n, 0));
  double c  = TO(DIV(ACC(cross)(x, mx, y, my, n, 0), OF((double) n - 1)));
  double sx = ACC(sd)(x, mx, n), sy = ACC(sd)(y, my, n);
  if (sx == 0 || sy == 0) return MI_NA_REAL;
  return within_one(c / (sx * sy));
}

static double ACC(pair_cor) (const double *x, const double *y, size_t n) {
  ACC_T  mx = OF(0), my = OF(0), sxx = OF(0), syy = OF(0), sxy = OF(0);
  size_t k = 0;
  for (size_t i = 0; i < n; i++) {
    if (mi_isnan(x[i]) || mi_isnan(y[i])) continue;
    mx = ADD(mx, OF(x[i]));
    my = ADD(my, OF(y[i]));
    k++;
  }
  if (k < 2) return MI_NA_REAL;
  ACC_T N = OF((double) k), N1 = OF((double) k - 1);
  mx = DIV(mx, N);
  my = DIV(my, N);
  for (size_t i = 0; i < n; i++) {
    if (mi_isnan(x[i]) || mi_isnan(y[i])) continue;
    ACC_T a = SUB(OF(x[i]), mx), b = SUB(OF(y[i]), my);
    sxx = ADD(sxx, MUL(a, a));
    syy = ADD(syy, MUL(b, b));
    sxy = ADD(sxy, MUL(a, b));
  }
  if (IS_ZERO(sxx) || IS_ZERO(syy)) return MI_NA_REAL;
  ACC_T s = MUL(ROOT(DIV(sxx, N1)), ROOT(DIV(syy, N1)));
  return within_one(TO(DIV(DIV(sxy, N1), s)));
}

// The sums of x * w, leaving out weights of 0, and (skip) missing x.
static double ACC(weighted) (const double *x, const double *w, size_t n, int skip) {
  ACC_T s = OF(0), t = OF(0);
  for (size_t i = 0; i < n; i++) {
    if (skip && mi_isnan(x[i])) continue;
    t = ADD(t, OF(w[i]));
    if (w[i] != 0) s = ADD(s, OF(x[i] * w[i]));
  }
  return TO(s) / TO(t);
}

// The root of the sum of squares over k - 1 (at least 1).
static double ACC(spread) (const double *x, size_t n) {
  ACC_T  s = OF(0);
  size_t k = 0;
  for (size_t i = 0; i < n; i++) {
    if (mi_isnan(x[i])) continue;
    s = ADD(s, OF(x[i] * x[i]));
    k++;
  }
  return sqrt(TO(s) / (k > 2 ? (double) (k - 1) : 1));
}

static void ACC(running) (const double *x, size_t n, double *out) {
  ACC_T s = OF(0);
  for (size_t i = 0; i < n; i++) {
    s = ADD(s, OF(x[i]));
    out[i] = TO(s);
  }
}

static double ACC(total) (const double *x, size_t n, size_t by, int mean, int skip) {
  ACC_T s = ACC(add_up)(x, n, by, skip);
  if (!mean) return TO(s);
  size_t k = n;
  if (skip) for (size_t i = 0; i < n; i++) k -= (size_t) mi_isnan(x[i * by]);
  return TO(DIV(s, OF((double) k)));
}

static double ACC(mean_d) (const double *x, size_t n, size_t k, int skip) {
  return TO(ACC(mean)(x, n, k, skip));
}

static double ACC(cov) (const double *x, double mx, const double *y, double my, size_t n) {
  return TO(DIV(ACC(cross)(x, mx, y, my, n, 0), OF((double) n - 1)));
}

static const sums_t ACC(sums) = {
  ACC(total), ACC(mean_d), ACC(var), ACC(cov), ACC(cor), ACC(pair_cor),
  ACC(weighted), ACC(spread), ACC(running) };

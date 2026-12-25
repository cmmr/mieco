// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the distribution functions (dist.h) are made of, for their own
// files only: sums of two doubles, logarithms to that precision, and the
// tails of the gamma and beta distributions.
//
// Why two doubles: a p-value of 1e-300 is exp(-690), and a double holds
// 690 to 1e-13 only. So the exponent of every density is kept as a sum of
// two doubles (dd_t, about 32 digits), and is right to better than 1e-17
// when it is turned into a number. The arithmetic is Dekker's (1971, "A
// floating-point technique for extending the available precision",
// Numerische Mathematik 18:224-242) and Knuth's (The Art of Computer
// Programming, volume 2, section 4.2.2). It needs doubles rounded once per
// operation: no contraction into fused multiply-adds (mieco_core.h).

#ifndef MIECO_DIST_DD_H
#define MIECO_DIST_DD_H

#include "mieco_core.h"

#define MI_LN_SQRT_2PI 0.918938533204672741780329736406
#define MI_1_SQRT_2PI  0.398942280401432677939946059934

// dist_tables.c, written by data-raw/dist_tables.py.
extern const double MI_LOG_TAB[128][3];
extern const double MI_GL_NODE[32][2];
extern const double MI_MILLS[26];
extern const double MI_LGAM1[14];
extern const double MI_LGAM2[14];
extern const double MI_PSI_ROOT[2];
extern const double MI_PSI_TAYLOR[32];


//======================================================
// Sums of two doubles: h + l, with |l| at most half a
// unit in the last place of h.
//======================================================
typedef struct { double h, l; } dd_t;

static inline dd_t dd_set (double h, double l) {
  dd_t r = { h, l };
  return r;
}

// a + b exactly, for |a| >= |b|; and for any.
static inline dd_t dd_quick (double a, double b) {
  double s = a + b;
  return dd_set(s, b - (s - a));
}
static inline dd_t dd_sum2 (double a, double b) {
  double s = a + b, t = s - a;
  return dd_set(s, (a - (s - t)) + (b - t));
}

// a * b exactly (Veltkamp's split), but for products or factors near the
// ends of the range of doubles, which keep only the rounded product.
static inline dd_t dd_prod2 (double a, double b) {
  double p = a * b, m = fabs(p);
  if (!(m < 1e290 && m > 1e-270 && fabs(a) < 1e290 && fabs(b) < 1e290)) return dd_set(p, 0);
  double t = 134217729 * a, ah = t - (t - a), al = a - ah;
  t = 134217729 * b;
  double bh = t - (t - b), bl = b - bh;
  return dd_set(p, ((ah * bh - p) + ah * bl + al * bh) + al * bl);
}

// The same for factors and a product far from those ends.
static inline dd_t dd_prod2_near1 (double a, double b) {
  double p = a * b;
  double t = 134217729 * a, ah = t - (t - a), al = a - ah;
  t = 134217729 * b;
  double bh = t - (t - b), bl = b - bh;
  return dd_set(p, ((ah * bh - p) + ah * bl + al * bh) + al * bl);
}

static inline dd_t dd_neg (dd_t a) {
  return dd_set(-a.h, -a.l);
}
static inline dd_t dd_add (dd_t a, dd_t b) {
  dd_t s = dd_sum2(a.h, b.h), t = dd_sum2(a.l, b.l);
  s = dd_quick(s.h, s.l + t.h);
  return dd_quick(s.h, s.l + t.l);
}
static inline dd_t dd_add_d (dd_t a, double b) {
  dd_t s = dd_sum2(a.h, b);
  return dd_quick(s.h, s.l + a.l);
}
static inline dd_t dd_sub (dd_t a, dd_t b) {
  return dd_add(a, dd_neg(b));
}
static inline dd_t dd_mul (dd_t a, dd_t b) {
  dd_t p = dd_prod2(a.h, b.h);
  return dd_quick(p.h, p.l + (a.h * b.l + a.l * b.h));
}
static inline dd_t dd_mul_d (dd_t a, double b) {
  dd_t p = dd_prod2(a.h, b);
  return dd_quick(p.h, p.l + a.l * b);
}
static inline dd_t dd_div (dd_t a, dd_t b) {
  double q = a.h / b.h;
  if (!(fabs(q) > 0 && mi_isfinite(q))) return dd_set(q, 0);
  dd_t r = dd_sub(a, dd_mul_d(b, q));
  return dd_quick(q, r.h / b.h);
}


//======================================================
// dist_dd.c
//======================================================
double mi_log1pmx(double u);             // log(1 + u) - u, u > -1
double mi_expm1mx(double u);             // exp(u) - 1 - u
double mi_stirling_error(double z);      // z >= 16
double mi_stirling_diff(double b, double a);  // that of b + a, less that of b

dd_t   dd_log(dd_t x);                   // x > 0
dd_t   dd_log1p(dd_t z);                 // log(1 + z), z > -1
dd_t   dd_log_dev(dd_t num, dd_t den);   // log(r) - (r - 1), r = num / den
dd_t   dd_lgamma(dd_t x);                // x > 0
dd_t   dd_lgamma_diff(double b, double a);  // lgamma(b + a) - lgamma(b), a, b > 0
dd_t   dd_lbeta_inv(double a, double b);  // log(1 / B(a, b)), dist_beta.c
double mi_lgamma1p(double a);            // lgamma(1 + a), 0 <= a <= 1

double mi_mills(double x);               // Q(x) / exp(-x^2 / 2), x >= 0, dist_normal.c

double mi_exp_dd(dd_t e, double f);      // f * exp(e), f > 0
double mi_log_dd(dd_t e, double f);      // e + log(f)


//======================================================
// One distribution function, both tails (dist_gamma.c,
// dist_beta.c). The tail that was computed is `tail`,
// f * exp(e); `other` is the rest, computed by itself
// where 1 - tail would lose digits. `slope` is the
// derivative of log(tail) in the log of x (gamma) or in
// the log odds of x (beta), without its sign.
//======================================================
typedef struct {
  int    upper;       // 1: the computed tail is the upper one.
  dd_t   e;
  double f;
  double tail, other;
  double slope;
} mi_tails_t;

void   mi_gamma_tails(double a, dd_t x, mi_tails_t *t);                 // a, x > 0, finite
void   mi_beta_tails(double a, double b, dd_t x, dd_t y, mi_tails_t *t);  // x + y = 1, both > 0
double mi_tail_value(const mi_tails_t *t, int lower_tail, int log_p);
dd_t   mi_f_odds(double x, double df1, double df2);                      // x df1 / df2
dd_t   mi_gamma_front(double a, dd_t x);                                // log(x^a e^-x / Gamma(a))
dd_t   mi_beta_front(double a, double b, dd_t x, dd_t y);               // log(x^a y^b / B(a, b))

// A shape, size or degrees of freedom above this is as good as infinite:
// the distribution is narrower than the spacing of doubles, or its limit.
#define MI_HUGE_SHAPE 1e35

// A probability's ends: 0 and 1, or their logarithms.
#define MI_P0(log_p)             ((log_p) ? -INFINITY : 0.0)
#define MI_P1(log_p)             ((log_p) ? 0.0 : 1.0)
#define MI_PLEFT(lower, log_p)   ((lower) ? MI_P0(log_p) : MI_P1(log_p))
#define MI_PRIGHT(lower, log_p)  ((lower) ? MI_P1(log_p) : MI_P0(log_p))


//======================================================
// The probability a quantile is asked for, by its
// smaller tail: `lp` is that tail's logarithm, `p` the
// tail itself (0 if it underflows), `upper` which it
// is, and `mid` 1 - 2p, exact near p = 1/2.
//======================================================
typedef struct {
  int    upper;
  dd_t   lp;
  double p;
  double mid;
  double rel;       // A unit in the last place of the probability as it was given,
                    //   relative to p.
} mi_prob_t;

#ifndef MI_COUNT_ITER
#define MI_COUNT_ITER
#endif

// 0 if p is not a probability; else 1, and *at is -1 or 1 where the
// quantile is the left or the right end of the support, or 0.
int mi_prob(double p, int lower_tail, int log_p, mi_prob_t *pr, int *at);

double mi_gamma_quantile(const mi_prob_t *pr, double a);             // shape a, scale 1
double mi_beta_odds(const mi_prob_t *pr, double a, double b,         // (x / (1 - x))^power,
                    double power);                                   //   1, -1, 1/2 or -1/2

// log(F / p), F the tail of `t` that `pr` asks about, and p what it asks.
double mi_tail_log_ratio(const mi_tails_t *t, const mi_prob_t *pr);

#endif

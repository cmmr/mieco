// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The zero and the minimum of a function of one variable, as R's uniroot()
// and optimize() find them.
//
// Written anew from the methods of Brent (1973), Algorithms for
// Minimization without Derivatives, chapters 4 (zero) and 5 (localmin), as
// Forsythe, Malcolm and Moler (1977), Computer Methods for Mathematical
// Computations, describe them. R's help names its sources: netlib's
// c/brent.shar for uniroot() and fmm/fmin.f for optimize(). Those files say
// nothing of their terms, so no code of theirs is here; they were read, to
// know the variant (the steps' tolerances, and that the interpolated step
// is compared with the last step taken). R's own files were not read; its
// results gave the counting of the steps.

#include "linalg.h"


// b is the best estimate, a the one before, and c the last on the other
// side of the zero. Each step goes to the zero of the parabola in f through
// the three (or of the line through a and b, where c is a), unless that is
// too near c, or not at most half the step before; then it halves [b, c].
void la_uniroot(la_fn1_t f, void *ctx, double lower, double upper,
                double f_lower, double f_upper, double tol, int maxiter, la_root_t *out) {

  double a = lower, fa = f_lower, b = upper, fb = f_upper, c = a, fc = fa;

  out->iter       = 0;
  out->estim_prec = 0;
  if (fa == 0) { out->root = a; return; }
  if (fb == 0) { out->root = b; return; }

  for (int evals = 0; evals <= maxiter; evals++) {

    double before = b - a;

    if (fabs(fc) < fabs(fb)) {
      a = b;  fa = fb;
      b = c;  fb = fc;
      c = a;  fc = fa;
    }

    double width = c - b, half = width / 2;
    double least = 2 * DBL_EPSILON * fabs(b) + tol / 2;
    if (fabs(half) <= least || fb == 0) {
      out->root       = b;
      out->iter       = evals;
      out->estim_prec = fabs(width);
      return;
    }

    double step = half;
    if (fabs(before) >= least && fabs(fa) > fabs(fb)) {
      double s = fb / fa, num, den;
      if (a == c) {
        num = width * s;
        den = 1 - s;
      }
      else {
        double q = fa / fc, r = fb / fc;
        num = s * (width * q * (q - r) - (b - a) * (r - 1));
        den = (q - 1) * (r - 1) * (s - 1);
      }
      if (num > 0) den = -den; else num = -num;
      if (num < 0.75 * width * den - fabs(least * den) / 2 && num < fabs(before * den / 2))
        step = num / den;
    }
    if (fabs(step) < least) step = step > 0 ? least : -least;

    a = b;  fa = fb;
    b += step;
    fb = f(b, ctx);
    if ((fb > 0 && fc > 0) || (fb < 0 && fc < 0)) { c = a; fc = fa; }
  }

  out->root       = b;
  out->iter       = -1;
  out->estim_prec = fabs(c - b);
}


// x is the best point so far, w the next best and v the one before that,
// in [a, b]. Each step goes to the minimum of the parabola through the
// three, if it falls inside and is less than half the step before last;
// else to the golden section of the longer side.
double la_optimize(la_fn1_t f, void *ctx, double lower, double upper, double tol) {

  const double golden = (3 - sqrt(5)) * 0.5;
  const double eps    = sqrt(DBL_EPSILON);

  double a = lower, b = upper;
  double x = a + golden * (b - a), w = x, v = x;
  double fx = f(x, ctx), fw = fx, fv = fx;
  double step = 0, prior = 0;          // The last step, and the one before.

  for (;;) {

    double mid   = (a + b) * 0.5;
    double least = eps * fabs(x) + tol / 3, twice = least * 2;
    if (fabs(x - mid) <= twice - (b - a) * 0.5) return x;

    int parabola = 0;
    if (fabs(prior) > least) {
      double r = (x - w) * (fx - fv);
      double q = (x - v) * (fx - fw);
      double p = (x - v) * q - (x - w) * r;
      q = (q - r) * 2;
      if (q > 0) p = -p; else q = -q;
      double e = prior;
      prior = step;
      if (fabs(p) < fabs(q * 0.5 * e) && p > q * (a - x) && p < q * (b - x)) {
        parabola = 1;
        step = p / q;
        double u = x + step;
        if (u - a < twice || b - u < twice) step = x > mid ? -least : least;
      }
    }
    if (!parabola) {
      prior = x < mid ? b - x : a - x;
      step  = golden * prior;
    }

    double u  = fabs(step) >= least ? x + step : (step > 0 ? x + least : x - least);
    double fu = f(u, ctx);

    if (fu <= fx) {
      if (u < x) b = x; else a = x;
      v = w;  fv = fw;
      w = x;  fw = fx;
      x = u;  fx = fu;
    }
    else {
      if (u < x) a = u; else b = u;
      if (fu <= fw || w == x)                { v = w;  fv = fw;  w = u;  fw = fu; }
      else if (fu <= fv || v == x || v == w) { v = u;  fv = fu; }
    }
  }
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The way a diagram is fitted here (the two stages, the first one's target
// distances and its loss with the relaxed terms for disjoint and nested
// pairs, the second one's loss, the start from a Venn diagram and the
// restarts) follows eunoia 1.12.1 (https://github.com/jolars/eunoia:
// src/fitter.rs, src/fitter/initial_layout.rs, src/fitter/final_layout.rs
// and src/loss.rs), which is under MIT OR Apache-2.0; taken here under
// the MIT license:
//
//   MIT License
//
//   Copyright (c) 2025 Johan Larsson
//
//   Permission is hereby granted, free of charge, to any person obtaining a
//   copy of this software and associated documentation files (the
//   "Software"), to deal in the Software without restriction, including
//   without limitation the rights to use, copy, modify, merge, publish,
//   distribute, sublicense, and/or sell copies of the Software, and to
//   permit persons to whom the Software is furnished to do so, subject to
//   the following conditions:
//
//   The above copyright notice and this permission notice shall be included
//   in all copies or substantial portions of the Software.
//
//   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
//   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
//   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
//   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
//   CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
//   TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
//   SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
//
// eunoia's src/math/polynomial.rs says that it is based on RConics, which is
// GPL-3. Neither that file nor those built on it (src/geometry/projective/)
// were read. The geometry below, how the areas, their derivatives and the
// crossings of two ellipses are computed, is mieco's own.


/*
 * Area-proportional Euler diagrams of up to 5 sets, with circles or
 * ellipses, for plot_venn(layout = 'proportional') (R/plot_euler.r).
 *
 * A region is the points inside one combination of the sets and outside the
 * rest: a bit mask, with bit i for set i. With k sets there are 2^k - 1.
 *
 * Areas. By Green's theorem, a region's area is the integral of
 * (x dy - y dx) / 2 around its boundary, which is made of arcs of the
 * ellipses. The points where the ellipses cross cut each into arcs, and all
 * of an arc is inside the same others, `mask`. The arc of ellipse i,
 * anticlockwise, then has the region mask + i on its left and the region
 * `mask` on its right: its integral is added to the area of the first and
 * taken from that of the second. One pass over the arcs gives every region.
 *
 * Derivatives. When a boundary moves, an area changes by the integral along
 * it of its speed along the outward normal. For an arc of an ellipse, that
 * integral has a closed form for each of the ellipse's parameters.
 *
 * Crossings. Ellipse i at angle t is inside ellipse j where
 *   f(t) = c0 + c1 cos t + s1 sin t + c2 cos 2t + s2 sin 2t < 0.
 * With s = tan(t / 2), f's zeros are those of a quartic, found between the
 * zeros of its derivative, and those between the zeros of its own, ...
 *
 * Parameters. An ellipse has x, y (its centre), s, p and q: with
 * d = hypot(p, q), its semi-axes are exp(s + d) and exp(s - d), and the
 * long one is at the angle atan2(q, p) / 2. A circle is p = q = 0. (The
 * angle of an ellipse that is a circle has no derivative; p and q do.)
 *
 * Platforms. Whole families of ellipses can have the same areas, and which
 * one a search ends in turns on the last bits of what went before. So the fit
 * calls no function of the maths library but sqrt(), floor() and fmod(), which
 * are exact, or rounded one way: its others are fixed_math.h's, with the same bits
 * everywhere, and so is the figure.
 *
 * Fitting. Two least-squares problems, by Levenberg-Marquardt:
 *   1. circles of the sets' areas, the centres placed so that each pair
 *      overlaps by its intersection (`mds`);
 *   2. all the parameters, for the sum of the squared differences between
 *      the regions' areas and those wanted (`final`).
 */

#include "mieco.h"
#include "fixed_math.h"

#define EUL_K   5
#define EUL_R   32               // regions (and mask 0, the outside)
#define EUL_P   (5 * EUL_K)      // parameters
#define EUL_PI  3.14159265358979323846
#define EUL_MDS 10                // starts from the first stage
#define EUL_PTS 720              // boundary points per ellipse, for labels


typedef struct {
  double x, y, a, b, co, si;     // centre, semi-axes, cos and sin of the angle
  double d, c2, s2;              // hypot(p, q), and p / d and q / d
} ell_t;

// An arc of ellipse i from t0 to t1, inside the ellipses of `mask` alone.
typedef struct {
  int    i, mask;
  double t0, t1, c0, s0, c1, s1; // the ends' angles, cosines and sines
} arc_t;


// The sine and cosine of an angle.
static void sincos_of (double t, double *s, double *c) {
  double u = t / (2 * EUL_PI);
  u -= floor(u);
  fx_sincos_turn(u < 1 ? u : 0, s, c);
}

static void ell_axes (ell_t *e, double x, double y, double a, double b, double angle) {
  e->x  = x;
  e->y  = y;
  e->a  = a;
  e->b  = b;
  sincos_of(angle, &e->si, &e->co);
  e->d  = 0;
  e->c2 = 1;
  e->s2 = 0;
}

static void ell_par (ell_t *e, const double *par) {
  double p = par[3], q = par[4];
  double d = sqrt(p * p + q * q);
  ell_axes(e, par[0], par[1], fx_exp(par[2] + d), fx_exp(par[2] - d), d > 0 ? 0.5 * fx_atan2(q, p) : 0);
  e->d = d;
  if (d > 0) { e->c2 = p / d; e->s2 = q / d; }
}


/*------------------------------------------------------------------------------
 * Crossings
 *----------------------------------------------------------------------------*/

static double poly_val (const double *p, int n, double x) {
  double v = p[n];
  for (int i = n - 1; i >= 0; i--) v = v * x + p[i];
  return v;
}

// The zero of p (degree n; derivative dp) between lo and hi, where it has
// opposite signs: Newton's steps, or a bisection where one would leave the
// bracket.
static double poly_bracket (const double *p, const double *dp, int n, double lo, double hi) {
  int    up = poly_val(p, n, hi) >= 0;
  double x  = 0.5 * (lo + hi);
  for (int it = 0; it < 200; it++) {
    double v = poly_val(p, n, x);
    if ((v >= 0) == up) hi = x; else lo = x;
    double g  = poly_val(dp, n - 1, x);
    double nx = x - v / g;
    if (!(nx > lo && nx < hi)) nx = 0.5 * (lo + hi);
    if (fabs(nx - x) <= 1e-16 * (1 + fabs(x)) || nx == x) return nx;
    x = nx;
  }
  return x;  // # nocov: bisection alone ends sooner
}

// The real zeros of a quartic at which it changes sign, in order.
static int quartic_zeros (const double *p, double *z) {
  double d[4][5];               // d[m]: the derivative of degree m + 1
  memcpy(d[3], p, 5 * sizeof(double));
  for (int m = 2; m >= 0; m--)
    for (int i = 0; i <= m + 1; i++) d[m][i] = (i + 1) * d[m + 1][i + 1];

  // Every zero, of the derivatives too, is within Cauchy's bound.
  double bound = 0;
  for (int i = 0; i < 4; i++) bound = fmax(bound, fabs(p[i] / p[4]));
  bound += 1;

  double lead = 24 * p[4];      // the constant fourth derivative
  int    n    = 0;
  double cut[6];
  for (int m = 0; m < 4; m++) {
    cut[0] = -bound;
    for (int i = 0; i < n; i++) cut[i + 1] = z[i];
    cut[n + 1] = bound;
    int n_cut = n + 1;
    n = 0;
    for (int i = 0; i < n_cut; i++) {
      if (!(cut[i + 1] > cut[i])) continue;
      int s0 = poly_val(d[m], m + 1, cut[i]) >= 0, s1 = poly_val(d[m], m + 1, cut[i + 1]) >= 0;
      if (s0 != s1) z[n++] = poly_bracket(d[m], m ? d[m - 1] : &lead, m + 1, cut[i], cut[i + 1]);
    }
  }
  return n;
}

// Where ellipse e crosses ellipse o: angles t of e, in [0, 2 pi). `f` gets
// the coefficients of f(t) above. Returns how many, or -1 when the two are
// the same but for rounding.
static int ell_cross (const ell_t *e, const ell_t *o, double *f, double *t) {

  // e's points in the frame where o is the unit circle:
  // (ex + u1 cos t + u2 sin t, ey + v1 cos t + v2 sin t).
  double dx = e->x - o->x, dy = e->y - o->y;
  double cd = e->co * o->co + e->si * o->si, sd = e->si * o->co - e->co * o->si;
  double ex = ( o->co * dx + o->si * dy) / o->a, ey = (-o->si * dx + o->co * dy) / o->b;
  double u1 =  cd * e->a / o->a, u2 = -sd * e->b / o->a;
  double v1 =  sd * e->a / o->b, v2 =  cd * e->b / o->b;
  double A  = u1 * u1 + v1 * v1, B = u2 * u2 + v2 * v2;
  f[0] = ex * ex + ey * ey - 1 + 0.5 * (A + B);
  f[1] = 2 * (ex * u1 + ey * v1);
  f[2] = 2 * (ex * u2 + ey * v2);
  f[3] = 0.5 * (A - B);
  f[4] = u1 * u2 + v1 * v2;

  double r1 = sqrt(f[1] * f[1] + f[2] * f[2]), r2 = sqrt(f[3] * f[3] + f[4] * f[4]);
  if (fabs(f[0]) + r1 + r2 < 1e-11) return -1;
  if (fabs(f[0]) >= r1 + r2) return 0;

  int n = 0;
  if (r2 < 1e-13 * r1) {        // two circles
    double psi = fx_atan2(f[2], f[1]), th = fx_atan2(sqrt((r1 - f[0]) * (r1 + f[0])), -f[0]);
    t[n++] = psi - th;
    t[n++] = psi + th;
  }
  else {
    // tan(t / 2) is infinite at t = pi: turn f so that it is far from 0
    // there. `CO`, `SI`: cos and sin of 0, 45, ..., 315 degrees.
    // (a macro: a `const double` is not a constant expression in C, and
    // older compilers refuse it in a static initializer.)
    #define EULER_H 0.70710678118654752440
    static const double CO[8] = {1, EULER_H, 0, -EULER_H, -1, -EULER_H, 0, EULER_H},
                        SI[8] = {0, EULER_H, 1, EULER_H, 0, -EULER_H, -1, -EULER_H};
    #undef EULER_H
    int    best = 0;
    double top  = -1;
    for (int i = 0; i < 8; i++) {
      int    j = (2 * i) % 8;
      double v = fabs(f[0] + f[1] * CO[i] + f[2] * SI[i] + f[3] * CO[j] + f[4] * SI[j]);
      if (v > top * (1 + 1e-9)) { top = v; best = i; }
    }
    int    i  = (best + 4) % 8, j = (2 * i) % 8;
    double c1 =  f[1] * CO[i] + f[2] * SI[i], s1 = -f[1] * SI[i] + f[2] * CO[i];
    double c2 =  f[3] * CO[j] + f[4] * SI[j], s2 = -f[3] * SI[j] + f[4] * CO[j];
    double p[5] = {f[0] + c1 + c2, 2 * s1 + 4 * s2, 2 * f[0] - 6 * c2, 2 * s1 - 4 * s2, f[0] - c1 + c2};
    double z[4];
    n = quartic_zeros(p, z);
    for (int m = 0; m < n; m++) t[m] = 2 * fx_atan2(z[m], 1) + i * (EUL_PI / 4);
  }

  for (int m = 0; m < n; m++) {
    t[m] = fmod(t[m], 2 * EUL_PI);
    if (t[m] < 0) t[m] += 2 * EUL_PI;
  }
  return n;
}


/*------------------------------------------------------------------------------
 * Areas
 *----------------------------------------------------------------------------*/

// The arcs of the k ellipses `e` (at most EUL_K * (4 * (EUL_K - 1)) of them).
#define EUL_ARCS (4 * EUL_K * (EUL_K - 1) + EUL_K)

static int euler_arcs (const ell_t *e, int k, arc_t *arcs) {
  int n_arcs = 0;
  for (int i = 0; i < k; i++) {

    double f[EUL_K][5], cut[4 * EUL_K + 1], root[4];
    int    side[EUL_K], n = 0;    // inside j: 1 or 0 all along, or -1: by arc
    for (int j = 0; j < k; j++) if (j != i) {
      int m   = ell_cross(e + i, e + j, f[j], root);
      // Without a crossing, f has one sign, which is that of its mean, c0 (at
      // one point it could be 0, where the two touch). Of two ellipses that
      // are the same, the first is taken as larger.
      side[j] = m < 0 ? j < i : m == 0 ? f[j][0] < 0 : -1;
      for (int r = 0; r < m; r++) {        // sorted as they come
        int at = n++;
        while (at > 0 && cut[at - 1] > root[r]) { cut[at] = cut[at - 1]; at--; }
        cut[at] = root[r];
      }
    }
    if (n == 0) cut[n++] = 0;
    cut[n] = cut[0] + 2 * EUL_PI;

    double c1, s1;
    sincos_of(cut[0], &s1, &c1);
    for (int m = 0; m < n; m++) {
      arc_t *a = arcs + n_arcs;
      a->i  = i;
      a->t0 = cut[m]; a->t1 = cut[m + 1];
      a->c0 = c1;     a->s0 = s1;
      sincos_of(a->t1, &s1, &c1);
      a->c1 = c1;     a->s1 = s1;
      if (!(a->t1 > a->t0)) continue;
      double c, s;
      sincos_of(0.5 * (a->t0 + a->t1), &s, &c);
      a->mask  = 0;
      for (int j = 0; j < k; j++) if (j != i) {
        int in = side[j] >= 0 ? side[j]
          : f[j][0] + f[j][1] * c + f[j][2] * s + f[j][3] * (c * c - s * s) + 2 * f[j][4] * s * c < 0;
        if (in) a->mask |= 1 << j;
      }
      n_arcs++;
    }
  }
  return n_arcs;
}

// The regions' areas, by mask; and with `jac` (EUL_R x 5k, by row), their
// derivatives by each ellipse's x, y, s, p, q.
static void euler_areas (const ell_t *e, int k, double *area, double *jac) {

  arc_t arcs[EUL_ARCS];
  int   n_arcs = euler_arcs(e, k, arcs);
  int   np     = 5 * k;

  memset(area, 0, EUL_R * sizeof(double));
  if (jac) memset(jac, 0, EUL_R * np * sizeof(double));

  // The regions far from the origin would lose digits: from the first centre.
  double ox = e[0].x, oy = e[0].y;

  for (int m = 0; m < n_arcs; m++) {
    const arc_t *r = arcs + m;
    const ell_t *l = e + r->i;
    double dt = r->t1 - r->t0, ab = l->a * l->b;
    double du = l->a * (r->c1 - r->c0), dv = l->b * (r->s1 - r->s0);
    double dx = l->co * du - l->si * dv, dy = l->si * du + l->co * dv;
    double g  = 0.5 * (ab * dt + (l->x - ox) * dy - (l->y - oy) * dx);
    int    in = r->mask | (1 << r->i), out = r->mask;
    area[in] += g;
    if (out) area[out] -= g;

    if (!jac) continue;
    // sin 2t and sin^2 t between the ends.
    double w2 = 0.5 * (r->s1 * r->c1 - r->s0 * r->c0);
    double q2 = 0.5 * (r->s1 * r->s1 - r->s0 * r->s0);
    double fd = 2 * ab * w2;                                          // d(d)
    // (a / b - b / a is 2 sinh(2d).)
    double fa = ab * q2 * (l->d < 1e-4 ? 2 : 0.5 * (l->a / l->b - l->b / l->a) / l->d);  // d(angle) / 2d
    double v[5] = {dy, -dx, ab * dt, l->c2 * fd - l->s2 * fa, l->s2 * fd + l->c2 * fa};
    for (int c = 0; c < 5; c++) {
      jac[in * np + 5 * r->i + c] += v[c];
      if (out) jac[out * np + 5 * r->i + c] -= v[c];
    }
  }
  area[0] = 0;
}


/*------------------------------------------------------------------------------
 * Levenberg-Marquardt, with Nielsen's update of the damping
 *----------------------------------------------------------------------------*/

typedef struct {
  int    k, dims;                // sets; free parameters per set: 3 or 5
  int    loss;                   // final: LOSS_*
  double want[EUL_R], total;     //        the areas, of a sum of 1; that sum in the data
  double eps;                    //        of the smooth absolute value
  double dist[EUL_K][EUL_K];     // mds: the distances wanted
  int    rel [EUL_K][EUL_K];     //      1: disjoint, 2: one inside the other
  double mds_norm;
} euler_t;

// eunoia's loss functions that are a sum of squares: of the differences
// between the areas `f` and those wanted, `t`; of their shares of the
// total ("region error"); and stress, of f - beta t, for the best beta. Or
// of absolute values |x|, as the squares of a residual whose square is
// sqrt(x^2 + eps^2) - eps, eunoia's smooth |x|.
enum { LOSS_SQ = 1, LOSS_ABS, LOSS_SQ_SHARE, LOSS_ABS_SHARE, LOSS_STRESS, LOSS_LOG_ABS };

typedef int (*resid_t)(const euler_t *eu, const double *par, double *r, double *J);

// A difference `x` as the residual of the smooth |x|; its
// derivative goes to `d`.
static double smooth_resid (double x, double eps, double *d) {
  double h = sqrt(x * x + eps * eps), g = sqrt(h + eps);
  *d = 0.5 * g / h;
  return x / g;
}

// The final stage: a residual per region.
static int resid_final (const euler_t *eu, const double *par, double *r, double *J) {
  int    k = eu->k, dims = eu->dims, m = (1 << k) - 1, n = k * dims;
  ell_t  e[EUL_K];
  double area[EUL_R], jac[EUL_R * EUL_P];
  const double *t = eu->want + 1, *f = area + 1;
  for (int i = 0; i < k; i++) {
    double p[5] = {0, 0, 0, 0, 0};
    memcpy(p, par + i * dims, dims * sizeof(double));
    ell_par(e + i, p);
  }
  euler_areas(e, k, area, jac);
  for (int j = 0; j < m; j++)
    for (int i = 0; i < k; i++)
      for (int c = 0; c < dims; c++)
        J[j * n + i * dims + c] = jac[(j + 1) * 5 * k + 5 * i + c];

  // Sums over the regions, and their derivatives.
  double sf = 0, ff = 0, ft = 0, tt = 0, tl = 0, dsf[EUL_P], dff[EUL_P], dft[EUL_P];
  for (int j = 0; j < m; j++) {
    sf += f[j];
    ff += f[j] * f[j];
    ft += f[j] * t[j];
    tt += t[j] * t[j];
    tl += fx_log(1 + t[j] * eu->total);
  }
  for (int a = 0; a < n; a++) {
    dsf[a] = dff[a] = dft[a] = 0;
    for (int j = 0; j < m; j++) {
      double v = J[j * n + a];
      dsf[a] += v;
      dff[a] += 2 * f[j] * v;
      dft[a] += t[j] * v;
    }
  }

  for (int j = 0; j < m; j++) {
    double *row = J + j * n, d = 1, x;
    switch (eu->loss) {
      case LOSS_SQ:
        d    = 1 / sqrt(tt);
        r[j] = (f[j] - t[j]) * d;
        break;
      case LOSS_ABS:
        r[j] = smooth_resid(f[j] - t[j], eu->eps, &d);
        break;
      case LOSS_LOG_ABS:
        x    = fx_log(1 + fmax(f[j], 0) * eu->total) - fx_log(1 + t[j] * eu->total);
        r[j] = smooth_resid(x, eu->eps, &d) / sqrt(tl);
        d   *= eu->total / (1 + fmax(f[j], 0) * eu->total) / sqrt(tl);
        break;
      case LOSS_STRESS:
        x    = f[j] - ft / tt * t[j];
        r[j] = x / sqrt(ff);
        for (int a = 0; a < n; a++)
          row[a] = (row[a] - dft[a] / tt * t[j] - 0.5 * x / ff * dff[a]) / sqrt(ff);
        break;
      default:                                   // of shares
        x = f[j] / sf - t[j];
        for (int a = 0; a < n; a++) row[a] = (row[a] - f[j] / sf * dsf[a]) / sf;
        r[j] = eu->loss == LOSS_SQ_SHARE ? x : smooth_resid(x, eu->eps, &d);
    }
    for (int a = 0; a < n; a++) row[a] *= d;
  }

  // Shares and stress don't depend on the figure's size, which could run
  // away: a residual for a total of 1, which takes nothing from the others.
  if (eu->loss == LOSS_SQ_SHARE || eu->loss == LOSS_ABS_SHARE || eu->loss == LOSS_STRESS) {
    r[m] = sf - 1;
    memcpy(J + m * n, dsf, n * sizeof(double));
    m++;
  }
  return m;
}

// The first stage: a residual per pair of sets, the squared distance of the
// centres less the one wanted; none for disjoint sets that are far enough
// apart, or for one inside the other that is near enough.
static int resid_mds (const euler_t *eu, const double *par, double *r, double *J) {
  int k = eu->k, m = 0;
  memset(J, 0, k * (k - 1) * k * sizeof(double));
  for (int i = 0; i < k; i++) for (int j = i + 1; j < k; j++, m++) {
    double dx = par[2 * i] - par[2 * j], dy = par[2 * i + 1] - par[2 * j + 1];
    double v  = dx * dx + dy * dy - eu->dist[i][j] * eu->dist[i][j];
    r[m] = 0;
    if ((eu->rel[i][j] == 1 && v >= 0) || (eu->rel[i][j] == 2 && v <= 0)) continue;
    double *row = J + m * 2 * k;
    r[m] = v * eu->mds_norm;
    row[2 * i]     =  2 * dx * eu->mds_norm;  row[2 * j]     = -row[2 * i];
    row[2 * i + 1] =  2 * dy * eu->mds_norm;  row[2 * j + 1] = -row[2 * i + 1];
  }
  return m;
}

// Solves (A + mu I) h = -g; 0 when it isn't positive definite.
static int lm_solve (const double *A, const double *g, double mu, int n, double *h) {
  double L[EUL_P * EUL_P];
  for (int i = 0; i < n; i++) {
    for (int j = 0; j <= i; j++) {
      double v = A[i * n + j] + (i == j ? mu : 0);
      for (int c = 0; c < j; c++) v -= L[i * n + c] * L[j * n + c];
      if (i != j) L[i * n + j] = v / L[j * n + j];
      else if (v > 0) L[i * n + i] = sqrt(v);
      else return 0;  // # nocov: the damping keeps it positive definite
    }
  }
  for (int i = 0; i < n; i++) {
    double v = -g[i];
    for (int c = 0; c < i; c++) v -= L[i * n + c] * h[c];
    h[i] = v / L[i * n + i];
  }
  for (int i = n - 1; i >= 0; i--) {
    double v = h[i];
    for (int c = i + 1; c < n; c++) v -= L[c * n + i] * h[c];
    h[i] = v / L[i * n + i];
  }
  return 1;
}

static double lm_normal (const double *r, const double *J, int m, int n, double *A, double *g) {
  double f = 0;
  memset(A, 0, n * n * sizeof(double));
  memset(g, 0, n * sizeof(double));
  for (int j = 0; j < m; j++) {
    const double *row = J + j * n;
    f += r[j] * r[j];
    for (int a = 0; a < n; a++) {
      g[a] += row[a] * r[j];
      for (int b = 0; b <= a; b++) A[a * n + b] += row[a] * row[b];
    }
  }
  return f;
}

// Lowers the sum of squares of `fn` from `par` (n values), in place, and
// returns it. Stops after a few steps in a row that lower it by less than
// `ftol` of itself (0: never), or when there is no step left.
static double lm_min (resid_t fn, const euler_t *eu, double *par, int n, int max_iters, double tau, double ftol) {

  double r[EUL_R], J[EUL_R * EUL_P], A[EUL_P * EUL_P], g[EUL_P], h[EUL_P], next[EUL_P];
  int    m  = fn(eu, par, r, J);
  double f  = lm_normal(r, J, m, n, A, g);
  double mu = 0, nu = 2, top = 0;
  int    slow = 0;
  for (int a = 0; a < n; a++) top = fmax(top, A[a * n + a]);
  mu = tau * top;

  for (int it = 0; it < max_iters && f > 1e-29; it++) {

    // (The figure can be moved and turned freely: a little damping stays.)
    mu = fmax(mu, 1e-13 * top);
    double step = 0, size = 0, gain = 0, f_new = R_PosInf;
    if (lm_solve(A, g, mu, n, h)) {
      for (int a = 0; a < n; a++) {
        next[a] = par[a] + h[a];
        step += h[a] * h[a];
        size += par[a] * par[a];
        gain += h[a] * (mu * h[a] - g[a]);
      }
      if (step <= 1e-24 * (size + 1e-12)) break;
      m = fn(eu, next, r, J);
      f_new = 0;
      for (int j = 0; j < m; j++) f_new += r[j] * r[j];
    }
    if (f_new < f && gain > 0) {
      double rho = (f - f_new) / gain, c = 2 * rho - 1;
      memcpy(par, next, n * sizeof(double));
      slow = f - f_new < ftol * f ? slow + 1 : 0;
      f   = lm_normal(r, J, m, n, A, g);
      mu *= fmax(1.0 / 3, 1 - c * c * c);
      nu  = 2;
      if (slow == 3) break;
    }
    else {
      mu *= nu;
      nu *= 2;
      if (!(mu < 1e30)) break;
    }
  }
  return f;
}


/*------------------------------------------------------------------------------
 * The fit
 *----------------------------------------------------------------------------*/

// The area shared by two circles whose centres are d apart, for d between
// |r1 - r2| and r1 + r2.
static double lens_area (double r1, double r2, double d) {
  double c1 = (d * d + r1 * r1 - r2 * r2) / (2 * d * r1), c2 = (d * d + r2 * r2 - r1 * r1) / (2 * d * r2);
  c1 = fmax(-1, fmin(1, c1));
  c2 = fmax(-1, fmin(1, c2));
  double s1 = sqrt(1 - c1 * c1), s2 = sqrt(1 - c2 * c2);
  return r1 * r1 * (fx_atan2(s1, c1) - s1 * c1) + r2 * r2 * (fx_atan2(s2, c2) - s2 * c2);
}

// The distance at which they share `area`.
static double lens_dist (double r1, double r2, double area) {
  double lo = fabs(r1 - r2), hi = r1 + r2;
  for (int it = 0; it < 60; it++) {
    double d = 0.5 * (lo + hi);
    if (lens_area(r1, r2, d) > area) lo = d; else hi = d;
  }
  return 0.5 * (lo + hi);
}

// Whether fit `f` is better than `best`, by more than rounding: the first of
// the starts that reach one layout is kept.
static int better (double f, double best) {
  return R_FINITE(f) && f < best * (1 - 1e-6) - 1e-22;
}

// want: the regions' areas, by mask from 1; more than 2^-32 of their sum in
// every set. The fit's add up to 1. ellipse:
// whether to fit ellipses. venn: a matrix of the k ellipses (x, y, a, b,
// angle in radians) of a Venn diagram, to start from, or NULL. n_starts: how
// many more starts there are, for ellipses; five times as many for circles.
// loss: LOSS_*. Returns the ellipses, by row, and the loss.
SEXP C_euler_fit (SEXP sexp_want, SEXP sexp_ellipse, SEXP sexp_venn, SEXP sexp_n_starts, SEXP sexp_loss) {

  const double exact = 1e-20;    // a loss that is 0 but for rounding
  euler_t eu;
  int m  = length(sexp_want), n_starts = asInteger(sexp_n_starts);
  int k  = 0;
  while ((1 << k) <= m) k++;
  eu.k     = k;
  eu.loss  = asInteger(sexp_loss);
  eu.total = 0;
  for (int j = 0; j < m; j++) eu.total += REAL(sexp_want)[j];
  eu.eps   = eu.loss == LOSS_LOG_ABS ? 1e-3 : 1e-4;

  // The sets' and the pairs' areas.
  double both[EUL_K][EUL_K], total = 0, rad[EUL_K];
  memset(both, 0, sizeof(both));
  eu.want[0] = 0;
  for (int j = 1; j <= m; j++) {
    // (Rounded to 2^-32 of the total: fractions of variance have last bits
    // that differ between platforms.)
    double v = eu.want[j] = floor(REAL(sexp_want)[j - 1] / eu.total * 0x1p32 + 0.5) * 0x1p-32;
    for (int a = 0; a < k; a++) if (j >> a & 1)
      for (int b = 0; b < k; b++) if (j >> b & 1) both[a][b] += v;
  }
  for (int i = 0; i < k; i++) {
    rad[i] = sqrt(both[i][i] / EUL_PI);
    total += both[i][i];
  }

  // The distances between the sets' centres.
  double d4 = 0;
  for (int i = 0; i < k; i++) for (int j = i + 1; j < k; j++) {
    double small = fmin(both[i][i], both[j][j]);
    int    rel   = both[i][j] <= 1e-12 * small ? 1 : both[i][j] >= (1 - 1e-12) * small ? 2 : 0;
    double d     = rel == 1 ? rad[i] + rad[j] : rel == 2 ? fabs(rad[i] - rad[j]) : lens_dist(rad[i], rad[j], both[i][j]);
    eu.rel[i][j]  = eu.rel[j][i]  = rel;
    eu.dist[i][j] = eu.dist[j][i] = d;
    d4 += d * d * d * d;
  }
  eu.mds_norm = d4 > 0 ? 1 / sqrt(d4) : 1;

  double best[EUL_P], f_best = R_PosInf, par[EUL_P];
  memset(best, 0, sizeof(best));

  // First circles; then, for ellipses, from the best circles: the ellipses
  // nearest to circles that fit.
  for (int pass = 0; pass <= (asLogical(sexp_ellipse) ? 1 : 0); pass++) {

    if (pass == 1 && f_best <= exact) break;
    int dims = eu.dims = pass ? 5 : 3, np = dims * k;
    int last = pass ? n_starts : 5 * n_starts;     // (circles are fast)

    pcg32_random_t rng;
    pcg32_srandom_r(&rng, 42, 54 + pass);
    #define EUL_RUNIF() (pcg32_random_r(&rng) / 4294967296.0)

    for (int start = pass ? -1 : 0; start <= last && f_best > exact; start++) {

      if (start == -1) {
        memcpy(par, best, np * sizeof(double));
      }

      // A Venn diagram, scaled to the sets' mean radius.
      else if (start == 0) {
        if (isNull(sexp_venn)) continue;
        const double *v = REAL(sexp_venn);
        double mean = 0;
        for (int i = 0; i < k; i++) mean += rad[i] / k;
        for (int i = 0; i < k; i++) {
          double *p = par + i * dims, d = 0.5 * fx_log(v[i + 2 * k] / v[i + 3 * k]), s2, c2;
          sincos_of(2 * v[i + 4 * k], &s2, &c2);
          p[0] = v[i] * mean;
          p[1] = v[i + k] * mean;
          p[2] = fx_log(mean) + 0.5 * fx_log(v[i + 2 * k] * v[i + 3 * k]);
          if (pass) { p[3] = d * c2; p[4] = d * s2; }
        }
      }

      // Circles of the sets' areas, moved from random places to where the
      // pairs overlap as they should.
      else if (start <= EUL_MDS) {
        double at[2 * EUL_K];
        for (int i = 0; i < 2 * k; i++) at[i] = sqrt(total) * EUL_RUNIF();
        lm_min(resid_mds, &eu, at, 2 * k, 200, 1, 0);
        for (int i = 0; i < k; i++) {
          double *p = par + i * dims;
          p[0] = at[2 * i];
          p[1] = at[2 * i + 1];
          p[2] = fx_log(rad[i]);
          if (pass) { p[3] = 0.6 * (EUL_RUNIF() - 0.5); p[4] = 0.6 * (EUL_RUNIF() - 0.5); }
        }
      }

      // The best so far, with one set put elsewhere, or all of them shaken.
      else {
        memcpy(par, best, np * sizeof(double));
        if (start % 2) {
          int     i = (int) (k * EUL_RUNIF()), j = (int) (k * EUL_RUNIF());
          double *p = par + i * dims, *q = par + j * dims;
          double  r = 1.5 * fx_exp(q[2]), u = r * (2 * EUL_RUNIF() - 1), v = r * (2 * EUL_RUNIF() - 1);
          p[0] = q[0] + u;
          p[1] = q[1] + v;
          p[2] = fx_log(rad[i]);
          if (pass) { p[3] = EUL_RUNIF() - 0.5; p[4] = EUL_RUNIF() - 0.5; }
        }
        else {
          double by = 0.1 + 0.4 * EUL_RUNIF();
          for (int i = 0; i < k; i++) {
            double *p = par + i * dims, r = fx_exp(p[2]);
            p[0] += 2 * by * r * (2 * EUL_RUNIF() - 1);
            p[1] += 2 * by * r * (2 * EUL_RUNIF() - 1);
            p[2] += by * (2 * EUL_RUNIF() - 1);
            if (pass) { p[3] += by * (2 * EUL_RUNIF() - 1); p[4] += by * (2 * EUL_RUNIF() - 1); }
          }
        }
      }

      double f = lm_min(resid_final, &eu, par, np, 200, 1e-3, 1e-3);
      if (better(f, f_best)) {
        f_best = f;
        memcpy(best, par, np * sizeof(double));
      }
    }
    f_best = lm_min(resid_final, &eu, best, np, 2000, 1e-3, 0);

    // The circles as ellipses.
    if (!pass) for (int i = k - 1; i >= 0; i--) {
      double p[5] = {best[3 * i], best[3 * i + 1], best[3 * i + 2], 0, 0};
      memcpy(best + 5 * i, p, sizeof(p));
    }
  }

  SEXP out = PROTECT(allocVector(VECSXP, 2));
  SEXP mat = PROTECT(allocMatrix(REALSXP, k, 5));
  for (int i = 0; i < k; i++) {
    const double *p = best + 5 * i;
    double d = sqrt(p[3] * p[3] + p[4] * p[4]);
    REAL(mat)[i]         = p[0];
    REAL(mat)[i + k]     = p[1];
    REAL(mat)[i + 2 * k] = fx_exp(p[2] + d);
    REAL(mat)[i + 3 * k] = fx_exp(p[2] - d);
    REAL(mat)[i + 4 * k] = d > 0 ? 0.5 * fx_atan2(p[4], p[3]) : 0;
  }
  SET_VECTOR_ELT(out, 0, mat);
  SET_VECTOR_ELT(out, 1, ScalarReal(f_best));
  UNPROTECT(2);
  return out;
}

static int read_ells (SEXP sexp_shapes, ell_t *e) {
  int k = nrows(sexp_shapes);
  const double *s = REAL(sexp_shapes);
  for (int i = 0; i < k; i++) ell_axes(e + i, s[i], s[i + k], s[i + 2 * k], s[i + 3 * k], s[i + 4 * k]);
  return k;
}

// The areas of the regions of the ellipses (x, y, a, b, angle in radians), by
// mask from 1.
SEXP C_euler_areas (SEXP sexp_shapes) {
  ell_t  e[EUL_K];
  double area[EUL_R];
  int    k   = read_ells(sexp_shapes, e);
  SEXP   out = PROTECT(allocVector(REALSXP, (1 << k) - 1));
  euler_areas(e, k, area, NULL);
  memcpy(REAL(out), area + 1, length(out) * sizeof(double));
  UNPROTECT(1);
  return out;
}


/*------------------------------------------------------------------------------
 * Labels
 *----------------------------------------------------------------------------*/

static int region_of (const ell_t *e, int k, double x, double y) {
  int mask = 0;
  for (int i = 0; i < k; i++) {
    double dx = x - e[i].x, dy = y - e[i].y;
    double u  = (e[i].co * dx + e[i].si * dy) / e[i].a, v = (-e[i].si * dx + e[i].co * dy) / e[i].b;
    if (u * u + v * v < 1) mask |= 1 << i;
  }
  return mask;
}

// How many times a box of half-width w and half-height h can grow, about
// (x, y), before it touches a boundary point (every `by`-th of the n); or
// anything up to `floor` once it can't be more than that. `last`: the point
// that decided the time before, and so is likely to again.
static double box_room (const double *px, const double *py, int n, int by, double x, double y, double w, double h, double floor, int *last) {
  double room = fmax(fabs(px[*last] - x) / w, fabs(py[*last] - y) / h);
  for (int i = 0; i < n && room > floor; i += by) {
    double v = fmax(fabs(px[i] - x) / w, fabs(py[i] - y) / h);
    if (v < room) { room = v; *last = i; }
  }
  return room;
}

// For each region of `masks`, the point where a label of half-width `w` and
// half-height `h` has the most room, and that room: at least 1 when the
// label fits. A region too thin for the search gets the middle of its
// longest arc, and a room of 0. Returns a matrix: x, y, room.
SEXP C_euler_place (SEXP sexp_shapes, SEXP sexp_masks, SEXP sexp_w, SEXP sexp_h) {

  ell_t e[EUL_K];
  arc_t arcs[EUL_ARCS];
  int   k = read_ells(sexp_shapes, e), n = length(sexp_masks), n_pts = k * EUL_PTS;
  int   n_arcs = euler_arcs(e, k, arcs);
  double *px = (double *) R_alloc(2 * n_pts, sizeof(double)), *py = px + n_pts;

  for (int i = 0; i < k; i++) for (int j = 0; j < EUL_PTS; j++) {
    double s, c;
    fx_sincos_turn((double) j / EUL_PTS, &s, &c);
    double u = e[i].a * c, v = e[i].b * s;
    px[i * EUL_PTS + j] = e[i].x + e[i].co * u - e[i].si * v;
    py[i * EUL_PTS + j] = e[i].y + e[i].si * u + e[i].co * v;
  }

  SEXP    out = PROTECT(allocMatrix(REALSXP, n, 3));
  double *res = REAL(out);

  for (int r = 0; r < n; r++) {
    int    mask = INTEGER(sexp_masks)[r];
    double w    = REAL(sexp_w)[r], h = REAL(sexp_h)[r];

    // The middle of the region's longest arc.
    double bx = NA_REAL, by = NA_REAL, longest = 0, room = 0;
    for (int m = 0; m < n_arcs; m++) {
      const arc_t *a = arcs + m;
      const ell_t *l = e + a->i;
      if (a->mask != mask && (a->mask | (1 << a->i)) != mask) continue;
      double len = (a->t1 - a->t0) * (l->a + l->b), s, c;
      if (len <= longest * (1 + 1e-6)) continue;
      longest = len;
      sincos_of(0.5 * (a->t0 + a->t1), &s, &c);
      double u = l->a * c, v = l->b * s;
      bx = l->x + l->co * u - l->si * v;
      by = l->y + l->si * u + l->co * v;
    }

    // The box that holds every ellipse of the mask, then finer grids about
    // the best point.
    double x0 = R_NegInf, x1 = R_PosInf, y0 = R_NegInf, y1 = R_PosInf;
    for (int i = 0; i < k; i++) if (mask >> i & 1) {
      const ell_t *l = e + i;
      double ex = sqrt(l->a * l->a * l->co * l->co + l->b * l->b * l->si * l->si);
      double ey = sqrt(l->a * l->a * l->si * l->si + l->b * l->b * l->co * l->co);
      x0 = fmax(x0, l->x - ex); x1 = fmin(x1, l->x + ex);
      y0 = fmax(y0, l->y - ey); y1 = fmin(y1, l->y + ey);
    }
    // (A thin region can lie between the points of the first grid.)
    int last = 0;
    for (int level = 0, G = 30; level < 5; level++) {
      double sx = (x1 - x0) / G, sy = (y1 - y0) / G, cx = bx, cy = by, top = 0;
      for (int i = 0; i <= G; i++) for (int j = 0; j <= G; j++) {
        double x = x0 + i * sx, y = y0 + j * sy;
        if (region_of(e, k, x, y) != mask) continue;
        double floor = top * (1 + 1e-6), v = box_room(px, py, n_pts, level ? 1 : 4, x, y, w, h, floor, &last);
        if (v > floor) { top = v; cx = x; cy = y; }
      }
      if (top == 0 && G == 30) { G = 150; level--; continue; }
      if (top == 0) break;
      G  = 10;
      bx = cx; by = cy; room = top;
      x0 = bx - 1.5 * sx; x1 = bx + 1.5 * sx;
      y0 = by - 1.5 * sy; y1 = by + 1.5 * sy;
    }

    res[r]         = bx;
    res[r + n]     = by;
    res[r + 2 * n] = room;
  }

  UNPROTECT(1);
  return out;
}

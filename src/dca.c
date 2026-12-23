// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * Detrended correspondence analysis, for dca(): the method
 * of Hill & Gauch (1980), with the segments and smoothing
 * windows that vegan's decorana() turns out to use. Clean
 * room: written from published descriptions of the method,
 * from the documentation of decorana() and CANOCO, and from
 * experiments on decorana()'s outputs (listed in
 * data-raw/expected/dca.r; plans/dca.md says what came from
 * where). No source of DECORANA's or vegan's was read.
 *
 * With P the n x p table, r and c its row and column sums,
 * R = Dr^-1 P (a sample's score is the weighted mean of its
 * species') and C = Dc^-1 P' (and the other way round),
 * correspondence analysis is the reciprocal averaging
 * y -> R C y. DCA's axis k is the dominant eigenvector of
 *
 *     y -> R C D y,   D = D1 .. Dk-2 Dk-1 Dk-2 .. D1,
 *
 * where Da detrends the sample scores against axis a:
 * subtracts their smoothed means over segments of a. With
 * axis a fixed, Da is a linear operator, so there is no
 * need for the power iteration that DECORANA runs: Arnoldi
 * iteration (the operator isn't symmetric) finds the same
 * eigenvector to rounding, in tens of products rather than
 * hundreds. Da maps constants to 0, so everything runs on
 * vectors orthogonal to the trivial axis, with the products
 * of cca.c.
 *
 * Every axis is then rescaled (dca_rescale()), and the
 * later axes are detrended against the rescaled ones.
 *
 * Determinism: the products are the same for any number of
 * threads (see cca.c), and the rest runs on one thread, in
 * plain double. Which segment a score falls in, and how many
 * segments there are, allow for rounding (DCA_TIE).
 */

#include "mieco.h"

#define DCA_BASIS     40     // Krylov vectors before the first restart.
#define DCA_BASIS_MAX 320    // ... and the most, after doublings.
#define DCA_CHECK     10     // Look for convergence every this many.
#define DCA_CYCLES    200
#define DCA_TOL       1e-12  // Residual, relative to the eigenvalue,
#define DCA_TOL_MIN   2e-15  // ... but no less than rounding leaves.
#define DCA_TOL_STALL 1e-8   // Accepted when the space is exhausted.
#define DCA_TIE       1e-9   // Segment edges, in segments.
#define DCA_LINEAR    20     // Segments for an axis's overall scale.

// One less Simpson's index is at least this: 1 - 0.9999f,
// decorana()'s value for samples with a single species.
#define DCA_SINGLE    (1.0 - (double) 0.9999f)

static int           n, p;
static const double *sr, *sc;             // sqrt(r / N), sqrt(c / N)
static const int    *pos, *idx;           // P / N by sample
static const double *val;


//======================================================
// Which of k equal segments of [lo, lo + len] holds x,
// from 0. A score on an edge is in the segment above it,
// and so is one below the edge by rounding only.
//======================================================
static inline int segment(double x, double lo, double len, int k) {
  double s = floor((x - lo) / len * k + DCA_TIE);
  if (!(s > 0)) return 0;
  return s < k ? (int) s : k - 1;
}


//======================================================
// Detrending against one axis, with its n sample scores
// cut into k segments. The mean score over each window of
// three segments, weighted by the samples' totals, then the
// plain mean of three neighbouring windows, is subtracted.
// Segments beyond the axis's ends are empty; an empty
// window's mean counts as 0, but is never within reach of
// a sample.
//======================================================
typedef struct {
  int    *seg;  // n: segment, plus 2 (two empty ones before).
  double *win;  // k + 4: weight of the window around each segment.
} trend_t;

static int     n_seg;
static trend_t *trends;
static double  *tr_num, *tr_mean;         // k + 4 each

static void trend_init(trend_t *t, const double *y) {

  double lo = y[0], hi = y[0];
  for (int i = 1; i < n; i++) {
    if (y[i] < lo) lo = y[i];
    if (y[i] > hi) hi = y[i];
  }

  int K  = n_seg + 4;
  t->seg = (int *)    R_alloc(n, sizeof(int));
  t->win = (double *) R_alloc(K, sizeof(double));

  memset(tr_num, 0, (size_t) K * sizeof(double));
  for (int i = 0; i < n; i++) {
    t->seg[i] = segment(y[i], lo, hi - lo, n_seg) + 2;
    tr_num[t->seg[i]] += sr[i] * sr[i];
  }
  t->win[0] = t->win[K - 1] = 0;
  for (int s = 1; s < K - 1; s++)
    t->win[s] = tr_num[s - 1] + tr_num[s] + tr_num[s + 1];
}

static void trend_remove(const trend_t *t, double *x) {

  int K = n_seg + 4;
  memset(tr_num, 0, (size_t) K * sizeof(double));
  for (int i = 0; i < n; i++) tr_num[t->seg[i]] += sr[i] * sr[i] * x[i];

  tr_mean[0] = tr_mean[K - 1] = 0;
  for (int s = 1; s < K - 1; s++)
    tr_mean[s] = t->win[s] > 0 ? (tr_num[s - 1] + tr_num[s] + tr_num[s + 1]) / t->win[s] : 0;

  for (int i = 0; i < n; i++) {
    int s = t->seg[i];
    x[i] -= (tr_mean[s - 1] + tr_mean[s] + tr_mean[s + 1]) / 3;
  }
}

// Against the first `a` axes, there and back: 1 .. a .. 1.
static void detrend(double *x, int a) {
  for (int j = 0;     j < a;  j++) trend_remove(trends + j, x);
  for (int j = a - 2; j >= 0; j--) trend_remove(trends + j, x);
}


//======================================================
// w = Dr^1/2 (R C) D Dr^-1/2 v, for axis a (0-based), all
// orthogonal to sqrt(r). x, of length n, is work space.
//======================================================
static void dca_mult(const double *v, double *w, int a, double *x) {
  for (int i = 0; i < n; i++) x[i] = v[i] / sr[i];
  detrend(x, a);
  for (int i = 0; i < n; i++) x[i] *= sr[i];
  cca_gram_mult(x, w, 1, NULL);
}


//======================================================
// The unit eigenvector (to y, length s) of the s x s upper
// Hessenberg matrix H (column-major, leading dimension ld)
// for its real eigenvalue theta: inverse iteration, with an
// LU factorization with row exchanges. A is s x s work space.
//======================================================
static void hess_vector(const double *H, int ld, int s, double theta, double *y, double *A) {

  #define A(i, j) A[(size_t) (j) * s + (i)]

  double top = 0;
  for (int j = 0; j < s; j++)
    for (int i = 0; i < s; i++) {
      double h = i <= j + 1 ? H[(size_t) j * ld + i] : 0;
      A(i, j) = h - (i == j ? theta : 0);
      if (fabs(h) > top) top = fabs(h);
    }

  // Eliminate the subdiagonal, applying the same steps to y.
  // The start, all ones, never changes the eigenvector found.
  for (int i = 0; i < s; i++) y[i] = 1;
  for (int round = 0; round < 3; round++) {

    for (int j = 0; j + 1 < s; j++) {
      // The first round factors A; the next reuse it, with the
      // multiplier kept below the diagonal, and whether the rows
      // were exchanged in the element below that, or implied.
      double m;
      int    swap;
      if (round == 0) {
        swap = fabs(A(j + 1, j)) > fabs(A(j, j));
        if (swap)
          for (int l = j; l < s; l++) {
            double t = A(j, l); A(j, l) = A(j + 1, l); A(j + 1, l) = t;
          }
        m = A(j, j) != 0 ? A(j + 1, j) / A(j, j) : 0;
        for (int l = j + 1; l < s; l++) A(j + 1, l) -= m * A(j, l);
        // |m| <= 1: 4 more marks an exchange.
        A(j + 1, j) = swap ? m + 4 : m;
      }
      else {
        m    = A(j + 1, j);
        swap = m > 2;
        if (swap) m -= 4;
      }
      if (round > 0) {
        if (swap) { double t = y[j]; y[j] = y[j + 1]; y[j + 1] = t; }
        y[j + 1] -= m * y[j];
      }
    }

    for (int j = s - 1; j >= 0; j--) {
      double d = A(j, j);
      if (fabs(d) < 1e-16 * top) d = d < 0 ? -1e-16 * top : 1e-16 * top;
      double t = y[j];
      for (int l = j + 1; l < s; l++) t -= A(j, l) * y[l];
      y[j] = t / d;
    }

    double big = 0, norm = 0;
    for (int i = 0; i < s; i++) if (fabs(y[i]) > big) big = fabs(y[i]);
    for (int i = 0; i < s; i++) { y[i] /= big; norm += y[i] * y[i]; }
    norm = sqrt(norm);
    for (int i = 0; i < s; i++) y[i] /= norm;
  }

  #undef A
}


//======================================================
// The largest real, positive eigenvalue of axis a's
// operator, and its eigenvector, times sqrt(r), to v
// (length n). Returns 0 when there is none. *ok is set to 0
// if it did not converge.
//
// Arnoldi iteration, restarted from its best vector with
// twice the basis. The start is a fixed random stream.
//======================================================
static double dca_axis(double *v, int a, int *ok) {

  double *x = (double *) R_alloc(n, sizeof(double));
  double *w = (double *) R_alloc(n, sizeof(double));

  pcg32_random_t rng;
  pcg32_srandom_r(&rng, 42, (uint64_t) a + 54);
  lz_fill_random(v, n, &rng);

  int    m     = DCA_BASIS;
  double theta = 0;
  *ok = 1;

  for (int cycle = 0; cycle < DCA_CYCLES; cycle++) {

    if (m > n - 1) m = n - 1;

    const void *vmax = vmaxget();
    int     ld = m + 1;
    double *V  = (double *) R_alloc((size_t) n  * ld,      sizeof(double));
    double *H  = (double *) R_alloc((size_t) ld * m,       sizeof(double));
    double *T  = (double *) R_alloc((size_t) m  * (m + 4), sizeof(double));
    double *wr = T + (size_t) m * m, *wi = wr + m, *ort = wi + m, *y = ort + m;
    memset(H, 0, (size_t) ld * m * sizeof(double));

    lz_project_out(sr, 1, v, n);
    double norm = sqrt(lz_dot(v, v, n));
    for (int i = 0; i < n; i++) V[i] = v[i] / norm;

    int done = 0, s = 0;
    while (s < m) {

      double *q = V + (size_t) s * n;
      dca_mult(q, w, a, x);

      double *h = H + (size_t) s * ld;
      double  norm0 = sqrt(lz_dot(w, w, n));
      for (int pass = 0; pass < 2; pass++) {
        lz_project_out(sr, 1, w, n);
        for (int j = 0; j <= s; j++) {
          double d = lz_dot(V + (size_t) j * n, w, n);
          for (int i = 0; i < n; i++) w[i] -= d * V[(size_t) j * n + i];
          h[j] += d;
        }
      }
      norm = sqrt(lz_dot(w, w, n));
      s++;

      // Nothing new: the basis holds the eigenvectors exactly.
      int last = !(norm > 1e-14 * norm0) || norm < 1e-15;
      if (last) norm = 0;
      h[s] = norm;
      if (!last && s < m && s % DCA_CHECK) {
        for (int i = 0; i < n; i++) V[(size_t) s * n + i] = w[i] / norm;
        continue;
      }

      for (int j = 0; j < s; j++)
        for (int i = 0; i < s; i++) T[(size_t) j * s + i] = H[(size_t) j * ld + i];
      if (lz_gen_eigenvalues(T, s, wr, wi, ort)) { // # nocov start
        *ok = 0;
        vmaxset(vmax);
        return 0;
      } // # nocov end

      // A repeated real eigenvalue can come out as a pair that is
      // complex by rounding.
      theta = 0;
      for (int j = 0; j < s; j++)
        if (wr[j] > theta && fabs(wi[j]) <= 1e-7 * wr[j]) theta = wr[j];

      if (theta > 0) {
        hess_vector(H, ld, s, theta, y, T);
        double res = norm * fabs(y[s - 1]);
        if (res <= DCA_TOL * theta || res <= DCA_TOL_MIN || last) done = 1;
        else if (s == n - 1) done = res <= DCA_TOL_STALL * theta;
      }
      else if (last || s == n - 1) {
        vmaxset(vmax);
        return 0;
      }

      if (done || s == m) break;
      for (int i = 0; i < n; i++) V[(size_t) s * n + i] = w[i] / norm;
    }

    if (theta > 0) lz_combine(V, n, s, y, 1, v);
    // 40 vectors without a sign of a positive eigenvalue: go on from
    // the last. No table is known to do it.
    else memcpy(v, w, (size_t) n * sizeof(double)); // # nocov

    vmaxset(vmax);
    if (done) return theta;

    m *= 2;
    if (m > DCA_BASIS_MAX) m = DCA_BASIS_MAX;
    R_CheckUserInterrupt();
  }

  *ok = 0;          // # nocov
  return theta;     // # nocov
}



//======================================================
// Sample scores: the weighted means of their species'.
//======================================================
static void sample_scores(const double *u, double *y) {
  for (int i = 0; i < n; i++) {
    double s = 0;
    for (int e = pos[i]; e < pos[i + 1]; e++) s += val[e] * u[idx[e]];
    y[i] = s / (sr[i] * sr[i]);
  }
}


//======================================================
// Smooths z (length k) over segments: weights 1/4, 1/2 and
// 1/4, with the end segments repeated beyond the ends. Three
// passes, plus those that began with a segment at 0 (other
// than the first two: decorana()'s rule).
//======================================================
static void smooth(double *z, int k) {
  for (int passes = 0; passes < 3; ) {
    int gap = 0;
    for (int s = 2; s < k; s++) if (!(z[s] > 0)) gap = 1;
    double prev = z[0];
    for (int s = 0; s < k; s++) {
      double here = z[s];
      z[s] = (prev + 2 * here + (s + 1 < k ? z[s + 1] : here)) / 4;
      prev = here;
    }
    if (!gap) passes++;
  }
}


//======================================================
// The variance of the species' scores within samples, along
// an axis: disp[s], for each of k segments of the sample
// scores y. A sample's is the weighted variance about its
// score, for which 1 - (sum of squared proportions) corrects;
// both are added up over a segment's samples, each counting
// the same, and smoothed. Sets the scores' range.
//======================================================
static void dispersion(const double *u, const double *y, int k, double *disp, double *lo, double *len) {

  double num[64], den[64];
  double a = y[0], b = y[0];
  for (int i = 1; i < n; i++) {
    if (y[i] < a) a = y[i];
    if (y[i] > b) b = y[i];
  }
  *lo  = a;
  *len = b - a;

  for (int s = 0; s < k; s++) num[s] = den[s] = 0;
  for (int i = 0; i < n; i++) {
    double ri = sr[i] * sr[i], v = 0, q = 0;
    for (int e = pos[i]; e < pos[i + 1]; e++) {
      double f = val[e] / ri, d = u[idx[e]] - y[i];
      v += f * d * d;
      q += f * f;
    }
    // smooth() asks whether a segment's sum is 0, so a sample
    // of one species, or of several with the same score, has
    // exactly no variance, whatever rounding says.
    if (v < 1e-14) v = 0;
    int s   = segment(y[i], a, b - a, k);
    num[s] += v;
    den[s] += 1 - q > DCA_SINGLE ? 1 - q : DCA_SINGLE;
  }

  smooth(num, k);
  smooth(den, k);
  for (int s = 0; s < k; s++) disp[s] = num[s] / den[s];
}


// Shifts and scales the axis so that the samples start at 0
// and the mean variance within samples, over 20 segments, is 1.
static void rescale_linear(double *u, double *y) {
  double disp[DCA_LINEAR], lo, len, s = 0;
  dispersion(u, y, DCA_LINEAR, disp, &lo, &len);
  for (int i = 0; i < DCA_LINEAR; i++) s += disp[i];
  s = 1 / sqrt(s / DCA_LINEAR);
  for (int j = 0; j < p; j++) u[j] = (u[j] - lo) * s;
  sample_scores(u, y);
}


//======================================================
// Hill's nonlinear rescaling, n_cycles times: stretches
// the segments of the axis where the variance within samples
// is small and shrinks those where it is large, so that it
// is about 1 all along, and the axis is in units of the
// standard deviation of a species' turnover. There are five
// segments per unit of the axis's length, from 10 to 45.
// Species beyond the samples' ends move with the end segments.
//======================================================
static void dca_rescale(double *u, double *y, int n_cycles) {

  double disp[45], step[45], start[45], lo, len;

  rescale_linear(u, y);

  for (int cycle = 0; cycle < n_cycles; cycle++) {

    double hi = y[0];
    lo = y[0];
    for (int i = 1; i < n; i++) {
      if (y[i] < lo) lo = y[i];
      if (y[i] > hi) hi = y[i];
    }
    double want = floor(5 * (hi - lo) + DCA_TIE) + 1;
    int    k    = want < 10 ? 10 : want > 45 ? 45 : (int) want;

    dispersion(u, y, k, disp, &lo, &len);

    double w = len / k, at = 0;
    for (int s = 0; s < k; s++) {
      step[s]  = w / sqrt(disp[s] + 0.2 / len);
      start[s] = at;
      at      += step[s];
    }
    for (int j = 0; j < p; j++) {
      double x = (u[j] - lo) / w;
      int    s = x > 0 ? (x < k ? (int) x : k - 1) : 0;
      u[j] = start[s] + (x - s) * step[s];
    }
    sample_scores(u, y);
    rescale_linear(u, y);
  }
}



//======================================================
// R interface.
//
//   sexp_counts, sexp_margin   The table.
//   sexp_k                     Axes wanted, at most
//                              min(n, p) - 1.
//   sexp_segments              Segments for detrending.
//   sexp_rescales              Rescaling cycles; 0 for none.
//   sexp_downweight            Downweight rare species?
//
// Returns list(empty) when samples have no observations;
// else list(scores, loadings, eig, eig_final, origin, length,
// w, v, converged): m axes, fewer than asked for when no
// others are left; scores and species scores with their
// weighted mean at 0, which is `origin` from the first
// sample; the eigenvalues of the detrended averaging, and the
// ratio of the samples' to the species' dispersion on the
// finished axes; the gradients' lengths, NA where no sample
// has any variance within it (the axis is only a partition of
// the samples); sqrt(r); and the species' downweights.
//======================================================
SEXP C_dca(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_k, SEXP sexp_segments,
    SEXP sexp_rescales, SEXP sexp_downweight, SEXP sexp_n_threads ) {

  int k          = asInteger(sexp_k);
  int n_rescales = asInteger(sexp_rescales);
  int n_threads  = asInteger(sexp_n_threads);
  n_seg          = asInteger(sexp_segments);

  init_n_ptrs(10);

  int    *empty;
  double *down;
  double  total = cca_table_init_down(
    sexp_counts, sexp_margin, n_threads, &n, &p, &empty,
    asLogical(sexp_downweight) == TRUE, &down );

  if (total < 0) {
    int ne = 0;
    for (int i = 0; i < n; i++) ne += empty[i];
    SEXP rows = PROTECT(allocVector(INTSXP, ne));
    for (int i = 0, a = 0; i < n; i++) if (empty[i]) INTEGER(rows)[a++] = i + 1;
    const char *names[] = { "empty", "" };
    SEXP out = PROTECT(mkNamed(VECSXP, names));
    SET_VECTOR_ELT(out, 0, rows);
    UNPROTECT(2);
    return out;
  }

  sr = cca_sqrt_r();
  sc = cca_sqrt_c();
  cca_table_rows(&pos, &idx, &val);

  trends  = (trend_t *) R_alloc(k + 1, sizeof(trend_t));
  tr_num  = (double *)  R_alloc(n_seg + 4, sizeof(double));
  tr_mean = (double *)  R_alloc(n_seg + 4, sizeof(double));

  double *v  = (double *) R_alloc(n, sizeof(double));
  double *x  = (double *) R_alloc(n, sizeof(double));
  double *Y  = (double *) R_alloc((size_t) n * k + 1, sizeof(double));
  double *U  = (double *) R_alloc((size_t) p * k + 1, sizeof(double));
  double *st = (double *) R_alloc((size_t) 4 * k + 1, sizeof(double));

  int m = 0, converged = 1;

  // Correspondence analysis has min(n, p) - 1 axes.
  int q = 0;
  for (int j = 0; j < p; j++) q += sc[j] > 0;
  if (k > n - 1) k = n - 1;
  if (k > q - 1) k = q - 1;

  // Without any association, there is nothing to find.
  while (m < k && total > 1e-14) {

    int    ok;
    double theta = dca_axis(v, m, &ok);
    if (!ok) converged = 0; // # nocov
    if (!(theta > 1.5e-8 * (m ? st[0] : 1e-4))) break;

    // The species' scores, from the detrended samples'.
    double *y = Y + (size_t) m * n, *u = U + (size_t) m * p;
    for (int i = 0; i < n; i++) x[i] = v[i] / sr[i];
    detrend(x, m);
    for (int i = 0; i < n; i++) x[i] *= sr[i];
    cca_cross(x, 1, u);

    // The species furthest from the centre is on the positive
    // side: the gaps rule of smooth() isn't symmetric.
    double big = 0, var = 0, within = 0;
    for (int j = 0; j < p; j++) {
      if (fabs(u[j]) > big) big = fabs(u[j]);
      var += sc[j] * sc[j] * u[j] * u[j];
    }
    int at = 0;
    while (fabs(u[at]) < big * (1 - 1e-8)) at++;
    double sign = u[at] < 0 ? -1 : 1;

    // Hill's scaling: a mean variance within samples of 1.
    sample_scores(u, y);
    for (int i = 0; i < n; i++)
      for (int e = pos[i]; e < pos[i + 1]; e++) {
        double d = u[idx[e]] - y[i];
        within += val[e] * d * d;
      }

    // Samples in groups that share no species: there is no
    // variance within samples to scale by, and the unit is
    // the furthest species' score.
    int split = !(within > 1e-10 * var);
    for (int j = 0; j < p; j++) u[j] *= sign / (split ? big : sqrt(within));
    sample_scores(u, y);

    if (n_rescales > 0 && !split) dca_rescale(u, y, n_rescales);
    trend_init(trends + m, y);

    // To the weighted mean, the origin; and the dispersions.
    double lo = y[0], hi = y[0], mean = 0, vy = 0, vu = 0;
    for (int i = 0; i < n; i++) {
      if (y[i] < lo) lo = y[i];
      if (y[i] > hi) hi = y[i];
      mean += sr[i] * sr[i] * y[i];
    }
    for (int i = 0; i < n; i++) {
      y[i] -= mean;
      vy += sr[i] * sr[i] * y[i] * y[i];
    }
    for (int j = 0; j < p; j++) {
      u[j] = sc[j] > 0 ? u[j] - mean : 0;
      vu += sc[j] * sc[j] * u[j] * u[j];
    }

    st[(size_t) 4 * m]     = theta;
    st[(size_t) 4 * m + 1] = vy / vu;
    st[(size_t) 4 * m + 2] = mean - lo;
    st[(size_t) 4 * m + 3] = split ? NA_REAL : hi - lo;
    m++;
  }

  const char *names[] = {
    "scores", "loadings", "eig", "eig_final", "origin", "length", "w", "v",
    "converged", "" };
  SEXP out = PROTECT(mkNamed(VECSXP, names));

  SET_VECTOR_ELT(out, 0, allocMatrix(REALSXP, n, m));
  SET_VECTOR_ELT(out, 1, allocMatrix(REALSXP, p, m));
  memcpy(REAL(VECTOR_ELT(out, 0)), Y, (size_t) n * m * sizeof(double));
  memcpy(REAL(VECTOR_ELT(out, 1)), U, (size_t) p * m * sizeof(double));
  for (int l = 0; l < 4; l++) {
    SET_VECTOR_ELT(out, 2 + l, allocVector(REALSXP, m));
    for (int j = 0; j < m; j++) REAL(VECTOR_ELT(out, 2 + l))[j] = st[(size_t) 4 * j + l];
  }
  SET_VECTOR_ELT(out, 6, allocVector(REALSXP, n));
  memcpy(REAL(VECTOR_ELT(out, 6)), sr, (size_t) n * sizeof(double));
  if (down) {
    SET_VECTOR_ELT(out, 7, allocVector(REALSXP, p));
    memcpy(REAL(VECTOR_ELT(out, 7)), down, (size_t) p * sizeof(double));
  }
  SET_VECTOR_ELT(out, 8, ScalarLogical(converged));

  UNPROTECT(1);
  return out;
}

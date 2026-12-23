// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// alpha_clme(): order-restricted tests of the levels' means of a linear
// (mixed) model, by the method of Farnan, Ivanova & Peddada (2014) and
// Jelsema & Peddada (2016), as the R package CLME 2.0-13 computes it.
// Written clean room: from the papers (Algorithm A.1 and A.2 of Farnan et
// al.'s Appendix S1), CLME's help pages and CLME's outputs; CLME (GPL-3)
// was run, never read. plans/clme.md has the evidence for each choice.
//
// The model, per metric (its finite values): y = X1 theta1 + X2 theta2 +
// U xi + e, X1 an indicator column per level of the term (no intercept),
// X2 the covariates, U a random intercept per subject (or none), Var(xi) =
// tau^2 I, Var(e) = diag(sigma^2_g), one variance per group g (one group,
// or one per level of the term). Psi = tau^2 U U' + Sigma is
// block-diagonal by subject, so Psi^-1 v is computed a subject at a time
// (Sherman-Morrison), never as an n x n matrix.
//
// Algorithm A.1's iteration, from theta = OLS, sigma^2_g = RSS_g / n_g and
// tau^2 = I-MINQUE's, with r = y - X theta:
//
//   sigma^2_g += sigma^4_g / n_g tr[(Psi^-1 r r' Psi^-1 - Psi^-1)_gg],
//   tau^2     += tau^4 / Q tr[U'(Psi^-1 r r' Psi^-1 - Psi^-1) U],
//   theta2    += (X2' Sigma^-1 X2)^-1 X2' Psi^-1 r,
//   theta1     = the projection of theta1 + (X1' Sigma^-1 X1)^-1 X1'
//                Psi^-1 r onto the pattern's cone, in the metric
//                diag(X1' Psi^-1 X1).
//
// alpha_clme() computes the point where it stops changing. CLME's rule
// stops it earlier: when mean(|theta - theta_old| / theta_old) < 1e-4 with
// the old values signed, so that a negative coefficient can stop it after
// one step (the owner's decision of 2026-12-22: don't reproduce that).
// Repeating the step takes hundreds of iterations, and does not end when
// tau^2 goes to 0, so the limit is computed directly:
//
//   cl_exact()  Without a random effect: the constrained least squares fit,
//               by the QP, sigma^2_g = RSS_g / n_g (several groups:
//               weighted by 1 / sigma^2_g, repeated to convergence).
//   cl_mixed()  With one: in turn, theta given the variances (cl_theta():
//               the levels' sets that the projection pools, then the
//               linear equations of those sets; with several residual
//               variances, cl_gls(), below) and the variances given
//               theta (cl_var(): the updates' fixed point is the maximum
//               of the likelihood, by Fisher scoring, tau^2 >= 0).
//
// With a random effect and a residual variance per level, the projection in
// the diagonal metric is not sound: the iteration's equations for a pooled
// set can be singular, and the iteration (CLME's too) can run away. There
// the paper's alternative to it is used, equation (A5): theta minimises (y -
// X theta)' Psi^-1 (y - X theta) subject to the pattern, which is the same
// where no levels are pooled, and without a random effect.
//
// Results: cov = (X' Psi^-1 X)^-1 and the null estimate (theta1 all equal
// to its weighted mean, weights diag(X1' Psi^-1 X1)); LRT-type T = 2 d' cov
// d, d = theta - theta0; Williams-type W = (theta_b - theta_a) /
// se(theta_b - theta_a) per contrast.
//
// I-MINQUE (Rao 1972): phi = (tau^2, sigma^2_g), from (1, OLS RSS_g / n_g),
// solving S phi = z with R = W^-1 - W^-1 X (X' W^-1 X)^-1 X' W^-1, S_ij =
// tr(R F_i R F_j), z_i = y' R F_i R y, F = U U' and D_g; values below
// sqrt(DBL_EPSILON) are raised to it; it stops, as CLME's, when
// mean(|phi - phi_old| / phi_old) < 1e-4.
//
// The bootstrap (Algorithm A.2): the residuals PA = y - X b of the
// unconstrained (generalised least squares) fit at tau^2 = MINQUE's and
// sigma^2_g = OLS RSS_g / n_g, the predicted random effects xi = tau^2
// U' Psi^-1 PA, each standardised by its sample standard deviation
// (the residuals within their variance group), resampled with replacement
// (the residuals pooled), rescaled by sqrt(tau^2) and sqrt(sigma^2_g) of
// those same fits, added to X theta0. Each sample is refitted, starting
// at the observed MINQUE tau^2. Every (metric, sample) has its own PCG
// stream, so results are the same for any number of threads.
//======================================================================

#include "mieco.h"
#include <float.h>   // DBL_EPSILON


//======================================================
// One metric's design: its rows (finite values), the
// model matrix, the subjects present.
//======================================================
typedef struct {
  int     ok;             // fitted
  int     n, Q;           // rows; subjects present (0: no random effect)
  int    *row;            // n: rows of the full data
  int    *lev, *vg, *sub; // n: level, variance group, subject (0-based)
  int    *sord, *sstart;  // rows by subject: sord[sstart[s] .. sstart[s+1]-1]
  int    *nv;             // kv: rows per variance group
  double *X;              // n x P
  double *XtXi;           // P x P: (X'X)^-1
  double *y;              // n
  // From the observed fit, for the bootstrap.
  double  tau_mq;         // MINQUE tau^2
  double *s0;             // kv: OLS RSS_g / n_g
  double *mu0;            // n: X theta0
  double *nu;             // n: standardised residuals
  double *delta;          // Q: standardised random effects
} cl_metric;

typedef struct {
  int           r, b;     // constraints; Williams contrasts
  const int    *A, *B;    // r x 2, b x 2 (column-major): lesser, greater
  double       *C;        // r x K: the constraints as rows of C x >= 0
} cl_pattern;

static int64_t     cl_from, cl_to;   // the bootstrap tasks of this round
static int         cl_K, cl_P, cl_p2, cl_kv, cl_M, cl_nfull, cl_npat, cl_rmax, cl_stat, cl_B;
static uint64_t    cl_seed;
static const double *cl_Yfull, *cl_X2full;
static const int   *cl_levfull, *cl_subfull, *cl_vgfull, *cl_index, *cl_valid;
static cl_metric   *cl_met;
static cl_pattern  *cl_pat;
static double      *cl_scr;
static size_t       cl_scr_len;
static int         *cl_iscr;
static size_t       cl_iscr_len;

// Outputs.
static double *o_theta, *o_unc, *o_null, *o_se, *o_ssq, *o_tsq, *o_mq, *o_stat, *o_wind, *o_bstat, *o_bind;
static int    *o_iter, *o_win;


//======================================================
// Small dense helpers (column-major).
//======================================================

// Cholesky factor (lower) of the k x k matrix A; 0 if not positive
// definite.
static int cl_chol (const double *A, int k, double *L) {
  for (int i = 0; i < k * k; i++) L[i] = 0;
  for (int j = 0; j < k; j++) {
    double s = A[j + j * k];
    for (int m = 0; m < j; m++) s -= L[j + m * k] * L[j + m * k];
    if (!(s > 0)) return 0;
    double d = sqrt(s);
    L[j + j * k] = d;
    for (int i = j + 1; i < k; i++) {
      double t = A[i + j * k];
      for (int m = 0; m < j; m++) t -= L[i + m * k] * L[j + m * k];
      L[i + j * k] = t / d;
    }
  }
  return 1;
}

// The inverse of A (k x k, positive definite) into out; 0 if it fails.
// w: k k + k doubles.
static int cl_inv (const double *A, int k, double *out, double *w) {
  double *L = w, *v = w + k * k;
  if (!cl_chol(A, k, L)) return 0;
  for (int c = 0; c < k; c++) {
    for (int i = 0; i < k; i++) {
      double t = (i == c) ? 1 : 0;
      for (int m = 0; m < i; m++) t -= L[i + m * k] * v[m];
      v[i] = t / L[i + i * k];
    }
    for (int i = k - 1; i >= 0; i--) {
      double t = v[i];
      for (int m = i + 1; m < k; m++) t -= L[m + i * k] * out[m + c * k];
      out[i + c * k] = t / L[i + i * k];
    }
  }
  return 1;
}


//======================================================
// Psi = tau2 U U' + diag(ssq[vg]): Psi^-1 v and X' Psi^-1 X, a subject at a time. Without a random
// effect (Q == 0) Psi is diagonal.
//======================================================
static void psi_solve (const cl_metric *m, const double *ssq, double tau2, const double *v, double *out) {
  if (m->Q == 0) {
    for (int i = 0; i < m->n; i++) out[i] = v[i] / ssq[m->vg[i]];
    return;
  }
  for (int s = 0; s < m->Q; s++) {
    double S = 0, a = 0;
    for (int e = m->sstart[s]; e < m->sstart[s + 1]; e++) {
      int i = m->sord[e];
      double d = ssq[m->vg[i]];
      S += 1 / d; a += v[i] / d;
    }
    double c = tau2 / (1 + tau2 * S);
    for (int e = m->sstart[s]; e < m->sstart[s + 1]; e++) {
      int i = m->sord[e];
      out[i] = (v[i] - c * a) / ssq[m->vg[i]];
    }
  }
}

// X' Psi^-1 X (P x P). w: P doubles.
static void psi_xtx (const cl_metric *m, const double *ssq, double tau2, double *out, double *w) {
  int P = cl_P, n = m->n;
  const double *X = m->X;
  for (int i = 0; i < P * P; i++) out[i] = 0;
  for (int i = 0; i < n; i++) {
    double d = 1 / ssq[m->vg[i]];
    for (int a = 0; a < P; a++) {
      double xa = X[i + (size_t) a * n] * d;
      if (xa == 0) continue;
      for (int b = 0; b <= a; b++) out[a + b * P] += xa * X[i + (size_t) b * n];
    }
  }
  if (m->Q > 0) {
    for (int s = 0; s < m->Q; s++) {
      double S = 0;
      for (int a = 0; a < P; a++) w[a] = 0;
      for (int e = m->sstart[s]; e < m->sstart[s + 1]; e++) {
        int i = m->sord[e];
        double d = 1 / ssq[m->vg[i]];
        S += d;
        for (int a = 0; a < P; a++) w[a] += X[i + (size_t) a * n] * d;
      }
      double c = tau2 / (1 + tau2 * S);
      for (int a = 0; a < P; a++)
        for (int b = 0; b <= a; b++) out[a + b * P] -= c * w[a] * w[b];
    }
  }
  for (int a = 0; a < P; a++)
    for (int b = a + 1; b < P; b++) out[a + b * P] = out[b + a * P];
}

static void xt_vec (const cl_metric *m, const double *v, double *out) {
  for (int a = 0; a < cl_P; a++) {
    const double *x = m->X + (size_t) a * m->n;
    double s = 0;
    for (int i = 0; i < m->n; i++) s += x[i] * v[i];
    out[a] = s;
  }
}

static void x_vec (const cl_metric *m, const double *b, double *out) {
  for (int i = 0; i < m->n; i++) out[i] = 0;
  for (int a = 0; a < cl_P; a++) {
    const double *x = m->X + (size_t) a * m->n;
    if (b[a] == 0) continue;
    for (int i = 0; i < m->n; i++) out[i] += x[i] * b[a];
  }
}


//======================================================
// The weighted projection of t (K) onto the pattern's
// cone, { theta_B >= theta_A for each row }, in the
// metric diag(wt): the active-set QP, then each set of
// levels joined by constraints that hold with equality
// set to its weighted mean of t, which is the exact
// solution (an isotonic regression's level sets), so
// pooled levels are exactly equal.
// w: K K * 2 + K + qp_wlen(r, K) doubles; iw: 2 r + K ints.
//======================================================
static int cl_find (int *par, int i) {
  while (par[i] != i) { par[i] = par[par[i]]; i = par[i]; }
  return i;
}

// The sets of levels (par: a union-find forest) that constraints join
// whose two levels are within `tol` of each other in x.
static void cl_sets (const cl_pattern *pt, const double *x, double tol, int *par) {
  int r = pt->r;
  for (int j = 0; j < cl_K; j++) par[j] = j;
  for (int i = 0; i < r; i++) {
    int a = pt->A[i], b = pt->A[i + r];
    if (fabs(x[b] - x[a]) <= tol) {
      int ra = cl_find(par, a), rb = cl_find(par, b);
      if (ra != rb) par[ra] = rb;
    }
  }
}

static int cl_iso (const cl_pattern *pt, const double *t, const double *wt, double *x, double *w, int *iw) {
  int K = cl_K, r = pt->r;
  double *G = w, *Gi = G + K * K, *c = Gi + K * K, *qw = c + K;
  for (int i = 0; i < K * K; i++) { G[i] = 0; Gi[i] = 0; }
  double big = 0;
  for (int j = 0; j < K; j++) {
    G[j + j * K] = wt[j]; Gi[j + j * K] = 1 / wt[j]; c[j] = -wt[j] * t[j];
    if (fabs(t[j]) > big) big = fabs(t[j]);
  }
  if (!qp_solve(G, Gi, c, pt->C, r, K, x, qw, iw)) return 0;  // # nocov: the cone's projection always converges

  int *par = iw + 2 * r;
  cl_sets(pt, x, 1e-10 * big, par);
  double *sw = G, *st = Gi;   // reused: K each
  for (int j = 0; j < K; j++) { sw[j] = 0; st[j] = 0; }
  for (int j = 0; j < K; j++) {
    int q = cl_find(par, j);
    sw[q] += wt[j]; st[q] += wt[j] * t[j];
  }
  for (int j = 0; j < K; j++) {
    int q = cl_find(par, j);
    x[j] = st[q] / sw[q];
  }
  return 1;
}


// The null estimate: theta1's weighted mean in every level (exactly
// theta1 when all its levels are pooled), the covariates as fitted.
static void cl_null (const double *theta, const double *wt, double *null) {
  int K = cl_K, pooled = 1;
  for (int a = 0; a < cl_P; a++) null[a] = theta[a];
  for (int j = 1; j < K; j++) if (theta[j] != theta[0]) pooled = 0;
  if (pooled) return;
  double sw = 0, st = 0;
  for (int j = 0; j < K; j++) { sw += wt[j]; st += wt[j] * theta[j]; }
  for (int j = 0; j < K; j++) null[j] = st / sw;
}


//======================================================
// One constrained fit: y, the pattern, the starting tau^2
// (MINQUE's). Returns 1, with theta, theta0 (null), cov,
// unconstrained estimate (unc, at the same Psi), ssq (kv),
// tau2, the iterations; 0 if a step failed.
//======================================================
#define CL_EPS   1e-4      // I-MINQUE's
#define CL_ITERS 500
#define CL_TOL   1e-12     // the relative change of theta at convergence
#define CL_EXACT_ITERS 5000
#define CL_STILL 1e-9      // a change this small that has stopped shrinking
#define CL_STALL 50        // or growing for this many iterations is rounding
#define CL_FLOOR 1e-6      // the smallest share of the overall residual variance

// Whether theta has converged: its change `ch` is within CL_TOL of its
// size `sc`, or is small and no longer shrinks (rounding). A group that the
// covariates can fit exactly has its variance at the floor, a millionth of
// the others', and theta then moves by rounding of about 1e-11 for ever.
// best, stall: the smallest change so far, and the iterations since; start
// them at R_PosInf and 0. (A change that has grown since is no rounding: the
// iteration is leaving a flat stretch or a saddle point.)
static int cl_done (double ch, double sc, double *best, int *stall) {
  if (ch <= CL_TOL * sc) return 1;
  if (ch < *best) { *best = ch; *stall = 0; }
  else (*stall)++;
  return ch <= CL_STILL * sc && *stall >= CL_STALL && ch <= 10 * *best;
}

// theta given the variances, as the constrained generalised least squares
// fit (equation A5 of Farnan et al.): the minimum of theta' M theta - 2 h'
// theta subject to the pattern, M = X' Psi^-1 X and h = X' Psi^-1 y, by the
// active-set QP, then an exact refit with each set of pooled levels as one
// column. unc: the unconstrained one. w: cl_gls_wlen() doubles; iw: 2 r +
// 2 K ints.
static size_t cl_gls_wlen (void) {
  size_t P = cl_P;
  return 2 * P + 3 * P * P + (size_t) cl_rmax * P + (size_t) qp_wlen(cl_rmax, cl_P) + P * P + P;
}

static int cl_gls (const cl_pattern *pt, const double *M, const double *h,
                   double *theta, double *unc, double *w, int *iw) {
  int P = cl_P, K = cl_K, p2 = cl_p2, r = pt->r;
  double *c   = w;               // P
  double *b   = c + P;           // P
  double *Mi  = b + P;           // P P
  double *R   = Mi + P * P;      // P P: the pooled model's
  double *Ri  = R + P * P;       // P P
  double *C   = Ri + P * P;      // r P: the constraints, over all of theta
  double *tmp = C + r * P;       // qp_wlen(r, P), or P P + P
  int    *par = iw + 2 * r;      // K
  int    *col = par + K;         // K: each level's column in the pooled model

  for (int i = 0; i < r * P; i++) C[i] = (i < r * K) ? pt->C[i] : 0;
  if (!cl_inv(M, P, Mi, tmp)) return 0;  // # nocov: X has full rank (checked in R)
  double big = 0;
  for (int a = 0; a < P; a++) {
    c[a] = -h[a];
    double s = 0;
    for (int q = 0; q < P; q++) s += Mi[a + q * P] * h[q];
    unc[a] = s;
    if (a < K && fabs(s) > big) big = fabs(s);
  }
  if (!qp_solve(M, Mi, c, C, r, P, theta, tmp, iw)) return 0;  // # nocov: a convex QP over a cone, always feasible

  cl_sets(pt, theta, 1e-9 * big, par);
  int nb = 0;
  for (int j = 0; j < K; j++) if (cl_find(par, j) == j) col[j] = nb++;
  int p = nb + p2;
  #define CL_COL(a) ((a) < K ? col[cl_find(par, (a))] : nb + (a) - K)
  for (int i = 0; i < p * p; i++) R[i] = 0;
  for (int i = 0; i < p; i++) c[i] = 0;
  for (int a = 0; a < P; a++) {
    c[CL_COL(a)] += h[a];
    for (int q = 0; q < P; q++) R[CL_COL(a) + CL_COL(q) * p] += M[a + q * P];
  }
  if (!cl_inv(R, p, Ri, tmp)) return 0;  // # nocov
  for (int i = 0; i < p; i++) {
    double s = 0;
    for (int q = 0; q < p; q++) s += Ri[i + q * p] * c[q];
    b[i] = s;
  }
  for (int a = 0; a < P; a++) theta[a] = b[CL_COL(a)];
  #undef CL_COL
  return 1;
}

// The fit without a random effect: theta minimises the residual sum of
// squares, weighted by 1 / sigma^2_g, subject to the pattern; with several
// variance groups, repeated with sigma^2_g = RSS_g / n_g until theta stays
// the same. On entry ssq holds the OLS fit's; on return the constrained
// fit's.
static int cl_exact (
    const cl_metric *m, const double *y, const cl_pattern *pt,
    double *theta, double *null, double *cov, double *unc, double *ssq,
    int *iters, double *w, int *iw ) {

  int n = m->n, P = cl_P, K = cl_K, kv = cl_kv;
  double *u   = w;               // n
  double *old = u + n;           // P
  double *t   = old + P;         // P: X' Sigma^-1 y
  double *Mx  = t + P;           // P P
  double *c   = Mx + P * P;      // K
  double *tmp = c + K;           // cl_gls_wlen()

  double all = 0;
  for (int g = 0; g < kv; g++) all += ssq[g] * m->nv[g] / n;
  double best = R_PosInf;
  int it, stall = 0;
  for (it = 1; it <= CL_EXACT_ITERS; it++) {

    // One group: its variance does not change theta.
    double one = 1;
    const double *sg = (kv == 1) ? &one : ssq;
    for (int a = 0; a < P; a++) old[a] = theta[a];
    psi_xtx(m, sg, 0, Mx, tmp);
    psi_solve(m, sg, 0, y, u);
    xt_vec(m, u, t);
    if (!cl_gls(pt, Mx, t, theta, unc, tmp, iw)) return 0;  // # nocov

    x_vec(m, theta, u);
    for (int g = 0; g < kv; g++) ssq[g] = 0;
    for (int i = 0; i < n; i++) { double e = y[i] - u[i]; ssq[m->vg[i]] += e * e; }
    for (int g = 0; g < kv; g++) {
      ssq[g] /= m->nv[g];
      if (kv > 1 && !(ssq[g] > CL_FLOOR * all)) ssq[g] = CL_FLOOR * all;
    }
    if (kv == 1) break;
    double ch = 0, sc = 0;
    for (int a = 0; a < P; a++) { ch += fabs(theta[a] - old[a]); sc += fabs(theta[a]); }
    if (cl_done(ch, sc, &best, &stall)) break;
  }
  *iters = it > CL_EXACT_ITERS ? CL_EXACT_ITERS : it;

  // The covariance and the null estimate's weights (n_j / sigma^2_j) at
  // the constrained fit's variances; the unconstrained estimate likewise.
  psi_xtx(m, ssq, 0, Mx, tmp);
  if (!cl_inv(Mx, P, cov, tmp)) return 0;  // # nocov
  if (kv > 1) {
    psi_solve(m, ssq, 0, y, u);
    xt_vec(m, u, t);
    for (int a = 0; a < P; a++) {
      double s = 0;
      for (int q = 0; q < P; q++) s += cov[a + q * P] * t[q];
      unc[a] = s;
    }
  }
  for (int j = 0; j < K; j++) c[j] = Mx[j + j * P];
  cl_null(theta, c, null);
  return 1;
}

// Solve the k x k system A x = b (A, b overwritten) by Gaussian elimination
// with partial pivoting; 0 if singular.
static int cl_solve (double *A, double *b, int k) {
  for (int c = 0; c < k; c++) {
    int piv = c;
    for (int r = c + 1; r < k; r++) if (fabs(A[r + c * k]) > fabs(A[piv + c * k])) piv = r;
    if (A[piv + c * k] == 0) return 0;  // # nocov: a principal block of a positive definite matrix, rows scaled
    for (int j = 0; j < k; j++) { double t = A[c + j * k]; A[c + j * k] = A[piv + j * k]; A[piv + j * k] = t; }
    double t = b[c]; b[c] = b[piv]; b[piv] = t;
    for (int r = c + 1; r < k; r++) {
      double f = A[r + c * k] / A[c + c * k];
      for (int j = c; j < k; j++) A[r + j * k] -= f * A[c + j * k];
      b[r] -= f * b[c];
    }
  }
  for (int i = k - 1; i >= 0; i--) {
    for (int j = i + 1; j < k; j++) b[i] -= A[i + j * k] * b[j];
    b[i] /= A[i + i * k];
  }
  return 1;
}


//======================================================
// theta given the variances: the fixed point of the
// iteration's theta updates. With M = X' Psi^-1 X, h =
// X' Psi^-1 y and S_j the sum of 1 / sigma^2 over level j,
// one step is theta1 -> the projection of theta1 +
// (h - M theta)_j / S_j in the metric M_jj, theta2 solving
// its own equations. At the fixed point each pooled set of
// levels B has sum_B (M_jj / S_j) (h - M theta)_j = 0. So:
// take a step, solve the equations of the sets it pools,
// and accept them once a further step stays there. w:
// 2 P P + 3 P + 2 K + max(cl_inv(P), cl_iso()) doubles.
//======================================================
static int cl_theta (const cl_pattern *pt, const double *M, const double *h, const double *S,
                     double *theta, double *w, int *iw) {
  int P = cl_P, K = cl_K, p2 = cl_p2;
  double *D  = w;                // K
  double *t  = D + K;            // K
  double *x  = t + K;            // P
  double *b  = x + P;            // P
  double *R  = b + P;            // P P
  double *Mi = R + P * P;        // P P: (M22)^-1
  double *tmp = Mi + P * P;
  int *par = iw + 2 * pt->r, *col = par + K;

  for (int j = 0; j < K; j++) D[j] = M[j + j * P];
  if (p2 > 0) {
    for (int a = 0; a < p2; a++) for (int q = 0; q < p2; q++) R[a + q * p2] = M[(K + a) + (K + q) * P];
    if (!cl_inv(R, p2, Mi, tmp)) return 0;  // # nocov: X has full rank (checked in R)
  }

  for (int it = 0; it < CL_EXACT_ITERS; it++) {

    // One step from theta1 (theta2 at its solution for it).
    for (int a = 0; a < p2; a++) {
      double s = h[K + a];
      for (int j = 0; j < K; j++) s -= M[(K + a) + j * P] * theta[j];
      b[a] = s;
    }
    for (int a = 0; a < p2; a++) {
      double s = 0;
      for (int q = 0; q < p2; q++) s += Mi[a + q * p2] * b[q];
      theta[K + a] = s;
    }
    double big = 0, move = 0;
    for (int j = 0; j < K; j++) {
      double g = h[j];
      for (int q = 0; q < P; q++) g -= M[j + q * P] * theta[q];
      t[j] = theta[j] + g / S[j];
    }
    if (!cl_iso(pt, t, D, x, tmp, iw)) return 0;  // # nocov
    for (int j = 0; j < K; j++) {
      if (fabs(x[j]) > big) big = fabs(x[j]);
      if (fabs(x[j] - theta[j]) > move) move = fabs(x[j] - theta[j]);
      theta[j] = x[j];
    }
    if (move <= CL_TOL * big) return 1;

    // The equations of the sets the step pooled (for the first 50
    // steps; plain steps after that, should the sets alternate).
    if (it >= 50) continue;  // # nocov: not seen
    int nb = 0;
    for (int j = 0; j < K; j++) if (cl_find(par, j) == j) col[j] = nb++;
    int p = nb + p2;
    #define CL_COL(a) ((a) < K ? col[cl_find(par, (a))] : nb + (a) - K)
    for (int i = 0; i < p * p; i++) R[i] = 0;
    for (int i = 0; i < p; i++) b[i] = 0;
    for (int a = 0; a < P; a++) {
      double wa = (a < K) ? D[a] / S[a] : 1;
      b[CL_COL(a)] += wa * h[a];
      for (int q = 0; q < P; q++) R[CL_COL(a) + CL_COL(q) * p] += wa * M[a + q * P];
    }
    if (!cl_solve(R, b, p)) continue;  // # nocov
    for (int j = 0; j < K; j++) x[j] = b[CL_COL(j)];
    #undef CL_COL
    int ok = 1;
    for (int i = 0; i < pt->r; i++) if (x[pt->A[i + pt->r]] < x[pt->A[i]]) ok = 0;
    if (ok) for (int j = 0; j < K; j++) theta[j] = x[j];
  }
  return 1;  // # nocov
}


//======================================================
// The variances given the residuals r: phi = (tau^2,
// sigma^2_g), the maximum of the likelihood (where the
// iteration's variance updates stop changing), by projected
// Fisher scoring from the values given: tau^2 >= 0, sigma^2_g
// >= floor. N: the count of each subject's rows in each group
// (Q x kv). w: Q kv + 3 c c + 6 c, c = 1 + kv.
//======================================================

// -2 log-likelihood, up to a constant. The residual part is summed as
// sum_i r_i (r_i - k_s) / sigma^2, k_s the subject's predicted effect.
static double cl_loglik (const cl_metric *m, const double *r, const double *phi, const double *N) {
  int Q = m->Q, kv = cl_kv;
  double v = 0;
  for (int g = 0; g < kv; g++) v += m->nv[g] * log(phi[1 + g]);
  for (int s = 0; s < Q; s++) {
    double S = 0, a = 0;
    for (int g = 0; g < kv; g++) S += N[s + g * Q] / phi[1 + g];
    for (int e = m->sstart[s]; e < m->sstart[s + 1]; e++) { int i = m->sord[e]; a += r[i] / phi[1 + m->vg[i]]; }
    double k = phi[0] * a / (1 + phi[0] * S);
    v += log1p(phi[0] * S);
    for (int e = m->sstart[s]; e < m->sstart[s + 1]; e++) {
      int i = m->sord[e];
      v += r[i] * (r[i] - k) / phi[1 + m->vg[i]];
    }
  }
  return v;
}

static int cl_var (const cl_metric *m, const double *r, double floor, double *phi, double *w) {
  int Q = m->Q, kv = cl_kv, c = 1 + kv;
  double *N   = w;                      // Q kv
  double *I   = N + (size_t) Q * kv;    // c c
  double *Ii  = I + c * c;              // c c
  double *sc  = Ii + c * c;             // c: the score
  double *nw  = sc + c;                 // c
  double *d   = nw + c;                 // c
  double *lo  = d + c;                  // c: the bounds
  double *prev = lo + c;                // c
  double *tmp = prev + c;               // c c + c

  for (int i = 0; i < Q * kv; i++) N[i] = 0;
  for (int i = 0; i < m->n; i++) N[m->sub[i] + m->vg[i] * Q] += 1;
  for (int i = 0; i < c; i++) { lo[i] = (i == 0) ? 0 : floor; prev[i] = 0; }

  // Near the maximum the likelihood is flat to rounding, and scoring can
  // overshoot there: when the score points back against the last move
  // (`prev`) and the moves hardly get smaller, they are halved (`damp`).
  double ll = cl_loglik(m, r, phi, N), damp = 1, last = R_PosInf;
  for (int it = 0; it < CL_ITERS; it++) {

    // Twice the score, z_i = r' Psi^-1 F_i Psi^-1 r - tr(Psi^-1
    // F_i), and the expected information, I_ij = tr(Psi^-1 F_i
    // Psi^-1 F_j).
    for (int i = 0; i < c * c; i++) I[i] = 0;
    sc[0] = 0;
    for (int g = 0; g < kv; g++) sc[1 + g] = 0;
    for (int s = 0; s < Q; s++) {
      double S = 0, a = 0;
      for (int g = 0; g < kv; g++) S += N[s + g * Q] / phi[1 + g];
      for (int e = m->sstart[s]; e < m->sstart[s + 1]; e++) { int i = m->sord[e]; a += r[i] / phi[1 + m->vg[i]]; }
      double e1 = 1 / (1 + phi[0] * S), k = phi[0] * a * e1;
      sc[0] += a * a * e1 * e1 - S * e1;
      I[0]  += S * S * e1 * e1;
      for (int e = m->sstart[s]; e < m->sstart[s + 1]; e++) {
        int i = m->sord[e];
        double u = (r[i] - k) / phi[1 + m->vg[i]];
        sc[1 + m->vg[i]] += u * u;
      }
      for (int g = 0; g < kv; g++) {
        // q: the subject's sum over group g of a row of Psi^-1
        // against phi_g: c_s / sigma^2_g, at most 1 / n.
        double ng = N[s + g * Q], v = phi[1 + g], q = phi[0] * e1 / v;
        sc[1 + g] -= ng * (1 - q) / v;
        I[1 + g]  += ng * e1 * e1 / (v * v);
        I[(1 + g) * (c + 1)] += ng * (1 - 2 * q) / (v * v);
        for (int l = 0; l < kv; l++) {
          double vl = phi[1 + l];
          I[(1 + g) + (1 + l) * c] += q * (phi[0] * e1 / vl) * ng * N[s + l * Q] / (v * vl);
        }
      }
    }
    for (int g = 0; g < kv; g++) I[(1 + g) * c] = I[1 + g];

    double back = 0;
    for (int i = 0; i < c; i++) back += sc[i] * prev[i];

    // The step d = I^-1 sc of the variances that are free: not
    // those at their bound that the score, or the step, would
    // take below it. (Solved scaled, sigma^2_g differing in size.)
    for (int i = 0; i < c; i++) nw[i] = (phi[i] <= lo[i] && sc[i] <= 0) ? 0 : 1;   // free
    for (int again = 1; again; ) {
      again = 0;
      for (int i = 0; i < c; i++)
        for (int q = 0; q < c; q++)
          Ii[i + q * c] = (nw[i] && nw[q]) ? I[i + q * c] / sqrt(I[i * (c + 1)] * I[q * (c + 1)]) : (i == q);
      double *V = d;   // the scaled inverse goes to Ii through tmp
      if (!cl_chol(Ii, c, tmp)) return 0;  // # nocov: the components can be told apart (checked in R)
      for (int i = 0; i < c; i++) {
        double t = nw[i] ? sc[i] / sqrt(I[i * (c + 1)]) : 0;
        for (int q = 0; q < i; q++) t -= tmp[i + q * c] * V[q];
        V[i] = t / tmp[i * (c + 1)];
      }
      for (int i = c - 1; i >= 0; i--) {
        double t = V[i];
        for (int q = i + 1; q < c; q++) t -= tmp[q + i * c] * V[q];
        V[i] = t / tmp[i * (c + 1)];
      }
      for (int i = 0; i < c; i++) d[i] = nw[i] ? V[i] / sqrt(I[i * (c + 1)]) : 0;
      for (int i = 0; i < c; i++) if (nw[i] && phi[i] <= lo[i] && d[i] < 0) { nw[i] = 0; again = 1; }
    }

    // Shortened, within the bounds, until the likelihood is no
    // lower (to rounding); a residual variance falls by at most
    // 90% at a time.
    double size = 0, move = 0, al = damp;
    int up = 0;
    for (int half = 0; half < 40 && !up; half++, al /= 2) {
      size = move = 0;
      for (int i = 0; i < c; i++) {
        nw[i] = phi[i] + al * d[i];
        if (i > 0 && nw[i] < 0.1 * phi[i]) nw[i] = 0.1 * phi[i];
        if (nw[i] < lo[i]) nw[i] = lo[i];
        size += phi[i]; move += fabs(nw[i] - phi[i]);
      }
      double ln = cl_loglik(m, r, nw, N);
      up = ln <= ll + 1e-13 * (fabs(ll) + m->n);
      if (up) ll = ln;
    }
    if (!up) break;  // # nocov: at the maximum already, to rounding
    for (int i = 0; i < c; i++) { prev[i] = nw[i] - phi[i]; phi[i] = nw[i]; }
    if (move <= 1e-14 * size) break;
    if (back < 0 && move > 0.5 * last) damp /= 2;
    last = move;
  }
  return 1;
}


// The fit with a random effect (see the top). phi's start: tau0 and the
// OLS fit's residual variances (ssq); theta's: OLS.
static int cl_mixed (
    const cl_metric *m, const double *y, const cl_pattern *pt, double tau0, double floor,
    double *theta, double *null, double *cov, double *unc, double *ssq, double *tau2_out,
    int *iters, double *w, int *iw ) {

  int n = m->n, P = cl_P, K = cl_K, kv = cl_kv;
  double *r   = w;              // n
  double *old = r + n;          // P
  double *h   = old + P;        // P
  double *M   = h + P;          // P P
  double *S   = M + P * P;      // K
  double *phi = S + K;          // 1 + kv
  double *tmp = phi + 1 + kv;

  phi[0] = tau0;
  for (int g = 0; g < kv; g++) phi[1 + g] = ssq[g];

  double best = R_PosInf;
  int it, stall = 0;
  for (it = 1; it <= CL_ITERS; it++) {
    for (int a = 0; a < P; a++) old[a] = theta[a];
    x_vec(m, theta, r);
    for (int i = 0; i < n; i++) r[i] = y[i] - r[i];
    if (!cl_var(m, r, floor, phi, tmp)) return 0;  // # nocov

    psi_xtx(m, phi + 1, phi[0], M, tmp);
    psi_solve(m, phi + 1, phi[0], y, r);
    xt_vec(m, r, h);
    for (int j = 0; j < K; j++) S[j] = 0;
    for (int i = 0; i < n; i++) S[m->lev[i]] += 1 / phi[1 + m->vg[i]];
    if (!(kv == 1 ? cl_theta(pt, M, h, S, theta, tmp, iw) : cl_gls(pt, M, h, theta, unc, tmp, iw))) return 0;  // # nocov

    double ch = 0, sc = 0;
    for (int a = 0; a < P; a++) { ch += fabs(theta[a] - old[a]); sc += fabs(theta[a]); }
    if (cl_done(ch, sc, &best, &stall)) break;
  }
  *iters = it > CL_ITERS ? CL_ITERS : it;
  *tau2_out = phi[0];
  for (int g = 0; g < kv; g++) ssq[g] = phi[1 + g];

  if (!cl_inv(M, P, cov, tmp)) return 0;  // # nocov: X has full rank (checked in R)
  for (int a = 0; a < P; a++) {
    double s = 0;
    for (int b = 0; b < P; b++) s += cov[a + b * P] * h[b];
    unc[a] = s;
  }
  for (int j = 0; j < K; j++) S[j] = M[j + j * P];
  cl_null(theta, S, null);
  return 1;
}


// One fit: OLS, then cl_exact() or cl_mixed().
static int cl_em (
    const cl_metric *m, const double *y, const cl_pattern *pt, double tau0,
    double *theta, double *null, double *cov, double *unc, double *ssq, double *tau2_out,
    int *iters, double *w, int *iw ) {

  int n = m->n, P = cl_P, kv = cl_kv;
  double *r = w, *t = r + n;
  xt_vec(m, y, t);
  for (int a = 0; a < P; a++) {
    double s = 0;
    for (int b = 0; b < P; b++) s += m->XtXi[a + b * P] * t[b];
    theta[a] = s;
  }
  x_vec(m, theta, r);
  for (int g = 0; g < kv; g++) ssq[g] = 0;
  for (int i = 0; i < n; i++) { double e = y[i] - r[i]; ssq[m->vg[i]] += e * e; }
  for (int g = 0; g < kv; g++) ssq[g] /= m->nv[g];

  // No residual variance of zero (resampled residuals that are all the
  // same in a group): a share of the overall one.
  double all = 0;
  for (int g = 0; g < kv; g++) all += ssq[g] * m->nv[g] / n;
  double yy = 0;
  for (int i = 0; i < n; i++) yy += y[i] * y[i] / n;
  if (!(all > 1e-28 * yy)) all = 1e-28 * yy + DBL_MIN;   // a perfect fit
  for (int g = 0; g < kv; g++) if (!(ssq[g] > CL_FLOOR * all)) ssq[g] = CL_FLOOR * all;

  *tau2_out = 0;
  if (m->Q == 0) return cl_exact(m, y, pt, theta, null, cov, unc, ssq, iters, w, iw);
  return cl_mixed(m, y, pt, tau0, CL_FLOOR * all, theta, null, cov, unc, ssq, tau2_out, iters, w, iw);
}


// The pattern's statistics of a fit: T = 2 d' cov d (d = theta - theta0,
// over theta1), Williams' W = max over B's rows, and the individual
// W of A's rows (ind, may be NULL).
static double cl_wrow (const double *th, const double *cov, int a, int b) {
  int P = cl_P;
  double v = cov[a + a * P] + cov[b + b * P] - 2 * cov[a + b * P];
  double d = th[b] - th[a];
  // (Rounding error is no difference, should the fit be perfect.)
  return (fabs(d) <= 1e-11 * (fabs(th[a]) + fabs(th[b]))) ? 0 : d / sqrt(v);
}

static double cl_statistic (const cl_pattern *pt, const double *th, const double *null, const double *cov, double *ind) {
  int K = cl_K, P = cl_P;
  if (ind) for (int i = 0; i < pt->r; i++) ind[i] = cl_wrow(th, cov, pt->A[i], pt->A[i + pt->r]);
  if (cl_stat == 0) {
    double T = 0;
    for (int a = 0; a < K; a++) {
      double da = th[a] - null[a];
      if (da == 0) continue;
      for (int b = 0; b < K; b++) T += da * cov[a + b * P] * (th[b] - null[b]);
    }
    return 2 * T;
  }
  double W = R_NegInf;
  for (int i = 0; i < pt->b; i++) {
    double v = cl_wrow(th, cov, pt->B[i], pt->B[i + pt->b]);
    if (ISNAN(v)) return R_NaN;  // # nocov: a contrast's variance is positive
    if (v > W) W = v;
  }
  return W;
}


//======================================================
// I-MINQUE of (tau^2, sigma^2_g) (see the top). Returns
// 0 if its system is singular. w: see cl_mq_wlen().
//======================================================
static size_t cl_mq_wlen (int n, int Q, int P, int kv) {
  int c = 1 + kv;
  return (size_t) 2 * n * P + 3 * (size_t) n + (size_t) P * Q + 4 * (size_t) P * P +
         3 * (size_t) c * c + 4 * (size_t) c + 2 * (size_t) Q + 2 * (size_t) P + 8;
}

static int cl_minque (const cl_metric *m, double *phi, double *w) {

  int n = m->n, Q = m->Q, P = cl_P, kv = cl_kv, c = 1 + kv;
  double *H   = w;                       // n P: W^-1 X
  double *G   = H + (size_t) n * P;      // n P: H Mm
  double *rt  = G + (size_t) n * P;      // n: R y
  double *wiu = rt + n;                  // n: (W^-1 U)_{i, subject(i)}
  double *v   = wiu + n;                 // n
  double *Hs  = v + n;                   // P Q: H' U
  double *Mx  = Hs + (size_t) P * Q;     // P P
  double *Mm  = Mx + P * P;              // P P
  double *tmp = Mm + P * P;              // 2 P P
  double *S   = tmp + 2 * P * P;         // c c
  double *S2  = S + c * c;               // c c
  double *z   = S2 + c * c;              // c
  double *nw  = z + c;                   // c
  double *si  = nw + c;                  // c c + c
  double *one = si + c * c + c;          // Q
  double *cs  = one + Q;                 // Q
  double *pv  = cs + Q;                  // P

  // Start: tau^2 = 1, sigma^2_g = OLS RSS_g / n_g.
  {
    xt_vec(m, m->y, pv);
    double *b = tmp;
    for (int a = 0; a < P; a++) {
      double s = 0;
      for (int q = 0; q < P; q++) s += m->XtXi[a + q * P] * pv[q];
      b[a] = s;
    }
    x_vec(m, b, v);
    phi[0] = 1;
    for (int g = 0; g < kv; g++) phi[1 + g] = 0;
    for (int i = 0; i < n; i++) { double e = m->y[i] - v[i]; phi[1 + m->vg[i]] += e * e; }
    for (int g = 0; g < kv; g++) phi[1 + g] /= m->nv[g];
  }

  for (int it = 1; it <= CL_ITERS; it++) {

    double tau2 = phi[0];
    const double *ssq = phi + 1;

    // H = W^-1 X, Mm = (X' W^-1 X)^-1, G = H Mm.
    for (int a = 0; a < P; a++) psi_solve(m, ssq, tau2, m->X + (size_t) a * n, H + (size_t) a * n);
    psi_xtx(m, ssq, tau2, Mx, pv);
    if (!cl_inv(Mx, P, Mm, tmp)) return 0;  // # nocov: X has full rank (checked in R)
    for (int i = 0; i < n; i++)
      for (int a = 0; a < P; a++) {
        double s = 0;
        for (int b = 0; b < P; b++) s += H[i + (size_t) b * n] * Mm[b + a * P];
        G[i + (size_t) a * n] = s;
      }

    // rt = R y = W^-1 y - G H' y.
    psi_solve(m, ssq, tau2, m->y, rt);
    for (int a = 0; a < P; a++) {
      double s = 0;
      for (int i = 0; i < n; i++) s += H[i + (size_t) a * n] * m->y[i];
      pv[a] = s;
    }
    for (int i = 0; i < n; i++) {
      double s = 0;
      for (int a = 0; a < P; a++) s += G[i + (size_t) a * n] * pv[a];
      rt[i] -= s;
    }

    // Per subject: 1' W_s^-1 1, c_s; (W^-1 U)_{i, s(i)}; H' U.
    for (int s = 0; s < Q; s++) {
      double Ssum = 0;
      for (int e = m->sstart[s]; e < m->sstart[s + 1]; e++) Ssum += 1 / ssq[m->vg[m->sord[e]]];
      cs[s]  = tau2 / (1 + tau2 * Ssum);
      one[s] = Ssum / (1 + tau2 * Ssum);
      for (int e = m->sstart[s]; e < m->sstart[s + 1]; e++) {
        int i = m->sord[e];
        wiu[i] = (1 - cs[s] * Ssum) / ssq[m->vg[i]];
      }
      for (int a = 0; a < P; a++) {
        double t = 0;
        for (int e = m->sstart[s]; e < m->sstart[s + 1]; e++) t += H[m->sord[e] + (size_t) a * n];
        Hs[a + (size_t) s * P] = t;
      }
    }

    for (int i = 0; i < c * c; i++) S[i] = 0;
    for (int i = 0; i < c; i++) z[i] = 0;

    // z: (U' R y)'(U' R y), and sum over each group of (R y)^2.
    for (int s = 0; s < Q; s++) {
      double a = 0;
      for (int e = m->sstart[s]; e < m->sstart[s + 1]; e++) a += rt[m->sord[e]];
      z[0] += a * a;
    }
    for (int i = 0; i < n; i++) z[1 + m->vg[i]] += rt[i] * rt[i];

    // S_tt = ||U' R U||_F^2, U'RU = diag(one) - Hs' Mm Hs.
    for (int s = 0; s < Q; s++) {
      for (int a = 0; a < P; a++) {
        double t = 0;
        for (int b = 0; b < P; b++) t += Mm[a + b * P] * Hs[b + (size_t) s * P];
        pv[a] = t;
      }
      for (int q = 0; q < Q; q++) {
        double t = (q == s) ? one[s] : 0;
        for (int a = 0; a < P; a++) t -= Hs[a + (size_t) q * P] * pv[a];
        S[0] += t * t;
      }
    }

    // S_tg = sum over i in g of ||(R U)_i||^2, (R U)_{i q} =
    // [q = s(i)] wiu_i - G_i' Hs_q.
    for (int i = 0; i < n; i++) {
      double rs = 0;
      int si = m->sub[i];
      for (int q = 0; q < Q; q++) {
        double t = (q == si) ? wiu[i] : 0;
        for (int a = 0; a < P; a++) t -= G[i + (size_t) a * n] * Hs[a + (size_t) q * P];
        rs += t * t;
      }
      S[(1 + m->vg[i]) + 0 * c] += rs;
    }

    // S_gh = sum over i in g, j in h of R_ij^2, R_ij =
    // [same subject] (W^-1)_ij - G_i' H_j.
    for (int i = 0; i < n; i++) {
      int gi = m->vg[i], si = m->sub[i];
      double di = ssq[gi];
      for (int j = 0; j < n; j++) {
        double t = 0;
        for (int a = 0; a < P; a++) t -= G[i + (size_t) a * n] * H[j + (size_t) a * n];
        if (m->sub[j] == si) t += ((i == j) ? 1 / di : 0) - cs[si] / (di * ssq[m->vg[j]]);
        S[(1 + gi) + (1 + m->vg[j]) * c] += t * t;
      }
    }
    for (int a = 0; a < c; a++)
      for (int b = 0; b < a; b++) S[b + a * c] = S[a + b * c];

    // S is a Gram matrix (of the R F_i), so positive definite when the
    // components can be told apart.
    if (!cl_inv(S, c, S2, si)) return 0;  // # nocov: checked in R (a subject with several samples)
    for (int i = 0; i < c; i++) {
      double t = 0;
      for (int q = 0; q < c; q++) t += S2[i + q * c] * z[q];
      nw[i] = t;
    }
    double crit = 0;
    for (int i = 0; i < c; i++) {
      if (!(nw[i] >= sqrt(DBL_EPSILON))) nw[i] = sqrt(DBL_EPSILON);
      crit += fabs(nw[i] - phi[i]) / phi[i];
      phi[i] = nw[i];
    }
    if (crit / c < CL_EPS) break;
  }
  return 1;
}


//======================================================
// Workers. Scratch per thread: cl_scr_len doubles and
// cl_iscr_len ints.
//======================================================
static size_t cl_em_wlen (int n, int Q) {
  size_t P = cl_P, K = cl_K, kv = cl_kv, c = 1 + kv;
  size_t inv   = P * P + P, iso = 2 * K * K + K + qp_wlen(cl_rmax, cl_K);
  size_t gls   = cl_gls_wlen(), exact = n + 2 * P + P * P + K + gls;
  size_t th    = 2 * P * P + 2 * P + 2 * K + inv + iso;
  size_t var   = (size_t) Q * kv + 3 * c * c + 6 * c;
  size_t mixed = n + 2 * P + P * P + K + c + th + var + gls;
  return (exact > mixed ? exact : mixed) + P + 8;
}

// Per fit: theta, null, cov, unc (P each, cov P P), ssq (kv).
static size_t cl_fit_len (void) { return 3 * (size_t) cl_P + (size_t) cl_P * cl_P + cl_kv; }

static void *cl_obs_worker (void *arg) {

  worker_t *wk = (worker_t *) arg;
  double *w  = cl_scr + (size_t) wk->i * cl_scr_len;
  int    *iw = cl_iscr + (size_t) wk->i * cl_iscr_len;
  int P = cl_P, kv = cl_kv, M = cl_M, np = cl_npat;

  for (int j = wk->i; j < M; j += wk->n) {

    cl_metric *m = cl_met + j;
    if (!m->ok) continue;
    int n = m->n, Q = m->Q;

    double *phi  = w;                     // 1 + kv
    double *fit  = phi + 1 + kv;          // np fits
    double *ew   = fit + (size_t) np * (cl_fit_len() + 2);  // em scratch (also MINQUE's)

    m->tau_mq = 0;
    if (Q > 0) {
      if (!cl_minque(m, phi, ew)) { m->ok = 0; continue; }  // # nocov
      m->tau_mq = phi[0];
    }

    // Each pattern's fit and statistic; the largest wins
    // (the first, on ties).
    int win = -1;
    double sbest = R_NegInf;
    for (int t = 0; t < np; t++) {
      double *f = fit + (size_t) t * (cl_fit_len() + 2);
      double *th = f, *nl = th + P, *cv = nl + P, *un = cv + P * P, *sq = un + P;
      double tau2 = 0;
      int it = 0;
      if (!cl_em(m, m->y, cl_pat + t, m->tau_mq, th, nl, cv, un, sq, &tau2, &it, ew, iw)) {  // # nocov start
        o_stat[j + (size_t) t * M] = R_NaN;
        continue;
      }  // # nocov end
      double st = cl_statistic(cl_pat + t, th, nl, cv, NULL);
      o_stat[j + (size_t) t * M] = st;
      f[cl_fit_len()] = tau2;
      f[cl_fit_len() + 1] = it;
      if (win < 0 || st > sbest) { win = t; sbest = st; }
    }
    if (win < 0) { m->ok = 0; continue; }  // # nocov

    double *f = fit + (size_t) win * (cl_fit_len() + 2);
    double *th = f, *nl = th + P, *cv = nl + P, *un = cv + P * P, *sq = un + P;
    o_win[j] = win + 1;
    o_iter[j] = (int) f[cl_fit_len() + 1];
    o_tsq[j] = (Q > 0) ? f[cl_fit_len()] : R_NaN;
    o_mq[j]  = (Q > 0) ? m->tau_mq : R_NaN;
    for (int a = 0; a < P; a++) {
      o_theta[j + (size_t) a * M] = th[a];
      o_null[j + (size_t) a * M]  = nl[a];
      o_unc[j + (size_t) a * M]   = un[a];
      o_se[j + (size_t) a * M]    = sqrt(cv[a + a * P]);
    }
    for (int g = 0; g < kv; g++) o_ssq[j + (size_t) g * M] = sq[g];
    cl_statistic(cl_pat + win, th, nl, cv, ew);
    for (int i = 0; i < cl_pat[win].r; i++) o_wind[j + (size_t) i * M] = ew[i];

    // For the bootstrap: X theta0, the standardised residuals of
    // the unconstrained fit at (MINQUE tau^2, OLS sigma^2_g) and
    // its predicted random effects; the scales.
    x_vec(m, nl, m->mu0);
    double *b  = ew;           // P
    double *pa = b + P;        // n
    double *u  = pa + n;       // n
    double *Mx = u + n;        // P P
    double *rest = Mx + P * P; // P P + P
    xt_vec(m, m->y, b);
    for (int a = 0; a < P; a++) {
      double s = 0;
      for (int q = 0; q < P; q++) s += m->XtXi[a + q * P] * b[q];
      rest[a] = s;
    }
    x_vec(m, rest, pa);
    for (int g = 0; g < kv; g++) m->s0[g] = 0;
    for (int i = 0; i < n; i++) { double e = m->y[i] - pa[i]; m->s0[m->vg[i]] += e * e; }
    for (int g = 0; g < kv; g++) m->s0[g] /= m->nv[g];
    {
      psi_xtx(m, m->s0, m->tau_mq, Mx, rest);
      if (!cl_inv(Mx, P, rest, rest + P * P)) { m->ok = 0; continue; }  // # nocov: X has full rank
      psi_solve(m, m->s0, m->tau_mq, m->y, u);
      xt_vec(m, u, b);
      double *bg = Mx;         // reuse: P
      for (int a = 0; a < P; a++) {
        double s = 0;
        for (int q = 0; q < P; q++) s += rest[a + q * P] * b[q];
        bg[a] = s;
      }
      x_vec(m, bg, pa);
    }
    for (int i = 0; i < n; i++) pa[i] = m->y[i] - pa[i];
    if (Q > 0) {
      psi_solve(m, m->s0, m->tau_mq, pa, u);
      double mean = 0;
      for (int s = 0; s < Q; s++) {
        double a = 0;
        for (int e = m->sstart[s]; e < m->sstart[s + 1]; e++) a += u[m->sord[e]];
        m->delta[s] = m->tau_mq * a;
        mean += m->delta[s];
      }
      mean /= Q;
      double ss = 0;
      for (int s = 0; s < Q; s++) ss += (m->delta[s] - mean) * (m->delta[s] - mean);
      double sd = sqrt(ss / (Q - 1));
      for (int s = 0; s < Q; s++) m->delta[s] = (sd > 0) ? m->delta[s] / sd : 0;
    }
    // The residuals standardised within their variance group.
    for (int g = 0; g < kv; g++) {
      double mean = 0, ss = 0;
      int ng = m->nv[g];
      for (int i = 0; i < n; i++) if (m->vg[i] == g) mean += pa[i];
      mean /= ng;
      for (int i = 0; i < n; i++) if (m->vg[i] == g) ss += (pa[i] - mean) * (pa[i] - mean);
      double sd = (ng > 1) ? sqrt(ss / (ng - 1)) : 0;
      for (int i = 0; i < n; i++) if (m->vg[i] == g) m->nu[i] = (sd > 0) ? pa[i] / sd : 0;
    }
  }
  return NULL;
}


// One bootstrap sample per task: (metric j, sample b) = (task / B, task %
// B). Its largest statistic over the patterns into o_bstat, and the
// observed winner's individual statistics into o_bind.
static void *cl_boot_worker (void *arg) {

  worker_t *wk = (worker_t *) arg;
  double *w  = cl_scr + (size_t) wk->i * cl_scr_len;
  int    *iw = cl_iscr + (size_t) wk->i * cl_iscr_len;
  int P = cl_P, M = cl_M, B = cl_B, np = cl_npat, rmax = cl_rmax;

  for (int64_t task = cl_from + wk->i; task < cl_to; task += wk->n) {

    int j = (int) (task / B), b = (int) (task % B);
    cl_metric *m = cl_met + j;
    size_t ob = (size_t) j + (size_t) b * M;
    if (!m->ok) continue;
    int n = m->n, Q = m->Q;

    double *ys = w;               // n
    double *th = ys + n;          // P
    double *nl = th + P;          // P
    double *cv = nl + P;          // P P
    double *un = cv + P * P;      // P
    double *sq = un + P;          // kv
    double *ind = sq + cl_kv;     // rmax
    double *ew = ind + rmax;
    int *jx = iw + 2 * rmax + 2 * cl_K + 8;   // Q

    rng_t rng;
    rng_seed(&rng, cl_seed, (uint64_t) task);
    const int *ix = cl_index ? cl_index + (size_t) b * (Q + n) : NULL;
    double tau = sqrt(m->tau_mq);
    for (int s = 0; s < Q; s++) jx[s] = ix ? ix[s] - 1 : (int) rng_below(&rng, (uint64_t) Q);
    for (int i = 0; i < n; i++) {
      int e = ix ? ix[Q + i] - 1 : (int) rng_below(&rng, (uint64_t) n);
      ys[i] = m->mu0[i] + sqrt(m->s0[m->vg[i]]) * m->nu[e] + ((Q > 0) ? tau * m->delta[jx[m->sub[i]]] : 0);
    }

    double smax = R_NegInf;
    int win = o_win[j] - 1;
    for (int t = 0; t < np; t++) {
      double tau2;
      int it;
      double st = R_NaN;
      if (cl_em(m, ys, cl_pat + t, m->tau_mq, th, nl, cv, un, sq, &tau2, &it, ew, iw))
        st = cl_statistic(cl_pat + t, th, nl, cv, (t == win) ? ind : NULL);
      else if (t == win) for (int i = 0; i < cl_pat[t].r; i++) ind[i] = R_NaN;  // # nocov
      if (ISNAN(st)) { smax = R_NaN; }  // # nocov
      else if (!ISNAN(smax) && st > smax) smax = st;
    }
    o_bstat[ob] = smax;
    for (int i = 0; i < cl_pat[win].r; i++) o_bind[ob + (size_t) i * M * B] = ind[i];
  }
  return NULL;
}


//======================================================
// R interface.
//
//   Y       n x M values (NaN: missing).
//   lev     n levels of the term, 0-based (dims[0] = K of them).
//   X2      n x p2 covariates (no intercept).
//   sub     n subjects, 0-based (dims[1] of them), or NULL.
//   vg      n residual variance groups, 0-based (dims[2]), or NULL.
//   pats    Patterns: list(A = r x 2, B = b x 2) each, 0-based
//           (lesser, greater).
//   stat    0: LRT type; 1: Williams type.
//   B, seed Bootstrap samples (0: none); PCG seed.
//   index   NULL, or (Q + n) x B 1-based resampling indices (a single
//           metric without missing values): the random effects', then
//           the residuals'.
//   valid   M logicals: which metrics to fit.
//======================================================
SEXP C_alpha_clme (
    SEXP sexp_Y, SEXP sexp_lev, SEXP sexp_X2, SEXP sexp_sub, SEXP sexp_vg,
    SEXP sexp_dims, SEXP sexp_pats, SEXP sexp_stat, SEXP sexp_B, SEXP sexp_seed,
    SEXP sexp_index, SEXP sexp_valid, SEXP sexp_n_threads ) {

  cl_nfull = nrows(sexp_Y); cl_M = ncols(sexp_Y);
  cl_Yfull = REAL(sexp_Y);
  cl_levfull = INTEGER(sexp_lev);
  cl_X2full = REAL(sexp_X2); cl_p2 = ncols(sexp_X2);
  cl_subfull = isNull(sexp_sub) ? NULL : INTEGER(sexp_sub);
  cl_vgfull  = isNull(sexp_vg) ? NULL : INTEGER(sexp_vg);
  cl_K  = INTEGER(sexp_dims)[0];
  int Qfull = INTEGER(sexp_dims)[1];
  cl_kv = INTEGER(sexp_dims)[2];
  cl_P  = cl_K + cl_p2;
  cl_stat = asInteger(sexp_stat);
  cl_B = asInteger(sexp_B);
  cl_seed = (uint64_t) (uint32_t) asInteger(sexp_seed);
  cl_index = isNull(sexp_index) ? NULL : INTEGER(sexp_index);
  cl_valid = LOGICAL(sexp_valid);
  int nfull = cl_nfull, M = cl_M, K = cl_K, P = cl_P, kv = cl_kv;

  // Patterns.
  cl_npat = length(sexp_pats);
  cl_pat = (cl_pattern *) R_alloc((size_t) cl_npat, sizeof(cl_pattern));
  cl_rmax = 1;
  for (int t = 0; t < cl_npat; t++) {
    SEXP pt = VECTOR_ELT(sexp_pats, t);
    SEXP A = VECTOR_ELT(pt, 0), Bm = VECTOR_ELT(pt, 1);
    cl_pattern *p = cl_pat + t;
    p->r = nrows(A); p->A = INTEGER(A);
    p->b = nrows(Bm); p->B = INTEGER(Bm);
    p->C = (double *) R_alloc((size_t) p->r * K, sizeof(double));
    for (int i = 0; i < p->r * K; i++) p->C[i] = 0;
    for (int i = 0; i < p->r; i++) {
      p->C[i + (size_t) p->A[i] * p->r]          = -1;
      p->C[i + (size_t) p->A[i + p->r] * p->r]   = 1;
    }
    if (p->r > cl_rmax) cl_rmax = p->r;
  }

  // Each metric's rows and design.
  cl_met = (cl_metric *) R_alloc((size_t) M, sizeof(cl_metric));
  int nmax = 1, Qmax = 1;
  int *smap = (int *) R_alloc((size_t) Qfull + 1, sizeof(int));
  for (int j = 0; j < M; j++) {
    cl_metric *m = cl_met + j;
    const double *y = cl_Yfull + (size_t) j * nfull;
    m->ok = cl_valid[j];
    int n = 0;
    for (int i = 0; i < nfull; i++) if (!ISNAN(y[i])) n++;
    m->n = n;
    if (!m->ok) continue;
    if (n > nmax) nmax = n;
    m->row  = (int *) R_alloc((size_t) n, sizeof(int));
    m->lev  = (int *) R_alloc((size_t) n, sizeof(int));
    m->vg   = (int *) R_alloc((size_t) n, sizeof(int));
    m->sub  = (int *) R_alloc((size_t) n, sizeof(int));
    m->sord = (int *) R_alloc((size_t) n, sizeof(int));
    m->nv   = (int *) R_alloc((size_t) kv, sizeof(int));
    m->X    = (double *) R_alloc((size_t) n * P, sizeof(double));
    m->XtXi = (double *) R_alloc((size_t) P * P, sizeof(double));
    m->y    = (double *) R_alloc((size_t) n, sizeof(double));
    m->s0   = (double *) R_alloc((size_t) kv, sizeof(double));
    m->mu0  = (double *) R_alloc((size_t) n, sizeof(double));
    m->nu   = (double *) R_alloc((size_t) n, sizeof(double));
    // The subjects present, numbered in the order of their codes.
    int q = 0;
    for (int s = 0; s < Qfull; s++) smap[s] = 0;
    if (cl_subfull) {
      for (int i = 0; i < nfull; i++) if (!ISNAN(y[i])) smap[cl_subfull[i]] = 1;
      for (int s = 0; s < Qfull; s++) if (smap[s]) smap[s] = q++;
    }
    for (int g = 0; g < kv; g++) m->nv[g] = 0;
    for (int i = 0, k = 0; i < nfull; i++) {
      if (ISNAN(y[i])) continue;
      m->row[k] = i; m->y[k] = y[i];
      m->lev[k] = cl_levfull[i];
      m->vg[k]  = cl_vgfull ? cl_vgfull[i] : 0;
      m->nv[m->vg[k]]++;
      m->sub[k] = cl_subfull ? smap[cl_subfull[i]] : 0;
      for (int a = 0; a < K; a++) m->X[k + (size_t) a * n] = (cl_levfull[i] == a) ? 1 : 0;
      for (int a = 0; a < cl_p2; a++) m->X[k + (size_t) (K + a) * n] = cl_X2full[i + (size_t) a * nfull];
      k++;
    }
    m->Q = cl_subfull ? q : 0;
    if (m->Q > Qmax) Qmax = m->Q;
    m->sstart = (int *) R_alloc((size_t) m->Q + 1, sizeof(int));
    m->delta  = (double *) R_alloc((size_t) m->Q + 1, sizeof(double));
    if (m->Q > 0) {
      for (int s = 0; s <= m->Q; s++) m->sstart[s] = 0;
      for (int i = 0; i < n; i++) m->sstart[m->sub[i] + 1]++;
      for (int s = 0; s < m->Q; s++) m->sstart[s + 1] += m->sstart[s];
      int *pos = (int *) R_alloc((size_t) m->Q, sizeof(int));
      for (int s = 0; s < m->Q; s++) pos[s] = m->sstart[s];
      for (int i = 0; i < n; i++) m->sord[pos[m->sub[i]]++] = i;
    }
    // (X'X)^-1.
    double *XtX = (double *) R_alloc((size_t) 2 * P * P + P, sizeof(double));
    for (int a = 0; a < P; a++)
      for (int b = 0; b <= a; b++) {
        double s = 0;
        for (int i = 0; i < n; i++) s += m->X[i + (size_t) a * n] * m->X[i + (size_t) b * n];
        XtX[a + b * P] = XtX[b + a * P] = s;
      }
    if (!cl_inv(XtX, P, m->XtXi, XtX + P * P)) m->ok = 0;  // # nocov: rank checked in R
  }

  // Scratch: the largest of the observed worker's (MINQUE,
  // the fits) and the bootstrap worker's needs.
  size_t em  = cl_em_wlen(nmax, Qmax);
  size_t mq  = cl_mq_wlen(nmax, Qmax, P, kv);
  size_t obs = 1 + kv + (size_t) cl_npat * (cl_fit_len() + 2) + P + (em > mq ? em : mq) + 2 * (size_t) nmax + 3 * (size_t) P * P + 2 * P;
  size_t bt  = (size_t) nmax + cl_fit_len() + cl_rmax + em;
  cl_scr_len  = (obs > bt ? obs : bt) + 8;
  cl_iscr_len = 2 * (size_t) cl_rmax + 2 * K + 8 + Qmax;

  // Outputs.
  SEXP r_theta = PROTECT(allocMatrix(REALSXP, M, P));
  SEXP r_unc   = PROTECT(allocMatrix(REALSXP, M, P));
  SEXP r_null  = PROTECT(allocMatrix(REALSXP, M, P));
  SEXP r_se    = PROTECT(allocMatrix(REALSXP, M, P));
  SEXP r_ssq   = PROTECT(allocMatrix(REALSXP, M, kv));
  SEXP r_tsq   = PROTECT(allocVector(REALSXP, M));
  SEXP r_mq    = PROTECT(allocVector(REALSXP, M));
  SEXP r_stat  = PROTECT(allocMatrix(REALSXP, M, cl_npat));
  SEXP r_wind  = PROTECT(allocMatrix(REALSXP, M, cl_rmax));
  SEXP r_iter  = PROTECT(allocVector(INTSXP, M));
  SEXP r_win   = PROTECT(allocVector(INTSXP, M));
  SEXP r_bstat = PROTECT(allocMatrix(REALSXP, M, cl_B));
  SEXP r_bind  = PROTECT(alloc3DArray(REALSXP, M, cl_B, cl_rmax));
  o_theta = REAL(r_theta); o_unc = REAL(r_unc); o_null = REAL(r_null); o_se = REAL(r_se);
  o_ssq = REAL(r_ssq); o_tsq = REAL(r_tsq); o_mq = REAL(r_mq); o_stat = REAL(r_stat);
  o_wind = REAL(r_wind); o_iter = INTEGER(r_iter); o_win = INTEGER(r_win);
  o_bstat = REAL(r_bstat); o_bind = REAL(r_bind);
  for (R_xlen_t i = 0; i < XLENGTH(r_theta); i++) { o_theta[i] = o_unc[i] = o_null[i] = o_se[i] = R_NaN; }
  for (R_xlen_t i = 0; i < XLENGTH(r_ssq); i++) o_ssq[i] = R_NaN;
  for (int j = 0; j < M; j++) { o_tsq[j] = o_mq[j] = R_NaN; o_iter[j] = NA_INTEGER; o_win[j] = NA_INTEGER; }
  for (R_xlen_t i = 0; i < XLENGTH(r_stat); i++) o_stat[i] = R_NaN;
  for (R_xlen_t i = 0; i < XLENGTH(r_wind); i++) o_wind[i] = R_NaN;
  for (R_xlen_t i = 0; i < XLENGTH(r_bstat); i++) o_bstat[i] = R_NaN;
  for (R_xlen_t i = 0; i < XLENGTH(r_bind); i++) o_bind[i] = R_NaN;

  int nthr = asInteger(sexp_n_threads);
  int nt = threads_for(nthr, (double) M * cl_npat * nmax * P * P * 50, 1e5);
  if (nt > M) nt = M;
  int nt2 = threads_for(nthr, (double) M * cl_B * cl_npat * nmax * P * 40, 1e5);
  int ntm = nt > nt2 ? nt : nt2;
  if (ntm < 1) ntm = 1;
  cl_scr  = (double *) R_alloc((size_t) ntm * cl_scr_len, sizeof(double));
  cl_iscr = (int *) R_alloc((size_t) ntm * cl_iscr_len, sizeof(int));

  run_parallel(cl_obs_worker, nt, M);
  // In rounds, so that a long bootstrap can be interrupted.
  int64_t total = (int64_t) M * cl_B;
  for (cl_from = 0; cl_from < total; cl_from = cl_to) {
    cl_to = cl_from + 5000 < total ? cl_from + 5000 : total;
    run_parallel(cl_boot_worker, nt2, (int) (cl_to - cl_from));
    R_CheckUserInterrupt();
  }

  // Which metrics were fitted.
  SEXP r_ok = PROTECT(allocVector(LGLSXP, M));
  for (int j = 0; j < M; j++) LOGICAL(r_ok)[j] = cl_met[j].ok;

  const char *names[] = { "theta", "unconstrained", "null", "se", "ssq", "tsq", "minque",
                          "stat", "ind", "iterations", "winner", "boot_stat", "boot_ind", "ok" };
  SEXP parts[] = { r_theta, r_unc, r_null, r_se, r_ssq, r_tsq, r_mq, r_stat, r_wind, r_iter,
                   r_win, r_bstat, r_bind, r_ok };
  int np = (int) (sizeof(parts) / sizeof(parts[0]));
  SEXP res = PROTECT(allocVector(VECSXP, np));
  SEXP nms = PROTECT(allocVector(STRSXP, np));
  for (int i = 0; i < np; i++) {
    SET_VECTOR_ELT(res, i, parts[i]);
    SET_STRING_ELT(nms, i, mkChar(names[i]));
  }
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(np + 2);
  return res;
}

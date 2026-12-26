// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Linear mixed models with random slopes (or curves) per subject, fitted by
// REML or maximum likelihood, for one design and many responses: alpha_lm()
// and da_lm() with
// `(day | subject)`, `(day || subject)` or `(ns(day, 2) | subject)`.
//
//   y = X b + Z u + e,  u_j ~ N(0, s^2 L L'),  e ~ N(0, s^2 I_n),
//
// with q random columns per subject (the rows of Z_j, n_j x q, for subject
// j's samples) and L a q x q lower triangle (lme4's theta, its entries in
// column-major order; diagonal for `||`). Written from Bates, Maechler,
// Bolker & Walker (2015, J. Stat. Softw. 67(1): the profiled REML
// criterion) and Kenward & Roger (1997, Biometrics 53: 983-997), with
// Kenward & Roger's adjusted Var(b) and F-tests in the variance
// components tau = (s^2, the entries of Psi = s^2 L L'), in which Var(y)
// is linear (their second-derivative term vanishes); no lme4, lmerTest or
// pbkrtest code was read.
//
// Per subject, S_j = I + L' Z_j'Z_j L and, by Woodbury, H_j^-1 = I - Z_j L
// S_j^-1 L' Z_j' for H = I + Z L L' Z' (block diagonal). With u_j = L'
// Z_j'X_j:
//
//   M  = X'H^-1 X = X'X - sum_j u_j' S_j^-1 u_j,   b = M^-1 X'H^-1 y,
//   r2 = (y - X b)' H^-1 (y - X b) = sum_j |e_j - Z_j L v_j|^2 + |v_j|^2,
//
// with e = y - X b and v_j = S_j^-1 L' Z_j' e_j (the penalized form, sums
// of squares only), and the profiled REML deviance (lme4's REMLcrit)
//
//   d(L) = sum_j log|S_j| + log|M| + (n - p)(1 + log(2 pi r2 / (n - p))).
//
// Its gradient: with G_j = Z_j'H_j^-1 Z_j, B_j = Z_j'H_j^-1 X_j and g_j =
// Z_j'H_j^-1 e_j, Q = sum_j G_j - B_j M^-1 B_j' - (n - p) / r2 g_j g_j',
// and d d / d L = 2 Q L. H_j^-1 Z_j = Z_j F_j with F_j = I - L S_j^-1 L'
// Z_j'Z_j, so G_j = Z_j'Z_j F_j and B_j = F_j' Z_j'X_j: q x q and q x p
// pieces only.
//
// Maximum likelihood (Bates et al. 2015, eq. 34): d(L) = sum_j log|S_j| +
// n (1 + log(2 pi r2 / n)), without log|M| (so Q without B_j M^-1 B_j')
// and with n for n - p; s^2 = r2 / n. Kenward-Roger's adjustment is
// defined for REML fits only (lmerTest refuses it for ML fits), so an ML
// fit returns Var(b) = s^2 M^-1 and no Kenward-Roger pieces.
//
// d depends on L L' alone, which flipping the sign of a column of L leaves
// unchanged: lme4's bounds (a diagonal >= 0) only choose a sign. So d is
// minimised over L without bounds, by quasi-Newton steps (BFGS, analytic
// gradient), then a few Newton steps (the Hessian from differences of the
// gradient). The columns of Z are first centred on and scaled by their
// sample means and SDs (Z T, T upper triangular; scaled only for `||`),
// which leaves the model unchanged (Psi = T Psi~ T') and the fit better
// conditioned. Two starts: lme4's (L = I, on the original scale), and the
// random-intercept fit with small slopes; the lower deviance is kept.
// lme4's theta is then the Cholesky factor of L L' on the original scale,
// and the fit is singular (on the boundary) when a diagonal entry of it is
// below 1e-4, as lme4's isSingular().
//
// Kenward-Roger. With Sigma = s^2 H, Phi = Var(b) = s^2 M^-1, Sigma_k =
// d Sigma / d tau_k (I for s^2; Z E_k Z' for an entry of Psi, E_k the
// symmetric unit matrix), P_k = -X'Sigma^-1 Sigma_k Sigma^-1 X and Q_kl =
// X'Sigma^-1 Sigma_k Sigma^-1 Sigma_l Sigma^-1 X, the expected information
//
//   I_kl = tr(Sigma^-1 Sigma_k Sigma^-1 Sigma_l) / 2 - tr(Phi Q_kl)
//          + tr(Phi P_k Phi P_l) / 2,
//
// W = I^-1, and Phi_A = Phi + 2 Phi (sum_kl W_kl (Q_kl - P_k Phi P_l)) Phi.
// All are sums of per-subject pieces: P_k = -s^-4 sum_j B_j' E_k B_j,
// Q_kl = s^-6 sum_j B_j' E_k G_j E_l B_j, and for s^2, X'H^-2 X and
// X'H^-3 X from H^-1 X = X - Z L S^-1 u (per row), Z'H^-2 X = F' B and
// tr(H_j^-2) = n_j - q + tr(S_j^-2). R takes Phi, Phi_A, Phi P_k Phi and W
// to Kenward & Roger's F-tests (lmm_ftest_kr()) and, for one contrast l,
// their t-test: se sqrt(l' Phi_A l), df 2 (l' Phi l)^2 / (g' W g) with g_k
// = l' Phi P_k Phi l.

#include "lmm_slopes.h"
#include "stats.h"

#define LS_TMAX 10                 // q (q + 1) / 2
#define LS_KMAX (LS_TMAX + 1)


//======================================================
// Small dense helpers (column-major).
//======================================================

// C (r x c) = op(A) op(B): A is r x k (k x r when ta), B is k x c (c x k
// when tb).
static void mm (const double *A, int ta, const double *B, int tb, double *C, int r, int k, int c) {
  for (int i = 0; i < r; i++)
    for (int j = 0; j < c; j++) {
      double s = 0;
      for (int l = 0; l < k; l++) {
        double a = ta ? A[l + (size_t) k * i] : A[i + (size_t) r * l];
        double b = tb ? B[j + (size_t) c * l] : B[l + (size_t) k * j];
        s += a * b;
      }
      C[i + (size_t) r * j] = s;
    }
}


// Cholesky (lower, in place) of a k x k matrix; log determinant. 0 if not
// positive definite.
static int ls_chol (double *A, int k, double *logdet) {
  double ld = 0;
  for (int j = 0; j < k; j++) {
    double s = A[j + (size_t) k * j];
    for (int l = 0; l < j; l++) s -= A[j + (size_t) k * l] * A[j + (size_t) k * l];
    if (!(s > 0)) return 0;
    double ljj = sqrt(s);
    A[j + (size_t) k * j] = ljj;
    ld += 2 * log(ljj);
    for (int i = j + 1; i < k; i++) {
      double t = A[i + (size_t) k * j];
      for (int l = 0; l < j; l++) t -= A[i + (size_t) k * l] * A[j + (size_t) k * l];
      A[i + (size_t) k * j] = t / ljj;
    }
    for (int i = 0; i < j; i++) A[i + (size_t) k * j] = 0;
  }
  if (logdet) *logdet = ld;
  return 1;
}

// Solves C x = b (forward) and C' x = b (backward) in place, C lower.
static void ls_fwd (const double *C, int k, double *x) {
  for (int i = 0; i < k; i++) {
    double s = x[i];
    for (int l = 0; l < i; l++) s -= C[i + (size_t) k * l] * x[l];
    x[i] = s / C[i + (size_t) k * i];
  }
}
static void ls_bwd (const double *C, int k, double *x) {
  for (int i = k - 1; i >= 0; i--) {
    double s = x[i];
    for (int l = i + 1; l < k; l++) s -= C[l + (size_t) k * i] * x[l];
    x[i] = s / C[i + (size_t) k * i];
  }
}

// The inverse (k x k) from a Cholesky factor.
static void ls_chol_inv (const double *C, int k, double *Ai) {
  for (int c = 0; c < k; c++) {
    double *x = Ai + (size_t) k * c;
    for (int i = 0; i < k; i++) x[i] = i == c;
    ls_fwd(C, k, x);
    ls_bwd(C, k, x);
  }
  for (int a = 0; a < k; a++)
    for (int c = 0; c < a; c++) {
      double v = (Ai[a + (size_t) k * c] + Ai[c + (size_t) k * a]) / 2;
      Ai[a + (size_t) k * c] = Ai[c + (size_t) k * a] = v;
    }
}

// The inverse of a symmetric k x k matrix (k <= LS_KMAX) by Gauss-Jordan
// with partial pivoting; 0 if singular.
static int ls_inv (const double *A, int k, double *Ai) {
  double a[LS_KMAX * 2 * LS_KMAX];
  int w = 2 * k;
  for (int i = 0; i < k; i++)
    for (int j = 0; j < w; j++)
      a[i * w + j] = j < k ? A[i + (size_t) k * j] : (j - k == i);
  double big = 0;
  for (int i = 0; i < k * k; i++) if (fabs(A[i]) > big) big = fabs(A[i]);
  if (!(big > 0)) return 0;
  for (int c = 0; c < k; c++) {
    int piv = c;
    for (int i = c + 1; i < k; i++) if (fabs(a[i * w + c]) > fabs(a[piv * w + c])) piv = i;
    if (!(fabs(a[piv * w + c]) > 1e-14 * big)) return 0;
    if (piv != c) for (int j = 0; j < w; j++) { double t = a[c * w + j]; a[c * w + j] = a[piv * w + j]; a[piv * w + j] = t; }
    double d = a[c * w + c];
    for (int j = 0; j < w; j++) a[c * w + j] /= d;
    for (int i = 0; i < k; i++) {
      if (i == c) continue;
      double f = a[i * w + c];
      if (f != 0) for (int j = 0; j < w; j++) a[i * w + j] -= f * a[c * w + j];
    }
  }
  for (int i = 0; i < k; i++)
    for (int j = 0; j < k; j++)
      Ai[i + (size_t) k * j] = (a[i * w + k + j] + a[j * w + k + i]) / 2;
  return 1;
}

// tr(E A) for E the symmetric unit matrix of entry (r, c) of a q x q A.
static double tr_e (const double *A, int q, int r, int c) {
  return r == c ? A[r + (size_t) q * r] : A[r + (size_t) q * c] + A[c + (size_t) q * r];
}

// E A (q x q) into C.
static void e_mul (const double *A, int q, int r, int c, double *C) {
  for (int i = 0; i < q * q; i++) C[i] = 0;
  for (int j = 0; j < q; j++) {
    C[r + (size_t) q * j] += A[c + (size_t) q * j];
    if (r != c) C[c + (size_t) q * j] += A[r + (size_t) q * j];
  }
}


//======================================================
// One response's fit.
//======================================================
typedef struct {
  int n, p, q, J, Kt;     // Kt: entries of L estimated
  int pos[LS_TMAX];       // their positions in L (q x q)
  const int *start;       // J + 1: subject j's rows are start[j] .. start[j + 1] - 1
  const double *X, *Z, *y;
  double *ZZ, *ZX, *Zy;   // per subject: q x q, q x p, q
  double *XX, *Xy;        // p x p, p
  double *Sc, *SiU, *Siw; // per subject: chol(S_j), S_j^-1 u_j, S_j^-1 L' Z_j'y_j
  double *v, *ze, *g;     // per subject, q each
  double *e;              // n
  double *M, *Mi, *b;     // p x p (chol), p x p, p
  double *qp1, *qp2;      // q x p scratch
  mi_sum_t *acc;          // p x p + p
  double r2;
  int reml;               // 1: REML; 0: maximum likelihood
} ls_t;


// The deviance at L (q x q, any), and d d / d L (q x q) in gm unless NULL.
// +Inf where H or M isn't positive definite (or r2 = 0).
static double ls_dev (ls_t *w, const double *L, double *gm) {

  int n = w->n, p = w->p, q = w->q, J = w->J, np = w->reml ? n - p : n;
  size_t qq = (size_t) q * q, qp = (size_t) q * p, pp = (size_t) p * p;
  mi_sum_t *Ma = w->acc, *ca = w->acc + pp;
  double A[LS_QMAX * LS_QMAX];

  for (size_t a = 0; a < pp; a++) Ma[a] = (mi_sum_t) { w->XX[a], 0 };
  for (int a = 0; a < p; a++) ca[a] = (mi_sum_t) { w->Xy[a], 0 };

  mi_sum_t ldS = { 0, 0 };
  for (int j = 0; j < J; j++) {
    const double *ZZ = w->ZZ + j * qq, *ZX = w->ZX + j * qp, *Zy = w->Zy + (size_t) j * q;
    double *Sc = w->Sc + j * qq, *SiU = w->SiU + j * qp, *Siw = w->Siw + (size_t) j * q;
    mm(ZZ, 0, L, 0, A, q, q, q);
    mm(L, 1, A, 0, Sc, q, q, q);
    for (int c = 0; c < q; c++) Sc[c + (size_t) q * c] += 1;
    double ld;
    if (!ls_chol(Sc, q, &ld)) return INFINITY;
    mi_sum_add(&ldS, ld);
    mm(L, 1, ZX, 0, SiU, q, q, p);
    mm(L, 1, Zy, 0, Siw, q, q, 1);
    // With S = C C' and V = C^-1 u: u' S^-1 u = V'V.
    for (int k = 0; k < p; k++) ls_fwd(Sc, q, SiU + (size_t) q * k);
    ls_fwd(Sc, q, Siw);
    for (int a = 0; a < p; a++) {
      const double *va = SiU + (size_t) q * a;
      for (int c = 0; c <= a; c++) {
        const double *vc = SiU + (size_t) q * c;
        double s = 0;
        for (int r = 0; r < q; r++) s += va[r] * vc[r];
        mi_sum_add(&Ma[a + (size_t) p * c], -s);
      }
      double s = 0;
      for (int r = 0; r < q; r++) s += va[r] * Siw[r];
      mi_sum_add(&ca[a], -s);
    }
    for (int k = 0; k < p; k++) ls_bwd(Sc, q, SiU + (size_t) q * k);
    ls_bwd(Sc, q, Siw);
  }

  double *M = w->M, *b = w->b;
  for (int a = 0; a < p; a++)
    for (int c = 0; c <= a; c++)
      M[a + (size_t) p * c] = M[c + (size_t) p * a] = mi_sum_get(Ma[a + (size_t) p * c]);
  double ldM;
  if (!ls_chol(M, p, &ldM)) return INFINITY;
  for (int a = 0; a < p; a++) b[a] = mi_sum_get(ca[a]);
  ls_fwd(M, p, b);
  ls_bwd(M, p, b);

  // Residuals, Z_j'e_j; then v_j and the penalized residuals: r2, and g_j
  // = Z_j'(e_j - Z_j L v_j) = Z_j'H_j^-1 e_j.
  mi_sum_t r2 = { 0, 0 };
  for (int j = 0; j < J; j++) {
    mi_sum_t ze[LS_QMAX] = { { 0, 0 } };
    for (int i = w->start[j]; i < w->start[j + 1]; i++) {
      double s = w->y[i];
      for (int k = 0; k < p; k++) s -= w->X[i + (size_t) n * k] * b[k];
      w->e[i] = s;
      for (int r = 0; r < q; r++) mi_sum_add(&ze[r], w->Z[i + (size_t) n * r] * w->e[i]);
    }
    double *zej = w->ze + (size_t) j * q, *v = w->v + (size_t) j * q, *g = w->g + (size_t) j * q;
    double Lv[LS_QMAX];
    for (int r = 0; r < q; r++) zej[r] = mi_sum_get(ze[r]);
    mm(L, 1, zej, 0, v, q, q, 1);
    ls_fwd(w->Sc + j * qq, q, v);
    ls_bwd(w->Sc + j * qq, q, v);
    mm(L, 0, v, 0, Lv, q, q, 1);
    for (int r = 0; r < q; r++) mi_sum_add(&r2, v[r] * v[r]);
    mi_sum_t gj[LS_QMAX] = { { 0, 0 } };
    for (int i = w->start[j]; i < w->start[j + 1]; i++) {
      double s = w->e[i];
      for (int r = 0; r < q; r++) s -= w->Z[i + (size_t) n * r] * Lv[r];
      mi_sum_add(&r2, s * s);
      for (int r = 0; r < q; r++) mi_sum_add(&gj[r], w->Z[i + (size_t) n * r] * s);
    }
    for (int r = 0; r < q; r++) g[r] = mi_sum_get(gj[r]);
  }
  w->r2 = mi_sum_get(r2);
  if (!(w->r2 > 0)) return INFINITY;

  double dev = w->reml ? mi_sum_get(ldS) + ldM + np * (1 + log(2 * M_PI * w->r2 / np))
                       : mi_sum_get(ldS) + np * (1 + log(2 * M_PI * w->r2 / np));
  if (!gm) return dev;

  //--------------------------------------------------------
  // The gradient: 2 Q L.
  //--------------------------------------------------------
  double *Mi = w->Mi, *B = w->qp1, *BM = w->qp2;
  if (w->reml) ls_chol_inv(M, p, Mi);
  mi_sum_t Q[LS_QMAX * LS_QMAX] = { { 0, 0 } };
  double F[LS_QMAX * LS_QMAX], G[LS_QMAX * LS_QMAX], T[LS_QMAX * LS_QMAX];
  double fac = np / w->r2;
  for (int j = 0; j < J; j++) {
    const double *ZZ = w->ZZ + j * qq, *ZX = w->ZX + j * qp, *g = w->g + (size_t) j * q;
    mm(L, 1, ZZ, 0, A, q, q, q);
    for (int c = 0; c < q; c++) { ls_fwd(w->Sc + j * qq, q, A + (size_t) q * c); ls_bwd(w->Sc + j * qq, q, A + (size_t) q * c); }
    mm(L, 0, A, 0, F, q, q, q);
    for (size_t a = 0; a < qq; a++) F[a] = -F[a];
    for (int c = 0; c < q; c++) F[c + (size_t) q * c] += 1;
    mm(ZZ, 0, F, 0, G, q, q, q);
    if (w->reml) {
      mm(F, 1, ZX, 0, B, q, q, p);
      mm(B, 0, Mi, 0, BM, q, p, p);
      mm(BM, 0, B, 1, T, q, p, q);
    }
    else for (size_t a = 0; a < qq; a++) T[a] = 0;
    for (int r = 0; r < q; r++)
      for (int c = 0; c < q; c++)
        mi_sum_add(&Q[r + (size_t) q * c], (G[r + (size_t) q * c] + G[c + (size_t) q * r]) / 2
          - T[r + (size_t) q * c] - fac * g[r] * g[c]);
  }
  double Qd[LS_QMAX * LS_QMAX];
  for (size_t a = 0; a < qq; a++) Qd[a] = mi_sum_get(Q[a]);
  mm(Qd, 0, L, 0, gm, q, q, q);
  for (size_t a = 0; a < qq; a++) gm[a] *= 2;
  return dev;
}


// The deviance (and gradient, unless NULL) at the estimated entries th.
static double ls_fg (ls_t *w, const double *th, double *g) {
  double L[LS_QMAX * LS_QMAX], gm[LS_QMAX * LS_QMAX];
  for (int i = 0; i < w->q * w->q; i++) L[i] = 0;
  for (int k = 0; k < w->Kt; k++) L[w->pos[k]] = th[k];
  double f = ls_dev(w, L, g ? gm : NULL);
  if (g) for (int k = 0; k < w->Kt; k++) g[k] = mi_isfinite(f) ? gm[w->pos[k]] : NAN;
  return f;
}


// Minimises the deviance over th[fr[0..nf-1]] (the others fixed) from th
// by BFGS with backtracking. Returns the deviance at the result (in th).
static double ls_bfgs (ls_t *w, double *th, const int *fr, int nf) {

  int K = w->Kt;
  double g[LS_TMAX], g1[LS_TMAX], th1[LS_TMAX], d[LS_TMAX], s[LS_TMAX], yv[LS_TMAX], Hy[LS_TMAX];
  double H[LS_TMAX * LS_TMAX];

  double f = ls_fg(w, th, g);
  if (!mi_isfinite(f)) return f;
  for (int a = 0; a < nf * nf; a++) H[a] = 0;
  for (int a = 0; a < nf; a++) H[a + nf * a] = 1;
  int scaled = 0;

  for (int it = 0; it < 500; it++) {

    double gmax = 0;
    for (int a = 0; a < nf; a++) if (fabs(g[fr[a]]) > gmax) gmax = fabs(g[fr[a]]);
    if (!(gmax > 1e-10)) break;

    double slope = 0;
    for (int a = 0; a < nf; a++) {
      double t = 0;
      for (int c = 0; c < nf; c++) t -= H[a + nf * c] * g[fr[c]];
      d[a] = t;
      slope += t * g[fr[a]];
    }
    if (!(slope < 0)) {  // # nocov start: no input found; rounding has made H not positive definite
      for (int a = 0; a < nf * nf; a++) H[a] = 0;
      for (int a = 0; a < nf; a++) H[a + nf * a] = 1;
      slope = 0;
      for (int a = 0; a < nf; a++) { d[a] = -g[fr[a]]; slope -= g[fr[a]] * g[fr[a]]; }
    }  // # nocov end
    double dmax = 0;
    for (int a = 0; a < nf; a++) if (fabs(d[a]) > dmax) dmax = fabs(d[a]);
    double alpha = dmax > 2 ? 2 / dmax : 1, f1 = INFINITY;
    int ok = 0;
    for (int ls = 0; ls < 60; ls++) {
      for (int k = 0; k < K; k++) th1[k] = th[k];
      for (int a = 0; a < nf; a++) th1[fr[a]] += alpha * d[a];
      f1 = ls_fg(w, th1, g1);
      if (mi_isfinite(f1) && f1 <= f + 1e-4 * alpha * slope) { ok = 1; break; }
      alpha /= 2;
    }
    if (!ok) break;

    double sy = 0, yy = 0, ss = 0;
    for (int a = 0; a < nf; a++) {
      s[a]  = alpha * d[a];
      yv[a] = g1[fr[a]] - g[fr[a]];
      sy += s[a] * yv[a]; yy += yv[a] * yv[a]; ss += s[a] * s[a];
    }
    if (sy > 1e-12 * sqrt(ss * yy)) {
      if (!scaled) {
        for (int a = 0; a < nf * nf; a++) H[a] *= sy / yy;
        scaled = 1;
      }
      double yHy = 0;
      for (int a = 0; a < nf; a++) {
        double t = 0;
        for (int c = 0; c < nf; c++) t += H[a + nf * c] * yv[c];
        Hy[a] = t;
        yHy += yv[a] * t;
      }
      for (int a = 0; a < nf; a++)
        for (int c = 0; c < nf; c++)
          H[a + nf * c] += (sy + yHy) * s[a] * s[c] / (sy * sy) - (Hy[a] * s[c] + s[a] * Hy[c]) / sy;
    }

    double df = f - f1;
    for (int k = 0; k < K; k++) { th[k] = th1[k]; g[k] = g1[k]; }
    f = f1;
    if (df <= 1e-15 * (1 + fabs(f)) && sqrt(ss) < 1e-9) break;
  }

  return f;
}


// Newton steps from th (all entries free): the Hessian from central
// differences of the gradient, damped where not positive definite; a step
// is taken only if it lowers the deviance. Near the minimum (steps below
// 1e-4) what a step gains is below the rounding of the deviance, and
// whether it seems to gain is chance, which would leave the estimates right
// to 1e-8 or so by its last bits: there a step may lose what rounding can,
// as long as the steps shrink.
static double ls_newton (ls_t *w, double *th, double f) {

  int K = w->Kt;
  double g[LS_TMAX], gp[LS_TMAX], gn[LS_TMAX], t1[LS_TMAX], H[LS_TMAX * LS_TMAX], C[LS_TMAX * LS_TMAX], d[LS_TMAX];

  double last = INFINITY;

  for (int it = 0; it < 6; it++) {
    double f0 = ls_fg(w, th, g);
    if (!mi_isfinite(f0)) break;
    for (int k = 0; k < K; k++) {
      double h = 1e-5 * (1 + fabs(th[k]));
      for (int l = 0; l < K; l++) t1[l] = th[l];
      t1[k] = th[k] + h;
      if (!mi_isfinite(ls_fg(w, t1, gp))) return f;
      t1[k] = th[k] - h;
      if (!mi_isfinite(ls_fg(w, t1, gn))) return f;
      for (int l = 0; l < K; l++) H[l + K * k] = (gp[l] - gn[l]) / (2 * h);
    }
    double hmax = 0;
    for (int a = 0; a < K; a++)
      for (int c = 0; c < a; c++) {
        double v = (H[a + K * c] + H[c + K * a]) / 2;
        H[a + K * c] = H[c + K * a] = v;
      }
    for (int a = 0; a < K; a++) if (fabs(H[a + K * a]) > hmax) hmax = fabs(H[a + K * a]);
    if (!(hmax > 0)) break;
    int ok = 0;
    for (double mu = 0; mu <= hmax; mu = mu == 0 ? 1e-10 * hmax : mu * 100) {
      for (int a = 0; a < K * K; a++) C[a] = H[a];
      for (int a = 0; a < K; a++) C[a + K * a] += mu;
      if (ls_chol(C, K, NULL)) { ok = 1; break; }
    }
    if (!ok) break;
    for (int a = 0; a < K; a++) d[a] = -g[a];
    ls_fwd(C, K, d);
    ls_bwd(C, K, d);
    for (int a = 0; a < K; a++) t1[a] = th[a] + d[a];
    double f1 = ls_fg(w, t1, NULL);
    double step = 0;
    for (int a = 0; a < K; a++) if (fabs(d[a]) > step) step = fabs(d[a]);
    int near = step < 1e-4;
    if (!(mi_isfinite(f1) && f1 <= f0 + (near ? 1e-12 * (1 + fabs(f0)) : 0)) || (near && step >= last)) break;
    for (int a = 0; a < K; a++) th[a] = t1[a];
    f    = f1;
    last = step;
    if (step < 1e-12) break;
  }
  return f;
}


//======================================================
// Kenward-Roger's pieces at the fit (ls_dev() at L just
// evaluated). Phi, PhiA: p x p; PP: K x (p x p), Phi P_k
// Phi; W: K x K. 0 if the information isn't invertible.
//======================================================
typedef struct {
  double *B, *D, *G, *G2, *SLB;   // per subject: q x p, q x p, q x q, q x q, q x p
  double *R, *R2;                 // n x p
  double *XH2X, *XH3X, *U, *T1, *T2, *P, *PhiP, *WP;   // p x p (P, PhiP, WP: K of them)
} ls_kr_t;

static int ls_kr (ls_t *w, ls_kr_t *k, const double *L, const int *er, const int *ec,
                  double *Phi, double *PhiA, double *PP, double *Wout) {

  int n = w->n, p = w->p, q = w->q, J = w->J, Kt = w->Kt, K = Kt + 1;
  size_t qq = (size_t) q * q, qp = (size_t) q * p, pp = (size_t) p * p;
  double s2 = w->r2 / (n - p), s4 = s2 * s2, s6 = s4 * s2;
  double A[LS_QMAX * LS_QMAX], F[LS_QMAX * LS_QMAX], Si[LS_QMAX * LS_QMAX], T[LS_QMAX * LS_QMAX];
  double E1[LS_QMAX * LS_QMAX], E2[LS_QMAX * LS_QMAX], BPB[LS_QMAX * LS_QMAX], BPD[LS_QMAX * LS_QMAX];

  ls_chol_inv(w->M, p, w->Mi);
  for (size_t a = 0; a < pp; a++) Phi[a] = s2 * w->Mi[a];

  // Per subject: F, G, G2, B, D, S^-1 L' B; tr(H_j^-2).
  mi_sum_t trH2 = { 0, 0 };
  for (int j = 0; j < J; j++) {
    const double *ZZ = w->ZZ + j * qq, *ZX = w->ZX + j * qp, *Sc = w->Sc + j * qq;
    double *B = k->B + j * qp, *D = k->D + j * qp, *G = k->G + j * qq, *G2 = k->G2 + j * qq, *SLB = k->SLB + j * qp;
    mm(L, 1, ZZ, 0, A, q, q, q);
    for (int c = 0; c < q; c++) { ls_fwd(Sc, q, A + (size_t) q * c); ls_bwd(Sc, q, A + (size_t) q * c); }
    mm(L, 0, A, 0, F, q, q, q);
    for (size_t a = 0; a < qq; a++) F[a] = -F[a];
    for (int c = 0; c < q; c++) F[c + (size_t) q * c] += 1;
    mm(ZZ, 0, F, 0, G, q, q, q);
    for (int r = 0; r < q; r++)
      for (int c = 0; c < r; c++) {
        double v = (G[r + (size_t) q * c] + G[c + (size_t) q * r]) / 2;
        G[r + (size_t) q * c] = G[c + (size_t) q * r] = v;
      }
    mm(F, 1, G, 0, G2, q, q, q);
    for (int r = 0; r < q; r++)
      for (int c = 0; c < r; c++) {
        double v = (G2[r + (size_t) q * c] + G2[c + (size_t) q * r]) / 2;
        G2[r + (size_t) q * c] = G2[c + (size_t) q * r] = v;
      }
    mm(F, 1, ZX, 0, B, q, q, p);
    mm(F, 1, B, 0, D, q, q, p);
    mm(L, 1, B, 0, SLB, q, q, p);
    for (int c = 0; c < p; c++) { ls_fwd(Sc, q, SLB + (size_t) q * c); ls_bwd(Sc, q, SLB + (size_t) q * c); }
    ls_chol_inv(Sc, q, Si);
    double t = (w->start[j + 1] - w->start[j]) - q;
    for (size_t a = 0; a < qq; a++) t += Si[a] * Si[a];
    mi_sum_add(&trH2, t);
  }

  // H^-1 X and H^-2 X, by rows; X'H^-2 X and X'H^-3 X.
  for (int j = 0; j < J; j++) {
    const double *SiU = w->SiU + j * qp, *SLB = k->SLB + j * qp;
    mm(L, 0, SiU, 0, w->qp1, q, q, p);
    mm(L, 0, SLB, 0, w->qp2, q, q, p);
    for (int i = w->start[j]; i < w->start[j + 1]; i++)
      for (int c = 0; c < p; c++) {
        double s = w->X[i + (size_t) n * c], s2r;
        for (int r = 0; r < q; r++) s -= w->Z[i + (size_t) n * r] * w->qp1[r + (size_t) q * c];
        k->R[i + (size_t) n * c] = s;
        s2r = s;
        for (int r = 0; r < q; r++) s2r -= w->Z[i + (size_t) n * r] * w->qp2[r + (size_t) q * c];
        k->R2[i + (size_t) n * c] = s2r;
      }
  }
  for (int a = 0; a < p; a++)
    for (int c = 0; c <= a; c++) {
      mi_sum_t s = { 0, 0 }, t = { 0, 0 };
      for (int i = 0; i < n; i++) {
        mi_sum_add(&s, k->R[i + (size_t) n * a] * k->R[i + (size_t) n * c]);
        mi_sum_add(&t, (k->R[i + (size_t) n * a] * k->R2[i + (size_t) n * c] +
              k->R2[i + (size_t) n * a] * k->R[i + (size_t) n * c]) / 2);
      }
      k->XH2X[a + (size_t) p * c] = k->XH2X[c + (size_t) p * a] = mi_sum_get(s);
      k->XH3X[a + (size_t) p * c] = k->XH3X[c + (size_t) p * a] = mi_sum_get(t);
    }

  // P_k and Phi P_k.
  for (size_t a = 0; a < pp; a++) k->P[a] = -k->XH2X[a] / s4;
  for (int t = 0; t < Kt; t++) {
    double *Pk = k->P + (size_t) (t + 1) * pp;
    int r = er[t], c = ec[t];
    for (int a = 0; a < p; a++)
      for (int b = 0; b <= a; b++) {
        mi_sum_t s = { 0, 0 };
        for (int j = 0; j < J; j++) {
          const double *B = k->B + j * qp;
          double ba_r = B[r + (size_t) q * a], ba_c = B[c + (size_t) q * a];
          double bb_r = B[r + (size_t) q * b], bb_c = B[c + (size_t) q * b];
          mi_sum_add(&s, r == c ? ba_r * bb_r : ba_r * bb_c + ba_c * bb_r);
        }
        Pk[a + (size_t) p * b] = Pk[b + (size_t) p * a] = -mi_sum_get(s) / s4;
      }
  }
  for (int t = 0; t < K; t++) mm(Phi, 0, k->P + (size_t) t * pp, 0, k->PhiP + (size_t) t * pp, p, p, p);

  // The expected information.
  double I[LS_KMAX * LS_KMAX];
  mi_sum_t I1[LS_KMAX * LS_KMAX] = { { 0, 0 } }, I2[LS_KMAX * LS_KMAX] = { { 0, 0 } };
  I1[0].s = mi_sum_get(trH2) / 2;
  {
    double s = 0;
    for (size_t a = 0; a < pp; a++) s += Phi[a] * k->XH3X[a];
    I2[0].s = s;
  }
  for (int j = 0; j < J; j++) {
    const double *B = k->B + j * qp, *D = k->D + j * qp, *G = k->G + j * qq, *G2 = k->G2 + j * qq;
    mm(B, 0, Phi, 0, w->qp1, q, p, p);
    mm(w->qp1, 0, B, 1, BPB, q, p, q);
    mm(w->qp1, 0, D, 1, BPD, q, p, q);    // B Phi D'
    for (int t = 0; t < Kt; t++) {
      mi_sum_add(&I1[t + 1], tr_e(G2, q, er[t], ec[t]) / 2);
      mi_sum_add(&I2[t + 1], tr_e(BPD, q, er[t], ec[t]));
      e_mul(G, q, er[t], ec[t], E1);           // E_t G
      for (int u = 0; u <= t; u++) {
        e_mul(G, q, er[u], ec[u], E2);         // E_u G
        mm(E1, 0, E2, 0, T, q, q, q);          // E_t G E_u G
        double tr = 0;
        for (int r = 0; r < q; r++) tr += T[r + (size_t) q * r];
        mi_sum_add(&I1[(t + 1) + K * (u + 1)], tr / 2);
        // tr(E_t G E_u B Phi B')
        e_mul(BPB, q, er[u], ec[u], E2);       // E_u B Phi B'
        mm(E1, 0, E2, 0, T, q, q, q);
        tr = 0;
        for (int r = 0; r < q; r++) tr += T[r + (size_t) q * r];
        mi_sum_add(&I2[(t + 1) + K * (u + 1)], tr);
      }
    }
  }
  for (int t = 0; t < K; t++)
    for (int u = 0; u <= t; u++) {
      double a1 = mi_sum_get(I1[t + K * u]);
      double a2 = mi_sum_get(I2[t + K * u]);
      double a3 = 0;
      const double *Pt = k->PhiP + (size_t) t * pp, *Pu = k->PhiP + (size_t) u * pp;
      for (int a = 0; a < p; a++)
        for (int c = 0; c < p; c++) a3 += Pt[a + (size_t) p * c] * Pu[c + (size_t) p * a];
      double v = a1 / s4 - a2 / s6 + a3 / 2;
      I[t + K * u] = I[u + K * t] = v;
    }
  double W[LS_KMAX * LS_KMAX];
  if (!ls_inv(I, K, W)) return 0;
  for (int a = 0; a < K * K; a++) Wout[a] = W[a];

  // U = sum_kl W_kl (Q_kl - P_k Phi P_l).
  mi_sum_t *Ua = w->acc;
  for (size_t a = 0; a < pp; a++) Ua[a] = (mi_sum_t) { W[0] * k->XH3X[a] / s6, 0 };
  for (int j = 0; j < J; j++) {
    const double *B = k->B + j * qp, *D = k->D + j * qp, *G = k->G + j * qq;
    // C = sum_{t,u >= 1} W_tu E_t G E_u, and Ce = sum_t W_0t E_t.
    double Cm[LS_QMAX * LS_QMAX] = { 0 }, Ce[LS_QMAX * LS_QMAX] = { 0 };
    for (int t = 0; t < Kt; t++) {
      double wt = W[(t + 1) * K];
      Ce[er[t] + (size_t) q * ec[t]] += wt;
      if (er[t] != ec[t]) Ce[ec[t] + (size_t) q * er[t]] += wt;
      e_mul(G, q, er[t], ec[t], E1);           // E_t G
      for (int u = 0; u < Kt; u++) {
        double wtu = W[(t + 1) + K * (u + 1)];
        // (E_t G) E_u: columns er[u], ec[u] of E_t G swapped in.
        for (int r = 0; r < q; r++) {
          Cm[r + (size_t) q * ec[u]] += wtu * E1[r + (size_t) q * er[u]];
          if (er[u] != ec[u]) Cm[r + (size_t) q * er[u]] += wtu * E1[r + (size_t) q * ec[u]];
        }
      }
    }
    mm(Cm, 0, B, 0, w->qp1, q, q, p);          // C B
    mm(Ce, 0, B, 0, w->qp2, q, q, p);          // Ce B
    for (int a = 0; a < p; a++)
      for (int c = 0; c < p; c++) {
        double s = 0;
        for (int r = 0; r < q; r++)
          s += B[r + (size_t) q * a] * w->qp1[r + (size_t) q * c]
             + D[r + (size_t) q * a] * w->qp2[r + (size_t) q * c]
             + w->qp2[r + (size_t) q * a] * D[r + (size_t) q * c];
        mi_sum_add(&Ua[a + (size_t) p * c], s / s6);
      }
  }
  // minus sum_k P_k (sum_l W_kl Phi P_l)
  for (int t = 0; t < K; t++) {
    double *WPt = k->WP + (size_t) t * pp;
    for (size_t a = 0; a < pp; a++) {
      double s = 0;
      for (int u = 0; u < K; u++) s += W[t + K * u] * k->PhiP[(size_t) u * pp + a];
      WPt[a] = s;
    }
    mm(k->P + (size_t) t * pp, 0, WPt, 0, k->T1, p, p, p);
    for (size_t a = 0; a < pp; a++) mi_sum_add(&Ua[a], -k->T1[a]);
  }
  for (size_t a = 0; a < pp; a++) k->U[a] = mi_sum_get(Ua[a]);
  for (int a = 0; a < p; a++)
    for (int c = 0; c < a; c++) {
      double v = (k->U[a + (size_t) p * c] + k->U[c + (size_t) p * a]) / 2;
      k->U[a + (size_t) p * c] = k->U[c + (size_t) p * a] = v;
    }
  mm(Phi, 0, k->U, 0, k->T1, p, p, p);
  mm(k->T1, 0, Phi, 0, k->T2, p, p, p);
  for (int a = 0; a < p; a++)
    for (int c = 0; c < p; c++)
      PhiA[a + (size_t) p * c] = Phi[a + (size_t) p * c] + (k->T2[a + (size_t) p * c] + k->T2[c + (size_t) p * a]);

  for (int t = 0; t < K; t++) {
    double *PPt = PP + (size_t) t * pp;
    mm(k->PhiP + (size_t) t * pp, 0, Phi, 0, PPt, p, p, p);
    for (int a = 0; a < p; a++)
      for (int c = 0; c < a; c++) {
        double v = (PPt[a + (size_t) p * c] + PPt[c + (size_t) p * a]) / 2;
        PPt[a + (size_t) p * c] = PPt[c + (size_t) p * a] = v;
      }
  }
  return 1;
}


//======================================================
// Workers: one metric (column) at a time.
//======================================================
static ysrc_t        als_src;
static const double *als_X, *als_Zt, *als_T, *als_Ti, *als_theta;
static const int    *als_grp;
static int           als_n, als_p, als_q, als_m, als_J, als_Kt, als_diag, als_reml;
static int           als_pos[LS_TMAX], als_er[LS_TMAX], als_ec[LS_TMAX];
static double       *als_mem;
static mi_sum_t     *als_acc;
static int          *als_imem;
static double       *als_coef, *als_vc, *als_va, *als_pp, *als_w, *als_th, *als_psi;
static double       *als_sigma, *als_dev, *als_mean;
static int          *als_sing, *als_nobs, *als_ngrp;

static size_t als_doubles (int n, int p, int q, int J) {
  size_t qq = (size_t) q * q, qp = (size_t) q * p, pp = (size_t) p * p;
  int K = q * (q + 1) / 2 + 1;
  return (size_t) n * p + (size_t) n * q + 3 * (size_t) n   // X, Z, y, ybuf, e
    + (size_t) J * (2 * qq + 3 * qp + 4 * (size_t) q)         // ZZ, Sc; ZX, SiU, (spare); Zy, Siw, v, ze
    + (size_t) J * q                                          // g
    + 2 * pp + 2 * (size_t) p + 2 * qp                        // XX, Mi; Xy, b; qp1, qp2
    + pp                                                      // M
    + (size_t) J * (3 * qp + 2 * qq) + 2 * (size_t) n * p     // B, D, SLB; G, G2; R, R2
    + 5 * pp + 3 * (size_t) K * pp                            // XH2X, XH3X, U, T1, T2; P, PhiP, WP
    + 2 * pp + (size_t) K * pp                                // Phi, PhiA; PP
    + 16;
}

static void *als_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = als_n, p = als_p, q = als_q, m = als_m, J = als_J, Kt = als_Kt, K = Kt + 1;
  size_t qq = (size_t) q * q, qp = (size_t) q * p, pp = (size_t) p * p;

  double *mem = als_mem + (size_t) thread_i * als_doubles(n, p, q, J);
  ls_t w;
  ls_kr_t k;
  double *Xo   = mem;  mem += (size_t) n * p;
  double *Zo   = mem;  mem += (size_t) n * q;
  double *yo   = mem;  mem += n;
  double *ybuf = mem;  mem += n;
  w.e   = mem;  mem += n;
  w.ZZ  = mem;  mem += J * qq;
  w.Sc  = mem;  mem += J * qq;
  w.ZX  = mem;  mem += J * qp;
  w.SiU = mem;  mem += J * qp;
  mem += J * qp;
  w.Zy  = mem;  mem += (size_t) J * q;
  w.Siw = mem;  mem += (size_t) J * q;
  w.v   = mem;  mem += (size_t) J * q;
  w.ze  = mem;  mem += (size_t) J * q;
  w.g   = mem;  mem += (size_t) J * q;
  w.XX  = mem;  mem += pp;
  w.Mi  = mem;  mem += pp;
  w.Xy  = mem;  mem += p;
  w.b   = mem;  mem += p;
  w.qp1 = mem;  mem += qp;
  w.qp2 = mem;  mem += qp;
  w.M   = mem;  mem += pp;
  k.B   = mem;  mem += J * qp;
  k.D   = mem;  mem += J * qp;
  k.SLB = mem;  mem += J * qp;
  k.G   = mem;  mem += J * qq;
  k.G2  = mem;  mem += J * qq;
  k.R   = mem;  mem += (size_t) n * p;
  k.R2  = mem;  mem += (size_t) n * p;
  k.XH2X = mem; mem += pp;
  k.XH3X = mem; mem += pp;
  k.U   = mem;  mem += pp;
  k.T1  = mem;  mem += pp;
  k.T2  = mem;  mem += pp;
  k.P   = mem;  mem += (size_t) K * pp;
  k.PhiP = mem; mem += (size_t) K * pp;
  k.WP  = mem;  mem += (size_t) K * pp;
  double *Phi  = mem;  mem += pp;
  double *PhiA = mem;  mem += pp;
  double *PP   = mem;

  w.acc = als_acc + (size_t) thread_i * (pp + p + 2);
  int *imem  = als_imem + (size_t) thread_i * (2 * (size_t) n + 3 * (size_t) J + 4);
  int *grp   = imem;
  int *map   = grp + n;
  int *start = map + J + 1;
  int *fill  = start + J + 2;

  w.p = p; w.q = q; w.Kt = Kt; w.reml = als_reml;
  for (int t = 0; t < Kt; t++) w.pos[t] = als_pos[t];
  w.X = Xo; w.Z = Zo; w.y = yo; w.start = start;

  for (int c = thread_i; c < m; c += n_threads) {

    const double *y = ysrc_column(&als_src, c, ybuf);

    // The observed rows, sorted by subject (renumbered in order).
    for (int j = 0; j < J; j++) map[j] = -1;
    for (int i = 0; i < n; i++) if (!mi_isnan(y[i])) map[als_grp[i]] = 0;
    int Jo = 0;
    for (int j = 0; j < J; j++) map[j] = map[j] == 0 ? Jo++ : -1;
    for (int j = 0; j <= Jo; j++) start[j] = 0;
    int n_obs = 0;
    for (int i = 0; i < n; i++) if (!mi_isnan(y[i])) { start[map[als_grp[i]] + 1]++; n_obs++; }
    for (int j = 0; j < Jo; j++) start[j + 1] += start[j];
    for (int j = 0; j < Jo; j++) fill[j] = start[j];
    for (int i = 0; i < n; i++) {
      if (mi_isnan(y[i])) continue;
      int r = fill[map[als_grp[i]]]++;
      grp[r] = i;
    }
    for (int r = 0; r < n_obs; r++) {
      int i = grp[r];
      yo[r] = y[i];
      for (int a = 0; a < p; a++) Xo[r + (size_t) n_obs * a] = als_X[i + (size_t) n * a];
      for (int a = 0; a < q; a++) Zo[r + (size_t) n_obs * a] = als_Zt[i + (size_t) n * a];
    }

    als_nobs[c] = n_obs;
    als_ngrp[c] = Jo;
    als_mean[c] = mi_mean(yo, (size_t) n_obs, 0);
    als_sigma[c] = als_dev[c] = NAN;
    als_sing[c] = MI_NA_INT;
    for (int t = 0; t < Kt; t++) als_th[c + (size_t) m * t] = NAN;
    for (size_t a = 0; a < qq; a++) als_psi[c + m * a] = NAN;
    for (int a = 0; a < p; a++) als_coef[c + (size_t) m * a] = NAN;
    for (size_t a = 0; a < pp; a++) als_vc[c + m * a] = als_va[c + m * a] = NAN;
    for (size_t a = 0; a < pp * K; a++) als_pp[c + m * a] = NAN;
    for (int a = 0; a < K * K; a++) als_w[c + (size_t) m * a] = NAN;
    if (n_obs - p < 1 || Jo < 2 || n_obs <= Jo * q) continue;

    // Cross-products, per subject and overall.
    w.n = n_obs; w.J = Jo;
    for (int j = 0; j < Jo; j++)
      for (int r = 0; r < q; r++) {
        for (int s = 0; s <= r; s++) {
          mi_sum_t t = { 0, 0 };
          for (int i = start[j]; i < start[j + 1]; i++) mi_sum_add(&t, Zo[i + (size_t) n_obs * r] * Zo[i + (size_t) n_obs * s]);
          w.ZZ[j * qq + r + (size_t) q * s] = w.ZZ[j * qq + s + (size_t) q * r] = mi_sum_get(t);
        }
        for (int a = 0; a < p; a++) {
          mi_sum_t t = { 0, 0 };
          for (int i = start[j]; i < start[j + 1]; i++) mi_sum_add(&t, Zo[i + (size_t) n_obs * r] * Xo[i + (size_t) n_obs * a]);
          w.ZX[j * qp + r + (size_t) q * a] = mi_sum_get(t);
        }
        mi_sum_t t = { 0, 0 };
        for (int i = start[j]; i < start[j + 1]; i++) mi_sum_add(&t, Zo[i + (size_t) n_obs * r] * yo[i]);
        w.Zy[(size_t) j * q + r] = mi_sum_get(t);
      }
    for (int a = 0; a < p; a++) {
      for (int b = 0; b <= a; b++) {
        mi_sum_t t = { 0, 0 };
        for (int i = 0; i < n_obs; i++) mi_sum_add(&t, Xo[i + (size_t) n_obs * a] * Xo[i + (size_t) n_obs * b]);
        w.XX[a + (size_t) p * b] = w.XX[b + (size_t) p * a] = mi_sum_get(t);
      }
      mi_sum_t t = { 0, 0 };
      for (int i = 0; i < n_obs; i++) mi_sum_add(&t, Xo[i + (size_t) n_obs * a] * yo[i]);
      w.Xy[a] = mi_sum_get(t);
    }

    //------------------------------------------------------
    // The fit, or L at the given theta.
    //------------------------------------------------------
    double L[LS_QMAX * LS_QMAX], Lo[LS_QMAX * LS_QMAX], th[LS_TMAX];
    double dev;
    if (als_theta) {
      for (size_t a = 0; a < qq; a++) Lo[a] = 0;
      for (int t = 0; t < Kt; t++) Lo[als_pos[t]] = als_theta[c + (size_t) m * t];
      mm(als_Ti, 0, Lo, 0, L, q, q, q);
      dev = ls_dev(&w, L, NULL);
    }
    else {
      double thA[LS_TMAX], thB[LS_TMAX], fA, fB;
      int fr[LS_TMAX];
      for (int t = 0; t < Kt; t++) fr[t] = t;

      // lme4's start: L = I on the original scale, so L~ L~' = Ti Ti'.
      double TT[LS_QMAX * LS_QMAX];
      mm(als_Ti, 0, als_Ti, 1, TT, q, q, q);
      if (als_diag) for (int r = 0; r < q; r++) for (int s = 0; s < q; s++) if (r != s) TT[r + (size_t) q * s] = 0;
      ls_chol(TT, q, NULL);
      for (int t = 0; t < Kt; t++) thA[t] = TT[als_pos[t]];
      fA = ls_bfgs(&w, thA, fr, Kt);

      // The random intercept's fit, then small slopes.
      for (int t = 0; t < Kt; t++) thB[t] = 0;
      thB[0] = 1;
      int fr0 = 0;
      ls_bfgs(&w, thB, &fr0, 1);
      thB[0] = fabs(thB[0]) > 0.05 ? fabs(thB[0]) : 0.05;
      for (int t = 1; t < Kt; t++) if (als_er[t] == als_ec[t]) thB[t] = 0.1;
      fB = ls_bfgs(&w, thB, fr, Kt);

      int useB = mi_isfinite(fB) && !(fA <= fB);
      for (int t = 0; t < Kt; t++) th[t] = useB ? thB[t] : thA[t];
      double f = useB ? fB : fA;
      if (!mi_isfinite(f)) continue;
      ls_newton(&w, th, f);
      for (size_t a = 0; a < qq; a++) L[a] = 0;
      for (int t = 0; t < Kt; t++) L[als_pos[t]] = th[t];
      dev = ls_dev(&w, L, NULL);
    }
    // (A fit without residuals is no fit: what is left of them, and all that is
    // made of it, is rounding.)
    if (!mi_isfinite(dev) || (!als_theta && !(w.r2 > lmm_nothing(yo, n_obs)))) continue;

    // lme4's theta: the Cholesky factor of T L~ L~' T' (zero columns where
    // it is singular), or its entries as given.
    double Pr[LS_QMAX * LS_QMAX], TL[LS_QMAX * LS_QMAX];
    mm(als_T, 0, L, 0, TL, q, q, q);
    mm(TL, 0, TL, 1, Pr, q, q, q);
    // A standard deviation that is 0 but for rounding (1e-8 of the residuals'
    // on the scaled columns, or of the sum it is left from) is 0, and has no
    // correlation: that of what is left differs by its last bits.
    if (!als_theta) for (int r = 0; r < q; r++) {
      double size = 0;
      for (int l = 0; l < q; l++) {
        double v = 0;
        for (int k = 0; k < q; k++) v += L[l + (size_t) q * k] * L[l + (size_t) q * k];
        size += fabs(als_T[r + (size_t) q * l]) * (v > 1 ? sqrt(v) : 1);
      }
      if (!(Pr[r + (size_t) q * r] > 1e-16 * size * size)) for (int l = 0; l < q; l++) Pr[r + (size_t) q * l] = Pr[l + (size_t) q * r] = 0;
    }
    double s2 = w.r2 / (als_reml ? n_obs - p : n_obs);
    for (size_t a = 0; a < qq; a++) als_psi[c + m * a] = s2 * Pr[a];
    int sing = 0;
    if (als_theta) {
      for (int t = 0; t < Kt; t++) {
        als_th[c + (size_t) m * t] = als_theta[c + (size_t) m * t];
        if (als_er[t] == als_ec[t] && als_theta[c + (size_t) m * t] < 1e-4) sing = 1;
      }
    }
    else {
      double C[LS_QMAX * LS_QMAX] = { 0 };
      double scale = 0;
      for (int r = 0; r < q; r++) if (Pr[r + (size_t) q * r] > scale) scale = Pr[r + (size_t) q * r];
      for (int s = 0; s < q; s++) {
        double d = Pr[s + (size_t) q * s];
        for (int l = 0; l < s; l++) d -= C[s + (size_t) q * l] * C[s + (size_t) q * l];
        if (!(d > 1e-15 * scale) || als_diag) {
          if (als_diag) C[s + (size_t) q * s] = sqrt(Pr[s + (size_t) q * s] > 0 ? Pr[s + (size_t) q * s] : 0);
          continue;
        }
        double css = sqrt(d);
        C[s + (size_t) q * s] = css;
        for (int r = s + 1; r < q; r++) {
          double t = Pr[r + (size_t) q * s];
          for (int l = 0; l < s; l++) t -= C[r + (size_t) q * l] * C[s + (size_t) q * l];
          C[r + (size_t) q * s] = t / css;
        }
      }
      for (int t = 0; t < Kt; t++) {
        als_th[c + (size_t) m * t] = C[als_pos[t]];
        if (als_er[t] == als_ec[t] && C[als_pos[t]] < 1e-4) sing = 1;
      }
    }

    als_sing[c]  = sing;
    als_sigma[c] = sqrt(s2);
    als_dev[c]   = dev;
    for (int a = 0; a < p; a++) als_coef[c + (size_t) m * a] = w.b[a];

    if (!als_reml) {
      // Var(b) = s^2 M^-1 (M holds its Cholesky factor); no Kenward-Roger.
      ls_chol_inv(w.M, p, w.Mi);
      for (size_t a = 0; a < pp; a++) als_vc[c + m * a] = s2 * w.Mi[a];
      continue;
    }
    double Wk[LS_KMAX * LS_KMAX];
    int ok = ls_kr(&w, &k, L, als_er, als_ec, Phi, PhiA, PP, Wk);
    for (size_t a = 0; a < pp; a++) als_vc[c + m * a] = Phi[a];
    if (!ok) continue;
    for (size_t a = 0; a < pp; a++) als_va[c + m * a] = PhiA[a];
    for (size_t a = 0; a < pp * K; a++) als_pp[c + m * a] = PP[a];
    for (int a = 0; a < K * K; a++) als_w[c + (size_t) m * a] = Wk[a];
  }

  return NULL;
}


//======================================================
// Mixed models with random slopes, one per response. X: n x
// p design (full rank); src: the m responses of n samples
// (NaN missing); groups: each sample's subject, 1..J; Z: n x
// q (1 <= q <= LS_QMAX), the random columns (the first all
// ones); diag: 1 for `||`; theta: NULL to fit, or m x Kt
// (lme4's theta; Kt = q with diag, else q (q + 1) / 2) to
// evaluate there (for the tests); reml: 1 for REML, 0 for
// maximum likelihood. Each response is fitted to its
// observed rows. res: the results' memory. The
// Kenward-Roger pieces are NaN for ML fits.
//======================================================
void lmm_slopes(
    const ysrc_t *src, int p, const double *X, const int *groups, int q, const double *Z,
    int diag, const double *theta, int reml, int n_thr, lmm_slopes_result_t *res ) {

  int n = src->n, m = src->m;
  als_src = *src;

  int *grp = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  int J = 0;
  for (int i = 0; i < n; i++) {
    grp[i] = groups[i] - 1;
    if (grp[i] < 0) mi_error("`groups` must be positive codes.");  // # nocov
    if (grp[i] + 1 > J) J = grp[i] + 1;
  }

  // The entries of L: column-major lower triangle, or the diagonal.
  int Kt = 0;
  for (int c = 0; c < q; c++)
    for (int r = c; r < q; r++) {
      if (diag && r != c) continue;
      als_pos[Kt] = r + q * c; als_er[Kt] = r; als_ec[Kt] = c; Kt++;
    }

  // Z T: columns after the first centred (unless diag) and scaled.
  double *T  = (double *) mi_alloc((size_t) q * q, sizeof(double));
  double *Ti = (double *) mi_alloc((size_t) q * q, sizeof(double));
  double *Zt = (double *) mi_alloc((size_t) n * q, sizeof(double));
  for (int a = 0; a < q * q; a++) T[a] = Ti[a] = 0;
  T[0] = Ti[0] = 1;
  for (int c = 1; c < q; c++) {
    mi_sum_t s = { 0, 0 }, ss = { 0, 0 };
    for (int i = 0; i < n; i++) mi_sum_add(&s, Z[i + (size_t) n * c]);
    double mu = mi_sum_div(s, n);
    for (int i = 0; i < n; i++) { double d = Z[i + (size_t) n * c] - mu; mi_sum_add(&ss, d * d); }
    double sd = n > 1 ? sqrt(mi_sum_div(ss, n - 1)) : 1;
    if (!(sd > 0)) sd = 1;
    if (diag) mu = 0;
    T[c + q * c] = 1 / sd;  T[q * c] = -mu / sd;
    Ti[c + q * c] = sd;     Ti[q * c] = mu;
  }
  mm(Z, 0, T, 0, Zt, n, q, q);

  als_coef  = res->coef;
  als_vc    = res->vcov;
  als_va    = res->vcov_adj;
  als_pp    = res->kr_p;
  als_w     = res->kr_w;
  als_th    = res->theta;
  als_psi   = res->psi;

  int nt = threads_for(n_thr, (double) m * n * (p + q) * (p + q) * 400, 1e6);

  als_X     = X;
  als_Zt    = Zt;
  als_T     = T;
  als_Ti    = Ti;
  als_theta = theta;
  als_grp   = grp;
  als_n     = n;
  als_p     = p;
  als_q     = q;
  als_m     = m;
  als_J     = J;
  als_Kt    = Kt;
  als_diag  = diag;
  als_reml  = reml;
  als_sigma = res->sigma;
  als_dev   = res->deviance;
  als_sing  = res->singular;
  als_nobs  = res->n;
  als_ngrp  = res->n_groups;
  als_mean  = res->mean;
  als_mem   = (double *) mi_alloc((size_t) nt * als_doubles(n, p, q, J), sizeof(double));
  als_acc   = mi_alloc_sums((size_t) nt * ((size_t) p * p + p + 2));
  als_imem  = (int *) mi_alloc((size_t) nt * (2 * (size_t) n + 3 * (size_t) J + 4), sizeof(int));

  run_parallel(als_worker, nt, m < 100 ? 100 : m);
}

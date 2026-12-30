// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit


/*
 * Sparse partial least squares discriminant analysis (splsda()) and its
 * cross-validation (splsda_tune()), written from Lê Cao et al. (2008,
 * 2011): a clean-room implementation. mixOmics' splsda() (GPL) was run
 * only to compare outputs; its source was not read.
 *
 * sPLS-DA is plsda.c's PLS regression (mode A, regression deflation of X
 * and Y) with an L1 penalty on each component's X weights. With X_a and
 * Y_a the deflated (centred, scaled) table and dummy matrix before
 * component a, and M = X_a' Y_a (p x g), Lê Cao et al. (2008) start from
 * M's top singular vectors (u, v) and iterate
 *
 *     u <- S(M v, lambda) / |S(M v, lambda)|      (S: soft-thresholding)
 *     v <- M' u / |M' u|                          (Y is not penalized)
 *
 * until the squared change in u is below `tol` (at most `max_iters`
 * times). lambda is set so that `keep` features stay non-zero: the
 * features whose |(M v)_j| is at least the keep-th largest are kept, and
 * the soft-threshold is the largest |(M v)_j| of the features dropped
 * (mixOmics' `keepX`, and its rule for ties, read from its outputs: every
 * feature tied at the keep-th value is kept). Then, as in plsda.c,
 *
 *     t = X_a u,  p = X_a' t / t't,  q = Y_a' t / t't,
 *     X_{a+1} = X_a - t p',  Y_{a+1} = Y_a - t q'.
 *
 * With keep = p there is no thresholding: u converges at once to M's top
 * singular vector, plsda()'s weights.
 *
 * Scores of new samples (predictions): T = X_new W (P'W)^-1, X_new centred
 * and scaled by the training table's means and standard deviations
 * (pca_table_stats()). P'W is upper triangular with a unit diagonal (in
 * exact arithmetic), since X_a w_b = 0 for b < a.
 *
 * The table is pca.c's matrix-free A = J Z D^-1 (pca_table_init()), and
 * X_a is plsda.c's pls_x_t: nothing of size n x p is formed, and sparse
 * tables stay sparse. Cross-validation fits its folds one after another,
 * with the products inside each fit threaded. The products sum
 * in fixed blocks, and everything else runs in a fixed order on the main
 * thread, so results are identical for any number of threads.
 *
 * For diablo(), spls_soft_threshold() is the shared sparse
 * step; spls_project() the shared prediction of scores.
 */

#include "mieco_core.h"
#include "select.h"
#include "splsda.h"

#include <float.h> // DBL_EPSILON


//======================================================
// Soft-thresholding to `keep` features: v (length p) in
// place. Every feature whose |v_j| is at least the
// keep-th largest |v| is kept (so ties at that value,
// to 1e-11 of it, keep more than `keep`), shrunk towards
// 0 by the largest |v| of the features dropped. `work` needs p
// doubles. Returns the number of non-zero entries.
//======================================================
int spls_soft_threshold(double *v, int p, int keep, double *work) {

  int nz = 0;

  if (keep >= p) {
    for (int j = 0; j < p; j++) if (v[j] != 0) nz++;
    return nz;
  }

  for (int j = 0; j < p; j++) work[j] = fabs(v[j]);
  select_kth(work, p, p - keep);
  double ak = work[p - keep] * (1 - 1e-11); // The keep-th largest |v|.

  double lam = 0; // The largest |v| below it.
  for (int j = 0; j < p; j++) {
    double a = fabs(v[j]);
    if (a < ak && a > lam) lam = a;
  }

  for (int j = 0; j < p; j++) {
    double a = fabs(v[j]);
    if (a >= ak && a > lam) { v[j] = (v[j] > 0) ? a - lam : lam - a; nz++; }
    else                    { v[j] = 0; }
  }

  return nz;
}



//======================================================
// Scores of new samples: out (n x k) = X_new Ws, where
// X_new = (Z - 1 mu') diag(w) and Z is the normalized
// new table `em` (zeros count as em->clr_vec[i] for
// CLR, as in pca.c). `a` needs (p + 2) * k doubles of
// scratch.
//======================================================
void spls_project(
    const ecomatrix_t *em, const double *mu, const double *w,
    const double *Ws, int p, int k, double *out, double *a ) {

  int     n  = em->n_samples;
  double *c  = a + (size_t) p * k;  // mu' diag(w) Ws
  double *s  = c + k;               // 1' diag(w) Ws
  const double *z0v = em->clr_vec;

  for (int b = 0; b < k; b++) {
    double cb = 0, sb = 0;
    for (int j = 0; j < p; j++) {
      double ab = w[j] * Ws[(size_t) b * p + j];
      a[(size_t) b * p + j] = ab;
      cb += mu[j] * ab;
      sb += ab;
    }
    c[b] = cb;
    s[b] = sb;
  }

  for (int i = 0; i < n; i++) {
    double z0 = z0v ? z0v[i] : 0;
    for (int b = 0; b < k; b++) {
      const double *ab  = a + (size_t) b * p;
      double        acc = z0 * s[b] - c[b];
      for (int e = em->pos_vec[i]; e < em->pos_vec[i + 1]; e++)
        acc += (em->val_vec[e] - z0) * ab[em->otu_vec[e]];
      out[(size_t) b * n + i] = acc;
    }
  }
}



//======================================================
// Ws = W (P'W)^-1, for W and P p x k (back-substitution:
// P'W is upper triangular).
//======================================================
static void spls_rotations(const double *W, const double *P, int p, int k, double *Ws) {

  for (int b = 0; b < k; b++) {
    double *wsb = Ws + (size_t) b * p;
    memcpy(wsb, W + (size_t) b * p, (size_t) p * sizeof(double));
    for (int c = 0; c < b; c++) {
      double r = lz_dot(P + (size_t) c * p, W + (size_t) b * p, p);
      const double *wsc = Ws + (size_t) c * p;
      for (int j = 0; j < p; j++) wsb[j] -= wsc[j] * r;
    }
    double rbb = lz_dot(P + (size_t) b * p, W + (size_t) b * p, p);
    for (int j = 0; j < p; j++) wsb[j] /= rbb;
  }
}



//======================================================
// The fit: workspace and one component.
//======================================================
typedef struct {
  int     n, p, g;
  int     max_iters;
  double  tol;
  double *Y;     // n x g, deflated in place.
  double *M;     // p x g
  double *v;     // g
  double *z;     // p
  double *work;  // p
  double  sv1;   // The first component's top singular value.
} spls_ws_t;


static void spls_ws_init(spls_ws_t *ws, int n, int p, int g, int max_iters, double tol) {
  ws->n = n; ws->p = p; ws->g = g;
  ws->max_iters = max_iters;
  ws->tol  = tol;
  ws->Y    = (double *) mi_alloc((size_t) n * g, sizeof(double));
  ws->M    = (double *) mi_alloc((size_t) p * g, sizeof(double));
  ws->v    = (double *) mi_alloc(g, sizeof(double));
  ws->z    = (double *) mi_alloc(p, sizeof(double));
  ws->work = (double *) mi_alloc(p, sizeof(double));
  ws->sv1  = 0;
}


// Fits component x->k with `keep` features: weights w
// (p), scores t (n), loadings pl (p) and Y loadings q
// (g), then deflates X and Y. Returns 1 if fitted, 0 if
// what is left of X has no covariance with Y (nothing
// changed). Sets *iters and *conv.
static int spls_component(
    pls_x_t *x, spls_ws_t *ws, int keep,
    double *w, double *t, double *pl, double *q, int *iters, int *conv ) {

  int     n = ws->n, p = ws->p, g = ws->g;
  double *Y = ws->Y, *M = ws->M, *v = ws->v;

  *iters = 0;
  *conv  = 1;

  // Columns of Y that are all but 0 become 0 (as plsda.c).
  for (int c = 0; c < g; c++) {
    double *y = Y + (size_t) c * n;
    int     zero = 1;
    for (int i = 0; i < n && zero; i++) if (!(fabs(y[i]) < 10 * DBL_EPSILON)) zero = 0;
    if (zero) memset(y, 0, (size_t) n * sizeof(double));
  }

  // Start: M's top singular vectors.
  double s = pls_weights(x, Y, g, M, w);
  if (x->k == 0) ws->sv1 = s;
  if (!(s > 0) || s <= sqrt(DBL_EPSILON) * ws->sv1) return 0;

  for (int c = 0; c < g; c++) v[c] = lz_dot(M + (size_t) c * p, w, p);
  double nv = sqrt(lz_dot(v, v, g));
  for (int c = 0; c < g; c++) v[c] /= nv;

  // u <- S(M v) / |.|, v <- M'u / |.|, until u settles.
  *conv = 0;
  for (int it = 1; it <= ws->max_iters; it++) {

    double *z = ws->z;
    for (int j = 0; j < p; j++) {
      double sj = 0;
      for (int c = 0; c < g; c++) sj += M[(size_t) c * p + j] * v[c];
      z[j] = sj;
    }
    spls_soft_threshold(z, p, keep, ws->work);
    double nz = sqrt(lz_dot(z, z, p));
    if (!(nz > 0)) return 0; // # nocov

    double d = 0;
    for (int j = 0; j < p; j++) {
      double u = z[j] / nz;
      d   += (u - w[j]) * (u - w[j]);
      w[j] = u;
    }

    for (int c = 0; c < g; c++) v[c] = lz_dot(M + (size_t) c * p, w, p);
    nv = sqrt(lz_dot(v, v, g));
    if (nv > 0) for (int c = 0; c < g; c++) v[c] /= nv;

    *iters = it;
    if (d < ws->tol) { *conv = 1; break; }
  }

  // Scores, loadings, Y loadings; deflate.
  pls_x_mult(x, w, t);
  double tt = lz_dot(t, t, n);
  if (!(tt > 0)) return 0; // # nocov

  pls_xt_mult(x, t, 1, pl);
  for (int j = 0; j < p; j++) pl[j] /= tt;

  for (int c = 0; c < g; c++) q[c] = lz_dot(Y + (size_t) c * n, t, n) / tt;

  for (int c = 0; c < g; c++) {
    double *y = Y + (size_t) c * n;
    for (int i = 0; i < n; i++) y[i] -= t[i] * q[c];
  }
  pls_x_deflate(x, t, pl);

  return 1;
}



//======================================================
// The fit, on the n x g matrix y_in (centred and, if the
// table is scaled, scaled dummies); keep (length max_k):
// the features kept per component. Fills `fit` (see
// splsda.h) with the fit->k <= max_k components fitted,
// each flipped so that its largest score is positive.
//======================================================
void splsda_fit(
    const pca_table_t *tbl, const double *y_in, int g, const int *keep,
    int max_k, int max_iters, double tol, int n_threads, spls_fit_t *fit ) {

  int n = tbl->n, p = tbl->p;

  pls_x_t x = {
    .n = n, .p = p, .k = 0, .max_k = max_k, .n_threads = n_threads, .tbl = tbl,
    .T = (double *) mi_alloc((size_t) n * max_k, sizeof(double)),
    .P = (double *) mi_alloc((size_t) p * max_k, sizeof(double)) };

  spls_ws_t ws;
  spls_ws_init(&ws, n, p, g, max_iters, tol);
  memcpy(ws.Y, y_in, (size_t) n * g * sizeof(double));

  double *W   = (double *) mi_alloc((size_t) p * max_k, sizeof(double));
  double *Q   = (double *) mi_alloc((size_t) g * max_k, sizeof(double));
  double *ev  = (double *) mi_alloc(max_k, sizeof(double));
  int    *its = (int *)    mi_alloc(max_k, sizeof(int));
  int    *cvg = (int *)    mi_alloc(max_k, sizeof(int));
  double *t   = (double *) mi_alloc(n, sizeof(double));
  double *pl  = (double *) mi_alloc(p, sizeof(double));
  int     k   = 0;

  for (int a = 0; a < max_k; a++) {
    double *w = W + (size_t) a * p;
    if (!spls_component(&x, &ws, keep[a], w, t, pl, Q + (size_t) a * g, its + a, cvg + a))
      break;
    ev[a] = lz_dot(t, t, n) * lz_dot(pl, pl, p) / (n - 1);
    k     = a + 1;
    if (mi_interrupted()) { free_all(); mi_error("Interrupted."); } // # nocov
  }

  for (int a = 0; a < k; a++) {

    double *ta = x.T + (size_t) a * n;
    double sgn = (ta[lz_sign_index(ta, n)] < 0) ? -1 : 1;

    for (int i = 0; i < n; i++) ta[i] = sgn * ta[i];
    for (int j = 0; j < p; j++) {
      W[(size_t) a * p + j]   = sgn * W[(size_t) a * p + j];
      x.P[(size_t) a * p + j] = sgn * x.P[(size_t) a * p + j];
    }
    for (int c = 0; c < g; c++) Q[(size_t) a * g + c] = sgn * Q[(size_t) a * g + c];
  }

  fit->k          = k;
  fit->scores     = x.T;
  fit->weights    = W;
  fit->loadings   = x.P;
  fit->y_loadings = Q;
  fit->eig        = ev;
  fit->n_iters    = its;
  fit->converged  = cvg;
}



//======================================================
// Checks a table of new samples and normalizes it, as
// spls_project() reads it: `norm` and `pseudocount` as the
// fit's.
//======================================================
void spls_new_table(ecomatrix_t *em, int norm, double pseudocount, int n_threads) {
  for (int e = 0; e < em->nnz; e++)
    if (!mi_isfinite(em->val_vec[e])) {
      free_all();
      mi_error("`counts` must not contain NA, NaN, or infinite values.");
    }
  if (norm) normalize(em, norm, n_threads, pseudocount, NULL);
}



//======================================================
// One cross-validation fold of splsda_tune(), for
// component h = h1 + 1. Fits components 1..h1 to the
// training table `tbl` with keep_prev (h1), then component
// h once for each number of features in `cand` (m), and
// gives the scores of the test samples `te`
// (spls_new_table()) for each. Both tables have the same
// features. Fills `res` (see splsda.h), and returns how
// many of components 1..h1 were fitted.
//======================================================
int splsda_cv_fold(
    const pca_table_t *tbl, const ecomatrix_t *te, const double *y_in, int g,
    const int *keep_prev, int h1, const int *cand, int m, int max_iters,
    double tol, int n_threads, spls_cv_t *res ) {

  int h = h1 + 1;
  int n = tbl->n, p = tbl->p, nt = te->n_samples;

  double *mu = (double *) mi_alloc(p, sizeof(double));
  double *wf = (double *) mi_alloc(p, sizeof(double));
  pca_table_stats(tbl, mu, wf);

  pls_x_t x = {
    .n = n, .p = p, .k = 0, .max_k = h, .n_threads = n_threads, .tbl = tbl,
    .T = (double *) mi_alloc((size_t) n * h, sizeof(double)),
    .P = (double *) mi_alloc((size_t) p * h, sizeof(double)) };

  spls_ws_t ws;
  spls_ws_init(&ws, n, p, g, max_iters, tol);
  memcpy(ws.Y, y_in, (size_t) n * g * sizeof(double));

  double *W   = (double *) mi_alloc((size_t) p * h, sizeof(double));
  double *Ws  = (double *) mi_alloc((size_t) p * h, sizeof(double));
  double *Q   = (double *) mi_alloc((size_t) g * h, sizeof(double));
  double *Y0  = (double *) mi_alloc((size_t) n * g, sizeof(double));
  double *pl  = (double *) mi_alloc(p, sizeof(double));
  double *t   = (double *) mi_alloc(n, sizeof(double));
  double *sc  = (double *) mi_alloc(((size_t) p + 2) * h, sizeof(double));
  int     its, cvg, k = 0;

  for (int a = 0; a < h1; a++) {
    if (!spls_component(&x, &ws, keep_prev[a], W + (size_t) a * p,
                        t, pl, Q + (size_t) a * g, &its, &cvg))
      break;
    k = a + 1;
  }
  memcpy(Y0, ws.Y, (size_t) n * g * sizeof(double));

  for (int a = 0; a < h1; a++) {
    for (int i = 0; i < n; i++)
      res->t_prev[(size_t) a * n + i] = (a < k) ? x.T[(size_t) a * n + i] : MI_NA_REAL;
    for (int c = 0; c < g; c++)
      res->q_prev[(size_t) a * g + c] = (a < k) ? Q[(size_t) a * g + c] : MI_NA_REAL;
  }

  for (int c = 0; c < m; c++) {

    double *out = res->test + (size_t) c * nt * h;
    int     ok  = 0;

    if (k == h1) {
      x.k = h1;
      memcpy(ws.Y, Y0, (size_t) n * g * sizeof(double));
      ok = spls_component(&x, &ws, cand[c], W + (size_t) h1 * p,
                          res->t + (size_t) c * n, pl,
                          res->q + (size_t) c * g, &its, &cvg);
    }

    res->fitted[c] = ok;

    if (ok) {
      spls_rotations(W, x.P, p, h, Ws);
      spls_project(te, mu, wf, Ws, p, h, out, sc);
    }
    else {
      for (size_t e = 0; e < (size_t) nt * h; e++) out[e] = MI_NA_REAL;
      for (int i = 0; i < n; i++) res->t[(size_t) c * n + i] = MI_NA_REAL;
      for (int v = 0; v < g; v++) res->q[(size_t) c * g + v] = MI_NA_REAL;
    }

    if (mi_interrupted()) { free_all(); mi_error("Interrupted."); } // # nocov
  }

  return k;
}

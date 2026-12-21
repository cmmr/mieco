// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * distance_decay(): the regression of the pairs' similarities on their
 * distances, refitted for the permutations of the GLM fit's test and for
 * the site-block bootstrap draws of the slopes' comparison.
 *
 * Written from Nekola & White (1999), Gomez-Rodriguez & Baselga (2018) and
 * Martinez-Santalla et al. (2022); betapart (GPL) was run only to check
 * its outputs.
 *
 * Two fits of y on x (both already transformed in R):
 *
 *   ols  y = a + b x, least squares, from centred sums;
 *   glm  y = exp(a + b x) + e, least squares, by Gauss-Newton steps
 *        (IRLS for a Gaussian GLM with a log link, as glm(family =
 *        gaussian(link = 'log')) and betapart's nonlinear least squares),
 *        with step halving.
 *
 * Each permutation or draw is fitted by one thread, start to finish, with
 * sums in a fixed order, so results are the same for any thread count.
 */

#include "mieco.h"

#define DD_OLS 0
#define DD_GLM 1

#define DD_MAX_ITERS 200
#define DD_MAX_HALVE 60


// Offset of pair (a, b), a != b, in a dist's packed lower
// triangle of n samples.
static inline size_t dd_pair(int a, int b, int n) {
  int lo = a < b ? a : b, hi = a < b ? b : a;
  return dist_col_start(lo, n) + (size_t) (hi - lo - 1);
}


//======================================================
// Least squares. Returns 1, with a, b, and r2 (NaN when
// y is constant), or 0 when x is constant.
//======================================================
static int fit_ols (const double *x, const double *y, size_t N,
                    double *pa, double *pb, double *pr2) {

  double sx = 0, sy = 0;
  for (size_t i = 0; i < N; i++) { sx += x[i]; sy += y[i]; }
  double mx = sx / (double) N, my = sy / (double) N;

  double sxx = 0, sxy = 0, syy = 0;
  for (size_t i = 0; i < N; i++) {
    double dx = x[i] - mx, dy = y[i] - my;
    sxx += dx * dx;
    sxy += dx * dy;
    syy += dy * dy;
  }

  if (!(sxx > 0)) return 0;

  double b = sxy / sxx;
  *pb  = b;
  *pa  = my - b * mx;
  *pr2 = (syy > 0) ? (sxy / sxx) * (sxy / syy) : R_NaN;
  return 1;
}


//======================================================
// Gaussian GLM with a log link: minimises the sum of
// (y - exp(a + b x))^2. Internally eta = c + b (x - x0),
// x0 the mean of x, for conditioning. Starts from the
// null fit, exp(c) = mean(y), b = 0 (betapart starts at
// a similarity of 1 and a slope of 0).
//
// work: 2N doubles, the fitted values at the current
// estimates and at a candidate step, so that each
// iteration computes N exponentials.
//
// Returns 1 (converged), 2 (stopped after DD_MAX_ITERS),
// or 0 (no fit: x constant, or mean(y) not positive),
// with a, b, the pseudo-R^2 1 - RSS / TSS, and the
// iterations in *pit.
//======================================================

// The residual sum of squares at (c, b), with the fitted
// values in mu.
static double glm_rss (const double *x, const double *y, size_t N,
                       double x0, double c, double b, double *mu) {
  double rss = 0;
  for (size_t i = 0; i < N; i++) {
    mu[i] = exp(c + b * (x[i] - x0));
    double r = y[i] - mu[i];
    rss += r * r;
  }
  return rss;
}

static int fit_glm (const double *x, const double *y, size_t N, double *work,
                    double *pa, double *pb, double *pr2, int *pit) {

  *pit = 0;

  double sx = 0, sy = 0;
  for (size_t i = 0; i < N; i++) { sx += x[i]; sy += y[i]; }
  double x0 = sx / (double) N, my = sy / (double) N;

  double tss = 0, umax = 0;
  for (size_t i = 0; i < N; i++) {
    double dy = y[i] - my, u = fabs(x[i] - x0);
    tss += dy * dy;
    if (u > umax) umax = u;
  }

  if (!(umax > 0) || !(my > 0)) return 0;

  double *mu  = work;       // At (c, b).
  double *mu2 = work + N;   // At the candidate.

  double c   = log(my), b = 0;
  double rss = glm_rss(x, y, N, x0, c, b, mu);
  int    status = 2, it;

  for (it = 1; it <= DD_MAX_ITERS; it++) {

    // The weighted least squares step: weights mu^2, and
    // working values z = eta + (y - mu) / mu, so that
    // w z = mu^2 eta + mu (y - mu).
    double sw = 0, swu = 0, swz = 0;
    for (size_t i = 0; i < N; i++) {
      double u = x[i] - x0, m = mu[i], w = m * m;
      sw  += w;
      swu += w * u;
      swz += w * (c + b * u) + m * (y[i] - m);
    }
    if (!(sw > 0) || !R_FINITE(sw)) break; // # nocov

    double um = swu / sw, zm = swz / sw;
    double suu = 0, suz = 0;
    for (size_t i = 0; i < N; i++) {
      double u = x[i] - x0, m = mu[i], w = m * m, du = u - um;
      suu += w * du * du;
      suz += du * (w * (c + b * u) + m * (y[i] - m));
    }
    if (!(suu > 0)) break; // # nocov

    double nb   = suz / suu;
    double nc   = zm - nb * um;
    double nrss = glm_rss(x, y, N, x0, nc, nb, mu2);

    // Halve the step until the residuals don't grow.
    for (int h = 0; h < DD_MAX_HALVE && !(nrss <= rss * (1 + 1e-13)); h++) {
      nc   = (nc + c) / 2;
      nb   = (nb + b) / 2;
      nrss = glm_rss(x, y, N, x0, nc, nb, mu2);
    }
    if (!(nrss <= rss * (1 + 1e-13))) { status = 1; break; } // # nocov: no smaller residuals in any direction

    double step = fabs(nc - c) + fabs(nb - b) * umax;
    double *t = mu; mu = mu2; mu2 = t;
    c = nc; b = nb; rss = nrss;

    if (step <= 1e-12 * (1 + fabs(c))) { status = 1; break; }
  }

  *pit = (it > DD_MAX_ITERS) ? DD_MAX_ITERS : it;
  *pb  = b;
  *pa  = c - b * x0;
  *pr2 = (tss > 0) ? 1 - rss / tss : R_NaN;
  return status;
}


// Either fit. Returns its status (0: no fit).
static int dd_fit_one (int fit, const double *x, const double *y, size_t N,
                       double *work, double *a, double *b, double *r2, int *it) {
  *it = 0;
  if (N < 2) return 0;
  if (fit == DD_GLM) return fit_glm(x, y, N, work, a, b, r2, it);
  return fit_ols(x, y, N, a, b, r2);
}



//======================================================
// One fit, for the observed pairs.
//
// x, y:  the pairs' (transformed) distances and
//        responses.
// fit:   0 least squares, 1 GLM with a log link.
//
// Returns c(a, b, r2, status, iterations).
//======================================================
SEXP C_decay_fit (SEXP sexp_x, SEXP sexp_y, SEXP sexp_fit) {

  if (!isReal(sexp_x) || !isReal(sexp_y) || XLENGTH(sexp_x) != XLENGTH(sexp_y))
    error("Invalid arguments to C_decay_fit()."); // # nocov

  double a = R_NaN, b = R_NaN, r2 = R_NaN;
  int    it = 0;
  size_t N  = (size_t) XLENGTH(sexp_x);
  int    fit = asInteger(sexp_fit);
  double *work = (fit == DD_GLM && N > 0) ? (double *) R_alloc(2 * N, sizeof(double)) : NULL;
  int    st = dd_fit_one(fit, REAL(sexp_x), REAL(sexp_y), N, work, &a, &b, &r2, &it);

  SEXP res = PROTECT(allocVector(REALSXP, 5));
  REAL(res)[0] = st ? a  : NA_REAL;
  REAL(res)[1] = st ? b  : NA_REAL;
  REAL(res)[2] = st ? r2 : NA_REAL;
  REAL(res)[3] = st;
  REAL(res)[4] = it;
  UNPROTECT(1);
  return res;
}



//======================================================
// Refits: the slope for each permutation of the
// responses' samples (mode 0), or for each site-block
// bootstrap draw (mode 1).
//======================================================

static const double *dd_x, *dd_y;   // Packed pairs, n samples.
static int           dd_n, dd_fit, dd_mode;
static size_t        dd_np;         // Pairs.
static perm_source_t dd_ps;
static uint64_t      dd_seed;
static int           dd_k0, dd_k1;  // This round's tasks.
static double       *dd_xs, *dd_ys; // Per thread: dd_np each.
static double       *dd_wk;         // Per thread: 2 dd_np (GLM).
static int          *dd_iw;         // Per thread: dd_iwlen ints.
static size_t        dd_iwlen;
static double       *dd_out;


//------------------------------------------------------
// Permutation k (0 the identity): target pair (i, j)
// takes the response of pair (p[i], p[j]), with the
// distances fixed, as mantel() permutes `dm`.
//------------------------------------------------------
static void dd_perm_pairs (int k, int *p, double *ys) {
  int n = dd_n;
  perm_source_get(&dd_ps, k, p);
  size_t pk = 0;
  for (int j = 0; j < n - 1; j++)
    for (int i = j + 1; i < n; i++, pk++)
      ys[pk] = dd_y[dd_pair(p[i], p[j], n)];
}


//------------------------------------------------------
// Site-block draw k (Martinez-Santalla et al. 2022, as
// betapart's boot.coefs.decay() and zdep() resample): n
// samples drawn with replacement, each bringing its
// block of n - 1 pairs with the other samples of the
// data; then n(n - 1)/2 of those n(n - 1) pairs, drawn
// without replacement. Each block's share of the pairs
// is hypergeometric, and its pairs a partial shuffle of
// its n - 1 others (undone after).
//------------------------------------------------------
static void dd_boot_pairs (int k, int *iw, double *xs, double *ys) {

  int  n    = dd_n;
  int *site = iw;            // n
  int *oth  = iw + n;        // n - 1: the others, 0 .. n - 2
  int *swp  = iw + 2 * n;    // n - 1: the shuffle's swaps

  rng_t rng;
  rng_seed(&rng, dd_seed, (uint64_t) k);

  for (int a = 0; a < n; a++) site[a] = (int) rng_below(&rng, (uint64_t) n);

  int64_t left = (int64_t) n * (n - 1);  // Pairs not yet passed over.
  int64_t need = (int64_t) dd_np;        // Pairs still to take.
  size_t  out  = 0;

  for (int a = 0; a < n && need > 0; a++) {

    int64_t m = rng_hypergeom(&rng, n - 1, left - (n - 1), need);
    left -= n - 1;
    need -= m;

    int s = site[a];
    for (int t = 0; t < (int) m; t++) {
      int u   = t + (int) rng_below(&rng, (uint64_t) (n - 1 - t));
      int tmp = oth[t]; oth[t] = oth[u]; oth[u] = tmp;
      swp[t]  = u;
      int o   = oth[t] < s ? oth[t] : oth[t] + 1;
      size_t pk = dd_pair(s, o, n);
      xs[out]   = dd_x[pk];
      ys[out++] = dd_y[pk];
    }

    // Undo the swaps, latest first, so that `oth` is
    // 0 .. n - 2 again.
    for (int t = (int) m - 1; t >= 0; t--) {
      int u   = swp[t];
      int tmp = oth[t]; oth[t] = oth[u]; oth[u] = tmp;
    }
  }
}


static void *dd_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;

  double *xs = dd_xs + (size_t) thread_i * dd_np;
  double *ys = dd_ys + (size_t) thread_i * dd_np;
  int    *iw = dd_iw + (size_t) thread_i * dd_iwlen;
  double *wk = dd_wk ? dd_wk + (size_t) thread_i * 2 * dd_np : NULL;

  if (dd_mode == 1)
    for (int t = 0; t < dd_n - 1; t++) iw[dd_n + t] = t;

  for (int k = dd_k0 + thread_i; k < dd_k1; k += n_threads) {

    const double *xk = dd_x;
    if (dd_mode == 0) dd_perm_pairs(k, iw, ys);
    else            { dd_boot_pairs(k, iw, xs, ys); xk = xs; }

    double a, b, r2;
    int    it;
    int    st = dd_fit_one(dd_fit, xk, ys, dd_np, wk, &a, &b, &r2, &it);
    dd_out[k] = (st == 1) ? b : NA_REAL;
  }

  return NULL;
}


//======================================================
// R interface.
//
// x, y:   the n samples' packed pairs: (transformed)
//         distances and responses.
// perms:  mode 0: n x n_perm integer matrix of 0-based
//         permutations, or NULL for random ones.
// strata: mode 0: 0-based stratum codes, or NULL.
// opts:   c(n, fit, mode, n_tasks, seed, n_threads):
//         mode 0 permutations, n_tasks = n_perm, and the
//         result starts with the observed slope; mode 1
//         bootstrap draws, n_tasks = n_draws.
//
// Returns the slopes (NA where a fit failed).
//======================================================
SEXP C_decay_refit (SEXP sexp_x, SEXP sexp_y, SEXP sexp_perms, SEXP sexp_strata,
                    SEXP sexp_opts) {

  int n         = INTEGER(sexp_opts)[0];
  int fit       = INTEGER(sexp_opts)[1];
  int mode      = INTEGER(sexp_opts)[2];
  int n_tasks   = INTEGER(sexp_opts)[3];
  int seed      = INTEGER(sexp_opts)[4];
  int n_threads = INTEGER(sexp_opts)[5];

  if (!isReal(sexp_x) || !isReal(sexp_y) || n < 2 || n_tasks < 0 || n_threads < 1 ||
      XLENGTH(sexp_x) != (R_xlen_t) n * (n - 1) / 2 || XLENGTH(sexp_y) != XLENGTH(sexp_x))
    error("Invalid arguments to C_decay_refit()."); // # nocov

  dd_x    = REAL(sexp_x);
  dd_y    = REAL(sexp_y);
  dd_n    = n;
  dd_np   = (size_t) XLENGTH(sexp_x);
  dd_fit  = fit;
  dd_mode = mode;
  dd_seed = (uint64_t) seed;

  int total = (mode == 0) ? n_tasks + 1 : n_tasks;

  if (mode == 0) perm_source_init(&dd_ps, n, sexp_perms, sexp_strata, seed);

  if (n_threads > total) n_threads = total;
  if (n_threads < 1)     n_threads = 1;

  dd_iwlen = (size_t) 3 * n;
  dd_xs    = (mode == 1) ? (double *) R_alloc(dd_np * n_threads, sizeof(double)) : NULL;
  dd_ys    = (double *) R_alloc(dd_np * n_threads, sizeof(double));
  dd_iw    = (int *)    R_alloc(dd_iwlen * n_threads, sizeof(int));
  dd_wk    = (fit == DD_GLM) ? (double *) R_alloc(2 * dd_np * n_threads, sizeof(double)) : NULL;

  SEXP sexp_out = PROTECT(allocVector(REALSXP, total));
  dd_out = REAL(sexp_out);

  // Rounds of tasks, checking for interrupts between
  // them: about 1e8 operations per thread, or all.
  double work      = (double) dd_np * ((fit == DD_GLM) ? 60 : 4) + n;
  double rounds    = 1e8 * n_threads / work;
  int    per_round = (rounds < total) ? (int) rounds : total;
  if (per_round < n_threads) per_round = n_threads;

  for (dd_k0 = 0; dd_k0 < total; dd_k0 = dd_k1) {

    dd_k1 = (total - dd_k0 > per_round) ? dd_k0 + per_round : total;

    int nb = dd_k1 - dd_k0;
    int nt = threads_for(nb < n_threads ? nb : n_threads, nb * work, 1e6);

    run_parallel(dd_worker, nt, nt > 1 ? 100 : 1);

    if (dd_k1 < total) R_CheckUserInterrupt();
  }

  UNPROTECT(1);
  return sexp_out;
}

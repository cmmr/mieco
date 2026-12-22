// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

#include "mieco.h"


//======================================================
// The RV test of coinertia(): the numerator of the RV
// coefficient (Robert & Escoufier 1976) of two weighted
// tables, for the observed samples and for each
// permutation of the second table's samples.
//
// Each table arrives as a factor F (n x r) of its
// weighted cross-product matrix, F F' = D^1/2 X Q X' D^1/2
// (see coinertia() in R/coinertia.r). For a permutation
// p, taking row i of the second table to be its row p[i],
//
//   num(p) = || Fb[p, ]' Fa ||^2
//          = sum_ij Ga[i, j] Gb[p[i], p[j]],
//
// where G = F F'. The denominator, sqrt(tr(Ga^2) tr(Gb^2)),
// is the same for every permutation, so R divides by it.
//
// Two ways, whichever is cheaper (R chooses):
//   factor  The ra x rb cross-product of the factors,
//           O(n ra rb) per permutation.
//   gram    The double sum over the lower triangle of the
//           n x n matrices Ga and Gb, O(n^2 / 2).
//
// Each permutation is done by one thread, start to finish,
// and summed in a fixed order, so results are identical
// for any thread count.
//======================================================

static int           ci_n;
static int           ci_ra;
static int           ci_rb;
static int           ci_total;   // Permutations + 1.
static const double *ci_fa;      // ra x n (factor mode), each sample's row contiguous.
static const double *ci_fb;      // rb x n.
static const double *ci_ga;      // n x n (gram mode).
static const double *ci_gb;      // n x n.
static double       *ci_out;     // ci_total numerators.
static perm_source_t ci_ps;

static int          *ci_iwork;   // n ints per thread.
static double       *ci_dwork;   // ra rb doubles per thread (factor mode).
static int           ci_k0;      // This round's permutations:
static int           ci_k1;      //   k0 .. k1 - 1.


//------------------------------------------------------
// Factor mode: M[a, b] = sum_i Fa[i, a] Fb[p[i], b], summed
// over i in order; returns the sum of squares of M.
//------------------------------------------------------
static double ci_factor(const int *p, double *M) {

  int n = ci_n, ra = ci_ra, rb = ci_rb;

  for (size_t j = 0; j < (size_t) ra * rb; j++) M[j] = 0;

  for (int i = 0; i < n; i++) {
    const double *xa = ci_fa + (size_t) i    * ra;
    const double *xb = ci_fb + (size_t) p[i] * rb;
    for (int b = 0; b < rb; b++) {
      double  v  = xb[b];
      double *mb = M + (size_t) b * ra;
      for (int a = 0; a < ra; a++) mb[a] += xa[a] * v;
    }
  }

  double ss = 0;
  for (size_t j = 0; j < (size_t) ra * rb; j++) ss += M[j] * M[j];
  return ss;
}


//------------------------------------------------------
// Gram mode: sum_ij Ga[i, j] Gb[p[i], p[j]], from the
// diagonal and the lower triangle of Ga, column by column.
//------------------------------------------------------
static double ci_gram(const int *p) {

  int    n    = ci_n;
  double diag = 0, off = 0;

  for (int j = 0; j < n; j++) {
    const double *gaj = ci_ga + (size_t) j    * n;
    const double *gbj = ci_gb + (size_t) p[j] * n;
    diag += gaj[j] * gbj[p[j]];
    double s = 0;
    for (int i = j + 1; i < n; i++) s += gaj[i] * gbj[p[i]];
    off += s;
  }

  return diag + 2 * off;
}


static void *ci_worker(void *arg) {

  worker_t *w = (worker_t *) arg;
  int      *p = ci_iwork + (size_t) w->i * ci_n;
  double   *M = (ci_dwork) ? ci_dwork + (size_t) w->i * ci_ra * ci_rb : NULL;

  for (int t = ci_k0 + w->i; t < ci_k1; t += w->n) {
    perm_source_get(&ci_ps, t, p);   // t = 0: the observed samples.
    ci_out[t] =(ci_ga) ? ci_gram(p) : ci_factor(p, M);
  }

  return NULL;
}


//======================================================
// R interface.
//
// fa, fb:  ra x n and rb x n factors (factor mode), or
//          NULL.
// ga, gb:  n x n cross-product matrices (gram mode), or
//          NULL.
// perms:   n x n_perm integer matrix of 0-based
//          permutations, or NULL for random ones.
// opts:    c(n, n_perm, seed, n_threads).
//
// Returns the n_perm + 1 numerators, the first for the
// observed samples.
//======================================================
SEXP C_coinertia_rv(
    SEXP sexp_fa, SEXP sexp_fb, SEXP sexp_ga, SEXP sexp_gb,
    SEXP sexp_perms, SEXP sexp_opts ) {

  int n         = INTEGER(sexp_opts)[0];
  int n_perm    = INTEGER(sexp_opts)[1];
  int seed      = INTEGER(sexp_opts)[2];
  int n_threads = INTEGER(sexp_opts)[3];
  int gram      = !isNull(sexp_ga);

  if (n < 1 || n_perm < 0 || n_threads < 1 ||
      (gram  && (isNull(sexp_gb) || nrows(sexp_ga) != n || ncols(sexp_ga) != n ||
                 nrows(sexp_gb) != n || ncols(sexp_gb) != n)) ||
      (!gram && (isNull(sexp_fa) || isNull(sexp_fb) ||
                 ncols(sexp_fa) != n || ncols(sexp_fb) != n)))
    error("Invalid arguments to C_coinertia_rv()."); // # nocov

  ci_n     = n;
  ci_total = n_perm + 1;
  ci_ga    = gram ? REAL(sexp_ga) : NULL;
  ci_gb    = gram ? REAL(sexp_gb) : NULL;
  ci_fa    = gram ? NULL : REAL(sexp_fa);
  ci_fb    = gram ? NULL : REAL(sexp_fb);
  ci_ra    = gram ? 0 : nrows(sexp_fa);
  ci_rb    = gram ? 0 : nrows(sexp_fb);

  perm_source_init(&ci_ps, n, sexp_perms, R_NilValue, seed);

  if (n_threads > ci_total) n_threads = ci_total;

  ci_iwork = (int *) R_alloc((size_t) n * n_threads, sizeof(int));
  ci_dwork = gram ? NULL :
    (double *) R_alloc((size_t) ci_ra * ci_rb * n_threads, sizeof(double));

  SEXP sexp_num = PROTECT(allocVector(REALSXP, ci_total));
  ci_out = REAL(sexp_num);


  //--------------------------------------------------
  // Rounds of permutations, checking for interrupts
  // between them: at least ~1e8 operations per thread,
  // or every remaining one.
  //--------------------------------------------------
  double per_perm = gram
    ? (double) n * (n + 1) / 2 + n
    : (double) n * ci_ra * ci_rb + 2.0 * ci_ra * ci_rb + n;

  double per_round_d = fmin(1e8 * n_threads / per_perm, (double) ci_total);
  int    per_round   = (int) per_round_d;
  if (per_round < n_threads) per_round = n_threads;

  for (ci_k0 = 0; ci_k0 < ci_total; ci_k0 = ci_k1) {

    ci_k1 = (ci_total - ci_k0 > per_round) ? ci_k0 + per_round : ci_total;

    int nt = threads_for(n_threads, per_perm * (ci_k1 - ci_k0), 1e6);
    if (nt > ci_k1 - ci_k0) nt = ci_k1 - ci_k0;
    run_parallel(ci_worker, nt, (nt > 1) ? 100 : 1);

    if (ci_k1 < ci_total) R_CheckUserInterrupt();
  }

  UNPROTECT(1);
  return sexp_num;
}

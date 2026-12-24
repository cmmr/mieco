// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * The potential distances of phate(). Written from Moon et al. (2019),
 * its Online Methods (equations 1-6) and Supplementary Note 1 (equation
 * 20), and from a functional specification of what the reference
 * implementation, PHATE, computes, written by others (plans/phate.md):
 * whoever wrote this file has not read code of PHATE's, or of the packages
 * it uses. Where the two differ, this follows the specification, so that
 * the numbers are PHATE's.
 *
 *   1. Kernel (equation 3). eps_i is the distance from i to its k-th
 *      nearest other sample, and
 *        K_ij = g(d_ij, eps_i) / 2 + g(d_ij, eps_j) / 2,
 *        g(d, eps) = exp(-(d / eps)^alpha),
 *      with g below PH_THRESH taken as 0, before the two are averaged, so
 *      that K is sparse for all but small alpha. eps_i = 0 (k duplicates of i)
 *      is the limit: g = 1 at d = 0, and 0 elsewhere.
 *
 *   2. Diffusion operator (equation 2). P_ij = K_ij / nu_i, with nu_i the
 *      row sums of K.
 *
 *   3. Von Neumann entropy (equation 5): the Shannon entropy H of s^t,
 *      scaled to sum to 1. The paper's s are P's eigenvalues; PHATE's, and
 *      so these, are P's singular values, the square roots of the
 *      eigenvalues of P P'. PH_EPS is added to each share. t is chosen at
 *      the knee of H(1) .. H(t_max), by find_knee(), and as PHATE counts
 *      the curve's points from 0, a knee at H(t + 1) gives t.
 *
 *   4. Row x of P^t is e_x P P ... P: t products of a row with the sparse
 *      P. All terms are >= 0, so nothing cancels, and small probabilities
 *      are as accurate as large ones.
 *
 *   5. Potentials and their distances (equations 6 and 20). With
 *      h = (1 - gamma) / 2, U_xz = p^h / h, or -log(p + PH_ZERO) for
 *      h = 0, and V_xy = sqrt(sum_z (U_xz - U_yz)^2).
 *
 * Determinism: each row, pair and dot product is computed by one thread,
 * in a fixed order, and exp() and log() are fixed_math.h's, so the
 * distances are the same bits for any number of threads, and on every
 * IEEE platform.
 */

#include "mieco.h"
#include "fixed_math.h"

#include <float.h> // DBL_EPSILON, DBL_MIN

// Values of g() below this count as 0.
#define PH_THRESH 1e-4

// Added to every probability before its logarithm, which is infinite for
// the samples that a walk of t steps can't reach. The paper doesn't say
// what it does with those; this is PHATE's constant.
#define PH_ZERO 1e-7

// Added to each singular value's share before its logarithm, as in PHATE.
#define PH_EPS DBL_EPSILON

// Rows of P^t computed together, and the side of the blocks of pairs
// whose distances are computed together.
#define PH_ROWS 8
#define PH_TILE 32

#define JOB_COUNT 0
#define JOB_FILL  1
#define JOB_GRAM  2
#define JOB_WALK  3
#define JOB_DIST  4

static int           ph_job;
static int           ph_n;
static const double *ph_d;      // Packed distances.
static double        ph_alpha;
static double       *ph_eps;    // Bandwidth of each sample.
static double       *ph_reach;  // Past this distance, g() is 0.
static size_t       *ph_p;      // Row starts of K, n + 1.
static int          *ph_j;      // Columns, ascending.
static double       *ph_x;      // K's values.
static double       *ph_nu;     // Row sums.
static double       *ph_a;      // n x n, for P P'.
static int           ph_t;
static double        ph_h;
static double       *ph_work;   // Per thread: 2 * n * PH_ROWS.
static double       *ph_u;      // n x n: row x's potentials at x * n.
static double       *ph_out;    // Packed potential distances.
static int           ph_lo, ph_hi; // The tasks of this round.


//------------------------------------------------------
// K_ij at distance d.
//------------------------------------------------------
static inline double decay(double d, int i) {
  if (d == 0)          return 1;
  if (d > ph_reach[i]) return 0;
  double g = fx_exp(-fx_exp(ph_alpha * fx_log(d / ph_eps[i])));
  return (g < PH_THRESH) ? 0 : g;
}

static inline double affinity(double d, int i, int j) {
  return 0.5 * (decay(d, i) + decay(d, j));
}


//------------------------------------------------------
// Row i of K: counted, or filled in.
//------------------------------------------------------
static void kernel_row(int i, int fill) {

  int    n   = ph_n;
  size_t e   = fill ? ph_p[i] : 0;
  double sum = 0;

  for (int j = 0; j < n; j++) {
    double k = 1;
    if (j != i) {
      double d = (j < i) ? ph_d[dist_col_start(j, n) + (i - j - 1)]
                         : ph_d[dist_col_start(i, n) + (j - i - 1)];
      k = affinity(d, i, j);
      if (k == 0) continue;
    }
    if (fill) { ph_j[e] = j; ph_x[e] = k; sum += k; }
    e++;
  }

  if (fill) ph_nu[i]    = sum;
  else      ph_p[i + 1] = e;
}


//------------------------------------------------------
// Column i of P P', from its diagonal down: the products
// of K's row i with the later rows, over nu_i nu_j.
//------------------------------------------------------
static void gram_col(int i) {

  int     n = ph_n;
  double *a = ph_a + (size_t) i * n;

  for (int j = i; j < n; j++) a[j] = 0;
  for (size_t e = ph_p[i]; e < ph_p[i + 1]; e++) {
    int    l = ph_j[e];
    double k = ph_x[e];
    for (size_t f = ph_p[l]; f < ph_p[l + 1]; f++)
      if (ph_j[f] >= i) a[ph_j[f]] += k * ph_x[f];
  }
  for (int j = i; j < n; j++) a[j] /= ph_nu[i] * ph_nu[j];
}


//------------------------------------------------------
// Rows x0 .. of P^t, PH_ROWS at a time, and their
// potentials. P_ij = K_ij / nu_i and K is symmetric, so
// (v P)_j is the product of K's row j with v / nu.
//------------------------------------------------------
static void walk_rows(int b, double *v) {

  int     n  = ph_n;
  int     x0 = b * PH_ROWS;
  int     m  = (x0 + PH_ROWS < n) ? PH_ROWS : n - x0;
  double *w  = v + (size_t) n * PH_ROWS;

  memset(v, 0, (size_t) n * PH_ROWS * sizeof(double));
  for (int c = 0; c < m; c++) v[(size_t) (x0 + c) * PH_ROWS + c] = 1;

  for (int step = 0; step < ph_t; step++) {
    for (int i = 0; i < n; i++)
      for (int c = 0; c < PH_ROWS; c++) v[(size_t) i * PH_ROWS + c] /= ph_nu[i];
    for (int j = 0; j < n; j++) {
      double s[PH_ROWS] = { 0 };
      for (size_t e = ph_p[j]; e < ph_p[j + 1]; e++) {
        const double *vi = v + (size_t) ph_j[e] * PH_ROWS;
        double        k  = ph_x[e];
        for (int c = 0; c < PH_ROWS; c++) s[c] += k * vi[c];
      }
      for (int c = 0; c < PH_ROWS; c++)
        w[(size_t) j * PH_ROWS + c] = s[c];
    }
    double *swap = v; v = w; w = swap;
  }

  double h = ph_h;
  for (int c = 0; c < m; c++) {
    double *u = ph_u + (size_t) (x0 + c) * n;
    for (int j = 0; j < n; j++) {
      double p = v[(size_t) j * PH_ROWS + c];
      if      (h == 0) u[j] = -fx_log(p + PH_ZERO);
      else if (h == 1) u[j] = p;
      else             u[j] = (p == 0) ? 0 : fx_exp(h * fx_log(p)) / h;
    }
  }
}


//------------------------------------------------------
// The distances between the potentials of samples in
// column block b and those of the later samples. Each
// sum has 4 parts, of every fourth term, added at the
// end in a fixed order.
//------------------------------------------------------
static void dist_block(int b) {

  int n  = ph_n;
  int y0 = b * PH_TILE;
  int y1 = (y0 + PH_TILE < n) ? y0 + PH_TILE : n;

  for (int r0 = y0; r0 < n; r0 += PH_TILE) {
    int r1 = (r0 + PH_TILE < n) ? r0 + PH_TILE : n;
    for (int y = y0; y < y1; y++) {
      const double *uy  = ph_u + (size_t) y * n;
      double       *out = ph_out + dist_col_start(y, n);
      for (int x = (r0 > y) ? r0 : y + 1; x < r1; x++) {
        const double *ux = ph_u + (size_t) x * n;
        double s[4] = { 0 };
        int    z    = 0;
        for (; z + 4 <= n; z += 4)
          for (int c = 0; c < 4; c++) { double a = ux[z + c] - uy[z + c]; s[c] += a * a; }
        for (; z < n; z++) { double a = ux[z] - uy[z]; s[0] += a * a; }
        out[x - y - 1] = sqrt((s[0] + s[1]) + (s[2] + s[3]));
      }
    }
  }
}


static void *phate_worker(void *arg) {
  int ti = ((worker_t *) arg)->i, tn = ((worker_t *) arg)->n;
  for (int task = ph_lo + ti; task < ph_hi; task += tn) {
    switch (ph_job) {
      case JOB_COUNT: kernel_row(task, 0); break;
      case JOB_FILL:  kernel_row(task, 1); break;
      case JOB_GRAM:  gram_col(task); break;
      case JOB_WALK:  walk_rows(task, ph_work + (size_t) ti * 2 * ph_n * PH_ROWS); break;
      default:        dist_block(task); // JOB_DIST
    }
  }
  return NULL;
}

// Runs a job's tasks, of about `each` operations, in rounds
// short enough to check for interrupts between them.
static void run_job(int job, int n_tasks, double each, int n_threads) {
  ph_job = job;
  int nt    = threads_for(n_threads, each * n_tasks, 5e5);
  double fit = 1e9 / each;
  int round = (fit >= n_tasks) ? n_tasks : (fit < nt) ? nt : (int) fit;
  for (ph_lo = 0; ph_lo < n_tasks; ph_lo += round) {
    ph_hi = (n_tasks - ph_lo > round) ? ph_lo + round : n_tasks;
    run_parallel(phate_worker, nt, 100);
    R_CheckUserInterrupt();
  }
}


//------------------------------------------------------
// The connected component of the kernel's graph that
// each sample is in: 1, 2, ..., in order of their first
// samples. `queue` has room for n.
//------------------------------------------------------
static void find_components(int n, int *part, int *queue) {
  int parts = 0;
  memset(part, 0, n * sizeof(int));
  for (int i = 0; i < n; i++) {
    if (part[i]) continue;
    int head = 0, tail = 0;
    part[i] = ++parts;
    queue[tail++] = i;
    while (head < tail) {
      int v = queue[head++];
      for (size_t e = ph_p[v]; e < ph_p[v + 1]; e++)
        if (!part[ph_j[e]]) { part[ph_j[e]] = parts; queue[tail++] = ph_j[e]; }
    }
  }
}


//------------------------------------------------------
// The sum of absolute errors, over i = from .. hi, of the
// least-squares line through (i, y[i]), i = lo .. hi (at
// least 2 points).
//------------------------------------------------------
static double line_error(const double *y, int lo, int hi, int from) {
  int    m  = hi - lo + 1;
  double mx = 0.5 * ((double) lo + hi), my = 0, sxx = 0, sxy = 0, err = 0;
  for (int i = lo; i <= hi; i++) my += y[i];
  my /= m;
  for (int i = lo; i <= hi; i++) {
    sxx += (i - mx) * (i - mx);
    sxy += (i - mx) * (y[i] - my);
  }
  double slope = sxy / sxx;
  for (int i = from; i <= hi; i++) err += fabs((y[i] - my) - slope * (i - mx));
  return err;
}

// The index of the knee of y[0 .. m - 1]: the point at which two lines,
// one through the points up to it and one through those after it, leave the
// smallest error. As in PHATE, the second line is fitted from the point
// *before* the knee, though its errors are counted from the knee. Errors
// that are equal but for rounding tie, and the first of them is the knee.
static int find_knee(const double *y, int m) {
  double least = R_PosInf, top = 0;
  int    knee  = 1;
  for (int i = 0; i < m; i++) if (fabs(y[i]) > top) top = fabs(y[i]);
  for (int i = 1; i < m - 1; i++) {
    double err = line_error(y, 0, i, 0) + line_error(y, i - 1, m - 1, i);
    if (err < least - 1e-9 * top) { least = err; knee = i; }
  }
  return knee;
}


//------------------------------------------------------
// H(t), t = 1 .. t_max, for the singular values `s`.
//------------------------------------------------------
static void entropies(const double *s, int n, int t_max, double *H, double *pw) {
  for (int i = 0; i < n; i++) pw[i] = 1;
  for (int t = 0; t < t_max; t++) {
    double sum = 0, h = 0;
    for (int i = 0; i < n; i++) {
      pw[i] *= s[i];
      if (pw[i] < DBL_MIN) pw[i] = 0; // denormal numbers are slow
      sum += pw[i];
    }
    for (int i = 0; i < n; i++) {
      double q = pw[i] / sum + PH_EPS;
      h -= q * fx_log(q);
    }
    H[t] = h;
  }
}



//======================================================
// R interface.
//
// dist:      packed distances (double; no NA or < 0).
// n:         samples (n >= 2).
// k:         neighbours, 1 .. n - 1.
// alpha:     the kernel's decay.
// t:         diffusion time, or 0 to choose it.
// t_max:     the largest time tried (>= 3).
// h:         (1 - gamma) / 2.
// n_threads: threads.
//
// Returns list(potential = packed potential distances,
// t, entropy = H(1 .. t_max) or NULL, membership = each
// sample's connected component, top = the largest
// potential in absolute value, vne_ok).
//======================================================
SEXP C_phate(
    SEXP sexp_dist, SEXP sexp_n, SEXP sexp_k, SEXP sexp_alpha, SEXP sexp_t,
    SEXP sexp_t_max, SEXP sexp_h, SEXP sexp_n_threads ) {

  int n         = asInteger(sexp_n);
  int k         = asInteger(sexp_k);
  int t         = asInteger(sexp_t);
  int t_max     = asInteger(sexp_t_max);
  int n_threads = asInteger(sexp_n_threads);

  if (!isReal(sexp_dist) || n < 2 || k < 1 || k > n - 1 || t < 0 || t_max < 3 ||
      n_threads < 1 || XLENGTH(sexp_dist) != (R_xlen_t) n * (n - 1) / 2)
    error("Invalid arguments to C_phate()."); // # nocov

  ph_n     = n;
  ph_d     = REAL(sexp_dist);
  ph_alpha = asReal(sexp_alpha);
  ph_h     = asReal(sexp_h);


  //--------------------------------------------------
  // Bandwidths, and the distances past which g() is
  // surely below the threshold (with a margin).
  //--------------------------------------------------
  ph_eps   = (double *) R_alloc(n, sizeof(double));
  ph_reach = (double *) R_alloc(n, sizeof(double));
  {
    void   *top = vmaxget();
    int    *idx = (int *)    R_alloc((size_t) n * k, sizeof(int));
    double *dd  = (double *) R_alloc((size_t) n * k, sizeof(double));
    knn_from_dist(ph_d, n, k, 0, idx, dd, n_threads);
    double far = fx_exp(fx_log(-fx_log(PH_THRESH)) / ph_alpha) * (1 + 1e-9);
    for (int i = 0; i < n; i++) {
      ph_eps[i]   = dd[(size_t) i * k + k - 1];
      ph_reach[i] = ph_eps[i] * far;
    }
    vmaxset(top);
  }


  //--------------------------------------------------
  // The kernel, as compressed sparse rows.
  //--------------------------------------------------
  ph_p  = (size_t *) R_alloc((size_t) n + 1, sizeof(size_t));
  ph_nu = (double *) R_alloc(n, sizeof(double));
  ph_p[0] = 0;
  run_job(JOB_COUNT, n, 4.0 * n, n_threads);
  for (int i = 0; i < n; i++) ph_p[i + 1] += ph_p[i];
  ph_j = (int *)    R_alloc(ph_p[n], sizeof(int));
  ph_x = (double *) R_alloc(ph_p[n], sizeof(double));
  run_job(JOB_FILL, n, 4.0 * n, n_threads);

  SEXP sexp_part = PROTECT(allocVector(INTSXP, n));
  find_components(n, INTEGER(sexp_part), (int *) R_alloc(n, sizeof(int)));


  //--------------------------------------------------
  // The diffusion time.
  //--------------------------------------------------
  SEXP sexp_entropy = PROTECT(t ? R_NilValue : allocVector(REALSXP, t_max));
  int  vne_ok       = 1;
  if (!t) {
    void   *top = vmaxget();
    double *s   = (double *) R_alloc(n, sizeof(double));
    double *pw  = (double *) R_alloc(n, sizeof(double));
    ph_a = (double *) R_alloc((size_t) n * n, sizeof(double));
    run_job(JOB_GRAM, n, (double) ph_p[n] / n * ph_p[n] / n + n, n_threads);
    vne_ok = !sym_eigenvalues(ph_a, n, s, n_threads);
    // Eigenvalues within rounding of 0 are 0 (a singular P: duplicates).
    double none = n * DBL_EPSILON * s[n - 1];
    for (int i = 0; i < n; i++) s[i] = (s[i] > none) ? sqrt(s[i]) : 0;
    entropies(s, n, t_max, REAL(sexp_entropy), pw);
    t = find_knee(REAL(sexp_entropy), t_max);
    vmaxset(top);
  }


  //--------------------------------------------------
  // The potentials, and their distances.
  //--------------------------------------------------
  int n_blocks = (n + PH_ROWS - 1) / PH_ROWS;
  int n_tiles  = (n + PH_TILE - 1) / PH_TILE;
  ph_t    = t;
  ph_u    = (double *) R_alloc((size_t) n * n, sizeof(double));
  ph_work = (double *) R_alloc((size_t) n_threads * 2 * n * PH_ROWS, sizeof(double));
  run_job(JOB_WALK, n_blocks, (double) PH_ROWS * t * ((double) ph_p[n] + 2.0 * n), n_threads);

  double big = 0;
  for (size_t e = 0; e < (size_t) n * n; e++) if (fabs(ph_u[e]) > big) big = fabs(ph_u[e]);

  SEXP sexp_out = PROTECT(allocVector(REALSXP, XLENGTH(sexp_dist)));
  ph_out = REAL(sexp_out);
  run_job(JOB_DIST, n_tiles, 0.5 * PH_TILE * (double) n * n, n_threads);

  const char *names[] = { "potential", "t", "entropy", "membership", "top", "vne_ok", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_out);
  SET_VECTOR_ELT(sexp_result, 1, ScalarInteger(t));
  SET_VECTOR_ELT(sexp_result, 2, sexp_entropy);
  SET_VECTOR_ELT(sexp_result, 3, sexp_part);
  SET_VECTOR_ELT(sexp_result, 4, ScalarReal(big));
  SET_VECTOR_ELT(sexp_result, 5, ScalarLogical(vne_ok));

  UNPROTECT(4);
  return sexp_result;
}

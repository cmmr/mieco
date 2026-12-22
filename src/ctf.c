// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Ported from gemelli 0.0.13 (gemelli/factorization.py: tenals(),
// robust_tensor_power_method(), asymmetric_power_update(),
// construct_tensor(), eigval_update(), TensorFactorization._fit()), which
// carries this notice:
//
//   BSD 3-Clause License
//
//   Copyright (c) 2019, Cameron Martino
//   All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are
//   met:
//
//   * Redistributions of source code must retain the above copyright
//     notice, this list of conditions and the following disclaimer.
//
//   * Redistributions in binary form must reproduce the above copyright
//     notice, this list of conditions and the following disclaimer in the
//     documentation and/or other materials provided with the distribution.
//
//   * Neither the name of the copyright holder nor the names of its
//     contributors may be used to endorse or promote products derived from
//     this software without specific prior written permission.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
//   "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
//   LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
//   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
//   HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
//   SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
//   TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
//   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
//   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
//   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
//   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// The Mersenne Twister (MT19937) below is written from Matsumoto and
// Nishimura (1998) and follows the seeding (init_genrand()) of their 2002
// reference code mt19937ar.c, which carries this notice:
//
//   Copyright (C) 1997 - 2002, Makoto Matsumoto and Takuji Nishimura,
//   All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions
//   are met:
//
//     1. Redistributions of source code must retain the above copyright
//        notice, this list of conditions and the following disclaimer.
//
//     2. Redistributions in binary form must reproduce the above copyright
//        notice, this list of conditions and the following disclaimer in the
//        documentation and/or other materials provided with the distribution.
//
//     3. The names of its contributors may not be used to endorse or promote
//        products derived from this software without specific prior written
//        permission.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
//   "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
//   LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
//   A PARTICULAR PURPOSE ARE DISCLAIMED.  IN NO EVENT SHALL THE COPYRIGHT OWNER OR
//   CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
//   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
//   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
//   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
//   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
//   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
//   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

/*
 * Compositional tensor factorization (gemelli's ctf(): TensorFactorization
 * with its defaults). The tensor T is subjects x features x states (I x J x
 * K) of robust clr values, with zeros (missing values) wherever a subject
 * has no sample at a state or a count is 0. R (ctf.r) filters the table,
 * averages samples that share a cell, orders the subjects, features and
 * states as gemelli does, and passes the observed entries (i, j, k, value),
 * sorted by subject. Here, as gemelli's tenals():
 *
 *   1. Robust tensor power method (robust_tensor_power_method()). The
 *      factors A, B, C start as ones and the eigenvalues lambda as ones.
 *      For each component r: n_starts random starts (u0, v0, w0) from
 *      numpy's RandomState(42), re-seeded for every component, each drawn
 *      as subjects, features, states and normalised; power iterations
 *      x <- normalise(D x x x) of all three modes from the previous ones,
 *      on D = T - (sum lambda) u0 (x) v0 (x) w0 (gemelli's construct_tensor()
 *      of the start: every component's eigenvalue times the start's own
 *      outer product), until the summed change of the vectors is below
 *      1e-5 or max_power_iters; the start with the largest |T' . (a, b, c)|,
 *      T' = T - sum_c lambda_c A_c (x) B_c (x) C_c (over all R columns, the
 *      ones not found yet still ones), is column r, and its eigenvalue is
 *      T' . (A_r, B_r, C_r) with lambda_r still 1.
 *   2. Masked ALS (tenals()). For each component c: lambda_c = 0; E = T -
 *      the other components, on the observed entries; a = (E x b x c) /
 *      (mask x b^2 x c^2), then b with the new a, then c with both (zero
 *      denominators are 1); lambda_c = |c|, c /= lambda_c. Stop when
 *      |T - mask * model| / |T| < tol, or after max_iters.
 *   3. Components sorted by decreasing lambda, the factors with them (where
 *      gemelli reverses the factors' order: see ctf.r).
 *   4. rpca_pca() of A diag(lambda) B' (both centred): the subject scores,
 *      feature loadings and eigenvalues.
 *
 * The tensor is never formed: every contraction runs over the observed
 * entries, and the subtracted terms are rank one, so their contractions
 * factorise. The power method runs each start on one thread; the ALS
 * passes run over blocks of subjects, of features (through a permutation
 * of the entries) and of entries (for the states, whose partial sums are
 * added in block order). Results are the same for any number of threads.
 */

#include "mieco.h"

#define CTF_MAX_K       10
#define CTF_MIN_BLOCK   4096
#define CTF_MAX_BLOCKS  256
#define CTF_MIN_WORK    65536
#define CTF_TOL_RTPM    1e-5   // gemelli's tol_rtpm, which ctf() doesn't expose.
#define CTF_FILLNA      1.0    // gemelli's fillna.


//======================================================
// MT19937, as numpy's legacy RandomState(seed): seeded
// by init_genrand(seed), doubles from two draws as
// ((a >> 5) * 2^26 + (b >> 6)) / 2^53.
//======================================================
#define MT_N 624
#define MT_M 397

typedef struct {
  uint32_t mt[MT_N];
  int      mti;
} mt19937_t;

static void mt_seed(mt19937_t *s, uint32_t seed) {
  s->mt[0] = seed;
  for (int i = 1; i < MT_N; i++)
    s->mt[i] = 1812433253U * (s->mt[i - 1] ^ (s->mt[i - 1] >> 30)) + (uint32_t) i;
  s->mti = MT_N;
}

static uint32_t mt_next(mt19937_t *s) {
  if (s->mti >= MT_N) {
    for (int i = 0; i < MT_N; i++) {
      uint32_t y = (s->mt[i] & 0x80000000U) | (s->mt[(i + 1) % MT_N] & 0x7fffffffU);
      uint32_t v = s->mt[(i + MT_M) % MT_N] ^ (y >> 1);
      if (y & 1U) v ^= 0x9908b0dfU;
      s->mt[i] = v;
    }
    s->mti = 0;
  }
  uint32_t y = s->mt[s->mti++];
  y ^= (y >> 11);
  y ^= (y << 7)  & 0x9d2c5680U;
  y ^= (y << 15) & 0xefc60000U;
  y ^= (y >> 18);
  return y;
}

static double mt_double(mt19937_t *s) {
  uint32_t a = mt_next(s) >> 5, b = mt_next(s) >> 6;
  return ((double) a * 67108864.0 + (double) b) / 9007199254740992.0;
}

// The first n doubles of numpy's RandomState(seed).random_sample(), for
// the tests.
SEXP C_ctf_mt(SEXP sexp_seed, SEXP sexp_n) {
  int       n = asInteger(sexp_n);
  mt19937_t s;
  mt_seed(&s, (uint32_t) asReal(sexp_seed));
  SEXP res = PROTECT(allocVector(REALSXP, n));
  for (int i = 0; i < n; i++) REAL(res)[i] = mt_double(&s);
  UNPROTECT(1);
  return res;
}


//======================================================
// Shared with the worker threads.
//======================================================
static int           c_I, c_J, c_K, c_R, c_nnz;
static const int    *c_ei, *c_ej, *c_ek;   // Entries, sorted by subject.
static const double *c_ev;
static int          *c_spos;               // Subject i: c_spos[i] .. c_spos[i+1]-1.
static int          *c_fpos, *c_fperm;     // Feature j: c_fperm[c_fpos[j] .. c_fpos[j+1]-1].
static int           c_nsb, c_nfb, c_neb;  // Blocks of subjects, features, entries.
static int          *c_sb, *c_fb, *c_eb;   // Their boundaries.

static double       *c_A, *c_B, *c_C;      // Factors, row-major (I x R, J x R, K x R).
static double       *c_lam;                // Eigenvalues (R).

// Power method.
static int           p_nst, p_maxit;
static const double *p_starts;             // n_starts x (I + J + K): the normalised starts.
static double        p_lsum;               // Sum of the eigenvalues.
static double       *p_out;                // n_starts x (I + J + K): the results.
static double       *p_ts;                 // n_starts: their eigenvalues.
static double       *p_work;               // Per thread: 2 (I + J + K).
static int           p_nt;

// ALS.
static double       *a_res;                // The residual at each entry.
static double       *a_x, *a_y, *a_z;      // Component c of the three modes.
static double       *a_num, *a_den;        // Mode updates.
static double       *a_part;               // Per entry block: 2K partial sums, or 1.


#define FOREACH_BLOCK(nb)                                       \
  int thread_i  = ((worker_t *) arg)->i;                        \
  int n_threads = ((worker_t *) arg)->n;                        \
  for (int blk = thread_i; blk < (nb); blk += n_threads)


static double vnorm(const double *x, int n) {
  double s = 0;
  for (int i = 0; i < n; i++) s += x[i] * x[i];
  return sqrt(s);
}

static double vdot(const double *x, const double *y, int n) {
  double s = 0;
  for (int i = 0; i < n; i++) s += x[i] * y[i];
  return s;
}

// x . column c of the row-major n x R matrix M.
static double cdot(const double *M, int c, const double *x, int n) {
  double s = 0;
  for (int i = 0; i < n; i++) s += M[(size_t) i * c_R + c] * x[i];
  return s;
}


//------------------------------------------------------
// T' . (a, b, c), T' = T - sum_c lam_c A_c B_c C_c over
// all R columns (gemelli's eigval_update() of T -
// construct_tensor(eigvals, loadings)).
//------------------------------------------------------
static double deflated_value(const double *a, const double *b, const double *c) {
  double s = 0;
  for (int e = 0; e < c_nnz; e++)
    s += c_ev[e] * a[c_ei[e]] * b[c_ej[e]] * c[c_ek[e]];
  for (int q = 0; q < c_R; q++)
    s -= c_lam[q] * cdot(c_A, q, a, c_I) * cdot(c_B, q, b, c_J) * cdot(c_C, q, c, c_K);
  return s;
}


//------------------------------------------------------
// The power iterations of starts thread_i, thread_i +
// n_threads, ... (asymmetric_power_update()), then
// each one's eigenvalue (eigval_update()).
//------------------------------------------------------
static void *w_power(void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int I = c_I, J = c_J, K = c_K, L = c_I + c_J + c_K;

  double *x  = p_work + (size_t) thread_i * 2 * L;   // Current vectors.
  double *nx = x + L;                                // Their update.

  for (int st = thread_i; st < p_nst; st += n_threads) {

    const double *x0 = p_starts + (size_t) st * L;
    const double *u0 = x0, *v0 = x0 + I, *w0 = x0 + I + J;
    memcpy(x, x0, (size_t) L * sizeof(double));

    for (int it = 0; it < p_maxit; it++) {

      double *u = x, *v = x + I, *w = x + I + J;
      double *nu = nx, *nv = nx + I, *nw = nx + I + J;
      for (int t = 0; t < L; t++) nx[t] = 0;

      for (int e = 0; e < c_nnz; e++) {
        int    i = c_ei[e], j = c_ej[e], k = c_ek[e];
        double t = c_ev[e];
        nu[i] += t * v[j] * w[k];
        nv[j] += t * u[i] * w[k];
        nw[k] += t * u[i] * v[j];
      }

      // D = T - lsum u0 v0 w0.
      double du = vdot(u0, u, I), dv = vdot(v0, v, J), dw = vdot(w0, w, K);
      for (int t = 0; t < I; t++) nu[t] -= p_lsum * dv * dw * u0[t];
      for (int t = 0; t < J; t++) nv[t] -= p_lsum * du * dw * v0[t];
      for (int t = 0; t < K; t++) nw[t] -= p_lsum * du * dv * w0[t];

      double nru = vnorm(nu, I), nrv = vnorm(nv, J), nrw = vnorm(nw, K);
      for (int t = 0; t < I; t++) nu[t] /= nru;
      for (int t = 0; t < J; t++) nv[t] /= nrv;
      for (int t = 0; t < K; t++) nw[t] /= nrw;

      double d1 = 0, d2 = 0, d3 = 0;
      for (int t = 0; t < I; t++) d1 += (u[t] - nu[t]) * (u[t] - nu[t]);
      for (int t = 0; t < J; t++) d2 += (v[t] - nv[t]) * (v[t] - nv[t]);
      for (int t = 0; t < K; t++) d3 += (w[t] - nw[t]) * (w[t] - nw[t]);

      memcpy(x, nx, (size_t) L * sizeof(double));
      if (sqrt(d1) + sqrt(d2) + sqrt(d3) < CTF_TOL_RTPM) break;
    }

    // Normalised once more, as gemelli fills tU.
    double *out = p_out + (size_t) st * L;
    double  n1 = vnorm(x, I), n2 = vnorm(x + I, J), n3 = vnorm(x + I + J, K);
    for (int t = 0; t < I; t++) out[t]         = x[t] / n1;
    for (int t = 0; t < J; t++) out[I + t]     = x[I + t] / n2;
    for (int t = 0; t < K; t++) out[I + J + t] = x[I + J + t] / n3;

    p_ts[st] = deflated_value(out, out + I, out + I + J);
  }
  return NULL;
}


//------------------------------------------------------
// The residual at each entry without component a_c,
// whose eigenvalue is 0.
//------------------------------------------------------
static void *w_resid(void *arg) {
  int R = c_R;
  FOREACH_BLOCK(c_neb) {
    for (int e = c_eb[blk]; e < c_eb[blk + 1]; e++) {
      const double *a = c_A + (size_t) c_ei[e] * R;
      const double *b = c_B + (size_t) c_ej[e] * R;
      const double *c = c_C + (size_t) c_ek[e] * R;
      double s = 0;
      for (int q = 0; q < R; q++) s += c_lam[q] * a[q] * b[q] * c[q];
      a_res[e] = c_ev[e] - s;
    }
  }
  return NULL;
}

// Subjects: num_i = sum E y_j z_k, den_i = sum y_j^2 z_k^2.
static void *w_mode0(void *arg) {
  FOREACH_BLOCK(c_nsb) {
    for (int i = c_sb[blk]; i < c_sb[blk + 1]; i++) {
      double num = 0, den = 0;
      for (int e = c_spos[i]; e < c_spos[i + 1]; e++) {
        double yz = a_y[c_ej[e]] * a_z[c_ek[e]];
        num += a_res[e] * yz;
        den += yz * yz;
      }
      a_num[i] = num;
      a_den[i] = den;
    }
  }
  return NULL;
}

// Features: num_j = sum E x_i z_k, den_j = sum x_i^2 z_k^2.
static void *w_mode1(void *arg) {
  FOREACH_BLOCK(c_nfb) {
    for (int j = c_fb[blk]; j < c_fb[blk + 1]; j++) {
      double num = 0, den = 0;
      for (int p = c_fpos[j]; p < c_fpos[j + 1]; p++) {
        int    e  = c_fperm[p];
        double xz = a_x[c_ei[e]] * a_z[c_ek[e]];
        num += a_res[e] * xz;
        den += xz * xz;
      }
      a_num[j] = num;
      a_den[j] = den;
    }
  }
  return NULL;
}

// States: per entry block, num_k and den_k (2K values).
static void *w_mode2(void *arg) {
  int K = c_K;
  FOREACH_BLOCK(c_neb) {
    double *num = a_part + (size_t) blk * 2 * K, *den = num + K;
    for (int k = 0; k < 2 * K; k++) num[k] = 0;
    for (int e = c_eb[blk]; e < c_eb[blk + 1]; e++) {
      double xy = a_x[c_ei[e]] * a_y[c_ej[e]];
      num[c_ek[e]] += a_res[e] * xy;
      den[c_ek[e]] += xy * xy;
    }
  }
  return NULL;
}

// Per entry block, the sum of squares of T - the model.
static void *w_error(void *arg) {
  int R = c_R;
  FOREACH_BLOCK(c_neb) {
    double ss = 0;
    for (int e = c_eb[blk]; e < c_eb[blk + 1]; e++) {
      const double *a = c_A + (size_t) c_ei[e] * R;
      const double *b = c_B + (size_t) c_ej[e] * R;
      const double *c = c_C + (size_t) c_ek[e] * R;
      double s = 0;
      for (int q = 0; q < R; q++) s += c_lam[q] * a[q] * b[q] * c[q];
      ss += (c_ev[e] - s) * (c_ev[e] - s);
    }
    a_part[blk] = ss;
  }
  return NULL;
}


// Split `count` items with entry offsets `pos` into blocks of at least
// `target` entries; returns their number, boundaries in `bounds`.
static int ctf_blocks(const int *pos, int count, int target, int *bounds) {
  int nb = 0;
  bounds[0] = 0;
  for (int i = 0; i < count; ) {
    int start = pos[i];
    while (i < count && pos[i] - start < target) i++;
    bounds[++nb] = i;
  }
  return nb;
}


// A row-major n x R matrix as an R matrix (n x R), its columns in `ord`.
static SEXP ctf_matrix(const double *M, int n, const int *ord) {
  SEXP x = PROTECT(allocMatrix(REALSXP, n, c_R));
  for (int q = 0; q < c_R; q++)
    for (int i = 0; i < n; i++)
      REAL(x)[(size_t) q * n + i] = M[(size_t) i * c_R + ord[q]];
  UNPROTECT(1);
  return x;
}


//======================================================
// CTF of the tensor with observed entries (ei, ej, ek,
// ev) (0-based, sorted by subject), I x J x K, at rank
// R. With `debug`, also the power method's factors and
// eigenvalues (in gemelli's component order).
//
// Returns list(lambda, A, B, C, scores, loadings, eig,
// n_iters, cost, threads[, lambda0, A0, B0, C0]):
// lambda the eigenvalues, decreasing, with the factors'
// columns in that order (I x R, J x R, K x R); scores
// (I x R) and loadings (J x R) of the PCA of A diag(
// lambda) B', with eig (s^2, largest first); the ALS
// iterations run, and the relative error after each.
//======================================================
SEXP C_ctf(
    SEXP sexp_ei, SEXP sexp_ej, SEXP sexp_ek, SEXP sexp_ev, SEXP sexp_dims,
    SEXP sexp_R, SEXP sexp_max_iters, SEXP sexp_max_power_iters,
    SEXP sexp_n_starts, SEXP sexp_tol, SEXP sexp_debug, SEXP sexp_n_threads ) {

  int    I = INTEGER(sexp_dims)[0], J = INTEGER(sexp_dims)[1], K = INTEGER(sexp_dims)[2];
  int    R          = asInteger(sexp_R);
  int    max_iters  = asInteger(sexp_max_iters);
  int    max_pit    = asInteger(sexp_max_power_iters);
  int    n_starts   = asInteger(sexp_n_starts);
  double tol        = asReal(sexp_tol);
  int    debug      = asLogical(sexp_debug);
  int    n_threads  = asInteger(sexp_n_threads);
  int    nnz        = length(sexp_ev);
  int    L          = I + J + K;

  if (R < 1 || R > CTF_MAX_K || I < 1 || J < 1 || K < 1 || nnz < 1)
    error("Invalid arguments to C_ctf()."); // # nocov

  c_I = I; c_J = J; c_K = K; c_R = R; c_nnz = nnz;
  c_ei = INTEGER(sexp_ei); c_ej = INTEGER(sexp_ej); c_ek = INTEGER(sexp_ek);
  c_ev = REAL(sexp_ev);


  //--------------------------------------------------
  // Indexes: subjects' entries, features' entries,
  // blocks.
  //--------------------------------------------------
  c_spos  = (int *) R_alloc((size_t) I + 1, sizeof(int));
  c_fpos  = (int *) R_alloc((size_t) J + 1, sizeof(int));
  c_fperm = (int *) R_alloc((size_t) nnz, sizeof(int));
  for (int i = 0; i <= I; i++) c_spos[i] = 0;
  for (int j = 0; j <= J; j++) c_fpos[j] = 0;
  for (int e = 0; e < nnz; e++) {
    c_spos[c_ei[e] + 1]++;
    c_fpos[c_ej[e] + 1]++;
  }
  for (int i = 0; i < I; i++) c_spos[i + 1] += c_spos[i];
  for (int j = 0; j < J; j++) c_fpos[j + 1] += c_fpos[j];
  {
    int *at = (int *) R_alloc((size_t) J, sizeof(int));
    memcpy(at, c_fpos, (size_t) J * sizeof(int));
    for (int e = 0; e < nnz; e++) c_fperm[at[c_ej[e]]++] = e;
  }

  int target = nnz / CTF_MAX_BLOCKS + 1;
  if (target < CTF_MIN_BLOCK) target = CTF_MIN_BLOCK;

  c_sb  = (int *) R_alloc((size_t) I + 1, sizeof(int));
  c_fb  = (int *) R_alloc((size_t) J + 1, sizeof(int));
  c_nsb = ctf_blocks(c_spos, I, target, c_sb);
  c_nfb = ctf_blocks(c_fpos, J, target, c_fb);
  c_neb = (nnz + target - 1) / target;
  c_eb  = (int *) R_alloc((size_t) c_neb + 1, sizeof(int));
  for (int b = 0; b <= c_neb; b++) c_eb[b] = (b * (size_t) target < (size_t) nnz) ? b * target : nnz;

  int nt_pass = threads_for(n_threads, (double) nnz * 2 * R, CTF_MIN_WORK);


  //--------------------------------------------------
  // The factors start as ones, eigenvalues as ones.
  //--------------------------------------------------
  c_A   = (double *) R_alloc((size_t) I * R, sizeof(double));
  c_B   = (double *) R_alloc((size_t) J * R, sizeof(double));
  c_C   = (double *) R_alloc((size_t) K * R, sizeof(double));
  c_lam = (double *) R_alloc((size_t) R, sizeof(double));
  for (size_t t = 0; t < (size_t) I * R; t++) c_A[t] = 1;
  for (size_t t = 0; t < (size_t) J * R; t++) c_B[t] = 1;
  for (size_t t = 0; t < (size_t) K * R; t++) c_C[t] = 1;
  for (int q = 0; q < R; q++) c_lam[q] = 1;


  //--------------------------------------------------
  // 1. The robust tensor power method. RandomState(42)
  //    is re-seeded for every component, so every
  //    component has the same starts.
  //--------------------------------------------------
  double *starts = (double *) R_alloc((size_t) n_starts * L, sizeof(double));
  {
    mt19937_t rng;
    mt_seed(&rng, 42U);
    for (int st = 0; st < n_starts; st++) {
      double *x = starts + (size_t) st * L;
      for (int t = 0; t < L; t++) x[t] = mt_double(&rng);
      double n1 = vnorm(x, I), n2 = vnorm(x + I, J), n3 = vnorm(x + I + J, K);
      for (int t = 0; t < I; t++) x[t]         /= n1;
      for (int t = 0; t < J; t++) x[I + t]     /= n2;
      for (int t = 0; t < K; t++) x[I + J + t] /= n3;
    }
  }

  p_nst    = n_starts;
  p_maxit  = max_pit;
  p_starts = starts;
  p_out    = (double *) R_alloc((size_t) n_starts * L, sizeof(double));
  p_ts     = (double *) R_alloc((size_t) n_starts, sizeof(double));
  p_nt     = threads_for(n_threads, (double) nnz * 3 * max_pit * n_starts, CTF_MIN_WORK);
  if (p_nt > n_starts) p_nt = n_starts;
  p_work   = (double *) R_alloc((size_t) p_nt * 2 * L, sizeof(double));

  for (int r = 0; r < R; r++) {

    p_lsum = 0;
    for (int q = 0; q < R; q++) p_lsum += c_lam[q];

    run_parallel(w_power, p_nt, p_nt > 1 ? 100 : 1);
    R_CheckUserInterrupt();

    int best = 0;
    for (int st = 1; st < n_starts; st++)
      if (fabs(p_ts[st]) > fabs(p_ts[best])) best = st;

    const double *x = p_out + (size_t) best * L;
    double n1 = vnorm(x, I), n2 = vnorm(x + I, J), n3 = vnorm(x + I + J, K);
    for (int t = 0; t < I; t++) c_A[(size_t) t * R + r] = x[t] / n1;
    for (int t = 0; t < J; t++) c_B[(size_t) t * R + r] = x[I + t] / n2;
    for (int t = 0; t < K; t++) c_C[(size_t) t * R + r] = x[I + J + t] / n3;

    double *a = (double *) R_alloc((size_t) L, sizeof(double));
    for (int t = 0; t < I; t++) a[t]         = c_A[(size_t) t * R + r];
    for (int t = 0; t < J; t++) a[I + t]     = c_B[(size_t) t * R + r];
    for (int t = 0; t < K; t++) a[I + J + t] = c_C[(size_t) t * R + r];
    c_lam[r] = deflated_value(a, a + I, a + I + J);
  }

  int  nprot = 0;
  SEXP dbg[4] = { R_NilValue, R_NilValue, R_NilValue, R_NilValue };
  int *id = (int *) R_alloc((size_t) R, sizeof(int));
  for (int q = 0; q < R; q++) id[q] = q;
  if (debug) {
    dbg[0] = PROTECT(allocVector(REALSXP, R)); nprot++;
    memcpy(REAL(dbg[0]), c_lam, (size_t) R * sizeof(double));
    dbg[1] = PROTECT(ctf_matrix(c_A, I, id)); nprot++;
    dbg[2] = PROTECT(ctf_matrix(c_B, J, id)); nprot++;
    dbg[3] = PROTECT(ctf_matrix(c_C, K, id)); nprot++;
  }


  //--------------------------------------------------
  // 2. Masked ALS.
  //--------------------------------------------------
  a_res  = (double *) R_alloc((size_t) nnz, sizeof(double));
  a_x    = (double *) R_alloc((size_t) I, sizeof(double));
  a_y    = (double *) R_alloc((size_t) J, sizeof(double));
  a_z    = (double *) R_alloc((size_t) K, sizeof(double));
  int mx = I > J ? I : J;
  a_num  = (double *) R_alloc((size_t) mx, sizeof(double));
  a_den  = (double *) R_alloc((size_t) mx, sizeof(double));
  a_part = (double *) R_alloc((size_t) c_neb * 2 * K + 1, sizeof(double));

  double ss0 = 0;
  for (int e = 0; e < nnz; e++) ss0 += c_ev[e] * c_ev[e];

  double *cost    = (double *) R_alloc((size_t) max_iters, sizeof(double));
  int     n_iters = 0;

  for (int it = 0; it < max_iters; it++) {

    for (int c = 0; c < R; c++) {

      c_lam[c] = 0;
      run_parallel(w_resid, nt_pass, nnz);

      for (int t = 0; t < I; t++) a_x[t] = c_A[(size_t) t * R + c];
      for (int t = 0; t < J; t++) a_y[t] = c_B[(size_t) t * R + c];
      for (int t = 0; t < K; t++) a_z[t] = c_C[(size_t) t * R + c];

      // Subjects (gemelli divides by the eigenvalue, 0 and so filled to 1).
      run_parallel(w_mode0, nt_pass, nnz);
      for (int t = 0; t < I; t++) {
        a_x[t] = a_num[t] / (a_den[t] == 0 ? CTF_FILLNA : a_den[t]);
        c_A[(size_t) t * R + c] = a_x[t];
      }
      c_lam[c] = CTF_FILLNA;

      // Features.
      run_parallel(w_mode1, nt_pass, nnz);
      for (int t = 0; t < J; t++) {
        a_y[t] = a_num[t] / (a_den[t] == 0 ? CTF_FILLNA : a_den[t]);
        c_B[(size_t) t * R + c] = a_y[t];
      }

      // States, normalised: their norm is the eigenvalue.
      run_parallel(w_mode2, nt_pass, nnz);
      for (int t = 0; t < K; t++) {
        double num = 0, den = 0;
        for (int b = 0; b < c_neb; b++) {
          num += a_part[(size_t) b * 2 * K + t];
          den += a_part[(size_t) b * 2 * K + K + t];
        }
        a_z[t] = num / (den == 0 ? CTF_FILLNA : den);
      }
      double lam = vnorm(a_z, K);
      if (lam == 0) lam = CTF_FILLNA;
      c_lam[c] = lam;
      for (int t = 0; t < K; t++) c_C[(size_t) t * R + c] = a_z[t] / lam;
    }

    run_parallel(w_error, nt_pass, nnz);
    double ss = 0;
    for (int b = 0; b < c_neb; b++) ss += a_part[b];
    cost[it] = sqrt(ss / ss0);
    n_iters  = it + 1;
    R_CheckUserInterrupt();
    if (cost[it] < tol) break;
  }

  for (size_t t = 0; t < (size_t) I * R; t++)
    if (ISNAN(c_A[t])) error("The factorization did not converge (it gave NaN)."); // # nocov
  for (size_t t = 0; t < (size_t) J * R; t++)
    if (ISNAN(c_B[t])) error("The factorization did not converge (it gave NaN)."); // # nocov
  for (size_t t = 0; t < (size_t) K * R; t++)
    if (ISNAN(c_C[t])) error("The factorization did not converge (it gave NaN)."); // # nocov


  //--------------------------------------------------
  // 3. Components by decreasing eigenvalue (ties: the
  //    later component first, as numpy's reversed
  //    argsort).
  //--------------------------------------------------
  int *ord = (int *) R_alloc((size_t) R, sizeof(int));
  for (int q = 0; q < R; q++) ord[q] = R - 1 - q;
  for (int a = 1; a < R; a++) {          // Insertion sort, stable.
    int v = ord[a], b = a - 1;
    while (b >= 0 && c_lam[ord[b]] < c_lam[v]) { ord[b + 1] = ord[b]; b--; }
    ord[b + 1] = v;
  }


  //--------------------------------------------------
  // 4. PCA of A diag(lambda) B'.
  //--------------------------------------------------
  double *S = (double *) R_alloc((size_t) R * R, sizeof(double));
  for (int t = 0; t < R * R; t++) S[t] = 0;
  for (int q = 0; q < R; q++) S[q * R + q] = c_lam[q];

  SEXP sexp_scores   = PROTECT(allocMatrix(REALSXP, I, R)); nprot++;
  SEXP sexp_loadings = PROTECT(allocMatrix(REALSXP, J, R)); nprot++;
  SEXP sexp_eig      = PROTECT(allocVector(REALSXP, R));    nprot++;
  rpca_pca(c_A, S, c_B, I, J, R, REAL(sexp_scores), REAL(sexp_loadings), REAL(sexp_eig));

  SEXP sexp_lam = PROTECT(allocVector(REALSXP, R)); nprot++;
  for (int q = 0; q < R; q++) REAL(sexp_lam)[q] = c_lam[ord[q]];
  SEXP sexp_cost = PROTECT(allocVector(REALSXP, n_iters)); nprot++;
  memcpy(REAL(sexp_cost), cost, (size_t) n_iters * sizeof(double));

  const char *names[] = {
    "lambda", "A", "B", "C", "scores", "loadings", "eig", "n_iters", "cost",
    "threads", "lambda0", "A0", "B0", "C0", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names)); nprot++;
  SET_VECTOR_ELT(res, 0, sexp_lam);
  SET_VECTOR_ELT(res, 1, ctf_matrix(c_A, I, ord));
  SET_VECTOR_ELT(res, 2, ctf_matrix(c_B, J, ord));
  SET_VECTOR_ELT(res, 3, ctf_matrix(c_C, K, ord));
  SET_VECTOR_ELT(res, 4, sexp_scores);
  SET_VECTOR_ELT(res, 5, sexp_loadings);
  SET_VECTOR_ELT(res, 6, sexp_eig);
  SET_VECTOR_ELT(res, 7, ScalarInteger(n_iters));
  SET_VECTOR_ELT(res, 8, sexp_cost);
  SET_VECTOR_ELT(res, 9, ScalarInteger(p_nt > nt_pass ? p_nt : nt_pass));
  for (int t = 0; t < 4; t++) SET_VECTOR_ELT(res, 10 + t, dbg[t]);

  UNPROTECT(nprot);
  return res;
}


//======================================================
// Euclidean distances between the rows of x (an n x r
// matrix), as a dist object's values.
//======================================================
SEXP C_ctf_dist(SEXP sexp_x, SEXP sexp_n_threads) {
  int     n = nrows(sexp_x), r = ncols(sexp_x);
  double *U = (double *) R_alloc((size_t) n * r + 1, sizeof(double));
  for (int i = 0; i < n; i++)
    for (int a = 0; a < r; a++)
      U[(size_t) i * r + a] = REAL(sexp_x)[(size_t) a * n + i];
  return rpca_dist(U, n, r, asInteger(sexp_n_threads));
}

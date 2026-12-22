// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Ported from gemelli 0.0.13 (gemelli/rpca.py: joint_rpca(),
// joint_optspace_helper(), transform_helper(); gemelli/optspace.py:
// OptSpace.joint_solve()), which carries this notice:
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

/*
 * Joint-RPCA (gemelli's joint_rpca()): one OptSpace model with shared
 * sample factors U and per-table feature factors V_t, fitted to T tables
 * of robust clr values measured on the same samples, with held-out test
 * samples giving a cross-validated reconstruction error per iteration.
 *
 * R (rpca_joint.r) filters the tables, matches their samples and splits
 * them into training and test samples; C_rpca_joint_table() reads and
 * filters one table and returns its robust clr values as CSR. Here, with
 * n training samples, table t (n x m_t, observed entries only) and their
 * stack M = [M_1 ... M_T] (n x m, m = sum m_t), as gemelli's
 * OptSpace.joint_solve():
 *
 *   1. Rescale M so that ||M||_F^2 = nnz * r; eps = nnz / sqrt(m n),
 *      rho = eps n. (The tables M_t themselves are not rescaled.)
 *   2. U, V: M's top r singular vectors, scaled by sqrt(n) and sqrt(m),
 *      in svds()'s order (smallest singular value first); S solved on M.
 *      V_t: table t's rows of V.
 *   3. Each iteration, for each table t: a gradient step and line search
 *      from (U, V_t, S) on M_t, as rpca()'s, giving U_t and V_t; S_t
 *      solved on M_t with the old U; and the test error: the test rows of
 *      table t, centred (rows, then columns, over observed entries), are
 *      projected as T_t V_t / diag(S_t), reconstructed with S_t V_t', and
 *      compared over the observed entries (RMS). Then s = the top r
 *      eigenvalues of mean_t(U_t U_t'), smallest first, divided by their
 *      norm; U = mean_t(U_t); V_t <- V_t diag(s); S = diag(s).
 *   4. S /= the rescaling; columns in decreasing order of S.
 *   5. rpca()'s PCA of J U S V' J (rpca_pca()); the test samples are
 *      projected as (their rclr values over all tables, centred by rows,
 *      then columns, over observed entries) v / ||s|| (gemelli's
 *      transform_helper()).
 *
 * Differences from the paper, kept from gemelli because they define its
 * results: the S_t of step 3 uses U from before the step; S is replaced
 * by the normalised eigenvalues of step 3, whose smallest goes with the
 * initial factors' first column (svds()'s ascending order), so V_t's
 * columns are rescaled in that order; the test samples are divided by
 * one norm ||s|| rather than by each axis's singular value.
 *
 * Where gemelli forms dense n x m arrays, the steps here work from the
 * observed entries (rpca.c's passes, threaded and deterministic). The top
 * r eigenvalues of mean_t(U_t U_t'), an n x n matrix, are those of the
 * rT x rT matrix W'W / T with W = [U_1 ... U_T], which is never larger
 * than 100 x 100 per table.
 */

#include "mieco.h"

#define RPCA_NORM_RCLR 5
#define RJ_MAX_K       10


// Frees new_ecomatrix()'s allocations, then raises an R error.
#define STOP(...) do { free_all(); error(__VA_ARGS__); } while (0)


//======================================================
// One table, for rpca_joint(): read, restricted to the
// samples `rows` (1-based, in that order; NULL: all)
// and the features `cols` (logical; NULL: all), and
// filtered as rpca()'s, dropping samples with a
// single non-zero feature. With `sexp_rclr` TRUE (1),
// also the robust clr values of the kept samples and
// features (with 2, for ctf(), their counts instead),
// as CSR (row k's entries at rpos[k] .. rpos[k+1]-1, at
// 0-based columns ridx, values rval).
//
// Returns list(samples, features, single, n0, rpos,
// ridx, rval): the kept samples and the samples with a
// single non-zero feature (1-based positions in the
// table), the kept features (1-based), and the
// table's number of samples.
//======================================================
SEXP C_rpca_joint_table(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_rows, SEXP sexp_cols,
    SEXP sexp_msc, SEXP sexp_mfc, SEXP sexp_mff, SEXP sexp_rclr,
    SEXP sexp_n_threads ) {

  double msc       = asReal(sexp_msc);
  double mfc       = asReal(sexp_mfc);
  double mff       = asReal(sexp_mff);
  int    want_rclr = asInteger(sexp_rclr); // 0, 1 (rclr) or 2 (counts)
  int    n_threads = asInteger(sexp_n_threads);

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);

  int           N0   = em->n_samples, P0 = em->n_otus, e1 = em->nnz;
  const int    *tpos = em->pos_vec, *tidx = em->otu_vec;
  const double *tval = em->val_vec;

  for (int e = 0; e < e1; e++) {
    if (!R_FINITE(tval[e])) STOP("`counts` must not contain NA, NaN, or infinite values.");
    if (tval[e] < 0)        STOP("`counts` must not contain negative values.");
  }

  if (!isNull(sexp_cols) && length(sexp_cols) != P0)
    STOP("Invalid cols in C_rpca_joint_table()."); // # nocov
  const int *cols = isNull(sexp_cols) ? NULL : LOGICAL(sexp_cols);

  // The samples and features to keep, as a table of their own.
  int  N    = isNull(sexp_rows) ? N0 : length(sexp_rows);
  int *rows = (int *) R_alloc(N > 0 ? N : 1, sizeof(int));
  for (int i = 0; i < N; i++) {
    rows[i] = isNull(sexp_rows) ? i : INTEGER(sexp_rows)[i] - 1;
    if (rows[i] < 0 || rows[i] >= N0) STOP("Invalid rows in C_rpca_joint_table()."); // # nocov
  }

  int *spos = (int *) R_alloc((size_t) N + 1, sizeof(int));
  spos[0] = 0;
  for (int i = 0; i < N; i++) {
    int c = 0;
    for (int e = tpos[rows[i]]; e < tpos[rows[i] + 1]; e++)
      if (!cols || cols[tidx[e]]) c++;
    spos[i + 1] = spos[i] + c;
  }
  size_t  snz  = (size_t) spos[N];
  int    *sidx = (int *)    R_alloc(snz > 0 ? snz : 1, sizeof(int));
  double *sval = (double *) R_alloc(snz > 0 ? snz : 1, sizeof(double));
  for (int i = 0; i < N; i++) {
    int at = spos[i];
    for (int e = tpos[rows[i]]; e < tpos[rows[i] + 1]; e++)
      if (!cols || cols[tidx[e]]) {
        sidx[at] = tidx[e];
        sval[at] = tval[e];
        at++;
      }
  }

  int *f_new  = (int *) R_alloc(P0 > 0 ? P0 : 1, sizeof(int));
  int *s_new  = (int *) R_alloc(N > 0 ? N : 1, sizeof(int));
  int *single = (int *) R_alloc(N > 0 ? N : 1, sizeof(int));
  int  n, m, n_single;

  rpca_filter(N, P0, spos, sidx, sval, msc, mfc, mff, 1,
              s_new, f_new, single, &n_single, &n, &m);

  int *s_idx = (int *) R_alloc(n > 0 ? n : 1, sizeof(int));
  int *f_idx = (int *) R_alloc(m > 0 ? m : 1, sizeof(int));
  for (int i = 0; i < N;  i++) if (s_new[i] >= 0) s_idx[s_new[i]] = i;
  for (int j = 0; j < P0; j++) if (f_new[j] >= 0) f_idx[f_new[j]] = j;

  int nprot = 0;
  SEXP sexp_rpos = R_NilValue, sexp_ridx = R_NilValue, sexp_rval = R_NilValue;

  if (want_rclr) {

    int nnz = 0;
    for (int k = 0; k < n; k++)
      for (int e = spos[s_idx[k]]; e < spos[s_idx[k] + 1]; e++)
        if (f_new[sidx[e]] >= 0) nnz++;
    size_t nnz_z = (size_t) nnz;

    int    *rpos = (int *)    R_alloc((size_t) n + 1, sizeof(int));
    int    *ridx = (int *)    R_alloc(nnz_z > 0 ? nnz_z : 1, sizeof(int));
    double *rval = (double *) R_alloc(nnz_z > 0 ? nnz_z : 1, sizeof(double));

    nnz = 0;
    for (int k = 0; k < n; k++) {
      int i = s_idx[k];
      rpos[k] = nnz;
      for (int e = spos[i]; e < spos[i + 1]; e++)
        if (f_new[sidx[e]] >= 0) {
          ridx[nnz] = f_new[sidx[e]];
          rval[nnz] = sval[e];
          nnz++;
        }
    }
    rpos[n] = nnz;

    // Robust clr (normalize.c), each sample by one thread.
    sexp_rpos = PROTECT(allocVector(INTSXP,  n + 1)); nprot++;
    sexp_ridx = PROTECT(allocVector(INTSXP,  nnz));   nprot++;
    sexp_rval = PROTECT(allocVector(REALSXP, nnz));   nprot++;
    if (want_rclr == 1 && n > 0 && nnz > 0) {
      ecomatrix_t fem = {
        .n_samples = n, .n_otus = m, .nnz = nnz,
        .pos_vec = rpos, .otu_vec = ridx, .val_vec = rval };
      int nt = threads_for(n_threads, (double) nnz * 4, 65536);
      normalize(&fem, RPCA_NORM_RCLR, nt, 0, NULL);
      memcpy(REAL(sexp_rval), fem.val_vec, nnz_z * sizeof(double));
    }
    else if (nnz > 0) {
      memcpy(REAL(sexp_rval), rval, nnz_z * sizeof(double));
    }
    memcpy(INTEGER(sexp_rpos), rpos, ((size_t) n + 1) * sizeof(int));
    if (nnz > 0) memcpy(INTEGER(sexp_ridx), ridx, nnz_z * sizeof(int));
  }
  free_all();

  SEXP sexp_sam    = PROTECT(allocVector(INTSXP, n));        nprot++;
  SEXP sexp_fea    = PROTECT(allocVector(INTSXP, m));        nprot++;
  SEXP sexp_single = PROTECT(allocVector(INTSXP, n_single)); nprot++;
  for (int k = 0; k < n; k++)        INTEGER(sexp_sam)[k]    = rows[s_idx[k]] + 1;
  for (int l = 0; l < m; l++)        INTEGER(sexp_fea)[l]    = f_idx[l] + 1;
  for (int i = 0; i < n_single; i++) INTEGER(sexp_single)[i] = rows[single[i]] + 1;

  const char *names[] = { "samples", "features", "single", "n0", "rpos", "ridx", "rval", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names)); nprot++;
  SET_VECTOR_ELT(res, 0, sexp_sam);
  SET_VECTOR_ELT(res, 1, sexp_fea);
  SET_VECTOR_ELT(res, 2, sexp_single);
  SET_VECTOR_ELT(res, 3, ScalarInteger(N0));
  SET_VECTOR_ELT(res, 4, sexp_rpos);
  SET_VECTOR_ELT(res, 5, sexp_ridx);
  SET_VECTOR_ELT(res, 6, sexp_rval);

  UNPROTECT(nprot);
  return res;
}


//======================================================
// A table given from R as list(rpos, ridx, rval, m): n
// rows (length(rpos) - 1), m columns.
//======================================================
typedef struct {
  int           n, m;
  const int    *rpos, *ridx;
  const double *rval;
} rj_in_t;

static rj_in_t rj_in(SEXP x) {
  rj_in_t t;
  SEXP rpos = VECTOR_ELT(x, 0);
  t.n    = length(rpos) - 1;
  t.m    = asInteger(VECTOR_ELT(x, 3));
  t.rpos = INTEGER(rpos);
  t.ridx = INTEGER(VECTOR_ELT(x, 1));
  t.rval = REAL(VECTOR_ELT(x, 2));
  return t;
}

// The rows `which` (n_which of them) of `t`, as a new
// CSR (R_alloc'd). Columns are offset by `off`.
static void rj_rows(const rj_in_t *t, const int *which, int n_which, int off,
                    int **rpos, int **ridx, double **rval) {
  int *pos = (int *) R_alloc((size_t) n_which + 1, sizeof(int));
  pos[0] = 0;
  for (int k = 0; k < n_which; k++)
    pos[k + 1] = pos[k] + t->rpos[which[k] + 1] - t->rpos[which[k]];
  size_t  nz  = (size_t) pos[n_which];
  int    *idx = (int *)    R_alloc(nz > 0 ? nz : 1, sizeof(int));
  double *val = (double *) R_alloc(nz > 0 ? nz : 1, sizeof(double));
  for (int k = 0; k < n_which; k++) {
    int at = pos[k];
    for (int e = t->rpos[which[k]]; e < t->rpos[which[k] + 1]; e++, at++) {
      idx[at] = t->ridx[e] + off;
      val[at] = t->rval[e];
    }
  }
  *rpos = pos; *ridx = idx; *rval = val;
}


//======================================================
// rpca() of one table given as list(rpos, ridx, rval,
// m), for the automatic test samples: rpca_core() with
// gemelli's OptSpace defaults (5 iterations, tol 1e-5).
//======================================================
SEXP C_rpca_joint_split(SEXP sexp_tab, SEXP sexp_k, SEXP sexp_step, SEXP sexp_n_threads) {

  rj_in_t t   = rj_in(sexp_tab);
  int     all = t.n;
  int    *w   = (int *) R_alloc(all > 0 ? all : 1, sizeof(int));
  for (int k = 0; k < all; k++) w[k] = k;

  int *rpos, *ridx; double *rval;
  rj_rows(&t, w, all, 0, &rpos, &ridx, &rval);

  return rpca_core(
    t.n, t.m, rpos, ridx, rval, asInteger(sexp_k), 5, 1e-5, 0, 0,
    asReal(sexp_step), asInteger(sexp_n_threads),
    "There is no variation in the first table to choose test samples by: "
    "every sample's non-zero counts are equal." );
}


//======================================================
// The test error of one table: its test rows T (CSR,
// nt rows, raw values; centred here, in place, by rows
// then columns over observed entries), V (m x r) and S
// (r x r, row-major). NaN when nothing is observed.
//======================================================
static double rj_test_error(int nt, int m, int r, const int *tpos, const int *tidx,
                            double *tval, const double *V, const double *S,
                            double *colsum, int *colcnt) {

  int nz = tpos[nt];
  if (nz == 0) return R_NaN;

  for (int k = 0; k < nt; k++) {
    int c = tpos[k + 1] - tpos[k];
    if (c == 0) continue;
    double s = 0;
    for (int e = tpos[k]; e < tpos[k + 1]; e++) s += tval[e];
    s /= c;
    for (int e = tpos[k]; e < tpos[k + 1]; e++) tval[e] -= s;
  }
  for (int l = 0; l < m; l++) { colsum[l] = 0; colcnt[l] = 0; }
  for (int e = 0; e < nz; e++) { colsum[tidx[e]] += tval[e]; colcnt[tidx[e]]++; }
  for (int l = 0; l < m; l++) if (colcnt[l]) colsum[l] /= colcnt[l];
  for (int e = 0; e < nz; e++) tval[e] -= colsum[tidx[e]];

  double ss = 0, ut[RJ_MAX_K], us[RJ_MAX_K];
  for (int k = 0; k < nt; k++) {
    for (int a = 0; a < r; a++) ut[a] = 0;
    for (int e = tpos[k]; e < tpos[k + 1]; e++) {
      const double *v = V + (size_t) tidx[e] * r;
      for (int a = 0; a < r; a++) ut[a] += tval[e] * v[a];
    }
    for (int a = 0; a < r; a++) ut[a] /= S[a * r + a];
    // (ut S)[b]
    for (int b = 0; b < r; b++) {
      double s = 0;
      for (int a = 0; a < r; a++) s += ut[a] * S[a * r + b];
      us[b] = s;
    }
    for (int e = tpos[k]; e < tpos[k + 1]; e++) {
      const double *v = V + (size_t) tidx[e] * r;
      double x = 0;
      for (int b = 0; b < r; b++) x += us[b] * v[b];
      double d = tval[e] - x;
      ss += d * d;
    }
  }
  return sqrt(ss) / sqrt((double) nz);
}


//======================================================
// R interface for rpca_joint().
//
// `sexp_tabs`: the T tables, each list(rpos, ridx, rval,
// m) over the same n samples (rows), with robust clr
// (or given) values at the observed entries.
// `sexp_test`: logical, n, the test samples. `sexp_k`:
// rank. `sexp_iters`: iterations. `sexp_step`:
// OptSpace's step_size. `sexp_dm`: also return the
// distances. `sexp_debug`: also return intermediate
// results for the tests.
//
// Returns list(scores, loadings, eig, k, cv, cv_sd,
// n_iters, dist, ss, lanczos_steps, lanczos_converged,
// threads, sv, debug): scores n x r (u * s for
// training samples; gemelli's projection times s for
// test samples), loadings m x r (v, the tables'
// features stacked), eig (s^2), the cross-validation
// error's mean and sd over the tables after each
// iteration, the training values' sum of squares, and
// gemelli's singular values s.
//======================================================
SEXP C_rpca_joint(
    SEXP sexp_tabs, SEXP sexp_test, SEXP sexp_k, SEXP sexp_iters,
    SEXP sexp_step, SEXP sexp_dm, SEXP sexp_debug, SEXP sexp_n_threads ) {

  int    T         = length(sexp_tabs);
  int    n_all     = length(sexp_test);
  int    r         = asInteger(sexp_k);
  int    max_iter  = asInteger(sexp_iters);
  double step      = asReal(sexp_step);
  int    want_dm   = asLogical(sexp_dm);
  int    debug     = asLogical(sexp_debug);
  int    n_threads = asInteger(sexp_n_threads);
  const int *is_test = LOGICAL(sexp_test);

  if (T < 1 || r < 1 || r > RJ_MAX_K || max_iter < 1 || n_threads < 1 || !(step > 0))
    error("Invalid arguments to C_rpca_joint()."); // # nocov

  rj_in_t *in  = (rj_in_t *) R_alloc(T, sizeof(rj_in_t));
  int     *off = (int *)     R_alloc((size_t) T + 1, sizeof(int));
  off[0] = 0;
  int max_m = 0;
  for (int t = 0; t < T; t++) {
    in[t] = rj_in(VECTOR_ELT(sexp_tabs, t));
    if (in[t].n != n_all) error("Invalid tables in C_rpca_joint()."); // # nocov
    off[t + 1] = off[t] + in[t].m;
    if (in[t].m > max_m) max_m = in[t].m;
  }
  int m = off[T];

  // Training and test samples.
  int *tr = (int *) R_alloc(n_all > 0 ? n_all : 1, sizeof(int));
  int *te = (int *) R_alloc(n_all > 0 ? n_all : 1, sizeof(int));
  int  n = 0, nt = 0;
  for (int k = 0; k < n_all; k++) { if (is_test[k]) te[nt++] = k; else tr[n++] = k; }

  if (r > n - 1 || r > m - 1) error("Invalid arguments to C_rpca_joint()."); // # nocov


  //--------------------------------------------------
  // Each table's training and test rows; the training
  // rows' stack, rescaled.
  //--------------------------------------------------
  int    **tpos = (int **)    R_alloc(T, sizeof(int *));
  int    **tidx = (int **)    R_alloc(T, sizeof(int *));
  double **tval = (double **) R_alloc(T, sizeof(double *));
  int    **qpos = (int **)    R_alloc(T, sizeof(int *));
  int    **qidx = (int **)    R_alloc(T, sizeof(int *));
  double **qval = (double **) R_alloc(T, sizeof(double *));

  for (int t = 0; t < T; t++) {
    rj_rows(&in[t], tr, n,  0, &tpos[t], &tidx[t], &tval[t]);
    rj_rows(&in[t], te, nt, 0, &qpos[t], &qidx[t], &qval[t]);
  }

  int *spos = (int *) R_alloc((size_t) n + 1, sizeof(int));
  spos[0] = 0;
  for (int k = 0; k < n; k++) {
    int c = 0;
    for (int t = 0; t < T; t++) c += tpos[t][k + 1] - tpos[t][k];
    spos[k + 1] = spos[k] + c;
  }
  int     nnz  = spos[n];
  size_t  nnzz = (size_t) nnz;
  int    *sidx = (int *)    R_alloc(nnzz > 0 ? nnzz : 1, sizeof(int));
  double *sval = (double *) R_alloc(nnzz > 0 ? nnzz : 1, sizeof(double));
  for (int k = 0; k < n; k++) {
    int at = spos[k];
    for (int t = 0; t < T; t++)
      for (int e = tpos[t][k]; e < tpos[t][k + 1]; e++, at++) {
        sidx[at] = tidx[t][e] + off[t];
        sval[at] = tval[t][e];
      }
  }

  double ss = 0;
  for (int e = 0; e < nnz; e++) ss += sval[e] * sval[e];
  if (!(ss > 0))
    error("There is no variation to ordinate: the training samples' observed values are all 0.");

  double rescal = sqrt((double) nnz * r / ss);
  double eps    = nnz / sqrt((double) m * n);
  double rho    = eps * n;
  for (int e = 0; e < nnz; e++) sval[e] *= rescal;

  rpca_tab_t  stack;
  rpca_tab_t *tabs = (rpca_tab_t *) R_alloc(T, sizeof(rpca_tab_t));
  rpca_tab_init(&stack, n, m, spos, sidx, sval, r, n_threads);
  int max_rb = stack.n_rb, nt_max = stack.nt_rows;
  if (stack.nt_cols > nt_max) nt_max = stack.nt_cols;
  for (int t = 0; t < T; t++) {
    rpca_tab_init(&tabs[t], n, in[t].m, tpos[t], tidx[t], tval[t], r, n_threads);
    if (tabs[t].n_rb > max_rb) max_rb = tabs[t].n_rb;
  }
  rpca_ws_init(r, max_rb, step);


  //--------------------------------------------------
  // Initial factors: the stack's top singular vectors,
  // smallest first (as svds() returns them), and S.
  //--------------------------------------------------
  size_t nr_ = (size_t) n * r, mr_ = (size_t) m * r;
  int    r2  = r * r;

  double *U    = (double *) R_alloc(nr_, sizeof(double)); // row-major
  double *V    = (double *) R_alloc(mr_, sizeof(double));
  double *Ut   = (double *) R_alloc(nr_ * T, sizeof(double));
  double *US   = (double *) R_alloc(nr_, sizeof(double));
  double *RVS  = (double *) R_alloc(nr_, sizeof(double));
  double *dU   = (double *) R_alloc(nr_, sizeof(double));
  double *dUS  = (double *) R_alloc(nr_, sizeof(double));
  size_t  mm_  = (size_t) max_m * r;
  double *VS   = (double *) R_alloc(mm_ > 0 ? mm_ : 1, sizeof(double));
  double *RUS  = (double *) R_alloc(mm_ > 0 ? mm_ : 1, sizeof(double));
  double *dV   = (double *) R_alloc(mm_ > 0 ? mm_ : 1, sizeof(double));
  double  S[RJ_MAX_K * RJ_MAX_K], St[RJ_MAX_K * RJ_MAX_K], sv0[RJ_MAX_K];

  rpca_tab_use(&stack, r);
  int lz_steps;
  int lz_conv = rpca_init_svd(r, n_threads, U, V, sv0, &lz_steps);
  {
    double row[RJ_MAX_K];
    for (int k = 0; k < n; k++) {
      for (int a = 0; a < r; a++) row[a] = U[(size_t) k * r + (r - 1 - a)];
      memcpy(U + (size_t) k * r, row, sizeof(double) * r);
    }
    for (int l = 0; l < m; l++) {
      for (int a = 0; a < r; a++) row[a] = V[(size_t) l * r + (r - 1 - a)];
      memcpy(V + (size_t) l * r, row, sizeof(double) * r);
    }
  }
  rpca_solve_s(U, V, S);

  int nprot = 0;
  SEXP sexp_u0 = R_NilValue, sexp_v0 = R_NilValue, sexp_s0 = R_NilValue;
  if (debug) {
    sexp_u0 = PROTECT(allocMatrix(REALSXP, n, r)); nprot++;
    sexp_v0 = PROTECT(allocMatrix(REALSXP, m, r)); nprot++;
    sexp_s0 = PROTECT(allocMatrix(REALSXP, r, r)); nprot++;
    for (int k = 0; k < n; k++) for (int a = 0; a < r; a++)
      REAL(sexp_u0)[(size_t) a * n + k] = U[(size_t) k * r + a];
    for (int l = 0; l < m; l++) for (int a = 0; a < r; a++)
      REAL(sexp_v0)[(size_t) a * m + l] = V[(size_t) l * r + a];
    for (int a = 0; a < r; a++) for (int b = 0; b < r; b++)
      REAL(sexp_s0)[b * r + a] = S[a * r + b];
  }


  //--------------------------------------------------
  // The iterations.
  //--------------------------------------------------
  SEXP sexp_cv    = PROTECT(allocVector(REALSXP, max_iter));     nprot++;
  SEXP sexp_cv_sd = PROTECT(allocVector(REALSXP, max_iter));     nprot++;
  SEXP sexp_cv_t  = PROTECT(allocMatrix(REALSXP, T, max_iter));  nprot++;

  int     rt    = r * T;
  double *G     = (double *) R_alloc((size_t) rt * rt, sizeof(double));
  double *Gw    = (double *) R_alloc((size_t) rt * rt, sizeof(double));
  double *Gv    = (double *) R_alloc(rt, sizeof(double));
  double *Gt    = (double *) R_alloc((size_t) 2 * rt, sizeof(double));
  double *colsm = (double *) R_alloc(max_m > 0 ? max_m : 1, sizeof(double));
  int    *colct = (int *)    R_alloc(max_m > 0 ? max_m : 1, sizeof(int));
  size_t  qmax  = 0;
  for (int t = 0; t < T; t++) if ((size_t) qpos[t][nt] > qmax) qmax = qpos[t][nt];
  double *qwork = (double *) R_alloc(qmax > 0 ? qmax : 1, sizeof(double));
  double  s_sh[RJ_MAX_K];

  for (int it = 0; it < max_iter; it++) {

    R_CheckUserInterrupt();

    double cv_sum = 0;
    for (int t = 0; t < T; t++) {

      double *Vt = V + (size_t) off[t] * r;
      double *Ui = Ut + nr_ * t;

      rpca_tab_use(&tabs[t], r);
      rpca_grad(U, Vt, S, US, VS, RVS);
      double line = rpca_line(U, Vt, S, US, RVS, rho, RUS, dU, dV, dUS);

      for (size_t i = 0; i < nr_; i++) Ui[i] = U[i] + line * dU[i];
      size_t mt_ = (size_t) in[t].m * r;
      for (size_t i = 0; i < mt_; i++) Vt[i] += line * dV[i];

      rpca_solve_s(U, Vt, St);

      // The test error, from a fresh copy of the test rows.
      int qn = qpos[t][nt];
      if (qn > 0) memcpy(qwork, qval[t], (size_t) qn * sizeof(double));
      double err = rj_test_error(nt, in[t].m, r, qpos[t], qidx[t], qwork, Vt, St, colsm, colct);
      REAL(sexp_cv_t)[(size_t) it * T + t] = err;
      cv_sum += err;
    }

    double mu = cv_sum / T, var = 0;
    for (int t = 0; t < T; t++) {
      double d = REAL(sexp_cv_t)[(size_t) it * T + t] - mu;
      var += d * d;
    }
    REAL(sexp_cv)[it]    = mu;
    REAL(sexp_cv_sd)[it] = sqrt(var / T);

    // W'W / T, W = [U_1 ... U_T]: entry ((t, a), (u, b)) at
    // (t r + a) + (u r + b) rt, column-major, lower triangle.
    for (int t = 0; t < T; t++)
      for (int a = 0; a < r; a++)
        for (int u = t; u < T; u++)
          for (int b = (u == t) ? a : 0; b < r; b++) {
            const double *x = Ut + nr_ * t, *y = Ut + nr_ * u;
            double s = 0;
            for (int k = 0; k < n; k++) s += x[(size_t) k * r + a] * y[(size_t) k * r + b];
            G[(size_t) (t * r + a) * rt + (u * r + b)] = s / T;
          }
    // A QL failure leaves usable, if less accurate, eigenvalues.
    (void) lz_sym_eigenvalues(G, rt, Gv, Gw, Gt);

    double nrm = 0;
    for (int a = 0; a < r; a++) {
      s_sh[a] = fabs(Gv[r - 1 - a]); // smallest of the top r first
      nrm += s_sh[a] * s_sh[a];
    }
    nrm = sqrt(nrm);
    for (int a = 0; a < r; a++) s_sh[a] /= nrm;

    for (size_t i = 0; i < nr_; i++) {
      double s = 0;
      for (int t = 0; t < T; t++) s += Ut[nr_ * t + i];
      U[i] = s / T;
    }
    for (int l = 0; l < m; l++)
      for (int a = 0; a < r; a++)
        V[(size_t) l * r + a] *= s_sh[a];
    for (int i = 0; i < r2; i++) S[i] = 0;
    for (int a = 0; a < r; a++) S[a * r + a] = s_sh[a];

    for (size_t i = 0; i < nr_; i++)
      if (!R_FINITE(U[i]))
        error("Joint-RPCA diverged (non-finite values in OptSpace).");
  }


  //--------------------------------------------------
  // Undo the rescaling; largest first.
  //--------------------------------------------------
  {
    double row[RJ_MAX_K];
    for (int i = 0; i < r2; i++) S[i] = 0;
    for (int a = 0; a < r; a++) S[a * r + a] = s_sh[r - 1 - a] / rescal;
    for (int k = 0; k < n; k++) {
      for (int a = 0; a < r; a++) row[a] = U[(size_t) k * r + (r - 1 - a)];
      memcpy(U + (size_t) k * r, row, sizeof(double) * r);
    }
    for (int l = 0; l < m; l++) {
      for (int a = 0; a < r; a++) row[a] = V[(size_t) l * r + (r - 1 - a)];
      memcpy(V + (size_t) l * r, row, sizeof(double) * r);
    }
  }


  //--------------------------------------------------
  // PCA of J U S V' J; then every sample's row, in
  // gemelli's units (u, and the test samples'
  // projection) and as scores (times s).
  //--------------------------------------------------
  double *sc  = (double *) R_alloc(nr_, sizeof(double));
  SEXP sexp_loadings = PROTECT(allocMatrix(REALSXP, m, r)); nprot++;
  SEXP sexp_eig      = PROTECT(allocVector(REALSXP, r));    nprot++;
  double *ld  = REAL(sexp_loadings), *eig = REAL(sexp_eig);
  rpca_pca(U, S, V, n, m, r, sc, ld, eig);

  double sv[RJ_MAX_K], snorm = 0;
  for (int a = 0; a < r; a++) { sv[a] = sqrt(eig[a]); snorm += eig[a]; }
  snorm = sqrt(snorm);

  SEXP sexp_scores = PROTECT(allocMatrix(REALSXP, n_all, r)); nprot++;
  double *scores = REAL(sexp_scores);
  double *gl     = (double *) R_alloc((size_t) n_all * r, sizeof(double)); // row-major

  for (int k = 0; k < n; k++)
    for (int a = 0; a < r; a++) {
      double x = sc[(size_t) a * n + k];
      scores[(size_t) a * n_all + tr[k]] = x;
      gl[(size_t) tr[k] * r + a] = (sv[a] > 0) ? x / sv[a] : 0;
    }

  if (nt > 0) {
    // The test rows over all tables, centred by rows, then columns.
    int    *ppos = (int *) R_alloc((size_t) nt + 1, sizeof(int));
    ppos[0] = 0;
    for (int k = 0; k < nt; k++) {
      int c = 0;
      for (int t = 0; t < T; t++) c += qpos[t][k + 1] - qpos[t][k];
      ppos[k + 1] = ppos[k] + c;
    }
    size_t  pz   = (size_t) ppos[nt];
    int    *pidx = (int *)    R_alloc(pz > 0 ? pz : 1, sizeof(int));
    double *pval = (double *) R_alloc(pz > 0 ? pz : 1, sizeof(double));
    for (int k = 0; k < nt; k++) {
      int at = ppos[k];
      for (int t = 0; t < T; t++)
        for (int e = qpos[t][k]; e < qpos[t][k + 1]; e++, at++) {
          pidx[at] = qidx[t][e] + off[t];
          pval[at] = qval[t][e];
        }
    }
    double *csum = (double *) R_alloc(m, sizeof(double));
    int    *ccnt = (int *)    R_alloc(m, sizeof(int));
    for (int k = 0; k < nt; k++) {
      int c = ppos[k + 1] - ppos[k];
      if (c == 0) continue;
      double s = 0;
      for (int e = ppos[k]; e < ppos[k + 1]; e++) s += pval[e];
      s /= c;
      for (int e = ppos[k]; e < ppos[k + 1]; e++) pval[e] -= s;
    }
    for (int l = 0; l < m; l++) { csum[l] = 0; ccnt[l] = 0; }
    for (size_t e = 0; e < pz; e++) { csum[pidx[e]] += pval[e]; ccnt[pidx[e]]++; }
    for (int l = 0; l < m; l++) if (ccnt[l]) csum[l] /= ccnt[l];
    for (size_t e = 0; e < pz; e++) pval[e] -= csum[pidx[e]];

    for (int k = 0; k < nt; k++)
      for (int a = 0; a < r; a++) {
        double s = 0;
        for (int e = ppos[k]; e < ppos[k + 1]; e++) s += pval[e] * ld[(size_t) a * m + pidx[e]];
        double g = s / snorm;
        gl[(size_t) te[k] * r + a] = g;
        scores[(size_t) a * n_all + te[k]] = g * sv[a];
      }
  }

  SEXP sexp_dist = R_NilValue;
  if (want_dm) { sexp_dist = PROTECT(rpca_dist(gl, n_all, r, n_threads)); nprot++; }


  //--------------------------------------------------
  // Results.
  //--------------------------------------------------
  SEXP sexp_dbg = R_NilValue;
  if (debug) {
    SEXP u = PROTECT(allocMatrix(REALSXP, n, r)); nprot++;
    SEXP v = PROTECT(allocMatrix(REALSXP, m, r)); nprot++;
    SEXP s = PROTECT(allocMatrix(REALSXP, r, r)); nprot++;
    SEXP g = PROTECT(allocMatrix(REALSXP, n_all, r)); nprot++;
    SEXP d = PROTECT(allocVector(REALSXP, r)); nprot++;
    for (int k = 0; k < n; k++) for (int a = 0; a < r; a++)
      REAL(u)[(size_t) a * n + k] = U[(size_t) k * r + a];
    for (int l = 0; l < m; l++) for (int a = 0; a < r; a++)
      REAL(v)[(size_t) a * m + l] = V[(size_t) l * r + a];
    for (int a = 0; a < r; a++) for (int b = 0; b < r; b++)
      REAL(s)[b * r + a] = S[a * r + b];
    for (int k = 0; k < n_all; k++) for (int a = 0; a < r; a++)
      REAL(g)[(size_t) a * n_all + k] = gl[(size_t) k * r + a];
    for (int a = 0; a < r; a++) REAL(d)[a] = sv0[r - 1 - a];
    const char *dn[] = { "u0", "v0", "s0", "sv0", "u", "s", "v", "gemelli", "cv_tables", "" };
    sexp_dbg = PROTECT(mkNamed(VECSXP, dn)); nprot++;
    SET_VECTOR_ELT(sexp_dbg, 0, sexp_u0);
    SET_VECTOR_ELT(sexp_dbg, 1, sexp_v0);
    SET_VECTOR_ELT(sexp_dbg, 2, sexp_s0);
    SET_VECTOR_ELT(sexp_dbg, 3, d);
    SET_VECTOR_ELT(sexp_dbg, 4, u);
    SET_VECTOR_ELT(sexp_dbg, 5, s);
    SET_VECTOR_ELT(sexp_dbg, 6, v);
    SET_VECTOR_ELT(sexp_dbg, 7, g);
    SET_VECTOR_ELT(sexp_dbg, 8, sexp_cv_t);
  }

  SEXP sexp_sv = PROTECT(allocVector(REALSXP, r)); nprot++;
  memcpy(REAL(sexp_sv), sv, sizeof(double) * r);

  const char *names[] = {
    "scores", "loadings", "eig", "k", "cv", "cv_sd", "n_iters", "dist", "ss",
    "lanczos_steps", "lanczos_converged", "threads", "sv", "debug", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names)); nprot++;
  SET_VECTOR_ELT(res,  0, sexp_scores);
  SET_VECTOR_ELT(res,  1, sexp_loadings);
  SET_VECTOR_ELT(res,  2, sexp_eig);
  SET_VECTOR_ELT(res,  3, ScalarInteger(r));
  SET_VECTOR_ELT(res,  4, sexp_cv);
  SET_VECTOR_ELT(res,  5, sexp_cv_sd);
  SET_VECTOR_ELT(res,  6, ScalarInteger(max_iter));
  SET_VECTOR_ELT(res,  7, sexp_dist);
  SET_VECTOR_ELT(res,  8, ScalarReal(ss));
  SET_VECTOR_ELT(res,  9, ScalarInteger(lz_steps));
  SET_VECTOR_ELT(res, 10, ScalarLogical(lz_conv));
  SET_VECTOR_ELT(res, 11, ScalarInteger(nt_max));
  SET_VECTOR_ELT(res, 12, sexp_sv);
  SET_VECTOR_ELT(res, 13, sexp_dbg);

  UNPROTECT(nprot);
  return res;
}

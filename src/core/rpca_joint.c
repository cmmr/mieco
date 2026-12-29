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

#include "rpca_joint.h"

#define RPCA_NORM_RCLR 5


// Frees the ecomatrix's memory, then raises an error.
#define STOP(...) do { free_all(); mi_error(__VA_ARGS__); } while (0)


//======================================================
// One table, for rpca_joint(): `em` (init_n_ptrs(10)
// before it was read; freed here, free_all()), restricted
// to the N samples `rows` (0-based, in that order) and the
// features `cols` (1 or 0 each; NULL: all), and
// filtered as rpca()'s, dropping samples with a
// single non-zero feature. With `want_rclr` 1,
// also the robust clr values of the kept samples and
// features (with 2, for ctf(), their counts instead),
// as CSR. Fills `tab`, whose arrays are mi_alloc()'d.
//======================================================
void rpca_joint_table(
    ecomatrix_t *em, const int *rows, int N, const int *cols, double msc,
    double mfc, double mff, int want_rclr, int n_threads, rj_table_t *tab ) {

  int           P0   = em->n_otus, e1 = em->nnz;
  const int    *tpos = em->pos_vec, *tidx = em->otu_vec;
  const double *tval = em->val_vec;

  for (int e = 0; e < e1; e++) {
    if (!mi_isfinite(tval[e])) STOP("`counts` must not contain NA, NaN, or infinite values.");
    if (tval[e] < 0)        STOP("`counts` must not contain negative values.");
  }

  // The samples and features to keep, as a table of their own.
  int *spos = (int *) mi_alloc((size_t) N + 1, sizeof(int));
  spos[0] = 0;
  for (int i = 0; i < N; i++) {
    int c = 0;
    for (int e = tpos[rows[i]]; e < tpos[rows[i] + 1]; e++)
      if (!cols || cols[tidx[e]]) c++;
    spos[i + 1] = spos[i] + c;
  }
  size_t  snz  = (size_t) spos[N];
  int    *sidx = (int *)    mi_alloc(snz > 0 ? snz : 1, sizeof(int));
  double *sval = (double *) mi_alloc(snz > 0 ? snz : 1, sizeof(double));
  for (int i = 0; i < N; i++) {
    int at = spos[i];
    for (int e = tpos[rows[i]]; e < tpos[rows[i] + 1]; e++)
      if (!cols || cols[tidx[e]]) {
        sidx[at] = tidx[e];
        sval[at] = tval[e];
        at++;
      }
  }

  int *f_new  = (int *) mi_alloc(P0 > 0 ? P0 : 1, sizeof(int));
  int *s_new  = (int *) mi_alloc(N > 0 ? N : 1, sizeof(int));
  int *single = (int *) mi_alloc(N > 0 ? N : 1, sizeof(int));
  int  n, m, n_single;

  rpca_filter(N, P0, spos, sidx, sval, msc, mfc, mff, 1,
              s_new, f_new, single, &n_single, &n, &m);

  int *s_idx = (int *) mi_alloc(n > 0 ? n : 1, sizeof(int));
  int *f_idx = (int *) mi_alloc(m > 0 ? m : 1, sizeof(int));
  for (int i = 0; i < N;  i++) if (s_new[i] >= 0) s_idx[s_new[i]] = i;
  for (int j = 0; j < P0; j++) if (f_new[j] >= 0) f_idx[f_new[j]] = j;

  tab->rpos = tab->ridx = NULL;
  tab->rval = NULL;

  if (want_rclr) {

    int nnz = 0;
    for (int k = 0; k < n; k++)
      for (int e = spos[s_idx[k]]; e < spos[s_idx[k] + 1]; e++)
        if (f_new[sidx[e]] >= 0) nnz++;
    size_t nnz_z = (size_t) nnz;

    int    *rpos = (int *)    mi_alloc((size_t) n + 1, sizeof(int));
    int    *ridx = (int *)    mi_alloc(nnz_z > 0 ? nnz_z : 1, sizeof(int));
    double *rval = (double *) mi_alloc(nnz_z > 0 ? nnz_z : 1, sizeof(double));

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
    if (want_rclr == 1 && n > 0 && nnz > 0) {
      ecomatrix_t fem = {
        .n_samples = n, .n_otus = m, .nnz = nnz,
        .pos_vec = rpos, .otu_vec = ridx, .val_vec = rval };
      int nt = threads_for(n_threads, (double) nnz * 4, 65536);
      normalize(&fem, RPCA_NORM_RCLR, nt, 0, NULL);
      memcpy(rval, fem.val_vec, nnz_z * sizeof(double));
    }
    tab->rpos = rpos;
    tab->ridx = ridx;
    tab->rval = rval;
  }
  free_all();

  tab->n = n;
  tab->m = m;
  tab->samples  = s_idx;
  tab->features = f_idx;
  tab->n_single = n_single;
  tab->single   = single;
}


// The rows `which` (n_which of them) of `t`, as a new
// CSR (mi_alloc()'d). Columns are offset by `off`.
void rj_rows(const rj_in_t *t, const int *which, int n_which, int off,
             int **rpos, int **ridx, double **rval) {
  int *pos = (int *) mi_alloc((size_t) n_which + 1, sizeof(int));
  pos[0] = 0;
  for (int k = 0; k < n_which; k++)
    pos[k + 1] = pos[k] + t->rpos[which[k] + 1] - t->rpos[which[k]];
  size_t  nz  = (size_t) pos[n_which];
  int    *idx = (int *)    mi_alloc(nz > 0 ? nz : 1, sizeof(int));
  double *val = (double *) mi_alloc(nz > 0 ? nz : 1, sizeof(double));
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
// The test error of one table: its test rows T (CSR,
// nt rows, raw values; centred here, in place, by rows
// then columns over observed entries), V (m x r) and S
// (r x r, row-major). NaN when nothing is observed.
//======================================================
static double rj_test_error(int nt, int m, int r, const int *tpos, const int *tidx,
                            double *tval, const double *V, const double *S,
                            double *colsum, int *colcnt) {

  int nz = tpos[nt];
  if (nz == 0) return NAN;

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
// Joint-RPCA of the T tables `in`, over the same n_all
// samples (rows), with robust clr (or given) values at the
// observed entries. is_test: n_all, 1 for the test
// samples. r: rank (at most RJ_MAX_K). step: OptSpace's
// step_size. With `debug`, also res's u0, v0 and s0.
//
// Fills the caller's buffers in `res` (rpca_joint.h) and
// the rest of it (arrays mi_alloc()'d).
//======================================================
void rpca_joint_fit(
    const rj_in_t *in, int T, const int *is_test, int n_all, int r,
    int max_iter, double step, int debug, int n_threads, rj_fit_t *res ) {

  if (T < 1 || r < 1 || r > RJ_MAX_K || max_iter < 1 || n_threads < 1 || !(step > 0))
    mi_error("Invalid arguments to C_rpca_joint()."); // # nocov

  int     *off = (int *)     mi_alloc((size_t) T + 1, sizeof(int));
  off[0] = 0;
  int max_m = 0;
  for (int t = 0; t < T; t++) {
    if (in[t].n != n_all) mi_error("Invalid tables in C_rpca_joint()."); // # nocov
    off[t + 1] = off[t] + in[t].m;
    if (in[t].m > max_m) max_m = in[t].m;
  }
  int m = off[T];

  // Training and test samples.
  int *tr = (int *) mi_alloc(n_all > 0 ? n_all : 1, sizeof(int));
  int *te = (int *) mi_alloc(n_all > 0 ? n_all : 1, sizeof(int));
  int  n = 0, nt = 0;
  for (int k = 0; k < n_all; k++) { if (is_test[k]) te[nt++] = k; else tr[n++] = k; }

  if (r > n - 1 || r > m - 1) mi_error("Invalid arguments to C_rpca_joint()."); // # nocov


  //--------------------------------------------------
  // Each table's training and test rows; the training
  // rows' stack, rescaled.
  //--------------------------------------------------
  int    **tpos = (int **)    mi_alloc(T, sizeof(int *));
  int    **tidx = (int **)    mi_alloc(T, sizeof(int *));
  double **tval = (double **) mi_alloc(T, sizeof(double *));
  int    **qpos = (int **)    mi_alloc(T, sizeof(int *));
  int    **qidx = (int **)    mi_alloc(T, sizeof(int *));
  double **qval = (double **) mi_alloc(T, sizeof(double *));

  for (int t = 0; t < T; t++) {
    rj_rows(&in[t], tr, n,  0, &tpos[t], &tidx[t], &tval[t]);
    rj_rows(&in[t], te, nt, 0, &qpos[t], &qidx[t], &qval[t]);
  }

  int *spos = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  spos[0] = 0;
  for (int k = 0; k < n; k++) {
    int c = 0;
    for (int t = 0; t < T; t++) c += tpos[t][k + 1] - tpos[t][k];
    spos[k + 1] = spos[k] + c;
  }
  int     nnz  = spos[n];
  size_t  nnzz = (size_t) nnz;
  int    *sidx = (int *)    mi_alloc(nnzz > 0 ? nnzz : 1, sizeof(int));
  double *sval = (double *) mi_alloc(nnzz > 0 ? nnzz : 1, sizeof(double));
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
  if (!(ss > 1e-29 * nnz))   // (Robust clr of equal counts: 0, or 1e-16.)
    mi_error("There is no variation to ordinate: the training samples' observed values are all 0.");

  double rescal = sqrt((double) nnz * r / ss);
  double eps    = nnz / sqrt((double) m * n);
  double rho    = eps * n;
  for (int e = 0; e < nnz; e++) sval[e] *= rescal;

  rpca_tab_t  stack;
  rpca_tab_t *tabs = (rpca_tab_t *) mi_alloc(T, sizeof(rpca_tab_t));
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

  double *U    = (double *) mi_alloc(nr_, sizeof(double)); // row-major
  double *V    = (double *) mi_alloc(mr_, sizeof(double));
  double *Ut   = (double *) mi_alloc(nr_ * T, sizeof(double));
  double *US   = (double *) mi_alloc(nr_, sizeof(double));
  double *RVS  = (double *) mi_alloc(nr_, sizeof(double));
  double *dU   = (double *) mi_alloc(nr_, sizeof(double));
  double *dUS  = (double *) mi_alloc(nr_, sizeof(double));
  size_t  mm_  = (size_t) max_m * r;
  double *VS   = (double *) mi_alloc(mm_ > 0 ? mm_ : 1, sizeof(double));
  double *RUS  = (double *) mi_alloc(mm_ > 0 ? mm_ : 1, sizeof(double));
  double *dV   = (double *) mi_alloc(mm_ > 0 ? mm_ : 1, sizeof(double));
  double *S    = res->s, St[RJ_MAX_K * RJ_MAX_K], *sv0 = res->sv0;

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

  res->u0 = res->v0 = NULL;
  if (debug) {
    res->u0 = (double *) mi_alloc(nr_, sizeof(double));
    res->v0 = (double *) mi_alloc(mr_, sizeof(double));
    memcpy(res->u0, U, nr_ * sizeof(double));
    memcpy(res->v0, V, mr_ * sizeof(double));
    memcpy(res->s0, S, (size_t) r2 * sizeof(double));
  }


  //--------------------------------------------------
  // The iterations.
  //--------------------------------------------------
  int     rt    = r * T;
  double *G     = (double *) mi_alloc((size_t) rt * rt, sizeof(double));
  double *Gw    = (double *) mi_alloc((size_t) rt * rt, sizeof(double));
  double *Gv    = (double *) mi_alloc(rt, sizeof(double));
  double *Gt    = (double *) mi_alloc((size_t) 2 * rt, sizeof(double));
  double *colsm = (double *) mi_alloc(max_m > 0 ? max_m : 1, sizeof(double));
  int    *colct = (int *)    mi_alloc(max_m > 0 ? max_m : 1, sizeof(int));
  size_t  qmax  = 0;
  for (int t = 0; t < T; t++) if ((size_t) qpos[t][nt] > qmax) qmax = qpos[t][nt];
  double *qwork = (double *) mi_alloc(qmax > 0 ? qmax : 1, sizeof(double));
  double  s_sh[RJ_MAX_K];

  for (int it = 0; it < max_iter; it++) {

    mi_check_interrupt();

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
      res->cv_tables[(size_t) it * T + t] = err;
      cv_sum += err;
    }

    double mu = cv_sum / T, var = 0;
    for (int t = 0; t < T; t++) {
      double d = res->cv_tables[(size_t) it * T + t] - mu;
      var += d * d;
    }
    res->cv[it]    = mu;
    res->cv_sd[it] = sqrt(var / T);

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
      if (!mi_isfinite(U[i]))
        mi_error("Joint-RPCA diverged (non-finite values in OptSpace).");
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
  double *sc  = (double *) mi_alloc(nr_, sizeof(double));
  double *ld  = res->loadings, *eig = res->eig;
  rpca_pca(U, S, V, n, m, r, sc, ld, eig);

  double *sv = res->sv, snorm = 0;
  for (int a = 0; a < r; a++) { sv[a] = sqrt(eig[a]); snorm += eig[a]; }
  snorm = sqrt(snorm);

  double *scores = res->scores;
  double *gl     = (double *) mi_alloc((size_t) n_all * r, sizeof(double)); // row-major

  for (int k = 0; k < n; k++)
    for (int a = 0; a < r; a++) {
      double x = sc[(size_t) a * n + k];
      scores[(size_t) a * n_all + tr[k]] = x;
      gl[(size_t) tr[k] * r + a] = (sv[a] > 0) ? x / sv[a] : 0;
    }

  if (nt > 0) {
    // The test rows over all tables, centred by rows, then columns.
    int    *ppos = (int *) mi_alloc((size_t) nt + 1, sizeof(int));
    ppos[0] = 0;
    for (int k = 0; k < nt; k++) {
      int c = 0;
      for (int t = 0; t < T; t++) c += qpos[t][k + 1] - qpos[t][k];
      ppos[k + 1] = ppos[k] + c;
    }
    size_t  pz   = (size_t) ppos[nt];
    int    *pidx = (int *)    mi_alloc(pz > 0 ? pz : 1, sizeof(int));
    double *pval = (double *) mi_alloc(pz > 0 ? pz : 1, sizeof(double));
    for (int k = 0; k < nt; k++) {
      int at = ppos[k];
      for (int t = 0; t < T; t++)
        for (int e = qpos[t][k]; e < qpos[t][k + 1]; e++, at++) {
          pidx[at] = qidx[t][e] + off[t];
          pval[at] = qval[t][e];
        }
    }
    double *csum = (double *) mi_alloc(m, sizeof(double));
    int    *ccnt = (int *)    mi_alloc(m, sizeof(int));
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

  res->n         = n;
  res->u         = U;
  res->v         = V;
  res->gemelli   = gl;
  res->ss        = ss;
  res->lz_steps  = lz_steps;
  res->lz_conv   = lz_conv;
  res->n_threads = nt_max;
}

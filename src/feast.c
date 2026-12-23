// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * feast(): microbial source tracking by expectation-maximization (FEAST;
 * Shenhav et al. 2019). Written from the paper's Methods and its
 * Supplementary Note ("Expectation-Maximization - derivation") only; FEAST's
 * own code (CC BY-NC-SA) was not read. See plans/source_tracking.md.
 *
 * A sink x (its counts x_j, total C) is a mixture of K known sources and one
 * unknown source, with mixing proportions alpha (K + 1, summing to 1) and
 * source distributions gamma_i (each summing to 1). Known source i was
 * observed as y_i ~ Multinomial(C_i, gamma_i); the sink as x ~
 * Multinomial(C, beta), beta_j = sum_i alpha_i gamma_ij. EM:
 *
 *   E:  p(i | j)     = alpha_i gamma_ij / beta_j
 *   M:  alpha_i     <- sum_j x_j p(i | j) / C
 *       gamma_ij    <- (x_j p(i | j) + y_ij) / sum_j (x_j p(i | j) + y_ij)
 *                      (no y term for the unknown source)
 *
 * Only the sink's own features (x_j > 0) enter the E-step. For a known
 * source, sum_j x_j p(i | j) = C alpha_i, so its denominator is
 * D_i = C alpha_i + C_i, and a feature the sink lacks has gamma_ij =
 * y_ij / D_i in closed form: the work per iteration is (K + 1) times the
 * number of the sink's features, whatever the number of features in the
 * table. The unknown source starts on, and stays within, the sink's
 * features.
 *
 * The start (the paper doesn't give one; mieco's choice, see the plan's
 * decisions):
 *   1. alpha^0 of the known sources alone: the mixture of their observed
 *      distributions y_i / C_i that best fits the sink's reads in features
 *      some source has (EM with the distributions fixed, a concave problem).
 *   2. The unknown source's distribution: the sink's reads in excess of
 *      that mixture by more than FE_Z standard deviations,
 *        r_j = max(0, x_j - X m_j - FE_Z sqrt(X m_j + X^2 sum_i a_i^2 g_ij / C_i))
 *      with X the sink's reads in those features, m_j = sum_i a_i g_ij and
 *      g_ij = y_ij / C_i (the variance of the sink's count and of the
 *      sources' estimate), normalised. Every read of a feature no source
 *      has is in excess.
 *   3. The EM itself starts from uniform alpha (1 / (K + 1)), gamma_i =
 *      y_i / C_i, and that unknown distribution. When no read is in excess,
 *      the unknown source starts (and so stays) at 0, the known sources at
 *      1 / K each.
 *
 * Stopping: when the log-likelihood rises by less than `tol` per iteration
 * (checked every FE_CHECK iterations), or after `max_iters` iterations.
 * The log-likelihood includes the multinomial coefficients, so it is the
 * model's own.
 *
 * Each sink is an independent unit, written to its own outputs: the result
 * is the same for any number of threads.
 */

#include "mieco.h"

#define FE_Z 3.0
#define FE_CHECK 10


// The known sources, by feature (CSC): source fe_csrc[p], count fe_cval[p],
// for p in fe_cpos[f] .. fe_cpos[f + 1] - 1.
static int           fe_K, fe_max_iters, fe_details;
static double        fe_tol;
static const int    *fe_cpos, *fe_csrc;
static const double *fe_cval;
static const double *fe_ctot;     // C_i
static const double *fe_cconst;   // lgamma(C_i + 1) - sum_j lgamma(y_ij + 1)
static const double *fe_cylogy;   // sum_j y_ij log y_ij

// The sinks (CSR): feature fe_sfeat[p], count fe_scnt[p].
static const int    *fe_spos, *fe_sfeat;
static const double *fe_scnt;

// Per-thread scratch, and outputs.
static double  *fe_buf;
static int     *fe_ibuf;
static size_t   fe_buf_size, fe_ibuf_size;
static int      fe_max_n;
static size_t   fe_max_nnz;    // the most source entries in one sink's features
static int      fe_unit0, fe_unit1, fe_n_sinks;
static double  *fe_alpha;         // n_sinks x (K + 1)
static int     *fe_iters, *fe_conv;
static double  *fe_loglik;
static double  *fe_trace;         // n_sinks x (max_iters + 1), or NULL


//======================================================
// sum_j w_j log p_j over w_j > 0, for whole-number
// weights w and 0 < p_j <= 1. Logarithms dominate the
// EM's cost, so small powers are multiplied together,
// with the binary exponent kept apart (frexp) so that the
// product never underflows, and one logarithm is taken
// at the end; large weights or tiny p take a log each.
//======================================================
static double fe_sum_wlog (const double *w, const double *p, int n) {
  double s = 0, m = 1;
  int    e = 0;
  for (int j = 0; j < n; j++) {
    double wj = w[j];
    if (!(wj > 0)) continue;
    double pj = p[j];
    if (wj <= 16 && pj >= 0x1p-30) {
      // pj^wj >= 2^-480; m stays >= 2^-500 before it.
      unsigned k = (unsigned) wj;
      double r = 1, b = pj;
      while (k) { if (k & 1u) r *= b; b *= b; k >>= 1; }
      m *= r;
      if (m < 0x1p-500) { int ex; m = frexp(m, &ex); e += ex; }
    }
    else s += wj * log(pj);
  }
  return s + log(m) + e * M_LN2;
}


//======================================================
// One sink: EM, as described above. A known source's
// distribution stays 0 wherever it starts at 0 (where the
// source has no reads), so each known source is kept as
// its non-zero entries among the sink's features: entry
// q of source i (q in pos[i] .. pos[i + 1] - 1) is the
// sink's feature col[q], with count yv[q] and current
// gamma (or responsibility) gv[q]. The unknown source is
// kept dense over the sink's features.
//======================================================
static void fe_sink (int s, int thread) {

  int K = fe_K, V = K + 1;
  int n = fe_spos[s + 1] - fe_spos[s];
  const int    *feat = fe_sfeat + fe_spos[s];
  const double *x    = fe_scnt  + fe_spos[s];

  double *buf   = fe_buf + (size_t) thread * fe_buf_size;
  double *yv    = buf;                                     // nnz
  double *gv    = yv + fe_max_nnz;                          // nnz
  double *Gu    = gv + fe_max_nnz;                          // n
  double *b     = Gu + fe_max_n;                           // n
  double *bn    = b  + fe_max_n;                           // n
  double *a     = bn + fe_max_n;                           // V
  double *D     = a + V;                                   // K
  double *yin   = D + K;                                   // K: sum_{j in S} y_ij
  double *ylin  = yin + K;                                 // K: sum_{j in S} y log y
  int    *col   = fe_ibuf + (size_t) thread * fe_ibuf_size; // nnz
  int    *pos   = col + fe_max_nnz;                         // K + 1
  double *trace = fe_trace ? fe_trace + (size_t) s * (fe_max_iters + 1) : NULL;

  // The sink's reads and its multinomial coefficient.
  double C = 0, xconst = 0;
  for (int j = 0; j < n; j++) { C += x[j]; xconst -= lgamma(x[j] + 1); }
  xconst += lgamma(C + 1);

  // The sources' counts in the sink's features, by source (a counting
  // sort of the features' entries).
  memset(pos, 0, ((size_t) K + 1) * sizeof(int));
  for (int j = 0; j < n; j++) {
    int f = feat[j];
    for (int p = fe_cpos[f]; p < fe_cpos[f + 1]; p++) pos[fe_csrc[p] + 1]++;
  }
  for (int i = 0; i < K; i++) pos[i + 1] += pos[i];
  for (int i = 0; i < K; i++) D[i] = pos[i];               // D as the fill pointer
  for (int j = 0; j < n; j++) {
    int f = feat[j];
    for (int p = fe_cpos[f]; p < fe_cpos[f + 1]; p++) {
      int q = (int) D[fe_csrc[p]]++;
      col[q] = j;
      yv[q]  = fe_cval[p];
    }
  }
  int nnz = pos[K];
  for (int i = 0; i < K; i++) {
    double s1 = 0, s2 = 0;
    for (int q = pos[i]; q < pos[i + 1]; q++) { s1 += yv[q]; s2 += yv[q] * log(yv[q]); }
    yin[i]  = s1;
    ylin[i] = s2;
  }
  // Whether some source has each of the sink's features (in b).
  for (int j = 0; j < n; j++) b[j] = 0;
  for (int q = 0; q < nnz; q++) b[col[q]] = 1;
  // The observed distributions, y_ij / C_i.
  for (int i = 0; i < K; i++)
    for (int q = pos[i]; q < pos[i + 1]; q++) gv[q] = yv[q] / fe_ctot[i];


  //--------------------------------------------------------
  // Step 1: the known sources' mixture, distributions
  // fixed, over the sink's reads in features they have.
  //--------------------------------------------------------
  double X = 0;
  for (int j = 0; j < n; j++) if (b[j] > 0) X += x[j];
  for (int i = 0; i < K; i++) a[i] = 1.0 / K;

  if (X > 0) {
    // The sink's counts where some source has the feature (in Gu, as
    // scratch), and the mixture (in bn; 1 elsewhere).
    for (int j = 0; j < n; j++) Gu[j] = b[j] > 0 ? x[j] : 0;
    double L_prev = -INFINITY;
    for (int it = 0; it < fe_max_iters; it++) {
      for (int j = 0; j < n; j++) bn[j] = b[j] > 0 ? 0 : 1;
      for (int i = 0; i < K; i++)
        for (int q = pos[i]; q < pos[i + 1]; q++) bn[col[q]] += a[i] * gv[q];
      double L = fe_sum_wlog(Gu, bn, n);
      if (L - L_prev < fe_tol) break;
      L_prev = L;
      for (int i = 0; i < K; i++) {
        double e = 0;
        for (int q = pos[i]; q < pos[i + 1]; q++) e += x[col[q]] * gv[q] / bn[col[q]];
        a[i] *= e / X;
      }
    }
  }


  //--------------------------------------------------------
  // Step 2: the unknown source's start, the sink's reads
  // in excess of that mixture.
  //--------------------------------------------------------
  for (int j = 0; j < n; j++) { bn[j] = 0; Gu[j] = 0; }   // m and v
  for (int i = 0; i < K; i++)
    for (int q = pos[i]; q < pos[i + 1]; q++) {
      bn[col[q]] += a[i] * gv[q];
      Gu[col[q]] += a[i] * a[i] * gv[q] / fe_ctot[i];
    }
  double rsum = 0;
  for (int j = 0; j < n; j++) {
    double m = bn[j], v = Gu[j];
    double r = x[j] - X * m - FE_Z * sqrt(X * m + X * X * v);
    Gu[j] = r > 0 ? r : 0;
    rsum += Gu[j];
  }
  for (int j = 0; j < n; j++) Gu[j] = rsum > 0 ? Gu[j] / rsum : 0;


  //--------------------------------------------------------
  // Step 3: EM from uniform alpha.
  //--------------------------------------------------------
  for (int i = 0; i < K; i++) D[i] = fe_ctot[i];
  // Without a start for the unknown source, it starts (and stays) at 0.
  for (int i = 0; i < K; i++) a[i] = rsum > 0 ? 1.0 / V : 1.0 / K;
  a[K] = rsum > 0 ? 1.0 / V : 0;

  // The log-likelihood at (a, gamma, D), given the mixture m.
  #define FE_LOGLIK(m, L) {                                           \
    L = xconst + fe_sum_wlog(x, m, n);                                \
    for (int i = 0; i < K; i++)                                       \
      L += fe_cconst[i] + (fe_cylogy[i] - ylin[i]) -                  \
           (fe_ctot[i] - yin[i]) * log(D[i]) +                        \
           fe_sum_wlog(yv + pos[i], gv + pos[i], pos[i + 1] - pos[i]);\
  }

  // b: x_j over the mixture, for the E-step.
  for (int j = 0; j < n; j++) bn[j] = a[K] * Gu[j];
  for (int i = 0; i < K; i++)
    for (int q = pos[i]; q < pos[i + 1]; q++) bn[col[q]] += a[i] * gv[q];
  double L;
  FE_LOGLIK(bn, L);
  if (trace) trace[0] = L;
  for (int j = 0; j < n; j++) b[j] = x[j] / bn[j];

  // The log-likelihood (whose logarithms cost far more than the EM's
  // steps) is checked every FE_CHECK iterations, and at max_iters: the EM
  // stops when it rose by less than tol per iteration since the last check.
  int it = 0, conv = 0, last = 0;
  while (it < fe_max_iters) {

    // The unknown source first, then source by source: the E-step
    // (x_j p(i | j), and alpha_i), the M-step (the distribution),
    // and the new mixture, summed in bn.
    {
      double e = 0;
      for (int j = 0; j < n; j++) { Gu[j] *= a[K] * b[j]; e += Gu[j]; }
      a[K] = e / C;
      double inv = e > 0 ? 1 / e : 0;
      for (int j = 0; j < n; j++) { Gu[j] *= inv; bn[j] = a[K] * Gu[j]; }
    }
    for (int i = 0; i < K; i++) {
      double e = 0;
      for (int q = pos[i]; q < pos[i + 1]; q++) { gv[q] *= a[i] * b[col[q]]; e += gv[q]; }
      a[i] = e / C;
      D[i] = e + fe_ctot[i];
      double inv = 1 / D[i];
      for (int q = pos[i]; q < pos[i + 1]; q++) {
        gv[q] = (gv[q] + yv[q]) * inv;
        bn[col[q]] += a[i] * gv[q];
      }
    }
    it++;

    int check = it % FE_CHECK == 0 || it == fe_max_iters;
    double L_new = L;
    if (check) FE_LOGLIK(bn, L_new);
    for (int j = 0; j < n; j++) b[j] = x[j] / bn[j];
    if (!check) continue;
    if (trace) trace[it] = L_new;
    double gain = (L_new - L) / (it - last);
    L    = L_new;
    last = it;
    if (gain < fe_tol) { conv = 1; break; }
  }
  #undef FE_LOGLIK

  for (int i = 0; i < V; i++) fe_alpha[s + (size_t) fe_n_sinks * i] = a[i];
  fe_iters[s]  = it;
  fe_conv[s]   = conv;
  fe_loglik[s] = L;
}


static void *fe_worker (void *arg) {
  int i = ((worker_t *) arg)->i;
  int n = ((worker_t *) arg)->n;
  for (int s = fe_unit0 + i; s < fe_unit1; s += n)
    fe_sink(s, i);
  return NULL;
}



//======================================================
// R interface.
//
// sexp_counts, sexp_margin: the (rarefied) table.
// sexp_src:       Each sample's source, 0 .. K - 1, or -1
//                 (not a source). Samples with the same
//                 source are pooled (summed).
// sexp_n_src:     K.
// sexp_sink_rows: The sinks' samples (0-based).
// sexp_details:   Also return each sink's log-likelihood
//                 at every iteration (`trace`).
//
// Returns list(alpha (n_sinks x (K + 1)), n_iters,
// converged, log_lik, trace).
//======================================================
SEXP C_feast (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_src, SEXP sexp_n_src,
    SEXP sexp_sink_rows, SEXP sexp_max_iters, SEXP sexp_tol,
    SEXP sexp_details, SEXP sexp_cpus ) {

  int K       = asInteger(sexp_n_src);
  int n_sinks = length(sexp_sink_rows);
  int n_thr   = asInteger(sexp_cpus);
  if (n_thr < 1) n_thr = 1;
  const int *src  = INTEGER(sexp_src);
  const int *rows = INTEGER(sexp_sink_rows);

  fe_K         = K;
  fe_max_iters = asInteger(sexp_max_iters);
  fe_tol       = asReal(sexp_tol);
  fe_details   = asLogical(sexp_details);
  fe_n_sinks   = n_sinks;

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int n = em->n_samples, F = em->n_otus;


  //--------------------------------------------------------
  // The known sources, pooled, by feature (CSC): count the
  // entries per feature, place them, then merge a source's
  // repeated entries (pooled samples, or a triplet table's
  // duplicates).
  //--------------------------------------------------------
  int *cpos = (int *) R_alloc((size_t) F + 1, sizeof(int));
  memset(cpos, 0, ((size_t) F + 1) * sizeof(int));
  size_t nnz = 0;
  for (int s = 0; s < n; s++) {
    if (src[s] < 0) continue;
    for (int p = em->pos_vec[s]; p < em->pos_vec[s + 1]; p++)
      if (em->val_vec[p] > 0) { cpos[em->otu_vec[p] + 1]++; nnz++; }
  }
  for (int f = 0; f < F; f++) cpos[f + 1] += cpos[f];

  int    *csrc = (int *)    R_alloc(nnz + 1, sizeof(int));
  double *cval = (double *) R_alloc(nnz + 1, sizeof(double));
  int    *fill = (int *)    R_alloc((size_t) F + 1, sizeof(int));
  memcpy(fill, cpos, (size_t) F * sizeof(int));
  for (int s = 0; s < n; s++) {
    if (src[s] < 0) continue;
    for (int p = em->pos_vec[s]; p < em->pos_vec[s + 1]; p++)
      if (em->val_vec[p] > 0) {
        int q = fill[em->otu_vec[p]]++;
        csrc[q] = src[s];
        cval[q] = em->val_vec[p];
      }
  }

  int *seen = (int *) R_alloc((size_t) K + 1, sizeof(int));
  for (int i = 0; i < K; i++) seen[i] = -1;
  int q = 0;
  for (int f = 0; f < F; f++) {
    int start = q;
    for (int p = cpos[f]; p < cpos[f + 1]; p++) {
      int i = csrc[p];
      if (seen[i] >= start) cval[seen[i]] += cval[p];
      else { seen[i] = q; csrc[q] = i; cval[q] = cval[p]; q++; }
    }
    cpos[f] = start;
  }
  cpos[F] = q;

  double *ctot   = (double *) R_alloc((size_t) K + 1, sizeof(double));
  double *cconst = (double *) R_alloc((size_t) K + 1, sizeof(double));
  double *cylogy = (double *) R_alloc((size_t) K + 1, sizeof(double));
  memset(ctot,   0, ((size_t) K + 1) * sizeof(double));
  memset(cconst, 0, ((size_t) K + 1) * sizeof(double));
  memset(cylogy, 0, ((size_t) K + 1) * sizeof(double));
  for (int p = 0; p < q; p++) {
    double y = cval[p];
    ctot[csrc[p]]   += y;
    cconst[csrc[p]] -= lgamma(y + 1);
    cylogy[csrc[p]] += y * log(y);
  }
  for (int i = 0; i < K; i++) cconst[i] += lgamma(ctot[i] + 1);


  //--------------------------------------------------------
  // The sinks (CSR), repeated entries summed.
  //--------------------------------------------------------
  int *spos = (int *) R_alloc((size_t) n_sinks + 1, sizeof(int));
  size_t snz = 0;
  for (int k = 0; k < n_sinks; k++)
    snz += (size_t) (em->pos_vec[rows[k] + 1] - em->pos_vec[rows[k]]);
  int    *sfeat = (int *)    R_alloc(snz + 1, sizeof(int));
  double *scnt  = (double *) R_alloc(snz + 1, sizeof(double));
  int p = 0, max_n = 1;
  for (int k = 0; k < n_sinks; k++) {
    int s = rows[k];
    spos[k] = p;
    for (int a = em->pos_vec[s]; a < em->pos_vec[s + 1]; a++) {
      double v = em->val_vec[a];
      if (!(v > 0)) continue;
      if (p > spos[k] && sfeat[p - 1] == em->otu_vec[a]) scnt[p - 1] += v;
      else { sfeat[p] = em->otu_vec[a]; scnt[p++] = v; }
    }
    if (p - spos[k] > max_n) max_n = p - spos[k];
  }
  spos[n_sinks] = p;
  free_all();


  //--------------------------------------------------------
  // Outputs.
  //--------------------------------------------------------
  int V = K + 1;
  SEXP sexp_alpha = PROTECT(allocMatrix(REALSXP, n_sinks, V));
  SEXP sexp_iters = PROTECT(allocVector(INTSXP,  n_sinks));
  SEXP sexp_conv  = PROTECT(allocVector(LGLSXP,  n_sinks));
  SEXP sexp_ll    = PROTECT(allocVector(REALSXP, n_sinks));
  SEXP sexp_trace = R_NilValue;
  if (fe_details) sexp_trace = allocMatrix(REALSXP, fe_max_iters + 1, n_sinks);
  PROTECT(sexp_trace);

  fe_alpha  = REAL(sexp_alpha);
  fe_iters  = INTEGER(sexp_iters);
  fe_conv   = LOGICAL(sexp_conv);
  fe_loglik = REAL(sexp_ll);
  fe_trace  = fe_details ? REAL(sexp_trace) : NULL;
  if (fe_trace)
    for (size_t i = 0; i < (size_t) (fe_max_iters + 1) * n_sinks; i++) fe_trace[i] = NA_REAL;

  fe_cpos   = cpos;
  fe_csrc   = csrc;
  fe_cval   = cval;
  fe_ctot   = ctot;
  fe_cconst = cconst;
  fe_cylogy = cylogy;
  fe_spos   = spos;
  fe_sfeat  = sfeat;
  fe_scnt   = scnt;


  //--------------------------------------------------------
  // Run, a block of sinks at a time so that the user can
  // interrupt. Threads only for enough work: guess about
  // 200 iterations of a few ns per source and feature.
  //--------------------------------------------------------
  double work = 0;
  size_t max_nnz = 1;
  for (int k = 0; k < n_sinks; k++) {
    size_t e = 0;
    for (int t = spos[k]; t < spos[k + 1]; t++) e += (size_t) (cpos[sfeat[t] + 1] - cpos[sfeat[t]]);
    if (e > max_nnz) max_nnz = e;
    work += ((double) e + (spos[k + 1] - spos[k])) * 200 * 3;
  }
  if (max_nnz > INT_MAX / 2) error("Too many sources and features for one sink."); // # nocov
  int nt = threads_for(n_thr, work, 1e6);
  if (nt > n_sinks) nt = n_sinks < 1 ? 1 : n_sinks;

  fe_max_n     = max_n;
  fe_max_nnz   = max_nnz;
  fe_buf_size  = 2 * max_nnz + 3 * (size_t) max_n + V + 3 * (size_t) K;
  fe_ibuf_size = max_nnz + K + 1;
  fe_buf       = (double *) R_alloc((size_t) nt * fe_buf_size, sizeof(double));
  fe_ibuf      = (int *)    R_alloc((size_t) nt * fe_ibuf_size, sizeof(int));

  double unit_work = n_sinks ? work / n_sinks : 0;
  int    block     = unit_work > 0 ? (int) (1e9 / unit_work) : n_sinks;
  if (block < nt) block = nt;
  if (block < 1)  block = 1;

  for (int s0 = 0; s0 < n_sinks; s0 += block) {
    fe_unit0 = s0;
    fe_unit1 = s0 + block < n_sinks ? s0 + block : n_sinks;
    run_parallel(fe_worker, nt, nt > 1 ? 100 : 1);
    if (fe_unit1 < n_sinks && user_interrupted()) error("Interrupted."); // # nocov
  }

  SEXP sexp_res = PROTECT(allocVector(VECSXP, 5));
  SET_VECTOR_ELT(sexp_res, 0, sexp_alpha);
  SET_VECTOR_ELT(sexp_res, 1, sexp_iters);
  SET_VECTOR_ELT(sexp_res, 2, sexp_conv);
  SET_VECTOR_ELT(sexp_res, 3, sexp_ll);
  SET_VECTOR_ELT(sexp_res, 4, sexp_trace);
  SEXP nms = PROTECT(allocVector(STRSXP, 5));
  SET_STRING_ELT(nms, 0, mkChar("alpha"));
  SET_STRING_ELT(nms, 1, mkChar("n_iters"));
  SET_STRING_ELT(nms, 2, mkChar("converged"));
  SET_STRING_ELT(nms, 3, mkChar("log_lik"));
  SET_STRING_ELT(nms, 4, mkChar("trace"));
  setAttrib(sexp_res, R_NamesSymbol, nms);

  UNPROTECT(7);
  return sexp_res;
}

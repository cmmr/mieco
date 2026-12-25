// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The stochasticity ratios of Ning et al. (2019) and Liang et al. (2020),
// for stochasticity_ratio() (R/stochasticity_ratio.r). Written from the
// papers and from NST's documentation and outputs only (NST is GPL-2; its
// code was not read); see plans/stochasticity_ratio.md.
//
// For every pair of samples p in the same group: the observed similarity
// C_p and its null similarities E_p^(k), k = 1 .. K draws, with mean E_p.
// With xi(x, y) = (x - y) / x when x > y, (y - x) / (1 - x) when x < y,
// and 0 when x = y (Ning et al.'s Eq. 14, the selection strength of x
// against y), a group's
//
//   ST  = mean over its pairs of 1 - xi(C_p, E_p)
//   NST = 1 - (sum xi(C_p, E_p) - m) / (sum xi(C^D_p, E_p) - m),
//         m = min over k of sum xi(E_p^(k), E_p),
//         C^D_p = 1 if C_p >= E_p, else 0                     (Eq. 13)
//   MST = mean over its pairs of 1 - xi(C_p, E_p) / xi(C^D_p, E_p)
//         (1 when C_p = E_p)
//
// Bootstrap (NST's nst.boot(), settled on its outputs): a group's q samples
// are drawn with replacement, again until at least two differ; every pair
// of drawn positions holding two different samples counts once, so the
// pair of samples a and c drawn m_a and m_c times has weight m_a m_c, and
// the three ratios are the weighted forms of the above, with m the minimum
// over the same K draws of the weighted sums.
//
// Null tables: the presences from binary null models (null_models.c):
// 'pf' r1 (each sample's richness kept, features drawn in proportion to
// their occurrences), 'pe' (the total number of presences kept, cells in
// proportion to their feature's occurrences), 'ff' quasiswap (both kept).
// With abundances, each null community gets one individual of each of its
// features, and the rest of the sample's observed individuals at random
// among them, in proportion to the features' total counts over the table
// (NST's "region" abundances); a null community with more features than
// the sample has individuals keeps one of each.
//
// Each draw r is a table of its own: presences from stream r of `seed`,
// abundances from stream r of pair_seed(seed, 1); group g's bootstrap
// replicates, one after another, from stream 0 of pair_seed(seed, 2 + g). Draws are the parallel
// tasks, run in rounds; the null similarities are summed in draw order, and
// the minima are exact, so results are the same for any number of threads.
// A second pass over the draws (drawn again when they don't all fit in one
// round) gives the sums of xi(E^(k), E).

#include "stochasticity_ratio.h"


//======================================================
// Shared state.
//======================================================
typedef struct {
  int      n, D, G, P, K, B, metric, weighted, model;
  uint64_t seed, seed_ab;
  // Observed table (CSR, columns increasing).
  const int *rpos, *ridx; const double *rval;
  double  *tot;              // n: each sample's total (individuals or richness)
  double  *colab;            // D: features' total counts (abundance weights)
  // Groups: members (global sample indices), pair offsets.
  int     *gpos, *gmem;      // G + 1; members by group
  int     *poff;             // G + 1: pair offsets
  // Supplied null tables: rows (r, k), CSR.
  const int *spos, *sidx; const double *sval;
  // Null presences.
  bnull_t  bn;
  bnull_ws_t *ws;
  // Per thread scratch.
  int    **npos, **nidx, **cnt_i;
  double **nval, **cnt, **X, **prob;
  int64_t **mout;
  // Rounds.
  int      r0, nb;
  double  *buf;              // nb x P similarities
  // Pass 2.
  const double *mean;
  int     *bpos;             // per (g, b): start in bent; size NB + 1
  int     *bidx, *bmul;      // distinct local members and multiplicities
  int      NB;               // sum over groups of (B + 1)
  double **mins;             // per thread: NB minima
} sr_ctx_t;

static sr_ctx_t sr;


// Similarity from the shared amount s and the two totals.
static inline double sr_sim (double s, double ti, double tj) {
  double t = ti + tj;
  if (t <= 0) return 1;                          // two empty communities
  if (sr.metric == 0) return s / (t - s);        // Jaccard / Ruzicka
  return 2 * s / t;                              // Sorensen / Bray-Curtis
}


// Similarities of every within-group pair of a table given by rows
// (pos[k] .. pos[k + 1] - 1 into idx / val; val NULL: presences), into out.
static void sr_pair_sims (int thread, const int *pos, const int *idx,
                          const double *val, const double *tot, double *out) {
  double *cnt = sr.cnt[thread];
  for (int g = 0; g < sr.G; g++) {
    int a0 = sr.gpos[g], q = sr.gpos[g + 1] - a0;
    double *o = out + sr.poff[g];
    int p = 0;
    for (int a = 0; a < q - 1; a++) {
      int i = sr.gmem[a0 + a];
      for (int e = pos[i]; e < pos[i + 1]; e++) cnt[idx[e]] = val ? val[e] : 1;
      for (int c = a + 1; c < q; c++) {
        int j = sr.gmem[a0 + c];
        double s = 0;
        for (int e = pos[j]; e < pos[j + 1]; e++) {
          double u = cnt[idx[e]], v = val ? val[e] : 1;
          s += u < v ? u : v;
        }
        o[p++] = sr_sim(s, tot[i], tot[j]);
      }
      for (int e = pos[i]; e < pos[i + 1]; e++) cnt[idx[e]] = 0;
    }
  }
}


// Null table r into the thread's rows (npos, nidx, nval) and totals.
static void sr_table (int thread, int r) {

  int n = sr.n, D = sr.D;
  int    *npos = sr.npos[thread], *nidx = sr.nidx[thread];
  double *nval = sr.nval[thread], *tot = sr.cnt[thread] + D;  // tot: n after cnt's D

  if (sr.spos) {
    const int *pos = sr.spos + (size_t) r * n;
    for (int k = 0; k <= n; k++) npos[k] = pos[k] - pos[0];
    for (int e = 0; e < npos[n]; e++) {
      nidx[e] = sr.sidx[pos[0] + e];
      nval[e] = sr.weighted ? sr.sval[pos[0] + e] : 1;
    }
  }
  else {
    bnull_ws_t *ws = sr.ws + thread;
    bnull_draw(&sr.bn, ws, sr.seed, (uint64_t) r);
    int F = sr.bn.F;
    // Counting sort of the presences by row.
    for (int k = 0; k <= n; k++) npos[k] = 0;
    for (int e = 0; e < F; e++) npos[ws->row[e] + 1]++;
    for (int k = 0; k < n; k++) npos[k + 1] += npos[k];
    int *fill = sr.cnt_i[thread];
    for (int k = 0; k < n; k++) fill[k] = npos[k];
    for (int e = 0; e < F; e++) nidx[fill[ws->row[e]]++] = ws->col[e];
    for (int e = 0; e < F; e++) nval[e] = 1;

    if (sr.weighted) {
      rng_t rr;
      rng_seed(&rr, sr.seed_ab, (uint64_t) r);
      double  *p   = sr.prob[thread];
      int64_t *out_m = sr.mout[thread];
      for (int k = 0; k < n; k++) {
        int S = npos[k + 1] - npos[k];
        int64_t rest = (int64_t) sr.tot[k] - S;
        if (S == 0 || rest <= 0) continue;
        double sp = 0;
        for (int s = 0; s < S; s++) { p[s] = sr.colab[nidx[npos[k] + s]]; sp += p[s]; }
        for (int s = 0; s < S; s++) p[s] /= sp;
        rng_multinom(&rr, rest, p, S, out_m);
        for (int s = 0; s < S; s++) nval[npos[k] + s] += (double) out_m[s];
      }
    }
  }

  for (int k = 0; k < n; k++) {
    double t = 0;
    for (int e = npos[k]; e < npos[k + 1]; e++) t += nval[e];
    tot[k] = t;
  }
}


// Null table r, then its pair similarities into out.
static void sr_draw (int thread, int r, double *out) {
  sr_table(thread, r);
  sr_pair_sims(thread, sr.npos[thread], sr.nidx[thread], sr.nval[thread],
               sr.cnt[thread] + sr.D, out);
}


static void *sr_draw_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  for (int b = thread_i; b < sr.nb; b += n_threads)
    sr_draw(thread_i, sr.r0 + b, sr.buf + (size_t) b * sr.P);
  return NULL;
}


// Pass 1: sums of each pair's null similarities, in draw order.
static double *f_sum;
static void *sr_fold_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  for (int p = thread_i; p < sr.P; p += n_threads)
    for (int b = 0; b < sr.nb; b++) f_sum[p] += sr.buf[(size_t) b * sr.P + p];
  return NULL;
}


// The selection strength of x against y (Ning et al.'s xi).
static inline double sr_xi (double x, double y) {
  if (x > y) return (x - y) / x;
  if (x < y) return (y - x) / (1 - x);
  return 0;
}


// Pass 2: for each draw of the round, the weighted sums of xi(E^(k), E)
// of every (group, replicate), and the thread's running minima.
static void *sr_min_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  double *X = sr.X[thread_i], *mn = sr.mins[thread_i];
  for (int b = thread_i; b < sr.nb; b += n_threads) {
    const double *v = sr.buf + (size_t) b * sr.P;
    for (int p = 0; p < sr.P; p++) X[p] = sr_xi(v[p], sr.mean[p]);
    for (int g = 0; g < sr.G; g++) {
      int q = sr.gpos[g + 1] - sr.gpos[g];
      if (q < 2) continue;
      const double *Xg = X + sr.poff[g];
      for (int t = g * (sr.B + 1); t < (g + 1) * (sr.B + 1); t++) {
        int e0 = sr.bpos[t], e1 = sr.bpos[t + 1];
        if (e1 - e0 < 2) continue;
        double s = 0;
        for (int e = e0; e < e1 - 1; e++) {
          int a = sr.bidx[e];
          double sa = 0;
          int64_t base = (int64_t) a * q - (int64_t) a * (a + 1) / 2 - a - 1;
          for (int f = e + 1; f < e1; f++) sa += sr.bmul[f] * Xg[base + sr.bidx[f]];
          s += sr.bmul[e] * sa;
        }
        if (s < mn[t]) mn[t] = s;
      }
    }
  }
  return NULL;
}


// Reads a table into CSR with columns increasing (mi_alloc() memory: em
// may be freed after the call). Values are checked by the caller.
void stochasticity_table_set (const ecomatrix_t *em, sr_csr_t *x) {
  int n = em->n_samples, D = em->n_otus, nnz = 0;
  for (int e = 0; e < em->nnz; e++) if (em->val_vec[e] > 0) nnz++;
  int    *pos = (int *)    mi_alloc((size_t) n + 1, sizeof(int));
  int    *idx = (int *)    mi_alloc((size_t) nnz + 1, sizeof(int));
  double *val = (double *) mi_alloc((size_t) nnz + 1, sizeof(double));
  int k = 0;
  pos[0] = 0;
  for (int i = 0; i < n; i++) {
    for (int e = em->pos_vec[i]; e < em->pos_vec[i + 1]; e++)
      if (em->val_vec[e] > 0) { idx[k] = em->otu_vec[e]; val[k++] = em->val_vec[e]; }
    pos[i + 1] = k;
    // Insertion sort by column (already sorted for every table type).
    for (int a = pos[i] + 1; a < k; a++) {
      int    ci = idx[a];
      double cv = val[a];
      int    b  = a - 1;
      while (b >= pos[i] && idx[b] > ci) { idx[b + 1] = idx[b]; val[b + 1] = val[b]; b--; } // # nocov
      idx[b + 1] = ci; val[b + 1] = cv;
    }
  }
  x->n = n; x->D = D; x->pos = pos; x->idx = idx; x->val = val;
}


// The number of pairs of samples in the same group (grp: 0 .. G - 1).
int stochasticity_pairs (const int *grp, int n, int G) {
  int *size = (int *) mi_alloc((size_t) G + 1, sizeof(int));
  for (int g = 0; g < G; g++) size[g] = 0;
  for (int i = 0; i < n; i++) {
    if (grp[i] < 0 || grp[i] >= G) mi_error("Invalid arguments to C_stochasticity_ratio()."); // # nocov
    size[grp[i]]++;
  }
  double Pd = 0;
  for (int g = 0; g < G; g++) {
    double q = size[g];
    Pd += q * (q - 1) / 2;
    if (Pd > INT_MAX) mi_error("Too many pairs of samples in the groups."); // # nocov
  }
  return (int) Pd;
}


//======================================================
// The indices.
//
// x         the table.
// grp       n: each sample's group, 0 .. G - 1.
// opt       metric (0 jaccard, 1 bray), weighted, model (0
//           pf, 1 pe, 2 ff), n_draws, n_boot, cpus, G, and
//           tables: if above 0, only the first `tables` null
//           tables are made (for tests), in tables[0 ..],
//           each n x D; and the most draws in a round (0: by
//           memory; for tests).
// seed_d    the seed.
// supplied  NULL, or a table of n_draws x n null
//           communities (rows (draw, sample)).
// boot      NULL, or for each group, n_boot x q 0-based
//           members, replicate by replicate.
//
// Fills `out` (see stochasticity_ratio.h).
//======================================================
void stochasticity_ratio (
    const sr_csr_t *x, const int *grp, const int *opt, double seed_d,
    const sr_csr_t *supplied, const int *boot, double **tables,
    const sr_out_t *out ) {

  int metric = opt[0], weighted = opt[1], model = opt[2], K = opt[3];
  int B = opt[4], n_threads = opt[5], G = opt[6], n_tables = opt[7], round_max = opt[8];
  if (metric < 0 || metric > 1 || model < 0 || model > 2 || K < 1 || B < 0 ||
      n_threads < 1 || G < 1 || n_tables < 0 || !mi_isfinite(seed_d))
    mi_error("Invalid arguments to C_stochasticity_ratio()."); // # nocov

  memset(&sr, 0, sizeof(sr));
  int n = x->n, D = x->D;
  int *rpos = x->pos, *ridx = x->idx; double *rval = x->val;
  if (D < 1) mi_error("Invalid arguments to C_stochasticity_ratio()."); // # nocov

  sr.n = n; sr.D = D; sr.G = G; sr.K = K; sr.B = B;
  sr.metric = metric; sr.weighted = weighted; sr.model = model;
  sr.seed    = (uint64_t) (int64_t) seed_d;
  sr.seed_ab = (uint64_t) (int64_t) pair_seed((int) seed_d, 1);
  sr.rpos = rpos; sr.ridx = ridx; sr.rval = rval;

  // Totals and abundance weights.
  sr.tot   = (double *) mi_alloc(n, sizeof(double));
  sr.colab = (double *) mi_alloc(D, sizeof(double));
  for (int f = 0; f < D; f++) sr.colab[f] = 0;
  int smax = 1;
  for (int i = 0; i < n; i++) {
    double t = 0;
    for (int e = rpos[i]; e < rpos[i + 1]; e++) {
      t += weighted ? rval[e] : 1;
      sr.colab[ridx[e]] += rval[e];
    }
    sr.tot[i] = t;
    if (rpos[i + 1] - rpos[i] > smax) smax = rpos[i + 1] - rpos[i];
  }

  // Groups.
  sr.gpos = (int *) mi_alloc((size_t) G + 1, sizeof(int));
  sr.gmem = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  sr.poff = (int *) mi_alloc((size_t) G + 1, sizeof(int));
  for (int g = 0; g <= G; g++) sr.gpos[g] = 0;
  for (int i = 0; i < n; i++) {
    if (grp[i] < 0 || grp[i] >= G) mi_error("Invalid arguments to C_stochasticity_ratio()."); // # nocov
    sr.gpos[grp[i] + 1]++;
  }
  for (int g = 0; g < G; g++) sr.gpos[g + 1] += sr.gpos[g];
  {
    int *fill = (int *) mi_alloc((size_t) G + 1, sizeof(int));
    memcpy(fill, sr.gpos, (size_t) G * sizeof(int));
    for (int i = 0; i < n; i++) sr.gmem[fill[grp[i]]++] = i;
  }
  double Pd = 0;
  sr.poff[0] = 0;
  for (int g = 0; g < G; g++) {
    double q = sr.gpos[g + 1] - sr.gpos[g];
    Pd += q * (q - 1) / 2;
    if (Pd > INT_MAX) mi_error("Too many pairs of samples in the groups."); // # nocov
    sr.poff[g + 1] = (int) Pd;
  }
  int P = sr.P = (int) Pd;

  // Supplied null tables.
  if (supplied) {
    if (supplied->D != D || (double) supplied->n != (double) K * n) mi_error("Invalid arguments to C_stochasticity_ratio()."); // # nocov
    sr.spos = supplied->pos; sr.sidx = supplied->idx; sr.sval = supplied->val;
  }
  else {
    int bm = model == 0 ? BNULL_R1 : model == 1 ? BNULL_PE : BNULL_QUASISWAP;
    bnull_init(&sr.bn, bm, n, D, rpos, ridx, 0);
  }

  // Bootstrap replicates: distinct members and multiplicities.
  sr.NB   = G * (B + 1);
  sr.bpos = (int *) mi_alloc((size_t) sr.NB + 1, sizeof(int));
  {
    size_t cap = 0;
    for (int g = 0; g < G; g++) cap += (size_t) (B + 1) * (sr.gpos[g + 1] - sr.gpos[g]);
    sr.bidx = (int *) mi_alloc(cap + 1, sizeof(int));
    sr.bmul = (int *) mi_alloc(cap + 1, sizeof(int));
    int *mult = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    int *draw = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    const int *sup = boot;
    size_t so = 0, e = 0;
    for (int g = 0; g < G; g++) {
      int q = sr.gpos[g + 1] - sr.gpos[g];
      rng_t rr;
      rng_seed(&rr, (uint64_t) (int64_t) pair_seed((int) seed_d, 2 + g), 0);
      for (int b = 0; b <= B; b++) {
        int t = g * (B + 1) + b;
        sr.bpos[t] = (int) e;
        if (q < 2) continue;  // no supplied rows (sr_core() gives none)
        for (int a = 0; a < q; a++) mult[a] = 0;
        if (b == 0) {
          for (int a = 0; a < q; a++) mult[a] = 1;
        }
        else if (sup) {
          for (int a = 0; a < q; a++) {
            int v = sup[so++];
            if (v < 0 || v >= q) mi_error("Invalid arguments to C_stochasticity_ratio()."); // # nocov
            mult[v]++;
          }
        }
        else {
          int distinct;
          do {
            distinct = 0;
            for (int a = 0; a < q; a++) { draw[a] = (int) rng_below(&rr, (uint64_t) q); }
            for (int a = 0; a < q; a++) mult[draw[a]]++;
            for (int a = 0; a < q; a++) distinct += mult[a] > 0;
            if (distinct < 2) for (int a = 0; a < q; a++) mult[a] = 0;
          } while (distinct < 2);
        }
        for (int a = 0; a < q; a++)
          if (mult[a] > 0) { sr.bidx[e] = a; sr.bmul[e] = mult[a]; e++; }
      }
    }
    sr.bpos[sr.NB] = (int) e;
  }

  // Threads and scratch.
  double per_draw = 20.0 * rpos[n] + 2.0 * P * smax;
  double boot_work = 0;
  for (int t = 0; t < sr.NB; t++) {
    double u = sr.bpos[t + 1] - sr.bpos[t];
    boot_work += u * u / 2;
  }
  int nt = threads_for(n_threads, (double) K * (per_draw + boot_work + P), 2e5);
  if (nt < 1) nt = 1;  // # nocov
  size_t nnz_max = (size_t) rpos[n];
  if (sr.spos) {
    for (int r = 0; r < K; r++)
      for (int k = 0; k < n; k++) {
        size_t m = (size_t) (sr.spos[(size_t) r * n + k + 1] - sr.spos[(size_t) r * n]);
        if (m > nnz_max) nnz_max = m;
      }
  }
  sr.ws    = (bnull_ws_t *) mi_alloc(nt, sizeof(bnull_ws_t));
  sr.npos  = (int **)    mi_alloc(nt, sizeof(int *));
  sr.nidx  = (int **)    mi_alloc(nt, sizeof(int *));
  sr.cnt_i = (int **)    mi_alloc(nt, sizeof(int *));
  sr.nval  = (double **) mi_alloc(nt, sizeof(double *));
  sr.cnt   = (double **) mi_alloc(nt, sizeof(double *));
  sr.X     = (double **) mi_alloc(nt, sizeof(double *));
  sr.prob  = (double **) mi_alloc(nt, sizeof(double *));
  sr.mout  = (int64_t **) mi_alloc(nt, sizeof(int64_t *));
  sr.mins  = (double **) mi_alloc(nt, sizeof(double *));
  for (int t = 0; t < nt; t++) {
    if (!sr.spos) bnull_ws_init(&sr.bn, sr.ws + t);
    sr.npos[t]  = (int *)    mi_alloc((size_t) n + 1, sizeof(int));
    sr.nidx[t]  = (int *)    mi_alloc(nnz_max + 1, sizeof(int));
    sr.cnt_i[t] = (int *)    mi_alloc((size_t) n + 1, sizeof(int));
    sr.nval[t]  = (double *) mi_alloc(nnz_max + 1, sizeof(double));
    sr.cnt[t]   = (double *) mi_alloc((size_t) D + n, sizeof(double));
    for (int f = 0; f < D; f++) sr.cnt[t][f] = 0;
    sr.X[t]     = (double *) mi_alloc((size_t) P + 1, sizeof(double));
    sr.prob[t]  = (double *) mi_alloc((size_t) D + 1, sizeof(double));
    sr.mout[t]  = (int64_t *) mi_alloc(2 * (size_t) D + 1, sizeof(int64_t));
    sr.mins[t]  = (double *) mi_alloc((size_t) sr.NB, sizeof(double));
    for (int u = 0; u < sr.NB; u++) sr.mins[t][u] = INFINITY;
  }

  // Tests: the first null tables, as they are drawn.
  if (n_tables > 0) {
    for (int r = 0; r < n_tables; r++) {
      sr_table(0, r);
      double *v = tables[r];
      for (size_t c = 0; c < (size_t) n * D; c++) v[c] = 0;
      for (int k = 0; k < n; k++)
        for (int e = sr.npos[0][k]; e < sr.npos[0][k + 1]; e++)
          v[(size_t) sr.nidx[0][e] * n + k] = sr.nval[0][e];
    }
    memset(&sr, 0, sizeof(sr));
    return;
  }

  // Observed similarities.
  double *C = out->sim, *Em = out->mean;
  for (int g = 0, p = 0; g < G; g++) {
    int a0 = sr.gpos[g], q = sr.gpos[g + 1] - a0;
    for (int a = 0; a < q - 1; a++)
      for (int c = a + 1; c < q; c++, p++) {
        out->i[p] = sr.gmem[a0 + a] + 1;
        out->j[p] = sr.gmem[a0 + c] + 1;
      }
  }
  {
    double *val = (double *) mi_alloc((size_t) rpos[n] + 1, sizeof(double));
    for (int e = 0; e < rpos[n]; e++) val[e] = weighted ? rval[e] : 1;
    sr_pair_sims(0, rpos, ridx, val, sr.tot, C);
  }

  // Rounds of draws.
  int Bd = P > 0 ? (int) ((size_t) 4194304 / (size_t) P) : K;
  if (Bd < nt) Bd = nt;
  if (Bd < 1)  Bd = 1;  // # nocov
  if (Bd > K)  Bd = K;
  if (round_max > 0 && Bd > round_max) Bd = round_max;
  sr.buf = (double *) mi_alloc((size_t) Bd * (P > 0 ? P : 1), sizeof(double));
  int fold_nt = threads_for(nt, (double) Bd * P, 2e5);

  f_sum = (double *) mi_alloc((size_t) P + 1, sizeof(double));
  for (int p = 0; p < P; p++) f_sum[p] = 0;
  if (P > 0) {
    for (int r0 = 0; r0 < K; r0 += Bd) {
      sr.r0 = r0;
      sr.nb = (r0 + Bd <= K) ? Bd : K - r0;
      run_parallel(sr_draw_worker, nt, nt > 1 ? 1000 : 1);
      run_parallel(sr_fold_worker, fold_nt, fold_nt > 1 ? 1000 : 1);
      if (mi_interrupted()) { memset(&sr, 0, sizeof(sr)); mi_error("Interrupted."); } // # nocov
    }
  }
  for (int p = 0; p < P; p++) Em[p] = f_sum[p] / K;
  sr.mean = Em;

  // Pass 2: the minima of the null sums.
  if (P > 0) {
    int again = Bd < K;
    for (int r0 = 0; r0 < K; r0 += Bd) {
      sr.r0 = r0;
      sr.nb = (r0 + Bd <= K) ? Bd : K - r0;
      if (again) run_parallel(sr_draw_worker, nt, nt > 1 ? 1000 : 1);
      run_parallel(sr_min_worker, nt, nt > 1 ? 1000 : 1);
      if (mi_interrupted()) { memset(&sr, 0, sizeof(sr)); mi_error("Interrupted."); } // # nocov
    }
  }

  // Per pair: ST and MST; per (group, replicate): weighted sums.
  double *xi_c  = (double *) mi_alloc((size_t) P + 1, sizeof(double));
  double *xi_d  = (double *) mi_alloc((size_t) P + 1, sizeof(double));
  for (int p = 0; p < P; p++) {
    xi_c[p] = sr_xi(C[p], Em[p]);
    xi_d[p] = sr_xi(C[p] >= Em[p] ? 1 : 0, Em[p]);
    out->st[p]  = 1 - xi_c[p];
    out->mst[p] = xi_d[p] > 0 ? 1 - xi_c[p] / xi_d[p] : 1;
  }

  for (int g = 0; g < G; g++) {
    int q = sr.gpos[g + 1] - sr.gpos[g];
    for (int t = g * (B + 1); t < (g + 1) * (B + 1); t++) {
      double sw = 0, sst = 0, sms = 0, sxi = 0, sxd = 0, mn = INFINITY;
      int e0 = sr.bpos[t], e1 = sr.bpos[t + 1];
      for (int e = e0; e < e1 - 1; e++) {
        int a = sr.bidx[e];
        int64_t base = (int64_t) sr.poff[g] + (int64_t) a * q - (int64_t) a * (a + 1) / 2 - a - 1;
        for (int f = e + 1; f < e1; f++) {
          double  w = (double) sr.bmul[e] * sr.bmul[f];
          int64_t p = base + sr.bidx[f];
          sw  += w;
          sst += w * out->st[p];
          sms += w * out->mst[p];
          sxi += w * xi_c[p];
          sxd += w * xi_d[p];
        }
      }
      for (int th = 0; th < nt; th++) if (sr.mins[th][t] < mn) mn = sr.mins[th][t];
      out->sw[t]   = sw;
      out->s_st[t]  = sst;
      out->s_mst[t] = sms;
      out->s_xi[t]  = sxi;
      out->s_xid[t] = sxd;
      out->mn[t]    = e1 - e0 >= 2 ? mn : MI_NA_REAL;
    }
  }

  memset(&sr, 0, sizeof(sr));
  f_sum = NULL;
}

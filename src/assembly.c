// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The Stegen community-assembly framework: beta MPD and beta MNTD (Webb et
// al. 2008; Fine & Kembel 2011), beta NTI (Stegen et al. 2012, 2013), the
// abundance-based Raup-Crick of Bray-Curtis (Stegen et al. 2013, after
// Chase et al. 2011) and Chase et al.'s incidence-based Raup-Crick, for
// beta_mpd(), beta_mntd() (and their weighted forms), beta_nti(),
// raup_crick_bray() and raup_crick_null(). Written from the papers and
// from the documented behaviour and outputs of picante, iCAMP and vegan
// (none of whose source was read); see plans/assembly_processes.md.
//
//
// Beta MNTD and beta MPD (C_beta_phylo)
// --------------------------------------
// With f the abundances of a sample (raw counts: the weighted forms divide
// by the sample's total W), and d patristic distances along the tree:
//
//   weighted MNTD    1/2 [ sum_{i in k} f_ik/W_k min_{j in l} d_ij
//                        + sum_{j in l} f_jl/W_l min_{i in k} d_ij ]
//   unweighted MNTD  [ sum_{i in k} min_j d_ij + sum_{j in l} min_i d_ij ]
//                    / (S_k + S_l)
//   weighted MPD     sum_{i in k} sum_{j in l} f_ik f_jl d_ij / (W_k W_l)
//   unweighted MPD   the same with f = 1.
//
// A taxon in both samples is at distance 0 from itself.
//
// MNTD with a tree: for a sample l, the distance from every tip of the
// tree to the nearest tip of l takes two passes over the tree (the nearest
// below each node, bottom-up; then the nearest outside it, top-down). Then
// the term of each partner k is a lookup per taxon of k. Each pair's two
// terms are written to two slots (one from each sample's pass), so that
// samples can be processed on any thread, and summed in a fixed order.
//
// MPD with a tree: on the "virtual tree" of the union of the two samples'
// tips (ptree_vtree(), in phylo_structure.c), with w_A, w_B the two
// samples' weights below each edge,
//   sum_e L_e (w_A,e (W_B - w_B,e) + w_B,e (W_A - w_A,e)) / (W_A W_B).
//
// With `taxa_dm` instead of a tree, distances are read from the packed
// triangle: O(S_k S_l) per pair.
//
// Null draws (beta NTI): draw r shuffles the taxa across the tree's tips
// (Stegen's "taxa shuffle"; the tree pruned to the table's taxa), with PCG
// stream r, the same shuffle for every pair. Draws run in rounds; each
// task is one draw, over every sample. After a round, the values are
// folded into each pair's running mean and sum of squares (Welford) in
// draw order, so results are identical for any number of threads.
//
//
// Raup-Crick (C_raup_crick)
// -------------------------
// The regional pool is the table's taxa; o_i is the number of samples
// holding taxon i and m_i its mean relative abundance over the non-empty
// samples (iCAMP's default `meta.ab`). A null community for a sample with
// S taxa and N individuals:
//
//   1. S distinct taxa drawn without replacement, each draw with
//      probability proportional to o_i among the taxa not yet drawn
//      (vegan's "r1" null model; Chase et al. 2011);
//   2. (abundance) one individual each, then the other N - S individuals
//      multinomially among the S drawn taxa, with probabilities
//      proportional to m_i (Stegen et al. 2013): one at a time from an
//      alias table (Vose 1991) when there are at most ALIAS_RATIO per
//      taxon, else by conditional binomials (rng_multinom()). The alias
//      draws use one 32-bit number each, so their probabilities are kept
//      to within about S / 2^32.
//
// Step 1 draws a uniform entry of the table's non-zero entries (taxon i
// has o_i of them), rejecting taxa already drawn, while the drawn taxa
// hold less than half the entries; then from a Fenwick tree of the
// remaining counts (exact integer arithmetic). Both draw from the same
// distribution, so the switch changes speed, not results.
//
// Each draw r makes one null table: a null community for every sample, k
// from PCG stream r * n + k, used for all of k's pairs (as iCAMP's RC.pc()
// and vegan's oecosimu() do), so a pair's values don't depend on `pairs`
// or the number of threads. Draws are the parallel tasks.
//
//   mode 0, raup_crick_bray(): each pair's Bray-Curtis dissimilarity,
//     (N_k + N_l - 2 sum min) / (N_k + N_l), compared with the observed
//     one (exact integer ratios, so equal ratios tie exactly).
//   mode 1, raup_crick_null(): presence only (step 1), and the number of
//     taxa each pair shares.
//
// Returned per pair: the observed statistic, and the numbers of null
// values below, equal to, and above it.
//
// Lemire, D. (2019). Fast random integer generation in an interval. ACM
// Transactions on Modeling and Computer Simulation, 29(1), 3.
// Vose, M. D. (1991). A linear algorithm for generating random numbers
// with a given distribution. IEEE Transactions on Software Engineering,
// 17(9), 972-975.

#include "mieco.h"

#define STOP(...) do { free_all(); error(__VA_ARGS__); } while (0)

// Null communities: individuals one at a time (alias table) when there are
// at most this many per taxon to add, else conditional binomials.
#ifndef ALIAS_RATIO
#define ALIAS_RATIO 12
#endif


//======================================================
// The observed table, CSR, non-zero values only.
//======================================================
typedef struct {
  int     n, D, nnz;
  int    *rpos, *ridx;
  double *rval;
} csr_t;

static void read_csr (SEXP sexp_counts, SEXP sexp_margin, csr_t *x) {
  init_n_ptrs(20);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int n = em->n_samples, D = em->n_otus, nnz = 0;
  for (int e = 0; e < em->nnz; e++) {
    double v = em->val_vec[e];
    if (ISNAN(v) || !R_FINITE(v)) do { free_all(); mieco_input_error("counts", NULL, "`counts` must not contain NA, NaN, or infinite values."); } while (0);
    if (v < 0)                    do { free_all(); mieco_input_error("counts", NULL, "`counts` must not contain negative values."); } while (0);
    if (v > 0) nnz++;
  }
  x->n = n; x->D = D; x->nnz = nnz;
  x->rpos = (int *)    R_alloc((size_t) n + 1, sizeof(int));
  x->ridx = (int *)    R_alloc((size_t) nnz + 1, sizeof(int));
  x->rval = (double *) R_alloc((size_t) nnz + 1, sizeof(double));
  int k = 0;
  x->rpos[0] = 0;
  for (int i = 0; i < n; i++) {
    for (int e = em->pos_vec[i]; e < em->pos_vec[i + 1]; e++)
      if (em->val_vec[e] > 0) { x->ridx[k] = em->otu_vec[e]; x->rval[k++] = em->val_vec[e]; }
    x->rpos[i + 1] = k;
  }
  free_all();
}


//======================================================
// The pairs: all (i < j), or those listed (1-based
// positions in the distance triangle, sorted, unique).
// pi[p] < pj[p]; pd[p] the 0-based position.
//======================================================
typedef struct {
  int     P;
  int    *pi, *pj;
  double *pd;      // positions as doubles (n_dist can pass 2^31)
} pairs_t;

static void make_pairs (SEXP sexp_pairs, int n, pairs_t *pr) {
  double n_dist = (double) n * (n - 1) / 2;
  if (isNull(sexp_pairs)) {
    if (n_dist > INT_MAX) error("Too many samples: use `pairs`."); // # nocov
    int P = (int) n_dist, p = 0;
    pr->P  = P;
    pr->pi = (int *)    R_alloc(P > 0 ? P : 1, sizeof(int));
    pr->pj = (int *)    R_alloc(P > 0 ? P : 1, sizeof(int));
    pr->pd = (double *) R_alloc(P > 0 ? P : 1, sizeof(double));
    for (int c = 0; c < n; c++)
      for (int r = c + 1; r < n; r++, p++) { pr->pi[p] = c; pr->pj[p] = r; pr->pd[p] = p; }
    return;
  }
  int P = LENGTH(sexp_pairs);
  const double *v = REAL(sexp_pairs);
  pr->P  = P;
  pr->pi = (int *)    R_alloc(P > 0 ? P : 1, sizeof(int));
  pr->pj = (int *)    R_alloc(P > 0 ? P : 1, sizeof(int));
  pr->pd = (double *) R_alloc(P > 0 ? P : 1, sizeof(double));
  // Column c (0-based) of the triangle starts at position start(c).
  int    c     = 0;
  double start = 0;
  for (int p = 0; p < P; p++) {
    double d = v[p] - 1;
    if (!(d >= 0 && d < n_dist) || (p > 0 && !(v[p] > v[p - 1])))
      error("Invalid arguments to C_beta_phylo()."); // # nocov
    while (d >= start + (n - 1 - c)) { start += n - 1 - c; c++; }
    pr->pi[p] = c;
    pr->pj[p] = c + 1 + (int) (d - start);
    pr->pd[p] = d;
  }
}



//======================================================
// Beta MPD / MNTD: shared state.
//======================================================
typedef struct {
  const csr_t   *x;
  const pairs_t *pr;
  const ptree_t *pt;      // tree, or NULL
  const double  *dm;      // packed T x T triangle, or NULL
  int     T, stat, weighted;
  int    *tq;             // tip id -> preorder number (tree)
  int    *c2;             // preorder number -> its second child (tree)
  double *W;              // per sample: total (weighted) or richness
  // Per sample l: its partners, as (k, p, slot).
  int    *apos, *ak, *ap, *as;
  // Draws.
  uint64_t seed;
  const int *perms;       // supplied shuffles (n_draws x D), or NULL
  int     r0, nb;
  double *buf;            // nb x 2P
  // Per-thread scratch.
  ptree_ws_t *ws;
  double **b1, **up;      // N each (tree MNTD)
  int    **tipof;         // D: each taxon's tip under this draw
  int    **fq;            // D: its preorder number (tree)
  int    **mk;            // T: union marks (MPD)
  int    **rec;           // T: shuffle scratch
  int    **utip;  double **uw, **wa, **wb;
} bp_ctx_t;

static bp_ctx_t bp;


// Nearest tip of sample l, at every node (preorder), into nn.
static void nearest_tips (int thread, int l, double *nn) {
  const ptree_t *pt = bp.pt;
  int     N  = pt->N;
  double *b  = bp.b1[thread], *up = bp.up[thread];
  const int *par = pt->par, *fq = bp.fq[thread];
  const double *len = pt->len;
  for (int q = 0; q < N; q++) b[q] = R_PosInf;
  for (int e = bp.x->rpos[l]; e < bp.x->rpos[l + 1]; e++) b[fq[bp.x->ridx[e]]] = 0;
  for (int q = N - 1; q > 0; q--) {
    double c = b[q] + len[q];
    if (c < b[par[q]]) b[par[q]] = c;
  }
  up[0] = R_PosInf;
  for (int q = 1; q < N; q++) {
    int p = par[q];
    int s = (q == p + 1) ? bp.c2[p] : p + 1;
    double sib = b[s] + len[s];
    double u   = up[p] < sib ? up[p] : sib;
    up[q] = len[q] + u;
  }
  for (int q = 0; q < N; q++) nn[q] = b[q] < up[q] ? b[q] : up[q];
}


#define DMV(a, b) ((a) > (b) ? \
  dm[(size_t) (b) * T - (size_t) (b) * ((b) + 1) / 2 + (size_t) ((a) - (b) - 1)] : \
  dm[(size_t) (a) * T - (size_t) (a) * ((a) + 1) / 2 + (size_t) ((b) - (a) - 1)])


// Beta MPD of samples i and j (unnormalised sum; divided by W_i W_j).
static double bmpd_pair (int thread, int i, int j) {

  const csr_t *x = bp.x;
  const int   *tipof = bp.tipof[thread];
  int weighted = bp.weighted;

  if (!bp.pt) {
    const double *dm = bp.dm;
    size_t T = (size_t) bp.T;
    double s = 0;
    for (int e = x->rpos[i]; e < x->rpos[i + 1]; e++) {
      int    a  = tipof[x->ridx[e]];
      double wa = weighted ? x->rval[e] : 1, t = 0;
      for (int g = x->rpos[j]; g < x->rpos[j + 1]; g++) {
        int b = tipof[x->ridx[g]];
        if (a != b) t += (weighted ? x->rval[g] : 1) * DMV(a, b);
      }
      s += wa * t;
    }
    return s;
  }

  // The union of the two samples' tips, each tip's slot in mk (+1).
  int    *mk = bp.mk[thread], *utip = bp.utip[thread];
  double *uw = bp.uw[thread], *wa = bp.wa[thread], *wb = bp.wb[thread];
  int U = 0;
  for (int e = x->rpos[i]; e < x->rpos[i + 1]; e++) {
    int t = tipof[x->ridx[e]];
    mk[t] = U + 1; utip[U] = t; wa[U] = weighted ? x->rval[e] : 1; wb[U] = 0; U++;
  }
  for (int e = x->rpos[j]; e < x->rpos[j + 1]; e++) {
    int t = tipof[x->ridx[e]];
    double w = weighted ? x->rval[e] : 1;
    if (mk[t]) wb[mk[t] - 1] = w;
    else { mk[t] = U + 1; utip[U] = t; wa[U] = 0; wb[U] = w; U++; }
  }
  for (int u = 0; u < U; u++) { mk[utip[u]] = 0; uw[u] = u + 1; }

  ptree_ws_t *ws = bp.ws + thread;
  int m = ptree_vtree(bp.pt, ws, U, utip, uw);

  // ws->w holds each tip's slot + 1 (0 at the other nodes); ws->b1 and
  // ws->b2 are free here: the weights below each node.
  double *A = ws->b1, *B = ws->b2, WA = 0, WB = 0;
  for (int v = 0; v < m; v++) {
    int u = (int) ws->w[v];
    if (u > 0) { A[v] = wa[u - 1]; B[v] = wb[u - 1]; WA += A[v]; WB += B[v]; }
    else       { A[v] = B[v] = 0; }
  }
  for (int v = m - 1; v > 0; v--) { A[ws->par[v]] += A[v]; B[ws->par[v]] += B[v]; }
  double s = 0;
  for (int v = 1; v < m; v++)
    s += ws->len[v] * (A[v] * (WB - B[v]) + B[v] * (WA - A[v]));
  return s;
}


// Sample l's terms of all its pairs, into buf (2 slots per pair).
static void sample_terms (int thread, int l, double *buf) {

  const csr_t *x = bp.x;
  int  S_l = x->rpos[l + 1] - x->rpos[l];
  int  weighted = bp.weighted;
  if (bp.apos[l] == bp.apos[l + 1]) return;

  if (bp.stat == 0) {
    // MPD: each pair once, from its larger sample; slot 1 is 0.
    for (int a = bp.apos[l]; a < bp.apos[l + 1]; a++) {
      int k = bp.ak[a], p = bp.ap[a];
      if (bp.as[a] != 0) continue;
      double v = (S_l == 0 || x->rpos[k + 1] == x->rpos[k]) ? NA_REAL : bmpd_pair(thread, k, l);
      buf[2 * (size_t) p]     = v;
      buf[2 * (size_t) p + 1] = 0;
    }
    return;
  }

  // MNTD: for each partner k, sum over k's taxa of the distance to the
  // nearest taxon of l.
  const int *tipof = bp.tipof[thread];

  if (S_l == 0) {
    for (int a = bp.apos[l]; a < bp.apos[l + 1]; a++)
      buf[2 * (size_t) bp.ap[a] + bp.as[a]] = NA_REAL;
    return;
  }

  if (bp.pt) {
    double *nn = bp.up[thread] + bp.pt->N;   // second half of `up`
    nearest_tips(thread, l, nn);
    const int *fq = bp.fq[thread];
    for (int a = bp.apos[l]; a < bp.apos[l + 1]; a++) {
      int k = bp.ak[a];
      double s = 0;
      for (int e = x->rpos[k]; e < x->rpos[k + 1]; e++)
        s += (weighted ? x->rval[e] : 1) * nn[fq[x->ridx[e]]];
      if (x->rpos[k + 1] == x->rpos[k]) s = NA_REAL;
      else if (weighted) s /= bp.W[k];
      buf[2 * (size_t) bp.ap[a] + bp.as[a]] = s;
    }
    return;
  }

  const double *dm = bp.dm;
  size_t T = (size_t) bp.T;
  for (int a = bp.apos[l]; a < bp.apos[l + 1]; a++) {
    int k = bp.ak[a];
    double s = 0;
    for (int e = x->rpos[k]; e < x->rpos[k + 1]; e++) {
      int    ta = tipof[x->ridx[e]];
      double mn = R_PosInf;
      for (int g = x->rpos[l]; g < x->rpos[l + 1]; g++) {
        int tb = tipof[x->ridx[g]];
        double d = (ta == tb) ? 0 : DMV(ta, tb);
        if (d < mn) mn = d;
      }
      s += (weighted ? x->rval[e] : 1) * mn;
    }
    if (x->rpos[k + 1] == x->rpos[k]) s = NA_REAL;
    else if (weighted) s /= bp.W[k];
    buf[2 * (size_t) bp.ap[a] + bp.as[a]] = s;
  }
}


// The value of pair p from its two slots.
static inline double pair_value (const double *buf, int p) {
  double s = buf[2 * (size_t) p] + buf[2 * (size_t) p + 1];
  if (ISNAN(s)) return NA_REAL;
  int i = bp.pr->pi[p], j = bp.pr->pj[p];
  if (bp.stat == 0) return s / (bp.W[i] * bp.W[j]);
  return bp.weighted ? 0.5 * s : s / (bp.W[i] + bp.W[j]);
}


// Sets thread's tipof (and fq) for draw r (r < 0: identity).
static void set_draw (int thread, int r, int *rec) {
  int D = bp.x->D, T = bp.T;
  int *tipof = bp.tipof[thread];
  if (r < 0) {
    for (int f = 0; f < D; f++) tipof[f] = f;
  }
  else if (bp.perms) {
    const int *pm = bp.perms + (size_t) r * D;
    for (int f = 0; f < D; f++) tipof[f] = pm[f];
  }
  else {
    // A uniform shuffle of the T tips (Fisher-Yates); taxon f gets the
    // tip in position f.
    pcg32_random_t rng;
    pcg32_srandom_r(&rng, bp.seed, (uint64_t) r);
    for (int t = 0; t < T; t++) rec[t] = t;
    for (int t = T - 1; t > 0; t--) {
      int j = (int) pcg32_bounded(&rng, (uint32_t) (t + 1));
      int v = rec[t]; rec[t] = rec[j]; rec[j] = v;
    }
    for (int f = 0; f < D; f++) tipof[f] = rec[f];
  }
  if (bp.pt) {
    int *fq = bp.fq[thread];
    for (int f = 0; f < D; f++) fq[f] = bp.tq[tipof[f]];
  }
}


static void *obs_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  set_draw(thread_i, -1, NULL);
  for (int l = thread_i; l < bp.x->n; l += n_threads)
    sample_terms(thread_i, l, bp.buf);
  return NULL;
}


static void *null_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  size_t P2 = 2 * (size_t) bp.pr->P;
  for (int b = thread_i; b < bp.nb; b += n_threads) {
    set_draw(thread_i, bp.r0 + b, bp.rec[thread_i]);
    double *buf = bp.buf + (size_t) b * P2;
    for (int l = 0; l < bp.x->n; l++) sample_terms(thread_i, l, buf);
  }
  return NULL;
}


// Folds a round of draws into the running sums, pairs statically shared.
static double *f_mean, *f_m2;
static int    *f_used;
static void *fold_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  size_t P2 = 2 * (size_t) bp.pr->P;
  for (int p = thread_i; p < bp.pr->P; p += n_threads) {
    for (int b = 0; b < bp.nb; b++) {
      double v = pair_value(bp.buf + (size_t) b * P2, p);
      if (ISNAN(v)) continue;
      int    k = ++f_used[p];
      double d = v - f_mean[p];
      f_mean[p] += d / k;
      f_m2[p]   += d * (v - f_mean[p]);
    }
  }
  return NULL;
}


//======================================================
// R interface.
//
// counts     samples x D taxa; taxa are tips 0 .. D - 1.
// epar, echd, elen: a binary tree over T = D tips, or
//            NULL with dm (packed, T = D).
// stat       0 MPD, 1 MNTD.
// pairs      NULL, or sorted 1-based positions (double).
// n_draws    shuffles (0: observed only); seed.
// perms      NULL, or an integer n_draws x D matrix of
//            0-based tips (row r: draw r), used instead.
//
// Returns list(obs, mean, sd, n_used), each over the
// whole triangle (NA where not computed).
//======================================================
SEXP C_beta_phylo (
    SEXP sexp_counts, SEXP sexp_margin,
    SEXP sexp_epar, SEXP sexp_echd, SEXP sexp_elen, SEXP sexp_dm,
    SEXP sexp_stat, SEXP sexp_weighted, SEXP sexp_pairs,
    SEXP sexp_n_draws, SEXP sexp_seed, SEXP sexp_cpus, SEXP sexp_perms ) {

  int stat      = asInteger(sexp_stat);
  int weighted  = asLogical(sexp_weighted);
  int n_draws   = asInteger(sexp_n_draws);
  int n_threads = asInteger(sexp_cpus);
  double seed_d = asReal(sexp_seed);
  int tree      = !isNull(sexp_epar);

  if (stat < 0 || stat > 1 || weighted == NA_LOGICAL || n_draws < 0 ||
      n_threads < 1 || !R_FINITE(seed_d))
    error("Invalid arguments to C_beta_phylo()."); // # nocov

  csr_t x;
  read_csr(sexp_counts, sexp_margin, &x);
  int n = x.n, D = x.D, T = D;

  if (D < 1) error("Invalid arguments to C_beta_phylo()."); // # nocov
  if (tree && (XLENGTH(sexp_epar) != 2 * (R_xlen_t) T - 2 ||
               XLENGTH(sexp_echd) != XLENGTH(sexp_epar) ||
               XLENGTH(sexp_elen) != XLENGTH(sexp_epar)))
    error("Invalid arguments to C_beta_phylo()."); // # nocov
  if (!tree && XLENGTH(sexp_dm) != (R_xlen_t) T * (T - 1) / 2)
    error("Invalid arguments to C_beta_phylo()."); // # nocov
  if (!isNull(sexp_perms) && (TYPEOF(sexp_perms) != INTSXP ||
      XLENGTH(sexp_perms) != (R_xlen_t) n_draws * D))
    error("Invalid arguments to C_beta_phylo()."); // # nocov

  pairs_t pr;
  make_pairs(sexp_pairs, n, &pr);
  int P = pr.P;

  memset(&bp, 0, sizeof(bp));
  bp.x = &x; bp.pr = &pr; bp.T = T; bp.stat = stat; bp.weighted = weighted;
  bp.seed  = (uint64_t) (int64_t) seed_d;
  bp.perms = isNull(sexp_perms) ? NULL : INTEGER(sexp_perms);
  bp.dm    = tree ? NULL : REAL(sexp_dm);

  ptree_t pt;
  if (tree) {
    if (T < 2 || ptree_init(&pt, T, INTEGER(sexp_epar), INTEGER(sexp_echd), REAL(sexp_elen)))
      error("Invalid arguments to C_beta_phylo()."); // # nocov
    bp.pt = &pt;
    bp.tq = (int *) R_alloc(T, sizeof(int));
    for (int t = 0; t < T; t++) bp.tq[t] = pt.tpre[pt.tpos[t]];
    bp.c2 = (int *) R_alloc(pt.N, sizeof(int));
    for (int q = 0; q < pt.N; q++)
      bp.c2[q] = (pt.tip[q] >= 0) ? -1 : q + 1 + pt.size[q + 1];
  }

  // Per sample: total weight (weighted) or richness, and richness.
  bp.W = (double *) R_alloc(n > 0 ? n : 1, sizeof(double));
  int smax = 1;
  for (int i = 0; i < n; i++) {
    double w = 0;
    for (int e = x.rpos[i]; e < x.rpos[i + 1]; e++) w += weighted ? x.rval[e] : 1;
    bp.W[i] = w;
    if (x.rpos[i + 1] - x.rpos[i] > smax) smax = x.rpos[i + 1] - x.rpos[i];
  }

  // Partners of each sample: (k, p, slot); slot 0 from the larger sample.
  bp.apos = (int *) R_alloc((size_t) n + 1, sizeof(int));
  memset(bp.apos, 0, ((size_t) n + 1) * sizeof(int));
  for (int p = 0; p < P; p++) { bp.apos[pr.pi[p] + 1]++; bp.apos[pr.pj[p] + 1]++; }
  for (int i = 0; i < n; i++) bp.apos[i + 1] += bp.apos[i];
  size_t na = 2 * (size_t) P + 1;
  bp.ak = (int *) R_alloc(na, sizeof(int));
  bp.ap = (int *) R_alloc(na, sizeof(int));
  bp.as = (int *) R_alloc(na, sizeof(int));
  {
    int *fill = (int *) R_alloc((size_t) n + 1, sizeof(int));
    memcpy(fill, bp.apos, (size_t) n * sizeof(int));
    for (int p = 0; p < P; p++) {
      int i = pr.pi[p], j = pr.pj[p], a;
      a = fill[j]++; bp.ak[a] = i; bp.ap[a] = p; bp.as[a] = 0;
      a = fill[i]++; bp.ak[a] = j; bp.ap[a] = p; bp.as[a] = 1;
    }
  }

  // Threads and their scratch.
  double work1 = (double) n * (tree && stat == 1 ? 4.0 * T : 0) + 20.0 * x.nnz * (n > 1 ? n - 1 : 1);
  if (P < (double) n * (n - 1) / 2 && n > 1) work1 = work1 * P / ((double) n * (n - 1) / 2) + (double) n * T;
  int nt = threads_for(n_threads, work1 * (n_draws > 0 ? n_draws : 1), 2e5);
  if (nt < 1) nt = 1;

  bp.ws    = (ptree_ws_t *) R_alloc(nt, sizeof(ptree_ws_t));
  bp.b1    = (double **) R_alloc(nt, sizeof(double *));
  bp.up    = (double **) R_alloc(nt, sizeof(double *));
  bp.tipof = (int **)    R_alloc(nt, sizeof(int *));
  bp.fq    = (int **)    R_alloc(nt, sizeof(int *));
  bp.mk    = (int **)    R_alloc(nt, sizeof(int *));
  bp.rec   = (int **)    R_alloc(nt, sizeof(int *));
  bp.utip  = (int **)    R_alloc(nt, sizeof(int *));
  bp.uw    = (double **) R_alloc(nt, sizeof(double *));
  bp.wa    = (double **) R_alloc(nt, sizeof(double *));
  bp.wb    = (double **) R_alloc(nt, sizeof(double *));
  for (int t = 0; t < nt; t++) {
    bp.tipof[t] = (int *) R_alloc(D, sizeof(int));
    bp.mk[t]    = (int *) R_alloc(T, sizeof(int));
    memset(bp.mk[t], 0, (size_t) T * sizeof(int));
    bp.rec[t]   = (int *) R_alloc(T, sizeof(int));
    bp.fq[t] = NULL; bp.b1[t] = bp.up[t] = NULL;
    bp.utip[t] = NULL; bp.uw[t] = bp.wa[t] = bp.wb[t] = NULL;
    if (tree) {
      bp.fq[t] = (int *) R_alloc(D, sizeof(int));
      if (stat == 1) {
        bp.b1[t] = (double *) R_alloc(pt.N, sizeof(double));
        bp.up[t] = (double *) R_alloc(2 * (size_t) pt.N, sizeof(double));
      }
      else {
        int cap = 2 * smax;
        ptree_ws_init(bp.ws + t, cap);
        bp.utip[t] = (int *)    R_alloc(cap, sizeof(int));
        bp.uw[t]   = (double *) R_alloc(cap, sizeof(double));
        bp.wa[t]   = (double *) R_alloc(cap, sizeof(double));
        bp.wb[t]   = (double *) R_alloc(cap, sizeof(double));
      }
    }
  }

  // Results over the whole triangle.
  double  n_dist = (double) n * (n - 1) / 2;
  R_xlen_t ND    = (R_xlen_t) n_dist;
  const char *names[] = { "obs", "mean", "sd", "n_used", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, names));
  SEXP s_obs  = PROTECT(allocVector(REALSXP, ND));
  SEXP s_mean = PROTECT(allocVector(REALSXP, ND));
  SEXP s_sd   = PROTECT(allocVector(REALSXP, ND));
  SEXP s_used = PROTECT(allocVector(INTSXP, ND));
  double *obs = REAL(s_obs), *mean = REAL(s_mean), *sd = REAL(s_sd);
  int    *used = INTEGER(s_used);
  for (R_xlen_t d = 0; d < ND; d++) { obs[d] = mean[d] = sd[d] = NA_REAL; used[d] = 0; }

  // Observed.
  bp.buf = (double *) R_alloc(2 * (size_t) P + 1, sizeof(double));
  run_parallel(obs_worker, threads_for(nt, work1, 2e5), n > 0 ? n : 1);
  for (int p = 0; p < P; p++) obs[(R_xlen_t) pr.pd[p]] = pair_value(bp.buf, p);

  // Draws, in rounds.
  if (n_draws > 0 && P > 0) {
    f_mean = (double *) R_alloc(P, sizeof(double));
    f_m2   = (double *) R_alloc(P, sizeof(double));
    f_used = (int *)    R_alloc(P, sizeof(int));
    for (int p = 0; p < P; p++) { f_mean[p] = f_m2[p] = 0; f_used[p] = 0; }

    size_t per = 2 * (size_t) P;
    int    B   = (int) ((size_t) 8388608 / per);
    if (B < nt) B = nt;
    if (B < 1)      B = 1;
    if (B > n_draws) B = n_draws;
    bp.buf = (double *) R_alloc((size_t) B * per, sizeof(double));
    int fold_nt = threads_for(nt, (double) B * P * 4, 2e5);

    for (int r0 = 0; r0 < n_draws; r0 += B) {
      bp.r0 = r0;
      bp.nb = (r0 + B <= n_draws) ? B : n_draws - r0;
      run_parallel(null_worker, nt, nt > 1 ? 1000 : 1);
      run_parallel(fold_worker, fold_nt, fold_nt > 1 ? 1000 : 1);
      if (user_interrupted()) {       // # nocov start: needs a user interrupt
        memset(&bp, 0, sizeof(bp));
        UNPROTECT(5);
        error("Interrupted.");
      }                               // # nocov end
    }

    for (int p = 0; p < P; p++) {
      R_xlen_t d = (R_xlen_t) pr.pd[p];
      used[d] = f_used[p];
      mean[d] = f_used[p] > 0 ? f_mean[p] : NA_REAL;
      sd[d]   = f_used[p] > 1 ? sqrt(f_m2[p] / (f_used[p] - 1)) : NA_REAL;
    }
  }

  SET_VECTOR_ELT(result, 0, s_obs);
  SET_VECTOR_ELT(result, 1, s_mean);
  SET_VECTOR_ELT(result, 2, s_sd);
  SET_VECTOR_ELT(result, 3, s_used);
  memset(&bp, 0, sizeof(bp));
  UNPROTECT(5);
  return result;
}



//======================================================
// Raup-Crick: shared state.
//======================================================
typedef struct {
  const csr_t   *x;
  const pairs_t *pr;
  int      mode, n_draws;
  double   n_dist;
  uint64_t seed;
  int64_t *Ni;            // per sample: total individuals (mode 0)
  int     *Si;            // per sample: richness
  int64_t  urn;           // non-zero entries (sum of occupancies)
  int     *occ;           // D: occupancy
  double  *ma;            // D: mean relative abundance
  double  *obs;           // P: observed statistic
  int      r0, nb;
  // Supplied nulls (mode 0: rows (r, p, side); mode 1: rows (r, k)), CSR.
  const int *spos, *sidx; const double *sval;
  // Results per pair: counts below / equal / above.
  int     *lt, *eq, *gt;
  // Per-thread scratch.
  int    **drawn;  int64_t **cnt;   // drawn flags (2D); counts (D)
  int64_t **fen;                   // D + 1: Fenwick tree of occupancies
  double **tp;                     // D: multinomial probabilities
  int    **al;                     // 3 x D: alias table and its lists
  uint64_t **thr;                  // D: alias thresholds
  // One null table per draw, per thread.
  int    **npos, **nidx;
  int64_t **ncnt, **ntot;
} rc_ctx_t;

static rc_ctx_t rc;


// A uniform integer in 0 .. bound - 1, exactly: Lemire's (2019) nearly
// divisionless method (a division only when a rejection is possible).
static inline uint32_t bounded32 (pcg32_random_t *rng, uint32_t bound) {
  uint64_t m = (uint64_t) pcg32_random_r(rng) * bound;
  uint32_t l = (uint32_t) m;
  if (l < bound) {
    uint32_t t = (uint32_t) (-bound) % bound;
    while (l < t) {  // # nocov start: a rejection, with probability below bound / 2^32
      m = (uint64_t) pcg32_random_r(rng) * bound;
      l = (uint32_t) m;
    }                // # nocov end
  }
  return (uint32_t) (m >> 32);
}

static inline int64_t rng_bounded64 (pcg32_random_t *rng, int64_t bound) {
  if (bound <= (int64_t) UINT32_MAX) return (int64_t) bounded32(rng, (uint32_t) bound);
  // Two 32-bit halves, rejection on the 64-bit range.  # nocov start
  uint64_t b = (uint64_t) bound, lim = UINT64_MAX - UINT64_MAX % b;
  for (;;) {
    uint64_t r = ((uint64_t) pcg32_random_r(rng) << 32) | pcg32_random_r(rng);
    if (r < lim) return (int64_t) (r % b);
  }  // # nocov end
}


// Fenwick tree over D integer weights (1-based internally).
static void fen_add (int64_t *f, int D, int i, int64_t v) {
  for (i++; i <= D; i += i & -i) f[i] += v;
}
// The taxon i with prefix(i) <= u < prefix(i + 1), for 0 <= u < total.
static int fen_find (const int64_t *f, int D, int64_t u) {
  int pos = 0, step = 1;
  while (step * 2 <= D) step *= 2;
  for (; step > 0; step /= 2) {
    if (pos + step <= D && f[pos + step] <= u) { pos += step; u -= f[pos]; }
  }
  return pos;
}


// Null community of sample k from rng: its S taxa into tx (in the order
// drawn), and with `abund`, their counts into tc. Returns S.
static int null_community (int thread, int k, pcg32_random_t *rng, rng_t *rr,
                           int abund, int *tx, int64_t *tc) {

  int     D = rc.x->D, S = rc.Si[k];
  int    *drawn = rc.drawn[thread];
  int64_t mass = 0, total = rc.urn;
  int     fen_on = 0;
  int64_t *fen = rc.fen[thread];

  for (int s = 0; s < S; s++) {
    int f;
    if (!fen_on && 2 * mass < total) {
      do {
        int64_t e = rng_bounded64(rng, total);
        f = rc.x->ridx[e];
      } while (drawn[f]);
    }
    else {
      if (!fen_on) {
        for (int t = 0; t < s; t++) fen_add(fen, D, tx[t], -(int64_t) rc.occ[tx[t]]);
        fen_on = 1;
      }
      int64_t u = rng_bounded64(rng, total - mass);
      f = fen_find(fen, D, u);
      fen_add(fen, D, f, -(int64_t) rc.occ[f]);
    }
    drawn[f] = 1;
    mass    += rc.occ[f];
    tx[s]    = f;
  }
  for (int s = 0; s < S; s++) {
    drawn[tx[s]] = 0;
    if (fen_on) fen_add(fen, D, tx[s], (int64_t) rc.occ[tx[s]]);
  }

  if (abund) {
    int64_t rest = rc.Ni[k] - S;
    double *p = rc.tp[thread], sp = 0;
    for (int s = 0; s < S; s++) { tc[s] = 1; sp += rc.ma[tx[s]]; }
    if (rest > 0 && rest <= ALIAS_RATIO * (int64_t) S) {
      // Few individuals per taxon: one at a time, from an alias table
      // (Vose 1991): O(S + N).
      // Each draw takes one 32-bit number u: the slot is the high half of
      // u S, and the low half decides between the slot and its alias, so
      // probabilities are kept to within about S / 2^32.
      int *al = rc.al[thread], *sm = al + S, *lg = al + 2 * (size_t) S;
      uint64_t *thr = rc.thr[thread];
      int  ns = 0, nl = 0;
      for (int s = 0; s < S; s++) {
        p[s]  = rc.ma[tx[s]] * S / sp;
        al[s] = s;
        if (p[s] < 1) sm[ns++] = s; else lg[nl++] = s;
      }
      while (ns > 0 && nl > 0) {
        int a = sm[--ns], g = lg[--nl];
        al[a] = g;
        p[g]  = (p[g] + p[a]) - 1;
        if (p[g] < 1) sm[ns++] = g; else lg[nl++] = g;
      }
      while (nl > 0) p[lg[--nl]] = 1;
      while (ns > 0) p[sm[--ns]] = 1;  // rounding
      for (int s = 0; s < S; s++)
        thr[s] = p[s] >= 1 ? ((uint64_t) 1 << 32) : (uint64_t) (p[s] * 4294967296.0);
      for (int64_t t = 0; t < rest; t++) {
        uint64_t m = (uint64_t) pcg32_random_r(&rr->pcg) * (uint64_t) S;
        int      i = (int) (m >> 32);
        if ((m & 0xFFFFFFFFu) >= thr[i]) i = al[i];
        tc[i]++;
      }
    }
    else if (rest > 0) {
      // Many: conditional binomials, O(S).
      for (int s = 0; s < S; s++) p[s] = rc.ma[tx[s]] / sp;
      int64_t *out = tc + S;   // scratch after the S counts (2S long)
      rng_multinom(rr, rest, p, S, out);
      for (int s = 0; s < S; s++) tc[s] += out[s];
    }
  }
  return S;
}


static inline void tally (int p, double v) {
  double o = rc.obs[p];
  if      (v < o) rc.lt[p]++;
  else if (v > o) rc.gt[p]++;
  else            rc.eq[p]++;
}


// Each draw's null table (tasks: draws): one null community per sample,
// sample k from stream r * n + k (or the supplied rows), then each pair's
// statistic: mode 0 Bray-Curtis, mode 1 shared taxa. Values go to rc_vals
// (nb x P).
static double *rc_vals;
static void *rc_draw_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int  n = rc.x->n, abund = rc.mode == 0;
  int *npos = rc.npos[thread_i], *nidx = rc.nidx[thread_i];
  int64_t *ncnt = rc.ncnt[thread_i], *ntot = rc.ntot[thread_i];
  int64_t *cnt  = rc.cnt[thread_i];   // D: the first sample's counts
  for (int b = thread_i; b < rc.nb; b += n_threads) {
    int r = rc.r0 + b;
    const int *pos, *idx;
    if (rc.spos) {
      pos = rc.spos + (size_t) r * n;  // rows (r, k): positions are global
      idx = rc.sidx;
      for (int k = 0; k < n; k++) {
        int64_t t = 0;
        for (int e = pos[k]; e < pos[k + 1]; e++) {
          ncnt[e - pos[0]] = abund ? (int64_t) rc.sval[e] : 1;
          t += ncnt[e - pos[0]];
        }
        ntot[k] = t;
      }
    }
    else {
      npos[0] = 0;
      for (int k = 0; k < n; k++) {
        rng_t rr;
        rng_seed(&rr, rc.seed, (uint64_t) r * n + k);
        int S = null_community(thread_i, k, &rr.pcg, &rr, abund, nidx + npos[k], ncnt + npos[k]);
        if (!abund) for (int s = 0; s < S; s++) ncnt[npos[k] + s] = 1;
        npos[k + 1] = npos[k] + S;
        ntot[k] = abund ? rc.Ni[k] : S;
      }
      pos = npos; idx = nidx;
    }
    const int64_t *cv = ncnt - pos[0];  // counts, indexed as idx
    double *out = rc_vals + (size_t) b * rc.pr->P;
    // Pairs are sorted by their first sample.
    int cur = -1;
    for (int p = 0; p < rc.pr->P; p++) {
      int i = rc.pr->pi[p], j = rc.pr->pj[p];
      if (i != cur) {
        if (cur >= 0) for (int e = pos[cur]; e < pos[cur + 1]; e++) cnt[idx[e]] = 0;
        cur = i;
        for (int e = pos[i]; e < pos[i + 1]; e++) cnt[idx[e]] = cv[e];
      }
      int64_t sh = 0;
      for (int e = pos[j]; e < pos[j + 1]; e++) {
        int64_t c = cnt[idx[e]], v = cv[e];
        sh += c < v ? c : v;
      }
      if (abund) {
        int64_t tot = ntot[i] + ntot[j];
        out[p] = tot > 0 ? (double) (tot - 2 * sh) / (double) tot : NA_REAL;
      }
      else out[p] = (double) sh;
    }
    if (cur >= 0) for (int e = pos[cur]; e < pos[cur + 1]; e++) cnt[idx[e]] = 0;
  }
  return NULL;
}


//======================================================
// R interface.
//
// counts    samples x D taxa (mode 0: whole numbers).
// mode      0 raup_crick_bray(), 1 raup_crick_null().
// pairs     NULL, or sorted 1-based positions (double).
// supplied  NULL, or a table of null communities,
//           n_draws x n rows (draw, sample).
//
// Returns list(obs, lt, eq, gt) over the whole triangle.
//======================================================
SEXP C_raup_crick (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_mode, SEXP sexp_pairs,
    SEXP sexp_n_draws, SEXP sexp_seed, SEXP sexp_cpus, SEXP sexp_supplied ) {

  int mode      = asInteger(sexp_mode);
  int n_draws   = asInteger(sexp_n_draws);
  int n_threads = asInteger(sexp_cpus);
  double seed_d = asReal(sexp_seed);
  if (mode < 0 || mode > 1 || n_draws < 0 || n_threads < 1 || !R_FINITE(seed_d))
    error("Invalid arguments to C_raup_crick()."); // # nocov

  csr_t x;
  read_csr(sexp_counts, sexp_margin, &x);
  int n = x.n, D = x.D;
  if (mode == 0)
    for (int e = 0; e < x.nnz; e++)
      if (x.rval[e] != floor(x.rval[e]) || x.rval[e] > 4.5e15)
        error("`counts` must be whole numbers (counts of individuals)."); // # nocov

  pairs_t pr;
  make_pairs(sexp_pairs, n, &pr);
  int P = pr.P;

  memset(&rc, 0, sizeof(rc));
  rc.x = &x; rc.pr = &pr; rc.mode = mode; rc.n_draws = n_draws;
  rc.n_dist = (double) n * (n - 1) / 2;
  rc.seed = (uint64_t) (int64_t) seed_d;
  rc.urn  = x.nnz;

  rc.Si  = (int *)     R_alloc(n > 0 ? n : 1, sizeof(int));
  rc.Ni  = (int64_t *) R_alloc(n > 0 ? n : 1, sizeof(int64_t));
  rc.occ = (int *)     R_alloc(D > 0 ? D : 1, sizeof(int));
  rc.ma  = (double *)  R_alloc(D > 0 ? D : 1, sizeof(double));
  for (int f = 0; f < D; f++) { rc.occ[f] = 0; rc.ma[f] = 0; }
  int smax = 1;
  for (int i = 0; i < n; i++) {
    int64_t N = 0;
    for (int e = x.rpos[i]; e < x.rpos[i + 1]; e++) { N += (int64_t) x.rval[e]; rc.occ[x.ridx[e]]++; }
    rc.Ni[i] = N;
    rc.Si[i] = x.rpos[i + 1] - x.rpos[i];
    if (rc.Si[i] > smax) smax = rc.Si[i];
    double tot = 0;
    for (int e = x.rpos[i]; e < x.rpos[i + 1]; e++) tot += x.rval[e];
    for (int e = x.rpos[i]; e < x.rpos[i + 1]; e++) rc.ma[x.ridx[e]] += x.rval[e] / tot;
  }

  // Supplied null communities, CSR.
  if (!isNull(sexp_supplied)) {
    SEXP sexp_one = PROTECT(ScalarInteger(1));
    csr_t s;
    read_csr(sexp_supplied, sexp_one, &s);
    UNPROTECT(1);
    size_t rows = (size_t) n_draws * n;
    if (s.D != D || (size_t) s.n != rows) error("Invalid arguments to C_raup_crick()."); // # nocov
    rc.spos = s.rpos; rc.sidx = s.ridx; rc.sval = s.rval;
  }

  // Observed statistics.
  rc.obs = (double *) R_alloc(P > 0 ? P : 1, sizeof(double));
  {
    int *mark = (int *) R_alloc(D > 0 ? D : 1, sizeof(int));
    int64_t *cv = (int64_t *) R_alloc(D > 0 ? D : 1, sizeof(int64_t));
    for (int f = 0; f < D; f++) { mark[f] = 0; cv[f] = 0; }
    int cur = -1;
    for (int p = 0; p < P; p++) {
      int i = pr.pi[p], j = pr.pj[p];
      if (i != cur) {
        if (cur >= 0) for (int e = x.rpos[cur]; e < x.rpos[cur + 1]; e++) { mark[x.ridx[e]] = 0; cv[x.ridx[e]] = 0; }
        cur = i;
        for (int e = x.rpos[i]; e < x.rpos[i + 1]; e++) { mark[x.ridx[e]] = 1; cv[x.ridx[e]] = (int64_t) x.rval[e]; }
      }
      if (mode == 0) {
        if (rc.Si[i] == 0 || rc.Si[j] == 0) { rc.obs[p] = NA_REAL; continue; }
        int64_t sh = 0;
        for (int e = x.rpos[j]; e < x.rpos[j + 1]; e++) {
          int64_t c = cv[x.ridx[e]], v = (int64_t) x.rval[e];
          sh += c < v ? c : v;
        }
        int64_t tot = rc.Ni[i] + rc.Ni[j];
        rc.obs[p] = (double) (tot - 2 * sh) / (double) tot;
      }
      else {
        int sh = 0;
        for (int e = x.rpos[j]; e < x.rpos[j + 1]; e++) sh += mark[x.ridx[e]];
        rc.obs[p] = sh;
      }
    }
  }

  // Threads and scratch.
  double work = (double) n_draws * ((double) n * smax * (mode == 0 ? 30.0 : 8.0) + (double) P * smax * 2);
  int nt = threads_for(n_threads, work, 2e5);
  if (nt < 1) nt = 1;
  rc.drawn = (int **)     R_alloc(nt, sizeof(int *));
  rc.cnt   = (int64_t **) R_alloc(nt, sizeof(int64_t *));
  rc.fen   = (int64_t **) R_alloc(nt, sizeof(int64_t *));
  rc.tp    = (double **)  R_alloc(nt, sizeof(double *));
  rc.al    = (int **)     R_alloc(nt, sizeof(int *));
  rc.thr   = (uint64_t **) R_alloc(nt, sizeof(uint64_t *));
  rc.npos  = (int **)     R_alloc(nt, sizeof(int *));
  rc.nidx  = (int **)     R_alloc(nt, sizeof(int *));
  rc.ncnt  = (int64_t **) R_alloc(nt, sizeof(int64_t *));
  rc.ntot  = (int64_t **) R_alloc(nt, sizeof(int64_t *));
  for (int t = 0; t < nt; t++) {
    rc.drawn[t] = (int *)     R_alloc(2 * (size_t) D, sizeof(int));
    memset(rc.drawn[t], 0, 2 * (size_t) D * sizeof(int));
    rc.cnt[t]   = (int64_t *) R_alloc(D, sizeof(int64_t));
    memset(rc.cnt[t], 0, (size_t) D * sizeof(int64_t));
    rc.fen[t]   = (int64_t *) R_alloc((size_t) D + 1, sizeof(int64_t));
    memset(rc.fen[t], 0, ((size_t) D + 1) * sizeof(int64_t));
    for (int f = 0; f < D; f++) fen_add(rc.fen[t], D, f, rc.occ[f]);
    rc.tp[t] = (double *)  R_alloc(D, sizeof(double));
    rc.al[t] = (int *)     R_alloc(3 * (size_t) D, sizeof(int));
    rc.thr[t] = (uint64_t *) R_alloc(D, sizeof(uint64_t));
    rc.npos[t] = (int *)     R_alloc((size_t) n + 1, sizeof(int));
    rc.nidx[t] = (int *)     R_alloc((size_t) x.nnz + 1, sizeof(int));
    rc.ncnt[t] = (int64_t *) R_alloc((size_t) (rc.spos ? rc.spos[(size_t) n_draws * n] : x.nnz) + D + 1, sizeof(int64_t));
    rc.ntot[t] = (int64_t *) R_alloc((size_t) n + 1, sizeof(int64_t));
  }

  rc.lt = (int *) R_alloc(P > 0 ? P : 1, sizeof(int));
  rc.eq = (int *) R_alloc(P > 0 ? P : 1, sizeof(int));
  rc.gt = (int *) R_alloc(P > 0 ? P : 1, sizeof(int));
  for (int p = 0; p < P; p++) rc.lt[p] = rc.eq[p] = rc.gt[p] = 0;

  if (n_draws > 0 && P > 0) {
    int B = (int) ((size_t) 4194304 / (size_t) P);
    if (B < nt) B = nt;
    if (B < 1) B = 1;
    if (B > n_draws) B = n_draws;
    rc_vals = (double *) R_alloc((size_t) B * P, sizeof(double));
    for (int r0 = 0; r0 < n_draws; r0 += B) {
      rc.r0 = r0;
      rc.nb = (r0 + B <= n_draws) ? B : n_draws - r0;
      run_parallel(rc_draw_worker, nt, nt > 1 ? 1000 : 1);
      for (int b = 0; b < rc.nb; b++)
        for (int p = 0; p < P; p++)
          if (!ISNAN(rc.obs[p])) tally(p, rc_vals[(size_t) b * P + p]);
      if (user_interrupted()) { memset(&rc, 0, sizeof(rc)); error("Interrupted."); }
    }
  }

  R_xlen_t ND = (R_xlen_t) rc.n_dist;
  const char *names[] = { "obs", "lt", "eq", "gt", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, names));
  SEXP s_obs  = PROTECT(allocVector(REALSXP, ND));
  SEXP s_lt   = PROTECT(allocVector(INTSXP, ND));
  SEXP s_eq   = PROTECT(allocVector(INTSXP, ND));
  SEXP s_gt   = PROTECT(allocVector(INTSXP, ND));
  for (R_xlen_t d = 0; d < ND; d++) {
    REAL(s_obs)[d] = NA_REAL;
    INTEGER(s_lt)[d] = INTEGER(s_eq)[d] = INTEGER(s_gt)[d] = NA_INTEGER;
  }
  for (int p = 0; p < P; p++) {
    R_xlen_t d = (R_xlen_t) pr.pd[p];
    REAL(s_obs)[d] = rc.obs[p];
    if (!ISNAN(rc.obs[p])) {
      INTEGER(s_lt)[d] = rc.lt[p]; INTEGER(s_eq)[d] = rc.eq[p]; INTEGER(s_gt)[d] = rc.gt[p];
    }
  }
  SET_VECTOR_ELT(result, 0, s_obs);
  SET_VECTOR_ELT(result, 1, s_lt);
  SET_VECTOR_ELT(result, 2, s_eq);
  SET_VECTOR_ELT(result, 3, s_gt);
  memset(&rc, 0, sizeof(rc));
  UNPROTECT(5);
  return result;
}



//======================================================
// iCAMP: the null model analysis within phylogenetic
// bins (C_icamp), for icamp().
//
// Written from Ning et al. (2020) and iCAMP 1.9.1's
// documentation and outputs (see plans/icamp.md). With
// p_tk = x_tk / N_k (each sample's whole total, iCAMP's
// default `unit.sum`), for a bin b and samples k, l:
//
//   beta MPD_b = sum_{s in b} sum_{t in b} p_sk p_tl d_st
//                (not divided by the bin's totals: 0 when
//                either sample lacks the bin);
//   BC_b       = 1/2 sum_{t in b} |p_tk - p_tl|.
//
// Null values: beta MPD with the bin's taxa shuffled
// across the bin's tips (one shuffle per bin and draw,
// for every pair; PCG stream r K + b, of the seed
// scrambled so as not to meet the communities' streams);
// BC from the null communities of raup_crick_bray(), one
// per sample and draw from the whole table (iCAMP's
// "across.all"), stream r n + k, as C_raup_crick(). BC is
// compared exactly, as the integer
// sum_t |x_tk N_l - x_tl N_k| (the totals don't change).
//
// For each pair and each bin either sample holds (a
// "slot"), the observed values and, over the draws, the
// null mean and sum of squares of beta MPD (Welford) and
// the numbers of null values below and above the observed
// beta MPD and BC. Draws run one after another; within a
// draw, the null communities and shuffles (tasks: samples
// and bins), then the pairs (tasks: first samples), each
// slot updated by one thread, in draw order: results are
// the same for any number of threads. Pairs are taken in
// chunks so that the slots' accumulators fit in about
// 512 MB, the draws repeated for each chunk.
//
// Classification of each slot (iCAMP's, strict
// inequalities):
//   index 0, "confidence": C = n_< / n if n_< >= n_>, else
//     -n_> / n; selection (beta MPD) when |C| > conf, then
//     dispersal (BC) when |C| > conf; signs: heterogeneous
//     selection and dispersal limitation for C > conf.
//   index 1, "ses_rc": beta NRI = (obs - mean) / sd
//     (sd = 0: 0 when obs equals the mean, else +-Inf);
//     selection when |beta NRI| > nti; RC = 2 (n_< + n_= /
//     2) / n - 1; dispersal when |RC| > rc.
//   Otherwise drift.
// Each slot's class is weighted by w = (f_bk + f_bl) / 2,
// f the bin's share of the sample: a pair's importance of
// a process is the sum of w over its slots of that class.
//======================================================

#define IC_NPROC 5

typedef struct {
  const csr_t   *x;
  const pairs_t *pr;
  const int     *bin;       // D: each taxon's bin (-1: none)
  int      K, n_draws, index;
  double   nti, rcut, conf;
  uint64_t seed, seed_sh;
  // Observed entries by sample, sorted by (bin, taxon); segments per
  // (sample, bin): sample k's are gpos[k] .. gpos[k + 1] - 1, segment g
  // holds entries gbeg[g] .. gbeg[g + 1] - 1 (gbeg has one more).
  int     *etax;  int64_t *ecnt;
  int     *gpos, *gbin, *gbeg;
  int64_t *gtot;            // segment's total count
  double  *N;               // samples' totals
  // Bins' taxa (ascending): btx[bpos[b] .. bpos[b + 1] - 1].
  int     *bpos, *btx;
  // Distances: a tree over the D taxa (tips = taxa), or a packed triangle.
  const ptree_t *pt;
  const double  *dm;
  int      D;
  // Slots: pair p's are soff[p] .. soff[p + 1] - 1 (global numbering);
  // the chunk's accumulators are indexed from s0.
  int64_t *soff, s0;
  int      p0, p1;           // the chunk's pairs
  double  *m_obs, *m_mean, *m_m2;
  int     *m_lt, *m_gt, *b_lt, *b_gt;
  int64_t *b_obs;
  double  *b_sum;            // with detail: the null BCs' sum
  int      r;                // current draw (-1: observed)
  // The draw's shuffle (tipof) and null table (npos fixed, nidx, ncnt).
  int     *tipof;
  int64_t *npos;
  int     *nidx;  int64_t *ncnt;
  // Per-thread scratch.
  int     **rec;            // shuffles
  int64_t **tcs;            // a null community's counts (2 smax)
  int64_t **cnt;            // D: first sample's null counts
  int64_t **Fi, **Fj, **sh; // K each
  // The bins' subtrees (tree): bin b's nodes are bno[b] .. bno[b + 1] - 1,
  // parents before children (vpar: parent's index within the bin, -1 at
  // its root; vlen: the edge above); tnode[t]: taxon t's tip's node.
  int     *bno, *vpar, *tnode;
  double  *vlen;
  double **Wb, **Db;        // per thread: weights below, distance sums
} ic_ctx_t;

static ic_ctx_t ic;


// The beta MPD of segments ga (of sample k) and gb (of sample l) under
// tipof, times N_k N_l, with `taxa_dm`: every pair of their taxa.
static double ic_mpd_dm (int ga, int gb) {
  const int *tipof = ic.tipof;
  const double *dm = ic.dm;
  size_t T = (size_t) ic.D;
  double s = 0;
  for (int e = ic.gbeg[ga]; e < ic.gbeg[ga + 1]; e++) {
    int ta = tipof[ic.etax[e]];
    double t = 0;
    for (int g = ic.gbeg[gb]; g < ic.gbeg[gb + 1]; g++) {
      int tb = tipof[ic.etax[g]];
      if (ta != tb) t += (double) ic.ecnt[g] * DMV(ta, tb);
    }
    s += (double) ic.ecnt[e] * t;
  }
  return s;
}


// With a tree: for segment ga (sample k's taxa of bin b) under tipof, the
// sum over them of x_tk d(v, t) at every node v of the bin's subtree, into
// Db: the weights below each node (bottom-up), the root's sum, then
// D(c) = D(parent) + L_c (W - 2 W_c) top-down. Then the beta MPD (times
// N_k N_l) of ga and any segment gb of bin b is sum_{t in gb} x_tl D(t).
static void ic_mpd_sums (int thread, int ga) {
  int b = ic.gbin[ga], o = ic.bno[b], m = ic.bno[b + 1] - o;
  double *W = ic.Wb[thread] + o, *Dv = ic.Db[thread] + o;
  const int *vpar = ic.vpar + o;
  const double *vlen = ic.vlen + o;
  for (int v = 0; v < m; v++) W[v] = 0;
  for (int e = ic.gbeg[ga]; e < ic.gbeg[ga + 1]; e++)
    W[ic.tnode[ic.tipof[ic.etax[e]]]] += (double) ic.ecnt[e];
  double root = 0;
  for (int v = m - 1; v > 0; v--) { W[vpar[v]] += W[v]; root += vlen[v] * W[v]; }
  double tot = W[0];
  Dv[0] = root;
  for (int v = 1; v < m; v++) Dv[v] = Dv[vpar[v]] + vlen[v] * (tot - 2 * W[v]);
}

static double ic_mpd_tree (int thread, int gb) {
  int o = ic.bno[ic.gbin[gb]];
  const double *Dv = ic.Db[thread] + o;
  double s = 0;
  for (int e = ic.gbeg[gb]; e < ic.gbeg[gb + 1]; e++)
    s += (double) ic.ecnt[e] * Dv[ic.tnode[ic.tipof[ic.etax[e]]]];
  return s;
}


// The draw's shuffles and null communities (tasks: the n samples, then
// the K bins).
static void *ic_draw_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = ic.x->n, r = ic.r;
  for (int task = thread_i; task < n + ic.K; task += n_threads) {
    if (task < n) {
      int k = task;
      rng_t rr;
      rng_seed(&rr, ic.seed, (uint64_t) r * n + k);
      int64_t *tc = ic.tcs[thread_i];
      int64_t  o  = ic.npos[k];
      int S = null_community(thread_i, k, &rr.pcg, &rr, 1, ic.nidx + o, tc);
      for (int s = 0; s < S; s++) ic.ncnt[o + s] = tc[s];
    }
    else {
      int b = task - n, T = ic.bpos[b + 1] - ic.bpos[b];
      const int *tx = ic.btx + ic.bpos[b];
      int *rec = ic.rec[thread_i];
      pcg32_random_t rng;
      pcg32_srandom_r(&rng, ic.seed_sh, (uint64_t) r * ic.K + b);
      for (int t = 0; t < T; t++) rec[t] = t;
      for (int t = T - 1; t > 0; t--) {
        int j = (int) pcg32_bounded(&rng, (uint32_t) (t + 1));
        int v = rec[t]; rec[t] = rec[j]; rec[j] = v;
      }
      for (int t = 0; t < T; t++) ic.tipof[tx[t]] = tx[rec[t]];
    }
  }
  return NULL;
}


// One draw (or the observed values, r < 0) for the chunk's pairs (tasks:
// the pairs' first samples).
static void *ic_pair_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  const pairs_t *pr = ic.pr;
  int obs = ic.r < 0;
  int64_t *cnt = ic.cnt[thread_i], *Fi = ic.Fi[thread_i], *Fj = ic.Fj[thread_i], *sh = ic.sh[thread_i];
  const int *bin = ic.bin;

  // Pairs are sorted by their first sample: walk the chunk's runs.
  int run = 0;
  for (int p = ic.p0; p < ic.p1; ) {
    int i = pr->pi[p], q = p;
    while (q < ic.p1 && pr->pi[q] == i) q++;
    if (run++ % n_threads != thread_i) { p = q; continue; }

    // Sample i's counts and bin totals: observed, or its null community.
    int64_t i0, i1;
    const int *itx; const int64_t *icn;
    if (obs) { i0 = ic.gbeg[ic.gpos[i]]; i1 = ic.gbeg[ic.gpos[i + 1]]; itx = ic.etax; icn = ic.ecnt; }
    else     { i0 = ic.npos[i]; i1 = ic.npos[i + 1]; itx = ic.nidx; icn = ic.ncnt; }
    for (int64_t e = i0; e < i1; e++) { cnt[itx[e]] = icn[e]; if (bin[itx[e]] >= 0) Fi[bin[itx[e]]] += icn[e]; }
    if (!ic.dm) for (int g = ic.gpos[i]; g < ic.gpos[i + 1]; g++) ic_mpd_sums(thread_i, g);

    for (int pp = p; pp < q; pp++) {
      int j = pr->pj[pp];
      int64_t Ni = (int64_t) ic.N[i], Nj = (int64_t) ic.N[j];

      // BC numerators per bin: F_bi N_j + F_bj N_i - 2 sum_shared min.
      int64_t j0, j1;
      const int *jtx; const int64_t *jcn;
      if (obs) { j0 = ic.gbeg[ic.gpos[j]]; j1 = ic.gbeg[ic.gpos[j + 1]]; jtx = ic.etax; jcn = ic.ecnt; }
      else     { j0 = ic.npos[j]; j1 = ic.npos[j + 1]; jtx = ic.nidx; jcn = ic.ncnt; }
      for (int64_t e = j0; e < j1; e++) {
        int t = jtx[e], b = bin[t];
        if (b < 0) continue;
        Fj[b] += jcn[e];
        int64_t u = cnt[t] * Nj, v = jcn[e] * Ni;
        sh[b] += u < v ? u : v;
      }

      // The slots: the union of the two samples' (observed) bins.
      int ga = ic.gpos[i], ga1 = ic.gpos[i + 1], gb = ic.gpos[j], gb1 = ic.gpos[j + 1];
      int64_t s = ic.soff[pp] - ic.s0;
      while (ga < ga1 || gb < gb1) {
        int ba = ga < ga1 ? ic.gbin[ga] : INT_MAX, bb = gb < gb1 ? ic.gbin[gb] : INT_MAX;
        int b  = ba < bb ? ba : bb;
        int ha = (ba == b), hb = (bb == b);
        double mpd = 0;
        if (ha && hb)
          mpd = (ic.dm ? ic_mpd_dm(ga, gb) : ic_mpd_tree(thread_i, gb)) / ((double) Ni * (double) Nj);
        int64_t bc = Fi[b] * Nj + Fj[b] * Ni - 2 * sh[b];
        if (obs) {
          ic.m_obs[s] = mpd; ic.b_obs[s] = bc;
          ic.m_mean[s] = ic.m_m2[s] = 0;
          ic.m_lt[s] = ic.m_gt[s] = ic.b_lt[s] = ic.b_gt[s] = 0;
          if (ic.b_sum) ic.b_sum[s] = 0;
        }
        else {
          double o = ic.m_obs[s];
          if (mpd < o) ic.m_lt[s]++; else if (mpd > o) ic.m_gt[s]++;
          double d = mpd - ic.m_mean[s];
          ic.m_mean[s] += d / (ic.r + 1);
          ic.m_m2[s]   += d * (mpd - ic.m_mean[s]);
          if (bc < ic.b_obs[s]) ic.b_lt[s]++; else if (bc > ic.b_obs[s]) ic.b_gt[s]++;
          if (ic.b_sum) ic.b_sum[s] += (double) bc / (2.0 * (double) Ni * (double) Nj);
        }
        if (ha) ga++;
        if (hb) gb++;
        s++;
      }

      for (int64_t e = j0; e < j1; e++) { int b = bin[jtx[e]]; if (b >= 0) { Fj[b] = 0; sh[b] = 0; } }
    }

    for (int64_t e = i0; e < i1; e++) { cnt[itx[e]] = 0; if (bin[itx[e]] >= 0) Fi[bin[itx[e]]] = 0; }
    p = q;
  }
  return NULL;
}


// The class of a slot: 0 homogeneous selection, 1 heterogeneous
// selection, 2 homogenizing dispersal, 3 dispersal limitation, 4 drift;
// -1 when undefined (n_draws < 2 with ses_rc).
static int ic_class (int64_t s, double *idx_mpd, double *idx_bc) {
  int n = ic.n_draws;
  int mlt = ic.m_lt[s], mgt = ic.m_gt[s], blt = ic.b_lt[s], bgt = ic.b_gt[s];
  double a, b;
  if (ic.index == 0) {
    a = (mlt >= mgt) ? (double) mlt / n : -(double) mgt / n;
    b = (blt >= bgt) ? (double) blt / n : -(double) bgt / n;
    *idx_mpd = a; *idx_bc = b;
    if (a >  ic.conf) return 1;
    if (a < -ic.conf) return 0;
    if (b >  ic.conf) return 3;
    if (b < -ic.conf) return 2;
    return 4;
  }
  double sd = n > 1 ? sqrt(ic.m_m2[s] / (n - 1)) : NA_REAL;  // icamp() asks for 2 draws or more
  double o = ic.m_obs[s], m = ic.m_mean[s];
  if (ISNAN(sd)) a = NA_REAL;  // # nocov: one draw
  else if (sd > 0) a = (o - m) / sd;
  else {
    double dev = o - m, tol = 1e-12 * (fabs(o) > fabs(m) ? fabs(o) : fabs(m));
    a = fabs(dev) <= tol ? 0 : (dev > 0 ? R_PosInf : R_NegInf);
  }
  b = 2 * ((double) blt + (double) (n - blt - bgt) / 2) / n - 1;
  *idx_mpd = a; *idx_bc = b;
  if (ISNAN(a)) return -1;  // # nocov: one draw
  if (a >  ic.nti) return 1;
  if (a < -ic.nti) return 0;
  if (b >  ic.rcut) return 3;
  if (b < -ic.rcut) return 2;
  return 4;
}


//======================================================
// R interface.
//
// counts    samples x D taxa, whole numbers.
// bin       D integers: each taxon's bin, 0 .. K - 1
//           (-1: none; only for taxa absent from every
//           sample).
// epar, echd, elen: a binary tree over tips 0 .. D - 1,
//           or NULL with dm (packed, D x D).
// pairs     NULL, or sorted 1-based positions (double).
// pgroup    one 0-based group per pair (G groups), or
//           NULL (one group).
// index     0 confidence, 1 ses_rc; nti, rc, conf.
// detail    also return every slot's values.
//
// Returns list(importance (P x 5, NA for a pair with an
// empty sample), bins ((G + 1) x K x 7: per group, then
// all pairs: sum w, sum w by class (5), and the number of
// pairs), and with detail, the slots: pair, bin, w,
// mpd_obs, mpd_mean, mpd_sd, mpd_lt, mpd_gt, mpd_index,
// bc_obs, bc_mean, bc_lt, bc_gt, bc_index, class).
//======================================================
SEXP C_icamp (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_bin,
    SEXP sexp_epar, SEXP sexp_echd, SEXP sexp_elen, SEXP sexp_dm,
    SEXP sexp_pairs, SEXP sexp_pgroup, SEXP sexp_index, SEXP sexp_cuts,
    SEXP sexp_n_draws, SEXP sexp_seed, SEXP sexp_cpus, SEXP sexp_detail ) {

  int index     = asInteger(sexp_index);
  int n_draws   = asInteger(sexp_n_draws);
  int n_threads = asInteger(sexp_cpus);
  double seed_d = asReal(sexp_seed);
  int detail    = asLogical(sexp_detail);
  int tree      = !isNull(sexp_epar);

  if (index < 0 || index > 1 || n_draws < 1 || n_threads < 1 || !R_FINITE(seed_d) ||
      XLENGTH(sexp_cuts) != 3 || detail == NA_LOGICAL)
    error("Invalid arguments to C_icamp()."); // # nocov

  csr_t x;
  read_csr(sexp_counts, sexp_margin, &x);
  int n = x.n, D = x.D;
  if (D < 1 || XLENGTH(sexp_bin) != D) error("Invalid arguments to C_icamp()."); // # nocov
  for (int e = 0; e < x.nnz; e++)
    if (x.rval[e] != floor(x.rval[e]) || x.rval[e] > 4.5e15)
      error("`counts` must be whole numbers (counts of individuals)."); // # nocov
  const int *bin = INTEGER(sexp_bin);
  int K = 0;
  for (int t = 0; t < D; t++) if (bin[t] + 1 > K) K = bin[t] + 1;
  if (tree && (XLENGTH(sexp_epar) != 2 * (R_xlen_t) D - 2 ||
               XLENGTH(sexp_echd) != XLENGTH(sexp_epar) || XLENGTH(sexp_elen) != XLENGTH(sexp_epar)))
    error("Invalid arguments to C_icamp()."); // # nocov
  if (!tree && XLENGTH(sexp_dm) != (R_xlen_t) D * (D - 1) / 2)
    error("Invalid arguments to C_icamp()."); // # nocov

  pairs_t pr;
  make_pairs(sexp_pairs, n, &pr);
  int P = pr.P;
  int G = isNull(sexp_pgroup) ? 1 : 0;
  const int *pgroup = isNull(sexp_pgroup) ? NULL : INTEGER(sexp_pgroup);
  if (pgroup) {
    if (XLENGTH(sexp_pgroup) != P) error("Invalid arguments to C_icamp()."); // # nocov
    for (int p = 0; p < P; p++) if (pgroup[p] + 1 > G) G = pgroup[p] + 1;
  }

  memset(&ic, 0, sizeof(ic));
  ic.x = &x; ic.pr = &pr; ic.bin = bin; ic.K = K; ic.D = D;
  ic.n_draws = n_draws; ic.index = index;
  ic.nti = REAL(sexp_cuts)[0]; ic.rcut = REAL(sexp_cuts)[1]; ic.conf = REAL(sexp_cuts)[2];
  ic.seed    = (uint64_t) (int64_t) seed_d;
  ic.seed_sh = ic.seed ^ (uint64_t) 0x9E3779B97F4A7C15ULL;
  ic.dm      = tree ? NULL : REAL(sexp_dm);

  ptree_t pt;
  if (tree) {
    if (D < 2 || ptree_init(&pt, D, INTEGER(sexp_epar), INTEGER(sexp_echd), REAL(sexp_elen)))
      error("Invalid arguments to C_icamp()."); // # nocov
    ic.pt = &pt;
  }

  // Totals; the entries sorted by (bin, taxon) within each sample (a
  // counting sort by bin, taxa ascending already); segments.
  ic.N    = (double *)  R_alloc(n > 0 ? n : 1, sizeof(double));
  ic.etax = (int *)     R_alloc((size_t) x.nnz + 1, sizeof(int));
  ic.ecnt = (int64_t *) R_alloc((size_t) x.nnz + 1, sizeof(int64_t));
  ic.gpos = (int *)     R_alloc((size_t) n + 1, sizeof(int));
  ic.gbin = (int *)     R_alloc((size_t) x.nnz + 1, sizeof(int));
  ic.gbeg = (int *)     R_alloc((size_t) x.nnz + 2, sizeof(int));
  ic.gtot = (int64_t *) R_alloc((size_t) x.nnz + 1, sizeof(int64_t));
  int smax = 1;
  {
    int *bc  = (int *) R_alloc((size_t) K + 1, sizeof(int));
    int *bs  = (int *) R_alloc((size_t) K + 1, sizeof(int));
    int  m = 0, ng = 0;
    for (int b = 0; b < K; b++) bc[b] = 0;
    for (int i = 0; i < n; i++) {
      double tot = 0;
      int r0 = x.rpos[i], r1 = x.rpos[i + 1];
      for (int e = r0; e < r1; e++) { tot += x.rval[e]; if (bin[x.ridx[e]] >= 0) bc[bin[x.ridx[e]]]++; }
      ic.N[i] = tot;
      if (r1 - r0 > smax) smax = r1 - r0;
      // Offsets per bin, in bin order (only the bins present).
      ic.gpos[i] = ng;
      int start = m;
      for (int e = r0; e < r1; e++) {   // mark bins present, in order
        int b = bin[x.ridx[e]];
        if (b >= 0 && bc[b] > 0) { bs[b] = -1; }
      }
      // Bins in increasing order: scan the sample's bins, sorted.
      int nb = 0;
      int *list = (int *) ic.gbin + ng;   // reuse as scratch for the bins' ids
      for (int e = r0; e < r1; e++) {
        int b = bin[x.ridx[e]];
        if (b >= 0 && bs[b] == -1) { bs[b] = -2; list[nb++] = b; }
      }
      R_isort(list, nb);
      for (int g = 0; g < nb; g++) {
        int b = list[g];
        bs[b] = start;           // where bin b's entries start
        ic.gbeg[ng + g] = start;
        ic.gtot[ng + g] = 0;
        start += bc[b];
      }
      for (int e = r0; e < r1; e++) {
        int b = bin[x.ridx[e]];
        if (b < 0) continue;
        int at = bs[b]++;
        ic.etax[at] = x.ridx[e];
        ic.ecnt[at] = (int64_t) x.rval[e];
      }
      for (int g = 0; g < nb; g++) {
        int b = list[g];
        ic.gtot[ng + g] = 0;
        for (int e = ic.gbeg[ng + g]; e < ic.gbeg[ng + g] + bc[b]; e++) ic.gtot[ng + g] += ic.ecnt[e];
        bc[b] = 0;
      }
      m   = start;
      ng += nb;
    }
    ic.gpos[n] = ng;
    ic.gbeg[ng] = m;
  }

  // The bins' taxa.
  ic.bpos = (int *) R_alloc((size_t) K + 1, sizeof(int));
  ic.btx  = (int *) R_alloc((size_t) D + 1, sizeof(int));
  {
    for (int b = 0; b <= K; b++) ic.bpos[b] = 0;
    for (int t = 0; t < D; t++) if (bin[t] >= 0) ic.bpos[bin[t] + 1]++;
    for (int b = 0; b < K; b++) ic.bpos[b + 1] += ic.bpos[b];
    int *fill = (int *) R_alloc((size_t) K + 1, sizeof(int));
    memcpy(fill, ic.bpos, (size_t) K * sizeof(int));
    for (int t = 0; t < D; t++) if (bin[t] >= 0) ic.btx[fill[bin[t]]++] = t;
  }
  int bmax = 1;
  for (int b = 0; b < K; b++) if (ic.bpos[b + 1] - ic.bpos[b] > bmax) bmax = ic.bpos[b + 1] - ic.bpos[b];

  // The bins' subtrees: the virtual tree of each bin's tips.
  ic.bno = (int *) R_alloc((size_t) K + 1, sizeof(int));
  ic.bno[0] = 0;
  if (tree) {
    for (int b = 0; b < K; b++) {
      int T = ic.bpos[b + 1] - ic.bpos[b];
      ic.bno[b + 1] = ic.bno[b] + (T > 1 ? 2 * T - 1 : 1);
    }
    ic.vpar  = (int *)    R_alloc((size_t) ic.bno[K] + 1, sizeof(int));
    ic.vlen  = (double *) R_alloc((size_t) ic.bno[K] + 1, sizeof(double));
    ic.tnode = (int *)    R_alloc(D, sizeof(int));
    ptree_ws_t ws;
    ptree_ws_init(&ws, bmax);
    double *slot = (double *) R_alloc(bmax, sizeof(double));
    for (int t = 0; t < bmax; t++) slot[t] = t + 1;
    for (int b = 0; b < K; b++) {
      int T = ic.bpos[b + 1] - ic.bpos[b], o = ic.bno[b];
      const int *tx = ic.btx + ic.bpos[b];
      // Each tip's slot + 1 as its "weight", to find its node (ws.w).
      int m = ptree_vtree(&pt, &ws, T, tx, slot);
      if (m > ic.bno[b + 1] - o) error("Invalid arguments to C_icamp()."); // # nocov
      for (int v = 0; v < m; v++) {
        ic.vpar[o + v] = ws.par[v];
        ic.vlen[o + v] = v > 0 ? ws.len[v] : 0;
        int u = (int) ws.w[v];
        if (u > 0) ic.tnode[tx[u - 1]] = v;
      }
      for (int v = m; v < ic.bno[b + 1] - o; v++) { ic.vpar[o + v] = 0; ic.vlen[o + v] = 0; }  // unused
    }
  }
  else for (int b = 0; b < K; b++) ic.bno[b + 1] = 0;

  // Slots per pair.
  ic.soff = (int64_t *) R_alloc((size_t) P + 1, sizeof(int64_t));
  ic.soff[0] = 0;
  for (int p = 0; p < P; p++) {
    int i = pr.pi[p], j = pr.pj[p];
    int ga = ic.gpos[i], ga1 = ic.gpos[i + 1], gb = ic.gpos[j], gb1 = ic.gpos[j + 1], c = 0;
    while (ga < ga1 || gb < gb1) {
      int ba = ga < ga1 ? ic.gbin[ga] : INT_MAX, bb = gb < gb1 ? ic.gbin[gb] : INT_MAX;
      if (ba <= bb) ga++;
      if (bb <= ba) gb++;
      c++;
    }
    ic.soff[p + 1] = ic.soff[p] + c;
  }
  int64_t S_tot = ic.soff[P];

  // Null model state (as C_raup_crick's).
  memset(&rc, 0, sizeof(rc));
  rc.x = &x; rc.urn = x.nnz;
  rc.Si  = (int *)     R_alloc(n > 0 ? n : 1, sizeof(int));
  rc.Ni  = (int64_t *) R_alloc(n > 0 ? n : 1, sizeof(int64_t));
  rc.occ = (int *)     R_alloc(D, sizeof(int));
  rc.ma  = (double *)  R_alloc(D, sizeof(double));
  for (int f = 0; f < D; f++) { rc.occ[f] = 0; rc.ma[f] = 0; }
  for (int i = 0; i < n; i++) {
    rc.Ni[i] = (int64_t) ic.N[i];
    rc.Si[i] = x.rpos[i + 1] - x.rpos[i];
    for (int e = x.rpos[i]; e < x.rpos[i + 1]; e++) {
      rc.occ[x.ridx[e]]++;
      rc.ma[x.ridx[e]] += x.rval[e] / ic.N[i];
    }
  }
  ic.npos = (int64_t *) R_alloc((size_t) n + 1, sizeof(int64_t));
  ic.npos[0] = 0;
  for (int i = 0; i < n; i++) ic.npos[i + 1] = ic.npos[i] + rc.Si[i];
  ic.nidx  = (int *)     R_alloc((size_t) x.nnz + 1, sizeof(int));
  ic.ncnt  = (int64_t *) R_alloc((size_t) x.nnz + 1, sizeof(int64_t));
  ic.tipof = (int *)     R_alloc(D, sizeof(int));
  for (int t = 0; t < D; t++) ic.tipof[t] = t;

  // Threads and their scratch.
  double work = (double) n * smax * 30.0 + (double) S_tot * 20.0 + (double) x.nnz * 4.0 * (n > 1 ? n - 1 : 1);
  int nt = threads_for(n_threads, work, 2e5);
  if (nt < 1) nt = 1;
  rc.drawn = (int **)      R_alloc(nt, sizeof(int *));
  rc.fen   = (int64_t **)  R_alloc(nt, sizeof(int64_t *));
  rc.tp    = (double **)   R_alloc(nt, sizeof(double *));
  rc.al    = (int **)      R_alloc(nt, sizeof(int *));
  rc.thr   = (uint64_t **) R_alloc(nt, sizeof(uint64_t *));
  ic.rec   = (int **)      R_alloc(nt, sizeof(int *));
  ic.tcs   = (int64_t **)  R_alloc(nt, sizeof(int64_t *));
  ic.cnt   = (int64_t **)  R_alloc(nt, sizeof(int64_t *));
  ic.Fi    = (int64_t **)  R_alloc(nt, sizeof(int64_t *));
  ic.Fj    = (int64_t **)  R_alloc(nt, sizeof(int64_t *));
  ic.sh    = (int64_t **)  R_alloc(nt, sizeof(int64_t *));
  ic.Wb    = (double **)   R_alloc(nt, sizeof(double *));
  ic.Db    = (double **)   R_alloc(nt, sizeof(double *));
  for (int t = 0; t < nt; t++) {
    rc.drawn[t] = (int *)     R_alloc(2 * (size_t) D, sizeof(int));
    memset(rc.drawn[t], 0, 2 * (size_t) D * sizeof(int));
    rc.fen[t]   = (int64_t *) R_alloc((size_t) D + 1, sizeof(int64_t));
    memset(rc.fen[t], 0, ((size_t) D + 1) * sizeof(int64_t));
    for (int f = 0; f < D; f++) fen_add(rc.fen[t], D, f, rc.occ[f]);
    rc.tp[t]  = (double *)   R_alloc(D, sizeof(double));
    rc.al[t]  = (int *)      R_alloc(3 * (size_t) D, sizeof(int));
    rc.thr[t] = (uint64_t *) R_alloc(D, sizeof(uint64_t));
    ic.rec[t] = (int *)      R_alloc(bmax, sizeof(int));
    ic.tcs[t] = (int64_t *)  R_alloc(2 * (size_t) smax + D + 1, sizeof(int64_t));
    ic.cnt[t] = (int64_t *)  R_alloc(D, sizeof(int64_t));
    memset(ic.cnt[t], 0, (size_t) D * sizeof(int64_t));
    ic.Fi[t] = (int64_t *) R_alloc((size_t) K + 1, sizeof(int64_t));
    ic.Fj[t] = (int64_t *) R_alloc((size_t) K + 1, sizeof(int64_t));
    ic.sh[t] = (int64_t *) R_alloc((size_t) K + 1, sizeof(int64_t));
    memset(ic.Fi[t], 0, ((size_t) K + 1) * sizeof(int64_t));
    memset(ic.Fj[t], 0, ((size_t) K + 1) * sizeof(int64_t));
    memset(ic.sh[t], 0, ((size_t) K + 1) * sizeof(int64_t));
    ic.Wb[t] = ic.Db[t] = NULL;
    if (tree) {
      ic.Wb[t] = (double *) R_alloc((size_t) ic.bno[K] + 1, sizeof(double));
      ic.Db[t] = (double *) R_alloc((size_t) ic.bno[K] + 1, sizeof(double));
    }
  }

  // Results.
  SEXP s_imp = PROTECT(allocMatrix(REALSXP, P > 0 ? P : 0, IC_NPROC));
  double *imp = REAL(s_imp);
  for (R_xlen_t a = 0; a < (R_xlen_t) P * IC_NPROC; a++) imp[a] = 0;
  int GA = G + 1;
  SEXP s_bins = PROTECT(alloc3DArray(REALSXP, GA, K > 0 ? K : 1, 7));
  double *bsum = REAL(s_bins);
  for (R_xlen_t a = 0; a < (R_xlen_t) GA * (K > 0 ? K : 1) * 7; a++) bsum[a] = 0;
  #define BS(g, b, c) bsum[(size_t) (g) + (size_t) GA * ((size_t) (b) + (size_t) (K > 0 ? K : 1) * (c))]

  int64_t ND = detail ? S_tot : 0;
  #define IC_NDET 15
  SEXP s_det = PROTECT(allocVector(VECSXP, IC_NDET));
  const char *dnames[] = {
    "pair", "bin", "w", "mpd_obs", "mpd_mean", "mpd_sd", "mpd_lt", "mpd_gt", "mpd_index",
    "bc_obs", "bc_mean", "bc_lt", "bc_gt", "bc_index", "class" };
  const int dint[] = { 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 1, 0, 1 };
  SEXP s_dnm = PROTECT(allocVector(STRSXP, IC_NDET));
  for (int c = 0; c < IC_NDET; c++) {
    SET_STRING_ELT(s_dnm, c, mkChar(dnames[c]));
    SET_VECTOR_ELT(s_det, c, allocVector(dint[c] ? INTSXP : REALSXP, ND));
  }
  setAttrib(s_det, R_NamesSymbol, s_dnm);

  // Chunks of pairs, each with at most `cap_s` slots (512 MB of
  // accumulators at 56 bytes a slot); a pair with more is a chunk of its
  // own.
  int64_t cap_s = (int64_t) 512 * 1024 * 1024 / 56;
  int64_t alloc_s = 0;
  for (int p0 = 0; p0 < P; ) {
    int p1 = p0 + 1;
    while (p1 < P && ic.soff[p1 + 1] - ic.soff[p0] <= cap_s) p1++;
    int64_t ns = ic.soff[p1] - ic.soff[p0];
    if (ns > alloc_s) {
      alloc_s = ns;
      ic.m_obs  = (double *)  R_alloc((size_t) ns + 1, sizeof(double));
      ic.m_mean = (double *)  R_alloc((size_t) ns + 1, sizeof(double));
      ic.m_m2   = (double *)  R_alloc((size_t) ns + 1, sizeof(double));
      ic.m_lt   = (int *)     R_alloc((size_t) ns + 1, sizeof(int));
      ic.m_gt   = (int *)     R_alloc((size_t) ns + 1, sizeof(int));
      ic.b_lt   = (int *)     R_alloc((size_t) ns + 1, sizeof(int));
      ic.b_gt   = (int *)     R_alloc((size_t) ns + 1, sizeof(int));
      ic.b_obs  = (int64_t *) R_alloc((size_t) ns + 1, sizeof(int64_t));
      ic.b_sum  = detail ? (double *) R_alloc((size_t) ns + 1, sizeof(double)) : NULL;
    }
    ic.p0 = p0; ic.p1 = p1; ic.s0 = ic.soff[p0];

    // Observed, then the draws.
    for (int t = 0; t < D; t++) ic.tipof[t] = t;
    ic.r = -1;
    run_parallel(ic_pair_worker, nt, nt > 1 ? 1000 : 1);
    for (int r = 0; r < n_draws; r++) {
      ic.r = r;
      run_parallel(ic_draw_worker, nt, nt > 1 ? 1000 : 1);
      run_parallel(ic_pair_worker, nt, nt > 1 ? 1000 : 1);
      if (user_interrupted()) {       // # nocov start: needs a user interrupt
        memset(&ic, 0, sizeof(ic)); memset(&rc, 0, sizeof(rc));
        UNPROTECT(4);
        error("Interrupted.");
      }                               // # nocov end
    }

    // Classify and weight, in pair order.
    for (int p = p0; p < p1; p++) {
      int i = pr.pi[p], j = pr.pj[p];
      if (ic.N[i] <= 0 || ic.N[j] <= 0) {
        for (int c = 0; c < IC_NPROC; c++) imp[p + (size_t) P * c] = NA_REAL;
        continue;
      }
      int g = pgroup ? pgroup[p] : 0;
      BS(g, 0, 6) += 1; BS(G, 0, 6) += 1;   // pairs per group (bin 0's slot)
      int ga = ic.gpos[i], ga1 = ic.gpos[i + 1], gb = ic.gpos[j], gb1 = ic.gpos[j + 1];
      int64_t s = ic.soff[p];
      int undefined = 0;
      while (ga < ga1 || gb < gb1) {
        int ba = ga < ga1 ? ic.gbin[ga] : INT_MAX, bb = gb < gb1 ? ic.gbin[gb] : INT_MAX;
        int b  = ba < bb ? ba : bb;
        double fa = (ba == b) ? (double) ic.gtot[ga] / ic.N[i] : 0;
        double fb = (bb == b) ? (double) ic.gtot[gb] / ic.N[j] : 0;
        double w  = (fa + fb) / 2;
        double xm, xb;
        int cl = ic_class(s - ic.s0, &xm, &xb);
        if (cl < 0) undefined = 1;  // # nocov: one draw
        else {
          imp[p + (size_t) P * cl] += w;
          BS(g, b, 0) += w;  BS(g, b, 1 + cl) += w;
          BS(G, b, 0) += w;  BS(G, b, 1 + cl) += w;
        }
        if (detail) {
          INTEGER(VECTOR_ELT(s_det, 0))[s] = p + 1;
          INTEGER(VECTOR_ELT(s_det, 1))[s] = b + 1;
          REAL(VECTOR_ELT(s_det, 2))[s] = w;
          REAL(VECTOR_ELT(s_det, 3))[s] = ic.m_obs[s - ic.s0];
          REAL(VECTOR_ELT(s_det, 4))[s] = ic.m_mean[s - ic.s0];
          REAL(VECTOR_ELT(s_det, 5))[s] = n_draws > 1 ? sqrt(ic.m_m2[s - ic.s0] / (n_draws - 1)) : NA_REAL;
          INTEGER(VECTOR_ELT(s_det, 6))[s] = ic.m_lt[s - ic.s0];
          INTEGER(VECTOR_ELT(s_det, 7))[s] = ic.m_gt[s - ic.s0];
          REAL(VECTOR_ELT(s_det, 8))[s] = xm;
          REAL(VECTOR_ELT(s_det, 9))[s] = (double) ic.b_obs[s - ic.s0] / (2 * ic.N[i] * ic.N[j]);
          REAL(VECTOR_ELT(s_det, 10))[s] = ic.b_sum[s - ic.s0] / n_draws;
          INTEGER(VECTOR_ELT(s_det, 11))[s] = ic.b_lt[s - ic.s0];
          INTEGER(VECTOR_ELT(s_det, 12))[s] = ic.b_gt[s - ic.s0];
          REAL(VECTOR_ELT(s_det, 13))[s] = xb;
          INTEGER(VECTOR_ELT(s_det, 14))[s] = cl < 0 ? NA_INTEGER : cl + 1;
        }
        if (ba == b) ga++;
        if (bb == b) gb++;
        s++;
      }
      if (undefined) for (int c = 0; c < IC_NPROC; c++) imp[p + (size_t) P * c] = NA_REAL;  // # nocov
    }
    p0 = p1;
  }

  const char *names[] = { "importance", "bins", "detail", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(result, 0, s_imp);
  SET_VECTOR_ELT(result, 1, s_bins);
  SET_VECTOR_ELT(result, 2, detail ? s_det : R_NilValue);
  memset(&ic, 0, sizeof(ic));
  memset(&rc, 0, sizeof(rc));
  UNPROTECT(5);
  return result;
}

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Phylogenetic community structure: MPD and MNTD (Webb 2000; Webb et al.
// 2002), observed and against null models (NRI / NTI), for mpd(), mntd(),
// weighted_mpd(), weighted_mntd(), mpd_ses() and mntd_ses().
//
// The independent and trial swaps use null_swap_attempt() in null_models.c
// (adapted from phylocom; its notice is there).
//
//
// Distances on a tree, without a tips x tips matrix
// --------------------------------------------------
// ptree_init() numbers the nodes in preorder and keeps each node's depth
// (distance from the root) and subtree size. With the tips in preorder,
// u_0 .. u_{T-1}, the lowest common ancestor (LCA) of u_k and u_{k+1} is the
// parent of the node that follows u_k in preorder; the LCA of u_i and u_j
// (i < j) is the one of LCA(u_k, u_{k+1}), i <= k < j, nearest the root,
// i.e. with the smallest preorder number: a range minimum, answered in O(1)
// from a sparse table (Bender & Farach-Colton 2000).
//
// For one sample, ptree_vtree() sorts its S tips into preorder and adds the
// LCAs of neighbours: the "virtual tree" of at most 2S - 1 nodes, whose
// edges are paths of the tree with lengths = depth differences. On it:
//
//   MPD:  sum over edges of L_e w_e (W - w_e), with w_e the weight below
//         the edge and W the total, is the sum over unordered pairs of
//         w_i w_j d_ij. Unweighted (w = 1): divided by S(S - 1)/2.
//         Weighted: 2 x that / W^2, i.e. over all ordered pairs, i = j
//         included (phylocom's and picante's denominator).
//   MNTD: each tip's distance to the nearest other tip, from the nearest
//         below each node (best two, from different children) and then the
//         nearest outside each node, top-down.
//
// Each costs O(S log S), for the sort. With `taxa_dm` instead of a tree,
// the S x S distances are read from the packed triangle: O(S^2).
//
//
// Null models (null_model; picante's ses.mpd() names)
// ---------------------------------------------------
// Each draw r = 0 .. n_draws - 1 uses PCG streams of its own, so draws can
// run on any thread and give the same values:
//
//   taxa_labels       stream r: the features go to D distinct tips drawn
//                     at random from all T tips (the labels shuffled).
//   richness          stream r n + i for sample i: its S values go to S
//                     distinct features drawn from all D, in random order.
//   frequency         stream r: each feature's values go to that many
//                     distinct samples, drawn from all n.
//   sample_pool       as richness, from the P features present in a sample.
//   phylogeny_pool    as richness, from all T tips.
//   independent_swap  stream r: n_swaps successful checkerboard swaps.
//   trial_swap        stream r: n_swaps attempted swaps.
//
// Draws of "ordered k of N without replacement" are partial Fisher-Yates
// shuffles of a per-thread identity array, undone afterwards (O(k)).
// Swaps start each draw from the observed table (independent chains). The
// values stay with their feature, as in phylocom and picante.
//
// Per sample, the draws' values are summed in draw order (Welford) after
// each batch of draws, so results are the same for any number of threads.
//
//
// Exact moments (null_model = 'exact', MPD only)
// -----------------------------------------------
// For S tips drawn at random without replacement from all T (the
// phylogeny_pool and, per sample, taxa_labels distribution), with the
// sample's abundances x_1 .. x_S following its taxa: MPD = Z / c with
//   Z = sum_{i != j} a_ij d(t_i, t_j),  a_ij = 1 (c = S(S - 1)) or
//   a_ij = x_i x_j (c = W^2).
// With distances centred on their mean mu over pairs of distinct tips,
//   P2 = sum_{a != b} (d_ab - mu)^2,  r_a = sum_b (d_ab - mu) (b != a),
//   R2 = sum_a r_a^2,
// and the falling factorials (T)_k:
//   E[Z]   = mu sum a_ij
//   Var[Z] = A2 P2 / (T)_2 + A1 (R2 - P2) / (T)_3 + A0 (2 P2 - 4 R2) / (T)_4
// where A2 = 2 sum a_ij^2, A1 = 4 (sum_i rho_i^2 - sum a_ij^2) with
// rho_i = sum_j a_ij, and A0 = (sum a_ij)^2 - A2 - A1: the pairs of
// ordered pairs of sample positions sharing two, one or no positions. On a
// tree, sum_{a<b} d_ab, every r_a and sum_{a<b} d_ab^2 take one or two
// passes over the edges.
//
// Bender, M. A., & Farach-Colton, M. (2000). The LCA problem revisited.
// LATIN 2000, LNCS 1776, 88-94.

#include "mieco_core.h"
#include "phylo_structure.h"

#define STOP(...) do { free_all(); mi_error(__VA_ARGS__); } while (0)



//======================================================
// The tree.
//======================================================

// Builds `pt` from the edges of a binary tree whose tips are 0 .. T - 1
// and internal nodes T .. 2T - 2 (philr_tree()'s numbering; any root).
// Memory is mi_alloc()'d. Returns 0, or 1 if the edges aren't such a tree.
int ptree_init (ptree_t *pt, int T, const int *epar, const int *echd,
                const double *elen) {

  int N = 2 * T - 1, E = N - 1;
  pt->T = T;
  pt->N = N;

  int    *par   = (int *)    mi_alloc(N, sizeof(int));
  double *blen  = (double *) mi_alloc(N, sizeof(double));
  int    *ch1   = (int *)    mi_alloc(N, sizeof(int));
  int    *ch2   = (int *)    mi_alloc(N, sizeof(int));
  for (int v = 0; v < N; v++) { par[v] = -1; ch1[v] = ch2[v] = -1; blen[v] = 0; }

  for (int e = 0; e < E; e++) {
    int p = epar[e], c = echd[e];
    if (p < T || p >= N || c < 0 || c >= N || c == p || par[c] >= 0) return 1;
    par[c]  = p;
    blen[c] = elen[e];
    if      (ch1[p] < 0) ch1[p] = c;
    else if (ch2[p] < 0) ch2[p] = c;
    else return 1;  // # nocov: philr_tree() gives a binary tree
  }

  int root = -1;
  for (int v = 0; v < N; v++)
    if (par[v] < 0) { if (root >= 0) return 1; root = v; }
  if (root < 0) return 1;

  // Preorder, first child first.
  int    *pre    = (int *)    mi_alloc(N, sizeof(int));
  int    *at     = (int *)    mi_alloc(N, sizeof(int));
  int    *stack  = (int *)    mi_alloc(N, sizeof(int));
  int     top    = 0, k = 0;
  stack[top++] = root;
  while (top > 0) {
    int v = stack[--top];
    if (k >= N) return 1;
    pre[v]  = k;
    at[k++] = v;
    if (v >= T) {
      if (ch1[v] < 0 || ch2[v] < 0) return 1;
      stack[top++] = ch2[v];
      stack[top++] = ch1[v];
    }
  }
  if (k != N) return 1;

  double *dep  = (double *) mi_alloc(N, sizeof(double)); // by preorder number
  int    *size = (int *)    mi_alloc(N, sizeof(int));    // by preorder number
  int    *ppar = (int *)    mi_alloc(N, sizeof(int));    // by preorder number
  double *plen = (double *) mi_alloc(N, sizeof(double)); // by preorder number
  int    *ptip = (int *)    mi_alloc(N, sizeof(int));    // tip id, or -1
  int    *tpos = (int *)    mi_alloc(T, sizeof(int));    // tip id -> rank among tips
  int    *tpre = (int *)    mi_alloc(T, sizeof(int));    // rank -> preorder number

  for (int q = 0; q < N; q++) {
    int v   = at[q];
    ppar[q] = par[v] < 0 ? -1 : pre[par[v]];
    plen[q] = blen[v];
    dep[q]  = ppar[q] < 0 ? 0 : dep[ppar[q]] + plen[q];
    size[q] = 1;
    ptip[q] = v < T ? v : -1;
  }
  for (int q = N - 1; q > 0; q--) size[ppar[q]] += size[q];

  int t = 0;
  for (int q = 0; q < N; q++)
    if (ptip[q] >= 0) { tpos[ptip[q]] = t; tpre[t++] = q; }

  // LCA of neighbouring tips, and the sparse table of range minima.
  int M = T - 1, levels = 1;
  while ((1 << levels) <= M) levels++;
  int *rmq = (int *) mi_alloc((size_t) levels * (M > 0 ? M : 1), sizeof(int));
  for (int j = 0; j < M; j++) rmq[j] = ppar[tpre[j] + 1];
  for (int l = 1; l < levels; l++) {
    int h = 1 << (l - 1);
    int *a = rmq + (size_t) (l - 1) * M, *b = rmq + (size_t) l * M;
    for (int j = 0; j + 2 * h <= M; j++) b[j] = a[j] < a[j + h] ? a[j] : a[j + h];
  }

  pt->dep = dep; pt->size = size; pt->par = ppar; pt->len = plen;
  pt->tip = ptip; pt->tpos = tpos; pt->tpre = tpre;
  int *lg = (int *) mi_alloc((size_t) T + 1, sizeof(int));
  lg[0] = lg[1] = 0;
  for (int j = 2; j <= T; j++) lg[j] = lg[j / 2] + 1;

  pt->rmq = rmq; pt->levels = levels; pt->lg = lg;
  return 0;
}


// Preorder number of the LCA of the tips ranked a < b among the tips.
static inline int ptree_lca (const ptree_t *pt, int a, int b) {
  int M = pt->T - 1, l = pt->lg[b - a];
  const int *r = pt->rmq + (size_t) l * M;
  int x = r[a], y = r[b - (1 << l)];
  return x < y ? x : y;
}


// The patristic distance between tips a and b (tip ids, a != b): the path
// lengths from each up to their LCA.
double ptree_dist (const ptree_t *pt, int a, int b) {
  int ra = pt->tpos[a], rb = pt->tpos[b];
  int q  = (ra < rb) ? ptree_lca(pt, ra, rb) : ptree_lca(pt, rb, ra);
  return (pt->dep[pt->tpre[ra]] - pt->dep[q]) + (pt->dep[pt->tpre[rb]] - pt->dep[q]);
}


//======================================================
// Per-thread workspace for one sample's virtual tree.
//======================================================

void ptree_ws_init (ptree_ws_t *ws, int cap) {
  int m = 2 * cap + 1;
  ws->cap  = cap;
  ws->key  = (int *)    mi_alloc(m, sizeof(int));
  ws->kw   = (double *) mi_alloc(m, sizeof(double));
  ws->node = (int *)    mi_alloc(m, sizeof(int));
  ws->par  = (int *)    mi_alloc(m, sizeof(int));
  ws->len  = (double *) mi_alloc(m, sizeof(double));
  ws->w    = (double *) mi_alloc(m, sizeof(double));
  ws->b1   = (double *) mi_alloc(m, sizeof(double));
  ws->b2   = (double *) mi_alloc(m, sizeof(double));
  ws->c1   = (int *)    mi_alloc(m, sizeof(int));
  ws->stk  = (int *)    mi_alloc(m, sizeof(int));
  ws->leaf = (int *)    mi_alloc(m, sizeof(int));
  ws->tq   = (int *)    mi_alloc(m, sizeof(int));
  ws->tp   = (int *)    mi_alloc(m, sizeof(int));
  ws->tpo  = (int *)    mi_alloc(m, sizeof(int));
  ws->tw   = (double *) mi_alloc(m, sizeof(double));
}


// Sorts (key, weight) pairs by key, keys in 0 .. 2^31 - 1: insertion sort
// for a few, else LSD radix sort on 8-bit digits (as many as the largest
// key needs), through the buffers tk and tw.
static void sort_kw (int *k, double *w, int n, int *tk, double *tw) {
  if (n < 48) {
    for (int i = 1; i < n; i++) {
      int kk = k[i]; double ww = w[i]; int j = i - 1;
      while (j >= 0 && k[j] > kk) { k[j + 1] = k[j]; w[j + 1] = w[j]; j--; }
      k[j + 1] = kk; w[j + 1] = ww;
    }
    return;
  }
  int mx = 0;
  for (int i = 0; i < n; i++) if (k[i] > mx) mx = k[i];
  int *sk = k, *dk = tk; double *sw = w, *dw = tw;
  for (int shift = 0; shift < 32 && (mx >> shift) > 0; shift += 8) {
    int cnt[257];
    memset(cnt, 0, sizeof(cnt));
    for (int i = 0; i < n; i++) cnt[((sk[i] >> shift) & 255) + 1]++;
    for (int d = 0; d < 256; d++) cnt[d + 1] += cnt[d];
    for (int i = 0; i < n; i++) {
      int q = cnt[(sk[i] >> shift) & 255]++;
      dk[q] = sk[i]; dw[q] = sw[i];
    }
    int *t = sk; sk = dk; dk = t;
    double *u = sw; sw = dw; dw = u;
  }
  if (sk != k) {
    memcpy(k, sk, (size_t) n * sizeof(int));
    memcpy(w, sw, (size_t) n * sizeof(double));
  }
}


// The virtual tree of the S tips `tips` (distinct tip ids) with weights
// `wt` (NULL: 1 each). On return, its m nodes are numbered 0 .. m - 1 with
// every parent before its children (node 0 is the root): ws->node (their
// preorder numbers in the tree), ws->par (parent's number; -1 for the
// root), ws->len (edge length to the parent), ws->w (the tips' weights; 0
// at the other nodes), and ws->leaf[0 .. S - 1] (the tips' numbers).
// Returns m (at most 2S - 1).
//
// Built with a stack holding the path from the root to the latest tip
// (tips in preorder): each new tip's LCA with the previous one is where
// the path branches. Nodes leave the stack after all their descendants,
// so the order they leave in is a postorder, reversed for the numbering.
int ptree_vtree (const ptree_t *pt, ptree_ws_t *ws, int S,
                 const int *tips, const double *wt) {

  int    *key = ws->key, *stk = ws->stk;
  int    *tq  = ws->tq, *tp = ws->tp, *tpo = ws->tpo;
  double *kw  = ws->kw, *tw = ws->tw;

  for (int i = 0; i < S; i++) { key[i] = pt->tpos[tips[i]]; kw[i] = wt ? wt[i] : 1; }
  sort_kw(key, kw, S, tp, tw);

  // Temporary ids in order of creation: tq (preorder number), tw
  // (weight), tp (parent's id); tpo lists ids as they leave the stack.
  int m = 0, top = 0, np = 0;
  #define LEAVE(x, y) do { tp[x] = (y); tpo[np++] = (x); } while (0)

  tq[m] = pt->tpre[key[0]]; tw[m] = kw[0]; stk[top++] = m++;
  for (int k = 1; k < S; k++) {
    int lq = ptree_lca(pt, key[k - 1], key[k]);
    while (top >= 2 && tq[stk[top - 2]] >= lq) {
      LEAVE(stk[top - 1], stk[top - 2]);
      top--;
    }
    if (tq[stk[top - 1]] != lq) {
      tq[m] = lq; tw[m] = 0;
      LEAVE(stk[top - 1], m);
      stk[top - 1] = m++;
    }
    tq[m] = pt->tpre[key[k]]; tw[m] = kw[k]; stk[top++] = m++;
  }
  while (top >= 2) { LEAVE(stk[top - 1], stk[top - 2]); top--; }
  tp[stk[0]] = -1;
  tpo[np++]  = stk[0];
  #undef LEAVE

  // Renumber: the j-th to leave is m - 1 - j.
  int *nw = stk; // free now; at least m long
  for (int j = 0; j < m; j++) nw[tpo[j]] = m - 1 - j;
  int t = 0;
  for (int j = m - 1; j >= 0; j--) {
    int x = tpo[j], i = m - 1 - j, q = tq[x];
    ws->node[i] = q;
    ws->par[i]  = tp[x] < 0 ? -1 : nw[tp[x]];
    ws->len[i]  = tp[x] < 0 ? 0 : pt->dep[q] - pt->dep[tq[tp[x]]];
    ws->w[i]    = tw[x];
    if (pt->tip[q] >= 0) ws->leaf[t++] = i;
  }
  return m;
}


// Sum over unordered pairs of tips of w_i w_j d_ij, on the virtual tree
// (whose ws->w is overwritten with the weights below each node).
double ptree_pair_sum (ptree_ws_t *ws, int m) {
  double W = 0;
  for (int i = 0; i < m; i++) W += ws->w[i];
  for (int i = m - 1; i > 0; i--) ws->w[ws->par[i]] += ws->w[i];
  double s = 0;
  for (int i = 1; i < m; i++) s += ws->len[i] * ws->w[i] * (W - ws->w[i]);
  return s;
}


//======================================================
// Shared state for the worker threads.
//======================================================
typedef struct {
  // Table (observed), samples x features, CSR.
  int     n, D, T, nnz;
  const int    *rpos, *ridx;
  const double *rval;
  // Table by feature (CSC), for `frequency`.
  const int    *cpos, *cidx;
  const double *cval;
  // Supplied null tables: R tables of n rows each, CSR.
  const int    *spos, *sidx;
  const double *sval;
  int     smax;
  // Distances.
  const ptree_t *pt;       // tree, or NULL
  const double  *dm;       // packed T x T triangle, or NULL
  // Settings.
  int     stat, weighted, model, n_swaps, cap;
  uint64_t seed;
  const int *pool; int P;  // sample_pool's features
  int     nested;          // swaps: no checkerboard exists
  // Batch.
  int     r0, nb;          // draws r0 .. r0 + nb - 1
  double *vals;            // nb x n
  // Per-thread scratch.
  ptree_ws_t *ws;
  int    **arr;            // identity arrays (length max(T, n))
  int    **rec;            // undo records / drawn indices
  int    **tips;  double **tw;
  int    **npos;  int **nidx; double **nval;   // frequency's null table
  int    **smap;  int **sfeat; double **sval2; // swaps
} ps_ctx_t;

static ps_ctx_t ps;


//======================================================
// MPD or MNTD of one community.
//======================================================
static double score (int thread, int S, const int *tips, const double *w) {

  if (S < 2) return MI_NA_REAL;
  int weighted = ps.weighted;

  if (ps.pt) {
    ptree_ws_t *ws = ps.ws + thread;
    int m = ptree_vtree(ps.pt, ws, S, tips, weighted ? w : NULL);

    if (ps.stat == 0) {
      double W = 0;
      for (int i = 0; i < m; i++) W += ws->w[i];
      double s = ptree_pair_sum(ws, m);
      return weighted ? 2 * s / (W * W) : s / ((double) S * (S - 1) / 2);
    }

    // MNTD: nearest tip below each node (best two, from different
    // children), then nearest outside each node, top-down.
    double *b1 = ws->b1, *b2 = ws->b2, *len = ws->len;
    int    *c1 = ws->c1, *par = ws->par;
    for (int i = 0; i < m; i++) { b1[i] = b2[i] = INFINITY; c1[i] = -1; }
    for (int t = 0; t < S; t++) b1[ws->leaf[t]] = 0;
    for (int i = m - 1; i > 0; i--) {
      double c = b1[i] + len[i];
      int    p = par[i];
      if      (c < b1[p]) { b2[p] = b1[p]; b1[p] = c; c1[p] = i; }
      else if (c < b2[p])   b2[p] = c;
    }
    // Nearest outside each node, into ws->kw (free after
    // ptree_vtree(), and at least m long).
    double *up = ws->kw;
    up[0] = INFINITY;
    for (int i = 1; i < m; i++) {
      int    p   = par[i];
      double sib = c1[p] == i ? b2[p] : b1[p];
      double u   = up[p] < sib ? up[p] : sib;
      up[i] = len[i] + u;
    }
    double s = 0, W = 0;
    for (int t = 0; t < S; t++) {
      int    i = ws->leaf[t];
      double x = weighted ? ws->w[i] : 1;
      s += x * up[i];
      W += x;
    }
    return s / W;
  }

  // taxa_dm: the packed lower triangle over T labels.
  const double *dm = ps.dm;
  size_t T = (size_t) ps.T;
  #define DM(a, b) ((a) > (b) ? \
    dm[(size_t) (b) * T - (size_t) (b) * ((b) + 1) / 2 + (size_t) ((a) - (b) - 1)] : \
    dm[(size_t) (a) * T - (size_t) (a) * ((a) + 1) / 2 + (size_t) ((b) - (a) - 1)])

  if (ps.stat == 0) {
    double s = 0, W = 0;
    for (int i = 0; i < S; i++) {
      double xi = weighted ? w[i] : 1;
      W += xi;
      for (int j = 0; j < i; j++) {
        double xj = weighted ? w[j] : 1;
        s += xi * xj * DM(tips[i], tips[j]);
      }
    }
    return weighted ? 2 * s / (W * W) : s / ((double) S * (S - 1) / 2);
  }

  double s = 0, W = 0;
  for (int i = 0; i < S; i++) {
    double mn = INFINITY;
    for (int j = 0; j < S; j++) {
      if (j == i) continue;
      double d = DM(tips[i], tips[j]);
      if (d < mn) mn = d;
    }
    double xi = weighted ? w[i] : 1;
    s += xi * mn;
    W += xi;
  }
  return s / W;
  #undef DM
}


//======================================================
// Worker: draws r0 .. r0 + nb - 1, statically shared.
//======================================================
static void *null_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = ps.n, D = ps.D, T = ps.T;
  int    *arr  = ps.arr[thread_i];
  int    *rec  = ps.rec[thread_i];
  int    *tips = ps.tips[thread_i];
  double *tw   = ps.tw[thread_i];

  for (int b = thread_i; b < ps.nb; b += n_threads) {

    int     r   = ps.r0 + b;
    double *out = ps.vals + (size_t) b * n;
    pcg32_random_t rng;

    switch (ps.model) {

      case PS_TAXA_LABELS: {
        pcg32_seed_stream(&rng, ps.seed, (uint64_t) r);
        int *map = ps.npos[thread_i]; // D: each feature's tip
        null_draw_k(&rng, arr, rec, T, D, map);
        for (int i = 0; i < n; i++) {
          int S = 0;
          for (int e = ps.rpos[i]; e < ps.rpos[i + 1]; e++) {
            tips[S] = map[ps.ridx[e]]; tw[S++] = ps.rval[e];
          }
          out[i] = score(thread_i, S, tips, tw);
        }
        break;
      }

      case PS_RICHNESS:
      case PS_SAMPLE_POOL:
      case PS_PHYLO_POOL: {
        int N = ps.model == PS_RICHNESS ? D : ps.model == PS_SAMPLE_POOL ? ps.P : T;
        for (int i = 0; i < n; i++) {
          pcg32_seed_stream(&rng, ps.seed, (uint64_t) r * n + i);
          int S = ps.rpos[i + 1] - ps.rpos[i];
          null_draw_k(&rng, arr, rec, N, S, tips);
          for (int t = 0; t < S; t++) {
            if (ps.model == PS_SAMPLE_POOL) tips[t] = ps.pool[tips[t]];
            tw[t] = ps.rval[ps.rpos[i] + t];
          }
          out[i] = score(thread_i, S, tips, tw);
        }
        break;
      }

      case PS_FREQUENCY: {
        pcg32_seed_stream(&rng, ps.seed, (uint64_t) r);
        int *cnt = ps.npos[thread_i], *idx = ps.nidx[thread_i];
        double *nv = ps.nval[thread_i];
        int *who = ps.smap[thread_i]; // nnz: each entry's new sample
        memset(cnt, 0, ((size_t) n + 1) * sizeof(int));
        for (int f = 0; f < D; f++) {
          int k = ps.cpos[f + 1] - ps.cpos[f];
          if (k == 0) continue;
          null_draw_k(&rng, arr, rec, n, k, who + ps.cpos[f]);
          for (int e = ps.cpos[f]; e < ps.cpos[f + 1]; e++) cnt[who[e] + 1]++;
        }
        for (int i = 0; i < n; i++) cnt[i + 1] += cnt[i];
        // Fill by feature, so each sample's entries are in feature order.
        int *fill = ps.sfeat[thread_i];
        memcpy(fill, cnt, (size_t) n * sizeof(int));
        for (int f = 0; f < D; f++)
          for (int e = ps.cpos[f]; e < ps.cpos[f + 1]; e++) {
            int q = fill[who[e]]++;
            idx[q] = f; nv[q] = ps.cval[e];
          }
        for (int i = 0; i < n; i++)
          out[i] = score(thread_i, cnt[i + 1] - cnt[i], idx + cnt[i], nv + cnt[i]);
        break;
      }

      case PS_IND_SWAP:
      case PS_TRIAL_SWAP: {
        pcg32_seed_stream(&rng, ps.seed, (uint64_t) r);
        int    *map  = ps.smap[thread_i];
        int    *feat = ps.sfeat[thread_i];
        double *val  = ps.sval2[thread_i];
        memcpy(feat, ps.ridx, (size_t) ps.nnz * sizeof(int));
        memcpy(val,  ps.rval, (size_t) ps.nnz * sizeof(double));
        if (!ps.nested) {
          for (int i = 0; i < n; i++)
            for (int e = ps.rpos[i]; e < ps.rpos[i + 1]; e++)
              map[(size_t) i * D + feat[e]] = e;
          if (ps.model == PS_IND_SWAP) {
            for (int s = 0; s < ps.n_swaps; )
              s += null_swap_attempt(&rng, n, D, map, feat, val);
          }
          else {
            for (int s = 0; s < ps.n_swaps; s++)
              null_swap_attempt(&rng, n, D, map, feat, val);
          }
          for (int i = 0; i < n; i++)
            for (int e = ps.rpos[i]; e < ps.rpos[i + 1]; e++)
              map[(size_t) i * D + feat[e]] = -1;
        }
        for (int i = 0; i < n; i++) {
          int e0 = ps.rpos[i];
          out[i] = score(thread_i, ps.rpos[i + 1] - e0, feat + e0, val + e0);
        }
        break;
      }

      case PS_SUPPLIED: {
        for (int i = 0; i < n; i++) {
          size_t row = (size_t) r * n + i;
          int e0 = ps.spos[row];
          out[i] = score(thread_i, ps.spos[row + 1] - e0, ps.sidx + e0, ps.sval + e0);
        }
        break;
      }

      default: break; // # nocov
    }
  }

  return NULL;
}


// Observed values, samples statically shared.
static void *obs_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  for (int i = thread_i; i < ps.n; i += n_threads) {
    int e0 = ps.rpos[i];
    ps.vals[i] = score(thread_i, ps.rpos[i + 1] - e0, ps.ridx + e0, ps.rval + e0);
  }
  return NULL;
}


//======================================================
// Exact moments of MPD over random tips (see header).
// Sets mu (mean distance between distinct tips), P2 and
// R2 (centred).
//
// Nothing is subtracted from a sum that it nearly equals,
// so trees whose distances hardly vary keep their digits.
// On a tree, each node keeps its tips' number, mean depth
// below it, and sum of squares about that mean (which an
// edge's length doesn't change); for two sets of tips, a
// and b, that meet at a node,
//
//   sum (d_ij - mu)^2 = n_b ss_a + n_a ss_b
//                       + n_a n_b (mean_a + mean_b - mu)^2.
//======================================================
static void exact_sums (double *mu_, double *P2_, double *R2_) {

  int      T   = ps.T;
  double   Tl  = T, pairs = Tl * (Tl - 1), mu;     // Ordered pairs.
  mi_sum_t sum = { 0, 0 }, sq = { 0, 0 }, R2 = { 0, 0 };

  if (ps.pt) {
    const ptree_t *pt = ps.pt;
    int N = pt->N;
    double *cnt   = (double *) mi_alloc(N, sizeof(double));
    double *depth = (double *) mi_alloc(N, sizeof(double));
    double *ss    = (double *) mi_alloc(N, sizeof(double));
    double *R     = (double *) mi_alloc(N, sizeof(double));
    mi_sum_t *total = mi_alloc_sums(N);           // Distances to the tips below.

    for (int q = 0; q < N; q++) cnt[q] = pt->tip[q] >= 0;
    for (int q = N - 1; q > 0; q--) {
      int p = pt->par[q];
      mi_sum_add(&sum, pt->len[q] * (cnt[q] * (Tl - cnt[q])));
      cnt[p] += cnt[q];
      mi_sum_add(&total[p], mi_sum_get(total[q]));
      mi_sum_add(&total[p], cnt[q] * pt->len[q]);
    }
    mu = 2 * mi_sum_get(sum) / pairs;

    // Postorder: merge children into parents, adding the cross pairs.
    for (int q = 0; q < N; q++) { cnt[q] = pt->tip[q] >= 0; depth[q] = ss[q] = 0; }
    for (int q = N - 1; q > 0; q--) {
      int    p = pt->par[q];
      double a = cnt[p], b = cnt[q], da = depth[p], db = depth[q] + pt->len[q];
      if (a > 0) {
        double e = da + db - mu;
        mi_sum_add(&sq, b * ss[p] + a * ss[q] + a * b * (e * e));
        ss[p]    += ss[q] + (db - da) * (db - da) * (a * b / (a + b));
        depth[p] += (db - da) * (b / (a + b));
      }
      else { ss[p] = ss[q]; depth[p] = db; }
      cnt[p] += b;
    }

    // Distances from every node to all tips, less T - 1 times mu: down.
    R[0] = mi_sum_get(total[0]) - (Tl - 1) * mu;
    for (int q = 1; q < N; q++) R[q] = R[pt->par[q]] + pt->len[q] * (Tl - 2 * cnt[q]);
    for (int q = 0; q < N; q++) if (pt->tip[q] >= 0) mi_sum_add(&R2, R[q] * R[q]);
  }
  else {
    size_t n_pairs = (size_t) T * (T - 1) / 2, k = 0;
    for (size_t e = 0; e < n_pairs; e++) mi_sum_add(&sum, ps.dm[e]);
    mu = 2 * mi_sum_get(sum) / pairs;
    mi_sum_t *r = mi_alloc_sums(T);
    for (int a = 0; a < T; a++)
      for (int b = a + 1; b < T; b++, k++) {
        double d = ps.dm[k] - mu;
        mi_sum_add(&sq, d * d);
        mi_sum_add(&r[a], d);
        mi_sum_add(&r[b], d);
      }
    for (int a = 0; a < T; a++) { double x = mi_sum_get(r[a]); mi_sum_add(&R2, x * x); }
  }

  *mu_ = mu; *P2_ = 2 * mi_sum_get(sq); *R2_ = mi_sum_get(R2);
}


static void exact_moments (int S, const double *x, double mu, double P2, double R2, double *mean, double *sd) {

  double Tl = ps.T, Sl = S;
  double suma, sumsq, sumrho2, c;

  if (S < 2) { *mean = *sd = MI_NA_REAL; return; }

  if (ps.weighted) {
    mi_sum_t W = { 0, 0 }, x2 = { 0, 0 }, a = { 0, 0 }, sq = { 0, 0 }, rho2 = { 0, 0 };
    for (int i = 0; i < S; i++) { mi_sum_add(&W, x[i]); mi_sum_add(&x2, x[i] * x[i]); }
    for (int i = 0; i < S; i++) {
      double v2  = x[i] * x[i];
      double rho = x[i] * ((W.s - x[i]) + W.c);
      mi_sum_add(&a, rho);
      mi_sum_add(&sq, v2 * ((x2.s - v2) + x2.c));
      mi_sum_add(&rho2, rho * rho);
    }
    suma    = mi_sum_get(a);
    sumsq   = mi_sum_get(sq);
    sumrho2 = mi_sum_get(rho2);
    c       = mi_sum_get(W) * mi_sum_get(W);
  }
  else {
    suma = sumsq = Sl * (Sl - 1);
    sumrho2 = Sl * (Sl - 1) * (Sl - 1);
    c = Sl * (Sl - 1);
  }

  double A2 = 2 * sumsq;
  double A1 = 4 * (sumrho2 - sumsq);
  double A0 = suma * suma - A2 - A1;
  double T2 = Tl * (Tl - 1), T3 = T2 * (Tl - 2), T4 = T3 * (Tl - 3);
  double v  = A2 * P2 / T2;
  if (S >= 3) v += A1 * (R2 - P2) / T3;
  if (S >= 4) v += A0 * (2 * P2 - 4 * R2) / T4;
  if (v < 0) v = 0;

  *mean = mu * suma / c;
  *sd   = sqrt(v) / c;
}


//======================================================
// The observed table, CSR, non-zero values only: samples x
// D <= T features (features are tips 0 .. D - 1 of the
// tree / rows of dm). `em` is not needed after.
//======================================================
void phylo_structure_table (const ecomatrix_t *em, int T, ps_table_t *out) {

  int n = em->n_samples, D = em->n_otus;
  if (D > T) STOP("Invalid arguments to C_phylo_structure()."); // # nocov

  int    *rpos = (int *) mi_alloc((size_t) n + 1, sizeof(int));
  int     nnz  = 0;
  for (int e = 0; e < em->nnz; e++) {
    double x = em->val_vec[e];
    if (mi_isnan(x) || !mi_isfinite(x)) STOP("`counts` must not contain NA, NaN, or infinite values.");
    if (x < 0)                    STOP("`counts` must not contain negative values.");
    if (x > 0) nnz++;
  }
  int    *ridx = (int *)    mi_alloc((size_t) nnz + 1, sizeof(int));
  double *rval = (double *) mi_alloc((size_t) nnz + 1, sizeof(double));
  {
    int k = 0;
    rpos[0] = 0;
    for (int i = 0; i < n; i++) {
      for (int e = em->pos_vec[i]; e < em->pos_vec[i + 1]; e++)
        if (em->val_vec[e] > 0) { ridx[k] = em->otu_vec[e]; rval[k++] = em->val_vec[e]; }
      rpos[i + 1] = k;
    }
  }
  out->n   = n;
  out->D   = D;
  out->nnz = nnz;
  out->pos = rpos;
  out->idx = ridx;
  out->val = rval;
}


//======================================================
// Supplied null tables (PS_SUPPLIED): `sm` has n_draws x n
// rows (draw-major) and T columns. Not needed after.
//======================================================
void phylo_structure_supplied (const ecomatrix_t *sm, int T, int n, int n_draws,
                               ps_table_t *out) {

  int *spos = NULL, *sidx = NULL, smax = 0;
  double *sval = NULL;

  if (sm->n_otus != T || (int64_t) sm->n_samples != (int64_t) n * n_draws)
    STOP("Invalid arguments to C_phylo_structure()."); // # nocov
  size_t rows = (size_t) sm->n_samples;
  spos = (int *) mi_alloc(rows + 1, sizeof(int));
  int k = 0;
  for (int e = 0; e < sm->nnz; e++) {
    double x = sm->val_vec[e];
    if (!mi_isfinite(x) || x < 0) STOP("Supplied null tables must be finite and non-negative.");
    if (x > 0) k++;
  }
  sidx = (int *)    mi_alloc((size_t) k + 1, sizeof(int));
  sval = (double *) mi_alloc((size_t) k + 1, sizeof(double));
  k = 0; spos[0] = 0;
  for (size_t i = 0; i < rows; i++) {
    for (int e = sm->pos_vec[i]; e < sm->pos_vec[i + 1]; e++)
      if (sm->val_vec[e] > 0) { sidx[k] = sm->otu_vec[e]; sval[k++] = sm->val_vec[e]; }
    spos[i + 1] = k;
    if (k - spos[i] > smax) smax = k - spos[i];
  }

  out->n    = sm->n_samples;
  out->D    = T;
  out->nnz  = k;
  out->pos  = spos;
  out->idx  = sidx;
  out->val  = sval;
  out->smax = smax;
}


//======================================================
// The kernel.
//
// tab        phylo_structure_table()'s.
// sup        phylo_structure_supplied()'s, with
//            PS_SUPPLIED; else NULL.
// epar, echd, elen: a binary tree over T tips (ids
//            0 .. T - 1; 2T - 2 edges), or NULL with dm
//            (packed, T).
// stat       0 MPD, 1 MNTD.
// model      PS_* code; n_draws, n_swaps, seed.
//
// Fills, per sample, ntaxa, obs, mean, sd, rank and nused.
// Returns `nested`: for the swaps, whether no other table
// has the observed one's margins.
//======================================================
int phylo_structure (
    const ps_table_t *tab, const ps_table_t *sup,
    const int *epar, const int *echd, const double *elen, const double *dm, int T,
    int stat, int weighted, int model, int n_draws, int n_swaps, uint64_t seed,
    int n_threads, int *ntaxa, double *obs, double *mean, double *sd,
    double *rank, int *nused ) {

  int           n = tab->n, D = tab->D, nnz = tab->nnz;
  const int    *rpos = tab->pos, *ridx = tab->idx;
  const double *rval = tab->val;
  int           tree = (epar != NULL);

  if (model == PS_NONE || model == PS_EXACT) n_draws = 0;

  // Distances.
  ptree_t pt;
  if (tree) {
    if (ptree_init(&pt, T, epar, echd, elen))
      mi_error("Invalid arguments to C_phylo_structure()."); // # nocov
  }

  memset(&ps, 0, sizeof(ps));
  ps.n = n; ps.D = D; ps.T = T; ps.nnz = nnz;
  ps.rpos = rpos; ps.ridx = ridx; ps.rval = rval;
  if (sup) { ps.spos = sup->pos; ps.sidx = sup->idx; ps.sval = sup->val; ps.smax = sup->smax; }
  ps.pt = tree ? &pt : NULL;
  ps.dm = tree ? NULL : dm;
  ps.stat = stat; ps.weighted = weighted; ps.model = model; ps.n_swaps = n_swaps;
  ps.seed = seed;

  // Richness: observed, and the most any community can have.
  int *n_taxa = (int *) mi_alloc(n > 0 ? n : 1, sizeof(int));
  int  smax_obs = 0;
  for (int i = 0; i < n; i++) {
    n_taxa[i] = rpos[i + 1] - rpos[i];
    if (n_taxa[i] > smax_obs) smax_obs = n_taxa[i];
  }
  int cap = smax_obs;
  if (model == PS_FREQUENCY) cap = D;
  if (model == PS_SUPPLIED && ps.smax > cap) cap = ps.smax;
  if (cap < 1) cap = 1;
  ps.cap = cap;

  // sample_pool: the features present in any sample.
  if (model == PS_SAMPLE_POOL) {
    int *seen = (int *) mi_alloc(D > 0 ? D : 1, sizeof(int));
    memset(seen, 0, (size_t) D * sizeof(int));
    for (int e = 0; e < nnz; e++) seen[ridx[e]] = 1;
    int *pool = (int *) mi_alloc(D > 0 ? D : 1, sizeof(int));
    int P = 0;
    for (int f = 0; f < D; f++) if (seen[f]) pool[P++] = f;
    ps.pool = pool; ps.P = P;
  }

  // frequency: the table by feature.
  if (model == PS_FREQUENCY) {
    int    *cpos = (int *)    mi_alloc((size_t) D + 1, sizeof(int));
    int    *cidx = (int *)    mi_alloc((size_t) nnz + 1, sizeof(int));
    double *cval = (double *) mi_alloc((size_t) nnz + 1, sizeof(double));
    memset(cpos, 0, ((size_t) D + 1) * sizeof(int));
    for (int e = 0; e < nnz; e++) cpos[ridx[e] + 1]++;
    for (int f = 0; f < D; f++) cpos[f + 1] += cpos[f];
    int *fill = (int *) mi_alloc((size_t) D + 1, sizeof(int));
    memcpy(fill, cpos, (size_t) D * sizeof(int));
    for (int i = 0; i < n; i++)
      for (int e = rpos[i]; e < rpos[i + 1]; e++) {
        int q = fill[ridx[e]]++;
        cidx[q] = i; cval[q] = rval[e];
      }
    ps.cpos = cpos; ps.cidx = cidx; ps.cval = cval;
  }

  // Swaps: none possible when every pair of samples is nested (then the
  // observed table is the only one with its margins). Samples ranked by
  // richness, decreasing: nested iff each feature is in exactly the
  // first k of them, k its frequency.
  if (model == PS_IND_SWAP || model == PS_TRIAL_SWAP)
    ps.nested = null_all_nested(n, D, rpos, ridx);


  //--------------------------------------------------
  // Threads and their scratch.
  //--------------------------------------------------
  int nt = n_threads;
  if (n_draws == 0) nt = threads_for(n_threads, (double) nnz * 20 + n, 2e5);
  else              nt = threads_for(n_threads, (double) n_draws * ((double) nnz * 20 + n), 2e5);
  if (nt < 1) nt = 1;

  // The swaps' samples x features maps: fewer threads rather than more
  // than 1 GB of them (results are the same for any number).
  if (n_draws > 0 && (model == PS_IND_SWAP || model == PS_TRIAL_SWAP) && !ps.nested) {
    double bytes = (double) n * D * sizeof(int);
    while (nt > 1 && bytes * nt > 1073741824.0) nt--;
  }

  ps.ws   = (ptree_ws_t *) mi_alloc(nt, sizeof(ptree_ws_t));
  ps.arr  = (int **)    mi_alloc(nt, sizeof(int *));
  ps.rec  = (int **)    mi_alloc(nt, sizeof(int *));
  ps.tips = (int **)    mi_alloc(nt, sizeof(int *));
  ps.tw   = (double **) mi_alloc(nt, sizeof(double *));
  ps.npos = (int **)    mi_alloc(nt, sizeof(int *));
  ps.nidx = (int **)    mi_alloc(nt, sizeof(int *));
  ps.nval = (double **) mi_alloc(nt, sizeof(double *));
  ps.smap = (int **)    mi_alloc(nt, sizeof(int *));
  ps.sfeat= (int **)    mi_alloc(nt, sizeof(int *));
  ps.sval2= (double **) mi_alloc(nt, sizeof(double *));

  int A = T > n ? T : n;
  for (int t = 0; t < nt; t++) {
    if (tree) ptree_ws_init(ps.ws + t, cap);
    ps.tips[t] = (int *)    mi_alloc(cap, sizeof(int));
    ps.tw[t]   = (double *) mi_alloc(cap, sizeof(double));
    ps.arr[t] = ps.rec[t] = ps.npos[t] = ps.nidx[t] = ps.smap[t] = ps.sfeat[t] = NULL;
    ps.nval[t] = ps.sval2[t] = NULL;
    if (n_draws > 0 && model != PS_SUPPLIED) {
      ps.arr[t] = (int *) mi_alloc(A, sizeof(int));
      ps.rec[t] = (int *) mi_alloc(A, sizeof(int));
      for (int k = 0; k < A; k++) ps.arr[t][k] = k;
    }
    if (n_draws > 0 && model == PS_TAXA_LABELS)
      ps.npos[t] = (int *) mi_alloc(D > 0 ? D : 1, sizeof(int));
    if (n_draws > 0 && model == PS_FREQUENCY) {
      ps.npos[t]  = (int *)    mi_alloc((size_t) n + 1, sizeof(int));
      ps.nidx[t]  = (int *)    mi_alloc((size_t) nnz + 1, sizeof(int));
      ps.nval[t]  = (double *) mi_alloc((size_t) nnz + 1, sizeof(double));
      ps.smap[t]  = (int *)    mi_alloc((size_t) nnz + 1, sizeof(int));
      ps.sfeat[t] = (int *)    mi_alloc((size_t) n + 1, sizeof(int));
    }
    if (n_draws > 0 && (model == PS_IND_SWAP || model == PS_TRIAL_SWAP)) {
      ps.sfeat[t] = (int *)    mi_alloc((size_t) nnz + 1, sizeof(int));
      ps.sval2[t] = (double *) mi_alloc((size_t) nnz + 1, sizeof(double));
      if (!ps.nested) {
        size_t cells = (size_t) n * D;
        ps.smap[t] = (int *) mi_alloc(cells, sizeof(int));
        for (size_t k = 0; k < cells; k++) ps.smap[t][k] = -1;
      }
    }
  }


  //--------------------------------------------------
  // Observed values.
  //--------------------------------------------------
  for (int i = 0; i < n; i++) {
    ntaxa[i] = n_taxa[i];
    mean[i] = sd[i] = rank[i] = MI_NA_REAL;
    nused[i] = 0;
  }

  ps.vals = obs;
  run_parallel(obs_worker, threads_for(nt, (double) nnz * 20 + n, 2e5), n);

  //--------------------------------------------------
  // Exact moments.
  //--------------------------------------------------
  if (model == PS_EXACT) {
    double mu, P2, R2;
    exact_sums(&mu, &P2, &R2);
    for (int i = 0; i < n; i++)
      exact_moments(n_taxa[i], rval + rpos[i], mu, P2, R2, mean + i, sd + i);
  }

  //--------------------------------------------------
  // Draws, in batches; summed per sample in draw order.
  //--------------------------------------------------
  if (n_draws > 0) {

    double *wm = (double *) mi_alloc(n, sizeof(double)); // Welford mean
    double *m2 = (double *) mi_alloc(n, sizeof(double));
    double *lt = (double *) mi_alloc(n, sizeof(double)); // below obs (ties 1/2)
    for (int i = 0; i < n; i++) { wm[i] = m2[i] = lt[i] = 0; }

    size_t per = (size_t) (n > 0 ? n : 1);
    int    B   = (int) ((size_t) 4194304 / per);
    if (B < 8 * nt) B = 8 * nt;
    if (B < 1)      B = 1;
    if (B > n_draws) B = n_draws;
    ps.vals = (double *) mi_alloc((size_t) B * per, sizeof(double));

    for (int r0 = 0; r0 < n_draws; r0 += B) {

      ps.r0 = r0;
      ps.nb = (r0 + B <= n_draws) ? B : n_draws - r0;
      run_parallel(null_worker, nt, nt > 1 ? 1000 : 1);

      for (int b = 0; b < ps.nb; b++) {
        const double *v = ps.vals + (size_t) b * n;
        for (int i = 0; i < n; i++) {
          double x = v[i];
          if (mi_isnan(x)) continue;
          int    k = ++nused[i];
          double d = x - wm[i];
          wm[i] += d / k;
          m2[i] += d * (x - wm[i]);
          double o = obs[i];
          if (!mi_isnan(o)) {
            double tol = 1e-12 * (fabs(o) > fabs(x) ? fabs(o) : fabs(x));
            if      (x < o - tol) lt[i] += 1;
            else if (x <= o + tol) lt[i] += 0.5;
          }
        }
      }

      if (mi_interrupted()) {  // # nocov start: needs a user interrupt
        mi_error("Interrupted.");
      }                          // # nocov end
    }

    for (int i = 0; i < n; i++) {
      mean[i] = nused[i] > 0 ? wm[i] : MI_NA_REAL;
      sd[i]   = nused[i] > 1 ? sqrt(m2[i] / (nused[i] - 1)) : MI_NA_REAL;
      rank[i] = mi_isnan(obs[i]) ? MI_NA_REAL : 1 + lt[i];
    }
  }

  int nested = ps.nested;
  memset(&ps, 0, sizeof(ps));
  return nested;
}

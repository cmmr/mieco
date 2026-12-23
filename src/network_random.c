// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The random networks of assoc_network_random(). The two generators are C
// ports of NetworkX 3.7's random_reference() (algorithms/smallworld.py) and
// gnm_random_graph() (generators/random_graphs.py), restructured for mieco
// (see plans/network_null_models.md); NetworkX is BSD-3, notice below.
// igraph (GPL) was run for its outputs only.
//
//   Rewiring (Maslov & Sneppen 2002; random_reference()): n_swaps * m
//   iterations; each draws pairs of edges (a, b), (c, d), each edge from
//   one end chosen in proportion to its degree and the other uniformly
//   among its neighbours (so uniformly among the 2m edge ends), skips
//   pairs that share a node, and swaps them to (a, d), (c, b) unless that
//   makes an edge that exists. With `connected`, a swap after which a and
//   b are no longer joined by a path is undone. An iteration gives up
//   after ntries = floor(2m / (n - 1)) attempts that reach the check for
//   existing edges, as NetworkX's does; unlike NetworkX's, also after 100
//   * ntries draws in all, so that a graph with no possible swap (a star)
//   can't loop for ever.
//   G(n, m) (Erdos-Renyi; gnm_random_graph()): node pairs drawn uniformly
//   until m distinct ones, not loops, are edges; a complete graph when m
//   is every pair.
//
// Then the unweighted properties of each graph: the modularity of the
// greedy partition (nw_greedy_core(), assoc_network.c), the mean local
// clustering coefficient over the nodes of degree 2 or more, the
// transitivity (3 triangles / connected triples), and the mean shortest
// path (breadth-first search) over the ordered pairs of connected nodes.
//
// Threads: one task per graph, graph 0 the observed one; graph b > 0 is
// drawn from its own PCG stream (rng_seed(seed, b)). Every sum runs in a
// fixed order inside one task, so results are identical for any number of
// threads.
//
// NetworkX's notice:
//
//   Copyright (c) 2004-2026, NetworkX Developers
//   Aric Hagberg <hagberg@lanl.gov>
//   Dan Schult <dschult@colgate.edu>
//   Pieter Swart <swart@lanl.gov>
//   All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are
//   met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//
//     * Redistributions in binary form must reproduce the above
//       copyright notice, this list of conditions and the following
//       disclaimer in the documentation and/or other materials provided
//       with the distribution.
//
//     * Neither the name of the NetworkX Developers nor the names of its
//       contributors may be used to endorse or promote products derived
//       from this software without specific prior written permission.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
//   "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
//   LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
//   A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
//   OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
//   SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
//   LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
//   DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
//   THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
//   (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
//   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// Maslov, S., & Sneppen, K. (2002). Specificity and stability in topology
//   of protein networks. Science, 296, 910-913.
// Humphries, M. D., & Gurney, K. (2008). Network "small-world-ness": a
//   quantitative method for determining canonical network equivalence.
//   PLoS ONE, 3(4), e0002002.

#include "mieco.h"

#include <math.h>


static int          nr_n, nr_m;     // Nodes, edges.
static const int   *nr_from;        // m: the observed edges, 0-based.
static const int   *nr_to;
static int          nr_model;       // 0: rewire, 1: G(n, m).
static int          nr_swaps;       // Iterations per edge (rewire).
static int          nr_connected;   // Keep each swap's ends joined.
static uint64_t     nr_seed;
static int          nr_graphs;      // 1 + the random graphs.
static double      *nr_out;         // nr_graphs x 4, column-major.
static int        **nr_edges;       // Each graph's edges (m x 2), or NULL.
static char        *nr_work;
static size_t       nr_wlen;
static int          nr_failed;


// Each thread's workspace.
typedef struct {
  int      *ptr;    // n + 1
  int      *adj;    // 2m: neighbour lists (rewire: fixed slots)
  int      *own;    // 2m: the node each slot belongs to
  int      *fill;   // n
  int      *eu;     // m: edge list
  int      *ev;     // m
  double   *val;    // 2m: ones
  int      *queue;  // n
  int      *mark;   // n: search stamps
  int      *dist;   // n
  int      *mem;    // n: greedy membership
  double   *q;      // n
  double   *deg;    // n: community degrees
  uint64_t *hash;   // hsize: G(n, m) edge set (0 = empty)
  int       hsize;
  int       stamp;
} nr_ws_t;

static size_t nr_bytes(int n, int m, int hsize) {
  return (size_t) (n + 1) * sizeof(int) + 2 * (size_t) m * 2 * sizeof(int) +
         2 * (size_t) m * sizeof(int) + (size_t) n * sizeof(int) +
         2 * (size_t) m * sizeof(double) + 4 * (size_t) n * sizeof(int) +
         2 * (size_t) n * sizeof(double) + (size_t) hsize * sizeof(uint64_t) + 64;
}

static void nr_init(nr_ws_t *w, char *buf, int n, int m, int hsize) {
  w->ptr   = (int *) buf;      buf += (size_t) (n + 1) * sizeof(int);
  w->adj   = (int *) buf;      buf += 2 * (size_t) m * sizeof(int);
  w->own   = (int *) buf;      buf += 2 * (size_t) m * sizeof(int);
  w->eu    = (int *) buf;      buf += (size_t) m * sizeof(int);
  w->ev    = (int *) buf;      buf += (size_t) m * sizeof(int);
  w->fill  = (int *) buf;      buf += (size_t) n * sizeof(int);
  w->queue = (int *) buf;      buf += (size_t) n * sizeof(int);
  w->mark  = (int *) buf;      buf += (size_t) n * sizeof(int);
  w->dist  = (int *) buf;      buf += (size_t) n * sizeof(int);
  w->mem   = (int *) buf;      buf += (size_t) n * sizeof(int);
  buf = (char *) (((uintptr_t) buf + 7) & ~(uintptr_t) 7);
  w->val   = (double *) buf;   buf += 2 * (size_t) m * sizeof(double);
  w->q     = (double *) buf;   buf += (size_t) n * sizeof(double);
  w->deg   = (double *) buf;   buf += (size_t) n * sizeof(double);
  w->hash  = (uint64_t *) buf;
  w->hsize = hsize;
  w->stamp = 0;
  for (int v = 0; v < n; v++) w->mark[v] = 0;
}


// The adjacency lists of the edge list eu, ev (in edge
// order, each node's neighbours in the order its edges
// come), with each slot's owner.
static void nr_csr(nr_ws_t *w, int n, int m) {
  for (int v = 0; v <= n; v++) w->ptr[v] = 0;
  for (int e = 0; e < m; e++) { w->ptr[w->eu[e] + 1]++; w->ptr[w->ev[e] + 1]++; }
  for (int v = 0; v < n; v++) w->ptr[v + 1] += w->ptr[v];
  for (int v = 0; v < n; v++) w->fill[v] = w->ptr[v];
  for (int e = 0; e < m; e++) {
    int a = w->eu[e], b = w->ev[e];
    w->own[w->fill[a]] = a; w->adj[w->fill[a]++] = b;
    w->own[w->fill[b]] = b; w->adj[w->fill[b]++] = a;
  }
}

// Whether u and v are neighbours: a scan of the shorter list.
static int nr_has(const nr_ws_t *w, int u, int v) {
  if (w->ptr[u + 1] - w->ptr[u] > w->ptr[v + 1] - w->ptr[v]) { int t = u; u = v; v = t; }
  for (int x = w->ptr[u]; x < w->ptr[u + 1]; x++) if (w->adj[x] == v) return 1;
  return 0;
}

// In u's list, neighbour `from` becomes `to`.
static void nr_relink(nr_ws_t *w, int u, int from, int to) {
  for (int x = w->ptr[u]; x < w->ptr[u + 1]; x++)
    if (w->adj[x] == from) { w->adj[x] = to; return; }
}

// Whether a path joins s and t (breadth-first search).
static int nr_path(nr_ws_t *w, int s, int t) {
  int st = ++w->stamp, head = 0, tail = 0;
  w->queue[tail++] = s;
  w->mark[s] = st;
  while (head < tail) {
    int u = w->queue[head++];
    for (int x = w->ptr[u]; x < w->ptr[u + 1]; x++) {
      int v = w->adj[x];
      if (v == t) return 1;
      if (w->mark[v] == st) continue;
      w->mark[v] = st;
      w->queue[tail++] = v;
    }
  }
  return 0;
}


// Rewiring, from the observed graph in the lists.
static void nr_rewire(nr_ws_t *w, rng_t *rng, int n, int m) {

  int m2     = 2 * m;
  int ntries = (int) ((2 * (int64_t) m) / (n - 1));
  if (ntries < 1) return; // # nocov: R keeps only nodes with edges, so 2m >= n
  int64_t iters = (int64_t) nr_swaps * m;

  for (int64_t it = 0; it < iters; it++) {
    int tries = 0, draws = 0;
    while (tries < ntries) {
      if (++draws > 100 * ntries) break;
      int p1 = (int) rng_below(rng, (uint64_t) m2);
      int p2 = (int) rng_below(rng, (uint64_t) m2);
      int a  = w->own[p1], c = w->own[p2];
      if (a == c) continue;
      int b = w->adj[p1], d = w->adj[p2];
      if (b == c || b == d || d == a) continue;
      if (!nr_has(w, a, d) && !nr_has(w, c, b)) {
        w->adj[p1] = d;  nr_relink(w, d, c, a);
        w->adj[p2] = b;  nr_relink(w, b, a, c);
        if (nr_connected && !nr_path(w, a, b)) {
          // Undo.
          w->adj[p1] = b;  nr_relink(w, d, a, c);
          w->adj[p2] = d;  nr_relink(w, b, c, a);
        }
        else break;
      }
      tries++;
    }
  }

  // Back to an edge list: each edge once, from its
  // smaller end, in slot order.
  int e = 0;
  for (int x = 0; x < m2; x++) {
    int u = w->own[x], v = w->adj[x];
    if (u < v) { w->eu[e] = u; w->ev[e] = v; e++; }
  }
}


// G(n, m): distinct pairs drawn uniformly.
static int nr_hash_add(nr_ws_t *w, uint64_t key) {
  uint64_t mask = (uint64_t) w->hsize - 1;
  uint64_t h    = (key * 0x9E3779B97F4A7C15ULL) >> 17 & mask;
  while (w->hash[h]) {
    if (w->hash[h] == key) return 0;
    h = (h + 1) & mask;
  }
  w->hash[h] = key;
  return 1;
}

static void nr_gnm(nr_ws_t *w, rng_t *rng, int n, int m) {
  if ((double) m >= (double) n * (n - 1) / 2) {
    int e = 0;
    for (int u = 0; u < n; u++)
      for (int v = u + 1; v < n; v++) { w->eu[e] = u; w->ev[e] = v; e++; }
    return;
  }
  for (int x = 0; x < w->hsize; x++) w->hash[x] = 0;
  int e = 0;
  while (e < m) {
    int u = (int) rng_below(rng, (uint64_t) n);
    int v = (int) rng_below(rng, (uint64_t) n);
    if (u == v) continue;
    int lo = u < v ? u : v, hi = u < v ? v : u;
    if (!nr_hash_add(w, (uint64_t) lo * (uint64_t) n + (uint64_t) hi + 1)) continue;
    w->eu[e] = lo;
    w->ev[e] = hi;
    e++;
  }
}


// The four properties of the graph in the lists.
static int nr_props(nr_ws_t *w, int n, int m, double *out) {

  // Triangles at each node, by marking its neighbours.
  double tri_sum = 0, triples = 0, cc_sum = 0;
  int    cc_n = 0;
  for (int i = 0; i < n; i++) {
    int k = w->ptr[i + 1] - w->ptr[i];
    if (k < 2) continue;
    int st = ++w->stamp;
    for (int x = w->ptr[i]; x < w->ptr[i + 1]; x++) w->mark[w->adj[x]] = st;
    double t2 = 0;   // twice the triangles at i
    for (int x = w->ptr[i]; x < w->ptr[i + 1]; x++) {
      int j = w->adj[x];
      for (int y = w->ptr[j]; y < w->ptr[j + 1]; y++)
        if (w->mark[w->adj[y]] == st) t2++;
    }
    double kk = (double) k * (k - 1);
    tri_sum += t2;
    triples += kk;
    cc_sum  += t2 / kk;
    cc_n++;
  }
  double trans = triples > 0 ? tri_sum / triples : 0;
  double clust = cc_n > 0 ? cc_sum / cc_n : 0;

  // Shortest paths from every node.
  double dsum = 0, npairs = 0;
  for (int s = 0; s < n; s++) {
    int st = ++w->stamp, head = 0, tail = 0;
    w->queue[tail++] = s;
    w->mark[s] = st;
    w->dist[s] = 0;
    while (head < tail) {
      int u = w->queue[head++];
      for (int x = w->ptr[u]; x < w->ptr[u + 1]; x++) {
        int v = w->adj[x];
        if (w->mark[v] == st) continue;
        w->mark[v] = st;
        w->dist[v] = w->dist[u] + 1;
        dsum += w->dist[v];
        w->queue[tail++] = v;
      }
    }
    npairs += tail - 1;
  }
  double apl = npairs > 0 ? dsum / npairs : R_NaN;

  // Modularity of the greedy partition: the sorted lists
  // it needs, from the edge list, then Newman's Q.
  nw_graph_t g = { .n = n, .m = m, .ptr = w->ptr, .adj = w->adj, .val = w->val };
  for (int v = 0; v < n; v++)
    for (int x = w->ptr[v] + 1; x < w->ptr[v + 1]; x++) {
      int a = w->adj[x], y = x - 1;
      while (y >= w->ptr[v] && w->adj[y] > a) { w->adj[y + 1] = w->adj[y]; y--; }
      w->adj[y + 1] = a;
    }
  for (int x = 0; x < 2 * m; x++) w->val[x] = 1;
  if (nw_greedy_core(&g, w->mem, w->q) < 0) return 1; // # nocov
  double inside = 0;
  for (int v = 0; v < n; v++) w->deg[v] = 0;
  for (int v = 0; v < n; v++) {
    w->deg[w->mem[v]] += w->ptr[v + 1] - w->ptr[v];
    for (int x = w->ptr[v]; x < w->ptr[v + 1]; x++)
      if (w->mem[w->adj[x]] == w->mem[v]) inside++;
  }
  double mod = inside / (2.0 * m);
  for (int v = 0; v < n; v++) mod -= (w->deg[v] / (2.0 * m)) * (w->deg[v] / (2.0 * m));

  out[0] = mod;
  out[1] = clust;
  out[2] = trans;
  out[3] = apl;
  return 0;
}


static void *nr_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = nr_n, m = nr_m;

  nr_ws_t w;
  nr_init(&w, nr_work + (size_t) thread_i * nr_wlen, n, m, 0);
  int hsize = 1;
  while (hsize < 4 * m) hsize *= 2;
  w.hsize = hsize;

  for (int b = thread_i; b < nr_graphs; b += n_threads) {

    for (int e = 0; e < m; e++) { w.eu[e] = nr_from[e]; w.ev[e] = nr_to[e]; }

    if (b > 0) {
      rng_t rng;
      rng_seed(&rng, nr_seed, (uint64_t) b);
      if (nr_model == 0) {
        nr_csr(&w, n, m);
        nr_rewire(&w, &rng, n, m);
      }
      else nr_gnm(&w, &rng, n, m);
    }

    if (nr_edges && nr_edges[b])
      for (int e = 0; e < m; e++) {
        nr_edges[b][e]     = w.eu[e] + 1;
        nr_edges[b][e + m] = w.ev[e] + 1;
      }

    nr_csr(&w, n, m);
    double out[4];
    if (nr_props(&w, n, m, out)) { nr_failed = 1; continue; } // # nocov
    for (int p = 0; p < 4; p++) nr_out[(size_t) p * nr_graphs + b] = out[p];
  }

  return NULL;
}


//======================================================
// R interface.
//
// n:        nodes (each with an edge).
// from, to: the m edges, 0-based, no loops or duplicates.
// model:    0 rewire, 1 G(n, m).
// n_random: random graphs.
// n_swaps:  iterations per edge (rewire).
// connected: logical (rewire).
// seed, cpus.
// edges:    logical: also return each graph's edges.
//
// Returns list(props, edges): props a (1 + n_random) x 4
// matrix (modularity, clustering, transitivity, path
// length), row 1 the observed graph's; edges NULL or a
// list of m x 2 integer matrices (1-based), the observed
// graph's first.
//======================================================
SEXP C_network_random(SEXP sexp_n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_model,
                      SEXP sexp_nrand, SEXP sexp_swaps, SEXP sexp_connected,
                      SEXP sexp_seed, SEXP sexp_cpus, SEXP sexp_edges) {

  int n     = asInteger(sexp_n);
  int m     = LENGTH(sexp_from);
  int nrand = asInteger(sexp_nrand);
  int cpus  = asInteger(sexp_cpus);
  if (n < 2 || m < 1 || LENGTH(sexp_to) != m || nrand < 0 || cpus < 1)
    error("Invalid arguments to C_network_random()."); // # nocov

  nr_n         = n;
  nr_m         = m;
  nr_from      = INTEGER(sexp_from);
  nr_to        = INTEGER(sexp_to);
  nr_model     = asInteger(sexp_model);
  nr_swaps     = asInteger(sexp_swaps);
  nr_connected = asLogical(sexp_connected);
  nr_seed      = (uint64_t) asInteger(sexp_seed);
  nr_graphs    = nrand + 1;
  nr_failed    = 0;

  SEXP res   = PROTECT(allocVector(VECSXP, 2));
  SEXP props = PROTECT(allocMatrix(REALSXP, nr_graphs, 4));
  SET_VECTOR_ELT(res, 0, props);
  nr_out = REAL(props);

  nr_edges = NULL;
  if (asLogical(sexp_edges)) {
    SEXP el = PROTECT(allocVector(VECSXP, nr_graphs));
    SET_VECTOR_ELT(res, 1, el);
    UNPROTECT(1);
    nr_edges = (int **) R_alloc((size_t) nr_graphs, sizeof(int *));
    for (int b = 0; b < nr_graphs; b++) {
      SEXP mb = allocMatrix(INTSXP, m, 2);
      SET_VECTOR_ELT(el, b, mb);
      nr_edges[b] = INTEGER(mb);
    }
  }

  int hsize = 1;
  while (hsize < 4 * m) hsize *= 2;
  nr_wlen = nr_bytes(n, m, hsize);
  nr_wlen = (nr_wlen + 15) / 16 * 16;

  // Work per graph: the swaps, the searches and the merges.
  double one = (double) nr_swaps * m * 4 + (double) n * (n + 2.0 * m) + (double) n * m;
  int nt = threads_for(cpus, one * nr_graphs, 2e5);
  if (nt > nr_graphs) nt = nr_graphs;
  nr_work = R_alloc((size_t) nt * nr_wlen, 1);

  run_parallel(nr_worker, nt, nt > 1 ? 100 : 1);

  if (nr_failed) error("Out of memory in C_network_random()."); // # nocov

  UNPROTECT(2);
  return res;
}

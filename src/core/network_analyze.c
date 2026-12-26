// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The analysis of an association network: components, centralities, hubs,
// clusters, roles and the whole network's properties. Ported from mieco's own R
// code (MIT, the owner's), R/assoc_network.r, which calls it now; that was
// written from the papers it cites and from NetCoMi's documentation and outputs
// (plans/assoc_network.md). The graph algorithms are assoc_network.c's.

#include "assoc_network.h"
#include "network_robustness.h"
#include "stats.h"

const char *const NW_GLOBAL_NAMES[NW_GLOBAL] = {
  "n_nodes", "n_edges", "density", "positive_fraction", "n_components", "lcc_size", "average_dissimilarity", "average_path_length",
  "clustering_coefficient", "modularity", "natural_connectivity" };

static double *doubles (size_t n) { return (double *) memset(mi_alloc(n + 1, sizeof(double)), 0, (n + 1) * sizeof(double)); }
static int    *ints    (size_t n) { return (int *)    memset(mi_alloc(n + 1, sizeof(int)),    0, (n + 1) * sizeof(int)); }

void network_components (int n, int m, const int *from, const int *to, int *comp) {
  for (int v = 0; v < n; v++) comp[v] = v;
  for (int e = 0; e < m; e++) {
    int a = from[e], b = to[e];
    while (comp[a] != a) a = comp[a];
    while (comp[b] != b) b = comp[b];
    int least = a < b ? a : b;
    comp[a] = comp[b] = comp[from[e]] = comp[to[e]] = least;   // (Shorter paths, for later.)
  }
  for (int v = 0; v < n; v++) comp[v] = comp[comp[v]];
}

void network_above (const double *v, int n, double q, int *above) {
  double lim, top = 1e-300, *work = doubles((size_t) n);
  mi_quantile(v, n, &q, 1, &lim, work);
  for (int i = 0; i < n; i++) if (fabs(v[i]) > top) top = fabs(v[i]);
  for (int i = 0; i < n; i++) above[i] = v[i] - lim > 1e-12 * top;
}

static int cmp_int (const void *a, const void *b) { return (*(const int *) a > *(const int *) b) - (*(const int *) a < *(const int *) b); }

void network_roles (int n, int m, const int *from, const int *to, const double *w, const int *cluster,
                    const double *cutoffs, double *z, double *p, int *role) {

  // The modules, in the order of their first node; and each node's links, in the
  // edges' order, those that they begin with first.
  int     top = 0, n_mod = 0, *mod = ints((size_t) n), *start = ints((size_t) n + 1), *link = ints(2 * (size_t) m), *at = ints((size_t) n);
  double *lw = doubles(2 * (size_t) m), *k = doubles((size_t) n), *kappa = doubles((size_t) n);
  for (int i = 0; i < n; i++) if (cluster[i] > top) top = cluster[i];
  int *of = ints((size_t) top);
  for (int i = 0; i < n; i++) {
    if (cluster[i] > 0 && of[cluster[i] - 1]) mod[i] = of[cluster[i] - 1] - 1;
    else { mod[i] = n_mod++; if (cluster[i] > 0) of[cluster[i] - 1] = n_mod; }
  }
  for (int e = 0; e < m; e++) { start[from[e] + 1]++; start[to[e] + 1]++; }
  for (int i = 0; i < n; i++) { start[i + 1] += start[i]; at[i] = start[i]; }
  for (int side = 0; side < 2; side++) for (int e = 0; e < m; e++) {
    int i = side ? to[e] : from[e], j = side ? from[e] : to[e];
    link[at[i]] = mod[j]; lw[at[i]++] = w[e];
  }

  double *sum = doubles((size_t) n_mod);
  int    *met = ints((size_t) n);
  for (int i = 0; i < n; i++) {
    int    n_met = 0;
    double sq = 0;
    for (int e = start[i]; e < start[i + 1]; e++) {
      int s = link[e], seen = 0;
      for (int q = 0; q < n_met && !seen; q++) seen = met[q] == s;
      if (!seen) { met[n_met++] = s; sum[s] = 0; }
      sum[s] += lw[e]; k[i] += lw[e];
    }
    qsort(met, (size_t) n_met, sizeof(int), cmp_int);
    for (int q = 0; q < n_met; q++) {
      double share = sum[met[q]] / k[i];
      sq += share * share;
      if (met[q] == mod[i]) kappa[i] = sum[met[q]];
    }
    p[i] = n_met ? 1 - sq : 0;
  }

  // Zi = (kappa_i - mean) / sd over the module's nodes.
  double *own = doubles((size_t) n);
  for (int s = 0; s < n_mod; s++) {
    int    c = 0;
    double most = 0;
    for (int i = 0; i < n; i++) if (mod[i] == s) { own[c++] = kappa[i]; if (fabs(kappa[i]) > most) most = fabs(kappa[i]); }
    double mean = mi_mean(own, (size_t) c, 0), sd = c < 2 ? 0 : mi_sd(own, (size_t) c, 0);
    if (sd <= 1e-12 * most) sd = 0;
    for (int i = 0; i < n; i++) if (mod[i] == s) z[i] = sd > 0 ? (kappa[i] - mean) / sd : 0;
  }
  for (int i = 0; i < n; i++) role[i] = k[i] == 0 ? 0 : 1 + (p[i] > cutoffs[1]) + 2 * (z[i] > cutoffs[0]);
}

void network_analyze (int n, int m, const int *from, const int *to, const double *d, nw_analysis_t *a) {

  size_t     N = (size_t) n, M = (size_t) m;
  double    *s = doubles(M), *some = doubles(M), pairs = n * ((double) n - 1) / 2, average = 1, clustering = 0, modularity = 0, nat[2];
  int       *comp = ints(N), *size = ints(N), n_comp = 0, big = 0, k = 0, inside = 0, *f1 = ints(M), *t1 = ints(M), *place = ints(N), *links = ints(N);
  nw_graph_t g;
  for (int e = 0; e < m; e++) s[e] = 1 - d[e];

  // The largest component, LCC (ties: the one with the first node), and the
  // edges in it.
  network_components(n, m, from, to, comp);
  for (int i = 0; i < n; i++) size[comp[i]]++;
  for (int i = 0; i < n; i++) { n_comp += comp[i] == i; if (size[i] > size[big]) big = i; }
  for (int i = 0; i < n; i++) { a->in_lcc[i] = comp[i] == big; place[i] = k; k += a->in_lcc[i]; }
  for (int e = 0; e < m; e++) if (a->in_lcc[from[e]]) { f1[inside] = place[from[e]]; t1[inside] = place[to[e]]; some[inside++] = d[e]; }

  // Average dissimilarity: the mean over all pairs, with 1 for the pairs that
  // aren't edges (NetCoMi's avDiss, avDissIgnoreInf = FALSE).
  double kp  = k * ((double) k - 1) / 2;
  double all = n > 1 ? (mi_sum(d, M, 0) + (pairs - m)) / pairs : MI_NA_REAL, lcc = k > 1 ? (mi_sum(some, (size_t) inside, 0) + (kp - inside)) / kp : MI_NA_REAL;

  double **out = a->number;
  for (int c = 0; c < NW_NUMBERS; c++) for (int i = 0; i < n; i++) out[c][i] = 0;
  for (int e = 0; e < m; e++) { links[from[e]]++; links[to[e]]++; }

  if (m > 0) {

    // Shortest paths on the edges' lengths, from every node. An edge of length
    // 0 (r = 1) is left out, as in NetCoMi, whose igraph graph of
    // dissimilarities reads a 0 as "no edge".
    double *bc = doubles(N), *harm = doubles(N), *dsum = doubles(N), *len = doubles(M), reached = 0;
    int    *reach = ints(N), *f2 = ints(M), *t2 = ints(M), m2 = 0;
    for (int e = 0; e < m; e++) if (d[e] > 0) { f2[m2] = from[e]; t2[m2] = to[e]; len[m2++] = d[e]; }
    nw_graph_set(&g, n, m2, f2, t2, len);
    network_paths(&g, a->cpus, bc, harm, dsum, reach);
    for (int i = 0; i < n; i++) reached += reach[i];
    // In units of the average dissimilarity.
    if (reached > 0) average = (mi_sum(dsum, N, 0) / reached) / all;

    // Centralities, on the LCC. Degree is normalised by the number of other
    // nodes in the whole network; weighted degree isn't. Betweenness is
    // normalised by the LCC's size, and closeness' paths by its average
    // dissimilarity.
    mi_sum_t *w = (mi_sum_t *) memset(mi_alloc(N + 1, sizeof(mi_sum_t)), 0, (N + 1) * sizeof(mi_sum_t));
    for (int side = 0; side < 2; side++) for (int e = 0; e < m; e++) mi_sum_add(&w[side ? to[e] : from[e]], s[e]);
    double *ev = doubles((size_t) k), *es = doubles(M);
    for (int e = 0, q = 0; e < m; e++) if (a->in_lcc[from[e]]) es[q++] = s[e];
    nw_graph_set(&g, k, inside, f1, t1, es);
    network_eigen(&g, ev);
    for (int i = 0; i < n; i++) {
      if (!a->in_lcc[i]) continue;
      out[NW_DEGREE][i]      = a->weighted_degree ? mi_sum_get(w[i]) : links[i] / ((double) n - 1);
      out[NW_BETWEENNESS][i] = k > 2 ? bc[i] * 2 / (((double) k - 1) * ((double) k - 2)) : 0;
      out[NW_CLOSENESS][i]   = lcc * harm[i] / ((double) k - 1);
      out[NW_EIGENVECTOR][i] = ev[place[i]];
    }
  }

  // Hubs: above the quantile of every one of those centralities, over all nodes.
  int *above = ints(N);
  for (int i = 0; i < n; i++) a->hub[i] = m > 0;
  for (int c = 0; c < 4; c++) if (a->hubs[c]) {
    network_above(out[c], n, a->hub_quantile, above);
    for (int i = 0; i < n; i++) a->hub[i] &= above[i];
  }

  // Clusters, numbered in the order of their first feature; 0 for features
  // alone in theirs (as NetCoMi). Their modularity, unweighted, with cluster 0 as
  // one group; Barrat's clustering coefficient, averaged over the nodes with at
  // least two neighbours (0 when there are none).
  nw_graph_set(&g, n, m, from, to, s);
  for (int i = 0; i < n; i++) a->cluster[i] = 0;
  if (a->greedy && m > 0) {
    int    *mem = ints(N), *many = ints(N), *id = ints(N), n_id = 0, within = 0;
    double *tot = doubles(N), *sq = doubles(N);
    network_greedy(&g, mem, doubles(N));
    for (int i = 0; i < n; i++) many[mem[i]]++;
    for (int i = 0; i < n; i++) if (many[mem[i]] > 1) { if (!id[mem[i]]) id[mem[i]] = ++n_id; a->cluster[i] = id[mem[i]]; }
    for (int i = 0; i < n; i++) tot[a->cluster[i]] += links[i];
    for (int e = 0; e < m; e++) within += a->cluster[from[e]] == a->cluster[to[e]];
    for (int c = 0; c <= n_id; c++) { double share = tot[c] / (2 * (double) m); sq[c] = share * share; }
    modularity = within / (double) m - mi_sum(sq, (size_t) n_id + 1, 0);
  }
  if (m > 0) {
    double *cc = doubles(N);
    int     c  = 0;
    network_barrat(&g, cc);
    for (int i = 0; i < n; i++) if (!mi_isnan(cc[i])) cc[c++] = cc[i];
    if (c) clustering = mi_mean(cc, (size_t) c, 0);
  }

  for (int i = 0; i < n; i++) { out[NW_WITHIN][i] = out[NW_PARTICIPATION][i] = MI_NA_REAL; a->role[i] = 0; }
  if (a->greedy) {
    double *w = doubles(M);
    for (int e = 0; e < m; e++) w[e] = a->weighted_degree ? s[e] : 1;
    network_roles(n, m, from, to, w, a->cluster, a->cutoffs, out[NW_WITHIN], out[NW_PARTICIPATION], a->role);
  }

  // Natural connectivity of the weighted adjacency matrix with 1 on its diagonal
  // (NetCoMi's), normalised.
  network_natconn(&g, 0, nat);
  const double global[NW_GLOBAL] = { n, m, n > 1 ? m / pairs : MI_NA_REAL, a->positive_fraction, n_comp, k, all, average, clustering, modularity, nat[1] };
  memcpy(a->global, global, sizeof(global));
}

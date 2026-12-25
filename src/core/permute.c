// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * Sample permutations for the permutation tests (permanova(),
 * mrpp(), ...): either supplied, as a matrix, or random,
 * shuffled freely within strata.
 *
 * Permutation k (k >= 1) is drawn from its own PCG stream,
 * seeded with (seed, k), so permutations can be generated in
 * any order, by any thread, with the same results.
 * Permutation 0 is the identity: the observed statistics.
 */

#include "mieco_core.h"


//======================================================
// Sets up `ps` for n samples. All memory is mi_alloc()'d.
//
// perms:  n x n_perm 0-based permutations (one per
//         column), or NULL for random ones.
// strata: each sample's stratum, 0 .. n_strata - 1, or
//         NULL for free permutation.
// seed:   the seed for random permutations.
//======================================================
void perm_source_set(
    perm_source_t *ps, int n, const int *perms, const int *strata, int seed ) {

  ps->n     = n;
  ps->perms = perms;
  ps->seed  = (uint64_t) seed;

  int *order = (int *) mi_alloc(n, sizeof(int));
  int  ns    = 1;
  int *sbeg;

  if (!strata) {
    for (int a = 0; a < n; a++) order[a] = a;
    sbeg    = (int *) mi_alloc(2, sizeof(int));
    sbeg[0] = 0;
    sbeg[1] = n;
  }
  else {
    ns = 0;
    for (int a = 0; a < n; a++)
      if (strata[a] < 0 || strata[a] >= n) mi_error("Invalid strata codes."); // # nocov
      else if (strata[a] + 1 > ns) ns = strata[a] + 1;
    sbeg = (int *) mi_alloc(ns + 1, sizeof(int));
    for (int s = 0; s <= ns; s++) sbeg[s] = 0;
    for (int a = 0; a < n; a++) sbeg[strata[a] + 1]++;
    for (int s = 0; s < ns; s++) sbeg[s + 1] += sbeg[s];
    int *fill = (int *) mi_alloc(ns, sizeof(int));
    memcpy(fill, sbeg, (size_t) ns * sizeof(int));
    for (int a = 0; a < n; a++) order[fill[strata[a]]++] = a;
  }

  ps->order = order;
  ps->sbeg  = sbeg;
  ps->ns    = ns;
}


//======================================================
// Permutation k into p (length n). k = 0 is the identity.
// Safe to call from worker threads: no R API, and `ps` is
// only read.
//
// The meaning of p is the caller's: permanova() scatters
// (permuted row a is original row p[a], as vegan's G[p, p]),
// mrpp() gathers (sample a takes group g[p[a]], as vegan's
// grouping[p]). A supplied matrix is used as given.
//======================================================
void perm_source_get(const perm_source_t *ps, int k, int *p) {

  int n = ps->n;

  if (k == 0) {
    for (int a = 0; a < n; a++) p[a] = a;
    return;
  }

  if (ps->perms) {
    memcpy(p, ps->perms + (size_t) (k - 1) * n, (size_t) n * sizeof(int));
    return;
  }

  // Fisher-Yates shuffle within each stratum.
  pcg32_random_t rng;
  pcg32_seed_stream(&rng, ps->seed, (uint64_t) k);

  for (int a = 0; a < n; a++) p[a] = a;

  for (int s = 0; s < ps->ns; s++) {
    const int *idx = ps->order + ps->sbeg[s];
    int        len = ps->sbeg[s + 1] - ps->sbeg[s];
    for (int t = len - 1; t > 0; t--) {
      int u   = (int) pcg32_bounded(&rng, (uint32_t) t + 1);
      int tmp = p[idx[t]];
      p[idx[t]] = p[idx[u]];
      p[idx[u]] = tmp;
    }
  }
}


//======================================================
// The seed for pair `pair` (1, 2, ...) of a pairwise test
// (pairwise = TRUE), from the test's own seed: the top 31
// bits of a 64-bit mix (splitmix64's finalizer, Steele et
// al. 2014) of the two numbers side by side, seed in the
// high 32 bits and pair in the low 32. The mix is a
// bijection, so two (seed, pair) get the same value only
// by chance (one in 2^31).
//
// Until 2026-12 this was the first draw of PCG seeded with
// (seed ^ a constant, pair). That draw doesn't depend on
// the low 27 bits of PCG's state, which is where the
// stream number lands, so it depended only on
// (seed ^ constant) + 2 * pair: seed 3's pair 1 was seed
// 1's pair 2, and so on.
//======================================================
int pair_seed(int seed, int pair) {

  uint64_t z = ((uint64_t) (uint32_t) seed << 32) | (uint64_t) (uint32_t) pair;

  z ^= 0x9E3779B97F4A7C15ULL;
  z  = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z  = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  z ^= z >> 31;

  return (int) (z >> 33);
}

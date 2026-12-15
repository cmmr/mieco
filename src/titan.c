// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * Threshold Indicator Taxa ANalysis (TITAN; Baker & King 2010): each
 * taxon's indicator value (Dufrene & Legendre 1997) for every split of the
 * samples sorted along a gradient, standardized into z scores by
 * permutation; sums of z over decreasing and increasing taxa; and
 * bootstrap resamples of the whole analysis. Written from the papers and
 * from the documentation and outputs of TITAN2 (GPL-2; no code from it).
 * See plans/titan.md, which records each convention and the output that
 * settled it.
 *
 * A "replicate" is an arrangement of samples along the gradient: map[r]
 * is the sample whose taxa sit at position r (r = 0 .. n - 1). Split k
 * (k = 0 .. K - 1, K = n - 2 ms + 1) puts positions 0 .. g - 1 in group 1
 * and the rest in group 2, with g = ms + k. For one taxon, its values are
 * read along map once forward (prefix sums S1, P1) and once backward
 * (suffix sums S2, P2): O(n) for every split at once. For a taxon with
 * means m1 = S1 / n1, m2 = S2 / n2 (IndVal.g; S1, S2 for IndVal),
 *
 *   IV1 = 100 m1 / (m1 + m2) P1 / n1,   IV2 likewise,
 *
 * the taxon's IndVal is max(IV1, IV2) and its group 1, 2, or 0 when they
 * are equal (or the taxon is absent: both 0).
 *
 * Permutations rearrange the samples (map_p[r] = p[map[r]], sample s
 * taking the taxa of sample p[s]) and every split is read off the same
 * arrangement: each split's permuted group 1 is a uniformly random set of
 * its size, as in TITAN2, which draws every split's permutations apart.
 * z = (IV - mean) / sd of the permuted IndVals (sd with n_perm - 1; z = 0
 * when sd is 0 and IV equals the mean), p = (1 + #{perm >= IV}) /
 * (1 + n_perm), values within a relative 1e-12 of IV counting as ties.
 *
 * Determinism. Observed: taxa are independent, each with its permutations
 * in order. Bootstraps: each is one task (its resample, tie order and
 * permutations from its own PCG streams), computed by one thread and
 * written to its own slots. So results are identical for any number of
 * threads.
 */

#include "mieco.h"

#define TT_TOL 1e-12     // Relative tolerance for ties with the observed IndVal.
#define TT_FT  8         // Taxa per task (observed).
#define TT_MIN_PRESENT 3 // Taxa in fewer samples are left out (TITAN2's rule).


//------------------------------------------------------
// The shared, read-only problem.
//------------------------------------------------------
typedef struct {
  int           n, D, ms, K;  // Samples, taxa, min split, splits.
  const int    *fpos;         // Taxon f's values: fval[fpos[f] ..
  const int    *fsam;         //   fpos[f + 1] - 1], of samples fsam[...].
  const double *fval;
  const int    *use;          // Whether each taxon is analysed.
  const double *grad;         // Each sample's gradient value.
  int           total;        // 1: IndVal (total abundance), 0: IndVal.g.
  int           by_z;         // Change point by z (1) or by IndVal (0).
  int           n_perm;
  int           split;        // Permute each split apart (1) or the gradient (0).
  uint64_t      seed;
} tt_prob_t;


// Per-thread scratch.
typedef struct {
  double *dense;   // n: the taxon's value in each sample (0 elsewhere).
  double *ssuf;    // n + 1
  int    *psuf;    // n + 1
  double *ivp;     // n_perm x K permuted IndVals.
  double *iv;      // K
  int    *grp;     // K
  double *z;       // K
  double *pv;      // K
  double *nzv;     // n: the taxon's non-zero values along the gradient.
  // Bootstraps only.
  int    *maps;    // n_perm x n arrangements.
  int    *base;    // n
  double *xs;      // n sorted gradient values
  int    *pp;      // n
  double *s1, *s2; // K sums of z
  void   *pairs;   // n (value, index) pairs
} tt_work_t;


typedef struct { double v; int i; } tt_pair_t;

static int tt_cmp(const void *a, const void *b) {
  const tt_pair_t *x = (const tt_pair_t *) a, *y = (const tt_pair_t *) b;
  if (x->v < y->v) return -1;
  if (x->v > y->v) return  1;
  return (x->i > y->i) - (x->i < y->i);
}


//------------------------------------------------------
// Sorts samples s[0 .. n - 1] (sample ids) by their
// gradient values, puts each run of equal values in a
// random order from rng, and writes the samples to base
// and their values to xs.
//------------------------------------------------------
static void tt_sort(
    const double *grad, const int *s, int n, pcg32_random_t *rng,
    tt_pair_t *pr, int *base, double *xs ) {

  for (int r = 0; r < n; r++) { pr[r].v = grad[s[r]]; pr[r].i = r; }
  qsort(pr, (size_t) n, sizeof(tt_pair_t), tt_cmp);
  for (int r = 0; r < n; r++) { base[r] = s[pr[r].i]; xs[r] = pr[r].v; }

  for (int a = 0; a < n; ) {
    int b = a + 1;
    while (b < n && xs[b] == xs[a]) b++;
    for (int t = b - a - 1; t > 0; t--) {
      int u   = a + (int) pcg32_bounded(rng, (uint32_t) t + 1);
      int tmp = base[a + t];
      base[a + t] = base[u];
      base[u]     = tmp;
    }
    a = b;
  }
}


// A Fisher-Yates shuffle of 0 .. n - 1 from PCG stream
// (seed, k): perm_source_get()'s, without strata.
static void tt_shuffle(int *p, int n, uint64_t seed, uint64_t k) {
  pcg32_random_t rng;
  pcg32_srandom_r(&rng, seed, k);
  for (int a = 0; a < n; a++) p[a] = a;
  for (int t = n - 1; t > 0; t--) {
    int u   = (int) pcg32_bounded(&rng, (uint32_t) t + 1);
    int tmp = p[t];
    p[t] = p[u];
    p[u] = tmp;
  }
}


// A uniform integer in 0 .. bound - 1, exactly: Lemire's (2019) nearly
// divisionless method (a division only when a rejection is possible), as
// assembly.c's bounded32(). For the draws of permute = 'split'.
static inline uint32_t tt_bounded(pcg32_random_t *rng, uint32_t bound) {
  uint64_t m = (uint64_t) pcg32_random_r(rng) * bound;
  uint32_t l = (uint32_t) m;
  if (l < bound) {
    uint32_t t = (uint32_t) (-bound) % bound;
    while (l < t) {
      m = (uint64_t) pcg32_random_r(rng) * bound;
      l = (uint32_t) m;
    }
  }
  return (uint32_t) (m >> 32);
}


// Bootstrap b's seed (b >= 1), from the analysis's seed:
// SplitMix64's finalizer of both, so that no two (seed, b)
// share one. (The first output of PCG seeded with
// (seed, b) won't do: (s, b + 1) and (s - 2, b) give
// nearly the same state, and the same first output.)
static uint64_t tt_boot_seed(uint64_t seed, int b) {
  uint64_t z = seed * 0x9E3779B97F4A7C15ULL + (uint64_t) b * 0xD1B54A32D192ED03ULL;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}


// A taxon's IndVal for a split, from its sums and numbers
// of samples present below (s1, p1, of n1) and above (s2,
// p2, of n2); its group into *grp, if not NULL.
static inline double tt_ivval(
    const tt_prob_t *P, double s1, int p1, int n1, double s2, int p2, int n2, int *grp ) {
  double a, b;
  if (P->total) { a = s1; b = s2; }
  else          { a = s1 / n1; b = s2 / n2; }
  double den = a + b, i1 = 0, i2 = 0;
  if (den > 0) {
    i1 = 100 * (a / den) * ((double) p1 / n1);
    i2 = 100 * (b / den) * ((double) p2 / n2);
  }
  if (grp) *grp = (i1 > i2) ? 1 : (i2 > i1) ? 2 : 0;
  return (i1 >= i2) ? i1 : i2;
}


//------------------------------------------------------
// One taxon's IndVal at every split of arrangement map,
// from its values in w->dense. Writes iv (K) and, if not
// NULL, grp (K).
//------------------------------------------------------
static void tt_iv(const tt_prob_t *P, tt_work_t *w, const int *map, double *iv, int *grp) {

  int     n = P->n, ms = P->ms;
  double *dense = w->dense, *ssuf = w->ssuf;
  int    *psuf  = w->psuf;

  ssuf[n] = 0;
  psuf[n] = 0;
  for (int r = n - 1; r >= ms; r--) {
    double v = dense[map[r]];
    ssuf[r] = ssuf[r + 1] + v;
    psuf[r] = psuf[r + 1] + (v > 0);
  }

  double s1 = 0;
  int    p1 = 0;
  for (int r = 0; r < n - ms; r++) {
    double v = dense[map[r]];
    s1 += v;
    p1 += (v > 0);
    int g = r + 1;
    if (g < ms) continue;
    int k  = g - ms;
    int n1 = g, n2 = n - g;
    iv[k] = tt_ivval(P, s1, p1, n1, ssuf[g], psuf[g], n2, grp ? grp + k : NULL);
  }
}


//------------------------------------------------------
// Taxon f in the replicate with arrangement map0: IndVal
// and group at every split (w->iv, w->grp), z (w->z) and
// p (w->pv). The permuted IndVals come from the
// arrangements maps (n_perm x n; permute = 'gradient'),
// or (maps NULL; permute = 'split') from random groups
// drawn for each split apart: for permutation q of split
// k, each sample that has the taxon is in group 1 with
// probability (group 1's places left) / (samples left),
// in turn (selection sampling: a uniformly random group 1
// of g samples, of which only those with the taxon are
// visited), from PCG stream (rs ^ a constant, f).
//------------------------------------------------------
static void tt_taxon(
    const tt_prob_t *P, tt_work_t *w, int f, const int *map0, const int *maps, uint64_t rs ) {

  int n = P->n, K = P->K, np = P->n_perm, ms = P->ms;

  for (int e = P->fpos[f]; e < P->fpos[f + 1]; e++)
    if (P->fval[e] > 0) w->dense[P->fsam[e]] = P->fval[e];

  tt_iv(P, w, map0, w->iv, w->grp);

  if (maps) {
    for (int q = 0; q < np; q++)
      tt_iv(P, w, maps + (size_t) q * n, w->ivp + (size_t) q * K, NULL);
  }
  else {
    double *nzv = w->nzv;
    int     m   = 0;
    for (int r = 0; r < n; r++) {
      double v = w->dense[map0[r]];
      if (v > 0) nzv[m++] = v;
    }
    pcg32_random_t rng;
    pcg32_srandom_r(&rng, rs ^ 0xA0761D6478BD642FULL, (uint64_t) f);
    for (int k = 0; k < K; k++) {
      int g = ms + k;
      for (int q = 0; q < np; q++) {
        double s1 = 0, s2 = 0;
        int    p1 = 0, r1 = g;
        for (int j = 0; j < m; j++) {
          if ((int) tt_bounded(&rng, (uint32_t) (n - j)) < r1) { s1 += nzv[j]; p1++; r1--; }
          else                                                  { s2 += nzv[j]; }
        }
        w->ivp[(size_t) q * K + k] = tt_ivval(P, s1, p1, g, s2, m - p1, n - g, NULL);
      }
    }
  }

  for (int e = P->fpos[f]; e < P->fpos[f + 1]; e++) w->dense[P->fsam[e]] = 0;

  for (int k = 0; k < K; k++) {
    double      obs = w->iv[k];
    long double s   = 0;
    for (int q = 0; q < np; q++) s += w->ivp[(size_t) q * K + k];
    long double m = s / np, ss = 0;
    double lim = obs - TT_TOL * fabs(obs);
    int    cnt = 0;
    for (int q = 0; q < np; q++) {
      double v = w->ivp[(size_t) q * K + k];
      long double d = v - m;
      ss += d * d;
      if (v >= lim) cnt++;
    }
    double sd   = (double) sqrtl(ss / (np - 1));
    double diff = (double) ((long double) obs - m);
    if (sd > 0)         w->z[k] = diff / sd;
    else if (diff == 0) w->z[k] = 0;
    else                w->z[k] = diff > 0 ? R_PosInf : R_NegInf;
    w->pv[k] = (1.0 + cnt) / (1.0 + np);
  }
}


// The change point of a taxon: the first split of the
// largest z, or of the largest IndVal.
static int tt_best(const tt_prob_t *P, const tt_work_t *w) {
  const double *v = P->by_z ? w->z : w->iv;
  int    best = 0;
  double top  = R_NegInf;
  for (int k = 0; k < P->K; k++)
    if (v[k] > top) { top = v[k]; best = k; }
  return best;
}


// The first split of the largest sum.
static int tt_argmax(const double *v, int K) {
  int    best = 0;
  double top  = R_NegInf;
  for (int k = 0; k < K; k++)
    if (v[k] > top) { top = v[k]; best = k; }
  return best;
}


static void tt_work_alloc(const tt_prob_t *P, tt_work_t *w, int boot) {
  int n = P->n, K = P->K, np = P->n_perm;
  w->dense = (double *) R_alloc((size_t) n, sizeof(double));
  memset(w->dense, 0, (size_t) n * sizeof(double));
  w->ssuf  = (double *) R_alloc((size_t) n + 1, sizeof(double));
  w->psuf  = (int *)    R_alloc((size_t) n + 1, sizeof(int));
  w->ivp   = (double *) R_alloc((size_t) np * K, sizeof(double));
  w->iv    = (double *) R_alloc((size_t) K, sizeof(double));
  w->grp   = (int *)    R_alloc((size_t) K, sizeof(int));
  w->z     = (double *) R_alloc((size_t) K, sizeof(double));
  w->pv    = (double *) R_alloc((size_t) K, sizeof(double));
  w->nzv   = (double *) R_alloc((size_t) n, sizeof(double));
  if (boot) {
    w->maps  = P->split ? NULL : (int *) R_alloc((size_t) np * n, sizeof(int));
    w->base  = (int *)    R_alloc((size_t) n, sizeof(int));
    w->xs    = (double *) R_alloc((size_t) n, sizeof(double));
    w->pp    = (int *)    R_alloc((size_t) n, sizeof(int));
    w->s1    = (double *) R_alloc((size_t) K, sizeof(double));
    w->s2    = (double *) R_alloc((size_t) K, sizeof(double));
    w->pairs = R_alloc((size_t) n, sizeof(tt_pair_t));
  }
}


//------------------------------------------------------
// Shared with the worker threads.
//------------------------------------------------------
static const tt_prob_t *tt_P;
static tt_work_t       *tt_W;        // Per-thread scratch.
static const int       *tt_map0;     // Observed arrangement.
static const int       *tt_maps;     // Observed permutations (n_perm x n), or NULL.
static uint64_t         tt_rs0;      // The observed replicate's seed (permute = 'split').
static int              tt_t0, tt_t1; // Tasks of this round.
static int              tt_next;     // The next task to claim.

// Observed results (D x K each, column-major by split).
static double *tt_oiv, *tt_oz, *tt_op;
static int    *tt_ogrp;

// Bootstrap results.
static int     tt_phase;             // 1: per taxon; 2: filtered sums.
static const int *tt_ind;            // Each taxon's indicator group (0, 1, 2).
static double *tt_bcp, *tt_bz, *tt_bp; // D x B
static int    *tt_bgrp;              // D x B
static double *tt_bsum;              // B x 4: sum(z-), sum(z+), filtered ones.
static int     tt_B;
static double *tt_zst;               // Phase 1's z profiles (B x n_use x K), or NULL.
static double *tt_bspl;              // Each bootstrap's split values (B x K), with tt_zst.
static const int *tt_uidx;           // Each taxon's position among those analysed.
static int     tt_nuse;


static int tt_claim(void) {
  return __atomic_fetch_add(&tt_next, 1, __ATOMIC_RELAXED);
}


// Observed taxa, in tasks of TT_FT taxa.
static void *tt_obs_worker(void *arg) {

  int thread_i = ((worker_t *) arg)->i;
  const tt_prob_t *P = tt_P;
  tt_work_t *w = tt_W + thread_i;
  int D = P->D, K = P->K;

  for (int t = tt_t0 + tt_claim(); t < tt_t1; t = tt_t0 + tt_claim()) {
    int f0 = t * TT_FT, f1 = f0 + TT_FT;
    if (f1 > D) f1 = D;
    for (int f = f0; f < f1; f++) {
      if (!P->use[f]) continue;
      tt_taxon(P, w, f, tt_map0, tt_maps, tt_rs0);
      for (int k = 0; k < K; k++) {
        size_t o = f + (size_t) D * k;
        tt_oiv[o]  = w->iv[k];
        tt_ogrp[o] = w->grp[k];
        tt_oz[o]   = w->z[k];
        tt_op[o]   = w->pv[k];
      }
    }
  }

  return NULL;
}


// Bootstrap b (1-based): its resample and permutations,
// then every analysed taxon (phase 1) or the indicator
// taxa's z sums (phase 2).
static void tt_boot(const tt_prob_t *P, tt_work_t *w, int b) {

  int      n = P->n, K = P->K, D = P->D, np = P->n_perm, ms = P->ms;
  uint64_t sb = tt_boot_seed(P->seed, b);

  pcg32_random_t rng;
  pcg32_srandom_r(&rng, sb, 0);
  int *draw = w->pp;
  for (int r = 0; r < n; r++) draw[r] = (int) pcg32_bounded(&rng, (uint32_t) n);
  tt_sort(P->grad, draw, n, &rng, (tt_pair_t *) w->pairs, w->base, w->xs);

  if (!P->split)
    for (int q = 0; q < np; q++) {
      int *m = w->maps + (size_t) q * n;
      tt_shuffle(w->pp, n, sb, (uint64_t) q + 1);
      for (int r = 0; r < n; r++) m[r] = w->base[w->pp[r]];
    }

  for (int k = 0; k < K; k++) { w->s1[k] = 0; w->s2[k] = 0; }

  for (int f = 0; f < D; f++) {
    if (!P->use[f]) continue;
    if (tt_phase == 2 && tt_ind[f] == 0) continue;
    tt_taxon(P, w, f, w->base, P->split ? NULL : w->maps, sb);
    if (tt_phase == 1) {
      int    k   = tt_best(P, w);
      size_t o   = f + (size_t) D * (b - 1);
      tt_bcp[o]  = (w->xs[ms + k - 1] + w->xs[ms + k]) / 2;
      tt_bgrp[o] = w->grp[k];
      tt_bz[o]   = w->z[k];
      tt_bp[o]   = w->pv[k];
      if (tt_zst)
        memcpy(tt_zst + ((size_t) (b - 1) * tt_nuse + tt_uidx[f]) * K, w->z, (size_t) K * sizeof(double));
      for (int j = 0; j < K; j++) {
        if      (w->grp[j] == 1) w->s1[j] += w->z[j];
        else if (w->grp[j] == 2) w->s2[j] += w->z[j];
      }
    }
    else {
      double *s = (tt_ind[f] == 1) ? w->s1 : w->s2;
      for (int j = 0; j < K; j++) s[j] += w->z[j];
    }
  }

  if (tt_zst)
    for (int k = 0; k < K; k++)
      tt_bspl[(size_t) (b - 1) * K + k] = (w->xs[ms + k - 1] + w->xs[ms + k]) / 2;

  int c = (tt_phase == 1) ? 0 : 2;
  int k1 = tt_argmax(w->s1, K), k2 = tt_argmax(w->s2, K);
  tt_bsum[(b - 1) + (size_t) tt_B * c]       = (w->xs[ms + k1 - 1] + w->xs[ms + k1]) / 2;
  tt_bsum[(b - 1) + (size_t) tt_B * (c + 1)] = (w->xs[ms + k2 - 1] + w->xs[ms + k2]) / 2;
}


static void *tt_boot_worker(void *arg) {
  int thread_i = ((worker_t *) arg)->i;
  tt_work_t *w = tt_W + thread_i;
  for (int t = tt_t0 + tt_claim(); t < tt_t1; t = tt_t0 + tt_claim())
    tt_boot(tt_P, w, t + 1);
  return NULL;
}


// Runs tasks 0 .. n_tasks - 1 of `func` on up to nt
// threads, in rounds of about `per_round` tasks, checking
// for interrupts between rounds.
static void tt_run(pthread_func_t func, int n_tasks, int nt, int per_round) {
  if (per_round < nt) per_round = nt;
  for (int t0 = 0; t0 < n_tasks; t0 += per_round) {
    tt_t0   = t0;
    tt_t1   = (t0 + per_round < n_tasks) ? t0 + per_round : n_tasks;
    tt_next = 0;
    int r_nt = (tt_t1 - tt_t0 < nt) ? tt_t1 - tt_t0 : nt;
    run_parallel(func, r_nt, r_nt > 1 ? 100 : 1);
    if (tt_t1 < n_tasks) R_CheckUserInterrupt();
  }
}


//======================================================
// R interface.
//
// counts, margin: the table (any type ecomatrix reads).
// grad:      each sample's gradient value (double, no NA).
// min_split: the fewest samples on either side.
// total:     TRUE for IndVal, FALSE for IndVal.g.
// by_z:      change points by z (TRUE) or IndVal.
// split:     permute each split apart (TRUE, TITAN2's) or
//            the samples along the gradient (FALSE).
// perms:     n x n_perm 0-based permutations, or NULL.
// seed, n_perm, n_boot: integers.
// alpha, min_purity, min_reliability: the indicators'
//            criteria (doubles).
// store_max: the most bytes of z profiles to keep (below).
// n_threads: integer.
//
// Returns list(npres, order, x, iv, grp, z, p, best, bcp,
// bgrp, bz, bp, ind, bsum): each taxon's number of
// samples present (those in fewer than 3 are left out,
// with NA results), the observed arrangement (1-based
// samples along the gradient) and its sorted values, the
// D x K profiles, each taxon's change point (1-based
// split), the D x B bootstrap change points and groups,
// z and p there, each taxon's indicator group (0: not an
// indicator; 1: z-; 2: z+), and the B x 4 positions of
// the bootstraps' sum(z-), sum(z+), and filtered sum(z-)
// and sum(z+) maxima (NA for a group without indicators).
//
// The filtered sums need the indicators, known only after
// every bootstrap: the bootstraps' z profiles are kept
// when they take at most store_max bytes (256 MB unless
// the option mieco.titan_store says otherwise: the tests
// set 0 to check that both ways agree), and the
// bootstraps are otherwise run again (the same streams)
// for the indicator taxa alone. Both give the same sums,
// added in the same order.
//======================================================
SEXP C_titan(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_grad, SEXP sexp_min_split,
    SEXP sexp_total, SEXP sexp_by_z, SEXP sexp_split, SEXP sexp_perms,
    SEXP sexp_seed, SEXP sexp_n_perm, SEXP sexp_n_boot, SEXP sexp_alpha,
    SEXP sexp_min_purity, SEXP sexp_min_rel, SEXP sexp_store_max, SEXP sexp_n_threads ) {

  int    ms        = asInteger(sexp_min_split);
  int    n_perm    = asInteger(sexp_n_perm);
  int    n_boot    = asInteger(sexp_n_boot);
  int    n_threads = asInteger(sexp_n_threads);
  int    seed      = asInteger(sexp_seed);
  double alpha     = asReal(sexp_alpha);
  double min_pur   = asReal(sexp_min_purity);
  double min_rel   = asReal(sexp_min_rel);

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_threads, &tab);
  int n = tab.n, D = tab.D;

  if (ms < 1 || n < 2 * ms || n_perm < 2 || n_boot < 0 || LENGTH(sexp_grad) != n)
    error("Invalid arguments to C_titan()."); // # nocov

  int nnz = tab.fpos[D];
  for (int e = 0; e < nnz; e++) {
    double v = tab.fval[e];
    if (ISNAN(v) || v < 0 || !R_FINITE(v))
      mieco_input_error("counts", NULL, "`counts` must not contain NAs, negative or infinite values.");
  }

  // Taxa in fewer than TT_MIN_PRESENT samples are left out.
  int K = n - 2 * ms + 1;
  SEXP sexp_npres = PROTECT(allocVector(INTSXP, D));
  int *npres = INTEGER(sexp_npres);
  int *use   = (int *) R_alloc((size_t) D + 1, sizeof(int));
  int *uidx  = (int *) R_alloc((size_t) D + 1, sizeof(int));
  int  n_use = 0;
  for (int f = 0; f < D; f++) {
    int c = 0;
    for (int e = tab.fpos[f]; e < tab.fpos[f + 1]; e++) c += tab.fval[e] > 0;
    npres[f] = c;
    use[f]   = c >= TT_MIN_PRESENT;
    uidx[f]  = use[f] ? n_use++ : -1;
  }

  tt_prob_t P = {
    n, D, ms, K, tab.fpos, tab.fsam, tab.fval, use, REAL(sexp_grad),
    asLogical(sexp_total) == TRUE, asLogical(sexp_by_z) == TRUE, n_perm,
    asLogical(sexp_split) == TRUE, (uint64_t) seed };
  tt_P = &P;

  // Work per taxon and replicate.
  double per_rep = P.split ? (double) n_perm * K * ((double) nnz / (D > 0 ? D : 1) + 1) * 4 + (double) n * 4
                           : (double) (n_perm + 1) * n * 4;

  int nt_max = n_threads < 1 ? 1 : n_threads;
  tt_W = (tt_work_t *) R_alloc((size_t) nt_max, sizeof(tt_work_t));


  //--------------------------------------------------
  // The observed arrangement and its permutations.
  //--------------------------------------------------
  SEXP sexp_order = PROTECT(allocVector(INTSXP,  n));
  SEXP sexp_x     = PROTECT(allocVector(REALSXP, n));
  int    *map0 = INTEGER(sexp_order);
  double *xs   = REAL(sexp_x);
  {
    int *s = (int *) R_alloc((size_t) n, sizeof(int));
    for (int r = 0; r < n; r++) s[r] = r;
    pcg32_random_t rng;
    pcg32_srandom_r(&rng, P.seed, 0);
    tt_sort(P.grad, s, n, &rng, (tt_pair_t *) R_alloc((size_t) n, sizeof(tt_pair_t)), map0, xs);
  }

  int *maps = P.split ? NULL : (int *) R_alloc((size_t) n_perm * n, sizeof(int));
  if (maps) {
    perm_source_t ps;
    perm_source_init(&ps, n, sexp_perms, R_NilValue, seed);
    int *pp = (int *) R_alloc((size_t) n, sizeof(int));
    for (int q = 0; q < n_perm; q++) {
      perm_source_get(&ps, q + 1, pp);
      int *m = maps + (size_t) q * n;
      for (int r = 0; r < n; r++) m[r] = pp[map0[r]];
    }
  }


  //--------------------------------------------------
  // The observed analysis.
  //--------------------------------------------------
  SEXP sexp_iv   = PROTECT(allocMatrix(REALSXP, D, K));
  SEXP sexp_grp  = PROTECT(allocMatrix(INTSXP,  D, K));
  SEXP sexp_z    = PROTECT(allocMatrix(REALSXP, D, K));
  SEXP sexp_p    = PROTECT(allocMatrix(REALSXP, D, K));
  SEXP sexp_best = PROTECT(allocVector(INTSXP,  D));
  tt_oiv  = REAL(sexp_iv);
  tt_ogrp = INTEGER(sexp_grp);
  tt_oz   = REAL(sexp_z);
  tt_op   = REAL(sexp_p);
  for (size_t o = 0; o < (size_t) D * K; o++) {
    tt_oiv[o] = NA_REAL; tt_oz[o] = NA_REAL; tt_op[o] = NA_REAL; tt_ogrp[o] = NA_INTEGER;
  }

  tt_map0 = map0;
  tt_maps = maps;
  tt_rs0  = tt_boot_seed(P.seed, 0);

  {
    int n_tasks = (D + TT_FT - 1) / TT_FT;
    int nt = threads_for(nt_max, per_rep * n_use, 1e6);
    if (nt > n_tasks) nt = n_tasks;
    if (nt < 1) nt = 1;
    for (int t = 0; t < nt; t++) tt_work_alloc(&P, tt_W + t, 0);
    double per_task = per_rep * TT_FT;
    double rounds   = 1e8 * nt / (per_task + 1);
    tt_run(tt_obs_worker, n_tasks, nt, rounds < n_tasks ? (int) rounds : n_tasks);
  }

  // Each taxon's change point, and its group there.
  int *best = INTEGER(sexp_best);
  int *ogrp = (int *) R_alloc((size_t) D + 1, sizeof(int));
  for (int f = 0; f < D; f++) {
    best[f] = NA_INTEGER;
    ogrp[f] = 0;
    if (!use[f]) continue;
    const double *v = P.by_z ? tt_oz : tt_oiv;
    int    bk  = 0;
    double top = R_NegInf;
    for (int k = 0; k < K; k++)
      if (v[f + (size_t) D * k] > top) { top = v[f + (size_t) D * k]; bk = k; }
    best[f] = bk + 1;
    ogrp[f] = tt_ogrp[f + (size_t) D * bk];
  }


  //--------------------------------------------------
  // Bootstraps.
  //--------------------------------------------------
  SEXP sexp_bcp  = PROTECT(allocMatrix(REALSXP, D, n_boot));
  SEXP sexp_bgrp = PROTECT(allocMatrix(INTSXP,  D, n_boot));
  SEXP sexp_bz   = PROTECT(allocMatrix(REALSXP, D, n_boot));
  SEXP sexp_bp   = PROTECT(allocMatrix(REALSXP, D, n_boot));
  SEXP sexp_ind  = PROTECT(allocVector(INTSXP,  D));
  SEXP sexp_bsum = PROTECT(allocMatrix(REALSXP, n_boot, 4));
  tt_bcp  = REAL(sexp_bcp);
  tt_bgrp = INTEGER(sexp_bgrp);
  tt_bz   = REAL(sexp_bz);
  tt_bp   = REAL(sexp_bp);
  tt_bsum = REAL(sexp_bsum);
  tt_B    = n_boot;
  for (size_t o = 0; o < (size_t) D * n_boot; o++) {
    tt_bcp[o] = NA_REAL; tt_bz[o] = NA_REAL; tt_bp[o] = NA_REAL; tt_bgrp[o] = NA_INTEGER;
  }
  for (size_t o = 0; o < (size_t) n_boot * 4; o++) tt_bsum[o] = NA_REAL;
  int *ind = INTEGER(sexp_ind);
  for (int f = 0; f < D; f++) ind[f] = 0;

  if (n_boot > 0) {

    tt_uidx = uidx;
    tt_nuse = n_use;
    double bytes = (double) n_boot * n_use * K * sizeof(double);
    tt_zst  = (bytes <= asReal(sexp_store_max) && n_use > 0) ? (double *) R_alloc((size_t) n_boot * n_use * K, sizeof(double)) : NULL;
    tt_bspl = tt_zst ? (double *) R_alloc((size_t) n_boot * K, sizeof(double)) : NULL;

    tt_phase = 1;
    double per_boot = per_rep * n_use + (double) n_perm * n * 10;
    int nb = threads_for(nt_max, per_boot * n_boot, 1e6);
    if (nb > n_boot) nb = n_boot;
    if (nb < 1) nb = 1;
    for (int t = 0; t < nb; t++) tt_work_alloc(&P, tt_W + t, 1);
    double rounds_b = 1e8 * nb / (per_boot + 1);
    tt_run(tt_boot_worker, n_boot, nb, rounds_b < n_boot ? (int) rounds_b : n_boot);

    // Purity, reliability, and the indicators.
    int any1 = 0, any2 = 0;
    for (int f = 0; f < D; f++) {
      if (!use[f] || ogrp[f] == 0) continue;
      int cp = 0, cr = 0;
      for (int b = 0; b < n_boot; b++) {
        size_t o = f + (size_t) D * b;
        cp += tt_bgrp[o] == ogrp[f];
        cr += tt_bp[o] <= alpha;
      }
      if ((double) cp / n_boot >= min_pur && (double) cr / n_boot >= min_rel) {
        ind[f] = ogrp[f];
        if (ind[f] == 1) any1 = 1; else any2 = 1;
      }
    }

    // The filtered sums.
    if (any1 || any2) {
      if (tt_zst) {
        double *s1 = (double *) R_alloc((size_t) K, sizeof(double));
        double *s2 = (double *) R_alloc((size_t) K, sizeof(double));
        for (int b = 0; b < n_boot; b++) {
          for (int k = 0; k < K; k++) { s1[k] = 0; s2[k] = 0; }
          for (int f = 0; f < D; f++) {
            if (!use[f] || ind[f] == 0) continue;
            const double *z = tt_zst + ((size_t) b * n_use + uidx[f]) * K;
            double *s = (ind[f] == 1) ? s1 : s2;
            for (int k = 0; k < K; k++) s[k] += z[k];
          }
          const double *spl = tt_bspl + (size_t) b * K;
          tt_bsum[b + (size_t) n_boot * 2] = spl[tt_argmax(s1, K)];
          tt_bsum[b + (size_t) n_boot * 3] = spl[tt_argmax(s2, K)];
        }
      }
      else {
        int n_ind = 0;
        for (int f = 0; f < D; f++) n_ind += ind[f] != 0;
        tt_ind   = ind;
        tt_phase = 2;
        double per_boot2 = per_rep * n_ind + (double) n_perm * n * 10;
        double rounds_2  = 1e8 * nb / (per_boot2 + 1);
        tt_run(tt_boot_worker, n_boot, nb, rounds_2 < n_boot ? (int) rounds_2 : n_boot);
      }
      for (int b = 0; b < n_boot; b++) {
        if (!any1) tt_bsum[b + (size_t) n_boot * 2] = NA_REAL;
        if (!any2) tt_bsum[b + (size_t) n_boot * 3] = NA_REAL;
      }
    }
    tt_zst = NULL;
  }

  for (int r = 0; r < n; r++) map0[r]++;

  const char *names[] = {
    "npres", "order", "x", "iv", "grp", "z", "p", "best", "bcp", "bgrp", "bz", "bp", "ind", "bsum", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0,  sexp_npres);
  SET_VECTOR_ELT(sexp_result, 1,  sexp_order);
  SET_VECTOR_ELT(sexp_result, 2,  sexp_x);
  SET_VECTOR_ELT(sexp_result, 3,  sexp_iv);
  SET_VECTOR_ELT(sexp_result, 4,  sexp_grp);
  SET_VECTOR_ELT(sexp_result, 5,  sexp_z);
  SET_VECTOR_ELT(sexp_result, 6,  sexp_p);
  SET_VECTOR_ELT(sexp_result, 7,  sexp_best);
  SET_VECTOR_ELT(sexp_result, 8,  sexp_bcp);
  SET_VECTOR_ELT(sexp_result, 9,  sexp_bgrp);
  SET_VECTOR_ELT(sexp_result, 10, sexp_bz);
  SET_VECTOR_ELT(sexp_result, 11, sexp_bp);
  SET_VECTOR_ELT(sexp_result, 12, sexp_ind);
  SET_VECTOR_ELT(sexp_result, 13, sexp_bsum);
  UNPROTECT(15);
  return sexp_result;
}

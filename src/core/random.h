// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Random numbers: the core's one generator, its streams, and the draws made
// from them. Every binding, every platform and any number of threads get
// the same numbers (plans/core_random.md).
//
// The generator is PCG32 (pcg_basic.c). A piece of work that can be done on
// its own (a permutation, a sample, a bootstrap draw, a feature) has its own
// stream, named by the call's `seed` and a number that the kernel counts,
// never by the thread that does it. rng_seed(), or pcg32_seed_stream() where
// only integers are drawn, starts the stream; nothing else may turn a user's
// seed into PCG's state. (pcg32_srandom_r() itself is for constants, and for
// the loop of umap.c that must be uwot's.)
//
// Logarithms and exponentials are fixed_math.h's, and the rest is what
// IEEE 754 rounds one way, so a draw is the same bits everywhere.
//
// mieco_core.h includes this file.

#ifndef MIECO_RANDOM_H
#define MIECO_RANDOM_H

#include <stdint.h>
#include "pcg_basic.h"

typedef struct {
  pcg32_random_t pcg;
  int            has_spare;   // rng_norm()'s second value of a pair
  double         spare;
} rng_t;


//======================================================
// Streams (random.c).
//======================================================

void pcg32_seed_stream(pcg32_random_t *rng, uint64_t seed, uint64_t stream);
void rng_seed(rng_t *r, uint64_t seed, uint64_t stream);


//======================================================
// Integers.
//======================================================

// A uniform integer in 0 .. bound - 1 (bound >= 1), exactly: Lemire's
// (2019) nearly divisionless method (a division only when a rejection is
// possible).
static inline uint32_t pcg32_below (pcg32_random_t *rng, uint32_t bound) {
  uint64_t m = (uint64_t) pcg32_random_r(rng) * bound;
  uint32_t l = (uint32_t) m;
  if (l < bound) {
    uint32_t t = (uint32_t) (0u - bound) % bound;
    while (l < t) {
      m = (uint64_t) pcg32_random_r(rng) * bound;
      l = (uint32_t) m;
    }
  }
  return (uint32_t) (m >> 32);
}

// The same, exactly too, by pcg-cpp's method, which uwot uses for negative
// samples: other numbers from the same stream.
static inline uint32_t pcg32_bounded (pcg32_random_t *rng, uint32_t bound) {
  uint32_t threshold = (0u - bound) % bound;
  for (;;) {  // # nocov: gcov counts no run of the loop's own line
    uint32_t r = pcg32_random_r(rng);
    if (r >= threshold) return r % bound;
  }
}

// A uniform integer in 0 .. bound - 1, for any bound >= 1.
uint64_t rng_below64(rng_t *rng, uint64_t bound);  // bound >= 2^32 (rng_binomial.c)
static inline uint64_t rng_below (rng_t *rng, uint64_t bound) {
  if (bound > UINT32_MAX) return rng_below64(rng, bound);  // # nocov
  return pcg32_below(&rng->pcg, (uint32_t) bound);
}


//======================================================
// Orders and samples (random.c).
//======================================================

// Shuffles v (n values).
void pcg32_shuffle(pcg32_random_t *rng, int *v, int n);

// k of the n values of v, without replacement, in random order, into
// v[0 .. k-1]; the rest are left after them. 0 <= k <= n.
void pcg32_sample(pcg32_random_t *rng, int *v, int n, int k);

// k of 0 .. n-1 without replacement, into out, in the order picked: each
// pick has a probability in proportion to the weights w of those not picked
// yet. Returns how many it picked: fewer than k when fewer have a weight
// above 0. `key` is scratch for k values.
int rng_sample_weighted(rng_t *rng, const double *w, int n, int k, int *out, double *key);


//======================================================
// Continuous distributions (random.c).
//======================================================
double rng_unif(rng_t *r);                      // on (0, 1)
double rng_norm(rng_t *r);                      // mean 0, sd 1
double rng_exp(rng_t *r);                       // mean 1
double rng_gamma(rng_t *r, double shape);       // rate 1
double rng_log_gamma(rng_t *r, double shape);


//======================================================
// Counts (rng_binomial.c, NumPy's samplers).
//======================================================
int64_t rng_binom(rng_t *rng, int64_t n, double p);
int64_t rng_pois(rng_t *rng, double mean);
void    rng_multinom(rng_t *rng, int64_t n, const double *p, int d, int64_t *out);
int64_t rng_hypergeom(rng_t *rng, int64_t good, int64_t bad, int64_t sample);

#endif

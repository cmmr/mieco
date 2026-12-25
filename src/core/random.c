// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The core's streams of random numbers, on PCG32 (pcg_basic.c), and the draws
// made from them: see random.h. Counts (binomial, Poisson, ...) are in
// rng_binomial.c. Written for mieco from the papers below.
//
//   pcg32_seed_stream  Stream `stream` of `seed`: PCG's state is SplitMix64's
//                  finalizer (Steele et al. 2014, with Stafford's constants)
//                  of both numbers, and its sequence is `stream`. One seed's
//                  streams all differ in state and in sequence, and one
//                  stream's seeds in state, as the finalizer is a bijection
//                  and its increment odd. Until 2026-12-25 the two went to
//                  PCG as they were: then the states of streams 1, 2, 3, ...
//                  are in arithmetic progression at every step, which shows
//                  in their draws, and stream k + 1 of seed s and stream k of
//                  seed s + 2 begin with the same number
//                  (plans/core_random.md).
//   rng_seed       The same, for a stream of the distributions below.
//   rng_unif       Uniform on (0, 1): 52 random bits, (k + 1/2) / 2^52, so
//                  never exactly 0 or 1. Two PCG outputs per value.
//   rng_norm       Standard normal: Marsaglia's polar method (Marsaglia &
//                  Bray 1964). Each accepted pair gives two values; the
//                  second is kept in the stream's state for the next call.
//   rng_exp        Exponential, mean 1: -log(U).
//   rng_log_gamma  The natural log of a Gamma(shape, 1) draw: Marsaglia &
//                  Tsang (2000) for shape >= 1; for shape < 1, their boost
//                  log G(shape + 1) + log(U) / shape, kept on the log scale
//                  so that tiny shapes never underflow to log(0).
//   rng_gamma      exp() of that for shape < 1; d * v directly otherwise.
//   pcg32_shuffle  Fisher-Yates, in Durstenfeld's (1964) form.
//   pcg32_sample   The first k steps of a Fisher-Yates shuffle.
//   rng_sample_weighted  The k smallest of E_i / w_i, E_i exponential
//                  (Efraimidis & Spirakis 2006, on the log scale): the same
//                  as picking one at a time by the weights that are left.
//
// Durstenfeld, R. (1964). Algorithm 235: Random permutation. Communications
// of the ACM, 7, 420. (The method, not ACM's code.)
//
// Efraimidis, P. S., & Spirakis, P. G. (2006). Weighted random sampling with
// a reservoir. Information Processing Letters, 97, 181-185.
//
// Marsaglia, G., & Bray, T. A. (1964). A convenient method for generating
// normal variables. SIAM Review, 6, 260-264.
//
// Marsaglia, G., & Tsang, W. W. (2000). A simple method for generating
// gamma variables. ACM Transactions on Mathematical Software, 26, 363-372.
//
// Steele, G. L., Lea, D., & Flood, C. H. (2014). Fast splittable
// pseudorandom number generators. ACM SIGPLAN Notices, 49(10), 453-472.

#include "mieco_core.h"
#include "fixed_math.h"  // fx_qlog(), fx_exp()


// 2^64 over the golden ratio, odd: SplitMix64's increment.
#define GOLDEN 0x9E3779B97F4A7C15ULL

static inline uint64_t mix64 (uint64_t z) {
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}


void pcg32_seed_stream (pcg32_random_t *rng, uint64_t seed, uint64_t stream) {
  uint64_t a = mix64(seed + GOLDEN);
  pcg32_srandom_r(rng, mix64(a + GOLDEN * (stream + 1)), stream);
}


void rng_seed (rng_t *r, uint64_t seed, uint64_t stream) {
  pcg32_seed_stream(&r->pcg, seed, stream);
  r->has_spare = 0;
  r->spare     = 0;
}


double rng_unif (rng_t *r) {
  uint64_t a = pcg32_random_r(&r->pcg) >> 6;    // 26 bits
  uint64_t b = pcg32_random_r(&r->pcg) >> 6;    // 26 bits
  double   k = (double) ((a << 26) | b);        // 0 .. 2^52 - 1, exact
  return (k + 0.5) * 0x1p-52;                   // exact: 53 bits
}


double rng_norm (rng_t *r) {

  if (r->has_spare) {
    r->has_spare = 0;
    return r->spare;
  }

  double u, v, s;
  do {
    u = 2 * rng_unif(r) - 1;
    v = 2 * rng_unif(r) - 1;
    s = u * u + v * v;
  } while (s >= 1 || s == 0);

  double m = sqrt(-2 * fx_qlog(s) / s);
  r->spare     = v * m;
  r->has_spare = 1;
  return u * m;
}


double rng_exp (rng_t *r) {
  return -fx_qlog(rng_unif(r));
}


// Marsaglia and Tsang's G(a), a >= 1, as d * v; returns log(d * v) when
// `log_scale`.
static double mt_gamma (rng_t *r, double a, int log_scale) {

  double d = a - 1.0 / 3.0;
  double c = 1.0 / sqrt(9.0 * d);

  for (;;) {
    double x, v;
    do {
      x = rng_norm(r);
      v = 1 + c * x;
    } while (v <= 0);
    v = v * v * v;

    double u  = rng_unif(r);
    double x2 = x * x;
    if (u < 1 - 0.0331 * (x2 * x2) ||
        fx_qlog(u) < 0.5 * x2 + d * (1 - v + fx_qlog(v)))
      return log_scale ? fx_qlog(d * v) : d * v;
  }
}


double rng_log_gamma (rng_t *r, double shape) {
  if (shape >= 1) return mt_gamma(r, shape, 1);
  double lg = mt_gamma(r, shape + 1, 1);
  return lg + fx_qlog(rng_unif(r)) / shape;
}


double rng_gamma (rng_t *r, double shape) {
  if (shape >= 1) return mt_gamma(r, shape, 0);
  return fx_exp(rng_log_gamma(r, shape));
}


void pcg32_shuffle (pcg32_random_t *rng, int *v, int n) {
  for (int i = n - 1; i > 0; i--) {
    int j = (int) pcg32_bounded(rng, (uint32_t) i + 1);
    int t = v[i]; v[i] = v[j]; v[j] = t;
  }
}


void pcg32_sample (pcg32_random_t *rng, int *v, int n, int k) {
  for (int i = 0; i < k; i++) {
    int j = i + (int) pcg32_bounded(rng, (uint32_t) (n - i));
    int t = v[i]; v[i] = v[j]; v[j] = t;
  }
}


// Whether item a (with key ka) is picked after item b: a tie, which takes
// two equal 53-bit draws, goes to the lower item.
static inline int picked_after (double ka, int a, double kb, int b) {
  return ka > kb || (ka == kb && a > b);
}

// Puts (kx, x) at the root of a heap of m, the last picked on top.
static void sift_down (double *key, int *out, int m, double kx, int x) {
  int i = 0;
  for (;;) {
    int c = 2 * i + 1;
    if (c >= m) break;
    if (c + 1 < m && picked_after(key[c + 1], out[c + 1], key[c], out[c])) c++;
    if (!picked_after(key[c], out[c], kx, x)) break;
    key[i] = key[c]; out[i] = out[c];
    i = c;
  }
  key[i] = kx; out[i] = x;
}

int rng_sample_weighted (rng_t *rng, const double *w, int n, int k, int *out, double *key) {

  int m = 0;
  if (k <= 0) return 0;

  for (int a = 0; a < n; a++) {
    if (!(w[a] > 0)) continue;
    double ka = fx_qlog(rng_exp(rng)) - fx_qlog(w[a]);
    if (m < k) {
      // Up from the end of the heap.
      int i = m++;
      while (i > 0 && picked_after(ka, a, key[(i - 1) / 2], out[(i - 1) / 2])) {
        key[i] = key[(i - 1) / 2]; out[i] = out[(i - 1) / 2];
        i = (i - 1) / 2;
      }
      key[i] = ka; out[i] = a;
    }
    else if (picked_after(key[0], out[0], ka, a)) sift_down(key, out, k, ka, a);
  }

  // In the order picked.
  for (int e = m - 1; e > 0; e--) {
    double kx = key[e]; int x = out[e];
    key[e] = key[0]; out[e] = out[0];
    sift_down(key, out, e, kx, x);
  }
  return m;
}

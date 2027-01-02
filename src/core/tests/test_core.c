// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The core without a binding: its own hooks, the guarded entry point, the
// call lock, the thread pool, and kernels called as a binding would call
// them. Built and run by CMakeLists.txt (ctest), never by R.

#include "mieco_core.h"
#include "mieco_api.h"
#include "select.h"
#include "formula.h"
#include "dist_values.h"
#include "noncentral_values.h"
#include "stats.h"
#include "stats_values.h"
#include "wilcoxon_values.h"
#include "hclust.h"
#include "clust.h"
#include "spiec_easi.h"
#include "hclust_values.h"
#include "linalg.h"
#include "feature_lm.h"
#include "da_tests.h"
#include "ancombc.h"
#include "secom.h"
#include "deseq2.h"
#include "maaslin3.h"
#include "metagenomeseq.h"
#include "formula_values.h"
#include "text_table.h"
#include "gzip.h"
#include "moxi_result.h"
#include "call.h"
#include "dataset.h"
#include "frame_data.h"
#include "rq_simplex.h"
#include "figure.h"
#include "figure_file.h"
#include "pcoa.h"
#include "dbmem.h"
#include "isomap.h"
#include "euler.h"
#include "version.h"

#include <errno.h>
#include <stdio.h>
#include <time.h>

static int n_fail = 0;

#define CHECK(cond) do {                                              \
  if (!(cond)) {                                                      \
    n_fail++;                                                         \
    fprintf(stderr, "FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); \
  }                                                                   \
} while (0)


//======================================================
// Without memory. Where the linker can stand between the
// program and malloc() (CMakeLists.txt, MIECO_TEST_WRAP),
// every call by name in this file that gives a result is
// made again with one allocation refused, or that one and
// all after it, at several places in turn: it must end with an
// error that says so, or give the same result, never
// crash, and leave no memory behind. (MIECO_STARVE: how many
// times each; 0: none.)
//
// And with MIECO_STARVE_ALL=<seconds> (the test "core_exits"),
// each is made again with the first allocation refused, then the
// second, and so to the last, and ended at its every
// check for an interrupt and its every warning (which R turns into
// errors when asked to), so that no exit is left to luck: as many as
// can be in those seconds for each call, spread evenly where they
// don't suffice for all. (MIECO_STARVE_TELL: says how long each took.)
//======================================================
static int starving = 0;   // Then nobody listens to what a call says.
// One call, made once (mieco_call() is made again and again below).
static int once_call (const char *fn, const mi_node *args, mi_pool *pool, mi_node **res) { return mieco_call(fn, args, pool, res); }

#ifdef MIECO_TEST_WRAP
void *__real_malloc(size_t n);
void *__real_calloc(size_t n, size_t size);
void *__real_realloc(void *p, size_t n);
void  __real_free(void *p);
static volatile long asked = 0;   // Allocations since the count began, by any thread;
static volatile long live  = 0;   // how many are not freed yet;
static long refused = 0;          // which one gets nothing (0: none),
static int  all_after = 0;        // and those after it.
static long stops = 0, stop_at = 0;   // The same of places where a hook can end the call.

static int no_memory_now (void) {
  long k = __sync_add_and_fetch(&asked, 1);
  return refused && (all_after ? k >= refused : k == refused);
}
static void *given (void *p) {
  if (p) __sync_add_and_fetch(&live, 1);
  return p;
}
static void *none_left (void) { errno = ENOMEM; return NULL; }   // (As malloc() says it, to the C library too.)
void *__wrap_malloc  (size_t n)              { return no_memory_now() ? none_left() : given(__real_malloc(n)); }
void *__wrap_calloc  (size_t n, size_t size) { return no_memory_now() ? none_left() : given(__real_calloc(n, size)); }
void *__wrap_realloc (void *p, size_t n)     { return no_memory_now() ? none_left() : p ? __real_realloc(p, n) : given(__real_realloc(p, n)); }
void  __wrap_free    (void *p)               { if (p) __sync_sub_and_fetch(&live, 1); __real_free(p); }

#ifndef _WIN32
// (Its text is malloc()'s, from within the C library, where nothing stands between; but in a
// static program, whose C library is linked as the rest is, it has been counted.)
char *__real_realpath(const char *path, char *resolved);
char *__wrap_realpath(const char *path, char *resolved) {
  long  before = live;
  char *p      = __real_realpath(path, resolved);
  return resolved || live != before ? p : (char *) given(p);
}
#endif

// The hooks that can leave a call: these two, and the warnings' below.
static int  stop_now        (void) { return ++stops == stop_at; }
static void check_interrupt (void) { if (stop_now()) mi_error("Interrupted."); }
static int  interrupted     (void) { return stop_now(); }

static void digest (const mi_node *x, double *n, double *sum, double *size);

// There, moxi's library says that a file can't be opened, or written, where it had no
// memory for the file's name.
#ifdef _WIN32
static const int on_windows = 1;
#else
static const int on_windows = 0;
#endif

// Whether a call with less memory gave the result `want`. (coda_lasso() has another
// way to the same moves without the memory for its products: the same but for rounding.)
static int as_good (const char *fn, const mi_node *r, const mi_node *want) {
  if (r->type == MI_T_DATASET || mi_node_identical(r, want)) return 1;
  if (strcmp(fn, "coda_lasso") != 0) return 0;
  double a[3] = { 0, 0, 0 }, b[3] = { 0, 0, 0 };
  digest(r,    a, a + 1, a + 2);
  digest(want, b, b + 1, b + 2);
  return a[0] == b[0] && fabs(a[1] - b[1]) <= 1e-7 * b[2];
}

// The call again, without its allocation `k` (0: with all) and ended at its
// place `stop` (0: nowhere). Returns by how much more memory is out after it.
static long call_again (const char *fn, const mi_node *args, const mi_node *want, long k, int after, long stop, int tell) {
  long     before = live;
  mi_pool *own    = mi_pool_new();
  mi_node *r      = NULL;
  asked = stops = 0;
  all_after = after;
  refused   = k;
  stop_at   = stop;
  int got = mieco_call(fn, args, own, &r);
  refused = stop_at = 0;
  const char *said = got == MIECO_OK ? "" : mieco_error();
  // (Ended elsewhere than by memory, the call may have gone on without a level of
  // its `split`, or say more than that.)
  if (tell && k && (got == MIECO_OK ? !as_good(fn, r, want) : !(got == MIECO_ERROR && (strstr(said, "emory") || strstr(said, "allocate"))) && !(on_windows && strstr(said, "test_core.moxi")))) {
    n_fail++;
    fprintf(stderr, "FAILED %s() without memory (allocation %ld%s): status %d, %s\n", fn, k, after ? " and all after it" : "", got, got == MIECO_OK ? "another result" : said);
  }
  // (A dataset is its receiver's: mieco_api.h.)
  if (got == MIECO_OK && r && r->type == MI_T_DATASET) mieco_dataset_free((mi_dataset_t *) r->v.any);
  mi_pool_free(own);
  return live - before;
}

// ... and what it leaves behind. (Memory kept in sight, which the next call
// frees or uses, is no leak: so what a call leaves counts when it is left again
// each time.)
static void starve (const char *fn, const mi_node *args, const mi_node *want, long k, int after, long stop) {
  if (call_again(fn, args, want, k, after, stop, 1) <= 0) return;
  int  again = 0;
  long left  = 0;
  for (int t = 0; t < 3; t++) {
    long n = call_again(fn, args, want, k, after, stop, 0);
    if (n > 0) { again++; left = n; }
  }
  if (again < 2) return;
  n_fail++;
  fprintf(stderr, "FAILED %s() leaves %ld block(s) of memory each time it ends at %s %ld%s\n", fn, left, k ? "allocation" : "interrupt or warning", k ? k : stop, after ? " (and all after it refused)" : "");
}

static long walked = 0, walked_exits = 0, walked_part = 0;

// The call ended at each of its `n` allocations, or places, in an order that
// is spread evenly wherever it stops: after `budget` seconds. Returns 1 for all.
static int walk_exits (const char *fn, const mi_node *args, const mi_node *want, long n, int stop, double budget) {
  long    step = (long) (0.6180339887 * (double) n) | 1, a, b;
  clock_t from = clock();
  for (; n > 1; step += 2) {   // (Prime to n, for each to come once.)
    for (a = n, b = step; b; ) { long t = a % b; a = b; b = t; }
    if (a == 1) break;
  }
  for (long i = 0, k = 0; i < n; i++, k = (k + step) % n) {
    if ((double) (clock() - from) / CLOCKS_PER_SEC > budget) return 0;
    starve(fn, args, want, stop ? 0 : k + 1, 0, stop ? k + 1 : 0);
    walked_exits++;
  }
  return 1;
}

static int starved_call (const char *fn, const mi_node *args, mi_pool *pool, mi_node **res) {
  static long times = -1, seed = 0, made = 0;
  static double budget = 0;
  if (times < 0) {
    times  = getenv("MIECO_STARVE")     ? strtol(getenv("MIECO_STARVE"), NULL, 10) : 6;
    budget = getenv("MIECO_STARVE_ALL") ? strtod(getenv("MIECO_STARVE_ALL"), NULL) : 0;
  }
  asked = stops = 0;
  clock_t from   = clock();
  int     status = mieco_call(fn, args, pool, res);
  long    total  = asked, places = stops, n = times;
  // (A long call, of a thousand null models, say, is made again only once, or with the sanitizers not at all.)
  double took = (double) (clock() - from) / CLOCKS_PER_SEC;
  if (n > 1 && took * (double) n > 0.5) n = 1;
  if (took > 2) n = 0;
  if (status != MIECO_OK || !res || !*res || strcmp(fn, ".fail") == 0) return status;
  starving = 1;
  if (budget > 0 && took > 40 * budget) { walked++; walked_part++; }   // (Too long for even one.)
  else if (budget > 0) {
    int all = walk_exits(fn, args, *res, total, 0, budget);
    all    &= walk_exits(fn, args, *res, places, 1, budget);
    walked++;
    walked_part += !all;
    if (getenv("MIECO_STARVE_TELL")) fprintf(stderr, "%s(): %.4f s, %ld allocations, %ld places%s\n", fn, took, total, places, all ? "" : ", some only");
  }
  else for (long t = 0; t < n; t++, made++) {
    seed = (seed * 1103515245 + 12345) & 0x7fffffff;
    starve(fn, args, *res, 1 + (seed >> 8) % (total > 0 ? total : 1), made % 2, 0);
  }
  starving = 0;
  return status;
}
#define mieco_call starved_call
#endif

// A warning is a place too where a hook may end the call.
static void leave_at_warning (void) {
#ifdef MIECO_TEST_WRAP
  check_interrupt();
#endif
}


//======================================================
// Guarded calls.
//======================================================

// Inside a call the x87 keeps 64 bits, whatever the caller had; after it,
// what the caller had.
#if (defined(__i386__) || defined(__x86_64__)) && (defined(__GNUC__) || defined(__clang__))
static unsigned short x87_cw (void) {
  unsigned short cw;
  __asm__ __volatile__ ("fnstcw %0" : "=m" (cw));
  return cw;
}

static int call_x87 (unsigned short *inside) {
  if (MI_GUARD()) {
    *inside = x87_cw();
  }
  return mi_end();
}

static void test_x87 (void) {
  unsigned short before = x87_cw(), narrow = (unsigned short) ((before & ~0x0300) | 0x0200), inside = 0;
  __asm__ __volatile__ ("fldcw %0" : : "m" (narrow));        // 53 bits, as python.exe has
  CHECK(call_x87(&inside) == MI_OK);
  CHECK((inside & 0x0300) == 0x0300);
  CHECK(x87_cw() == narrow);
  __asm__ __volatile__ ("fldcw %0" : : "m" (before));
}
#else
static void test_x87 (void) {}
#endif

static int call_ok (double **out) {
  if (MI_GUARD()) {
    double *x = (double *) mi_alloc(1000, sizeof(double));
    for (int i = 0; i < 1000; i++) x[i] = i;
    mi_sum_t *y = mi_alloc_sums(10);
    CHECK(((uintptr_t) y & 7) == 0 && y[9].s == 0 && y[9].c == 0);
    // Scratch released before the call ends, newest first.
    void   *mark = mi_mark();
    double *big  = (double *) mi_alloc(1 << 16, sizeof(double));
    big[0] = 1;
    (void) mi_alloc(16, 1);
    mi_release(mark);
    mi_release(mark);   // Nothing since: nothing freed.
    x[999] = 999;       // What came before the mark is still there.
    *out = x;   // Not to be read after mi_end(): only its address is.
  }
  return mi_end();
}

static int call_error (void) {
  if (MI_GUARD()) {
    init_n_ptrs(2);
    (void) safe_malloc(64);       // Left for mi_end() to free.
    (void) mi_alloc(1 << 20, 1);
    mi_error("%s went wrong at %d", "something", 7);
  }
  return mi_end();
}

static int call_input_error (int with_sample) {
  if (MI_GUARD()) {
    mi_input_error("counts", with_sample ? "S3" : NULL, "`counts` has a negative value.");
  }
  return mi_end();
}

static int call_interrupt (void) {
  if (MI_GUARD()) {
    mi_interrupt();
  }
  return mi_end();
}

static int call_too_much (void) {
  if (MI_GUARD()) {
    (void) mi_alloc(SIZE_MAX / 2, 8);
  }
  return mi_end();
}

static void test_guard (void) {
  double *x = NULL;
  CHECK(call_ok(&x) == MI_OK);
  CHECK(x != NULL);
  CHECK(mi_last_error()[0] == '\0');

  CHECK(call_error() == MI_ERROR);
  CHECK(strcmp(mi_last_error(), "something went wrong at 7") == 0);
  CHECK(mi_last_error_arg() == NULL);
  CHECK(mi_last_error_sample() == NULL);

  CHECK(call_input_error(1) == MI_INPUT_ERROR);
  CHECK(strcmp(mi_last_error(), "`counts` has a negative value.") == 0);
  CHECK(mi_last_error_arg()    && strcmp(mi_last_error_arg(), "counts") == 0);
  CHECK(mi_last_error_sample() && strcmp(mi_last_error_sample(), "S3") == 0);

  CHECK(call_input_error(0) == MI_INPUT_ERROR);
  CHECK(mi_last_error_sample() == NULL);

  CHECK(call_interrupt() == MI_INTERRUPT);
  CHECK(call_too_much() == MI_ERROR);

  // A call after errors starts clean.
  CHECK(call_ok(&x) == MI_OK);
  CHECK(mi_last_error()[0] == '\0');
  CHECK(mi_last_error_arg() == NULL);
}


//======================================================
// Missing values, as R has them.
//======================================================

static void test_na (void) {
  double   na = MI_NA_REAL;
  uint64_t u;
  memcpy(&u, &na, sizeof u);
  CHECK(u == UINT64_C(0x7FF00000000007A2));
  CHECK(mi_isnan(na));
  CHECK(mi_is_na(na));
  CHECK(!mi_is_na(NAN));
  CHECK(!mi_is_na(1.0));
  CHECK(MI_NA_INT == INT_MIN);
}


//======================================================
// The thread pool: every share once, and the same sum
// for any number of threads.
//======================================================

#define POOL_N 100000
static double  pool_x[POOL_N];
static double  pool_part[64];
static int     pool_hits[64];

static void *pool_worker (void *arg) {
  worker_t *w = (worker_t *) arg;
  double s = 0;
  for (int k = w->i; k < POOL_N; k += w->n) s += pool_x[k];
  pool_part[w->i] = s;
  __atomic_add_fetch(&pool_hits[w->i], 1, __ATOMIC_RELAXED);
  return NULL;
}

static void test_pool (void) {
  for (int k = 0; k < POOL_N; k++) pool_x[k] = 1.0;   // Exact in any order.
  for (int n = 1; n <= 8; n++) {
    memset(pool_part, 0, sizeof pool_part);
    memset(pool_hits, 0, sizeof pool_hits);
    run_parallel(pool_worker, n, POOL_N);
    double s = 0;
    for (int i = 0; i < n; i++) { s += pool_part[i]; CHECK(pool_hits[i] == 1); }
    CHECK(s == POOL_N);
  }
  #ifndef MIECO_ALLOW_NO_THREADS
    // A build without threads is not to be shipped (plans/core_library.md).
    CHECK(mi_has_threads() == 1);
  #endif
}


//======================================================
// Kernels: random numbers that are the same everywhere,
// and nearest neighbours for any number of threads.
//======================================================

static int call_knn (int n, int k, int n_threads, int *idx, double *dd) {
  if (MI_GUARD()) {
    size_t  len  = (size_t) n * (size_t) (n - 1) / 2;
    double *dist = (double *) mi_alloc(len, sizeof(double));
    rng_t   rng;
    rng_seed(&rng, 42, 54);
    for (size_t i = 0; i < len; i++) dist[i] = rng_unif(&rng);
    knn_from_dist(dist, n, k, 0, idx, dd, n_threads);
  }
  return mi_end();
}

static void test_kernels (void) {
  // PCG's reference output for this seed and stream (pcg_basic's demo).
  pcg32_random_t pcg;
  pcg32_srandom_r(&pcg, 42u, 54u);
  CHECK(pcg32_random_r(&pcg) == 0xa15c02b7u);
  CHECK(pcg32_random_r(&pcg) == 0x7b47f409u);

  enum { N = 300, K = 7 };
  static int    idx1[N * K], idx4[N * K];
  static double dd1[N * K],  dd4[N * K];
  CHECK(call_knn(N, K, 1, idx1, dd1) == MI_OK);
  CHECK(call_knn(N, K, 4, idx4, dd4) == MI_OK);
  CHECK(memcmp(idx1, idx4, sizeof idx1) == 0);
  CHECK(memcmp(dd1,  dd4,  sizeof dd1)  == 0);
  for (int i = 0; i < N * K; i++) CHECK(idx1[i] >= 0 && idx1[i] < N);
}


//======================================================
// Random numbers (random.h): the generator and its streams
// against known answers, each draw against its
// distribution, and the same bits on every platform and
// for any number of threads.
//======================================================

enum { RD_UNIF, RD_NORM, RD_EXP, RD_GAMMA_SMALL, RD_GAMMA_ONE, RD_GAMMA, RD_LOG_GAMMA,
       RD_BINOM_INV, RD_BINOM_BTPE, RD_BINOM_HIGH, RD_POIS_MULT, RD_POIS_PTRS, RD_HYPER, RD_HYPER_HRUA,
       RD_BELOW, RD_BOUNDED, N_RD };

static double random_draw (rng_t *r, int kind) {
  switch (kind) {
    case RD_UNIF:        return rng_unif(r);
    case RD_NORM:        return rng_norm(r);
    case RD_EXP:         return rng_exp(r);
    case RD_GAMMA_SMALL: return rng_gamma(r, 0.3);
    case RD_GAMMA_ONE:   return rng_gamma(r, 1);
    case RD_GAMMA:       return rng_gamma(r, 4.5);
    case RD_LOG_GAMMA:   return rng_log_gamma(r, 0.001);
    case RD_BINOM_INV:   return (double) rng_binom(r, 40, 0.2);
    case RD_BINOM_BTPE:  return (double) rng_binom(r, 1000, 0.35);
    case RD_BINOM_HIGH:  return (double) rng_binom(r, 500, 0.8);
    case RD_POIS_MULT:   return (double) rng_pois(r, 3.7);
    case RD_POIS_PTRS:   return (double) rng_pois(r, 42.5);
    case RD_HYPER:       return (double) rng_hypergeom(r, 30, 50, 8);
    case RD_HYPER_HRUA:  return (double) rng_hypergeom(r, 300, 500, 90);
    case RD_BELOW:       return (double) rng_below(r, 3000000000u);
    default:             return (double) pcg32_bounded(&r->pcg, 3000000000u);
  }
}

// P(X <= x), for those that have one here.
static double random_cdf (int kind, double x) {
  switch (kind) {
    case RD_UNIF:        return x;
    case RD_NORM:        return mi_pnorm(x, 0, 1, 1, 0);
    case RD_EXP:         return -expm1(-x);
    case RD_GAMMA_SMALL: return mi_pgamma(x, 0.3, 1, 1, 0);
    case RD_GAMMA_ONE:   return mi_pgamma(x, 1,   1, 1, 0);
    case RD_GAMMA:       return mi_pgamma(x, 4.5, 1, 1, 0);
    case RD_LOG_GAMMA:   return exp(0.001 * x - mi_lgammafn(1.001));  // x far below 0
    case RD_BINOM_INV:   return mi_pbinom(x, 40,   0.2,  1, 0);
    case RD_BINOM_BTPE:  return mi_pbinom(x, 1000, 0.35, 1, 0);
    case RD_BINOM_HIGH:  return mi_pbinom(x, 500,  0.8,  1, 0);
    case RD_POIS_MULT:   return mi_pgamma(3.7,  x + 1, 1, 0, 0);
    case RD_POIS_PTRS:   return mi_pgamma(42.5, x + 1, 1, 0, 0);
    case RD_HYPER:
    case RD_HYPER_HRUA: {
      double g = kind == RD_HYPER ? 30 : 300, b = kind == RD_HYPER ? 50 : 500, m = kind == RD_HYPER ? 8 : 90, p = 0;
      for (int k = 0; k <= (int) x; k++) p += exp(mi_lchoose(g, k) + mi_lchoose(b, m - k) - mi_lchoose(g + b, m));
      return p;
    }
    default:             return (x + 1) / 3000000000.0;
  }
}

// The p-value of a chi-squared test of N draws in up to 40 cells of about the
// same probability.
static double random_fit (int kind, int whole) {
  enum { CELLS = 40, N = 100000 };
  double edge[CELLS], p[CELLS];
  int    m = 0, count[CELLS] = { 0 };
  double done = 0;
  if (whole) {  // cells of whole values
    for (int x = 0; x <= 1000 && m < CELLS - 1; x++) {
      double q = random_cdf(kind, x);
      if (q - done >= 1.0 / CELLS && 1 - q >= 1.0 / CELLS) { edge[m] = x; p[m++] = q - done; done = q; }
    }
    edge[m] = INFINITY; p[m++] = 1 - done;
  }
  else {        // cells of the distribution function
    m = CELLS;
    for (int c = 0; c < m; c++) { edge[c] = (c + 1.0) / m; p[c] = 1.0 / m; }
  }
  rng_t r;
  rng_seed(&r, 2026, (uint64_t) kind);
  for (int i = 0; i < N; i++) {
    double x = random_draw(&r, kind);
    if (!whole) x = random_cdf(kind, x);
    int c = 0;
    while (c < m - 1 && x > edge[c]) c++;
    count[c]++;
  }
  double chi2 = 0;
  for (int c = 0; c < m; c++) chi2 += (count[c] - N * p[c]) * (count[c] - N * p[c]) / (N * p[c]);
  return mi_pchisq(chi2, m - 1, 0, 0);
}

// FNV-1a over the bits of the numbers, taken as integers.
static uint64_t hash_double (uint64_t h, double x) {
  uint64_t u;
  memcpy(&u, &x, 8);
  for (int b = 0; b < 8; b++) { h ^= (u >> (8 * b)) & 0xFF; h *= 1099511628211ULL; }
  return h;
}
#define HASH0 14695981039346656037ULL

// Each kind's first draw from stream (7, kind), and the hash of 20,000.
static const struct { double first; uint64_t hash; } RANDOM_BITS[N_RD] = {
  { 0.8088400639897747, 0x9b7732faab79fccaULL },  // uniform
  { -0.024287208569082092, 0x7a48b2a0c8cee123ULL },  // normal
  { 1.7913831347062796, 0x0880adcb4dd42349ULL },  // exponential
  { 0.49826185633782488, 0x4fe2cbc89261c843ULL },  // gamma, 0.3
  { 1.9274546065086793, 0x20c1c97d3b5af3f4ULL },  // gamma, 1
  { 4.4962517465730167, 0xed44a7cf9bb6766dULL },  // gamma, 4.5
  { -1532.2229681639064, 0x3a86533825247393ULL },  // log gamma, 0.001
  { 5, 0x29d11d0a94760805ULL },  // binomial, inversion
  { 356, 0x724f621f574d6328ULL },  // binomial, BTPE
  { 394, 0xba8776bd7218cac5ULL },  // binomial, p > 1/2
  { 3, 0x0757a449d3e004efULL },  // Poisson, products
  { 53, 0x45245852a87d112fULL },  // Poisson, PTRS
  { 3, 0x5735601efab50b2dULL },  // hypergeometric, one by one
  { 42, 0x0b47330b96242ad3ULL },  // hypergeometric, HRUA
  { 929586930, 0x3ede1de0b5e5ffcfULL },  // pcg32_below()
  { 1636917875, 0x7fc6f32716ccbc05ULL }  // pcg32_bounded()
};

#define RT_TASKS 64
static double rt_seen[2][RT_TASKS];
static double *rt_out;
static void *random_worker (void *arg) {
  int thread_i = ((worker_t *) arg)->i, n_threads = ((worker_t *) arg)->n;
  for (int t = thread_i; t < RT_TASKS; t += n_threads) {
    rng_t r;
    rng_seed(&r, 11, (uint64_t) t);
    double s = 0;
    for (int i = 0; i < 200; i++) s += random_draw(&r, i % N_RD);
    rt_out[t] = s;
  }
  return NULL;
}

static void test_random (void) {

  // PCG's demo (pcg32-demo, seed 42 and sequence 54).
  static const uint32_t demo[6] = { 0xa15c02b7u, 0x7b47f409u, 0xba1d3330u, 0x83d2f293u, 0xbfa4784bu, 0xcbed606eu };
  pcg32_random_t pcg;
  pcg32_srandom_r(&pcg, 42u, 54u);
  for (int i = 0; i < 6; i++) CHECK(pcg32_random_r(&pcg) == demo[i]);

  // Streams of a seed, against the same arithmetic written in Python.
  static const struct { int seed; uint64_t stream; uint32_t x[3]; } streams[] = {
    { 0, 0, { 0x91f4247du, 0xf43f6a89u, 0xf7ce3819u } },
    { 0, 1, { 0xbbf030a5u, 0xb0fde039u, 0xade4418fu } },
    { 1, 0, { 0xd1c1a2a3u, 0x176a9a69u, 0x3e576826u } },
    { -1, 7, { 0x37892597u, 0x3e6dad55u, 0x6933a403u } },
    { 2147483647, (uint64_t) 1 << 62, { 0xc06b2acdu, 0x4d15d787u, 0x6e5e1be5u } }
  };
  for (size_t i = 0; i < sizeof streams / sizeof streams[0]; i++) {
    pcg32_seed_stream(&pcg, (uint64_t) streams[i].seed, streams[i].stream);
    for (int k = 0; k < 3; k++) CHECK(pcg32_random_r(&pcg) == streams[i].x[k]);
  }

  // Neighbouring streams, and seeds, are independent: over the first draws of
  // 500 streams, 16 cells of the top bits are as uneven as chance makes them,
  // for the n-th draw and for streams that follow each other or seeds that do.
  for (int by_seed = 0; by_seed < 2; by_seed++) {
    double chi2[6] = { 0 };
    for (int g = 0; g < 400; g++) {
      int count[6][16] = {{ 0 }};
      for (int k = 0; k < 500; k++) {
        if (by_seed) pcg32_seed_stream(&pcg, (uint64_t) (1000 * g + k), 1);
        else         pcg32_seed_stream(&pcg, (uint64_t) g, (uint64_t) k);
        for (int d = 0; d < 6; d++) count[d][pcg32_random_r(&pcg) >> 28]++;
      }
      for (int d = 0; d < 6; d++)
        for (int c = 0; c < 16; c++) chi2[d] += (count[d][c] - 31.25) * (count[d][c] - 31.25) / 31.25;
    }
    for (int d = 0; d < 6; d++) CHECK(fabs(chi2[d] - 6000) < 4 * sqrt(2 * 6000));
  }

  // Every distribution, against its distribution function.
  for (int kind = 0; kind < N_RD; kind++) {
    int    whole = kind >= RD_BINOM_INV && kind <= RD_HYPER_HRUA;
    double p     = random_fit(kind, whole);
    if (!(p > 1e-4)) fprintf(stderr, "  draws of kind %d: p = %g\n", kind, p);
    CHECK(p > 1e-4);
  }

  // The same bits everywhere.
  for (int kind = 0; kind < N_RD; kind++) {
    rng_t r;
    rng_seed(&r, 7, (uint64_t) kind);
    uint64_t h = HASH0;
    for (int i = 0; i < 20000; i++) {
      double x = random_draw(&r, kind);
      if (i == 0) {
        if (x != RANDOM_BITS[kind].first) fprintf(stderr, "  first draw of kind %d: %.17g\n", kind, x);
        CHECK(x == RANDOM_BITS[kind].first);
      }
      h = hash_double(h, x);
    }
    if (h != RANDOM_BITS[kind].hash) fprintf(stderr, "  hash of kind %d: 0x%08x%08xULL\n", kind, (unsigned) (h >> 32), (unsigned) h);
    CHECK(h == RANDOM_BITS[kind].hash);
  }

  // The edges.
  rng_t r;
  rng_seed(&r, 0, 0);
  CHECK(rng_pois(&r, 0) == 0 && rng_pois(&r, -1) == 0 && rng_pois(&r, NAN) == 0);
  CHECK(rng_binom(&r, 0, 0.5) == 0 && rng_binom(&r, 9, 0) == 0 && rng_binom(&r, 9, 1) == 9);
  CHECK(rng_hypergeom(&r, 5, 0, 3) == 3 && rng_hypergeom(&r, 0, 5, 3) == 0);
  for (int i = 0; i < 100; i++) CHECK(pcg32_below(&r.pcg, 1) == 0 && pcg32_bounded(&r.pcg, 1) == 0);
  for (int i = 0; i < 100; i++) CHECK(rng_below(&r, 5000000000ULL) < 5000000000ULL);
  CHECK(mi_isfinite(rng_log_gamma(&r, 1e-300)) && rng_gamma(&r, 1e-300) == 0);

  // A multinomial: its total, and each category's mean.
  static const double prob[5] = { 0.4, 0.3, 0.2, 0.1, 0 };
  int64_t n5[5];
  double  sum[5] = { 0 };
  for (int i = 0; i < 2000; i++) {
    rng_multinom(&r, 1000, prob, 5, n5);
    CHECK(n5[0] + n5[1] + n5[2] + n5[3] + n5[4] == 1000 && n5[4] == 0);
    for (int j = 0; j < 5; j++) sum[j] += n5[j];
  }
  for (int j = 0; j < 4; j++) CHECK(fabs(sum[j] / 2000 - 1000 * prob[j]) < 4 * sqrt(1000 * prob[j] * (1 - prob[j]) / 2000));

  // Shuffles of 4: the 24 orders alike; samples of 2 of 4 too.
  int orders[256] = { 0 }, pairs[16] = { 0 }, v[8];
  for (int i = 0; i < 48000; i++) {
    for (int a = 0; a < 4; a++) v[a] = a;
    pcg32_shuffle(&r.pcg, v, 4);
    orders[v[0] * 64 + v[1] * 16 + v[2] * 4 + v[3]]++;
    for (int a = 0; a < 4; a++) v[a] = a;
    pcg32_sample(&r.pcg, v, 4, 2);
    pairs[v[0] * 4 + v[1]]++;
    CHECK(v[0] + v[1] + v[2] + v[3] == 6);
  }
  double c1 = 0, c2 = 0;
  int    seen1 = 0, seen2 = 0;
  for (int i = 0; i < 256; i++) if (orders[i]) { seen1++; c1 += (orders[i] - 2000.0) * (orders[i] - 2000.0) / 2000; }
  for (int i = 0; i < 16;  i++) if (pairs[i])  { seen2++; c2 += (pairs[i]  - 4000.0) * (pairs[i]  - 4000.0) / 4000; }
  CHECK(seen1 == 24 && mi_pchisq(c1, 23, 0, 0) > 1e-4);
  CHECK(seen2 == 12 && mi_pchisq(c2, 11, 0, 0) > 1e-4);

  // Weighted: the ordered pairs have probability w1 / W * w2 / (W - w1);
  // weights of 0 are never picked; more asked for than there are.
  static const double w[5] = { 5, 0, 3, 1, 1 };
  double key[5], c3 = 0;
  int    wp[25] = { 0 };
  for (int i = 0; i < 100000; i++) {
    CHECK(rng_sample_weighted(&r, w, 5, 2, v, key) == 2);
    wp[v[0] * 5 + v[1]]++;
  }
  for (int a = 0; a < 5; a++)
    for (int b = 0; b < 5; b++) {
      double e = (a == b) ? 0 : 1e5 * w[a] / 10 * w[b] / (10 - w[a]);
      if (e == 0) CHECK(wp[a * 5 + b] == 0);
      else        c3 += (wp[a * 5 + b] - e) * (wp[a * 5 + b] - e) / e;
    }
  CHECK(mi_pchisq(c3, 11, 0, 0) > 1e-4);
  CHECK(rng_sample_weighted(&r, w, 5, 5, v, key) == 4 && v[0] + v[1] + v[2] + v[3] == 9);
  CHECK(rng_sample_weighted(&r, w, 5, 0, v, key) == 0);

  // A stream belongs to a task: any number of threads.
  rt_out = rt_seen[0]; run_parallel(random_worker, 1, RT_TASKS);
  rt_out = rt_seen[1]; run_parallel(random_worker, 4, 100000);
  CHECK(memcmp(rt_seen[0], rt_seen[1], sizeof rt_seen[0]) == 0);
}


//======================================================
// select_kth(), against a full sort.
//======================================================

static int cmp_dbl (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  if (mi_isnan(x) || mi_isnan(y)) return (mi_isnan(x) != 0) - (mi_isnan(y) != 0);
  return (x > y) - (x < y);
}

static int same_dbl (double x, double y) {
  return x == y || (mi_isnan(x) && mi_isnan(y));
}

// 1 if select_kth(x, n, k) gives the sort's k-th value, has none larger
// before it and none smaller after it, and loses no value.
static int select_ok (const double *x, int n, int k) {
  static double srt[2000], y[2000];
  memcpy(srt, x, (size_t) n * sizeof(double));
  memcpy(y,   x, (size_t) n * sizeof(double));
  qsort(srt, (size_t) n, sizeof(double), cmp_dbl);
  select_kth(y, n, k);
  if (!same_dbl(y[k], srt[k])) return 0;
  for (int i = 0;     i < k; i++) if (cmp_dbl(&y[i], &y[k]) > 0) return 0;
  for (int i = k + 1; i < n; i++) if (cmp_dbl(&y[i], &y[k]) < 0) return 0;
  qsort(y, (size_t) n, sizeof(double), cmp_dbl);
  for (int i = 0; i < n; i++) if (!same_dbl(y[i], srt[i])) return 0;
  return 1;
}

static void test_select (void) {

  static double x[2000];
  static const int sizes[] = { 1, 2, 3, 15, 16, 17, 18, 100, 2000 };
  rng_t rng;
  rng_seed(&rng, 7, 54);

  for (int kind = 0; kind < 6; kind++)
    for (size_t s = 0; s < sizeof sizes / sizeof *sizes; s++) {
      int n = sizes[s];
      for (int i = 0; i < n; i++) {
        double u = rng_unif(&rng);
        x[i] = kind == 0 ? u                             // distinct
             : kind == 1 ? floor(5 * u)                  // many ties
             : kind == 2 ? 1                             // all tied
             : kind == 3 ? i                             // in order
             : kind == 4 ? n - i                         // in reverse
             : u < 0.2 ? NAN : u < 0.4 ? INFINITY : u;   // NaN: the largest
      }
      for (int j = 0; j < 20; j++) {
        int k = j == 0 ? 0 : j == 1 ? n - 1 : (int) (rng_unif(&rng) * n);
        CHECK(select_ok(x, n, k < n ? k : n - 1));
      }
    }

  // An order in which every pivot is among the smallest left (made by
  // McIlroy's 1999 adversary, for the largest value): the heapsort.
  static const double bad[64] = {
     0,  3,  2,  5,  4,  7,  6,  9,  8, 11, 10, 13, 12, 15, 14, 17,
    16, 19, 18, 21, 20, 23, 22, 24, 25, 26, 27, 28, 29, 30, 31, 32,
    33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48,
    49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63,  1 };
  for (int k = 0; k < 64; k++) CHECK(select_ok(bad, 64, k));
}


// sort_values(), against qsort(): the same values, NaNs last.
static void test_sort (void) {
  static double x[3000], y[3000];
  static const int sizes[] = { 0, 1, 2, 3, 15, 16, 17, 18, 100, 3000 };
  rng_t rng;
  rng_seed(&rng, 8, 54);
  for (int kind = 0; kind < 5; kind++)
    for (size_t s = 0; s < sizeof sizes / sizeof *sizes; s++) {
      int n = sizes[s];
      for (int i = 0; i < n; i++) {
        double u = rng_unif(&rng);
        x[i] = kind == 0 ? u : kind == 1 ? floor(5 * u) : kind == 2 ? i : kind == 3 ? n - i
             : u < 0.2 ? MI_NA_REAL : u < 0.3 ? -INFINITY : u;
        y[i] = x[i];
      }
      sort_values(x, n);
      qsort(y, (size_t) n, sizeof(double), cmp_dbl);
      int ok = 1;
      for (int i = 0; i < n; i++) ok &= same_dbl(x[i], y[i]);
      CHECK(ok);
    }

  // Nearly every pivot the smallest but one: the heapsort.
  for (int i = 0; i < 64; i++) x[i] = i < 24 ? (i & 1 ? i + 2 : i) : i;
  x[1] = 3; x[63] = 1;
  sort_values(x, 64);
  int ok = 1;
  for (int i = 1; i < 64; i++) ok &= x[i - 1] <= x[i];
  CHECK(ok);
}


//======================================================
// The distribution and special functions: R's values, or
// exact ones where R's are not within 1e-14 of them
// (dist_values.h). A few units in the last place are left
// for this platform's exp(), log(), sin() and tan().
//======================================================
static double dist_eval (const char *fn, double x, double a, double b, int lower, int lg, double *work) {
#define F(name, call) if (strcmp(fn, name) == 0) return call
  F("pnorm",      mi_pnorm(x, a, b, lower, lg));
  F("qnorm",      mi_qnorm(x, a, b, lower, lg));
  F("dnorm",      mi_dnorm(x, a, b, lg));
  F("plogis",     mi_plogis(x, a, b, lower, lg));
  F("pgamma",     mi_pgamma(x, a, b, lower, lg));
  F("qgamma",     mi_qgamma(x, a, b, lower, lg));
  F("pchisq",     mi_pchisq(x, a, lower, lg));
  F("qchisq",     mi_qchisq(x, a, lower, lg));
  F("pbeta",      mi_pbeta(x, a, b, lower, lg));
  F("qbeta",      mi_qbeta(x, a, b, lower, lg));
  F("pt",         mi_pt(x, a, lower, lg));
  F("qt",         mi_qt(x, a, lower, lg));
  F("pf",         mi_pf(x, a, b, lower, lg));
  F("qf",         mi_qf(x, a, b, lower, lg));
  F("df",         mi_df(x, a, b, lg));
  F("pnbinom",    mi_pnbinom(x, a, b, lower, lg));
  F("pnbinom_mu", mi_pnbinom_mu(x, a, b, lower, lg));
  F("psignrank",  mi_psignrank(x, a, lower, lg, work));
  F("lgamma",     mi_lgammafn(x));
  F("digamma",    mi_digamma(x));
  F("trigamma",   mi_trigamma(x));
  F("choose",     mi_choose(x, a));
  F("lchoose",    mi_lchoose(x, a));
#undef F
  return NAN;
}

#define N_DIST ((int) (sizeof(DIST_VALUES) / sizeof(DIST_VALUES[0])))
#define DIST_TOL 2e-14
static double dist_work[1000];

static double dist_error (int k) {
  double v = dist_eval(DIST_VALUES[k].fn, DIST_VALUES[k].x, DIST_VALUES[k].a, DIST_VALUES[k].b,
                       DIST_VALUES[k].lower, DIST_VALUES[k].log, dist_work);
  return fabs(v - DIST_VALUES[k].value) / fabs(DIST_VALUES[k].value);
}

static void test_dist (void) {
  CHECK(mi_psignrank_wlen(60) <= 1000);
  double worst = 0;
  for (int k = 0; k < N_DIST; k++) {
    double e = dist_error(k);
    if (e > worst) worst = e;
    if (!(e <= DIST_TOL)) {
      n_fail++;
      fprintf(stderr, "FAILED %s(%.17g, %g, %g; lower %d, log %d): off by %.2g of %.17g\n",
              DIST_VALUES[k].fn, DIST_VALUES[k].x, DIST_VALUES[k].a, DIST_VALUES[k].b,
              DIST_VALUES[k].lower, DIST_VALUES[k].log, e, DIST_VALUES[k].value);
    }
  }
  printf("distributions: %d values, the furthest off by %.2g\n", N_DIST, worst);

  // Special values (test-core_math.r has them all, against R's).
  CHECK(mi_isnan(mi_pt(NAN, 3, 1, 0)) && mi_is_na(mi_pt(MI_NA_REAL, 3, 1, 0)));
  CHECK(mi_isnan(mi_pt(1, 0, 1, 0)) && mi_pt(-INFINITY, 3, 1, 0) == 0 && mi_pt(0, 3, 0, 0) == 0.5);
  CHECK(mi_pt(1, INFINITY, 1, 0) == mi_pnorm(1, 0, 1, 1, 0));
  CHECK(mi_qt(0, 3, 1, 0) == -INFINITY && mi_qt(0.5, 3, 1, 0) == 0 && mi_isnan(mi_qt(1.1, 3, 1, 0)));
  CHECK(mi_pf(-1, 2, 3, 1, 0) == 0 && mi_pf(INFINITY, 2, 3, 0, 0) == 0 && mi_df(0, 2, 3, 0) == 1);
  CHECK(mi_pgamma(0, 2, 1, 1, 1) == -INFINITY && mi_qgamma(1, 2, 1, 1, 0) == INFINITY);
  CHECK(mi_pbeta(0, 2, 3, 0, 0) == 1 && mi_pbeta(1, 2, 3, 1, 1) == 0 && mi_qbeta(1, 2, 3, 1, 0) == 1);
  CHECK(mi_lgammafn(-2) == INFINITY && mi_lgammafn(1) == 0 && mi_lgammafn(2) == 0 && mi_isnan(mi_digamma(0)));
  CHECK(mi_choose(5, 6) == 0 && mi_choose(5, 0) == 1 && mi_choose(52, 5) == 2598960 && mi_lchoose(5, 6) == -INFINITY);

  // The negative binomial's quantile undoes its distribution function.
  static const double size[3] = { 0.3, 4, 250 }, mean[3] = { 0.8, 12, 700 };
  for (int s = 0; s < 3; s++)
    for (int m = 0; m < 3; m++)
      for (int k = 0; k < 40; k++) {
        double q = floor(mean[m] * k / 10), pr = size[s] / (size[s] + mean[m]);
        for (int lower = 0; lower < 2; lower++)
          for (int lg = 0; lg < 2; lg++) {
            double p = mi_pnbinom_mu(q, size[s], mean[m], lower, lg);
            if (p < (lg ? -1e-10 : 1 - 1e-10)) CHECK(mi_qnbinom_mu(p, size[s], mean[m], lower, lg) == q);
            p = mi_pnbinom(q, size[s], pr, lower, lg);
            if (p < (lg ? -1e-10 : 1 - 1e-10)) CHECK(mi_qnbinom(p, size[s], pr, lower, lg) == q);
          }
      }
  CHECK(mi_qnbinom_mu(0.3, 2, 8, 1, 0) == 4 && mi_qnbinom_mu(0.99, 0.1, 3, 1, 0) == 48);
}


// The same bits from several threads at once: the functions have no state.
#define DIST_THREADS 4
static double dist_seen[DIST_THREADS][N_DIST];

static void *dist_worker (void *arg) {
  worker_t w = *(worker_t *) arg;
  double   work[1000];
  for (int k = 0; k < N_DIST; k++)
    dist_seen[w.i][k] = dist_eval(DIST_VALUES[k].fn, DIST_VALUES[k].x, DIST_VALUES[k].a, DIST_VALUES[k].b,
                                  DIST_VALUES[k].lower, DIST_VALUES[k].log, work);
  return NULL;
}

static void test_dist_threads (void) {
  run_parallel(dist_worker, DIST_THREADS, 100000);
  for (int t = 1; t < DIST_THREADS; t++) {
    int ok = 1;
    for (int k = 0; k < N_DIST; k++) ok &= dist_seen[t][k] == dist_seen[0][k];
    CHECK(ok);
  }
}


//======================================================
// mi_p_adjust(), against R's p.adjust(), bit for bit.
//======================================================
static void test_p_adjust (void) {
  double p[8] = { 0.01, 0.04, 0.03, 0.005, 0.2, MI_NA_REAL, 0.03, 1 };
  static const struct { const char *method; double v[8]; } R[] = {
    { "holm",       { 0.059999999999999998, 0.14999999999999999, 0.14999999999999999, 0.035000000000000003, 0.40000000000000002, 0, 0.14999999999999999, 1 } },
    { "hochberg",   { 0.059999999999999998, 0.12, 0.12, 0.035000000000000003, 0.40000000000000002, 0, 0.12, 1 } },
    { "hommel",     { 0.059999999999999998, 0.12, 0.089999999999999997, 0.035000000000000003, 0.40000000000000002, 0, 0.089999999999999997, 1 } },
    { "bonferroni", { 0.070000000000000007, 0.28000000000000003, 0.20999999999999999, 0.035000000000000003, 1, 0, 0.20999999999999999, 1 } },
    { "BH",         { 0.035000000000000003, 0.055999999999999994, 0.052499999999999998, 0.035000000000000003, 0.23333333333333336, 0, 0.052499999999999998, 1 } },
    { "BY",         { 0.090750000000000011, 0.14520000000000002, 0.13612500000000002, 0.090750000000000011, 0.60500000000000009, 0, 0.13612500000000002, 1 } } };
  double out[8], work[64];
  CHECK(mi_p_adjust_wlen(8) <= 64);
  for (int m = 0; m < 6; m++) {
    mi_p_adjust(p, 8, mi_p_adjust_method(R[m].method), 0, out, work);
    for (int i = 0; i < 8; i++) CHECK(i == 5 ? mi_is_na(out[i]) : out[i] == R[m].v[i]);
  }
  mi_p_adjust(p, 8, mi_p_adjust_method("BY"), 20, out, work);
  CHECK(out[0] == 0.3597739657143682 && out[1] == 0.57563834514298917 && out[7] == 1);
  CHECK(mi_p_adjust_method("fdr") == MI_PADJ_BH && mi_p_adjust_method("none") == MI_PADJ_NONE);
  CHECK(mi_p_adjust_method("other") == -1);
  mi_p_adjust(p, 8, MI_PADJ_BH, 0, p, work);   // In place.
  CHECK(p[1] == 0.055999999999999994);
}


//======================================================
// The compensated sums (sum.h). Plain addition fails each
// of the first three, and so would a compiler that
// reordered the compensation away.
//======================================================
static double add_all (const double *x, int n) {
  mi_sum_t s = { 0, 0 };
  for (int i = 0; i < n; i++) mi_sum_add(&s, x[i]);
  return mi_sum_get(s);
}

static void test_sums (void) {
  static double x[100000];
  const double a[4] = { 1, 1e100, 1, -1e100 };
  CHECK(add_all(a, 4) == 2 && mi_sum(a, 4, 0) == 2);
  for (int i = 0; i < 100000; i++) x[i] = 0.1;
  CHECK(add_all(x, 100000) == 10000 && mi_sum(x, 100000, 0) == 10000);
  for (int i = 0; i < 100000; i++) x[i] = 1.0 / (i + 1);
  CHECK(add_all(x, 100000) == 12.090146129863428 && mi_sum(x, 100000, 0) == 12.090146129863428);
  mi_cumsum(x, 100000, x);
  CHECK(x[99999] == 12.090146129863428);

  // The mean of equal values is that value.
  int bad = 0;
  for (int n = 1; n < 2000; n++) {
    double   v = 1 / (double) n, w = 1e5 / 3 + n;
    mi_sum_t s = { 0, 0 }, u = { 0, 0 };
    for (int i = 0; i < n; i++) { mi_sum_add(&s, v); mi_sum_add(&u, w); }
    if (mi_sum_div(s, n) != v || mi_sum_div(u, n) != w) bad++;
  }
  CHECK(bad == 0);
  for (int i = 0; i < 49; i++) x[i] = 1.0 / 49;
  CHECK(mi_mean(x, 49, 0) == 1.0 / 49 && mi_var(x, 49, 0) == 0);

  // Infinite, missing, too large, too small, none.
  const double b[3] = { 1, INFINITY, 2 }, c[3] = { INFINITY, 1, -INFINITY }, d[2] = { 1.7e308, 1.7e308 };
  const double e[2] = { 5e-324, 1e-310 }, f[2] = { 1, MI_NA_REAL };
  CHECK(add_all(b, 3) == INFINITY && mi_isnan(add_all(c, 3)) && add_all(d, 2) == INFINITY);
  CHECK(add_all(e, 2) == 5e-324 + 1e-310 && mi_is_na(mi_sum(f, 2, 0)) && add_all(f, 0) == 0);
  CHECK(mi_isnan(mi_mean(f, 0, 0)) && mi_mean(b, 3, 0) == INFINITY && mi_mean(e, 2, 0) == (5e-324 + 1e-310) / 2);

  CHECK(mi_dot(a, a, 1) == 1 && mi_cor(a, b, 1) != mi_cor(a, b, 1));
  const double g[5] = { 0.1, 0.7, -3, 1.0 / 3, 9 }, h[2] = { 0.1, 0.3 };
  double k[5];
  for (int i = 0; i < 5; i++) k[i] = -2 * g[i];
  CHECK(mi_cor(g, g, 5) == 1 && mi_cor(g, k, 5) == -1 && mi_cor(g, h, 2) == 1);
}


//======================================================
// R's statistics (stats.h, dist_finite.c): `bits`, what
// compensated sums of doubles give, on every platform;
// the others, R's results (stats_values.h).
//======================================================
static double stats_eval (const char *fn, const double *x, const double *y) {
  static double work[1 << 16];
  enum { n = STATS_N };
  double    out[STATS_N], xy[2 * STATS_N], w[STATS_N], c[4], m[1], s[1];
  int       g[STATS_N];
  mi_test_t t;
  for (int i = 0; i < n; i++) { xy[i] = x[i]; xy[n + i] = y[i]; w[i] = fabs(y[i]); g[i] = i % 3; }
#define F(name, call) if (strcmp(fn, name) == 0) return call
  F("sum",      mi_sum(x, n, 0));
  F("mean",     mi_mean(x, n, 0));
  F("var",      mi_var(x, n, 0));
  F("sd",       mi_sd(x, n, 0));
  F("cov",      mi_cov(x, y, n));
  F("cor",      mi_cor(x, y, n));
  F("cormat",   (mi_cor_matrix(xy, n, 2, c, work), c[2]));
  F("pair",     (mi_cor_pairwise(xy, n, 2, c), c[1]));
  F("wmean",    mi_weighted_mean(x, w, n, 0));
  F("scale",    (mi_scale(x, n, 1, 1, 1, out, m, s), out[4]));
  F("colmean",  (mi_col_sums(xy, n, 2, 1, 0, c), c[0]));
  F("cumsum",   (mi_cumsum(x, n, out), out[16]));
  F("median",   mi_median(x, n, 0, work));
  F("mad",      mi_mad(x, n, work));
  F("bw",       mi_bw_nrd0(x, n, work));
  c[0] = 0.1; c[1] = 0.75;
  F("q10",      (mi_quantile(x, n, c, 2, out, work), out[0]));
  F("q75",      (mi_quantile(x, n, c, 2, out, work), out[1]));
  if (mi_cor_test_wlen(n, MI_KENDALL) > 1 << 16) return NAN;
  F("kendall",    (mi_cor_test(x, y, n, MI_KENDALL, 1, MI_TWO_SIDED, 0.95, work, &t), t.estimate[0]));
  F("kendall_p",  (mi_cor_test(x, y, n, MI_KENDALL, 1, MI_TWO_SIDED, 0.95, work, &t), t.p_value));
  F("spearman",   (mi_cor_test(x, y, n, MI_SPEARMAN, 0, MI_TWO_SIDED, 0.95, work, &t), t.estimate[0]));
  F("pearson_p",  (mi_cor_test(x, y, n, MI_PEARSON, 0, MI_TWO_SIDED, 0.95, work, &t), t.p_value));
  F("pearson_lo", (mi_cor_test(x, y, n, MI_PEARSON, 0, MI_TWO_SIDED, 0.95, work, &t), t.conf[0]));
  F("kruskal",    (mi_kruskal_test(x, g, n, 3, work, &t), t.statistic));
  F("k_p",        (mi_kruskal_test(x, g, n, 3, work, &t), t.p_value));
  F("t",          (mi_t_test(x, n, y, n, 0, 0, 0, MI_TWO_SIDED, 0.95, work, &t), t.statistic));
  F("t_p",        (mi_t_test(x, n, y, n, 0, 0, 0, MI_TWO_SIDED, 0.95, work, &t), t.p_value));
  F("t_hi",       (mi_t_test(x, n, y, n, 0, 0, 0, MI_TWO_SIDED, 0.95, work, &t), t.conf[1]));
  F("t1_p",       (mi_t_test(x, 7, NULL, 0, 0, 0.5, 0, MI_TWO_SIDED, 0.95, work, &t), t.p_value));
#undef F
  return NAN;
}

static double finite_eval (const char *fn, const double *a, double *work) {
  if (strcmp(fn, "phyper") == 0)  return mi_phyper(a[0], a[1], a[2], a[3], 1, 0);
  if (strcmp(fn, "dhyper") == 0)  return mi_dhyper(a[0], a[1], a[2], a[3], 0);
  if (strcmp(fn, "pbinom") == 0)  return mi_pbinom(a[0], a[1], a[2], 1, 0);
  if (strcmp(fn, "pwilcox") == 0) return mi_pwilcox(a[0], a[1], a[2], 1, 0, work);
  if (strcmp(fn, "pcauchy") == 0) return mi_pcauchy(a[0], 0, 1, 1, 0);
  if (strcmp(fn, "dchisq") == 0)  return mi_dchisq(a[0], a[1], 0);
  return NAN;
}

static void test_stats (void) {
  static double work[1300];
  double worst = 0;
  for (size_t k = 0; k < sizeof STATS_VALUES / sizeof STATS_VALUES[0]; k++) {
    double v = stats_eval(STATS_VALUES[k].fn, STATS_X[STATS_VALUES[k].x], STATS_X[STATS_VALUES[k].y]);
    double r = STATS_VALUES[k].value, e = v == r ? 0 : fabs(v - r) / fabs(r);
    if (!STATS_VALUES[k].bits && e > worst) worst = e;
    if (!(e <= (STATS_VALUES[k].bits ? 0 : 1e-12))) {
      n_fail++;
      fprintf(stderr, "FAILED %s(%d, %d): %.17g, not %.17g\n",
              STATS_VALUES[k].fn, STATS_VALUES[k].x, STATS_VALUES[k].y, v, r);
    }
  }
  CHECK(mi_pwilcox_wlen(49, 49) <= 1300);
  for (size_t k = 0; k < sizeof FINITE_VALUES / sizeof FINITE_VALUES[0]; k++) {
    double v = finite_eval(FINITE_VALUES[k].fn, FINITE_VALUES[k].a, work);
    double e = fabs(v - FINITE_VALUES[k].value) / FINITE_VALUES[k].value;
    if (e > worst) worst = e;
    CHECK(e <= 1e-13);
  }
  printf("statistics: p-values off by at most %.2g\n", worst);

  // Missing values.
  double x[4] = { 1, MI_NA_REAL, 4, NAN }, r[4];
  int    o[4], b[4];
  CHECK(mi_is_na(mi_sum(x, 4, 0)) && mi_sum(x, 4, 1) == 5 && mi_mean(x, 4, 1) == 2.5 && mi_var(x, 4, 1) == 4.5);
  CHECK(mi_is_na(mi_median(x, 4, 0, r)) && mi_median(x, 4, 1, r) == 2.5 && mi_isnan(mi_mean(x, 0, 0)));
  mi_key_t key = { x, NULL, 1 };
  mi_order(&key, 1, 4, o, b);
  CHECK(o[0] == 2 && o[1] == 0 && o[2] == 1 && o[3] == 3);
  static const char *const word[4] = { "b", NULL, "B", "a" };
  mi_key_t keys = { NULL, word, 0 };
  mi_order(&keys, 1, 4, o, b);
  CHECK(o[0] == 2 && o[1] == 3 && o[2] == 0 && o[3] == 1);
}


//======================================================
// The lock: guarded calls from several threads never
// overlap.
//======================================================

#ifdef HAVE_PTHREAD
static int lock_inside = 0, lock_overlap = 0, lock_calls = 0;

static void *lock_thread (void *arg) {
  (void) arg;
  for (int r = 0; r < 200; r++) {
    if (MI_GUARD()) {
      if (__atomic_add_fetch(&lock_inside, 1, __ATOMIC_SEQ_CST) != 1) lock_overlap = 1;
      volatile double *x = (double *) mi_alloc(4096, sizeof(double));
      for (int i = 0; i < 4096; i++) x[i] = i;
      lock_calls++;
      __atomic_sub_fetch(&lock_inside, 1, __ATOMIC_SEQ_CST);
      if (r % 50 == 49) mi_error("thread error %d", r);
    }
    int status = mi_end();
    if (r % 50 == 49) {
      // Each thread reads its own call's message.
      char want[64];
      snprintf(want, sizeof want, "thread error %d", r);
      if (status != MI_ERROR || strcmp(mi_last_error(), want) != 0) lock_overlap = 1;
    } else if (status != MI_OK) lock_overlap = 1;
  }
  return NULL;
}

static void test_lock (void) {
  pthread_t t[4];
  for (int i = 0; i < 4; i++) pthread_create(&t[i], NULL, lock_thread, NULL);
  for (int i = 0; i < 4; i++) pthread_join(t[i], NULL);
  CHECK(lock_overlap == 0);
  CHECK(lock_calls == 800);
}
#else
static void test_lock (void) {}
#endif


//======================================================
// Nodes, and calls by name (mieco_api.h).
//======================================================

// What a binding's hooks get of the last warning and message.
static char   last_class[64], last_text[1024], last_samples[64];
static size_t n_samples_at_fault;
static int    n_warnings = 0, n_messages = 0;

static void keep_warning (const char *msg) {
  if (starving) { leave_at_warning(); return; }
  const char *const *samples = mi_warning_samples(&n_samples_at_fault);
  snprintf(last_text,  sizeof(last_text),  "%s", msg);
  snprintf(last_class, sizeof(last_class), "%s", mi_warning_class() ? mi_warning_class() : "");
  last_samples[0] = '\0';
  for (size_t k = 0; k < n_samples_at_fault; k++) {
    size_t n = strlen(last_samples);
    snprintf(last_samples + n, sizeof(last_samples) - n, "%s|", samples[k] ? samples[k] : "NULL");
  }
  n_warnings++;
}

static void keep_message (const mi_message_t *m) {
  if (starving) return;
  snprintf(last_text,  sizeof(last_text),  "%s", m->text);
  snprintf(last_class, sizeof(last_class), "%s", m->cls);
  CHECK(m->fn && m->arg && m->value && m->value->n >= 1);
  n_messages++;
}

static void test_nodes (void) {
  mi_pool *pool = mi_pool_new();
  CHECK(pool != NULL);

  // A 2 x 3 matrix over the caller's array, with names for its columns.
  static const double x[6] = { 1, 2, 3, 4, 5, 6 };
  mi_node *m   = mi_node_wrap(pool, MI_T_DOUBLE, x, 6);
  mi_node *dim = mi_node_new(pool, MI_T_INTEGER, 2);
  dim->v.i[0] = 2; dim->v.i[1] = 3;
  mi_node_set_attr(pool, m, "dim", dim);
  mi_node *dn   = mi_node_new(pool, MI_T_LIST, 2);
  mi_node *cols = mi_node_new(pool, MI_T_STRING, 3);
  cols->v.s[0] = "a"; cols->v.s[1] = NULL; cols->v.s[2] = mi_pool_string(pool, "c");
  dn->v.list[1] = cols;
  mi_node_set_attr(pool, m, "dimnames", dn);
  CHECK(m->v.d == x);                      // Not copied.
  CHECK(mi_node_attr(m, "dim") == dim);
  CHECK(mi_node_attr(m, "nope") == NULL);
  CHECK(dn->v.list[0]->type == MI_T_NULL);

  mi_node *cls = mi_node_new(pool, MI_T_STRING, 2);
  cls->v.s[0] = "mieco"; cls->v.s[1] = "matrix";
  mi_node_set_attr(pool, m, "class", cls);
  CHECK(mi_node_inherits(m, "matrix") && !mi_node_inherits(m, "dist"));

  // A list with names, made one element at a time.
  mi_node *args = mi_node_new(pool, MI_T_LIST, 3);
  mi_node_set(pool, args, 0, "counts", m);
  mi_node_set(pool, args, 1, "margin", mi_node_integer(pool, 1));
  mi_node_set(pool, args, 2, "label",  mi_node_string(pool, "x"));
  CHECK(mi_node_get(args, "counts") == m);
  CHECK(mi_node_get(args, "margin")->v.i[0] == 1);
  CHECK(mi_node_get(args, "nope") == NULL);

  // Copies are identical, whatever the order of their attributes, and
  // differ by one bit.
  mi_node *copy = mi_node_copy(pool, args);
  CHECK(copy != args && mi_node_identical(copy, args));
  CHECK(mi_node_get(copy, "counts")->v.d != x);
  mi_node *c2 = mi_node_get(copy, "counts");
  mi_node *d2 = mi_node_attr(c2, "dim");
  mi_node_set_attr(pool, c2, "dim", NULL);          // Removed, then put last.
  CHECK(mi_node_attr(c2, "dim") == NULL && !mi_node_identical(copy, args));
  mi_node_set_attr(pool, c2, "dim", d2);
  CHECK(mi_node_identical(copy, args));
  c2->v.d[5] = mi_node_na_real();
  CHECK(!mi_node_identical(copy, args));
  CHECK(mi_node_is_na(c2->v.d[5]) && !mi_node_is_na(NAN));
  CHECK(MI_NODE_NA_INT == MI_NA_INT);

  // The call that gives its arguments back, in the binding's pool.
  mi_node *res = NULL;
  CHECK(mieco_has(".echo") && !mieco_has("no_such"));
  CHECK(mieco_n_functions() >= 2 && mieco_function(0) != NULL && mieco_function(100000) == NULL);
  CHECK(mieco_call(".echo", args, pool, &res) == MIECO_OK);
  CHECK(res != NULL && res != args && mi_node_identical(res, args));
  CHECK(mi_node_get(res, "counts")->v.d[4] == 5);

  // The ways a call fails.
  mi_node *how = mi_node_new(pool, MI_T_LIST, 1);
  res = args;
  mi_node_set(pool, how, 0, "how", mi_node_string(pool, "error"));
  CHECK(mieco_call(".fail", how, pool, &res) == MIECO_ERROR);
  CHECK(res == NULL);
  CHECK(strcmp(mieco_error(), "`how` asked for an error.") == 0);
  CHECK(mieco_error_arg() == NULL);
  mi_node_set(pool, how, 0, "how", mi_node_string(pool, "input"));
  CHECK(mieco_call(".fail", how, pool, &res) == MIECO_INPUT_ERROR);
  CHECK(mieco_error_arg() && strcmp(mieco_error_arg(), "how") == 0);
  CHECK(mieco_error_sample() && strcmp(mieco_error_sample(), "S1") == 0);
  mi_node_set(pool, how, 0, "how", mi_node_string(pool, "not_native"));
  CHECK(mieco_call(".fail", how, pool, &res) == MIECO_NOT_NATIVE && res == NULL);
  CHECK(mieco_error_arg() && strcmp(mieco_error_arg(), "how") == 0 && mieco_error_sample() == NULL);
  CHECK(strcmp(mieco_error(), "`how` asked for what the core lacks.") == 0 && mieco_error_class() == NULL);

  // What it says on the way: to stderr, until a binding takes it.
  mi_node *message = mi_node_new(pool, MI_T_LIST, 1);
  mi_node_set(pool, message, 0, "how", mi_node_string(pool, "message"));
  CHECK(mieco_call(".fail", message, pool, &res) == MIECO_OK && n_messages == 0);
  mi_hooks_t keep = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&keep);
  CHECK(mieco_call(".fail", message, pool, &res) == MIECO_OK && n_messages == 1);
  CHECK(strcmp(last_class, "mieco_auto") == 0 && strcmp(last_text, "how = 2: it was asked for.") == 0);
  mi_node_set(pool, how, 0, "how", mi_node_string(pool, "class_warning"));
  CHECK(mieco_call(".fail", how, pool, &res) == MIECO_OK && n_warnings == 1);
  CHECK(strcmp(last_class, "mieco_test_warning") == 0 && strcmp(last_samples, "S1|NULL|") == 0);
  mi_node_set(pool, how, 0, "how", mi_node_string(pool, "warning"));
  CHECK(mieco_call(".fail", how, pool, &res) == MIECO_OK && n_warnings == 2);
  CHECK(last_class[0] == '\0' && n_samples_at_fault == 0);

  CHECK(mieco_call("no_such", args, pool, &res) == MIECO_NO_FUNCTION);
  CHECK(strstr(mieco_error(), "no function") != NULL && mieco_error_arg() == NULL);
  CHECK(mieco_call(".echo", m, pool, &res) == MIECO_INPUT_ERROR);   // Not a list.

  // After a call that failed, no call is running: a pool that can't give
  // memory says so with NULL, and doesn't raise an error with nowhere to go.
  CHECK(mi_pool_alloc(pool, SIZE_MAX / 2, 8) == NULL);
  CHECK(mi_node_new(pool, MI_T_DOUBLE, SIZE_MAX / 4) == NULL);

  // ... and one that works after them.
  CHECK(mieco_call(".echo", args, pool, &res) == MIECO_OK && mi_node_identical(res, args));
  CHECK(strcmp(mieco_version(), "0.1.0") == 0 || strchr(mieco_version(), '.') != NULL);

  mi_pool_free(pool);
  mi_pool_free(NULL);
}


//======================================================
// A function of mieco's by name, without R: the alpha
// diversity metrics (call_alpha.c).
//======================================================

static mi_node *strings (mi_pool *pool, int n, const char *const *x) {
  mi_node *node = mi_node_new(pool, MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) node->v.s[k] = x[k];
  return node;
}

static mi_node *integers (mi_pool *pool, int n, const int *x) {
  return mi_node_wrap(pool, MI_T_INTEGER, x, (size_t) n);
}

static int is_string (const mi_node *x, const char *s) {
  return x && x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && strcmp(x->v.s[0], s) == 0;
}

// Shannon's index of the samples (1, 1, 2) and (3, 0, 3): 1.5 log(2) and
// log(2), by hand.
static int is_answer (const mi_node *x) {
  return x && x->type == MI_T_DOUBLE && x->n == 2 &&
    fabs(x->v.d[0] - 1.0397207708399179) < 1e-15 &&
    fabs(x->v.d[1] - 0.6931471805599453) < 1e-15;
}

static void test_alpha (void) {
  mi_pool *pool = mi_pool_new();
  mi_node *res  = NULL;

  // Samples in rows, with names.
  static const double      x[6]     = { 1, 3, 1, 0, 2, 3 };
  static const int         dim[2]   = { 2, 3 }, mid[2] = { 3, 2 };
  static const char *const ids[2]   = { "S1", "S2" };
  mi_node *m  = mi_node_wrap(pool, MI_T_DOUBLE, x, 6);
  mi_node *dn = mi_node_new(pool, MI_T_LIST, 2);
  dn->v.list[0] = strings(pool, 2, ids);
  mi_node_set_attr(pool, m, "dim",      integers(pool, 2, dim));
  mi_node_set_attr(pool, m, "dimnames", dn);

  mi_node *args = mi_node_new(pool, MI_T_LIST, 1);
  mi_node_set(pool, args, 0, "counts", m);
  CHECK(mieco_has("shannon"));
  CHECK(mieco_call("shannon", args, pool, &res) == MIECO_OK);
  CHECK(is_answer(res));
  CHECK(mi_node_attr(res, "names") && strcmp(mi_node_attr(res, "names")->v.s[1], "S2") == 0);
  CHECK(mi_node_inherits(res, "mieco") && is_string(mi_node_attr(res, "method"), "shannon"));

  // The record of the call.
  mi_node *info = mi_node_attr(res, ".mieco");
  CHECK(is_string(mi_node_get(info, "fn"), "shannon"));
  CHECK(is_string(mi_node_get(info, "kind"), "alpha"));
  CHECK(is_string(mi_node_get(info, "title"), "Shannon Diversity Index"));
  mi_node *history = mi_node_get(info, "history");
  CHECK(history && history->n == 1);
  CHECK(is_string(mi_node_get(history->v.list[0], "fn"), "shannon"));
  CHECK(is_string(mi_node_get(history->v.list[0], "omitted"), "counts"));
  CHECK(mi_node_get(history->v.list[0], "args") == NULL);

  // The same table by compressed columns, the samples in the columns.
  static const int i[5] = { 0, 1, 2, 0, 2 }, p[3] = { 0, 3, 5 };
  static const double v[5] = { 1, 1, 2, 3, 3 };
  mi_node *sp = mi_node_new(pool, MI_T_LIST, 5);
  mi_node_set(pool, sp, 0, "i", integers(pool, 5, i));
  mi_node_set(pool, sp, 1, "p", integers(pool, 3, p));
  mi_node_set(pool, sp, 2, "x", mi_node_wrap(pool, MI_T_DOUBLE, v, 5));
  mi_node_set(pool, sp, 3, "Dim", integers(pool, 2, mid));
  mi_node_set(pool, sp, 4, "Dimnames", mi_node_new(pool, MI_T_LIST, 2));
  mi_node_set_attr(pool, sp, "class", mi_node_string(pool, "dgCMatrix"));
  mi_node *both = mi_node_new(pool, MI_T_LIST, 2);
  mi_node_set(pool, both, 0, "counts", sp);
  mi_node_set(pool, both, 1, "margin", mi_node_double(pool, 2));
  CHECK(mieco_call("shannon", both, pool, &res) == MIECO_OK);
  CHECK(is_answer(res) && mi_node_attr(res, "names") == NULL);
  history = mi_node_get(mi_node_attr(res, ".mieco"), "history");
  CHECK(mi_node_get(mi_node_get(history->v.list[0], "args"), "margin")->v.d[0] == 2);

  // ... and by a binding that knows itself where the samples are.
  mi_node_set_attr(pool, sp, ".margin", mi_node_integer(pool, 2));
  mi_node_set(pool, args, 0, "counts", sp);
  CHECK(mieco_call("shannon", args, pool, &res) == MIECO_OK && is_answer(res));
  history = mi_node_get(mi_node_attr(res, ".mieco"), "history");
  CHECK(mi_node_get(history->v.list[0], "args") == NULL);

  // Errors name their argument, and some have a class.
  mi_node_set(pool, both, 0, "counts", m);
  mi_node_set(pool, both, 1, "margin", mi_node_integer(pool, 3));
  CHECK(mieco_call("shannon", both, pool, &res) == MIECO_INPUT_ERROR && res == NULL);
  CHECK(strcmp(mieco_error(), "`margin` must be 1 or 2.") == 0);
  CHECK(mieco_error_arg() && strcmp(mieco_error_arg(), "margin") == 0);
  CHECK(mieco_error_class() == NULL);
  mi_node *done = mi_node_new(pool, MI_T_LIST, 2);
  mi_node_set(pool, done, 0, "kind", mi_node_string(pool, "table"));
  mi_node_set(pool, done, 1, "norm", mi_node_string(pool, "clr"));
  mi_node_set_attr(pool, m, ".mieco", done);
  mi_node_set(pool, args, 0, "counts", m);
  CHECK(mieco_call("shannon", args, pool, &res) == MIECO_INPUT_ERROR);
  CHECK(mieco_error_class() && strcmp(mieco_error_class(), "mieco_norm_error") == 0);
  mi_node_set_attr(pool, m, ".mieco", NULL);
  CHECK(mieco_call("shannon", NULL, pool, &res) == MIECO_INPUT_ERROR);
  CHECK(mieco_error_class() == NULL && strcmp(mieco_error_arg(), "counts") == 0);

  // Every function, for one thread and for several, and its table of
  // arguments.
  enum { N = 400, D = 25 };
  static double big[N * D];
  static const int bdim[2] = { N, D };
  for (int k = 0; k < N * D; k++) big[k] = (k * 7919) % 10007 % 11;
  mi_node *b = mi_node_wrap(pool, MI_T_DOUBLE, big, N * D);
  mi_node_set_attr(pool, b, "dim", integers(pool, 2, bdim));
  mi_node_set(pool, args, 0, "counts", b);
  // (Of all pairs of 400 samples, stochasticity_ratio() took longer than all the rest: 100 for it.)
  static const int  qdim[2] = { N / 4, D };
  mi_node          *quarter = mi_node_wrap(pool, MI_T_DOUBLE, big, N / 4 * D);
  mi_node_set_attr(pool, quarter, "dim", integers(pool, 2, qdim));
  mi_node *few  = mi_node_new(pool, MI_T_LIST, 2);
  mi_node *name = mi_node_new(pool, MI_T_LIST, 1);
  mi_node_set(pool, few, 0, "counts", b);
  mi_node_set(pool, few, 1, "cpus", mi_node_integer(pool, 1));
  for (int k = 0; k < mieco_n_functions(); k++) {
    const char *fn = mieco_function(k);
    if (fn[0] == '.') continue;
    mi_node *one = NULL, *table = NULL;
    mi_node_set(pool, name, 0, "name", mi_node_string(pool, fn));
    CHECK(mieco_call(".args", name, pool, &table) == MIECO_OK);
    if (!mi_node_get(table, "name")->n || strcmp(mi_node_get(table, "name")->v.s[0], "counts") != 0) continue;   // Of other data: test_frame().
    CHECK(mi_node_get(table, "required")->v.i[0] == (strcmp(fn, "assembly_processes") != 0 && strcmp(fn, "composition_power") != 0));
    // Those that need more: below, test_taxa(), test_features(), test_models(), test_tables(), test_da_models() and test_eco().
    const mi_node *args_of = mi_node_get(table, "name"), *need = mi_node_get(table, "required");
    int            more = strcmp(args_of->v.s[1], "tree") == 0 || strcmp(args_of->v.s[1], "formula") == 0 || strcmp(fn, "phylo_signal") == 0 || strcmp(fn, "valencia") == 0 || strcmp(fn, "rpca_joint") == 0 || strcmp(fn, "composition_power") == 0 || strcmp(args_of->v.s[1], "conc") == 0, cpus = 0;
    for (size_t j = 1; j < need->n; j++) { more |= need->v.i[j]; cpus |= strcmp(args_of->v.s[j], "cpus") == 0; more |= strcmp(args_of->v.s[j], "term") == 0; }
    if (more || !cpus) continue;
    mi_node *of = strcmp(fn, "stochasticity_ratio") == 0 ? quarter : b;
    mi_node_set(pool, few,  0, "counts", of);
    mi_node_set(pool, args, 0, "counts", of);
    CHECK(mieco_call(fn, few,  pool, &one) == MIECO_OK);
    CHECK(mieco_call(fn, args, pool, &res) == MIECO_OK);
    CHECK(one && res && mi_node_identical(one, res));
  }

  // brillouin(), which uses the core's log-gamma, against R's value.
  static const double bx[6]   = { 3, 0, 2, 7, 1, 5 };
  static const int    bxd[2]  = { 3, 2 };
  mi_node *bn = mi_node_wrap(pool, MI_T_DOUBLE, bx, 6), *by = mi_node_new(pool, MI_T_LIST, 2);
  mi_node_set_attr(pool, bn, "dim", integers(pool, 2, bxd));
  mi_node_set(pool, by, 0, "counts", bn);
  mi_node_set(pool, by, 1, "margin", mi_node_integer(pool, 2));
  CHECK(mieco_has("brillouin"));
  CHECK(mieco_call("brillouin", by, pool, &res) == MIECO_OK);
  CHECK(res && res->n == 2 && fabs(res->v.d[0] - 0.46051701859880911) < 1e-14 &&
        fabs(res->v.d[1] - 0.71073159609815084) < 1e-14);

  // With a tree, ((A:1,B:2):0.5,C:3), whose tips are not in the table's
  // order. The lengths above the samples' features: 1 + 2 + 0.5, and 3.
  static const int         edge[8] = { 4, 5, 5, 4, 5, 1, 2, 3 }, edim[2] = { 4, 2 };
  static const double      len[4]  = { 0.5, 1, 2, 3 };
  static const char *const tips[3] = { "A", "B", "C" }, *const cols[3] = { "C", "B", "A" };
  static const double      y[6]    = { 0, 7, 2, 0, 1, 0 };
  mi_node *tree = mi_node_new(pool, MI_T_LIST, 4);
  mi_node *e    = integers(pool, 8, edge);
  mi_node_set_attr(pool, e, "dim", integers(pool, 2, edim));
  mi_node_set(pool, tree, 0, "edge",        e);
  mi_node_set(pool, tree, 1, "edge.length", mi_node_wrap(pool, MI_T_DOUBLE, len, 4));
  mi_node_set(pool, tree, 2, "Nnode",       mi_node_integer(pool, 2));
  mi_node_set(pool, tree, 3, "tip.label",   strings(pool, 3, tips));
  mi_node_set_attr(pool, tree, "class", mi_node_string(pool, "phylo"));
  mi_node *t  = mi_node_wrap(pool, MI_T_DOUBLE, y, 6);
  mi_node *tn = mi_node_new(pool, MI_T_LIST, 2);
  tn->v.list[1] = strings(pool, 3, cols);
  mi_node_set_attr(pool, t, "dim",      integers(pool, 2, dim));
  mi_node_set_attr(pool, t, "dimnames", tn);
  mi_node *two = mi_node_new(pool, MI_T_LIST, 2);
  mi_node_set(pool, two, 0, "counts", t);
  mi_node_set(pool, two, 1, "tree",   tree);
  CHECK(mieco_call("faith", two, pool, &res) == MIECO_OK);
  CHECK(res && res->n == 2 && res->v.d[0] == 3.5 && res->v.d[1] == 3);

  // UniFrac of the two, by hand: of the branches 0.5 + 1 + 2 and 3, none is
  // shared.
  CHECK(mieco_call("unweighted_unifrac", two, pool, &res) == MIECO_OK && res && res->n == 1 && res->v.d[0] == 1);

  // A tree that the kernels could not walk is refused.
  static const int loop[8] = { 4, 5, 5, 4, 5, 1, 2, 2 };
  e->v.i = (int *) loop;
  CHECK(mieco_call("faith", two, pool, &res) == MIECO_INPUT_ERROR);
  CHECK(strcmp(mieco_error_arg(), "tree") == 0 && strstr(mieco_error(), "do not make a tree") != NULL);

  mi_pool_free(pool);
}


//======================================================
// Distances by name (call_beta.c).
//======================================================
static void test_beta (void) {
  mi_pool *pool = mi_pool_new();
  mi_node *res  = NULL;

  // Bray-Curtis by hand: |1-3| + |1-0| + |2-3| over 4 + 6; and two samples
  // without counts, whose distance is not defined.
  static const double      x[12]  = { 1, 3, 0, 0, 1, 0, 0, 0, 2, 3, 0, 0 };
  static const int         dim[2] = { 4, 3 };
  static const char *const ids[4] = { "S1", "S2", NULL, "S4" };
  mi_node *m  = mi_node_wrap(pool, MI_T_DOUBLE, x, 12);
  mi_node *dn = mi_node_new(pool, MI_T_LIST, 2);
  dn->v.list[0] = strings(pool, 4, ids);
  mi_node_set_attr(pool, m, "dim",      integers(pool, 2, dim));
  mi_node_set_attr(pool, m, "dimnames", dn);
  mi_node *args = mi_node_new(pool, MI_T_LIST, 1);
  mi_node_set(pool, args, 0, "counts", m);
  int before = n_warnings;
  CHECK(mieco_call("bray", args, pool, &res) == MIECO_OK && res && res->n == 6);
  CHECK(res && res->v.d[0] == 0.4 && res->v.d[1] == 1 && mi_isnan(res->v.d[5]));
  CHECK(mi_node_inherits(res, "mieco") && mi_node_inherits(res, "dist") && mi_node_attr(res, "Size")->v.i[0] == 4);
  CHECK(is_string(mi_node_get(mi_node_attr(res, ".mieco"), "plots"), "heatmap"));
  CHECK(n_warnings == before + 1 && strcmp(last_class, "mieco_invalid_distances") == 0);
  CHECK(strcmp(last_samples, "NULL|S4|") == 0 && strstr(last_text, "1 distance of Bray-Curtis Dissimilarity is not finite") == last_text);

  // What "auto" chose is said, and is in the history, last.
  int said = n_messages;
  CHECK(mieco_call("aitchison", args, pool, &res) == MIECO_OK && n_messages == said + 1);
  CHECK(strcmp(last_text, "pseudocount = 0.5: half the smallest value above zero.") == 0);
  mi_node *step = mi_node_get(mi_node_attr(res, ".mieco"), "history")->v.list[0];
  CHECK(step->n == 3 && mi_node_get(step->v.list[2], "pseudocount")->v.d[0] == 0.5);

  // The core's own signif(), for the pseudocount: a half to the even digit.
  if (MI_GUARD()) {
    CHECK(mi_fprec(1.15, 2) == 1.2 && mi_fprec(0.125, 2) == 0.12 && mi_fprec(0.5, 2) == 0.5);
    CHECK(mi_fprec(1234, 2) == 1200 && mi_fprec(-0.0666, 2) == -0.067 && mi_fprec(9.96, 2) == 10);
    CHECK(mi_fprec(0, 2) == 0 && mi_fprec(INFINITY, 2) == INFINITY && mi_fprec(5e-324, 2) == 5e-324);
  }
  CHECK(mi_end() == MI_OK);

  // `clust`: one that is none is an error of the argument, before that of
  // `pairs`, which comes before that of the two together.
  mi_node *more = mi_node_new(pool, MI_T_LIST, 3);
  mi_node_set(pool, more, 0, "counts", m);
  mi_node_set(pool, more, 1, "clust", mi_node_string(pool, "average"));
  mi_node_set(pool, more, 2, "pairs", mi_node_integer(pool, 1));
  CHECK(mieco_call("bray", more, pool, &res) == MIECO_INPUT_ERROR && res == NULL);
  CHECK(strcmp(mieco_error_arg(), "clust") == 0 && strstr(mieco_error(), "`clust` needs every distance") == mieco_error());
  mi_node_set(pool, more, 2, "pairs", mi_node_integer(pool, 7));
  CHECK(mieco_call("bray", more, pool, &res) == MIECO_INPUT_ERROR && strcmp(mieco_error_arg(), "pairs") == 0);
  mi_node_set(pool, more, 1, "clust", mi_node_string(pool, "ward"));
  CHECK(mieco_call("bray", more, pool, &res) == MIECO_INPUT_ERROR && strcmp(mieco_error_arg(), "clust") == 0);

  // `pairs`: the others are NA. And `norm`, by the start of its name.
  mi_node_set(pool, more, 1, "norm",  mi_node_string(pool, "Per"));
  mi_node_set(pool, more, 2, "pairs", mi_node_double(pool, 1));
  CHECK(mieco_call("bray", more, pool, &res) == MIECO_OK && res && !mi_isnan(res->v.d[0]) && mi_node_is_na(res->v.d[1]));
  CHECK(is_string(mi_node_get(mi_node_attr(res, ".mieco"), "norm"), "percent"));
  mi_node_set(pool, more, 1, "norm",  mi_node_string(pool, "r"));
  CHECK(mieco_call("bray", more, pool, &res) == MIECO_INPUT_ERROR);
  CHECK(strstr(mieco_error(), "`norm` must be one of \"none\", \"percent\"") == mieco_error());

  mi_pool_free(pool);
}


//======================================================
// hclust_tree() against R's hclust(), to the last bit,
// and `clust` in a call.
//======================================================
static void check_trees (const double *d, const hclust_case_t *cases) {
  for (int k = 0; k < 8; k++) {
    const hclust_case_t *h = cases + k;
    int    merge[2 * (HCLUST_N - 1)], order[HCLUST_N];
    double height[HCLUST_N - 1];
    int    status = -1, same = 0;
    if (MI_GUARD()) {
      status = hclust_tree(d, HCLUST_N, hclust_method(h->method), NULL, merge, height, order);
      same   = memcmp(merge, h->merge, sizeof merge) == 0 && memcmp(order, h->order, sizeof order) == 0;
      for (int i = 0; i < HCLUST_N - 1; i++) same = same && height[i] == h->height[i];
    }
    CHECK(mi_end() == MI_OK && status == HCLUST_OK);
    if (!same) fprintf(stderr, "hclust %s:\n", h->method);
    CHECK(same);
  }
}

// hclust_cut(), hclust_cophenetic() and hclust_reorder() against R's
// cutree(), cophenetic() and reorder(), on the first trees.
static void test_hclust_cut (void) {
  enum { N_PAIRS = HCLUST_N * (HCLUST_N - 1) / 2 };
  for (int m = 0; m < 8; m++) {
    const hclust_case_t *h = HCLUST_THIRDS_TREES + m;
    const hclust_use_t  *u = HCLUST_THIRDS_USES  + m;
    int    groups[HCLUST_N], order[HCLUST_N];
    double d[N_PAIRS];
    if (MI_GUARD()) {
      for (int k = 1; k <= HCLUST_N; k++) {
        CHECK(hclust_cut(h->merge, h->height, HCLUST_N, k, NAN, groups) == HCLUST_OK);
        CHECK(memcmp(groups, u->groups + (k - 1) * HCLUST_N, sizeof groups) == 0);
      }
      int status = hclust_cut(h->merge, h->height, HCLUST_N, 0, h->height[4], groups);
      if (u->at_height[0] == 0) CHECK(status == HCLUST_NOT_SORTED);
      else CHECK(status == HCLUST_OK && memcmp(groups, u->at_height, sizeof groups) == 0);
      
      hclust_cophenetic(h->merge, h->height, HCLUST_N, d);
      int same = 1;
      for (int i = 0; i < N_PAIRS; i++) same = same && d[i] == u->cophenetic[i];
      CHECK(same);
      
      hclust_reorder(h->merge, HCLUST_N, HCLUST_WEIGHTS, 0, order);
      CHECK(memcmp(order, u->by_sum, sizeof order) == 0);
      hclust_reorder(h->merge, HCLUST_N, HCLUST_WEIGHTS, 1, order);
      CHECK(memcmp(order, u->by_mean, sizeof order) == 0);
    }
    CHECK(mi_end() == MI_OK);
  }
  
  // Two points; a merge lower than the one before; and no such cut.
  static const int    pair[2] = { -1, -2 }, line[4] = { -1, -3, -2, 1 };
  static const double one[1] = { 1 }, falls[2] = { 2, 1 }, down[2] = { 5, 4 }, missing[2] = { NAN, 4 };
  int    g[3], o[2];
  double x[3];
  if (MI_GUARD()) {
    CHECK(hclust_cut(pair, one, 2, 0, 1, g) == HCLUST_OK && g[0] == 1 && g[1] == 1);
    CHECK(hclust_cut(pair, one, 2, 0, 0.5, g) == HCLUST_OK && g[0] == 1 && g[1] == 2);
    CHECK(hclust_cut(pair, one, 2, 0, INFINITY, g) == HCLUST_OK && g[0] == 1 && g[1] == 1);
    CHECK(hclust_cut(pair, one, 2, 0, NAN, g) == HCLUST_NO_CUT);
    CHECK(hclust_cut(pair, one, 2, 3, 1, g) == HCLUST_NO_CUT && hclust_cut(pair, one, 2, -1, 1, g) == HCLUST_NO_CUT);
    CHECK(hclust_cut(line, falls, 3, 0, 1, g) == HCLUST_NOT_SORTED);
    CHECK(hclust_cut(line, falls, 3, 2, 0, g) == HCLUST_OK && g[0] == 1 && g[1] == 1 && g[2] == 2);
    hclust_cophenetic(line, falls, 3, x);
    CHECK(x[0] == 2 && x[1] == 1 && x[2] == 1);
    hclust_reorder(pair, 2, down, 0, o);
    CHECK(o[0] == 2 && o[1] == 1);
    hclust_reorder(pair, 2, missing, 0, o);
    CHECK(o[0] == 2 && o[1] == 1);
  }
  CHECK(mi_end() == MI_OK);
}

static void test_hclust (void) {
  
  check_trees(HCLUST_THIRDS, HCLUST_THIRDS_TREES);
  check_trees(HCLUST_TIED,   HCLUST_TIED_TREES);
  CHECK(hclust_method("ward.D2") == HCLUST_WARD_D2 && hclust_method("ward") == -1);
  
  // Two points; sizes given (R: 4.6 for the second); and what has no tree.
  static const double two[1] = { 0.5 }, three[3] = { 1, 4, 5 }, sizes[3] = { 2, 3, 4 };
  static const double gap[3] = { 1, NAN, 2 }, far[3] = { 1e200, 1e200, 1e200 };
  int    merge[4], order[3], along[4];
  double height[2];
  if (MI_GUARD()) {
    CHECK(hclust_tree(two, 2, HCLUST_CENTROID, NULL, merge, height, order) == HCLUST_OK);
    CHECK(merge[0] == -1 && merge[1] == -2 && height[0] == 0.5 && order[0] == 1 && order[1] == 2);
    CHECK(hclust_tree(three, 3, HCLUST_AVERAGE, sizes, merge, height, order) == HCLUST_OK);
    CHECK(merge[1] == -3 && merge[3] == 1 && height[1] == 4.6 && order[0] == 3 && order[1] == 1);
    CHECK(hclust_tree(gap, 3, HCLUST_SINGLE,  NULL, merge, height, order) == HCLUST_NOT_FINITE);
    CHECK(hclust_tree(far, 3, HCLUST_WARD_D2, NULL, merge, height, order) == HCLUST_TOO_LARGE);
    
    // Points on a line, from its middle: along its axis, one way or the other.
    double line[6] = { 2, 1, 1, 3, 1, 2 };   // at 0, 2, -1, 1
    clust_by_pcoa(line, 4, 1, along);
    int up = along[0] == 3;
    CHECK(along[up ? 0 : 3] == 3 && along[up ? 1 : 2] == 1 && along[up ? 2 : 1] == 4 && along[up ? 3 : 0] == 2);
    static const int back[4] = { 3, 1, 4, 2 };
    clust_reorder(line, 4, back);
    CHECK(line[0] == 1 && line[1] == 2 && line[2] == 3 && line[3] == 1 && line[4] == 2 && line[5] == 1);
  }
  CHECK(mi_end() == MI_OK);
  
  // By name: the samples in the tree's order, and named by their places.
  mi_pool *pool = mi_pool_new();
  mi_node *res  = NULL;
  static const double x[4]   = { 1, 9, 2, 8 };
  static const int    dim[2] = { 4, 1 };
  mi_node *m    = mi_node_wrap(pool, MI_T_DOUBLE, x, 4);
  mi_node *args = mi_node_new(pool, MI_T_LIST, 2);
  mi_node_set_attr(pool, m, "dim", integers(pool, 2, dim));
  mi_node_set(pool, args, 0, "counts", m);
  mi_node_set(pool, args, 1, "clust", mi_node_string(pool, "complete"));
  CHECK(mieco_call("euclidean", args, pool, &res) == MIECO_OK && res && res->n == 6);
  if (res) {
    static const int want[4] = { 1, 3, 2, 4 };
    CHECK(memcmp(mi_node_attr(res, "order")->v.i, want, sizeof want) == 0);
    CHECK(strcmp(mi_node_attr(res, "Labels")->v.s[1], "3") == 0);
    CHECK(res->v.d[0] == 1 && res->v.d[1] == 8 && res->v.d[2] == 7 && res->v.d[3] == 7 && res->v.d[4] == 6 && res->v.d[5] == 1);
    CHECK(is_string(mi_node_get(mi_node_attr(res, ".mieco"), "clust"), "complete"));
    CHECK(strcmp(res->attr_name[res->n_attr - 1], ".mieco") == 0);
  }

  mi_pool_free(pool);
}


//======================================================
// The distances among features, from a tree or as given
// (frame_taxa.c), and metrics by name (metrics.c), against
// R's values (mpd(x, tree), ...).
//======================================================
static mi_node *with_args (mi_pool *pool, const mi_node *counts, const char *a, mi_node *x, const char *b, mi_node *y) {
  mi_node *args = mi_node_new(pool, MI_T_LIST, b ? 3 : 2);
  mi_node_set(pool, args, 0, "counts", (mi_node *) counts);
  mi_node_set(pool, args, 1, a, x);
  if (b) mi_node_set(pool, args, 2, b, y);
  return args;
}

static mi_node *matrix_of (mi_pool *pool, const double *x, int n_rows, int n_cols, mi_node *rows, mi_node *cols) {
  mi_node *m   = mi_node_wrap(pool, MI_T_DOUBLE, x, (size_t) n_rows * n_cols);
  mi_node *dim = mi_node_new(pool, MI_T_INTEGER, 2), *names = mi_node_new(pool, MI_T_LIST, 2);
  dim->v.i[0] = n_rows;
  dim->v.i[1] = n_cols;
  if (rows) names->v.list[0] = rows;
  if (cols) names->v.list[1] = cols;
  mi_node_set_attr(pool, m, "dim",      dim);
  mi_node_set_attr(pool, m, "dimnames", names);
  return m;
}

static int is_input_error (const char *fn, const mi_node *args, mi_pool *pool, const char *arg, const char *text) {
  mi_node *res = NULL;
  if (mieco_call(fn, args, pool, &res) != MIECO_INPUT_ERROR) return 0;
  const char *a = mieco_error_arg();
  return (arg ? a && strcmp(a, arg) == 0 : a == NULL) && strstr(mieco_error(), text) != NULL;
}

static void test_taxa (void) {
  mi_pool *pool = mi_pool_new();
  mi_node *res  = NULL;

  // (((A:1,B:2):0.5,C:3):0.25,(D:1.5,E:1):0.75), of which the table has four
  // tips, in another order.
  static const double      x[16]    = { 4, 0, 2, 1, 3, 5, 0, 0, 0, 2, 6, 1, 7, 1, 1, 3 };
  static const char *const taxa[4]  = { "C", "A", "D", "B" };
  static const int         edge[16] = { 6, 7, 8, 8, 7, 6, 9, 9, 7, 8, 1, 2, 3, 9, 4, 5 }, edim[2] = { 8, 2 };
  static const double      len[8]   = { 0.25, 0.5, 1, 2, 3, 0.75, 1.5, 1 };
  static const char *const tips[5]  = { "A", "B", "C", "D", "E" };
  mi_node *m    = matrix_of(pool, x, 4, 4, NULL, strings(pool, 4, taxa));
  mi_node *tree = mi_node_new(pool, MI_T_LIST, 4), *e = integers(pool, 16, edge);
  mi_node_set_attr(pool, e, "dim", integers(pool, 2, edim));
  mi_node_set(pool, tree, 0, "edge",        e);
  mi_node_set(pool, tree, 1, "edge.length", mi_node_wrap(pool, MI_T_DOUBLE, len, 8));
  mi_node_set(pool, tree, 2, "Nnode",       mi_node_integer(pool, 4));
  mi_node_set(pool, tree, 3, "tip.label",   strings(pool, 5, tips));
  mi_node_set_attr(pool, tree, "class", mi_node_string(pool, "phylo"));

  // The same distances, by the table's features and one more, as a matrix.
  static const char *const labels[5] = { "B", "D", "E", "C", "A" };
  static const double      dm[25]    = {
    0, 5, 4.5, 5.5, 3,   5, 0, 2.5, 5.5, 4,   4.5, 2.5, 0, 5, 3.5,   5.5, 5.5, 5, 0, 4.5,   3, 4, 3.5, 4.5, 0 };
  mi_node *d = matrix_of(pool, dm, 5, 5, strings(pool, 5, labels), NULL);

  static const struct { const char *fn, *div, *metric; int n; double v[6]; } CASES[] = {
    { "mpd",           "alpha_div", "Mean Pairwise", 4, { 4.333333333333333, 4, 5.333333333333333, 5.333333333333333 } },
    { "mntd",          "alpha_div", "mnnd",          4, { 3.5, 3.3333333333333335, 5.166666666666667, 5.166666666666667 } },
    { "weighted_mpd",  "alpha_div", "RaoQ",          4, { 2.7653061224489797, 2.03125, 2.6419753086419755, 2.96 } },
    { "weighted_mntd", "alpha_div", "wmntd",         4, { 3.4285714285714284, 3.25, 5.1111111111111107, 5.0999999999999996 } },
    { "beta_mpd",      "beta_div",  "betaMPD",       6, { 3.3888888888888888, 3.6666666666666665, 3.6666666666666665,
                                                          3.6111111111111112, 3.6111111111111112, 3.5555555555555554 } },
    { "beta_mntd",     "beta_div",  "bmntd",         6, { 1.4166666666666667, 1.1666666666666667, 1.1666666666666667, 1.25, 1.25, 0 } },
    { "weighted_beta_mpd",  "beta_div", "wbmpd",     6, { 3.25, 4.3571428571428568, 3.0571428571428569,
                                                          3.5138888888888888, 3.4750000000000001, 3.9444444444444446 } },
    { "weighted_beta_mntd", "beta_div", "wbmntd",    6, { 1.1428571428571428, 1.6547619047619047, 0.72142857142857153, 1.4375, 1.3875, 0 } },
    { "philr_distance",     "beta_div", "PhILR",     6, { 5.5561700164492853, 6.3030830016950077, 3.785745576082411,
                                                          5.435463019547365, 5.0550867889310291, 3.297310778148296 } },
  };
  for (size_t k = 0; k < sizeof(CASES) / sizeof(CASES[0]); k++) {
    int      philr = k == 8;   // Which takes no distances, but has logs.
    mi_node *half  = mi_node_double(pool, 0.5), *metric = mi_node_string(pool, CASES[k].metric), *by_name = NULL;
    for (int by_dm = 0; by_dm < 2 - philr; by_dm++) {
      mi_node *args = with_args(pool, m, by_dm ? "taxa_dm" : "tree", by_dm ? d : tree, philr ? "pseudocount" : NULL, half);
      CHECK(mieco_call(CASES[k].fn, args, pool, &res) == MIECO_OK && res && res->n == (size_t) CASES[k].n);
      for (int i = 0; res && i < CASES[k].n; i++) CHECK(fabs(res->v.d[i] - CASES[k].v[i]) <= 1e-14 * CASES[k].v[i] * (philr ? 100 : 1));
    }
    // By its name, or a part of it: the same result, its history too.
    mi_node *one = philr ? NULL : res;
    mi_node *any = with_args(pool, m, philr ? "tree" : "taxa_dm", philr ? tree : d, "metric", metric);
    CHECK(mieco_call(CASES[k].div, any, pool, &by_name) == MIECO_OK && by_name);
    CHECK(!one || mi_node_identical(one, by_name));
    CHECK(is_string(mi_node_get(mi_node_attr(by_name, ".mieco"), "fn"), CASES[k].fn));
  }

  // What is said is said of the function that was called.
  mi_node *metric = mi_node_string(pool, "aitchison");
  CHECK(mieco_call("beta_div", with_args(pool, m, "metric", metric, NULL, NULL), pool, &res) == MIECO_OK);
  CHECK(strcmp(last_text, "pseudocount = 0.5: half the smallest value above zero.") == 0);
  CHECK(is_string(mi_node_get(mi_node_attr(res, ".mieco"), "fn"), "aitchison"));
  CHECK(mieco_call("beta_div", with_args(pool, m, "metric", mi_node_string(pool, "bray"), "clust", mi_node_string(pool, "single")),
                   pool, &res) == MIECO_OK && res && mi_node_attr(res, "order") != NULL);

  // Errors.
  mi_node *no  = mi_node_string(pool, "nope");
  CHECK(is_input_error("alpha_div", with_args(pool, m, "metric", no, NULL, NULL), pool, "metric",
                       "`metric = \"nope\"` does not match any option: \nace, berger, brillouin, bwpd, chao1, dominance, faith, fisher, gini,\ngoods_coverage"));
  mi_node *bra = mi_node_string(pool, "brayb");
  CHECK(mieco_call("beta_div", with_args(pool, m, "metric", bra, NULL, NULL), pool, &res) == MIECO_OK && is_string(mi_node_attr(res, "method"), "bray_balanced"));
  mi_node *uni = mi_node_string(pool, "J");
  CHECK(is_input_error("beta_div", with_args(pool, m, "metric", uni, NULL, NULL), pool, "metric",
                       "matches multiple options: jaccard, jaccard_nestedness, jaccard_turnover, jensen, jsd"));
  CHECK(mieco_call("beta_div", with_args(pool, m, "margin", mi_node_integer(pool, 1), NULL, NULL), pool, &res) == MIECO_ERROR);
  CHECK(is_input_error("mpd", with_args(pool, m, "tree", tree, "taxa_dm", d), pool, NULL, "Give either `tree` or `taxa_dm`, not both."));
  static const double crooked[4] = { 0, 1, 2, 0 };
  CHECK(is_input_error("beta_mpd", with_args(pool, m, "taxa_dm", matrix_of(pool, crooked, 2, 2, NULL, NULL), NULL, NULL), pool, "taxa_dm",
                       "`taxa_dm` must be a dist object or a symmetric numeric matrix."));
  mi_node *few = matrix_of(pool, dm, 5, 5, NULL, NULL);
  CHECK(is_input_error("mntd", with_args(pool, m, "taxa_dm", few, NULL, NULL), pool, "taxa_dm", "must have one row per taxon of `counts` (4)"));
  static const char *const others[4] = { "C", "x", "D", "y" };
  mi_node *odd = matrix_of(pool, x, 4, 4, NULL, strings(pool, 4, others));
  CHECK(is_input_error("mntd", with_args(pool, odd, "taxa_dm", d, NULL, NULL), pool, NULL, "2 taxa of `counts` are not in `taxa_dm`: \"x\", \"y\"."));
  CHECK(is_input_error("philr_distance", with_args(pool, odd, "tree", tree, NULL, NULL), pool, NULL, "2 features of `counts` are not in `tree`: \"x\", \"y\"."));

  // Trees that the kernels could not walk.
  static const int loop[16] = { 6, 7, 8, 8, 7, 6, 9, 9, 7, 8, 1, 2, 3, 9, 4, 4 };
  static const int far[16]  = { 6, 7, 8, 8, 7, 6, 9, 9, 7, 8, 1, 2, 3, 9, 4, 99 };
  e->v.i = (int *) loop;
  CHECK(mieco_call("mpd", with_args(pool, m, "tree", tree, NULL, NULL), pool, &res) == MIECO_ERROR && strstr(mieco_error(), "malformed edge matrix"));
  e->v.i = (int *) far;
  CHECK(mieco_call("philr_distance", with_args(pool, m, "tree", tree, NULL, NULL), pool, &res) == MIECO_ERROR && strstr(mieco_error(), "malformed edge matrix"));

  mi_pool_free(pool);
}


//======================================================
// Linear algebra, model fits and searches (linalg.h),
// against R 4.3.3's results on the reference BLAS. All
// but the last two groups are sums, products, quotients
// and square roots, which IEEE 754 rounds one way: the
// same bits on every platform, or a compiler has fused
// or reordered something.
//======================================================
static int same_bits (const double *a, const double *b, int n) {
  for (int i = 0; i < n; i++) if (!(a[i] == b[i])) {
    fprintf(stderr, "  value %d: %.17g, not %.17g\n", i, a[i], b[i]);
    return 0;
  }
  return 1;
}
static int within (const double *a, const double *b, int n, double tol) {
  for (int i = 0; i < n; i++) if (!(fabs(a[i] - b[i]) <= tol * (1 + fabs(b[i])))) {
    fprintf(stderr, "  value %d: %.17g, not %.17g\n", i, a[i], b[i]);
    return 0;
  }
  return 1;
}

static double cubic   (double x, void *n) { ++*(int *) n; return x * x * x - 2 * x - 5; }
static double quartic (double x, void *n) { ++*(int *) n; double t = x * x - 2; return t * t - x / 3; }

static void test_linalg_inner (void) {

  // An intercept, two groups, a column that depends on them, and a number.
  double X[40] = { 1,1,1,1,1,1,1,1,  0,0,1,1,0,0,1,1,  1,0,0,2,1,3,0,1,  0,0,0,0,0,0,0,0,
                   0.1,1.7,-0.6,2.9,0.4,-1.3,0.8,3.3 };
  for (int i = 0; i < 8; i++) X[24 + i] = X[8 + i] * 2 - X[16 + i] + 1;
  const double y[8] = { 1.25, -0.5, 3.75, 0.1, 2.2, 1.9, -1.1, 0.7 };
  static const double qr_all[] = {
    -2.8284271247461903, 0.35355339059327373, 0.35355339059327373,
    0.35355339059327373, 0.35355339059327373, 0.35355339059327373,
    0.35355339059327373, 0.35355339059327373, -1.4142135623730949,
    1.4142135623730951, -0.44590290622280609, -0.44590290622280609,
    0.26120387496374137, 0.26120387496374137, -0.44590290622280609,
    -0.44590290622280609, -2.8284271247461898, -0.70710678118654702,
    2.7386127875258306, -0.3273360197140579, -0.022149962950631038,
    -0.75244670629085242, 0.40296072362616359, 0.037812351956052828,
    -2.5809397513308983, 1.9445436482630056, -0.082158383625774656,
    -3.821092775633693, -0.033786046349551076, -0.69013203256289424,
    0.055350218533371132, 0.60388977775263297, -2.8284271247461898,
    3.5355339059327373, -2.738612787525831, -3.5466213615542528e-16,
    -4.2664566391721419e-16, 0.9272021321844186, -0.074363800286778012,
    -0.095725785069211825 };
  static const double qraux[] = {
    1.3535533905932737, 1.2612038749637413, 1.4029607236261636,
    1.3934841424210869, 1.3544048607912413 };
  static const double coef[] = {
    1.1484210286001288, 0.62023212277908069, 0.16732331101712811, -99,
    -0.64477852165128502 };
  static const double resid[] = {
    -0.0012664874521288727, -0.55229754179294432, 1.5944797356300187,
    -0.13344206062473934, 1.1421670690432568, -0.58860303979818362,
    -2.3528303340581815, 0.8917926590529025 };
  static const double effects[] = {
    -2.9344931419241718, -0.4949747468305834, 0.51120772033815487,
    2.463758550965498, 1.2788707044770562, 0.27588131970416985,
    -2.9495948354772166, 0.65998484407282465 };
  la_qr_t q;
  CHECK(la_qr_new(&q, X, 8, 5, 1e-7) == LA_OK);
  CHECK(q.rank == 4 && q.pivot[2] == 2 && q.pivot[3] == 4 && q.pivot[4] == 3);
  CHECK(same_bits(q.qr, qr_all, 40));
  CHECK(same_bits(q.qraux, qraux, 5));
  double b[5], e[8], r[8], f[8];
  CHECK(la_lm_fit(&q, y, -99, b, e, r, f) == LA_OK);
  CHECK(same_bits(b, coef, 5) && same_bits(r, resid, 8) && same_bits(e, effects, 8));
  double bad[4] = { 1, 2, NAN, 1 };
  CHECK(la_qr_new(&q, bad, 2, 2, 1e-7) == LA_NOT_FINITE);

  // X'X of the independent columns, and that less 3, which is indefinite.
  static const double chol_S[] = {
    2.8284271247461903, 0, 0, 0, 1.4142135623730949, 1.4142135623730951, 0,
    0, 2.8284271247461898, -0.7071067811865468, 2.738612787525831, 0,
    2.5809397513308983, 1.9445436482630056, -0.082158383625775419,
    3.8210927756336925 };
  static const double inv_S[] = {
    0.46305269706464824, -0.30888253457299542, -0.16720602252167399,
    -0.017978528500248298, -0.30888253457299542, 0.660011757386892,
    0.06387228966548511, -0.09314590003938153, -0.16720602252167399,
    0.06387228966548511, 0.13339497400247699, 0.0020546889714569581,
    -0.017978528500248298, -0.09314590003938153, 0.0020546889714569581,
    0.068489632381898202 };
  static const double solve_A[] = {
    1.4249925328554358, -7.15516726403823, -0.73747386499402612,
    1.0971102150537633 };
  static const double values_A[] = {
    24.898132294957204, 13.512674239521276, 2.2918292268591567,
    0.34736423866236171 };
  static const double values_40[] = {
    5.1537747685785185, 1.3195477165373621, 5.1017011047189035e-17,
    -1.2133880493277573, -1.6060442794416514 };
  static const double vec_A[] = {
    0.28075666324308712, 0.13891538656633962, 0.32081974604854185,
    0.89384165374247426, 0.30053144265316156, -0.082553401359148793,
    0.86547179447189349, -0.39220448859548412, 0.88656916408989561,
    0.21411597291246781, -0.36873333799490304, -0.17940232127770164,
    -0.21178211753205467, 0.96334926243959262, 0.10985895034127335,
    -0.12262766523360713 };
  static const double d_B[] = {
    5.6694712280307611, 3.7961204180969901, 1.5800524566730327 };
  double Z[32], S[16], A[16], R[16], I[16];
  int    at = 0;
  memcpy(Z, X, 24 * sizeof(double));
  memcpy(Z + 24, X + 32, 8 * sizeof(double));
  la_crossprod(Z, 8, 4, Z, 4, S);
  memcpy(R, S, sizeof S);
  CHECK(la_chol(R, 4, &at) == LA_OK && same_bits(R, chol_S, 16));
  CHECK(la_chol2inv(R, 4, 4, I, &at) == LA_OK && same_bits(I, inv_S, 16));
  for (int i = 0; i < 16; i++) A[i] = S[i] - 3;
  double T[16], v[4] = { 1, -2, 0.5, 4 }, work[4 * 40], rcond;
  int    iwork[8];
  memcpy(T, A, sizeof A);
  CHECK(la_solve(T, 4, v, 1, DBL_EPSILON, &rcond, work, iwork, &at) == LA_OK);
  CHECK(same_bits(v, solve_A, 4) && rcond == 0.0080800465206023724);
  double neg[4] = { 1, 2, 2, 1 }, sing[4] = { 1, 2, 2, 4 };
  CHECK(la_chol(neg, 2, &at) == LA_NOT_POSDEF && at == 2);
  CHECK(la_solve(sing, 2, v, 1, DBL_EPSILON, NULL, work, iwork, &at) == LA_SINGULAR && at == 2);
  double H[144], hv[12] = { 1 };
  int    hi[24];
  for (int j = 0; j < 12; j++) for (int i = 0; i < 12; i++) H[12 * j + i] = 1.0 / (i + j + 1);
  CHECK(la_solve(H, 12, hv, 1, DBL_EPSILON, &rcond, work, hi, &at) == LA_RCOND && rcond > 2e-17 && rcond < 3e-17);

  // Eigenvalues: 4 x 4, and 40 x 40, which is reduced in blocks.
  double val[40], vec[16], *W = (double *) mi_alloc(la_eigenvalues_wlen(40), sizeof(double));
  memcpy(T, A, sizeof A);
  CHECK(la_eigenvalues(T, 4, val, W) == LA_OK && same_bits(val, values_A, 4));
  double *E = (double *) mi_alloc(1600, sizeof(double));
  for (int j = 1; j <= 40; j++) for (int i = 1; i <= 40; i++) E[40 * (j - 1) + i - 1] = (double) ((i * j) % 7) / (i + j);
  CHECK(la_eigenvalues(E, 40, val, W) == LA_OK);
  double some[5] = { val[0], val[1], val[19], val[38], val[39] };
  CHECK(same_bits(some, values_40, 5));

  // Vectors, by the sign rule.
  CHECK(la_eigen(A, 4, val, vec, W) == LA_OK);
  CHECK(within(val, values_A, 4, 1e-14) && within(vec, vec_A, 16, 1e-13));
  double B[24], d[3], u[24], w3[9];
  memcpy(B, X, 8 * sizeof(double));
  memcpy(B + 8, X + 16, 8 * sizeof(double));
  memcpy(B + 16, X + 32, 8 * sizeof(double));
  CHECK(la_svd(B, 8, 3, d, u, w3) == LA_OK && within(d, d_B, 3, 1e-14));
  for (int j = 0; j < 3; j++) for (int i = 0; i < 8; i++) {
    double s = 0;
    for (int k = 0; k < 3; k++) s += u[8 * k + i] * d[k] * w3[3 * k + j];
    CHECK(fabs(s - B[8 * j + i]) < 1e-14);
  }

  // glm.fit(): exp() and log() differ in the last bit between platforms.
  static const double g_coef[] = {
    2.9899600757814975, -1.0232465867676084, -0.24097206338349239 };
  static const double g_mu[] = {
    0.87463928813959135, 0.9358545896178474, 0.96559502407957487,
    0.4861655116646531, 0.86649583928776586, 0.67556934582530892,
    0.94252337762256566, 0.763417066595938 };
  static const double h_coef[] = {
    0.04380800888614584, 2.1427565024949842 };
  const double z[8]  = { 0, 1, 1, 0, 1, 1, 0, 1 }, pw[8] = { 1, 2, 1, 1, 3, 1, 0, 2 };
  const double of[8] = { 0, 0.1, 0.2, -0.3, 0, 0.5, 0, 0 };
  double   mu[8], eta[8];
  la_glm_t g;
  memset(&g, 0, sizeof g);
  g.family = &la_binomial_logit;
  g.x = B; g.y = z; g.weights = pw; g.offset = of; g.n = 8; g.p = 3; g.coef = b; g.mu = mu; g.eta = eta;
  double *gw = (double *) mi_alloc(la_glm_wlen(8, 3), sizeof(double));
  CHECK(la_glm_fit(&g, gw, iwork) == LA_OK && g.converged && g.iter == 5);
  CHECK(within(b, g_coef, 3, 1e-12) && within(mu, g_mu, 8, 1e-13));
  const double dev1 = 8.5440202425788794, dev2 = 1.2183763312064189;
  CHECK(within(&g.deviance, &dev1, 1, 1e-13));
  const double gy[8] = { 0.3, 0.2, 1.9, 2.2, 5, 3.1, 9, 14 }, start[2] = { 1, 1 };
  const double gx[16] = { 1,1,1,1,1,1,1,1, 0.1, 0.2, 0.5, 1, 2, 2.5, 4, 7 };
  memset(&g, 0, sizeof g);
  g.family = &la_gamma_identity;
  g.x = gx; g.y = gy; g.start = start; g.n = 8; g.p = 2; g.coef = b; g.mu = mu; g.eta = eta;
  CHECK(la_glm_fit(&g, gw, iwork) == LA_OK && g.converged && g.iter == 5);
  CHECK(within(b, h_coef, 2, 1e-12) && within(&g.deviance, &dev2, 1, 1e-13));

  // uniroot() and optimize(): as many calls as R makes, less its last.
  la_root_t root;
  int       calls = 0, extra = 0;
  la_uniroot(cubic, &calls, 2, 3, cubic(2, &extra), cubic(3, &extra), 1e-12, 1000, &root);
  CHECK(root.root == 2.0945514815423265 && root.iter == 8 && root.estim_prec == 5.0093262871087063e-13 && calls == 8);
  calls = 0;
  CHECK(la_optimize(quartic, &calls, 0, 3, 1e-9) == 1.4346037944208505);
}

// la_glm_fit()'s `both`: the same fit as with its samples written out, each
// beside a success and a failure of that weight.
static void test_glm_both (void) {
  enum { N = 14 };
  double x[2 * N], y[N], X[6 * N], Y[3 * N], w[3 * N];
  double coef[2][2], mu[3 * N], eta[3 * N], work[600];
  int    iwork[2];
  for (int i = 0; i < N; i++) {
    x[i] = 1;  x[i + N] = (i * 5) % N - 4.5;  y[i] = i > 3 && i != 9;
    for (int r = 0; r < 3; r++) {
      X[i + N * r] = 1;  X[i + N * (r + 3)] = x[i + N];
      Y[i + N * r] = r == 0 ? y[i] : r == 1;
      w[i + N * r] = r == 0 ? 1 : 0.15;
    }
  }
  la_glm_t a, b;
  memset(&a, 0, sizeof a);
  a.family = &la_binomial_logit;
  a.p = 2;  a.mu = mu;  a.eta = eta;  a.alias = NAN;
  b = a;
  a.x = x;  a.y = y;  a.n = N;      a.coef = coef[0];  a.both = 0.15;
  b.x = X;  b.y = Y;  b.n = 3 * N;  b.coef = coef[1];  b.weights = w;
  CHECK(la_glm_wlen(3 * N, 2) <= 600);
  CHECK(la_glm_fit(&a, work, iwork) == LA_OK && a.converged && la_glm_fit(&b, work, iwork) == LA_OK);
  CHECK(a.iter == b.iter && fabs(a.deviance - b.deviance) < 1e-13 * b.deviance);
  for (int j = 0; j < 2; j++) CHECK(fabs(coef[0][j] - coef[1][j]) < 1e-13 * fabs(coef[1][j]));
}

static void test_linalg (void) {
  test_glm_both();
  if (MI_GUARD()) test_linalg_inner();
  CHECK(mi_end() == MI_OK);
}


//======================================================
// Least squares for many responses (feature_lm.c), whose
// QR is linalg_qr.c's: lm()'s rank, coefficients and
// residuals, bit for bit, from the rows observed; its
// standard errors, HC0's and HC3's. And the generalized
// fold change (da_tests.c), whose quantiles are stats.h's.
//======================================================
static void test_feature_lm_inner (void) {

  // An intercept, a group, a number, a column that depends on them, and
  // another number; the last row has no response.
  double X[45] = { 1,1,1,1,1,1,1,1,1,  0,0,1,1,0,0,1,1,0,  1,0,0,2,1,3,0,1,2,  0,0,0,0,0,0,0,0,0,
                   0.1,1.7,-0.6,2.9,0.4,-1.3,0.8,3.3,9 };
  for (int i = 0; i < 9; i++) X[27 + i] = X[9 + i] * 2 - X[18 + i] + 1;
  const double y[9] = { 1.25, -0.5, 3.75, 0.1, 2.2, 1.9, -1.1, 0.7, NAN };
  static const double want_coef[] = {
    1.1484210286001288, 0.62023212277908069, 0.16732331101712811, -0.64477852165128502 };
  static const double want_resid[] = {
    -0.0012664874521288727, -0.55229754179294432, 1.5944797356300187,
    -0.13344206062473934, 1.1421670690432568, -0.58860303979818362,
    -2.3528303340581815, 0.8917926590529025 };
  static const double want_se[3][4] = {
    { 1.1205887257002201, 1.3378483140574289, 0.60145172250921464, 0.43096644485637758 },
    { 0.59017924354275819, 1.0125548459407745, 0.33853486031534868, 0.30684381720310699 },
    { 1.2086058252235599, 2.3299650623690096, 0.97098165829570471, 0.84568435538167275 } };
  static const int at[4] = { 0, 1, 2, 4 };

  double coef[5], se[5], rss, resid[9], b[4], s[4];
  int    rank;
  for (int type = 0; type < 3; type++) {
    feature_lm_fits(9, 5, 1, X, y, 1e-7, type, coef, se, &rss, &rank, resid);
    for (int j = 0; j < 4; j++) { b[j] = coef[at[j]]; s[j] = se[at[j]]; }
    CHECK(rank == 4 && mi_isnan(coef[3]) && mi_isnan(se[3]));
    CHECK(same_bits(b, want_coef, 4));
    CHECK(within(&rss, (const double[]) { 10.847310469211052 }, 1, 1e-15));
    CHECK(within(s, want_se[type], 4, 1e-14));
    if (type) CHECK(same_bits(resid, want_resid, 8) && mi_isnan(resid[8]));
  }

  // A design that can't be decomposed: nothing is estimated.
  X[2] = INFINITY;
  feature_lm_fits(9, 5, 1, X, y, 1e-7, 0, coef, se, &rss, &rank, resid);
  CHECK(rank == 0 && mi_isnan(coef[0]) && mi_isnan(se[0]));

  // Two sides of 4 and 3 values.
  const double v[14] = { 0.3, 5.5, 1.1, 2.5, -1, 0.25, 9, 1,   1, 1, 1, 1, 1, 1 };
  const int    side[7] = { 1, 1, 2, 1, 2, 1, 2 };
  ysrc_t src;
  memset(&src, 0, sizeof src);
  src.Y = v; src.n = 7; src.m = 2;
  const double probs[3] = { 0.1, 0.5, 0.9 };
  double gfc[2];
  da_gfc(&src, side, probs, 3, 1, gfc);
  CHECK(within(gfc, (const double[]) { -0.55833333333333290, 0 }, 2, 1e-15));
}

static void test_feature_lm (void) {
  if (MI_GUARD()) test_feature_lm_inner();
  CHECK(mi_end() == MI_OK);
}


//======================================================
// ANCOM-BC's bias EM (ancombc.h).
//======================================================
static void test_ancombc_inner (void) {

  // The M-step's minimum: where every var is v, the weighted mean of sq,
  // less v, or 0; from anywhere.
  const double v1[4] = { 2, 2, 2, 2 }, s1[4] = { 9, 1.5, 4, 12 }, r1[4] = { 0.5, 1, 0.25, 0.25 };
  const double from[5] = { 0, 1e-9, 0.3, 28, 4000 };
  for (int i = 0; i < 5; i++) {
    CHECK(within((const double[]) { ancombc_kappa(v1, s1, r1, 4, from[i]) }, (const double[]) { 3 }, 1, 1e-15));
    CHECK(ancombc_kappa(s1, v1, r1, 1, from[i]) == 0);
  }

  // Where Nelder-Mead alone ends at 0, clipped there; and where it stops at
  // once, at 1e-9, where the objective is concave. (Roots of its derivative
  // in 40 digits.)
  const double v2[4] = { 5.1, 2.9, 1.9, 8.7 }, s2[4] = { 2.7, 1.9, 19.8, 15.2 }, r2[4] = { 0.7, 0.9, 0.1, 0.6 };
  const double v3[4] = { 6.9, 3.6, 6.0, 3.7 }, s3[4] = { 3.7, 15.6, 0.2, 3.2 },  r3[4] = { 1.0, 0.4, 0.8, 0.5 };
  const double v4[2] = { 1, 100 }, s4[2] = { 0, 300 }, r4[2] = { 1, 100 };
  const double got[4] = {
    ancombc_kappa(v2, s2, r2, 4, 30), ancombc_kappa(v3, s3, r3, 4, 17),
    ancombc_kappa(v3, s3, r3, 4, 17.00001), ancombc_kappa(v4, s4, r4, 2, 1e-9) };
  CHECK(within(got, (const double[]) {
    1.4167550175012780, 0.95790474319232684, 0.95790474319232684, 195.55580493490643 }, 4, 4e-15));

  // Without any weight, or with a missing one, it ends too.
  const double r0[4] = { 0, 0, 0, 0 }, rn[4] = { 1, NAN, 1, 1 };
  CHECK(mi_isfinite(ancombc_kappa(v2, s2, r0, 4, 1)));
  (void) ancombc_kappa(v2, s2, rn, 4, 1);

  // A whole fit: scikit-bio's docstring example, 1 added, its bias EM's
  // M-steps exact (data-raw/expected/ancombc_exact.py).
  const int x[42] = {
    2, 0, 4, 7, 0, 0, 1,  1, 1, 0, 6, 5, 1, 10,  3, 0, 2, 9, 6, 0, 1,
    0, 12, 1, 2, 0, 3, 2,  2, 2, 37, 0, 0, 7, 3,  10, 1, 0, 0, 4, 4, 3 };
  const double X[12]    = { 1, 1, 1, 1, 1, 1,  0, 0, 0, 1, 1, 1 }, a = 1.0 / 3;
  const double Xinv[12] = { a, -a, a, -a, a, -a,  0, a, 0, a, 0, a }, gsum[2] = { 0, a };
  static const double want[6] = {
    0x1.1abd9fc4ac00ap+0,   0x1.19ef7c2425587p+0,  0x1.4a839460198ddp-8,
    -0x1.44a2d3309942bp-6,  0x1.4f3251a9c839fp-5,  0x1.099e9f27870a1p-6 };

  for (int n_thr = 1; n_thr <= 2; n_thr++) {
    double val[42], beta[14], var[14], vcov[28], rss[7], mean[7], bias[6], theta[6];
    int    pos[7] = { 0 }, otu[42], sam[42], n_iters[2], n_used[2], k = 0;
    for (int s = 0; s < 6; s++) {
      for (int f = 0; f < 7; f++) if (x[s * 7 + f]) { sam[k] = s; otu[k] = f; val[k++] = x[s * 7 + f]; }
      pos[s + 1] = k;
    }
    ecomatrix_t em;
    memset(&em, 0, sizeof em);
    em.n_samples = 6; em.n_otus = 7; em.nnz = k;
    em.sam_vec = sam; em.pos_vec = pos; em.otu_vec = otu; em.val_vec = val;
    ancombc_fit_t out;
    memset(&out, 0, sizeof out);
    out.beta = beta; out.var = var; out.vcov = vcov; out.rss = rss; out.mean = mean; out.bias = bias;
    out.n_iters = n_iters; out.n_used = n_used; out.theta = theta;
    init_n_ptrs(60);
    CHECK(ancombc_fit(&em, NULL, NULL, 1, 0, X, 2, Xinv, gsum, NULL, 0, 0, 100, 1e-5, n_thr, &out) == NULL);
    free_all();
    double t[6];
    for (int p = 0; p < 2; p++) for (int j = 0; j < 3; j++) t[3 * p + j] = bias[p + 2 * j];
    CHECK(within(t, want, 6, 1e-13));
    CHECK(n_iters[0] == 91 && n_iters[1] == 96);
    // With 91 iterations allowed, the second stops there.
    init_n_ptrs(60);
    CHECK(ancombc_fit(&em, NULL, NULL, 1, 0, X, 2, Xinv, gsum, NULL, 0, 0, 91, 1e-5, n_thr, &out) == NULL);
    free_all();
    CHECK(n_iters[0] == 91 && n_iters[1] == 91);
  }
}

static void test_ancombc (void) {
  if (MI_GUARD()) test_ancombc_inner();
  CHECK(mi_end() == MI_OK);
}


//======================================================
// Model formulas (formula.h): some of the vectors of
// plans/formula_spec.md, whose others R's tests run, and
// mieco's own functions on formulas.
//======================================================
#define COUNT_OF(a) ((int) (sizeof(a) / sizeof((a)[0])))

static mi_node *formula_frame (const formula_column_t *col, int p, int n) {
  mi_node *d = mi_node_new(NULL, MI_T_LIST, (size_t) p);
  for (int j = 0; j < p; j++) {
    mi_node *x = col[j].type != MI_T_DOUBLE ? mi_node_wrap(NULL, col[j].type, col[j].values, (size_t) n)
                                            : mi_node_new(NULL, MI_T_DOUBLE, (size_t) n);
    for (int i = 0; i < n && col[j].type == MI_T_DOUBLE; i++) {
      x->v.d[i] = ((const double *) col[j].values)[i];
      if (x->v.d[i] == NA) x->v.d[i] = MI_NA_REAL;
    }
    if (col[j].levels) {
      mi_node *cls = mi_node_new(NULL, MI_T_STRING, col[j].ordered ? 2 : 1);
      cls->v.s[0] = col[j].ordered ? "ordered" : "factor";
      if (col[j].ordered) cls->v.s[1] = "factor";
      mi_node_set_attr(NULL, x, "levels", mi_node_wrap(NULL, MI_T_STRING, col[j].levels, (size_t) col[j].n_levels));
      mi_node_set_attr(NULL, x, "class",  cls);
    }
    mi_node_set(NULL, d, (size_t) j, col[j].name, x);
  }
  return d;
}

static void add_format (mi_text_t *t, const char *fmt, const char *s, int k) {
  char number[32];
  mi_text_adds(t, s);
  snprintf(number, sizeof(number), fmt, k);
  mi_text_adds(t, number);
}

// What a case gives, as data-raw/formula_values.r writes it.
static const char *formula_gives (const mi_terms_t *t, const mi_model_frame_t *mf, const mi_design_t *d) {
  mi_text_t s = { NULL, 0, 0 };
  add_format(&s, "%d ", "", t->intercept);
  add_format(&s, "%d",  "", t->response);
  for (int v = 0; v < t->n_vars; v++) { mi_text_adds(&s, " ["); mi_text_adds(&s, t->vars[v].text); mi_text_adds(&s, "]"); }
  mi_text_adds(&s, "\n");
  for (int k = 0; k < t->n_terms; k++) {
    mi_text_adds(&s, t->terms[k].label);
    for (int v = 0; v < t->n_vars; v++) {
      int code = 0;
      for (int j = 0; j < t->terms[k].order; j++) if (t->terms[k].var[j] == v) code = t->terms[k].code[j];
      add_format(&s, " %d", "", code);
    }
    mi_text_adds(&s, "\n");
  }
  if (d) {
    for (int k = 0; k < d->p; k++) add_format(&s, " %d\n", d->columns[k], d->assign[k]);
    mi_text_adds(&s, "rows");
    for (int i = 0; i < mf->n; i++) add_format(&s, " %d", "", mf->rows[i] + 1);
    mi_text_adds(&s, "\n");
  }
  return mi_text_end(&s);
}

static int formula_vectors (void) {
  if (MI_GUARD()) {
    static const char *const STAGE[] = { "", "parse", "terms", "outside", "design" };
    const mi_node *main_frame    = formula_frame(F_main,    COUNT_OF(F_main),    F_main_N);
    const mi_node *missing_frame = formula_frame(F_missing, COUNT_OF(F_missing), F_missing_N);

    for (int k = 0; k < COUNT_OF(FORMULA_CASES); k++) {
      const char *na   = FORMULA_CASES[k].na, *frame = FORMULA_CASES[k].frame, *gives;
      const mi_node *data = !frame ? NULL : strcmp(frame, "main") == 0 ? main_frame : missing_frame;
      mi_formula_opts_t o;
      memset(&o, 0, sizeof(o));
      o.na                = !na ? MI_NA_OMIT : strcmp(na, "fail") == 0 ? MI_NA_FAIL : MI_NA_PASS;
      o.keep_order        = FORMULA_CASES[k].keep_order;
      o.contrasts         = FORMULA_CASES[k].contrasts;
      o.contrasts_ordered = FORMULA_CASES[k].contrasts_ordered;

      mi_formula_t     f;
      mi_terms_t       t;
      mi_model_frame_t mf;
      mi_design_t      d;
      mi_formula_err_t err;
      int status = mi_formula_parse(FORMULA_CASES[k].formula, &f, &err);
      if (!status)         status = mi_formula_terms(&f, data, &o, &t, &err);
      if (!status && data) status = mi_model_frame(&t, data, &o, &mf, &err);
      if (!status && data) status = mi_model_matrix(&t, &mf, &o, &d, &err);
      if (status) {
        mi_text_t s = { NULL, 0, 0 };
        mi_text_adds(&s, STAGE[status]);
        if (status != MI_F_PARSE && status != MI_F_OUTSIDE) { mi_text_adds(&s, " "); mi_text_adds(&s, err.text); }
        mi_text_adds(&s, "\n");
        gives = mi_text_end(&s);
      }
      else gives = formula_gives(&t, &mf, data ? &d : NULL);

      int same = strcmp(gives, FORMULA_CASES[k].gives) == 0;
      if (same && !status && data) {
        // Copies and products to the bit; polynomials, of the ordered `o`,
        // to 1e-14; the columns of functions (log(), ns(), ...) to 1e-12.
        double tol = strncmp(FORMULA_CASES[k].id, "function", 8) == 0 ? 1e-12 : strstr(gives, "o.L") ? 1e-14 : 0;
        same = d.n * d.p == FORMULA_CASES[k].n;
        for (int i = 0; i < d.n * d.p && same; i++) {
          double x = d.x[i], y = FORMULA_X[FORMULA_CASES[k].at + i];
          if (y == NA)          same = mi_is_na(x);
          else if (mi_isnan(y)) same = mi_isnan(x) && !mi_is_na(x);
          else if (x != y)      same = fabs(x - y) <= tol * (fabs(y) > 1 ? fabs(y) : 1);
        }
      }
      if (!same) {
        n_fail++;
        fprintf(stderr, "FAILED formula %s: %s gives\n%snot\n%s", FORMULA_CASES[k].id, FORMULA_CASES[k].formula, gives, FORMULA_CASES[k].gives);
      }
    }
  }
  return mi_end();
}

static int formula_functions (void) {
  if (MI_GUARD()) {
    const mi_node   *data = formula_frame(F_main, COUNT_OF(F_main), F_main_N);
    const mi_node   *miss = formula_frame(F_missing, COUNT_OF(F_missing), F_missing_N);
    mi_formula_err_t err;

    // Names: letters beyond ASCII are the core's own table's.
    CHECK(mi_name_is_syntactic("caf\303\251") && mi_name_is_syntactic("\345\220\215\345\211\215") && mi_name_is_syntactic("\342\205\267"));
    CHECK(!mi_name_is_syntactic("x\302\262") && !mi_name_is_syntactic("a\314\201") && !mi_name_is_syntactic("\360\237\246\240"));
    CHECK(strcmp(mi_name_code("a\001`\177"), "`a\\001\\`\\177`") == 0);
    CHECK(strcmp(mi_label_column("`a\\001\\`\\177`"), "a\001`\177") == 0);
    CHECK(strcmp(mi_label_column("`a`:b"), "`a`:b") == 0);

    // model_design(): conditions, and columns centred.
    mi_model_design_t m;
    CHECK(mi_model_design("~ x:a + a + Condition(b)", data, "s", NULL, 0, 0, &m, &err) == MI_F_OK);
    CHECK(m.terms.n_terms == 2 && strcmp(m.terms.terms[1].label, "a:x") == 0 && m.x.p == 5 && m.has_z && m.z.p == 1);
    CHECK(strcmp(m.x.columns[2], "ap:x") == 0 && m.x.assign[2] == 2 && strcmp(m.z.columns[0], "bv") == 0);
    CHECK(m.z.x[0] == -0.5 && m.z.x[3] == 0.5 && m.strata[0] == 0 && m.strata[1] == 2 && m.strata[2] == 1);
    CHECK(mi_model_design("~ a + s", miss, NULL, NULL, 0, 0, &m, &err) == MI_F_DATA);
    CHECK(strcmp(err.text, "Missing values (NA) in `data` columns: 'a', 's'") == 0 && strcmp(err.cls, "mieco_na_error") == 0);
    CHECK(strcmp(err.arg, "data") == 0 && err.n_columns == 2 && strcmp(err.columns[1], "s") == 0);
    CHECK(mi_model_design("~ Age (yr)", data, NULL, NULL, 0, 0, &m, &err) == MI_F_OUTSIDE);
    CHECK(strcmp(err.text, "Not found in `data`: 'yr'. In a formula, write a column whose name is not syntactic in backticks, "
                           "such as ~ `Age (yr)`.") == 0);

    // da_design(): some of the rows, and the levels that they have.
    static const int ROWS[] = { 1, 2, 4, 5, 7, 8 };
    mi_da_design_t d;
    CHECK(mi_da_design(NULL, data, "a", ROWS, 6, "A linear model", 0, &d, &err) == MI_F_OK);
    CHECK(d.x.n == 6 && d.x.p == 2 && strcmp(d.x.columns[1], "ar") == 0 && d.x.x[6] == 0 && d.x.x[7] == 1);
    CHECK(d.intercept == 0 && d.term == 0 && d.n_factors == 1 && d.factors[0].rebase && d.factors[0].column[1] == 1 && d.factors[0].code[1] == 1);
    CHECK(mi_da_design("~ a*b", data, NULL, ROWS, 6, "A linear model", 0, &d, &err) == MI_F_OK);
    CHECK(mi_da_design("~ a*b*x", data, NULL, ROWS, 6, "A linear model", 0, &d, &err) == MI_F_DATA);
    CHECK(strcmp(err.text, "A linear model needs more samples than design columns: 6 samples, 8 columns.") == 0);
    // Standardized: mean 0, variance 1.
    CHECK(mi_da_design("~ x", data, NULL, NULL, 0, "A linear model", 1, &d, &err) == MI_F_OK);
    double sum = 0, squares = 0;
    for (int i = 16; i < 32; i++) { sum += d.x.x[i]; squares += d.x.x[i] * d.x.x[i]; }
    CHECK(fabs(sum) < 1e-14 && fabs(squares - 15) < 1e-13);

    // batch_covariates(), whose missing values name the samples.
    mi_design_t b;
    CHECK(mi_batch_covariates("~ 0 + a + x", data, NULL, 0, NULL, &b, &err) == MI_F_OK && b.p == 3 && strcmp(b.columns[0], "aq") == 0);
    CHECK(mi_batch_covariates("~ x", miss, NULL, 0, NULL, &b, &err) == MI_F_DATA && strstr(err.text, "for 2 samples: '2', '9'. ") != NULL);

    // Random terms.
    mi_random_t r;
    CHECK(mi_formula_random("~ a*x + (1 + x || `Body Site`) + c", 1, &r, &err) == MI_F_OK && r.found && r.diag);
    CHECK(strcmp(mi_formula_text(&r.fixed), "~a * x + c") == 0 && strcmp(r.group, "Body Site") == 0);
    CHECK(strcmp(mi_expr_text(r.term, 1), "(1 + x || `Body Site`)") == 0);
    CHECK(mi_random_slopes(&r, data, NULL, 0, &b, &err) == MI_F_OK && b.p == 2 && b.x[16] == 0.25);
    CHECK(mi_formula_random("~ a", 1, &r, &err) == MI_F_OK && !r.found);

    // A long formula takes no recursion, and a deep one is an error.
    mi_text_t    s = { NULL, 0, 0 };
    mi_formula_t f;
    mi_terms_t   t;
    mi_text_adds(&s, "~ v0");
    for (int k = 1; k < 5000; k++) add_format(&s, "%d", " + v", k);
    CHECK(mi_formula_parse(mi_text_end(&s), &f, &err) == MI_F_OK && mi_formula_terms(&f, NULL, NULL, &t, &err) == MI_F_OK);
    CHECK(t.n_terms == 5000 && strcmp(t.terms[4999].label, "v4999") == 0);
    CHECK(strlen(mi_formula_text(&f)) == strlen(s.s) - 1);
    memset(&s, 0, sizeof(s));
    mi_text_adds(&s, "~ ");
    for (int k = 0; k < 100000; k++) mi_text_adds(&s, "(");
    CHECK(mi_formula_parse(mi_text_end(&s), &f, &err) == MI_F_PARSE);

    // Polynomials of many levels stay orthonormal.
    double      *C;
    const char **suffix;
    CHECK(mi_contrasts("contr.poly", 95, NULL, &C, &suffix) == 1 && mi_contrasts("contr.poly", 96, NULL, &C, &suffix) == -1);
    CHECK(mi_contrasts("contr.poly", 95, NULL, &C, &suffix) == 1 && strcmp(suffix[93], "^94") == 0);
    double worst = 0;
    for (int i = 0; i < 94; i++) for (int j = 0; j <= i; j++) {
      double dot = i == j ? -1 : 0;
      for (int k = 0; k < 95; k++) dot += C[i * 95 + k] * C[j * 95 + k];
      if (fabs(dot) > worst) worst = fabs(dot);
    }
    CHECK(worst < 1e-14);
    CHECK(mi_contrasts("contr.none", 3, NULL, &C, &suffix) == 0);

    // As an error of the call's.
    if (mi_formula_parse("~ a +", &f, &err)) mi_formula_raise(&err);
  }
  return mi_end();
}

// What a design needs beside its formula: the rows of the data, the rank and
// the columns that span it, a fit's constants for new data, and the terms that
// can be added or named.
static int formula_designs (void) {
  if (MI_GUARD()) {
    const mi_node   *data = formula_frame(F_main, COUNT_OF(F_main), F_main_N);
    mi_formula_err_t err;
    memset(&err, 0, sizeof(err));

    // Rows: by name, or by position where one side has none, or numbers only.
    static const char *const LABELS[] = { "s2", "s1", "s3" }, *const NAMES[] = { "s1", "s2", "x", "s3" };
    static const char *const NUMBERS[] = { "1", "2", "3" }, *const TWICE[] = { "s1", "s2", "s1", "s3" };
    int *rows;
    CHECK(mi_match_rows(LABELS, 3, NAMES, 4, "`dm`", "`data`", "row", &rows, &err) == MI_F_OK && rows[0] == 1 && rows[1] == 0 && rows[2] == 3);
    CHECK(mi_match_rows(LABELS, 3, NUMBERS, 3, "`dm`", "`data`", "row", &rows, &err) == MI_F_OK && rows[0] == 0 && rows[2] == 2);
    CHECK(mi_match_rows(LABELS, 3, NAMES, 3, "`dm`", "`data`", "row", &rows, &err) == MI_F_DATA);
    CHECK(strcmp(err.text, "1 sample in `dm` has no row in `data`: 's3'") == 0 && err.n_samples == 1 && strcmp(err.samples[0], "s3") == 0);
    CHECK(strcmp(err.cls, "mieco_match_error") == 0 && strcmp(err.arg, "data") == 0);
    CHECK(mi_match_rows(LABELS, 3, TWICE, 4, "`dm`", "`data`", "row", &rows, &err) == MI_F_DATA);
    CHECK(strcmp(err.text, "`data` has duplicate row names: 's1'.") == 0);
    CHECK(mi_match_rows(NULL, 3, NULL, 1, "`dm`", "Set 'a'", "value", &rows, &err) == MI_F_DATA);
    CHECK(strcmp(err.text, "Set 'a' has 1 value, but `dm` has 3 samples.") == 0);

    // The rank, and which columns span the design; after conditions too.
    mi_da_design_t    d;
    mi_model_design_t m;
    mi_basis_t        z, b;
    memset(&err, 0, sizeof(err));
    CHECK(mi_da_design("~ x + I(2*x)", data, NULL, NULL, 0, "A linear model", 0, &d, &err) == MI_F_OK && d.deficient);
    CHECK(mi_da_design("~ x + I(x^2)", data, NULL, NULL, 0, "A linear model", 0, &d, &err) == MI_F_OK && !d.deficient);
    CHECK(mi_model_design("~ I(2*x) + z + Condition(x)", data, NULL, NULL, 0, 0, &m, &err) == MI_F_OK);
    mi_condition_basis(m.z.x, m.z.n, m.z.p, &z);
    mi_design_basis(m.x.x, m.x.n, m.x.p, &z, &b);
    CHECK(z.rank == 1 && z.keep[0] == 0 && b.rank == 1 && b.keep[0] == 1 && b.cols[0] == m.x.x[16]);
    mi_design_basis(m.x.x, m.x.n, m.x.p, NULL, &b);
    double one = 0;
    for (int i = 0; i < 16; i++) one += b.cols[i] * b.cols[i];
    CHECK(b.rank == 2 && fabs(one - 1) < 1e-14);

    // Text by its characters' codes; ordered factors by treatment contrasts.
    int *codes;
    CHECK(mi_level_codes(mi_data_column(data, "s"), "s", &codes, &err) == MI_F_OK && codes[0] == 0 && codes[1] == 2 && codes[2] == 1);
    CHECK(mi_model_design("~ o", data, NULL, NULL, 0, 0, &m, &err) == MI_F_OK && m.x.p == 3 && strcmp(m.x.columns[0], "omid") == 0);

    // New data with the centres and knots of a fit: its own columns again.
    static const int  SOME[] = { 9, 0, 13 };
    mi_given_t        fit, now;
    CHECK(mi_given_design("~ ns(x, 3) + scale(z) + poly(x, 2) + factor(i)", data, NULL, NULL, 0, NULL, &fit, &err) == MI_F_OK && fit.frame.fit_names.n == 3);
    mi_node *levels = mi_node_new(NULL, MI_T_LIST, 1);
    const mi_column_t *year = &fit.frame.col[3];
    mi_node_set(NULL, levels, 0, "factor(i)", mi_node_wrap(NULL, MI_T_STRING, year->levels, (size_t) year->n_levels));
    CHECK(mi_given_design("~ ns(x, 3) + scale(z) + poly(x, 2) + factor(i)", data, levels, SOME, 3, mi_fit_node(NULL, &fit.frame), &now, &err) == MI_F_OK);
    CHECK(now.x.n == 3 && now.x.p == fit.x.p + 1);
    double off = 0;
    for (int k = 0; k < fit.x.p; k++)
      for (int i = 0; i < 3; i++) off = fmax(off, fabs(now.x.x[(k + 1) * 3 + i] - fit.x.x[k * 16 + SOME[i]]));
    CHECK(off < 1e-14);

    // What a formula's functions refuse.
    static const struct { const char *formula, *text; } WRONG[] = {
      { "~ log(x)",          "`log(x)` in `formula` is not a number in some samples, as log(-1) and 0/0 are not." },
      { "~ log(i)",          "`log(i)` in `formula` is infinite in some samples, as log(0) and 1/0 are." },
      { "~ ns(x, k)",        "`ns(x, k)` in `formula`: `df` must be a whole number of at least 1." },
      { "~ log(poly(x, 2))", "`formula` can't hold `poly(x, 2)` within another function: poly() makes several columns, which must be a variable of its own." },
      { "~ a + offset(x)",   "`formula` can't hold `offset()`: this model has no offsets." } };
    for (int k = 0; k < COUNT_OF(WRONG); k++) {
      CHECK(mi_da_design(WRONG[k].formula, data, NULL, NULL, 0, "A linear model", 0, &d, &err) != MI_F_OK);
      CHECK(strcmp(err.text, WRONG[k].text) == 0);
    }
    CHECK(mi_da_design("~ sin(x)", data, NULL, NULL, 0, "A linear model", 0, &d, &err) == MI_F_OUTSIDE);
    mi_formula_say(&err, "`reduced`", "reduced");
    CHECK(strncmp(err.text, "`reduced` can't hold `sin(x)`: ", 31) == 0 && strcmp(err.arg, "reduced") == 0);

    // Terms by name, and those that can be added.
    mi_formula_t f;
    mi_terms_t   t;
    char         in[] = { 1, 1, 0, 0, 0, 0, 0 }, can[7];
    CHECK(mi_formula_parse("~ a*b*`Body Site`", &f, &err) == MI_F_OK && mi_formula_terms(&f, NULL, NULL, &t, &err) == MI_F_OK);
    CHECK(mi_terms_find(&t, "b:a") == 3 && mi_terms_find(&t, "Body Site") == 2 && mi_terms_find(&t, "Body Site:b:a") == 6 && mi_terms_find(&t, "x") == -1);
    CHECK(mi_terms_addable(&t, in, can) == 2 && can[2] && can[3] && !can[4]);

    // A model as its parts.
    const char *text;
    mi_node    *parts = mi_node_new(NULL, MI_T_LIST, 2);
    static const char *const TERMS[] = { "a", "Body Site" };
    mi_node_set(NULL, parts, 0, "terms",     mi_node_wrap(NULL, MI_T_STRING, TERMS, 2));
    mi_node_set(NULL, parts, 1, "condition", mi_node_string(NULL, "b"));
    CHECK(mi_formula_from_parts(parts, NULL, data, &text, &err) == MI_F_OK && strcmp(text, "~ a + `Body Site` + Condition(b)") == 0);
  }
  return mi_end();
}

static void test_formula (void) {
  CHECK(formula_vectors() == MI_OK);
  CHECK(formula_functions() == MI_INPUT_ERROR);
  CHECK(strcmp(mi_last_error_arg(), "formula") == 0);
  CHECK(formula_designs() == MI_OK);
}


//======================================================
// Wilcoxon's tests, against exact arithmetic
// (wilcoxon_values.h). The statistic, and which values
// tie, are the same everywhere; the p-values, to a few
// units in the last place.
//======================================================
static double wilcoxon_p (const double *x, const double *y, int n, int m, int paired, double *work) {
  mi_test_t t;
  int status = mi_wilcox_test(x, n, y, m, paired, 0, 1, 1, MI_TWO_SIDED, work, &t);
  return status == MI_TEST_OK ? t.p_value : -status;
}

static void test_wilcoxon (void) {
  static double work[1 << 19], keep[MI_RANKSUM_KEEP];
  double    worst = 0;
  mi_test_t t, u;
  CHECK(mi_wilcox_test_wlen(120, 120) <= sizeof work / sizeof work[0]);
  for (size_t k = 0; k < sizeof WILCOXON_VALUES / sizeof WILCOXON_VALUES[0]; k++) {
    int           n = WILCOXON_VALUES[k].n, m = WILCOXON_VALUES[k].m, paired = WILCOXON_VALUES[k].paired;
    int           ex = WILCOXON_VALUES[k].exact, co = WILCOXON_VALUES[k].correct;
    double        mu = WILCOXON_VALUES[k].mu;
    const double *x = WILCOXON_VALUES[k].v, *y = m ? x + n : NULL;
    int           ok = 1;
    for (int alt = 0; alt < 3; alt++) {
      mi_wilcox_test(x, n, y, m, paired, mu, ex, co, alt, work, &t);
      double e = fabs(t.p_value - WILCOXON_VALUES[k].p[alt]) / WILCOXON_VALUES[k].p[alt];
      if (!(e <= worst)) worst = e;
      ok = ok && e <= 2e-14 && t.statistic == WILCOXON_VALUES[k].statistic &&
           t.tied == WILCOXON_VALUES[k].tied && t.ties == WILCOXON_VALUES[k].ties &&
           (n >= 50 && (paired || !m) ? 1 : t.exact == (ex && n < 50 && (paired || m < 50)));   // (Of differences: by those that aren't 0.)
      if (y && !paired) {                                       // With the chances kept: the same bits.
        mi_ranksum_test(x, n, y, m, mu, ex, co, alt, keep, work, &u);
        ok = ok && u.p_value == t.p_value;
      }
    }

    // The other way round, and in another order: the same.
    double back[120];
    mi_wilcox_test(x, n, y, m, paired, mu, ex, co, MI_LESS, work, &t);
    for (int i = 0; i < n; i++) back[i] = x[n - 1 - i];
    for (int i = 0; i < m; i++) back[n + i] = y[m - 1 - i];
    mi_wilcox_test(back, n, m ? back + n : NULL, m, paired, mu, ex, co, MI_LESS, work, &u);
    ok = ok && u.p_value == t.p_value && u.statistic == t.statistic;
    if (y) mi_wilcox_test(y, m, x, n, paired, -mu, ex, co, MI_GREATER, work, &u);
    else {
      for (int i = 0; i < n; i++) back[i] = -x[i];
      mi_wilcox_test(back, n, NULL, 0, 0, -mu, ex, co, MI_GREATER, work, &u);
    }
    ok = ok && fabs(u.p_value - t.p_value) <= 1e-14 * t.p_value && u.tied == t.tied && u.ties == t.ties;
    if (!ok) {
      n_fail++;
      fprintf(stderr, "FAILED Wilcoxon's test, %s: %.17g, p = %.17g\n", WILCOXON_VALUES[k].what, t.statistic, t.p_value);
    }
  }
  printf("Wilcoxon's tests: p-values off by at most %.2g\n", worst);

  // Many pairs, few of which differ: exact, by every assignment of signs.
  // (The sizes tie in places; the zeros are ranked below them.)
  {
    enum { N = 70, K = 11 };
    const double size[K] = { 1, 2, 2, 3, 5, 5, 5, 6, 8, 9, 9 };
    double d[N], rank2[K], seen = 0, total = 0, lo = 0, hi = 0;
    for (int i = 0; i < N; i++) d[i] = 0;
    for (int k = 0; k < K; k++) d[5 * k + 3] = k % 3 == 1 ? -size[k] : size[k];
    for (int k = 0; k < K; k++) {
      int below = 0, same = 0;
      for (int j = 0; j < K; j++) { below += size[j] < size[k]; same += size[j] == size[k]; }
      rank2[k] = 2 * (N - K) + 2 * below + same + 1;
      if (k % 3 != 1) seen += rank2[k];
    }
    for (long bits = 0; bits < 1L << K; bits++) {
      double v = 0;
      for (int k = 0; k < K; k++) if (bits >> k & 1) v += rank2[k];
      total++; lo += v <= seen; hi += v >= seen;
    }
    double want[3] = { fmin(1, 2 * fmin(lo, hi) / total), lo / total, hi / total };
    for (int alt = 0; alt < 3; alt++) {
      mi_signrank_test(d, NULL, N, 0, 1, 1, alt, work, &t);
      CHECK(t.exact && t.tied && t.statistic == seen / 2 && fabs(t.p_value - want[alt]) <= 1e-15);
    }
    for (int i = 0; i < N; i++) d[i] = i < 4 ? i + 1 : 0;        // 4 of 70, all above 0: 2 / 16.
    mi_signrank_test(d, NULL, N, 0, 1, 1, MI_TWO_SIDED, work, &t);
    CHECK(t.exact && t.p_value == 0.125);
    for (int i = 0; i < N; i++) d[i] = i < 50 ? i + 1 : 0;       // 50 that differ: the approximation.
    mi_signrank_test(d, NULL, N, 0, 1, 1, MI_TWO_SIDED, work, &t);
    CHECK(!t.exact && t.p_value > 0 && t.p_value < 1e-8);
    // Two samples of one value: 1, at any size.
    for (int i = 0; i < N; i++) d[i] = 3;
    mi_ranksum_test(d, N, d, N, 0, 1, 1, MI_TWO_SIDED, NULL, work, &t);
    CHECK(t.p_value == 1 && t.statistic == (double) N * N / 2);
    mi_ranksum_test(d, 5, d, 7, 0, 1, 1, MI_LESS, NULL, work, &t);
    CHECK(t.p_value == 1);
  }

  // How far apart two differences may be: 8 eps of the largest value.
  const double e = DBL_EPSILON, x[4] = { 1, 1 + 8 * e, 1 - 4 * e, 1 + 16 * e }, y[4] = { 0.5, 0.5, 1.5, 0.5 };
  mi_signrank_test(x, y, 2, 0, 1, 1, MI_TWO_SIDED, work, &t);
  CHECK(t.tied && t.ties == 6);
  const double x2[2] = { 1, 1 + 9 * e };                        // (Of 1 + 9 eps: more than 8.)
  mi_signrank_test(x2, y, 2, 0, 1, 1, MI_TWO_SIDED, work, &t);
  CHECK(!t.tied && t.ties == 0);
  const double x3[4] = { 1, 1, 1, 2 }, y3[4] = { 1 + 8 * e, 1 - 24 * e, 1 - 26 * e, 1 };
  mi_signrank_test(x3, y3, 4, 0, 1, 1, MI_TWO_SIDED, work, &t);
  CHECK(t.statistic == 2.5 + 2.5 + 4 && t.tied && t.ties == 6);   // Within 16 eps: a zero, then two that tie.
  // A run is no wider than that, though each value is near the one before it.
  double steps[41], ones[41];
  for (int i = 0; i < 41; i++) { steps[i] = 2 + 6 * e * i; ones[i] = 1; }
  mi_signrank_test(steps, ones, 41, 0, 1, 1, MI_TWO_SIDED, work, &t);
  CHECK(t.tied && t.ties < 20 * 41);
  // One sample as it is: no subtraction, no rounding.
  const double small[3] = { 1e-300, -2e-300, 1 };
  mi_signrank_test(small, NULL, 3, 0, 1, 1, MI_TWO_SIDED, work, &t);
  CHECK(t.statistic == 4 && !t.tied);

  // Missing and infinite values: an infinite one is the largest, and no
  // measure of rounding.
  const double nx[5] = { 1, NAN, 3, INFINITY, 7 }, ny[5] = { 2, 5, MI_NA_REAL, 4, 6.5 };
  mi_signrank_test(nx, ny, 5, 0, 1, 1, MI_LESS, work, &t);
  CHECK(t.statistic == 4 && fabs(t.p_value - 0.75) < 1e-15 && !t.tied);
  CHECK(mi_ranksum_test(nx, 5, ny, 5, 0, 1, 1, MI_TWO_SIDED, NULL, work, &t) == MI_TEST_OK && t.statistic == 9);
  const double inf[2] = { INFINITY, INFINITY };
  CHECK(mi_signrank_test(inf, inf, 2, 0, 1, 1, MI_TWO_SIDED, work, &t) == MI_TEST_FEW && t.p_value != t.p_value);
  CHECK(mi_signrank_test(inf, y, 2, 0, 1, 1, MI_TWO_SIDED, work, &t) == MI_TEST_OK && t.statistic == 3 && t.ties == 6);
  CHECK(wilcoxon_p(nx + 1, ny, 1, 1, 1, work) == -MI_TEST_FEW);
  CHECK(wilcoxon_p(nx + 1, ny, 1, 1, 0, work) == -MI_TEST_FEW);
  CHECK(wilcoxon_p(nx, NULL, 0, 0, 0, work) == -MI_TEST_FEW);

  // The normal approximation from W alone.
  mi_ranksum_test(nx, 1, ny, 2, 0, 0, 0, MI_LESS, NULL, work, &t);
  CHECK(mi_ranksum_p(0, 1, 2, 0, 0, MI_LESS) == t.p_value && t.p_value < 0.5);
  CHECK(mi_ranksum_p(0, 0, 2, 0, 0, MI_LESS) != mi_ranksum_p(0, 0, 2, 0, 0, MI_LESS));
}


//======================================================
// The readers and writers of files: the same text for the
// same numbers on every platform, and back.
//======================================================
static const char *text_of (const char *fn, const char *arg, mi_node *x, const char *flag, mi_pool *pool) {
  mi_node *args = mi_node_new(pool, MI_T_LIST, flag ? 2 : 1), *res = NULL;
  mi_node_set(pool, args, 0, arg, x);
  if (flag) mi_node_set(pool, args, 1, flag, mi_node_logical(pool, 1));
  return mieco_call(fn, args, pool, &res) == MIECO_OK ? res->v.s[0] : mieco_error();
}

static void test_text (void) {
  // (As R 4.3.3 writes them: number_text(), R/cli_json.r.)
  static const struct { double x; const char *text; } NUMBERS[] = {
    { 0.1, "0.1" }, { 1.0 / 3, "0.3333333333333333" }, { 0.1 + 0.2, "0.30000000000000004" }, { 100, "100" }, { 1e15, "1e+15" }, { 1e-5, "1e-05" },
    { 1.7976931348623157e308, "1.7976931348623157e+308" }, { 5e-324, "4.94065645841247e-324" }, { 2.2250738585072014e-308, "2.2250738585072014e-308" },
    { 123456789012345678.0, "1.2345678901234568e+17" }, { -0.0, "-0" }, { 1e22, "1e+22" }, { 1e23, "1e+23" }, { 9007199254740993.0, "9007199254740992" },
    { 4.35, "4.35" }, { INFINITY, "Inf" }, { -INFINITY, "-Inf" }, { NAN, "NaN" } };
  char buf[MI_NUMBER_LEN];
  for (size_t k = 0; k < sizeof(NUMBERS) / sizeof(NUMBERS[0]); k++) {
    CHECK(mi_number_text(NUMBERS[k].x, buf) == (int) strlen(NUMBERS[k].text) && strcmp(buf, NUMBERS[k].text) == 0);
    CHECK(mi_isnan(NUMBERS[k].x) || mi_number_of_text(buf) == NUMBERS[k].x);
  }
  mi_number_text(MI_NA_REAL, buf);
  CHECK(strcmp(buf, "NA") == 0);

  mi_pool *pool = mi_pool_new();
  mi_node *args = mi_node_new(pool, MI_T_LIST, 2), *x = NULL;
  mi_node_set(pool, args, 0, "text", mi_node_string(pool, "id\ta\tb\r\nS1\t1.5\t\r\n\r\n\"S 2\"\t-2e1\t7\r\n"));
  mi_node_set(pool, args, 1, "turn", mi_node_logical(pool, 0));
  CHECK(mieco_call(".read_table", args, pool, &x) == MIECO_OK && x && x->type == MI_T_DOUBLE && x->n == 4);
  if (x) {
    CHECK(x->v.d[0] == 1.5 && x->v.d[1] == -20 && mi_node_is_na(x->v.d[2]) && x->v.d[3] == 7);
    CHECK(strcmp(mi_node_attr(x, "dimnames")->v.list[0]->v.s[1], "S 2") == 0);
  }
  CHECK(strcmp(text_of(".read_json", "text", mi_node_string(pool, " {\"a\" : [1], \"b\":[1e3,null], \"c\":\"\\u00e9\"}"), NULL, pool),
               "{\"a\":1,\"b\":[1000,null],\"c\":\"\xc3\xa9\"}") == 0);
  CHECK(strstr(text_of(".read_json", "text", mi_node_string(pool, "[1,"), NULL, pool), "it ends too soon") != NULL);
  CHECK(strstr(text_of(".read_table", "text", mi_node_string(pool, "id\ta\nS1\tx\n"), NULL, pool), "has \"x\", which is not a number") != NULL);

  mi_pool_free(pool);
}


//======================================================
// Metadata, moxi files and gzipped files
// (text_table.c, moxi_read.c, gzip.c).
//======================================================
typedef struct { char *s; size_t n; } packed_t;

static void keep_packed (void *ctx, const char *s, size_t n) {
  packed_t *p = (packed_t *) ctx;
  memcpy(p->s + p->n, s, n);
  p->n += n;
}

static int test_gzip_inner (void) {
  if (MI_GUARD()) {
    // More than one block, with and without repeats; whole, cut and changed.
    size_t    n    = 300000, m;
    char     *text = (char *) mi_alloc(n + 1, 1);
    uint32_t  u    = 1;
    for (size_t k = 0; k < n; k++) { u = u * 69069u + 1u; text[k] = k < 100000 ? (char) ('a' + k % 26) : (char) (u >> 24); }
    packed_t  z   = { (char *) mi_alloc(2 * n, 1), 0 };
    mi_out_t  to  = { keep_packed, &z };
    mi_gz_t  *gz  = mi_gz_new(&to);
    for (size_t k = 0; k < n; k += 7001) mi_gz_put(gz, text + k, n - k < 7001 ? n - k : 7001);
    mi_gz_end(gz);
    const char *back = mi_gunzip(z.s, z.n, &m);
    CHECK(back && m == n && memcmp(back, text, n) == 0 && z.n < 260000);
    CHECK(!mi_gunzip(z.s, z.n - 1, &m) && !mi_gunzip(z.s, z.n / 2, &m) && !mi_gunzip(z.s, 12, &m) && !mi_gunzip(z.s, 0, &m));
    z.s[z.n / 2] ^= 1;
    CHECK(!mi_gunzip(z.s, z.n, &m));
  }
  return mi_end();
}

static void test_files (void) {

  CHECK(test_gzip_inner() == MI_OK);
  mi_pool *pool = mi_pool_new();
  mi_node *args = mi_node_new(pool, MI_T_LIST, 5), *levels = mi_node_new(pool, MI_T_LIST, 1), *of = mi_node_new(pool, MI_T_STRING, 2), *x = NULL;
  of->v.s[0] = "low";
  of->v.s[1] = "high";
  mi_node_set(pool, levels, 0, "size", of);
  mi_node_set(pool, args, 0, "text", mi_node_string(pool,
    "id\tn\tx\tflag\tsize\tyear\ttext\n#q2:types\t\t\t\t\tcategorical\t\nA\t1\t1\tTRUE\thigh\t10\ta\nB\t\t2.5\tfalse\tlow\t9\tND\nC\t-3\tInf\tND\tND\t9.0\tNA\n"));
  mi_node_set(pool, args, 1, "as",      mi_node_string(pool, "data"));
  mi_node_set(pool, args, 2, "missing", mi_node_string(pool, "ND"));
  mi_node_set(pool, args, 3, "levels",  levels);
  mi_node_set(pool, args, 4, "numeric", mi_node_string(pool, "n"));
  CHECK(mieco_call(".read_table", args, pool, &x) == MIECO_OK && x && mi_node_inherits(x, "data.frame") && x->n == 6);
  if (x && x->n == 6) {
    mi_node **c = x->v.list;
    CHECK(strcmp(mi_node_attr(x, "row.names")->v.s[2], "C") == 0 && strcmp(mi_node_attr(x, "names")->v.s[4], "year") == 0);
    CHECK(c[0]->type == MI_T_INTEGER && c[0]->v.i[0] == 1 && c[0]->v.i[1] == MI_NA_INT && c[0]->v.i[2] == -3);
    CHECK(c[1]->type == MI_T_DOUBLE  && c[1]->v.d[1] == 2.5 && c[1]->v.d[2] == INFINITY);
    CHECK(c[2]->type == MI_T_LOGICAL && c[2]->v.i[0] == 1 && c[2]->v.i[1] == 0 && c[2]->v.i[2] == MI_NA_INT);
    CHECK(mi_node_inherits(c[3], "factor") && c[3]->v.i[0] == 2 && c[3]->v.i[1] == 1 && c[3]->v.i[2] == MI_NA_INT);
    CHECK(mi_node_inherits(c[4], "factor") && mi_node_attr(c[4], "levels")->n == 3 && strcmp(mi_node_attr(c[4], "levels")->v.s[0], "9") == 0 && c[4]->v.i[0] == 3);
    CHECK(c[5]->type == MI_T_STRING  && strcmp(c[5]->v.s[0], "a") == 0 && !c[5]->v.s[1] && strcmp(c[5]->v.s[2], "NA") == 0);
  }

  CHECK(strstr(text_of(".read_moxi", "file", mi_node_string(pool, "no such file.moxi"), NULL, pool), "Can't read `file`") != NULL);

  // ACE with a cutoff above every count, up to the largest int.
  mi_node *ace = mi_node_new(pool, MI_T_LIST, 2), *counts = mi_node_new(pool, MI_T_INTEGER, 6), *dim = mi_node_new(pool, MI_T_INTEGER, 2);
  static const int C[] = { 1, 1, 2, 5, 12, 40 };
  memcpy(counts->v.i, C, sizeof C);
  dim->v.i[0] = 1;
  dim->v.i[1] = 6;
  mi_node_set_attr(pool, counts, "dim", dim);
  mi_node_set(pool, ace, 0, "counts", counts);
  mi_node_set(pool, ace, 1, "cutoff", mi_node_integer(pool, 40));
  CHECK(mieco_call("ace", ace, pool, &x) == MIECO_OK && x && x->n == 1);
  double at40 = x ? x->v.d[0] : 0;
  mi_node_set(pool, ace, 1, "cutoff", mi_node_integer(pool, INT_MAX));
  CHECK(mieco_call("ace", ace, pool, &x) == MIECO_OK && x && x->v.d[0] == at40 && at40 > 6);
  mi_pool_free(pool);
}


//======================================================
// BIOM tables and moxi files, written and read
// (moxi_write.c, moxi_read.c).
//======================================================
static mi_node *biom_study (mi_pool *pool, const char *text, const char *to, const char *out) {
  mi_node *args = mi_node_new(pool, MI_T_LIST, 4);
  mi_node_set(pool, args, 0, "text", mi_node_string(pool, text));
  mi_node_set(pool, args, 1, "to",   mi_node_string(pool, to));
  mi_node_set(pool, args, 2, "date", mi_node_double(pool, 1.7e15));
  mi_node_set(pool, args, 3, "out",  out ? mi_node_string(pool, out) : mi_node_null(pool));
  return args;
}

static void test_biom (void) {

  static const char TABLE[] = "# made up\n#OTU ID\tS1\tS2\ttaxonomy\nF1\t1\t0\tk__A; p__B\nF2\t0.1\t3e300\tk__A; p__\nF3\tNA\t7\t\n";
  static const char AGAIN[] = "# Constructed from biom file\n#OTU ID\tS1\tS2\ttaxonomy\nF1\t1\t0\tk__A; p__B\nF2\t0.1\t3e+300\tk__A; p__\nF3\tNA\t7\tk__; p__\n";
  mi_pool *pool = mi_pool_new();
  mi_node *x = NULL;
  CHECK(mieco_call(".read_biom", biom_study(pool, TABLE, "", NULL), pool, &x) == MIECO_OK && x);
  if (x) {
    const mi_node *counts = mi_node_get(x, "counts"), *tax = mi_node_get(x, "taxonomy");
    CHECK(counts->type == MI_T_DOUBLE && counts->n == 6 && counts->v.d[0] == 1 && counts->v.d[2] == 0.1 && counts->v.d[3] == 3e300);
    CHECK(mi_node_is_na(counts->v.d[4]) && counts->v.d[5] == 7);
    CHECK(tax->n == 6 && strcmp(tax->v.s[3], "B") == 0 && !tax->v.s[4] && !tax->v.s[2]);
  }

  // JSON and text, and a moxi file between them: the same table.
  const char *json = NULL, *path = "test_core.moxi";
  CHECK(mieco_call(".convert", biom_study(pool, TABLE, "json", NULL), pool, &x) == MIECO_OK);
  if (x) {
    json = x->v.s[0];
    CHECK(strstr(json, "\"date\": \"2023-11-14T22:13:20\"") && strstr(json, "[1,0],\n[0.1,3e+300],\n[null,7]],"));
    CHECK(mieco_call(".convert", biom_study(pool, json, "table", NULL), pool, &x) == MIECO_OK && strcmp(x->v.s[0], AGAIN) == 0);
  }
  CHECK(mieco_call(".convert", biom_study(pool, TABLE, "moxi", path), pool, &x) == MIECO_OK);
  mi_node *file = mi_node_new(pool, MI_T_LIST, 2);
  mi_node_set(pool, file, 0, "file", mi_node_string(pool, path));
  mi_node_set(pool, file, 1, "to",   mi_node_string(pool, "table"));
  CHECK(mieco_call(".convert", file, pool, &x) == MIECO_OK && strcmp(x->v.s[0], AGAIN) == 0);
  remove(path);

  CHECK(mieco_call(".read_biom", biom_study(pool, "#OTU ID\tS1\tS1\nF1\t1\t2\n", "", NULL), pool, &x) == MIECO_INPUT_ERROR && strstr(mieco_error(), "two samples with the name \"S1\""));
  CHECK(mieco_call(".read_biom", biom_study(pool, "\x89HDF\r\n\x1a\n", "", NULL), pool, &x) == MIECO_INPUT_ERROR && strstr(mieco_error(), "biom convert"));
  CHECK(mieco_call(".read_biom", biom_study(pool, "{\"rows\":", "", NULL), pool, &x) == MIECO_INPUT_ERROR);
  mi_pool_free(pool);
}


//======================================================
// Datasets (dataset.c): a call with one gives what the
// pieces give, from any thread, and after the file is
// gone.
//======================================================
static mi_node *text_node (mi_pool *pool, const char *const *s, size_t n) {
  mi_node *x = mi_node_new(pool, MI_T_STRING, n);
  for (size_t k = 0; k < n; k++) x->v.s[k] = mi_pool_string(pool, s[k]);
  return x;
}

static void test_datasets (void) {

  static const char *const S[] = { "S1", "S2", "S3", "S4" }, *const F[] = { "F1", "F2", "F3" }, *const G[] = { "a", "b", "a", "b" };
  static const double      X[] = { 5, 0, 2, 1, 1, 7, 0, 3, 0.5, 2, 4, 0 };
  static const char        TREE[] = "((F1:1,F2:2):0.5,F3:1.5);";
#ifdef MIECO_TEST_WRAP
  // (The last error's fields are kept until the next call.)
  CHECK(mieco_call("no such function", NULL, NULL, NULL) == MIECO_NO_FUNCTION);
  long before = live;
#endif
  mi_pool *pool = mi_pool_new();
  mi_node *x = mi_node_new(pool, MI_T_DOUBLE, 12), *dim = mi_node_new(pool, MI_T_INTEGER, 2), *dn = mi_node_new(pool, MI_T_LIST, 2);
  mi_node *data = mi_node_new(pool, MI_T_LIST, 1), *args = mi_node_new(pool, MI_T_LIST, 3), *tree = NULL, *ds = NULL, *a = NULL, *b = NULL;
  memcpy(x->v.d, X, sizeof X);
  dim->v.i[0] = 4;
  dim->v.i[1] = 3;
  dn->v.list[0] = text_node(pool, S, 4);
  dn->v.list[1] = text_node(pool, F, 3);
  mi_node_set_attr(pool, x, "dim", dim);
  mi_node_set_attr(pool, x, "dimnames", dn);
  mi_node_set(pool, data, 0, "g", text_node(pool, G, 4));
  mi_node_set_attr(pool, data, "row.names", dn->v.list[0]);
  mi_node_set_attr(pool, data, "class", mi_node_string(pool, "data.frame"));
  mi_node *nwk = mi_node_new(pool, MI_T_LIST, 1);
  mi_node_set(pool, nwk, 0, "newick", mi_node_string(pool, TREE));
  CHECK(mieco_call("read_tree", nwk, pool, &tree) == MIECO_OK);

  mi_node_set(pool, args, 0, "counts", x);
  mi_node_set(pool, args, 1, "data",   data);
  mi_node_set(pool, args, 2, "tree",   tree);
  CHECK(mieco_call(".dataset", args, pool, &ds) == MIECO_OK && ds && ds->type == MI_T_DATASET);
  if (!ds) { mi_pool_free(pool); return; }

  // From objects, and from the file that they make, which is then removed.
  mi_node *keep = mi_node_new(pool, MI_T_LIST, 4), *file = mi_node_new(pool, MI_T_LIST, 1), *two = NULL;
  mi_node_set(pool, keep, 0, "x",    ds);
  mi_node_set(pool, keep, 1, "to",   mi_node_string(pool, "moxi"));
  mi_node_set(pool, keep, 2, "out",  mi_node_string(pool, "test_core.moxi"));
  mi_node_set(pool, keep, 3, "date", mi_node_double(pool, 0));
  CHECK(mieco_call(".convert", keep, pool, &a) == MIECO_OK);
  mi_node_set(pool, file, 0, "file", mi_node_string(pool, "test_core.moxi"));
  CHECK(mieco_call(".dataset", file, pool, &two) == MIECO_OK && two);
  remove("test_core.moxi");

  static const char *const FNS[] = { "shannon", "bray", "faith", "normalize" };
  for (int k = 0; k < 4 && two; k++) {
    mi_node *plain = mi_node_new(pool, MI_T_LIST, k >= 2 ? 2 : 1), *norm = mi_node_string(pool, "percent");
    mi_node_set(pool, plain, 0, "counts", x);
    if (k >= 2) mi_node_set(pool, plain, 1, k == 2 ? "tree" : "norm", k == 2 ? tree : norm);
    CHECK(mieco_call(FNS[k], plain, pool, &a) == MIECO_OK);
    for (int j = 0; j < 2; j++) {
      mi_node *held = mi_node_new(pool, MI_T_LIST, k == 3 ? 2 : 1);
      mi_node_set(pool, held, 0, "counts", j ? two : ds);
      if (k == 3) mi_node_set(pool, held, 1, "norm", norm);
      CHECK(mieco_call(FNS[k], held, pool, &b) == MIECO_OK && b->n == a->n && b->type == a->type);
      if (b && b->n == a->n) for (size_t i = 0; i < a->n; i++) CHECK(fabs(a->v.d[i] - b->v.d[i]) <= 1e-15 * fabs(a->v.d[i]));
      CHECK(k != 3 || mi_node_identical(mi_node_attr(a, "dimnames"), mi_node_attr(b, "dimnames")));
    }
  }

  // Its metadata, found by the name of a column; and no tree.
  mi_node *test = mi_node_new(pool, MI_T_LIST, 2);
  mi_node_set(pool, test, 0, "counts", ds);
  mi_node_set(pool, test, 1, "groups", mi_node_string(pool, "g"));
  CHECK(mieco_call("da_wilcoxon", test, pool, &a) == MIECO_OK && a && a->n);
  mi_node_set(pool, test, 1, "groups", mi_node_string(pool, "h"));
  CHECK(mieco_call("da_wilcoxon", test, pool, &a) == MIECO_INPUT_ERROR);
  mi_node *bare = mi_node_new(pool, MI_T_LIST, 1), *none = NULL;
  mi_node_set(pool, bare, 0, "counts", x);
  CHECK(mieco_call(".dataset", bare, pool, &none) == MIECO_OK);
  mi_node *held = mi_node_new(pool, MI_T_LIST, 2);
  mi_node_set(pool, held, 0, "counts", x);
  mi_node_set(pool, held, 1, "tree",   none);
  CHECK(mieco_call("faith", held, pool, &a) == MIECO_INPUT_ERROR && strstr(mieco_error(), "has no tree"));

  if (none) mieco_dataset_free((mi_dataset_t *) none->v.any);
  if (two)  mieco_dataset_free((mi_dataset_t *) two->v.any);
  mieco_dataset_free((mi_dataset_t *) ds->v.any);
  mieco_dataset_free(NULL);
  mi_pool_free(pool);
#ifdef MIECO_TEST_WRAP
  // Datasets that calls with them ended at every place of are gone whole.
  CHECK(mieco_call("no such function", NULL, NULL, NULL) == MIECO_NO_FUNCTION);
  CHECK(live == before);
#endif
}

//======================================================
// The three ways in which moxi stores a matrix, one
// after the other: a missing cell of each is NA. And a file
// of two matrices whose samples refer to another axis.
//======================================================
static mi_node *call_list (mi_pool *pool, int n, const char *const *names, mi_node *const *values) {
  mi_node *x = mi_node_new(pool, MI_T_LIST, (size_t) n);
  for (int k = 0; k < n; k++) mi_node_set(pool, x, (size_t) k, names[k], values[k]);
  return x;
}

static mi_node *named_matrix (mi_pool *pool, const double *v, int n, int m) {
  mi_node *x = mi_node_new(pool, MI_T_DOUBLE, (size_t) n * (size_t) m), *dim = mi_node_new(pool, MI_T_INTEGER, 2), *dn = mi_node_new(pool, MI_T_LIST, 2);
  memcpy(x->v.d, v, x->n * sizeof(double));
  dim->v.i[0] = n;
  dim->v.i[1] = m;
  for (int k = 0; k < 2; k++) {
    char name[16];
    dn->v.list[k] = mi_node_new(pool, MI_T_STRING, (size_t) dim->v.i[k]);
    for (int i = 0; i < dim->v.i[k]; i++) { snprintf(name, sizeof name, "%c%d", k ? 'F' : 'S', i + 1); dn->v.list[k]->v.s[i] = mi_pool_string(pool, name); }
  }
  mi_node_set_attr(pool, x, "dim", dim);
  mi_node_set_attr(pool, x, "dimnames", dn);
  return x;
}

// The flags of the first matrix of a file, or -1.
static int flags_of (const char *path) {
  moxi_open_options opt;
  moxi_file        *f;
  moxi_matrix       m;
  memset(&opt, 0, sizeof opt);
  if (moxi_open_path(path, &opt, &f) != MOXI_OK) return -1;
  int flags = moxi_get_matrix(f, 0, &m) == MOXI_OK ? m.flags : -1;
  moxi_close(f);
  return flags;
}

static void test_stored_forms (void) {

  enum { N = 24, M = 15 };
  static const char *const SAVE[] = { "counts", "to", "out", "date" }, *const OPEN[] = { "file", "sparse" }, *const COUNTS[] = { "counts" };
  static const char *const RESULT[] = { "x", "out", "date" }, *const FILE_[] = { "file" };
  static const int FLAGS[3] = { 0, MOXI_MATRIX_SPARSE, MOXI_MATRIX_SPARSE | MOXI_MATRIX_IMPLICIT_MISSING };
  const char *path = "test_core.moxi";
  double      v[N * M];
  mi_pool    *pool = mi_pool_new();
  for (int form = 0; form < 3; form++) {
    // Mostly numbers, mostly zeros, mostly missing: each with some of the others.
    for (int k = 0; k < N * M; k++) v[k] = form == 0 ? k + 0.5 : form == 1 ? 0 : mi_node_na_real();
    v[3] = 2;  v[N + 3] = form == 2 ? 0 : mi_node_na_real();  v[2 * N + 5] = -0.25;  v[N * M - 1] = 0;
    mi_node *x = named_matrix(pool, v, N, M), *a = NULL, *b = NULL, *ds = NULL;
    mi_node *const save[] = { x, mi_node_string(pool, "moxi"), mi_node_string(pool, path), mi_node_double(pool, 0) };
    CHECK(mieco_call(".convert", call_list(pool, 4, SAVE, save), pool, &a) == MIECO_OK);
    CHECK(flags_of(path) == FLAGS[form]);
    for (int sparse = 0; sparse < 2; sparse++) {
      mi_node *const open[] = { mi_node_string(pool, path), mi_node_logical(pool, sparse) };
      CHECK(mieco_call(".dataset", call_list(pool, 2, OPEN, open), pool, &ds) == MIECO_OK && ds);
      if (!ds) continue;
      const mi_node *own = ((const mi_dataset_t *) ds->v.any)->part.counts;
      // (As a sparse table only when what that leaves out is zero.)
      CHECK((own->type == MI_T_LIST) == (sparse && form == 1));
      for (int k = 0; own->type == MI_T_DOUBLE && k < N * M; k++) {
        double y = own->v.d[(size_t) (k % N) * M + (size_t) (k / N)];
        CHECK(mi_node_is_na(v[k]) ? mi_node_is_na(y) : y == v[k]);
      }
      if (own->type == MI_T_LIST) {
        const mi_node *cells = mi_node_get(own, "x");
        CHECK(cells->n == 3 && cells->v.d[0] == 2 && mi_node_is_na(cells->v.d[1]) && cells->v.d[2] == -0.25);
      }
      mi_node *const with[] = { ds }, *const plain[] = { x };
      CHECK(mieco_call("observed", call_list(pool, 1, COUNTS, plain), pool, &a) == mieco_call("observed", call_list(pool, 1, COUNTS, with), pool, &b));
      if (a && b) for (int i = 0; i < N; i++) CHECK(mi_node_is_na(a->v.d[i]) == mi_node_is_na(b->v.d[i]) && (mi_node_is_na(a->v.d[i]) || a->v.d[i] == b->v.d[i]));
      mieco_dataset_free((mi_dataset_t *) ds->v.any);
    }
    remove(path);

    // Distances of which most are the same, and those of a result file.
    enum { D = 20 };
    mi_node *d = mi_node_new(pool, MI_T_DOUBLE, D * (D - 1) / 2);
    for (size_t k = 0; k < d->n; k++) d->v.d[k] = form == 0 ? k + 0.5 : k % 17 == 4 ? 0.75 : k % 17 == 6 ? 0 : k == 9 || form == 2 ? mi_node_na_real() : 0;
    mi_node_set_attr(pool, d, "Size",  mi_node_integer(pool, D));
    mi_node_set_attr(pool, d, "class", mi_node_string(pool, "dist"));
    mi_node *const write[] = { d, mi_node_string(pool, path), mi_node_double(pool, 0) }, *const read[] = { mi_node_string(pool, path) };
    CHECK(mieco_call(".write_result", call_list(pool, 3, RESULT, write), pool, &a) == MIECO_OK);
    CHECK(flags_of(path) == (FLAGS[form] | MOXI_MATRIX_SYMMETRIC));
    CHECK(mieco_call(".read_result", call_list(pool, 1, FILE_, read), pool, &b) == MIECO_OK && b && mi_node_identical(mi_node_get(b, "value"), d));
    remove(path);
  }
  mi_pool_free(pool);
}

// `mieco convert` copies the arrays of a moxi file as they are stored; and what its step says of the run.
static int codec_of (const char *path, const char *axis) {
  moxi_open_options opt;
  moxi_file        *f;
  moxi_axis         a;
  moxi_array_info   ids;
  moxi_block_info   b;
  int               codec = -1;
  memset(&opt, 0, sizeof opt);
  if (moxi_open_path(path, &opt, &f) != MOXI_OK) return -1;
  uint32_t no = moxi_find_axis(f, axis, strlen(axis));
  if (moxi_get_axis(f, no, &a) == MOXI_OK && moxi_get_array(f, a.ids_array, &ids) == MOXI_OK && moxi_get_block(f, ids.extra_block, &b) == MOXI_OK) codec = b.codec;
  moxi_close(f);
  return codec;
}

static void test_step_ran (void) {

  enum { N = 300 };
  static const char *const CONVERT[] = { "file", "to", "out", "binding", "duration" }, *const TEXT[] = { "file", "plain" }, *const NAMES[] = { "Lang", "mieco", "other" }, *const VERSIONS[] = { "9.8", "1.2.3", "4" };
  const char          *from = "test_core_from.moxi", *path = "test_core.moxi";
  mi_pool             *pool = mi_pool_new();
  mi_node             *x = NULL;
  const char          *ids[N];
  moxi_writer         *w = NULL;
  moxi_writer_options  opt;
  uint32_t             no;
  static char          own[N][32];
  for (int k = 0; k < N; k++) { snprintf(own[k], sizeof own[k], "a name that repeats %d", k); ids[k] = own[k]; }

  // (Names that are stored as they are, though they would be smaller compressed.)
  moxi_writer_options_init(&opt);
  CHECK(moxi_writer_open_path(from, &opt, &w) == MOXI_OK);
  CHECK(moxi_writer_set_codec(w, MOXI_CODEC_NONE) == MOXI_OK && moxi_add_strings(w, ids, NULL, N, &no) == MOXI_OK && moxi_add_axis(w, MOXI_SAMPLES, 7, 0, no, NULL) == MOXI_OK);
  CHECK(moxi_writer_finish(w) == MOXI_OK);
  moxi_writer_close(w);
  CHECK(codec_of(from, MOXI_SAMPLES) == MOXI_CODEC_NONE);

  mi_node *binding = text_node(pool, VERSIONS, 3);
  mi_node_set_attr(pool, binding, "names", text_node(pool, NAMES, 3));
  mi_node *const convert[] = { mi_node_string(pool, from), mi_node_string(pool, "moxi"), mi_node_string(pool, path), binding, mi_node_double(pool, 100) };
  mi_node *const text[] = { mi_node_string(pool, path), mi_node_logical(pool, 0) }, *const plain[] = { mi_node_string(pool, path), mi_node_logical(pool, 1) };
  CHECK(mieco_call(".convert", call_list(pool, 5, CONVERT, convert), pool, &x) == MIECO_OK);
  CHECK(codec_of(path, MOXI_SAMPLES) == MOXI_CODEC_NONE);
  CHECK(mieco_call(".moxi_text", call_list(pool, 2, TEXT, text), pool, &x) == MIECO_OK && x);
  if (x) {
    const char *s = x->v.s[0], *took = strstr(s, "\n \"duration\" float64: ");
    CHECK(strstr(s, "\\\"mieco\\\":\\\"1.2.3\\\",\\\"core\\\":\\\"" MIECO_VERSION "\\\",\\\"binding\\\":{\\\"name\\\":\\\"Lang\\\",\\\"version\\\":\\\"9.8\\\"},\\\"packages\\\":{\\\"moxi-c\\\":"));
    CHECK(strstr(s, ",\\\"other\\\":\\\"4\\\"}}") != NULL);
    CHECK(!strstr(s, "unknown"));   // (The system and the architecture: each that this is run on has a name.)
    // (What came before the call, which was not long.)
    double d = took ? strtod(took + strlen("\n \"duration\" float64: "), NULL) : 0;
    CHECK(d >= 100 && d < 160);
  }
  CHECK(mieco_call(".moxi_text", call_list(pool, 2, TEXT, plain), pool, &x) == MIECO_OK && x && strstr(x->v.s[0], "\n \"duration\" float64: (some)\n") && !strstr(x->v.s[0], "Lang"));
  double began = mi_seconds();
  CHECK(mi_seconds() >= began);
  remove(from);
  remove(path);
  mi_pool_free(pool);
}

// A study of two matrices, of which it names none to use; and whose samples refer to the axis of their subjects.
static void write_related (const char *path, const double *v, int n, int m, const char *const *ids, const char *const *features, const int *who) {
  static const char *const PEOPLE[] = { "anna", "ben" }, *const MATRIX[] = { "first", "second" };
  moxi_writer         *w = NULL;
  moxi_writer_options  opt;
  uint32_t             no, axis[3];
  double               own[64];
  moxi_writer_options_init(&opt);
  CHECK(n * m <= 64 && moxi_writer_open_path(path, &opt, &w) == MOXI_OK);
  CHECK(moxi_add_strings(w, ids, NULL, (uint64_t) n, &no) == MOXI_OK && moxi_add_axis(w, MOXI_SAMPLES, 7, 0, no, &axis[0]) == MOXI_OK);
  CHECK(moxi_add_strings(w, PEOPLE, NULL, 2, &no) == MOXI_OK && moxi_add_axis(w, "subjects", 8, 0, no, &axis[1]) == MOXI_OK);
  CHECK(moxi_add_strings(w, features, NULL, (uint64_t) m, &no) == MOXI_OK && moxi_add_axis(w, "features", 8, 1, no, &axis[2]) == MOXI_OK);
  moxi_values x;
  memset(&x, 0, sizeof x);
  x.data = who;
  x.type = MOXI_INT32;
  CHECK(moxi_add_values(w, &x, (uint64_t) n, MOXI_L_REF, axis[1], &no) == MOXI_OK && moxi_add_field(w, MOXI_OWNER_AXIS, 0, "who", 3, no, MOXI_NONE, NULL) == MOXI_OK);
  for (int k = 0; k < 2; k++) {
    moxi_matrix_spec ms;
    moxi_cells       c;
    memset(&ms, 0, sizeof ms);
    memset(&c,  0, sizeof c);
    for (int j = 0; j < n * m; j++) own[j] = v[j] + k;
    ms.name     = MATRIX[k];
    ms.name_len = strlen(MATRIX[k]);
    ms.col_axis = axis[2];
    ms.row_map  = ms.col_map = MOXI_NONE;
    ms.n_rows   = (uint64_t) n;
    ms.n_cols   = (uint64_t) m;
    c.values.data = own;
    c.values.type = MOXI_FLOAT64;
    c.by_column   = 1;
    CHECK(moxi_write_matrix(w, &ms, &c, NULL) == MOXI_OK);
  }
  CHECK(moxi_writer_finish(w) == MOXI_OK);
  moxi_writer_close(w);
}

static void test_related (void) {

  enum { N = 8, M = 4 };
  static const char *const WHO[N] = { "anna", "ben", "anna", "ben", "anna", "ben", "anna", "ben" };
  static const char *const WHAT[N] = { "negative control", "sample", "sample", "Other", "negative control", "sample", NULL, "sample" };
  static const char *const DATA[] = { "who", "samp_category" }, *const CALL[] = { "counts", "subjects", "data" }, *const NEG[] = { "counts", "neg", "data" }, *const STUDY[] = { "counts", "data" };
  static const char *const OPEN[] = { "file", "matrix" }, *const SAVE[] = { "file", "to", "out", "date", "data" }, *const NAMED[] = { "file", "to", "out", "date", "matrix" }, *const ONE[] = { "x" };
  static const char *const WRITE[] = { "x", "out", "date", "file" }, *const COLUMNS[] = { "who", "name", "sample" };
  const char *from = "test_core_from.moxi", *path = "test_core.moxi";
  double      v[N * M];
  int         who[N];
  mi_pool    *pool = mi_pool_new();
  for (int k = 0; k < N * M; k++) v[k] = (k * 7 + k / 5) % 11 + 1;
  mi_node    *x = named_matrix(pool, v, N, M), *what = mi_node_new(pool, MI_T_STRING, N), *a = NULL, *b = NULL, *ds = NULL;
  const mi_node *dn = mi_node_attr(x, "dimnames");
  for (int i = 0; i < N; i++) { who[i] = i % 2; what->v.s[i] = WHAT[i]; }
  mi_node *const cols[] = { text_node(pool, WHO, N), what };
  mi_node *data = call_list(pool, 2, DATA, cols);
  mi_node_set_attr(pool, data, "row.names", dn->v.list[0]);
  mi_node_set_attr(pool, data, "class", mi_node_string(pool, "data.frame"));
  write_related(from, v, N, M, dn->v.list[0]->v.s, dn->v.list[1]->v.s, who);

  // The first matrix, unless another is named; and the samples' column has the names of the subjects.
  for (int j = 0; j < 2; j++) {
    mi_node *const open[] = { mi_node_string(pool, from), mi_node_string(pool, "second") };
    CHECK(mieco_call(".read_moxi", call_list(pool, 1 + j, OPEN, open), pool, &a) == MIECO_OK && a && is_string(mi_node_get(a, "matrix"), j ? "second" : "first"));
    CHECK(a && mi_node_get(a, "counts")->n == N * M && mi_doubles(mi_node_get(a, "counts"))[3] == v[3] + j && strcmp(mi_labels(mi_node_get(mi_node_get(a, "data"), "who"))[1], "ben") == 0);
    CHECK(mieco_call(".dataset", call_list(pool, 1 + j, OPEN, open), pool, &ds) == MIECO_OK && ds);
    if (!ds) { mi_pool_free(pool); return; }
    mi_node *const parts[] = { ds };
    CHECK(mieco_call(".dataset_parts", call_list(pool, 1, ONE, parts), pool, &a) == MIECO_OK && a && is_string(mi_node_get(a, "matrix"), j ? "second" : "first"));
    if (j) break;

    // An argument that is a column of the file is named; without it the call says that it is needed.
    mi_node *const named[] = { x, mi_node_string(pool, "who"), data }, *const held[] = { ds, mi_node_string(pool, "who") };
    CHECK(mieco_call("nmit", call_list(pool, 3, CALL, named), pool, &a) == MIECO_OK && a && a->n == 1);
    CHECK(mieco_call("nmit", call_list(pool, 2, CALL, held), pool, &b) == MIECO_OK && b && b->n == a->n && b->v.d[0] == a->v.d[0]);
    CHECK(mieco_call("nmit", call_list(pool, 1, CALL, held), pool, &b) == MIECO_INPUT_ERROR && strstr(mieco_error(), "`subjects` is required"));
    mieco_dataset_free((mi_dataset_t *) ds->v.any);
  }
  mieco_dataset_free((mi_dataset_t *) ds->v.any);

  // Converted, it names no matrix to use, unless one was named; and a column that takes the place of another refers to what
  // that did.
  mi_node *const save[] = { mi_node_string(pool, from), mi_node_string(pool, "moxi"), mi_node_string(pool, path), mi_node_double(pool, 0), data };
  mi_node *const second[] = { save[0], save[1], save[2], save[3], mi_node_string(pool, "second") }, *const text[] = { mi_node_string(pool, path) };
  CHECK(mieco_call(".convert", call_list(pool, 5, SAVE, save), pool, &a) == MIECO_OK);
  CHECK(mieco_call(".moxi_text", call_list(pool, 1, OPEN, text), pool, &a) == MIECO_OK && a && !strstr(a->v.s[0], "\"default\""));
  CHECK(a && strstr(a->v.s[0], "ref to \"subjects\"") && strstr(a->v.s[0], "samp_category"));
  CHECK(mieco_call(".convert", call_list(pool, 5, NAMED, second), pool, &a) == MIECO_OK);
  CHECK(mieco_call(".read_moxi", call_list(pool, 1, OPEN, text), pool, &a) == MIECO_OK && a && is_string(mi_node_get(a, "matrix"), "second"));

  // A result's table: its column called as that of the samples refers to the subjects, too, and one of
  // samples to these; another is text.
  static const char *const NAMES[] = { "ben", "anna" };
  mi_node *const fields[] = { text_node(pool, NAMES, 2), text_node(pool, NAMES, 2), text_node(pool, dn->v.list[0]->v.s, 2) };
  mi_node *table = call_list(pool, 3, COLUMNS, fields), *rows = mi_node_new(pool, MI_T_INTEGER, 2);
  rows->v.i[0] = 1;
  rows->v.i[1] = 2;
  mi_node_set_attr(pool, table, "row.names", rows);
  mi_node_set_attr(pool, table, "class", mi_node_string(pool, "data.frame"));
  mi_node *const write[] = { table, mi_node_string(pool, path), mi_node_double(pool, 0), mi_node_string(pool, from) };
  CHECK(mieco_call(".write_result", call_list(pool, 4, WRITE, write), pool, &a) == MIECO_OK);
  CHECK(mieco_call(".moxi_text", call_list(pool, 1, OPEN, text), pool, &a) == MIECO_OK && a && !strstr(a->v.s[0], "\"default\""));
  const char *at = a ? strstr(a->v.s[0], "axis \"result\"") : NULL;
  CHECK(at && strstr(at, "\"who\" uint32 ref to \"subjects\"") && strstr(at, "\"sample\" uint32 ref to \"samples\"") && strstr(at, "\"name\" string"));
  CHECK(mieco_call(".read_result", call_list(pool, 1, OPEN, text), pool, &a) == MIECO_OK && a && mi_node_identical(mi_node_get(a, "value"), table));
  CHECK(mieco_call(".read_moxi", call_list(pool, 1, OPEN, text), pool, &a) == MIECO_OK && a && is_string(mi_node_get(a, "matrix"), "first"));

  // MIxS's words for the negative controls: two are, four are not, and two are neither or not known.
  mi_node *const negative[] = { x, mi_node_string(pool, "samp_category"), data }, *const study[] = { x, data };
  CHECK(mieco_call("decontam_not", call_list(pool, 3, NEG, negative), pool, &a) == MIECO_OK && a && mi_node_attr(a, "n_neg")->v.i[0] == 2 && mi_node_attr(a, "n_pos")->v.i[0] == 4);
  CHECK(mieco_call(".dataset", call_list(pool, 2, STUDY, study), pool, &ds) == MIECO_OK && ds);
  mi_node *const own[] = { ds, mi_node_string(pool, "samp_category") };
  CHECK(mieco_call("decontam_not", call_list(pool, 2, NEG, own), pool, &b) == MIECO_OK && b && mi_node_attr(b, "n_neg")->v.i[0] == 2 && mi_node_attr(b, "n_pos")->v.i[0] == 4);
  CHECK(mieco_call("decontam_not", call_list(pool, 1, NEG, own), pool, &b) == MIECO_INPUT_ERROR && strstr(mieco_error(), "`neg` is required"));
  if (ds) mieco_dataset_free((mi_dataset_t *) ds->v.any);
  remove(from);
  remove(path);
  mi_pool_free(pool);
}

static int call_names (void) {
  if (MI_GUARD()) {
    mi_names_t taken = { NULL, 0, 0 };
    mi_names_add(&taken, "Pca");
    mi_names_add(&taken, "pcoa_attached_COLS");
    CHECK(strcmp(mi_moxi_own(&taken, "pca"),  "pca_1")  == 0 && strcmp(mi_moxi_own(&taken, "PCA"), "PCA_2") == 0);
    CHECK(strcmp(mi_moxi_own(&taken, "pcoa"), "pcoa_1") == 0);   // (`pcoa_attached_cols` stands for the fields of such a matrix.)
    CHECK(strcmp(mi_moxi_own(&taken, "samples"), "samples_1") == 0 && strcmp(mi_moxi_own(&taken, "SAMPLE"), "SAMPLE_1") == 0);
    taken.n = 0;
    CHECK(strcmp(mi_moxi_own_field(&taken, "samples"), "samples") == 0 && strcmp(mi_moxi_own_field(&taken, "Samples"), "Samples_1") == 0);
  }
  return mi_end();
}

// The names of a file's objects are one set, and letter case tells no two apart: what gives way is not the matrix.
static void test_names (void) {
  CHECK(call_names() == MI_OK);
  static const char *const MATRIX[] = { "counts", "Features", "TAXONOMY", "Phylogeny", "Sample", "x_Attached_rows" };
  static const char *const WANT[][4] = {   // The matrix, the features, the classification, the tree.
    { "counts", "features", "taxonomy", "phylogeny" }, { "Features", "features_1", "taxonomy", "phylogeny" }, { "TAXONOMY", "features", "taxonomy_1", "phylogeny" },
    { "Phylogeny", "features", "taxonomy", "phylogeny_1" }, { "Sample_1", "features", "taxonomy", "phylogeny" }, { "x_Attached_rows_1", "features", "taxonomy", "phylogeny" } };
  static const char *const ARGS[] = { "counts", "matrix", "data", "taxonomy", "tree" }, *const SAVE[] = { "x", "to", "out", "date" }, *const OPEN[] = { "file" }, *const NEWICK[] = { "newick" };
  static const char *const COLUMNS[] = { "Who", "who", "" }, *const RANKS[] = { "Rank", "rank" }, *const TAX[] = { "a", "b", "c", "d" };
  const char    *path = "test_core.moxi";
  double         v[16];
  mi_pool       *pool = mi_pool_new();
  for (int k = 0; k < 16; k++) v[k] = k % 5 + 1;
  mi_node       *x = named_matrix(pool, v, 4, 4), *tax = mi_node_new(pool, MI_T_STRING, 8), *a = NULL, *tree = NULL;
  const mi_node *dn = mi_node_attr(x, "dimnames");
  for (int k = 0; k < 8; k++) tax->v.s[k] = TAX[k % 4];
  mi_node *dim = mi_node_new(pool, MI_T_INTEGER, 2), *names = mi_node_new(pool, MI_T_LIST, 2);
  dim->v.i[0]      = 4;
  dim->v.i[1]      = 2;
  names->v.list[0] = dn->v.list[1];
  names->v.list[1] = text_node(pool, RANKS, 2);
  mi_node_set_attr(pool, tax, "dim", dim);
  mi_node_set_attr(pool, tax, "dimnames", names);
  mi_node *const cols[] = { text_node(pool, TAX, 4), text_node(pool, TAX, 4), text_node(pool, TAX, 4) };
  mi_node *data = call_list(pool, 3, COLUMNS, cols);
  mi_node_set_attr(pool, data, "row.names", dn->v.list[0]);
  mi_node_set_attr(pool, data, "class", mi_node_string(pool, "data.frame"));
  char newick[128];
  const char *const *f = dn->v.list[1]->v.s;
  snprintf(newick, sizeof newick, "((%s:1,%s:2):1,(%s:1,%s:1):2);", f[0], f[1], f[2], f[3]);
  mi_node *const text[] = { mi_node_string(pool, newick) };
  CHECK(mieco_call("read_tree", call_list(pool, 1, NEWICK, text), pool, &tree) == MIECO_OK && tree);
  for (int k = 0; tree && k < 6; k++) {
    mi_node *const study[] = { x, mi_node_string(pool, MATRIX[k]), data, tax, tree };
    mi_node       *ds = NULL;
    CHECK(mieco_call(".dataset", call_list(pool, 5, ARGS, study), pool, &ds) == MIECO_OK && ds);
    if (!ds) { printf("  %s: %s\n", MATRIX[k], mieco_error()); continue; }
    mi_node *const save[] = { ds, mi_node_string(pool, "moxi"), mi_node_string(pool, path), mi_node_double(pool, 0) }, *const open[] = { save[2] };
    CHECK(mieco_call(".convert", call_list(pool, 4, SAVE, save), pool, &a) == MIECO_OK);
    CHECK(mieco_call(".moxi_text", call_list(pool, 1, OPEN, open), pool, &a) == MIECO_OK && a);
    const char *const KINDS[] = { "\nmatrix ", "\naxis ", "\nclassification ", "\ntree " };
    for (int j = 0; a && j < 4; j++) {
      char want[64];
      snprintf(want, sizeof want, "%s\"%s\"", KINDS[j], WANT[k][j]);
      CHECK(strstr(a->v.s[0], want) != NULL);
      if (!strstr(a->v.s[0], want)) printf("  %s: no%s in%s\n", MATRIX[k], want, a->v.s[0]);
    }
    if (a) CHECK(strstr(a->v.s[0], "\"Who\"") && strstr(a->v.s[0], "\"who_1\"") && strstr(a->v.s[0], "\"V3\"") && strstr(a->v.s[0], "\"Rank\"") && strstr(a->v.s[0], "\"rank_1\""));
    mieco_dataset_free((mi_dataset_t *) ds->v.any);
  }
  remove(path);
  mi_pool_free(pool);
}

//======================================================
// Result files, whole and damaged: list(a = c(1.5, 2), b = "x") as another
// program might leave it. Its nodes: the list, its two elements, its names.
//======================================================
typedef struct { int version, n, type[4], length[4], n_attr[4], n_numbers, n_texts; const char *name[4], *from[4], *text[3], *attr; } odd_result_t;
static const odd_result_t GOOD_RESULT = {
  MI_RESULT_VERSION, 4, { MI_T_LIST, MI_T_DOUBLE, MI_T_STRING, MI_T_STRING }, { 2, 2, 1, 2 }, { 1, 0, 0, 0 }, 2, 3,
  { NULL, NULL, NULL, "names" }, { NULL, NULL, NULL, NULL }, { "x", "a", "b" }, NULL };

static void odd_column (moxi_writer *w, const char *key, uint32_t number) {
  mi_moxi_ok(w, moxi_add_attr(w, MOXI_OWNER_FILE, 0, key, strlen(key), number, 0));
}

// The error that reading it gives, or "" when it is read.
static const char *read_odd (const odd_result_t *o, int *same) {
  static const double X[] = { 1.5, 2 };
  static const mi_source_t src = { "x", "`x`", "odd.moxi" };
  *same = 0;
  if (MI_GUARD()) {
    mi_call_reset();
    moxi_writer *w = mi_moxi_new();
    mi_moxi_ok(w, moxi_add_axis(w, MOXI_SAMPLES, 7, 0, mi_moxi_strings(w, NULL, 0), NULL));
    if (o->version) odd_column(w, "mieco:result", mi_moxi_column(w, mi_node_integer(NULL, o->version)));
    odd_column(w, "mieco:node_type",       mi_moxi_column(w, mi_node_wrap(NULL, MI_T_INTEGER, o->type,   (size_t) o->n)));
    odd_column(w, "mieco:node_length",     mi_moxi_column(w, mi_node_wrap(NULL, MI_T_INTEGER, o->length, (size_t) o->n)));
    odd_column(w, "mieco:node_attributes", mi_moxi_column(w, mi_node_wrap(NULL, MI_T_INTEGER, o->n_attr, (size_t) o->n)));
    odd_column(w, "mieco:node_name",       mi_moxi_strings(w, o->name, (size_t) o->n));
    odd_column(w, "mieco:node_from",       mi_moxi_strings(w, o->from, (size_t) o->n));
    odd_column(w, "mieco:numbers",         mi_moxi_column(w, mi_node_wrap(NULL, MI_T_DOUBLE, X, (size_t) o->n_numbers)));
    odd_column(w, "mieco:integers",        mi_moxi_column(w, mi_node_wrap(NULL, MI_T_INTEGER, o->type, 0)));
    odd_column(w, "mieco:texts",           mi_moxi_strings(w, o->text, (size_t) o->n_texts));
    moxi_file *f = mi_moxi_finish(w);
    if (mi_result_in(f)) {
      const mi_node *x = mi_result_take(f, &src), *a = mi_node_get(x, "a"), *b = mi_node_get(x, "b");
      *same = x->type == MI_T_LIST && x->n == 2 && a && a->n == 2 && a->v.d[0] == 1.5 && a->v.d[1] == 2 && b && strcmp(b->v.s[0], "x") == 0;
    }
  }
  mi_call_reset();
  return mi_end() == MI_OK ? "" : mi_last_error();
}

static void test_results (void) {

  int          same;
  odd_result_t o = GOOD_RESULT;
  CHECK(strcmp(read_odd(&o, &same), "") == 0 && same);
  o.version = 0;
  CHECK(strcmp(read_odd(&o, &same), "") == 0 && !same);   // No result.

#define ODD(change, words) { o = GOOD_RESULT; change; const char *said = read_odd(&o, &same); CHECK(strstr(said, words) != NULL); if (!strstr(said, words)) printf("  %s: %s\n", #change, said); }
  ODD(o.version = MI_RESULT_VERSION + 1, "which a later mieco wrote")
  ODD(o.n = 0,                 "don't fit together")
  ODD(o.n = 3,                 "don't fit together")
  ODD(o.n_attr[0] = 0,         "don't fit together")      // A node that is no one's.
  ODD(o.n_attr[0] = -1,        "don't fit together")
  ODD(o.n_attr[0] = 2,         "don't fit together")
  ODD(o.type[1] = 77,          "don't fit together")
  ODD(o.type[1] = -5,          "don't fit together")
  ODD(o.type[1] = MI_T_INTEGER, "don't fit together")
  ODD(o.type[1] = MI_T_DATASET, "don't fit together")
  ODD(o.length[1] = 3,         "don't fit together")
  ODD(o.length[1] = MI_NA_INT, "don't fit together")
  ODD(o.length[0] = 2147483647, "don't fit together")
  ODD(o.n_numbers = 1,         "don't fit together")
  ODD(o.n_texts = 2,           "don't fit together")
  ODD(o.name[3] = NULL,        "don't fit together")
  ODD(o.length[3] = 1,         "names of a value are none")
  ODD(o.type[1] = MI_T_FORMULA; o.length[1] = 0, "a formula has no text")
  ODD(o.name[3] = "dim",       "a table has no size")
  ODD(o.name[3] = "dimnames",  "a table's names don't fit its size")
  ODD(o.name[3] = ".mieco",    "its record (.mieco) is no list")
  ODD(o.from[1] = "",          "changed after mieco wrote it")
  ODD(o.from[1] = "matrix",    "is not there any more")
  ODD(o.from[1] = "matrix\tm", "\"m\" is not there any more")
  ODD(o.from[1] = "distances\tm", "\"m\" is not there any more")
  ODD(o.from[1] = "entries\tsamples", "changed after mieco wrote it")
  ODD(o.from[2] = "entries\tsamples", "changed after mieco wrote it")
  ODD(o.from[2] = "entries\tx", "the axis \"x\" is not there")
  ODD(o.from[2] = "field\tsamples\tg", "the field \"g\" of \"samples\" is not there")
  ODD(o.from[2] = "rows\tm",   "\"m\" is not there any more")
#undef ODD
}



//======================================================
// Functions of sample metadata by name (frame_data.h,
// frame_split.c, call_alpha_tests.c), against R's
// results: data frames, factors, the rule for missing
// values, pairs, strata, and a split.
//======================================================
static char frame_said[2048];

static void frame_warning (const char *msg) {
  if (starving) { leave_at_warning(); return; }
  size_t n = strlen(frame_said);
  snprintf(frame_said + n, sizeof(frame_said) - n, "W:%s|", msg);
  const mi_condition_t *c = mi_condition();
  if (!c || !c->n_used) return;
  mi_pool *pool   = mi_pool_new();
  mi_node *fields = mi_condition_fields(pool, c);
  CHECK(mi_node_get(fields, "samples")->n == 1 && strcmp(mi_node_get(fields, "samples")->v.s[0], "S12") == 0);
  CHECK(is_string(mi_node_get(fields, "columns"), "two") && mi_node_get(fields, "n_dropped")->v.i[0] == 1 && mi_node_get(fields, "n_used")->v.i[0] == 11);
  mi_pool_free(pool);
}

static void frame_message (const mi_message_t *m) {
  if (starving) return;
  size_t n = strlen(frame_said);
  snprintf(frame_said + n, sizeof(frame_said) - n, "M:%s|", m->text);
}

// Row `row` of a table's columns from `from` on, against `n` numbers.
static int is_row (const mi_node *df, size_t row, size_t from, const double *x, size_t n) {
  if (!df || df->type != MI_T_LIST || df->n < from + n) return 0;
  for (size_t k = 0; k < n; k++) {
    const mi_node *c = df->v.list[from + k];
    double v = c->type == MI_T_INTEGER ? (c->v.i[row] == MI_NA_INT ? NAN : c->v.i[row]) : c->type == MI_T_DOUBLE ? c->v.d[row] : NAN;
    if (v != x[k] && !(v != v && x[k] != x[k]) && !(fabs(v - x[k]) <= 1e-14 * fabs(x[k]))) {
      fprintf(stderr, "  column %d: %.17g, not %.17g\n", (int) (from + k), v, x[k]);
      return 0;
    }
  }
  return 1;
}

static mi_node *frame_args (mi_pool *pool, mi_node *x, mi_node *data, const char *groups, const char *arg, mi_node *value) {
  mi_node *args = mi_node_new(pool, MI_T_LIST, value ? 4 : 3);
  mi_node_set(pool, args, 0, "x",      x);
  mi_node_set(pool, args, 1, "groups", mi_node_string(pool, groups));
  mi_node_set(pool, args, 2, "data",   data);
  if (value) mi_node_set(pool, args, 3, arg, value);
  return args;
}

static void test_frame (void) {

  static const double x[24] = {
    2.4117647058823528, 4.8235294117647056, 1.2941176470588236, 3.7058823529411766, NAN, 2.5882352941176472, 5, 1.4705882352941178, 3.8823529411764706,
    0.35294117647058826, 2.7647058823529411, 5.1764705882352944, 1, 2, 3, 4, 0, 1, 2, 3, 4, 0, 1, 2 };
  static const char *const ids[12] = { "S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8", "S9", "S10", "S11", "S12" }, *const metrics[2] = { "a", "b" };
  static const char *const two[12] = { "skin", "gut", "skin", "gut", "skin", "gut", "skin", "gut", "skin", "gut", "skin", NULL }, *const levels[3] = { "ear", "mouth", "nose" };
  static const int dim[2] = { 12, 2 }, site[12] = { 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 1, 1 }, subject[12] = { 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6 };

  mi_hooks_t mine = { .warning = frame_warning, .message = frame_message }, others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&mine);
  mi_pool *pool = mi_pool_new(), *copy = mi_pool_new();
  mi_node *m  = mi_node_wrap(pool, MI_T_DOUBLE, x, 24), *dn = mi_node_new(pool, MI_T_LIST, 2);
  dn->v.list[0] = strings(pool, 12, ids);
  dn->v.list[1] = strings(pool, 2, metrics);
  mi_node_set_attr(pool, m, "dim",      integers(pool, 2, dim));
  mi_node_set_attr(pool, m, "dimnames", dn);
  mi_node *data = mi_node_new(pool, MI_T_LIST, 3), *f = integers(pool, 12, site);
  mi_node_set_attr(pool, f, "levels", strings(pool, 3, levels));
  mi_node_set_attr(pool, f, "class",  mi_node_string(pool, "factor"));
  mi_node_set(pool, data, 0, "two",     strings(pool, 12, two));
  mi_node_set(pool, data, 1, "site",    f);
  mi_node_set(pool, data, 2, "subject", integers(pool, 12, subject));
  mi_node_set_attr(pool, data, "row.names", strings(pool, 12, ids));
  mi_node_set_attr(pool, data, "class",     mi_node_string(pool, "data.frame"));

  mi_node *res = NULL;
  frame_said[0] = '\0';
  CHECK(mieco_call("alpha_wilcoxon", frame_args(pool, m, data, "two", NULL, NULL), pool, &res) == MIECO_OK);
  static const double w1[9] = { 5, 5, 10, 0.4, -0.17647058823529393, -0.17647058823529438, -3.5294117647058822, 2.4117647058823528, 0.69047619047619024 };
  static const double w2[9] = { 5, 6, 16, 0.53333333333333333, 0.5, 0, -2, 3, 0.97835497835497831 };
  CHECK(is_row(res, 0, 3, w1, 9) && is_row(res, 1, 3, w2, 9));
  CHECK(strcmp(frame_said, "W:1 sample with a missing value (NA) in `data` column 'two' was left out: 'S12'. 11 samples remain.|"
                           "W:Metric \"a\": 1 sample with a missing or non-finite value (NA, NaN, or Inf) was left out of its test.|") == 0);
  CHECK(mi_node_attr(res, "row.names")->n == 2 && mi_node_inherits(res, "data.frame") && mi_node_inherits(res, "mieco"));
  CHECK(strcmp(mi_node_attr(res, "contrast")->v.s[0], "gut") == 0 && mi_node_attr(res, "n_samples")->v.i[0] == 11);
  // (All of it is in the pool: none is of the call's memory.)
  CHECK(mi_node_identical(mi_node_copy(copy, res), res));

  CHECK(mieco_call("alpha_ttest", frame_args(pool, m, data, "two", NULL, NULL), pool, &res) == MIECO_OK);
  static const double t1[11] = { 5, 5, 2.5882352941176472, 3.0705882352941174, -0.48235294117647021, -2.839216160665146, 1.8745102783122058,
                                 -0.47578022161876149, 7.6455181829306333, -0.30090983319499398, 0.64752745165034886 };
  CHECK(is_row(res, 0, 3, t1, 11));
  CHECK(is_string(mi_node_get(mi_node_attr(res, ".mieco"), "title"), "Welch t-test of a, b"));

  // Pairs of samples, and strata.
  frame_said[0] = '\0';
  mi_node *pairs = mi_node_new(pool, MI_T_LIST, 5), *base = frame_args(pool, m, data, "two", NULL, NULL);
  for (size_t k = 0; k < 3; k++) mi_node_set(pool, pairs, k, k == 0 ? "x" : k == 1 ? "groups" : "data", base->v.list[k]);
  mi_node_set(pool, pairs, 3, "subjects",   mi_node_string(pool, "subject"));
  mi_node_set(pool, pairs, 4, "conf_level", mi_node_double(pool, 0.8));
  CHECK(mieco_call("alpha_wilcoxon", pairs, pool, &res) == MIECO_OK);
  static const double p2[7] = { 5, 10, 1, 1, -1.5, 1, 0.75 };
  CHECK(is_row(res, 1, 3, p2, 7));
  CHECK(strstr(frame_said, "M:1 subject with a sample in only one of \"gut\" and \"skin\" was left out of the paired test.|") != NULL);
  CHECK(mieco_call("alpha_wilcoxon", frame_args(pool, m, data, "two", "strata", mi_node_string(pool, "site")), pool, &res) == MIECO_OK);
  static const double s2[7] = { 5, 6, 16, 0, 0.57692307692307687, 0.5, 1 };
  CHECK(is_row(res, 1, 3, s2, 7));

  CHECK(mieco_call("alpha_kruskal", frame_args(pool, m, data, "site", "pairwise", mi_node_logical(pool, 1)), pool, &res) == MIECO_OK);
  static const double k1[6] = { 11, 3, 1.3909090909090907, 2, 0.13909090909090907, 0.49884764751279154 };
  static const double d4[7] = { 2, 6, 5.5, 6.25, -0.25980762113533162, 0.79501217196423812, 1 };
  CHECK(is_row(res, 0, 1, k1, 6) && is_row(mi_node_attr(res, "pairwise"), 3, 3, d4, 7));

  // A split: a level that can't be tested, and p-values adjusted over the
  // others.
  frame_said[0] = '\0';
  CHECK(mieco_call("alpha_kruskal", frame_args(pool, m, data, "two", "split", mi_node_string(pool, "site")), pool, &res) == MIECO_OK);
  CHECK(res && res->n == 10 && mi_node_attr(res, "row.names")->n == 6 && mi_node_attr(res, "fits")->n == 2);
  static const double none[1] = { NAN }, q3[2] = { 0.083264516663550392, 0.16652903332710089 }, q4[2] = { 0.37582508748869809, 0.75165017497739617 };
  CHECK(is_row(res, 0, 7, none, 1) && is_row(res, 2, 7, q3, 2) && is_row(res, 3, 7, q4, 2));
  CHECK(res && res->v.list[9]->v.s[0] && strcmp(res->v.list[9]->v.s[0], "It has one sample, and at least two are needed.") == 0 && !res->v.list[9]->v.s[2]);
  CHECK(is_string(mi_node_get(mi_node_attr(res, ".mieco"), "title"), "Kruskal-Wallis Test of a, b, Split by site"));
  CHECK(strstr(frame_said, "|W:In 1 of the 3 levels of 'site' ('mouth'): Metric \"a\": 1 sample with") != NULL);
  CHECK(mi_node_identical(mi_node_copy(copy, res), res));

  // Errors, with their fields; and one that every level has.
  CHECK(mieco_call("alpha_kruskal", frame_args(pool, m, data, "nope", NULL, NULL), pool, &res) == MIECO_INPUT_ERROR);
  CHECK(strcmp(mieco_error(), "`groups` must be the name of a column of `data`, but 'nope' is not one.") == 0 && strcmp(mieco_error_arg(), "groups") == 0);
  CHECK(mieco_call("alpha_kruskal", frame_args(pool, m, data, "site", "split", mi_node_string(pool, "subject")), pool, &res) == MIECO_INPUT_ERROR);
  CHECK(strcmp(mieco_error(), "`groups` must have at least two different values.") == 0);
  mi_node *less = mi_node_copy(pool, data), *ids2 = mi_node_attr(less, "row.names");
  ids2->v.s[2] = "other";
  CHECK(mieco_call("alpha_kruskal", frame_args(pool, m, less, "site", NULL, NULL), pool, &res) == MIECO_INPUT_ERROR);
  CHECK(strcmp(mieco_error_class(), "mieco_match_error") == 0 && strcmp(mieco_error_sample(), "S3") == 0);
  CHECK(mieco_error_fields() && is_string(mi_node_get(mieco_error_fields(), "samples"), "S3") && is_string(mi_node_get(mieco_error_fields(), "arg"), "data"));
  CHECK(mieco_call(".echo", base, pool, &res) == MIECO_OK && mieco_error_fields() == NULL);

  mi_set_hooks(&others);
  mi_pool_free(copy);
  mi_pool_free(pool);
}


//======================================================
// The noncentral distributions: exact values
// (noncentral_values.h), limits and special values.
//======================================================
static double nc_eval (const char *fn, double x, double a, double b, double ncp, int lower, int lg) {
  if (strcmp(fn, "pt") == 0)     return mi_pt_nc(x, a, ncp, lower, lg);
  if (strcmp(fn, "pchisq") == 0) return mi_pchisq_nc(x, a, ncp, lower, lg);
  if (strcmp(fn, "pf") == 0)     return mi_pf_nc(x, a, b, ncp, lower, lg);
  return mi_pbeta_nc(x, a, b, ncp, lower, lg);
}

static void test_noncentral (void) {
  double worst = 0;
  int    n = (int) (sizeof(NC_VALUES) / sizeof(NC_VALUES[0]));
  for (int k = 0; k < n; k++) {
    double v = nc_eval(NC_VALUES[k].fn, NC_VALUES[k].x, NC_VALUES[k].a, NC_VALUES[k].b, NC_VALUES[k].ncp,
                       NC_VALUES[k].lower, NC_VALUES[k].log);
    double e = fabs(v - NC_VALUES[k].value) / fabs(NC_VALUES[k].value);
    if (e > worst) worst = e;
    if (!(e <= 2e-14)) {
      n_fail++;
      fprintf(stderr, "FAILED %s(%.17g, %g, %g, %g; lower %d, log %d): off by %.2g\n", NC_VALUES[k].fn, NC_VALUES[k].x,
              NC_VALUES[k].a, NC_VALUES[k].b, NC_VALUES[k].ncp, NC_VALUES[k].lower, NC_VALUES[k].log, e);
    }
  }
  printf("noncentral distributions: %d values, the furthest off by %.2g\n", n, worst);

  CHECK(mi_pt_nc(1.5, 7, 0, 1, 0) == mi_pt(1.5, 7, 1, 0) && mi_pf_nc(1.5, 7, 3, 0, 0, 1) == mi_pf(1.5, 7, 3, 0, 1));
  CHECK(mi_isnan(mi_pt_nc(1, 0, 1, 1, 0)) && mi_is_na(mi_pt_nc(1, 3, MI_NA_REAL, 1, 0)) && mi_isnan(mi_pf_nc(1, 3, 3, -1, 1, 0)));
  CHECK(mi_pt_nc(INFINITY, 3, 1, 0, 0) == 0 && mi_pt_nc(1, 3, INFINITY, 1, 0) == 0 && mi_pf_nc(-1, 3, 3, 2, 1, 0) == 0);
  CHECK(mi_pbeta_nc(1, 3, 3, 2, 1, 1) == 0 && mi_pchisq_nc(0, 0, 2, 1, 1) == -1 && mi_pchisq_nc(0, 1, 2, 0, 0) == 1);
  // Beyond what double arguments can tell apart, a limit; and no hang.
  CHECK(fabs(mi_pt_nc(1.3, 1e34, 2, 1, 0) - mi_pnorm(1.3, 2, 1, 1, 0)) < 1e-14);
  CHECK(fabs(mi_pt_nc(1.3e200, 7, 1e200, 0, 0) - mi_pchisq(7 / 1.69, 7, 1, 0)) < 1e-14);
  CHECK(mi_pt_nc(-1e300, 0.5, -3, 1, 1) < -300 && mi_isfinite(mi_pt_nc(-1e300, 0.5, -3, 1, 1)));
  CHECK(mi_pchisq_nc(1e40, 3, 2e40, 1, 0) == 0 && fabs(mi_pf_nc(1.3e30, 4, 7, 4e30, 0, 0) - mi_pchisq(7 / 1.3, 7, 1, 0)) < 1e-14);
}


//======================================================
// The tests of features, a correlation, letters and
// power by name (call_da_tests.c, frame_zeros.c,
// call_alpha_tests.c, call_letters.c, call_power.c),
// against R's results.
//======================================================
static int within_row (const mi_node *df, size_t row, size_t from, const double *x, size_t n, double tol) {
  if (!df || df->type != MI_T_LIST || df->n < from + n) return 0;
  for (size_t k = 0; k < n; k++) {
    const mi_node *c = df->v.list[from + k];
    double v = c->type == MI_T_INTEGER ? c->v.i[row] : c->type == MI_T_DOUBLE ? c->v.d[row] : NAN;
    if (v != x[k] && !(v != v && x[k] != x[k]) && !(fabs(v - x[k]) <= tol * fabs(x[k]))) {
      fprintf(stderr, "  column %d: %.17g, not %.17g\n", (int) (from + k), v, x[k]);
      return 0;
    }
  }
  return 1;
}

static int near_row (const mi_node *df, size_t row, size_t from, const double *x, size_t n) { return within_row(df, row, from, x, n, 1e-12); }

// The base arguments (3 of them), and what else is given: name, value, ..., NULL.
static mi_node *more_args (mi_pool *pool, const mi_node *base, ...) {
  int     n = 0;
  va_list ap;
  va_start(ap, base);
  while (va_arg(ap, const char *)) { (void) va_arg(ap, mi_node *); n++; }
  va_end(ap);
  mi_node *args = mi_node_new(pool, MI_T_LIST, base->n + (size_t) n);
  for (size_t k = 0; k < base->n; k++) mi_node_set(pool, args, k, mi_node_attr(base, "names")->v.s[k], base->v.list[k]);
  va_start(ap, base);
  for (int k = 0; k < n; k++) {
    const char *name  = va_arg(ap, const char *);
    mi_node    *value = va_arg(ap, mi_node *);
    mi_node_set(pool, args, base->n + (size_t) k, name, value);
  }
  va_end(ap);
  return args;
}

static void test_features (void) {

  static const int counts[60] = {
    14, 28, 11, 25, 8, 22, 0, 19, 0, 16, 30, 13, 0, 0, 0, 0, 0, 0, 18, 0, 15, 29, 12, 26, 9, 23, 0, 20, 0, 17, 0, 14, 28, 11, 25, 8, 22, 0, 19, 0, 16, 30, 13, 27,
    10, 24, 0, 21, 0, 18, 0, 15, 29, 12, 26, 9, 23, 0, 20, 0 };
  static const char *const ids[12] = { "S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8", "S9", "S10", "S11", "S12" }, *const names[5] = { "f1", "f2", "f3", "f4", "f5" };
  static const char *const two[12] = { "skin", "gut", "skin", "gut", "skin", "gut", "skin", "gut", "skin", "gut", "skin", "gut" };
  static const char *const site[12] = { "ear", "ear", "ear", "ear", "ear", "ear", "nose", "nose", "nose", "nose", "nose", "nose" }, *const skin[2] = { "skin", "gut" };
  static const int dim[2] = { 12, 5 }, turned_dim[2] = { 5, 12 }, subject[12] = { 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6 };

  mi_hooks_t mine = { .warning = frame_warning, .message = frame_message }, others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&mine);
  mi_pool *pool = mi_pool_new(), *copy = mi_pool_new();
  mi_node *m = mi_node_wrap(pool, MI_T_INTEGER, counts, 60), *dn = mi_node_new(pool, MI_T_LIST, 2);
  dn->v.list[0] = strings(pool, 12, ids);
  dn->v.list[1] = strings(pool, 5, names);
  mi_node_set_attr(pool, m, "dim",      integers(pool, 2, dim));
  mi_node_set_attr(pool, m, "dimnames", dn);
  mi_node *data = mi_node_new(pool, MI_T_LIST, 3);
  mi_node_set(pool, data, 0, "two",     strings(pool, 12, two));
  mi_node_set(pool, data, 1, "site",    strings(pool, 12, site));
  mi_node_set(pool, data, 2, "subject", integers(pool, 12, subject));
  mi_node_set_attr(pool, data, "row.names", strings(pool, 12, ids));
  mi_node_set_attr(pool, data, "class",     mi_node_string(pool, "data.frame"));
  mi_node *base = mi_node_new(pool, MI_T_LIST, 3), *res = NULL;
  mi_node_set(pool, base, 0, "counts", m);
  mi_node_set(pool, base, 1, "groups", mi_node_string(pool, "two"));
  mi_node_set(pool, base, 2, "data",   data);
#define TEXT(s) mi_node_string(pool, s)

  CHECK(mieco_call("da_wilcoxon", more_args(pool, base, "norm", TEXT("percent"), NULL), pool, &res) == MIECO_OK);
  static const double w1[7] = { 24, 0.66666666666666663, 0.042456374887329229, 0.088186413776395925, 0.24451302133562094, 0.37012987012987014, 0.61688311688311692 };
  static const double w4[7] = { 16, 0.44444444444444442, 0.039433280760169054, -0.047289470007359162, 0.26285469875752432, 0.81385281385281383, 1 };
  CHECK(near_row(res, 0, 1, w1, 7) && near_row(res, 3, 1, w4, 7));
  CHECK(mi_node_identical(mi_node_copy(copy, res), res));

  // The same of the table as it lies in memory row by row.
  int *t = (int *) malloc(60 * sizeof(int));
  for (int i = 0; i < 12; i++) for (int j = 0; j < 5; j++) t[j + 5 * i] = counts[i + 12 * j];
  mi_node *turned = mi_node_wrap(pool, MI_T_INTEGER, t, 60), *flip = mi_node_new(pool, MI_T_LIST, 2), *own = mi_node_copy(pool, base), *res2 = NULL;
  flip->v.list[0] = dn->v.list[1];
  flip->v.list[1] = dn->v.list[0];
  mi_node_set_attr(pool, turned, "dim",      integers(pool, 2, turned_dim));
  mi_node_set_attr(pool, turned, "dimnames", flip);
  mi_node_set_attr(pool, turned, ".margin",  mi_node_integer(pool, 2));
  own->v.list[0] = turned;
  CHECK(mieco_call("da_wilcoxon", more_args(pool, own, "norm", TEXT("percent"), NULL), pool, &res2) == MIECO_OK && mi_node_identical(res, res2));
  CHECK(mieco_call("da_ttest", more_args(pool, base, "norm", TEXT("percent"), "split", TEXT("site"), "zeros", TEXT("czm"), NULL), pool, &res) == MIECO_OK);
  CHECK(mieco_call("da_ttest", more_args(pool, own,  "norm", TEXT("percent"), "split", TEXT("site"), "zeros", TEXT("czm"), NULL), pool, &res2) == MIECO_OK);
  CHECK(mi_node_identical(res, res2));

  frame_said[0] = '\0';
  CHECK(mieco_call("da_wilcoxon", more_args(pool, base, "strata", TEXT("site"), "strata_method", TEXT("van"), NULL), pool, &res) == MIECO_OK);
  static const double s3[8] = { 1.5714285714285714, 0.61721339984836787, 0.61111111111111116, 0.40077267805881733, 0.46946894084901053, 0.049417410588152168,
                                0.53709397844264151, 0.67136747305330191 };
  CHECK(near_row(res, 2, 1, s3, 8) && strcmp(frame_said, "M:pseudocount = 4: half the smallest value above zero.|") == 0);
  CHECK(is_string(mi_node_get(mi_node_attr(res, ".mieco"), "title"), "van Elteren Test"));

  // Zeros replaced, and pairs.
  CHECK(mieco_call("da_ttest", more_args(pool, base, "subjects", TEXT("subject"), "zeros", TEXT("gbm"), "norm", TEXT("log"), NULL), pool, &res) == MIECO_OK);
  static const double z5[9] = { -0.61864234475902324, -3.1158784104147355, 1.8785937208966892, -0.63681235269018832, 5, 2.379599063267213, -2.231740466911734,
                                0.55225650267362458, 0.69032062834203067 };
  CHECK(near_row(res, 4, 1, z5, 9));
  const mi_node *done = mi_node_get(mi_node_attr(res, ".mieco"), "norm");
  CHECK(done && done->n == 2 && strcmp(done->v.s[0], "zeros") == 0 && strcmp(done->v.s[1], "log") == 0);

  // A split, with a feature that one level lacks.
  CHECK(mieco_call("da_ttest", more_args(pool, base, "norm", TEXT("none"), "split", TEXT("site"), "contrast", strings(pool, 2, skin), NULL), pool, &res) == MIECO_OK);
  static const double d2[9]  = { -17, -27.644591658461383, -6.355408341538614, -4.9074772881118189, 3.1999999999999993, 4.2426406871192848, 11.5, 0.013905207747278376, 0.041715623241835129 };
  static const double d10[9] = { 20, 9.3554083415386167, 30.644591658461387, 5.7735026918962582, 3.1999999999999993, 4.2426406871192848, 13, 0.008629718945426362, 0.038833735254418626 };
  CHECK(near_row(res, 1, 2, d2, 9) && near_row(res, 9, 2, d10, 9));
  CHECK(res->n == 13 && res->v.list[11]->v.i[1] == 1 && res->v.list[11]->v.i[4] == MI_NA_INT && strcmp(res->v.list[1]->v.s[4], "f2") == 0);
  CHECK(res->v.list[12]->v.s[4] && strcmp(res->v.list[12]->v.s[4], "Absent: 0 in every sample of this level.") == 0);
  CHECK(mi_node_identical(mi_node_copy(copy, res), res));
  CHECK(mieco_call("da_ttest", more_args(pool, base, "zeros", TEXT("nothing"), NULL), pool, &res) == MIECO_INPUT_ERROR);
  CHECK(strcmp(mieco_error(), "`method = \"nothing\"` does not match any option: bl, czm, gbm, mult, sq") == 0);

  // A correlation; the power of what a pilot found.
  double *y = (double *) malloc(60 * sizeof(double));
  int    *day = (int *) malloc(12 * sizeof(int));
  for (int k = 0; k < 60; k++) y[k] = counts[k];
  for (int k = 0; k < 12; k++) day[k] = k + 1;
  mi_node *x = mi_node_wrap(pool, MI_T_DOUBLE, y, 60), *cor = mi_node_new(pool, MI_T_LIST, 2), *pilot = mi_node_copy(pool, base);
  mi_node_set_attr(pool, x, "dim",      integers(pool, 2, dim));
  mi_node_set_attr(pool, x, "dimnames", dn);
  mi_node_set(pool, cor, 0, "x",      x);
  mi_node_set(pool, cor, 1, "groups", integers(pool, 12, day));
  mi_node_set(pool, pilot, 0, "x", x);
  CHECK(mieco_call("alpha_cor", cor, pool, &res) == MIECO_OK);
  static const double c3[7] = { 12, 0.17606070380099964, 235.6466387129141, 10, NAN, NAN, 0.58414053012811584 };
  static const double p3[7] = { 12, 0.18896881074837385, 0.60853578328664892, 10, -0.43175659581415837, 0.6882320065944858, 0.55640162535855719 };
  CHECK(near_row(res, 2, 1, c3, 7));
  CHECK(mieco_call("alpha_cor", more_args(pool, cor, "method", TEXT("pearson"), NULL), pool, &res) == MIECO_OK && near_row(res, 2, 1, p3, 7));
  frame_said[0] = '\0';
  mi_node *sizes = mi_node_new(pool, MI_T_INTEGER, 2);
  sizes->v.i[0] = 5;
  sizes->v.i[1] = 20;
  CHECK(mieco_call("alpha_power", more_args(pool, pilot, "sizes", sizes, NULL), pool, &res) == MIECO_OK);
  static const double p2[3] = { 20, 40, 0.93766485087618379 }, f2[3] = { 5, 10, 0.054578591142125425 };
  CHECK(near_row(res, 1, 1, p2, 3) && near_row(res, 2, 1, f2, 3) && strcmp(frame_said, "M:test = alpha_ttest: there are 2 groups.|") == 0);
  CHECK(fabs(mi_node_attr(res, "effect_size")->v.d[4] - 0.68884672019366444) < 1e-14);
  mi_node *plan = mi_node_new(pool, MI_T_LIST, 0);
  mi_node_set_attr(pool, plan, "names", mi_node_new(pool, MI_T_STRING, 0));
  CHECK(mieco_call("alpha_power", more_args(pool, plan, "effect_size", mi_node_double(pool, 0.4), "groups", mi_node_integer(pool, 4), "power", mi_node_double(pool, 0.9), NULL), pool, &res) == MIECO_OK);
  static const double n10[3] = { 24, 96, 0.91154795158255897 };
  CHECK(near_row(res, 9, 0, n10, 3) && mi_node_attr(res, "size_required")->v.d[0] == 24);
  CHECK(mi_node_identical(mi_node_copy(copy, res), res));
  CHECK(mieco_call("alpha_power", more_args(pool, pilot, "test", TEXT("wilcoxon"), "n_draws", mi_node_integer(pool, 9), NULL), pool, &res) == MIECO_OK);

  // Letters: of p-values, and of a result.
  static const char *const pair[6] = { "a-b", "a-c", "b-c", "a-d", "b-d", "c-d" }, *const letters[4] = { "a", "bc", "ab", "c" };
  static const double      value[6] = { 0.01, 0.2, 0, 0.001, 0.3, 0.04 };
  double *v = (double *) malloc(6 * sizeof(double));
  memcpy(v, value, 6 * sizeof(double));
  v[2] = MI_NA_REAL;
  mi_node *p = mi_node_wrap(pool, MI_T_DOUBLE, v, 6), *of = mi_node_new(pool, MI_T_LIST, 1);
  mi_node_set_attr(pool, p, "names", strings(pool, 6, pair));
  mi_node_set(pool, of, 0, "x", p);
  frame_said[0] = '\0';
  CHECK(mieco_call("pairwise_letters", of, pool, &res) == MIECO_OK && strcmp(frame_said, "W:no p-value for b-c, taken as not significant.|") == 0);
  for (int k = 0; k < 4; k++) CHECK(res->v.list[1]->v.s[k] && strcmp(res->v.list[1]->v.s[k], letters[k]) == 0);
  CHECK(mi_node_identical(mi_node_copy(copy, res), res));
  mi_node_set(pool, pilot, 1, "groups", TEXT("subject"));
  CHECK(mieco_call("alpha_kruskal", more_args(pool, pilot, "pairwise", mi_node_logical(pool, 1), NULL), pool, &res) == MIECO_OK);
  mi_node_set(pool, of, 0, "x", res);
  CHECK(mieco_call("pairwise_letters", more_args(pool, of, "order_by", TEXT("mean"), "alpha", mi_node_double(pool, 0.99), NULL), pool, &res) == MIECO_OK);
  CHECK(res->n == 3 && res->v.list[0]->n == 30 && mi_node_identical(mi_node_copy(copy, res), res));
#undef TEXT

  mi_set_hooks(&others);
  mi_pool_free(copy);
  mi_pool_free(pool);
  free(t);
  free(y);
  free(day);
  free(v);
}


//======================================================
// Linear and mixed models, and variance partitioning, by
// name (call_lm.c, call_clme.c, call_varpart.c), against
// R's results. The fits of mixed models end where a
// search does: 1e-8.
//======================================================
static void test_models (void) {

  static const char *const metrics[2] = { "a", "b" }, *const features[5] = { "f1", "f2", "f3", "f4", "f5" }, *const doses[3] = { "p", "q", "r" };
  static const int dx[2] = { 24, 2 }, dc[2] = { 24, 5 };
  double x[48], day[24], age[24];
  int    counts[120], id[24], dose[24];
  char   name[24][4];
  const char *ids[24], *g[24], *ear[24];
  for (int k = 0; k < 24; k++) {
    x[k]      = k * 37 % 97 / 97.0 + k / 4;
    x[24 + k] = k * 53 % 89 / 89.0 + k % 3;
    day[k]    = (k % 4) * (k % 4);
    age[k]    = k * 31 % 23 + 20;
    id[k]     = k / 4 + 1;
    dose[k]   = k % 3 + 1;
    g[k]      = doses[k % 3];
    ear[k]    = k < 12 ? "ear" : "nose";
    snprintf(name[k], sizeof(name[k]), "S%d", k + 1);
    ids[k]    = name[k];
  }
  for (int k = 0; k < 120; k++) counts[k] = k * 7919 % 41;

  mi_hooks_t mine = { .warning = frame_warning, .message = frame_message }, others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&mine);
  mi_pool *pool = mi_pool_new(), *copy = mi_pool_new();
#define TEXT(s) mi_node_string(pool, s)
#define NUM(v)  mi_node_double(pool, v)
#define RUN(fn, base, ...) (mieco_call(fn, more_args(pool, base, __VA_ARGS__, NULL), pool, &res) == MIECO_OK && mi_node_identical(mi_node_copy(copy, res), res))
  mi_node *m = mi_node_wrap(pool, MI_T_DOUBLE, x, 48), *c = mi_node_wrap(pool, MI_T_INTEGER, counts, 120), *dn = mi_node_new(pool, MI_T_LIST, 2), *dn5 = mi_node_new(pool, MI_T_LIST, 2);
  dn->v.list[0]  = dn5->v.list[0] = strings(pool, 24, ids);
  dn->v.list[1]  = strings(pool, 2, metrics);
  dn5->v.list[1] = strings(pool, 5, features);
  mi_node_set_attr(pool, m, "dim",      integers(pool, 2, dx));
  mi_node_set_attr(pool, m, "dimnames", dn);
  mi_node_set_attr(pool, c, "dim",      integers(pool, 2, dc));
  mi_node_set_attr(pool, c, "dimnames", dn5);
  mi_node *data = mi_node_new(pool, MI_T_LIST, 6), *factor = integers(pool, 24, dose), *res = NULL;
  mi_node_set_attr(pool, factor, "levels", strings(pool, 3, doses));
  mi_node_set_attr(pool, factor, "class",  TEXT("factor"));
  mi_node_set(pool, data, 0, "g",    strings(pool, 24, g));
  mi_node_set(pool, data, 1, "id",   integers(pool, 24, id));
  mi_node_set(pool, data, 2, "day",  mi_node_wrap(pool, MI_T_DOUBLE, day, 24));
  mi_node_set(pool, data, 3, "age",  mi_node_wrap(pool, MI_T_DOUBLE, age, 24));
  mi_node_set(pool, data, 4, "s",    strings(pool, 24, ear));
  mi_node_set(pool, data, 5, "dose", factor);
  mi_node_set_attr(pool, data, "row.names", strings(pool, 24, ids));
  mi_node_set_attr(pool, data, "class",     TEXT("data.frame"));
  mi_node *lm = mi_node_new(pool, MI_T_LIST, 2), *da = mi_node_new(pool, MI_T_LIST, 2), *vp = mi_node_new(pool, MI_T_LIST, 2);
  mi_node_set(pool, lm, 0, "x", m);      mi_node_set(pool, lm, 1, "data", data);
  mi_node_set(pool, da, 0, "counts", c); mi_node_set(pool, da, 1, "data", data);
  mi_node_set(pool, vp, 0, "x", c);      mi_node_set(pool, vp, 1, "data", data);

  // F-tests, and the model's means and pairs at two days.
  double nine[2] = { 0, 9 };
  mi_node *yes = mi_node_logical(pool, 1), *at = mi_node_wrap(pool, MI_T_DOUBLE, nine, 2);
  CHECK(RUN("alpha_lm", lm, "formula", TEXT("~ g * day + age"), "term", TEXT("g"), "pairwise", yes, "at", at));
  static const double f2[6] = { 2, 2.42381106413076, 1.21190553206538, 0.31097815049902172, 17, 0.73681051019555655 };
  static const double m8[6] = { 1.5956678632758488, 0.13898151209017667, 17, 11.481151984017245, 1.3024425040371646, 1.888893222514533 };
  static const double p5[9] = { -0.3029766328463035, 2.0031303098927067, 17, -0.15125158425790672, -4.5292121650880146, 3.9232588993954076, -0.15347572333979007,
                                0.88155759686117541, 1 };
  CHECK(near_row(res, 1, 2, f2, 6) && near_row(mi_node_attr(res, "means"), 7, 3, m8, 6) && near_row(mi_node_attr(res, "pairwise"), 4, 4, p5, 9));
  CHECK(fabs(mi_node_attr(res, "adj_r_squared")->v.d[1] - 0.90724012708280632) < 1e-14 && mi_node_attr(res, "formula")->type == MI_T_FORMULA);
  CHECK(RUN("alpha_lm", lm, "formula", TEXT("~ g * day"), "term", TEXT("g"), "trend", TEXT("day")));
  static const double t2[7] = { 0.062223858615610569, 0.2007375863015769, 18, 0.30997612236967387, -0.35951016075015985, 0.48395787798138101, 0.76013921790684613 };
  CHECK(within_row(mi_node_attr(res, "means"), 1, 2, t2, 7, 1e-10));
  CHECK(RUN("alpha_lm", lm, "formula", TEXT("~ g + day"), "by", TEXT("terms"), "statistic", TEXT("lrt")));
  static const double l3[6] = { 4, -47.241905840926464, 102.48381168185293, 0.0061533910847799689, 1, 0.93747522956570561 };
  CHECK(within_row(res, 2, 2, l3, 6, 1e-10));

  // Random intercepts (Satterthwaite's degrees of freedom) and slopes (Kenward
  // and Roger's).
  CHECK(RUN("alpha_lm", lm, "formula", TEXT("~ g + day + (1 | id)"), "by", TEXT("onedf")));
  static const double i2[7] = { 0.13531327590766754, 0.16866119605451876, 0.80227864543263583, 15.015964070967708, -0.22414626892478831, 0.49477282074012341, 0.43490598396619734 };
  CHECK(within_row(res, 1, 2, i2, 7, 1e-8));
  CHECK(RUN("alpha_lm", lm, "formula", TEXT("~ g + day + (1 | id)"), "term", TEXT("g"), "by", TEXT("joint")));
  static const double j1[6] = { 2, 0.12153071132981778, 0.060765355664908892, 0.56934795327815035, 15.01596407096771, 0.57764644667166731 };
  CHECK(within_row(res, 0, 2, j1, 6, 1e-8));
  CHECK(RUN("alpha_lm", lm, "formula", TEXT("~ g + day + (day | id)"), "term", TEXT("g"), "by", TEXT("joint")));
  static const double k2[6] = { 2, 13.961016709680525, 6.9805083548402624, 69.303093272364023, 13.199536224415848, 9.986917381684399e-08 };
  CHECK(within_row(res, 1, 2, k2, 6, 1e-6) && mi_node_attr(mi_node_attr(res, "random_effects"), "row.names")->n == 6);

  // Features, split; selection; and an ordered term.
  CHECK(RUN("da_lm", da, "formula", TEXT("~ g + age"), "by", TEXT("margin"), "norm", TEXT("percent"), "split", TEXT("s")));
  static const double d12[7] = { 1, 0.0029263111709297712, 0.0029263111709297712, 0.22517040850490255, 8, 0.64781100863813468, 0.64781100863813468 };
  CHECK(near_row(res, 11, 3, d12, 7) && mi_node_attr(res, "row.names")->n == 20);
  CHECK(RUN("da_lm", da, "formula", TEXT("~ 1"), "by", TEXT("terms"), "split", TEXT("s")) && mi_node_attr(res, "row.names")->n == 0);   // No term in any level.
  CHECK(RUN("backward_select", lm, "formula", TEXT("~ g * day + age + (1 | id)")));
  static const double b4[3] = { 2, 0.97021480286635298, 15.022141073460329 };
  CHECK(within_row(res, 3, 3, b4, 3, 1e-8) && mi_node_attr(res, "row.names")->n == 8 && mi_node_is_na(res->v.list[6]->v.d[3]));
  CHECK(strcmp(mi_node_attr(res, "stop")->v.s[1], "no term above alpha") == 0 && strcmp(mi_node_attr(res, "final_formula")->v.list[1]->v.s[0], "~g + day + g:day") == 0);
  CHECK(RUN("alpha_clme", lm, "formula", TEXT("~ dose + age + (1 | id)"), "n_bootstraps", mi_node_integer(pool, 100), "seed", mi_node_integer(pool, 3)));
  static const double c2[2] = { 9.0346961265531931, 0 }, c4[6] = { 0.60378323108384546, 0.60378323108383825, 1.6462119819550725, 0.34599647260796695,
                                                                    -0.074357394005668986, 1.2819238561733599 };
  CHECK(within_row(res, 1, 2, c2, 2, 1e-8) && within_row(mi_node_attr(res, "means"), 3, 2, c4, 6, 1e-8));
  CHECK(mi_node_attr(res, "constraints")->v.list[4]->v.d[0] == 0.13 && mi_node_attr(res, "constraints")->v.list[4]->v.d[1] == 0.32);

  // Variance partitioning: by RDA, with permutations, and by CCA.
  static const char *const both[2] = { "g", "day" };
  mi_node *sets = mi_node_new(pool, MI_T_LIST, 2), *three = mi_node_new(pool, MI_T_LIST, 3);
  mi_node_set(pool, sets, 0, "a", strings(pool, 2, both));
  mi_node_set(pool, sets, 1, "b", TEXT("age"));
  for (size_t k = 0; k < 2; k++) mi_node_set(pool, three, k, k ? "b" : "a", sets->v.list[k]);
  mi_node_set(pool, three, 2, "c", TEXT("s"));
  CHECK(RUN("varpart", vp, "sets", sets, "norm", TEXT("hellinger")));
  static const double v1[3] = { 3, 0.014512667911515606, -0.13565701945224717 }, v3[2] = { 0.029018568806842754, 0.035717941678359177 };
  CHECK(within_row(res, 0, 1, v1, 3, 1e-11) && within_row(res, 2, 2, v3, 2, 1e-11) && strcmp(mi_node_attr(res, "row.names")->v.s[2], "[c]") == 0);
  CHECK(RUN("varpart_hierarchical", vp, "sets", three, "test_permutations", mi_node_integer(pool, 99), "seed", mi_node_integer(pool, 2)));
  static const double h2[6] = { 1, -0.010472059864895522, 0.0081999400731551653, -0.0022721197917403568, 1.3554695369964149, 0.43 };
  CHECK(within_row(res, 1, 1, h2, 6, 1e-10));
  CHECK(RUN("varpart", vp, "sets", sets, "chisquare", yes, "permutations", mi_node_integer(pool, 99), "seed", mi_node_integer(pool, 1)));
  static const double q2[3] = { 1, 0.049442484508283945, -0.0021390588410163947 };
  CHECK(within_row(res, 1, 1, q2, 3, 1e-10) && mi_node_attr(res, "n_perm")->v.i[0] == 99);
  mi_node *ord = NUM(1.5), *one = mi_node_new(pool, MI_T_LIST, 1), *info = mi_node_new(pool, MI_T_LIST, 1);
  mi_node_set(pool, info, 0, "kind", TEXT("ord"));
  mi_node_set_attr(pool, ord, "class",  TEXT("mieco"));
  mi_node_set_attr(pool, ord, "method", TEXT("rda"));
  mi_node_set_attr(pool, ord, "vif",    NUM(2.5));
  mi_node_set_attr(pool, ord, ".mieco", info);
  mi_node_set(pool, one, 0, "ord", ord);
  CHECK(mieco_call("vif", one, pool, &res) == MIECO_OK && res->v.d[0] == 2.5);
  mi_node_set_attr(pool, ord, "method", TEXT("pcoa"));
  CHECK(mieco_call("vif", one, pool, &res) == MIECO_INPUT_ERROR);
  CHECK(strcmp(mieco_error(), "`ord` must be a result of rda(), cca(), dbrda() or capscale(), not of pcoa().") == 0);
#undef TEXT
#undef NUM
#undef RUN

  mi_set_hooks(&others);
  mi_pool_free(copy);
  mi_pool_free(pool);
}


//======================================================
// The ordinations by name (call_ord.c, call_ord_model.c,
// call_ord_pairs.c): of each result, R's too, how many
// finite numbers it holds, its attributes' included, and
// their sum, each times 1 .. 7 in turn.
//======================================================
static void digest (const mi_node *x, double *n, double *sum, double *size) {
  for (size_t k = 0; k < x->n; k++) {
    double v = NAN;
    if (x->type == MI_T_LIST) { digest(x->v.list[k], n, sum, size); continue; }
    if (x->type == MI_T_DOUBLE) v = x->v.d[k];
    if ((x->type == MI_T_INTEGER || x->type == MI_T_LOGICAL) && x->v.i[k] != MI_NODE_NA_INT) v = x->v.i[k];
    if (!mi_isfinite(v)) continue;
    *sum  += v * (1 + fmod(*n, 7));
    *size += fabs(v);
    ++*n;
  }
  for (int a = 0; a < x->n_attr; a++) if (strcmp(x->attr_name[a], ".mieco") != 0 && strcmp(x->attr_name[a], ".figure") != 0) digest(x->attr[a], n, sum, size);
}

static void test_ord (void) {

  // 12 samples of 5 features; their distances; and distances of the features.
  static const int counts[60] = {
    14, 28, 11, 25, 8, 22, 1, 19, 0, 16, 30, 13, 0, 5, 0, 2, 0, 0, 18, 0, 15, 29, 12, 26, 9, 23, 0, 20, 0, 17, 0, 14, 28, 11, 25, 8, 22, 0, 19, 0, 16, 30, 13, 27,
    10, 24, 0, 21, 0, 18, 0, 15, 29, 12, 26, 9, 23, 0, 20, 0 };
  static const int at[5] = { 0, 1, 3, 7, 12 }, dim[2] = { 12, 5 };
  static const char *const two[12] = { "a", "b", "a", "b", "a", "b", "a", "b", "a", "b", "a", "b" };
  static const char *const site[12] = { "e", "e", "e", "e", "e", "e", "n", "n", "n", "n", "n", "n" };
  static const struct { const char *fn, *arg, *value; double n, sum; } CASES[] = {
    { "pca", NULL, NULL, 63, 4064.5639198546978 },
    { "pca", "norm", "hellinger", 63, 86.259601887501375 },
    { "pca", "split", "site", 246, 12093.617830089255 },
    { "ca", NULL, NULL, 74, 83.443774291833989 },
    { "dca", NULL, NULL, 79, 95.85036591658627 },
    { "dpcoa", NULL, NULL, 36, 992.20388213442004 },
    { "rda", NULL, NULL, 69, 7263.6856418433226 },
    { "rda", "formula", "~ two + Condition(num)", 83, 7231.6617155463518 },
    { "rda", "formula", "~ two * num", 92, 5902.6897557066586 },
    { "cca", "formula", "~ two + num", 99, 129.77208697110606 },
    { "cca", "formula", "~ num + Condition(two)", 87, 134.07399104591485 },
    { "cca", "groups", "two", 94, 148.50352312374372 },
    { "dbrda", "groups", "two", 65, 7372.8360780242856 },
    { "dbrda", "formula", "~ poly(num, 2) + two", 75, 6426.2013762430579 },
    { "capscale", "formula", "~ num", 58, 6815.5412141156994 },
    { "capda", NULL, NULL, 99, 657.79305393759319 },
    { "capda", "split", "site", 216, 1737.3350197144646 },
    { "pcoa", "correction", "lingoes", 46, 42916.959913563674 },
    { "pcoa", "correction", "cailliez", 46, 42916.959913563674 },
    { "pcoa", NULL, NULL, 46, 42916.959913563674 },
    { "nmds", NULL, NULL, 32, 269.35645135767811 },
    { "nmds", "ties", "secondary", 32, 254.08959213177474 },
    { "mds", NULL, NULL, 32, 89.017579454830155 },
    { "procrustes", NULL, NULL, 105, 4787.3970403660251 },
    { "procrustes", "split", "site", 226, 6469.1709317961477 },
    { "procrustes_test", NULL, NULL, 132, 438.10305893831168 },
    { "coinertia", NULL, NULL, 221, 1239133.040350666 },
    { "coinertia", "x_method", "ca", 243, 2119.5168464415742 },
    { "coinertia", "x_method", "pca_scaled", 221, 13163.85129372986 },
    { "coinertia", "split", "site", 687, 2700981.4698697799 },
    { "ord_biplot", NULL, NULL, 22, 45.045469874137844 },
    { "ord_biplot", "norm", "percent", 22, 38.669626685425555 },
  };
  mi_hooks_t mine = { .warning = frame_warning, .message = frame_message }, others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&mine);
  mi_pool *pool = mi_pool_new(), *copy = mi_pool_new();
  double   x[60], d[66], t[10], num[12];
  for (int k = 0; k < 60; k++) x[k] = counts[k];
  for (int j = 0, e = 0; j < 12; j++) for (int i = j + 1; i < 12; i++) {
    double s = 0;
    for (int c = 0; c < 5; c++) s += (x[i + 12 * c] - x[j + 12 * c]) * (x[i + 12 * c] - x[j + 12 * c]);
    d[e++] = sqrt(s);
  }
  for (int j = 0, e = 0; j < 5; j++) for (int i = j + 1; i < 5; i++) t[e++] = at[i] - at[j];
  for (int i = 0; i < 12; i++) num[i] = (i * i) % 7;
  mi_node *tab = mi_node_wrap(pool, MI_T_DOUBLE, x, 60), *dm = mi_node_wrap(pool, MI_T_DOUBLE, d, 66), *taxa = mi_node_wrap(pool, MI_T_DOUBLE, t, 10);
  mi_node_set_attr(pool, tab, "dim", integers(pool, 2, dim));
  mi_node_set_attr(pool, dm,   "Size",  mi_node_integer(pool, 12));
  mi_node_set_attr(pool, dm,   "class", mi_node_string(pool, "dist"));
  mi_node_set_attr(pool, taxa, "Size",  mi_node_integer(pool, 5));
  mi_node_set_attr(pool, taxa, "class", mi_node_string(pool, "dist"));
  mi_node *data = mi_node_new(pool, MI_T_LIST, 3), *none = mi_node_new(pool, MI_T_LIST, 0), *res = NULL, *ord = NULL;
  mi_node_set(pool, data, 0, "two",  strings(pool, 12, two));
  mi_node_set(pool, data, 1, "site", strings(pool, 12, site));
  mi_node_set(pool, data, 2, "num",  mi_node_wrap(pool, MI_T_DOUBLE, num, 12));
  mi_node_set_attr(pool, data, "class", mi_node_string(pool, "data.frame"));
  mi_node *all[] = { tab, dm, taxa, data, tab, dm, dm, tab, mi_node_integer(pool, 19), mi_node_integer(pool, 2) };
  static const char *const NAMES[] = { "counts", "dm", "taxa_dm", "data", "x", "y", "ord", "target", "permutations", "n_starts" };

  for (size_t c = 0; c < sizeof(CASES) / sizeof(CASES[0]); c++) {
    // Those of these arguments that the function has, and the case's own.
    const char     *fn    = CASES[c].fn;
    mi_node        *args  = more_args(pool, none, "name", mi_node_string(pool, fn), NULL);
    double          n = 0, sum = 0, size = 0;
    CHECK(mieco_call(".args", args, pool, &res) == MIECO_OK);
    const mi_node  *table = mi_node_get(res, "name");
    args = none;
    for (int k = 0; k < 10; k++) for (size_t a = 0; a < table->n; a++)
      if (strcmp(table->v.s[a], NAMES[k]) == 0) args = more_args(pool, args, NAMES[k], k == 6 && strcmp(fn, "ord_biplot") == 0 ? ord : all[k], NULL);
    if (CASES[c].arg) args = more_args(pool, args, CASES[c].arg, mi_node_string(pool, CASES[c].value), NULL);
    if (strcmp(fn, "capda") == 0) args = more_args(pool, args, "groups", mi_node_string(pool, "two"), NULL);
    CHECK(mieco_call(fn, args, pool, &res) == MIECO_OK);
    if (strcmp(fn, "pcoa") == 0) ord = res;
    digest(res, &n, &sum, &size);
    CHECK(mi_node_identical(mi_node_copy(copy, res), res));
    if (n != CASES[c].n || !(fabs(sum - CASES[c].sum) <= 1e-9 * size)) {
      n_fail++;
      fprintf(stderr, "FAILED %s(%s): %g numbers, sum %.17g; not %g, %.17g (sizes add up to %g)\n", fn, CASES[c].arg ? CASES[c].value : "", n, sum, CASES[c].n, CASES[c].sum, size);
    }
  }
  CHECK(mieco_call("rda", more_args(pool, none, "counts", tab, "groups", mi_node_string(pool, "two"), NULL), pool, &res) == MIECO_INPUT_ERROR);
  CHECK(mieco_call("coinertia", more_args(pool, none, "x", tab, "y", dm, "y_method", mi_node_string(pool, "ca"), NULL), pool, &res) == MIECO_INPUT_ERROR);
  CHECK(strcmp(mieco_error(), "`y` is a distance matrix, so `y_method` must be 'pcoa' (or NULL).") == 0);

  mi_set_hooks(&others);
  mi_pool_free(copy);
  mi_pool_free(pool);
}


//======================================================
// deseq2_filter()'s choice of a threshold where some of
// them have no rejections, or none is near the fit's peak:
// p-values in a band of the means' ranks, and R's results
// (which are DESeq2's: tests/full/build/test-deseq2.r).
//======================================================
static void test_deseq2_filter_inner (void) {
  static const struct { int from, k, at; double top, threshold, sum; } T[] = {
    { 99, 21, 0, 0.02, 1, 165.1 }, { 139, 29, 14, 0.02, 55.014285714285712, 107.3 } };
  for (int t = 0; t < 2; t++) {
    double p[200], m[200], padj[200], theta[DESEQ2_THETAS], rej[DESEQ2_THETAS], cut, sum = 0;
    int    at;
    for (int f = 0; f < 200; f++) { m[f] = f + 1; p[f] = 0.9; }
    for (int i = 0; i < T[t].k; i++) p[T[t].from + i] = T[t].top * (i + 1) / T[t].k;
    deseq2_filter(p, m, 200, 0.1, MI_PADJ_BH, padj, &cut, theta, rej, &at);
    for (int f = 0; f < 200; f++) if (!mi_isnan(padj[f])) sum += padj[f];
    CHECK(at == T[t].at && fabs(cut - T[t].threshold) < 1e-12 && fabs(sum - T[t].sum) < 1e-9);
  }
}

static void test_deseq2_filter (void) {
  if (MI_GUARD()) test_deseq2_filter_inner();
  CHECK(mi_end() == MI_OK);
}


//======================================================
// The models of counts by name (call_deseq2.c,
// call_edger.c, ...), as test_ord(): digest() of each
// result, and R's. The arguments: "name=value;...".
//======================================================
static void test_da_models (void) {
  static const struct { const char *fn, *args; double n, sum; } CASES[] = {
    { "deseq2", "", 233, 2836.8186423116872 },
    { "deseq2", "shrink=apeglm;min_replicates=3;formula=~ num + two", 388, 14511.185145543042 },
    { "deseq2", "norm=iterate;fit_type=mean", 233, 2719.4354131601294 },
    { "deseq2", "norm=gmpr;split=site", 571, 26863.163889120977 },
    { "deseq2", "lfc_threshold=0.5;alternative=greater", 233, 2833.412036487885 },
    { "deseq2_lrt", "formula=~ two * num", 274, 5954.8560563134088 },
    { "deseq2_lrt", "formula=~ two + num;reduced=~ num;shrink=apeglm;independent_filter=FALSE", 277, 5810.4511039225472 },
    { "edger", "", 200, 35077.460535969753 },
    { "edger", "robust=TRUE;filter=FALSE;formula=~ two * num", 465, 64704.965330810723 },
    { "edger", "abundance_trend=FALSE;split=site;norm=rle_poscounts", 478, 97350.366354553073 },
    { "edger_lrt", "formula=~ num + two", 269, 30994.637497015312 },
    { "edger_lrt", "filter=FALSE;split=site;p_adjust=holm", 465, 35898.014909076221 },
    { "edger_exact", "", 129, 29169.00846610366 },
    { "edger_exact", "norm=none;filter=FALSE;p_adjust=hommel", 159, 61461.905457023888 },
    { "limma", "", 284, 3408.7467434722762 },
    { "limma", "trend=TRUE;norm=clr;formula=~ two + num", 432, 5404.3659663927365 },
    { "limma", "zeros=mult;split=site", 760, 11618.68019636614 },
    { "limma_voom", "", 315, 29761.584803957623 },
    { "limma_voom", "span=0.6;filter=FALSE;formula=~ two * num", 661, 42193.281252400106 },
    { "metagenomeseq", "", 157, 7223.311950445499 },
    { "metagenomeseq", "shrink_positive=FALSE;shrink_zero=TRUE;norm=tmm;split=site", 445, 18993.014380583681 },
    { "metagenomeseq_zig", "formula=~ two + num", 341, 72800.32264779156 },
    { "metagenomeseq_zig", "css_offset=FALSE;df_method=default;split=site", 525, 52626.195239259978 },
    { "corncob", "", 233, 44250.087039237435 },
    { "corncob", "variability=TRUE;lrt=TRUE;formula=~ two + num", 468, 46006.194925723838 },
    { "corncob", "n_draws=5;seed=3;phi_formula=~ 1", 209, 75812.498328304107 },
    { "linda", "", 214, 1561.7252684049331 },
    { "linda", "formula=~ two + num;zero_handling=imputation;corr_cut=0.5", 388, 3077.5783526451869 },
    { "linda", "formula=~ two + (1 | three);split=site", 532, 3687.8476896732327 },
    { "maaslin2", "formula=~ two * num", 385, 8073.2711193142004 },
    { "maaslin2", "formula=~ two + (1 | three);norm=clr;transform=none", 174, 2434.3884230820795 },
    { "maaslin3", "formula=~ num + two;n_draws=20", 459, 3389.355768889543 },
    { "maaslin3", "formula=~ two + (1 | three);n_draws=20", 239, 1458.883327528381 },
    { "maaslin3", "n_draws=20;split=site;warn_prevalence=FALSE", 792, 4483.9689282744876 },
    { "fastancom", "", 175, 1126.6032672621345 },
    { "fastancom", "formula=~ num + two;term=two;zeros=mult;split=site", 485, 1952.1529523178392 },
    { "ancom", "", 42, 488.81 },
    { "ancom", "sig_test=kruskal;pseudocount=0.5;split=site", 176, 2056.0299999999997 },
    { "ancombc", "", 347, 2830.2049363947285 },
    { "ancombc", "formula=~ two + num;sensitivity=TRUE;split=site", 3901, 40002.116109629082 },
    { "ancombc2", "groups=three", 2338, 20871.702946911253 },
    { "ancombc2", "formula=~ num + two;sensitivity=0.5;var_quantile=0;p_adjust=holm", 1206, 10231.601988047707 },
    { "ancombc2", "formula=~ near;pseudocount=0", 1557, -274620.94894333021 },   // Fits of ill-conditioned columns.
    { "ancombc_global", "fit=ancombc", 61, 614.53114850821726 },
    { "ancombc_pairwise", "fit=ancombc2", 302, 3152.3508070502821 },
    { "ancombc_dunnett", "fit=ancombc2;n_bootstraps=20", 205, 1622.905485301432 },
    { "ancombc_trend", "fit=ancombc;n_bootstraps=20;seed=4", 104, 731.95273719877889 },
    { "structural_zeros", "groups=three;neg_lb=TRUE", 38, 93 },
    { "lefse", "lda_threshold=1;min_subgroup=2", 87, 11855953.747503584 },
    { "lefse", "groups=three;alpha=0.5;wilcoxon_alpha=0.3;min_subgroup=2;subgroups=two;lda_threshold=0", 106, 15639550.803162621 },
    { "lefse", "split=site;wilcoxon=FALSE;alpha=0.5", 332, 26426142.462024786 },
  };
  enum { N = 16, D = 12 };
  static const int dim[2] = { N, D }, by[4] = { 1, 3, 20, 2 };
  mi_hooks_t mine = { .warning = frame_warning, .message = frame_message }, others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&mine);
  mi_pool    *pool = mi_pool_new(), *copy = mi_pool_new();
  double      x[N * D], num[N], near[N];
  const char *two[N], *site[N], *three[N], *const of[3] = { "p", "q", "r" };
  for (int k = 0; k < N * D; k++) {
    int v = (k + 1) * 7919 % 61 * by[k / N % 4];
    x[k] = k == 3 + 2 * N ? 9000 : v % 5 == 0 || (k >= 5 * N && k < 5 * N + 8) ? 0 : v;
  }
  for (int i = 0; i < N; i++) { two[i] = i % 2 ? "b" : "a"; site[i] = i < 8 ? "e" : "n"; num[i] = (i * i) % 7; near[i] = i < 8 ? i : 1000 + 0.01 * (i % 4); three[i] = of[i % 3]; }
  mi_node *tab = mi_node_wrap(pool, MI_T_DOUBLE, x, N * D), *data = mi_node_new(pool, MI_T_LIST, 5), *none = mi_node_new(pool, MI_T_LIST, 0), *res = NULL;
  mi_node_set_attr(pool, tab, "dim", integers(pool, 2, dim));
  mi_node_set(pool, data, 0, "two",  strings(pool, N, two));
  mi_node_set(pool, data, 1, "site", strings(pool, N, site));
  mi_node_set(pool, data, 2, "num",  mi_node_wrap(pool, MI_T_DOUBLE, num, N));
  mi_node_set(pool, data, 3, "three", strings(pool, N, three));
  mi_node_set(pool, data, 4, "near", mi_node_wrap(pool, MI_T_DOUBLE, near, N));
  mi_node_set_attr(pool, data, "class", mi_node_string(pool, "data.frame"));

  for (size_t c = 0; c < sizeof(CASES) / sizeof(CASES[0]); c++) {
    const char *fn = CASES[c].fn;
    mi_node    *args = more_args(pool, none, "counts", tab, "data", data, NULL);
    double      n = 0, sum = 0, size = 0;
    char        text[256], *end;
    snprintf(text, sizeof(text), "%s", CASES[c].args);
    if (!strstr(text, ";formula=") && strncmp(text, "formula=", 8) != 0 && !strstr(text, "groups=three") && !strstr(text, "fit=")) args = more_args(pool, args, "groups", mi_node_string(pool, "two"), NULL);
    for (char *a = strtok(text, ";"); a; a = strtok(NULL, ";")) {
      char    *v = strchr(a, '=');
      *v++ = '\0';
      double   d = strtod(v, &end);
      mi_node *x = strcmp(v, "TRUE") == 0 || strcmp(v, "FALSE") == 0 ? mi_node_logical(pool, *v == 'T') : *end ? mi_node_string(pool, v) : mi_node_double(pool, d);
      // (The fit that a post-hoc test takes, by the function's name.)
      if (strcmp(a, "fit") == 0) {
        CHECK(mieco_call(v, more_args(pool, args, "groups", mi_node_string(pool, "three"), NULL), pool, &x) == MIECO_OK);
        args = none;
      }
      args = more_args(pool, args, a, x, NULL);
    }
    int status = mieco_call(fn, args, pool, &res);
    if (status == MIECO_OK) {
      digest(res, &n, &sum, &size);
      CHECK(mi_node_identical(mi_node_copy(copy, res), res));
    }
    if (n != CASES[c].n || !(fabs(sum - CASES[c].sum) <= 1e-9 * size)) {
      n_fail++;
      fprintf(stderr, "FAILED %s(%s): %g numbers, sum %.17g; not %g, %.17g (sizes add up to %g)%s\n", fn, CASES[c].args, n, sum, CASES[c].n, CASES[c].sum, size,
              status == MIECO_OK ? "" : mieco_error());
    }
  }
  mi_set_hooks(&others);
  mi_pool_free(copy);
  mi_pool_free(pool);
}


//======================================================
// Models with a random intercept at the edge of what can
// be fitted: the estimate is the lowest of the criterion's
// minima, or there is none, on every platform.
//======================================================
static double intercept_fit (const double *y, const double *x, const int *grp, int n, int p, int J, int reml, double *coef, double *se, double *df) {
  double       X[32], vc[9], sigma, dev;
  lmm_design_t d;
  for (int i = 0; i < n; i++) { X[i] = 1; for (int k = 1; k < p; k++) X[i + n * k] = x[i + n * (k - 1)]; }
  lmm_design_init(&d, X, grp, n, p, J);
  double t = lmm_fit_crit(&d, y, -1, reml, (double *) mi_alloc(lmm_doubles(n, p, J), sizeof(double)), coef, vc, df, &sigma, &dev, NULL, NULL, NULL);
  for (int k = 0; k < p; k++) se[k] = sqrt(vc[k + p * k]);
  return t;
}

static void test_intercepts_inner (void) {

  double coef[3], se[3], df[3];

  // Two minima, at 0 and inside, which is lower. (lme4 2.1.0 is within 1e-6.)
  static const int    g1[8] = { 0, 0, 0, 1, 1, 2, 2, 3 };
  static const double x1[8] = { 0, 1, 0, 1, 0, 1, 0, 1 }, y1[8] = { 10, 15, 16, 10, 14, 13, 7, 27 };
  CHECK(fabs(intercept_fit(y1, x1, g1, 8, 2, 4, 1, coef, se, df) - 1.3471833138937876) < 1e-12);
  CHECK(fabs(coef[1] - 2.5856989890376156) < 1e-11 && fabs(se[1] - 3.0986230232850995) < 1e-11 && fabs(df[1] - 2.2522696530544457) < 1e-10);

  // Nothing left within groups: a fit; the boundary; and a residual variance of 0.
  static const int    g2[6] = { 0, 0, 1, 2, 3, 4 };
  static const double x2[6] = { 0, 1, 0, 1, 1, 0 }, y2[3][6] = { { 13, 6, 10, 27, 16, 19 }, { 23, 11, 13, 27, 26, 17 }, { 4, 2, 26, 25, 14, 27 } };
  CHECK(fabs(intercept_fit(y2[0], x2, g2, 6, 2, 5, 1, coef, se, df) - 0.56763758715872659) < 1e-12);
  CHECK(fabs(coef[1] - 1.4281184863921526) < 1e-11 && fabs(se[1] - 6.277974622718328) < 1e-11 && fabs(df[1] - 2.4275341998975173) < 1e-10);
  CHECK(intercept_fit(y2[1], x2, g2, 6, 2, 5, 1, coef, se, df) == 0);
  CHECK(mi_isnan(intercept_fit(y2[2], x2, g2, 6, 2, 5, 1, coef, se, df)) && mi_isnan(coef[0]));
  CHECK(mi_isnan(intercept_fit(y2[0], x2, g2, 6, 2, 5, 0, coef, se, df)));   // (By maximum likelihood, always.)

  // Every value fits as well: two subjects, one in each group; and by REML alone.
  static const int    g3[5] = { 0, 0, 0, 1, 1 };
  static const double x3[5] = { 0, 0, 0, 1, 1 };
  CHECK(mi_isnan(intercept_fit(y1, x3, g3, 5, 2, 2, 1, coef, se, df)));
  CHECK(intercept_fit(y1, x3, g3, 5, 2, 2, 0, coef, se, df) == 0);
  // Four samples and three coefficients, of three subjects.
  static const int    g4[4] = { 0, 0, 1, 2 };
  static const double x4[8] = { 0, 1, 1, 0, 0.3, -1, 0.5, 2 };
  CHECK(mi_isnan(intercept_fit(y1, x4, g4, 4, 3, 3, 1, coef, se, df)));
  // No difference within any subject.
  static const double y5[8] = { 3, 3, 3, 5, 5, 4, 4, 9 };
  CHECK(mi_isnan(intercept_fit(y5, x1, g1, 8, 2, 4, 1, coef, se, df)));

  // The logistic model of presence, of 16 samples of 8 subjects, by feature: with
  // minima at theta = 0, 1.8 and 10.1, which is the lowest (glmer() 2.1.0 from
  // theta = 10 is within 1e-5 of it); in every sample of a group and in no other;
  // in every sample of one and some of the other; and in as many of each.
  static const char *const SEEN[4] = { "0001010100011010", "0101010110101010", "0101110110101011", "1100001111000011" };
  int          pos[5] = { 0 }, sam[64], grp[16], status[4], warn[4], nz = 0;
  double       vals[64], X[32], b[8], s[8], dof[8], xsd[8], n_obs[4], mean[4], rsd[4], theta[4];
  da_table_t   tab = { 16, 4, pos, sam, vals, NULL };
  for (int f = 0; f < 4; f++) {
    for (int i = 0; i < 16; i++) if (SEEN[f][i] == '1') { sam[nz] = i; vals[nz++] = 1 + i % 3; }
    pos[f + 1] = nz;
  }
  for (int i = 0; i < 16; i++) { grp[i] = i % 8 + 1; X[i] = 1; X[i + 16] = (i + i / 8) % 2; }
  maaslin3_fit(&tab, 0, 0, X, 2, 1, grp, NULL, 0, 1 / 32.0, 2, b, s, dof, xsd, status, warn, n_obs, mean, rsd, theta);
  CHECK(status[0] == 0 && fabs(theta[0] - 10.103557843266007) < 1e-9 && fabs(b[4] - 13.532752038776522) < 1e-9 && fabs(s[4] - 6.2593212222373724) < 1e-8);
  CHECK(status[1] == 9 && status[2] == 9 && mi_isnan(b[5]) && mi_isnan(s[6]));   // (No finite estimate.)
  CHECK(status[3] == 0 && fabs(b[7]) < 1e-14 && fabs(s[7] - 1.8300062563191708) < 1e-9);
}

// edger()'s common dispersion and limma()'s prior degrees of freedom are the
// maxima, near where a search by values stops (as edgeR's and limma's do).
static void test_maxima_inner (void) {

  enum { G = 40, N = 12 };
  double Y[G * N], X[N * 3], off[N], y[N], x[G], df1[G], scale[2], df2[2], phi[2], sum[2], ll[2];
  for (int k = 0; k < G * N; k++) Y[k] = (k * 7919 + 13) % 101 * (1 + k % 5);
  for (int i = 0; i < N; i++) { X[i] = 1; X[i + N] = i % 2; X[i + 2 * N] = (i * i) % 7; off[i] = log(1000.0 + 37 * i); }
  egl_design_t d;
  egl_design_init(&d, X, N, 3);
  double *work = (double *) mi_alloc(egl_work_doubles(N, 3), sizeof(double));
  for (int g = 0; g < G; g++) { x[g] = 0.1 + (g * 31 % 17) * (g * 31 % 17) / 60.0; df1[g] = 3 + g % 4; }
  for (int k = 0; k < 2; k++) {
    int was = eb_as_reference(k);
    phi[k]  = egl_common_disp(&d, G, Y, off, 1 + k);
    eb_fit_fdist_unequal_df1(G, x, df1, NULL, NULL, &scale[k], &df2[k]);
    eb_as_reference(was);
    mi_sum_t s = { 0, 0 };
    for (int g = 0; g < G; g++) {
      for (int i = 0; i < N; i++) y[i] = Y[g + G * i];
      mi_sum_add(&s, egl_apl(&d, y, off, phi[k], work));
    }
    sum[k] = mi_sum_get(s);
    ll[k]  = 0;
    for (int g = 0; g < G; g++) ll[k] += mi_df(x[g] / scale[k], df1[g], df2[k], 1) - log(scale[k]);
  }
  CHECK(fabs(phi[0] - 0.63810809398235879) < 1e-12 && fabs(phi[1] / phi[0] - 1) < 1e-4 && phi[0] != phi[1] && sum[0] >= sum[1] - 1e-11);
  CHECK(fabs(df2[0] - 3.2317725236862991) < 1e-9 && fabs(df2[1] / df2[0] - 1) < 1e-2 && df2[0] != df2[1] && ll[0] >= ll[1] - 1e-12);
}

static void test_intercepts (void) {
  if (MI_GUARD()) test_intercepts_inner();
  CHECK(mi_end() == MI_OK);
  if (MI_GUARD()) test_maxima_inner();
  CHECK(mi_end() == MI_OK);
}


//======================================================
// Log ratios of sets of features, and zeros
// (call_ratios.c), as test_ord(): R's digests.
//======================================================
static void test_ratios (void) {
  static const struct { const char *fn, *clust; double pc, n, sum; } CASES[] = {
    { "log_ratio", NULL, -1, 7, -16.301819325763226 }, { "log_ratio", NULL, 1.5, 7, -7.8779210981926049 }, { "balance", NULL, -1, 7, -0.64942333093022508 },
    { "variation_array", NULL, -1, 30, 284.22026670927664 }, { "variation_array", "average", 1, 35, 280.38373084125641 }, { "zero_pattern", NULL, 0, 39, 190 } };
  static const char *const features[5] = { "a", "b", "c", "d", "e" }, *const samples[6] = { "s1", "s2", "s3", "s4", "s5", "s6" }, *const top[1] = { "b" }, *const low[2] = { "d", "a" };
  static const int  counts[30] = { 14, 0, 11, 25, 8, 22, 1, 19, 0, 16, 30, 13, 0, 0, 0, 2, 0, 9, 18, 0, 15, 29, 12, 26, 9, 23, 0, 20, 7, 17 }, dim[2] = { 6, 5 };
  mi_hooks_t mine = { .warning = frame_warning, .message = frame_message }, others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&mine);
  mi_pool *pool = mi_pool_new(), *copy = mi_pool_new();
  mi_node *tab = integers(pool, 30, counts), *dn = mi_node_new(pool, MI_T_LIST, 2), *none = mi_node_new(pool, MI_T_LIST, 0), *res = NULL;
  dn->v.list[0] = strings(pool, 6, samples);
  dn->v.list[1] = strings(pool, 5, features);
  mi_node_set_attr(pool, tab, "dim",      integers(pool, 2, dim));
  mi_node_set_attr(pool, tab, "dimnames", dn);
  for (size_t c = 0; c < sizeof(CASES) / sizeof(CASES[0]); c++) {
    const char *fn   = CASES[c].fn;
    mi_node    *args = more_args(pool, none, "counts", tab, NULL);
    double      n = 0, sum = 0, size = 0;
    if (strcmp(fn, "log_ratio") == 0 || strcmp(fn, "balance") == 0) args = more_args(pool, args, "numerator", strings(pool, 1, top), "denominator", strings(pool, 2, low), NULL);
    if (CASES[c].pc > 0) args = more_args(pool, args, "pseudocount", mi_node_double(pool, CASES[c].pc), NULL);
    if (CASES[c].clust)  args = more_args(pool, args, "clust", mi_node_string(pool, CASES[c].clust), NULL);
    CHECK(mieco_call(fn, args, pool, &res) == MIECO_OK);
    digest(res, &n, &sum, &size);
    CHECK(mi_node_identical(mi_node_copy(copy, res), res));
    if (n != CASES[c].n || !(fabs(sum - CASES[c].sum) <= 1e-12 * size)) {
      n_fail++;
      fprintf(stderr, "FAILED %s, case %d: %g numbers, sum %.17g; not %g, %.17g\n", fn, (int) c, n, sum, CASES[c].n, CASES[c].sum);
    }
  }
  // The features at the ends of a ranking; equal ones in their order.
  double   v[6] = { 1, -2, NAN, 5, -2, 1 };
  mi_node *x = mi_node_wrap(pool, MI_T_DOUBLE, v, 6);
  mi_node_set_attr(pool, x, "names", strings(pool, 6, samples));
  CHECK(mieco_call("log_ratio_features", more_args(pool, none, "x", x, "n", mi_node_integer(pool, 2), NULL), pool, &res) == MIECO_OK);
  CHECK(strcmp(mi_node_get(res, "numerator")->v.s[0], "s4") == 0 && strcmp(mi_node_get(res, "numerator")->v.s[1], "s6") == 0);
  CHECK(strcmp(mi_node_get(res, "denominator")->v.s[0], "s2") == 0 && strcmp(mi_node_get(res, "denominator")->v.s[1], "s5") == 0);
  CHECK(mieco_call("balance", more_args(pool, none, "counts", tab, "numerator", strings(pool, 2, low), "denominator", strings(pool, 1, low), NULL), pool, &res) == MIECO_INPUT_ERROR);
  CHECK(strcmp(mieco_error(), "`numerator` and `denominator` must not share features, but they share 1 feature: 'd'.") == 0);
  mi_set_hooks(&others);
  mi_pool_free(copy);
  mi_pool_free(pool);
}


//======================================================
// Draws whose order or stream was settled late, and the
// type 7 quantile in its two steps. Values from R's
// package on x86-64 (gcc).
//======================================================
static void test_decided_inner (void) {

  // Dunnett's bootstrap: a normal, then a gamma, for each t statistic.
  const double W[6] = { 0.5, 1.5, 2.5,  1, 0.2, 3 }, dof[3] = { 3.5, 8, 20 };
  int exceed[3];
  for (int n_thr = 1; n_thr <= 2; n_thr++) {
    ancombc_dunnett(W, dof, 3, 2, 200, 7, NULL, n_thr, exceed);
    CHECK(exceed[0] == 116 && exceed[1] == 60 && exceed[2] == 4);
  }

  // secom_dcor()'s permutations of pair 1 with seed 3.
  const int want[12] = { 4, 5, 2, 3, 1, 6,  6, 2, 5, 4, 3, 1 };
  int p[12];
  secom_perms(6, 2, 3, 1, p);
  CHECK(memcmp(p, want, sizeof want) == 0);

  // Quantiles of values that aren't written out are those of the values.
  double x[9] = { -3, -1.5, 0, 0, 0, 0, 0.1, 0.7, 4 }, h;
  for (int n = 1; n <= 9; n++)
    for (int j = 0; j <= 40; j++) {
      int    k = mi_quantile_place(n, j / 40.0, &h);
      double q = mi_quantile_sorted(x, n, j / 40.0);
      CHECK(k >= 0 && k < n && h >= 0 && h < 1 && (h == 0 || k + 1 < n));
      CHECK(q == (h == 0 ? x[k] : mi_quantile_between(x[k], x[k + 1], h)));
    }
  CHECK(mi_quantile_sorted(x, 9, 0) == -3 && mi_quantile_sorted(x, 9, 1) == 4 && mi_quantile_sorted(x, 9, 0.75) == 0.1);

  const double y[5] = { 1, 2, 4, 8, 16 };
  double bw, mode = mgs_density_mode(y, 5, &bw);
  CHECK(fabs(mode - 2.7397860066072699) < 1e-13 && fabs(bw - 2.9207538685519072) < 1e-13);
}

static void test_decided (void) {
  if (MI_GUARD()) test_decided_inner();
  CHECK(mi_end() == MI_OK);
}


//======================================================
// The functions that return a table, against R's values
// (sprintf("%.17g"), R 4.3.3): row `row` of each, dense
// and, where the table is the input's class, sparse.
//======================================================

// The values of row `row` (from 0) of a table, of a matrix or of a dgCMatrix.
static int near_cells (const mi_node *x, int row, const double *want, int p) {
  const mi_node *dim = mi_node_attr(x, "dim"), *i = mi_node_get(x, "i"), *q = mi_node_get(x, "p"), *v = mi_node_get(x, "x");
  if (dim ? dim->v.i[1] != p : !q || q->n != (size_t) p + 1) return 0;
  for (int j = 0; j < p; j++) {
    double got = 0;
    if (dim) got = x->type == MI_T_INTEGER ? x->v.i[row + j * dim->v.i[0]] : x->v.d[row + j * dim->v.i[0]];
    else for (int e = q->v.i[j]; e < q->v.i[j + 1]; e++) if (i->v.i[e] == row) got = v->v.d[e];
    if (!(fabs(got - want[j]) <= 1e-13 * (fabs(want[j]) > 1 ? fabs(want[j]) : 1))) return 0;
  }
  return 1;
}

static void test_tables (void) {

  static const int counts[60] = {
    14, 28, 11, 25, 8, 22, 0, 19, 0, 16, 30, 13, 0, 0, 0, 0, 0, 0, 18, 0, 15, 29, 12, 26, 9, 23, 0, 20, 0, 17, 0, 14, 28, 11, 25, 8, 22, 0, 19, 0, 16, 30, 13, 27,
    10, 24, 0, 21, 0, 18, 0, 15, 29, 12, 26, 9, 23, 0, 20, 0 };
  static const char *const ids[12] = { "S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8", "S9", "S10", "S11", "S12" }, *const names[5] = { "f1", "f2", "f3", "f4", "f5" };
  static const char *const two[12] = { "skin", "gut", "skin", "gut", "skin", "gut", "skin", "gut", "skin", "gut", "skin", "gut" }, *const part[5] = { "b", "a", NULL, "b", "a" };
  static const char *const tips[5] = { "f1", "f2", "f5", "f3", "f4" }, *const inner[4] = { "D", "B", "A", "C" };
  static const int    dim[2] = { 12, 5 }, edim[2] = { 8, 2 }, edge[16] = { 6, 7, 8, 8, 7, 6, 9, 9, 7, 8, 1, 2, 3, 9, 4, 5 };
  static const double len[8] = { 1, 0.5, 1, 2, 3, 0.5, 1, 2 };

  mi_hooks_t mine = { .warning = frame_warning, .message = frame_message }, others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&mine);
  mi_pool *pool = mi_pool_new(), *copy = mi_pool_new();
  mi_node *m = mi_node_wrap(pool, MI_T_INTEGER, counts, 60), *dn = mi_node_new(pool, MI_T_LIST, 2), *sp = mi_node_new(pool, MI_T_LIST, 5);
  dn->v.list[0] = strings(pool, 12, ids);
  dn->v.list[1] = strings(pool, 5, names);
  mi_node_set_attr(pool, m, "dim",      integers(pool, 2, dim));
  mi_node_set_attr(pool, m, "dimnames", dn);

  // The same by compressed columns.
  int     n = 0;
  mi_node *i = mi_node_new(pool, MI_T_INTEGER, 60), *q = mi_node_new(pool, MI_T_INTEGER, 6), *x = mi_node_new(pool, MI_T_DOUBLE, 60);
  for (int j = 0; j < 5; j++) {
    for (int r = 0; r < 12; r++) if (counts[r + 12 * j]) { i->v.i[n] = r; x->v.d[n++] = counts[r + 12 * j]; }
    q->v.i[j + 1] = n;
  }
  i->n = x->n = (size_t) n;
  mi_node_set(pool, sp, 0, "i", i);
  mi_node_set(pool, sp, 1, "p", q);
  mi_node_set(pool, sp, 2, "x", x);
  mi_node_set(pool, sp, 3, "Dim", integers(pool, 2, dim));
  mi_node_set(pool, sp, 4, "Dimnames", dn);
  mi_node_set_attr(pool, sp, "class", mi_node_string(pool, "dgCMatrix"));

  mi_node *load = mi_node_new(pool, MI_T_DOUBLE, 12), *tree = mi_node_new(pool, MI_T_LIST, 5), *e = integers(pool, 16, edge);
  for (int k = 0; k < 12; k++) load->v.d[k] = 100 * (k + 1);
  mi_node_set_attr(pool, e, "dim", integers(pool, 2, edim));
  mi_node_set(pool, tree, 0, "edge",        e);
  mi_node_set(pool, tree, 1, "edge.length", mi_node_wrap(pool, MI_T_DOUBLE, len, 8));
  mi_node_set(pool, tree, 2, "Nnode",       mi_node_integer(pool, 4));
  mi_node_set(pool, tree, 3, "tip.label",   strings(pool, 5, tips));
  mi_node_set(pool, tree, 4, "node.label",  strings(pool, 4, inner));
  mi_node_set_attr(pool, tree, "class", mi_node_string(pool, "phylo"));

#define TEXT(s) mi_node_string(pool, s)
#define NUM(v)  mi_node_double(pool, v)
  for (int form = 0; form < 2; form++) {
    mi_node *base = mi_node_new(pool, MI_T_LIST, 1), *res = NULL;
    mi_node_set(pool, base, 0, "counts", form ? sp : m);
#define SAME(fn, row, p, args, ...) do { static const double want[] = { __VA_ARGS__ }; \
    CHECK(mieco_call(fn, more_args args, pool, &res) == MIECO_OK && near_cells(res, row, want, p)); \
    CHECK(res && mi_node_identical(mi_node_copy(copy, res), res)); } while (0)

    SAME("normalize", 2, 5, (pool, base, "norm", TEXT("tmm"), NULL), 235584.87916520951, 0, 0, 406919.33673990733, 0);
    SAME("normalize", 2, 5, (pool, base, "norm", TEXT("clr"), NULL), 0.70756470102400337, -0.61419113895831612, -0.61419113895831612, 1.135008715850943, -0.61419113895831612);
    SAME("rarefy",    2, 5, (pool, base, "depth", NUM(30), "seed", NUM(7), NULL), 11, 0, 0, 19, 0);
    CHECK(mieco_call("rarefy", more_args(pool, base, "depth", NUM(30), "seed", NUM(7), "times", NUM(2), NULL), pool, &res) == MIECO_OK && res->n == 2);
    static const double again[5] = { 12, 0, 7, 0, 11 };
    CHECK(near_cells(res->v.list[1], 3, again, 5));
    SAME("qmp_rarefy", 11, 5, (pool, base, "load", load, "seed", NUM(5), NULL), 229.41176470588235, 458.8235294117647, 141.1764705882353, 370.58823529411768, 0);
    CHECK(mi_node_attr(res, "target")->v.i[11] == 68 && mi_node_get(mi_node_attr(res, ".mieco"), "norm")->n == 2);
    SAME("count_rollup", 7, 3, (pool, base, "feature_groups", strings(pool, 5, part), NULL), 9, 46, 14);
    SAME("filter_features", 6, 5, (pool, base, "detection", NUM(0.2), "prevalence", NUM(0.5), "other", mi_node_logical(pool, 1), NULL), 0, 0, 13, 26, 18);
    CHECK(is_string(mi_node_attr(res, "rule"), ">= 20% of the sample in >= 50% of samples (6 of 12)"));
    SAME("percentile_norm", 8, 5, (pool, base, "groups", strings(pool, 12, two), "control", TEXT("gut"), "min_controls", NUM(3), "seed", NUM(2), NULL),
         0, 66.666666666666671, 100, 33.333333333333336, 100);
    SAME("alr",   1, 4, (pool, base, "denominator", TEXT("f3"), NULL), 0.16989903679539742, -1.9095425048844386, -1.9095425048844386, -0.20479441264601306);
    SAME("ilr",   1, 4, (pool, base, "margin", NUM(1), NULL), 1.470387215202821, -0.7102064718639769, 1.1515205065385032, -0.63280909857528989);
    SAME("philr", 1, 4, (pool, base, "tree", tree, "part_weights", TEXT("anorm.x.gm.counts"), "ilr_weights", TEXT("blw.sqrt"), NULL),
         5.4048720125130201, -3.1306457709190658, 11.224036417833624, 15.727256649884595);
    SAME("replace_zeros", 0, 5, (pool, base, "method", TEXT("mult"), NULL), 0.28622222222222221, 0.040000000000000008, 0.184, 0.44977777777777772, 0.040000000000000008);
    SAME("replace_zeros_gbm", 0, 5, (pool, base, "adjust", mi_node_logical(pool, 1), NULL),
         0.3002104377929069, 0.013903920048729852, 0.19299242429544017, 0.47175925938885366, 0.021133958474069375);
    CHECK(mi_node_attr(res, "n_replaced")->v.d[0] == 19);

    // A table that is no longer counts isn't rarefied.
    CHECK(mieco_call("normalize", more_args(pool, base, "norm", TEXT("percent"), NULL), pool, &res) == MIECO_OK);
    mi_node *done = mi_node_new(pool, MI_T_LIST, 1);
    mi_node_set(pool, done, 0, "counts", res);
    CHECK(mieco_call("rarefy", done, pool, &res) == MIECO_INPUT_ERROR && strcmp(mieco_error_class(), "mieco_norm_error") == 0);
    if (form) i->v.i[3] = 12;   // No such row.
    if (form) CHECK(mieco_call("rarefy", more_args(pool, base, "depth", NUM(30), NULL), pool, &res) == MIECO_ERROR && strstr(mieco_error(), "damaged") != NULL);
  }
#undef SAME
#undef NUM
#undef TEXT

  mi_set_hooks(&others);
  mi_pool_free(copy);
  mi_pool_free(pool);
}


//======================================================
// The tests of distances by name (call_dist_tests.c,
// call_mantel.c, call_mirkat.c), against R's results:
// the statistic, its p-value by seeded permutations, z.
//======================================================
static mi_node *formula_node (mi_pool *pool, const char *text) {
  mi_node *x = mi_node_string(pool, text);
  x->type = MI_T_FORMULA;
  return x;
}

static void test_distances (void) {

  static const char *const ids[12] = { "S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8", "S9", "S10", "S11", "S12" };
  static const char *const names[5] = { "two", "three", "v", "w", "block" }, *const pos[2] = { "v", "w" };
  mi_hooks_t mine = { .warning = frame_warning, .message = frame_message }, others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&mine);
  mi_pool    *pool = mi_pool_new(), *copy = mi_pool_new();
  const char *two[12], *three[12], *block[12];
  mi_node    *dm[2], *data = mi_node_new(pool, MI_T_LIST, 5), *v = mi_node_new(pool, MI_T_DOUBLE, 12), *w = mi_node_new(pool, MI_T_DOUBLE, 12), *res = NULL;
  for (int k = 0; k < 2; k++) {
    dm[k] = mi_node_new(pool, MI_T_DOUBLE, 66);
    for (int i = 0; i < 66; i++) dm[k]->v.d[i] = k ? (i * 53) % 97 / 64. + 0.5 : (i * 37) % 101 / 128. + 0.0625;
    mi_node_set_attr(pool, dm[k], "Size",   mi_node_integer(pool, 12));
    mi_node_set_attr(pool, dm[k], "Labels", strings(pool, 12, ids));
    mi_node_set_attr(pool, dm[k], "class",  mi_node_string(pool, "dist"));
  }
  for (int i = 0; i < 12; i++) {
    two[i]    = i % 2 ? "gut" : "skin";
    three[i]  = i % 3 == 0 ? "c" : i % 3 == 1 ? "b" : "a";
    block[i]  = i < 6 ? "p" : "q";
    v->v.d[i] = (i + 1) * 7 % 11 / 4.;
    w->v.d[i] = (i + 1) * 5 % 13 / 2.;
  }
  mi_node *cols[5] = { strings(pool, 12, two), strings(pool, 12, three), v, w, strings(pool, 12, block) };
  for (int j = 0; j < 5; j++) mi_node_set(pool, data, (size_t) j, names[j], cols[j]);
  mi_node_set_attr(pool, data, "row.names", strings(pool, 12, ids));
  mi_node_set_attr(pool, data, "class",     mi_node_string(pool, "data.frame"));

  mi_node *base = mi_node_new(pool, MI_T_LIST, 4), *pair = mi_node_new(pool, MI_T_LIST, 2);
#define TEXT(s) mi_node_string(pool, s)
#define FORMULA(s) formula_node(pool, s)
#define RUN(fn, args) CHECK(mieco_call(fn, more_args args, pool, &res) == MIECO_OK && mi_node_identical(mi_node_copy(copy, res), res))
#define ROW(x, row, from, n, ...) do { static const double want[n] = { __VA_ARGS__ }; CHECK(near_row(x, row, from, want, n)); } while (0)
  mi_node_set(pool, base, 0, "dm",           dm[0]);
  mi_node_set(pool, base, 1, "data",         data);
  mi_node_set(pool, base, 2, "seed",         mi_node_integer(pool, 5));
  mi_node_set(pool, base, 3, "permutations", mi_node_integer(pool, 99));

  RUN("permanova", (pool, base, "groups", TEXT("three"), "pairwise", mi_node_logical(pool, 1), NULL));
  ROW(res, 0, 0, 5, -0.4603623682668383, 0.99, -1.3685824561498894, 99, 12);
  ROW(mi_node_get(res, "pairwise"), 2, 0, 7, -1.1272456161278779, -0.23133643260551848, -1.52412623625876, 8, 99, 1, 1);
  RUN("permanova", (pool, base, "formula", FORMULA("~ v * two + Condition(w)"), "by", TEXT("margin"), NULL));
  ROW(mi_node_get(res, "table"), 1, 0, 5, 1, -0.099936286296403609, -0.070089299031731375, -0.93973487738220973, 0.94);
  RUN("anosim", (pool, base, "groups", TEXT("three"), "strata", TEXT("block"), NULL));
  ROW(res, 0, 0, 5, -0.38888888888888895, 0.98, -2.0032981145729636, 99, 12);
  RUN("mrpp", (pool, base, "groups", TEXT("three"), "weights", TEXT("n-1"), NULL));
  ROW(res, 0, 0, 5, 0.56727430555555547, 1, 2.43999759769047, 99, 12);
  RUN("permdisp", (pool, base, "groups", TEXT("two"), "type", TEXT("median"), "pairwise", mi_node_logical(pool, 1), NULL));
  ROW(res, 0, 0, 5, 0.41748994876965673, 0.56, -0.37003552513801707, 99, 12);
  ROW(mi_node_get(res, "pairwise"), 0, 0, 7, 0.64613462124363585, 10, 0.36563226186681397, 12, 99, 0.53273916597166027, 0.6);

  RUN("mantel", (pool, base, "y", dm[1], "method", TEXT("kendall"), NULL));
  ROW(res, 0, 0, 5, 0.13566433566433564, 0.05, 1.6105080109538286, 99, 12);
  RUN("mantel_partial", (pool, base, "y", TEXT("v"), "given", dm[1], "method", TEXT("spearman"), NULL));
  ROW(res, 0, 0, 5, -0.16441075051804036, 0.88, -1.3177142746681818, 99, 12);
  RUN("mantel_correlogram", (pool, base, "y", strings(pool, 2, pos), "n_classes", mi_node_integer(pool, 4), "cutoff", mi_node_logical(pool, 0), NULL));
  ROW(res, 1, 0, 7, 1.795682467377788, 3.0323479403806286, 2.4140152038792082, 19, 0.023309191517210993, 0.48, 0.48);
  RUN("mantel_regression", (pool, base, "formula", FORMULA("~ v + two"), "far", dm[1], NULL));
  ROW(mi_node_get(res, "coefficients"), 3, 1, 4, 0.073516158621257613, 0.14060784974682647, 1.1294913057027898, 0.24);
  ROW(res, 0, 1, 3, 0.059685154912630101, 1.3117874379757113, 0.24);
  mi_node *own = mi_node_new(pool, MI_T_LIST, 2);
  mi_node_set(pool, own, 0, "dm",   dm[0]);
  mi_node_set(pool, own, 1, "data", data);
  RUN("bioenv", (pool, own, "metric", TEXT("gower"), NULL));
  ROW(res, 1, 2, 1, -0.026813964940298016);
  RUN("distance_decay", (pool, base, "space", strings(pool, 2, pos), "groups", TEXT("two"), "model", TEXT("exponential"), "fit", TEXT("glm"),
                         "n_draws", mi_node_integer(pool, 50), NULL));
  ROW(res, 1, 1, 8, 6, 15, -0.52771529911325765, 0.018385123130717287, 0.81, 0.0038677460266272057, 0.069503453471823268, NAN);
  ROW(mi_node_attr(res, "comparisons"), 0, 2, 4, -0.088738782537393465, -0.89117810988053248, 0.37283362598702791, 0.37283362598702791);

  RUN("mirkat", (pool, base, "groups", TEXT("two"), "formula", FORMULA("~ v"), NULL));
  ROW(res, 0, 0, 2, 1.0163393464532962, 0.10359931381443931);
  mi_node_set(pool, pair, 0, "a", dm[0]);
  mi_node_set(pool, pair, 1, "b", dm[1]);
  base->v.list[0] = pair;
  RUN("mirkat", (pool, base, "groups", TEXT("w"), "p_method", TEXT("moment"), NULL));
  ROW(res, 0, 0, 5, 0.03, 0.055, NAN, 99, 12);
  ROW(mi_node_get(res, "kernels"), 1, 1, 2, 6.4144186516757378, 0.84553379682900121);
  base->v.list[0] = dm[0];

  RUN("dist_test", (pool, base, "test", TEXT("adonis"), "groups", TEXT("two"), "given", TEXT("v"), "split", TEXT("block"), NULL));
  ROW(res, 1, 3, 6, 1.1027016434865864, 0.18635045028709837, 0.6, 0.6, -0.3786156740933716, 99);
  CHECK(mieco_call("permanova", more_args(pool, base, "formula", FORMULA("~ nothing"), NULL), pool, &res) == MIECO_INPUT_ERROR);
  CHECK(mieco_call("anosim", more_args(pool, base, "groups", TEXT("w"), "pairwise", mi_node_logical(pool, 1), NULL), pool, &res) == MIECO_INPUT_ERROR);
#undef RUN
#undef ROW
#undef FORMULA
#undef TEXT

  mi_set_hooks(&others);
  mi_pool_free(copy);
  mi_pool_free(pool);
}


//======================================================
// What was decided on 2026-12-26: names that a result has
// rows of its own by, pairs of one name, libraries beyond
// an integer, an outcome too large to square, a formula's
// `.`, and groups that only a binding can put in order.
//======================================================
static void test_decided_calls (void) {

  mi_hooks_t others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&others);
  mi_pool *pool = mi_pool_new(), *copy = mi_pool_new();
  mi_node *dm = mi_node_new(pool, MI_T_DOUBLE, 66), *x = mi_node_new(pool, MI_T_DOUBLE, 12), *v = mi_node_new(pool, MI_T_DOUBLE, 12), *up = mi_node_new(pool, MI_T_DOUBLE, 12),
          *when = mi_node_new(pool, MI_T_DOUBLE, 12), *res = NULL, *again = NULL;
  const char *own[12], *alike[12];
  static const char *const four[4] = { "a", "a-b", "b-c", "c" };
  for (int i = 0; i < 66; i++) dm->v.d[i] = (i * 37) % 101 / 128. + 0.0625;
  mi_node_set_attr(pool, dm, "Size",  mi_node_integer(pool, 12));
  mi_node_set_attr(pool, dm, "class", mi_node_string(pool, "dist"));
  for (int i = 0; i < 12; i++) {
    own[i]       = i % 2 ? "Between" : "b";
    alike[i]     = four[i % 4];
    x->v.d[i]    = (i + 1) * 7 % 11 / 4.;
    v->v.d[i]    = i == 4 ? NAN : (i + 1) * 5 % 13 / 2.;
    up->v.d[i]   = ldexp(x->v.d[i], 900);
    when->v.d[i] = 1.7e9 + 3600 * (i % 3);
  }
  mi_node *base = mi_node_new(pool, MI_T_LIST, 2), *none = mi_node_new(pool, MI_T_LIST, 0);
  mi_node_set(pool, base, 0, "dm",           dm);
  mi_node_set(pool, base, 1, "permutations", mi_node_integer(pool, 9));
  mi_node *yes = mi_node_logical(pool, 1);
#define KEPT(fn, args) CHECK(mieco_call(fn, more_args args, pool, &res) == MIECO_OK && mi_node_identical(mi_node_copy(copy, res), res))
#define REFUSED(fn, args, name, says) do { \
    CHECK(mieco_call(fn, more_args args, pool, &res) == MIECO_INPUT_ERROR && strstr(mieco_error(), says) != NULL); \
    CHECK(mieco_error_arg() && strcmp(mieco_error_arg(), name) == 0); } while (0)

  // Rows' names.
  KEPT("anosim", (pool, base, "groups", strings(pool, 12, own), NULL));
  const mi_node *rows = mi_node_attr(mi_node_get(res, "ranks"), "row.names");
  CHECK(rows->n == 3 && strcmp(rows->v.s[0], "Between groups") == 0 && strcmp(rows->v.s[1], "Between") == 0 && strcmp(rows->v.s[2], "b") == 0);
  REFUSED("anosim", (pool, base, "groups", strings(pool, 12, alike), "pairwise", yes, NULL), "groups", "\"a-b-c\": 'a' with 'b-c', and 'a-b' with 'c'");
  mi_node *data = mi_node_new(pool, MI_T_LIST, 2);
  mi_node_set(pool, data, 0, "Residual", x);
  mi_node_set(pool, data, 1, "v",        v);
  mi_node *numbers = mi_node_new(pool, MI_T_INTEGER, 12);
  for (int i = 0; i < 12; i++) numbers->v.i[i] = i + 1;
  mi_node_set_attr(pool, data, "row.names", numbers);
  mi_node_set_attr(pool, data, "class",     mi_node_string(pool, "data.frame"));
  REFUSED("permanova", (pool, base, "formula", formula_node(pool, "~ Residual"), "data", data, "by", mi_node_string(pool, "terms"), NULL), "data", "called \"Residual\"");

  // A `.`, of whose columns one has a missing value.
  KEPT("alpha_lm", (pool, none, "x", x, "formula", formula_node(pool, "~ ."), "data", data, NULL));
  CHECK(mi_node_attr(res, "n_samples")->v.i[0] == 11);

  // The unit of an outcome.
  KEPT("mirkat", (pool, base, "groups", x, NULL));
  CHECK(mieco_call("mirkat", more_args(pool, base, "groups", up, NULL), pool, &again) == MIECO_OK);
  CHECK(mi_node_identical(mi_node_get(res, "p_value"), mi_node_get(again, "p_value")) && mi_node_identical(mi_node_get(res, "statistic"), mi_node_get(again, "statistic")));
  CHECK(mi_node_get(again, "p_value")->v.d[0] > 0);

  // Libraries.
  mi_node *counts = mi_node_new(pool, MI_T_DOUBLE, 4), *dim = mi_node_new(pool, MI_T_INTEGER, 2);
  dim->v.i[0] = dim->v.i[1] = 2;
  mi_node_set_attr(pool, counts, "dim", dim);
  counts->v.d[0] = 2147483647; counts->v.d[1] = 5; counts->v.d[2] = 1; counts->v.d[3] = 6;
  REFUSED("rarefy", (pool, none, "counts", counts, "depth", mi_node_integer(pool, 5), NULL), "counts", "2147483647 observations can't be rarefied: '1'");
  counts->v.d[0] = -1;
  REFUSED("rarefy", (pool, none, "counts", counts, "depth", mi_node_integer(pool, 5), NULL), "counts", "negative");

  // Times as groups: only with their order.
  static const char *const cls[2] = { "POSIXct", "POSIXt" }, *const clock[3] = { "22:13", "23:13", "00:13" };
  mi_node_set_attr(pool, when, "class", strings(pool, 2, cls));
  mi_node *pairs = more_args(pool, none, "x", x, "groups", when, "pairwise", yes, NULL);
  CHECK(mieco_call("alpha_kruskal", pairs, pool, &res) == MIECO_NOT_NATIVE);
  mi_node *order = mi_node_new(pool, MI_T_LIST, 2), *values = mi_node_new(pool, MI_T_DOUBLE, 3);
  for (int i = 0; i < 3; i++) values->v.d[i] = 1.7e9 + 3600 * i;
  mi_node_set(pool, order, 0, "values", values);
  mi_node_set(pool, order, 1, "labels", strings(pool, 3, clock));
  mi_node_set_attr(pool, when, ".order", order);
  CHECK(mieco_call("alpha_kruskal", pairs, pool, &res) == MIECO_OK && mi_node_identical(mi_node_copy(copy, res), res));
  const mi_node *g1 = mi_node_get(mi_node_attr(res, "pairwise"), "group1"), *g2 = mi_node_get(mi_node_attr(res, "pairwise"), "group2");
  CHECK(g1->n == 3 && strcmp(g1->v.s[0], "22:13") == 0 && strcmp(g2->v.s[2], "00:13") == 0);
#undef KEPT
#undef REFUSED

  mi_pool_free(copy);
  mi_pool_free(pool);
}


//======================================================
// The functions of phylogeny and of community ecology by
// name (call_phylo.c and the others that eco.h names):
// of each result, as in test_ord(), how many finite
// numbers it holds, and their weighted sum: R's too.
//======================================================
static void test_eco (void) {

  // 12 samples of 6 features, a tree of them, and two more tips.
  static const int counts[72] = {
    14, 28, 11, 25, 8, 22, 1, 19, 0, 16, 30, 13, 0, 5, 0, 2, 0, 0, 18, 0, 15, 29, 12, 26, 9, 23, 0, 20, 0, 17, 0, 14, 28, 11, 25, 8, 22, 0, 19, 0, 16, 30, 13, 27,
    10, 24, 0, 21, 0, 18, 0, 15, 29, 12, 26, 9, 23, 0, 20, 0, 3, 0, 7, 1, 0, 0, 2, 9, 0, 4, 1, 0 };
  static const int dim[2] = { 12, 6 };
  static const char *const two[12]  = { "a", "b", "a", "b", "a", "b", "a", "b", "a", "b", "a", "b" };
  static const char *const site[12] = { "e", "e", "e", "e", "e", "e", "n", "n", "n", "n", "n", "n" };
  static const char *const taxa[6]  = { "t1", "t2", "t3", "t4", "t5", "t6" };
  static const struct { const char *fn, *arg, *value, *arg2, *value2; double n, sum; } CASES[] = {
    { "phylo_signal", "formula", "num", 0, 0, 380, 8247.2801683212401 },
    { "phylo_signal", "method", "kendall", "split", "two", 1438, 41107.087110823792 },
    { "species_accumulation", "gamma", "ice", "conditioned", "FALSE", 50, 983.11770341076965 },
    { "species_accumulation", "method", "random", "groups", "two", 295, 6336.8243865199129 },
    { "species_accumulation", "method", "rarefaction", 0, 0, 61, 23136.107362990828 },
    { "species_pool", "groups", "site", 0, 0, 38, 592.54662893607406 },
    { "species_pool_accumulation", "split", "two", 0, 0, 749, 18097.789377018584 },
    { "species_pool_accumulation", "abundance", "TRUE", "groups", "two", 244, 5447.7265987182727 },
    { "hill_extrapolation", "incidence", "TRUE", "groups", "two", 891, 22486.731910633331 },
    { "hill_standardize", "incidence", "TRUE", 0, 0, 20, 290.48684865490605 },
    { "rarefaction_curve", "metric", "shannon", "times", "3", 968, 105783.52492013792 },
    { "rarefaction_curve", "split", "two", 0, 0, 2192, 187753.47723517998 },
    { "alpha_div_rarefied", "metric", "faith", "times", "4", 13, 509.27500000000003 },
    { "mpd_ses", 0, 0, 0, 0, 122, 2264.6894673418196 },
    { "mpd_ses", "null_model", "exact", "weighted", "TRUE", 85, 819.5249291006902 },
    { "mpd_ses", "null_model", "phylogeny_pool", 0, 0, 122, 2201.3942837705731 },
    { "mntd_ses", "null_model", "independent_swap", "weighted", "TRUE", 123, 5364.9058873025406 },
    { "mntd_ses", "null_model", "richness", 0, 0, 122, 2337.3154590931917 },
    { "mntd_ses", "null_model", "frequency", 0, 0, 122, 2297.3620867157397 },
    { "beta_nti", 0, 0, 0, 0, 269, 367.07659921412761 },
    { "raup_crick_bray", 0, 0, 0, 0, 136, 300.09092169277437 },
    { "raup_crick_null", 0, 0, 0, 0, 136, 1079.9000000000001 },
    { "assembly_processes", "groups", "two", "nti_threshold", "1", 144, 2540.4862493920505 },
    { "assembly_processes", "split", "site", 0, 0, 330, 4568.1447334624136 },
    { "icamp", "groups", "two", "min_bin_size", "2", 391, 3442.0841687233524 },
    { "icamp", "max_distance", "0.9", "index", "ses_rc", 441, 9777.2834848484836 },
    { "root_midpoint", 0, 0, 0, 0, 42, 1143.5 },
    { "prune_tree", "tips", "t2", 0, 0, 6, 29 },
    { "nodf", 0, 0, 0, 0, 160, 2792.8138951240803 },
    { "weighted_nodf", "order", "FALSE", 0, 0, 161, 5728.8035090766571 },
    { "nodf_test", "null_model", "quasiswap", 0, 0, 80, 14968.588251113169 },
    { "nodf_test", "null_model", "c0", "weighted", "TRUE", 79, 9420.6551364005118 },
    { "niche_breadth", "index", "hurlbert", "groups", "num", 29, 208.10827037058954 },
    { "niche_breadth_test", "index", "shannon", "norm", "hellinger", 69, 764.7701532448491 },
    { "niche_breadth_test", "null_model", "r2dtable", "groups", "site", 69, 276.20833455163171 },
    { "niche_breadth_community", 0, 0, 0, 0, 12, 25.151441949923608 },
    { "simper", "groups", "num", "norm", "percent", 331, 3313.2155195944547 },
    { "simper", "groups", "two", "strata", "site", 56, 909.79056682448527 },
    { "indicator_species", "groups", "num", 0, 0, 94, 2147.929471615188 },
    { "indicator_species", "groups", "two", "index", "r_g", 61, 991.40089436703113 },
    { "indicator_species", "groups", "two", "split", "site", 258, 3097.5203069796221 },
    { "core_features", 0, 0, 0, 0, 451, 5753.1013185154316 },
    { "core_features", "groups", "num", "detection", "9", 1711, 13983.896876174389 },
    { "core_features", "detection", "0.1", "split", "site", 1031, 9262.2678573218 },
    { "core_abundance", "detection", "0.2", 0, 0, 12, 29.147613581824107 },
    { "abundance_classes", "groups", "two", "abundant", "0.2", 125, 1173.5826538118213 },
    { "core_occupancy", 0, 0, 0, 0, 70, 527.32264773816132 },
    { "core_occupancy", "groups", "two", "rule", "elbow", 77, 575.73855053180387 },
    { "shared_features", "groups", "num", "detection", "0.15", 84, 497.27342702604517 },
    { "neutral_model", 0, 0, 0, 0, 75, 424.52470331354084 },
    { "neutral_model", "groups", "two", 0, 0, 161, 1398.8250386440884 },
    { "stochasticity_ratio", "groups", "two", "null_model", "pe", 297, 2858.9970908277387 },
    { "stochasticity_ratio", "metric", "bray", "abundance_weighted", "FALSE", 402, 9955.79626848097 },
    { "titan", "gradient", "num", "min_split", "3", 414, 11437.457899549061 },
    { "titan", "gradient", "num", "permute", "gradient", 298, 6882.8119458198589 },
  };
  mi_hooks_t mine = { .warning = frame_warning, .message = frame_message }, others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&mine);
  mi_pool *pool = mi_pool_new(), *copy = mi_pool_new();
  double   x[72], num[12];
  for (int k = 0; k < 72; k++) x[k] = counts[k];
  for (int i = 0; i < 12; i++) num[i] = (i * i) % 7;
  mi_node *tab = mi_node_wrap(pool, MI_T_DOUBLE, x, 72), *dn = mi_node_new(pool, MI_T_LIST, 2), *none = mi_node_new(pool, MI_T_LIST, 0), *res = NULL, *tree = NULL;
  mi_node_set(pool, dn, 1, NULL, strings(pool, 6, taxa));
  mi_node_set_attr(pool, tab, "dim", integers(pool, 2, dim));
  mi_node_set_attr(pool, tab, "dimnames", dn);
  mi_node *data = mi_node_new(pool, MI_T_LIST, 3);
  mi_node_set(pool, data, 0, "two",  strings(pool, 12, two));
  mi_node_set(pool, data, 1, "site", strings(pool, 12, site));
  mi_node_set(pool, data, 2, "num",  mi_node_wrap(pool, MI_T_DOUBLE, num, 12));
  mi_node_set_attr(pool, data, "class", mi_node_string(pool, "data.frame"));
  CHECK(mieco_call("read_tree", more_args(pool, none, "newick", mi_node_string(pool, "(((t1:1,t2:1.5):0.5,(t3:0.3,t4:0.6):1.2):0.4,((t5:2,x1:0.7):0.3,(t6:0.2,x2:3):0.5):0.1);"), NULL), pool, &tree) == MIECO_OK);
  CHECK(mieco_call("read_tree", more_args(pool, none, "newick", mi_node_string(pool, "tree.nwk"), NULL), pool, &res) == MIECO_NOT_NATIVE);
  mi_node *all[] = { tab, tree, data, mi_node_integer(pool, 19), mi_node_integer(pool, 19), mi_node_integer(pool, 9) };
  static const char *const NAMES[] = { "counts", "tree", "data", "n_draws", "permutations", "n_bootstraps" };

  for (size_t c = 0; c < sizeof(CASES) / sizeof(CASES[0]); c++) {
    const char     *fn = CASES[c].fn, *more[] = { CASES[c].arg, CASES[c].value, CASES[c].arg2, CASES[c].value2 };
    mi_node        *args = none;
    double          n = 0, sum = 0, size = 0;
    CHECK(mieco_call(".args", more_args(pool, none, "name", mi_node_string(pool, fn), NULL), pool, &res) == MIECO_OK);
    const mi_node  *table = mi_node_get(res, "name");
    for (size_t k = 0; k < sizeof(NAMES) / sizeof(NAMES[0]); k++) for (size_t a = 0; a < table->n; a++)
      if (strcmp(table->v.s[a], NAMES[k]) == 0) args = more_args(pool, args, NAMES[k], all[k], NULL);
    for (int k = 0; k < 4; k += 2) if (more[k]) {
      char       *end;
      const char *s   = more[k + 1];
      double      v   = strtod(s, &end);
      mi_node    *val = !*end ? mi_node_double(pool, v) : strcmp(s, "TRUE") == 0 || strcmp(s, "FALSE") == 0 ? mi_node_logical(pool, *s == 'T') : mi_node_string(pool, s);
      args = more_args(pool, args, more[k], val, NULL);
    }
    int status = mieco_call(fn, args, pool, &res);
    if (status != MIECO_OK) { n_fail++; fprintf(stderr, "FAILED %s(%s): %s\n", fn, more[0] ? more[1] : "", mieco_error()); continue; }
    digest(res, &n, &sum, &size);
    CHECK(mi_node_identical(mi_node_copy(copy, res), res));
    if (n != CASES[c].n || !(fabs(sum - CASES[c].sum) <= 1e-9 * size)) {
      n_fail++;
      fprintf(stderr, "FAILED %s(%s): %g numbers, sum %.17g; not %g, %.17g (sizes add up to %g)\n", fn, more[0] ? more[1] : "", n, sum, CASES[c].n, CASES[c].sum, size);
    }
  }
  mi_set_hooks(&others);
  mi_pool_free(copy);
  mi_pool_free(pool);
}

// Family B10 (call_dirmult.c, call_rademu.c, call_wrappers.c, call_power.c, ...): each
// call, its arguments as "name=value name=value", with the count and the weighted
// sum of all its result's numbers, R's.
typedef struct { const char *call; double n, sum; } digest_t;

static void run_digests (const digest_t *c, size_t m, mi_pool *pool, const char *const *names, mi_node *const *values) {
  mi_pool *copy = mi_pool_new();
  mi_node *none = mi_node_new(pool, MI_T_LIST, 0), *res = NULL;
  for (size_t k = 0; k < m; k++) {
    char     fn[400], *next;
    mi_node *args = none;
    double   n = 0, sum = 0, size = 0;
    snprintf(fn, sizeof(fn), "%s", c[k].call);
    next = strchr(fn, ' ');
    if (next) *next++ = 0;
    if (mieco_call(".args", more_args(pool, none, "name", mi_node_string(pool, fn), NULL), pool, &res) != MIECO_OK) { n_fail++; fprintf(stderr, "FAILED: no %s()\n", fn); continue; }
    const mi_node *table = mi_node_get(res, "name");
    int passes = strcmp(fn, "da_sensitivity") == 0;   // (Its `data` is of its `...`.)
    for (size_t a = 0; a < table->n; a++) for (int j = 0; names[j]; j++)
      if (strcmp(table->v.s[a], names[j]) == 0 || (passes && strcmp(table->v.s[a], "...") == 0 && strcmp(names[j], "data") == 0)) args = more_args(pool, args, names[j], values[j], NULL);
    while (next) {
      char *arg = next, *v = strchr(arg, '='), *end;
      next = strchr(v, ' ');
      if (next) *next++ = 0;
      *v++ = 0;
      double   d   = strtod(v, &end);
      mi_node *val = !*end ? (strchr(v, '.') || d != floor(d) ? mi_node_double(pool, d) : mi_node_integer(pool, (int) d))
        : strcmp(v, "TRUE") == 0 || strcmp(v, "FALSE") == 0 ? mi_node_logical(pool, *v == 'T') : mi_node_string(pool, v);
      if (*end && *v != '~' && strchr(v, ',')) {   // (Several words.)
        int         m2 = 0;
        const char *w[8];
        for (char *t = v; t && m2 < 8; ) { w[m2++] = t; if ((t = strchr(t, ',')) != NULL) *t++ = 0; }
        val = mi_node_new(pool, MI_T_STRING, (size_t) m2);
        for (int j = 0; j < m2; j++) val->v.s[j] = mi_pool_string(pool, w[j]);
      }
      args = more_args(pool, args, arg, val, NULL);
    }
    int status = mieco_call(fn, args, pool, &res);
    if (status != MIECO_OK) { n_fail++; fprintf(stderr, "FAILED %s: %s\n", c[k].call, mieco_error()); continue; }
    digest(res, &n, &sum, &size);
    CHECK(mi_node_identical(mi_node_copy(copy, res), res));
    // (What it draws of that, where it does.)
    const mi_node *own = mi_node_attr(res, ".figure");
    if (own) {
      mi_node *fig = NULL;
      if (mieco_call(".plot", more_args(pool, none, "x", mi_node_get(own, "x"), "type", mi_node_get(own, "type"), "args", mi_node_get(own, "args"),
                      "device", more_args(pool, none, "width", mi_node_double(pool, 9), "height", mi_node_double(pool, 6), NULL), NULL), pool, &fig) != MIECO_OK || !mi_node_get(fig, "panels")) {
        n_fail++;
        fprintf(stderr, "FAILED figure of %s: %s\n", c[k].call, mieco_error());
      }
    }
    if (n != c[k].n || !(fabs(sum - c[k].sum) <= 1e-9 * size)) {
      n_fail++;
      fprintf(stderr, "FAILED    { \"%s\", %.0f, %.17g },   (not %.0f, %.17g; sizes add up to %g)\n", c[k].call, n, sum, c[k].n, c[k].sum, size);
    }
  }
  mi_pool_free(copy);
}

static void no_warning (const char *msg)       { (void) msg; }
static void no_message (const mi_message_t *m) { (void) m; }

static void test_by_name (void) {

  // 12 samples of 8 features, and their distances.
  static const int dim[2] = { 12, 8 };
  static const char *const two[12]  = { "a", "b", "a", "b", "a", "b", "a", "b", "a", "b", "a", "b" };
  static const char *const site[12] = { "e", "e", "e", "e", "e", "e", "n", "n", "n", "n", "n", "n" };
  static const char *const taxa[8]  = { "t1", "t2", "t3", "t4", "t5", "t6", "t7", "t8" };
  static const digest_t TABLES[] = {
    { "dirmult_ttest groups=two n_draws=20 scale_sd=0.5", 98, 507.6377827248902 },
    { "dirmult_ttest groups=two n_draws=9 split=site alpha=0.5", 415, 1302.7998624293571 },
    { "dirmult_lm formula=~two+num n_draws=20 scale_model=tss", 232, 2293.9061446781016 },
    { "dirmult_lm groups=two n_draws=20 load=num2 load_sd=0.2 se_type=hc0", 174, 1531.2010852836452 },
    { "dirmult_lm formula=~num+(1|site) n_draws=20", 163, 1635.3648356656811 },
    { "rademu groups=two", 163, 613.70993055742019 },
    { "rademu formula=~two+num score_tests=num subjects=site", 240, 1101.2110117277066 },
    { "da_test test=ttest groups=two", 96, 608.29486302897021 },
    { "da_test test=limma groups=two given=num", 280, 5664.5124251840734 },
    { "da_test test=aldex2 formula=~two n_draws=5 split=site", 415, 1508.6526341973658 },
    { "beta_div_rarefied metric=bray times=5 sd=TRUE clust=average", 100, 745.74767119645605 },
    { "beta_div_rarefied metric=euclidean times=5 average=medoid norm=log", 44, 700.69539127189159 },
    { "beta_div_rarefied metric=jaccard times=5 average=median sd=TRUE depth=30", 67, 281.65723335869785 },
    { "count_ord method=pca norm=hellinger split=two", 294, 1493.5683180001363 },
    { "count_ord method=rda formula=~two+num", 96, 22301.726367802286 },
    { "random_forest y=two n_trees=5 importance=both n_folds=3", 372, 1751.720194839027 },
    { "random_forest y=num n_trees=5 split=site n_folds=2", 629, 3798.7179362456282 },
    { "elastic_net y=two n_lambdas=5 n_folds=3 given=num", 180, 1165.2709438063555 },
    { "coda_lasso y=num n_lambdas=5 n_folds=3", 158, 3891.2143691302463 },
    { "coda_lasso_pairwise y=two n_lambdas=5 n_folds=3", 209, 1696.3195541994589 },
    { "lda groups=two norm=log n_axes=1", 58, -327.36230075566641 },
    { "plsda groups=site norm=clr", 109, 432.08397679653524 },
    { "oplsda groups=two n_orthogonal=2", 128, 310.39070759945065 },
    { "splsda groups=site n_features=3", 128, 1384.498384520235 },
    { "splsda_tune groups=two n_features=2 n_repeats=3 prediction=centroids", 66, 568.4798931228529 },
    { "dmm n_types=2 max_iters=100", 105, 6225.4795068768281 },
    { "sourcetracker sources=src depth=5 n_restarts=3 n_burnin=5 features=TRUE", 133, 385.11436574303008 },
    { "sourcetracker sources=two loo=TRUE depth=20 n_restarts=3 n_burnin=5", 17, 43.24631947792156 },
    { "feast sources=src depth=1", 50, 502 },
    { "forward_select norm=hellinger permutations=19 alpha=1", 31, 271.73446815481287 },
    { "forward_select formula=~two+num+Condition(site) permutations=19 alpha=1", 15, 136.3227151417818 },
    { "rpca n_axes=2 distances=TRUE", 100, 570.89606460690266 },
    { "rpca n_axes=2 split=site", 225, 1557.8272648387679 },
    { "count_ord method=rpca n_axes=2 max_iters=9", 56, 225.0512357355482 },
    { "ctf subjects=site states=num2 n_axes=2", 521, 16890.669008893758 },
    { "ctf subjects=two states=num n_axes=2 n_starts=3", 305, 9291.6983560917615 },
    { "feature_volatility states=num2 n_trees=5 n_bootstraps=20 groups=two", 1195, 26657.013311237999 },
    { "feature_volatility states=num subjects=site n_trees=5 n_bootstraps=20 rfe=TRUE rfe_step=2 rfe_folds=2 norm=clr importance=permutation", 741, 5013.9869553306444 },
  };
  // (Those that draw what they return.)
  static const digest_t DRAWN[] = {
    { "plot_composition", 314, 19538.073619968778 },
    { "plot_composition groups=two n_features=3 clust=average heatmap=TRUE", 256, 5882.4402242492124 },
    { "plot_composition split=site n_features=2 clust=none legend=bottom", 202, 3727.7288825707597 },
    { "plot_abundance", 253, 5426.196812364934 },
    { "plot_abundance groups=two annotations=num norm=clr n_features=4 cell_values=TRUE", 190, 843.9154503468792 },
    { "plot_abundance split=site group_means=TRUE other=TRUE n_features=3 col=viridis", 130, 1531.076421707794 },
    { "plot_ternary parts=t1,t4,t6 groups=two ellipses=data center=TRUE pseudocount=1", 2080, 5622.1280903990582 },
    { "plot_ternary parts=t1,t2,t3 spiders=TRUE hulls=TRUE groups=site", 2341, 4587.3721224949977 },
    { "coda_dendrogram", 145, 629.53415023942341 },
    { "coda_dendrogram groups=two type=mean horiz=FALSE", 229, 1114.3528240018395 },
    { "plot_frequency features=t1 conc=num2", 60, 884.38066760829986 },
    { "plot_frequency features=t4 conc=num2 log=FALSE models=FALSE", 60, 874.26540514963972 },
  };
  static const digest_t DISTANCES[] = {
    { "permanova_power groups=two n_draws=9 permutations=29", 35, 275.42291702991992 },
    { "permanova_power groups=two n_draws=9 permutations=29 replace=TRUE sizes=5", 17, 241.08092786933162 },
    { "tsne max_iters=60 seed=3", 30, 475.68592129017878 },
    { "tsne max_iters=60 gradient=barnes_hut n_axes=3 init=random split=two", 147, 2270.4792243586603 },
    { "umap n_epochs=30", 30, 127.51381054964473 },
    { "umap n_epochs=30 init=pcoa n_neighbors=4 repulsion_strength=2.5", 30, 80.382014672364392 },
    { "largevis n_epochs=30 perplexity=2.5", 29, 322.37507488826907 },
    { "pacmap n_iters=250", 32, 1583.5412944325369 },
    { "pacmap n_iters=40 init=random n_neighbors=4 mn_ratio=0.25", 32, 338.05409465492068 },
    { "phate", 146, 275.66946019058634 },
    { "phate gamma=0 t=3 n_axes=4 decay=10", 70, 256.67354171912768 },
    { "diffusion_map", 58, 149.2613069054382 },
    { "diffusion_map kernel=adaptive t=2.5 alpha=1", 44, 151.06731474957556 },
    { "diffusion_map kernel=umap n_neighbors=5 split=two", 102, 773.77186473129518 },
    { "isomap", 59, 143.50374023575736 },
    { "isomap radius=0.6 n_axes=2", 45, 203.93230912914422 },
    { "enterotype n_types=3", 44, 245.3338899687821 },
    { "dist_ord method=nmds split=two", 124, 1185.8519973388732 },
    { "dist_ord method=dbrda formula=~two+num", 70, 122.05687530655621 },
    { "forward_select permutations=0 max_vars=1", 21, 168.08810239610261 },
  };
  static const digest_t BLOCKS[] = {
    { "diablo groups=two n_features=3", 270, 2711.8610494038253 },
    { "diablo_tune groups=site n_features=2 n_axes=1 n_repeats=2 vote=majority", 91, 801.48125240354545 },
    { "rpca_joint n_axes=2 n_test_samples=3 distances=TRUE", 132, 576.46762029513309 },
    { "rpca_joint n_axes=2 n_test_samples=3 norm=none", 90, 10326.753197792916 },
  };
  static const digest_t VALUES[] = {
    { "alpha_test test=lm groups=two given=num", 80, 2308.4445232837502 },
    { "alpha_test test=wilcoxon formula=~two split=site", 138, 1334.0379089313058 },
    { "alpha_power groups=two test=wilcoxon n_draws=20", 42, 448.66071593170483 },
    { "alpha_power groups=two test=kruskal n_draws=20", 42, 448.13770830456826 },
    { "alpha_power groups=site analytic=FALSE n_draws=20 sizes=4", 18, 121.28558434047234 },
    { "alpha_power groups=site analytic=FALSE test=lm n_draws=20 sizes=4", 18, 117.00233362292541 },
  };
  mi_hooks_t mine = { .warning = no_warning, .message = no_message }, others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&mine);
  mi_pool *pool = mi_pool_new();
  double   x[96], num[12], num2[12], y[24];
  for (int k = 0; k < 96; k++) x[k] = (k * 7919 % 41) * (k % 3 != 1) + (k % 12) * (k / 12 % 2) * (k % 2) + (k < 12);
  for (int i = 0; i < 12; i++) { num[i] = (i * i) % 7; num2[i] = i + 1; y[i] = (i * 31) % 17 + (i % 2) * 3.5; y[12 + i] = sqrt(i + 1) - (i % 2); }
  mi_node *tab = mi_node_wrap(pool, MI_T_DOUBLE, x, 96), *dn = mi_node_new(pool, MI_T_LIST, 2), *none = mi_node_new(pool, MI_T_LIST, 0), *dm = NULL, *alpha, *names = mi_node_new(pool, MI_T_LIST, 2);
  static const int         shape[2] = { 12, 2 };
  static const char *const two_of[2] = { "first", "second" };
  mi_node_set(pool, dn, 1, NULL, strings(pool, 8, taxa));
  mi_node_set_attr(pool, tab, "dim", integers(pool, 2, dim));
  mi_node_set_attr(pool, tab, "dimnames", dn);
  alpha = mi_node_wrap(pool, MI_T_DOUBLE, y, 24);
  mi_node_set(pool, names, 1, NULL, strings(pool, 2, two_of));
  mi_node_set_attr(pool, alpha, "dim", integers(pool, 2, shape));
  mi_node_set_attr(pool, alpha, "dimnames", names);
  // Two tables of the same samples, of half the features each.
  static const int half[2] = { 12, 4 };
  mi_node *both = mi_node_new(pool, MI_T_LIST, 2);
  for (int b = 0; b < 2; b++) {
    mi_node *part = mi_node_wrap(pool, MI_T_DOUBLE, x + 48 * b, 48), *own = mi_node_new(pool, MI_T_LIST, 2);
    mi_node_set(pool, own, 1, NULL, strings(pool, 4, taxa + 4 * b));
    mi_node_set_attr(pool, part, "dim", integers(pool, 2, half));
    mi_node_set_attr(pool, part, "dimnames", own);
    mi_node_set(pool, both, (size_t) b, b ? "b" : "a", part);
  }
  static const char *const src[12] = { "a", "b", NULL, "a", "b", NULL, "a", "b", NULL, "a", "b", NULL };
  mi_node *data = mi_node_new(pool, MI_T_LIST, 5);
  mi_node_set(pool, data, 4, "src",  strings(pool, 12, src));
  mi_node_set(pool, data, 0, "two",  strings(pool, 12, two));
  mi_node_set(pool, data, 1, "site", strings(pool, 12, site));
  mi_node_set(pool, data, 2, "num",  mi_node_wrap(pool, MI_T_DOUBLE, num, 12));
  mi_node_set(pool, data, 3, "num2", mi_node_wrap(pool, MI_T_DOUBLE, num2, 12));
  mi_node_set_attr(pool, data, "class", mi_node_string(pool, "data.frame"));
  CHECK(mieco_call("bray", more_args(pool, none, "counts", tab, NULL), pool, &dm) == MIECO_OK);
  static const char *const NAMES[] = { "counts", "x", "data", NULL }, *const OF_DM[] = { "dm", "x", "data", NULL };
  mi_node *const table[] = { tab, tab, data }, *const dist[] = { dm, dm, data }, *const values[] = { NULL, alpha, data }, *const blocks[] = { both, NULL, data };
#define DIGESTS(cases, names, of) run_digests(cases, sizeof(cases) / sizeof(cases[0]), pool, names, of)
  DIGESTS(TABLES,    NAMES, table);
  DIGESTS(DRAWN,     NAMES, table);
  DIGESTS(DISTANCES, OF_DM, dist);
  DIGESTS(VALUES,    NAMES, values);
  DIGESTS(BLOCKS,    NAMES, blocks);
#undef DIGESTS

  // rpca_phylo(), and predict() of each kind of model on what it was fitted to, with
  // R's numbers.
  static const int    edge[28] = { 9, 9, 10, 10, 11, 11, 12, 12, 13, 13, 14, 14, 15, 15, 10, 11, 12, 13, 14, 15, 1, 2, 3, 4, 5, 6, 7, 8 }, edim[2] = { 14, 2 };
  static const double len[14]  = { 0.5, 0.25, 1, 0.75, 0.5, 2, 1, 1.5, 0.25, 3, 1, 0.5, 2, 0.75 };
  static const struct { const char *fn, *y, *given, *type; int k; double n, sum; } MODELS[] = {
    { "random_forest",       "two",  NULL,   "prob",     0, 26, 102.39999999999999 },
    { "splsda",              "site", NULL,   "scores",   3, 26, 45.263080969492407 },
    { "elastic_net",         "num",  "num2", "link",     5, 12, 95.158698112477069 },
    { "coda_lasso_pairwise", "two",  NULL,   "response", 5, 12, 21.5 },
    { "diablo",              "two",  NULL,   "dummy",    3, 52, 178.85088719010133 } };
  const char *tips[8];
  mi_node    *tree = mi_node_new(pool, MI_T_LIST, 4), *e = integers(pool, 28, edge), *yes = mi_node_logical(pool, 1), *two_axes = mi_node_integer(pool, 2), *res = NULL, *fit = NULL;
  for (int j = 0; j < 8; j++) tips[j] = taxa[7 - j];
  mi_node_set_attr(pool, e, "dim", integers(pool, 2, edim));
  mi_node_set(pool, tree, 0, "edge",        e);
  mi_node_set(pool, tree, 1, "edge.length", mi_node_wrap(pool, MI_T_DOUBLE, len, 14));
  mi_node_set(pool, tree, 2, "Nnode",       mi_node_integer(pool, 7));
  mi_node_set(pool, tree, 3, "tip.label",   strings(pool, 8, tips));
  mi_node_set_attr(pool, tree, "class", mi_node_string(pool, "phylo"));
  double n = 0, sum = 0, size = 0;
  CHECK(mieco_call("rpca_phylo", more_args(pool, none, "counts", tab, "tree", tree, "n_axes", two_axes, "node_counts", yes, "distances", yes, NULL), pool, &res) == MIECO_OK);
  if (res) digest(res, &n, &sum, &size);
  CHECK(n == 506 && fabs(sum - 33688.638574067736) <= 1e-9 * size);
  for (int k = 0; k < 5; k++) {
    int      blocked = k == 4, lasso = k == 2 || k == 3;
    mi_node *new_counts = blocked ? both : tab, *args;
    args = more_args(pool, none, "counts", new_counts, "data", data, k == 1 || k == 4 ? "groups" : "y", mi_node_string(pool, MODELS[k].y), NULL);
    if (!k) args = more_args(pool, args, "n_trees", mi_node_integer(pool, 5), NULL);
    else    args = more_args(pool, args, lasso ? "n_lambdas" : "n_features", mi_node_integer(pool, MODELS[k].k), NULL);
    if (lasso) args = more_args(pool, args, "n_folds", mi_node_integer(pool, 3), NULL);
    if (MODELS[k].given) args = more_args(pool, args, "given", mi_node_string(pool, MODELS[k].given), NULL);
    CHECK(mieco_call(MODELS[k].fn, args, pool, &fit) == MIECO_OK);
    args = more_args(pool, none, "object", fit, "counts", new_counts, "type", mi_node_string(pool, MODELS[k].type), NULL);
    if (MODELS[k].given) args = more_args(pool, args, "data", data, NULL);
    int status = mieco_call(".predict", args, pool, &res);
    n = sum = size = 0;
    if (status == MIECO_OK) digest(res, &n, &sum, &size);
    if (status != MIECO_OK || n != MODELS[k].n || !(fabs(sum - MODELS[k].sum) <= 1e-9 * size)) {
      n_fail++;
      fprintf(stderr, "FAILED predict() of %s(): %s; %g numbers, sum %.17g; not %g, %.17g\n", MODELS[k].fn, status == MIECO_OK ? "" : mieco_error(), n, sum, MODELS[k].n, MODELS[k].sum);
    }
    // `mieco predict`: the same, and a table with a row for each sample (of each block).
    args = more_args(pool, none, "model", fit, "counts", new_counts, "type", mi_node_string(pool, MODELS[k].type), NULL);
    if (MODELS[k].given) args = more_args(pool, args, "data", data, NULL);
    mi_node *said = NULL;
    CHECK(mieco_call(".predict_new", args, pool, &said) == MIECO_OK);
    const mi_node *value = said ? mi_node_get(said, "value") : NULL, *frame = said ? mi_node_get(said, "table") : NULL;
    double         n2 = 0, sum2 = 0, size2 = 0;
    if (value) digest(value, &n2, &sum2, &size2);
    CHECK(n2 == n && sum2 == sum);
    CHECK(frame && strcmp(mi_node_attr(frame, "names")->v.s[blocked], "sample") == 0 && frame->v.list[0]->n == (blocked ? 24 : 12));
  }
  CHECK(mieco_call(".predict_new", more_args(pool, none, "model", dm, "counts", tab, NULL), pool, &res) == MIECO_INPUT_ERROR && strcmp(mieco_error_arg(), "model") == 0);
  CHECK(mieco_call(".predict", more_args(pool, none, "object", dm, "counts", tab, NULL), pool, &res) == MIECO_INPUT_ERROR && strcmp(mieco_error_arg(), "object") == 0);

  // A number that sizes memory has an upper bound (R's COUNT_LIMITS), which is looked at
  // before anything else, and before anything is allocated.
  int bounds = 0;
  for (const mi_count_t *c = MI_COUNT_LIMITS; c->fn; c++) {
    if (!mieco_has(c->fn)) continue;
    mi_node *arg = mi_node_new(pool, MI_T_LIST, 1);
    bounds++;
    for (int k = 0; k < 2; k++) {
      mi_node_set(pool, arg, 0, c->arg, mi_node_double(pool, k ? 3e9 : c->most + 1));
      if (mieco_call(c->fn, arg, pool, &res) != MIECO_INPUT_ERROR || !mieco_error_arg() || strcmp(mieco_error_arg(), c->arg) != 0 || !strstr(mieco_error(), "` must be at most ")) {
        n_fail++;
        fprintf(stderr, "FAILED %s(%s = %.0f): %s\n", c->fn, c->arg, k ? 3e9 : c->most + 1, mieco_error());
      }
    }
  }
  CHECK(bounds > 100);
  mi_set_hooks(&others);
  mi_pool_free(pool);
}


//======================================================
// Associations, networks and the rest of family B7 by
// name, against R's results: digest()'s count and sum of
// each. The cases are text that R reads too: arguments
// "name=value", with ; between; $ is a table of these, @
// the result of an earlier case, by its label.
//======================================================
static const char *const B7_COLUMNS[7] = { "age", "ph", "site", "day", "subject", "batch", "neg" };

static mi_node *b7_table (mi_pool *pool, char what, const double *w) {
  static const char *const SITE[3] = { "gut", "skin", "oral" };
  const int n = 24, p = what == 'O' ? 3 : 9, dim[2] = { n, p };
  const char *id[24], *name[9];
  char        text[33][8];
  for (int i = 0; i < 24; i++) { snprintf(text[i], 8, "w%02d", i + 1); id[i] = mi_pool_string(pool, text[i]); }
  if (what == 'M') {
    mi_node *data = mi_node_new(pool, MI_T_LIST, 7), *col[7];
    for (int j = 0; j < 7; j++) { col[j] = mi_node_new(pool, j < 2 || j == 3 ? MI_T_DOUBLE : j == 6 ? MI_T_LOGICAL : MI_T_STRING, 24); mi_node_set(pool, data, (size_t) j, B7_COLUMNS[j], col[j]); }
    for (int i = 0; i < 24; i++) {
      col[0]->v.d[i] = (i + 1) * 37 % 53;
      col[1]->v.d[i] = (i + 1) * 17 % 23 / 4.;
      col[2]->v.s[i] = SITE[i % 3];
      col[3]->v.d[i] = i % 4 + 1;
      snprintf(text[32], 8, "p%d", i / 4 + 1);
      col[4]->v.s[i] = mi_pool_string(pool, text[32]);
      col[5]->v.s[i] = i < 12 ? "b1" : "b2";
      col[6]->v.i[i] = i % 3 == 0;
    }
    mi_node_set_attr(pool, data, "row.names", strings(pool, 24, id));
    mi_node_set_attr(pool, data, "class", mi_node_string(pool, "data.frame"));
    return data;
  }
  mi_node *x = mi_node_new(pool, MI_T_DOUBLE, (size_t) (n * p)), *dn = mi_node_new(pool, MI_T_LIST, 2);
  for (int j = 0; j < p; j++) {
    snprintf(text[24], 8, "T%d", j % 99 + 1);
    name[j] = mi_pool_string(pool, text[24]);
    for (int i = 0; i < n; i++) x->v.d[i + j * n] = what == 'W' ? w[i + j * n] : j == 2 ? (i + 1) * 31 % 17 : 2 * w[i + 3 * j * n];
  }
  dn->v.list[0] = strings(pool, 24, id);
  dn->v.list[1] = strings(pool, p, name);
  mi_node_set_attr(pool, x, "dim", mi_node_copy(pool, integers(pool, 2, dim)));
  mi_node_set_attr(pool, x, "dimnames", dn);
  return x;
}

// "19", "0.5", "1,2", "TRUE", "a,b", "~ age", "$W", "@sp".
static mi_node *b7_value (mi_pool *pool, const char *text, const double *w, char labels[][16], mi_node **kept, int n_kept) {
  if (*text == '$') return b7_table(pool, text[1], w);
  for (int k = 0; *text == '@' && k < n_kept; k++) if (strcmp(labels[k], text + 1) == 0) return kept[k];
  if (*text == '~') return formula_node(pool, text);
  if (strcmp(text, "TRUE") == 0 || strcmp(text, "FALSE") == 0) return mi_node_logical(pool, *text == 'T');
  double   num[8];
  char     word[8][32], *end;
  int      n = 0, numbers = 1;
  for (const char *at = text; n < 8; n++) {
    size_t len = strcspn(at, ",");
    memcpy(word[n], at, len); word[n][len] = 0;
    num[n]   = strtod(word[n], &end);
    numbers &= !*end;
    at += len;
    if (!*at++) { n++; break; }
  }
  mi_node *x = mi_node_new(pool, numbers ? MI_T_DOUBLE : MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) if (numbers) x->v.d[k] = num[k]; else x->v.s[k] = mi_pool_string(pool, word[k]);
  return x;
}

static void test_associations (void) {

  static const struct { const char *label, *fn, *args; double n, sum; } CASES[] = {
    // (B7 cases)
    { "", "vlr", "counts=$W", 39, 1430.4193099004819 },
    { "", "rho_p", "counts=$W;denominator=T3;clust=average", 39, 209.95007745570558 },
    { "", "phi_s", "counts=$W;pseudocount=0.5", 39, 290.72034693319739 },
    { "", "sparcc", "counts=$W;n_draws=10;permutations=9;clust=complete;seed=4", 94, 581.59557094489719 },
    { "mb", "spiec_easi_mb", "counts=$W;n_subsamples=6", 100, 154.38812875295181 },
    { "", "spiec_easi_glasso", "counts=$W;n_subsamples=6;clust=pcoa", 109, 320.17825220974191 },
    { "sec", "secom_pearson", "counts=$W;bias_counts=$O;n_splits=4;n_thresholds=20", 177, 2727.3511080719363 },
    { "", "secom_spearman", "counts=$W;pseudocount=1", 337, 5337.0958785814482 },
    { "", "secom_dcor", "counts=$W;permutations=9", 136, 2279.9441755433377 },
    { "sp", "assoc_spearman", "counts=$W;permutations=19", 77, 285.8352135016861 },
    { "pe", "assoc_pearson", "counts=$W;norm=log;clust=ward.D2", 85, 340.81234298805657 },
    { "", "assoc_pairs", "x=@sp;threshold=0.2", 113, 1750.4894904030662 },
    { "", "assoc_pairs", "x=@mb", 2, 2 },
    { "", "feature_assoc", "counts=$W;method=rhop", 39, -0.54874041559637377 },
    { "", "cross_assoc", "x=$W;y=$O;permutations=19;seed=2", 165, 2046.5119463723993 },
    { "", "cross_assoc", "x=$W;y=age,day;data=$M;given=~ ph + site;method=pearson", 110, 884.3043566732124 },
    { "", "cross_assoc", "x=$W;y=$O;method=kendall;norm=none;y_norm=clr", 164, 1776.1733512781279 },
    { "", "halla", "x=$W;y=$O;alpha=0.5", 241, 2450.6860407010431 },
    { "", "halla", "x=$W;y=$O;alpha=0.5;rank_by=average;linkage=single;method=pearson", 241, 2444.0296774334183 },
    { "net", "assoc_network", "x=@sp;threshold=0.2;hubs=degree,closeness;hub_quantile=0.5", 311, 2630.9694385182279 },
    { "nt2", "assoc_network", "x=@pe;threshold=0.2;weighted_degree=TRUE;sign=unsigned", 311, 2639.9011000831301 },
    { "sp2", "assoc_spearman", "counts=$W;norm=none", 76, 157.03771353107294 },
    { "nt3", "assoc_network", "x=@sp2;threshold=0.2", 262, 1888.300964131065 },
    { "", "assoc_network_compare", "x=@net;y=@nt3;permutations=99", 600, 7060.6670449226613 },
    { "", "assoc_network_compare", "x=@net;y=@nt3;permutations=9;counts=$W;groups=batch;data=$M", 683, 6951.7974290454194 },
    { "", "assoc_network_diff", "x=@sp;y=@sp2", 250, 2801.6490214119744 },
    { "", "assoc_network_random", "net=@net;n_random=10", 71, 620.45744699977115 },
    { "", "assoc_network_random", "net=@net;n_random=10;model=gnm", 69, 481.54602915994172 },
    { "", "assoc_network_robustness", "net=@net;counts=$W;n_draws=5", 282, 1546.5275281342342 },
    { "", "assoc_network_robustness", "net=@net;weighted=FALSE;removal=keystone", 144, 1502.6006205875858 },
    { "", "assoc_network_vulnerability", "net=@nt2;lengths=distance", 20, 171.13796788611768 },
    { "", "assoc_cohesion", "counts=$W;n_draws=5;split=batch;data=$M", 330, 3687.123461162108 },
    { "", "assoc_cohesion", "counts=$W;x=@sp;null_model=row_shuffle", 99, 1345.7767896585992 },
    { "", "first_differences", "x=$W;subjects=subject;states=day;data=$M;norm=clr;baseline=1", 217, 891.95412491074808 },
    { "", "first_differences", "x=$W;subjects=batch;states=day;data=$M;replicates=random;seed=5", 72, 2733 },
    { "", "first_differences", "x=ph;subjects=subject;states=day;data=$M;split=batch", 195, 2353.25 },
    { "dm", "bray", "counts=$W", 279, 626.39239727384211 },
    { "", "first_distances", "dm=@dm;subjects=subject;states=day;data=$M", 72, 1072.6877549783094 },
    { "", "volatility", "x=ph;subjects=subject;states=day;groups=batch;data=$M;n_bootstraps=20", 160, 2692.3599485402519 },
    { "", "volatility", "x=age;subjects=subject;states=day;data=$M;n_bootstraps=20;split=batch", 403, 16246.458526918672 },
    { "", "nmit", "counts=$W;subjects=subject;data=$M;clust=average", 24, 411.6087015908484 },
    { "", "nmit", "counts=$W;subjects=subject;data=$M;method=pearson;matrix_norm=nuclear;norm=none", 18, 789.72594514365517 },
    { "", "dysbiosis_score", "dm=@dm;groups=site;control=gut;data=$M;subjects=subject", 50, 55.998595470864466 },
    { "", "dysbiosis_score", "dm=@dm;groups=site;control=gut;data=$M;split=batch;average=mean", 230, 1867.535820014838 },
    { "", "decontam", "counts=$W;conc=day;neg=neg;data=$M;batch=batch;batch_combine=fisher", 124, 1946.5107522187602 },
    { "", "decontam_not", "counts=$W;neg=neg;data=$M;norm=none", 75, 3622.1558067891187 },
    { "", "size_factors", "counts=$W;norm=tmm", 73, 52379.171051968529 },
    { "", "size_factors", "counts=$W;norm=css", 49, 15477.718000000001 },
    { "", "combat", "counts=$W;batch=batch;formula=~ site;data=$M;norm=clr", 388, 1191.9716365075992 },
    { "", "combat", "counts=$W;batch=site;data=$M;parametric=FALSE;ref_batch=skin", 457, 67514.792604612405 },
    { "", "combat_seq", "counts=$W;batch=batch;data=$M;shrink=TRUE;seed=3", 395, 62708.373918165016 },
    { "", "batch_correct", "counts=$W;method=mmuphin;batch=batch;formula=~ age;data=$M", 387, 51868.259495457634 },
    { "", "conqur", "counts=$W;batch=batch;data=$M;taus=0.25,0.5,0.75;quantile_type=lasso;logistic_lasso=TRUE;interpolate=TRUE", 276, 50483.708333333328 },
    { "", "conqur", "counts=$W;batch=batch;data=$M;taus=0.25,0.5,0.75;quantile_type=composite;libsize=TRUE", 276, 51462.041666666664 },
    { "", "conqur_tune", "counts=$W;batch=batch;data=$M;taus=0.25,0.5,0.75;prevalence=0,0.8,1", 286, 53395.412373727719 },
    { "", "principal_response_curves", "counts=$W;treatment=batch;time=day;data=$M;plots=subject;norm=hellinger;permutations=19;n_axes=2", 224, 1287.3250347588753 },
    { "", "principal_response_curves", "counts=$W;treatment=site;time=batch;data=$M;strata=subject;permutations=9", 135, 296625.30233709165 },
    { "od", "pcoa", "dm=@dm", 82, 115.47276728301382 },
    { "", "envfit", "ord=@od;data=$M;counts=$W;norm=clr;permutations=19", 457, 574.5794122965176 },
    { "", "envfit", "ord=@od;data=$M;formula=~ site + log(age + 1);strata=batch;permutations=19", 65, 189.92003009825922 },
    { "os", "pcoa", "dm=@dm;split=batch;data=$M", 269, 1882.5967524775065 },
    { "", "envfit", "ord=@os;data=$M;permutations=19", 598, 2091.409443555006 },
    { NULL, NULL, NULL, 0, 0 }
  };
  mi_hooks_t mine = { .warning = frame_warning, .message = frame_message }, others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&mine);
  mi_pool *pool = mi_pool_new(), *copy = mi_pool_new();
  double   w[216];
  static char labels[64][16];
  mi_node *kept[64];
  int      n_kept = 0;
  for (int k = 0; k < 216; k++) { w[k] = (k + 1) * 7919 % 211; if (w[k] > 150) w[k] = 0; }
  for (int i = 0; i < 24; i++) { w[i + 24] = w[i] + i % 3 + 1; w[i + 96] = 160 - w[i + 72]; }

  for (int c = 0; CASES[c].fn; c++) {
    char        text[400], *next = text;
    size_t      a = 0;
    double      n = 0, sum = 0, size = 0;
    mi_node    *args = mi_node_new(pool, MI_T_LIST, 24), *res = NULL;
    snprintf(text, sizeof(text), "%s", CASES[c].args);
    while (*next) {
      char *name = next, *value = strchr(name, '=');
      *value++ = 0;
      next = value + strcspn(value, ";");
      if (*next) *next++ = 0;
      mi_node_set(pool, args, a++, name, b7_value(pool, value, w, labels, kept, n_kept));
    }
    args->n = mi_node_attr(args, "names")->n = a;
    int status = mieco_call(CASES[c].fn, args, pool, &res);
    if (status == MIECO_OK) digest(res, &n, &sum, &size);
    if (status != MIECO_OK || !mi_node_identical(mi_node_copy(copy, res), res) || n != CASES[c].n || !(fabs(sum - CASES[c].sum) <= 1e-7 * size)) {
      n_fail++;
      fprintf(stderr, "FAILED %s(%s): %g numbers, sum %.17g; not %g, %.17g (sizes add up to %g) %s\n", CASES[c].fn, CASES[c].args, n, sum, CASES[c].n, CASES[c].sum, size,
              status == MIECO_OK ? "" : mieco_error());
    }
    if (*CASES[c].label && res) { snprintf(labels[n_kept], 16, "%s", CASES[c].label); kept[n_kept++] = res; }
  }
  mi_set_hooks(&others);
  mi_pool_free(copy);
  mi_pool_free(pool);
}


//======================================================
// Orders and edges that rounding errors decided once
// (plans/spiec_easi.md, "What rounding decided"): the
// last bits of the input change neither.
//======================================================

// The order of clust = 'pcoa' for `n` points, distance `far` apart but for
// those of one group (`group[i]`), `near`; `noise` changes the last bits.
static int pcoa_order_is (int n, const int *group, double near, double far, const int *want) {
  int ok = 1, ord[12];
  for (int noise = 0; noise < 4; noise++) {
    double d[66];
    for (int i = 0, k = 0; i < n; i++) for (int j = i + 1; j < n; j++, k++)
      d[k] = (group[i] && group[i] == group[j] ? near : far) * (1 + noise * DBL_EPSILON * ((k * 7 + noise) % 5 - 2));
    clust_by_pcoa(d, n, 1, ord);
    for (int i = 0; i < n; i++) if (ord[i] != want[i]) {
      if (ok) fprintf(stderr, "clust_by_pcoa(), %d points, noise %d: point %d in place %d, not %d\n", n, noise, ord[i], i + 1, want[i]);
      ok = 0;
    }
  }
  return ok;
}

static void test_ties_inner (void) {

  // No axis is the first: the one nearest to the input's order.
  static const int none[9] = { 0 }, asis[9] = { 1, 2, 3, 4, 5, 6, 7, 8, 9 };
  static const int three[12] = { 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3 }, by_three[12] = { 1, 4, 7, 10, 2, 5, 8, 11, 3, 6, 9, 12 };
  CHECK(pcoa_order_is(9,  none,  1,   1, asis));
  CHECK(pcoa_order_is(12, three, 0.2, 1, by_three));
  // One, on which most points are at the same place: in the input's order.
  static const int pair[12] = { 0, 0, 0, 1, 0, 0, 0, 1 }, near[12] = { 1, 2, 3, 5, 6, 7, 9, 10, 11, 12, 4, 8 }, apart[12] = { 8, 1, 2, 3, 5, 6, 7, 9, 10, 11, 12, 4 };
  CHECK(pcoa_order_is(12, pair, 0.5, 1, near));
  CHECK(pcoa_order_is(12, pair, 1.3, 1, apart));

  // The path of lambdas starts at the largest correlation, not a bit below
  // it, and there nothing is linked. Features 4 and 5 are the same, and 6 is
  // like 1: at every lambda, an edge is of more than a rounding error.
  enum { N = 14, D = 6, L = 12, P = D * (D - 1) / 2 };
  for (int noise = 0; noise < 4; noise++) {
    double Z[N * D], path[L], wt[P];
    int    constant[D], nonconv[L], n_const;
    for (int j = 0; j < D; j++) for (int i = 0; i < N; i++) Z[i + j * N] = ((i + 1) * (7 + 12 * (j == 4 ? 3 : j)) * 13 % 29) / 7.0;
    for (int i = 0; i < N; i++) Z[i + 5 * N] = 3 * Z[i] * (1 + noise * DBL_EPSILON * ((i * 7 + noise) % 5 - 2));
    double most = spiec_easi_lambda_max(N, D, Z, &n_const);
    spiec_easi_path(most, 0.01, L, path);
    CHECK(path[0] == most && path[L - 1] == most * 0.01);
    for (int glasso = 0; glasso < 2; glasso++) for (int l = 1; l <= L; l++) {
      int fitted = spiec_easi_fit(N, D, Z, path, l, glasso ? SE_GLASSO : SE_MB, 0, 1, 1000, 1e-4, wt, constant, nonconv, NULL, NULL), bad = 0;
      for (int e = 0; e < P; e++) bad += wt[e] != 0 && (l == 1 || !(fabs(wt[e]) > 1e-12));
      if (fitted != l || bad) { n_fail++; fprintf(stderr, "FAILED spiec_easi_fit(), %s, noise %d, lambda %d: %d edges of rounding errors\n", glasso ? "glasso" : "MB", noise, l, bad); }
    }
  }
}

static void test_ties (void) {
  if (MI_GUARD()) test_ties_inner();
  CHECK(mi_end() == MI_OK);
}


//======================================================
// Plots (call_plot.c): scales and colours against R's,
// the regions round points, and whole figures.
//======================================================
static const mi_node *scale_call (mi_pool *pool, const char *what, int n, const char **names, const double *values, const char *colors) {
  mi_node *args = mi_node_new(pool, MI_T_LIST, (size_t) n + 1 + (colors != NULL)), *res = NULL;
  mi_node_set(pool, args, 0, "what", mi_node_string(pool, what));
  for (int k = 0; k < n; k++) mi_node_set(pool, args, (size_t) k + 1, names[k], mi_node_double(pool, values[k]));
  if (colors) mi_node_set(pool, args, (size_t) n + 1, "colors", mi_node_string(pool, colors));
  CHECK(mieco_call(".scale", args, pool, &res) == MIECO_OK);
  return res;
}

static mi_node *flat (mi_pool *pool, const double *x, int n, int p) {
  mi_node *out = mi_node_new(pool, MI_T_DOUBLE, (size_t) (n * p)), *dim = mi_node_new(pool, MI_T_INTEGER, 2);
  memcpy(out->v.d, x, (size_t) (n * p) * sizeof(double));
  dim->v.i[0] = n;
  dim->v.i[1] = p;
  mi_node_set_attr(pool, out, "dim", dim);
  return out;
}

static void test_plots (void) {
  mi_pool *pool = mi_pool_new(), *copy = mi_pool_new();

  // axTicks() of plot.window(c(-0.31, 0.47)), pretty(c(-0.31, 0.47), 4).
  static const char *RANGE[] = { "lo", "hi", "n" };
  static const double A[] = { -0.3412, 0.5012, 5 }, B[] = { -0.31, 0.47, 4 }, TICKS[] = { -0.2, 0, 0.2, 0.4 }, PRETTY[] = { -0.4, -0.2, 0, 0.2, 0.4, 0.6 };
  const mi_node *at = scale_call(pool, "ticks", 3, RANGE, A, NULL);
  CHECK(at && at->n == 4 && memcmp(at->v.d, TICKS, sizeof(TICKS)) == 0);
  at = scale_call(pool, "pretty", 3, RANGE, B, NULL);
  CHECK(at && at->n == 6 && memcmp(at->v.d, PRETTY, sizeof(PRETTY)) == 0);

  // hcl.colors(5, "Viridis"), hcl.colors(9, "Dark 3")[c(2, 9)], colorRampPalette()
  // of "batlow" backwards.
  static const char *N[] = { "n" };
  static const double FIVE[] = { 5 }, NINE[] = { 9 };
  static const char *const VIRIDIS[] = { "#4B0055", "#00588B", "#009B95", "#53CC67", "#FDE333" }, *const BATLOW[] = { "#F9CCF9", "#F39E71", "#7F8033", "#215A5F", "#001959" };
  at = scale_call(pool, "ramp", 1, N, FIVE, "viridis");
  for (int k = 0; at && k < 5; k++) CHECK(strcmp(at->v.s[k], VIRIDIS[k]) == 0);
  at = scale_call(pool, "ramp", 1, N, FIVE, "-Batlow");
  for (int k = 0; at && k < 5; k++) CHECK(strcmp(at->v.s[k], BATLOW[k]) == 0);
  at = scale_call(pool, "palette", 1, N, NINE, NULL);
  CHECK(at && strcmp(at->v.s[1], "#CB7F2F") == 0 && strcmp(at->v.s[8], "#DA65C3") == 0);

  // Names of colours are CSS's (R sends hexadecimal), and "grey90" that of R's greys.
  static const char *const COLORS[][2] = { { "green", "#008000" }, { "gray", "#808080" }, { "maroon", "#800000" }, { "purple", "#800080" }, { "grey90", "#E5E5E5" }, { "transparent", "#FFFFFF00" }, { "#abc", "#AABBCC" } };
  for (size_t k = 0; k < sizeof(COLORS) / sizeof(COLORS[0]); k++) {
    at = scale_call(pool, "color", 0, NULL, NULL, COLORS[k][0]);
    CHECK(at && at->type == MI_T_STRING && strcmp(at->v.s[0], COLORS[k][1]) == 0);
  }

  // Regions of eight points: the 95% data ellipse, the robust and the spanning
  // one, by their radius and covariance; and the hull.
  static const double Z[] = { 0.1, 1.2, -0.7, 2.5, 0.4, -1.9, 1.1, 0.3, 2.2, 0.8, -0.4, 1.7, 0.9, -1.1, 0.2, 0.5 };
  static const struct { const char *kind; double r2, cov[3]; } REGIONS[] = {
    
    { "data",   9.4748282555517616, { 1.7335714285714285, 0.96142857142857141, 1.1371428571428572 } },
    { "data_t", 9.4748282555517616, { 1.2829287620302661, 0.72450812598740721, 0.69434953443227299 } },
    { "ehull",  2,                  { 3.1199090999906529, 1.8837726528934768, 2.0794497268517094 } } };
  for (int k = 0; k < 3; k++) {
    mi_node *args = mi_node_new(pool, MI_T_LIST, 4), *res = NULL;
    mi_node_set(pool, args, 0, "what", mi_node_string(pool, "region"));
    mi_node_set(pool, args, 1, "kind", mi_node_string(pool, REGIONS[k].kind));
    mi_node_set(pool, args, 2, "z", flat(pool, Z, 8, 2));
    mi_node_set(pool, args, 3, "conf_level", mi_node_double(pool, 0.95));
    CHECK(mieco_call(".overlay", args, pool, &res) == MIECO_OK && res && res->type == MI_T_LIST);
    if (!res || res->type != MI_T_LIST) continue;
    const double *S = mi_node_get(res, "cov")->v.d;
    CHECK(fabs(mi_node_get(res, "r2")->v.d[0] - REGIONS[k].r2) < 1e-10 && fabs(S[0] - REGIONS[k].cov[0]) < 1e-10 && fabs(S[1] - REGIONS[k].cov[1]) < 1e-10 && fabs(S[3] - REGIONS[k].cov[2]) < 1e-10);
    CHECK(mi_node_get(res, "xy")->n == 400);
  }

  // Whole figures, as in R (core_figure()): how many numbers they hold and their
  // sum; their SVG, and that a copy of a figure gives the same.
  static const struct { const char *title, *extra; double extra_value, width, height, n, sum; } FIGURES[] = {
    { "Three groups", "las", 1, 7, 7, 2697, 11191.324725590679 },
    { "A narrow one whose title is wrapped, with a gene & a name", "cex", 0.5, 3, 4, 2695, 11043.473965168001 },
    { "Arrows", "loadings", 5, 6, 5, 2733, 11562.12761447209 },
    { "Strips", "strips", 0, 5, 4, 251, 1955.6561530296162 },
    { NULL, NULL, 0, 0, 0, 0, 0 }
  };
  double x[48];
  for (int i = 0; i < 24; i++) { x[i] = (i * 37 % 24) / 8.0 - 1.4 + (i % 3); x[24 + i] = (i * 29 % 24) / 6.0 - 2 * (i % 2); }
  for (int c = 0; FIGURES[c].title; c++) {
    int      p = strcmp(FIGURES[c].extra, "strips") == 0 ? 1 : 2;
    mi_node *ord = flat(pool, x, 24, p), *groups = mi_node_new(pool, MI_T_STRING, 24), *info = mi_node_new(pool, MI_T_LIST, 1), *names = mi_node_new(pool, MI_T_LIST, 2), *cols = mi_node_new(pool, MI_T_STRING, (size_t) p);
    static const char *const G[] = { "gut", "skin", "oral" }, *const AXES[] = { "Axis 1", "Axis 2" };
    for (int i = 0; i < 24; i++) groups->v.s[i] = G[i % 3];
    for (int j = 0; j < p; j++) cols->v.s[j] = AXES[j];
    names->v.list[1] = cols;
    mi_node_set_attr(pool, ord, "dimnames", names);
    mi_node_set_attr(pool, ord, "method", mi_node_string(pool, "pcoa"));
    mi_node_set(pool, info, 0, "kind", mi_node_string(pool, "ord"));
    mi_node_set_attr(pool, ord, ".mieco", info);
    if (strcmp(FIGURES[c].extra, "loadings") == 0) mi_node_set_attr(pool, ord, "loadings", flat(pool, Z, 8, 2));

    mi_node *user = mi_node_new(pool, MI_T_LIST, 7), *device = mi_node_new(pool, MI_T_LIST, 2), *args = mi_node_new(pool, MI_T_LIST, 4), *fig = NULL, *svg = NULL, *again = NULL;
    mi_node_set(pool, user, 0, "groups",   groups);
    mi_node_set(pool, user, 1, "ellipses", mi_node_string(pool, "data"));
    mi_node_set(pool, user, 2, "hulls",    mi_node_logical(pool, 1));
    mi_node_set(pool, user, 3, "spiders",  mi_node_string(pool, "median"));
    mi_node_set(pool, user, 4, "main",     mi_node_string(pool, FIGURES[c].title));
    mi_node_set(pool, user, 5, "fill",     mi_node_double(pool, 0.2));
    mi_node_set(pool, user, 6, strcmp(FIGURES[c].extra, "strips") == 0 ? "las" : FIGURES[c].extra, mi_node_double(pool, FIGURES[c].extra_value));
    mi_node_set(pool, device, 0, "width",  mi_node_double(pool, FIGURES[c].width));
    mi_node_set(pool, device, 1, "height", mi_node_double(pool, FIGURES[c].height));
    mi_node_set(pool, args, 0, "x", ord);
    mi_node_set(pool, args, 1, "type", mi_node_string(pool, "scatter"));
    mi_node_set(pool, args, 2, "args", user);
    mi_node_set(pool, args, 3, "device", device);
    CHECK(mieco_call(".plot", args, pool, &fig) == MIECO_OK);
    if (!fig) { fprintf(stderr, "  %s\n", mieco_error()); continue; }
    double n = 0, sum = 0, size = 0;
    digest(fig, &n, &sum, &size);
    if (n != FIGURES[c].n || !(fabs(sum - FIGURES[c].sum) <= 1e-9 * size)) {
      n_fail++;
      fprintf(stderr, "FAILED figure %d: %g numbers, sum %.17g; not %g, %.17g (sizes add up to %g)\n", c, n, sum, FIGURES[c].n, FIGURES[c].sum, size);
    }
    mi_node *one = mi_node_new(pool, MI_T_LIST, 1), *two = mi_node_new(pool, MI_T_LIST, 1);
    mi_node_set(pool, one, 0, "figure", fig);
    mi_node_set(pool, two, 0, "figure", mi_node_copy(copy, fig));
    CHECK(mieco_call(".svg", one, pool, &svg) == MIECO_OK && mieco_call(".svg", two, pool, &again) == MIECO_OK);
    if (svg && again) {
      const char *s = svg->v.s[0];
      CHECK(strcmp(s, again->v.s[0]) == 0);
      CHECK(strncmp(s, "<svg xmlns=", 11) == 0 && strcmp(s + strlen(s) - 7, "</svg>\n") == 0);
      CHECK(strstr(s, "<title>") && strstr(s, "class=\"samples\"") && strstr(s, ">skin</text>") && !strstr(s, "nan") && !strstr(s, "inf"));
    }
  }

  // An argument that is wrong, and a figure that is none.
  mi_node *bad = mi_node_new(pool, MI_T_LIST, 1), *res = NULL;
  mi_node_set(pool, bad, 0, "figure", mi_node_double(pool, 1));
  CHECK(mieco_call(".svg", bad, pool, &res) == MIECO_INPUT_ERROR && strcmp(mieco_error_arg(), "figure") == 0);
  mi_node_set(pool, bad, 0, "x", mi_node_double(pool, 1));
  CHECK(mieco_call(".plot", bad, pool, &res) == MIECO_NOT_NATIVE);

  mi_pool_free(copy);
  mi_pool_free(pool);
}

// The figures of other results, by the same digest: a call on 24 samples of 9
// features, and its plot. (That R draws them as it did before is tested from R.)
static void test_charts (void) {
  mi_pool *pool = mi_pool_new();
  static const char *const G[] = { "gut", "skin", "oral" }, *const NAMES[] = { "x", "groups", "axis", "log", "split", "pairwise" };
  static const struct { const char *fn, *use, *type, *arg; double value, width, height, n, sum; } CHARTS[] = {
    { "da_ttest",          "GROUPS",       "volcano",    "labels", 4,   7, 7,   123, 734.4204697035218 },
    { "da_ttest",          "GROUPS SPLIT", "volcano",    "labels", 2,   9, 5,   242, 1070.0546532073665 },
    { "da_ttest",          "GROUPS",       "rank",       "las",    1,   5, 4,   124, 1447.0893506089781 },
    { "abundance_classes", "",             "scatter",    "cex",    2,   7, 5,   172, 570.45346694396062 },
    { "neutral_model",     "",             "neutral",    "las",    1,   7, 7,   4145, 9596.2958546704613 },
    { "rarefaction_curve",         "",       "curve", "lwd", 2,   7, 7,   747, 276202.94869214203 },
    { "species_accumulation",      "GROUPS", "curve", "las", 1,   7, 5,   264, 5321.8564343210965 },
    { "species_accumulation",      "SPLIT",  "curve", "ci",  1,   9, 5,   298, 6517.892022755218 },
    { "alpha_kruskal",             "ALPHA GROUPS",       "box", "p_max",  1,   7, 7,   290, 5571.2457315974516 },
    { "alpha_kruskal",             "ALPHA GROUPS",       "box", "metric", 3,   3, 4,   290, 3690.3583100806977 },
    { "alpha_kruskal",             "ALPHA GROUPS SPLIT", "box", "p_max",  1,   9, 5,   536, 9890.6616784891048 },
    { "permdisp",                  "DIST GROUPS",        "bar",       "las", 0,     7, 7,   85, 549.26067813643726 },
    { "permdisp",                  "DIST GROUPS",        "null",      "breaks", 7,  7, 5,   127, 23587.38703811396 },
    { "mrpp",                      "DIST GROUPS SPLIT",  "bar",       "las", 1,     9, 5,   212, 1258.8707953822916 },
    { "mrpp",                      "DIST GROUPS SPLIT",  "null",      "las", 1,     9, 5,   257, 21053.551867439757 },
    { "indicator_species",         "GROUPS",             "bar",       "n_features", 5, 7, 7, 82, 349.33000000000004 },
    { "stochasticity_ratio",       "GROUPS",             "bar",       "las", 1,     5, 5,   89, 479.20775794073813 },
    { "da_ttest",                  "GROUPS",             "forest",    "n_features", 6, 7, 5, 165, 926.42851766172669 },
    { "ancom",                     "GROUPS",             "dotchart",  "n_features", 6, 7, 5, 139, 1283.4730078125003 },
    { "simper",                    "GROUPS",             "dotchart",  "n_taxa", 4,  7, 7,   200, 2537.3676834907146 },
    { "permdisp",                  "DIST GROUPS SPLIT",  "dotchart",  "las", 1,     7, 4,   134, 719.87927968369365 },
    { "alpha_kruskal",             "ALPHA GROUPS PAIRS", "forest",    "las", 1,     7, 5,   91, 549.88903463932274 },
    { "alpha_kruskal",             "ALPHA GROUPS PAIRS SPLIT", "forest",    "las", 1,     7, 7,   114, 780.44019066536657 },
    { "bray",                      "",                   "heatmap",   "las", 1,     7, 7,   846, 98487.501486675843 },
    { "rho_p",                     "",                   "heatmap",   "cex.main", 1, 5, 4,   332, 20945.205231987835 },
    { "variation_array",           "",                   "heatmap",   "digits", 1,  7, 7,   738, 33589.806414370003 },
    { "zero_pattern",              "",                   "heatmap",   "n_patterns", 5, 7, 7, 318, 5264.1180217817055 },
    { "nodf",                      "",                   "heatmap",   "las", 1,     7, 5,   290, 2829.6500000000001 },
    { "core_features",             "GROUPS",             "groups",    "n_features", 6, 7, 5, 316, 14818.91628333333 },
    { "core_features",             "",                   "detection", "n_features", 6, 7, 5, 418, 32483.940675000027 },
    { "indicator_species",         "GROUPS",             "heatmap",   "n_features", 5, 7, 7, 53, 295.49000000000001 },
    { "shared_features",           "GROUPS",             "venn",      "weighted", 0, 7, 7,   1191, 287.21489190275264 },
    { "shared_features",           "GROUPS",             "venn",      "layout", 1,  7, 7,   1192, 391.55493137009853 },
    { "shared_features",           "GROUPS",             "upset",     "n_intersections", 3, 7, 5, 183, 1362.1296255599473 },
    { NULL, NULL, NULL, NULL, 0, 0, 0, 0, 0 }
  };
  double   x[24 * 9], ph[24];
  mi_node *rows = mi_node_new(pool, MI_T_STRING, 24), *cols = mi_node_new(pool, MI_T_STRING, 9), *groups = mi_node_new(pool, MI_T_STRING, 24), *split = mi_node_new(pool, MI_T_STRING, 24);
  char     name[33][8];
  for (int i = 0; i < 24; i++) {
    ph[i] = 5 + (i * 37 % 24) / 8.0;
    for (int j = 0; j < 9; j++) x[i + 24 * j] = (i * 31 + j * 17 + i * j) % 11 * (j + 1) * (i % 3 == j % 4 ? 4 : 1);
    groups->v.s[i] = G[i % 3];
    split->v.s[i]  = i < 12 ? "early" : "late";
  }
  for (int k = 0; k < 33; k++) snprintf(name[k], sizeof(name[k]), "%s%d", k < 24 ? "s" : "f", k < 24 ? k + 1 : k - 23);
  for (int i = 0; i < 24; i++) rows->v.s[i] = name[i];
  for (int j = 0; j < 9; j++)  cols->v.s[j] = name[24 + j];

  for (int c = 0; CHARTS[c].fn; c++) {
    mi_node *value[6] = { matrix_of(pool, x, 24, 9, rows, cols), strstr(CHARTS[c].use, "GROUPS") ? groups : NULL, strstr(CHARTS[c].use, "AXIS") ? mi_node_wrap(pool, MI_T_DOUBLE, ph, 24) : NULL,
                          strstr(CHARTS[c].use, "NOLOG") ? mi_node_logical(pool, 0) : NULL, strstr(CHARTS[c].use, "SPLIT") ? split : NULL,
                          strstr(CHARTS[c].use, "PAIRS") ? mi_node_logical(pool, 1) : NULL };
    mi_node *call = mi_node_new(pool, MI_T_LIST, 6), *args = mi_node_new(pool, MI_T_LIST, 4), *user = mi_node_new(pool, MI_T_LIST, 1), *device = mi_node_new(pool, MI_T_LIST, 2), *res = NULL, *fig = NULL, *svg = NULL;
    size_t   m = 0;
    int      dist = strstr(CHARTS[c].use, "DIST") != NULL;
    if (dist) {   // (Of distances: Bray-Curtis dissimilarities.)
      mi_node *of = mi_node_new(pool, MI_T_LIST, 1), *dm = NULL;
      mi_node_set(pool, of, 0, "counts", value[0]);
      CHECK(mieco_call("bray", of, pool, &dm) == MIECO_OK);
      value[0] = dm;
    }
    for (int k = 0; k < 6; k++) if (value[k]) mi_node_set(pool, call, m++, k ? NAMES[k] : dist ? "dm" : strstr(CHARTS[c].use, "ALPHA") ? "x" : "counts", value[k]);
    mi_node *given = mi_node_new(pool, MI_T_LIST, m);
    for (size_t k = 0; k < m; k++) mi_node_set(pool, given, k, mi_node_attr(call, "names")->v.s[k], call->v.list[k]);
    CHECK(mieco_call(CHARTS[c].fn, given, pool, &res) == MIECO_OK);
    if (!res) { fprintf(stderr, "  %s: %s\n", CHARTS[c].fn, mieco_error()); continue; }
    mi_node_set(pool, user, 0, CHARTS[c].arg, strcmp(CHARTS[c].arg, "layout") == 0 ? mi_node_string(pool, "proportional") : strcmp(CHARTS[c].arg, "weighted") == 0 ? mi_node_logical(pool, 1)
                                                                                                                         : mi_node_double(pool, CHARTS[c].value));
    mi_node_set(pool, device, 0, "width",  mi_node_double(pool, CHARTS[c].width));
    mi_node_set(pool, device, 1, "height", mi_node_double(pool, CHARTS[c].height));
    mi_node_set(pool, args, 0, "x", res);
    mi_node_set(pool, args, 1, "type", mi_node_string(pool, CHARTS[c].type));
    mi_node_set(pool, args, 2, "args", user);
    mi_node_set(pool, args, 3, "device", device);
    CHECK(mieco_call(".plot", args, pool, &fig) == MIECO_OK);
    if (!fig) { fprintf(stderr, "  %s: %s\n", CHARTS[c].fn, mieco_error()); continue; }
    double n = 0, sum = 0, size = 0;
    digest(fig, &n, &sum, &size);
    if (n != CHARTS[c].n || !(fabs(sum - CHARTS[c].sum) <= 1e-9 * size)) {
      n_fail++;
      fprintf(stderr, "FAILED chart %d (%s): %g, %.17g (sizes add up to %g)\n", c, CHARTS[c].fn, n, sum, size);
    }
    mi_node *one = mi_node_new(pool, MI_T_LIST, 1);
    mi_node_set(pool, one, 0, "figure", fig);
    CHECK(mieco_call(".svg", one, pool, &svg) == MIECO_OK && svg && !strstr(svg->v.s[0], "nan") && !strstr(svg->v.s[0], "inf"));

    // A logarithmic axis is drawn, or refused where there is no such thing; and so is a `type`.
    static const char *const LOGS[] = { "x", "y", "xy", "z" };
    for (int k = 0; k < 4; k++) {
      user = mi_node_new(pool, MI_T_LIST, 1);
      mi_node_set(pool, user, 0, "log", mi_node_string(pool, LOGS[k]));
      mi_node_set(pool, args, 2, "args", user);
      int s = mieco_call(".plot", args, pool, &fig);
      CHECK((k < 3 && s == MIECO_OK) || (s == MIECO_INPUT_ERROR && strstr(mieco_error(), "`log`")));
    }
    mi_node *bad = mi_node_new(pool, MI_T_LIST, 1);
    mi_node_set(pool, bad, 0, "type", mi_node_string(pool, "h"));
    mi_node_set(pool, args, 2, "args", bad);
    CHECK(mieco_call(".plot", args, pool, &fig) == MIECO_INPUT_ERROR);
  }
  mi_pool_free(pool);
}


// A result as a table of nodes (.result_table, result_table.c), which Python's to_frame() takes.
static void test_result_table (void) {
  mi_pool *pool = mi_pool_new();
  mi_node *res = NULL, *t = NULL, *args = mi_node_new(pool, MI_T_LIST, 1), *more = mi_node_new(pool, MI_T_LIST, 2);
  static const double      x[6]   = { 1, 3, 1, 0, 2, 3 };
  static const char *const ids[2] = { "S1", "S2" };
  mi_node_set(pool, args, 0, "counts", matrix_of(pool, x, 2, 3, strings(pool, 2, ids), NULL));
  CHECK(mieco_call("shannon", args, pool, &res) == MIECO_OK);
  mi_node_set(pool, more, 0, "x", res);
  mi_node_set(pool, more, 1, "part", mi_node_null(pool));
  CHECK(mieco_call(".result_table", more, pool, &t) == MIECO_OK && mi_node_inherits(t, "data.frame"));
  CHECK(t && t->n == 2 && mi_node_get(t, "sample")->n == 2 && strcmp(mi_node_get(t, "sample")->v.s[1], "S2") == 0);
  CHECK(t && mi_node_get(t, "shannon")->v.d[0] == res->v.d[0] && mi_node_attr(t, "row.names")->v.i[1] == 2);
  mi_node_set(pool, more, 1, "part", mi_node_string(pool, "nope"));
  CHECK(mieco_call(".result_table", more, pool, &t) == MIECO_INPUT_ERROR);
  mi_node_set(pool, more, 0, "x", mi_node_null(pool));
  mi_node_set(pool, more, 1, "part", mi_node_null(pool));
  CHECK(mieco_call(".result_table", more, pool, &t) == MIECO_NOT_NATIVE);
  mi_pool_free(pool);
}

// The schema (mi_schema.h): every entry read from its text, the check of a call and what
// it says, and which arguments apply. The messages are R's (tests/full/build/test-mieco_*.r).
static mi_node *words_of (mi_pool *pool, int n, const char *const *s) {
  mi_node *x = mi_node_new(pool, MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) x->v.s[k] = s[k];
  return x;
}

// list(a = "x", ...) of text; ends with a NULL name.
static mi_node *texts (mi_pool *pool, ...) {
  mi_node *x = mi_node_new(pool, MI_T_LIST, 8);
  size_t   n = 0;
  va_list  ap;
  va_start(ap, pool);
  for (const char *name; (name = va_arg(ap, const char *)) != NULL; n++) mi_node_set(pool, x, n, name, mi_node_string(pool, va_arg(ap, const char *)));
  va_end(ap);
  x->n = n;
  if (n) mi_node_attr(x, "names")->n = n;
  return x;
}

static mi_node *asked_of (mi_pool *pool, const char *what, const char *fn, mi_node *args, mi_node *data) {
  mi_node *q = mi_node_new(pool, MI_T_LIST, 3), *res = NULL;
  mi_node_set(pool, q, 0, "fn",   mi_node_string(pool, fn));
  mi_node_set(pool, q, 1, "args", args);
  mi_node_set(pool, q, 2, "data", data ? data : mi_node_null(pool));
  CHECK(mieco_call(what, q, pool, &res) == MIECO_OK);
  return res;
}

// Whether problem k is of this argument (NULL: none) and code, and says so.
static int problem_is (const mi_node *res, size_t k, const char *arg, const char *code, const char *message) {
  const mi_node *all = mi_node_get(res, "problems"), *p = all && k < all->n ? all->v.list[k] : NULL;
  if (!p) return 0;
  const mi_node *a = mi_node_get(p, "arg");
  int ok = (arg ? a->type == MI_T_STRING && strcmp(a->v.s[0], arg) == 0 : a->type == MI_T_NULL) &&
           strcmp(mi_node_get(p, "code")->v.s[0], code) == 0 && strcmp(mi_node_get(p, "message")->v.s[0], message) == 0;
  if (!ok) fprintf(stderr, "  %s: %s\n", mi_node_get(p, "code")->v.s[0], mi_node_get(p, "message")->v.s[0]);
  return ok;
}

static void test_schema (void) {

  mi_pool *pool = mi_pool_new();
  mi_node *none = mi_node_new(pool, MI_T_LIST, 0), *all = NULL, *names = NULL, *res = NULL;

  CHECK(mieco_call(".schema", none, pool, &all) == MIECO_OK && all->n > 380);
  CHECK(mieco_call(".schema_functions", none, pool, &names) == MIECO_OK && names->n == all->n);
  for (size_t f = 0; f < all->n; f++) {
    const mi_node *e = all->v.list[f], *params = mi_node_get(e, "params");
    CHECK(strcmp(mi_node_get(e, "fn")->v.s[0], names->v.s[f]) == 0 && (!f || strcmp(names->v.s[f - 1], names->v.s[f]) < 0));
    CHECK(mi_node_get(e, "schema_version")->v.i[0] >= 1);
    for (size_t k = 0; k < params->n; k++) {
      const mi_node *p = params->v.list[k], *from = mi_node_get(p, "from"), *choices = mi_node_get(p, "choices");
      CHECK(mi_node_get(p, "name") && mi_node_get(p, "type") && mi_node_get(p, "desc"));
      if (from) for (size_t j = 0; j < choices->n; j++) CHECK(mi_node_get(choices->v.list[j], "id")->type == MI_T_STRING);
    }
  }
  CHECK(mi_node_identical(mi_node_copy(pool, all), all));
  CHECK(mieco_call(".schema", texts(pool, "fn", "nope", NULL), pool, &res) == MIECO_INPUT_ERROR && strcmp(mieco_error_arg(), "fn") == 0);
  CHECK(mieco_call(".schema_arg", texts(pool, "fn", "spiec_easi_glasso", "name", "clust", NULL), pool, &res) == MIECO_OK);
  CHECK(mieco_call(".schema_arg", texts(pool, "fn", "plot_mieco_simper", "name", "alpha", NULL), pool, &res) == MIECO_OK && mi_node_get(res, "max")->v.d[0] == 1);

  // Names of methods.
  static const char *const SAID[] = { "Mann-Whitney", "ANCOM-BC2", "adonis", "nope" };
  mi_node *m = mi_node_new(pool, MI_T_LIST, 2);
  mi_node_set(pool, m, 0, "from", mi_node_string(pool, "da_tests"));
  mi_node_set(pool, m, 1, "x", words_of(pool, 4, SAID));
  CHECK(mieco_call(".schema_match", m, pool, &res) == MIECO_OK);
  CHECK(strcmp(res->v.s[0], "da_wilcoxon") == 0 && strcmp(res->v.s[1], "ancombc2") == 0 && !res->v.s[3]);

  // The data: a table of columns, and a summary.
  static const char *const SITE[]    = { "gut", "gut", "oral", "oral", "skin", "skin" }, *const COLUMNS[] = { "site", "ph" };
  static const double      PH[]      = { 5, 6, 7, 5.5, 6.5, 7 };
  mi_node *data = mi_node_new(pool, MI_T_LIST, 2), *rows = mi_node_new(pool, MI_T_INTEGER, 6);
  for (int i = 0; i < 6; i++) rows->v.i[i] = i + 1;
  data->v.list[0] = words_of(pool, 6, SITE);
  data->v.list[1] = mi_node_wrap(pool, MI_T_DOUBLE, PH, 6);
  mi_node_set_attr(pool, data, "names",     words_of(pool, 2, COLUMNS));
  mi_node_set_attr(pool, data, "class",     mi_node_string(pool, "data.frame"));
  mi_node_set_attr(pool, data, "row.names", rows);

  res = asked_of(pool, ".check", "da_test", texts(pool, "test", "Mann-Whitney", "groups", "site", "p_adjust", "bonf", NULL), NULL);
  CHECK(mi_node_get(res, "ok")->v.i[0] == 1 && strcmp(mi_node_get(mi_node_get(res, "args"), "test")->v.s[0], "da_wilcoxon") == 0);
  CHECK(mi_node_get(res, ".same")->n == 1 && strcmp(mi_node_get(res, ".same")->v.s[0], "groups") == 0);

  res = asked_of(pool, ".check", "alpha_test", texts(pool, "test", "alpha_wilcoxon", "groups", "site", NULL), data);
  CHECK(problem_is(res, 0, "groups", "column_levels", "`groups` must have exactly 2 levels when `contrast` is not given and `pairwise` is FALSE: \"site\" has 3 levels."));
  res = asked_of(pool, ".check", "permanova", texts(pool, "groups", "sex", "p_adjust", "x", NULL), data);
  CHECK(problem_is(res, 0, "groups", "unknown_column", "`groups`: the metadata has no column \"sex\". Its columns: site, ph."));
  CHECK(strcmp(mi_node_get(mi_node_get(res, "problems")->v.list[0], "columns")->v.s[0], "sex") == 0);
  res = asked_of(pool, ".check", "dist_test", texts(pool, "test", "permanova", "formula", "~ site + (1 | ph)", NULL), data);
  CHECK(mi_node_get(mi_node_get(res, "problems")->v.list[0], "code") && mi_node_get(res, "ok")->v.i[0] == 0);
  res = asked_of(pool, ".check", "deseq2", none, texts(pool, "values", "proportions", NULL));
  CHECK(mi_node_get(res, "problems")->n == 2 && problem_is(res, 1, NULL, "data_values", "Needs whole-number counts; the table holds proportions."));
  res = asked_of(pool, ".check", "deseq2", none, texts(pool, "values", "reads", NULL));
  CHECK(problem_is(res, 0, "data", "bad_data", "`data$values` must be one of: counts, proportions, abundances."));

  // Which arguments apply, and which methods.
  res = asked_of(pool, ".resolve", "dist_ord", texts(pool, "method", "pcoa", NULL), data);
  const mi_node *params = mi_node_get(res, "params"), *methods = mi_node_get(mi_node_get(res, "choices"), "method");
  CHECK(mi_node_get(mi_node_get(params, "groups"), "active")->v.i[0] == 0 && mi_node_get(mi_node_get(params, "n_axes"), "active")->v.i[0] == 1);
  CHECK(methods && mi_node_get(methods, "pcoa")->type == MI_T_NULL);
  CHECK(mi_node_identical(mi_node_copy(pool, res), res));
  mi_pool_free(pool);
}


//======================================================
// A data frame whose columns have no names, or lack one
// (R's unname()): numbered, or "NA"; and never compared
// as a NULL. A table of slam's class without `dimnames`.
//======================================================
static void test_nameless (void) {
  mi_pool *pool = mi_pool_new();
  static const double y[8] = { 1, 3, 2, 5, 4, 7, 6, 9 }, age[8] = { 20, 31, 25, 48, 39, 60, 52, 70 };
  static const int    ids[8] = { 1, 2, 3, 4, 5, 6, 7, 8 };
  mi_node *data = mi_node_new(pool, MI_T_LIST, 2), *args = mi_node_new(pool, MI_T_LIST, 3), *res = NULL, *names;
  data->v.list[0] = mi_node_wrap(pool, MI_T_DOUBLE, age, 8);
  data->v.list[1] = mi_node_wrap(pool, MI_T_DOUBLE, y, 8);
  mi_node_set_attr(pool, data, "row.names", mi_node_wrap(pool, MI_T_INTEGER, ids, 8));
  mi_node_set_attr(pool, data, "class",     mi_node_string(pool, "data.frame"));
  mi_node_set(pool, args, 0, "x",       mi_node_wrap(pool, MI_T_DOUBLE, y, 8));
  mi_node_set(pool, args, 1, "formula", formula_node(pool, "~ V1"));
  mi_node_set(pool, args, 2, "data",    data);
  CHECK(mieco_call("alpha_lm", args, pool, &res) == MIECO_OK && res && res->n > 0);
  mi_node_set(pool, args, 1, "formula", formula_node(pool, "~ age"));
  CHECK(mieco_call("alpha_lm", args, pool, &res) == MIECO_INPUT_ERROR);
  names = mi_node_new(pool, MI_T_STRING, 2);
  names->v.s[0] = "age";
  names->v.s[1] = NULL;
  mi_node_set_attr(pool, data, "names", names);
  CHECK(mieco_call("alpha_lm", args, pool, &res) == MIECO_OK && res && res->n > 0);

  // Two levels of a split, in one of which the third feature is absent.
  static const int    i[14] = { 1, 2, 3, 4, 5, 6, 7, 8, 1, 2, 3, 4, 5, 6 }, j[14] = { 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 3, 3, 2, 2 };
  static const double v[14] = { 5, 7, 3, 9, 4, 8, 6, 2, 3, 1, 4, 6, 2, 5 };
  static const char *const two[8] = { "a", "b", "a", "b", "a", "b", "a", "b" }, *const half[8] = { "p", "p", "p", "p", "q", "q", "q", "q" };
  mi_node *slam = mi_node_new(pool, MI_T_LIST, 5), *da = mi_node_new(pool, MI_T_LIST, 4);
  mi_node_set(pool, slam, 0, "i", mi_node_wrap(pool, MI_T_INTEGER, i, 14));
  mi_node_set(pool, slam, 1, "j", mi_node_wrap(pool, MI_T_INTEGER, j, 14));
  mi_node_set(pool, slam, 2, "v", mi_node_wrap(pool, MI_T_DOUBLE, v, 14));
  mi_node_set(pool, slam, 3, "nrow", mi_node_integer(pool, 8));
  mi_node_set(pool, slam, 4, "ncol", mi_node_integer(pool, 3));
  mi_node_set_attr(pool, slam, "class", mi_node_string(pool, "simple_triplet_matrix"));
  mi_node_set(pool, da, 0, "counts", slam);
  mi_node_set(pool, da, 1, "groups", strings(pool, 8, two));
  mi_node_set(pool, da, 2, "split",  strings(pool, 8, half));
  mi_node_set(pool, da, 3, "pseudocount", mi_node_double(pool, 1));
  CHECK(mieco_call("da_ttest", da, pool, &res) == MIECO_OK && res);
  const mi_node *feature = mi_node_get(res, "feature"), *reason = mi_node_get(res, "reason");
  CHECK(feature && feature->n == 6 && strcmp(feature->v.s[5], "3") == 0);
  CHECK(reason && reason->v.s[5] && strncmp(reason->v.s[5], "Absent", 6) == 0);
  mi_pool_free(pool);
}


//======================================================
// What rounding used to decide (plans/perturbation.md,
// "Mended"), with noise in the last bits as another
// maths library has it.
//======================================================
static double noisy (double x, int noise, int k) { return x * (1 + noise * DBL_EPSILON * ((k * 7 + noise) % 5 - 2)); }

static void test_mended_inner (void) {

  // NA wins over NaN, whichever is first.
  CHECK(mi_is_na(mi_plus(NAN, MI_NA_REAL)) && mi_is_na(mi_plus(MI_NA_REAL, NAN)) && !mi_is_na(mi_plus(NAN, 1)) && mi_isnan(mi_plus(1, NAN)) && mi_plus(1, 2) == 3);
  double both[3] = { 1, NAN, 2 };
  CHECK(!mi_is_na(mi_sum(both, 3, 0)));
  both[2] = MI_NA_REAL;
  CHECK(mi_is_na(mi_sum(both, 3, 0)) && mi_is_na(mi_mean(both, 3, 0)));

  // Values that are one but for rounding.
  for (int noise = 0; noise < 4; noise++) {
    double x[8], work[8];
    for (int i = 0; i < 8; i++) x[i] = noisy(i % 3 - 1.25, noise, i);
    x[5] = NAN;
    mi_snap(x, 8, 0, work);
    CHECK(x[0] == x[3] && x[0] == x[6] && x[1] == x[4] && x[1] == x[7] && x[2] > x[1] && x[1] > x[0] && mi_isnan(x[5]));
  }

  // A quantile regression with many optima (two groups of 4, and tau = 1/2): the same one of
  // them, whatever the last bits of the response.
  enum { N = 8, P = 2 };
  static const double y[N] = { 0.1, 0.3, 0.7, 0.9, 0.3, 0.3, 0.7, 1.1 };
  double b0[P] = { 0, 0 };
  for (int noise = 0; noise < 4; noise++) {
    double X[N * P], yn[N], b[P], *work = (double *) mi_alloc(rqs_work_doubles(N, P), sizeof(double));
    int    basis[P] = { -1, -1 }, *iwork = (int *) mi_alloc(rqs_work_ints(N, P), sizeof(int));
    for (int i = 0; i < N; i++) { X[i] = 1; X[i + N] = i >= 4; yn[i] = noisy(y[i], noise, i); }
    CHECK(rqs_fit(N, P, X, yn, 0.5, NULL, NULL, basis, b, work, iwork) >= 0);
    if (!noise) memcpy(b0, b, sizeof b0);
    CHECK(fabs(b[0] - b0[0]) < 1e-14 && fabs(b[1] - b0[1]) < 1e-14);
  }
}

static void test_mended (void) {

  if (MI_GUARD()) test_mended_inner();
  CHECK(mi_end() == MI_OK);

  // Distances of samples with an NA, a NaN, both, and neither.
  mi_hooks_t others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&others);
  mi_pool *pool = mi_pool_new();
  mi_node *none = mi_node_new(pool, MI_T_LIST, 0), *res = NULL;
  const double na = MI_NA_REAL, x[15] = { 1, na, 2, na, 3,   4, 1, NAN, NAN, 1,   2, 5, 1, 1, 2 };
  static const int kind[5] = { 0, 2, 1, 2, 0 };
  static const char *const FNS[] = { "bray", "cao", "canberra", "chebyshev", "gower", "jaccard", "jensen", "lorentzian", "minkowski", "topsoe", NULL };
  for (int f = 0; FNS[f]; f++) {
    CHECK(mieco_call(FNS[f], more_args(pool, none, "counts", flat(pool, x, 5, 3), NULL), pool, &res) == MIECO_OK);
    int k = 0, bad = 0;
    for (int i = 0; i < 4; i++) for (int j = i + 1; j < 5; j++, k++) {
      int want = kind[i] > kind[j] ? kind[i] : kind[j], got = mi_is_na(res->v.d[k]) ? 2 : mi_isnan(res->v.d[k]);
      bad += want != got;
    }
    if (bad) { n_fail++; fprintf(stderr, "FAILED %s(): %d distances of samples with missing values\n", FNS[f], bad); }
  }

  // A design whose columns say the same.
  double counts[12 * 3];
  for (int i = 0; i < 36; i++) counts[i] = (i * 37) % 101 + 5;
  mi_node *data = mi_node_new(pool, MI_T_LIST, 2), *one = mi_node_new(pool, MI_T_DOUBLE, 12), *two = mi_node_new(pool, MI_T_DOUBLE, 12), *numbers = mi_node_new(pool, MI_T_INTEGER, 12);
  for (int i = 0; i < 12; i++) { one->v.d[i] = i * 5 % 12; two->v.d[i] = 2 * one->v.d[i]; numbers->v.i[i] = i + 1; }
  mi_node_set(pool, data, 0, "age",   one);
  mi_node_set(pool, data, 1, "twice", two);
  mi_node_set_attr(pool, data, "row.names", numbers);
  mi_node_set_attr(pool, data, "class",     mi_node_string(pool, "data.frame"));
  static const char *const MODELS[] = { "edger", "edger_lrt", "deseq2", "corncob", "ancombc", NULL };
  for (int f = 0; MODELS[f]; f++) {
    CHECK(mieco_call(MODELS[f], more_args(pool, none, "counts", flat(pool, counts, 12, 3), "formula", formula_node(pool, "~ age + twice"), "data", data, NULL), pool, &res) == MIECO_INPUT_ERROR);
    CHECK(strstr(mieco_error(), "'twice' is a combination of its other columns") != NULL && mieco_error_arg() && strcmp(mieco_error_arg(), "formula") == 0);
  }
  mi_pool_free(pool);
}



//======================================================
// A hull is its corners, from the leftmost and lowest,
// whatever rounding makes of points on its sides.
//======================================================
static void test_hull_inner (void) {
  // Corners first, then points on the sides (level at the left too) and
  // corners again, each moved by a rounding error or two.
  static const double X[12] = { 0, 3, 5, 0, 1, 2, 4, 0, 0, 5, 3, 1 }, Y[12] = { 0, 0, 2, 4, 0, 0, 1, 1, 3, 2, 0, 1 };
  uint32_t r = 12345;
  for (int rep = 0; rep < 500; rep++) {
    double z[24], far = rep % 2 ? 100 : 0;
    int    at[14];
    for (int i = 0; i < 24; i++) {
      double v = (i < 12 ? X[i] / 7 : Y[i - 12] / 7) + far;
      r = r * 1664525u + 1013904223u;
      z[i] = v + ((int) (r >> 16) % 3 - 1) * (far ? 2e-14 : 2e-16);
    }
    int ok = ov_hull(z, 12, at) == 4;
    for (int k = 0; k < 4 && ok; k++) ok = fabs(z[at[k]] - far - X[k] / 7) < 1e-12 && fabs(z[12 + at[k]] - far - Y[k] / 7) < 1e-12;
    CHECK(ok);
    if (!ok) return;
  }
}
static void test_hull (void) {
  if (MI_GUARD()) test_hull_inner();
  CHECK(mi_end() == MI_OK);
}


//======================================================
// The axes of tied eigenvalues (lz_tied_axes()), with the
// last bits of what they are made from moved about.
//======================================================
static void test_tied_inner (void) {
  enum { N = 16, M = 200 };
  uint32_t r = 54321;
#define NUDGE(v) (r = r * 1664525u + 1013904223u, (v) * (1 + ((int) (r >> 16) % 3 - 1) * 2.220446049250313e-16))

  // The distances in a 4 x 4 grid. Its two axes tie: the first is that of the first
  // corner, -(a + b), and the next what is left of the second sample, a - b.
  double root = sqrt(0.5), want[2 * N];
  for (int i = 0; i < N; i++) {
    double a = i % 4 - 1.5, b = i / 4 - 1.5;
    want[i]     = -(a + b) * root;
    want[i + N] = (a - b) * root;
  }
  for (int rep = 0; rep < 20; rep++) {
    double d[N * (N - 1) / 2], x[2 * N], eig[2], res[2];
    int    q = 0, steps, ok;
    for (int j = 0; j < N; j++) for (int i = j + 1; i < N; i++) {
      double a = i % 4 - j % 4, b = i / 4 - j / 4;
      d[q++] = NUDGE(sqrt(a * a + b * b));
    }
    for (int k = 1; k <= 2; k++) {
      (void) pcoa_axes(d, N, k, 1 + rep % 2, x, eig, res, &steps, &ok);
      CHECK(ok && within(x, want, N * k, 1e-12) && within(eig, (double[]) { 20, 20 }, k, 1e-12));
    }

    // Its maps: every one of 15, whose values are as many ties (R/dbmem.r, stored).
    dbmem_t m;
    dbmem_maps(d, N, NAN, AUTOCOR_POSITIVE, 1 + rep % 2, &m);
    CHECK(m.k == 5 && m.converged && fabs(m.moran[0] - m.moran[1]) < 1e-12 && m.vectors[0] > 0 && fabs(m.vectors[N]) < 1e-12);
    CHECK(fabs(m.vectors[0] - 4 * 0.31622776601683794) < 1e-12 && fabs(m.vectors[N + 1] - 0.63245553203367588) < 1e-12);
  }

  // Samples all as far from each other: one tie of M - 1, whose axes are found one by one.
  double *d = (double *) mi_alloc(M * (M - 1) / 2, sizeof(double)), *x = (double *) mi_alloc(2 * M, sizeof(double)), eig[2], res[2];
  int     steps, ok;
  for (int i = 0; i < M * (M - 1) / 2; i++) d[i] = NUDGE(1.0);
  (void) pcoa_axes(d, M, 2, 2, x, eig, res, &steps, &ok);
  CHECK(ok);
  double own = sqrt(0.5 * (M - 1) / M), next = sqrt(0.5 * (M - 2) / (M - 1));
  CHECK(fabs(x[0] - own) < 1e-12 && fabs(x[1] + own / (M - 1)) < 1e-12 && fabs(x[M - 1] + own / (M - 1)) < 1e-12);
  CHECK(fabs(x[M]) < 1e-12 && fabs(x[M + 1] - next) < 1e-12 && fabs(x[M + 2] + next / (M - 2)) < 1e-12);

  // eigen() and svd() of ties: 2 I + 1 1' (5, 2, 2), and an orthogonal matrix, three times.
  double A[9], val[3], vec[9], u[9], v[9], work[15], h[3] = { 1, 2, 2 };
  for (int i = 0; i < 9; i++) A[i] = NUDGE(i % 4 ? 1.0 : 3.0);
  A[3] = A[1]; A[6] = A[2]; A[7] = A[5];
  CHECK(la_eigen(A, 3, val, vec, work) == LA_OK && within(val, (double[]) { 5, 2, 2 }, 3, 1e-14));
  double s2 = sqrt(0.5), s3 = sqrt(1.0 / 3), s6 = sqrt(1.0 / 6);
  CHECK(within(vec, (double[]) { s3, s3, s3, 2 * s6, -s6, -s6, 0, s2, -s2 }, 9, 1e-14));
  for (int j = 0; j < 3; j++) for (int i = 0; i < 3; i++) A[i + 3 * j] = NUDGE(3 * ((i == j) - 2 * h[i] * h[j] / 9));
  CHECK(la_svd(A, 3, 3, val, u, v) == LA_OK && within(val, (double[]) { 3, 3, 3 }, 3, 1e-14));
  for (int i = 0; i < 9; i++) CHECK(fabs(v[i] - (i % 4 == 0)) < 1e-14 && fabs(u[i] - A[i] / 3) < 1e-14);
}
static void test_tied (void) {
  if (MI_GUARD()) test_tied_inner();
  CHECK(mi_end() == MI_OK);
}


// Neighbours whose distances tie but for rounding (MI_TIE): on a grid, whose squared
// distances are whole numbers, those of the smallest, the first sample first.
static void test_tied_neighbours_inner (void) {
  enum { SIDE = 9, N = SIDE * SIDE };
  uint32_t r = 987654;
  static double d[N * (N - 1) / 2], geo[N * (N - 1) / 2], geo1[N * (N - 1) / 2];
  static int    mem[N];
  for (int rep = 0; rep < 12; rep++) {
    int q = 0, bad = 0, self = rep % 2, k = (int[]) { 1, 4, 9, 30, N - 1 }[rep % 5];
    for (int j = 0; j < N; j++) for (int i = j + 1; i < N; i++) {
      double a = i % SIDE - j % SIDE, b = i / SIDE - j / SIDE;
      d[q++] = NUDGE(sqrt(a * a + b * b) / 3);
    }
    int    *idx = (int *)    mi_alloc((size_t) N * k, sizeof(int));
    double *dd  = (double *) mi_alloc((size_t) N * k, sizeof(double));
    knn_from_dist(d, N, k, self, idx, dd, 1 + rep % 3);
    for (int i = 0; i < N; i++) {
      int at = 0;
      for (int sq = self ? 0 : 1; at < k; sq++) for (int j = 0; j < N && at < k; j++) {
        int a = i % SIDE - j % SIDE, b = i / SIDE - j / SIDE;
        if (a * a + b * b != sq) continue;
        bad += idx[i * k + at] != j || fabs(dd[i * k + at] - sqrt((double) sq) / 3) > 1e-14;
        at++;
      }
    }
    CHECK(bad == 0);

    // Isomap's graph: of the 4 nearest, and of those within a third.
    isomap_t g;
    isomap_geodesics(d, N, rep % 2 ? 4 : 0, 1.0 / 3, 1 + rep % 3, 1e6, 10, 65536, 1, geo, mem, &g);
    CHECK(g.components == 1 && (rep % 2 || g.n_edges == 2 * SIDE * (SIDE - 1)));
    if (rep % 2) continue;
    if (!rep) memcpy(geo1, geo, sizeof(geo));
    CHECK(within(geo, geo1, N * (N - 1) / 2, 1e-13) && fabs(geo[N - 2] - 2.0 * (SIDE - 1) / 3) < 1e-13);
  }

  // Two ellipses that are circles but for rounding, and touch: all of both.
  for (int by = -8; by <= 8; by++) {
    double a = 1.3, b = 0.9, out[3];
    double shapes[10] = { 0, (a + b) * (1 + by * 1.1102230246251565e-16), 0, 0, a * (1 + 1e-14), b * (1 + 1e-14), a, b, 1, 2 };
    euler_shape_areas(shapes, 2, out);
    CHECK(fabs(out[0] - 3.14159265358979323846 * a * a) < 1e-6 && fabs(out[1] - 3.14159265358979323846 * b * b) < 1e-6 && fabs(out[2]) < 1e-6);
  }
}

static void test_tied_neighbours (void) {
  if (MI_GUARD()) test_tied_neighbours_inner();
  CHECK(mi_end() == MI_OK);
}

//======================================================
// The eigen-solver on distances of low rank and noise, as of points in a plane that were
// written with 9 digits (LZ_SMALL, lanczos.c): some steps, where it took all 10,000 it may
// and did not converge. For blocks of 4 and of more (k > 4). And so phate(), whose
// potential distances are of low rank after a long walk, by the times that the solver
// asks for an interrupt.
//======================================================
static int solver_steps;
static int count_steps (void) { solver_steps++; return 0; }

static void test_low_rank_inner (void) {
  enum { N = 120 };
  static double x[2 * N], d[N * (N - 1) / 2], e[N * (N - 1) / 2], exact[6 * N], points[6 * N];
  uint32_t r = 24680;
  for (int i = 0; i < 2 * N; i++) { r = r * 1664525u + 1013904223u; x[i] = (r >> 8) / 1677721.6; }
  for (int j = 0, q = 0; j < N; j++) for (int i = j + 1; i < N; i++, q++) d[q] = sqrt((x[i] - x[j]) * (x[i] - x[j]) + (x[N + i] - x[N + j]) * (x[N + i] - x[N + j]));
  for (int k = 2; k <= 6; k += 4) for (int digits = 7; digits <= 11; digits++) {
    double eig[6], res[6], unit = pow(10, digits - 1);
    int    steps, ok;
    (void) pcoa_axes(d, N, 2, 1, exact, eig, res, &steps, &ok);
    for (int q = 0; q < N * (N - 1) / 2; q++) e[q] = floor(d[q] * unit + 0.5) / unit;
    (void) pcoa_axes(e, N, k, 1 + digits % 2, points, eig, res, &steps, &ok);
    if (!(ok && steps <= (k == 2 ? 10 : 200))) fprintf(stderr, "  %d axes, %d digits: %d steps\n", k, digits, steps);
    CHECK(ok && steps <= (k == 2 ? 10 : 200));
    CHECK(res[0] < 1e-13 && res[1] < 1e-13 && within(points, exact, 2 * N, 100 / unit));
  }
}

static void test_low_rank (void) {
  if (MI_GUARD()) test_low_rank_inner();
  CHECK(mi_end() == MI_OK);

  enum { WIDE = 12, N = WIDE * 7 };
  static double d[N * (N - 1) / 2];
  mi_hooks_t mine = { .warning = no_warning, .message = no_message, .interrupted = count_steps }, others = { .warning = keep_warning, .message = keep_message };
#ifdef MIECO_TEST_WRAP
  others.interrupted = interrupted;
#endif
  mi_set_hooks(&mine);
  for (int j = 0, q = 0; j < N; j++) for (int i = j + 1; i < N; i++) { double a = i % WIDE - j % WIDE, b = i / WIDE - j / WIDE; d[q++] = sqrt(a * a + b * b); }
  for (int t = 40; t <= 60; t += 20) {
    mi_pool *pool = mi_pool_new();
    mi_node *dm = mi_node_wrap(pool, MI_T_DOUBLE, d, N * (N - 1) / 2), *none = mi_node_new(pool, MI_T_LIST, 0), *res = NULL;
    mi_node_set_attr(pool, dm, "Size", mi_node_integer(pool, N));
    mi_node_set_attr(pool, dm, "class", mi_node_string(pool, "dist"));
    solver_steps = 0;
    CHECK(once_call("phate", more_args(pool, none, "dm", dm, "t", mi_node_integer(pool, t), "n_neighbors", mi_node_integer(pool, 15), NULL), pool, &res) == MIECO_OK);
    if (solver_steps > 200) fprintf(stderr, "  phate(t = %d): %d steps\n", t, solver_steps);
    CHECK(solver_steps > 0 && solver_steps <= 200);
    mi_pool_free(pool);
  }
  mi_set_hooks(&others);
}

//======================================================
// umap() and phate() of a grid, whose layouts hung on the last bits of the distances,
// and largevis()'s start
// (plans/perturbation.md, "UMAP's start", "PHATE's saddles"): the same with those
// moved, again, and for any number of threads.
//======================================================
static void test_determined_layouts (void) {
  enum { MOST = 100 };
  static const struct { const char *fn; int wide, high, epochs; double tol; } GRIDS[] = { { "umap", 10, 10, 500, 0 }, { "largevis", 10, 10, 0, 0 }, { "phate", 12, 7, -1, 1e-9 } };
  static double d[MOST * (MOST - 1) / 2];
  uint32_t      r = 13579;
  mi_hooks_t mine = { .warning = no_warning, .message = no_message }, others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&mine);
  for (int f = 0; f < 3; f++) {
    mi_pool *pool = mi_pool_new();
    double   first[2 * MOST];
    int      wide = GRIDS[f].wide, n = wide * GRIDS[f].high;
    for (int rep = 0; rep < 8; rep++) {
      int q = 0;
      for (int j = 0; j < n; j++) for (int i = j + 1; i < n; i++) {
        double a = i % wide - j % wide, b = i / wide - j / wide, v = sqrt(a * a + b * b);
        d[q++] = rep < 3 ? v : NUDGE(v);
      }
      mi_node *dm = mi_node_wrap(pool, MI_T_DOUBLE, d, (size_t) (n * (n - 1) / 2)), *none = mi_node_new(pool, MI_T_LIST, 0), *res = NULL;
      mi_node_set_attr(pool, dm, "Size", mi_node_integer(pool, n));
      mi_node_set_attr(pool, dm, "class", mi_node_string(pool, "dist"));
      CHECK(mieco_call(GRIDS[f].fn, more_args(pool, none, "dm", dm, "cpus", mi_node_integer(pool, 1 + rep % 3), GRIDS[f].epochs < 0 ? NULL : "n_epochs", mi_node_integer(pool, GRIDS[f].epochs), NULL), pool, &res) == MIECO_OK);
      if (!res || res->n != (size_t) (2 * n)) { CHECK(0); break; }
      if (!rep) memcpy(first, res->v.d, (size_t) (2 * n) * sizeof(double));
      CHECK(within(res->v.d, first, 2 * n, rep < 3 ? 0 : GRIDS[f].tol));
    }
    mi_pool_free(pool);
  }
  mi_set_hooks(&others);
}
#undef NUDGE


// The functions of plans/core_remaining.md (call_space.c, call_sensitivity.c, and those
// that joined call_beta.c, call_longitudinal.c and call_power.c): each call's result, R's.
static void test_remaining (void) {
  static const int         dim[2] = { 12, 6 }, two_cols[2] = { 12, 2 }, pi_dim[2] = { 2, 3 };
  static const char *const two[12] = { "a", "b", "a", "b", "a", "b", "a", "b", "a", "b", "a", "b" }, *const id[12] = { "p", "p", "p", "p", "q", "q", "q", "q", "r", "r", "r", "r" };
  static const char *const taxa[6] = { "t1", "t2", "t3", "t4", "t5", "t6" }, *const metrics[2] = { "first", "second" };
  static const digest_t TABLES[] = {
    { "beta_partition", 207, 186.18181818181816 },
    { "beta_partition index=bray norm=percent clust=average", 243, 1216.4144255590122 },
    { "beta_partition index=ruzicka split=two", 279, 2650.4946551140874 },
    { "beta_partition_multi index=jaccard", 4, 51.028169014084504 },
    { "beta_partition_multi index=bray n_sites=4 n_draws=9 seed=2", 41, 208.90214657989077 },
    { "beta_partition_multi index=soergel n_sites=3 n_draws=5 split=two", 163, 1000.0541307701216 },
    { "composition_power groups=two n_draws=9 sizes=4", 28, 107.47966135016895 },
    { "composition_power groups=id n_draws=5 df=test seed=3", 71, 983.62998184321168 },
    { "da_sensitivity test=ttest groups=two", 1004, 11547.828923435389 },
    { "da_sensitivity test=da_lm formula=~two+num zeros=TRUE norm=TRUE crossed=TRUE", 5078, 126548.33331659921 },
    { "da_sensitivity test=linda groups=two", 1276, 10527.057471387574 },
    { "da_sensitivity test=ancombc2 groups=two pseudocount=TRUE", 1704, 13849.13283813461 },
    { "da_sensitivity test=lefse groups=two", 499, 72489226.865167588 },
  };
  static const digest_t VALUES[] = {
    { "subject_summary subjects=id", 9, 176.01739871925267 },
    { "subject_summary subjects=id states=num measure=slope", 9, 20.713110098703098 },
    { "subject_summary subjects=id states=num measure=auc", 9, 174.74123343587493 },
    { "subject_summary subjects=id states=num measure=change baseline=2", 10, 70.881606333109133 },
  };
  static const digest_t PLACES[] = {
    { "geo_dist", 70, 1172940.4340104253 },
    { "geo_dist method=geodesic units=m", 69, 1127347952.7897611 },
    { "dbmem", 59, 155.48906549326449 },
    { "dbmem autocor=all threshold=60", 157, 248.4765962955365 },
    { "moran_i x=num permutations=19", 30, 179.54756414123136 },
    { "moran_i x=num permutations=9 style=variance alternative=two.sided seed=4", 20, 142.92300598753758 },
  };
  static const digest_t GIVEN[] = { { "composition_power theta=0.05 depths=200 sizes=5 n_draws=9", 20, 80.445725242097708 } };
  mi_hooks_t mine = { .warning = no_warning, .message = no_message }, others = { .warning = keep_warning, .message = keep_message };
  mi_set_hooks(&mine);
  mi_pool *pool = mi_pool_new();
  double   x[72], num[12], y[24], at[24], pi[6] = { 0.5, 0.4, 0.3, 0.4, 0.2, 0.2 };
  for (int k = 0; k < 72; k++) x[k] = (k * 7919 % 41) * (k % 4 != 1) + (k % 12) * (k / 12 % 2) * (k % 2);
  for (int i = 0; i < 12; i++) { num[i] = (i * i) % 7; y[i] = (i * 31) % 17 + (i % 2) * 3.5; y[12 + i] = sqrt(i + 1) - (i % 2); at[i] = (i * 53) % 90 - 30 + i / 8.0; at[12 + i] = (i * 29) % 60 - 20; }
  mi_node *tab = mi_node_wrap(pool, MI_T_DOUBLE, x, 72), *dn = mi_node_new(pool, MI_T_LIST, 2), *names = mi_node_new(pool, MI_T_LIST, 2);
  mi_node *alpha = mi_node_wrap(pool, MI_T_DOUBLE, y, 24), *space = mi_node_wrap(pool, MI_T_DOUBLE, at, 24), *props = mi_node_wrap(pool, MI_T_DOUBLE, pi, 6), *data = mi_node_new(pool, MI_T_LIST, 3);
  mi_node_set(pool, dn, 1, NULL, strings(pool, 6, taxa));
  mi_node_set_attr(pool, tab, "dim", integers(pool, 2, dim));
  mi_node_set_attr(pool, tab, "dimnames", dn);
  mi_node_set(pool, names, 1, NULL, strings(pool, 2, metrics));
  mi_node_set_attr(pool, alpha, "dim", integers(pool, 2, two_cols));
  mi_node_set_attr(pool, alpha, "dimnames", names);
  mi_node_set_attr(pool, space, "dim", integers(pool, 2, two_cols));
  mi_node_set_attr(pool, props, "dim", integers(pool, 2, pi_dim));
  mi_node_set(pool, data, 0, "two", strings(pool, 12, two));
  mi_node_set(pool, data, 1, "id",  strings(pool, 12, id));
  mi_node_set(pool, data, 2, "num", mi_node_wrap(pool, MI_T_DOUBLE, num, 12));
  mi_node_set_attr(pool, data, "class", mi_node_string(pool, "data.frame"));
  static const char *const OF_COUNTS[] = { "counts", "data", NULL }, *const OF_X[] = { "x", "data", NULL }, *const OF_SPACE[] = { "space", "data", NULL }, *const OF_PI[] = { "pi", NULL };
  mi_node *const table[] = { tab, data }, *const values[] = { alpha, data }, *const places[] = { space, data }, *const given[] = { props };
#define DIGESTS(cases, names, of) run_digests(cases, sizeof(cases) / sizeof(cases[0]), pool, names, of)
  DIGESTS(TABLES, OF_COUNTS, table);
  DIGESTS(VALUES, OF_X,      values);
  DIGESTS(PLACES, OF_SPACE,  places);
  DIGESTS(GIVEN,  OF_PI,     given);
#undef DIGESTS

  // What they refuse.
  mi_node *none = mi_node_new(pool, MI_T_LIST, 0), *res = NULL;
  CHECK(mieco_call("geo_dist", more_args(pool, none, "space", space, "radius", mi_node_double(pool, 6371008.8), NULL), pool, &res) == MIECO_INPUT_ERROR);
  CHECK(strcmp(mieco_error(), "`radius` is in kilometres, and 6371009 km is more than any planet's: for a radius in metres, divide by 1000 (geosphere's 6378137 m is 6378.137).") == 0);
  CHECK(mieco_call("moran_i", more_args(pool, none, "x", mi_node_string(pool, "num"), "space", space, NULL), pool, &res) == MIECO_INPUT_ERROR);
  CHECK(mieco_error_arg() && strcmp(mieco_error_arg(), "x") == 0);
  CHECK(mieco_call("da_sensitivity", more_args(pool, none, "counts", tab, "test", mi_node_string(pool, "indicator_species"), NULL), pool, &res) == MIECO_INPUT_ERROR);
  CHECK(strncmp(mieco_error(), "`indicator_species` has no settings that da_sensitivity() can vary. Methods that have: ancom, ancombc,", 100) == 0);
  mi_set_hooks(&others);
  mi_pool_free(pool);
}

// What mieco has (call_registry.c), and what a result's record and its table say
// (call_methods.c, call_reread.c). The texts are R's, of 2026-12-30.
static void test_small (void) {
  mi_pool *pool = mi_pool_new();
  mi_node *none = mi_node_new(pool, MI_T_LIST, 0), *res = NULL, *d = NULL, *t = NULL;
#define WORD(s) mi_node_string(pool, s)
#define CALL(fn, ...) mieco_call(fn, more_args(pool, none, __VA_ARGS__, NULL), pool, &res)
#define SAYS(s) CHECK(strcmp(mieco_error(), s) == 0)

  // The registries.
  CHECK(mieco_call("list_wrappers", none, pool, &res) == MIECO_OK && mi_node_get(res, "wrapper")->n == 11);
  CHECK(CALL("list_methods", "wrapper", WORD("normalize")) == MIECO_OK && strcmp(mi_node_get(res, "design")->v.s[0], "none") == 0);
  CHECK(CALL("list_metrics", "div", WORD("alpha"), "val", WORD("id"), "phylo", mi_node_logical(pool, 1)) == MIECO_OK && res->type == MI_T_STRING && res->n > 5);
  CHECK(CALL("list_metrics", "val", WORD("list")) == MIECO_OK && strcmp(mi_node_get(mi_node_get(res, "faith"), "func")->v.s[0], "faith") == 0);
  CHECK(mi_node_get(mi_node_get(res, "faith"), "phylo")->type == MI_T_LOGICAL && mi_node_get(mi_node_get(res, "faith"), "phylo")->v.i[0] == 1 && mi_node_get(mi_node_get(res, "faith"), "params")->n > 2);
  CHECK(CALL("list_da_tests", "val", WORD("func"), "nm", mi_node_null(pool)) == MIECO_OK && !mi_node_attr(res, "names"));
  CHECK(CALL("list_norms", "nm", WORD("id"), "kind", WORD("log_ratio")) == MIECO_OK && strcmp(mi_node_attr(res, "row.names")->v.s[0], "clr") == 0);
  CHECK(CALL("list_dist_tests", "groups", WORD("numeric"), "val", WORD("id")) == MIECO_OK && res->n >= 3);
  CHECK(CALL("list_gradients", "kind", WORD("diverging")) == MIECO_OK && strlen(mi_node_get(res, "colors")->v.s[0]) == 9 * 8 - 1);
  CHECK(CALL("list_metrics", "div", WORD("gamma")) == MIECO_INPUT_ERROR);
  SAYS("`div` must be 'alpha', 'beta' or NA.");
  CHECK(CALL("list_metrics", "phylo", WORD("yes")) == MIECO_INPUT_ERROR);
  SAYS("Invalid value for `phylo`: yes\nOptions are: NULL, FALSE, TRUE.");
  CHECK(CALL("list_references", "keys", WORD("bray1957")) == MIECO_OK && mi_node_get(res, "year")->v.i[0] == 1957);
  CHECK(strcmp(mi_node_get(res, "authors")->v.s[0], "Bray, J. R., & Curtis, J. T.") == 0 && strcmp(mi_node_get(res, "source")->v.s[0], "Ecological Monographs") == 0);
  CHECK(strcmp(mi_node_get(res, "doi")->v.s[0], "10.2307/1942268") == 0);
  CHECK(CALL("list_references", "keys", WORD("nobody")) == MIECO_INPUT_ERROR);

  // One method, by any of its names.
#define FINDS(fn, arg, word, id) CHECK(CALL(fn, arg, WORD(word)) == MIECO_OK && res && strcmp(mi_node_get(res, "id")->v.s[0], id) == 0)
  FINDS("match_metric",           "metric", "otus",             "observed");
  FINDS("match_metric",           "metric", "Bray Curtis",      "bray");
  FINDS("match_metric",           "metric", "Chao1",            "chao1");   // (By its letters, an alias of another too.)
  FINDS("match_norm",             "norm",   "TSS",              "percent");
  FINDS("match_dist_ord",         "method", "cap",              "capscale");
  FINDS("match_count_ord",        "method", "ca",               "ca");
  FINDS("match_dist_test",        "test",   "adonis2",          "permanova");
  FINDS("match_alpha_test",       "test",   "Kruskal-Wallis",   "alpha_kruskal");
  FINDS("match_da_test",          "test",   "ANCOM-BC2",        "ancombc2");
  FINDS("match_da_test",          "test",   "ALDEx3",           "dirmult_lm");
  FINDS("match_feature_assoc",    "method", "rho",              "rho_p");
  FINDS("match_batch_correction", "method", "ComBat-Seq",       "combat_seq");
  FINDS("match_zero_replacement", "method", "Bayes-Laplace",    "bl");
#undef FINDS
  CHECK(strcmp(mi_node_get(res, "func")->v.s[0], "replace_zeros_bl") == 0 && mi_node_get(res, "seed")->type == MI_T_LOGICAL);
  CHECK(CALL("match_metric", "metric", WORD("faith")) == MIECO_OK && mi_node_get(res, "phylo")->type == MI_T_LOGICAL && mi_node_get(res, "phylo")->v.i[0] == 1);
  CHECK(CALL("match_metric", "metric", WORD("bray"), "div", WORD("alpha"), "phylo", mi_node_logical(pool, 1), "weighted", mi_node_logical(pool, 0)) == MIECO_INPUT_ERROR);
  SAYS("`metric = \"bray\"` does not match any option: \nfaith, mntd, mpd");
  CHECK(CALL("match_norm", "norm", WORD("rclr")) == MIECO_OK && mi_node_get(res, "negative")->v.i[0] == 1);
  CHECK(CALL("match_norm", "norm", WORD("c")) == MIECO_INPUT_ERROR);
  SAYS("`norm = \"c\"` matches multiple options: none, chord, clr, chisq, css");
  CHECK(CALL("match_metric", "metric", mi_node_string(pool, NULL)) == MIECO_INPUT_ERROR);
  SAYS("`metric` must not be NA");
  CHECK(CALL("match_dist_test", "test", WORD("anosim"), "groups", WORD("numeric")) == MIECO_INPUT_ERROR);
  SAYS("`test = \"anosim\"` does not match any option: mantel, mantel_partial, mirkat, permanova");
  CHECK(CALL("match_da_test", "test", WORD("MaAsLin")) == MIECO_INPUT_ERROR);
  SAYS("`test = \"MaAsLin\"` matches multiple options: maaslin2, maaslin3");
  CHECK(CALL("match_dist_ord", "method", WORD("pca")) == MIECO_INPUT_ERROR);
  SAYS("`method = \"pca\"`: pca() takes a count table, not distances. Use count_ord(counts, \"pca\"), or call pca() directly.");

  // A history of two steps, and a test of them that is split.
  static const double      x[24]  = { 5, 3, 0, 9, 2, 8, 1, 7, 4, 6, 2, 3, 1, 1, 4, 0, 6, 2, 5, 3, 2, 8, 7, 1 };
  static const char *const two[8] = { "a", "b", "a", "b", "a", "b", "a", "b" }, *const by[8] = { "p", "p", "p", "p", "q", "q", "q", "q" };
  mi_node *tab = matrix_of(pool, x, 8, 3, NULL, NULL);
  CHECK(CALL("bray", "counts", tab, "norm", WORD("percent")) == MIECO_OK);
  d = res;
  CHECK(CALL("pcoa", "dm", d, "n_axes", mi_node_integer(pool, 2)) == MIECO_OK && CALL("methods_text", "x", res) == MIECO_OK);
  CHECK(res && res->n == 3 && strcmp(mi_node_attr(res, "names")->v.s[2], "gower1966") == 0);
  CHECK(res && strncmp(res->v.s[0], "Dissimilarities between samples were measured by Bray-Curtis Dissimilarity (bray(norm = 'percent'); Bray & Curtis 1957). Samples were ordinated by "
                       "Principal Coordinates Analysis (pcoa(n_axes = 2); Gower 1966). Analyses were run with mieco (version ", 247) == 0);
  CHECK(res && strcmp(res->v.s[1], "Bray, J. R., & Curtis, J. T. (1957). An ordination of the upland forest communities of southern Wisconsin. Ecological Monographs, 27(4), 325-349. "
                      "https://doi.org/10.2307/1942268") == 0);
  CHECK(CALL("methods_text", "x", tab) == MIECO_INPUT_ERROR && mieco_error_arg() && strcmp(mieco_error_arg(), "x") == 0);
  mi_node *shan = NULL;
  CHECK(CALL("shannon", "counts", tab) == MIECO_OK);
  shan = res;
  CHECK(CALL("alpha_wilcoxon", "x", shan, "groups", strings(pool, 8, two), "split", strings(pool, 8, by)) == MIECO_OK);
  t = res;
  CHECK(CALL("methods_text", "x", t, "format", WORD("mark")) == MIECO_OK);
  CHECK(res && strstr(res->v.s[0], "Alpha diversity was tested by Wilcoxon Rank-Sum Test (`alpha_wilcoxon(groups = c('a', 'b', 'a', 'b', 'a', 'b', 'a', 'b'), split = "));
  CHECK(res && strstr(res->v.s[0], "), separately in each of 2 levels of a grouping of the samples, with p-values adjusted by Holm's method over all the levels. "));

  // The table of a test, and one level of it.
  CHECK(CALL("alpha_table", "x", t) == MIECO_OK && mi_node_attr(res, "row.names")->n == 2 && strcmp(mi_node_attr(res, "names")->v.s[0], "split") == 0);
  CHECK(res && strcmp(mi_node_get(res, "comparison")->v.s[0], "a vs b") == 0 && strcmp(mi_node_attr(res, "statistic_name")->v.s[0], "w") == 0);
  CHECK(CALL("split_level", "x", t, "level", WORD("q")) == MIECO_OK && mi_node_inherits(res, "mieco") && mi_node_get(res, "metric")->n == 1);
  CHECK(CALL("split_level", "x", t, "level", mi_node_integer(pool, 3)) == MIECO_INPUT_ERROR);
  SAYS("`level` must be a level of 'split' ('p', 'q'), by name or by number.");
  CHECK(CALL("split_level", "x", shan, "level", WORD("q")) == MIECO_INPUT_ERROR);
  CHECK(CALL("da_wilcoxon", "counts", tab, "groups", strings(pool, 8, two), "pseudocount", mi_node_double(pool, 1)) == MIECO_OK);
  CHECK(CALL("da_table", "x", res) == MIECO_OK && mi_node_attr(res, "row.names")->n == 3 && mi_node_attr(res, "log_base")->v.d[0] == exp(1));
  CHECK(CALL("da_table", "x", t) == MIECO_INPUT_ERROR);
  SAYS("`x` must be a result of da_test() or of one of its methods.");
#undef WORD
#undef CALL
#undef SAYS
  mi_pool_free(pool);
}

// Figures as files (figure_file.h): the parts of a PDF and of a PNG, and what is in them.
static uint32_t file_word (const int *b) { return (uint32_t) b[0] << 24 | (uint32_t) b[1] << 16 | (uint32_t) b[2] << 8 | (uint32_t) b[3]; }
static uint32_t file_crc (const char *s, size_t n) {
  uint32_t crc = 0xFFFFFFFFu;
  for (size_t k = 0; k < n; k++) {
    crc ^= (unsigned char) s[k];
    for (int j = 0; j < 8; j++) crc = crc & 1 ? 0xEDB88320u ^ crc >> 1 : crc >> 1;
  }
  return ~crc;
}
// What a zlib stream whose `size` bytes are known holds: its data in a gzipped file. NULL: damaged.
static char *file_unzip (const char *z, size_t n, const char *plain, size_t size) {
  char    *g = (char *) mi_alloc(n + 12, 1), *out;
  uint32_t end[2] = { file_crc(plain, size), (uint32_t) size };
  memcpy(g, "\x1f\x8b\x08\0\0\0\0\0\0\x03", 10);
  memcpy(g + 10, z + 2, n - 6);
  for (int k = 0; k < 8; k++) g[n + 4 + (size_t) k] = (char) (end[k / 4] >> (8 * (k % 4)) & 255);
  size_t m;
  out = mi_gunzip(g, n + 12, &m);
  return out && m == size ? out : NULL;
}

typedef struct { const fig_fonts_t *f; double wide; int n, boxes; } file_letters_t;
static void file_measure (void *ctx, const fig_letters_t *l) {
  file_letters_t *t = (file_letters_t *) ctx;
  for (int k = 0; k < l->n; k++) t->wide += fig_advance(&t->f->font[l->bold], l->glyph[k]) * l->stretch;
  t->n     += l->n;
  t->boxes += l->stretch != 1;
}

static void file_parts (void) {
  // The font: the letters that the tables of widths have are all in it, as wide as they say.
  fig_fonts_t f;
  fig_fonts(&f);
  CHECK(f.font[0].n_glyphs == 652 && f.font[1].n_glyphs == 653);
  int n = 0, wrong = 0;
  for (int bold = 0; bold < 2; bold++) {
    CHECK(f.font[bold].at[f.font[bold].n_glyphs] == f.font[bold].n[FIG_GLYF]);
    for (const fig_range_t *r = FIG_RANGES; r->hi; r++) for (int c = r->lo; c <= r->hi; c++) {
      const unsigned short *w = FIG_WIDTHS[bold];
      for (const fig_range_t *q = FIG_RANGES; q != r; q++) w += q->hi - q->lo + 1;
      if (!w[c - r->lo]) continue;   // (Not in the font.)
      char s[4] = { 0, 0, 0, 0 };
      if (c < 0x80) s[0] = (char) c;
      else if (c < 0x800) { s[0] = (char) (0xC0 | c >> 6); s[1] = (char) (0x80 | (c & 63)); }
      else { s[0] = (char) (0xE0 | c >> 12); s[1] = (char) (0x80 | (c >> 6 & 63)); s[2] = (char) (0x80 | (c & 63)); }
      file_letters_t t = { &f, 0, 0, 0 };
      fig_string_t   o;
      memset(&o, 0, sizeof o);
      o.text = s;
      o.n    = 1;
      o.font = 1 + bold;
      o.size = 12;
      fig_letters(&f, &o, file_measure, &t);
      n++;
      wrong += t.n != 1 || t.boxes || t.wide != fig_char_width(c, bold);
    }
  }
  CHECK(n > 1000 && wrong == 0 && !fig_lacks(&f));

  // Zlib's streams.
  char      text[30000];
  mi_text_t z = { NULL, 0, 0 };
  for (int k = 0; k < 30000; k++) text[k] = (char) ((k * k) >> 7);
  fig_zlib(text, sizeof text, &z);
  char *back = file_unzip(z.s, z.n, text, sizeof text);
  CHECK(back && memcmp(back, text, sizeof text) == 0);

  CHECK(fig_file_format("svg") == FIG_FILE_SVG && fig_file_format("PDF") == FIG_FILE_PDF && fig_file_format("Png") == FIG_FILE_PNG);
  CHECK(fig_file_format("") < 0 && fig_file_format("pn") < 0 && fig_file_format("pngs") < 0 && fig_file_format("sv\xE0\xE0") < 0);
  double px[2];
  CHECK(fig_png_size(2.5, 1, 101, px) && px[0] == 253 && px[1] == 101 && !fig_png_size(1, 1, 40000, px) && !fig_png_size(1e300, 1, 100, px));
}

static mi_node *file_mark (mi_pool *pool, const char *type, const double at[4], const char *color, const char *fill) {
  static const char *const NAMES[] = { "x", "y", "x1", "y1" };
  mi_node *m = mi_node_new(pool, MI_T_LIST, 10);
  size_t   n = 0;
  mi_node_set(pool, m, n++, "type",  mi_node_string(pool, type));
  mi_node_set(pool, m, n++, "role",  mi_node_string(pool, "test"));
  mi_node_set(pool, m, n++, "units", mi_node_string(pool, "inches"));
  for (int k = 0; k < (strcmp(type, "text") == 0 ? 2 : 4); k++) mi_node_set(pool, m, n++, NAMES[k], mi_node_double(pool, at[k]));
  if (color) mi_node_set(pool, m, n++, "color", mi_node_string(pool, color));
  if (fill)  mi_node_set(pool, m, n++, "fill",  mi_node_string(pool, fill));
  if (strcmp(type, "text") == 0) mi_node_set(pool, m, n++, "label", mi_node_string(pool, "\xC3\x89""A \xE4\xB8\xAD"));   // (The last, U+4E2D, is not in the font.)
  mi_node *out = mi_node_new(pool, MI_T_LIST, n);
  for (size_t k = 0; k < n; k++) mi_node_set(pool, out, k, mi_node_attr(m, "names")->v.s[k], m->v.list[k]);
  return out;
}

static const mi_node *file_of (mi_pool *pool, mi_node *figure, const char *format, double dpi) {
  mi_node *args = mi_node_new(pool, MI_T_LIST, 3), *res = NULL;
  mi_node_set(pool, args, 0, "figure", figure);
  mi_node_set(pool, args, 1, "format", mi_node_string(pool, format));
  mi_node_set(pool, args, 2, "dpi",    mi_node_double(pool, dpi));
  return mieco_call(".figure_file", args, pool, &res) == MIECO_OK ? res : NULL;
}

static void test_figure_files (void) {
  if (MI_GUARD()) file_parts();
  CHECK(mi_end() == MI_OK);

  // A page of 2 by 1 inches: a red rectangle from (0.5, 0.25) to (1, 0.75), a line, and text.
  mi_pool *pool = mi_pool_new();
  static const double RECT[4] = { 0.5, 0.25, 1, 0.75 }, LINE[4] = { 1.25, 0.1, 1.25, 0.9 }, TEXT[4] = { 1.4, 0.5, 0, 0 }, CELL[4] = { 0, 0, 1, 1 }, NONE[4] = { 0, 0, 0, 0 };
  mi_node *marks = mi_node_new(pool, MI_T_LIST, 3), *panel = mi_node_new(pool, MI_T_LIST, 5), *panels = mi_node_new(pool, MI_T_LIST, 1), *figure = mi_node_new(pool, MI_T_LIST, 6);
  marks->v.list[0] = file_mark(pool, "rect", RECT, NULL, "#FF0000");
  marks->v.list[1] = file_mark(pool, "segments", LINE, "#0000FF80", NULL);
  marks->v.list[2] = file_mark(pool, "text", TEXT, "#000000", NULL);
  mi_node_set(pool, panel, 0, "cell",      flat(pool, CELL, 4, 1));
  mi_node_set(pool, panel, 1, "margins",   flat(pool, NONE, 4, 1));
  mi_node_set(pool, panel, 2, "window",    flat(pool, (const double[4]) { 0, 1, 0, 1 }, 4, 1));
  mi_node_set(pool, panel, 3, "text_size", mi_node_double(pool, 1));
  mi_node_set(pool, panel, 4, "marks",     marks);
  panels->v.list[0] = panel;
  mi_node_set(pool, figure, 0, "width",     mi_node_double(pool, 2));
  mi_node_set(pool, figure, 1, "height",    mi_node_double(pool, 1));
  mi_node_set(pool, figure, 2, "pointsize", mi_node_double(pool, 12));
  mi_node_set(pool, figure, 3, "title",     mi_node_string(pool, "A (title)"));
  mi_node_set(pool, figure, 4, "marks",     mi_node_new(pool, MI_T_LIST, 0));
  mi_node_set(pool, figure, 5, "panels",    panels);

  // SVG: what .svg gives.
  mi_node *one = mi_node_new(pool, MI_T_LIST, 1), *svg = NULL;
  mi_node_set(pool, one, 0, "figure", figure);
  CHECK(mieco_call(".svg", one, pool, &svg) == MIECO_OK);
  const mi_node *res = file_of(pool, figure, "svg", 150);
  CHECK(res && svg && !mi_node_get(res, "lacks") && mi_node_get(res, "bytes")->n == strlen(svg->v.s[0]));
  if (!res) { fprintf(stderr, "  %s\n", mieco_error()); mi_pool_free(pool); return; }

  // PDF: every object is where the table at its end says, and the table where the last lines do.
  res = file_of(pool, figure, "pdf", 150);
  CHECK(res && mi_node_get(res, "lacks") && strcmp(mi_node_get(res, "lacks")->v.s[0], "\xE4\xB8\xAD") == 0);
  if (res) {
    const mi_node *b = mi_node_get(res, "bytes");
    char          *s = (char *) malloc(b->n + 1);
    int            top = 1;
    for (size_t k = 0; k < b->n; k++) { s[k] = (char) b->v.i[k]; top &= b->v.i[k] >= 0 && b->v.i[k] < 256; if (!s[k]) s[k] = 1; }   // (No NUL, to look for text in it.)
    s[b->n] = 0;
    CHECK(top && strncmp(s, "%PDF-1.4\n", 9) == 0 && strcmp(s + b->n - 6, "%%EOF\n") == 0);
    const char *last = strstr(s, "\nstartxref\n");
    size_t      xref = last ? (size_t) strtoul(last + 11, NULL, 10) : 0;
    CHECK(xref > 0 && xref < b->n && strncmp(s + xref, "xref\n0 ", 7) == 0);
    int         n = (int) strtoul(s + xref + 7, NULL, 10);
    const char *row = strchr(s + xref + 5, '\n') + 1;
    CHECK(n > 8 && n < 40);
    for (int k = 1; k < n && k < 40; k++) {
      char what[32];
      snprintf(what, sizeof what, "%d 0 obj\n", k);
      size_t at = (size_t) strtoul(row + 20 * k, NULL, 10);
      CHECK(at < b->n && strncmp(s + at, what, strlen(what)) == 0);
    }
    CHECK(strstr(s, "/MediaBox [0 0 144 72 ]") && strstr(s, "/FontFile2 ") && strstr(s, "/BaseFont /MIECOP+Arimo ") && !strstr(s, "Arimo-Bold") && strstr(s, "/L128 <</CA 0.502>>"));
    CHECK(strstr(s, "/Title <FEFF004100200028007400690074006C00650029>"));   // (The letters in hexadecimal, so that none is a bracket.)
    free(s);
  }

  // PNG, 100 pixels to the inch: its chunks and their sums, and the picture.
  res = file_of(pool, figure, "png", 100);
  CHECK(res && mi_node_get(res, "lacks"));
  if (res) {
    const mi_node *b = mi_node_get(res, "bytes");
    const int     *v = b->v.i;
    static const int SIGN[8] = { 0x89, 'P', 'N', 'G', 13, 10, 26, 10 };
    CHECK(b->n > 100 && memcmp(v, SIGN, sizeof SIGN) == 0);
    int    n_chunks = 0, ended = 0;
    size_t k = 8;
    while (k + 12 <= b->n) {
      size_t n = file_word(v + k);
      if (n > b->n - k - 12) break;
      char *s = (char *) malloc(n + 4);
      for (size_t j = 0; j < n + 4; j++) s[j] = (char) v[k + 4 + j];
      CHECK(file_crc(s, n + 4) == file_word(v + k + 8 + n));
      if (n_chunks == 0) CHECK(memcmp(s, "IHDR", 4) == 0 && file_word(v + k + 8) == 200 && file_word(v + k + 12) == 100 && s[12] == 8 && s[13] == 3);   // (A list of colours.)
      if (memcmp(s, "pHYs", 4) == 0) CHECK(file_word(v + k + 8) == 3937);
      ended = memcmp(s, "IEND", 4) == 0;
      free(s);
      n_chunks++;
      k += 12 + n;
    }
    CHECK(k == b->n && ended && n_chunks >= 5);
  }

  // What is wrong is said.
  CHECK(!file_of(pool, figure, "gif", 150) && strcmp(mieco_error_arg(), "format") == 0);
  CHECK(!file_of(pool, figure, "png", 0)   && strcmp(mieco_error_arg(), "dpi") == 0);
  CHECK(!file_of(pool, figure, "png", NAN) && strcmp(mieco_error_arg(), "dpi") == 0);
  CHECK(!file_of(pool, figure, "png", 1e6) && strstr(mieco_error(), "A figure of 2000000 by 1000000 pixels is too large"));
  CHECK(!file_of(pool, mi_node_double(pool, 1), "pdf", 150) && strcmp(mieco_error_arg(), "figure") == 0);
  mi_pool_free(pool);
}

int main (void) {
#ifdef MIECO_TEST_WRAP
  mi_hooks_t ends = { .check_interrupt = check_interrupt, .interrupted = interrupted };
  mi_set_hooks(&ends);
#endif
  test_guard();
  test_x87();
  test_na();
  test_pool();
  test_kernels();
  test_random();
  test_select();
  test_sort();
  test_dist();
  test_dist_threads();
  test_noncentral();
  test_p_adjust();
  test_sums();
  test_stats();
  test_wilcoxon();
  test_lock();
  test_nodes();
  test_alpha();
  test_beta();
  test_hclust();
  test_hclust_cut();
  test_taxa();
  test_linalg();
  test_feature_lm();
  test_ancombc();
  test_decided();
  test_formula();
  test_text();
  test_files();
  test_biom();
  test_datasets();
  test_stored_forms();
  test_related();
  test_names();
  test_step_ran();
  test_results();
  test_result_table();
  test_schema();
  test_frame();
  test_features();
  test_models();
  test_tables();
  test_ord();
  test_da_models();
  test_deseq2_filter();
  test_intercepts();
  test_ratios();
  test_distances();
  test_decided_calls();
  test_eco();
  test_by_name();
  test_associations();
  test_ties();
  test_plots();
  test_charts();
  test_figure_files();
  test_hull();
  test_tied();
  test_tied_neighbours();
  test_low_rank();
  test_determined_layouts();
  test_nameless();
  test_mended();
  test_remaining();
  test_small();
  stop_thread_pool();
  if (n_fail) {
    fprintf(stderr, "%d check(s) failed\n", n_fail);
    return 1;
  }
#ifdef MIECO_TEST_WRAP
  if (walked) printf("core: %ld calls ended at %ld places in all; %ld of them at some only, or none\n", walked, walked_exits, walked_part);
#endif
  printf("core: all checks passed (threads: %d)\n", mi_has_threads());
  return 0;
}

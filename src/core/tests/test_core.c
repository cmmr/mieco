// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The core without a binding: its own hooks, the guarded entry point, the
// call lock, the thread pool, and kernels called as a binding would call
// them. Built and run by CMakeLists.txt (ctest), never by R.

#include "mieco_core.h"
#include "mieco_api.h"
#include "select.h"
#include "dist_values.h"
#include "linalg.h"

#include <stdio.h>

static int n_fail = 0;

#define CHECK(cond) do {                                              \
  if (!(cond)) {                                                      \
    n_fail++;                                                         \
    fprintf(stderr, "FAILED %s:%d: %s\n", __FILE__, __LINE__, #cond); \
  }                                                                   \
} while (0)


//======================================================
// Guarded calls.
//======================================================

static int call_ok (double **out) {
  if (MI_GUARD()) {
    double *x = (double *) mi_alloc(1000, sizeof(double));
    for (int i = 0; i < 1000; i++) x[i] = i;
    long double *y = alloc_ldouble(10);
    CHECK(((uintptr_t) y & 15) == 0);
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
  snprintf(last_text,  sizeof(last_text),  "%s", m->text);
  snprintf(last_class, sizeof(last_class), "%s", m->cls);
  CHECK(m->fn && m->arg && m->value && m->value->n == 1);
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
    CHECK(strcmp(mi_node_get(table, "name")->v.s[0], "counts") == 0 && mi_node_get(table, "required")->v.i[0] == 1);
    if (strcmp(mi_node_get(table, "name")->v.s[1], "tree") == 0) continue;   // Below.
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

  // A clustering: valid, but not the core's. One that is none is an error of
  // the argument, as any other error is, first.
  mi_node *more = mi_node_new(pool, MI_T_LIST, 3);
  mi_node_set(pool, more, 0, "counts", m);
  mi_node_set(pool, more, 1, "clust", mi_node_string(pool, "average"));
  mi_node_set(pool, more, 2, "pairs", mi_node_integer(pool, 1));
  CHECK(mieco_has("bray") && mieco_call("bray", more, pool, &res) == MIECO_NOT_NATIVE && res == NULL);
  CHECK(strcmp(mieco_error_arg(), "clust") == 0 && strstr(mieco_error(), "stats::hclust()") != NULL);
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

  // R's sum(), in 80 bits.
  const double add[9] = { 1e16, 1, 0.1, -1e16, 1e-17, 0.3, 0x1p-60, 1, -1 };
  CHECK(la_sum(add, 9) == 1.399609375);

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

static void test_linalg (void) {
  if (MI_GUARD()) test_linalg_inner();
  CHECK(mi_end() == MI_OK);
}


int main (void) {
  test_guard();
  test_na();
  test_pool();
  test_kernels();
  test_select();
  test_sort();
  test_dist();
  test_dist_threads();
  test_p_adjust();
  test_lock();
  test_nodes();
  test_alpha();
  test_beta();
  test_linalg();
  stop_thread_pool();
  if (n_fail) {
    fprintf(stderr, "%d check(s) failed\n", n_fail);
    return 1;
  }
  printf("core: all checks passed (threads: %d)\n", mi_has_threads());
  return 0;
}

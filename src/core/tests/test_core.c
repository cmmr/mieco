// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The core without a binding: its own hooks, the guarded entry point, the
// call lock, the thread pool, and kernels called as a binding would call
// them. Built and run by CMakeLists.txt (ctest), never by R.

#include "mieco_core.h"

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

static int call_math (void) {
  if (MI_GUARD()) {
    (void) mi_pt(1.0, 5.0, 1, 0);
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

  // R's maths library is the binding's to give, until the core has its own.
  CHECK(call_math() == MI_ERROR);
  CHECK(strstr(mi_last_error(), "pt() is R's") != NULL);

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
  CHECK(isnan(na));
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


int main (void) {
  test_guard();
  test_na();
  test_pool();
  test_kernels();
  test_lock();
  stop_thread_pool();
  if (n_fail) {
    fprintf(stderr, "%d check(s) failed\n", n_fail);
    return 1;
  }
  printf("core: all checks passed (threads: %d)\n", mi_has_threads());
  return 0;
}

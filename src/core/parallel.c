// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

#ifndef _WIN32
#  include <unistd.h>  // getpid
#  include <signal.h>  // pthread_sigmask, sigfillset
#endif

#include "mieco_core.h"


//======================================================
// run_parallel
//
// Runs func once for each share i in 0 .. n - 1 (n =
// n_threads), where each call does its own part (share i
// of n) of the job.
//
// Shares are claimed one at a time by whichever thread is
// free: the calling thread, and the threads of a pool that
// lives as long as the package is loaded, asleep between
// jobs. The calling thread waits only for shares that
// other threads have claimed, never for threads that
// haven't woken up yet. So on a machine whose cores are
// busy with other processes, a job takes at worst about as
// long as a serial run, rather than waiting for every
// thread to be scheduled (once for each of the hundreds of
// products in an iterative method), and threads aren't
// started and stopped for every job.
//
// So each share is done exactly once, by one thread, but
// which thread does it, and which shares run at the same
// time, vary. Workers may use their index i for scratch
// space of their own, but must not wait on each other (no
// barriers), and must not call R. Results are the same
// whatever the split, as long as each share's work depends
// only on (i, n).
//======================================================

#if defined(HAVE_PTHREAD) && (defined(__GNUC__) || defined(__clang__))
#define MIECO_POOL 1
#endif


#ifdef MIECO_POOL

static pthread_mutex_t pl_mutex = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t  pl_wake  = PTHREAD_COND_INITIALIZER; // A new job, or stop.
static pthread_cond_t  pl_done  = PTHREAD_COND_INITIALIZER; // A job's last share is done.

static pthread_t      *pl_tids  = NULL; // The pool's threads.
static int             pl_size  = 0;
static int             pl_stop  = 0;

// The current job, set under pl_mutex.
static uint64_t        pl_gen   = 0;    // Job number.
static pthread_func_t  pl_func  = NULL;
static int             pl_n     = 0;    // Shares.
static void           *pl_ctx   = NULL; // What the workers get, beside their share.

// Atomic: the job number (high 32 bits) and the next share
// to claim (low 32 bits), so that a thread still holding
// an old job can't claim a share of a newer one; and how
// many of the current job's shares aren't done yet.
static uint64_t        pl_claim = 0;
static int             pl_left  = 0;


// The calling thread's floating-point control state, which
// the pool's threads load before each job. POSIX threads
// inherit it when created, but Windows threads start with
// the system's default: x87 at 53-bit precision, where
// mingw's startup code sets R's thread to 64-bit. Math
// functions computed with x87 instructions (all of them on
// 32-bit Windows, as are doubles there; exp(), pow(), expm1()
// with the msvcrt runtime of R < 4.2 on 64-bit) would then
// round differently on the pool's threads than with cpus = 1.
// The job's state is copied as a whole, so that changes R
// makes later (e.g. by another package) are followed too.
#if defined(__i386__) || defined(__x86_64__)
#define POOL_FPENV 1
typedef struct { unsigned short x87; unsigned int mxcsr; } fpenv_t;
static fpenv_t pl_fpenv;

static void fpenv_get (fpenv_t *e) {
  __asm__ __volatile__ ("fnstcw %0" : "=m" (e->x87));
  #if defined(__x86_64__) || defined(__SSE__)
    __asm__ __volatile__ ("stmxcsr %0" : "=m" (e->mxcsr));
  #else
    e->mxcsr = 0;
  #endif
}

static void fpenv_set (const fpenv_t *e) {
  __asm__ __volatile__ ("fldcw %0" : : "m" (e->x87));
  #if defined(__x86_64__) || defined(__SSE__)
    __asm__ __volatile__ ("ldmxcsr %0" : : "m" (e->mxcsr));
  #endif
}
#endif


static int claim_share (uint32_t gen, int n) {
  uint64_t v = __atomic_load_n(&pl_claim, __ATOMIC_ACQUIRE);
  for (;;) {
    if ((uint32_t) (v >> 32) != gen || (int) (uint32_t) v >= n) return -1;
    if (__atomic_compare_exchange_n(
        &pl_claim, &v, v + 1, 0, __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE ))
      return (int) (uint32_t) v;
  }
}


// Do shares of job `gen` until none are left to claim.
static void run_shares (uint32_t gen, pthread_func_t func, void *ctx, int n) {
  for (int i = claim_share(gen, n); i >= 0; i = claim_share(gen, n)) {
    worker_t w = { .i = i, .n = n, .ctx = ctx };
    func(&w);
    if (__atomic_sub_fetch(&pl_left, 1, __ATOMIC_ACQ_REL) == 0) {
      pthread_mutex_lock(&pl_mutex);
      pthread_cond_broadcast(&pl_done);
      pthread_mutex_unlock(&pl_mutex);
    }
  }
}


static void *pool_thread (void *arg) {

  (void) arg;
  uint64_t seen = 0;

  pthread_mutex_lock(&pl_mutex);
  for (;;) {
    while (!pl_stop && pl_gen == seen)
      pthread_cond_wait(&pl_wake, &pl_mutex);
    if (pl_stop) break;
    seen = pl_gen;
    pthread_func_t func = pl_func;
    int            n    = pl_n;
    void          *ctx  = pl_ctx;
    #ifdef POOL_FPENV
      fpenv_t env = pl_fpenv;
    #endif
    pthread_mutex_unlock(&pl_mutex);
    #ifdef POOL_FPENV
      fpenv_set(&env);
    #endif
    run_shares((uint32_t) seen, func, ctx, n);
    pthread_mutex_lock(&pl_mutex);
  }
  pthread_mutex_unlock(&pl_mutex);

  return NULL;
}


// A forked child (e.g., from parallel::mclapply()) has only
// the thread that forked, and copies of the pool's state:
// start over with an empty pool. Noticed by the process ID,
// as for BLAS above, rather than with pthread_atfork(),
// whose handler can't be removed if the DLL is unloaded.
#ifndef _WIN32
static pid_t pl_pid = 0; // The process the pool's threads belong to.

static void pool_check_fork (void) {
  if (pl_size > 0 && getpid() != pl_pid) {
    // # nocov start: only in forked children, which exit without writing gcov's counts
    pthread_mutex_init(&pl_mutex, NULL);
    pthread_cond_init(&pl_wake, NULL);
    pthread_cond_init(&pl_done, NULL);
    pl_tids = NULL; // The parent's; not ours to free.
    pl_size = 0;
    pl_stop = 0;
    // # nocov end
  }
}
#endif


// Grow the pool to `size` threads, or as many as the OS
// allows. Main thread only, between jobs.
static void pool_grow (int size) {

  #ifndef _WIN32
    pool_check_fork();
  #endif

  if (size <= pl_size) return;

  pthread_t *tids = realloc(pl_tids, (size_t) size * sizeof(pthread_t));
  if (!tids) return; // # nocov
  pl_tids = tids;

  // The threads live as long as the package, so they block
  // every signal: process-wide signals such as SIGCHLD must
  // go to R's own thread, not run R's handlers on one of
  // these. (New threads inherit the creating thread's mask.)
  #ifndef _WIN32
    sigset_t all, old;
    sigfillset(&all);
    pthread_sigmask(SIG_SETMASK, &all, &old);
    pl_pid = getpid();
  #endif

  while (pl_size < size) {
    if (pthread_create(&pl_tids[pl_size], NULL, pool_thread, NULL) != 0)
      break; // # nocov: shares are done by the threads there are.
    pl_size++;
  }

  #ifndef _WIN32
    pthread_sigmask(SIG_SETMASK, &old, NULL);
  #endif
}


// Stop and join the pool's threads. Called from .onUnload(),
// before the DLL is unloaded: the threads run its code.
void stop_thread_pool (void) {

  #ifndef _WIN32
    pool_check_fork();
  #endif

  if (pl_size == 0) return;

  pthread_mutex_lock(&pl_mutex);
  pl_stop = 1;
  pthread_cond_broadcast(&pl_wake);
  pthread_mutex_unlock(&pl_mutex);

  for (int t = 0; t < pl_size; t++)
    pthread_join(pl_tids[t], NULL);

  free(pl_tids);
  pl_tids = NULL;
  pl_size = 0;
  pl_stop = 0;
}

#else

void stop_thread_pool (void) {}

#endif


// Set by a worker without memory for its scratch, which can't end the call itself:
// run_parallel() does, once every share is done (or given up).
static int starved = 0;

#if defined(__GNUC__) || defined(__clang__)
#define STARVED(x) __atomic_store_n(&starved, x, __ATOMIC_RELAXED)
#else
#define STARVED(x) (starved = (x))
#endif

void mi_worker_no_memory (void) {
  STARVED(1);
}

static void run_job (pthread_func_t func, void *ctx, int n_threads, int n_tasks) {

  #ifdef MIECO_POOL
    // Threads only pay off for enough work.
    if (n_threads > 1 && n_tasks >= 100) {

      pool_grow(n_threads - 1);

      if (pl_size > 0) {

        pthread_mutex_lock(&pl_mutex);
        uint32_t gen = (uint32_t) ++pl_gen;
        pl_func = func;
        pl_n    = n_threads;
        pl_ctx  = ctx;
        #ifdef POOL_FPENV
          fpenv_get(&pl_fpenv);
        #endif
        __atomic_store_n(&pl_left,  n_threads,              __ATOMIC_RELEASE);
        __atomic_store_n(&pl_claim, (uint64_t) gen << 32,   __ATOMIC_RELEASE);
        pthread_cond_broadcast(&pl_wake);
        pthread_mutex_unlock(&pl_mutex);

        run_shares(gen, func, ctx, n_threads);

        // Wait for shares that other threads claimed.
        pthread_mutex_lock(&pl_mutex);
        while (__atomic_load_n(&pl_left, __ATOMIC_ACQUIRE) > 0)
          pthread_cond_wait(&pl_done, &pl_mutex);
        pthread_mutex_unlock(&pl_mutex);

        return;
      }
    }
  #endif

  // ---------------------------------------------------
  // Serial: one thread, or not enough work, or no threads
  // could be started. The whole job as one share.
  // ---------------------------------------------------
  worker_t args = { .i = 0, .n = 1, .ctx = ctx };
  func((void*)&args);
}

void run_parallel_ctx(pthread_func_t func, void *ctx, int n_threads, int n_tasks) {
  STARVED(0);
  run_job(func, ctx, n_threads, n_tasks);
  if (starved) {
    free_all();
    mi_no_memory("Insufficient memory.");
  }
}

void run_parallel(pthread_func_t func, int n_threads, int n_tasks) {
  run_parallel_ctx(func, NULL, n_threads, n_tasks);
}


// Whether run_parallel() can use more than one thread.
int mi_has_threads (void) {
  #ifdef MIECO_POOL
    return 1;
  #else
    return 0;
  #endif
}

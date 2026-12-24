// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The hooks of mieco_core.h, and the core's own for a binding that sets
// none: memory from an arena that mi_end() frees, and errors that jump
// back to MI_GUARD().

#include "mieco_core.h"

#include <stdarg.h>
#include <stdio.h>  // vsnprintf, fputs

#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L && !defined(__STDC_NO_THREADS__)
#  define MI_THREAD_LOCAL _Thread_local
#elif defined(__GNUC__) || defined(__clang__)
#  define MI_THREAD_LOCAL __thread
#else
#  define MI_THREAD_LOCAL
#endif

#define MI_MSG_LEN 8192  // R's own limit for an error message


//======================================================
// The core's own hooks.
//======================================================

// The arena: one malloc() per request, in a list. Requests are few and
// large (a call's tables and workspaces), so nothing is pooled.
typedef struct arena_block {
  struct arena_block *next;
  // Pads the header to 16 bytes, so that what follows is aligned as
  // malloc() aligns.
  size_t              pad;
} arena_block_t;

static arena_block_t *arena = NULL;

static void arena_free (void) {
  while (arena) {
    arena_block_t *next = arena->next;
    free(arena);
    arena = next;
  }
}

static void *own_mark (void) {
  return (void *) arena;
}

// Blocks are listed newest first, so those since the mark are the ones
// before it.
static void own_release (void *mark) {
  while (arena && (void *) arena != mark) {
    arena_block_t *next = arena->next;
    free(arena);
    arena = next;
  }
}

static void *own_alloc (size_t n, int size) {
  size_t sz = (size_t) size;
  if (sz && n > (SIZE_MAX - sizeof(arena_block_t)) / sz)
    mi_error("cannot allocate %g bytes", (double) n * (double) sz);
  arena_block_t *b = (arena_block_t *) malloc(sizeof(arena_block_t) + n * sz);
  if (!b) mi_error("cannot allocate %g bytes", (double) n * (double) sz);
  b->next = arena;
  arena   = b;
  return (void *) (b + 1);
}

// The current call, under the lock.
static jmp_buf call_jmp;
static int     call_active = 0;
static int     call_status = MI_OK;
static char    call_msg[MI_MSG_LEN];
static char    call_arg[256];
static char    call_sample[256];
static int     call_has_arg = 0, call_has_sample = 0;

static void own_leave (int status, const char *arg, const char *sample, const char *msg) {
  if (!call_active) {
    // No entry point to return to: a binding that calls the kernels
    // without MI_GUARD() must set an error hook.
    fputs("mieco: ", stderr);
    fputs(msg, stderr);
    fputs("\n", stderr);
    abort();
  }
  call_status = status;
  if (msg != call_msg) {
    strncpy(call_msg, msg, MI_MSG_LEN - 1);
    call_msg[MI_MSG_LEN - 1] = '\0';
  }
  call_has_arg = arg != NULL;
  if (arg) { strncpy(call_arg, arg, sizeof(call_arg) - 1); call_arg[sizeof(call_arg) - 1] = '\0'; }
  call_has_sample = sample != NULL;
  if (sample) { strncpy(call_sample, sample, sizeof(call_sample) - 1); call_sample[sizeof(call_sample) - 1] = '\0'; }
  longjmp(call_jmp, 1);
}

static void own_error (const char *msg) {
  own_leave(MI_ERROR, NULL, NULL, msg);
}

static void own_input_error (const char *arg, const char *sample, const char *msg) {
  own_leave(MI_INPUT_ERROR, arg, sample, msg);
}

static void own_warning (const char *msg) {
  fputs("mieco: warning: ", stderr);
  fputs(msg, stderr);
  fputs("\n", stderr);
}

static void own_check_interrupt (void) {}
static int  own_interrupted (void) { return 0; }

static void own_print (const char *msg) {
  fputs(msg, stdout);
}

static mi_hooks_t hooks = {
  own_alloc, own_error, own_input_error, own_warning,
  own_check_interrupt, own_interrupted, own_print,
  own_mark, own_release
};

void mi_set_hooks (const mi_hooks_t *h) {
  if (h->alloc)           hooks.alloc           = h->alloc;
  if (h->error)           hooks.error           = h->error;
  if (h->input_error)     hooks.input_error     = h->input_error;
  if (h->warning)         hooks.warning         = h->warning;
  if (h->check_interrupt) hooks.check_interrupt = h->check_interrupt;
  if (h->interrupted)     hooks.interrupted     = h->interrupted;
  if (h->print)           hooks.print           = h->print;
  if (h->mark)            hooks.mark            = h->mark;
  if (h->release)         hooks.release         = h->release;
}


//======================================================
// What the kernels call.
//======================================================

void *mi_alloc (size_t n, int size) {
  return hooks.alloc(n, size);
}

void *mi_mark (void) {
  return hooks.mark();
}

void mi_release (void *mark) {
  hooks.release(mark);
}

// Messages are written here before the hook is called: main thread only,
// as the hooks are.
static char msg_buf[MI_MSG_LEN];

MI_NORET void mi_error (const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.error(msg_buf);
  abort();  // # nocov: a hook that returned
}

MI_NORET void mi_input_error (const char *arg, const char *sample, const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.input_error(arg, sample, msg_buf);
  abort();  // # nocov: a hook that returned
}

void mi_warning (const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.warning(msg_buf);
}

void mi_printf (const char *fmt, ...) {
  char buf[MI_MSG_LEN];
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(buf, sizeof(buf), fmt, ap);
  va_end(ap);
  hooks.print(buf);
}

void mi_check_interrupt (void) {
  hooks.check_interrupt();
}

int mi_interrupted (void) {
  return hooks.interrupted();
}

MI_NORET void mi_interrupt (void) {
  own_leave(MI_INTERRUPT, NULL, NULL, "interrupted");
  abort();  // # nocov
}


//======================================================
// R's maths library, through the binding (mi_math_t).
//======================================================

MI_NORET static void no_math (const char *name) {
  mi_error("%s() is R's, and this build of mieco has no maths library of "
           "its own yet (plans/core_library.md, \"Distributions\").", name);
}

static double own_pt (double x, double n, int lower_tail, int log_p) {
  (void) x;
  (void) n;
  (void) lower_tail;
  (void) log_p;
  no_math("pt");
}
static double own_qt (double p, double n, int lower_tail, int log_p) {
  (void) p;
  (void) n;
  (void) lower_tail;
  (void) log_p;
  no_math("qt");
}
static double own_pf (double x, double df1, double df2, int lower_tail, int log_p) {
  (void) x;
  (void) df1;
  (void) df2;
  (void) lower_tail;
  (void) log_p;
  no_math("pf");
}
static double own_pchisq (double x, double df, int lower_tail, int log_p) {
  (void) x;
  (void) df;
  (void) lower_tail;
  (void) log_p;
  no_math("pchisq");
}
static double own_pbeta (double x, double a, double b, int lower_tail, int log_p) {
  (void) x;
  (void) a;
  (void) b;
  (void) lower_tail;
  (void) log_p;
  no_math("pbeta");
}
static double own_pgamma (double x, double shape, double scale, int lower_tail, int log_p) {
  (void) x;
  (void) shape;
  (void) scale;
  (void) lower_tail;
  (void) log_p;
  no_math("pgamma");
}
static double own_qgamma (double p, double shape, double scale, int lower_tail, int log_p) {
  (void) p;
  (void) shape;
  (void) scale;
  (void) lower_tail;
  (void) log_p;
  no_math("qgamma");
}
static double own_pnbinom (double x, double size, double prob, int lower_tail, int log_p) {
  (void) x;
  (void) size;
  (void) prob;
  (void) lower_tail;
  (void) log_p;
  no_math("pnbinom");
}
static double own_qnbinom (double p, double size, double prob, int lower_tail, int log_p) {
  (void) p;
  (void) size;
  (void) prob;
  (void) lower_tail;
  (void) log_p;
  no_math("qnbinom");
}
static double own_pnbinom_mu (double x, double size, double mu, int lower_tail, int log_p) {
  (void) x;
  (void) size;
  (void) mu;
  (void) lower_tail;
  (void) log_p;
  no_math("pnbinom_mu");
}
static double own_qnbinom_mu (double p, double size, double mu, int lower_tail, int log_p) {
  (void) p;
  (void) size;
  (void) mu;
  (void) lower_tail;
  (void) log_p;
  no_math("qnbinom_mu");
}
static double own_psignrank (double x, double n, int lower_tail, int log_p) {
  (void) x;
  (void) n;
  (void) lower_tail;
  (void) log_p;
  no_math("psignrank");
}
static double own_dnorm (double x, double mu, double sigma, int give_log) {
  (void) x;
  (void) mu;
  (void) sigma;
  (void) give_log;
  no_math("dnorm");
}
static double own_lgammafn (double x) {
  (void) x;
  no_math("lgammafn");
}
static double own_digamma (double x) {
  (void) x;
  no_math("digamma");
}
static double own_trigamma (double x) {
  (void) x;
  no_math("trigamma");
}
static double own_choose (double n, double k) {
  (void) n;
  (void) k;
  no_math("choose");
}
static double own_lchoose (double n, double k) {
  (void) n;
  (void) k;
  no_math("lchoose");
}
static double own_df (double x, double df1, double df2, int give_log) {
  (void) x;
  (void) df1;
  (void) df2;
  (void) give_log;
  no_math("df");
}
static double own_plogis (double x, double location, double scale, int lower_tail, int log_p) {
  (void) x;
  (void) location;
  (void) scale;
  (void) lower_tail;
  (void) log_p;
  no_math("plogis");
}

static mi_math_t math = {
  own_pt,
  own_qt,
  own_pf,
  own_pchisq,
  own_pbeta,
  own_pgamma,
  own_qgamma,
  own_pnbinom,
  own_qnbinom,
  own_pnbinom_mu,
  own_qnbinom_mu,
  own_psignrank,
  own_dnorm,
  own_lgammafn,
  own_digamma,
  own_trigamma,
  own_choose,
  own_lchoose,
  own_df,
  own_plogis
};

void mi_set_math (const mi_math_t *m) {
  if (m->pt) math.pt = m->pt;
  if (m->qt) math.qt = m->qt;
  if (m->pf) math.pf = m->pf;
  if (m->pchisq) math.pchisq = m->pchisq;
  if (m->pbeta) math.pbeta = m->pbeta;
  if (m->pgamma) math.pgamma = m->pgamma;
  if (m->qgamma) math.qgamma = m->qgamma;
  if (m->pnbinom) math.pnbinom = m->pnbinom;
  if (m->qnbinom) math.qnbinom = m->qnbinom;
  if (m->pnbinom_mu) math.pnbinom_mu = m->pnbinom_mu;
  if (m->qnbinom_mu) math.qnbinom_mu = m->qnbinom_mu;
  if (m->psignrank) math.psignrank = m->psignrank;
  if (m->dnorm) math.dnorm = m->dnorm;
  if (m->lgammafn) math.lgammafn = m->lgammafn;
  if (m->digamma) math.digamma = m->digamma;
  if (m->trigamma) math.trigamma = m->trigamma;
  if (m->choose) math.choose = m->choose;
  if (m->lchoose) math.lchoose = m->lchoose;
  if (m->df) math.df = m->df;
  if (m->plogis) math.plogis = m->plogis;
}

double mi_pt (double x, double n, int lower_tail, int log_p) { return math.pt(x, n, lower_tail, log_p); }
double mi_qt (double p, double n, int lower_tail, int log_p) { return math.qt(p, n, lower_tail, log_p); }
double mi_pf (double x, double df1, double df2, int lower_tail, int log_p) { return math.pf(x, df1, df2, lower_tail, log_p); }
double mi_pchisq (double x, double df, int lower_tail, int log_p) { return math.pchisq(x, df, lower_tail, log_p); }
double mi_pbeta (double x, double a, double b, int lower_tail, int log_p) { return math.pbeta(x, a, b, lower_tail, log_p); }
double mi_pgamma (double x, double shape, double scale, int lower_tail, int log_p) { return math.pgamma(x, shape, scale, lower_tail, log_p); }
double mi_qgamma (double p, double shape, double scale, int lower_tail, int log_p) { return math.qgamma(p, shape, scale, lower_tail, log_p); }
double mi_pnbinom (double x, double size, double prob, int lower_tail, int log_p) { return math.pnbinom(x, size, prob, lower_tail, log_p); }
double mi_qnbinom (double p, double size, double prob, int lower_tail, int log_p) { return math.qnbinom(p, size, prob, lower_tail, log_p); }
double mi_pnbinom_mu (double x, double size, double mu, int lower_tail, int log_p) { return math.pnbinom_mu(x, size, mu, lower_tail, log_p); }
double mi_qnbinom_mu (double p, double size, double mu, int lower_tail, int log_p) { return math.qnbinom_mu(p, size, mu, lower_tail, log_p); }
double mi_psignrank (double x, double n, int lower_tail, int log_p) { return math.psignrank(x, n, lower_tail, log_p); }
double mi_dnorm (double x, double mu, double sigma, int give_log) { return math.dnorm(x, mu, sigma, give_log); }
double mi_lgammafn (double x) { return math.lgammafn(x); }
double mi_digamma (double x) { return math.digamma(x); }
double mi_trigamma (double x) { return math.trigamma(x); }
double mi_choose (double n, double k) { return math.choose(n, k); }
double mi_lchoose (double n, double k) { return math.lchoose(n, k); }
double mi_df (double x, double df1, double df2, int give_log) { return math.df(x, df1, df2, give_log); }
double mi_plogis (double x, double location, double scale, int lower_tail, int log_p) { return math.plogis(x, location, scale, lower_tail, log_p); }

//======================================================
// The guarded entry point.
//======================================================

#ifdef HAVE_PTHREAD
static pthread_mutex_t call_lock = PTHREAD_MUTEX_INITIALIZER;
#endif

// The last call's error, for the thread that made it.
static MI_THREAD_LOCAL char last_msg[MI_MSG_LEN];
static MI_THREAD_LOCAL char last_arg[256];
static MI_THREAD_LOCAL char last_sample[256];
static MI_THREAD_LOCAL int  last_has_arg = 0, last_has_sample = 0;

jmp_buf *mi_begin (void) {
  #ifdef HAVE_PTHREAD
    pthread_mutex_lock(&call_lock);
  #endif
  call_active     = 1;
  call_status     = MI_OK;
  call_msg[0]     = '\0';
  call_has_arg    = 0;
  call_has_sample = 0;
  return &call_jmp;
}

int mi_end (void) {
  int status = call_status;

  memcpy(last_msg, call_msg, MI_MSG_LEN);
  last_has_arg    = call_has_arg;
  last_has_sample = call_has_sample;
  if (call_has_arg)    memcpy(last_arg,    call_arg,    sizeof(last_arg));
  if (call_has_sample) memcpy(last_sample, call_sample, sizeof(last_sample));

  free_all();     // safe_malloc()'s, if an error left any
  arena_free();
  call_active = 0;
  #ifdef HAVE_PTHREAD
    pthread_mutex_unlock(&call_lock);
  #endif
  return status;
}

const char *mi_last_error (void)        { return last_msg; }
const char *mi_last_error_arg (void)    { return last_has_arg    ? last_arg    : NULL; }
const char *mi_last_error_sample (void) { return last_has_sample ? last_sample : NULL; }

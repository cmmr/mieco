// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The core without a binding's hooks: memory from an arena that mi_end()
// frees, errors that jump back to MI_GUARD(), one lock around every call.
// For the command-line program and the Python package. R's binding does
// not compile this file (data-raw/makevars_objects.r leaves it out): its
// hooks are R's own (src/r_hooks.c), and R CMD check allows a package
// neither abort() nor stdout and stderr.

#include "mieco_core.h"
#include "mieco_api.h"
#include "call.h"

#include <stdio.h>  // fputs

#define MI_MSG_LEN 8192  // As runtime.c's.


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
    mi_no_memory("cannot allocate %g bytes", (double) n * (double) sz);
  arena_block_t *b = (arena_block_t *) malloc(sizeof(arena_block_t) + n * sz);
  if (!b) mi_no_memory("cannot allocate %g bytes", (double) n * (double) sz);
  b->next = arena;
  arena   = b;
  return (void *) (b + 1);
}

// The current call, under the lock.
static jmp_buf call_jmp;
static int     call_active = 0;
static const char *call_class = NULL;   // A string constant.
static int     call_status = MI_OK;
static char    call_msg[MI_MSG_LEN];
static char    call_arg[256];
static char    call_sample[256];
static int     call_has_arg = 0, call_has_sample = 0;

MI_NORET static void own_leave (int status, const char *arg, const char *sample, const char *msg) {
  if (!call_active) {
    // No entry point to return to: a binding that calls the kernels
    // without MI_GUARD() must set an error hook.
    fputs("mieco: ", stderr);
    fputs(msg, stderr);
    fputs("\n", stderr);
    abort();
  }
  call_status = status;
  call_class  = status == MI_INPUT_ERROR ? mi_error_class() : NULL;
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

MI_NORET static void own_error (const char *msg) {
  own_leave(MI_ERROR, NULL, NULL, msg);
}

// Every field of the last input error, for the thread that made the call
// (mieco_error_fields()): in memory that outlives it.
static MI_THREAD_LOCAL mi_pool *last_pool   = NULL;
static MI_THREAD_LOCAL mi_node *last_fields = NULL;

static void forget_fields (void) {
  mi_pool_free(last_pool);
  last_pool   = NULL;
  last_fields = NULL;
}

static void keep_fields (void) {
  const mi_condition_t *c = mi_condition();
  if (!c || !call_active) return;
  mi_call_reset();   // The call is over: no memory for this is no error.
  last_pool = mi_pool_new();
  if (last_pool) last_fields = mi_condition_fields(last_pool, c);
}

MI_NORET static void own_input_error (const char *arg, const char *sample, const char *msg) {
  keep_fields();
  own_leave(MI_INPUT_ERROR, arg, sample, msg);
}

MI_NORET static void own_not_native (const char *arg, const char *msg) {
  own_leave(MI_NOT_NATIVE, arg, NULL, msg);
}

static void own_message (const mi_message_t *m) {
  fputs("mieco: ", stderr);
  fputs(m->text, stderr);
  fputs("\n", stderr);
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

static const mi_hooks_t own_hooks = {
  own_alloc, own_error, own_input_error, own_not_native, own_warning, own_message,
  own_check_interrupt, own_interrupted, own_print,
  own_mark, own_release, NULL
};

MI_NORET void mi_interrupt (void) {
  own_leave(MI_INTERRUPT, NULL, NULL, "interrupted");
}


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
static MI_THREAD_LOCAL const char *last_class = NULL;

// The x87's precision during a call: 64 bits of mantissa, as R's process
// has everywhere and as Linux gives every program. The core computes in
// doubles, in SSE's registers on x86-64; but MinGW's exp(), pow(), expm1()
// and sqrt() (where the compiler leaves it a call) for Windows' msvcrt
// compute on the x87, and are written for 64 bits. A program that Windows
// started without MinGW's own start-up code (python.exe) has 53: 9% of
// exp()'s results and 74% of pow()'s then have another last bit than in R.
// (On 32-bit x86 the core's own doubles are the x87's too.) Set as a call
// begins and put back as it ends; the pool's threads take the caller's
// (parallel.c).
#if (defined(__i386__) || defined(__x86_64__)) && (defined(__GNUC__) || defined(__clang__))
#  define MI_X87 1
static unsigned short x87_saved;

static void x87_extended (void) {
  unsigned short cw;
  __asm__ __volatile__ ("fnstcw %0" : "=m" (cw));
  x87_saved = cw;
  cw |= 0x0300;
  __asm__ __volatile__ ("fldcw %0" : : "m" (cw));
}

static void x87_restore (void) {
  __asm__ __volatile__ ("fldcw %0" : : "m" (x87_saved));
}
#endif

jmp_buf *mi_begin (void) {
  #ifdef HAVE_PTHREAD
    pthread_mutex_lock(&call_lock);
  #endif
  #ifdef MI_X87
    x87_extended();
  #endif
  mi_default_hooks(&own_hooks);
  mi_try_reset();
  forget_fields();
  call_active     = 1;
  call_status     = MI_OK;
  call_class      = NULL;
  call_msg[0]     = '\0';
  call_has_arg    = 0;
  call_has_sample = 0;
  return &call_jmp;
}

int mi_end (void) {
  int status = call_status;

  memcpy(last_msg, call_msg, MI_MSG_LEN);
  last_class      = call_class;
  last_has_arg    = call_has_arg;
  last_has_sample = call_has_sample;
  if (call_has_arg)    memcpy(last_arg,    call_arg,    sizeof(last_arg));
  if (call_has_sample) memcpy(last_sample, call_sample, sizeof(last_sample));

  free_all();     // safe_malloc()'s, if an error left any
  arena_free();
  call_active = 0;
  #ifdef MI_X87
    x87_restore();
  #endif
  #ifdef HAVE_PTHREAD
    pthread_mutex_unlock(&call_lock);
  #endif
  return status;
}

// The message of a failure found before a call began.
static void mi_end_message (int status, const char *msg) {
  (void) status;
  strncpy(last_msg, msg, MI_MSG_LEN - 1);
  last_msg[MI_MSG_LEN - 1] = '\0';
  last_class      = NULL;
  last_has_arg    = 0;
  last_has_sample = 0;
}

const char *mi_last_error (void)        { return last_msg; }
const char *mi_last_error_arg (void)    { return last_has_arg    ? last_arg    : NULL; }
const char *mi_last_error_sample (void) { return last_has_sample ? last_sample : NULL; }


//======================================================
// mieco_call(): mi_call() behind the guard.
//======================================================
int mieco_call (const char *fn, const mi_node *args, mi_pool *pool, mi_node **result) {
  if (result) *result = NULL;
  // Told apart from an input error, so that a binding can fall back on
  // another way to run the function.
  if (!mieco_has(fn)) {
    forget_fields();
    mi_end_message(MIECO_NO_FUNCTION, "mieco's core has no function of that name.");
    return MIECO_NO_FUNCTION;
  }
  mi_node *volatile res = NULL;
  if (MI_GUARD()) {
    mi_call_reset();
    res = mi_call(fn, args, pool);
  }
  // Over, however it ended: an error leaves the count of calls as it was.
  mi_call_reset();
  int status = mi_end();
  if (status == MI_OK && result) *result = res;
  return status;
}

const char *mieco_error (void)        { return mi_last_error(); }
const char *mieco_error_arg (void)    { return mi_last_error_arg(); }
const char *mieco_error_sample (void) { return mi_last_error_sample(); }
const char *mieco_error_class (void)  { return last_class; }
const mi_node *mieco_error_fields (void) { return last_fields; }

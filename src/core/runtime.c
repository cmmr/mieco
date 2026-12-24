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

static mi_hooks_t hooks = {
  own_alloc, own_error, own_input_error, own_warning,
  own_check_interrupt, own_interrupted
};

void mi_set_hooks (const mi_hooks_t *h) {
  if (h->alloc)           hooks.alloc           = h->alloc;
  if (h->error)           hooks.error           = h->error;
  if (h->input_error)     hooks.input_error     = h->input_error;
  if (h->warning)         hooks.warning         = h->warning;
  if (h->check_interrupt) hooks.check_interrupt = h->check_interrupt;
  if (h->interrupted)     hooks.interrupted     = h->interrupted;
}


//======================================================
// What the kernels call.
//======================================================

void *mi_alloc (size_t n, int size) {
  return hooks.alloc(n, size);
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

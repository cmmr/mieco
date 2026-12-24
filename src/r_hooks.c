// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

#include "mieco.h"


//======================================================
// The core's hooks (core/mieco_core.h), pointed at R. In
// R the core then behaves as the C did before it was a
// library: its memory is R_alloc()'s, which R frees when
// .Call() returns or an error leaves it; its errors are
// R's, and jump as R's do.
//======================================================

static void *r_alloc (size_t n, int size) {
  return (void *) R_alloc(n, size);
}

static void r_error (const char *msg) {
  error("%s", msg);
}

static void r_input_error (const char *arg, const char *sample, const char *msg) {
  mieco_input_error(arg, sample, "%s", msg);
}

static void r_warning (const char *msg) {
  warning("%s", msg);
}

static void r_check_interrupt (void) {
  R_CheckUserInterrupt();
}

// Unlike R_CheckUserInterrupt(), this returns instead of
// jumping out of the C code, so that the caller can free
// its malloc'd memory before raising an error. Main thread
// only.
static void check_interrupt_fn (void *dummy) {
  (void) dummy;
  R_CheckUserInterrupt();
}

static int r_interrupted (void) {
  return R_ToplevelExec(check_interrupt_fn, NULL) == FALSE;
}

void init_r_hooks (void) {
  mi_hooks_t h = {
    r_alloc, r_error, r_input_error, r_warning,
    r_check_interrupt, r_interrupted
  };
  mi_set_hooks(&h);
}

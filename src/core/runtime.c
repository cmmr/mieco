// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The hooks of mieco_core.h: what the kernels call, and where a binding
// says what each does. The core's own hooks, for a binding that sets
// none, are in standalone.c, which R's binding does not compile.

#include "mieco_core.h"

#include <stdarg.h>
#include <stdio.h>  // vsnprintf

#define MI_MSG_LEN 8192  // R's own limit for an error message

// All NULL until a binding sets them (mi_set_hooks()) or the guarded
// entry point puts the core's own where none is set (mi_begin()).
static mi_hooks_t hooks;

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

// For standalone.c: the core's own, wherever the binding set none.
void mi_default_hooks (const mi_hooks_t *own) {
  if (!hooks.alloc)           hooks.alloc           = own->alloc;
  if (!hooks.error)           hooks.error           = own->error;
  if (!hooks.input_error)     hooks.input_error     = own->input_error;
  if (!hooks.warning)         hooks.warning         = own->warning;
  if (!hooks.check_interrupt) hooks.check_interrupt = own->check_interrupt;
  if (!hooks.interrupted)     hooks.interrupted     = own->interrupted;
  if (!hooks.print)           hooks.print           = own->print;
  if (!hooks.mark)            hooks.mark            = own->mark;
  if (!hooks.release)         hooks.release         = own->release;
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

// The class of the input error being raised (mi_class_error()).
static const char *error_class = NULL;

const char *mi_error_class (void) {
  return error_class;
}

MI_NORET void mi_error (const char *fmt, ...) {
  error_class = NULL;
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.error(msg_buf);
}

MI_NORET void mi_input_error (const char *arg, const char *sample, const char *fmt, ...) {
  error_class = NULL;
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.input_error(arg, sample, msg_buf);
}

MI_NORET void mi_class_error (const char *cls, const char *arg, const char *fmt, ...) {
  error_class = cls;
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.input_error(arg, NULL, msg_buf);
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

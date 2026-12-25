// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The hooks of mieco_core.h: what the kernels call, and where a binding
// says what each does. The core's own hooks, for a binding that sets
// none, are in standalone.c, which R's binding does not compile.

#include "mieco_core.h"

#include <stdarg.h>
#include <stdio.h>  // vsnprintf

// vsnprintf(), with the exponents of numbers as C99 writes them. MinGW's
// printf writes three digits (1e+030) where it links Windows' old runtime,
// which R before 4.2 does, as that runtime does itself; R's error() wrote
// the numbers of a message with its own code, and gave two. So there a
// zero is taken out of "e+0dd" and "e-0dd" after a digit.
int mi_vsnprintf (char *buf, size_t size, const char *fmt, va_list ap) {
  int n = vsnprintf(buf, size, fmt, ap);
  #if defined(__MINGW32__)
    if (buf && size) {
      // (The three characters before, as they were read: the text closes
      // up behind `in` as zeros are taken out.)
      char *out = buf;
      char  p1 = 0, p2 = 0, p3 = 0;
      for (const char *in = buf; *in; in++) {
        char c = *in;
        int  drop =
          c == '0' && (p1 == '+' || p1 == '-') && (p2 == 'e' || p2 == 'E') &&
          ((p3 >= '0' && p3 <= '9') || p3 == '.') &&
          in[1] >= '0' && in[1] <= '9' && in[2] >= '0' && in[2] <= '9' &&
          !(in[3] >= '0' && in[3] <= '9');
        p3 = p2; p2 = p1; p1 = c;
        if (!drop) *out++ = c;
      }
      *out = '\0';
      n = (int) (out - buf);
    }
  #endif
  return n;
}

#define MI_MSG_LEN 8192  // R's own limit for an error message

// All NULL until a binding sets them (mi_set_hooks()) or the guarded
// entry point puts the core's own where none is set (mi_begin()).
static mi_hooks_t hooks;

void mi_set_hooks (const mi_hooks_t *h) {
  if (h->alloc)           hooks.alloc           = h->alloc;
  if (h->error)           hooks.error           = h->error;
  if (h->input_error)     hooks.input_error     = h->input_error;
  if (h->not_native)      hooks.not_native      = h->not_native;
  if (h->warning)         hooks.warning         = h->warning;
  if (h->message)         hooks.message         = h->message;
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
  if (!hooks.not_native)      hooks.not_native      = own->not_native;
  if (!hooks.warning)         hooks.warning         = own->warning;
  if (!hooks.message)         hooks.message         = own->message;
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
  mi_vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.error(msg_buf);
}

MI_NORET void mi_input_error (const char *arg, const char *sample, const char *fmt, ...) {
  error_class = NULL;
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.input_error(arg, sample, msg_buf);
}

MI_NORET void mi_class_error (const char *cls, const char *arg, const char *fmt, ...) {
  error_class = cls;
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.input_error(arg, NULL, msg_buf);
}

MI_NORET void mi_not_native (const char *arg, const char *fmt, ...) {
  error_class = NULL;
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.not_native(arg, msg_buf);
}

// The class and samples of the warning being raised (mi_class_warning()).
static const char        *warning_class     = NULL;
static const char *const *warning_samples   = NULL;
static size_t             n_warning_samples = 0;

const char *mi_warning_class (void) {
  return warning_class;
}

const char *const *mi_warning_samples (size_t *n) {
  *n = n_warning_samples;
  return warning_samples;
}

void mi_warning (const char *fmt, ...) {
  // (Set each time: a hook may leave the call, as R's does when warnings
  // are errors.)
  warning_class     = NULL;
  warning_samples   = NULL;
  n_warning_samples = 0;
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.warning(msg_buf);
}

void mi_class_warning (const char *cls, const char *const *samples, size_t n, const char *fmt, ...) {
  warning_class     = cls;
  warning_samples   = samples;
  n_warning_samples = n;
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.warning(msg_buf);
}

void mi_message (const mi_message_t *m) {
  hooks.message(m);
}

void mi_printf (const char *fmt, ...) {
  char buf[MI_MSG_LEN];
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(buf, sizeof(buf), fmt, ap);
  va_end(ap);
  hooks.print(buf);
}

void mi_check_interrupt (void) {
  hooks.check_interrupt();
}

int mi_interrupted (void) {
  return hooks.interrupted();
}


//======================================================
// signif(x, digits): x to `digits` significant digits.
// x is scaled by a power of ten so that those digits are
// before the point, rounded (a half to even) and scaled
// back, which is how R's signif() answers for x between
// 1e-20 and 1e20: the same bits there, also where x is
// halfway in decimal but not in binary (0.015 is 0.02).
// The powers of ten that this needs are from a table,
// each exact, so that no machine's pow() has a say.
// R's own functions take this one too (auto_pseudocount()
// in R/validate.r), so that every binding rounds alike
// beyond that range as well.
//======================================================
static const double TEN[] = {
  1e0,  1e1,  1e2,  1e3,  1e4,  1e5,  1e6,  1e7,  1e8,  1e9,  1e10, 1e11,
  1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22 };

double mi_fprec (double x, double digits) {
  if (x == 0 || !mi_isfinite(x)) return x;
  int    e = (int) digits - 1 - (int) floor(log10(fabs(x)));
  int    a = abs(e);
  double p = a <= 22 ? TEN[a] : pow(10, a);
  if (!mi_isfinite(p)) return x;   // Too small to scale.
  return e >= 0 ? nearbyint(x * p) / p : nearbyint(x / p) * p;
}

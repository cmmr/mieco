// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The hooks of mieco_core.h: what the kernels call, and where a binding
// says what each does. The core's own hooks, for a binding that sets
// none, are in standalone.c, which R's binding does not compile.

#include "mieco_core.h"
#include "mieco_api.h"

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
  if (h->vector)          hooks.vector          = h->vector;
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

void *mi_vector (int type, size_t n) {
  return hooks.vector ? hooks.vector(type, n) : NULL;
}

// Messages are written here before the hook is called: main thread only,
// as the hooks are.
static char msg_buf[MI_MSG_LEN];

// What mi_raise() or mi_warn() was given, while the hook runs.
static const mi_condition_t *condition = NULL;

const mi_condition_t *mi_condition (void) {
  return condition;
}

// # nocov start: R's binding reads the fields themselves (test_core.c)
mi_node *mi_condition_fields (mi_pool *pool, const mi_condition_t *c) {
  mi_node *x[5];
  const char *const NAMES[5] = { "arg", "samples", "columns", "n_dropped", "n_used" };
  x[0] = c->arg     ? mi_node_string(pool, c->arg)       : NULL;
  x[1] = c->samples ? mi_node_copy(pool, c->samples)     : NULL;
  x[2] = c->columns ? mi_node_copy(pool, c->columns)     : NULL;
  x[3] = c->n_used || c->n_dropped ? mi_node_integer(pool, c->n_dropped) : NULL;
  x[4] = c->n_used || c->n_dropped ? mi_node_integer(pool, c->n_used)    : NULL;
  size_t n = 0;
  for (int k = 0; k < 5; k++) n += x[k] != NULL;
  mi_node *out = mi_node_new(pool, MI_T_LIST, n);
  n = 0;
  for (int k = 0; k < 5 && out; k++) if (x[k]) mi_node_set(pool, out, n++, NAMES[k], x[k]);
  return out;
}
// # nocov end


//======================================================
// mi_try(): while one runs, errors end it, and what is
// said is kept. The binding's hooks hear nothing.
//======================================================
extern MI_THREAD_LOCAL int mi_call_depth;   // value.c

typedef struct trap {
  struct trap  *outer;
  jmp_buf       back;
  mi_outcome_t *out;
  mi_said_t    *last;
} trap_t;

static trap_t *trap = NULL;

void mi_try_reset (void) {
  trap = NULL;
}

int mi_try (void (*run)(void *arg), void *arg, mi_outcome_t *out) {
  // The trap is on the stack, where a jmp_buf has the alignment it needs
  // (16 bytes on 64-bit Windows, whose setjmp() saves vector registers with
  // aligned moves: in memory of mi_alloc()'s, R 3.6 there ended without a
  // word). It lives as long as run() does.
  trap_t       t;
  volatile int depth = mi_call_depth;   // (Not in a register that longjmp() would undo.)
  memset(out, 0, sizeof(*out));
  memset(&t,  0, sizeof(t));
  t.outer = trap;
  t.out   = out;
  trap    = &t;
  if (setjmp(t.back) == 0) run(arg);
  else {
    free_all();   // safe_malloc()'s, if the error left any
    mi_call_depth = depth;
  }
  trap = t.outer;
  return out->status;
}

static const char *kept_text (const char *s) {
  if (!s) return NULL;
  size_t n = strlen(s) + 1;
  char  *t = (char *) mi_alloc(n, 1);
  memcpy(t, s, n);
  return t;
}

static mi_condition_t kept_condition (const mi_condition_t *c) {
  mi_condition_t k = *c;   // (Its nodes are the call's.)
  k.text = kept_text(c->text);
  k.arg  = kept_text(c->arg);
  return k;
}

MI_NORET static void caught (int status, const mi_condition_t *c) {
  trap->out->status = status;
  trap->out->error  = kept_condition(c);
  longjmp(trap->back, 1);
}

static mi_said_t *overheard (void) {
  mi_said_t *s = (mi_said_t *) mi_alloc(1, sizeof(mi_said_t));
  memset(s, 0, sizeof(*s));
  if (trap->last) trap->last->next = s; else trap->out->said = s;
  trap->last = s;
  return s;
}


//======================================================
// Errors.
//======================================================

// The class of the input error being raised (mi_class_error()).
static const char *error_class = NULL;

const char *mi_error_class (void) {
  return error_class;
}

MI_NORET void mi_error (const char *fmt, ...) {
  error_class = NULL;
  condition   = NULL;
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  if (trap) {
    mi_condition_t c = { msg_buf, NULL, NULL, NULL, NULL, 0, 0 };
    caught(MI_ERROR, &c);
  }
  hooks.error(msg_buf);
}

// Memory that was refused: the end of the whole call, past any mi_try(), whose
// caller would take it for something about the data (a level of a `split`
// without a result).
MI_NORET void mi_no_memory (const char *fmt, ...) {
  error_class = NULL;
  condition   = NULL;
  trap        = NULL;
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.error(msg_buf);
}

// An input error whose text is in msg_buf. `full`: all its fields, or NULL.
MI_NORET static void input_error (const char *cls, const char *arg, const char *sample, const mi_condition_t *full) {
  error_class = cls;
  condition   = full;
  if (trap) {
    mi_condition_t c = { msg_buf, cls, arg, NULL, NULL, 0, 0 };
    if (full) { c = *full; c.text = msg_buf; }
    else if (sample) c.samples = mi_node_string(NULL, sample);
    caught(MI_INPUT_ERROR, &c);
  }
  hooks.input_error(arg, sample, msg_buf);
}

MI_NORET void mi_input_error (const char *arg, const char *sample, const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  input_error(NULL, arg, sample, NULL);
}

MI_NORET void mi_class_error (const char *cls, const char *arg, const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  input_error(cls, arg, NULL, NULL);
}

static void put_text (const char *text) {
  size_t n = strlen(text);
  if (n > sizeof(msg_buf) - 1) n = sizeof(msg_buf) - 1;
  if (text != msg_buf) memmove(msg_buf, text, n);
  msg_buf[n] = '\0';
}

MI_NORET void mi_raise (const mi_condition_t *c) {
  put_text(c->text);
  // (For a hook that reads one sample, by its name.)
  const mi_node *s = c->samples;
  input_error(c->cls, c->arg, s && s->type == MI_T_STRING && s->n ? s->v.s[0] : NULL, c);
}

MI_NORET void mi_not_native (const char *arg, const char *fmt, ...) {
  error_class = NULL;
  condition   = NULL;
  trap        = NULL;   // It ends the whole call.
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.not_native(arg, msg_buf);
}


//======================================================
// Warnings and messages.
//======================================================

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

// A warning whose text is in msg_buf. (All of its parts are set each time: a
// hook may leave the call, as R's does when warnings are errors.)
static void warning (const char *cls, const char *const *samples, size_t n, const mi_condition_t *full) {
  if (trap) {
    mi_condition_t c = { msg_buf, cls, NULL, NULL, NULL, 0, 0 };
    if (full) { c = *full; c.text = msg_buf; }
    else if (samples) {
      mi_node *s = mi_node_new(NULL, MI_T_STRING, n);
      for (size_t k = 0; k < n; k++) s->v.s[k] = samples[k];
      c.samples = s;
    }
    overheard()->warning = kept_condition(&c);
    return;
  }
  warning_class     = cls;
  warning_samples   = samples;
  n_warning_samples = n;
  condition         = full;
  hooks.warning(msg_buf);
  condition         = NULL;
}

void mi_warning (const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  warning(NULL, NULL, 0, NULL);
}

void mi_class_warning (const char *cls, const char *const *samples, size_t n, const char *fmt, ...) {
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  warning(cls, samples, n, NULL);
}

void mi_warn (const mi_condition_t *c) {
  put_text(c->text);
  const mi_node *s = c->samples;
  int names = s && s->type == MI_T_STRING;
  warning(c->cls, names ? s->v.s : NULL, names ? s->n : 0, c);
}

void mi_message (const mi_message_t *m) {
  if (trap) {
    mi_said_t *s = overheard();
    s->is_message   = 1;
    s->message      = *m;
    s->message.text = kept_text(m->text);
    return;
  }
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
  // (A larger power of ten is no double, and pow()'s last bit is the library's.)
  if (a > 22) {
    char s[64];
    snprintf(s, sizeof s, "%.*e", digits < 1 ? 0 : (int) digits - 1, x);
    return strtod(s, NULL);
  }
  double p = TEN[a];
  return e >= 0 ? nearbyint(x * p) / p : nearbyint(x / p) * p;
}

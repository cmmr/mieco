// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

#include "mieco.h"
#include "size_factors.h"

extern MI_THREAD_LOCAL int mi_call_depth;   // core/value.c: how many calls by name run.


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

// (In a call by name, native_call(), a plain error or warning has no call of
// mieco's own: R's functions name none either.)
MI_NORET static void r_error (const char *msg) {
  if (mi_call_depth > 0) mieco_plain_error(msg);
  error("%s", msg);
}

MI_NORET static void r_input_error (const char *arg, const char *sample, const char *msg) {
  const mi_condition_t *c = mi_condition();
  if (c) mieco_condition(c, 1);
  mieco_class_error(mi_error_class(), arg, sample, msg);
}

MI_NORET static void r_not_native (const char *arg, const char *msg) {
  mieco_not_native(arg, msg);
}

static void r_warning (const char *msg) {
  const mi_condition_t *c = mi_condition();
  if (c) mieco_condition(c, 0);
  else if (mi_warning_class()) {
    size_t             n;
    const char *const *samples = mi_warning_samples(&n);
    mieco_class_warning(mi_warning_class(), samples, n, msg);
  }
  else if (mi_call_depth > 0) mieco_plain_warning(msg);
  else warning("%s", msg);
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

typedef struct { void *vmax; SEXP vectors; } mark_t;

static void *r_mark (void) {
  void   *vmax = vmaxget();
  mark_t *m    = (mark_t *) R_alloc(1, sizeof(mark_t));
  m->vmax    = vmax;
  m->vectors = mieco_vectors(NULL);
  return m;
}

static void r_release (void *mark) {
  mark_t m = *(mark_t *) mark;
  mieco_vectors(m.vectors);
  vmaxset(m.vmax);
}

static void r_print (const char *msg) {
  Rprintf("%s", msg);
}

// The samples' names, for the errors of the size factors:
// em->sample_names is a character vector or R's NULL, or C's NULL in a
// call by nodes, whose tables name their samples themselves.
static const char *r_sample_name (const ecomatrix_t *em, int s) {
  SEXP nm = (SEXP) em->sample_names;
  if (nm && nm != R_NilValue && TYPEOF(nm) == STRSXP && s < XLENGTH(nm) &&
      STRING_ELT(nm, s) != NA_STRING)
    return CHAR(STRING_ELT(nm, s));
  return NULL;
}

void init_r_hooks (void) {
  mi_hooks_t h = {
    r_alloc, r_error, r_input_error, r_not_native, r_warning, mieco_message,
    r_check_interrupt, r_interrupted, r_print,
    r_mark, r_release, mieco_vector
  };
  mi_set_hooks(&h);

  sf_set_sample_name(r_sample_name);
}

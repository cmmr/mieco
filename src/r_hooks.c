// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

#include "mieco.h"
#include "size_factors.h"
#include <Rmath.h>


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

MI_NORET static void r_error (const char *msg) {
  error("%s", msg);
}

MI_NORET static void r_input_error (const char *arg, const char *sample, const char *msg) {
  mieco_class_error(mi_error_class(), arg, sample, msg);
}

NORET static void r_not_native (const char *arg, const char *msg) {
  mieco_not_native(arg, msg);
}

static void r_warning (const char *msg) {
  if (mi_warning_class()) {
    size_t             n;
    const char *const *samples = mi_warning_samples(&n);
    mieco_class_warning(mi_warning_class(), samples, n, msg);
  }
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

static void *r_mark (void) {
  return vmaxget();
}

static void r_release (void *mark) {
  vmaxset(mark);
}

static void r_print (const char *msg) {
  Rprintf("%s", msg);
}

// dnorm() is a macro of Rmath.h, for dnorm4().
static double r_dnorm (double x, double mu, double sigma, int give_log) {
  return dnorm(x, mu, sigma, give_log);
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

// df() is the F density in Rmath.h; mieco.h has no other use of the name.
static double r_df (double x, double df1, double df2, int give_log) {
  return Rf_df(x, df1, df2, give_log);
}

void init_r_hooks (void) {
  mi_hooks_t h = {
    r_alloc, r_error, r_input_error, r_not_native, r_warning, mieco_message,
    r_check_interrupt, r_interrupted, r_print,
    r_mark, r_release
  };
  mi_set_hooks(&h);

  // R's maths library, for the kernels (mi_math_t).
  mi_math_t m = {
    pt,
    qt,
    pf,
    pchisq,
    pbeta,
    pgamma,
    qgamma,
    pnbinom,
    qnbinom,
    pnbinom_mu,
    qnbinom_mu,
    psignrank,
    r_dnorm,
    lgammafn,
    digamma,
    trigamma,
    choose,
    lchoose,
    r_df,
    plogis,
    fprec
  };
  mi_set_math(&m);

  sf_set_sample_name(r_sample_name);
}

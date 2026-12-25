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

MI_NORET void mi_not_native (const char *arg, const char *fmt, ...) {
  error_class = NULL;
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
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
  vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
  va_end(ap);
  hooks.warning(msg_buf);
}

void mi_class_warning (const char *cls, const char *const *samples, size_t n, const char *fmt, ...) {
  warning_class     = cls;
  warning_samples   = samples;
  n_warning_samples = n;
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(msg_buf, sizeof(msg_buf), fmt, ap);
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

// signif() for the few digits that a message shows and a default is
// rounded to: x with `digits` of its digits before the point, rounded (a
// half to even), and put back.
static double own_fprec (double x, double digits) {   // # nocov start: R has its own (test_core.c)
  if (x == 0 || !mi_isfinite(x)) return x;
  int    e = (int) digits - 1 - (int) floor(log10(fabs(x)));
  double p = pow(10, abs(e));
  if (!mi_isfinite(p)) return x;   // Too small to scale.
  return e >= 0 ? nearbyint(x * p) / p : nearbyint(x / p) * p;
}                                                     // # nocov end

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
  own_plogis,
  own_fprec
};

// 1 once a binding has given R's maths library (all of it, as R's does).
int mi_has_math (void) {
  return math.lgammafn != own_lgammafn;
}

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
  if (m->fprec) math.fprec = m->fprec;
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
double mi_fprec (double x, double digits) { return math.fprec(x, digits); }
=======


//======================================================
// signif(x, digits): x to `digits` significant digits.
// Powers of ten come from a table, each the double
// nearest to it, so that no machine's pow() has a say.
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

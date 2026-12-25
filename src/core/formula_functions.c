// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The functions that a formula may call, defined and run here so that a
// formula means the same in every binding: logarithms, exp(), sqrt(), abs();
// scale(); poly(), ns() and bs(), of several columns; factor().
//
// Written from the functions' help pages, their outputs, and textbooks (the
// Cox-de Boor recurrence for B-splines, C. de Boor, "A Practical Guide to
// Splines", 1978, chapters IX and X; the null space of a matrix by QR, Golub &
// Van Loan, "Matrix Computations", section 5.4; the recurrence of orthogonal
// polynomials on given points, G. E. Forsythe, 1957), never from R's source:
// see formula.h, and plans/formula_spec.md, section 5.5, which has each one's
// definition and how it was found.
//
// sum_of() and dot() are compensated (Neumaier); when the core has a shared
// compensated sum, they can go.

#include "formula.h"
#include "linalg.h"
#include "select.h"
#include "stats.h"

#include <float.h>
#include <stdio.h>   // snprintf


// Text from pieces, ended by NULL.
static const char *paste (const char *first, ...) {
  mi_text_t t = { NULL, 0, 0 };
  va_list   ap;
  va_start(ap, first);
  for (const char *s = first; s; s = va_arg(ap, const char *)) mi_text_adds(&t, s);
  va_end(ap);
  return mi_text_end(&t);
}

static const char *number (int k) {
  char s[16];
  snprintf(s, sizeof(s), "%d", k);
  return paste(s, NULL);
}


//======================================================
// The functions, and the arguments that each takes.
//======================================================
enum { A_BASE, A_CENTER, A_SCALE, A_DEGREE, A_RAW, A_DF, A_KNOTS, A_INTERCEPT, A_BOUNDARY, N_ARGS };
static const char *const ARG[N_ARGS] = { "base", "center", "scale", "degree", "raw", "df", "knots", "intercept", "Boundary.knots" };

// `args`: after the values, by position, the last `named` of them only by
// name; ended by -1.
static const struct {
  const char *name, *pkg;
  int         fn, kind, args[7], named;
} FUNCTIONS[] = {
  { "I",         "base",    MI_FN_I,      MI_K_VALUE,    { -1 },                                                          0 },
  { "log",       "base",    MI_FN_LOG,    MI_K_VALUE,    { A_BASE, -1 },                                                  0 },
  { "log2",      "base",    MI_FN_LOG2,   MI_K_VALUE,    { -1 },                                                          0 },
  { "log10",     "base",    MI_FN_LOG10,  MI_K_VALUE,    { -1 },                                                          0 },
  { "log1p",     "base",    MI_FN_LOG1P,  MI_K_VALUE,    { -1 },                                                          0 },
  { "exp",       "base",    MI_FN_EXP,    MI_K_VALUE,    { -1 },                                                          0 },
  { "sqrt",      "base",    MI_FN_SQRT,   MI_K_VALUE,    { -1 },                                                          0 },
  { "abs",       "base",    MI_FN_ABS,    MI_K_VALUE,    { -1 },                                                          0 },
  { "scale",     "base",    MI_FN_SCALE,  MI_K_VALUE,    { A_CENTER, A_SCALE, -1 },                                       0 },
  { "poly",      "stats",   MI_FN_POLY,   MI_K_COLUMNS,  { A_DEGREE, A_RAW, -1 },                                         1 },
  { "ns",        "splines", MI_FN_NS,     MI_K_COLUMNS,  { A_DF, A_KNOTS, A_INTERCEPT, A_BOUNDARY, -1 },                  0 },
  { "bs",        "splines", MI_FN_BS,     MI_K_COLUMNS,  { A_DF, A_KNOTS, A_DEGREE, A_INTERCEPT, A_BOUNDARY, -1 },        0 },
  { "cbind",     "base",    MI_FN_CBIND,  MI_K_COLUMNS,  { -1 },                                                          0 },
  { "factor",    "base",    MI_FN_FACTOR, MI_K_CATEGORY, { -1 },                                                          0 },
  { "as.factor", "base",    MI_FN_FACTOR, MI_K_CATEGORY, { -1 },                                                          0 } };

#define N_FUNCTIONS ((int) (sizeof(FUNCTIONS) / sizeof(FUNCTIONS[0])))

static const char THE_SET[] =
  "log(), log2(), log10(), log1p(), exp(), sqrt(), abs(), scale(), poly(), ns(), bs(), cbind() and factor()";

static int find_function (const mi_expr_t *e) {
  if (e->op != MI_E_CALL) return -1;
  for (int k = 0; k < N_FUNCTIONS; k++)
    if (strcmp(FUNCTIONS[k].name, e->name) == 0 && (!e->pkg || strcmp(FUNCTIONS[k].pkg, e->pkg) == 0)) return k;
  return -1;
}

int mi_function_fits (const mi_expr_t *call, int inside) {
  int k = find_function(call);
  return k >= 0 && (!inside || FUNCTIONS[k].kind == MI_K_VALUE);
}

// The first argument that no name gives to another: the values.
const mi_expr_t *mi_function_values (const mi_expr_t *call) {
  for (int k = 0; k < call->n_args; k++)
    if (!call->arg_names || !call->arg_names[k] || strcmp(call->arg_names[k], "x") == 0) return call->args[k];
  return NULL;
}

const char *mi_formula_outside_text (const mi_expr_t *e) {
  const char *text = mi_expr_text(e, 1);
  int         k    = find_function(e);
  if (k >= 0 && !e->odd)
    return paste("`formula` can't hold `", text, "` within another function: ", FUNCTIONS[k].name,
                 FUNCTIONS[k].kind == MI_K_CATEGORY ? "() makes a category, " : "() makes several columns, ",
                 "which must be a variable of its own.", NULL);
  return paste("`formula` can't hold `", text, "`: a formula takes columns of `data`, arithmetic on them in I(), and the functions ",
               THE_SET, ". Add the values to `data` as a column of their own, and name that.", NULL);
}


//======================================================
// The arguments of a call: all but the values are
// constants.
//======================================================
double mi_function_value (int fn, double base, double x) {
  if (mi_isnan(x)) return x;
  switch (fn) {
    case MI_FN_LOG:
      // As R has it: log2() and log10() for those bases.
      x = base == 0 ? log(x) : base == 2 ? log2(x) : base == 10 ? log10(x) : log(x) / log(base);
      break;
    case MI_FN_LOG2:  x = log2(x);  break;
    case MI_FN_LOG10: x = log10(x); break;
    case MI_FN_LOG1P: x = log1p(x); break;
    case MI_FN_EXP:   x = exp(x);   break;
    case MI_FN_SQRT:  x = sqrt(x);  break;
    case MI_FN_ABS:   x = fabs(x);  break;
    default: break;
  }
  return mi_isnan(x) ? NAN : x;
}

static int constant (const mi_expr_t *e, double *v) {
  double a, b;
  if (mi_expr_is_binary(e)) {
    if (e->op == MI_E_TILDE || e->op == MI_E_BAR || e->op == MI_E_BAR2 || e->op == MI_E_COLON || e->op == MI_E_IN) return 0;
    if (!constant(e->l, &a) || !constant(e->r, &b)) return 0;
    *v = mi_formula_calculate(e->op, a, b);
    return 1;
  }
  switch (e->op) {
    case MI_E_NUMBER: *v = e->num; return 1;
    case MI_E_PAREN: case MI_E_PLUS1: return constant(e->l, v);
    case MI_E_MINUS1: if (!constant(e->l, v)) return 0; *v = -*v; return 1;
    case MI_E_CALL: {
      int k = find_function(e);
      if (k < 0 || FUNCTIONS[k].kind != MI_K_VALUE || FUNCTIONS[k].fn == MI_FN_SCALE || e->n_args != 1 || e->arg_names) return 0;
      if (!constant(e->args[0], &a)) return 0;
      *v = mi_function_value(FUNCTIONS[k].fn, 0, a);
      return 1;
    }
    default: return 0;
  }
}

// A constant, or c(...) of some.
static int constants (const mi_expr_t *e, double **v, int *n) {
  if (e->op == MI_E_CALL && !e->pkg && !e->odd && !e->arg_names && strcmp(e->name, "c") == 0) {
    *n = e->n_args;
    *v = (double *) mi_alloc((size_t) *n + 1, sizeof(double));
    for (int k = 0; k < *n; k++) if (!constant(e->args[k], *v + k) || !mi_isfinite((*v)[k])) return 0;
    return 1;
  }
  *n = 1;
  *v = (double *) mi_alloc(1, sizeof(double));
  return constant(e, *v) && mi_isfinite(**v);
}

static int flag (const mi_expr_t *e, int *v) {
  if (e->op != MI_E_TRUE && e->op != MI_E_FALSE) return 0;
  *v = e->op == MI_E_TRUE;
  return 1;
}

static int fail_call (const mi_expr_t *call, mi_formula_err_t *err, const char *first, const char *more) {
  return mi_formula_fail(err, MI_F_TERMS, "formula", paste("`", mi_expr_text(call, 1), "` in `formula`: ", first, more, NULL));
}

int mi_function_read (const mi_expr_t *call, mi_call_t *f, mi_formula_err_t *err) {

  int k = find_function(call), at = 0, given[N_ARGS] = { 0 };
  memset(f, 0, sizeof(*f));
  f->fn         = FUNCTIONS[k].fn;
  f->kind       = FUNCTIONS[k].kind;
  f->center     = f->scale = MI_ON;
  f->degree     = f->fn == MI_FN_BS ? 3 : 1;

  mi_text_t takes = { NULL, 0, 0 };
  mi_text_adds(&takes, FUNCTIONS[k].name);
  mi_text_adds(&takes, "() takes x");
  for (int j = 0; FUNCTIONS[k].args[j] >= 0; j++) { mi_text_adds(&takes, ", "); mi_text_adds(&takes, ARG[FUNCTIONS[k].args[j]]); }

  int n_pos = 0;
  while (FUNCTIONS[k].args[n_pos] >= 0) n_pos++;
  n_pos -= FUNCTIONS[k].named;

  f->x = mi_function_values(call);
  if (f->fn == MI_FN_CBIND) {
    for (int j = 0; j < call->n_args; j++)
      if (call->args[j]->op != MI_E_NAME || call->arg_names)
        return fail_call(call, err, "cbind() takes columns of `data` by their names", ", such as cbind(lat, lon).");
    if (f->x) return MI_F_OK;
  }
  if (!f->x) return fail_call(call, err, mi_text_end(&takes), " here.");

  // By name first, then those left by position.
  const mi_expr_t *arg[N_ARGS] = { NULL };
  for (int j = 0; j < call->n_args; j++) {
    const char *name = call->arg_names ? call->arg_names[j] : NULL;
    if (call->args[j] == f->x || !name) continue;
    int a = 0;
    while (FUNCTIONS[k].args[a] >= 0 && strcmp(ARG[FUNCTIONS[k].args[a]], name) != 0) a++;
    a = FUNCTIONS[k].args[a];
    if (a < 0 || given[a]) return fail_call(call, err, mi_text_end(&takes), ", each once, by these names.");
    given[a] = 1;
    arg[a]   = call->args[j];
  }
  for (int j = 0; j < call->n_args; j++) {
    if (call->args[j] == f->x || (call->arg_names && call->arg_names[j])) continue;
    while (at < n_pos && given[FUNCTIONS[k].args[at]]) at++;
    if (at == n_pos) return fail_call(call, err, mi_text_end(&takes), FUNCTIONS[k].named ? " (raw by its name)." : ", and no more.");
    int a = FUNCTIONS[k].args[at];
    given[a] = 1;
    arg[a]   = call->args[j];
  }

  for (int a = 0; a < N_ARGS; a++) {
    if (!arg[a] || arg[a]->op == MI_E_NULL) { given[a] = 0; continue; }
    double *v = NULL;
    int     n = 0, on = 0, is_flag = flag(arg[a], &on);
    int     ok = is_flag || constants(arg[a], &v, &n), whole = !is_flag && ok && n == 1 && v[0] == floor(v[0]) && fabs(v[0]) < 1e6;
    const char *must = "must be a number.";
    switch (a) {
      case A_BASE:      ok = ok && n == 1 && v[0] > 0 && v[0] != 1; must = "must be a positive number other than 1."; if (ok) f->base = v[0]; break;
      case A_CENTER:
      case A_SCALE: {
        ok = ok && (is_flag || n == 1);
        must = "must be TRUE, FALSE or a number.";
        if (!ok) break;
        *(a == A_CENTER ? &f->center : &f->scale) = !is_flag ? MI_GIVEN : on ? MI_ON : MI_OFF;
        if (!is_flag) *(a == A_CENTER ? &f->center_by : &f->scale_by) = v[0];
        break;
      }
      case A_DEGREE:    ok = whole && v[0] >= 1 && v[0] <= MI_MAX_DEGREE; must = "must be a whole number from 1 to 20."; if (ok) f->degree = (int) v[0]; break;
      case A_DF:        ok = whole && v[0] >= 1; must = "must be a whole number of at least 1."; if (ok) f->df = (int) v[0]; break;
      case A_RAW:       ok = is_flag; must = "must be TRUE or FALSE."; f->raw       = on; break;
      case A_INTERCEPT: ok = is_flag; must = "must be TRUE or FALSE."; f->intercept = on; break;
      case A_KNOTS:     ok = ok && !is_flag; must = "must be numbers, such as c(7, 14)."; f->knots = v; f->n_knots = n; break;
      default:          ok = ok && !is_flag && n == 2 && v[0] != v[1]; must = "must be two numbers, such as c(0, 28).";
                        if (ok) { f->boundary[0] = v[0] < v[1] ? v[0] : v[1]; f->boundary[1] = v[0] < v[1] ? v[1] : v[0]; }
    }
    if (!ok) return fail_call(call, err, paste("`", ARG[a], "` ", NULL), must);
  }
  f->has_boundary = given[A_BOUNDARY];

  if (f->fn == MI_FN_NS || f->fn == MI_FN_BS) {
    if (given[A_DF] && given[A_KNOTS]) return fail_call(call, err, "give `df` or `knots`", ", not both.");
    int least = f->fn == MI_FN_NS ? 1 + f->intercept : f->degree + f->intercept;
    if (given[A_DF] && f->df < least) return fail_call(call, err, "`df` must be at least ", paste(number(least), " here.", NULL));
    f->n_inner = given[A_DF] ? f->df - least : f->n_knots;
    if (given[A_KNOTS]) sort_values(f->knots, f->n_knots);
  }
  return MI_F_OK;
}

int mi_functions_check (const mi_expr_t *e, mi_formula_err_t *err) {
  const mi_expr_t **spine;
  int n, status = MI_F_OK;
  e = mi_expr_spine(e, &spine, &n);
  for (int k = 0; k < n && !status; k++) status = mi_functions_check(spine[k]->r, err);
  if (!status && e->l) status = mi_functions_check(e->l, err);
  if (!status && e->r) status = mi_functions_check(e->r, err);
  if (!status && e->op == MI_E_CALL && find_function(e) >= 0) {
    mi_call_t f;
    status = mi_function_read(e, &f, err);
    if (!status) status = mi_functions_check(f.x, err);   // (cbind() has names only.)
  }
  else if (e->op == MI_E_CALL) for (int k = 0; k < e->n_args && !status; k++) status = mi_functions_check(e->args[k], err);
  return status;
}


//======================================================
// Columns made of all the values: scale(), poly(), ns(),
// bs(). Missing values stay missing, and count for
// nothing. What new data need (centre, knots, ...) is
// the fit.
//======================================================
static double dot (const double *a, const double *b, int n) {
  double s = 0, c = 0;
  for (int i = 0; i < n; i++) {
    double x = a[i] * (b ? b[i] : 1), t = s + x;
    c += fabs(s) >= fabs(x) ? (s - t) + x : (x - t) + s;
    s  = t;
  }
  return s + c;
}

// scale(x, center, scale). Fit: the two, 0 and 1 where there is none.
static void scaled (const mi_call_t *f, const double *x, int n, double *fit, const double *was, const double *v, int m, double *out) {
  if (was) memcpy(fit, was, 2 * sizeof(double));
  else {
    double *z = (double *) mi_alloc((size_t) m + 1, sizeof(double));
    fit[0] = f->center == MI_ON ? mi_mean_exact(v, m) : f->center == MI_GIVEN ? f->center_by : 0;
    for (int i = 0; i < m; i++) z[i] = v[i] - fit[0];
    // (Without a centre: the root of the mean square about 0.)
    fit[1] = f->scale == MI_ON ? sqrt(dot(z, z, m) / (m > 1 ? m - 1 : 1)) : f->scale == MI_GIVEN ? f->scale_by : 1;
  }
  for (int i = 0; i < n; i++) out[i] = mi_isnan(x[i]) ? x[i] : (x[i] - fit[0]) / fit[1];
}

// poly(x, degree): the orthonormal polynomials of degrees 1 .. d on the
// values, of positive leading coefficients. Each is the one before times the
// centred values, made orthogonal, twice, to the constant and to all before
// it. New data take the recurrence that these obey,
//   r[j] Q[j+1](x) = (x - a[j]) Q[j](x) - r[j-1] Q[j-1](x),   Q[0] = 1/sqrt(m).
// Fit: m, a[0 .. d-1], r[0 .. d-1].
static void polynomials (const mi_call_t *f, const double *x, int n, double *fit, const double *was, const double *v, int m, double *out) {

  int    d = f->degree;
  double *a = fit + 1, *r = fit + 1 + d;
  if (was) memcpy(fit, was, (size_t) (1 + 2 * d) * sizeof(double));
  else {
    double *Q = (double *) mi_alloc((size_t) m * (size_t) (d + 1), sizeof(double)), mean = mi_mean_exact(v, m);
    double *z = (double *) mi_alloc((size_t) m, sizeof(double)), *q2 = (double *) mi_alloc((size_t) m, sizeof(double));
    fit[0] = m;
    for (int i = 0; i < m; i++) { z[i] = v[i] - mean; Q[i] = 1 / sqrt((double) m); }
    for (int j = 0; j < d; j++) {
      const double *q = Q + (size_t) j * (size_t) m;
      double       *c = Q + (size_t) (j + 1) * (size_t) m;
      for (int i = 0; i < m; i++) { c[i] = z[i] * q[i]; q2[i] = q[i] * q[i]; }
      a[j] = mean + (j ? dot(z, q2, m) : 0);
      for (int pass = 0; pass < 2; pass++)
        for (int k = 0; k <= j; k++) {
          const double *p = Q + (size_t) k * (size_t) m;
          double        s = dot(c, p, m);
          for (int i = 0; i < m; i++) c[i] -= s * p[i];
        }
      r[j] = sqrt(dot(c, c, m));
      for (int i = 0; i < m; i++) c[i] /= r[j];
    }
    for (int j = 0; j < d; j++)
      for (int i = 0, k = 0; i < n; i++) out[(size_t) j * (size_t) n + (size_t) i] = mi_isnan(x[i]) ? x[i] : Q[(size_t) (j + 1) * (size_t) m + (size_t) k++];
    return;
  }
  for (int i = 0; i < n; i++) {
    double one = 0, now = 1 / sqrt(fit[0]);
    for (int j = 0; j < d; j++) {
      double y = ((x[i] - a[j]) * now - (j ? r[j - 1] * one : 0)) / r[j];
      out[(size_t) j * (size_t) n + (size_t) i] = mi_isnan(x[i]) ? x[i] : y;
      one = now;
      now = y;
    }
  }
}

// The B-splines of order k (degree k - 1) on the knots t (nt of them, the
// first and last k times), at x: nt - k values, or their first or second
// derivative. Beyond the ends, the polynomials of the first and last pieces.
#define MAX_ORDER (MI_MAX_DEGREE + 1)

static int piece (double x, const double *t, int nt, int k) {
  int j = k - 1;
  while (j + 1 < nt - k && t[j + 1] <= x) j++;
  return j;
}

// Those of order k that are not 0 in piece j: b[q] for q = j - k + 1 .. j,
// from b[0] on, by the recurrence (de Boor 1978, X (4)).
static void nonzero (double x, const double *t, int j, int k, double *b) {
  b[0] = 1;
  for (int r = 1; r < k; r++) {
    double from = 0;   // What B[q, r] gives to B[q, r + 1] and B[q - 1, r + 1].
    for (int s = 0; s < r; s++) {
      int    q = j - r + 1 + s;
      double w = b[s] / (t[q + r] - t[q]);
      b[s]  = from + (t[q + r] - x) * w;
      from  = (x - t[q]) * w;
    }
    b[r] = from;
  }
}

static void splines_at (double x, const double *t, int nt, int k, int derivative, double *out) {
  double b[MAX_ORDER + 1];
  int    K = nt - k, j = piece(x, t, nt, k);
  for (int q = 0; q < K; q++) out[q] = 0;
  if (derivative >= k) return;
  nonzero(x, t, j, k - derivative, b);
  // Those of a lower order, then their differences (X (10)), in place.
  double c[MAX_ORDER + 2] = { 0 };
  int    m = k - derivative;
  for (int q = 0; q < m; q++) c[q + derivative] = b[q];   // c[0] is that of j - k + 1.
  for (int o = m; o < k; o++)                             // From order o to o + 1.
    for (int q = 0; q < k; q++) {
      int    at = j - k + 1 + q;
      double w1 = at >= 0 && at + o < nt && t[at + o]         > t[at]     ? c[q] / (t[at + o] - t[at])                 : 0;
      double w2 = at + 1 + o < nt        && t[at + 1 + o]     > t[at + 1] ? c[q + 1] / (t[at + 1 + o] - t[at + 1])     : 0;
      c[q] = o * (w1 - w2);
    }
  for (int q = 0; q < k; q++) if (j - k + 1 + q >= 0 && j - k + 1 + q < K) out[j - k + 1 + q] = c[q];
}

// The knots: given, or quantiles of the values within the boundary, those on
// the boundary moved inside by an eighth of the way to the next.
static const char *set_knots (const mi_call_t *f, const double *v, int m, double *fit) {
  double *b = fit, *knots = fit + 2;
  int     n = f->n_inner;
  if (f->has_boundary) memcpy(b, f->boundary, sizeof(f->boundary));
  else {
    b[0] = b[1] = v[0];
    for (int i = 1; i < m; i++) { if (v[i] < b[0]) b[0] = v[i]; if (v[i] > b[1]) b[1] = v[i]; }
  }
  if (!(b[0] < b[1])) return "its values are all the same.";
  if (f->n_knots) {
    for (int k = 0; k < n; k++) {
      knots[k] = f->knots[k];
      if (!(knots[k] > b[0] && knots[k] < b[1])) return "`knots` must lie between the smallest and the largest value (or the `Boundary.knots`).";
    }
    return NULL;
  }
  if (!n) return NULL;
  double *in   = (double *) mi_alloc((size_t) m, sizeof(double)), *work = (double *) mi_alloc((size_t) m, sizeof(double));
  double *prob = (double *) mi_alloc((size_t) n, sizeof(double));
  int     k    = 0;
  for (int i = 0; i < m; i++) if (v[i] >= b[0] && v[i] <= b[1]) in[k++] = v[i];
  if (!k) return "no value lies between the `Boundary.knots`.";
  for (int j = 0; j < n; j++) prob[j] = (j + 1.0) / (n + 1.0);
  mi_quantile(in, k, prob, n, knots, work);
  int lo = 0, hi = 0;
  while (lo < n && knots[lo] <= b[0]) lo++;
  while (hi < n && knots[n - 1 - hi] >= b[1]) hi++;
  if (lo == n || hi == n) return "too many of its values are the same for so many `df`.";
  double up = b[0] + (knots[lo] - b[0]) / 8;
  for (int j = 0; j < lo; j++) knots[j] = up;
  double down = b[1] - (b[1] - knots[n - 1 - hi]) / 8;
  for (int j = 0; j < hi; j++) knots[n - 1 - j] = down;
  return NULL;
}

// bs(): the B-splines but the first (all, with an intercept). ns(): those
// combinations of them (of order 4) whose second derivatives are 0 at both
// ends, by an orthonormal basis of the null space of these two conditions, C
// (2 x K): the columns after the second of Q in the QR decomposition of C'.
// Beyond the ends ns() goes on as a line. Fit: the ends and the knots.
static void splines (const mi_call_t *f, const double *x, int n, const double *fit, double *out) {

  int     k = f->fn == MI_FN_NS ? 4 : f->degree + 1, ni = f->n_inner, nt = 2 * k + ni, K = k + ni, skip = !f->intercept, p = K - skip;
  double *t = (double *) mi_alloc((size_t) nt, sizeof(double)), *b = (double *) mi_alloc((size_t) K * 4, sizeof(double));
  for (int j = 0; j < k; j++) { t[j] = fit[0]; t[nt - 1 - j] = fit[1]; }
  for (int j = 0; j < ni; j++) t[k + j] = fit[2 + j];

  double *Q = NULL, *end = b + K;   // Values at the end, and the slopes.
  if (f->fn == MI_FN_NS) {
    double *C = (double *) mi_alloc((size_t) p * 2, sizeof(double));
    for (int e = 0; e < 2; e++) {
      splines_at(fit[e], t, nt, k, 2, b);
      memcpy(C + (size_t) e * (size_t) p, b + skip, (size_t) p * sizeof(double));
    }
    la_qr_t q;
    (void) la_qr_new(&q, C, p, 2, 1e-7);
    Q = (double *) mi_alloc((size_t) p * (size_t) p, sizeof(double));
    la_qr_q(&q, p, Q);
  }

  int cols = f->fn == MI_FN_NS ? p - 2 : p;
  for (int i = 0; i < n; i++) {
    int e = x[i] < fit[0] ? 0 : x[i] > fit[1] ? 1 : -1;
    if (mi_isnan(x[i])) { for (int j = 0; j < cols; j++) out[(size_t) j * (size_t) n + (size_t) i] = x[i]; continue; }
    if (f->fn == MI_FN_NS && e >= 0) {
      splines_at(fit[e], t, nt, k, 0, b);
      splines_at(fit[e], t, nt, k, 1, end);
      for (int q = 0; q < K; q++) b[q] += (x[i] - fit[e]) * end[q];
    }
    else splines_at(x[i], t, nt, k, 0, b);
    for (int j = 0; j < cols; j++)
      out[(size_t) j * (size_t) n + (size_t) i] = Q ? dot(b + skip, Q + (size_t) (j + 2) * (size_t) p, p) : b[skip + j];
  }
}

// What is wrong with the values, not with the call.
static int fail_values (const mi_expr_t *call, mi_formula_err_t *err, const char *first, const char *more) {
  (void) fail_call(call, err, first, more);
  return err->kind = MI_F_DATA;
}

int mi_function_columns (const mi_expr_t *call, const mi_call_t *f, const double *x, int n, const double *was, int n_was,
                         mi_columns_t *c, mi_formula_err_t *err) {

  int d = f->degree;
  memset(c, 0, sizeof(*c));
  switch (f->fn) {
    case MI_FN_SCALE: c->p = 1; c->n_fit = 2;         break;
    case MI_FN_POLY:  c->p = d; c->n_fit = f->raw ? 0 : 1 + 2 * d; break;
    case MI_FN_NS:    c->p = f->n_inner + 1 + f->intercept; c->n_fit = 2 + f->n_inner; break;
    default:          c->p = f->n_inner + d + f->intercept; c->n_fit = 2 + f->n_inner;
  }
  c->x   = (double *) mi_alloc((size_t) n * (size_t) c->p + 1, sizeof(double));
  c->fit = (double *) mi_alloc((size_t) c->n_fit + 1, sizeof(double));
  if (was && n_was != c->n_fit) was = NULL;

  // The values that are there.
  double *v = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  int     m = 0;
  for (int i = 0; i < n; i++) if (!mi_isnan(x[i])) {
    if (!mi_isfinite(x[i])) return fail_values(call, err, "its values must be finite", ".");
    v[m++] = x[i];
  }

  if (f->fn == MI_FN_POLY && f->raw) {
    for (int i = 0; i < n; i++)
      for (int j = 0; j < d; j++)
        c->x[(size_t) j * (size_t) n + (size_t) i] = mi_isnan(x[i]) ? x[i] : j == 0 ? x[i] : mi_formula_calculate(MI_E_POW, x[i], j + 1.0);
    return MI_F_OK;
  }
  if (!m && !was) {
    for (size_t k = 0; k < (size_t) n * (size_t) c->p; k++) c->x[k] = MI_NA_REAL;
    c->n_fit = 0;
    return MI_F_OK;
  }

  if (f->fn == MI_FN_SCALE) scaled(f, x, n, c->fit, was, v, m, c->x);
  else if (f->fn == MI_FN_POLY) {
    if (!was) {
      double *s = (double *) mi_alloc((size_t) m, sizeof(double));
      int     u = 1;
      memcpy(s, v, (size_t) m * sizeof(double));
      sort_values(s, m);
      for (int i = 1; i < m; i++) u += s[i] != s[i - 1];
      if (u <= d) return fail_values(call, err, "`degree` must be less than the number of its different values, ", paste(number(u), ".", NULL));
    }
    polynomials(f, x, n, c->fit, was, v, m, c->x);
  }
  else {
    if (was) memcpy(c->fit, was, (size_t) c->n_fit * sizeof(double));
    else {
      const char *bad = set_knots(f, v, m, c->fit);
      if (bad) return fail_values(call, err, bad, NULL);
    }
    splines(f, x, n, c->fit, c->x);
  }
  return MI_F_OK;
}

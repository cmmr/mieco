// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Figures: the display list's builders, the device, and scales (figure.h).
//
// The window of an axis and its ticks are those that R's plot.window() and
// axTicks() give, written from ?plot.window, ?par and ?pretty and from their
// outputs (where one step gives way to the next was found by bisection:
// plans/core_plots.md, "The layout"); R's source was not read. "Nice" steps: Heckbert (1990), Nice
// numbers for graph labels, in Graphics Gems.

#include "figure.h"
#include "call.h"

//======================================================
// What a list says.
//======================================================
static double number_of (const mi_node *list, const char *name, size_t k, double dflt) {
  const mi_node *x = mi_node_get(list, name);
  if (!x || k >= x->n) return dflt;
  if (x->type == MI_T_DOUBLE) return mi_isnan(x->v.d[k]) ? dflt : x->v.d[k];
  if (x->type == MI_T_INTEGER || x->type == MI_T_LOGICAL) return x->v.i[k] == MI_NA_INT ? dflt : x->v.i[k];
  return dflt;
}

static const char *color_of (const mi_node *list, const char *name, const char *dflt) {
  const mi_node *x = mi_node_get(list, name);
  if (!x || x->type != MI_T_STRING || !x->n) return dflt;
  return x->v.s[0] ? fig_color(x->v.s[0]) : NULL;
}

static fig_type_t type_of (const mi_node *list, const char *what, fig_type_t dflt) {
  fig_type_t t;
  t.size  = number_of(list, mi_text("cex.%s", what), 0, dflt.size);
  t.font  = (int) number_of(list, mi_text("font.%s", what), 0, dflt.font);
  t.color = color_of(list, mi_text("col.%s", what), dflt.color);
  return t;
}


//======================================================
// The device.
//======================================================
static mi_plot_hooks_t plot_hooks = { NULL, NULL };

void mi_set_plot_hooks (const mi_plot_hooks_t *h) {
  plot_hooks = *h;
}

void fig_device (const mi_node *device, fig_dev_t *d) {
  static const fig_type_t MAIN = { 1.2, 2, "#000000" }, OTHER = { 1, 1, "#000000" };
  memset(d, 0, sizeof(*d));
  d->width  = number_of(device, "width",     0, 0);
  d->height = number_of(device, "height",    0, d->width);
  d->points = number_of(device, "pointsize", 0, 12);
  d->hooked = (!(d->width > 0) || number_of(device, "measure", 0, 0) == 1) && plot_hooks.widths;
  if (!d->hooked && !(d->width > 0)) d->width = d->height = 7;
  if (d->points <= 0 || (!d->hooked && d->height <= 0) || !mi_isfinite(d->width) || !mi_isfinite(d->height) || !mi_isfinite(d->points))
    mi_input_error("device", NULL, "The width, height and pointsize of a figure must be numbers above 0.");
  d->line   = 1.2 * d->points / 72;
  d->cap    = 1409.0 / 2048 * d->points / 72;   // Arimo's, of its table OS/2.
  d->char_w = number_of(device, "cin", 0, 0.9 * d->points / 72);
  d->char_h = number_of(device, "cin", 1, d->line);
  d->cex    = number_of(device, "cex", 0, 1);
  d->mex    = number_of(device, "mex", 0, 1);
  for (int k = 0; k < 3; k++) d->mgp[k] = number_of(device, "mgp", (size_t) k, k ? (k == 1 ? 1 : 0) : 3);
  d->tcl    = number_of(device, "tcl", 0, -0.5);
  static const double MAR[] = { 5.1, 4.1, 4.1, 2.1 };
  for (int k = 0; k < 4; k++) d->mai[k] = number_of(device, "mai", (size_t) k, MAR[k] * d->line * d->cex * d->mex);
  d->has_plot = mi_node_get(device, "usr") != NULL;
  for (int k = 0; k < 4; k++) d->usr[k] = number_of(device, "usr", (size_t) k, k % 2);
  d->pad_x  = number_of(device, "pad", 0, 0.04);
  d->pad_y  = number_of(device, "pad", 1, 0.04);
  d->las    = (int) number_of(device, "las",   0, 0);
  for (int k = 0; k < 2; k++) {
    d->n_ticks[k] = (int) number_of(device, "lab", (size_t) k, 5);
    if (d->n_ticks[k] < 1) d->n_ticks[k] = 1;
  }
  d->main   = type_of(device, "main", MAIN);
  d->sub    = type_of(device, "sub",  OTHER);
  d->lab    = type_of(device, "lab",  OTHER);
  d->axis   = type_of(device, "axis", OTHER);
  d->fg     = color_of(device, "fg", "#000000");
  d->col    = color_of(device, "col", d->fg);
  d->bg     = color_of(device, "bg", "#FFFFFF");
}

void fig_open (fig_dev_t *d, int page) {
  if (!d->hooked) return;
  double size[4] = { d->width, d->height, d->cap, d->line };
  plot_hooks.open(size, page);
  if (page == 1) {   // (The margins are of so many lines.)
    for (int k = 0; k < 4; k++) d->mai[k] /= d->cex;
    d->cex = 1;
  }
  d->width  = size[0];
  d->height = size[1];
  d->cap    = size[2];
  d->line   = size[3];
}

int fig_hooked_widths (const fig_dev_t *d, const char *const *s, int n, double size, int font, double *out) {
  if (!d->hooked) return 0;
  plot_hooks.widths(s, n, size, font, out);
  return 1;
}


//======================================================
// The user's graphical arguments.
//======================================================
static int is_flag (const mi_node *args, const char *name, int value) {
  const mi_node *x = mi_node_get(args, name);
  return x && x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] == value;
}

static int is_word (const mi_node *args, const char *name, const char *value) {
  const mi_node *x = mi_node_get(args, name);
  return x && x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && strcmp(x->v.s[0], value) == 0;
}

static int limits_of (const mi_node *args, const char *name, double *lim) {
  const mi_node *x = mi_node_get(args, name);
  if (!x || x->type == MI_T_NULL) return 0;
  const double *v = mi_doubles(x);
  if (!v || x->n != 2 || !mi_isfinite(v[0]) || !mi_isfinite(v[1]))
    mi_input_error(name, NULL, "`%s` must be two finite numbers.", name);
  lim[0] = v[0];
  lim[1] = v[1];
  return 1;
}

void fig_args_read (const mi_node *args, const fig_dev_t *d, fig_args_t *a) {
  static const char *const TEXTS[] = { "main", "sub", "caption", "xlab", "ylab" };
  memset(a, 0, sizeof(*a));
  for (int k = 0; k < FIG_N_TEXTS; k++) {
    const mi_node *x = mi_node_get(args, TEXTS[k]);
    a->has[k] = x != NULL;
    if (x && x->type == MI_T_STRING && x->n) {
      mi_text_t t = { NULL, 0, 0 };
      for (size_t i = 0; i < x->n; i++) if (x->v.s[i]) {
        if (t.n) mi_text_adds(&t, "\n");
        mi_text_adds(&t, x->v.s[i]);
      }
      a->text[k] = mi_text_end(&t);
    }
  }
  int axes       = !is_flag(args, "axes", 0);
  a->ann         = !is_flag(args, "ann", 0);
  a->plain       = d->col;
  a->x_axis      = axes && !is_word(args, "xaxt", "n");
  a->y_axis      = axes && !is_word(args, "yaxt", "n");
  a->frame       = is_flag(args, "frame.plot", 1) || (axes && !is_flag(args, "frame.plot", 0));
  a->draw_points = !is_word(args, "type", "n");
  a->has_las     = mi_node_get(args, "las") != NULL;
  a->las         = (int) number_of(args, "las", 0, d->las);
  a->main        = type_of(args, "main", d->main);
  a->sub         = type_of(args, "sub",  d->sub);
  a->lab         = type_of(args, "lab",  d->lab);
  a->axis        = type_of(args, "axis", d->axis);
  a->has_xlim    = limits_of(args, "xlim", a->xlim);
  a->has_ylim    = limits_of(args, "ylim", a->ylim);
  a->has_asp     = mi_node_get(args, "asp") != NULL;
  a->asp         = number_of(args, "asp", 0, NAN);
  a->cex         = mi_node_get(args, "cex");
  a->bg          = mi_node_get(args, "bg");
  a->lwd         = mi_node_get(args, "lwd");
  a->col         = mi_node_get(args, "col");
  a->pch         = mi_node_get(args, "pch");
  a->lty         = mi_node_get(args, "lty");
  const mi_node *lg = mi_node_get(args, "log");
  a->log         = lg && lg->type == MI_T_STRING && lg->n == 1 ? lg->v.s[0] : NULL;
}


//======================================================
// The figure region, and from data to inches in it.
//======================================================
void fig_new (fig_t *f, const fig_dev_t *d, double w, double h, double cex) {
  memset(f, 0, sizeof(*f));
  f->d   = d;
  f->w   = w;
  f->h   = h;
  f->cex = cex;
  f->asp = NAN;
  f->pad[0] = d->pad_x;
  f->pad[1] = d->pad_y;
  f->usr[1] = f->usr[3] = 1;
}

double fig_line (const fig_t *f, double size) { return f->d->line * f->cex * size; }
double fig_lu   (const fig_t *f)              { return f->d->line * f->cex * f->d->mex; }

void fig_region (const fig_t *f, double r[4]) {
  r[0] = f->mai[1];
  r[1] = f->w - f->mai[3];
  r[2] = f->mai[0];
  r[3] = f->h - f->mai[2];
}

double fig_x (const fig_t *f, double x) {
  double r[4];
  fig_region(f, r);
  if (f->log[0]) x = log10(x);
  return r[0] + (x - f->usr[0]) / (f->usr[1] - f->usr[0]) * (r[1] - r[0]);
}
double fig_y (const fig_t *f, double y) {
  double r[4];
  fig_region(f, r);
  if (f->log[1]) y = log10(y);
  return r[2] + (y - f->usr[2]) / (f->usr[3] - f->usr[2]) * (r[3] - r[2]);
}
double fig_ux (const fig_t *f, double x) {
  double r[4];
  fig_region(f, r);
  x = f->usr[0] + (x - r[0]) / (r[1] - r[0]) * (f->usr[1] - f->usr[0]);
  return f->log[0] ? pow(10, x) : x;
}
double fig_uy (const fig_t *f, double y) {
  double r[4];
  fig_region(f, r);
  y = f->usr[2] + (y - r[2]) / (r[3] - r[2]) * (f->usr[3] - f->usr[2]);
  return f->log[1] ? pow(10, y) : y;
}

void fig_window (fig_t *f, const double *xlim, const double *ylim, double asp) {
  double r[4], lo[2] = { xlim[0], ylim[0] }, hi[2] = { xlim[1], ylim[1] };
  for (int k = 0; k < 2; k++) if (f->log[k]) { lo[k] = log10(lo[k]); hi[k] = log10(hi[k]); }
  fig_region(f, r);
  double pin[2] = { r[1] - r[0], r[3] - r[2] };
  memcpy(f->xlim, xlim, sizeof(f->xlim));
  memcpy(f->ylim, ylim, sizeof(f->ylim));
  f->asp = asp;

  int    fixed = mi_isfinite(asp) && asp > 0;
  int    none[2] = { lo[0] == hi[0], lo[1] == hi[1] }, zero = lo[0] == 0 || lo[1] == 0;
  if (fixed && !(none[0] && none[1])) {
    // Units of y per inch: what both ranges need.
    double y = fabs(hi[1] - lo[1]) / pin[1], x = fabs(hi[0] - lo[0]) / pin[0] / asp, per = y > x ? y : x;
    double half[2] = { per * asp * pin[0] / 2, per * pin[1] / 2 };
    for (int k = 0; k < 2; k++) {
      double mid = (lo[k] + hi[k]) / 2, s = hi[k] < lo[k] ? -1 : 1;
      lo[k] = mid - s * half[k];
      hi[k] = mid + s * half[k];
    }
  }
  else for (int k = 0; k < 2; k++) if (none[k]) {
    // One value: room on both sides of it.
    double half = fixed ? (zero ? 1 : 0.4) : (lo[k] == 0 ? 1 : 0.4 * fabs(lo[k]));
    hi[k] = lo[k] + half;
    lo[k] = lo[k] - half;
  }
  for (int k = 0; k < 2; k++) {
    double more = f->pad[k] * (hi[k] - lo[k]);
    f->usr[2 * k]     = lo[k] - more;
    f->usr[2 * k + 1] = hi[k] + more;
  }
}


//======================================================
// Ticks. A step is 1, 2 or 5 times a power of 10, by
// where the wanted step lies between two of them.
//======================================================
static double *ticks (double lo, double hi, double c, const double *below, int around, int *n_out) {
  int    e = (int) floor(log10(c));
  double b = pow(10, e), m = c / b;
  if (m >= 10) { m /= 10; e++; }
  if (m < 1)   { m *= 10; e--; }
  int    u = m < below[0] ? 1 : m < below[1] ? 2 : m < below[2] ? 5 : 10;
  // i * step, in few roundings: 3 / 10, not 3 * 0.1.
  double p    = pow(10, abs(e)), step = e < 0 ? u / p : u * p;
  double from = around ? floor(lo / step + 1e-7) : ceil(lo / step - 1e-7);
  double to   = around ? ceil(hi / step - 1e-7)  : floor(hi / step + 1e-7);
  int    n    = to < from ? 0 : (int) (to - from) + 1;
  double *at  = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  for (int i = 0; i < n; i++) {
    double k = (from + i) * u;
    at[i] = k == 0 ? 0 : e < 0 ? k / p : k * p;
  }
  *n_out = n;
  return at;
}

double *fig_ticks (double lo, double hi, int n, int *n_out) {
  static const double BELOW[] = { 14.0 / 9, 28.0 / 9, 70.0 / 9 };
  int     back = hi < lo;
  double  a = back ? hi : lo, z = back ? lo : hi;
  if (!(z > a) || !mi_isfinite(a) || !mi_isfinite(z)) { *n_out = 0; return NULL; }
  double *at = ticks(a, z, (z - a) / n, BELOW, 0, n_out);
  if (back) for (int i = 0, j = *n_out - 1; i < j; i++, j--) { double t = at[i]; at[i] = at[j]; at[j] = t; }
  return at;
}

double *fig_pretty (double lo, double hi, int n, int *n_out) {
  static const double BELOW[] = { 1.4, 2.8, 7 };
  if (!(hi > lo)) { *n_out = 0; return NULL; }   // (No caller has one value.)
  return ticks(lo, hi, (hi - lo) / n, BELOW, 1, n_out);
}

// Of less than a power of 10, the ticks of any axis; else 1, 2 and 5 times the
// powers of 10, with four of these in the range 1 and 5 times, and with more
// every power, or one in so many. With one power in the range, the ticks begin at
// that before it where it is the nearer to the low end: out of sight, but the axis's
// line then begins at the edge. (Found from axTicks() and axis(): plans/core_plots.md.)
double *fig_log_ticks (double lo, double hi, int n, int *n_out) {
  int back = hi < lo;
  if (back) { double t = lo; lo = hi; hi = t; }
  // (A limit of 0 on a log axis is no power of 10: no ticks, as fig_ticks() has none.)
  if (!mi_isfinite(lo) || !mi_isfinite(hi) || hi - lo > 1e6) { *n_out = 0; return NULL; }
  double *at;
  if (hi - lo < 1) at = fig_ticks(pow(10, lo), pow(10, hi), n, n_out);
  else {
    static const int OF[3][3] = { { 1, 2, 5 }, { 1, 5, 0 }, { 1, 0, 0 } };
    int first = (int) ceil(lo - 1e-9), last = (int) floor(hi + 1e-9), d = last - first, kind = d <= 2 ? 0 : d == 3 ? 1 : 2, m = 0;
    int by = kind == 2 && d / n > 1 ? d / n : 1;
    at = (double *) mi_alloc(3 * (size_t) (d + 3), sizeof(double));
    double least = d == 0 && lo - floor(lo) < 0.5 ? floor(lo) : lo;
    for (int e = kind == 2 ? first : first - 1; e <= last; e += by) for (int k = 0; k < 3 && OF[kind][k]; k++) {
      double v = strtod(mi_text("%de%d", OF[kind][k], e), NULL), l = log10(v);
      if (l >= least - 1e-9 && l <= hi + 1e-9) at[m++] = v;
    }
    *n_out = m;
  }
  if (back) for (int i = 0, j = *n_out - 1; i < j; i++, j--) { double t = at[i]; at[i] = at[j]; at[j] = t; }
  return at;
}

double *fig_axis_ticks (const fig_t *f, int axis, int *n_out) {
  const double *u  = f->usr + 2 * axis;
  double       *at = (f->log[axis] ? fig_log_ticks : fig_ticks)(u[0], u[1], f->d->n_ticks[axis], n_out);
  int           m  = 0;
  if (!f->whole || axis != 1) return at;
  for (int k = 0; k < *n_out; k++) if (fabs(at[k] - rint(at[k])) < 1e-9) at[m++] = at[k];
  *n_out = m;
  return at;
}


//======================================================
// Marks.
//======================================================
mi_node *fig_dbls (const double *x, int n) {
  if (!x) return NULL;
  int same = n > 0;
  for (int k = 1; k < n && same; k++) same = memcmp(&x[k], &x[0], sizeof(double)) == 0;
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) (same ? 1 : n));
  if (out->n) memcpy(out->v.d, x, out->n * sizeof(double));
  return out;
}

mi_node *fig_ints (const int *x, int n) {
  if (!x) return NULL;
  int same = n > 0;
  for (int k = 1; k < n && same; k++) same = x[k] == x[0];
  return mi_ints(x, same ? 1 : n);
}

mi_node *fig_strs (const char *const *x, int n) {
  if (!x) return NULL;
  int same = n > 0;
  for (int k = 1; k < n && same; k++) same = x[k] == x[0] || (x[k] && x[0] && strcmp(x[k], x[0]) == 0);
  return mi_strings(x, same ? 1 : n);
}

mi_node *fig_mark_node (const char *type, const char *role, int units, int clip, va_list ap) {
  const char *name[24] = { "type", "role", "units", "clip" };
  mi_node    *value[24];
  value[0] = mi_string(type);
  value[1] = mi_string(role);
  value[2] = mi_string(units == FIG_DATA ? "data" : "inches");
  value[3] = mi_flag(clip);
  int     n = 4;
  for (const char *nm = va_arg(ap, const char *); nm; nm = va_arg(ap, const char *)) {
    mi_node *v = va_arg(ap, mi_node *);
    if (v && n < 24) { name[n] = nm; value[n++] = v; }
  }
  mi_node *mark = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) n);
  for (int k = 0; k < n; k++) mi_node_set(mi_result_pool(), mark, (size_t) k, name[k], value[k]);
  return mark;
}

void fig_mark (fig_t *f, const char *type, const char *role, int units, int clip, ...) {
  va_list ap;
  va_start(ap, clip);
  mi_node *mark = fig_mark_node(type, role, units, clip, ap);
  va_end(ap);
  fig_mark_add(f, mark);
}

void fig_mark_add (fig_t *f, mi_node *mark) {
  if (f->n == f->cap) {
    f->cap = f->cap ? 2 * f->cap : 16;
    mi_node **more = (mi_node **) mi_alloc((size_t) f->cap, sizeof(mi_node *));
    if (f->n) memcpy(more, f->marks, (size_t) f->n * sizeof(mi_node *));
    f->marks = more;
  }
  f->marks[f->n++] = mark;
}

void fig_text (fig_t *f, const char *role, double x, double y, const char *s, fig_type_t t, fig_anchor_t a) {
  int marked = s && s[0] == FIG_MARKUP[0];
  fig_mark(f, "text", role, FIG_INCHES, 0, "x", mi_node_double(mi_result_pool(), x), "y", mi_node_double(mi_result_pool(), y),
           "label", mi_string(s + marked), "size", mi_dbl(t.size), "font", mi_int(t.font), "color", mi_string(t.color),
           "h", mi_dbl(a.h), "v", mi_dbl(a.v), "angle", mi_dbl(a.angle), "markup", marked ? mi_flag(1) : NULL, NULL);
}

static mi_node *marks_of (const fig_t *f) {
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) (f ? f->n : 0));
  for (int k = 0; f && k < f->n; k++) out->v.list[k] = f->marks[k];
  return out;
}

mi_node *fig_vec (const double *x, int n) {
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  for (int k = 0; k < n; k++) out->v.d[k] = x[k];
  return out;
}

mi_node *fig_panel (const fig_t *f, const char *name, const double cell[4]) {
  double part[4] = { cell[0] / f->d->width, cell[1] / f->d->height, cell[2] / f->d->width, cell[3] / f->d->height };
  double asp     = mi_isfinite(f->asp) && f->asp > 0 ? f->asp : MI_NA_REAL, usr[4];
  for (int k = 0; k < 4; k++) usr[k] = f->log[k / 2] ? pow(10, f->usr[k]) : f->usr[k];
  return mi_list(11, "name", mi_string(name), "cell", fig_vec(part, 4), "margins", fig_vec(f->mai, 4),
                 "text_size", mi_dbl(f->cex), "x_limits", fig_vec(f->xlim, 2), "y_limits", fig_vec(f->ylim, 2),
                 "aspect", fig_vec(&asp, 1), "window", fig_vec(usr, 4), "log", mi_string(f->log[0] ? f->log[1] ? "xy" : "x" : f->log[1] ? "y" : ""),
                 "own_margins", mi_flag(f->own_margins), "marks", marks_of(f));
}

mi_node *fig_figure (const fig_dev_t *d, const char *title, mi_node **panels, int n, const fig_t *page) {
  mi_node *list = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) n);
  for (int k = 0; k < n; k++) list->v.list[k] = panels[k];
  mi_node *out = mi_list(8, "version", mi_int(1), "width", mi_dbl(d->width), "height", mi_dbl(d->height),
                         "pointsize", mi_dbl(d->points), "title", mi_string(title ? title : ""),
                         "background", mi_string(d->bg), "panels", list, "marks", marks_of(page));
  mi_set(out, "class", mi_string("mieco_figure"));
  return out;
}

mi_node *fig_extend (mi_node *figure, const char *name, mi_node *value) {
  mi_node       *out = mi_node_new(mi_result_pool(), MI_T_LIST, figure->n + 1);
  const mi_node *nm  = mi_node_attr(figure, "names");
  for (size_t k = 0; k < figure->n; k++) mi_node_set(mi_result_pool(), out, k, nm->v.s[k], figure->v.list[k]);
  mi_node_set(mi_result_pool(), out, figure->n, name, value);
  mi_set(out, "class", mi_string("mieco_figure"));
  return out;
}

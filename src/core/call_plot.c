// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Plots by name (plans/core_plots.md). Their names begin with a dot, as what a
// binding calls and no user does: R's plot_scatter() and Python's Result.plot()
// are the functions.
//
//   .plot      x, type, args, device: the figure of a result, as a display list
//   .svg       figure: that as SVG, one string
//   .figure_file  figure, format ("svg", "pdf" or "png"), dpi (150; pixels to the inch of a
//              PNG): the bytes of the file, as whole numbers; and `lacks`, the letters that
//              the font of PDF and PNG lacks, where there are any
//   .plots     none: the kinds of result that .plot draws, and the types of each
//   .overlay   the parts of overlays.c, one at a time (R/plot_overlays.r)
//   .scale     ticks and colours, for the bindings' tests

#include "call.h"
#include "plot.h"
#include "figure_file.h"
#include "linalg.h"

static const mi_node *arg (const mi_node *args, const char *name) {
  const mi_node *x = mi_node_get(args, name);
  return x && x->type != MI_T_NULL ? x : NULL;
}
static double number (const mi_node *args, const char *name, double dflt) {
  double v;
  const mi_node *x = arg(args, name);
  return x && mi_one_number(x, &v) ? v : dflt;
}
static const char *string (const mi_node *args, const char *name) {
  const mi_node *x = arg(args, name);
  return x && x->type == MI_T_STRING && x->n == 1 && x->v.s[0] ? x->v.s[0] : "";
}

// Which plot is whose: tables of the plot_*.c files.
static mi_node *draw_ord (const mi_node *x, const char *type, const mi_node *args, const mi_node *device) {
  (void) type;
  return plot_ord_scatter(x, args, device);
}
static const pl_plot_t PLOTS_ORD[] = {
  { "ord coinertia procrustes_test", "scatter", NULL, draw_ord },
  { NULL, NULL, NULL, NULL }
};
static const pl_plot_t *const PLOTS[] = { PLOTS_ORD, PLOTS_DA, PLOTS_SCATTER, PLOTS_FITTED, PLOTS_ALPHA, PLOTS_CURVE, PLOTS_BOX, PLOTS_BAR, PLOTS_TABLE, PLOTS_DOT, PLOTS_HEAT, PLOTS_PHYLO, PLOTS_NET, PLOTS_SETS, PLOTS_CODA };
#define N_PLOTS (sizeof(PLOTS) / sizeof(PLOTS[0]))

// `type` and `log` as plot.default() had them, where they apply: points or none, and
// the axes to make logarithmic (frequency's own `log` is a flag).
static void check_args (const mi_node *user, const char *kind, const char *type, int ord) {
  const mi_node *t = user ? arg(user, "type") : NULL, *l = user ? arg(user, "log") : NULL;
  const char    *s = t && t->type == MI_T_STRING && t->n == 1 ? t->v.s[0] : NULL, *p = strcmp(type, "scatter") == 0 ? "p" : "n";
  if (t && !(s && (strcmp(s, "n") == 0 || strcmp(s, p) == 0 || strcmp(s, type) == 0)))
    mi_input_error("type", NULL, "`type` of a plot_%s() can be %s\"n\", which leaves the %s out.", type, *p == 'p' ? "\"p\", points, or " : "", *p == 'p' ? "points" : "data");
  if (user && arg(user, "col") && pl_among(type, "dotchart forest")) (void) fig_colors(arg(user, "col"), "col");   // (Before a page is begun.)
  if (!l || strcmp(kind, "frequency") == 0) return;
  s = l->type == MI_T_STRING && l->n == 1 ? l->v.s[0] : NULL;
  if (!s || strspn(s, "xy") != strlen(s) || strlen(s) > 2 || (strlen(s) == 2 && s[0] == s[1])) mi_input_error("log", NULL, "`log` must be \"x\", \"y\" or \"xy\": the axes to make logarithmic.");
  if (*s && ord) mi_input_error("log", NULL, "`log` is not for an ordination, whose scores are above and below 0.");
}

static mi_node *run_plot (const mi_node *args) {
  const mi_node *x = arg(args, "x"), *user = mi_node_get(args, "args"), *device = arg(args, "device"), *kind = x ? mi_node_get(mi_node_attr(x, ".mieco"), "kind") : NULL;
  const char    *type = string(args, "type");
  for (size_t i = 0; kind && kind->type == MI_T_STRING && i < kind->n; i++) for (size_t t = 0; t < N_PLOTS; t++)
    for (const pl_plot_t *p = PLOTS[t]; p->kinds; p++) if (pl_among(kind->v.s[i], p->kinds) && pl_among(type, p->types)) {
      check_args(user, kind->v.s[i], type, PLOTS[t] == PLOTS_ORD);
      // (Whether an axis can be logarithmic is known when the figure is laid out: once on no device
      // first, so that an error leaves no empty page.)
      const mi_node *log = user ? arg(user, "log") : NULL, *none = pl_with(pl_with(pl_with(device, "width", mi_dbl(7)), "height", mi_dbl(7)), "measure", mi_dbl(0));
      for (int pass = log && log->type == MI_T_STRING && !arg(user, "add") ? 0 : 1; ; pass++) {
        const mi_node *on  = pass ? device : none;
        mi_node       *fig = p->draw ? p->draw(x, type, user, on) : pl_figure(x, kind->v.s[i], type, user, on, p->make);
        if (pass) return fig;
      }
    }
  mi_not_native("type", "mieco's core doesn't draw plot_%s() of this result yet: R does.", type);
}

// The plots that .plot has: the kinds of result, and for each its types.
static mi_node *run_plots (const mi_node *args) {
  mi_names_t kinds = { NULL, 0, 0 };
  (void) args;
  for (size_t t = 0; t < N_PLOTS; t++) for (const pl_plot_t *p = PLOTS[t]; p->kinds; p++)
    for (int k = 0; mi_word(p->kinds, k); k++) mi_names_add(&kinds, mi_word(p->kinds, k));
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) kinds.n);
  for (int j = 0; j < kinds.n; j++) {
    mi_names_t types = { NULL, 0, 0 };
    for (size_t t = 0; t < N_PLOTS; t++) for (const pl_plot_t *p = PLOTS[t]; p->kinds; p++)
      for (int k = 0; pl_among(kinds.s[j], p->kinds) && mi_word(p->types, k); k++) mi_names_add(&types, mi_word(p->types, k));
    mi_node_set(mi_result_pool(), out, (size_t) j, kinds.s[j], mi_strings(types.s, types.n));
  }
  return out;
}

static mi_node *run_svg (const mi_node *args) {
  return mi_string(fig_svg(arg(args, "figure")));
}

static mi_node *run_figure_file (const mi_node *args) {
  const mi_node *d      = arg(args, "dpi");
  int            format = fig_file_format(string(args, "format"));
  double         dpi    = 150;
  if (format < 0) mi_input_error("format", NULL, "`format` must be \"svg\", \"pdf\" or \"png\".");
  if ((d && !mi_one_number(d, &dpi)) || !mi_isfinite(dpi) || dpi < 1) mi_input_error("dpi", NULL, "`dpi` must be a number of at least 1.");
  size_t      n;
  const char *lacks, *s = fig_file(arg(args, "figure"), format, dpi, &n, &lacks);
  mi_node    *bytes = mi_node_new(mi_result_pool(), MI_T_INTEGER, n);
  for (size_t k = 0; k < n; k++) bytes->v.i[k] = (unsigned char) s[k];
  return lacks ? mi_list(2, "bytes", bytes, "lacks", mi_string(lacks)) : mi_list(1, "bytes", bytes);
}


//======================================================
// The overlays' parts: z, m x p; `what` one of the names
// below.
//======================================================
static mi_node *square (const double *cov, int p) {
  mi_node *dim = mi_node_new(mi_result_pool(), MI_T_INTEGER, 2), *out = fig_vec(cov, p * p);
  dim->v.i[0] = dim->v.i[1] = p;
  mi_set(out, "dim", dim);
  return out;
}

static mi_node *run_overlay (const mi_node *args) {
  const char    *what = string(args, "what");
  const mi_node *z = arg(args, "z"), *dim = z ? mi_node_attr(z, "dim") : NULL, *w = arg(args, "w"), *level = mi_node_get(args, "conf_level");
  int            m = dim ? mi_int_of(dim, 0) : (int) number(args, "m", 0), p = dim ? mi_int_of(dim, 1) : (int) number(args, "p", 2), kind = 0;
  const double  *v = z ? mi_doubles(z) : NULL, *wt = w ? mi_doubles(w) : NULL;
  double         conf = level && level->type != MI_T_NULL ? number(args, "conf_level", NAN) : NAN, c[2], S[4];
  for (int k = 0; ov_kinds()[k]; k++) if (strcmp(ov_kinds()[k], string(args, "kind")) == 0) kind = k;

  if (strcmp(what, "radius2") == 0) return mi_dbl(ov_radius2(m, kind, conf, p, number(args, "sw2", 1.0 / m)));
  if (!v || p < 1 || p > 2) mi_error("Internal error: no points of an overlay."); // # nocov
  if (strcmp(what, "region") == 0) {
    ov_region_t r;
    if (!(p == 1 ? ov_interval(v, m, kind, conf, wt, &r) : ov_ellipse(v, m, kind, conf, wt, &r))) return mi_node_null(mi_result_pool());
    if (p == 1) return mi_list(4, "range", fig_vec(r.range, 2), "center", mi_dbl(r.center[0]), "var", mi_dbl(r.cov[0]), "r2", mi_dbl(r.r2));
    return mi_list(4, "xy", mi_matrix(r.xy, OV_POINTS, 2, NULL, NULL), "center", fig_vec(r.center, 2), "cov", square(r.cov, 2), "r2", mi_dbl(r.r2));
  }
  if (strcmp(what, "hull") == 0) {
    int     *at = (int *) mi_alloc((size_t) m + 2, sizeof(int)), n = ov_hull(v, m, at);
    for (int k = 0; k < n; k++) at[k]++;
    return mi_ints(at, n);
  }
  if (strcmp(what, "center") == 0) return ov_center(v, m, p, (int) number(args, "median", 0), wt, c) ? fig_vec(c, p) : mi_node_null(mi_result_pool());
  if (strcmp(what, "trob") == 0) ov_trob(v, m, p, number(args, "nu", 5), number(args, "tol", 0.01), (int) number(args, "maxit", 25), c, S);
  else if (strcmp(what, "ehull") == 0) ov_ehull(v, m, p, number(args, "tol", 0.01), (int) number(args, "maxit", 5000), c, S);
  else ov_moments(v, m, p, wt, c, S);
  return mi_list(2, "center", fig_vec(c, p), "cov", square(S, p));
}

static mi_node *run_scale (const mi_node *args) {
  const char    *what = string(args, "what");
  int            n = (int) number(args, "n", 5), k = 0;
  double         lo = number(args, "lo", 0), hi = number(args, "hi", 1);
  const mi_node *col = arg(args, "colors"), *x = arg(args, "x");
  if (strcmp(what, "ticks") == 0)  { double *at = fig_ticks(lo, hi, n, &k);     return fig_vec(at, k); }
  if (strcmp(what, "log ticks") == 0) { double *at = fig_log_ticks(lo, hi, n, &k); return fig_vec(at, k); }
  if (strcmp(what, "pretty") == 0) { double *at = fig_pretty(lo, hi, n, &k); return fig_vec(at, k); }
  if (strcmp(what, "format") == 0) return mi_strings(fig_format(mi_doubles(x), (int) x->n), (int) x->n);
  if (strcmp(what, "palette") == 0) return mi_strings(fig_palette(n), n);
  if (strcmp(what, "color") == 0) return mi_string(fig_color(string(args, "colors")));
  if (strcmp(what, "window") == 0) {   // Of a plot region of `n` by `m` inches.
    fig_dev_t d;
    fig_t     f;
    fig_device(NULL, &d);
    d.pad_x = d.pad_y = number(args, "pad", 0.04);
    fig_new(&f, &d, number(args, "w", 1), number(args, "h", 1), 1);
    for (int j = 0; j < 2; j++) f.log[j] = strchr(string(args, "log"), "xy"[j]) != NULL;
    fig_window(&f, mi_doubles(arg(args, "xlim")), mi_doubles(arg(args, "ylim")), number(args, "asp", NAN));
    return fig_vec(f.usr, 4);
  }
  const char **ramp = col && col->type == MI_T_STRING ? fig_gradient(col->v.s, (int) col->n, n) : NULL;
  return ramp ? mi_strings(ramp, n) : mi_node_null(mi_result_pool());
}

const mi_fn_t FNS_PLOT[] = {
  { ".plot",    run_plot,    NULL },
  { ".svg",     run_svg,     NULL },
  { ".figure_file", run_figure_file, NULL },
  { ".plots",   run_plots,   NULL },
  { ".overlay", run_overlay, NULL },
  { ".scale",   run_scale,   NULL },
  { NULL, NULL, NULL }
};

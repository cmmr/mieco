// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Plots by name (plans/core_plots.md). Their names begin with a dot, as what a
// binding calls and no user does: R's plot_scatter() and Python's Result.plot()
// are the functions.
//
//   .plot      x, type, args, device: the figure of a result, as a display list
//   .svg       figure: that as SVG, one string
//   .overlay   the parts of overlays.c, one at a time (R/plot_overlays.r)
//   .scale     ticks and colours, for the bindings' tests

#include "call.h"
#include "figure.h"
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

static int is_kind (const mi_node *x, const char *kind) {
  const mi_node *k = mi_node_get(mi_node_attr(x, ".mieco"), "kind");
  for (size_t i = 0; k && k->type == MI_T_STRING && i < k->n; i++) if (k->v.s[i] && strcmp(k->v.s[i], kind) == 0) return 1;
  return 0;
}

static mi_node *run_plot (const mi_node *args) {
  const mi_node *x = arg(args, "x");
  const char    *type = string(args, "type");
  if (x && strcmp(type, "scatter") == 0 && (is_kind(x, "ord") || is_kind(x, "coinertia") || is_kind(x, "procrustes_test")))
    return plot_ord_scatter(x, mi_node_get(args, "args"), arg(args, "device"));
  mi_not_native("type", "mieco's core doesn't draw plot_%s() of this result yet: R does.", type);
}

static mi_node *run_svg (const mi_node *args) {
  return mi_string(fig_svg(arg(args, "figure")));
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
    fig_window(&f, mi_doubles(arg(args, "xlim")), mi_doubles(arg(args, "ylim")), number(args, "asp", NAN));
    return fig_vec(f.usr, 4);
  }
  const char **ramp = col && col->type == MI_T_STRING ? fig_gradient(col->v.s, (int) col->n, n) : NULL;
  return ramp ? mi_strings(ramp, n) : mi_node_null(mi_result_pool());
}

const mi_fn_t FNS_PLOT[] = {
  { ".plot",    run_plot,    NULL },
  { ".svg",     run_svg,     NULL },
  { ".overlay", run_overlay, NULL },
  { ".scale",   run_scale,   NULL },
  { NULL, NULL, NULL }
};

// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What goes round a plot region: margins that hold the texts, axes, titles and
// a legend (figure.h). Ported from mieco's own R code (R/plot_layout.r,
// R/plot.r). Where the parts of an axis and a legend lie is as R's axis() and
// legend() put them, from what legend() returns and from their drawn output
// (tests/full/build/test-core_plots.r); their source was not read.

#include "figure.h"
#include "ord.h"

// The gap, in margin lines, between the y tick labels and the y axis title.
#define YLAB_GAP 0.5
#define PAD      0.08

static double larger  (double a, double b) { return a > b ? a : b; }
static double smaller (double a, double b) { return a < b ? a : b; }

fig_type_t fig_caption_type (void) {
  fig_type_t t = { 0.8, 1, FIG_CAPTION_COLOR };
  return t;
}


//======================================================
// The panel's part: what it shows, and what it leaves
// to the figure (panel_text(), panel_captions()).
//======================================================
static const char *captions (const char *const *parts, int n) {
  const char **once = (const char **) mi_alloc((size_t) n, sizeof(char *));
  int          m    = 0;
  for (int k = 0; k < n; k++) {
    int had = !fig_has_text(parts[k]);
    for (int j = 0; j < m && !had; j++) had = strcmp(once[j], parts[k]) == 0;
    if (!had) once[m++] = parts[k];
  }
  return fig_notes(once, m);
}

static void panel_texts (fig_t *f, const char **text) {
  fig_facet_t *p = f->seen;
  if (!p) return;
  if (p->plain) {
    const char *all[3] = { text[FIG_CAPTION], p->seen_p ? p->p_note : NULL, p->note };
    if (fig_has_text(text[FIG_MAIN])) text[FIG_MAIN] = mi_text("%s%s", text[FIG_MAIN], p->title);
    text[FIG_CAPTION] = captions(all, 3);
    return;
  }
  p->seen_main    = text[FIG_MAIN];
  p->seen_xlab    = text[FIG_XLAB];
  p->seen_ylab    = text[FIG_YLAB];
  p->seen_caption = text[FIG_CAPTION];
  text[FIG_MAIN]    = p->title;
  text[FIG_CAPTION] = NULL;
  if (!p->sub)  text[FIG_SUB]  = NULL;
  if (!p->xlab) text[FIG_XLAB] = NULL;
  if (!p->ylab) text[FIG_YLAB] = NULL;
}

// The panel's subtitle with as many lines as any panel's, so that the titles
// are level (panel_sub_lines()).
static const char *panel_sub (fig_t *f, const char *sub) {
  fig_facet_t *p = f->seen;
  if (!p || p->plain) return sub;
  p->seen_lines = sub ? fig_lines(sub) : 0;
  int n = sub ? 0 : 1;   // (Of no text the first line needs no line break.)
  const char *out = sub ? sub : p->lines > 0 ? " " : NULL;
  for (int k = p->seen_lines + n; k < p->lines; k++) out = mi_text("%s\n ", out);
  return out;
}


//======================================================
// Titles.
//======================================================
double fig_heads_h (const fig_t *f, const char *main, const char *sub, fig_type_t tm, fig_type_t ts) {
  double h = main ? fig_lines(main) * fig_line(f, tm.size) * 1.05 : 0;
  if (sub) h += fig_lines(sub) * fig_line(f, ts.size) + (main ? 0.2 * fig_lu(f) : 0);
  return h;
}

// Where a text starts: at the plot region's left edge, or as far left of it as
// keeps it in the figure (plot_left_x()).
static double left_x (const fig_t *f, const char *s, fig_type_t t) {
  return larger(smaller(f->mai[1], f->w - fig_width(f, s, t.size, t.font) - 0.05), 0.05);
}

static void draw_heads (fig_t *f, const char *main, const char *sub, fig_type_t tm, fig_type_t ts, double y) {
  static const fig_anchor_t A = { 0, 0, 0 };
  if (sub) {
    fig_text(f, "subtitle", left_x(f, sub, ts), y, sub, ts, A);
    y += fig_lines(sub) * fig_line(f, ts.size) + 0.2 * fig_lu(f);
  }
  if (main) fig_text(f, "title", left_x(f, main, tm), y, main, tm, A);
}

void fig_squash (double mai[4], double w, double h) {
  for (int k = 0; k < 2; k++) {
    double room = 0.85 * (k ? w : h), sum = mai[k] + mai[k + 2];
    if (sum > room) { mai[k] *= room / sum; mai[k + 2] *= room / sum; }
  }
}


//======================================================
// The frame.
//======================================================

// The widest tick label of a numeric axis over `lim` (plot_tick_w()): of the
// ticks of the padded range, and of pretty()'s, for a range padded further.
static double tick_width (const fig_t *f, const double *lim, double size) {
  if (!lim) return 0;
  double lo = smaller(lim[0], lim[1]), hi = larger(lim[0], lim[1]), pad = 0.04 * (hi - lo);
  if (lo == hi) { pad = lo == 0 ? 1 : 0.4 * fabs(lo); hi += pad; lo -= pad; pad = 0; }
  int     n;
  double *at = fig_pretty(lo, hi, 5, &n), w = fig_widest(f, fig_format(at, n), n, size, 1);
  at = fig_ticks(lo - pad, hi + pad, 5, &n);
  return larger(w, fig_widest(f, fig_format(at, n), n, size, 1));
}

void fig_frame (fig_t *f, const fig_args_t *a, const char *const *text, const double *xlim, const double *ylim,
                const fig_cats_t *xcat, double right, double bottom, fig_frame_t *fr) {

  memset(fr, 0, sizeof(*fr));
  memcpy(fr->text, text, sizeof(fr->text));
  panel_texts(f, fr->text);
  if (!a->ann) memset(fr->text, 0, sizeof(fr->text));
  for (int k = 0; k < FIG_N_TEXTS; k++) if (!fig_has_text(fr->text[k])) fr->text[k] = NULL;
  fr->main   = a->main;
  fr->sub    = a->sub;
  fr->lab    = a->lab;
  fr->axis   = a->axis;
  fr->las    = a->las;
  fr->x_axis = a->x_axis;
  fr->y_axis = a->y_axis;
  fr->xcat   = a->x_axis ? xcat : NULL;

  const fig_facet_t *p   = f->facet;
  const double      *own = p ? p->mai : NULL;
  fr->x_bare = p && !p->plain && !p->x_ticks;
  fr->y_bare = p && !p->plain && !p->y_ticks;
  const char *xlab = fr->text[FIG_XLAB], *ylab = fr->text[FIG_YLAB];
  double      lu   = fig_lu(f), cax = a->axis.size;
  fr->tick_gap = larger(f->d->mgp[1], 0.5) * lu;

  // Left: the tick labels and the axis title.
  double title = ylab ? YLAB_GAP * lu + fig_lines(ylab) * fig_line(f, a->lab.size) : 0;
  if (fr->y_axis) fr->ytick_w = a->las == 1 || a->las == 2 ? tick_width(f, ylim, cax) : fig_line(f, cax);
  double left = larger(PAD + (fr->y_axis ? fr->tick_gap + fr->ytick_w : 0) + title, 0.2);
  right = larger(right, 0) + 0.2;
  if (own) { left = own[1]; right = own[3]; }

  // Category labels along x, fitted to the width that is left; one at 45
  // degrees may reach left of the plot.
  if (fr->xcat) {
    double *slot = (double *) mi_alloc((size_t) xcat->n + 1, sizeof(double));
    double  line = ylab ? YLAB_GAP * lu + fig_line(f, a->lab.size) : 0;
    for (int pass = 0; pass < 2; pass++) {
      double pw = larger(f->w - left - right, 0.2), most = 0.3 * f->h, over = -INFINITY;
      if (own) most = smaller(most, larger(own[0] - PAD - fr->tick_gap, 0.01));
      fig_slots(xcat->at, xcat->n, xlim, pw, slot);
      fig_fit_labels(f, xcat->labels, slot, xcat->n, cax, 1, most, &fr->xfit);
      for (int k = 0; k < xcat->n; k++)
        over = larger(over, fr->xfit.left[k] - (xcat->at[k] - xlim[0]) / (xlim[1] - xlim[0]) * pw);
      if (own || !(over + PAD > left - line)) break;
      left = over + PAD + line;
    }
  }

  // Top: the title over the subtitle, from the plot's left edge.
  double wide = larger(larger(f->w - left - 0.08, 0.6 * f->w), 0.1);
  fr->text[FIG_MAIN] = fig_wrap(f, fr->text[FIG_MAIN], wide, a->main.size, a->main.font);
  fr->text[FIG_SUB]  = panel_sub(f, fig_wrap(f, fr->text[FIG_SUB], wide, a->sub.size, a->sub.font));
  f->title = fr->text[FIG_MAIN];
  double heads = fig_heads_h(f, fr->text[FIG_MAIN], fr->text[FIG_SUB], a->main, a->sub);
  double top   = PAD + (heads > 0 ? heads + 0.5 * lu : 0.1);

  // Bottom: the tick labels, the axis title, the caption.
  fig_type_t  tc = fig_caption_type();
  const char *cap = fr->text[FIG_CAPTION] = fig_wrap(f, fr->text[FIG_CAPTION], wide, tc.size, tc.font);
  fr->xtick_h = fr->xcat ? fr->xfit.height : !fr->x_axis ? 0 : a->las >= 2 ? tick_width(f, xlim, cax) : fig_line(f, cax);
  double below = PAD + bottom + (fr->x_axis ? fr->tick_gap + fr->xtick_h : 0) +
    (xlab ? 0.3 * lu + fig_lines(xlab) * fig_line(f, a->lab.size) : 0) +
    (cap  ? 0.3 * lu + fig_lines(cap) * fig_line(f, tc.size) : 0);

  double mai[4] = { larger(below, 0.2), left, top, right };
  if (own) memcpy(mai, own, sizeof(mai));
  else     fig_squash(mai, f->w, f->h);   // Too small a figure: some plot remains.
  memcpy(f->mai, mai, sizeof(mai));
}


//======================================================
// Axes.
//======================================================
static void axis_mark (fig_t *f, const fig_frame_t *fr, int side, const double *at, const char **labels, int n) {
  double          lu   = fig_lu(f);
  const char    **none = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int k = 0; k < n; k++) none[k] = "";
  fig_mark(f, "axis", side == 1 ? "x-axis" : "y-axis", FIG_DATA, 0, "side", mi_int(side), "at", fig_vec(at, n),
           "labels", mi_strings(labels ? labels : none, n),
           "perpendicular", mi_flag(side == 1 ? fr->las >= 2 : fr->las == 1 || fr->las == 2),
           "size", mi_dbl(fr->axis.size), "font", mi_int(fr->axis.font), "color", mi_string(fr->axis.color),
           "line_color", mi_string(f->d->fg), "tick", mi_dbl(-f->d->tcl * lu), "gap", mi_dbl(f->d->mgp[1] * lu), NULL);
}

// The ticks of a numeric axis; labels that would touch the one before them are
// left out (?axis, "gap.axis"): closer than an "m" is wide, or for labels
// across the axis than a quarter of a capital's height.
static void number_axis (fig_t *f, const fig_frame_t *fr, int side, int bare) {
  int          n, k0 = side == 1 ? 0 : 2;
  double      *at     = fig_ticks(f->usr[k0], f->usr[k0 + 1], f->d->n_ticks[k0 / 2], &n);
  const char **labels = bare ? NULL : fig_format(at, n);
  if (labels) {
    int     across = side == 1 ? fr->las >= 2 : fr->las == 1 || fr->las == 2;
    double *w      = (double *) mi_alloc((size_t) n + 1, sizeof(double)), last = -INFINITY;
    double  cap    = f->d->cap * f->cex * fr->axis.size, gap = across ? 0.25 * cap : fig_width(f, "m", fr->axis.size, fr->axis.font);
    fig_widths(f, labels, n, fr->axis.size, fr->axis.font, w);
    for (int k = 0; k < n; k++) {
      double mid = side == 1 ? fig_x(f, at[k]) : fig_y(f, at[k]), half = (across ? cap : w[k]) / 2;
      if (mid - half < last + gap) labels[k] = "";
      else last = mid + half;
    }
  }
  axis_mark(f, fr, side, at, labels, n);
}

void fig_axes (fig_t *f, const fig_args_t *a, const fig_frame_t *fr) {
  if (fr->x_axis && !fr->xcat && !fr->x_bare) number_axis(f, fr, 1, 0);
  if (fr->y_axis && !fr->y_bare)              number_axis(f, fr, 2, 0);
  if (a->frame) fig_mark(f, "frame", "frame", FIG_DATA, 0, "color", mi_string(f->d->fg), "width", mi_dbl(1), NULL);
}

void fig_annotate (fig_t *f, const fig_frame_t *fr) {
  double r[4], lu = fig_lu(f);
  fig_region(f, r);
  if (fr->xcat) {
    const fig_cats_t *c = fr->xcat;
    axis_mark(f, fr, 1, c->at, NULL, c->n);
    if (!fr->x_bare) {
      fig_type_t   t = { fr->xfit.size, 1, fr->axis.color };
      double      *x = (double *) mi_alloc((size_t) c->n + 1, sizeof(double)), y = r[2] - fr->tick_gap;
      for (int k = 0; k < c->n; k++) x[k] = fig_x(f, c->at[k]);
      int an = fr->xfit.angle;
      fig_mark(f, "text", "x-axis", FIG_INCHES, 0, "x", fig_vec(x, c->n), "y", fig_dbls(&y, 1), "label", mi_strings(fr->xfit.labels, c->n),
               "size", mi_dbl(t.size), "font", mi_int(t.font), "color", mi_string(t.color),
               "h", mi_dbl(an ? 1 : 0.5), "v", mi_dbl(an == 90 ? 0.5 : 1), "angle", mi_dbl(an), NULL);
    }
  }
  // An axis whose labels another panel shows: its ticks.
  else if (fr->x_bare && fr->x_axis) number_axis(f, fr, 1, 1);
  if (fr->y_bare && fr->y_axis)      number_axis(f, fr, 2, 1);

  double      below = r[2] - (fr->x_axis ? fr->tick_gap + fr->xtick_h : 0);
  const char *xlab  = fr->text[FIG_XLAB], *ylab = fr->text[FIG_YLAB], *cap = fr->text[FIG_CAPTION];
  if (xlab) {
    fig_anchor_t A = { 0.5, 1, 0 };
    below -= 0.3 * lu;
    fig_text(f, "x-title", (r[0] + r[1]) / 2, below, xlab, fr->lab, A);
    below -= fig_lines(xlab) * fig_line(f, fr->lab.size);
  }
  if (cap) {
    fig_anchor_t A = { 0, 1, 0 };
    fig_text(f, "caption", left_x(f, cap, fig_caption_type()), below - 0.3 * lu, cap, fig_caption_type(), A);
  }
  if (ylab) {
    fig_anchor_t A = { 0.5, 0, 90 };
    fig_text(f, "y-title", r[0] - (fr->y_axis ? fr->tick_gap + fr->ytick_w : 0) - YLAB_GAP * lu, (r[2] + r[3]) / 2, ylab, fr->lab, A);
  }
  draw_heads(f, fr->text[FIG_MAIN], fr->text[FIG_SUB], fr->main, fr->sub, r[3] + 0.35 * lu);
}


//======================================================
// Legends: always outside the plot region.
//======================================================
int fig_legend_layout (const fig_t *f, int right, const char *const *labels, int n, const char *title, double size, fig_legend_t *l) {
  memset(l, 0, sizeof(*l));
  if (n < 1) return 0;
  l->asked_right = right;
  l->labels      = labels;
  l->n           = n;
  l->title       = fig_has_text(title) ? title : NULL;
  l->size        = size;
  double cw = f->d->char_w * size, rh = f->d->char_h * size;
  double wide = fig_widest(f, labels, n, size, 1) + 3 * cw;     // key, gap, text, gap
  double tw = l->title ? fig_width(f, title, size, 1) + cw : 0, th = l->title ? rh : 0;
  if (right) {
    int rows = (int) floor((f->h - 0.8 - 0.1 - th) / rh);
    if (rows < 1) rows = 1;
    l->ncol  = (n + rows - 1) / rows;
    l->w     = larger(l->ncol * wide, tw) + 0.15;
    l->h     = th + (n + l->ncol - 1) / l->ncol * rh;
    l->right = !(l->w > 0.45 * f->w);
    if (l->right) return 1;
  }
  // Below; so too one too wide for the right, so that the plot keeps its room.
  double pw = larger(f->w - 1, 0.5);
  l->ncol = (int) floor(pw / wide);
  if (l->ncol > n) l->ncol = n;
  if (l->ncol < 1) l->ncol = 1;
  l->w = larger(l->ncol * wide, tw);
  l->h = th + (n + l->ncol - 1) / l->ncol * rh + 0.15;
  return 1;
}

// In the units of legend(): a character's width and height at the legend's
// size. Each column is a key 2 wide and the widest label; half a character
// more at the right; a row more than the labels and the title have.
void fig_legend_at (fig_t *f, const fig_legend_t *l, double x, double y) {
  double cw = f->d->char_w * l->size * f->cex, rh = f->d->char_h * l->size * f->cex;
  int    n = l->n, rows = (n + l->ncol - 1) / l->ncol, lines = 1;
  for (int k = 0; k < n; k++) if (fig_lines(l->labels[k]) > lines) lines = fig_lines(l->labels[k]);
  double tall = (lines - 1) * fig_line(f, l->size) + f->d->cap * f->cex * l->size, row = larger(rh, tall);
  double most = fig_widest(f, l->labels, n, l->size, 1);
  double w    = larger(l->ncol * (most + 2 * cw), l->title ? fig_width(f, l->title, l->size, 1) : 0) + 0.5 * cw;
  double h    = (rows + (l->title ? 1 : 0)) * row + rh;
  if (!l->right) { x -= w / 2; y += h; }

  double *v = (double *) mi_alloc(3 * (size_t) n, sizeof(double)), first = x + larger(0, (w - 0.5 * cw - l->ncol * (most + 2 * cw)) / 2);
  for (int k = 0; k < n; k++) {
    v[k]         = first + (k / rows) * (most + 2 * cw) + cw;
    v[n + k]     = v[k] + cw;
    v[2 * n + k] = y - (1 + k % rows + (l->title ? 1 : 0)) * row;
  }
  int *shape = (int *) mi_alloc((size_t) n, sizeof(int));
  for (int k = 0; k < n; k++) shape[k] = l->shape[k % l->n_shape];
  fig_mark(f, "points", "legend", FIG_INCHES, 0, "x", fig_vec(v, n), "y", fig_vec(v + 2 * n, n), "shape", fig_ints(shape, n),
           "size", mi_dbl(l->size), "color", fig_strs(l->color, n), "width", mi_dbl(1), NULL);
  fig_type_t t = { l->size, 1, f->d->fg };
  if (l->title) {
    fig_anchor_t A = { 0.5, 0, 0 };
    fig_text(f, "legend", x + w / 2, y - row, l->title, t, A);
  }
  fig_mark(f, "text", "legend", FIG_INCHES, 0, "x", fig_vec(v + n, n), "y", fig_vec(v + 2 * n, n), "label", mi_strings(l->labels, n),
           "size", mi_dbl(t.size), "font", mi_int(1), "color", mi_string(t.color), "h", mi_dbl(0), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
}

void fig_legend_draw (fig_t *f, const fig_legend_t *l) {
  double r[4];
  fig_region(f, r);
  if (l->right) fig_legend_at(f, l, r[1] + 0.1, r[3]);
  else          fig_legend_at(f, l, (r[0] + r[1]) / 2, 0.05);
}

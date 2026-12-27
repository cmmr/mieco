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

void fig_panel_texts (fig_t *f, const char **text) {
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
  return larger(smaller(f->text_left > 0 ? f->text_left : f->mai[1], f->w - fig_width(f, s, t.size, t.font) - 0.05), 0.05);
}

void fig_draw_heads (fig_t *f, const char *main, const char *sub, fig_type_t tm, fig_type_t ts, double y) {
  static const fig_anchor_t A = { 0, 0, 0 };
  if (sub) {
    fig_text(f, "subtitle", left_x(f, sub, ts), y, sub, ts, A);
    y += fig_lines(sub) * fig_line(f, ts.size) + 0.2 * fig_lu(f);
  }
  if (main) fig_text(f, "title", left_x(f, main, tm), y, main, tm, A);
}

void fig_draw_caption (fig_t *f, const char *caption, double y) {
  static const fig_anchor_t A = { 0, 1, 0 };
  if (caption) fig_text(f, "caption", left_x(f, caption, fig_caption_type()), y, caption, fig_caption_type(), A);
}

double fig_title_width (const fig_t *f) { return larger(larger(f->w - f->mai[1] - 0.08, 0.6 * f->w), 0.1); }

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
static double tick_width (const fig_t *f, const double *lim, double size, int log) {
  if (!lim) return 0;
  if (log) {
    int     m;
    double *t = fig_log_ticks(log10(smaller(lim[0], lim[1])), log10(larger(lim[0], lim[1])), 5, &m);
    return fig_widest(f, fig_format(t, m), m, size, 1);
  }
  double lo = smaller(lim[0], lim[1]), hi = larger(lim[0], lim[1]), pad = 0.04 * (hi - lo);
  if (lo == hi) { pad = lo == 0 ? 1 : 0.4 * fabs(lo); hi += pad; lo -= pad; pad = 0; }
  int     n;
  double *at = fig_pretty(lo, hi, 5, &n), w = fig_widest(f, fig_format(at, n), n, size, 1);
  at = fig_ticks(lo - pad, hi + pad, 5, &n);
  return larger(w, fig_widest(f, fig_format(at, n), n, size, 1));
}

void fig_frame (fig_t *f, const fig_args_t *a, const char *const *text, const double *xlim, const double *ylim,
                const fig_cats_t *xcat, const fig_cats_t *ycat, double right, double bottom, fig_frame_t *fr) {

  memset(fr, 0, sizeof(*fr));
  memcpy(fr->text, text, sizeof(fr->text));
  fig_panel_texts(f, fr->text);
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
  fr->ycat   = a->y_axis ? ycat : NULL;

  const fig_facet_t *p   = f->facet;
  const double      *own = p ? p->mai : NULL;
  if (f->seen) {
    f->seen->xcat = fr->xcat;
    f->seen->ycat = fr->ycat;
    memcpy(f->seen->log, f->log, sizeof(f->log));
  }
  fr->x_bare = p && !p->plain && !p->x_ticks;
  fr->y_bare = p && !p->plain && !p->y_ticks;
  const char *xlab = fr->text[FIG_XLAB], *ylab = fr->text[FIG_YLAB];
  double      lu   = fig_lu(f), cax = a->axis.size;
  fr->tick_gap = larger(f->d->mgp[1], 0.5) * lu;

  // Left: the tick labels and the axis title.
  double title = ylab ? YLAB_GAP * lu + fig_lines(ylab) * fig_line(f, a->lab.size) : 0;
  if (fr->ycat) {
    fr->ysize   = fr->ycat->size > 0 ? fr->ycat->size : cax;
    fr->ytick_w = larger(fig_widest(f, fr->ycat->labels, fr->ycat->n, fr->ysize, fr->ycat->font ? fr->ycat->font : 1),
                         fig_widest(f, fr->ycat->heads, fr->ycat->n_heads, fr->ysize, 2));
  }
  else if (fr->y_axis) fr->ytick_w = a->las == 1 || a->las == 2 ? tick_width(f, ylim, cax, f->log[1]) : fig_line(f, cax);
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
      if (own) most = smaller(most, larger(own[0] - PAD - fr->tick_gap, 0.01) + 1e-9);   // (What it was made for fits.)
      fig_slots(xcat->at, xcat->n, xlim, pw, slot);
      fig_fit_labels(f, xcat->labels, slot, xcat->n, xcat->size > 0 ? xcat->size : cax, xcat->font ? xcat->font : 1, most, &fr->xfit);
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
  fr->xtick_h = fr->xcat ? fr->xfit.height : !fr->x_axis ? 0 : a->las >= 2 ? tick_width(f, xlim, cax, f->log[0]) : fig_line(f, cax);
  double below = PAD + bottom + (fr->x_axis ? fr->tick_gap + fr->xtick_h : 0) +
    (xlab ? 0.3 * lu + fig_lines(xlab) * fig_line(f, a->lab.size) : 0) +
    (cap  ? 0.3 * lu + fig_lines(cap) * fig_line(f, tc.size) : 0);

  double mai[4] = { larger(below, 0.2), left, top, right };
  if (own) memcpy(mai, own, sizeof(mai));
  else     fig_squash(mai, f->w, f->h);   // Too small a figure: some plot remains.
  memcpy(f->mai, mai, sizeof(mai));

  // The y axis's categories, as small as their places need (plot_fit_ylabels()).
  if (fr->ycat) {
    const fig_cats_t *c = fr->ycat;
    double *slot = (double *) mi_alloc((size_t) c->n + 1, sizeof(double)), least = INFINITY;
    fig_slots(c->at, c->n, ylim, f->h - mai[0] - mai[2], slot);
    for (int k = 0; k < c->n; k++) least = smaller(least, slot[k]);
    fr->ysize  = fig_fit_rows(f, least, fr->ysize);
    fr->ywidth = fig_widest(f, c->labels, c->n, fr->ysize, c->font ? c->font : 1);
  }
}


//======================================================
// Without a frame: the margins that the device has, the
// titles as R's title() puts them (from its output), but
// from the plot region's left edge (plot_heads_room(),
// plot_title_room(), plot_legend_reserve(),
// plot_title_left()).
//======================================================
void fig_plain (fig_t *f, const fig_args_t *a, const char *const *text, double left, double right, const fig_legend_t *l, fig_frame_t *fr) {
  const fig_dev_t *d  = f->d;
  double           lu = fig_lu(f), wide;
  fig_type_t       tc = fig_caption_type();
  memset(fr, 0, sizeof(*fr));
  memcpy(fr->text, text, sizeof(fr->text));
  fr->plain  = 1;
  fr->main   = a->main;
  fr->sub    = a->sub;
  fr->lab    = a->lab;
  fr->axis   = a->axis;
  fr->las    = a->las;
  fr->x_axis = a->x_axis;
  fr->y_axis = a->y_axis;
  if (!a->ann) memset(fr->text, 0, sizeof(fr->text));
  int blank = text[FIG_XLAB] && !*text[FIG_XLAB];   // (An axis title that is empty leaves its room.)
  for (int k = 0; k < FIG_N_TEXTS; k++) if (!fig_has_text(fr->text[k])) fr->text[k] = NULL;
  memcpy(f->mai, f->given ? f->given : d->mai, sizeof(f->mai));
  f->mai[1] = larger(f->mai[1], left * lu);
  f->mai[3] = larger(f->mai[3], right);
  f->own_margins = 1;
  wide = larger(larger(f->w - (f->text_left > 0 ? f->text_left : f->mai[1]) - 0.08, 0.6 * f->w), 0.1);
  const char *main = fr->text[FIG_MAIN];
  if (!a->has[FIG_MAIN] || f->head > 0) main = fig_wrap(f, main, wide, d->main.size, d->main.font);
  const char *sub  = fig_wrap(f, fr->text[FIG_SUB], wide, a->sub.size, a->sub.font);
  const char *cap  = fig_wrap(f, fr->text[FIG_CAPTION], wide, tc.size, tc.font), *xlab = fr->text[FIG_XLAB];
  fr->text[FIG_MAIN]    = f->title = main;
  fr->text[FIG_SUB]     = sub;
  fr->text[FIG_CAPTION] = cap;
  double line = blank ? d->mgp[1] + 1.3 : d->mgp[0] + (xlab ? fig_lines(xlab) : 1) * a->lab.size + 0.3;   // plot_caption_line()
  double was[4];
  memcpy(was, f->mai, sizeof(was));
  if (f->head > 0) f->mai[2] = larger(f->mai[2], f->head + fig_heads_h(f, main, sub, a->main, a->sub) + 0.1);
  else if (sub) f->mai[2] = larger(f->mai[2], 0.35 * lu + fig_heads_h(f, main, sub, a->main, a->sub) + 0.1);
  if (cap && f->foot > 0) f->mai[0] = larger(f->mai[0], f->foot_from + 0.3 * lu + fig_lines(cap) * fig_line(f, tc.size));
  else if (cap) f->mai[0] = larger(f->mai[0], line * lu + fig_lines(cap) * fig_line(f, tc.size) + 0.08);
  if (f->foot > 0 || memcmp(was, f->mai, sizeof(was)) != 0) fig_squash(f->mai, f->w, f->h);
  // (A cell of a small page: some plot remains.)
  if (f->w - f->mai[1] - f->mai[3] < 0.05 || f->h - f->mai[0] - f->mai[2] < 0.05) fig_squash(f->mai, f->w, f->h);
  memcpy(f->grown, f->mai, sizeof(f->grown));
  if (l) {
    if (l->right) f->mai[3] = larger(f->mai[3], l->w + 0.1);
    else          f->mai[0] += l->h;
    fig_squash(f->mai, f->w, f->h);
  }
  fr->caption_at = f->foot > 0 ? f->foot : line * lu;
  fr->title_mid  = !sub && !(f->head > 0);
  fr->sub_at     = f->head > 0 ? f->head : 0.35 * lu;
  if (f->head > 0) fr->title_at = f->head;
  if (sub) fr->title_at = fr->sub_at + fig_lines(sub) * fig_line(f, a->sub.size) + 0.2 * lu;
}

static void annotate_plain (fig_t *f, const fig_frame_t *fr) {
  static const fig_anchor_t FOOT = { 0.5, 0, 0 }, SIDE = { 0.5, 0, 90 }, LEFT = { 0, 0, 0 }, UNDER = { 0, 1, 0 };
  fig_anchor_t MID = { 0, 0.5, 0 };
  double r[4], lu = fig_lu(f);
  fig_region(f, r);
  const char *main = fr->text[FIG_MAIN], *sub = fr->text[FIG_SUB], *cap = fr->text[FIG_CAPTION];
  if (fr->text[FIG_XLAB]) fig_text(f, "x-title", (r[0] + r[1]) / 2, r[2] - (f->d->mgp[0] + 0.8) * lu, fr->text[FIG_XLAB], fr->lab, FOOT);
  if (fr->text[FIG_YLAB]) fig_text(f, "y-title", r[0] - (f->d->mgp[0] + 0.2) * lu, (r[2] + r[3]) / 2, fr->text[FIG_YLAB], fr->lab, SIDE);
  if (sub)  fig_text(f, "subtitle", left_x(f, sub, fr->sub), r[3] + fr->sub_at, sub, fr->sub, LEFT);
  if (main && fr->centered) MID.h = 0.5;
  if (main) fig_text(f, "title", fr->centered ? (r[0] + r[1]) / 2 : f->text_left > 0 ? f->text_left : r[0], fr->title_mid ? (r[3] + f->h) / 2 : r[3] + fr->title_at, main, fr->main, fr->title_mid ? MID : LEFT);
  if (cap)  fig_text(f, "caption", left_x(f, cap, fig_caption_type()), r[2] - fr->caption_at, cap, fig_caption_type(), UNDER);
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
           "line_color", mi_string(f->d->fg), "tick", mi_dbl(-f->d->tcl * lu), "gap", mi_dbl(f->d->mgp[1] * lu), "bare", fr->no_line ? mi_flag(1) : NULL, NULL);
}

// Labels that would touch the one before them are left out (?axis, "gap.axis"):
// closer than an "m" is wide, or for labels across the axis than a quarter of a
// capital's height.
int fig_ticks_apart (const fig_t *f, const fig_frame_t *fr, int side, const double *at, const char **labels, int n, const char **s) {
  int     across = side == 1 ? fr->las >= 2 : fr->las == 1 || fr->las == 2, lost = 0;
  double *w      = (double *) mi_alloc((size_t) n + 1, sizeof(double)), last = -INFINITY, r[4];
  double  cap    = f->d->cap * f->cex * fr->axis.size, gap = across ? 0.25 * cap : fig_width(f, "m", fr->axis.size, fr->axis.font);
  int     back   = n > 1 && (side == 1 ? fig_x(f, at[0]) > fig_x(f, at[n - 1]) : fig_y(f, at[0]) > fig_y(f, at[n - 1]));
  fig_region(f, r);
  fig_widths(f, labels, n, fr->axis.size, fr->axis.font, w);
  for (int j = 0; j < n; j++) {
    int    k   = back ? n - 1 - j : j;
    double mid = side == 1 ? fig_x(f, at[k]) : fig_y(f, at[k]), half = (across ? cap : w[k]) / 2;
    int    out = side == 1 ? mid < r[0] - 1e-3 || mid > r[1] + 1e-3 : mid < r[2] - 1e-3 || mid > r[3] + 1e-3;
    if (out || mid - half < last + gap) { s[k] = ""; lost++; }
    else { s[k] = labels[k]; last = mid + half; }
  }
  return lost;
}

void fig_ticks_draw (fig_t *f, const fig_frame_t *fr, int side, const double *at, const char **labels, int n) {
  if (labels) {
    const char **s = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
    (void) fig_ticks_apart(f, fr, side, at, labels, n, s);
    labels = s;
  }
  axis_mark(f, fr, side, at, labels, n);
}

void fig_axis_bare (fig_t *f, int side, const double *at, const char **labels, int n, double size, int las) {
  fig_frame_t fr;
  memset(&fr, 0, sizeof(fr));
  fr.axis      = f->d->axis;
  fr.axis.size = size;
  fr.las       = las;
  fr.no_line   = 1;
  fig_ticks_draw(f, &fr, side, at, labels, n);
}

// The ticks of a numeric axis.
static void number_axis (fig_t *f, const fig_frame_t *fr, int side, int bare) {
  int     n;
  double *at = fig_axis_ticks(f, side - 1, &n);
  fig_ticks_draw(f, fr, side, at, bare ? NULL : fig_format(at, n), n);
}

void fig_axes (fig_t *f, const fig_args_t *a, const fig_frame_t *fr) {
  if (fr->x_axis && !fr->xcat && !fr->x_bare && !fr->x_item) number_axis(f, fr, 1, 0);
  if (fr->y_axis && !fr->ycat && !fr->y_bare) number_axis(f, fr, 2, 0);
  if (a->frame) fig_mark(f, "frame", "frame", FIG_DATA, 0, "color", mi_string(f->d->fg), "width", mi_dbl(1), NULL);
}

void fig_annotate (fig_t *f, const fig_frame_t *fr) {
  if (fr->plain) { annotate_plain(f, fr); return; }
  double r[4], lu = fig_lu(f);
  fig_region(f, r);
  if (fr->xcat) {
    const fig_cats_t *c = fr->xcat;
    if (!c->bare) axis_mark(f, fr, 1, c->at, NULL, c->n);
    if (!fr->x_bare) {
      fig_type_t   t = { fr->xfit.size, c->font ? c->font : 1, fr->axis.color };
      double      *x = (double *) mi_alloc((size_t) c->n + 1, sizeof(double)), y = r[2] - fr->tick_gap;
      for (int k = 0; k < c->n; k++) x[k] = fig_x(f, c->at[k]);
      int an = fr->xfit.angle;
      fig_mark(f, "text", "x-axis", FIG_INCHES, 0, "x", fig_vec(x, c->n), "y", fig_dbls(&y, 1), "label", mi_strings(fr->xfit.labels, c->n),
               "size", mi_dbl(t.size), "font", mi_int(t.font), "color", mi_string(t.color),
               "h", mi_dbl(an ? 1 : 0.5), "v", mi_dbl(an == 90 ? 0.5 : 1), "angle", mi_dbl(an), NULL);
    }
  }
  if (fr->ycat) {
    const fig_cats_t *c = fr->ycat;
    if (!c->bare) axis_mark(f, fr, 2, c->at, NULL, c->n);
    if (!fr->y_bare) {
      double *y = (double *) mi_alloc((size_t) c->n + 1, sizeof(double)), x = r[0] - fr->tick_gap;
      for (int k = 0; k < c->n; k++) y[k] = fig_y(f, c->at[k]);
      fig_mark(f, "text", "y-axis", FIG_INCHES, 0, "x", fig_dbls(&x, 1), "y", fig_vec(y, c->n), "label", mi_strings(c->labels, c->n),
               "size", mi_dbl(fr->ysize), "font", mi_int(c->font ? c->font : 1), "color", mi_string(fr->axis.color),
               "h", mi_dbl(1), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
    }
  }
  // An axis whose labels another panel shows: its ticks.
  if (!fr->xcat && fr->x_bare && fr->x_axis) number_axis(f, fr, 1, 1);
  if (!fr->ycat && fr->y_bare && fr->y_axis) number_axis(f, fr, 2, 1);

  double      below = r[2] - (fr->x_axis ? fr->tick_gap + fr->xtick_h : 0);
  const char *xlab  = fr->text[FIG_XLAB], *ylab = fr->text[FIG_YLAB], *cap = fr->text[FIG_CAPTION];
  if (xlab) {
    fig_anchor_t A = { 0.5, 1, 0 };
    below -= 0.3 * lu;
    fig_text(f, "x-title", (r[0] + r[1]) / 2, below, xlab, fr->lab, A);
    below -= fig_lines(xlab) * fig_line(f, fr->lab.size);
  }
  fig_draw_caption(f, cap, below - 0.3 * lu);
  if (ylab) {
    fig_anchor_t A = { 0.5, 0, 90 };
    fig_text(f, "y-title", r[0] - (fr->y_axis ? fr->tick_gap + (fr->ycat ? fr->ywidth : fr->ytick_w) : 0) - YLAB_GAP * lu, (r[2] + r[3]) / 2, ylab, fr->lab, A);
  }
  fig_draw_heads(f, fr->text[FIG_MAIN], fr->text[FIG_SUB], fr->main, fr->sub, r[3] + 0.35 * lu);
}


//======================================================
// Legends: always outside the plot region.
//======================================================
int fig_legend_layout (const fig_t *f, int right, const char *const *labels, int n, const char *title, double size, int lines, fig_legend_t *l) {
  memset(l, 0, sizeof(*l));
  if (n < 1) return 0;
  l->asked_right = right;
  l->labels      = labels;
  l->n           = n;
  l->title       = fig_has_text(title) ? title : NULL;
  l->size        = size;
  double cw = f->d->char_w * size, rh = f->d->char_h * size;
  double wide = fig_widest(f, labels, n, size, 1) + (lines ? 4 : 3) * cw;     // key, gap, text, gap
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

void fig_legend_keys (fig_legend_t *l, const fig_legend_t *from) {
  l->color      = from->color;
  l->shape      = from->shape;
  l->n_shape    = from->n_shape;
  l->dash       = from->dash;
  l->width      = from->width;
  l->widths     = from->widths;
  l->fill       = from->fill;
  l->point_size = from->point_size;
  l->box        = from->box;
  l->box_border = from->box_border;
  l->font       = from->font;
}

// In the units of legend(): a character's width and height at the legend's
// size. Each column is a key 2 wide (4 with lines, 3.3 with both, 2.8 with boxes) and the widest
// label; half a character more at the right; a row more than the labels and the
// title have. A point is 1 into its key; a line begins there and is 2 long, or
// with points 0.3 into it.
void fig_legend_at (fig_t *f, const fig_legend_t *l, double x, double y) {
  double cw = f->d->char_w * l->size * f->cex, rh = f->d->char_h * l->size * f->cex;
  int    n = l->n, rows = (n + l->ncol - 1) / l->ncol, lines = 1;
  for (int k = 0; k < n; k++) if (fig_lines(l->labels[k]) > lines) lines = fig_lines(l->labels[k]);
  double tall = (lines - 1) * fig_line(f, l->size) + f->d->cap * f->cex * l->size, row = larger(rh, tall);
  double most = 0;
  for (int k = 0; k < n && l->font; k++) most = larger(most, fig_width(f, l->labels[k], l->size, l->font[k]));
  if (!l->font) most = fig_widest(f, l->labels, n, l->size, 1);
  int    lined = l->dash != NULL, dotted = l->shape != NULL, boxed = l->box != NULL;
  double key  = (lined ? dotted ? 3.3 : 4 : boxed ? 2.8 : 2) * cw, from = (lined && dotted ? 0.3 : 1) * cw;
  double w    = larger(l->ncol * (most + key), l->title ? fig_width(f, l->title, l->size, 1) : 0) + 0.5 * cw;
  double h    = (rows + (l->title ? 1 : 0)) * row + rh;
  if (!l->right) { x -= w / 2; if (!l->hang) y += h; }

  double *v = (double *) mi_alloc(3 * (size_t) n, sizeof(double)), first = x + larger(0, (w - 0.5 * cw - l->ncol * (most + key)) / 2);
  for (int k = 0; k < n; k++) {
    v[k]         = first + (k / rows) * (most + key) + from;
    v[n + k]     = v[k] + key - from;
    v[2 * n + k] = y - (1 + k % rows + (l->title ? 1 : 0)) * row;
  }
  double width = l->width > 0 ? l->width : 1;
  if (boxed) {
    double      *s = (double *) mi_alloc(4 * (size_t) n, sizeof(double));
    const char **c = (const char **) mi_alloc(2 * (size_t) n, sizeof(char *));
    int          m = 0;
    for (int k = 0; k < n; k++) if (l->box[k]) {
      s[m]         = v[k];
      s[n + m]     = v[2 * n + k] - rh / 4;
      s[2 * n + m] = v[k] + 0.8 * cw;
      s[3 * n + m] = v[2 * n + k] + rh / 4;
      c[m]         = l->box[k];
      c[n + m++]   = l->box_border ? l->box_border[k] : NULL;
    }
    if (m) fig_mark(f, "rect", "legend", FIG_INCHES, 0, "x", fig_vec(s, m), "y", fig_vec(s + n, m), "x1", fig_vec(s + 2 * n, m), "y1", fig_vec(s + 3 * n, m),
                    "fill", fig_strs(c, m), "color", l->box_border ? fig_strs(c + n, m) : NULL, "width", mi_dbl(1), NULL);
  }
  if (lined) {
    double      *s = (double *) mi_alloc(4 * (size_t) n, sizeof(double));
    const char **c = (const char **) mi_alloc(2 * (size_t) n, sizeof(char *));
    int          m = 0;
    for (int k = 0; k < n; k++) if (l->dash[k]) { s[3 * n + m] = l->widths ? l->widths[k] : width; s[m] = v[k]; s[n + m] = v[2 * n + k]; s[2 * n + m] = v[k] + 2 * cw; c[m] = l->color[k]; c[n + m++] = l->dash[k]; }
    if (m) fig_mark(f, "segments", "legend", FIG_INCHES, 0, "x", fig_vec(s, m), "y", fig_vec(s + n, m), "x1", fig_vec(s + 2 * n, m), "y1", fig_vec(s + n, m),
                    "color", fig_strs(c, m), "width", fig_dbls(s + 3 * n, m), "dash", fig_strs(c + n, m), NULL);
  }
  if (dotted) {
    double      *s = (double *) mi_alloc(3 * (size_t) n, sizeof(double));
    const char **c = (const char **) mi_alloc(2 * (size_t) n, sizeof(char *)), **fill = c + n;
    int         *shape = (int *) mi_alloc((size_t) n, sizeof(int)), m = 0;
    for (int k = 0; k < n; k++) if (l->shape[k % l->n_shape] != MI_NA_INT) {
      s[m]         = v[k] + (lined ? cw : 0);
      s[n + m]     = v[2 * n + k];
      s[2 * n + m] = l->point_size ? l->point_size[k] : l->size;
      c[m]         = l->color[k];
      if (l->fill) fill[m] = l->fill[k];
      shape[m++]   = l->shape[k % l->n_shape];
    }
    if (m) fig_mark(f, "points", "legend", FIG_INCHES, 0, "x", fig_vec(s, m), "y", fig_vec(s + n, m), "shape", fig_ints(shape, m),
                    "size", fig_dbls(s + 2 * n, m), "color", fig_strs(c, m), "fill", l->fill ? fig_strs(fill, m) : NULL, "width", mi_dbl(width), NULL);
  }
  fig_type_t t = { l->size, 1, f->d->fg };
  if (l->title) {
    fig_anchor_t A = { 0.5, 0, 0 };
    fig_text(f, "legend", x + w / 2, y - row, l->title, t, A);
  }
  fig_mark(f, "text", "legend", FIG_INCHES, 0, "x", fig_vec(v + n, n), "y", fig_vec(v + 2 * n, n), "label", mi_strings(l->labels, n),
           "size", mi_dbl(t.size), "font", l->font ? fig_ints(l->font, n) : mi_int(1), "color", mi_string(t.color), "h", mi_dbl(0), "v", mi_dbl(0.5), "angle", mi_dbl(0), NULL);
}

void fig_legend_draw (fig_t *f, const fig_legend_t *l) {
  double r[4];
  fig_region(f, r);
  if (l->right) fig_legend_at(f, l, r[1] + 0.1, r[3]);
  else          fig_legend_at(f, l, (r[0] + r[1]) / 2, 0.05);
}

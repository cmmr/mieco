// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A figure with a panel per level of a split result (figure.h). Ported from
// mieco's own R code (plot_panels(), R/plot_panels.r; plans/facets.md): each
// panel is drawn three times to see its texts, margins and limits, then in its
// cell; what the panels have in common is drawn once, around them.

#include "figure.h"

// The smallest cell that a panel is drawn in, and the room for the titles that
// the grid is chosen with.
#define MIN_W 1.4
#define MIN_H 1.3
#define HEAD  0.8
#define EDGE  0.12
#define GAP   0.08
#define BARE  0.12

static double larger (double a, double b) { return a > b ? a : b; }

// panel_grid(): the rows and columns that give the largest panels, a little
// wider than high; of equal ones, those with the fewest empty cells.
static void grid_of (int n, double w, double h, int *nr, int *nc) {
  double best = -1;
  for (int k = 1; k <= n; k++) {
    int    r = (n + k - 1) / k;
    double a = w / k / 1.15, b = h / r, size = a < b ? a : b;
    if (size > best * (1 + 1e-9) || (size >= best * (1 - 1e-9) && r * k < *nr * *nc)) { best = larger(best, size); *nr = r; *nc = k; }
  }
}

// What the measuring passes saw of one panel.
typedef struct { fig_facet_t facet; double mai[4], x[2], y[2]; int seen; } seen_t;

// The limits that give an axis its window: without what it adds at each end.
static void unpadded (const double *usr, double pad, double *lim) {
  double by = (usr[1] - usr[0]) * pad / (1 + 2 * pad);
  lim[0] = usr[0] + by;
  lim[1] = usr[1] - by;
}

static int same_text (const char *a, const char *b) { return a == b || (a && b && strcmp(a, b) == 0); }

// The text that every panel seen has, or an empty *one.
static const char *common (const seen_t *s, int n, size_t field, int *one) {
  const char *first = NULL;
  int any = 0;
  *one = 1;
  for (int k = 0; k < n; k++) if (s[k].seen) {
    const char *t = *(const char *const *) ((const char *) &s[k].facet + field);
    if (!any) first = t;
    else if (!same_text(t, first)) *one = 0;
    any = 1;
  }
  return *one ? first : NULL;
}
#define COMMON(s, n, field, one) common(s, n, offsetof(fig_facet_t, field), one)

static const char *left_out (const fig_levels_t *lv, int n) {
  return n < lv->of ? mi_text("the first %d of %d levels of %s", n, lv->of, lv->by ? lv->by : "split") : NULL;
}

// panel_reason(): a panel whose level has nothing to draw: its title, and why,
// with the axes that the panels share.
static void draw_reason (fig_t *f, const fig_args_t *a, const char *why) {
  static const double ANY[2] = { 0, 1 };
  const char *text[FIG_N_TEXTS] = { "" };
  fig_args_t  b = *a;
  fig_frame_t fr;
  b.x_axis = a->x_axis && f->facet->xlim;
  b.y_axis = a->y_axis && f->facet->ylim;
  b.las    = a->has_las ? a->las : 1;
  b.frame  = 0;
  fig_frame(f, &b, text, f->facet->xlim, f->facet->ylim, NULL, 0, 0, &fr);
  fig_window(f, f->facet->xlim ? f->facet->xlim : ANY, f->facet->ylim ? f->facet->ylim : ANY, NAN);
  fig_axes(f, &b, &fr);
  fig_mark(f, "frame", "frame", FIG_DATA, 0, "color", mi_string("#CCCCCC"), "width", mi_dbl(1), NULL);

  double     r[4];
  fig_type_t t = { 0.8, 1, "#666666" };
  fig_region(f, r);
  mi_text_t plain = { NULL, 0, 0 };
  for (const char *c = why ? why : ""; *c; c++) if (*c != '`') mi_text_add(&plain, c, 1);
  const char *s = fig_wrap(f, mi_text_end(&plain), 0.88 * (r[1] - r[0]), t.size, 1);
  // As much of it as the panel holds.
  int most = (int) floor(0.94 * (r[3] - r[2]) / fig_line(f, t.size));
  if (most < 1) most = 1;
  if (fig_lines(s) > most) {
    const char *c = s;
    for (int k = 1; k < most; k++) c = strchr(c, '\n') + 1;
    s = mi_text("%.*s...", (int) (c - s), s);
  }
  fig_anchor_t A = { 0.5, MI_NA_REAL, 0 };
  fig_text(f, "reason", (r[0] + r[1]) / 2, (r[2] + r[3]) / 2, s, t, A);
  fig_annotate(f, &fr);
}

// The one level drawn, as an ordinary plot titled with it.
static mi_node *draw_one (const fig_dev_t *d, const fig_args_t *a, const fig_levels_t *lv, int level, fig_draw_t draw, void *ctx) {
  fig_t       f;
  fig_facet_t facet;
  double      cell[4] = { 0, 0, d->width, d->height };
  memset(&facet, 0, sizeof(facet));
  facet.plain  = 1;
  facet.p_note = lv->p_note;
  facet.note   = left_out(lv, 1);
  facet.title  = lv->by ? mi_text(", %s: %s", lv->by, lv->name[level]) : mi_text(", %s", lv->name[level]);
  fig_new(&f, d, d->width, d->height, d->cex);
  f.facet = f.seen = &facet;
  draw(&f, level, a, ctx);
  mi_node *panel = fig_panel(&f, lv->name[level], cell);
  return fig_figure(d, f.title, &panel, 1, NULL);
}

mi_node *fig_panels (fig_dev_t *d, const fig_args_t *args, const fig_levels_t *lv, fig_draw_t draw, void *ctx) {

  const int  *shown = lv->shown;
  int         n     = lv->n_shown;
  fig_args_t  own   = *args;
  fig_open(d, !(n == 1 && lv->ok[shown[0]]));
  double page_w = d->width, page_h = d->height;

  for (;;) {
    if (n == 1 && lv->ok[shown[0]]) return draw_one(d, &own, lv, shown[0], draw, ctx);

    // How many fit, and their grid.
    int nr = 1, nc = 1, any = 0;
    for (; n > 1; n--) {
      nr = nc = n;
      grid_of(n, page_w, page_h - HEAD, &nr, &nc);
      if (page_w / nc >= MIN_W && (page_h - HEAD) / nr >= MIN_H) break;
    }
    if (n == 1) nr = nc = 1;
    for (int k = 0; k < n; k++) any |= lv->ok[shown[k]];
    if (!any) {
      const char **names = (const char **) mi_alloc((size_t) n, sizeof(char *));
      for (int k = 0; k < n; k++) names[k] = lv->name[shown[k]];
      mi_input_error("panels", NULL, "None of these levels %s: %s.",
                     strcmp(lv->untested, "Not tested") == 0 ? "could be tested" : "has a result to plot", mi_name_list(names, n));
    }
    double cell_w = page_w / nc, cell_h = (page_h - HEAD) / nr;
    double cex    = sqrt(fmin(cell_w / 3.2, cell_h / 3));
    cex = cex > 1 ? 1 : cex < 0.65 ? 0.65 : cex;

    // The measuring passes: first as each panel would be; then with the legend
    // beside them; then with the limits they share too, for their margins.
    fig_args_t inner = own;
    inner.has[FIG_MAIN] = inner.has[FIG_SUB] = inner.has[FIG_CAPTION] = 0;
    fig_t        page;
    fig_legend_t legend;
    int          has_legend = 0, own_x = 0, own_y = 0, lines = 0, one;
    double       xlim[2], ylim[2], mai[4] = { 0, 0, 0, 0 };
    const double *sx = NULL, *sy = NULL;
    seen_t      *seen = (seen_t *) mi_alloc((size_t) n, sizeof(seen_t));
    memset(seen, 0, (size_t) n * sizeof(seen_t));
    fig_new(&page, d, page_w, page_h, 1);
    for (int pass = 1; pass <= 3; pass++) {
      for (int k = 0; k < n; k++) if (lv->ok[shown[k]]) {
        fig_t        f;
        fig_facet_t *p = &seen[k].facet;
        memset(p, 0, sizeof(*p));
        p->title   = lv->name[shown[k]];
        p->sub     = !own.has[FIG_SUB];
        p->xlab    = own_x;
        p->ylab    = own_y;
        p->x_ticks = p->y_ticks = 1;
        p->lines   = lines;
        p->xlim    = sx;
        p->ylim    = sy;
        fig_new(&f, d, cell_w, cell_h, cex);
        f.facet = f.seen = p;
        draw(&f, shown[k], &inner, ctx);
        memcpy(seen[k].mai, f.mai, sizeof(f.mai));
        unpadded(f.usr,     d->pad_x, seen[k].x);
        unpadded(f.usr + 2, d->pad_y, seen[k].y);
        seen[k].seen = 1;
      }
      if (pass == 1) {
        // Axis titles that differ between the panels are each panel's own.
        COMMON(seen, n, seen_xlab, &one); own_x = !one;
        COMMON(seen, n, seen_ylab, &one); own_y = !one;
        const fig_legend_t *most = NULL;
        for (int k = 0; k < n; k++) if (seen[k].facet.has_legend && (!most || seen[k].facet.legend.n > most->n)) most = &seen[k].facet.legend;
        if (most) {
          fig_legend_t was = *most;   // (On the side asked for: a cell may have had no room for it there.)
          has_legend = fig_legend_layout(&page, was.asked_right, was.labels, was.n, was.title, was.size, &legend);
          legend.color   = was.color;
          legend.shape   = was.shape;
          legend.n_shape = was.n_shape;
          if (legend.right) cell_w = (page_w - legend.w) / nc;
          else              cell_h = (page_h - HEAD - legend.h) / nr;
        }
      }
      if (pass == 2) {
        for (int k = 0, any2 = 0; k < n; k++) if (seen[k].seen) {
          const seen_t *s = &seen[k];
          if (s->facet.seen_lines > lines) lines = s->facet.seen_lines;
          if (!any2) { memcpy(xlim, s->x, sizeof(xlim)); memcpy(ylim, s->y, sizeof(ylim)); any2 = 1; }
          xlim[0] = fmin(xlim[0], fmin(s->x[0], s->x[1])); xlim[1] = fmax(xlim[1], fmax(s->x[0], s->x[1]));
          ylim[0] = fmin(ylim[0], fmin(s->y[0], s->y[1])); ylim[1] = fmax(ylim[1], fmax(s->y[0], s->y[1]));
        }
        if (lv->share_x && !own.has_xlim) { sx = inner.xlim; memcpy(inner.xlim, xlim, sizeof(xlim)); inner.has_xlim = 1; }
        if (lv->share_y && !own.has_ylim) { sy = inner.ylim; memcpy(inner.ylim, ylim, sizeof(ylim)); inner.has_ylim = 1; }
      }
    }
    for (int k = 0; k < n; k++) if (seen[k].seen) for (int j = 0; j < 4; j++) mai[j] = larger(mai[j], seen[k].mai[j]);
    mai[1] += 0.03;   // Tick labels can be wider on the device than where they were measured.
    if (own.has_xlim) sx = own.xlim;
    if (own.has_ylim) sy = own.ylim;

    // The texts around the panels.
    int          one_x, one_y, shows_p = 0;
    const char  *xlab = COMMON(seen, n, seen_xlab, &one_x), *ylab = COMMON(seen, n, seen_ylab, &one_y);
    const char  *main = NULL, *sub = own.has[FIG_SUB] ? own.text[FIG_SUB] : NULL, *cap;
    const char **caps = (const char **) mi_alloc((size_t) n + 3, sizeof(char *));
    int          n_caps = 0;
    for (int k = n - 1; k >= 0; k--) if (seen[k].seen) { main = seen[k].facet.seen_main; shows_p |= seen[k].facet.seen_p; }
    main = own.has[FIG_MAIN] ? own.text[FIG_MAIN] : lv->by ? mi_text("%s, Split by %s", main ? main : "", lv->by) : mi_text("%s, Split", main ? main : "");
    for (int k = 0; k < n; k++) if (seen[k].seen) caps[n_caps++] = seen[k].facet.seen_caption;
    caps[n_caps++] = shows_p ? lv->p_note : NULL;
    caps[n_caps++] = n > 1 ? lv->note : NULL;
    caps[n_caps++] = left_out(lv, n);
    cap = own.has[FIG_CAPTION] ? own.text[FIG_CAPTION] : NULL;
    if (!own.has[FIG_CAPTION]) {
      int m = 0;
      for (int k = 0; k < n_caps; k++) {
        int had = !fig_has_text(caps[k]);
        for (int j = 0; j < m && !had; j++) had = strcmp(caps[j], caps[k]) == 0;
        if (!had) caps[m++] = caps[k];
      }
      cap = fig_notes(caps, m);
    }
    if (!own.ann) main = sub = cap = xlab = ylab = NULL;
    if (!fig_has_text(xlab)) xlab = NULL;
    if (!fig_has_text(ylab)) ylab = NULL;

    fig_type_t tc   = fig_caption_type();
    double     wide = page_w - 2 * EDGE, lu = fig_lu(&page);
    main = fig_has_text(main) ? fig_wrap(&page, main, wide, own.main.size, own.main.font) : NULL;
    sub  = fig_has_text(sub)  ? fig_wrap(&page, sub,  wide, own.sub.size,  own.sub.font)  : NULL;
    cap  = fig_has_text(cap)  ? fig_wrap(&page, cap,  wide, tc.size, tc.font) : NULL;
    double heads = fig_heads_h(&page, main, sub, own.main, own.sub);
    double cap_h = cap ? 0.3 * lu + fig_lines(cap) * fig_line(&page, tc.size) : 0;
    double xh    = xlab ? fig_lines(xlab) * fig_line(&page, own.lab.size) + GAP : 0;
    double yh    = ylab ? fig_lines(ylab) * fig_line(&page, own.lab.size) + GAP : 0;
    double x_lo  = EDGE / 2 + yh, x_hi = page_w - EDGE / 2 - (has_legend && legend.right ? legend.w + GAP : 0);
    double y_lo  = EDGE / 2 + cap_h + (has_legend && !legend.right ? legend.h : 0) + xh;
    double y_hi  = page_h - EDGE / 2 - (heads > 0 ? heads + GAP : 0);

    // Plot regions of one size on a grid, each with the margins its text
    // needs. With a shared axis, only the panels at its edge have tick labels:
    // those of the first column, and those with none below them.
    int    tidy_x = lv->share_x && one_x, tidy_y = lv->share_y && one_y;
    double lefts = tidy_y ? mai[1] + (nc - 1) * BARE : nc * mai[1], feet = tidy_x ? mai[0] + (nr - 1) * BARE : nr * mai[0];
    double pw = (x_hi - x_lo - lefts - nc * mai[3]) / nc, ph = (y_hi - y_lo - feet - nr * mai[2]) / nr;
    if (pw < 0.25 || ph < 0.25) {
      // Too small a page for the panels' subtitles, or for so many panels.
      if (lines > 0 && !own.has[FIG_SUB]) { own.has[FIG_SUB] = 1; own.text[FIG_SUB] = NULL; }
      else if (n > 1) n--;
      else mi_input_error(NULL, NULL, "The page is too small for this figure.");
      continue;
    }

    fig_anchor_t TOP = { 0, 1, 0 }, FOOT = { 0, 0, 0 }, ABOVE = { 0.5, 1, 0 }, ASIDE = { 0.5, 0, 90 };
    double y = page_h - EDGE / 2;
    if (main) {
      fig_text(&page, "title", EDGE, y, main, own.main, TOP);
      y -= fig_lines(main) * fig_line(&page, own.main.size) * 1.05 + GAP / 2;
    }
    if (sub) fig_text(&page, "subtitle", EDGE, y, sub, own.sub, TOP);
    if (cap) fig_text(&page, "caption", EDGE, EDGE / 2, cap, tc, FOOT);

    double *x0 = (double *) mi_alloc((size_t) nc, sizeof(double)), *y1 = (double *) mi_alloc((size_t) nr, sizeof(double));
    for (int c = 0; c < nc; c++) x0[c] = (c ? x0[c - 1] + pw + mai[3] : x_lo) + (tidy_y && c ? BARE : mai[1]);
    for (int r = 0; r < nr; r++) y1[r] = (r ? y1[r - 1] - ph - (tidy_x ? BARE : mai[0]) : y_hi) - mai[2];
    if (xlab) fig_text(&page, "x-title", (x0[0] + x0[nc - 1] + pw) / 2, y_lo, xlab, own.lab, ABOVE);
    if (ylab) fig_text(&page, "y-title", x_lo - GAP / 2, (y1[0] + y1[nr - 1] - ph) / 2, ylab, own.lab, ASIDE);
    if (has_legend) {
      if (legend.right) fig_legend_at(&page, &legend, x_hi + GAP, y1[0]);
      else              fig_legend_at(&page, &legend, (x_lo + x_hi) / 2, EDGE / 2 + cap_h);
    }

    mi_node **panels = (mi_node **) mi_alloc((size_t) n, sizeof(mi_node *));
    for (int k = 0; k < n; k++) {
      int         r = k / nc, c = k % nc, level = shown[k];
      int         ex = !tidy_x || k + nc >= n, ey = !tidy_y || c == 0;
      double      m[4] = { ex ? mai[0] : BARE, ey ? mai[1] : BARE, mai[2], mai[3] };
      double      cell[4] = { x0[c] - m[1], y1[r] - ph - m[0], x0[c] + pw + m[3], y1[r] + m[2] };
      fig_t       f;
      fig_facet_t p;
      memset(&p, 0, sizeof(p));
      p.title   = lv->name[level];
      p.sub     = !own.has[FIG_SUB];
      p.xlab    = !one_x;
      p.ylab    = !one_y;
      p.x_ticks = ex;
      p.y_ticks = ey;
      p.lines   = lines;
      p.mai     = m;
      p.xlim    = tidy_x ? sx : NULL;   // (Of a panel with nothing to draw.)
      p.ylim    = tidy_y ? sy : NULL;
      fig_new(&f, d, cell[2] - cell[0], cell[3] - cell[1], cex);
      f.facet = f.seen = &p;
      if (lv->ok[level]) draw(&f, level, &inner, ctx);
      else               draw_reason(&f, &inner, lv->why[level]);
      panels[k] = fig_panel(&f, lv->name[level], cell);
    }
    return fig_figure(d, main, panels, n, &page);
  }
}

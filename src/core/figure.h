// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Figures: a plot laid out as a display list, a node that every binding
// replays and that fig_svg() writes as SVG (plans/core_plots.md, which
// describes the node).
//
//   figure.c          the node's builders; the device; scales and ticks
//   figure_text.c     widths of text, wrapping, labels fitted and placed
//   figure_widths.c   the widths of one font's characters
//   figure_color.c    colours, palettes, gradients
//   figure_frame.c    margins, titles, axes, legends round one plot region
//   figure_panels.c   a panel per level of a split result
//   figure_svg.c      the node as SVG
//   overlays.c        groups' ellipses, hulls and spiders
//   plot_ord.c        the scatter of an ordination
//   call_plot.c       the entries of mi_call(): .plot, .svg, ...
//
// Sizes are in inches, and type is measured in multiples ("size") of the
// device's own. Ported from mieco's own R code (R/plot_layout.r, plot.r,
// plot_panels.r), whose functions are named here.

#ifndef MIECO_FIGURE_H
#define MIECO_FIGURE_H

#include "frame_data.h"

//======================================================
// What a binding gives: the device's size, and the
// widths of text. Set once, as the hooks of
// mieco_core.h. The tables of figure_widths.c measure
// without them, and when the call's `device` gives a
// `width` and not `measure`.
//======================================================
typedef struct {
  // The figure is about to be laid out (its arguments have been checked): its
  // width and height, and at size 1 the heights of a capital letter and of a
  // line. `page`: it takes the whole page, not the next part of one that is
  // divided. All are set beforehand to what the core would have.
  void (*open)(double size[4], int page);
  // The widths of n strings at `size` and in face `font` (1 plain, 2 bold, 3
  // italic, 4 both); of one with several lines, of the widest.
  void (*widths)(const char *const *s, int n, double size, int font, double *out);
} mi_plot_hooks_t;
void mi_set_plot_hooks(const mi_plot_hooks_t *hooks);

typedef struct { int lo, hi; } fig_range_t;   // of code points
extern const fig_range_t           FIG_RANGES[];
extern const unsigned short *const FIG_WIDTHS[2];


//======================================================
// The device, with the settings that R's par() has.
//======================================================
typedef struct { double size; int font; const char *color; } fig_type_t;

typedef struct {
  double     width, height;
  double     points;             // Type of size 1.
  double     line, cap;          // Its line's height, and a capital's.
  double     char_w, char_h;     // par('cin'): what a legend is measured in.
  double     cex, mex, mgp[3], tcl;
  double     pad_x, pad_y;       // What an axis adds at each end of its limits.
  int        las, n_ticks[2], hooked;   // (About how many intervals between them.)
  int        ascii;              // The text can't have a times sign.
  fig_type_t main, sub, lab, axis;
  const char *fg, *bg;
} fig_dev_t;

// The device of a call: the node `device` (a list, or NULL), whose size is
// asked for with fig_open().
void fig_device(const mi_node *device, fig_dev_t *d);
void fig_open(fig_dev_t *d, int page);
// The binding's widths; 0 when the tables are to measure.
int  fig_hooked_widths(const fig_dev_t *d, const char *const *s, int n, double size, int font, double *out);

// The user's graphical arguments (R's `...`).
enum { FIG_MAIN, FIG_SUB, FIG_CAPTION, FIG_XLAB, FIG_YLAB, FIG_N_TEXTS };
typedef struct {
  int            has[FIG_N_TEXTS];
  const char    *text[FIG_N_TEXTS];
  int            ann, x_axis, y_axis, frame, draw_points;
  int            las, has_las;
  fig_type_t     main, sub, lab, axis;
  int            has_xlim, has_ylim, has_asp;
  double         xlim[2], ylim[2], asp;
  const mi_node *cex, *bg, *lwd;
} fig_args_t;
void fig_args_read(const mi_node *args, const fig_dev_t *d, fig_args_t *a);


//======================================================
// One figure region being drawn in: the page, or the
// cell of a panel.
//======================================================
struct fig_legend;
typedef struct fig_facet fig_facet_t;

typedef struct {
  const fig_dev_t *d;
  double           w, h;          // Its size,
  double           cex;           // and what sizes of type are multiplied by.
  double           mai[4];        // Bottom, left, top, right.
  double           usr[4];        // x0, x1, y0, y1
  double           xlim[2], ylim[2], asp;
  const fig_facet_t *facet;       // Of a panel; else NULL.
  fig_facet_t      *seen;         // The same, for what it notes.
  const char       *title;        // As it was drawn.
  mi_node         **marks;
  int               n, cap;
} fig_t;

void   fig_new(fig_t *f, const fig_dev_t *d, double w, double h, double cex);
double fig_line(const fig_t *f, double size);        // A line's height: plot_line_h()
double fig_lu(const fig_t *f);                       // A margin's line
void   fig_region(const fig_t *f, double r[4]);      // left, right, bottom, top: plot_region()
double fig_x(const fig_t *f, double x);              // From data to inches
double fig_y(const fig_t *f, double y);
double fig_ux(const fig_t *f, double x);             // and back
double fig_uy(const fig_t *f, double y);

// plot.window(): the window of the limits, and `asp` (NAN: free).
void   fig_window(fig_t *f, const double *xlim, const double *ylim, double asp);
// The ticks of an axis over lo to hi, and pretty()'s, both for about n
// intervals; *n_out of them, mi_alloc()ed.
double *fig_ticks(double lo, double hi, int n, int *n_out);
double *fig_pretty(double lo, double hi, int n, int *n_out);


//======================================================
// The node's builders.
//======================================================
enum { FIG_DATA, FIG_INCHES };

// A mark: its type, role and units, and pairs of a name and a node up to a
// NULL name; those whose node is NULL are left out.
void     fig_mark(fig_t *f, const char *type, const char *role, int units, int clip, ...);
mi_node *fig_vec(const double *x, int n);
// Values, as one when all are the same; NULL for a NULL.
mi_node *fig_dbls(const double *x, int n);
mi_node *fig_ints(const int *x, int n);
mi_node *fig_strs(const char *const *x, int n);
// The panel of what was drawn, in the cell (left, bottom, right, top) of a
// page of the device's size; and the figure.
mi_node *fig_panel(const fig_t *f, const char *name, const double cell[4]);
mi_node *fig_figure(const fig_dev_t *d, const char *title, mi_node **panels, int n, const fig_t *page);

// Text at (x, y) in the figure's inches; h, v: which part of it is there.
typedef struct { double h, v, angle; } fig_anchor_t;
void     fig_text(fig_t *f, const char *role, double x, double y, const char *s, fig_type_t t, fig_anchor_t a);


//======================================================
// Text (figure_text.c).
//======================================================
void        fig_widths(const fig_t *f, const char *const *s, int n, double size, int font, double *out);
double      fig_width(const fig_t *f, const char *s, double size, int font);   // 0 for a NULL
double      fig_widest(const fig_t *f, const char *const *s, int n, double size, int font);
int         fig_lines(const char *s);
int         fig_has_text(const char *s);
int         fig_code(const char *s);                      // The code point of its first character.
const char *fig_wrap(const fig_t *f, const char *s, double width, double size, int font);        // plot_fit_text()
const char *fig_ellipsize(const fig_t *f, const char *s, double width, double size, int font);
const char *fig_notes(const char *const *parts, int n);   // plot_join_notes()
const char *fig_num(double x);                            // plot_num()
const char *fig_p(double p);                              // plot_p()
// format(x, trim = TRUE): n numbers in one form, to seven digits.
const char **fig_format(const double *x, int n);

// plot_fit_labels(): category labels along an axis.
typedef struct {
  const char **labels;
  int          angle;             // 0, 45 or 90
  double       size, height;
  double       *left, *right;     // How far each reaches beyond its place.
} fig_fit_t;
void   fig_fit_labels(const fig_t *f, const char *const *labels, const double *slot, int n, double size, int font,
                      double max_h, fig_fit_t *out);
double fig_fit_rows(const fig_t *f, double slot, double size);                     // plot_fit_ylabels()'s size
void   fig_slots(const double *at, int n, const double lim[2], double len, double *slot);

// Labels that clear each other: plot_place_labels(), plot_draw_placed().
typedef struct { double x0, x1, y0, y1; } fig_box_t;
typedef struct { fig_box_t *b; int n, cap; } fig_boxes_t;
typedef struct {
  int          n, font;
  double       size;
  const char **labels;
  double      *px, *py;           // The points, and the labels' centres: data.
  double      *x, *y;
  char        *far, *clear;
  fig_box_t   *box;               // In the figure's inches.
} fig_placed_t;
void fig_place(const fig_t *f, const double *x, const double *y, const char *const *labels, int n, double size, int font,
               int tips, const fig_boxes_t *taken, fig_placed_t *out);
void fig_boxes_add(fig_boxes_t *b, fig_box_t x);
void fig_draw_placed(fig_t *f, const char *role, const fig_placed_t *p, const char *const *color);   // One each.
void fig_label(fig_t *f, const char *role, const double *x, const double *y, const char *const *labels, int n,
               const char *const *color, double size, int font);                                     // plot_label()


//======================================================
// Colours (figure_color.c): "#RRGGBB" or "#RRGGBBAA".
//======================================================
#define FIG_HIGHLIGHT "#B22222"   // firebrick
#define FIG_MUTED     "#7F7F7F"   // grey50
#define FIG_CAPTION_COLOR "#4D4D4D"   // grey30

// A colour as written ("red", "grey50", "#abc"), or NULL when it is none.
const char  *fig_color(const char *s);
const char  *fig_fade(const char *color, double alpha);         // adjustcolor(alpha.f = )
const char **fig_palette(int k);                                // plot_palette()
int          fig_is_gradient(const char *s);
// gradient_colors(): n steps of a gradient by name ("-" before it reverses it),
// or between colours; NULL for what is neither.
const char **fig_gradient(const char *const *colors, int n_colors, int n);


//======================================================
// Round the plot region (figure_frame.c).
//======================================================
typedef struct fig_legend {
  int                right;       // Beside the plot, else below it.
  int                asked_right;
  double             w, h;
  int                n, ncol;
  double             size;
  const char *const *labels;
  const char        *title;
  // Its keys: points, one of each per label or one for all.
  const char *const *color;
  const int         *shape;
  int                n_shape;
} fig_legend_t;
// plot_legend_layout() for a figure of w by h inches; 0 for no legend.
int  fig_legend_layout(const fig_t *f, int right, const char *const *labels, int n, const char *title, double size, fig_legend_t *l);
void fig_legend_draw(fig_t *f, const fig_legend_t *l);                       // Outside the plot region.
void fig_legend_at(fig_t *f, const fig_legend_t *l, double x, double y);     // Its upper left corner, or centre below.

typedef struct {
  const double      *at;
  const char *const *labels;
  int                n;
} fig_cats_t;

typedef struct {
  const char      *text[FIG_N_TEXTS];
  fig_type_t       main, sub, lab, axis;
  const fig_cats_t *xcat;
  fig_fit_t        xfit;
  double           tick_gap, xtick_h, ytick_w;
  int              x_axis, y_axis, x_bare, y_bare, las;
} fig_frame_t;
// plot_frame(): the margins that hold the texts (NULL: none), the ticks of
// the limits, a legend's `right` or `bottom`; and what plot.default() and
// plot_annotate() draw of it. The points go in between.
void fig_frame(fig_t *f, const fig_args_t *a, const char *const *text, const double *xlim, const double *ylim,
               const fig_cats_t *xcat, double right, double bottom, fig_frame_t *fr);
void fig_axes(fig_t *f, const fig_args_t *a, const fig_frame_t *fr);
void fig_annotate(fig_t *f, const fig_frame_t *fr);
fig_type_t fig_caption_type(void);
// A title over a subtitle (either NULL): their height, and drawing them with
// their foot at y. `x`: where they start, or NAN: at the plot region.
double fig_heads_h(const fig_t *f, const char *main, const char *sub, fig_type_t tm, fig_type_t ts);
void   fig_squash(double mai[4], double w, double h);


//======================================================
// Panels (figure_panels.c): one per level of a split.
//======================================================
struct fig_facet {
  int           plain;          // The one level drawn, as an ordinary plot.
  const char   *title;
  int           sub, xlab, ylab, x_ticks, y_ticks;   // What it shows itself.
  int           lines;          // Of the longest subtitle.
  const double *mai;            // The margins all share, or NULL.
  const char   *p_note, *note;
  const double *xlim, *ylim;    // Shared limits, or NULL.
  // What a panel notes for the figure.
  const char   *seen_main, *seen_xlab, *seen_ylab;
  const char   *seen_caption;
  int           seen_lines, seen_p;
  int           has_legend;
  fig_legend_t  legend;
};

typedef struct {
  int            n;             // Levels.
  const char *const *name;
  const int     *ok;            // Whether each has a result to draw;
  const char *const *why;       // else why not.
  const int     *shown;         // Those to draw, n_shown of the `of` asked for.
  int            n_shown, of;
  const char    *by;            // The column, or NULL.
  const char    *p_note;        // How p-values were adjusted, or NULL.
  const char    *untested;      // "Not tested"
  const char    *note;          // Of a figure of several.
  int            share_x, share_y;
} fig_levels_t;
// plot_panels(): the figure of the levels. draw() draws one of them as an
// ordinary plot, with the arguments `a`; what it calls learns from f->facet
// that it is a panel. It is called several times: to measure, then to draw.
typedef void (*fig_draw_t)(fig_t *f, int level, const fig_args_t *a, void *ctx);
mi_node *fig_panels(fig_dev_t *d, const fig_args_t *a, const fig_levels_t *lv, fig_draw_t draw, void *ctx);


//======================================================
// The figure as SVG (figure_svg.c): text of the call's.
//======================================================
const char *fig_svg(const mi_node *figure);


//======================================================
// Group overlays (overlays.c).
//======================================================
enum { OV_NONE, OV_CONFIDENCE, OV_PREDICTION, OV_DATA, OV_DATA_T, OV_SD, OV_SE, OV_EHULL };
#define OV_POINTS 200

// The mean and covariance of m points in p dimensions (1 or 2), z by column;
// with weights, or w NULL. ov_trob(): those of a t distribution of `nu`
// degrees of freedom. ov_ehull(): of the spanning ellipse.
void   ov_moments(const double *z, int m, int p, const double *w, double *center, double *cov);
void   ov_trob(const double *z, int m, int p, double nu, double tol, int maxit, double *center, double *cov);
void   ov_ehull(const double *z, int m, int p, double tol, int maxit, double *center, double *cov);
// The squared radius; conf_level NAN: one standard deviation or error.
double ov_radius2(int m, int kind, double conf_level, int p, double sw2);
// The region of a kind: 0 when the points have none.
typedef struct { double center[2], cov[4], r2, range[2]; double *xy; } ov_region_t;
int    ov_ellipse(const double *z, int m, int kind, double conf_level, const double *w, ov_region_t *out);
int    ov_interval(const double *z, int m, int kind, double conf_level, const double *w, ov_region_t *out);
// The hull's vertices, by their places among the points: how many (0, 2 or
// more).
int    ov_hull(const double *z, int m, int *at);
// The centre of a spider, or 0 for one point. `median`: the spatial median.
int    ov_center(const double *z, int m, int p, int median, const double *w, double *center);

int    ov_kind(const mi_node *x, const mi_node *conf_level, double *level);   // plot_ellipses_arg()
const char *const *ov_kinds(void);                                            // Ends with NULL.
const char *ov_pct(double level);                                             // plot_pct()


//======================================================
// The scatter of an ordination (plot_ord.c).
//======================================================
mi_node *plot_ord_scatter(const mi_node *x, const mi_node *args, const mi_node *device);

#endif

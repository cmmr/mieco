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
//   figure_draw.c     the node drawn, by a pen: a writer of some format
//   figure_svg.c      the pen that writes SVG; figure_file.h has PDF's and PNG's
//   overlays.c        groups' ellipses, hulls and spiders
//   figure_chart.c    a plot of one region, described before it is laid out
//   figure_image.c    grids of coloured cells, keys of colours, dendrograms
//   plot.h            what the plots read of a result (plot_data.c, plot_split.c)
//   plot_ord.c        the scatter of an ordination; plot_*.c, the other plots
//   call_plot.c       the entries of mi_call(): .plot, .figure_file, ...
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
  // divided; 2: nothing is begun, as it is drawn over the plot that is there. All
  // are set beforehand to what the core would have.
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
  double     mai[4];             // The margins that the device has,
  double     usr[4];             // and the window of the plot on it, or has_plot 0.
  int        has_plot;
  double     pad_x, pad_y;       // What an axis adds at each end of its limits.
  int        las, n_ticks[2], hooked;   // (About how many intervals between them.)
  int        ascii;              // The text can't have a times sign.
  fig_type_t main, sub, lab, axis;
  const char *fg, *bg, *col;     // (`col`: of what a plot gives no colour.)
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
  const mi_node *cex, *bg, *lwd, *col, *pch, *lty;
  const char    *log;            // "x", "y", "xy", or NULL.
  const char    *plain;          // The device's `col`.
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
  double           grown[4];      // Without a legend: fig_plain()'s.
  double           usr[4];        // x0, x1, y0, y1
  double           xlim[2], ylim[2], asp;
  double           pad[2];        // What each axis adds at its ends (fig_dev_t).
  int              log[2];        // Logarithmic axes, whose `usr` is of log10.
  double           text_left;     // Where the titles begin, if not at the plot's left edge.
  double           foot, foot_from, head;   // Where, in inches from the plot, the caption begins and the titles end, if not
                                  // where the margins' lines have them; the margin that the caption is added to.
  const double    *given;         // Margins to use for the device's, in fig_plain().
  int              own_margins;   // They began as the device's (fig_plain()).
  int              whole;         // fig_chart_t's.
  int              x_item;        // An item draws the x axis, where a panel has its labels.
  const fig_facet_t *facet;       // Of a panel; else NULL.
  fig_facet_t      *seen;         // The same, for what it notes.
  const char       *title;        // As it was drawn.
  const fig_args_t *args;         // The user's, while a chart is drawn.
  mi_node         **marks;
  int               n, cap;
} fig_t;

void   fig_new(fig_t *f, const fig_dev_t *d, double w, double h, double cex);
double fig_title_width(const fig_t *f);              // From the plot region to the edge: plot_title_w()
double fig_line(const fig_t *f, double size);        // A line's height: plot_line_h()
double fig_lu(const fig_t *f);                       // A margin's line
void   fig_region(const fig_t *f, double r[4]);      // left, right, bottom, top: plot_region()
double fig_x(const fig_t *f, double x);              // From data to inches
double fig_y(const fig_t *f, double y);
double fig_ux(const fig_t *f, double x);             // and back
double fig_uy(const fig_t *f, double y);

// plot.window(): the window of the limits, and `asp` (NAN: free), with f->log
// and f->pad.
void   fig_window(fig_t *f, const double *xlim, const double *ylim, double asp);
// The ticks of an axis over lo to hi, and pretty()'s, both for about n
// intervals; *n_out of them, mi_alloc()ed.
double *fig_ticks(double lo, double hi, int n, int *n_out);
double *fig_pretty(double lo, double hi, int n, int *n_out);
// Those of a logarithmic axis from 10^lo to 10^hi.
double *fig_log_ticks(double lo, double hi, int n, int *n_out);
// Those of the window's axis 0 (x) or 1 (y).
double *fig_axis_ticks(const fig_t *f, int axis, int *n_out);


//======================================================
// The node's builders.
//======================================================
enum { FIG_DATA, FIG_INCHES };

// A mark: its type, role and units, and pairs of a name and a node up to a
// NULL name; those whose node is NULL are left out.
void     fig_mark(fig_t *f, const char *type, const char *role, int units, int clip, ...);
mi_node *fig_mark_node(const char *type, const char *role, int units, int clip, va_list ap);
void     fig_mark_add(fig_t *f, mi_node *mark);
mi_node *fig_vec(const double *x, int n);
// Values, as one when all are the same; NULL for a NULL.
mi_node *fig_dbls(const double *x, int n);
mi_node *fig_ints(const int *x, int n);
mi_node *fig_strs(const char *const *x, int n);
// The panel of what was drawn, in the cell (left, bottom, right, top) of a
// page of the device's size; and the figure.
mi_node *fig_panel(const fig_t *f, const char *name, const double cell[4]);
mi_node *fig_figure(const fig_dev_t *d, const char *title, mi_node **panels, int n, const fig_t *page);
// The figure with an element more: `over`, or `value`, what a function that draws returns.
mi_node *fig_extend(mi_node *figure, const char *name, mi_node *value);

// Text at (x, y) in the figure's inches; h, v: which part of it is there. Text
// that begins with FIG_MARKUP has parts written as _{below}, ^{above} and *slanted*
// (its mark has `markup`), or is a binding's own (FIG_OWN), which only it can draw.
#define FIG_MARKUP "\x01"
#define FIG_OWN    "\x02"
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
int         fig_char_width(int c, int bold);              // Of the tables, in units of 1/2048 of the type's size.
const char *fig_wrap(const fig_t *f, const char *s, double width, double size, int font);        // plot_fit_text()
const char *fig_ellipsize(const fig_t *f, const char *s, double width, double size, int font);
const char *fig_notes(const char *const *parts, int n);   // plot_join_notes()
const char *fig_num(double x);                            // plot_num()
const char *fig_p(double p);                              // plot_p()
const char *fig_p_of(double p, int digits);               // plot_p(signif(p, digits), digits)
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
int          fig_dark(const char *color);                        // Whether white is read on it better than black.
const char  *fig_fade(const char *color, double alpha);         // adjustcolor(alpha.f = )
const char  *fig_hcl(double h, double c, double l);             // hcl(): of a hue in degrees, chroma and luminance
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
  // Its keys: points, one of each per label or one for all, and lines.
  const char *const *color;
  const int         *shape;       // MI_NA_INT for none; NULL: no points at all.
  int                n_shape;
  const char *const *dash;        // By label, NULL for no line; NULL: no lines at all.
  double             width;       // Of the lines, and the points' own;
  const double      *widths;      // or of each line.
  const char *const *fill;        // Of points that have one,
  const double      *point_size;  // and their sizes, by label; NULL: as the text's.
  const char *const *box;         // Or boxes: what each is filled with, NULL for none,
  const char *const *box_border;  // and its outline; NULL: none.
  const int         *font;        // Of each label; NULL: plain.
  int                hang;        // Below the plot, fig_legend_at()'s y is its top.
} fig_legend_t;
void fig_legend_keys(fig_legend_t *l, const fig_legend_t *from);             // Its keys, those of `from`.
// plot_legend_layout() for a figure of w by h inches; 0 for no legend. With the
// keys above set already or not: `lines` says whether it has lines.
int  fig_legend_layout(const fig_t *f, int right, const char *const *labels, int n, const char *title, double size, int lines, fig_legend_t *l);
void fig_legend_draw(fig_t *f, const fig_legend_t *l);                       // Outside the plot region.
void fig_legend_at(fig_t *f, const fig_legend_t *l, double x, double y);     // Its upper left corner, or centre below.

// Categories along an axis. (A bare 0 is the usual: of the axis's size, plain,
// with ticks.)
typedef struct {
  const double      *at;
  const char *const *labels;
  int                n;
  double             size;        // 0: the axis labels'.
  int                font, bare;  // `bare`: no ticks.
  const char *const *heads;       // Names in bold among them that the plot draws itself.
  int                n_heads;
} fig_cats_t;

typedef struct {
  const char      *text[FIG_N_TEXTS];
  fig_type_t       main, sub, lab, axis;
  const fig_cats_t *xcat, *ycat;
  fig_fit_t        xfit;
  double           ysize;         // Of the y axis's categories, as they fit,
  double           ywidth;        // and the widest of them.
  double           tick_gap, xtick_h, ytick_w;
  int              no_line;       // Labels alone: axis(tick = FALSE).
  int              x_axis, y_axis, x_bare, y_bare, las;
  int              x_item;        // The labelled x axis is drawn by an item (fig_t).
  int              plain;         // fig_plain() made it:
  double           title_at, sub_at, caption_at;   // where these lie, and whether the
  int              title_mid;              // title is in the margin's middle
  int              centered;               // and centred on the plot.
} fig_frame_t;
// plot_frame(): the margins that hold the texts (NULL: none), the ticks of
// the limits, a legend's `right` or `bottom`; and what plot.default() and
// plot_annotate() draw of it. The points go in between.
void fig_frame(fig_t *f, const fig_args_t *a, const char *const *text, const double *xlim, const double *ylim,
               const fig_cats_t *xcat, const fig_cats_t *ycat, double right, double bottom, fig_frame_t *fr);
// plot_do() without a frame: the device's margins (at least `left` lines at the
// left, `right` inches at the right), grown for the title over a subtitle, the caption, and the legend `l` (or
// NULL).
void fig_plain(fig_t *f, const fig_args_t *a, const char *const *text, double left, double right, const fig_legend_t *l, fig_frame_t *fr);
void fig_axes(fig_t *f, const fig_args_t *a, const fig_frame_t *fr);
void fig_annotate(fig_t *f, const fig_frame_t *fr);
fig_type_t fig_caption_type(void);
void       fig_panel_texts(fig_t *f, const char **text);          // A panel's part of the texts: panel_text()
void       fig_draw_heads(fig_t *f, const char *main, const char *sub, fig_type_t tm, fig_type_t ts, double y);   // plot_draw_heads()
void       fig_draw_caption(fig_t *f, const char *caption, double y);   // Its top at y.
// The axis `side` (1 or 2) with ticks at `at`; of the labels (NULL: none) those that
// would touch the one before them are left out.
// fig_ticks_apart(): only which are kept, in `kept` ("" for the others): how many aren't.
int  fig_ticks_apart(const fig_t *f, const fig_frame_t *fr, int side, const double *at, const char **labels, int n, const char **kept);
void fig_axis_bare(fig_t *f, int side, const double *at, const char **labels, int n, double size, int las);   // axis(tick = FALSE, cex.axis =)
void fig_ticks_draw(fig_t *f, const fig_frame_t *fr, int side, const double *at, const char **labels, int n);
// A title over a subtitle (either NULL): their height, and drawing them with
// their foot at y. `x`: where they start, or NAN: at the plot region.
double fig_heads_h(const fig_t *f, const char *main, const char *sub, fig_type_t tm, fig_type_t ts);
void   fig_squash(double mai[4], double w, double h);


//======================================================
// Grids of cells, and what goes with them (figure_image.c).
//======================================================
// The mark `image`: nx by ny cells between the edges x (nx + 1) and y (ny + 1), the
// lowest row first; `cell`: which colour of the k of `pal` each has, from 0, or -1 for
// none. `border`: of every cell that has a colour, or NULL.
mi_node *fig_image_node(const char *role, int units, int clip, const double *x, int nx, const double *y, int ny, const int *cell,
                        const char *const *pal, int k, const char *border, double width);
// Which of k steps between lo and hi the n values v are in (the lower end is in the
// first; else a step has its upper end), -1 for NaN and what is outside.
int     *fig_cells(const double *v, size_t n, double lo, double hi, int k);
double  *fig_edges(double from, int n);                        // from, from + 1, ...: n + 1 of them
// The colours of a scale (scale_colors()): the user's `col`, a gradient's name (n
// steps) or colours (as they are); else the gradient `name`.
const char **fig_scale(const mi_node *col, int n, const char *name, int *k);
// A key of the k colours `pal` from lo to hi, upright in the box (inches): ticks, labels
// at the right, `title` over it, and lines across at `marks` (dist_plot_key()).
void     fig_key(fig_t *f, const char *const *pal, int k, double lo, double hi, const char *title, const double box[4], const double *marks, int n_marks);
double   fig_key_title(const fig_t *f);                        // The room of its title, with a gap.
// A tree of m leaves (hclust()'s merge, 2 columns of m - 1, and heights): leaf j at
// leaf[j] along the axis, in data's coordinates, at `base` inches, the root `size` inches
// from there. `horiz`: the leaves run along the y axis.
void     fig_tree(fig_t *f, const char *role, const int *merge, const double *height, int m, const double *leaf, double base, double size, int horiz);
// plot_draw_labels(): labels fitted by fig_fit_labels() under the plot region, at `at`
// (data), `offset` inches off it.
void     fig_labels_under(fig_t *f, const char *role, const double *at, const fig_fit_t *fit, int n, double offset, int font, const char *color);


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
  const char   *seen_about;     // What every panel compares (panel_about()),
  const char   *seen_note;      // and a note for the caption beside it (panel_note()),
  const char   *seen_after;     // or after it.
  int           seen_names;     // What is under its x axis is its own (panel_see('names')).
  double        above, top;     // Inches kept above the data, whose largest is `top`.
  int           log[2], exact;  // Its axes, for a panel with nothing to draw.
  const fig_cats_t *xcat, *ycat;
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
// The figure drawn (figure_draw.c), by a pen that writes
// some format. All of it is in points, 72 to the inch,
// y downwards from the page's upper left corner; ends and
// corners of lines are round.
//======================================================
typedef struct {
  const char *fill, *stroke;      // "#RRGGBB" or "#RRGGBBAA"; NULL: none.
  double      width;              // Of the line, above 0 where there is a `stroke`.
  double      dash[4];            // On, off, on, off (or on, off);
  int         n_dash;             // 0: a whole line.
  int         butt;               // Ends that don't stick out.
  int         crisp;              // One cell of many, whose edges are not to be seen: 1, and 2 where another is
                                  // drawn after it all along its right side, 4 along its upper one.
} fig_ink_t;

// A path: 'M' (move to) and 'L' (line to) take a point of `at`, 'Z' (close) none, 'O' (a
// circle, a part of its own) its centre, and its radius and 0.
typedef struct { const char *op; const double *at; } fig_path_t;

// Lines of text, the first with its baseline from (x, y), the next `leading` below;
// `turned`: about (0, 0), which is moved to (x0, y0) and turned by `angle` degrees against the clock.
typedef struct {
  const char *text;               // `n` lines, by \n.
  int         n, turned, font;    // 1 plain, 2 bold, 3 italic, 4 both
  double      x0, y0, angle, x, y, leading, size;
  double      h;                  // Which part of a line is there: 0 its start, 1 its end.
  const char *color;
  double      halo;               // Above 0: the letters with a line of this width round them.
  int         markup;             // FIG_MARKUP's parts are in it.
} fig_string_t;

// Cells of one size: `cell` as in the mark `image` (1 to k, else none), the lowest row first.
typedef struct {
  double             x, y, w, h;
  const int         *cell;
  size_t             nx, ny;
  const char *const *color;
  int                k;
} fig_cells_t;

typedef struct {
  void (*page)(void *ctx, double w, double h, const char *title, const char *background);   // (Either may be NULL.)
  void (*panel)(void *ctx, const double *region);     // x, y, w, h of its plot region; NULL: it ends.
  void (*group)(void *ctx, const char *role, int clip);   // `clip`: to the panel's region.
  void (*group_end)(void *ctx);
  void (*path)(void *ctx, const fig_path_t *p, const fig_ink_t *ink);
  void (*rect)(void *ctx, double x, double y, double w, double h, const fig_ink_t *ink);
  void (*text)(void *ctx, const fig_string_t *t);
  void (*image)(void *ctx, const fig_cells_t *c);
  void (*end)(void *ctx);
} fig_pen_t;

// Draws the figure (an input error when it is none).
void fig_draw(const mi_node *figure, const fig_pen_t *pen, void *ctx);

// The figure as SVG (figure_svg.c): text of the call's.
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
int    ov_spiders(const mi_node *x);                                          // plot_spiders_arg(): 0, 1 (centroids) or 2 (medians)
double ov_fill(const mi_node *x);                                             // plot_fill_arg()
void   ov_notes(int kind, double level, int hulls, int spiders, int weighted, const char *word, const char **out);   // plot_overlay_caption(): 4 of them
void   ov_no_groups(int kind, int hulls, int spiders);                        // The warning for numeric groups.


//======================================================
// A chart (figure_chart.c): a plot of one region, as it is
// described before the device is known, so that a mistake
// opens none; it is then laid out as often as panels
// need. What plot_do() is given, and what R draws over it:
// marks in the data's coordinates, and others that are
// worked out from the window when it is there.
//======================================================
typedef void (*fig_paint_t)(fig_t *f, const void *ctx);
typedef struct { mi_node *mark; fig_paint_t paint; const void *ctx; int under; } fig_item_t;

typedef struct {
  const char       *text[FIG_N_TEXTS];   // Where the user gives none.
  double            xlim[2], ylim[2], asp;
  int               log[2], exact[2];    // `exact`: no more than the limits.
  int               whole;               // The y axis counts: no ticks between whole numbers.
  int               own_names;           // In a panel, its x axis's labels are its own.
  int               las;                 // -1: the device's.
  int               no_ticks[2];         // The axis is drawn by an item, or not at all. 2 (of x): as
                                         // far as the margins and the panels go, it is one like others.
  int               no_axes;             // Neither axes nor the box.
  int               no_frame;            // No box.
  int               over;                // Drawn over the plot that the device has.
  int               framed;              // Margins of its own, alone too.
  int               centered;            // Its title, unframed.
  const fig_cats_t *xcat, *ycat;
  int               has_legend, legend_right;
  fig_legend_t      legend;              // Its keys and labels.
  int               shows_p;             // A p-value is shown (panel_shows_p()).
  const char       *about, *note, *after;   // For the figure of panels (seen_about, ...).
  double            above, top;          // Inches kept above the data (panel_above()).
  double            left;                // Lines of the left margin, at the least, unframed.
  const char *const *right;              // Names that an item writes beside the plot, which
  int               n_right, right_font; // the right margin holds.
  double            right_size, right_more;   // (`right_more` inches more; 0: 0.2.)
  const char *const *left_names;         // The same at the left.
  int               n_left;
  double            left_size, left_more;
  int               right_lines;         // A line of text more at the right.
  int               narrow;              // This many names on the x axis, if any are to have room.
  // What is worked out as the plot is laid out (or NULL): the room above the data,
  // once the region is known, which widens ylim; the categories of axis 0 or 1 for
  // its limits; and the subtitle, by the width there is.
  double          (*room)(fig_t *f, fig_frame_t *fr, const fig_args_t *a, const void *ctx, double *ylim);   // (It may change the frame's caption.)
  void            (*cats)(const void *ctx, int axis, const double *lim, fig_cats_t *out);
  const char     *(*sub)(fig_t *f, const fig_args_t *a, const void *ctx);
  void            (*window)(fig_t *f, const void *ctx, double *xlim, double *ylim);   // The limits, once the region is known, whatever the user's.
  const void       *room_ctx, *cats_ctx, *sub_ctx, *window_ctx;
  // Of a chart with margins of its own, those, alone; and what it draws under a panel's
  // axis, in inches.
  void            (*sides)(fig_t *f, const void *ctx, double mai[4]);   // The device's margins, made to hold what is beside the plot.
  const void       *sides_ctx;
  double            right_room;          // Inches at the right, in a frame.
  void            (*margins)(fig_t *f, const fig_args_t *a, void *ctx, double mai[4]);
  double          (*foot)(fig_t *f, const fig_args_t *a, void *ctx);
  void             *own_ctx;
  fig_item_t       *item;
  int               n, cap;
} fig_chart_t;
void     fig_chart_new(fig_chart_t *c);
void     fig_chart_draw(fig_t *f, const fig_chart_t *c, const fig_args_t *a);
// The figure of one chart on the device (opened now).
mi_node *fig_chart_figure(const fig_chart_t *c, const fig_args_t *a, fig_dev_t *d);
mi_node *fig_chart_page(const fig_chart_t *c, const fig_args_t *a, fig_dev_t *d);         // On one that is open.
void     fig_limits(double lim[2], const double *v, int n);   // Widened to hold the finite ones of v: range().
void     fig_limits_none(double lim[2]);

// What it draws, in order. `under`: before the axes, as plot.default() has its
// points; `clip` 0: over the margins too. Data's coordinates.
void fig_add(fig_chart_t *c, int under, const char *type, const char *role, int clip, ...);
void fig_add_mark(fig_chart_t *c, int under, mi_node *mark);
void fig_paint(fig_chart_t *c, int under, fig_paint_t paint, const void *ctx);
void fig_line_of(fig_chart_t *c, const char *role, const double *x, const double *y, int n, const char *color, double width, const char *dash);
void fig_steps_of(fig_chart_t *c, const char *role, const double *x, const double *y, int n, const char *color, double width, const char *dash);   // Up, then along: type = "S"
void fig_band(fig_chart_t *c, const char *role, const double *x, const double *lo, const double *hi, int n, const char *fill);
void fig_dots(fig_chart_t *c, const char *role, const double *x, const double *y, int n, int shape, double size, const char *color, double width);
void fig_segments_of(fig_chart_t *c, const char *role, const double *x0, const double *y0, const double *x1, const double *y1, int n, const char *color, double width);
// Across the whole region: abline(h = ), abline(v = ), abline(a, b).
void fig_hline(fig_chart_t *c, const char *role, double y, const char *color, double width, const char *dash);
void fig_vline(fig_chart_t *c, const char *role, double x, const char *color, double width, const char *dash);
void fig_abline(fig_chart_t *c, const char *role, double a, double b, const char *color, double width, const char *dash);
// The lines of type = "b", which stop short of the points.
void fig_joined(fig_chart_t *c, int under, const char *role, const double *x, const double *y, int n, const char *color, double width, const char *dash);
// Text beside points: text(pos = 1 to 4: below, left, above, right).
void fig_beside(fig_chart_t *c, const char *role, const double *x, const double *y, const char *const *label, int n, int pos, double size, int font,
                const char *const *color, int clip);
void fig_beside_halo(fig_chart_t *c, const char *role, const double *x, const double *y, const char *const *label, int n, int pos, double size, const char *color);
void fig_beside_now(fig_t *f, const char *role, const double *x, const double *y, const char *const *label, int n, int pos, double size, int font,
                    const char *const *color, int halo);   // The same, in an item that is being drawn.
// An axis whose ticks are given: axis(side, at, labels) (labels NULL: the
// numbers). And plot_axis(): categories, in the margin that there is.
void fig_axis_at(fig_chart_t *c, int side, const double *at, const char *const *labels, int n);
// barplot()'s names of bars, axis(side, tick = FALSE); or where some would touch, all
// of them as fig_axis_names() has them.
void fig_axis_labels(fig_chart_t *c, int side, const double *at, const char *const *labels, int n, double size, int las);
void fig_axis_above(fig_chart_t *c, const double *at, const char *const *labels, int n, double size, double line);   // axis(3, tick = FALSE, line = )
void fig_axis_names(fig_chart_t *c, int side, const double *at, const char *const *labels, int n, double size, int las, int tick);

// A page divided into rows and columns of one size (par(mfrow = ), `oma`: lines
// of the page's own margins, bottom, left, top and right; `mar`: of the cells',
// NULL: the device's), its cells filled by row; and text in those margins,
// `line` lines out (mtext(outer = TRUE)), from the share `at` of the width.
typedef struct {
  fig_dev_t d;                    // The device in a cell.
  fig_t     page;
  double    omi[4], w, h;
  int       nr, nc;
} fig_grid_t;
void     fig_grid_shape(int n, int *nr, int *nc);                     // n2mfrow()
void     fig_grid(fig_grid_t *g, const fig_dev_t *d, int nr, int nc, const double oma[4], const double *mar);
void     fig_grid_cell(fig_grid_t *g, int k, fig_t *f, double cell[4]);
void     fig_grid_text(fig_grid_t *g, int side, double line, double at, double h, const char *s, fig_type_t t);

// The points of plot.default(), with the user's `col`, `pch`, `cex`, `bg` and
// `lwd` over these (NULL: 1, black, ...); recycled as R does.
typedef struct {
  const mi_node *shape, *size, *color, *fill, *width;
} fig_style_t;
void fig_points(fig_chart_t *c, const fig_args_t *a, const double *x, const double *y, int n, fig_style_t s);
mi_node *fig_colors(const mi_node *col, const char *arg);   // As a mark has them; an error for none.
mi_node *fig_shapes(const mi_node *pch);
// ... the user's, else these.
const char *fig_user_color(const fig_args_t *a, const char *dflt);
const char *fig_dash(const mi_node *lty, const char *dflt);   // "dashed", for 2 or that; NULL: no line
double      fig_user_number(const mi_node *x, double dflt);


//======================================================
// The scatter of an ordination (plot_ord.c).
//======================================================
mi_node *plot_ord_scatter(const mi_node *x, const mi_node *args, const mi_node *device);
// The same in two steps, for a page of several.
void    *plot_ord_plan(const mi_node *x, const mi_node *args, const fig_dev_t *d);
void     plot_ord_draw(fig_t *f, const void *plan);

#endif

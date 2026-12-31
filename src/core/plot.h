// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// For the files that draw results (plot_*.c): what they read of a result and of
// the user's arguments (plot_data.c), the levels of a split result
// (plot_split.c), and which plot is whose (call_plot.c). R's functions, whose
// code these were ported from, are named beside them.

#ifndef MIECO_PLOT_H
#define MIECO_PLOT_H

#include "figure.h"

//======================================================
// Reading (plot_data.c).
//======================================================
double         *pl_doubles(size_t n);
const char    **pl_words(int n);
const mi_node  *pl_attr(const mi_node *x, const char *name);     // attr(x, name, exact = TRUE)
const char     *pl_text(const mi_node *x, const char *name);     // ... of one string, or NULL
// `v`, a part of the result by this name that a plot can't do without: an error when it
// is NULL, empty, or not of the kind (1: numbers, 2: a list; 0: any).
const mi_node  *pl_need(const mi_node *v, const char *name, int kind);
double          pl_number(const mi_node *x, const char *name);   // ... its first number, or NaN
int             pl_true(const mi_node *x, const char *name);     // isTRUE() of it
int             pl_is(const mi_node *x, const char *kind);       // is_mieco(x, kind)
const char     *pl_title(const mi_node *x, const char *dflt);    // plot_title()
int             pl_among(const char *s, const char *words);      // Whether `s` is a word of `words`.

// A matrix of numbers: its size, and row names or NULL.
typedef struct { int n, p; const double *x; const char *const *rows; } pl_matrix_t;
int             pl_matrix(const mi_node *a, pl_matrix_t *m);
const char *const *pl_columns(const mi_node *a);                 // colnames(), or NULL

// A column of a data frame, of the n rows `at` (from 0; NULL: all): numbers (NaN
// for missing ones), text (NULL for them), or true and false (-1).
const mi_node  *pl_column(const mi_node *df, const char *name);
int             pl_height(const mi_node *df);                    // Its rows, whatever form their names have.
// Without the column: an error; or NULL, of pl_maybe().
double         *pl_numbers(const mi_node *df, const char *name, const int *at, int n);
double         *pl_maybe(const mi_node *df, const char *name, const int *at, int n);
const char    **pl_strings(const mi_node *df, const char *name, const int *at, int n);
int            *pl_flags(const mi_node *df, const char *name, const int *at, int n);
// The list `x` with the element `name` as well, or in place of its own.
mi_node        *pl_with(const mi_node *x, const char *name, const mi_node *value);
// Its rows where the column has this text: how many, their places in *at.
int             pl_rows(const mi_node *df, const char *name, const char *value, int **at);
// The different values of `s`, missing ones left out, in the order they come in.
int             pl_unique(const char *const *s, int n, const char ***out);
int             pl_find(const char *const *s, int n, const char *what);   // Or -1.
// The places of v in ascending order, ties as they come, missing ones last.
int            *pl_order(const double *v, int n);

// An ordination's arrows (plot_ord.c): how far the n rows of `p` (n x 2) reach below
// and above the origin on each axis; the factor that fits arrows `a` to 0.8 of that;
// which of them are long enough to draw (from `from`, or the origin); and those.
void            pl_extents(const double *p, int n, double ext[4]);
double          pl_arrow_mul(const double *a, int n, const double ext[4]);
int             pl_long_enough(const fig_t *f, const double *from, const double *a, int n, int *keep);
void            pl_draw_arrows(fig_t *f, const char *role, const double *from, const double *a, int n, const int *keep, int m,
                               const char *const *color, const char *const *dash, double head);

// The user's arguments: NULL when not given, or given as NULL; checked, with R's
// errors.
const mi_node  *pl_given(const mi_node *args, const char *name);
int             pl_flag(const mi_node *x);                       // TRUE 1, FALSE 0, else -1
int             pl_flag_arg(const mi_node *args, const char *name, int dflt);
int             pl_legend_arg(const mi_node *x);                 // plot_legend_side(): 0 none, 1 right, 2 bottom
double          pl_count_arg(const mi_node *args, const char *name, double dflt);          // plot_count()
double          pl_limit_arg(const mi_node *args, const char *name, double lo, double hi, double dflt);   // check_limits() of a number
double          pl_conf_arg(const mi_node *args, double dflt);   // `conf_level`, between 0 and 1
const char     *pl_choice_arg(const mi_node *args, const char *name, const char *choices, const char *dflt);   // plot_choice(): words
// A group of the result by name or number (from 0), or the error in these words.
int             pl_which_arg(const mi_node *x, const char *const *names, int n, const char *arg, const char *words);

// Text in the plots' words.
const char     *pl_plural(int n, const char *word);              // "1 sample", "2 samples"
const char     *pl_capital(const char *s);                       // plot_capitalise(), plot_cap()
const char     *pl_join(const char *const *parts, int n);        // paste(c(...), collapse = "; "), without the NULLs
const char     *pl_term(const char *s);                          // term_label()
const char     *pl_pct(double level);                            // plot_pct(): "95%"
const char     *pl_adjust_name(const char *method);              // p_adjust_name(): "Holm's method"
const char     *pl_num(double v, int digits);                    // plot_num(v, digits)
const char     *pl_thousands(int n);                             // "12,345"
double          pl_named(const mi_node *x, const char *name);    // x[[name]], of a vector or list of numbers; NaN without

//======================================================
// The samples' groups (draw_groups()): categories, with
// a missing value as the last of them; or numbers.
//======================================================
typedef struct {
  int                n, n_levels;
  int               *code;        // From 0; NULL: no categories.
  const char       **levels;      // NULL: the missing ones'.
  char              *used;        // By level: drawn in some panel.
  const double      *values;      // Numbers, for a gradient; or NULL.
  double             lo, hi;      // Their range, in every panel.
  const char        *title;
} pl_groups_t;

typedef struct {
  const char **color;             // One per sample,
  int         *shape;             // likewise.
  const char **pal;               // By level; NULL without categories.
  int          n_legend;
  const char **legend, **legend_color;
  int         *legend_shape;
  int          one_color;         // The user gave one, without groups.
} pl_look_t;
// `stored`: the result's own, for no `groups`, or NULL. Returns 0, or the error.
int             pl_groups(const mi_node *stored, const char *const *labels, int n, const mi_node *groups, const mi_node *data, pl_groups_t *g, mi_formula_err_t *err);
void            pl_used(pl_groups_t *g, const int *rows, int n);
void            pl_categories(const mi_node *v, const char *what, pl_groups_t *g);
// Numbers as groups too, as sorted_factor() has them.
void            pl_as_categories(pl_groups_t *g);
// Colours and symbols of the points, and of the legend (ord_plot_look()).
void            pl_look(const pl_groups_t *g, int n, const mi_node *col, const mi_node *pch, const fig_dev_t *d, pl_look_t *l);
// k colours: the user's `col` recycled, or the palette's.
const char    **pl_colors(const mi_node *col, int k);
// A legend of points or lines in a chart, on `side` (pl_legend_arg()).
void            pl_legend(fig_chart_t *c, int side, const char *const *labels, int n, const char *const *color, const char *title);


//======================================================
// A split result (plot_split.c).
//======================================================
typedef struct {
  const mi_node      *info, *fits, *reason, *size;
  int                 n, all;       // Levels; samples there were.
  const int          *tested;
  const char        **sample_of;    // Each sample's level, or NULL.
  const char *const  *labels;       // Their names, or NULL.
  fig_levels_t        lv;           // Without `ok` and `why`.
  char               *shown;        // By level.
} pl_split_t;
void            pl_split_read(const mi_node *x, const mi_node *args, pl_split_t *s);
// ... which of its n levels, by the arguments `panels` and `max_panels`: *n_shown of *of.
const int      *pl_panels(const mi_node *args, const char *const *names, int n, const char *by, int *n_shown, int *of);
// The user's `shared_axes`, or else `dflt`: which of them are shared.
void            pl_shared_axes(const mi_node *args, const char *dflt, fig_levels_t *lv);
// attr(x, "fits")[[level]], and as split_fit() gives it: with the p-values that the
// split result has for it. NULL for a level without one.
const mi_node  *pl_split_own(const pl_split_t *s, int level);
const mi_node  *pl_split_fit(const mi_node *x, const pl_split_t *s, int level);
const char     *pl_split_why(const pl_split_t *s, int level);
const char     *pl_split_title(const char *title, const pl_split_t *s);
// Each sample of a level's result among all of them, in its own order.
int            *pl_split_rows(const pl_split_t *s, int level, const char *const *own, int n);
// The groups, given for every sample there was, or else for those that the
// analysis used.
void            pl_split_groups(const pl_split_t *s, const mi_node *groups, const mi_node *data, pl_groups_t *g);
int             pl_union(const mi_node *const *own, int n, const mi_node *orders, const char ***out);   // panel_union()


//======================================================
// The plots by kind of result (call_plot.c).
//======================================================
// What the maker of a chart is told, beside its result.
typedef struct {
  const mi_node    *args;           // The user's,
  const fig_args_t *a;              // ... and the graphical ones among them.
  const fig_dev_t  *d;
  const char       *type, *kind;    // The plot, and the kind of result whose it is.
  int               in_panel;       // plot_in_panel(): of a split result,
  int               one;            // panel_is_one(): one panel of several.
  int               alone;          // The only level that is drawn.
  int               several;        // Of the levels to show.
  const pl_groups_t *groups;        // This level's samples' groups (split_group_args()).
  // What every panel has, once each has said what it has (panel_keys(),
  // panel_places(), panel_least()); before that NULL and infinite.
  mi_node          *keys, *places;
  double            least;
  mi_node          *own_keys, *own_places;
  double            own_least;
  double            n_samples;      // Of the level.
  const char       *skip;           // Why this level has nothing to draw here.
  const char       *covariate;      // That every panel of a model draws (split_covariate()), or NULL.
} pl_ctx_t;
typedef void (*pl_make_t)(const mi_node *x, pl_ctx_t *k, fig_chart_t *c);
typedef mi_node *(*pl_draw_t)(const mi_node *x, const char *type, const mi_node *args, const mi_node *device);

// The levels `lev` that this panel has: those of every panel, *m of them.
const char *const *pl_keys(pl_ctx_t *k, const char *const *lev, int n, int *m);
const char *const *pl_places(pl_ctx_t *k, const char *const *lev, int n, int *m);
double          pl_least(pl_ctx_t *k, double v);

typedef struct {
  const char *kinds, *types;        // Words.
  pl_make_t   make;                 // A chart; or else
  pl_draw_t   draw;                 // a figure in a way of its own.
} pl_plot_t;
extern const pl_plot_t PLOTS_DA[], PLOTS_SCATTER[], PLOTS_FITTED[], PLOTS_ALPHA[], PLOTS_CURVE[], PLOTS_BOX[], PLOTS_BAR[], PLOTS_TABLE[], PLOTS_DOT[], PLOTS_HEAT[], PLOTS_PHYLO[], PLOTS_NET[], PLOTS_SETS[], PLOTS_CODA[];
// A figure of one chart, drawn as the one panel of a split result is: `title` is
// added to the chart's (", Split by site"), and the notes to its caption.
mi_node        *pl_plain(const fig_chart_t *c, const fig_args_t *a, fig_dev_t *d, const char *title, const char *p_note, const char *note);
// The levels drawn as the groups of one plot (plot_split_merged()): its title's end
// and its note; at most `most` levels where the user doesn't say.
// pl_split_read(), with `most` levels at the most where the user doesn't say.
void            pl_split_rows_read(const mi_node *x, const mi_node *args, int most, pl_split_t *s);
const char     *pl_merged_note(const mi_node *x, const mi_node *args, pl_split_t *s, int most);
mi_node        *pl_figure(const mi_node *x, const char *kind, const char *type, const mi_node *args, const mi_node *device, pl_make_t make);
// split_covariate(): the coefficient of a model that every panel draws; by level,
// why one has none, or NULL. (plot_da.c)
const char     *pl_split_covariate(const mi_node *x, const pl_split_t *s, const mi_node *args, const char **skip);
// split_args_mieco_neutral_model(): the group that every panel shows, likewise.
// (plot_scatter.c, as the next two)
const char     *pl_split_group(const mi_node *x, const pl_split_t *s, const mi_node *args, const char **skip);
const char     *pl_ranked_by(const mi_node *x, const pl_ctx_t *k);   // co_rank_text()
void            pl_core_check(const mi_node *x, const mi_node *args);
// "Welch t-test", for a method's id (plot_da.c); "Principal Component Analysis",
// or NULL without one (plot_ord.c).
const char     *pl_da_method(const char *id);
const char     *pl_covariate(const mi_node *x, const mi_node *given);   // The coefficient of a model to draw. (plot_da.c)
const char     *pl_lfc_label(const mi_node *x);                  // "Log2 fold change" (plot_da.c)
const char     *pl_sign_color(double v);                         // Red for a positive one, blue for a negative (network_sign_col())
// species_accumulation(): its texts; what every plot of it needs; and `group`, among
// the levels, from 0. Bars with ends across, from lo to hi. (plot_curve.c)
void            pl_accumulation_text(const mi_node *x, fig_chart_t *c);
void            pl_accumulation_check(const mi_node *x, const pl_ctx_t *k);
int             pl_accumulation_group(const mi_node *args, const char *const *lev, int n);
// Boxes (plot_box.c): K of them, at 1 to K or `at`, `wex` wide, by the code of each
// value (from 0; -1: none). `under` as fig_add()'s.
typedef struct {
  const double *at;
  const char  **fill, **border;     // By box; `fill` or one of it NULL: none.
  double        wex, width;
  const char   *dash;               // Of all its lines; NULL: solid, but for the whiskers.
  int           n_shapes, n_sizes;  // Of values outside the whiskers, recycled over the boxes;
  const int    *shape;              // NULL: they aren't drawn.
  const double *size;
} pl_boxes_t;
void            pl_boxes(fig_chart_t *c, int under, const double *y, const int *code, int n, int K, const pl_boxes_t *o);
// x places for the n values y in K boxes, spread by the golden ratio in order of value.
void            pl_spread(const double *y, const int *box, int n, int K, double *x);
void            pl_box_style(const pl_ctx_t *k, int K, const char *fill, double wex, pl_boxes_t *o);
// alpha_plot_box(): the values y of the groups g, whose levels are `lev`, with
// brackets for pairs of p <= p_max, or letters. (One pair whose second group is
// NULL: against all others.) *places: the groups along the axis.
typedef struct { int n; const char **group1, **group2; const double *p; } pl_pairs_t;
typedef struct { const char *title, *label, *sub; double p_max; int letters, points; } pl_box_t;
int             pl_box(pl_ctx_t *k, fig_chart_t *c, const double *y, const char *const *g, int n, const char *const *lev, int n_lev, const pl_pairs_t *pairs,
                       const pl_box_t *o, const char *const **places, int *n_places);
// Bars (plot_bar.c): K of them, each of n parts one on another, 1 wide and 0.2 apart;
// the limits, the axis of names, and the bars. In a panel, a place for the bars of every
// panel.
typedef struct {
  const double      *v;             // n x K
  int                n, K;
  const char *const *names;         // Of the bars, or NULL.
  const char *const *color;         // Of the parts; of the bars, where n is 1. (Recycled; the user's `col` comes first.)
  int                n_color;
  const char        *border;        // NULL: none
  int                fitted;        // Their names as fig_axis_names() has them, `las` across or along; else barplot()'s own.
  int                las;
  double             size;          // Of the names; 0: the axis's.
  int                horiz;
  int                own_places;    // In a panel, these bars alone, with names or (names NULL) none.
} pl_bars_t;
void            pl_bars(pl_ctx_t *k, fig_chart_t *c, const pl_bars_t *b);
// The features of indicator_species() to draw, grouped by combination: their rows, how
// many, each one's combination, and those; and the chart's texts.
int            *pl_indicators(const mi_node *x, const mi_node *args, fig_chart_t *c, int *K, const char ***combination, const char ***set, int *n_set);
// "Similarity: Ruzicka; ..." of stochasticity_ratio(). A partition of beta diversity by its
// index: that, its name, its two components' names, and those of their columns; or NULL.
const char     *pl_similarity(const mi_node *x);
MI_NORET void   pl_rmt_nothing(const mi_node *x);                // assoc_rmt() without a cutoff that was tested
const char *const *pl_partition(const char *index);
const char     *pl_varpart_how(const mi_node *x);                // "db-RDA"
// The letters of k groups by n pairs that differ (1), don't (0), or have no value
// (NA): groups that share one don't differ. (call_letters.c)
const char    **mi_pair_letters(const char *const *g1, const char *const *g2, const int *differs, int n, const char *const *groups, int k);
// Parts of a page divided into regions of different sizes (plot_heat.c): margins as they are
// given, without titles; a text in one of them, `line` lines out (mtext(cex = )); names of
// the rows 1 to n at the left, `off` lines from the plot.
void            pl_own_margins(fig_chart_t *c, double mai[4]);
void            pl_margin_text(fig_chart_t *c, const char *s, int side, double line, double size);
void            pl_row_names(fig_chart_t *c, const char *const *label, const int *font, int n, double size, double off);
// The legend of a page of several plots, in its outer margin, which is made to hold it (0 for
// none), and drawing it once they are. (plot_fitted.c)
int             pl_page_legend(fig_grid_t *g, int side, const char *const *labels, int n, const char *const *color, const int *shape, const char *const *dash, fig_legend_t *l);
void            pl_outer_legend(fig_grid_t *g, const fig_legend_t *l);
// A curve from the first to the last of three points, drawn towards the second: n points of it. (plot_net.c)
void            pl_curve_between(const double *px, const double *py, int n, double *x, double *y);
// The points and lines of plot(type = "b"), with the user's colour, width and dashes.
void            pl_points_joined(fig_chart_t *c, const pl_ctx_t *k, const double *x, const double *y, int n, fig_style_t s);
void            pl_error_bars(fig_chart_t *c, const char *role, const double *x, const double *lo, const double *hi, int n, const char *color);
const char     *pl_ord_method(const char *id);
void            plot_ord_curve(const mi_node *x, pl_ctx_t *k, fig_chart_t *c);   // plot_curve() of an ordination

#endif

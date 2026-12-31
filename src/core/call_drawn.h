// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the functions that make a table and draw it share (plans/core_plots.md,
// "Functions that draw what they compute"): plot_frequency() (call_decontam.c),
// plot_ternary() (call_ternary.c), coda_dendrogram() (call_dendrogram.c),
// plot_composition() (call_composition.c) and plot_abundance() (call_abundance.c).
//
// Such a function returns what R's returns, with an attribute more, `.figure`: a list of
//   x     what is drawn: the table itself, or an object that only the drawing knows
//   type  its plot
//   args  the arguments of the plot: the function's own and those in `...`
// The binding takes it off, and gives it to `.plot` with its device. So nothing here
// knows of one, and a colour that is the device's own is missing (NULL).

#ifndef MIECO_CALL_DRAWN_H
#define MIECO_CALL_DRAWN_H

#include "assoc.h"
#include "call_tables.h"
#include "plot.h"

// `value`, the result, with its figure. `x`: a node of its own, whose kind becomes `kind`.
mi_node       *dw_figure(mi_node *value, mi_node *x, const char *kind, const char *type, const mi_node *args);
// The arguments of the plot: those of the frame that `names` ("legend key") has, then
// those in `...`.
mi_node       *dw_args(const mi_frame_t *f, const char *names);
const mi_node *dw_dot(const mi_frame_t *f, const char *name);        // One of `...`, or NULL.

// `col`, as colours that the core reads: a binding whose names of colours aren't the
// core's gives them as the attribute `.colors`. NULL for none; an error for what is no
// vector.
const mi_node *dw_colors(const mi_frame_t *f);

// validate_counts(), validate_margin() and the checks of values that these functions have.
void           dw_table(mi_frame_t *f, int cpus);
double         dw_count(const mi_frame_t *f, const char *name);      // plot_count()
int            dw_legend(const mi_frame_t *f);                       // plot_legend_pos()
// The samples and their rows of `data` (an error for a `data` that is no table); and
// draw_groups(): their groups, of `groups`. `as`: numbers are categories too (cb_groups()).
// Returns 0 without `groups`.
void           dw_samples(const mi_frame_t *f, mi_samples_of_t *s);
int            dw_groups(const mi_frame_t *f, const mi_samples_of_t *s, int as, pl_groups_t *g, const mi_node **values);
// name_list() of the m samples `at` (from 0).
const char    *dw_whose(const mi_samples_of_t *s, const int *at, int m);
// "Left out 2 samples whose <what> all zero: ...", of the samples that `keep` doesn't mark.
void           dw_left_out(const mi_samples_of_t *s, const char *keep, const char *what);
const char    *dw_by(const mi_frame_t *f);                           // plot_by(): " by site", or ""

//======================================================
// What plot_composition() and plot_abundance() share.
//======================================================
int            dw_side(const mi_frame_t *f);                         // cb_legend(): `legend`, "right" or "bottom" alone.
double         dw_at_least_one(const mi_frame_t *f, const char *name);   // A plot_count() of at least 1.
void           dw_split_only(const mi_frame_t *f);                   // The error for `panels` and the like, without `split`.
// panel_choice(): the levels of a split that `panels` and `max_panels`, of `...`, choose: *n of *of.
const int     *dw_panels(const mi_frame_t *f, const mi_split_samples_t *sp, int *n, int *of);
// comp_bar_means(): the samples with counts (`keep`, m of them, from 0; the others in a
// warning), and each feature's mean proportion in them.
typedef struct { int *keep, m; double *means; } dw_means_t;
void           dw_means(const mi_frame_t *f, const mi_samples_of_t *s, dw_means_t *o);
// comp_bar_segments(): of the m samples `at`.
void           dw_segments(const mi_frame_t *f, int *seg, int n_seg, int other, int *at, int m, int *row, int n_rows, double pc, double *prop, double *clr);
// The distances among the m samples `at` (from 0) of a `dist`; and the order (from 1) that the
// linkage method or "pcoa" gives m of them, with its tree when `merge` isn't NULL.
double        *dw_distances(const mi_node *d, const int *at, int m);
int           *dw_order(const double *d, int m, const char *clust, int cpus, int *merge, double *height);
// The features' names, those of a table without any numbered.
const char *const *dw_features(const mi_frame_t *f);
// cb_feature_groups(): each feature's group, from 0, "Unassigned" for a missing one; the groups by
// a factor's levels, or as they come.
typedef struct { int n, *of; const char **name; } dw_grouping_t;
void           dw_feature_groups(const mi_frame_t *f, const mi_node *groups, dw_grouping_t *g);
// Stable: `at` (m of them) by code, `code[at[k]]`.
void           dw_by_code(int *at, int m, const int *code, int n_codes);

#endif

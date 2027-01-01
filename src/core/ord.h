// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What the ordinations by name share (plans/core_call.md, "Family B3, as
// built"): call_ord.c, call_ord_model.c, call_ord_pairs.c; and what the tests
// by permutation do. Ported from mieco's own R code (MIT, the owner's), whose
// functions are named here.

#ifndef MIECO_ORD_H
#define MIECO_ORD_H

#include "frame_data.h"

//======================================================
// Results (ord_result(), R/ord_utils.r).
//======================================================

// Numbers as they are (NA stays NA), with names or NULL; an n x p matrix whose
// dimnames are set, even to two NULLs, as `dimnames<-` leaves them; and
// "<prefix>1", "<prefix>2", ..., NULL for none.
mi_node *mi_numbers(const double *x, int n, const mi_node *names);
mi_node *mi_named_matrix(const double *x, int n, int p, const mi_node *rows, const mi_node *cols);
mi_node *mi_axis_names(const char *prefix, int k);

// An ordination: n samples by k axes, with `method`, `eig` and `prop` (NULL:
// unknown). mi_set() then adds what else it has, and mi_ord_end() its class and
// record: `from`, the title of what it was made from, or NULL; `norm`, what it
// did to the counts, or NULL.
mi_node *mi_ord_new(const char *method, const double *x, int n, int k, const mi_node *rows, const mi_node *cols,
                    const double *eig, const double *prop);
void     mi_ord_end(const mi_frame_t *f, mi_node *x, const char *from, const char *norm);
// The same of a result with other kinds than "ord" too (they end with NULL).
void     mi_ord_end_as(const mi_frame_t *f, mi_node *x, const char *const *kind, const char *from, const char *norm);

// mieco_title(): the title of a mieco result, unless it is a default one.
const char *mi_own_title(const mi_node *x);

// The warning that `m` of the `k` axes asked for have any variation.
void mi_axes_warning(int m, int k);
// ord_keep(): which of the k eigenvalues are positive, with that warning.
// Returns how many.
int  mi_ord_keep(const double *eig, int k, char *keep);
void mi_keep_columns(double *x, int n, const char *keep, int k);   // in place
void mi_ord_flip(double *x, int n, int k);                         // ord_flip()

//======================================================
// Arguments.
//======================================================

// ord_arg(): the number (or `whole` number) that argument `name` must be,
// from lo to hi, or an error, `msg`. mi_ord_axes(): `n_axes`.
double mi_ord_arg(const mi_frame_t *f, const char *name, const char *msg, int whole, double lo, double hi);
int    mi_ord_axes(const mi_frame_t *f);
void   mi_only_with_split(const mi_frame_t *f);                    // `p_adjust`

// The coordinates that a matrix or a data frame of numbers holds, n x k by
// column (0 for a table that has none), with the columns' names ("Dim2" for one
// without) and the rows' or NULL.
typedef struct { int n, k; const double *x; const mi_node *rows; const char **cols; } mi_coords_t;
int    mi_coords_read(const mi_node *x, mi_coords_t *c);
// envfit_ord() (R/envfit.r): the coordinates of `ord` on the frame's `axes`, k of
// them with their names; `keep`: which rows have no missing value.
typedef struct { mi_coords_t c; int k; double *x; const char **names; char *keep; } mi_axes_t;
void   mi_axes_read(const mi_frame_t *f, const mi_node *ord, mi_axes_t *a);
double *mi_centred(const double *x, int n, int k);                 // Each column less its mean.

// The count table's samples (n) and features (p), and their names, or NULL;
// and the error of samples without observations: rows `empty` (n flags).
typedef struct { int n, p; const mi_node *samples, *features; } mi_dims_t;
void     mi_dims_read(const mi_frame_t *f, mi_dims_t *d);
void     mi_check_table(mi_frame_t *f, mi_dims_t *d);              // ... with the table's own arguments checked.
// The place of each of its samples among those of an ordination that `keep`
// (NULL: all) marks, or -1; an error where they don't match (match_rows()).
int     *mi_sample_map(const mi_coords_t *c, const char *keep, const mi_dims_t *d);
MI_NORET void mi_empty_samples(const int *empty, const mi_dims_t *d, const char *what);
void     mi_check_one_sample(const mi_frame_t *f, const mi_dims_t *d, const char *what);

// Distances, and the names of their samples as a node, or NULL.
const mi_node *mi_dist_labels(const mi_distances_t *d);
// The PCoA of argument `arg`, distances: what mi_ord_axes() asks for, at most.
typedef struct { int n, m; double *points, *eig, trace, constant; const mi_node *labels; } mi_pcoa_t;
void     mi_pcoa_read(const mi_frame_t *f, const char *arg, int k, int correction, mi_pcoa_t *out);

// smacof_solve() (R/nmds.r) of n samples' distances in k dimensions, from `init` (n x k)
// or, NULL, their PCoA, and `starts` random ones: the best into `points`.
typedef struct {
  int           starts, maxit, seed, cpus, metric, primary, relax;
  double        tol;
  const double *init;
  double       *points, stress;
  int           converged, iters, best, n_best;
} mi_smacof_t;
void     mi_smacof(const double *dm, int n, int k, mi_smacof_t *s);
// x (n numbers from 0) in whole steps of 2^-bits of the largest, to y, which may be x.
void     mi_in_steps(const double *x, size_t n, int bits, double *y);

//======================================================
// Tests by permutation (R/mieco_test.r, R/design.r), for a test of an
// ordination: short for what dist_tests.h has.
//======================================================
typedef struct { int n; const int *perms; const int *strata; } mi_perms_t;

// perm_matrix(): `permutations`, for n samples; and strata_codes(), of the
// values `strata` or NULL, in either order into a *p of zeros. *ps gets the
// source of the permutations.
void mi_perms_read(const mi_frame_t *f, int n, mi_perms_t *p);
void mi_perms_strata(mi_perms_t *p, const mi_node *strata);
void mi_perms_source(const mi_frame_t *f, const mi_perms_t *p, int n, perm_source_t *ps);

// perm_p() of one statistic, of which larger is more extreme.
double mi_perm_p(double stat, const double *perm, int n);

// new_mieco_test(): `more` are the method's own fields, a list with names.
typedef struct {
  const char   *kind, *title, *from, *stat_name;
  double        stat;
  int           n_perm, n_samples;
  const double *perm;
  const char   *permutation;
  mi_node      *more;
} mi_perm_test_t;
mi_node *mi_test_new(const mi_frame_t *f, const mi_perm_test_t *t);

//======================================================
// Results as tables, for `split`: as.data.frame(fit, part = part)
// (R/as_data_frame.r) of an ordination, a test, coinertia() and ord_biplot(),
// or NULL when it has no such part.
//======================================================
const mi_node *mi_result_table(const mi_node *fit, const char *part);
const mi_node *mi_source_table(const mi_node *x, const char *part);   // (call_source.c)
const mi_node *mi_forest_table(const mi_node *x, const char *part);   // (call_forest.c)
// id_frame(): a matrix as a data frame, its rows' names (or numbers) first, as the column `id`.
mi_node       *mi_id_frame(const mi_node *m, const char *id);
const mi_node *mi_dysbiosis_table(const mi_node *fit);   // (call_longitudinal.c)

#endif

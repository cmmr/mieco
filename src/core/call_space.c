// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Where the samples are, by name (plans/core_remaining.md): geo_dist(), dbmem()
// and moran_i(). Ported from mieco's own R code (MIT, the owner's), R/geo_dist.r,
// R/dbmem.r and R/moran_i.r, whose functions are named here. The numbers are
// geo_dist.c's, dbmem.c's, moran_i.c's and coord_dist()'s (mantel.c).

#include "assoc.h"
#include "call.h"
#include "dbmem.h"
#include "dist.h"
#include "geo_dist.h"
#include "mantel.h"
#include "moran_i.h"
#include "ord.h"
#include "stats.h"

static const mi_node *dim_of (const mi_node *x) { return mi_node_attr(x, "dim"); }
static int is_matrix (const mi_node *x) { return dim_of(x) && dim_of(x)->n == 2; }

// `space` names columns: character, and no matrix.
static int is_names (const mi_node *x) { return x->type == MI_T_STRING && !dim_of(x); }

// data[names], a column each, or an error that names those it lacks.
static mi_node *columns_of (const mi_node *data, const mi_node *names, const char *const **rows) {
  mi_data_t        d;
  mi_formula_err_t err;
  mi_names_t       lost = { NULL, 0, 0 };
  int              na   = 0;
  if (!mi_is_table(data)) mi_input_error("data", NULL, "`data` must be a data.frame.");
  if (mi_data_read(data, &d, &err)) mi_formula_raise(&err);
  const char **own = (const char **) mi_alloc(names->n + 2, sizeof(char *));
  for (size_t k = 0; k < names->n; k++) {
    own[k] = names->v.s[k];
    if (!own[k] || !mi_data_column(d.node, own[k])) { mi_names_add(&lost, own[k] ? own[k] : "NA"); na |= !own[k]; }
  }
  if (lost.n || na) mi_input_error("space", NULL, "`space` names columns that are not in `data`: %s", mi_name_list(lost.s, lost.n));
  mi_node *df = mi_df_new(d.n);
  own = (const char **) mi_make_unique(own, (int) names->n);   // (As `[` has them, of a column named twice.)
  for (size_t k = 0; k < names->n; k++) mi_df_add(df, own[k], (mi_node *) mi_data_column(d.node, names->v.s[k]));
  *rows = d.rows;
  return df;
}

// The columns of `x`, a data frame or a matrix, as n x p numbers, with the rows'
// names or NULL. Returns 0 when one has no numbers (or there is none).
typedef struct { int n, p; const double *x; const char *const *rows; const char *const *cols; } coords_t;

static int read_coords (const mi_node *x, coords_t *c) {
  memset(c, 0, sizeof(*c));
  if (is_matrix(x)) {
    const mi_node *dn = mi_node_attr(x, "dimnames"), *rows = dn ? dn->v.list[0] : NULL, *cols = dn ? dn->v.list[1] : NULL;
    c->n = mi_int_of(dim_of(x), 0);
    c->p = mi_int_of(dim_of(x), 1);
    if (!IS_NULL(rows)) c->rows = mi_labels(rows);
    if (!IS_NULL(cols)) c->cols = mi_labels(cols);
    if (!mi_is_numeric(x)) return 0;
    c->x = mi_doubles(x);
    return 1;
  }
  mi_data_t        d;
  mi_formula_err_t err;
  if (mi_data_read(x, &d, &err)) mi_formula_raise(&err); // # nocov: a data frame can be read
  const mi_node *names = mi_node_attr(d.node, "names");
  c->n    = d.n;
  c->p    = (int) d.node->n;
  c->rows = d.rows;
  c->cols = names ? names->v.s : NULL;
  double *v = dt_doubles((size_t) c->n * (size_t) c->p);
  for (int j = 0; j < c->p; j++) {
    const mi_node *col = d.node->v.list[j];
    if (!mi_is_numeric(col) || dim_of(col) || col->n != (size_t) c->n) return 0;
    if (c->n) memcpy(v + (size_t) j * (size_t) c->n, mi_doubles(col), (size_t) c->n * sizeof(double));
  }
  c->x = v;
  return 1;
}


//======================================================
// geo_dist()
//======================================================

// geo_choice(): the one of two words that the argument begins.
static int one_of_two (const mi_frame_t *f, const char *arg, const char *a, const char *b) {
  int k = dt_pmatch(mi_frame_value(f, arg), mi_text("%s %s", a, b));
  if (k < 0) mi_input_error(arg, NULL, "`%s` must be \"%s\" or \"%s\".", arg, a, b);
  return k;
}

// What a column's name says it holds: 'x', 'y', or 0. Its letters in lower case.
static int axis_of (const char *name) {
  char *s = (char *) mi_text("%s", name ? name : ""), *o = s;
  for (const char *c = s; *c; c++) {
    char l = *c >= 'A' && *c <= 'Z' ? (char) (*c - 'A' + 'a') : *c;
    if (l >= 'a' && l <= 'z') *o++ = l;
  }
  *o = 0;
  return strncmp(s, "lat", 3) == 0 || strcmp(s, "y") == 0 ? 'y'
    : strncmp(s, "lon", 3) == 0 || strncmp(s, "lng", 3) == 0 || strcmp(s, "x") == 0 ? 'x' : 0;
}

// na_drop_warning() (R/design.r), of the sites that `miss` marks.
static void warn_dropped (const char *miss, int n, const char *const *labels, const char *where, mi_node *columns) {
  int          m = 0, *at = mi_int_alloc((size_t) n);
  const char **who = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) if (miss[i]) { at[m] = i + 1; who[m++] = labels ? labels[i] : mi_text("%d", i + 1); }
  mi_condition_t c = { mi_text("%d sample%s with a missing value (NA) in %s %s left out: %s. %d sample%s remain%s.", m, m > 1 ? "s" : "", where,
                               m > 1 ? "were" : "was", mi_name_list(who, m), n - m, n - m != 1 ? "s" : "", n - m == 1 ? "s" : ""),
                       "mieco_na_dropped", NULL, labels ? mi_strings(who, m) : mi_ints(at, m), columns, m, n - m };
  mi_warn(&c);
}

// geo_coords(): the sites' longitudes and latitudes, and their names or NULL.
typedef struct { int n; double *lon, *lat; const char **labels; } sites_t;

static void read_sites (const mi_frame_t *f, sites_t *s) {

  const mi_node     *space = mi_frame_value(f, "space"), *data = mi_frame_value(f, "data");
  const char *const *rows  = NULL;
  int                by_name = 0;
  coords_t           c;
  if (mi_node_inherits(space, "dist"))
    mi_input_error("space", NULL, "`space` is already distances (a dist object). geo_dist() takes longitudes and latitudes.");
  if (mi_is_numeric(space) && !dim_of(space) && mi_is_numeric(data) && !dim_of(data))
    mi_input_error("space", NULL, "Give longitudes and latitudes as one table: geo_dist(cbind(lon, lat)). The second argument of geo_dist() is `data`.");
  if (is_names(space)) {
    if (space->n != 2 || mi_any_missing(space)) mi_input_error("space", NULL, "`space` must name two columns of `data`: longitude, then latitude.");
    if (IS_NULL(data)) mi_input_error("space", NULL, "`space` names columns, but `data` is not given.");
    space   = columns_of(data, space, &rows);
    by_name = 1;
  }
  else if (!mi_is_table(space))
    mi_input_error("space", NULL, "`space` must be longitudes and latitudes: a data frame or matrix of two columns, or two column names of `data`.");
  int numeric = read_coords(space, &c);
  if (by_name) c.rows = rows;
  if (c.p != 2) mi_input_error("space", NULL, "`space` must have two columns, longitude then latitude, not %d.", c.p);

  // Column names that put latitude first.
  if (c.cols && (axis_of(c.cols[0]) == 'y' || axis_of(c.cols[1]) == 'x'))
    mi_input_error("space", NULL, "geo_dist() takes longitude first, then latitude, but `space`'s columns are %s, latitude first. Swap them: %s.", mi_name_list(c.cols, 2),
                   by_name ? mi_text("space = c('%s', '%s')", c.cols[1], c.cols[0]) : "space[, 2:1]");
  if (!numeric) mi_input_error("space", NULL, "Longitudes and latitudes (`space`) must be numeric.");

  int           n   = c.n, m = 0;
  const double *lon = c.x, *lat = c.x + n;
  char         *miss = (char *) mi_alloc((size_t) n + 1, 1);
  for (int i = 0; i < 2 * n; i++) if (!mi_isfinite(c.x[i]) && !mi_isnan(c.x[i])) mi_input_error("space", NULL, "Longitudes and latitudes (`space`) must be finite.");
  for (int i = 0; i < n; i++) m += miss[i] = mi_isnan(lon[i]) || mi_isnan(lat[i]);

  // Missing coordinates: the site is left out.
  if (m && m == n) {
    mi_condition_t all = { "Every site has a missing longitude or latitude (`space`).", "mieco_na_error", "space", NULL, NULL, 0, 0 };
    mi_raise(&all);
  }
  if (m) warn_dropped(miss, n, c.rows, by_name ? mi_text("`data` columns %s", mi_name_list(c.cols, 2)) : "`space`", by_name ? mi_strings(c.cols, 2) : mi_string("space"));
  s->n      = 0;
  s->lon    = dt_doubles((size_t) n);
  s->lat    = dt_doubles((size_t) n);
  s->labels = c.rows ? (const char **) mi_alloc((size_t) n + 1, sizeof(char *)) : NULL;
  for (int i = 0; i < n; i++) if (!miss[i]) {
    s->lon[s->n] = lon[i];
    s->lat[s->n] = lat[i];
    if (c.rows) s->labels[s->n] = c.rows[i];
    s->n++;
  }

  // Ranges.
  int far = 0, polar = 0, wide = 0, west = 0;
  for (int i = 0; i < s->n; i++) {
    far   |= fabs(s->lon[i]) > 360 || fabs(s->lat[i]) > 360;
    polar += fabs(s->lat[i]) > 90;
    wide  |= fabs(s->lon[i]) > 90;
    west  += s->lon[i] < -180;
  }
  if (far)
    mi_input_error("space", NULL, "Longitudes and latitudes (`space`) must be in decimal degrees, but some are beyond 360. Projected coordinates (such as UTM, in metres) "
                   "need no great-circle distance: give them to dbmem(), moran_i() or mantel() as plane coordinates, or to stats::dist().");
  if (polar && !wide)
    mi_input_error("space", NULL, "Some latitudes (the second column of `space`) are outside [-90, 90], and every longitude is inside it: the columns look swapped. "
                   "geo_dist() takes longitude first, then latitude.");
  if (polar) mi_input_error("space", NULL, "Latitudes (the second column of `space`) must be within [-90, 90]; %d are not.", polar);
  if (west)  mi_input_error("space", NULL, "Longitudes (the first column of `space`) must be within [-180, 360]; %d are below -180.", west);
  if (s->n < 2) mi_input_error("space", NULL, "`space` must have at least 2 sites.");
}

static mi_node *run_geo_dist (const mi_node *args) {

  static const char *const KIND[] = { "dist", NULL };
  mi_frame_t f;
  sites_t    s;
  double     radius = 0;
  mi_frame_begin(&f, "geo_dist", args);
  mi_check_arg(&f, "cpus");
  int geodesic = one_of_two(&f, "method", "haversine", "geodesic"), metres = one_of_two(&f, "units", "km", "m");
  if (geodesic) {
    if (mi_given(&f, "radius")) mi_input_error("radius", NULL, "`radius` is for method = \"haversine\": the geodesic is on the WGS84 ellipsoid, whose size is fixed.");
  }
  else {
    if (!mi_one_number(mi_frame_value(&f, "radius"), &radius) || !mi_isfinite(radius) || !(radius > 0))
      mi_input_error("radius", NULL, "`radius` must be a positive number, in kilometres.");
    if (radius > 1e5)
      mi_input_error("radius", NULL, "`radius` is in kilometres, and %s km is more than any planet's: for a radius in metres, divide by 1000 (geosphere's 6378137 m is 6378.137).",
                     mi_format(radius));
  }
  if (IS_NULL(mi_frame_value(&f, "space")))
    mi_input_error("space", NULL, "`space` is required: longitudes and latitudes, as a table of two columns or two column names of `data`.");
  read_sites(&f, &s);

  double   per_unit = metres ? 1000 : 1;
  mi_node *d = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) s.n * (size_t) (s.n - 1) / 2);
  geo_dist(s.lon, s.lat, s.n, geodesic, geodesic ? 1000 / per_unit : radius * per_unit, f.cpus, d->v.d);
  mi_set(d, "Size",   mi_int(s.n));
  mi_set(d, "Labels", s.labels ? mi_strings(s.labels, s.n) : NULL);
  mi_set(d, "Diag",   mi_flag(0));
  mi_set(d, "Upper",  mi_flag(0));
  mi_set(d, "method", mi_string(geodesic ? "geodesic" : "haversine"));
  mi_set(d, "radius", geodesic ? NULL : mi_dbl(radius));
  mi_set(d, "units",  mi_string(metres ? "m" : "km"));
  mi_stamp_t stamp = { KIND, KIND, geodesic ? "Geodesic Distance" : "Haversine Distance", NULL, NULL, NULL };
  mi_stamp(&f, d, &stamp);
  return d;
}

static const mi_arg_t ARGS_GEO_DIST[] = {
  MI_ARG("space"), MI_ARG_NULL("data"), MI_ARG_STR("method", "haversine"), MI_ARG_DBL("radius", 6371.0088), MI_ARG_STR("units", "km"), MI_ARG_CPUS, MI_ARGS_END };


//======================================================
// `space` (moran_space(), moran_inverse()): weights, or
// distances, as a dist packs them, whose inverses are
// the weights.
//======================================================
enum { WEIGHTS, DISTANCES, COORDINATES };
typedef struct { int type, n; const char *const *labels; const double *w; } space_t;

// `distances`: they are wanted, not weights.
static void read_space (const mi_frame_t *f, int distances, space_t *s) {

  const mi_node     *x = mi_frame_value(f, "space"), *data = mi_frame_value(f, "data"), *dim = dim_of(x);
  const char *const *rows = NULL;
  int                by_name = is_names(x);
  coords_t           c;
  memset(s, 0, sizeof(*s));

  if (by_name) {
    if (IS_NULL(data)) mi_input_error("space", NULL, "`space` names columns, but `data` is not given.");
    x = columns_of(data, x, &rows);
  }
  else if (mi_node_inherits(x, "dist")) {
    dt_dist_t d;
    dt_dist(x, "space", &d);
    s->type = DISTANCES; s->n = d.n; s->labels = d.labels; s->w = d.dm;
  }
  else if (is_matrix(x) && mi_int_of(dim, 0) == mi_int_of(dim, 1)) {
    if (distances)
      mi_input_error("space", NULL, "`space` must be the samples' coordinates (a data frame, a matrix that isn't square, or the names of columns of `data`) or a dist object of "
                     "distances between them, not a square matrix of spatial weights. Give a square coordinate matrix as a data frame.");
    if (!mi_is_numeric(x) && x->type != MI_T_LOGICAL) mi_input_error("space", NULL, "A spatial weights matrix (`space`) must be numeric.");
    const mi_node *dn = mi_node_attr(x, "dimnames"), *rn = dn ? dn->v.list[0] : NULL, *cn = dn ? dn->v.list[1] : NULL;
    if (!IS_NULL(rn) && !IS_NULL(cn) && !mi_node_identical(rn, cn)) mi_input_error("space", NULL, "`space` has different row and column names.");
    size_t n = (size_t) mi_int_of(dim, 0);
    s->n = (int) n;
    s->w = mi_doubles(x);
    if (!s->w) {   // TRUE and FALSE.
      double *w = dt_doubles(n * n);
      for (size_t k = 0; k < n * n; k++) w[k] = x->v.i[k] == MI_NA_INT ? NAN : x->v.i[k];
      s->w = w;
    }
    for (size_t j = 0; j < n; j++) for (size_t i = 0; i < n; i++)
      if (i != j && (!mi_isfinite(s->w[i + j * n]) || s->w[i + j * n] < 0)) mi_input_error("space", NULL, "Spatial weights (`space`) must be finite and not negative.");
    s->labels = !IS_NULL(rn) ? mi_labels(rn) : !IS_NULL(cn) ? mi_labels(cn) : NULL;
    return;
  }
  else if (!mi_is_table(x))
    mi_input_error("space", NULL, "%s", distances
      ? "`space` must be coordinates (a data frame, or the names of columns of `data`) or a dist object of distances."
      : "`space` must be a matrix of spatial weights, a dist object of distances, or coordinates (a data frame, or the names of columns of `data`).");

  // Coordinates: Euclidean distances.
  if (!s->w) {
    int numeric = read_coords(x, &c);
    if (!numeric || !c.p) mi_input_error("space", NULL, "Coordinates (`space`) must be numeric columns.");
    size_t N = (size_t) c.n * (size_t) c.p;
    // (An exception to ?mieco_missing: a site left out changes its neighbours.)
    for (size_t k = 0; k < N; k++) if (mi_isnan(c.x[k])) {
      mi_condition_t na = { "Coordinates (`space`) have missing values (NA). Leaving a site out would change the weights of its neighbours, so it is not done: remove "
                            "those samples first.", "mieco_na_error", "space", NULL, NULL, 0, 0 };
      mi_raise(&na);
    }
    for (size_t k = 0; k < N; k++) if (!mi_isfinite(c.x[k])) mi_input_error("space", NULL, "Coordinates (`space`) must not contain NA, NaN, or infinite values.");
    size_t  m = (size_t) c.n * (size_t) (c.n > 0 ? c.n - 1 : 0) / 2;
    double *d = dt_doubles(m);
    coord_dist(c.n, c.p, c.x, d);
    for (size_t k = 0; k < m; k++) if (!mi_isfinite(d[k])) mi_input_error("space", NULL, "The distances between coordinates (`space`) are too large.");
    s->type = COORDINATES; s->n = c.n; s->labels = by_name ? rows : c.rows; s->w = d;
  }

  if (distances) return;
  size_t k = 0;
  for (int j = 0; j < s->n; j++) for (int i = j + 1; i < s->n; i++, k++) if (s->w[k] == 0) {
    const char *who[2] = { s->labels ? s->labels[j] : mi_text("%d", j + 1), s->labels ? s->labels[i] : mi_text("%d", i + 1) };
    mi_input_error("space", NULL, "`space` puts samples %s and %s at the same place, where the inverse-distance weight is infinite. Merge them, or give spatial weights as a matrix.",
                   mi_name_list(who, 1), mi_name_list(who + 1, 1));
  }
}

static mi_node *names_node (const char *const *labels, int n) { return labels ? mi_strings(labels, n) : NULL; }


//======================================================
// dbmem()
//======================================================
static mi_node *run_dbmem (const mi_node *args) {

  static const char *const KIND[] = { "dbmem", NULL }, *const BASE[] = { "matrix", "array", NULL }, *const PLOTS[] = { "bar", "map", NULL },
                    *const SIGN[] = { "positive", "negative", "non-zero", "" };
  mi_frame_t f;
  space_t    s;
  dbmem_t    r;
  double     threshold = MI_NA_REAL;
  mi_frame_begin(&f, "dbmem", args);
  mi_check_arg(&f, "cpus");
  int            code = dt_pmatch(mi_frame_value(&f, "autocor"), "positive negative non-null all");
  const mi_node *t    = mi_frame_value(&f, "threshold");
  if (code < 0) mi_input_error("autocor", NULL, "`autocor` must be \"positive\", \"negative\", \"non-null\", or \"all\".");
  if (IS_NULL(mi_frame_value(&f, "space"))) mi_input_error("space", NULL, "`space` is required: coordinates, or distances.");
  if (!IS_NULL(t) && (!mi_one_number(t, &threshold) || !mi_isfinite(threshold) || !(threshold > 0)))
    mi_input_error("threshold", NULL, "`threshold` must be a positive number, or NULL.");
  read_space(&f, 1, &s);
  if (s.n < 3) mi_input_error("space", NULL, "`space` must have at least 3 samples.");

  dbmem_maps(s.w, s.n, threshold, code, f.cpus, &r);
  if (r.n_pairs == 0) {
    if (r.mst == 0) mi_input_error(NULL, NULL, "Every sample of `space` is at the same place.");
    mi_input_error(NULL, NULL, "No two samples are within `threshold` (%s) of each other. The default, the longest edge of the minimum spanning tree, is %s.",
                   mi_format_to(r.threshold, 4), mi_format_to(r.mst, 4));
  }
  // (With the same allowance for rounding as the neighbours: dbmem.c.)
  if (r.threshold * (1 + 1e-6) < r.mst)
    mi_warning("`threshold` (%s) is below the longest edge of the minimum spanning tree (%s), so some samples aren't connected to the others through neighbours%s.",
               mi_format_to(r.threshold, 4), mi_format_to(r.mst, 4),
               r.islands > 0 ? mi_text(", and %d %s none", r.islands, r.islands == 1 ? "sample has" : "samples have") : "");
  if (!r.converged) mi_warning("The eigendecomposition did not converge; MEMs may be inexact."); // # nocov
  // (Only "positive" can keep none: the trace is negative, so there is always a negative one.)
  if (!r.k) mi_warning("No MEM has %s spatial autocorrelation.", SIGN[code]);

  mi_node *names = mi_axis_names("MEM", r.k), *out = mi_named_matrix(r.vectors, s.n, r.k, names_node(s.labels, s.n), names), *none = mi_node_new(mi_result_pool(), MI_T_STRING, 0);
  mi_node *values = dt_nums(r.values, (size_t) r.k), *moran = dt_nums(r.moran, (size_t) r.k);
  mi_set(values, "names", names ? names : none);
  mi_set(moran,  "names", names ? names : none);
  mi_set(out, "values",    values);
  mi_set(out, "moran_i",   moran);
  mi_set(out, "threshold", mi_dbl(r.threshold));
  mi_set(out, "method",    mi_string("dbmem"));
  mi_stamp_t stamp = { KIND, BASE, NULL, NULL, PLOTS, NULL };
  mi_stamp(&f, out, &stamp);
  return out;
}

static const mi_arg_t ARGS_DBMEM[] = {
  MI_ARG("space"), MI_ARG_NULL("data"), MI_ARG_NULL("threshold"), MI_ARG_STR("autocor", "positive"), MI_ARG_CPUS, MI_ARGS_END };


//======================================================
// moran_i()
//======================================================

// moran_values(): `x`, a number per sample, or the column of `data` it names.
static const double *read_values (const mi_frame_t *f, const space_t *s) {

  const mi_node   *x = mi_frame_value(f, "x"), *data = mi_frame_value(f, "data"), *v;
  mi_data_t        d;
  mi_formula_err_t err  = { 0 };
  int             *rows = NULL, m = 0, have = !IS_NULL(data);
  memset(&d, 0, sizeof(d));
  if (!mi_is_atomic(x) || dim_of(x))
    mi_input_error("x", NULL, "`x` must be a numeric vector with one value per sample%s.", have ? ", or the name of a column of `data`" : "");
  if (have) {
    if (!mi_is_table(data)) mi_input_error("data", NULL, "`data` must be a data.frame.");
    if (mi_data_read(data, &d, &err) || mi_match_rows(s->labels, s->n, d.rows, d.n, "`space`", "`data`", "row", &rows, &err)) mi_formula_raise(&err);
  }
  const char *name = have && x->type == MI_T_STRING && x->n == 1 && x->v.s[0] && mi_data_column(d.node, x->v.s[0]) ? x->v.s[0] : NULL;
  if (mi_per_sample(x, "x", &d, rows, s->labels, s->n, "`space`", &v, &err)) mi_formula_raise(&err);
  if (!mi_is_numeric(v)) {
    if (name) mi_input_error("x", NULL, "`data` column %s is not numeric.", mi_name_list(&name, 1));
    mi_input_error("x", NULL, "`x` must be numeric.");
  }

  // (An exception to ?mieco_missing: a site left out changes its neighbours.)
  int           n   = s->n, *at = mi_int_alloc((size_t) n);
  const double *y   = mi_doubles(v);
  const char  **who = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)), *what = name ? mi_text("`data` column %s", mi_name_list(&name, 1)) : "`x`";
  for (int i = 0; i < n; i++) if (mi_isnan(y[i])) { at[m] = i + 1; who[m++] = s->labels ? s->labels[i] : mi_text("%d", i + 1); }
  if (m) {
    const mi_node *names   = s->labels ? NULL : mi_node_attr(v, "names");
    mi_node       *samples = s->labels ? mi_strings(who, m) : mi_ints(at, m);
    if (names) { for (int k = 0; k < m; k++) at[k]--; mi_set(samples, "names", mi_take(names, at, m)); }
    mi_condition_t c = { mi_text("%s has missing values (NA) for %d sample%s: %s. Leaving a site out would change the weights of its neighbours, so it is not done: remove those "
      "samples from `space` and `x` first.", what, m, m > 1 ? "s" : "", mi_name_list(who, m)), "mieco_na_error", name ? "data" : "x", samples, mi_string(name ? name : "x"), 0, 0 };
    mi_raise(&c);
  }
  for (int i = 0; i < n; i++) if (!mi_isfinite(y[i])) mi_input_error("x", NULL, "%s must not contain NA, NaN, or infinite values.", what);
  return y;
}

// The standard deviation of a variance `lead` - ei^2, or NA for none.
static double sd_of (double lead, double ei) {
  double v = lead - ei * ei;
  return mi_isfinite(v) && v > 1e-10 * fabs(lead) ? sqrt(v) : MI_NA_REAL;
}

static double p_normal (double i, double expected, double sd, int alternative) {
  if (mi_isnan(sd) || mi_isnan(i)) return MI_NA_REAL;
  double z = (i - expected) / sd;
  return alternative == DT_GREATER ? mi_pnorm(z, 0, 1, 0, 0) : alternative == DT_LESS ? mi_pnorm(z, 0, 1, 1, 0) : 2 * mi_pnorm(-fabs(z), 0, 1, 1, 0);
}

static mi_node *run_moran_i (const mi_node *args) {

  static const char *const STYLES[] = { "row", "binary", "variance", "none" }, *const ALTERNATIVES[] = { "greater", "less", "two.sided" },
                    *const TYPES[]  = { "weights", "distances", "coordinates" };
  mi_frame_t f;
  space_t    s;
  dt_perm_t  pm;
  double     sums[3];
  mi_frame_begin(&f, "moran_i", args);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  int style = dt_choice(&f, "style", "row binary variance none"), alternative = dt_choice(&f, "alternative", "greater less two.sided");
  if (IS_NULL(mi_frame_value(&f, "space"))) mi_input_error("space", NULL, "`space` is required: spatial weights, distances, or coordinates.");
  if (IS_NULL(mi_frame_value(&f, "x")))     mi_input_error("x", NULL, "`x` is required: one value per sample, or a column name of `data`.");
  read_space(&f, 0, &s);
  if (s.n < 3) mi_input_error("space", NULL, "`space` must have at least 3 samples.");
  const double *x = read_values(&f, &s);
  dt_perm_matrix(&f, s.n, &pm);

  // moran_weights()
  int     n = s.n, same = 1;
  double *S = dt_doubles((size_t) n * (size_t) (n - 1) / 2);
  int     islands = moran_weights(s.w, n, s.type != WEIGHTS, style, S, sums);
  if (!(sums[0] > 0)) mi_input_error("space", NULL, "Every spatial weight (`space`) is 0.");
  if (islands)
    mi_warning("%d sample%s no neighbours (all their weights are 0), so %s nothing to the sums of Moran's I.", islands, islands == 1 ? " has" : "s have", islands == 1 ? "it adds" : "they add");

  // moran_stat()
  size_t  B  = (size_t) pm.n_perm + 1;
  double *z  = dt_doubles((size_t) n), *z2 = dt_doubles((size_t) n), *I = dt_doubles(B), mean = mi_mean(x, (size_t) n, 0);
  for (int i = 0; i < n; i++) { z[i] = x[i] - mean; z2[i] = z[i] * z[i]; same &= x[i] == x[0]; }
  double ss = mi_sum(z2, (size_t) n, 0), s0 = sums[0], s1 = sums[1], s2 = sums[2];
  if (same || !(ss > 0)) {
    mi_warning("`x` has the same value for every sample, so Moran's I is undefined.");
    for (size_t b = 0; b < B; b++) I[b] = MI_NA_REAL;
  }
  else {
    perm_source_t ps = dt_source(&pm, n, NULL, f.seed);
    moran_perm(n, S, z, &ps, pm.n_perm, f.cpus, I);
    for (size_t b = 0; b < B; b++) I[b] = n / s0 * I[b] / ss;
  }

  // moran_moments(): under normality, and under randomisation.
  double N = n, ei = -1 / (N - 1), nn = N * N, s02 = s0 * s0, m2 = ss / N, sd_rand = MI_NA_REAL,
         sd_norm = sd_of((nn * s1 - N * s2 + 3 * s02) / ((N - 1) * (N + 1) * s02), ei);
  if (n >= 4 && m2 > 0) {
    for (int i = 0; i < n; i++) z2[i] *= z2[i];
    double k = (mi_sum(z2, (size_t) n, 0) / N) / (m2 * m2), a = N * ((nn - 3 * N + 3) * s1 - N * s2 + 3 * s02), b = k * ((nn - N) * s1 - 2 * N * s2 + 6 * s02);
    sd_rand  = sd_of((a - b) / ((N - 1) * (N - 2) * (N - 3) * s02), ei);
  }

  mi_node *fields = mi_list(9,
    "expected",     mi_dbl(ei),
    "sd_norm",      mi_dbl(sd_norm),
    "p_value_norm", mi_dbl(p_normal(I[0], ei, sd_norm, alternative)),
    "sd_rand",      mi_dbl(sd_rand),
    "p_value_rand", mi_dbl(p_normal(I[0], ei, sd_rand, alternative)),
    "style",        mi_string(STYLES[style]),
    "alternative",  mi_string(ALTERNATIVES[alternative]),
    "n",            mi_int(n),
    "space_type",   mi_string(TYPES[s.type]));
  dt_test_t t = { "moran_i", "Moran's I", NULL, "I", I[0], dt_perm_p(I[0], I + 1, pm.n_perm, alternative, DT_TOL), dt_perm_z(I[0], I + 1, pm.n_perm),
                  pm.n_perm, n, I + 1, pm.n_perm, dt_how(&pm, NULL), NULL };
  return dt_result(&f, &t, fields);
}

static const mi_arg_t ARGS_MORAN_I[] = {
  MI_ARG("x"), MI_ARG("space"), MI_ARG_NULL("data"), MI_ARG_STR("style", "row"), MI_ARG_STR("alternative", "greater"), MI_ARG_INT("permutations", 999),
  MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_SPACE[] = {
  { "geo_dist", run_geo_dist, ARGS_GEO_DIST },
  { "dbmem",    run_dbmem,    ARGS_DBMEM },
  { "moran_i",  run_moran_i,  ARGS_MORAN_I },
  { NULL, NULL, NULL }
};

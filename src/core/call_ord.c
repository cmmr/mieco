// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The ordinations without a model by name (plans/core_call.md): pca(), pcoa(),
// nmds(), mds(), ca(), dca(), dpcoa(), and ord_biplot(); and what all
// ordinations and tests by permutation share (ord.h). Ported from mieco's own R
// code (MIT, the owner's), whose functions are named at each part. The numbers
// are the kernels'.

#include "ord.h"
#include "result_table.h"
#include "dist_tests.h"
#include "call.h"
#include "linalg.h"
#include "stats.h"
#include "select.h"
#include "pca.h"
#include "pcoa.h"
#include "nmds.h"
#include "cca.h"
#include "dbrda.h"
#include "dca.h"
#include "dpcoa.h"
#include "envfit.h"
#include "pcoa_biplot.h"

#define SQRT_EPS 1.4901161193847656e-08   // sqrt(.Machine$double.eps)


//======================================================
// Results (ord_result(), R/ord_utils.r).
//======================================================
mi_node *mi_numbers (const double *x, int n, const mi_node *names) {
  mi_node *v = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  if (n) memcpy(v->v.d, x, (size_t) n * sizeof(double));
  if (names && names->n) mi_set(v, "names", mi_result_node(names));
  return v;
}

mi_node *mi_named_matrix (const double *x, int n, int p, const mi_node *rows, const mi_node *cols) {
  mi_node       *m = mi_matrix(x, n, p, NULL, NULL), *dn = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
  const mi_node *side[2] = { rows, cols };
  for (int k = 0; k < 2; k++) if (side[k] && side[k]->n) {
    // (R's own words, of `dimnames<-`.)
    if (side[k]->n != (size_t) (k ? p : n)) mi_error("length of 'dimnames' [%d] not equal to array extent", k + 1);
    dn->v.list[k] = mi_result_node(side[k]);
  }
  mi_set(m, "dimnames", dn);
  return m;
}

mi_node *mi_axis_names (const char *prefix, int k) {
  if (k < 1) return NULL;
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) k);
  for (int j = 0; j < k; j++) x->v.s[j] = mi_pool_string(mi_result_pool(), mi_text("%s%d", prefix, j + 1));
  return x;
}

mi_node *mi_ord_new (const char *method, const double *x, int n, int k, const mi_node *rows, const mi_node *cols,
                     const double *eig, const double *prop) {
  mi_node *out = mi_named_matrix(x, n, k, rows, cols);
  mi_set(out, "method", mi_string(method));
  for (int j = 0; j < 2; j++) {
    const double *v    = j ? prop : eig;
    mi_node      *node = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) k);
    for (int a = 0; a < k; a++) node->v.d[a] = v ? v[a] : MI_NA_REAL;
    mi_set(out, j ? "prop" : "eig", node);
  }
  return out;
}

// ord_method_name()
static const char *method_name (const char *id) {
  if (strcmp(id, "procrustes") == 0) return "Procrustes Rotation";
  if (strcmp(id, "rpca_joint") == 0) return "Joint Robust Aitchison PCA";
  if (strcmp(id, "ctf") == 0)        return "Compositional Tensor Factorization";
  for (const mi_registry_t *m = MI_METHODS; m->id; m++)
    if (strcmp(m->id, id) == 0 && (strcmp(m->div, "ORDINATIONS") == 0 || strcmp(m->div, "COUNT_ORDS") == 0)) return m->name;
  return "Co-inertia Analysis";
}

void mi_ord_end (const mi_frame_t *f, mi_node *x, const char *from, const char *norm) {
  static const char *const KIND[] = { "ord", NULL };
  mi_ord_end_as(f, x, KIND, from, norm);
}

void mi_ord_end_as (const mi_frame_t *f, mi_node *x, const char *const *kind, const char *from, const char *norm) {
  static const char *const BASE[] = { "matrix", "array", NULL };
  const char    *plots[] = { "scatter", NULL, NULL };
  const mi_node *load = mi_node_attr(x, "loadings");
  if (load && load->n) plots[1] = "rank";
  if (norm && strcmp(norm, "none") == 0) norm = NULL;
  mi_stamp_t s = { kind, BASE, mi_title_of(method_name(mi_node_attr(x, "method")->v.s[0]), from), NULL, plots, norm };
  mi_stamp(f, x, &s);
}

const char *mi_own_title (const mi_node *x) {
  const mi_node *info = mi_node_attr(x, ".mieco"), *title = mi_node_get(info, "title"), *dflt = mi_node_get(info, "auto_title");
  if (!title || title->type != MI_T_STRING || title->n != 1 || !title->v.s[0] || !*title->v.s[0]) return NULL;
  return dflt && mi_node_identical(title, dflt) ? NULL : title->v.s[0];
}

void mi_axes_warning (int m, int k) {
  if (m == 0) mi_warning("The result has no axes: there is no variation to show (no eigenvalue above 0).");
  else        mi_warning("`n_axes` reduced from %d to %d: the other axes show no variation (no eigenvalue above 0).", k, m);
}

int mi_ord_keep (const double *eig, int k, char *keep) {
  double low = k ? SQRT_EPS * eig[0] : 0;
  int    m   = 0;
  if (low < 0) low = 0;
  for (int j = 0; j < k; j++) m += keep[j] = eig[j] > low;
  if (m < k) mi_axes_warning(m, k);
  return m;
}

void mi_keep_columns (double *x, int n, const char *keep, int k) {
  for (int j = 0, m = 0; j < k; j++) if (keep[j]) {
    if (m < j && n) memmove(x + (size_t) m * (size_t) n, x + (size_t) j * (size_t) n, (size_t) n * sizeof(double));
    m++;
  }
}

void mi_ord_flip (double *x, int n, int k) {
  for (int j = 0; j < k && n; j++) if (la_sign(x + (size_t) j * n, n) < 0)
    for (int i = 0; i < n; i++) x[i + (size_t) j * n] = -x[i + (size_t) j * n];
}


//======================================================
// Arguments.
//======================================================
double mi_ord_arg (const mi_frame_t *f, const char *name, const char *msg, int whole, double lo, double hi) {
  double v;
  if (!mi_one_number(mi_frame_value(f, name), &v) || !mi_isfinite(v) || v < lo || v > hi || (whole && floor(v) != v))
    mi_input_error(NULL, NULL, "%s", msg);
  return whole && v > INT_MAX ? INT_MAX : v;
}

int mi_ord_axes (const mi_frame_t *f) {
  return (int) mi_ord_arg(f, "n_axes", "`n_axes` must be a whole number of at least 1.", 1, 1, INFINITY);
}

void mi_only_with_split (const mi_frame_t *f) {
  if (mi_given(f, "p_adjust")) mi_input_error("p_adjust", NULL, "`p_adjust` is only used with `split`.");
}

void mi_dims_read (const mi_frame_t *f, mi_dims_t *d) {
  int r = f->margin == 1;
  d->n        = r ? f->counts.n_rows : f->counts.n_cols;
  d->p        = r ? f->counts.n_cols : f->counts.n_rows;
  d->samples  = mi_table_names(&f->counts, f->margin);
  d->features = mi_table_names(&f->counts, 3 - f->margin);
}

// cca_empty_msg()
void mi_empty_samples (const int *empty, const mi_dims_t *d, const char *what) {
  const char *all = "";
  int n = 0;
  for (int i = 0; i < d->n; i++) if (empty[i] && n++ < 5) {
    const char *nm = d->samples ? d->samples->v.s[i] : mi_text("%d", i + 1);
    all = mi_text("%s%s%s", all, n > 1 ? ", " : "", nm ? nm : "NA");
  }
  if (n > 5) all = mi_text("%s, and %d more", all, n - 5);
  mi_input_error(NULL, NULL, "`counts` has %d sample%s with no observations (all zero), which %s cannot place: %s. Remove %s first.",
                 n, n > 1 ? "s" : "", what, all, n > 1 ? "them" : "it");
}

// cca_empty_check(), of one sample.
void mi_check_one_sample (const mi_frame_t *f, const mi_dims_t *d, const char *what) {
  const mi_node *x = f->counts.values;
  static const int one = 1;
  // (R's own words, of sum().)
  if (x->type == MI_T_STRING || x->type == MI_T_LIST) mi_error("invalid 'type' (%s) of argument", x->type == MI_T_LIST ? "list" : "character");
  size_t        n;
  const double *v = mi_table_values(&f->counts, &n);
  double        s = 0;
  for (size_t k = 0; k < n; k++) s += v[k];
  if (!(s > 0)) mi_empty_samples(&one, d, what);
}

const mi_node *mi_dist_labels (const mi_distances_t *d) {
  return d->labels ? mi_node_wrap(NULL, MI_T_STRING, d->labels, (size_t) d->n_labels) : NULL;
}

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }

// eig / total, or as it is without a total above 0.
static double *shares (const double *eig, int m, double total) {
  double *p = doubles((size_t) m);
  for (int j = 0; j < m; j++) p[j] = total > 0 ? eig[j] / total : eig[j];
  return p;
}


//======================================================
// pcoa() (R/pcoa.r).
//======================================================
static const mi_node *dm_of (const mi_frame_t *f, const char *arg) {
  const mi_node *x = mi_frame_value(f, arg);
  if (!x) mi_error("argument \"%s\" is missing, with no default", arg);
  return x;
}

void mi_pcoa_read (const mi_frame_t *f, const char *arg, int k, int correction, mi_pcoa_t *out) {

  mi_distances_t d;
  mi_dist_read(dm_of(f, arg), arg, &d);
  memset(out, 0, sizeof(*out));
  out->n      = d.n;
  out->labels = mi_dist_labels(&d);
  if (k > d.n - 1) k = d.n - 1;
  out->points = doubles((size_t) d.n * (size_t) (k > 0 ? k : 0));
  out->eig    = doubles((size_t) (k > 0 ? k : 0));
  if (k < 1) return;   // One sample or none: no axes.

  int     steps, converged, checked = 1;
  double *res = doubles((size_t) k);
  char   *keep = (char *) mi_alloc((size_t) k + 1, 1);
  if (correction) out->trace = pcoa_correct(d.dm, d.n, k, correction, f->cpus, out->points, out->eig, res, &steps, &converged, &out->constant, &checked);
  else            out->trace = pcoa_axes(d.dm, d.n, k, f->cpus, out->points, out->eig, res, &steps, &converged);
  if (!converged) mi_warning("PCoA did not converge; coordinates may be inexact."); // # nocov
  if (!checked)   mi_warning("The Cailliez constant could not be confirmed as the largest root; some corrected eigenvalues may be negative."); // # nocov

  // A correction makes one eigenvalue 0 by design, the last of all n - 1: with
  // k = n - 1, it is dropped without a warning.
  int by_design = out->constant > 0 && k == d.n - 1;
  keep[k - 1] = 0;
  out->m = mi_ord_keep(out->eig, k - by_design, keep);
  mi_keep_columns(out->points, d.n, keep, k);
  mi_keep_columns(out->eig, 1, keep, k);
}

static const char *const CORRECTIONS[] = { "none", "lingoes", "cailliez" };

static mi_node *run_pcoa (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "pcoa", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_check_arg(&f, "cpus");
  int            k = mi_ord_axes(&f), id = -1, hits = 0;
  const mi_node *c = mi_frame_value(&f, "correction");
  if (c->type == MI_T_STRING && c->n == 1 && c->v.s[0] && *c->v.s[0])
    for (int j = 0; j < 3; j++) if (strncmp(CORRECTIONS[j], c->v.s[0], strlen(c->v.s[0])) == 0) { id = j; hits++; }
  if (hits != 1) mi_input_error("correction", NULL, "`correction` must be \"none\", \"lingoes\", or \"cailliez\".");

  mi_pcoa_t p;
  mi_pcoa_read(&f, "dm", k, id, &p);
  mi_node *out = mi_ord_new("pcoa", p.points, p.n, p.m, p.labels, mi_axis_names("PCoA", p.m), p.eig, shares(p.eig, p.m, p.trace));
  mi_set(out, "trace",      mi_dbl(p.trace));
  mi_set(out, "correction", mi_string(CORRECTIONS[id]));
  mi_set(out, "constant",   mi_dbl(p.constant));
  mi_ord_end(&f, out, mi_own_title(mi_frame_value(&f, "dm")), NULL);
  return out;
}


//======================================================
// nmds() and mds() (smacof_fit(), R/nmds.r).
//======================================================

// smacof_solve(): from PCoA's coordinates, or those given, in units of a power of 2
// that brings the largest distance to (1/2, 1].
void mi_smacof (const double *dm, int n, int k, mi_smacof_t *s) {
  double mx = 0;
  size_t len = (size_t) n * (size_t) (n - 1) / 2, N = (size_t) n * (size_t) k;
  for (size_t p = 0; p < len; p++) if (dm[p] > mx) mx = dm[p];
  int    e;
  if (frexp(mx, &e) == 0.5) e--;
  double scale = ldexp(1, -(e > 1023 ? 1023 : e < -1022 ? -1022 : e)), *init = doubles(N), *eig = doubles((size_t) k);
  int    in_range = mx >= ldexp(1, -200) && mx <= ldexp(1, 200), steps, ok;
  const double *from = dm;
  if (s->init) memcpy(init, s->init, N * sizeof(double));
  else {
    if (!in_range) {
      double *v = doubles(len);
      for (size_t p = 0; p < len; p++) v[p] = dm[p] * scale;
      from = v;
    }
    (void) pcoa_axes(from, n, k, s->cpus, init, eig, doubles((size_t) k), &steps, &ok);
  }
  if (in_range || s->init) for (size_t p = 0; p < N; p++) init[p] *= scale;

  nmds_opts_t o = {
    .n = n, .k = k, .dist = dm, .init = init, .m0 = 1, .tries = s->starts, .seed = s->seed, .maxit = s->maxit, .n_threads = s->cpus,
    .primary = s->primary, .par_mem = 1024 * 1048576.0, .relax = s->relax, .metric = s->metric,
    .check = 67108864, .par_min = 262144, .eps = s->tol, .dscale = scale };
  int     n_sample, m = s->starts + 1;
  double *sample = nmds_sample(dm, n, s->metric, &n_sample);
  sort_values(sample, n_sample);
  nmds_result_t r;
  memset(&r, 0, sizeof(r));
  r.points        = s->points;
  r.stress_all    = doubles((size_t) m);
  r.raw_all       = doubles((size_t) m);
  r.iters_all     = (int *) mi_alloc((size_t) m, sizeof(int));
  r.converged_all = (int *) mi_alloc((size_t) m, sizeof(int));
  nmds_run(&o, sample, &r);
  s->best      = r.best;
  s->stress    = r.stress_all[r.best];
  s->iters     = r.iters_all[r.best];
  s->converged = r.converged_all[r.best];
  s->n_best    = 0;
  for (int j = 0; j < m; j++) s->n_best += r.stress_all[j] <= s->stress * (1 + 1e-3);
}

// In steps of 2^-bits of a power of 2 that is up to twice the largest. What is halfway
// between two, or below that by up to 1e-6 of a step, goes up. Numbers that are the same
// but for rounding are then the same bits.
void mi_in_steps (const double *x, size_t n, int bits, double *y) {
  double top = 0;
  int    e;
  for (size_t i = 0; i < n; i++) if (x[i] > top) top = x[i];
  (void) frexp(top * (1 + 1e-9), &e);
  if (e < -900) { if (y != x) memcpy(y, x, n * sizeof(double)); return; }   // (Steps that no double has.)
  double step = ldexp(1, e - bits);
  for (size_t i = 0; i < n; i++) y[i] = floor(x[i] / step + 0.5 + 1e-6) * step;
}

// Whether the distances are those of something symmetric: two samples that are apart
// have the same sum of squared distances, as any two that a symmetry has in each other's
// place. (Within 1e-12: rounding parts them by some 1e-15. Without a symmetry, of 5,000
// samples' sums two are as near in 1 table of 10,000.) Duplicates of a sample are not apart.
typedef struct { double sum; int i; } sum_of_t;
static int by_sum (const void *a, const void *b) {
  const sum_of_t *x = (const sum_of_t *) a, *y = (const sum_of_t *) b;
  return x->sum != y->sum ? (x->sum > y->sum) - (x->sum < y->sum) : (x->i > y->i) - (x->i < y->i);
}
static int symmetric (const double *dm, int n, double top) {
  sum_of_t *s = (sum_of_t *) mi_alloc((size_t) n, sizeof(sum_of_t));
  for (int i = 0; i < n; i++) s[i] = (sum_of_t) { 0, i };
  for (int j = 0; j < n; j++) {
    const double *d = dm + dist_col_start(j, n);
    double        own = 0;
    for (int i = j + 1; i < n; i++) { double v = d[i - j - 1] / top; v *= v; own += v; s[i].sum += v; }
    s[j].sum += own;
  }
  qsort(s, (size_t) n, sizeof(sum_of_t), by_sum);
  for (int first = 0, i = 1; i < n; i++) {   // (Each with the first of those as large: duplicates are all at one place.)
    if (s[i].sum - s[first].sum > 1e-12 * s[i].sum) { first = i; continue; }
    int a = s[first].i < s[i].i ? s[first].i : s[i].i, b = s[first].i < s[i].i ? s[i].i : s[first].i;
    if (dm[dist_col_start(a, n) + (size_t) (b - a - 1)] > 1e-9 * top) return 1;
  }
  return 0;
}

static mi_node *smacof (const mi_node *args, int metric) {

  mi_frame_t f;
  mi_frame_begin(&f, metric ? "mds" : "nmds", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_check_arg(&f, "cpus");
  mi_check_arg(&f, "seed");
  const mi_node *ties = mi_frame_value(&f, "ties");
  if (ties && (ties->type != MI_T_STRING || ties->n != 1 || !ties->v.s[0] || (strcmp(ties->v.s[0], "primary") != 0 && strcmp(ties->v.s[0], "secondary") != 0)))
    mi_input_error("ties", NULL, "`ties` must be \"primary\" or \"secondary\".");
  int    k      = mi_ord_axes(&f);
  int    starts = (int) mi_ord_arg(&f, "n_starts",  "`n_starts` must be a whole number from 0 to 1000.", 1, 0, 1000);
  int    maxit  = (int) mi_ord_arg(&f, "max_iters", "`max_iters` must be a whole number of at least 0.", 1, 0, INFINITY);
  double tol    = mi_ord_arg(&f, "tol", "`tol` must be a number of at least 0.", 0, 0, INFINITY);

  mi_distances_t d;
  mi_dist_read(dm_of(&f, "dm"), "dm", &d);
  int n = d.n;
  if (k > n - 1) k = n - 1;
  if (k < 0) k = 0;

  double *points = doubles((size_t) n * (size_t) k), stress = 0;
  int     converged = 1, iters = 0, best = 0, n_best = 1;
  if (!k) starts = 0;   // One sample or none: no dimensions, and no starts.
  else {
    if (!metric && n > NMDS_MAX_N) mi_input_error(NULL, NULL, "nmds() supports at most 65,536 samples."); // # nocov
    double mx = 0;
    size_t len = (size_t) d.n_dist;
    for (size_t p = 0; p < len; p++) if (d.dm[p] > mx) mx = d.dm[p];
    if (mx <= 0) mi_input_error("dm", NULL, "`dm` must have at least one distance greater than 0.");

    // The PCoA of symmetric distances is symmetric too: a saddle of the stress, which the
    // iterations leave in the direction of the last bits, to one of several layouts. So
    // these are taken in steps, and then all that follows is the same everywhere
    // (plans/perturbation.md, "MDS of symmetric data"). Any others are taken as they are.
    const double *dm = d.dm;
    if (symmetric(dm, n, mx)) {
      double *v = d.own ? d.own : doubles(len);
      mi_in_steps(dm, len, 24, v);
      dm = v;
    }

    mi_smacof_t s = { starts, maxit, f.seed, f.cpus, metric, ties && strcmp(ties->v.s[0], "primary") == 0, 1, tol, NULL, points, 0, 0, 0, 0, 0 };
    mi_smacof(dm, n, k, &s);
    best      = s.best;
    stress    = s.stress;
    iters     = s.iters;
    converged = s.converged;
    n_best    = s.n_best;
    mi_ord_flip(points, n, k);
  }

  mi_node *out = mi_ord_new(f.fn, points, n, k, mi_dist_labels(&d), mi_axis_names(metric ? "MDS" : "NMDS", k), NULL, NULL);
  mi_set(out, "stress",     mi_dbl(stress));
  mi_set(out, "converged",  mi_flag(converged != 0));
  mi_set(out, "n_iters",    mi_int(iters));
  mi_set(out, "n_starts",   mi_int(starts));
  mi_set(out, "best_start", mi_int(best));
  mi_set(out, "n_best",     mi_int(n_best));
  if (ties) mi_set(out, "ties", mi_result_node(ties));
  mi_ord_end(&f, out, mi_own_title(mi_frame_value(&f, "dm")), NULL);
  return out;
}

static mi_node *run_nmds (const mi_node *args) { return smacof(args, 0); }
static mi_node *run_mds  (const mi_node *args) { return smacof(args, 1); }


//======================================================
// pca() (R/pca.r).
//======================================================
static mi_node *run_pca (const mi_node *args) {
  mi_frame_t f;
  mi_dims_t  d;
  mi_frame_begin(&f, "pca", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  static const char *const ORDER[] = { "counts", "norm", "pseudocount", "margin", "cpus" };
  for (int a = 0; a < 5; a++) mi_check_arg(&f, ORDER[a]);
  int k = mi_ord_axes(&f), scale = mi_flag_arg(&f, "scale"), m = 0;
  mi_dims_read(&f, &d);
  if (k > d.n - 1) k = d.n - 1;
  if (k > d.p)     k = d.p;

  double *scores = doubles((size_t) d.n * (size_t) k), *load = doubles((size_t) d.p * (size_t) k), *eig = doubles((size_t) k), total = 0;
  if (k > 0) {   // (One sample: no axes.)
    int         steps, converged;
    pca_table_t t;
    char       *keep = (char *) mi_alloc((size_t) k, 1);
    init_n_ptrs(10);
    total = pca_table_set(mi_table_matrix(&f.counts, f.margin), f.norm, f.pseudocount, scale, f.cpus, &t);
    pca_axes(&t, total, k, f.cpus, scores, load, eig, doubles((size_t) k), &steps, &converged);
    free_all();
    if (!converged) mi_warning("PCA did not converge; results may be inexact."); // # nocov
    m = mi_ord_keep(eig, k, keep);
    mi_keep_columns(scores, d.n, keep, k);
    mi_keep_columns(load,   d.p, keep, k);
    mi_keep_columns(eig,    1,   keep, k);
  }

  double *prop = shares(eig, m, total), by = d.n > 2 ? d.n - 1 : 1;
  for (int j = 0; j < m; j++) eig[j] /= by;
  const mi_node *axes = mi_axis_names("PC", m);
  const char    *norm = mi_norm_id(f.norm);
  mi_node       *out  = mi_ord_new("pca", scores, d.n, m, d.samples, axes, eig, prop);
  mi_set(out, "trace",    mi_dbl(total / by));
  mi_set(out, "loadings", mi_named_matrix(load, d.p, m, d.features, axes));
  mi_set(out, "norm",     mi_string(norm));
  mi_set(out, "scale",    mi_result_node(mi_frame_value(&f, "scale")));
  mi_ord_end(&f, out, NULL, norm);
  return out;
}


//======================================================
// ca() and dca() (R/cca.r, R/dca.r).
//======================================================

// cca_row_weights()
static mi_node *row_weights (const double *w, const mi_dims_t *d) {
  double *v = doubles((size_t) d->n);
  for (int i = 0; i < d->n; i++) v[i] = w ? w[i] * w[i] : 1;
  return mi_numbers(v, d->n, d->samples);
}

static mi_node *run_ca (const mi_node *args) {
  mi_frame_t f;
  mi_dims_t  d;
  mi_frame_begin(&f, "ca", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  int k = mi_ord_axes(&f);
  mi_dims_read(&f, &d);

  cord_result_t r;
  double       *load = NULL;
  const double *w    = NULL;
  memset(&r, 0, sizeof(r));
  if (d.n < 2) mi_check_one_sample(&f, &d, "CA");
  else {
    int           n, p, *empty;
    double       *down;
    cord_design_t des;
    init_n_ptrs(10);
    double trace = cca_table_set(mi_table_matrix(&f.counts, f.margin), f.cpus, &n, &p, &empty, 0, &down);
    if (trace < 0) mi_empty_samples(empty, &d, "CA");
    cca_solve(trace, n, doubles(0), 0, 0, k, f.cpus, &des, &r);
    load = doubles((size_t) p * (size_t) r.m);
    cca_loadings(&r, load);
    w = cca_sqrt_r();
    if (!r.converged) mi_warning("CA did not converge; coordinates may be inexact."); // # nocov
  }
  int want = k < d.n - 1 ? k : d.n - 1;
  if (r.m < want) mi_axes_warning(r.m, want);

  const mi_node *axes = mi_axis_names("CA", r.m);
  mi_node       *out  = mi_ord_new("ca", r.scores, d.n, r.m, d.samples, axes, r.eig, shares(r.eig, r.m, r.total));
  mi_set(out, "trace",    mi_dbl(r.total));
  mi_set(out, "loadings", mi_named_matrix(load, d.p, r.m, d.features, axes));
  mi_set(out, "weights",  row_weights(w, &d));
  mi_ord_end(&f, out, NULL, NULL);
  return out;
}

static mi_node *run_dca (const mi_node *args) {
  mi_frame_t f;
  mi_dims_t  d;
  mi_frame_begin(&f, "dca", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  int k        = mi_ord_axes(&f);
  int segments = (int) mi_ord_arg(&f, "n_segments", "`n_segments` must be a whole number from 10 to 46.", 1, 10, 46);
  int rescales = (int) mi_ord_arg(&f, "n_rescales", "`n_rescales` must be a whole number from 0 to 20.", 1, 0, 20);
  int down     = mi_flag_arg(&f, "downweight");
  mi_dims_read(&f, &d);

  dca_fit_t s;
  memset(&s, 0, sizeof(s));
  if (d.n < 2) mi_check_one_sample(&f, &d, "DCA");
  else {
    init_n_ptrs(10);
    if (!dca_fit(mi_table_matrix(&f.counts, f.margin), k, segments, rescales, down, f.cpus, &s)) mi_empty_samples(s.empty, &d, "DCA");
    if (!s.converged) mi_warning("DCA did not converge; coordinates may be inexact."); // # nocov
  }
  int m = s.m, want = k < d.n - 1 ? k : d.n - 1;
  if (m < want) mi_axes_warning(m, want);

  // Of each axis: its eigenvalue, dispersion, origin and length.
  const mi_node *axes = mi_axis_names("DCA", m);
  double        *per  = doubles((size_t) 4 * (size_t) m), *v = doubles((size_t) d.p);
  const char    *cut  = "";
  for (int j = 0; j < m; j++) {
    for (int l = 0; l < 4; l++) per[j + (size_t) l * m] = s.stats[(size_t) 4 * j + l];
    if (mi_isnan(per[j + (size_t) 3 * m])) cut = mi_text("%s%s%s", cut, *cut ? ", " : "", axes->v.s[j]);
  }
  if (*cut) mi_warning("%s only separates groups of samples that share no features, and has no gradient length. Analyse the groups on their own.", cut);
  for (int j = 0; j < d.p; j++) v[j] = s.down ? s.down[j] : 1;

  mi_node *out = mi_ord_new("dca", s.scores, d.n, m, d.samples, axes, per, NULL);
  mi_set(out, "axis_lengths", mi_numbers(per + 3 * (size_t) m, m, axes));
  mi_set(out, "loadings",     mi_named_matrix(s.loadings, d.p, m, d.features, axes));
  mi_set(out, "dispersion",   mi_numbers(per + m, m, axes));
  mi_set(out, "origin",       mi_numbers(per + 2 * (size_t) m, m, axes));
  mi_set(out, "weights",      row_weights(s.w, &d));
  if (down) mi_set(out, "downweights", mi_numbers(v, d.p, d.features));
  mi_ord_end(&f, out, NULL, NULL);
  return out;
}


//======================================================
// dpcoa() (R/dpcoa.r).
//======================================================
static mi_node *run_dpcoa (const mi_node *args) {
  mi_frame_t f;
  mi_dims_t  d;
  mi_frame_begin(&f, "dpcoa", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_tree_or_dm(&f);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  int k = mi_ord_axes(&f);
  mi_dims_read(&f, &d);
  mi_assert_numeric_counts(&f);
  if (d.p < 2) mi_input_error("counts", NULL, "`counts` must have at least 2 taxa for DPCoA.");
  if (k > d.n - 1) k = d.n - 1;
  if (k > d.p - 1) k = d.p - 1;

  // The tree's edges, or the distances, in the taxa's order.
  mi_taxa_t taxa;
  memset(&taxa, 0, sizeof(taxa));
  if (mi_frame_value(&f, "taxa_dm")->type != MI_T_NULL || !f.tree_node || f.tree_node->type == MI_T_NULL) mi_taxa_read(&f, 0, &taxa);
  else {
    mi_cut_tree_t tr;
    mi_cut_tree(f.tree_node, d.features ? d.features->v.s : NULL, d.p, &tr);
    int missing = !tr.whole.length;
    for (int e = 0; e < 2 * d.p - 2 && !missing; e++) missing = mi_isnan(tr.t.edge_len[e]);
    if (missing) mi_input_error("tree", NULL, "`tree` must have branch lengths, with none missing.");
    taxa.epar = tr.t.edge_par;
    taxa.echd = tr.t.edge_chd;
    taxa.elen = tr.t.edge_len;
  }

  double *points = doubles((size_t) d.n * (size_t) k), *load = doubles((size_t) d.p * (size_t) k), *eig = doubles((size_t) k), *rao = doubles((size_t) d.n);
  dpcoa_t r;
  init_n_ptrs(10);
  int status = dpcoa_solve(mi_table_matrix(&f.counts, f.margin), taxa.epar, taxa.echd, taxa.elen, taxa.dm, k, f.cpus, points, load, eig, rao, &r);
  if (status == DPCOA_EMPTY) {
    int *empty = (int *) mi_alloc((size_t) d.n, sizeof(int));
    memset(empty, 0, (size_t) d.n * sizeof(int));
    for (int j = 0; j < r.n_empty; j++) empty[r.empty[j] - 1] = 1;
    mi_empty_samples(empty, &d, "DPCoA");
  }
  if (status == DPCOA_NOT_EUCLIDEAN)
    mi_input_error("taxa_dm", NULL, "`taxa_dm` is not Euclidean: its PCoA has a negative eigenvalue (%s times its trace), and DPCoA needs Euclidean "
                   "dissimilarities. Square roots of distances are often Euclidean; or apply a Lingoes or Cailliez correction first.",
                   mi_as_character(mi_fprec(r.neg, 3)));
  if (!r.converged) mi_warning("DPCoA did not converge; results may be inexact."); // # nocov

  char *keep = (char *) mi_alloc((size_t) k + 1, 1);
  int   m    = mi_ord_keep(eig, k, keep);
  mi_keep_columns(points, d.n, keep, k);
  mi_keep_columns(load,   d.p, keep, k);
  mi_keep_columns(eig,    1,   keep, k);
  const mi_node *axes = mi_axis_names("DPCoA", m);
  mi_node       *out  = mi_ord_new("dpcoa", points, d.n, m, d.samples, axes, eig, shares(eig, m, r.trace));
  mi_set(out, "taxa",  mi_named_matrix(load, d.p, m, d.features, axes));
  mi_set(out, "rao",   mi_numbers(rao, d.n, d.samples));
  mi_set(out, "trace", mi_dbl(r.trace));
  mi_ord_end(&f, out, NULL, NULL);
  return out;
}


//======================================================
// ord_biplot() (R/ord_biplot.r, R/pcoa_biplot.r, and the
// parts of R/envfit.r that it calls).
//======================================================

int mi_coords_read (const mi_node *x, mi_coords_t *c) {
  memset(c, 0, sizeof(*c));
  if (mi_node_inherits(x, "data.frame")) {
    for (size_t j = 0; j < x->n; j++) if (!mi_is_numeric(x->v.list[j])) return 0;
    x = mi_df_matrix(x);
  }
  const mi_node *dim = mi_node_attr(x, "dim"), *dn = mi_node_attr(x, "dimnames"), *names = NULL;
  if (!dim || dim->n != 2 || !mi_is_numeric(x)) return 0;
  c->n = mi_int_of(dim, 0);
  c->k = mi_int_of(dim, 1);
  c->x = x->n ? mi_doubles(x) : NULL;
  if (dn && dn->type == MI_T_LIST && dn->n == 2) {
    if (dn->v.list[0]->type == MI_T_STRING) c->rows = dn->v.list[0];
    if (dn->v.list[1]->type == MI_T_STRING) names   = dn->v.list[1];
  }
  c->cols = (const char **) mi_alloc((size_t) c->k + 1, sizeof(char *));
  for (int j = 0; j < c->k; j++) c->cols[j] = names && names->v.s[j] && *names->v.s[j] ? names->v.s[j] : mi_text("Dim%d", j + 1);
  return c->n >= 1 && c->k >= 1;
}

// `axes`, columns of `ord` by name or number (from 0 in the result).
static int *read_axes (const mi_node *axes, const mi_coords_t *c, int *n) {
  int *at = (int *) mi_alloc((size_t) c->k + (axes ? axes->n : 0) + 1, sizeof(int));
  *n = c->k;
  for (int j = 0; j < c->k; j++) at[j] = j;
  if (!axes || axes->type == MI_T_NULL) return at;
  if (axes->type == MI_T_STRING) {
    int *hit, lost = mi_match_names(axes->v.s, (int) axes->n, c->cols, c->k, &hit), m = 0;
    if (lost) {
      const char **gone = (const char **) mi_alloc((size_t) lost, sizeof(char *));
      for (size_t j = 0; j < axes->n; j++) if (hit[j] < 0) gone[m++] = axes->v.s[j] ? axes->v.s[j] : "NA";
      mi_input_error("axes", NULL, "`axes` not in `ord`: %s", mi_name_list(gone, m));
    }
    double *v = doubles(axes->n);
    for (size_t j = 0; j < axes->n; j++) v[j] = hit[j] + 1;
    axes = mi_node_wrap(NULL, MI_T_DOUBLE, v, axes->n);
  }
  const double *v = mi_is_numeric(axes) ? mi_doubles(axes) : NULL;
  int ok = v && axes->n >= 1;
  for (size_t j = 0; ok && j < axes->n; j++) {
    ok = v[j] >= 1 && v[j] <= c->k && floor(v[j]) == v[j];
    for (size_t i = 0; ok && i < j; i++) ok = v[i] != v[j];
    if (ok) at[j] = (int) v[j] - 1;
  }
  if (!ok) mi_input_error("axes", NULL, "`axes` must be distinct column numbers or names of `ord`, between 1 and %d.", c->k);
  *n = (int) axes->n;
  return at;
}

void mi_axes_read (const mi_frame_t *f, const mi_node *ord, mi_axes_t *a) {
  if (mi_node_inherits(ord, "data.frame")) for (size_t j = 0; j < ord->n; j++)
    if (!mi_is_numeric(ord->v.list[j])) mi_input_error("ord", NULL, "`ord` must be a numeric matrix or data frame of coordinates.");
  if (!mi_coords_read(ord, &a->c)) mi_input_error("ord", NULL, "`ord` must be a numeric matrix of coordinates, one row per sample.");
  int *at = read_axes(mi_frame_value(f, "axes"), &a->c, &a->k), n = a->c.n, inf = 0;
  a->x     = doubles((size_t) n * (size_t) a->k);
  a->keep  = (char *) mi_alloc((size_t) n + 1, 1);
  a->names = (const char **) mi_alloc((size_t) a->k + 1, sizeof(char *));
  memset(a->keep, 1, (size_t) n);
  for (int j = 0; j < a->k; j++) {
    a->names[j] = a->c.cols[at[j]];
    for (int i = 0; i < n; i++) {
      double v = a->x[i + (size_t) j * n] = a->c.x[i + (size_t) at[j] * n];
      if (mi_isnan(v)) a->keep[i] = 0; else inf |= !mi_isfinite(v);
    }
  }
  if (inf) mi_input_error("ord", NULL, "`ord` must not contain infinite values.");
}

// The place of each of the table's samples among the ordination's n that
// `keep` marks, or -1; an error where they don't match (match_rows()).
int *mi_sample_map (const mi_coords_t *c, const char *keep, const mi_dims_t *d) {
  int *rows, *map = (int *) mi_alloc((size_t) d->n + 1, sizeof(int)), m = 0;
  mi_formula_err_t err = { 0 };
  if (mi_match_rows(c->rows ? c->rows->v.s : NULL, c->n, d->samples ? d->samples->v.s : NULL, d->n, "`ord`", "`counts`", "sample", &rows, &err))
    mi_formula_raise(&err);
  for (int s = 0; s < d->n; s++) map[s] = -1;
  for (int i = 0; i < c->n; i++) if (!keep || keep[i]) map[rows[i]] = m++;
  return map;
}

// Each column less its mean.
double *mi_centred (const double *x, int n, int k) {
  double *xc = doubles((size_t) n * (size_t) k), mean;
  for (int j = 0; j < k; j++) {
    mi_col_sums(x + (size_t) j * n, (size_t) n, 1, 1, 0, &mean);
    for (int i = 0; i < n; i++) xc[i + (size_t) j * n] = x[i + (size_t) j * n] - mean;
  }
  return xc;
}

void mi_check_table (mi_frame_t *f, mi_dims_t *d) {
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_check_arg(f, "norm");
  mi_check_arg(f, "pseudocount");
  mi_dims_read(f, d);
}

static const mi_arg_t ARGS_BIPLOT[] = {
  MI_ARG("ord"), MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_NULL("axes"),
  MI_ARG_CPUS, MI_ARGS_END };

static mi_node *run_ord_biplot (const mi_node *args) {

  static const char *const CURVED[] = { "tsne", "umap", "pacmap", "phate", "largevis", "isomap", "diffusion_map" };
  static const char *const KIND[] = { "ord_biplot", NULL }, *const BASE[] = { "matrix", "array", NULL };
  mi_frame_t f;
  mi_frame_begin(&f, "ord_biplot", args);
  const mi_node *ord = dm_of(&f, "ord"), *kind = mi_node_get(mi_node_attr(ord, ".mieco"), "kind"), *how = mi_node_attr(ord, "method");
  int is_ord = !kind;
  for (size_t j = 0; kind && j < kind->n; j++) {
    if (strcmp(kind->v.s[j], "split") == 0) return mi_split_run(&f);
    is_ord |= strcmp(kind->v.s[j], "ord") == 0;
  }
  mi_check_arg(&f, "cpus");
  const char *method = how && how->type == MI_T_STRING && how->n == 1 && how->v.s[0] ? how->v.s[0] : "";
  for (size_t j = 0; j < sizeof(CURVED) / sizeof(CURVED[0]); j++) if (strcmp(CURVED[j], method) == 0)
    mi_input_error("ord", NULL, "ord_biplot() fits straight arrows, which mislead on a %s() embedding: its axes are not linear. "
                   "Colour the samples by a feature instead.", method);
  if (!is_ord) mi_input_error("ord", NULL, "`ord` must be an ordination, such as a result of pcoa() or pca().");

  mi_axes_t a;
  mi_axes_read(&f, ord, &a);
  mi_coords_t  c = a.c;
  int          k = a.k, n0 = c.n, n = 0;
  double      *x = a.x;
  char        *keep = a.keep;
  const char **names = a.names;
  for (int i = 0; i < n0; i++) n += keep[i];

  mi_dims_t      d;
  double        *scores = NULL;
  const mi_node *axes   = mi_node_wrap(NULL, MI_T_STRING, names, (size_t) k), *features;

  // pcoa_biplot(): the slope of each feature on each axis, as scikit-bio's.
  if (strcmp(method, "pcoa") == 0 && n == n0) {
    const mi_node *e   = mi_node_attr(ord, "eig");
    const double  *eig = e && mi_is_numeric(e) && e->n == (size_t) c.k ? mi_doubles(e) : NULL;
    int            ok  = eig && c.k <= n - 1 && !mi_node_inherits(ord, "data.frame");
    for (int j = 0; ok && j < c.k; j++) ok = mi_isfinite(eig[j]) && eig[j] > 0;
    for (size_t j = 0; ok && j < (size_t) n * (size_t) c.k; j++) ok = mi_isfinite(c.x[j]);
    if (!ok) mi_input_error("ord", NULL, "`ord` must be a result from pcoa().");
    mi_check_table(&f, &d);
    int *map = mi_sample_map(&c, NULL, &d);
    if (f.counts.form == MI_TABLE_DENSE && mi_node_attr(f.counts.values, "dim")) mi_assert_numeric_counts(&f);
    double *P = mi_centred(c.x, n, c.k), *all = doubles((size_t) d.p * (size_t) c.k);
    for (int j = 0; j < c.k; j++) {
      double *p = P + (size_t) j * n, s = sqrt(mi_dot(p, p, (size_t) n));
      if (s == 0) s = sqrt(n - 1);   // A standard deviation of 0 is taken as 1.
      s *= sqrt(eig[j]);
      for (int i = 0; i < n; i++) p[i] /= s;
    }
    init_n_ptrs(10);
    pcoa_biplot_scores(mi_table_matrix(&f.counts, f.margin), f.norm, f.pseudocount, P, n, c.k, map, f.cpus, all);
    for (size_t j = 0; j < (size_t) d.p * (size_t) c.k; j++) if (!mi_isfinite(all[j]))
      mi_input_error("counts", NULL, "`counts` gives scores beyond the range of double precision numbers; rescale it.");
    int *hit;   // (By the axes' names.)
    mi_match_names(names, k, c.cols, c.k, &hit);
    scores = doubles((size_t) d.p * (size_t) k);
    for (int j = 0; j < k; j++) memcpy(scores + (size_t) j * d.p, all + (size_t) hit[j] * d.p, (size_t) d.p * sizeof(double));
  }

  // ord_biplot_fit(): the regressions of the features on the axes.
  if (n == 0) mi_input_error("ord", NULL, "Every sample has a missing coordinate (NA) in `ord`.");
  if (n < n0) {
    static const char *const ORD[] = { "ord", NULL };
    const char   **shown = (const char **) mi_alloc((size_t) n0, sizeof(char *));
    int           *pos   = (int *) mi_alloc((size_t) n0, sizeof(int)), m = 0;
    for (int i = 0; i < n0; i++) if (!keep[i]) { shown[m] = c.rows ? (c.rows->v.s[i] ? c.rows->v.s[i] : "NA") : mi_text("%d", i + 1); pos[m++] = i + 1; }
    mi_condition_t w = {
      mi_text("%d sample%s with a missing value (NA) in `ord` %s left out: %s. %d sample%s remain%s.", m, m > 1 ? "s" : "", m > 1 ? "were" : "was",
              mi_name_list(shown, m), n, n != 1 ? "s" : "", n == 1 ? "s" : ""),
      "mieco_na_dropped", NULL, c.rows ? mi_strings(shown, m) : mi_ints(pos, m), mi_words(ORD), m, n };
    mi_warn(&w);
    for (int j = 0; j < k; j++) for (int i = 0, r = 0; i < n0; i++) if (keep[i]) x[(size_t) j * n + r++] = x[(size_t) j * n0 + i];
  }
  if (n < 2) mi_input_error(NULL, NULL, "At least 2 samples are needed.");
  double *xc = mi_centred(x, n, k);
  la_qr_t q;
  la_qr_new(&q, xc, n, k, 1e-7);
  if (q.rank == 0) mi_input_error("ord", NULL, "All samples have the same coordinates in `ord`.");
  if (!scores) mi_check_table(&f, &d);
  int     *map = mi_sample_map(&c, keep, &d), rk = q.rank, p = d.p, none = 0;
  double  *Q = doubles((size_t) n * (size_t) rk), *r2 = doubles((size_t) p), *qtv = doubles((size_t) rk * (size_t) p);
  int     *constant = (int *) mi_alloc((size_t) p + 1, sizeof(int));
  perm_source_t ps;
  la_qr_q(&q, rk, Q);
  perm_source_set(&ps, n, NULL, NULL, 0);
  init_n_ptrs(10);
  envfit_stats(xc, n, k, Q, rk, mi_table_matrix(&f.counts, f.margin), f.norm, f.pseudocount, map, NULL, 0, &none, &ps, 0, f.cpus, r2, doubles(0), qtv,
               doubles((size_t) p), doubles((size_t) p), constant);
  for (int j = 0; j < p; j++) if (constant[j]) r2[j] = 0;

  features = d.features;
  if (!scores) {
    int zero;
    scores = doubles((size_t) p * (size_t) k);
    memset(scores, 0, (size_t) p * (size_t) k * sizeof(double));
    la_backsolve(q.qr, n, rk, qtv, rk, p, 1, 0, &zero);
    for (int a = 0; a < rk; a++) for (int j = 0; j < p; j++)
      if (!constant[j]) scores[j + (size_t) q.pivot[a] * p] = qtv[a + (size_t) j * rk];
    if (!features) features = mi_axis_names("V", p);
  }
  mi_node *out = mi_named_matrix(scores, p, k, features, axes);
  mi_set(out, "method", mi_string("ord_biplot"));
  mi_set(out, "r2",     mi_numbers(r2, p, features));
  const char *title = NULL;
  for (int j = 0; MI_TITLES[j].fn; j++) if (strcmp(MI_TITLES[j].fn, "ord_biplot") == 0) title = MI_TITLES[j].title;
  mi_stamp_t s = { KIND, BASE, mi_title_of(title, mi_own_title(ord)), NULL, NULL, f.norm == NORM_NONE ? NULL : mi_norm_id(f.norm) };
  mi_stamp(&f, out, &s);
  return out;
}


//======================================================
// Tests by permutation (ord.h).
//======================================================
void mi_perms_read (const mi_frame_t *f, int n, mi_perms_t *p) {
  dt_perm_t pm;
  dt_perm_matrix(f, n, &pm);
  p->n     = pm.n_perm;
  p->perms = pm.perms;
}

void mi_perms_strata (mi_perms_t *p, const mi_node *strata) { p->strata = dt_strata_codes(strata); }

void mi_perms_source (const mi_frame_t *f, const mi_perms_t *p, int n, perm_source_t *ps) {
  const dt_perm_t pm = { p->n, p->perms };
  dt_not_both(&pm, p->strata);
  perm_source_set(ps, n, p->perms, p->strata, f->seed);
}

double mi_perm_p (double stat, const double *perm, int n) { return dt_perm_p(stat, perm, n, DT_GREATER, DT_TOL); }

mi_node *mi_test_new (const mi_frame_t *f, const mi_perm_test_t *t) {
  dt_test_t x = { t->kind, t->title, t->from, t->stat_name, t->stat, mi_perm_p(t->stat, t->perm, t->n_perm), dt_perm_z(t->stat, t->perm, t->n_perm),
                  t->n_perm, t->n_samples, t->perm, t->n_perm, t->permutation, NULL };
  return dt_result(f, &x, t->more ? t->more : mi_node_new(NULL, MI_T_LIST, 0));
}


//======================================================
// Results as tables (R/as_data_frame.r).
//======================================================

// id_frame(): a matrix as a data frame, its rows' names (or numbers) first, as
// the column `id`.
mi_node *mi_id_frame (const mi_node *m, const char *id) {
  const mi_node *dim = mi_node_attr(m, "dim"), *dn = mi_node_attr(m, "dimnames");
  int n = mi_int_of(dim, 0), p = mi_int_of(dim, 1);
  const mi_node *rows = dn && dn->v.list[0]->type == MI_T_STRING ? dn->v.list[0] : NULL, *cols = dn && dn->v.list[1]->type == MI_T_STRING ? dn->v.list[1] : NULL;
  mi_node *df = mi_df_new(n), *ids = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
  for (int i = 0; i < n; i++) ids->v.s[i] = rows ? mi_pool_string(mi_result_pool(), rows->v.s[i]) : mi_pool_string(mi_result_pool(), mi_text("%d", i + 1));
  mi_df_add(df, id, ids);
  for (int j = 0; j < p; j++) {
    const char *nm = cols ? cols->v.s[j] : mi_text("V%d", j + 1);
    if (nm && !mi_node_get(df, nm)) mi_df_add(df, nm, mi_numbers(m->v.d + (size_t) j * n, n, NULL));
  }
  return df;
}

// A list's elements, one value each, as a row (one_row()).
static mi_node *one_row (const mi_node *x, const char *const *names, int as_attr) {
  static const int first = 0;
  mi_node *df = mi_df_new(1);
  for (int k = 0; names[k]; k++) {
    mi_node bare = *(as_attr ? mi_node_attr(x, names[k]) : mi_node_get(x, names[k]));
    bare.n_attr = 0;
    mi_df_add(df, names[k], mi_take(&bare, &first, 1));
  }
  return df;
}

static const mi_node *test_row (const mi_node *fit) {
  static const char *const FIELDS[] = { "p_value", "z", "n_perm", "n_samples", NULL };
  const mi_node *stat = mi_node_get(fit, "statistic");
  mi_node       *df   = mi_df_new(1);
  const mi_node *partial = mi_node_get(fit, "partial");   // (as_data_frame_mantel())
  mi_df_add(df, "test",      mi_string(partial && partial->v.i[0] ? "mantel_partial" : mi_node_get(mi_node_attr(fit, ".mieco"), "kind")->v.s[0]));
  mi_df_add(df, "stat_name", mi_string(mi_node_attr(stat, "names")->v.s[0]));
  mi_df_add(df, "statistic", mi_numbers(stat->v.d, 1, NULL));
  mi_df_bind(df, one_row(fit, FIELDS, 0));
  return df;
}

static const mi_node *ord_table (const mi_node *x, const char *part) {

  static const char *const FIT[] = { "stress", "kl_divergence", "r_squared", "adj_r_squared", "r2x", "r2y", "ss", "rv", "trace_stat", "p_value", "n_perm" };
  if (strcmp(part, "scores") == 0) return mi_id_frame(x, "sample");

  if (strcmp(part, "axes") == 0) {
    int            k   = mi_int_of(mi_node_attr(x, "dim"), 1);
    const mi_node *dn  = mi_node_attr(x, "dimnames"), *len = mi_node_attr(x, "axis_lengths");
    const mi_node *cols = dn && dn->v.list[1]->type == MI_T_STRING ? dn->v.list[1] : NULL;
    mi_node       *df  = mi_df_new(k);
    mi_df_add(df, "axis",       cols ? mi_result_node(cols) : mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) k));
    mi_df_add(df, "eigenvalue", mi_numbers(mi_node_attr(x, "eig")->v.d,  k, NULL));
    mi_df_add(df, "proportion", mi_numbers(mi_node_attr(x, "prop")->v.d, k, NULL));
    if (len) {   // dca()'s gradient lengths.
      mi_df_add(df, "dispersion", mi_numbers(mi_node_attr(x, "dispersion")->v.d, k, NULL));
      mi_df_add(df, "length",     mi_numbers(len->v.d, k, NULL));
    }
    return df;
  }

  // How well it fits, or separates the groups: the single numbers that say so.
  if (strcmp(part, "fit") == 0) {
    const char    *names[sizeof(FIT) / sizeof(FIT[0]) + 1];
    const mi_node *con = mi_node_attr(x, "constrained_eig");
    int            n   = 0;
    for (size_t k = 0; k < sizeof(FIT) / sizeof(FIT[0]); k++) {
      const mi_node *v = mi_node_attr(x, FIT[k]);
      // (Without constraints, rda() and cca() explain nothing by them.)
      if (v && mi_is_numeric(v) && v->n == 1 && !(con && !con->n && strstr(FIT[k], "r_squared"))) names[n++] = FIT[k];
    }
    names[n] = NULL;
    return n ? one_row(x, names, 1) : NULL;
  }

  int load = strcmp(part, "loadings") == 0;
  if (!load && strcmp(part, "biplot") != 0) return NULL;
  const mi_node *m = mi_node_attr(x, part);
  return m && mi_node_attr(m, "dim") && mi_int_of(mi_node_attr(m, "dim"), 0) > 0 ? mi_id_frame(m, load ? "feature" : "variable") : NULL;
}

const mi_node *mi_result_table (const mi_node *fit, const char *part) {

  const mi_node *kind = mi_node_get(mi_node_attr(fit, ".mieco"), "kind");
  const char    *own  = kind->v.s[0];
  if (strcmp(kind->v.s[kind->n - 1], "ord") == 0) return ord_table(fit, part);
  if (strcmp(own, "ord_biplot") == 0) return mi_id_frame(fit, "feature");

  if (strcmp(own, "beta_partition") == 0)       return mi_result_frame(fit, NULL);
  if (strcmp(own, "beta_partition_multi") == 0) return !mi_node_get(fit, part) ? NULL : mi_result_frame(fit, part);
  if (strcmp(own, "source") == 0) return mi_source_table(fit, part);
  if (strcmp(own, "random_forest") == 0) return mi_forest_table(fit, part);

  // coinertia(): its RV test, or its RV alone (split_rv_row()).
  if (strcmp(own, "coinertia") == 0) {
    const mi_node *v = mi_node_get(fit, part);
    if (strcmp(part, "test") == 0) {
      if (v && v->type != MI_T_NULL) return test_row(v);
      double   na  = MI_NA_REAL;
      mi_node *row = mi_df_new(1);
      mi_df_add(row, "test",      mi_string("rv_test"));
      mi_df_add(row, "stat_name", mi_string("RV"));
      mi_df_add(row, "statistic", mi_numbers(mi_node_get(fit, "rv")->v.d, 1, NULL));
      mi_df_add(row, "p_value",   mi_numbers(&na, 1, NULL));
      mi_df_add(row, "z",         mi_numbers(&na, 1, NULL));
      mi_df_add(row, "n_perm",    mi_int(0));
      mi_df_add(row, "n_samples", mi_int(mi_node_get(fit, "n")->v.i[0]));
      return row;
    }
    return !v ? NULL : mi_node_inherits(v, "data.frame") ? v : mi_id_frame(v, strstr(part, "scores") ? "sample" : "feature");
  }

  if (strcmp(own, "dysbiosis_score") == 0) return strcmp(part, "samples") == 0 ? mi_dysbiosis_table(fit) : NULL;
  if (strcmp(own, "volatility") == 0 && strcmp(part, "global") == 0) {   // one_row() of a named vector.
    const mi_node *v = mi_node_get(fit, part), *names = mi_node_attr(v, "names");
    mi_node       *df = mi_df_new(1);
    for (size_t k = 0; k < v->n; k++) mi_df_add(df, names->v.s[k], mi_numbers(v->v.d + k, 1, NULL));
    return df;
  }
  return strcmp(part, "test") == 0 ? test_row(fit) : dt_table(fit, part);
}


//======================================================
// The functions.
//======================================================
static const mi_arg_t ARGS_PCA[] = {
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"), MI_ARG_STR("pseudocount", "auto"), MI_ARG_INT("n_axes", 3),
  MI_ARG_LGL("scale", 0), MI_ARG_NULL("data"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_PCOA[] = {
  MI_ARG("dm"), MI_ARG_INT("n_axes", 3), MI_ARG_STR("correction", "none"), MI_ARG_NULL("data"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
#define SMACOF_ARGS MI_ARG("dm"), MI_ARG_INT("n_axes", 2), MI_ARG_INT("n_starts", 4), MI_ARG_INT("max_iters", 1000), MI_ARG_DBL("tol", 1e-7)
static const mi_arg_t ARGS_NMDS[] = {
  SMACOF_ARGS, MI_ARG_STR("ties", "primary"), MI_ARG_INT("seed", 0), MI_ARG_NULL("data"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_MDS[] = {
  SMACOF_ARGS, MI_ARG_INT("seed", 0), MI_ARG_NULL("data"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_CA[] = {
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_INT("n_axes", 3), MI_ARG_NULL("data"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_DCA[] = {
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_INT("n_axes", 3), MI_ARG_INT("n_segments", 26), MI_ARG_INT("n_rescales", 4),
  MI_ARG_LGL("downweight", 0), MI_ARG_NULL("data"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_DPCOA[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MI_ARG_NULL("taxa_dm"), MI_ARG_INT("margin", 1), MI_ARG_INT("n_axes", 3), MI_ARG_NULL("data"),
  MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_ORD[] = {
  { "ca",         run_ca,         ARGS_CA },
  { "dca",        run_dca,        ARGS_DCA },
  { "dpcoa",      run_dpcoa,      ARGS_DPCOA },
  { "mds",        run_mds,        ARGS_MDS },
  { "nmds",       run_nmds,       ARGS_NMDS },
  { "ord_biplot", run_ord_biplot, ARGS_BIPLOT },
  { "pca",        run_pca,        ARGS_PCA },
  { "pcoa",       run_pcoa,       ARGS_PCOA },
  { NULL, NULL, NULL }
};

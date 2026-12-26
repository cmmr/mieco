// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The functions that take a count table and return one, by name
// (plans/core_call.md, "Family B1, as built"). Ported from mieco's own R code
// (MIT, the owner's): R/normalize.r, R/rarefy.r, R/qmp.r, R/count_rollup.r,
// R/filter_features.r with R/feature_rule.r, R/percentile_norm.r with
// batch_input(), batch_design() and batch_result() of R/batch_correct.r, and
// mieco_table() and table_t() of R/mieco.r. The numbers are the kernels'.
//
// qmp_rarefy() ports the steps of rarefy_even_sampling_depth() in QMP.R
// (https://github.com/raeslab/QMP), which is:
//
//   BSD 3-Clause License
//
//   Copyright (c) 2017, Raes Lab
//   All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are met:
//
//   * Redistributions of source code must retain the above copyright notice, this
//     list of conditions and the following disclaimer.
//
//   * Redistributions in binary form must reproduce the above copyright notice,
//     this list of conditions and the following disclaimer in the documentation
//     and/or other materials provided with the distribution.
//
//   * Neither the name of the copyright holder nor the names of its
//     contributors may be used to endorse or promote products derived from
//     this software without specific prior written permission.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
//   AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
//   IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
//   DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
//   FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
//   DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
//   SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
//   CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
//   OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
//   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// Modified port: R/qmp.r says how.

#include "call_tables.h"
#include "call.h"
#include "da_tests.h"
#include "lefse.h"
#include "normalize.h"
#include "percentile_norm.h"
#include "rarefaction_curve.h"
#include "rarefy.h"
#include "stats.h"

#define S(n) ((n) == 1 ? "" : "s")


//======================================================
// Tables: a dense matrix, or cells. The result has the
// class of the input `x`, and with `keep` its other
// attributes, as R's `counts@x <- ...` leaves them.
//======================================================
typedef struct {
  int            nr, nc, n;
  const int     *i, *j;   // From 0.
  const mi_node *v;       // Their values; integers only in a table of slam's.
  const mi_node *dn;      // The dimnames, a list of 2, or NULL.
} cells_t;

static int is_slam (const mi_node *x) { return mi_node_inherits(x, "simple_triplet_matrix"); }

static int *ints (size_t n) { return (int *) mi_alloc(n + 1, sizeof(int)); }

// `all`: with those that a table's class says, or a matrix's dimensions.
static void keep_attributes (const mi_node *x, mi_node *out, int all) {
  static const char *const OWN[] = { "names", "dim", "dimnames", "class", "row.names", NULL };
  for (int a = 0; a < x->n_attr; a++) {
    int k = 0;
    while (OWN[k] && strcmp(OWN[k], x->attr_name[a]) != 0) k++;
    // (Those that begin with a dot are the binding's, but for the record.)
    if ((all || !OWN[k]) && (x->attr_name[a][0] != '.' || strcmp(x->attr_name[a], ".mieco") == 0))
      mi_set(out, x->attr_name[a], mi_result_node(x->attr[a]));
  }
}

// Dimnames without those that have no names. For no names at all, NULL; or two
// NULLs, which `[` leaves of a matrix with names (`part`).
static mi_node *tidy (const mi_node *dn, int part) {
  if (!dn || (!part && !dn->v.list[0]->n && !dn->v.list[1]->n)) return NULL;
  mi_node *out = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
  for (int k = 0; k < 2; k++) if (dn->v.list[k]->n) out->v.list[k] = mi_result_node(dn->v.list[k]);
  if (mi_node_attr(dn, "names")) mi_set(out, "names", mi_result_node(mi_node_attr(dn, "names")));
  return out;
}

static mi_node *two_names (const mi_node *rows, const mi_node *cols) {
  mi_node *dn = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
  if (rows) dn->v.list[0] = mi_result_node(rows);
  if (cols) dn->v.list[1] = mi_result_node(cols);
  return dn;
}

// Of the samples (on `margin`) and the features, with the names of `was`'s own.
static mi_node *both_names (const mi_node *was, int margin, const mi_node *samples, const mi_node *features) {
  mi_node *dn = margin == 1 ? two_names(samples, features) : two_names(features, samples);
  if (was && mi_node_attr(was, "names")) mi_set(dn, "names", mi_result_node(mi_node_attr(was, "names")));
  return dn;
}

// Those of `dn` with the names `at` of dimension `margin` (1 or 2).
static mi_node *names_at (const mi_node *dn, int margin, const int *at, int m) {
  if (!dn) return NULL;
  mi_node *out = two_names(dn->v.list[0], dn->v.list[1]);
  if (dn->v.list[margin - 1]->type != MI_T_NULL) out->v.list[margin - 1] = mi_take(dn->v.list[margin - 1], at, m);
  if (mi_node_attr(dn, "names")) mi_set(out, "names", mi_result_node(mi_node_attr(dn, "names")));
  return out;
}

// order(key), from 0, of n keys below n_keys, stable; `in`: the order before.
static int *by_key (const int *key, int n, int n_keys, const int *in) {
  int *to = ints((size_t) n_keys + 1), *out = ints((size_t) n);
  memset(to, 0, ((size_t) n_keys + 2) * sizeof(int));
  for (int e = 0; e < n; e++) to[key[e] + 1]++;
  for (int k = 0; k < n_keys; k++) to[k + 1] += to[k];
  for (int e = 0; e < n; e++) { int c = in ? in[e] : e; out[to[key[c]]++] = c; }
  return out;
}

// (A binding may give a table whose parts don't fit.)
static void read_cells (const mi_node *x, cells_t *c) {
  mi_table_t t;
  mi_table_read(x, &t);
  int n = (int) t.values->n, *i = ints((size_t) n), *j = ints((size_t) n), ok = t.i && t.i->type == MI_T_INTEGER && t.i->n == (size_t) n;
  const mi_node *by = t.p ? t.p : t.j;
  ok = ok && by && by->type == MI_T_INTEGER && by->n == (t.p ? (size_t) t.n_cols + 1 : (size_t) n);
  for (int k = 0; ok && t.p && k < t.n_cols; k++) ok = t.p->v.i[k] >= 0 && t.p->v.i[k] <= t.p->v.i[k + 1] && t.p->v.i[k + 1] <= n;
  if (!ok) mi_error("`counts` is a damaged sparse matrix.");
  if (t.p) for (int k = 0; k < t.n_cols; k++) for (int e = t.p->v.i[k]; e < t.p->v.i[k + 1]; e++) { i[e] = t.i->v.i[e]; j[e] = k; }
  else     for (int e = 0; e < n; e++) { i[e] = t.i->v.i[e] - t.base; j[e] = t.j->v.i[e] - t.base; }
  for (int e = 0; e < n; e++) if (i[e] < 0 || i[e] >= t.n_rows || j[e] < 0 || j[e] >= t.n_cols) mi_error("`counts` is a damaged sparse matrix.");
  cells_t out = { t.n_rows, t.n_cols, n, i, j, t.values, t.dimnames };
  *c = out;
}

static mi_node *sparse_table (const mi_node *x, int keep, const cells_t *c) {

  int      slam = is_slam(x), csc = mi_node_inherits(x, "dgCMatrix"), n = c->n, dims[2] = { c->nr, c->nc };
  mi_node *i  = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) n), *j = mi_node_new(mi_result_pool(), MI_T_INTEGER, csc ? (size_t) c->nc + 1 : (size_t) n);
  mi_node *dn = c->dn ? mi_result_node(c->dn) : slam ? NULL : two_names(NULL, NULL), *v, *out;
  int     *at = csc ? by_key(c->j, n, c->nc, NULL) : NULL;   // (In each column the rows increase.)
  for (int e = 0; e < n; e++) {
    i->v.i[e] = c->i[at ? at[e] : e] + slam;
    if (csc) j->v.i[c->j[e] + 1]++; else j->v.i[e] = c->j[e] + slam;
  }
  for (int k = 0; csc && k < c->nc; k++) j->v.i[k + 1] += j->v.i[k];
  if (at) v = mi_take(c->v, at, n);
  else {
    mi_node bare = *c->v;
    bare.n_attr  = 0;
    v = mi_node_copy(mi_result_pool(), &bare);
  }
  out = slam ? mi_list(6, "i", i, "j", j, "v", v, "nrow", mi_int(c->nr), "ncol", mi_int(c->nc), "dimnames", dn)
             : mi_list(5, "i", i, csc ? "p" : "j", j, "x", v, "Dim", mi_ints(dims, 2), "Dimnames", dn);
  if (slam && keep && !dn && !mi_node_get(x, "dimnames")) mi_node_attr(out, "names")->n = out->n = 5;
  mi_set(out, "class", mi_string(slam ? "simple_triplet_matrix" : csc ? "dgCMatrix" : "dgTMatrix"));
  if (keep) keep_attributes(x, out, 0);
  return out;
}

// A matrix `m` as it is, or as the values of a dgeMatrix when `x` is one.
static mi_node *dense_table (const mi_node *x, int keep, mi_node *m) {
  if (!mi_node_inherits(x, "dgeMatrix")) return m;
  const mi_node *dn  = mi_node_attr(m, "dimnames");
  mi_node       *out = mi_list(3, "x", mi_node_wrap(mi_result_pool(), MI_T_DOUBLE, m->v.any, m->n), "Dim", mi_node_attr(m, "dim"),
                               "Dimnames", dn ? (mi_node *) dn : two_names(NULL, NULL));
  mi_set(out, "class", mi_string("dgeMatrix"));
  if (keep) keep_attributes(x, out, 0);
  return out;
}

// The matrix of a dense table, whichever its class.
static mi_node *matrix_of (const mi_table_t *t) {
  mi_node *m = mi_node_wrap(NULL, t->values->type, t->values->v.any, t->values->n);
  int      dims[2] = { t->n_rows, t->n_cols };
  mi_node_set_attr(NULL, m, "dim", mi_ints(dims, 2));
  if (t->dimnames) mi_node_set_attr(NULL, m, "dimnames", (mi_node *) t->dimnames);
  return m;
}

// table_t(): the table with rows for columns.
static mi_node *turned (const mi_node *x) {

  mi_table_t t;
  mi_table_read(x, &t);
  mi_node *dn = NULL, *out;
  if (t.dimnames) {
    static const int BACK[2] = { 1, 0 };
    dn = two_names(t.dimnames->v.list[1], t.dimnames->v.list[0]);
    if (mi_node_attr(t.dimnames, "names")) mi_set(dn, "names", mi_take(mi_node_attr(t.dimnames, "names"), BACK, 2));
  }
  if (mi_node_attr(x, "dim") || mi_node_inherits(x, "dgeMatrix")) {
    int nr = t.n_rows, nc = t.n_cols, *at = ints(t.values->n);
    for (int i = 0; i < nr; i++) for (int j = 0; j < nc; j++) at[j + (size_t) i * (size_t) nc] = i + j * nr;
    mi_node bare = *t.values, *m;
    int     dims[2] = { nc, nr };
    bare.n_attr = 0;
    m = mi_take(&bare, at, nr * nc);
    mi_set(m, "dim", mi_ints(dims, 2));
    mi_set(m, "dimnames", dn);
    if (mi_node_attr(x, "dim")) {
      if (mi_node_attr(x, "class")) mi_set(m, "class", mi_result_node(mi_node_attr(x, "class")));
      keep_attributes(x, m, 0);
    }
    out = dense_table(x, 1, m);
  }
  else {
    cells_t c;
    read_cells(x, &c);
    cells_t back = { c.nc, c.nr, c.n, c.j, c.i, c.v, dn };
    out = sparse_table(x, 1, &back);
    if (is_slam(x) && !dn && out->n == 6) mi_node_attr(out, "names")->n = out->n = 5;   // (`y$dimnames <- NULL`)
  }
  mi_node_set_attr(mi_result_pool(), out, ".mieco", NULL);
  return out;
}

mi_node *mi_table_result (const mi_frame_t *f, mi_node *x, const char *norm) {
  static const char *const KIND[] = { "table", NULL }, *const BASE[] = { "matrix", "array", NULL };
  if (f->margin == 2 && mi_node_attr(mi_frame_value(f, "counts"), ".object")) x = turned(x);
  mi_node *cls = mi_node_attr(x, "class");
  mi_new_mieco(f, x, KIND, NULL, norm, BASE);
  if (cls) mi_node_set_attr(mi_result_pool(), x, "class", cls);
  return x;
}

mi_node *mi_named (mi_node *x, const mi_node *names) {
  mi_node_set_attr(mi_result_pool(), x, "names", names ? mi_result_node(names) : NULL);
  return x;
}


//======================================================
// The input.
//======================================================
int mi_n_features (const mi_frame_t *f) { return f->margin == 1 ? f->counts.n_cols : f->counts.n_rows; }
int mi_n_samples  (const mi_frame_t *f) { return f->margin == 1 ? f->counts.n_rows : f->counts.n_cols; }

void mi_check_values (const mi_frame_t *f, int what) {
  const mi_node *x = f->counts.values;
  if (what & MI_V_NUMERIC) mi_assert_numeric_counts(f);
  if (x->type == MI_T_LIST) mi_error("default method not implemented for type 'list'");
  size_t        n;
  const double *v = mi_table_values(&f->counts, &n);
  if (!(what & MI_V_SUMMED) && x->type == MI_T_DOUBLE) { v = x->v.d; n = x->n; }
  int finite = v != NULL, negative = 0;
  for (size_t k = 0; finite && k < n; k++) { finite = mi_isfinite(v[k]); negative |= v[k] < 0; }
  if ((what & MI_V_FINITE) && !finite)   mi_input_error("counts", NULL, "`counts` must not contain NA, NaN, or infinite values.");
  if ((what & MI_V_NONNEG) && negative)  mi_input_error("counts", NULL, "`counts` must not contain negative values.");
}

// table_output(): the ecomatrix in the form of the table `x`, or as a `plain`
// matrix. `z0`: each sample's value for a zero, or NULL.
static mi_node *table_output (const mi_node *x, const mi_table_t *t, int margin, const ecomatrix_t *em, int plain, const double *z0) {
  if (plain || t->form == MI_TABLE_DENSE) {
    mi_node *m = mi_matrix(NULL, t->n_rows, t->n_cols, NULL, NULL);
    ecomatrix_dense(em, margin, z0, m->v.d);
    mi_set(m, "dimnames", tidy(t->dimnames, 0));
    return plain ? m : dense_table(x, 1, m);
  }
  int     *i = ints((size_t) em->nnz), *j = ints((size_t) em->nnz);
  double  *v = (double *) mi_alloc((size_t) em->nnz + 1, sizeof(double));
  ecomatrix_triplets(em, margin, i, j, v);
  cells_t  c = { t->n_rows, t->n_cols, em->nnz, i, j, mi_node_wrap(NULL, MI_T_DOUBLE, v, (size_t) em->nnz), t->dimnames };
  return sparse_table(x, !is_slam(x), &c);
}


//======================================================
// normalize()
//======================================================
#define NORM_LIST "'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'log', 'chisq', 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', or 'none'."

static mi_node *run_normalize (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "normalize", args);
  const mi_node *norm = mi_frame_value(&f, "norm");
  if (!norm) mi_input_error("norm", NULL, "`norm` is required: " NORM_LIST);
  if (norm->type != MI_T_STRING || norm->n != 1 || !norm->v.s[0]) mi_input_error("norm", NULL, "`norm` must be one of " NORM_LIST);
  mi_check_arg(&f, "counts");
  mi_check_values(&f, MI_V_FINITE);
  mi_check_arg(&f, "norm");
  mi_check_arg(&f, "pseudocount");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");

  int    logs  = f.norm == NORM_CLR || f.norm == NORM_LOG;
  double cells = (double) f.counts.n_rows * f.counts.n_cols;
  if (logs && cells > 1e8) // # nocov start: a table of gigabytes
    mi_warning("normalize(norm = \"%s\") gives a dense %d x %d matrix (%.1f GB). beta_div(), pca() and envfit() accept it as `norm` without the copy.",
               mi_norm_id(f.norm), f.counts.n_rows, f.counts.n_cols, cells * 8 / 1e9); // # nocov end

  init_n_ptrs(10);
  ecomatrix_t *em = mi_table_matrix(&f.counts, f.margin);
  if (f.norm) normalize(em, f.norm, f.cpus, f.pseudocount, NULL);
  mi_node *out = table_output(mi_frame_value(&f, "counts"), &f.counts, f.margin, em, logs, logs ? em->clr_vec : NULL);
  free_all();
  return mi_table_result(&f, out, f.norm == NORM_NONE ? NULL : mi_norm_id(f.norm));
}


//======================================================
// rarefy()
//======================================================

// The table's values as doubles.
static const double *numbers (const mi_node *x) {
  mi_node y = *x;
  if (y.type == MI_T_LOGICAL) y.type = MI_T_INTEGER;
  return mi_doubles(&y);
}

// .Call(C_rarefy, ...): the table with every sample of more than its `depth` (one,
// or one per sample) drawn down to it. With `drop`, without the samples of
// less, as m[sums >= depth, ] leaves it.
mi_node *mi_rarefied (const mi_frame_t *f, const int *depth, int n_depth, int seed, int drop) {

  const mi_node    *x = mi_frame_value(f, "counts");
  const mi_table_t *t = &f->counts;
  int       margin = f->margin, ns = mi_n_samples(f), D = mi_n_features(f), n = (int) t->values->n, dense = t->form == MI_TABLE_DENSE, m = 0;
  double   *val = (double *) numbers(t->values), *res = (double *) mi_alloc((size_t) n + 1, sizeof(double)), *sum = (double *) mi_alloc((size_t) ns + 1, sizeof(double));
  uint32_t *target = (uint32_t *) mi_alloc((size_t) n_depth, sizeof(uint32_t));
  cells_t   c = { 0 };
  int      *at = ints((size_t) ns), *to = ints((size_t) ns);
  for (int s = 0; s < n_depth; s++) target[s] = (uint32_t) depth[s];
  if (n) memcpy(res, val, (size_t) n * sizeof(double));

  init_n_ptrs(10);
  if (dense) rarefy_matrix(target, n_depth, (uint64_t) seed, margin, val, res, ns, D, f->cpus);
  else {
    read_cells(x, &c);
    if (t->p && margin == 2) rarefy_by_sample(target, n_depth, (uint64_t) seed, t->p->v.i, val, res, ns, f->cpus);
    else rarefy_triplets(target, n_depth, (uint64_t) seed, 0, (int *) (margin == 1 ? c.i : c.j), val, res, n, ns, f->cpus);
  }
  free_all();

  // The samples kept: at[] of the ns, and each one's new place.
  memset(sum, 0, (size_t) ns * sizeof(double));
  for (int e = 0; e < n; e++) sum[dense ? (margin == 1 ? e % ns : e / D) : margin == 1 ? c.i[e] : c.j[e]] += res[e];
  for (int s = 0; s < ns; s++) {
    to[s] = drop && !(sum[s] >= depth[n_depth == 1 ? 0 : s]) ? -1 : m;
    if (to[s] >= 0) at[m++] = s;
  }

  mi_node *v = mi_node_wrap(NULL, MI_T_DOUBLE, res, (size_t) n);
  if (dense) {
    mi_table_t own = *t;
    own.values  = v;
    mi_node *y  = matrix_of(&own), *out;
    int      s4 = mi_node_inherits(x, "dgeMatrix");
    if (drop && !(s4 && m == ns)) {
      out = mi_take_rows(y, at, m, margin);
      mi_node_set_attr(mi_result_pool(), out, "dimnames", tidy(mi_node_attr(out, "dimnames"), 1));
      return dense_table(x, 0, out);
    }
    out = mi_node_copy(mi_result_pool(), mi_node_attr(x, "dim") ? v : y);
    if (mi_node_attr(x, "dim")) keep_attributes(x, out, 1);
    return dense_table(x, 1, out);
  }

  // What is left of the cells.
  int  slam = is_slam(x), all = !drop || (m == ns && !slam), *i = ints((size_t) n), *j = ints((size_t) n), k = 0;
  for (int e = 0; e < n; e++) {
    int s = to[margin == 1 ? c.i[e] : c.j[e]];
    if (res[e] == 0 || s < 0) continue;
    i[k]     = margin == 1 ? s : c.i[e];
    j[k]     = margin == 1 ? c.j[e] : s;
    res[k++] = res[e];
  }
  if (!all) {
    // `[` of a dgTMatrix sorts its cells, and sums those given twice, which
    // slam's refuses.
    int  nr = margin == 1 ? m : c.nr, nc = margin == 1 ? c.nc : m, w = -1;
    int *o  = by_key(j, k, nc, by_key(i, k, nr, NULL)), *si = ints((size_t) k), *sj = ints((size_t) k);
    double *sv = (double *) mi_alloc((size_t) k + 1, sizeof(double));
    for (int e = 0; e < k; e++) {
      int a = o[e], again = w >= 0 && si[w] == i[a] && sj[w] == j[a];
      if (again && slam) mi_error("Duplicate (i, j) pairs are not allowed.");
      if (!again) { si[++w] = i[a]; sj[w] = j[a]; sv[w] = 0; }
      sv[w] += res[a];
    }
    if (!slam) { i = si; j = sj; res = sv; k = w + 1; }
    c.nr = nr;
    c.nc = nc;
    c.dn = names_at(c.dn, margin, at, m);
    if (c.dn && !m) {
      if (slam && !c.dn->v.list[2 - margin]->n) c.dn = NULL;
      else ((mi_node *) c.dn)->v.list[margin - 1] = mi_node_null(mi_result_pool());
    }
  }
  c.n = k; c.i = i; c.j = j;
  c.v = mi_node_wrap(NULL, MI_T_DOUBLE, res, (size_t) k);
  return sparse_table(x, all, &c);
}

// auto_depth() and say_auto_depth()
static int cmp_double (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

int mi_auto_depth (mi_frame_t *f, const double *sums, int n) {
  double *s = (double *) mi_alloc((size_t) n + 1, sizeof(double)), total = mi_sum(sums, (size_t) n, 0);
  int     k = 0;
  memcpy(s, sums, (size_t) n * sizeof(double));
  qsort(s, (size_t) n, sizeof(double), cmp_double);
  while (k < n - 1 && !(s[k] * (n - k) >= 0.1 * total)) k++;
  if (fabs(s[k]) > INT_MAX) mi_input_error("depth", NULL, "The depth that mieco would choose is above %d: give `depth`.", INT_MAX);
  mi_say_chosen(f, "depth", mi_text("depth = %d: the smallest that keeps 10%% of the observations.", (int) s[k]), mi_int((int) s[k]));
  return (int) s[k];
}

double *mi_sample_sums (const mi_frame_t *f) {
  int     ns = mi_n_samples(f);
  double *sums = (double *) mi_alloc((size_t) ns + 1, sizeof(double));
  cells_t c;
  if (f->counts.form != MI_TABLE_DENSE) read_cells(mi_frame_value(f, "counts"), &c);   // (An error if it is damaged.)
  init_n_ptrs(10);
  ecomatrix_t *em = mi_table_matrix(&f->counts, f->margin);
  for (int s = 0; s < ns; s++) sums[s] = mi_sum(em->val_vec + em->pos_vec[s], (size_t) (em->pos_vec[s + 1] - em->pos_vec[s]), 0);
  free_all();
  return sums;
}

// rarefy_sizes(): the kernel numbers a sample's observations by integers.
static void rarefy_sizes (const mi_frame_t *f, const double *sums) {
  const mi_node *names = mi_table_names(&f->counts, f->margin);
  int ns = mi_n_samples(f), m = 0, *at = ints((size_t) ns);
  for (int s = 0; s < ns; s++) if (sums[s] > INT_MAX) at[m++] = s;
  if (!m) return;
  mi_node *who = mi_node_new(NULL, names ? MI_T_STRING : MI_T_INTEGER, (size_t) m);
  for (int k = 0; k < m; k++) if (names) who->v.s[k] = names->v.s[at[k]]; else who->v.i[k] = at[k] + 1;
  mi_condition_t c = { mi_text("A sample of more than %d observations can't be rarefied: %s. Are these counts of reads?", INT_MAX, mi_whose(at, m, names)),
                       NULL, "counts", who, NULL, 0, 0 };
  mi_raise(&c);
}

static mi_node *run_rarefy (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "rarefy", args);
  mi_validate_args(&f);
  mi_step_gate(&f, "rarefy", "rarefying");
  mi_assert_integer_counts(&f);
  const mi_node *want = mi_frame_value(&f, "depth"), *cover = mi_frame_value(&f, "coverage"), *times = mi_frame_value(&f, "times");
  const mi_node *samples = mi_table_names(&f.counts, f.margin);
  int ns = mi_n_samples(&f), n_depth = 1, chosen = mi_is_auto(want), covered = cover->type != MI_T_NULL;
  int drop = mi_frame_value(&f, "drop")->v.i[0], warn = mi_frame_value(&f, "warn")->v.i[0], *depth = ints((size_t) ns);
  if (covered && !chosen) mi_input_error(NULL, NULL, "Give `depth` or `coverage`, not both.");
  if (mi_any_negative(&f)) mi_input_error("counts", NULL, "`counts` must not contain negative values.");
  const double *sums = mi_sample_sums(&f);
  rarefy_sizes(&f, sums);

  if (covered) {
    double cov;
    mi_one_number(cover, &cov);
    init_n_ptrs(10);
    coverage_depth(mi_table_matrix(&f.counts, f.margin), cov, f.cpus, depth);
    free_all();
    n_depth = ns;
  }
  else if (!chosen) {
    if (want->n > 1) want = mi_sample_values(&f, "depth", samples ? samples->v.s : NULL, ns, "`counts`");
    n_depth = (int) want->n;
    memcpy(depth, mi_integers(want), want->n * sizeof(int));
  }
  if (chosen && !covered) depth[0] = mi_auto_depth(&f, sums, ns);
  if (warn) {
    const char *action = drop ? "dropped" : "returned unrarefied";
    double      cov;
    int         few = 0;
    for (int s = 0; s < ns; s++) few += sums[s] < depth[n_depth == 1 ? 0 : s];
    if (few && mi_one_number(cover, &cov)) mi_warning("%d samples have an estimated coverage below %s and will be %s.", few, mi_format(cov), action);
    else if (few && n_depth == 1) mi_warning("%d samples have fewer than %d observations and will be %s.", few, depth[0], action);
    else if (few) mi_warning("%d samples have fewer observations than their `depth` and will be %s.", few, action);
  }

  if (times->type == MI_T_NULL) return mi_table_result(&f, mi_rarefied(&f, depth, n_depth, f.seed, drop), "rarefy");
  int      R   = mi_int_of(times, 0);
  mi_node *all = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) R);
  for (int r = 0; r < R; r++) {
    double seed = fmod(f.seed + 2147483647.0 + (r + 1), 4294967296.0) - 2147483648.0;
    if (seed == -2147483648.0) mi_warning("NAs introduced by coercion to integer range");
    all->v.list[r] = mi_table_result(&f, mi_rarefied(&f, depth, n_depth, (int) seed, drop), "rarefy");
  }
  return all;
}


//======================================================
// Values of the samples: `load`, `batch`, `groups`.
//======================================================
static const char *const *labels_of (const mi_frame_t *f) {
  const mi_node *s = mi_table_names(&f->counts, f->margin);
  return s ? s->v.s : NULL;
}

static const mi_node *sample_values (const mi_frame_t *f, const char *arg, const char *no_data) {
  const mi_node *data = mi_frame_value(f, "data");
  if (data->type != MI_T_NULL && !mi_node_inherits(data, "data.frame") && !mi_node_attr(data, "dim")) mi_input_error("data", NULL, "%s", no_data);
  return mi_sample_values(f, arg, labels_of(f), mi_n_samples(f), "`counts`");
}

// The column of `data` that the argument names, or NULL.
static const char *column_of (const mi_frame_t *f, const char *arg) {
  const mi_node   *v = mi_frame_value(f, arg);
  mi_data_t        d;
  mi_formula_err_t err;
  return v->type == MI_T_STRING && v->n == 1 && v->v.s[0] && !mi_data_read(mi_frame_value(f, "data"), &d, &err) && d.node &&
         mi_data_column(d.node, v->v.s[0]) ? v->v.s[0] : NULL;
}

// ... or would name: `batch` and `groups` of one string.
static const char *of_one (const mi_frame_t *f, const char *arg) {
  const mi_node *v = mi_frame_value(f, arg);
  return v->type == MI_T_STRING && v->n == 1 ? v->v.s[0] : NULL;
}

// The error for those that are missing: `what` ("`load`") has none, `why`.
static void none_missing (const mi_frame_t *f, const mi_node *v, const char *arg, const char *what, const char *column, const char *why) {
  int *at = ints(v->n), m = 0;
  for (size_t k = 0; k < v->n; k++) if (mi_is_missing(v, k)) at[m++] = (int) k;
  if (!m) return;
  const mi_node *samples = mi_table_names(&f->counts, f->margin), *own = mi_node_attr(v, "names");
  const char    *who = mi_whose(at, m, samples);
  mi_node       *bad = samples ? mi_take(samples, at, m) : mi_ints(at, m);   // By number, from 1, when they have no names.
  if (!samples && own) mi_named(bad, mi_take(own, at, m));
  for (int k = 0; k < m && !samples; k++) bad->v.i[k]++;
  mi_condition_t c = { NULL, "mieco_na_error", arg, bad, column ? mi_string(column) : NULL, 0, 0 };
  c.text = mi_text("%s has missing values (NA) for %d sample%s: %s. %s", what, m, S(m), who, why);
  mi_raise(&c);
}


//======================================================
// qmp_scale() and qmp_rarefy()
//======================================================

// Refuses samples without counts, which have no composition to scale.
static void none_empty (const mi_frame_t *f, const double *totals) {
  int n = mi_n_samples(f), *at = ints((size_t) n), m = 0;
  for (int s = 0; s < n; s++) if (totals[s] <= 0) at[m++] = s;
  if (m) mi_input_error(NULL, NULL, "%d sample%s in `counts` %s empty (no counts): %s", m, S(m), m == 1 ? "is" : "are",
                        mi_whose(at, m, mi_table_names(&f->counts, f->margin)));
}

// qmp_input(): each sample's load.
static const double *read_load (mi_frame_t *f, int rare) {

  mi_check_arg(f, "counts");
  if (rare) mi_step_gate(f, "rarefy", "rarefying");
  mi_step_gate(f, "qmp", "scaling to a microbial load (QMP)");
  mi_check_arg(f, "margin");
  mi_check_arg(f, "cpus");
  mi_check_values(f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG);
  return mi_load_read(f);
}

const double *mi_load_read (const mi_frame_t *f) {
  const mi_node *load = mi_frame_value(f, "load");
  if (!load || load->type == MI_T_NULL) mi_input_error("load", NULL, "`load` is required: one value per sample, or a column name of `data`.");
  const mi_node *v   = sample_values(f, "load", "`data` must be a data.frame.");
  const char    *col = column_of(f, "load"), *what = col ? mi_text("`data` column '%s'", col) : "`load`";
  if (!mi_is_numeric(v)) mi_input_error("load", NULL, "%s must be numeric: each sample's total microbial load.", what);
  none_missing(f, v, col ? "data" : "load", what, col ? col : "load",
               "Absolute abundances are returned for every sample of `counts`, so none is left out: give each sample its load, or remove those samples first.");
  const double *x = mi_doubles(v);
  int          *at = ints(v->n), m = 0;
  for (size_t k = 0; k < v->n; k++) if (!mi_isfinite(x[k]) || x[k] <= 0) at[m++] = (int) k;
  if (m) mi_input_error("load", NULL, "%s must be finite and greater than 0, but is not for %d sample%s: %s", what, m, S(m),
                        mi_whose(at, m, mi_table_names(&f->counts, f->margin)));
  return x;
}

// .Call(C_qmp_scale, ...) of the table `x`, and its table_output().
static mi_node *scaled (const mi_frame_t *f, const mi_node *x, const double *load, double *totals) {
  mi_table_t t;
  mi_table_read(x, &t);
  init_n_ptrs(10);
  ecomatrix_t *em = mi_table_matrix(&t, f->margin);
  qmp_scale(em, load, f->cpus, totals);
  mi_node *out = table_output(x, &t, f->margin, em, 0, NULL);
  free_all();
  return out;
}

static mi_node *run_qmp_scale (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "qmp_scale", args);
  const double *load   = read_load(&f, 0);
  double       *totals = (double *) mi_alloc((size_t) mi_n_samples(&f) + 1, sizeof(double));
  mi_node      *out    = scaled(&f, mi_frame_value(&f, "counts"), load, totals);
  none_empty(&f, totals);
  return mi_table_result(&f, out, "qmp");
}

static mi_node *run_qmp_rarefy (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "qmp_rarefy", args);
  const double *load = read_load(&f, 1);
  mi_check_arg(&f, "seed");
  mi_assert_integer_counts(&f);
  const double *totals = mi_sample_sums(&f);
  none_empty(&f, totals);
  rarefy_sizes(&f, totals);

  // The reads to keep of each sample: as many per unit of its load as the
  // sample with the fewest has. A hair below a whole number is that number.
  int      n = mi_n_samples(&f), *target = ints((size_t) n), *at = ints((size_t) n), m = 0;
  mi_node *depths = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  double   least  = INFINITY;
  for (int s = 0; s < n; s++) {
    depths->v.d[s] = totals[s] / load[s];
    if (depths->v.d[s] < least) least = depths->v.d[s];
  }
  for (int s = 0; s < n; s++) {
    double x = least * load[s], near = rint(x);
    x = fabs(x - near) <= 1e-9 * (near > 1 ? near : 1) ? near : floor(x);
    if (x > totals[s]) x = totals[s];
    if (x < 1) at[m++] = s;
    target[s] = (int) x;
  }
  const mi_node *samples = mi_table_names(&f.counts, f.margin);
  if (m)
    mi_input_error(NULL, NULL, "%d sample%s would be rarefied to 0 reads (%s): %s load is too small for the smallest sampling depth (%g reads per unit of "
                   "load). Check %s load, or remove %s.", m, S(m), mi_whose(at, m, samples), m == 1 ? "its" : "their", least, m == 1 ? "its" : "their", m == 1 ? "it" : "them");

  mi_node *out = scaled(&f, mi_rarefied(&f, target, n, f.seed, 0), load, (double *) mi_alloc((size_t) n + 1, sizeof(double)));
  mi_set(out, "sampling_depth", mi_named(depths, samples));
  mi_set(out, "target",         mi_named(mi_ints(target, n), samples));
  f.prior_norm = mi_norm_and(f.prior_norm, "rarefy");
  return mi_table_result(&f, out, "qmp");
}


//======================================================
// count_rollup()
//======================================================
static mi_node *run_rollup (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "count_rollup", args);
  const mi_node *x = mi_frame_value(&f, "counts"), *groups = mi_frame_value(&f, "feature_groups");
  if (!groups) mi_input_error("feature_groups", NULL, "`feature_groups` is required: the group of each feature of `counts`.");
  groups = mi_feature_rank(groups, x);
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  mi_step_gate(&f, "rollup", "summing features");

  const mi_node *features = mi_table_names(&f.counts, 3 - f.margin), *samples = mi_table_names(&f.counts, f.margin);
  int            n = mi_n_samples(&f), D = mi_n_features(&f), by_row = f.margin == 1;
  mi_feature_groups_t g;
  mi_feature_groups(groups, NULL, features ? features->v.s : NULL, D, &g);

  lefse_clades_t r;
  init_n_ptrs(10);
  lefse_clades(mi_table_matrix(&f.counts, f.margin), g.index, 1, g.n_groups, NULL, 0, f.cpus, &r, (double *) mi_alloc((size_t) n + 1, sizeof(double)));
  free_all();
  mi_node *dn = both_names(NULL, f.margin, samples, mi_strings(g.labels, g.n_groups)), *out;
  int      nr = by_row ? n : g.n_groups, nc = by_row ? g.n_groups : n;
  int nnz = 0;   // (Values of both signs may add up to 0.)
  for (int e = 0; e < r.nnz; e++) if (r.v[e] != 0) { r.i[nnz] = r.i[e] - 1; r.j[nnz] = r.j[e] - 1; r.v[nnz++] = r.v[e]; }
  r.nnz = nnz;
  if (f.counts.form == MI_TABLE_DENSE) {
    mi_node *m = mi_matrix(NULL, nr, nc, NULL, NULL);
    for (int e = 0; e < r.nnz; e++) m->v.d[by_row ? r.i[e] + (size_t) r.j[e] * (size_t) nr : r.j[e] + (size_t) r.i[e] * (size_t) nr] = r.v[e];
    mi_set(m, "dimnames", dn);
    out = dense_table(x, 1, m);
  }
  else {
    cells_t c = { nr, nc, r.nnz, by_row ? r.i : r.j, by_row ? r.j : r.i, mi_node_wrap(NULL, MI_T_DOUBLE, r.v, (size_t) r.nnz), dn };
    out = sparse_table(x, !is_slam(x), &c);
  }
  if (!mi_node_attr(out, "dim")) mi_node_set_attr(mi_result_pool(), out, "tree", NULL);
  return mi_table_result(&f, out, NULL);
}


//======================================================
// filter_features(), by the rule of R/feature_rule.r.
//======================================================

// detection, prevalence and total: a number of at least 0.
static double threshold (const mi_frame_t *f, const char *arg) {
  const mi_node *x = mi_frame_value(f, arg);
  double         v;
  int            p = arg[0] == 'p', ok = !mi_node_attr(x, "dim") && mi_one_number(x, &v) && v >= 0 && (p || mi_isfinite(v));
  if (ok && p && v >= 1 && mi_isfinite(v)) ok = floor(v) == v;
  if (!ok)
    mi_input_error(arg, NULL, "`%s` must be a single number of at least 0: %s", arg,
                   p             ? "a fraction below 1 (a share of the samples), a whole number of samples (1 or more), or Inf (every sample)."
                   : arg[0] == 'd' ? "0 (any non-zero value), a fraction below 1 (a share of each sample's total), or 1 or more (in the table's units)."
                                   : "0 (no condition), a fraction below 1 (a share of the table's total), or 1 or more (a feature's sum, in the table's units).");
  return v;
}

static int is_share (double x) { return x > 0 && x < 1; }

// fr_text(): the rule in words.
static const char *rule_text (double detection, double prevalence, double need, int n, double total) {
  const char *tot = total == 0 ? "" : is_share(total) ? mi_text("total >= %s%% of the table", mi_as_character(100 * total)) : mi_text("total >= %s", mi_as_character(total));
  if (prevalence == 0) return total == 0 ? "none (prevalence = 0)" : tot;
  const char *det = detection == 0 ? "> 0" : detection < 1 ? mi_text(">= %s%% of the sample", mi_as_character(100 * detection)) : mi_text(">= %s", mi_as_character(detection));
  const char *in  = isinf(prevalence) ? mi_text("every sample (%d of %d)", n, n)
                  : prevalence < 1 ? mi_text(">= %s%% of samples (%s of %d)", mi_as_character(100 * prevalence), mi_as_character(need), n)
                  : mi_text(">= %s %s", mi_as_character(prevalence), prevalence == 1 ? "sample" : "samples");
  return mi_text("%s in %s%s%s", det, in, total == 0 ? "" : ", ", tot);
}

// ff_table(): the table with the K features `at`, those that keep[] marks, and
// with `other` the sums of the rest.
static mi_node *kept_features (const mi_frame_t *f, const char *keep, const int *at, int K, int other) {

  const mi_node    *x = mi_frame_value(f, "counts"), *names = mi_table_names(&f->counts, 3 - f->margin), *samples = mi_table_names(&f->counts, f->margin);
  const mi_table_t *t = &f->counts;
  int  n = mi_n_samples(f), D = mi_n_features(f), by_row = f->margin == 1, dense = t->form == MI_TABLE_DENSE, slam = is_slam(x);
  cells_t c;

  // The names of the features kept, and "Other".
  mi_node *fn = names ? mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) (K + other)) : NULL;
  if (!fn && other) fn = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) K + 1);
  for (int k = 0; fn && k < K; k++) fn->v.s[k] = names ? mi_pool_string(mi_result_pool(), names->v.s[at[k]]) : "";
  if (other) fn->v.s[K] = "Other";

  // Each sample's values of the features left out, in order, and their sum.
  double *sum = (double *) mi_alloc((size_t) n + 1, sizeof(double));
  char   *any = (char *) mi_alloc((size_t) n + 1, 1);
  if (!dense) read_cells(x, &c);
  const double *v = numbers(t->values);
  if (other) {
    int     m = (int) t->values->n, *s = ints((size_t) m), *who = ints((size_t) m), k = 0, *o;
    double *y = (double *) mi_alloc((size_t) m + 1, sizeof(double));
    memset(any, 0, (size_t) n + 1);
    for (int e = 0; e < m; e++) {
      int r = dense ? e % t->n_rows : c.i[e], q = dense ? e / t->n_rows : c.j[e];
      if (!keep[by_row ? q : r]) { who[k] = e; s[k++] = by_row ? r : q; }
    }
    o = by_key(s, k, n, NULL);
    for (int e = 0, from = 0; e < k; e++) {
      y[e] = v[who[o[e]]];
      if (e + 1 < k && s[o[e + 1]] == s[o[e]]) continue;
      sum[s[o[e]]] = mi_sum(y + from, (size_t) (e + 1 - from), 0);
      any[s[o[e]]] = 1;
      from = e + 1;
    }
  }

  if (dense) {
    mi_node *y = matrix_of(t), *out;
    if (t->values->type == MI_T_LOGICAL) y = mi_matrix(v, t->n_rows, t->n_cols, NULL, NULL);
    mi_node_set_attr(NULL, y, "dimnames", NULL);
    out = mi_take_rows(y, at, K, 3 - f->margin);
    if (other) {
      int      nr = by_row ? n : K + 1, nc = by_row ? K + 1 : n;
      mi_node *all = mi_matrix(NULL, nr, nc, NULL, NULL);
      const double *w = numbers(out);
      for (int k = 0; k < K; k++) for (int s = 0; s < n; s++) {
        if (by_row) all->v.d[s + (size_t) k * (size_t) n] = w[s + (size_t) k * (size_t) n];
        else        all->v.d[k + (size_t) s * (size_t) nr] = w[k + (size_t) s * (size_t) K];
      }
      for (int s = 0; s < n; s++) all->v.d[by_row ? s + (size_t) K * (size_t) n : K + (size_t) s * (size_t) nr] = sum[s];
      out = all;
    }
    mi_set(out, "dimnames", tidy(both_names(other ? NULL : t->dimnames, f->margin, samples, fn), t->dimnames && !other));
    return dense_table(x, 1, out);
  }

  // Sparse: the stored cells of the features kept, then the sums.
  int   m = c.n, *i = ints((size_t) (m + n)), *j = ints((size_t) (m + n)), *to = ints((size_t) D), *from = ints((size_t) (m + n)), k = 0;
  for (int q = 0; q < K; q++) to[at[q]] = q;
  for (int e = 0; e < m; e++) {
    int q = by_row ? c.j[e] : c.i[e], s = by_row ? c.i[e] : c.j[e];
    if (!keep[q]) continue;
    i[k]      = by_row ? s : to[q];
    j[k]      = by_row ? to[q] : s;
    from[k++] = e;
  }
  mi_node bare = *t->values, *w;
  bare.n_attr  = 0;
  int left = k;
  for (int s = 0; other && s < n; s++) if (any[s] && sum[s] != 0) { i[k] = by_row ? s : K; j[k] = by_row ? K : s; from[k++] = s; }
  w = mi_take(&bare, from, k);
  for (int e = left; e < k; e++) { if (w->type == MI_T_DOUBLE) w->v.d[e] = sum[from[e]]; else w->v.i[e] = mi_isnan(sum[from[e]]) ? MI_NA_INT : (int) sum[from[e]]; }

  cells_t out = { by_row ? n : K + other, by_row ? K + other : n, k, i, j, w, NULL };
  if (t->dimnames || !slam || other) out.dn = both_names(t->dimnames, f->margin, samples, fn);
  return sparse_table(x, 1, &out);
}

// A data frame whose rows were taken: its row names and class come last.
static mi_node *in_order (mi_node *df) {
  mi_node *cls = mi_node_attr(df, "class");
  mi_df_built(df);
  mi_node_set_attr(mi_result_pool(), df, "class", NULL);
  mi_set(df, "class", cls);
  return df;
}

// A data frame of `cols` (a list), whatever their names.
static mi_node *frame_of (int n, const mi_node *cols, const char *const *names) {
  mi_node *df = mi_df_new(n);
  df->v.list  = cols->v.list;
  df->n       = cols->n;
  mi_set(df, "names", mi_strings(names, (int) cols->n));
  return df;
}

// ff_data_frame(): the same of the data frame that the binding made the table of.
static mi_node *kept_columns (const mi_frame_t *f, const mi_node *x, const char *keep, const int *at, int K, int other) {
  int n = mi_n_samples(f), D = mi_n_features(f), by_row = f->margin == 1, m = 0;
  mi_node *out, *rest = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  const double *v = numbers(f->counts.values);
  double *y = (double *) mi_alloc((size_t) D + 1, sizeof(double));
  for (int s = 0; other && s < n; s++, m = 0) {
    for (int j = 0; j < D; j++) if (!keep[j]) y[m++] = v[by_row ? s + (size_t) j * (size_t) n : j + (size_t) s * (size_t) D];
    rest->v.d[s] = mi_sum(y, (size_t) m, 0);
  }
  if (by_row) {
    const char **names = (const char **) mi_alloc((size_t) K + 1, sizeof(char *));
    mi_node     *cols  = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) K);
    for (int k = 0; k < K; k++) {
      cols->v.list[k] = mi_result_node(x->v.list[at[k]]);
      names[k]        = mi_data_name(x, at[k]);
    }
    out = frame_of(n, cols, mi_make_unique(names, K));
    if (other) mi_df_add(out, "Other", rest);
    mi_set(out, "row.names", mi_result_node(mi_node_attr(x, "row.names")));
    if (!other) mi_df_built(out);
    return out;
  }
  mi_samples_t all;
  mi_samples_read(f, x, "x", 0, &all);
  if (!other) {
    // (Its row names stay integers, 1 .. n or others; and are the last but one.)
    mi_node *rn = mi_node_attr(x, "row.names");
    int      own = rn->type == MI_T_INTEGER;
    if (own) all.labels = NULL;
    out = (mi_node *) mi_samples_keep(&all, keep);
    for (int j = 0; own && j < D && rn->n == (size_t) D; j++) if (rn->v.i[j] != j + 1) { mi_set(out, "row.names", mi_take(rn, at, K)); break; }
    return in_order(out);
  }
  // rbind() with one more row, of doubles.
  mi_node *cols = mi_node_new(mi_result_pool(), MI_T_LIST, x->n), *rows;
  const char **own = (const char **) mi_alloc((size_t) K + 1, sizeof(char *));
  for (int k = 0; k < K; k++) own[k] = all.labels ? all.labels[at[k]] : mi_text("%d", at[k] + 1);
  own[K] = "Other";
  for (size_t c = 0; c < x->n; c++) {
    const double *w = numbers(x->v.list[c]);
    mi_node      *col = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) K + 1);
    for (int k = 0; k < K; k++) col->v.d[k] = w[at[k]];
    col->v.d[K] = rest->v.d[c];
    cols->v.list[c] = col;
  }
  rows = frame_of(K + 1, cols, mi_node_attr(x, "names")->v.s);
  mi_df_row_names(rows, own);
  if (K) keep_attributes(x, rows, 0);   // (rbind() has those of the first table with rows.)
  return in_order(rows);
}

static mi_node *run_filter (const mi_node *args) {

  static const char *const VALUES[] = { "table", "logical", "names" };
  mi_frame_t f;
  mi_frame_begin(&f, "filter_features", args);
  const mi_node *x = mi_frame_value(&f, "counts"), *other = mi_frame_value(&f, "other"), *value = mi_frame_value(&f, "value");
  if (!x) mi_error("argument \"counts\" is missing, with no default");   // (R's own words.)
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  int kind = -1;
  for (int k = 0; k < 3 && value->type == MI_T_STRING && value->n == 1 && value->v.s[0]; k++) if (mi_starts(value->v.s[0], VALUES[k])) kind = k;
  if (kind < 0) mi_input_error("value", NULL, "`value` must be one of \"table\", \"logical\", \"names\".");
  if (other->type != MI_T_LOGICAL || other->n != 1 || other->v.i[0] == MI_NA_INT) mi_input_error("other", NULL, "`other` must be TRUE or FALSE.");
  double detection = threshold(&f, "detection"), prevalence = threshold(&f, "prevalence"), total = threshold(&f, "total");
  int    share = is_share(detection), part = is_share(total);
  if (share || part) mi_step_gate(&f, "percent", "`norm = 'percent'`");

  // Numbers; a missing one is not detected.
  mi_assert_numeric_counts(&f);
  size_t        nv;
  const double *v = mi_table_values(&f.counts, &nv);
  int negative = 0, missing = 0, large = 0;
  for (size_t k = 0; k < nv; k++) {
    if (isinf(v[k])) mi_input_error("counts", NULL, "`counts` must not contain infinite values.");
    negative |= v[k] < 0;
    missing  |= mi_isnan(v[k]);
    large    |= v[k] > 1;
  }
  if ((share || part) && negative)
    mi_input_error("counts", NULL, "`counts` must not contain negative values with a fractional %s", share ? "`detection` (a share of each sample's total)."
                                                                                                          : "`total` (a share of the table's total).");
  mi_table_t work = f.counts;
  if (missing) {
    mi_node *w = mi_node_new(NULL, MI_T_DOUBLE, work.values->n);
    const double *all = numbers(work.values);
    for (size_t k = 0; k < w->n; k++) w->v.d[k] = mi_isnan(all[k]) ? 0 : all[k];
    work.values = w;
  }

  // Each feature's samples at or above `detection`, and its sum.
  int     n = mi_n_samples(&f), D = mi_n_features(&f), K = 0, *found = ints((size_t) D), *at = ints((size_t) D);
  double *sum  = (double *) mi_alloc((size_t) D + 1, sizeof(double)), need = prevalence, grand;
  char   *keep = (char *) mi_alloc((size_t) D + 1, 1);
  memset(found, 0, ((size_t) D + 1) * sizeof(int));
  memset(sum,   0, ((size_t) D + 1) * sizeof(double));
  init_n_ptrs(10);
  ecomatrix_t *em = mi_table_matrix(&work, f.margin);
  for (int e = 0; e < em->nnz; e++) sum[em->otu_vec[e]] += em->val_vec[e];
  if (share) normalize(em, NORM_PERCENT, f.cpus, 0, NULL);
  for (int e = 0; e < em->nnz; e++) found[em->otu_vec[e]] += detection == 0 ? em->val_vec[e] > 0 : em->val_vec[e] >= detection;
  free_all();
  if (is_share(prevalence)) {
    need = ceil(prevalence * n - 1e-9 * (n > 1 ? n : 1));
    if (need < 1) need = 1;
  }
  else if (isinf(prevalence)) need = n;
  grand = mi_sum(sum, (size_t) D, 0);
  for (int j = 0; j < D; j++) {
    keep[j] = found[j] >= need && (total == 0 || (total >= 1 ? sum[j] >= total : grand > 0 && sum[j] / grand >= total));
    if (keep[j]) at[K++] = j;
  }

  const char *rule = rule_text(detection, prevalence, need, n, total);
  if (!K)
    mi_warning("No feature of `counts` passes the filter (%s).%s", rule, (detection >= 1 || total >= 1) && !large ?
               " No value of `counts` is above 1, and a threshold of 1 or more is in the table's units: for a share, give a fraction below 1." : "");

  const mi_node *names = mi_table_names(&f.counts, 3 - f.margin), *frame = mi_node_attr(x, ".frame"), *tree = mi_node_attr(frame ? frame : x, "tree");
  if (kind == 1) {
    mi_node *out = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) D);
    for (int j = 0; j < D; j++) out->v.i[j] = keep[j];
    return mi_named(out, names);
  }
  if (kind == 2) {
    if (!names) mi_input_error("value", NULL, "The features of `counts` have no names: use value = \"logical\".");
    return mi_take(names, at, K);
  }
  int add = other->v.i[0] && K < D;
  for (int k = 0; k < K && add && names; k++)
    if (names->v.s[at[k]] && strcmp(names->v.s[at[k]], "Other") == 0)
      mi_input_error("other", NULL, "A feature kept is already named \"Other\": rename it, or use other = FALSE.");

  mi_node *out = frame ? kept_columns(&f, frame, keep, at, K, add) : kept_features(&f, keep, at, K, add);
  mi_node_set_attr(mi_result_pool(), out, "tree", NULL);
  if (tree && !add) mi_set(out, "tree", mi_result_node(tree));
  out = mi_table_result(&f, out, NULL);
  mi_set(out, "n_kept",    mi_int(K));
  mi_set(out, "n_dropped", mi_int(D - K));
  mi_set(out, "rule",      mi_string(rule));
  return out;
}


//======================================================
// percentile_norm()
//======================================================
#define GIVE_ALL "A batch correction returns every sample of `counts`, so it doesn't leave samples out: give each sample a %s, or remove those samples first."

static mi_node *part_of (const double *x, int D, const int *at, int m, int B, const mi_node *rows, const mi_node *cols) {
  mi_node *out = mi_matrix(NULL, m, B, rows, cols);
  for (int b = 0; b < B; b++) for (int k = 0; k < m; k++) out->v.d[k + (size_t) b * (size_t) m] = x[at[k] + (size_t) b * (size_t) D];
  return out;
}

static mi_node *run_percentile_norm (const mi_node *args) {

  static const char *const NO_DATA = "`data` must be a data.frame of sample metadata.";
  mi_frame_t f;
  mi_frame_begin(&f, "percentile_norm", args);
  const mi_node *groups = mi_frame_value(&f, "groups"), *control = mi_frame_value(&f, "control");
  if (!groups || groups->type == MI_T_NULL) mi_input_error("groups", NULL, "`groups` is required: one value per sample, or a column name of `data`.");
  if (!control) mi_input_error("control", NULL, "`control` is required: the value of `groups` that marks the control samples, such as \"healthy\".");
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_check_arg(&f, "cpus");
  mi_check_values(&f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG | MI_V_SUMMED);
  mi_check_arg(&f, "seed");
  double share, least;
  if (!mi_one_number(mi_frame_value(&f, "min_prevalence"), &share) || share < 0 || share > 1)
    mi_input_error("min_prevalence", NULL, "`min_prevalence` must be a single number from 0 to 1.");
  if (!mi_one_number(mi_frame_value(&f, "min_controls"), &least) || !mi_isfinite(least) || floor(least) != least || least < 1)
    mi_input_error("min_controls", NULL, "`min_controls` must be a single whole number at least 1.");

  // The batches, and the controls: the samples of one group.
  int            n = mi_n_samples(&f), D = mi_n_features(&f), batched = mi_frame_value(&f, "batch")->type != MI_T_NULL;
  const mi_node *features = mi_table_names(&f.counts, 3 - f.margin), *samples = mi_table_names(&f.counts, f.margin), *v;
  mi_factor_t    b = { 0 }, g;
  if (batched) {
    v = sample_values(&f, "batch", NO_DATA);
    none_missing(&f, v, "batch", "`batch`", of_one(&f, "batch"), mi_text(GIVE_ALL, "batch"));
    mi_factor_read(v, "batch", &b);
  }
  else {
    static const char *ALL[] = { "all" };
    b.n        = n;
    b.code     = ints((size_t) n);
    b.levels   = ALL;
    b.n_levels = 1;
    b.na_level = -1;
    memset(b.code, 0, (size_t) n * sizeof(int));
  }
  v = sample_values(&f, "groups", NO_DATA);
  none_missing(&f, v, "groups", "`groups`", of_one(&f, "groups"), mi_text(GIVE_ALL, "group"));
  mi_groups_read(v, "groups", &g);

  const char *const *text = mi_labels(v), *who = mi_is_atomic(control) && control->n == 1 ? mi_labels(control)[0] : NULL;
  int *ctrl = ints((size_t) n), *nc = ints((size_t) b.n_levels), n_ctrl = 0, B = b.n_levels, m = 0;
  memset(nc, 0, (size_t) B * sizeof(int));
  for (int s = 0; s < n; s++) {
    ctrl[s] = who && text[s] && strcmp(text[s], who) == 0;
    n_ctrl += ctrl[s];
    nc[b.code[s]] += ctrl[s];
  }
  if (!n_ctrl) {
    mi_names_t all = { NULL, 0, 0 };
    if (mi_node_inherits(v, "factor")) for (size_t k = 0; k < mi_node_attr(v, "levels")->n; k++) mi_names_add(&all, mi_node_attr(v, "levels")->v.s[k]);
    else {
      const char **sorted = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
      for (int s = 0; s < n; s++) sorted[s] = text[s];
      qsort(sorted, (size_t) n, sizeof(char *), mi_cmp_text);
      for (int s = 0; s < n; s++) mi_names_add(&all, sorted[s]);
    }
    mi_input_error("control", NULL, "`control` must be one of the values of `groups`: %s.", mi_name_list(all.s, all.n));
  }
  if (n_ctrl == n) mi_input_error("groups", NULL, "Every sample is a control: `groups` must have cases too, samples whose group is not '%s'.", who);
  const char *few = "", *counts = "";
  for (int k = 0; k < B; k++) if (nc[k] < least) {
    if (m < 10) few = mi_text("%s%s'%s'", few, m ? ", " : "", b.levels[k]);
    counts = mi_text("%s%s%d", counts, m++ ? ", " : "", nc[k]);
  }
  if (m > 10) few = mi_text("%s, and %d more", few, m - 10);
  if (m) mi_input_error(batched ? "batch" : "groups", NULL, "Each batch needs at least %s controls (`min_controls`); %s fewer: %s (%s). Remove %s, or lower "
                        "`min_controls`: a percentile of few controls is coarse.", mi_as_character(least), m == 1 ? "this one has" : "these have", few, counts, m == 1 ? "it" : "them");

  // The kernel; and the features that any batch keeps.
  size_t     cells = (size_t) D * (size_t) B;
  double    *out = (double *) mi_alloc((size_t) n * (size_t) D + 1, sizeof(double)), *before = (double *) mi_alloc(3 * cells + (size_t) (D + B) + 1, sizeof(double));
  double    *after = before + cells, *overall = after + cells;
  da_table_t tab;
  mi_node   *kept = mi_node_new(mi_result_pool(), MI_T_LOGICAL, cells);
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&f.counts, f.margin), NORM_PERCENT, 0, f.cpus, &tab);
  free_all();
  percentile_norm(&tab, b.code, ctrl, B, share, (uint64_t) (int64_t) f.seed, NULL, f.cpus, out, kept->v.i, before, after, overall, overall + D);
  int *at = ints((size_t) D), dims[2] = { D, B };
  m = 0;
  for (int j = 0; j < D; j++) for (int k = 0; k < B; k++) if (kept->v.i[j + (size_t) k * (size_t) D]) { at[m++] = j; break; }
  if (!m) mi_input_error("min_prevalence", NULL, "No feature is kept: none is non-zero in at least `min_prevalence` of a batch's controls or cases. Lower `min_prevalence`.");

  // batch_result(): an object's table has its samples in rows.
  int      by_row = f.margin == 1 || mi_node_attr(mi_frame_value(&f, "counts"), ".object");
  mi_node *lev = mi_strings(b.levels, B), *names = features ? mi_take(features, at, m) : NULL, *res = mi_matrix(NULL, by_row ? n : m, by_row ? m : n, NULL, NULL);
  mi_node *adjusted = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) m), *own = mi_node_attr(f.counts.dimnames, "names"), *dn;
  for (int j = 0; j < m; j++) {
    for (int s = 0; s < n; s++) res->v.d[by_row ? s + (size_t) j * (size_t) n : j + (size_t) s * (size_t) m] = out[s + (size_t) at[j] * (size_t) n];
    adjusted->v.i[j] = 1;
  }
  dn = tidy(both_names(NULL, by_row ? 1 : 2, samples, names), 0);
  if (dn && own) {
    static const int BACK[2] = { 1, 0 };
    mi_set(dn, "names", by_row && f.margin == 2 ? mi_take(own, BACK, 2) : mi_result_node(own));
  }
  mi_set(kept, "dim", mi_ints(dims, 2));
  mi_set(kept, "dimnames", two_names(features, lev));
  mi_set(res, "dimnames",             dn);
  mi_set(res, "method",               mi_string("percentile_norm"));
  mi_set(res, "adjusted",             mi_named(adjusted, names));
  mi_set(res, "control",              mi_node_inherits(control, "factor") ? mi_string(who) : mi_result_node(control));
  mi_set(res, "groups",               mi_named(mi_node_copy(mi_result_pool(), v), samples));
  mi_set(res, "batch",                mi_named(mi_factor_node(&b), samples));
  mi_set(res, "kept",                 kept);
  mi_set(res, "batch_means",          part_of(before, D, at, m, B, names, lev));
  mi_set(res, "batch_means_adjusted", part_of(after,  D, at, m, B, names, lev));
  mi_node *ov = part_of(overall, D, at, m, 1, NULL, NULL);
  mi_node_set_attr(mi_result_pool(), ov, "dim", NULL);
  mi_set(res, "overall_means",        mi_named(ov, names));
  static const char *const KIND[] = { "batch", NULL }, *const BASE[] = { "matrix", "array", NULL }, *const PLOTS[] = { "means", NULL };
  mi_stamp_t st = { KIND, BASE, NULL, NULL, PLOTS, "batch" };
  mi_stamp(&f, res, &st);
  return res;
}


//======================================================
// The functions' arguments, in R's order.
//======================================================
static const mi_arg_t ARGS_NORMALIZE[] = {
  MI_ARG("counts"), MI_ARG("norm"), MI_ARG_INT("margin", 1), MI_ARG_STR("pseudocount", "auto"), MI_ARG_CPUS, MI_ARGS_END };

// (R's default of `warn` is interactive().)
static const mi_arg_t ARGS_RAREFY[] = {
  MI_ARG("counts"), MI_ARG_STR("depth", "auto"), MI_ARG_INT("seed", 0), MI_ARG_NULL("times"), MI_ARG_LGL("drop", 1), MI_ARG_INT("margin", 1),
  MI_ARG_CPUS, MI_ARG_LGL("warn", 0), MI_ARG_NULL("coverage"), MI_ARGS_END };

static const mi_arg_t ARGS_QMP_SCALE[] = {
  MI_ARG("counts"), MI_ARG("load"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_QMP_RAREFY[] = {
  MI_ARG("counts"), MI_ARG("load"), MI_ARG_NULL("data"), MI_ARG_INT("margin", 1), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_ROLLUP[] = {
  MI_ARG("counts"), MI_ARG("feature_groups"), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_FILTER[] = {
  MI_ARG("counts"), MI_ARG_DBL("detection", 0), MI_ARG_DBL("prevalence", 1), MI_ARG_DBL("total", 0), MI_ARG_LGL("other", 0),
  MI_ARG_STR("value", "table"), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_PERCENTILE[] = {
  MI_ARG("counts"), MI_ARG_NULL("batch"), MI_ARG("groups"), MI_ARG("control"), MI_ARG_NULL("data"), MI_ARG_DBL("min_prevalence", 0.3),
  MI_ARG_INT("min_controls", 10), MI_ARG_INT("margin", 1), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_TABLES[] = {
  { "normalize",       run_normalize,       ARGS_NORMALIZE },
  { "rarefy",          run_rarefy,          ARGS_RAREFY },
  { "qmp_scale",       run_qmp_scale,       ARGS_QMP_SCALE },
  { "qmp_rarefy",      run_qmp_rarefy,      ARGS_QMP_RAREFY },
  { "count_rollup",    run_rollup,          ARGS_ROLLUP },
  { "filter_features", run_filter,          ARGS_FILTER },
  { "percentile_norm", run_percentile_norm, ARGS_PERCENTILE },
  { NULL, NULL, NULL }
};

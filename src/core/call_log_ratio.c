// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The log-ratio transforms by name (plans/core_call.md, "Family B1, as
// built"). Ported from mieco's own R code (MIT, the owner's): alr(), ilr(),
// log_ratio_input(), feature_index() and ilr_basis(),
// R/log_ratio_transforms.r; philr(), philr_run() and the weights, R/philr.r.
//
// sbp_basis() and the check of a basis (orthonormal()) follow sbp_basis() and
// _check_basis() of scikit-bio 0.7.4 (skbio/stats/composition/_base.py),
// Copyright (c) 2013--, scikit-bio development team, under the BSD-3 license
// that log_ratio_transforms.c gives. The kernels are that file's and philr.c's.

#include "call_tables.h"
#include "call.h"
#include "linalg.h"
#include "log_ratio_transforms.h"
#include "stats.h"

static const char *const *strings_of (const mi_node *x) { return x ? x->v.s : NULL; }


//======================================================
// log_ratio_input(): the table, checked; and, after what
// else a function reads, its pseudocount.
//======================================================
void mi_log_ratio_table (mi_frame_t *f, const char *id, const char *step, const char *what) {
  mi_check_arg(f, "counts");
  if (id) mi_step_gate(f, id, step);
  mi_check_arg(f, "margin");
  mi_check_arg(f, "cpus");
  mi_check_values(f, MI_V_NUMERIC | MI_V_FINITE);
  if (mi_n_features(f) < 2) mi_input_error("counts", NULL, "`counts` must have at least 2 features for %s.", what);
}

double mi_log_ratio_pseudocount (mi_frame_t *f, const char *what) {
  double pc = mi_log_pseudocount(f, mi_frame_value(f, "pseudocount"), what, 1), cells = (double) mi_n_samples(f) * (mi_n_features(f) - 1);
  if (cells > 1e8)   // # nocov start: a table of gigabytes
    mi_warning("The result is a dense %d x %s matrix (%.1f GB).", mi_n_samples(f), mi_as_character(mi_n_features(f) - 1), cells * 8 / 1e9); // # nocov end
  return pc;
}

// The coordinates, to fill, by the names of the samples and their own.
static mi_node *coordinates (const mi_frame_t *f, const mi_node *names) {
  const mi_node *samples = mi_table_names(&f->counts, f->margin);
  int n = mi_n_samples(f), p = mi_n_features(f) - 1;
  return f->margin == 1 ? mi_matrix(NULL, n, p, samples, names) : mi_matrix(NULL, p, n, names, samples);
}

// prefix1, prefix2, ...: n names.
static mi_node *numbered (const char *prefix, int n) {
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) x->v.s[k] = mi_pool_string(mi_result_pool(), mi_text("%s%d", prefix, k + 1));
  return x;
}

static mi_node *log_ratio (const mi_frame_t *f, int den, const int *bp, const int *bi, const double *bx, double pc, const mi_node *names) {
  mi_node *out = coordinates(f, names);
  init_n_ptrs(10);
  log_ratio_coords(mi_table_matrix(&f->counts, f->margin), f->margin, den, bp, bi, bx, mi_n_features(f) - 1, pc, f->cpus, out->v.d);
  free_all();
  return out;
}


//======================================================
// alr()
//======================================================

// feature_index(), from 0.
static int feature_index (const mi_node *x, const mi_node *features, int D, const char *arg) {

  const char *msg = mi_text("`%s` must be one feature: its name, its 1-based index, or a logical vector with one TRUE.", arg);
  int names = x->type == MI_T_STRING || mi_node_inherits(x, "factor"), n_true = 0, at = 0;
  if (!x->n || mi_any_missing(x)) mi_input_error(NULL, NULL, "%s", msg);

  if (names) {
    if (x->n != 1) mi_input_error(NULL, NULL, "%s", msg);
    if (!features) mi_input_error("counts", NULL, "`counts` has no feature names; give `%s` as an index.", arg);
    const char *name = mi_labels(x)[0];
    for (at = 0; at < D; at++) if (features->v.s[at] && strcmp(features->v.s[at], name) == 0) return at;
    mi_input_error(arg, NULL, "`%s` \"%s\" is not a feature of `counts`.", arg, name);
  }
  if (x->type == MI_T_LOGICAL) {
    for (int k = (int) x->n - 1; k >= 0; k--) if (x->v.i[k]) { n_true++; at = k; }
    if (x->n != (size_t) D || n_true != 1) mi_input_error(NULL, NULL, "%s A logical `%s` needs one value per feature.", msg, arg);
    return at;
  }
  double v;
  if (!mi_one_number(x, &v)) mi_input_error(NULL, NULL, "%s", msg);
  if (isinf(v)) mi_error("missing value where TRUE/FALSE needed");   // (R's own words.)
  if (floor(v) != v) mi_input_error(NULL, NULL, "%s", msg);
  if (v < 1 || v > D)
    mi_input_error(arg, NULL, "`%s` = %s is not a feature index: `counts` has %d features.", arg, x->type == MI_T_INTEGER ? mi_text("%d", (int) v) : mi_as_character(v), D);
  return (int) v - 1;
}

static mi_node *run_alr (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "alr", args);
  const mi_node *denominator = mi_frame_value(&f, "denominator");
  if (!denominator)
    mi_input_error("denominator", NULL, "`denominator` is required: the name or index of the feature that the others are divided by. There is no default, "
                   "because every coordinate is relative to it: choose a feature that is present in every sample, abundant and stable.");
  mi_log_ratio_table(&f, "alr", "the alr transform", "the additive log-ratio transform");
  double         pc  = mi_log_ratio_pseudocount(&f, "the additive log-ratio transform");
  int            D   = mi_n_features(&f);
  const mi_node *own = mi_table_names(&f.counts, 3 - f.margin), *all = own ? own : numbered("alr", D);
  int            den = feature_index(denominator, own, D, "denominator"), *at = (int *) mi_alloc((size_t) D, sizeof(int));
  for (int k = 0; k < D - 1; k++) at[k] = k + (k >= den);
  mi_node *out = log_ratio(&f, den, NULL, NULL, NULL, pc, mi_take(all, at, D - 1));
  mi_set(out, "method",      mi_string("alr"));
  mi_set(out, "denominator", own ? mi_string(own->v.s[den]) : mi_int(den + 1));
  mi_set(out, "pseudocount", mi_dbl(pc));
  return mi_table_result(&f, out, "alr");
}


//======================================================
// ilr()
//======================================================

// The first five of the names that `of` lacks: ` Not in <where>: a, b, and 3 more.`
static const char *lacking (const char *const *names, const char *const *of, int D, const char *where) {
  int       *at;
  mi_names_t lost = { NULL, 0, 0 };
  const char *s = "";
  mi_match_names(names, D, of, D, &at);
  for (int k = 0; k < D; k++) if (at[k] < 0) mi_names_add(&lost, names[k] ? names[k] : "NA");
  for (int k = 0; k < lost.n && k < 5; k++) s = mi_text("%s%s%s", s, k ? ", " : "", lost.s[k]);
  if (lost.n > 5) s = mi_text("%s, and %d more", s, lost.n - 5);
  return lost.n ? mi_text(" Not in %s: %s.", where, s) : "";
}

// A numeric matrix, from one or from a data frame, by column; or NULL.
static double *read_matrix (const mi_node *x, int *nr, int *nc, const char *const **rows, const char *const **cols) {
  const mi_node *dim = mi_node_attr(x, "dim"), *dn = mi_node_attr(x, "dimnames");
  int            frame = mi_node_inherits(x, "data.frame");
  mi_data_t        d;
  mi_formula_err_t err;
  *rows = *cols = NULL;
  if (frame) {
    if (mi_data_read(x, &d, &err)) return NULL; // # nocov
    *nr   = d.n;
    *nc   = (int) x->n;
    *rows = d.rows;
    *cols = strings_of(mi_node_attr(x, "names"));
  }
  else {
    if (!dim || dim->n != 2) return NULL;
    *nr = mi_int_of(dim, 0);
    *nc = mi_int_of(dim, 1);
    if (dn && dn->v.list[0]->type == MI_T_STRING) *rows = dn->v.list[0]->v.s;
    if (dn && dn->v.list[1]->type == MI_T_STRING) *cols = dn->v.list[1]->v.s;
  }
  double *v = (double *) mi_alloc((size_t) *nr * (size_t) *nc + 1, sizeof(double)), *to = v;
  for (int j = 0; j < (frame ? *nc : 1); j++) {
    mi_node y = frame ? *x->v.list[j] : *x;
    if (y.type == MI_T_LOGICAL) y.type = MI_T_INTEGER;
    else if (!mi_is_numeric(&y)) return NULL;
    const double *from = mi_doubles(&y);
    for (size_t k = 0; k < y.n; k++) { if (!mi_isfinite(from[k])) return NULL; *to++ = from[k]; }
  }
  return v;
}

// ilr_basis() for one given: nc x D, by column, in the features' order; its
// names by row, and by column (those of the table, or its own). *partition: it was
// given as a sequential binary partition, whose signs it has.
double *mi_basis_read (const mi_node *x, int D, const char *const *features, const char *const **names, const char *const **columns, int *partition) {

  static const char *const ARG = "basis";
  int     nc = D - 1, nr, np, *at, sbp = 1;
  double *raw = read_matrix(x, &nr, &np, names, columns);
  if (!raw) mi_input_error(ARG, NULL, "`basis` must be NULL or a numeric matrix with finite values.");
  if (nr != nc || np != D)
    mi_input_error(ARG, NULL, "`basis` must be a %d x %d matrix (one row per coordinate, one column per feature), not %d x %d.%s", nc, D, nr, np,
                   nr == D && np == nc ? " Transposed? Try t(basis)." : "");

  // Columns to features, by name when both have them.
  size_t  R = (size_t) nc;
  double *b = (double *) mi_alloc(R * (size_t) D, sizeof(double));
  if (*columns && features) {
    mi_names_t seen = { NULL, 0, 0 };
    for (int j = 0; j < D; j++) mi_names_add(&seen, (*columns)[j] ? (*columns)[j] : "NA");
    if (seen.n < D) mi_input_error(ARG, NULL, "`basis` has duplicated column names.");
    const char *lost = lacking(features, *columns, D, "`basis`"), *extra = lacking(*columns, features, D, "`counts`");
    if (*lost || *extra) mi_input_error(ARG, NULL, "`basis`'s column names don't match the features of `counts`.%s%s", lost, extra);
    mi_match_names(features, D, *columns, D, &at);
    for (int j = 0; j < D; j++) memcpy(b + (size_t) j * R, raw + (size_t) at[j] * R, R * sizeof(double));
  }
  else memcpy(b, raw, R * (size_t) D * sizeof(double));
  if (features) *columns = features;
#define B(i, j) b[(i) + (size_t) (j) * (size_t) nc]

  // A sequential binary partition: scikit-bio's sbp_basis(), in its arithmetic.
  for (size_t k = 0; k < R * (size_t) D && sbp; k++) sbp = b[k] == 1 || b[k] == -1 || b[k] == 0;
  for (int pass = 0; pass < 2 && sbp; pass++)
    for (int i = 0; i < nc; i++) {
      double pos = 0, neg = 0;
      for (int j = 0; j < D; j++) { pos += B(i, j) == 1; neg += B(i, j) == -1; }
      if (!pass && (pos == 0 || neg == 0))
        mi_input_error(ARG, NULL, "`basis` is a sequential binary partition (entries 1, -1 and 0), but row %d has no %s. Each row needs both: 1 for the numerator, "
                       "-1 for the denominator.", i + 1, pos == 0 ? "1" : "-1");
      for (int j = 0; j < D && pass; j++) B(i, j) = B(i, j) * sqrt(pow(neg / pos, B(i, j)) / (pos + neg));
    }

  // Orthonormal, as scikit-bio's _check_basis(), and in clr coordinates.
  double *g = (double *) mi_alloc(R * R, sizeof(double)), *row = (double *) mi_alloc(R, sizeof(double));
  la_tcrossprod(b, nc, D, b, nc, g);
  for (int i = 0; i < nc; i++) for (int j = 0; j < nc; j++) {
    double eye = i == j;
    if (!(fabs(g[i + (size_t) j * R] - eye) < 1e-4 * eye + 1e-6))
      mi_input_error(NULL, NULL, sbp ? "`basis` is not a valid sequential binary partition: its balances are not orthogonal." : "`basis` is not orthonormal.");
  }
  mi_row_sums(b, R, (size_t) D, 0, 0, row);
  for (int i = 0; i < nc; i++) if (!(fabs(row[i]) < 1e-6 * sqrt(D))) mi_input_error(NULL, NULL, "Each row of `basis` must sum to 0: a basis of clr coordinates.");
  *partition = sbp;
  return b;
}

static mi_node *run_ilr (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "ilr", args);
  mi_log_ratio_table(&f, "ilr", "the ilr transform", "the isometric log-ratio transform");
  double         pc = mi_log_ratio_pseudocount(&f, "the isometric log-ratio transform");
  const mi_node *x  = mi_frame_value(&f, "basis"), *features = mi_table_names(&f.counts, 3 - f.margin);
  int            D  = mi_n_features(&f), nc = D - 1, *p = NULL, *i = NULL, n = 0, partition;
  const char *const *rows = NULL, *const *cols = strings_of(features);
  double        *b = NULL, *v = NULL;
  if (x->type != MI_T_NULL) {
    b = mi_basis_read(x, D, cols, &rows, &cols, &partition);
    // Its non-zero entries, row by row.
    p = (int *) mi_alloc((size_t) D, sizeof(int));
    i = (int *) mi_alloc((size_t) nc * (size_t) D, sizeof(int));
    v = (double *) mi_alloc((size_t) nc * (size_t) D, sizeof(double));
    for (int r = 0; r < nc; r++) {
      p[r] = n;
      for (int j = 0; j < D; j++) if (B(r, j) != 0) { i[n] = j; v[n++] = B(r, j); }
    }
    p[nc] = n;
  }
#undef B
  mi_node *names = rows ? mi_strings(rows, nc) : numbered("ilr", nc), *basis;
  if (!b && (double) D * nc > 1e6) basis = mi_string("helmert");
  else {
    basis = mi_matrix(b, nc, D, names, cols ? mi_strings(cols, D) : NULL);
    if (!b) helmert_basis(D, basis->v.d);
  }
  mi_node *out = log_ratio(&f, -1, p, i, v, pc, names);
  mi_set(out, "method",      mi_string("ilr"));
  mi_set(out, "basis",       basis);
  mi_set(out, "pseudocount", mi_dbl(pc));
  return mi_table_result(&f, out, "ilr");
}


//======================================================
// philr()
//======================================================
static const char *const PART[] = { "uniform", "gm.counts", "anorm", "anorm.x.gm.counts", "enorm", "enorm.x.gm.counts", NULL };
static const char *const ILR[]  = { "uniform", "blw", "blw.sqrt", "mean.descendants", NULL };

// philr_weight_arg(): the place of the weighting among the choices, or -1 for
// numbers.
static int weighting (const mi_node *x, const char *const *choices, const char *arg) {
  if (mi_is_numeric(x)) return -1;
  if (x->type == MI_T_STRING && x->n == 1 && x->v.s[0]) {
    char *s = (char *) mi_text("%s", x->v.s[0]);
    for (char *c = s; *c; c++) if (*c == '_') *c = '.';
    for (int k = 0; choices[k]; k++) if (strcmp(choices[k], s) == 0) return k;
  }
  const char *all = "";
  for (int k = 0; choices[k]; k++) all = mi_text("%s%s\"%s\"", all, k ? ", " : "", choices[k]);
  mi_input_error(arg, NULL, "`%s` must be one of %s, or a numeric vector.", arg, all);
}

// philr_named_weights(): n numbers, by the names `names` when they have names.
static mi_node *given_weights (const mi_node *x, const char *const *names, int n, const char *arg, const char *what, int zero_ok) {
  const mi_node *own = mi_node_attr(x, "names");
  const double  *w   = mi_doubles(x);
  mi_node       *out = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n);
  int           *at  = NULL, *same;
  if (own && names) {
    int miss = mi_match_names(names, n, own->v.s, (int) x->n, &at);
    if (miss)
      mi_input_error(arg, NULL, "`%s` has no value for %d %s%s: %s.", arg, miss, what, miss > 1 ? "s" : "", mi_unmatched(names, n, at));
    mi_match_names(own->v.s, (int) x->n, own->v.s, (int) x->n, &same);
    for (int k = 0; k < (int) x->n; k++) if (same[k] != k && same[k] >= 0) mi_input_error(arg, NULL, "`%s` has duplicated names.", arg);
  }
  else if (x->n != (size_t) n) mi_input_error(arg, NULL, "`%s` must have one value per %s (%d), or names.", arg, what, n);
  for (int k = 0; k < n; k++) {
    double v = out->v.d[k] = w[at ? at[k] : k];
    if (!mi_isfinite(v) || !(zero_ok ? v >= 0 : v > 0)) mi_input_error(arg, NULL, "`%s` must be %s numbers.", arg, zero_ok ? "non-negative" : "positive");
  }
  return out;
}

// The coordinates' names, by column: the labels of the tree's nodes, when every
// one has its own; and those of a node resolved, with a number after it.
static const char **balance_names (const mi_node *tree, const mi_cut_tree_t *tr) {
  const philr_tree_t *t = &tr->t;
  const mi_node *lab = mi_node_get(tree, "node.label"), *nn = mi_node_get(tree, "Nnode");
  int          ni = t->ni, *same;
  const char **nm = (const char **) mi_alloc((size_t) ni, sizeof(char *)), **out = (const char **) mi_alloc((size_t) ni, sizeof(char *));
  int          ok = lab && lab->type != MI_T_NULL && nn && lab->n == (size_t) mi_int_of(nn, 0);
  const char **s  = ok ? mi_labels(lab) : NULL;
  for (int k = 0; k < ni && ok; k++) {
    int j = (t->orig[k] > 0 ? t->orig[k] : t->ladder[k]) - tr->whole.n_tips - 1;
    ok = j >= 0 && (size_t) j < lab->n && s[j] && *s[j];
    if (ok) nm[k] = t->orig[k] > 0 ? s[j] : mi_text("%s.%d", s[j], t->rung[k]);
  }
  if (ok) mi_match_names(nm, ni, nm, ni, &same);
  for (int k = 0; k < ni && ok; k++) ok = same[k] == k;
  for (int k = 0; k < ni; k++) out[tr->col[k]] = ok ? nm[k] : mi_text("n%d", tr->col[k] + 1);
  return out;
}

// The tree used, as a phylo: tip f + 1 is feature f, and node D + k column k.
static mi_node *used_tree (const mi_cut_tree_t *tr, int D, const mi_node *features, const char *const *names) {
  static const char *const CLS[] = { "phylo", NULL };
  const philr_tree_t *t = &tr->t;
  int      E = 2 * t->ni, dims[2] = { E, 2 };
  mi_node *edge = mi_node_new(mi_result_pool(), MI_T_INTEGER, 2 * (size_t) E), *len = tr->whole.length ? mi_dbls(t->edge_len, E) : NULL, *out;
  for (int e = 0; e < E; e++) for (int c = 0; c < 2; c++) {
    int id = c ? t->edge_chd[e] : t->edge_par[e];
    edge->v.i[e + c * E] = id < D ? id + 1 : D + 1 + tr->col[id - D];
  }
  for (int e = 0; len && e < E; e++) len->v.d[e] = t->edge_len[e];   // (NA as NA.)
  mi_set(edge, "dim", mi_ints(dims, 2));
  mi_node *tips = mi_result_node(features), *labels = mi_strings(names, t->ni);
  out = len ? mi_list(5, "edge", edge, "Nnode", mi_int(t->ni), "tip.label", tips, "edge.length", len, "node.label", labels)
            : mi_list(4, "edge", edge, "Nnode", mi_int(t->ni), "tip.label", tips, "node.label", labels);
  mi_set(out, "class", mi_words(CLS));
  mi_set(out, "order", mi_string("cladewise"));
  return out;
}

mi_node *mi_cut_tree_node (const mi_node *tree, const mi_cut_tree_t *tr, int D, const mi_node *features) {
  return used_tree(tr, D, features, balance_names(tree, tr));
}

// The warnings of what was made of the tree.
void mi_cut_tree_warn (mi_frame_t *f, const mi_cut_tree_t *tr) {
  if (tr->whole.length) { f->tree = tr->whole; mi_warn_unrooted(f); }
  if (tr->t.n_poly > 0)
    mi_warning("`tree` has %d %s with more than two children; resolved with zero-length branches, as ape::multi2di(random = FALSE) does. Resolve the tree first "
               "to choose how.", tr->t.n_poly, tr->t.n_poly == 1 ? "node" : "nodes");
}

mi_node *mi_philr (mi_frame_t *f, const mi_node *part, const mi_node *ilr) {

  static const char *const WHAT = "the PhILR transform";
  int pw = weighting(part, PART, "part_weights"), iw = weighting(ilr, ILR, "ilr_weights");
  mi_log_ratio_table(f, "philr", WHAT, WHAT);
  int            D = mi_n_features(f);
  const mi_node *features = mi_table_names(&f->counts, 3 - f->margin), *tree = f->tree_node ? f->tree_node : mi_node_null(NULL);
  mi_cut_tree_t  tr;
  mi_cut_tree(tree, strings_of(features), D, &tr);
  const philr_tree_t *t = &tr.t;
  int    ni = t->ni;
  double pc = mi_log_ratio_pseudocount(f, WHAT);
  mi_cut_tree_warn(f, &tr);

  // philr_part_weights()
  mi_node *p;
  if (pw < 0) p = given_weights(part, strings_of(features), D, "part_weights", "feature", 0);
  else {
    size_t  d  = (size_t) D;
    double *st = (double *) mi_alloc(d, 4 * sizeof(double));
    int    *at = (int *) mi_alloc(d, sizeof(int)), n_bad = 0;
    p = mi_node_new(mi_result_pool(), MI_T_DOUBLE, d);
    if (pw) {
      init_n_ptrs(10);
      philr_stats(mi_table_matrix(&f->counts, f->margin), pc, st);
      free_all();
    }
    for (size_t j = 0; j < d; j++) {
      double w = pw >= 4 ? sqrt(st[j + d]) / st[j] : pw >= 2 ? sqrt(st[j + 3 * d]) : 1;   // The norm: Euclidean, or Aitchison's.
      if (pw % 2) w = pw == 1 ? exp(st[j + 2 * d]) : w * exp(st[j + 2 * d]);
      p->v.d[j] = w;
      at[j]     = mi_isfinite(w) && w > 0 ? 0 : -1;
      n_bad    += at[j] < 0;
    }
    if (n_bad)
      mi_input_error("part_weights", NULL, "`part_weights = \"%s\"` gives %s (%s). Remove them, or choose other weights.", PART[pw],
                     pw == 2 || pw == 3 ? "a weight of 0 to features that have the same value in every sample" : "weights that are not positive numbers",
                     mi_unmatched(features->v.s, D, at));
  }

  // philr_ilr_weights(), by column; `w`, by node.
  const char **names = balance_names(tree, &tr);
  double      *w     = (double *) mi_alloc((size_t) ni, sizeof(double));
  mi_node     *own   = mi_strings(names, ni), *v;
  if (iw < 0) v = given_weights(ilr, names, ni, "ilr_weights", "coordinate", 1);
  else {
    v = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) ni);
    for (int k = 0; k < ni; k++) {
      double x = iw == 0 ? 1 : iw == 3 ? t->md[k] : t->blw[k];
      if (mi_isnan(x))
        mi_input_error("ilr_weights", NULL, "`ilr_weights = \"%s\"` needs `tree` to have branch lengths, with none missing and at least one positive.", ILR[iw]);
      v->v.d[tr.col[k]] = iw == 2 ? sqrt(x) : x;
    }
  }
  for (int k = 0; k < ni; k++) w[k] = v->v.d[tr.col[k]];

  mi_node *out = coordinates(f, own);
  init_n_ptrs(10);
  philr_coords(mi_table_matrix(&f->counts, f->margin), f->margin, t->c1, t->c2, tr.col, p->v.d, w, pc, f->cpus, out->v.d);
  free_all();
  mi_set(out, "method",       mi_string("philr"));
  mi_set(out, "part_weights", mi_named(p, features));
  mi_set(out, "ilr_weights",  mi_named(v, own));
  mi_set(out, "tree",         used_tree(&tr, D, features, names));
  mi_set(out, "pseudocount",  mi_dbl(pc));
  return out;
}

static mi_node *run_philr (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "philr", args);
  mi_node *out = mi_philr(&f, mi_frame_value(&f, "part_weights"), mi_frame_value(&f, "ilr_weights"));
  return mi_table_result(&f, out, "philr");
}


//======================================================
// The functions' arguments, in R's order.
//======================================================
#define MARGIN_PSEUDOCOUNT MI_ARG_INT("margin", 1), MI_ARG_STR("pseudocount", "auto")

static const mi_arg_t ARGS_ALR[] = { MI_ARG("counts"), MI_ARG("denominator"), MARGIN_PSEUDOCOUNT, MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_ILR[] = { MI_ARG("counts"), MI_ARG_NULL("basis"), MARGIN_PSEUDOCOUNT, MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_PHILR[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MARGIN_PSEUDOCOUNT, MI_ARG_STR("part_weights", "uniform"), MI_ARG_STR("ilr_weights", "uniform"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_LOG_RATIO[] = {
  { "alr",   run_alr,   ARGS_ALR },
  { "ilr",   run_ilr,   ARGS_ILR },
  { "philr", run_philr, ARGS_PHILR },
  { NULL, NULL, NULL }
};

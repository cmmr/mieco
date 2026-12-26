// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// diablo() and diablo_tune() by name (plans/core_call.md, "Family B10, as
// built"). Ported from mieco's own R code (MIT, the owner's): R/diablo.r. The
// numbers are diablo.c's.

#include "learn.h"
#include "call.h"
#include "linalg.h"
#include "pca.h"
#include "stats.h"
#include "diablo.h"
#include "splsda.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *) mi_alloc(n + 1, sizeof(int)); }
static double *cells   (int n, int p) { return doubles((size_t) n * (size_t) p); }
static int is_null (const mi_node *x) { return !x || x->type == MI_T_NULL; }


//======================================================
// The blocks (diablo_blocks()).
//======================================================
typedef struct {
  mi_table_t      table;
  int             margin, norm, scale, n, p;
  double          pseudocount;
  const mi_node  *samples, *features;
  const int      *order;    // The rows in the first block's order, or NULL.
  mi_rows_table_t rows;
} block_t;

typedef struct {
  int          Q, n, y_scale;
  const char **names;
  block_t     *b;
  const mi_node *samples;
} blocks_t;

// diablo_setting(): the value of argument `arg`, `x`, for each block; NULL: the default.
static const mi_node **setting (const mi_node *x, const char *arg, const char *const *bn, int Q) {
  const mi_node **out = (const mi_node **) mi_alloc((size_t) Q, sizeof(mi_node *)), *names;
  for (int q = 0; q < Q; q++) out[q] = NULL;
  if (is_null(x)) return out;
  if (x->type != MI_T_LIST && x->n == 1) {
    for (int q = 0; q < Q; q++) out[q] = x;
    return out;
  }
  int N = (int) x->n, named = (names = mi_node_attr(x, "names")) != NULL, *at = ints((size_t) (N > Q ? N : Q));
  for (int k = 0; named && k < N; k++) named = !names->v.s[k] || *names->v.s[k];
  if (named) {   // (setequal())
    int ok = N == Q;
    for (int q = 0; ok && q < Q; q++) {
      at[q] = -1;
      for (int k = 0; k < N && at[q] < 0; k++) if (names->v.s[k] && strcmp(names->v.s[k], bn[q]) == 0) at[q] = k;
      ok = at[q] >= 0;
    }
    if (!ok) mi_input_error(arg, NULL, "`%s` must have one value per block, named %s.", arg, mi_name_list(bn, Q));
  }
  else {
    if (N != Q) mi_input_error(arg, NULL, "`%s` must have one value, or one per block (%d).", arg, Q);
    for (int q = 0; q < Q; q++) at[q] = q;
  }
  for (int q = 0; q < Q; q++) {
    if (x->type == MI_T_LIST) { out[q] = x->v.list[at[q]]; continue; }
    mi_node *one = mi_take(x, at + q, 1);
    mi_node_set_attr(NULL, one, "names", NULL);
    out[q] = one;
  }
  return out;
}

// `run`, whose error says which block it is of.
static void of_block (void (*run)(void *arg), void *arg, const char *name) {
  mi_outcome_t o;
  int status = mi_try(run, arg, &o);
  // (A warning that says so too: the first alone, and an error after it is as it was.)
  for (const mi_said_t *s = o.said; s; s = s->next) if (!s->is_message) {
    mi_warning("Block \"%s\": %s", name, s->warning.text);
    if (status == MI_INPUT_ERROR) mi_raise(&o.error);
    if (status != MI_OK) mi_error("%s", o.error.text);   // # nocov
    return;
  }
  if (status == MI_OK) return;
  const char *text = mi_text("Block \"%s\": %s", name, o.error.text);
  if (status != MI_INPUT_ERROR) mi_input_error(NULL, NULL, "%s", text);   // # nocov
  o.error.text = text;
  mi_raise(&o.error);
}

typedef struct { const mi_node *counts, *margin, *norm, *pseudocount, *scale; int cpus; block_t *b; } reads_t;

// diablo_block()
static void read_block (void *arg) {
  reads_t *a = (reads_t *) arg;
  block_t *b = a->b;
  if (!is_null(a->norm) && !(a->norm->type == MI_T_STRING && a->norm->n == 1 && !mi_node_inherits(a->norm, "factor")))
    mi_input_error("norm", NULL, "`norm` must be one of the normalizations, such as \"none\" or \"clr\".");
  b->scale = 1;
  if (!is_null(a->scale)) {
    if (a->scale->type != MI_T_LOGICAL || a->scale->n != 1 || a->scale->v.i[0] == MI_NA_INT) mi_input_error("scale", NULL, "`scale` must be TRUE or FALSE.");
    b->scale = a->scale->v.i[0];
  }
  // The checks of a call with this table alone.
  static const char *const NAMES[] = { "counts", "margin", "norm", "pseudocount" };
  const mi_node *value[] = { a->counts, a->margin, a->norm, a->pseudocount };
  int            m = 0;
  mi_node       *args = mi_node_new(NULL, MI_T_LIST, 4), *names = mi_node_new(NULL, MI_T_STRING, 4);
  for (int k = 0; k < 4; k++) if (k == 0 || !is_null(value[k])) { args->v.list[m] = (mi_node *) value[k]; names->v.s[m++] = NAMES[k]; }
  args->n = names->n = (size_t) m;
  mi_node_set_attr(NULL, args, "names", names);
  mi_frame_t f;
  mi_frame_begin(&f, "diablo", args);
  f.said = "pseudocount";
  f.cpus = a->cpus;
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "norm");
  mi_check_arg(&f, "margin");
  size_t        n;
  const double *v = mi_table_values(&f.counts, &n);
  for (size_t k = 0; v && k < n; k++) if (mi_isnan(v[k])) mi_input_error("counts", NULL, "`counts` must not contain NA, NaN, or infinite values.");
  mi_check_arg(&f, "pseudocount");
  mi_dims_t d;
  mi_dims_read(&f, &d);
  if (d.n < 2) mi_input_error("counts", NULL, "`counts` must have at least 2 samples.");
  b->table       = f.counts;
  b->margin      = f.margin;
  b->norm        = f.norm;
  b->pseudocount = f.pseudocount;
  b->n           = d.n;
  b->p           = d.p;
  b->samples     = d.samples;
  b->features    = d.features;
  b->order       = NULL;
}

static const char *repeated (const char *const *s, int n) {
  const char **all = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  int          m = 0;
  for (int k = 1; k < n; k++) {
    int before = 0, listed = 0;
    for (int j = 0; j < k; j++) before |= strcmp(s[j], s[k]) == 0;
    for (int j = 0; j < m; j++) listed |= strcmp(all[j], s[k]) == 0;
    if (before && !listed) all[m++] = s[k];
  }
  return m ? mi_name_list(all, m) : NULL;
}

static int any_twice (const mi_node *x) {
  int  n = (int) x->n, *o = ints((size_t) n), *work = ints((size_t) n);
  mi_key_t key = { NULL, x->v.s, 0 };
  mi_order(&key, 1, n, o, work);
  for (int k = 1; k < n; k++) {
    const char *a = x->v.s[o[k - 1]], *b = x->v.s[o[k]];
    if (a == b || (a && b && strcmp(a, b) == 0)) return 1;
  }
  return 0;
}

static void read_blocks (mi_frame_t *f, blocks_t *out) {

  const mi_node *x = mi_frame_value(f, "counts"), *names;
  if (!x || x->type != MI_T_LIST || !x->n || mi_node_inherits(x, "data.frame") || mi_node_attr(x, "dim") || mi_node_inherits(x, "simple_triplet_matrix"))
    mi_input_error("counts", NULL, "`counts` must be a list of tables (blocks) over the same samples.");
  int          Q  = out->Q = (int) x->n;
  const char **bn = out->names = (const char **) mi_alloc((size_t) Q + 1, sizeof(char *)), *twice;
  names = mi_node_attr(x, "names");
  for (int q = 0; q < Q; q++) {
    bn[q] = names ? names->v.s[q] : mi_pool_string(mi_result_pool(), mi_text("block%d", q + 1));
    if (!bn[q] || !*bn[q]) mi_input_error(NULL, NULL, "Every block in `counts` must be named (or none).");
  }
  if ((twice = repeated(bn, Q)) != NULL) mi_input_error(NULL, NULL, "Block names must be unique; %s is repeated.", twice);
  for (int q = 0; q < Q; q++) if (strcmp(bn[q], "Y") == 0) mi_input_error(NULL, NULL, "\"Y\" is reserved for the groups; rename that block.");

  static const char *const SETTINGS[] = { "margin", "norm", "pseudocount", "scale" };
  const mi_node **set[4];
  for (int k = 0; k < 4; k++) set[k] = setting(mi_frame_value(f, SETTINGS[k]), SETTINGS[k], bn, Q);
  out->b = (block_t *) mi_alloc((size_t) Q, sizeof(block_t));
  for (int q = 0; q < Q; q++) {
    reads_t a = { x->v.list[q], set[0][q], set[1][q], set[2][q], set[3][q], f->cpus, &out->b[q] };
    of_block(read_block, &a, bn[q]);
  }

  // What "auto" chose for the blocks, in one line.
  int          m = 0;
  const char  *line = "pseudocount = ", **who = (const char **) mi_alloc((size_t) Q + 1, sizeof(char *));
  double      *pcs = doubles((size_t) Q);
  for (int q = 0; q < Q; q++) if ((is_null(set[2][q]) || mi_is_auto(set[2][q])) && out->b[q].pseudocount > 0) { pcs[m] = out->b[q].pseudocount; who[m++] = bn[q]; }
  if (m) {
    const char *const *shown = mi_format_all(pcs, m);
    for (int k = 0; k < m; k++) line = mi_text("%s%s%s %s", line, k ? ", " : "", who[k], shown[k]);
    mi_node *v = mi_dbls(pcs, m);
    mi_set(v, "names", mi_strings(who, m));
    mi_say_chosen(f, "pseudocount", mi_text("%s: half the smallest value above zero%s.", line, m > 1 ? " of each block" : ""), v);
  }

  // The same samples in every block, in the first one's order.
  int named = 1;
  for (int q = 0; q < Q; q++) named &= out->b[q].samples != NULL;
  const mi_node *s1 = out->b[0].samples;
  if (named) {
    if (any_twice(s1)) mi_input_error(NULL, NULL, "Block \"%s\" has repeated sample names.", bn[0]);
    for (int q = 1; q < Q; q++) {
      const mi_node *sq = out->b[q].samples;
      int           *at, lost, same = 1;
      if (any_twice(sq)) mi_input_error(NULL, NULL, "Block \"%s\" has repeated sample names.", bn[q]);
      lost = mi_match_names(s1->v.s, (int) s1->n, sq->v.s, (int) sq->n, &at);
      if (sq->n != s1->n || lost)
        mi_input_error(NULL, NULL, "Blocks \"%s\" and \"%s\" have different samples; every block must have the same samples.", bn[0], bn[q]);
      for (int i = 0; i < (int) s1->n; i++) same &= at[i] == i;
      if (!same) out->b[q].order = at;
    }
  }
  else for (int q = 1; q < Q; q++) if (out->b[q].n != out->b[0].n) {
    const char *all = "";
    for (int j = 0; j < Q; j++) all = mi_text("%s%s%d", all, j ? ", " : "", out->b[j].n);
    mi_input_error(NULL, NULL, "The blocks have different numbers of samples (%s); without sample names in every block, they must have the same samples in the same order.", all);
  }
  out->n       = out->b[0].n;
  out->samples = named ? s1 : NULL;
  out->y_scale = 0;
  for (int q = 0; q < Q; q++) {
    block_t *b = &out->b[q];
    out->y_scale |= b->scale;
    if (b->order) mi_rows_table(&b->table, b->margin, &b->rows);
  }
}

// The other blocks' values (which a table of text has none of: an error).
static void read_rows (blocks_t *bl) {
  for (int q = 0; q < bl->Q; q++) {
    block_t *b = &bl->b[q];
    if (b->order) continue;
    int *at = ints((size_t) b->n);
    for (int i = 0; i < b->n; i++) at[i] = i;
    b->order = at;
    mi_rows_table(&b->table, b->margin, &b->rows);
  }
}

// diablo_design(): (Q + 1) x (Q + 1), by column.
static double *design_of (const mi_frame_t *f, const blocks_t *bl) {

  static const char *const WORDS[] = { "full", "null", NULL };
  const mi_node *x = mi_frame_value(f, "design"), *dim = mi_node_attr(x, "dim"), *dn = mi_node_attr(x, "dimnames");
  int            Q = bl->Q, J = Q + 1, matrix = dim && dim->n == 2;
  double        *C = cells(Q, Q), *out = cells(J, J), one = 0;
  if (x && x->type == MI_T_STRING && !mi_node_inherits(x, "factor")) {
    one = mi_match_word(f, "design", WORDS) == 0;
    x   = NULL;
  }
  else {
    if (!x || !mi_is_numeric(x)) mi_input_error("design", NULL, "`design` must be a number between 0 and 1, \"full\", \"null\", or a matrix.");
    if (x->n == 1 && !matrix) {
      if (!mi_one_number(x, &one) || !mi_isfinite(one) || one < 0 || one > 1) mi_input_error("design", NULL, "`design` must be between 0 and 1.");
      x = NULL;
    }
  }
  if (!x) for (int e = 0; e < Q * Q; e++) C[e] = one;
  else {
    int n = matrix ? dim->v.i[0] : (int) x->n, p = matrix ? dim->v.i[1] : 1, *at = ints((size_t) (2 * Q));
    if (n != Q || p != Q) mi_input_error("design", NULL, "`design` must be a %d x %d matrix, one row and column per block.", Q, Q);
    for (int q = 0; q < Q; q++) at[q] = at[q + Q] = q;
    if (dn && dn->v.list[0]->type == MI_T_STRING && dn->v.list[1]->type == MI_T_STRING) for (int s = 0; s < 2; s++) {
      int *hit;
      if (mi_match_names(bl->names, Q, dn->v.list[s]->v.s, Q, &hit))
        mi_input_error("design", NULL, "`design`'s row and column names must be the blocks' names (%s).", mi_name_list(bl->names, Q));
      for (int q = 0; q < Q; q++) at[q + s * Q] = hit[q];
    }
    const double *v = mi_doubles(x);
    int           bad = 0;
    double        off = 0, size = 0;
    for (int b = 0; b < Q; b++) for (int a = 0; a < Q; a++) {
      double c = C[a + b * Q] = v[at[a] + at[b + Q] * Q];
      bad |= !mi_isfinite(c) || c < 0 || c > 1;
    }
    if (bad) mi_input_error("design", NULL, "`design` must be between 0 and 1.");
    // (all.equal(), over the elements that differ)
    int m = 0;
    for (int b = 0; b < Q; b++) for (int a = 0; a < Q; a++) if (C[a + b * Q] != C[b + a * Q]) { off += fabs(C[a + b * Q] - C[b + a * Q]); size += C[a + b * Q]; m++; }
    if (m && (size / m > 1.5e-8 ? off / size : off / m) > 1.5e-8) mi_input_error("design", NULL, "`design` must be symmetric.");
  }
  for (int b = 0; b < J; b++) for (int a = 0; a < J; a++) out[a + b * J] = a == b ? 0 : a < Q && b < Q ? C[a + b * Q] : 1;
  return out;
}

static mi_node *design_node (const double *C, const blocks_t *bl) {
  const char **s = (const char **) mi_alloc((size_t) bl->Q + 1, sizeof(char *));
  for (int q = 0; q < bl->Q; q++) s[q] = bl->names[q];
  s[bl->Q] = "Y";
  const mi_node *names = mi_strings(s, bl->Q + 1);
  return mi_named_matrix(C, bl->Q + 1, bl->Q + 1, names, names);
}

// diablo_norm_id()
static const char *norm_of (const blocks_t *bl) {
  for (int q = 1; q < bl->Q; q++) if (bl->b[q].norm != bl->b[0].norm) return NULL;
  return bl->b[0].norm ? mi_norm_id(bl->b[0].norm) : NULL;
}

// Tables of the rows `rows` (m of them, by the first block's order; NULL: all),
// safe_malloc()ed.
static ecomatrix_t *rows_of (const block_t *b, const int *rows, int m) {
  if (!rows) return mi_rows_of(&b->rows, b->order, b->n);
  int *at = ints((size_t) m);
  for (int k = 0; k < m; k++) at[k] = b->order[rows[k]];
  return mi_rows_of(&b->rows, at, m);
}

static void set_blocks (const blocks_t *bl, const int *rows, int m, int cpus, diablo_blocks_t *out) {
  out->Q     = bl->Q;
  out->tbl   = (pca_table_t *) mi_alloc((size_t) bl->Q, sizeof(pca_table_t));
  out->p     = ints((size_t) bl->Q);
  out->total = doubles((size_t) bl->Q);
  for (int q = 0; q < bl->Q; q++) {
    const block_t *b = &bl->b[q];
    out->total[q] = pca_table_set(rows_of(b, rows, m), b->norm, b->pseudocount, b->scale, cpus, out->tbl + q);
    out->p[q]     = b->p;
  }
}

// diablo_cor(): of each of k columns of x and y.
static void correlations (const double *x, int n, int k, const double *y, double *out) {
  double *xc = cells(n, k), *yc = doubles((size_t) n), *sq = cells(n, k), *mean = doubles((size_t) k), *sxx = doubles((size_t) k), *y2 = doubles((size_t) n);
  double  my = mi_mean(y, (size_t) n, 0), syy;
  for (int i = 0; i < n; i++) { yc[i] = y[i] - my; y2[i] = yc[i] * yc[i]; }
  syy = mi_sum(y2, (size_t) n, 0);
  mi_col_sums(x, (size_t) n, (size_t) k, 1, 0, mean);
  for (int a = 0; a < k; a++) for (int i = 0; i < n; i++) { size_t e = i + (size_t) a * n; xc[e] = x[e] - mean[a]; sq[e] = xc[e] * xc[e]; }
  mi_col_sums(sq, (size_t) n, (size_t) k, 0, 0, sxx);
  for (int a = 0; a < k; a++) for (int i = 0; i < n; i++) { size_t e = i + (size_t) a * n; sq[e] = xc[e] * yc[i]; }
  mi_col_sums(sq, (size_t) n, (size_t) k, 0, 0, out);
  for (int a = 0; a < k; a++) { out[a] /= sqrt(sxx[a] * syy); if (!mi_isfinite(out[a])) out[a] = 0; }
}

// diablo_cor_mat()
static void cor_matrix (const double *x, int n, int k, double *out) {
  double *xc = cells(n, k), *sq = cells(n, k), *mean = doubles((size_t) k), *s = doubles((size_t) k);
  mi_col_sums(x, (size_t) n, (size_t) k, 1, 0, mean);
  for (int a = 0; a < k; a++) for (int i = 0; i < n; i++) { size_t e = i + (size_t) a * n; xc[e] = x[e] - mean[a]; sq[e] = xc[e] * xc[e]; }
  mi_col_sums(sq, (size_t) n, (size_t) k, 0, 0, s);
  for (int a = 0; a < k; a++) s[a] = sqrt(s[a]);
  la_crossprod(xc, n, k, xc, k, out);
  for (int b = 0; b < k; b++) for (int a = 0; a < k; a++) { double *e = out + a + (size_t) b * k; *e /= s[a] * s[b]; if (!mi_isfinite(*e)) *e = 0; }
}

// Y's loadings: crossprod(y, t) / colSums(t^2), g x k; *tt gets the sums of squares.
static double *y_loadings (const mi_dummy_t *ys, const double *t, int k, double **tt) {
  int     n = ys->n, g = ys->g;
  double *q = cells(g, k), *sq = cells(n, k);
  *tt = doubles((size_t) k);
  for (size_t e = 0; e < (size_t) n * (size_t) k; e++) sq[e] = t[e] * t[e];
  mi_col_sums(sq, (size_t) n, (size_t) k, 0, 0, *tt);
  la_crossprod(ys->y, n, g, t, k, q);
  for (int a = 0; a < k; a++) for (int l = 0; l < g; l++) q[l + (size_t) a * g] /= (*tt)[a];
  return q;
}


//======================================================
// diablo()
//======================================================

// diablo_n_features(): of each block.
static int **n_features_of (const mi_node *x, const blocks_t *bl, int **lens) {
  int  Q = bl->Q, **out = (int **) mi_alloc((size_t) Q, sizeof(int *)), *n = *lens = ints((size_t) Q);
  const mi_node **each = !is_null(x) && x->type == MI_T_LIST ? setting(x, "n_features", bl->names, Q) : NULL;
  for (int q = 0; q < Q; q++) {
    const mi_node *v = each ? each[q] : x;
    if (is_null(v)) { out[q] = ints(1); out[q][0] = bl->b[q].p; n[q] = 1; }
    else out[q] = mi_n_features_read(v, &n[q]);
  }
  return out;
}

static const char *numbers_or (const mi_node *names, int j) { return names ? names->v.s[j] : mi_text("%d", j + 1); }

// diablo_block_result(). `more`: ss, center, sd (0 for a constant feature) and y_cross.
typedef struct { double *ss, *mu, *sd, *yx, total; } stats_t;

static mi_node *block_result (const mi_frame_t *f, const blocks_t *bl, int q, const diablo_fit_t *fit, const stats_t *s, const mi_factor_t *g, const mi_dummy_t *ys, const mi_node *axes) {

  const block_t *b = &bl->b[q];
  int            n = bl->n, p = b->p, k = fit->k, G = g->n_levels, m = 0, *sel = ints((size_t) p), *size = ints((size_t) G);
  const double  *w = fit->weights[q], *t = fit->scores[q], *load = fit->loadings[q];
  double        *tt, *yl = y_loadings(ys, t, k, &tt), trace = s->total / (n - 1);
  for (int j = 0; j < p; j++) {
    int any = 0;
    for (int a = 0; a < k; a++) any |= w[j + (size_t) a * p] != 0;
    if (any) sel[m++] = j;
  }
  memset(size, 0, ((size_t) G + 1) * sizeof(int));
  for (int i = 0; i < n; i++) size[g->code[i]]++;
  double      *fc = cells(m, k), *gm = cells(m, G);
  const char **picked = (const char **) mi_alloc((size_t) m + 1, sizeof(char *));
  for (int e = 0; e < m; e++) {
    int j = sel[e];
    picked[e] = numbers_or(b->features, j);
    for (int a = 0; a < k; a++) {
      double v = load[j + (size_t) a * p] * tt[a] / (sqrt(s->ss[j]) * sqrt(tt[a]));
      fc[e + (size_t) a * m] = mi_isfinite(v) ? v : 0;
    }
    for (int l = 0; l < G; l++) {
      double v = s->yx[j + (size_t) l * p] * (ys->scale[l] / size[l]);
      gm[e + (size_t) l * m] = v * (b->scale ? s->sd[j] : 1) + s->mu[j];
    }
  }
  const mi_node *lev = mi_strings(g->levels, G), *ids = mi_strings(picked, m);
  mi_node       *out = mi_ord_new("diablo", t, n, k, bl->samples, axes, fit->eig[q], mi_shares(fit->eig[q], k, trace));
  mi_set(out, "trace",       mi_dbl(trace));
  mi_set(out, "loadings",    mi_named_matrix(load, p, k, b->features, axes));
  mi_set(out, "weights",     mi_named_matrix(w, p, k, b->features, axes));
  mi_set(out, "y_loadings",  mi_named_matrix(yl, G, k, lev, axes));
  mi_set(out, "groups",      mi_groups_node(g, bl->samples));
  mi_set(out, "centroids",   mi_named_matrix(mi_group_means(t, n, k, g->code, G), G, k, lev, axes));
  mi_set(out, "selected",    mi_selected(w, p, k, b->features, axes));
  mi_set(out, "feature_cor", mi_named_matrix(fc, m, k, ids, axes));
  mi_set(out, "group_means", mi_named_matrix(gm, m, G, ids, lev));
  mi_set(out, "center",      mi_numbers(s->mu, p, b->features));
  if (b->scale) mi_set(out, "scale", mi_numbers(s->sd, p, b->features));
  mi_set(out, "norm",        mi_string(mi_norm_id(b->norm)));
  mi_set(out, "pseudocount", mi_dbl(b->pseudocount));

  static const char *const KIND[] = { "ord", NULL }, *const BASE[] = { "matrix", "array", NULL }, *const ONE[] = { "scatter", NULL }, *const TWO[] = { "scatter", "rank", NULL };
  mi_stamp_t st = { KIND, BASE, mi_pool_string(mi_result_pool(), mi_text("DIABLO: %s", bl->names[q])), NULL, k ? TWO : ONE, b->norm ? mi_norm_id(b->norm) : NULL };
  mi_stamp(f, out, &st);
  return out;
}

static mi_node *run_diablo (const mi_node *args) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", NULL };
  mi_frame_t  f;
  blocks_t    bl;
  mi_factor_t g;
  mi_dummy_t  ys;
  mi_frame_begin(&f, "diablo", args);
  mi_step_tables(&f, "counts", "block");
  mi_check_arg(&f, "cpus");
  mi_na_rule(&f, COUNTS, VARS, 0);
  read_blocks(&f, &bl);
  int    Q = bl.Q, n = bl.n, max_iters = mi_whole_least(&f, "max_iters", 1);
  double tol = mi_tol_above_0(&f), *design = design_of(&f, &bl);
  int   *lens, **nf = n_features_of(mi_frame_value(&f, "n_features"), &bl, &lens), most = 1;
  for (int q = 0; q < Q; q++) if (lens[q] > most) most = lens[q];
  int    k = !mi_given(&f, "n_axes") && most > 1 ? most : mi_ord_axes(&f);
  for (int q = 0; q < Q; q++) if (lens[q] != 1 && lens[q] != k)
    mi_input_error("n_features", NULL, "`n_features` has %d values for block \"%s\"; give one, or one per component (`n_axes` = %d).", lens[q], bl.names[q], k);
  mi_learn_groups(&f, bl.samples ? bl.samples->v.s : NULL, n, 1, &g);
  int G = g.n_levels;
  mi_dummy(g.code, n, G, bl.y_scale, &ys);

  if (k > n - 1) k = n - 1;
  for (int q = 0; q < Q; q++) if (k > bl.b[q].p) k = bl.b[q].p;
  int *keep = ints((size_t) Q * (size_t) k);
  for (int q = 0; q < Q; q++) for (int a = 0; a < k; a++) { int v = nf[q][a % lens[q]]; keep[q + (size_t) a * Q] = v < bl.b[q].p ? v : bl.b[q].p; }

  diablo_blocks_t b;
  diablo_fit_t    fit;
  stats_t        *st = (stats_t *) mi_alloc((size_t) Q, sizeof(stats_t));
  read_rows(&bl);
  init_n_ptrs(10 * Q + 10);
  set_blocks(&bl, NULL, 0, f.cpus, &b);
  diablo_fit(&b, ys.y, G, keep, k, design, max_iters, tol, f.cpus, &fit);
  for (int q = 0; q < Q; q++) {
    int p = bl.b[q].p;
    st[q].total = b.total[q];
    st[q].mu    = doubles((size_t) p);
    st[q].sd    = doubles((size_t) p);
    st[q].ss    = doubles((size_t) p);
    st[q].yx    = cells(p, G);
    pca_table_stats(b.tbl + q, st[q].mu, st[q].sd);
    pca_table_ss(b.tbl + q, st[q].ss);
    pca_cross(b.tbl + q, ys.y, G, st[q].yx, f.cpus);
    for (int j = 0; j < p; j++) st[q].sd[j] = st[q].sd[j] > 0 ? 1 / st[q].sd[j] : 0;
  }
  free_all();
  int kk = fit.k;
  if (kk < k) mi_warning("`n_axes` reduced from %d to %d: the rest of the blocks have no covariance with `groups`.", k, kk);
  mi_not_converged(fit.converged, kk, max_iters);

  const mi_node *axes = mi_axis_names("DIABLO", kk), *bn = mi_strings(bl.names, Q);
  mi_node       *scores = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) Q);
  for (int q = 0; q < Q; q++) scores->v.list[q] = block_result(&f, &bl, q, &fit, &st[q], &g, &ys, axes);
  mi_set(scores, "names", mi_result_node(bn));

  double *bw = cells(Q, kk), *th = cells(n, Q);
  mi_node *cr = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) Q * (size_t) Q * (size_t) kk), *dn = mi_node_new(mi_result_pool(), MI_T_LIST, 3);
  for (int h = 0; h < kk; h++) {
    for (int q = 0; q < Q; q++) memcpy(th + (size_t) q * n, fit.scores[q] + (size_t) h * n, (size_t) n * sizeof(double));
    correlations(th, n, Q, fit.y_scores + (size_t) h * n, bw + (size_t) h * Q);
    cor_matrix(th, n, Q, cr->v.d + (size_t) h * (size_t) Q * (size_t) Q);
  }
  const int dim[] = { Q, Q, kk };
  dn->v.list[0] = mi_result_node(bn);
  dn->v.list[1] = mi_result_node(bn);
  if (axes) dn->v.list[2] = mi_result_node(axes);
  mi_set(cr, "dim",      mi_ints(dim, 3));
  mi_set(cr, "dimnames", dn);

  mi_node *out = mi_list(7,
    "scores",        scores,
    "design",        design_node(design, &bl),
    "y_weights",     mi_named_matrix(fit.y_weights, G, kk, mi_strings(g.levels, G), axes),
    "y_scores",      mi_named_matrix(fit.y_scores, n, kk, bl.samples, axes),
    "block_weights", mi_named_matrix(bw, Q, kk, bn, axes),
    "correlation",   cr,
    "n_iters",       mi_ints_named(fit.n_iters, kk, axes));
  mi_set(out, "method", mi_string("diablo"));
  static const char *const KIND[] = { "diablo", "model", NULL }, *const BASE[] = { NULL };
  const char *plots[6];
  int         m = 0;
  if (kk) {
    plots[m++] = "scatter";
    if (Q > 1)  plots[m++] = "diablo";
    if (kk > 1) plots[m++] = "variables";
    plots[m++] = "bar";
    plots[m++] = "circos";
  }
  plots[m] = NULL;
  mi_stamp_t s = { KIND, BASE, "DIABLO (Block Sparse PLS-DA)", NULL, plots, norm_of(&bl) };
  mi_stamp(&f, out, &s);
  return out;
}


//======================================================
// diablo_tune()
//======================================================
static const char *const VOTES[] = { "weighted", "majority", NULL };

// diablo_vote(): the group of each of n samples, of what the blocks say (n x Q; -1: nothing).
static void vote_of (const int *cls, int n, int Q, const double *w, int majority, const char *const *levels, int K, int *out) {
  int     *perm = ints((size_t) K), *work = ints((size_t) K);
  double  *cnt = doubles((size_t) K);
  mi_key_t key = { NULL, levels, 0 };
  mi_order(&key, 1, K, perm, work);
  for (int i = 0; i < n; i++) {
    int none = 1, best = 0, ties = 0;
    for (int l = 0; l < K; l++) cnt[l] = majority ? 0 : -INFINITY;
    for (int q = 0; q < Q; q++) {
      int c = cls[i + (size_t) q * n];
      if (c < 0) continue;
      none   = 0;
      cnt[c] = majority ? cnt[c] + 1 : (mi_isfinite(cnt[c]) ? cnt[c] : 0) + w[q];
    }
    if (majority) {
      for (int l = 1; l < K; l++) if (cnt[l] > cnt[best]) best = l;
      for (int l = 0; l < K; l++) ties += cnt[l] == cnt[best];
      out[i] = none || ties > 1 ? -1 : best;
      continue;
    }
    for (int l = 1; l < K; l++) if (cnt[perm[l]] >= cnt[perm[best]]) best = l;
    out[i] = none ? -1 : perm[best];
  }
}

// One fold: its samples, and its fits.
typedef struct { int r, nt, nn, *te, *code; mi_dummy_t ys; diablo_cv_t cv; } fold_t;

// diablo_cv_classes(): each block's groups of the fold's samples (nt x Q) by
// component h + 1 of candidate c, and the blocks' weights.
static void fold_classes (const fold_t *d, int c, int Q, int h, int how, int *cls, double *w) {
  int nt = d->nt, nn = d->nn;
  for (int e = 0; e < nt * Q; e++) cls[e] = -1;
  for (int q = 0; q < Q; q++) w[q] = 0;
  if (!d->cv.fitted[c]) return;
  void   *mark = mi_mark();
  double *r = doubles((size_t) h + 1), *tt = cells(nn, h + 1), *sums;
  for (int q = 0; q < Q; q++) {
    memcpy(tt, d->cv.t_prev[q], (size_t) nn * (size_t) h * sizeof(double));
    memcpy(tt + (size_t) nn * (size_t) h, d->cv.t[q] + (size_t) c * nn, (size_t) nn * sizeof(double));
    const double *qq = y_loadings(&d->ys, tt, h + 1, &sums);
    for (int k = 0; k <= h; k++) correlations(tt + (size_t) k * nn, nn, 1, k < h ? d->cv.u_prev + (size_t) k * nn : d->cv.u + (size_t) c * nn, r + k);
    w[q] = mi_mean(r, (size_t) h + 1, 0);
    if (!mi_classify(d->cv.test[q] + (size_t) nt * (size_t) (h + 1) * (size_t) c, nt, tt, qq, h + 1, d->code, &d->ys, how, cls + (size_t) q * nt))
      for (int i = 0; i < nt; i++) cls[i + (size_t) q * nt] = -1;
  }
  mi_release(mark);
}

typedef struct { int n, *v; } grid_t;
static int by_size (const void *a, const void *b) { int x = *(const int *) a, y = *(const int *) b; return (x > y) - (x < y); }

static void local_norm (void *arg) { mi_check_local_norm(*(const int *) arg); }

static mi_node *run_diablo_tune (const mi_node *args) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", "folds", NULL };
  mi_frame_t  f;
  blocks_t    bl;
  mi_factor_t g;
  mi_frame_begin(&f, "diablo_tune", args);
  mi_step_tables(&f, "counts", "block");
  mi_check_arg(&f, "cpus");
  int how = mi_match_word(&f, "prediction", MI_PREDICTIONS), majority = mi_match_word(&f, "vote", VOTES), measure = mi_match_word(&f, "measure", MI_MEASURES);
  int    max_iters = mi_whole_least(&f, "max_iters", 1);
  double tol = mi_tol_above_0(&f), alpha;
  if (!mi_one_number(mi_frame_value(&f, "alpha"), &alpha) || !(alpha > 0 && alpha < 1)) mi_input_error("alpha", NULL, "`alpha` must be a number between 0 and 1.");
  mi_check_arg(&f, "seed");
  mi_na_rule(&f, COUNTS, VARS, 0);
  read_blocks(&f, &bl);
  int Q = bl.Q, n = bl.n;
  for (int q = 0; q < Q; q++) of_block(local_norm, &bl.b[q].norm, bl.names[q]);
  double            *design = design_of(&f, &bl);
  const char *const *ids = bl.samples ? bl.samples->v.s : NULL;
  mi_learn_groups(&f, ids, n, 1, &g);
  int G = g.n_levels;

  // Each block's grid for each component.
  const mi_node *nf = mi_frame_value(&f, "n_features"), **each = nf && nf->type == MI_T_LIST ? setting(nf, "n_features", bl.names, Q) : NULL;
  int            H = 0;
  for (int q = 0; each && q < Q; q++) if (each[q] && each[q]->type == MI_T_LIST && (int) each[q]->n > H) H = (int) each[q]->n;
  int any_list = 0;
  for (int q = 0; each && q < Q; q++) any_list |= each[q] && each[q]->type == MI_T_LIST;
  if (mi_given(&f, "n_axes") || !any_list) H = mi_at_most(mi_whole_least(&f, "n_axes", 1), "n_axes", 1000000);
  grid_t *grids = (grid_t *) mi_alloc((size_t) Q * (size_t) H + 1, sizeof(grid_t));
  for (int q = 0; q < Q; q++) {
    const mi_node *v = each ? each[q] : nf;
    int            list = v && v->type == MI_T_LIST;
    if (list && (int) v->n != H)
      mi_input_error("n_features", NULL, "`n_features` has %d grids for block \"%s\"; give one, or one per component (`n_axes` = %d).", (int) v->n, bl.names[q], H);
    for (int h = 0; h < H; h++) {
      grid_t *e = &grids[q + (size_t) h * Q];
      int     m = 0;
      e->v = mi_n_features_read(list ? v->v.list[h] : v, &e->n);
      for (int k = 0; k < e->n; k++) if (e->v[k] > bl.b[q].p) e->v[k] = bl.b[q].p;
      qsort(e->v, (size_t) e->n, sizeof(int), by_size);
      for (int k = 0; k < e->n; k++) if (!k || e->v[k] != e->v[k - 1]) e->v[m++] = e->v[k];
      e->n = m;
    }
  }
  for (int h = 0; h < H; h++) {
    double m = 1;
    for (int q = 0; q < Q; q++) m *= grids[q + (size_t) h * Q].n;
    if (m > 1e6) mi_input_error("n_features", NULL, "`n_features` gives more than 1,000,000 combinations of the blocks' numbers.");
  }
  int R, *fold = mi_tune_folds(&f, &g, ids, n, &R), n_rows = 0;
  read_rows(&bl);
  for (int h = 0; h < H; h++) { int m = 1; for (int q = 0; q < Q; q++) m *= grids[q + (size_t) h * Q].n; n_rows += m; }

  // The tables of the result: `error`, and `performance`.
  mi_pool  *pool = mi_result_pool();
  mi_node  *err = mi_df_new(n_rows), *perf = mi_df_new(H * 3 * (Q + 2)), **cols = (mi_node **) mi_alloc((size_t) Q + 3, sizeof(mi_node *)), *pc[5];
  static const char *const PERF[] = { "component", "prediction", "vote", "error", "error_sd" };
  for (int c = 0; c < Q + 3; c++) cols[c] = mi_node_new(pool, c <= Q ? MI_T_INTEGER : MI_T_DOUBLE, (size_t) n_rows);
  for (int c = 0; c < 5; c++)     pc[c]   = mi_node_new(pool, c == 0 ? MI_T_INTEGER : c < 3 ? MI_T_STRING : MI_T_DOUBLE, (size_t) (H * 3 * (Q + 2)));

  int     *chosen = ints((size_t) Q * (size_t) H);
  double  *err_rep = cells(R, H), *err_cls = cells(G, H);
  // (Not in the loop, whose memory is released at each turn.)
  const char **label = (const char **) mi_alloc((size_t) Q, sizeof(char *));
  for (int q = 0; q < Q; q++) label[q] = mi_pool_string(pool, bl.names[q]);
  for (int h = 0, at = 0, line = 0; h < H; h++) {
    void *mark = mi_mark();
    int   m = 1, nf_all = 0, *cmb;
    for (int q = 0; q < Q; q++) m *= grids[q + (size_t) h * Q].n;
    cmb = ints((size_t) Q * (size_t) m);
    for (int c = 0; c < m; c++) for (int q = 0, rest = c; q < Q; q++) { const grid_t *e = &grids[q + (size_t) h * Q]; cmb[q + (size_t) c * Q] = e->v[rest % e->n]; rest /= e->n; }
    size_t  N = (size_t) n * (size_t) m;
    int    *pred = ints(N * (size_t) R);
    for (int r = 0; r < R; r++) { int b = 0; for (int i = 0; i < n; i++) if (fold[i + (size_t) r * n] > b) b = fold[i + (size_t) r * n]; nf_all += b; }
    fold_t *fits = (fold_t *) mi_alloc((size_t) nf_all, sizeof(fold_t));
    int     n_fits = 0, *cls = ints((size_t) n * (size_t) Q), *out = ints((size_t) n);
    double *w = doubles((size_t) Q);

    for (int r = 0; r < R; r++) {
      const int *b = fold + (size_t) r * n;
      int        last = 0;
      for (int i = 0; i < n; i++) if (b[i] > last) last = b[i];
      for (int v = 1; v <= last; v++) {
        fold_t *d   = &fits[n_fits++];
        int    *trn = ints((size_t) n);
        d->r = r; d->nt = d->nn = 0; d->te = ints((size_t) n); d->code = ints((size_t) n);
        for (int i = 0; i < n; i++) if (b[i] == v) d->te[d->nt++] = i; else { d->code[d->nn] = g.code[i]; trn[d->nn++] = i; }
        mi_dummy(d->code, d->nn, G, bl.y_scale, &d->ys);
        d->cv.t_prev = (double **) mi_alloc((size_t) Q, sizeof(double *));
        d->cv.t      = (double **) mi_alloc((size_t) Q, sizeof(double *));
        d->cv.test   = (double **) mi_alloc((size_t) Q, sizeof(double *));
        d->cv.u_prev = cells(d->nn, h);
        d->cv.u      = cells(d->nn, m);
        d->cv.fitted = ints((size_t) m);
        ecomatrix_t **te = (ecomatrix_t **) mi_alloc((size_t) Q, sizeof(ecomatrix_t *));
        for (int q = 0; q < Q; q++) {
          d->cv.t_prev[q] = cells(d->nn, h);
          d->cv.t[q]      = cells(d->nn, m);
          d->cv.test[q]   = doubles((size_t) d->nt * (size_t) (h + 1) * (size_t) m);
        }
        init_n_ptrs(20 * Q + 10);
        for (int q = 0; q < Q; q++) {
          te[q] = rows_of(&bl.b[q], d->te, d->nt);
          spls_new_table(te[q], bl.b[q].norm, bl.b[q].pseudocount, f.cpus);
        }
        diablo_blocks_t t;
        set_blocks(&bl, trn, d->nn, f.cpus, &t);
        (void) diablo_cv_fold(&t, te, d->ys.y, G, chosen, h, cmb, m, design, max_iters, tol, f.cpus, &d->cv);
        free_all();
        for (int c = 0; c < m; c++) {
          fold_classes(d, c, Q, h, how, cls, w);
          vote_of(cls, d->nt, Q, w, majority, g.levels, G, out);
          for (int i = 0; i < d->nt; i++) pred[d->te[i] + (size_t) n * ((size_t) c + (size_t) m * (size_t) r)] = out[i];
        }
      }
    }

    double *e = cells(m, R), *me = doubles((size_t) m), *sd = doubles((size_t) m), *by = cells(G, R);
    int     best = 0;
    for (int c = 0; c < m; c++) for (int r = 0; r < R; r++) e[c + (size_t) r * m] = mi_error_rate(pred + (size_t) n * ((size_t) c + (size_t) m * (size_t) r), g.code, n, G, measure);
    mi_row_sums(e, (size_t) m, (size_t) R, 1, 0, me);
    for (int c = 1; c < m; c++) if (me[c] < me[best]) best = c;
    for (int c = 0; c < m; c++) sd[c] = MI_NA_REAL;
    if (R > 1) mi_row_sd(e, m, R, sd);
    for (int r = 0; r < R; r++) {
      err_rep[r + (size_t) h * R] = e[best + (size_t) r * m];
      mi_class_errors(pred + (size_t) n * ((size_t) best + (size_t) m * (size_t) r), g.code, n, G, by + (size_t) r * G);
    }
    mi_row_sums(by, (size_t) G, (size_t) R, 1, 0, err_cls + (size_t) h * G);
    for (int q = 0; q < Q; q++) chosen[q + (size_t) h * Q] = cmb[q + (size_t) best * Q];
    for (int c = 0; c < m; c++, at++) {
      cols[0]->v.i[at] = h + 1;
      for (int q = 0; q < Q; q++) cols[q + 1]->v.i[at] = cmb[q + (size_t) c * Q];
      cols[Q + 1]->v.d[at] = me[c];
      cols[Q + 2]->v.d[at] = sd[c];
    }

    // diablo_performance(): the errors of that combination by each rule, of each block and vote.
    for (int pr = 0; pr < 3; pr++) {
      int     V = Q + 2, *pb = ints((size_t) n * (size_t) V * (size_t) R);
      double *ev = cells(V, R), *mv = doubles((size_t) V), *sv = doubles((size_t) V);
      for (int u = 0; u < n_fits; u++) {
        const fold_t *d = &fits[u];
        fold_classes(d, best, Q, h, pr, cls, w);
#define PB(i, v) pb[d->te[i] + (size_t) n * ((size_t) (v) + (size_t) V * (size_t) d->r)]
        for (int q = 0; q < Q; q++) for (int i = 0; i < d->nt; i++) PB(i, q) = cls[i + (size_t) q * d->nt];
        for (int v = 0; v < 2; v++) {
          vote_of(cls, d->nt, Q, w, v == 0, g.levels, G, out);
          for (int i = 0; i < d->nt; i++) PB(i, Q + v) = out[i];
        }
#undef PB
      }
      for (int v = 0; v < V; v++) for (int r = 0; r < R; r++) ev[v + (size_t) r * V] = mi_error_rate(pb + (size_t) n * ((size_t) v + (size_t) V * (size_t) r), g.code, n, G, measure);
      mi_row_sums(ev, (size_t) V, (size_t) R, 1, 0, mv);
      for (int v = 0; v < V; v++) sv[v] = MI_NA_REAL;
      if (R > 1) mi_row_sd(ev, V, R, sv);
      for (int v = 0; v < V; v++, line++) {
        pc[0]->v.i[line] = h + 1;
        pc[1]->v.s[line] = MI_PREDICTIONS[pr];
        pc[2]->v.s[line] = v < Q ? label[v] : v == Q ? "majority" : "weighted";
        pc[3]->v.d[line] = mv[v];
        pc[4]->v.d[line] = sv[v];
      }
    }
    mi_release(mark);
  }
  mi_df_add(err, "component", cols[0]);
  for (int q = 0; q < Q; q++) mi_df_add(err, mi_pool_string(pool, bl.names[q]), cols[q + 1]);
  mi_df_add(err, "error",    cols[Q + 1]);
  mi_df_add(err, "error_sd", cols[Q + 2]);
  for (int c = 0; c < 5; c++) mi_df_add(perf, PERF[c], pc[c]);

  const mi_node *axes = mi_axis_names("DIABLO", H), *reps = mi_axis_names("repeat", R);
  mi_node       *own = mi_node_new(pool, MI_T_LIST, (size_t) Q);
  int           *row = ints((size_t) H);
  for (int q = 0; q < Q; q++) {
    for (int h = 0; h < H; h++) row[h] = chosen[q + (size_t) h * Q];
    own->v.list[q] = mi_ints_named(row, H, axes);
  }
  mi_set(own, "names", mi_strings(bl.names, Q));
  mi_node *out = mi_list(7,
    "error",         err,
    "n_features",    own,
    "n_axes",        mi_int(mi_choose_axes(err_rep, R, H, alpha)),
    "error_repeats", mi_named_matrix(err_rep, R, H, reps, axes),
    "error_class",   mi_named_matrix(err_cls, G, H, mi_strings(g.levels, G), axes),
    "performance",   perf,
    "folds",         mi_int_matrix(fold, n, R, bl.samples, reps));
  mi_set(out, "method",     mi_string("diablo_tune"));
  mi_set(out, "prediction", mi_string(MI_PREDICTIONS[how]));
  mi_set(out, "vote",       mi_string(VOTES[majority]));
  mi_set(out, "measure",    mi_string(MI_MEASURES[measure]));
  mi_set(out, "alpha",      mi_result_node(mi_frame_value(&f, "alpha")));
  static const char *const KIND[] = { "diablo_tune", NULL }, *const BASE[] = { NULL };
  mi_stamp_t s = { KIND, BASE, NULL, NULL, NULL, norm_of(&bl) };
  mi_stamp(&f, out, &s);
  return out;
}


//======================================================
// The functions.
//======================================================
//======================================================
// predict() of a diablo() result (predict_mieco_diablo()):
// `.predict` calls it.
//======================================================
typedef struct { const mi_frame_t *f; const mi_node *counts, *margin; int h; mi_projection_t *o; double *t; int n; const mi_node *samples; } projects_t;

static void project_block (void *arg) {   // diablo_project()
  static const char *const NAMES[] = { "counts", "margin" };
  projects_t *a = (projects_t *) arg;
  mi_frame_t  f;
  mi_dims_t   d;
  mi_node    *args = mi_node_new(NULL, MI_T_LIST, 2);
  if (!a->o->ok) mi_input_error("object", NULL, "`object` must be a diablo() result.");
  mi_check_local_norm(a->o->norm);
  args->v.list[0] = (mi_node *) a->counts;
  args->v.list[1] = (mi_node *) a->margin;
  mi_node_set_attr(NULL, args, "names", mi_node_wrap(NULL, MI_T_STRING, NAMES, 2));
  mi_frame_begin(&f, "diablo", args);
  f.cpus = a->f->cpus;
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  a->t = mi_project(&f, a->o, a->h);
  mi_dims_read(&f, &d);
  a->n       = d.n;
  a->samples = d.samples;
}

static mi_node *predict_diablo (const mi_node *args) {

  static const char *const TYPES[] = { "class", "blocks", "scores", "dummy", NULL };
  mi_frame_t f;
  mi_frame_begin(&f, ".predict_diablo", args);
  const mi_node *counts = mi_frame_value(&f, "counts"), *object = mi_frame_value(&f, "object"), *scores = mi_node_get(object, "scores"), *bn = mi_node_attr(scores, "names"), *own;
  if (!counts) mi_input_error("counts", NULL, "`counts` (the new samples) is required.");
  int how = mi_match_word(&f, "prediction", MI_PREDICTIONS), majority = mi_match_word(&f, "vote", VOTES), type = mi_match_word(&f, "type", TYPES);
  mi_check_arg(&f, "cpus");
  if (!scores || scores->type != MI_T_LIST || !scores->n || !bn) mi_input_error("object", NULL, "`object` must be a diablo() result.");
  own = mi_node_attr(counts, "names");
  if (counts->type != MI_T_LIST || mi_node_inherits(counts, "data.frame") || mi_node_attr(counts, "dim") || !own) mi_input_error("counts", NULL, "`counts` must be a named list of tables, named as the fit's blocks.");
  int          B = (int) scores->n, N = (int) counts->n, Q = 0, m = 0, *of, *use = ints((size_t) B);
  const char **lost = (const char **) mi_alloc((size_t) (B > N ? B : N) + 1, sizeof(char *)), **names = (const char **) mi_alloc((size_t) B + 1, sizeof(char *));
  if (mi_match_names(own->v.s, N, bn->v.s, B, &of)) {
    mi_names_t extra = { NULL, 0, 0 };
    for (int k = 0; k < N; k++) if (of[k] < 0) mi_names_add(&extra, own->v.s[k] ? own->v.s[k] : "NA");
    mi_input_error("counts", NULL, "`counts` has blocks the fit doesn't: %s.", mi_name_list(extra.s, extra.n));
  }
  for (int q = 0; q < B; q++) {
    int at = -1;
    for (int k = N - 1; k >= 0; k--) if (of[k] == q) at = k;
    if (at < 0) { lost[m++] = bn->v.s[q]; continue; }
    use[Q]     = q;
    names[Q++] = bn->v.s[q];
  }
  if (m) mi_warning("Block%s %s %s not in `counts`, so %s left out.", m > 1 ? "s" : "", mi_name_list(lost, m), m > 1 ? "are" : "is", m > 1 ? "they are" : "it is");
  if (!Q) mi_input_error("counts", NULL, "`counts` must be a named list of tables, named as the fit's blocks.");
  const mi_node **margin = setting(mi_frame_value(&f, "margin"), "margin", own->v.s, N);

  mi_projection_t *o = (mi_projection_t *) mi_alloc((size_t) Q, sizeof(mi_projection_t)), first;
  mi_project_read(scores->v.list[0], &first);
  if (!first.ok) mi_input_error("object", NULL, "`object` must be a diablo() result.");
  int h = mi_project_axes(&f, first.k), nn, G = first.g, scale = 0, all = 1;
  double         **t = (double **) mi_alloc((size_t) Q, sizeof(double *));
  const mi_node  **ids = (const mi_node **) mi_alloc((size_t) Q, sizeof(mi_node *)), *s1;
  int             *n = ints((size_t) Q);
  for (int q = 0; q < Q; q++) {
    int at = 0;
    while (!own->v.s[at] || strcmp(own->v.s[at], names[q]) != 0) at++;
    mi_project_read(scores->v.list[use[q]], &o[q]);
    if (o[q].k != first.k || o[q].g != G || o[q].n != first.n) o[q].ok = 0;
    projects_t a = { &f, counts->v.list[at], margin[at], h, &o[q], NULL, 0, NULL };
    of_block(project_block, &a, names[q]);
    t[q]   = a.t;
    n[q]   = a.n;
    ids[q] = a.samples;
    all   &= a.samples != NULL;
  }

  // The samples: matched by name across blocks.
  s1 = ids[0];
  nn = n[0];
  for (int q = 1; q < Q; q++) {
    if (!all) { if (n[q] != nn) mi_input_error(NULL, NULL, "The blocks of `counts` have different numbers of samples."); continue; }
    int *at, *back, differ = n[q] != nn;
    differ |= mi_match_names(s1->v.s, nn, ids[q]->v.s, n[q], &at) > 0;
    differ |= mi_match_names(ids[q]->v.s, n[q], s1->v.s, nn, &back) > 0;
    if (differ) mi_input_error(NULL, NULL, "Blocks \"%s\" and \"%s\" of `counts` have different samples.", names[0], names[q]);
    double *x = cells(nn, h);
    for (int a = 0; a < h; a++) for (int i = 0; i < nn; i++) x[i + (size_t) a * nn] = t[q][at[i] + (size_t) a * nn];
    t[q]   = x;
    ids[q] = s1;
  }

  mi_node *out = mi_node_new(mi_result_pool(), MI_T_LIST, (size_t) Q);
  if (type == 2) {
    for (int q = 0; q < Q; q++) out->v.list[q] = mi_named_matrix(t[q], nn, h, ids[q], o[q].axes ? mi_strings(o[q].axes->v.s, h) : NULL);
    mi_set(out, "names", mi_strings(names, Q));
    return out;
  }
  mi_dummy_t ys;
  for (int q = 0; q < B; q++) scale |= !is_null(mi_node_attr(scores->v.list[q], "scale"));
  mi_dummy(first.code, first.n, G, scale, &ys);
  if (type == 3) {
    for (int q = 0; q < Q; q++) out->v.list[q] = mi_dummy_predicted(t[q], nn, h, &o[q], &ys, s1);
    mi_set(out, "names", mi_strings(names, Q));
    return out;
  }
  int *cls = ints((size_t) nn * (size_t) Q), *res = ints((size_t) nn);
  for (int q = 0; q < Q; q++) if (!mi_classify(t[q], nn, o[q].tr, o[q].q, h, first.code, &ys, how, cls + (size_t) q * nn)) mi_input_error("prediction", NULL, "%s", MI_SINGULAR);
  if (type == 1) {
    mi_node *df = mi_df_new(nn);
    for (int q = 0; q < Q; q++) mi_df_add(df, names[q], mi_classes_node(cls + (size_t) q * nn, nn, first.levels, NULL));
    if (s1) {
      if (any_twice(s1)) mi_error("duplicate 'row.names' are not allowed");   // (R's own words.)
      mi_df_row_names(df, s1->v.s);
    }
    mi_df_built(df);
    return df;
  }
  int           rows = 0, cols = 0;
  const double *each = mi_fit_matrix(mi_node_get(object, "block_weights"), &rows, &cols, NULL, NULL);
  double       *w = doubles((size_t) B), *wq = doubles((size_t) Q);
  if (!each || rows != B) mi_input_error("object", NULL, "`object` must be a diablo() result.");
  mi_row_sums(each, (size_t) rows, (size_t) cols, 1, 0, w);
  for (int q = 0; q < Q; q++) wq[q] = w[use[q]];
  vote_of(cls, nn, Q, wq, majority, first.levels->v.s, G, res);
  return mi_classes_node(res, nn, first.levels, s1);
}

static const mi_arg_t ARGS_PREDICT[] = {
  MI_ARG("object"), MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_NULL("n_axes"), MI_ARG_STR("prediction", "max"), MI_ARG_STR("vote", "weighted"), MI_ARG_STR("type", "class"), MI_ARG_CPUS, MI_ARGS_END };


static const mi_arg_t ARGS_DIABLO[] = {
  MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("n_features"), MI_ARG_DBL("design", 0.1), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"),
  MI_ARG_STR("pseudocount", "auto"), MI_ARG_LGL("scale", 1), MI_ARG_INT("n_axes", 2), MI_ARG_INT("max_iters", 500), MI_ARG_DBL("tol", 1e-6), MI_ARG_CPUS, MI_ARGS_END };
static const mi_arg_t ARGS_DIABLO_TUNE[] = {
  MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_NUMBERS("n_features", "5 10 20"), MI_ARG_DBL("design", 0.1), MI_ARG_INT("margin", 1), MI_ARG_STR("norm", "none"),
  MI_ARG_STR("pseudocount", "auto"), MI_ARG_LGL("scale", 1), MI_ARG_INT("n_axes", 2), MI_ARG_STR("prediction", "max"), MI_ARG_STR("vote", "weighted"), MI_ARG_STR("measure", "ber"),
  MI_ARG_STR("n_folds", "auto"), MI_ARG_NULL("folds"), MI_ARG_INT("n_repeats", 10), MI_ARG_DBL("alpha", 0.01), MI_ARG_INT("max_iters", 500), MI_ARG_DBL("tol", 1e-6),
  MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_DIABLO[] = {
  { "diablo",      run_diablo,      ARGS_DIABLO },
  { "diablo_tune", run_diablo_tune, ARGS_DIABLO_TUNE },
  { ".predict_diablo", predict_diablo, ARGS_PREDICT },
  { NULL, NULL, NULL } };

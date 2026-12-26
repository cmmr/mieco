// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// lefse() by name (plans/core_call.md, "Family B6, as built"). Ported from
// mieco's own R code around its port of LEfSe (MIT, whose notice is in
// lefse.c): R/lefse.r, and taxonomy_tree() of R/taxonomy_tree.r. The numbers
// are lefse.c's.

#include "da_model.h"
#include "call.h"
#include "call_tables.h"
#include "da_tests.h"
#include "dist.h"
#include "lefse.h"
#include "stats.h"

static double *doubles (size_t n) { return (double *) mi_alloc(n + 1, sizeof(double)); }
static int    *ints    (size_t n) { return (int *)    mi_alloc(n + 1, sizeof(int)); }


//======================================================
// taxonomy_tree(): the clades of a taxonomy, in the order
// of their lineages' names, a clade before its children.
//======================================================
typedef struct {
  int           C;                // Clades.
  const char  **label, **name;    // C
  int          *rank, *parent;    // C: from 1; parent 0: the root
  int          *code;             // features x ranks: each one's clade from 1, or 0
  int          *rank1, n1;        // The clades of rank 1, by their first feature.
  mi_node      *tree;
} clades_t;

static void read_clades (const mi_taxonomy_t *t, clades_t *k) {

  int D = t->n, R = t->n_ranks, C = 0, *at;
  size_t        N = (size_t) D * (size_t) R;
  const char  **name = (const char **) mi_alloc(N + 1, sizeof(char *)), **key = (const char **) mi_alloc((size_t) D + 1, sizeof(char *));
  const char  **line = (const char **) mi_alloc((size_t) D + 1, sizeof(char *)), **label = (const char **) mi_alloc(N + 1, sizeof(char *));
  int          *code = ints(N), *rank = ints(N), *parent = ints(N), *first = ints(N);
  // A lineage stops at its first missing rank.
  for (int r = 0; r < R; r++) for (int j = 0; j < D; j++) name[j + (size_t) r * D] = r && !name[j + (size_t) (r - 1) * D] ? NULL : t->name[j + (size_t) r * D];
  // Rank by rank, a clade for each different lineage.
  for (int r = 0; r < R; r++) {
    size_t o = (size_t) r * D;
    for (int j = 0; j < D; j++) key[j] = name[o + j] ? mi_text("%d\r%s", r ? code[o - D + j] : 0, name[o + j]) : NULL;
    mi_match_names(key, D, key, D, &at);
    for (int j = 0; j < D; j++) {
      code[o + j] = 0;
      if (at[j] < 0) continue;
      if (at[j] == j) {
        rank[C]   = r + 1;
        parent[C] = r ? code[o - D + j] : 0;
        first[C]  = j;
        label[C]  = r ? mi_text("%s|%s", line[j], name[o + j]) : name[o + j];
        code[o + j] = ++C;
      }
      else code[o + j] = code[o + at[j]];
    }
    for (int j = 0; j < D; j++) if (code[o + j]) line[j] = label[code[o + j] - 1];
  }
  if (!C) mi_input_error("taxonomy", NULL, "`taxonomy` gives no clades: every feature lacks a name at the first rank.");
  mi_names_t twice = { NULL, 0, 0 };
  mi_match_names(label, C, label, C, &at);
  for (int c = 0; c < C; c++) if (at[c] != c) mi_names_add(&twice, label[c]);
  if (twice.n) {
    const char *all = "";
    for (int c = 0; c < twice.n && c < 5; c++) all = mi_text("%s%s\"%s\"", all, c ? ", " : "", twice.s[c]);
    mi_input_error("taxonomy", NULL, "`taxonomy` gives different lineages the same label (a name contains \"|\"): %s.", all);
  }

  // By the lineages' names, a missing one first: a mark before each name.
  mi_key_t *keys = (mi_key_t *) mi_alloc((size_t) R, sizeof(mi_key_t));
  int      *ord = ints((size_t) C), *pos = ints((size_t) C + 1), *work = ints((size_t) C);
  for (int r = 0; r < R; r++) {
    const char **s = (const char **) mi_alloc((size_t) C + 1, sizeof(char *));
    for (int c = 0; c < C; c++) s[c] = rank[c] > r ? mi_text("b%s", name[first[c] + (size_t) r * D]) : "a";
    keys[r] = (mi_key_t) { NULL, s, 0 };
  }
  mi_order(keys, R, C, ord, work);
  pos[0] = 0;
  for (int c = 0; c < C; c++) pos[ord[c] + 1] = c + 1;
  k->C      = C;
  k->label  = (const char **) mi_alloc((size_t) C + 1, sizeof(char *));
  k->name   = (const char **) mi_alloc((size_t) C + 1, sizeof(char *));
  k->rank   = ints((size_t) C);
  k->parent = ints((size_t) C);
  k->code   = code;
  k->rank1  = ints((size_t) C);
  k->n1     = 0;
  for (int c = 0; c < C; c++) {
    int o = ord[c];
    k->label[c]  = label[o];
    k->name[c]   = name[first[o] + (size_t) (rank[o] - 1) * D];
    k->rank[c]   = rank[o];
    k->parent[c] = pos[parent[o]];
    if (rank[c] == 1) k->rank1[k->n1++] = pos[c + 1];   // (Clades of rank 1 were made in the order of their first features.)
  }
  for (size_t i = 0; i < N; i++) code[i] = pos[code[i]];

  // The nodes: tips (clades with no child) from 1 in this order, the root after
  // them, then the other clades.
  int *inner = ints((size_t) C + 1), *node = ints((size_t) C), tips = 0, a = 0, b = 0;
  for (int c = 0; c <= C; c++) inner[c] = 0;
  for (int c = 0; c < C; c++) inner[k->parent[c]] = 1;
  for (int c = 1; c <= C; c++) tips += !inner[c];
  const char **tip = (const char **) mi_alloc((size_t) C + 1, sizeof(char *)), **own = (const char **) mi_alloc((size_t) C + 1, sizeof(char *));
  own[b++] = "";
  for (int c = 0; c < C; c++) {
    if (inner[c + 1]) { own[b] = k->label[c]; node[c] = tips + ++b; }
    else              { tip[a] = k->label[c]; node[c] = ++a; }
  }
  const int dim[] = { C, 2 };
  mi_node *edge = mi_node_new(mi_result_pool(), MI_T_INTEGER, 2 * (size_t) C);
  double  *one  = doubles((size_t) C);
  for (int c = 0; c < C; c++) { edge->v.i[c] = k->parent[c] ? node[k->parent[c] - 1] : tips + 1; edge->v.i[C + c] = node[c]; one[c] = 1; }
  mi_set(edge, "dim", mi_ints(dim, 2));
  k->tree = mi_list(5, "edge", edge, "edge.length", mi_dbls(one, C), "Nnode", mi_int(C - tips + 1), "tip.label", mi_strings(tip, tips), "node.label", mi_strings(own, b));
  mi_set(k->tree, "class", mi_string("phylo"));
  mi_set(k->tree, "order", mi_string("cladewise"));
  mi_set(k->tree, "ranks", mi_strings(t->ranks, R));
}

// The clades' sums as a table, and each sample's total of its rank-1 clades and
// of its features with no rank-1 name (lefse_clades()).
static double *clade_table (const mi_frame_t *f, const clades_t *k, int n, int D, int R, da_table_t *tab) {
  size_t         N = (size_t) D * (size_t) R;
  int           *clade = ints(N), *top = ints((size_t) k->n1);
  double        *div = doubles((size_t) n);
  lefse_clades_t c;
  for (size_t i = 0; i < N; i++) clade[i] = k->code[i] - 1;
  for (int i = 0; i < k->n1; i++) top[i] = k->rank1[i] - 1;
  init_n_ptrs(20);
  lefse_clades(mi_table_matrix(&f->counts, f->margin), clade, R, k->C, top, k->n1, f->cpus, &c, div);
  free_all();
  tab->n    = n;
  tab->D    = k->C;
  tab->fpos = ints((size_t) k->C + 1);
  tab->fsam = ints((size_t) c.nnz);
  tab->fval = doubles((size_t) c.nnz);
  tab->z0   = doubles((size_t) n);
  int *fill = ints((size_t) k->C + 1), *by = ints((size_t) c.nnz), *head = ints((size_t) n + 1);
  for (int i = 0; i <= n; i++) head[i] = 0;
  for (int i = 0; i < n; i++)  tab->z0[i] = 0;
  for (int i = 0; i <= k->C; i++) tab->fpos[i] = 0;
  // (By sample first, so that each feature has its samples in order.)
  for (int e = 0; e < c.nnz; e++) { head[c.i[e]]++; tab->fpos[c.j[e]]++; }
  for (int i = 1; i <= n; i++)    head[i] += head[i - 1];
  for (int i = 1; i <= k->C; i++) tab->fpos[i] += tab->fpos[i - 1];
  for (int e = 0; e < c.nnz; e++) by[head[c.i[e] - 1]++] = e;
  memcpy(fill, tab->fpos, ((size_t) k->C + 1) * sizeof(int));
  for (int x = 0; x < c.nnz; x++) {
    int e = by[x], at = fill[c.j[e] - 1]++;
    tab->fsam[at] = c.i[e] - 1;
    tab->fval[at] = c.v[e];
  }
  return div;
}


//======================================================
// lefse_wilcoxon(): test_rep_wilcoxon_r(), for the nf
// features `fi`: whether each passes.
//======================================================
typedef struct { int k, n_sub, *sub, *sub_class, *size; const char **sub_name; } groups_t;   // sub_name: NULL without subgroups

static void wilcoxon (const mi_frame_t *f, const da_table_t *tab, const groups_t *g, const double *total, int n_total, const int *fi, int nf,
                      int same_only, int all_pairs, int least, double alpha, int *pass) {

  int     k = g->k, S = g->n_sub, np = 0, *pa = ints((size_t) S * (size_t) S), *pb = ints((size_t) S * (size_t) S), *pair = ints((size_t) S * (size_t) S), pairs = 0;
  for (int a = 0; a < k; a++) for (int b = a + 1; b < k; b++, pairs++) for (int i = 0; i < S; i++) for (int j = 0; j < S; j++) {
    if (g->sub_class[i] != a || g->sub_class[j] != b || (g->sub_name && same_only && strcmp(g->sub_name[i], g->sub_name[j]) != 0)) continue;
    pa[np]     = i;
    pb[np]     = j;
    pair[np++] = pairs;
  }
  size_t  N = (size_t) nf * (size_t) np;
  double *p = doubles(N), *m1 = doubles(N), *m2 = doubles(N);
  int    *same = ints(N), *in = ints((size_t) k * (size_t) nf), *any = ints((size_t) nf);
  lefse_wilcoxon(tab, total, n_total, fi, nf, g->sub, S, pa, pb, np, f->cpus, p, m1, m2, same);

  // The decisions, comparison by comparison, as LEfSe makes them: a pair of
  // classes differs when all its comparisons do, the same way.
  for (int j = 0; j < k * nf; j++) in[j] = 1;
  for (int j = 0; j < nf; j++) any[j] = 1;
  for (int a = 0, c = 0, at = 0; a < k; a++) for (int b = a + 1; b < k; b++, at++) {
    int from = c;
    while (c < np && pair[c] == at) c++;
    for (int j = 0; j < nf; j++) {
      int broken = 0, first = 1, way = 0;
      for (int e = from; e < c && !broken; e++) {
        size_t i   = (size_t) e * (size_t) nf + (size_t) j;
        int    few = g->size[pa[e]] < least || g->size[pb[e]] < least, less = m1[i] < m2[i], differs = few || p[i] < 2 * alpha;
        // (Both subgroups hold one and the same value: fails.)
        if (same[i] || !differs || (!first && (less != way || m1[i] == m2[i]))) broken = 1;
        else if (first) { way = less; first = 0; }
      }
      if (broken) in[a + j * k] = in[b + j * k] = any[j] = 0;
    }
  }
  for (int j = 0; j < nf; j++) {
    pass[j] = any[j];
    for (int c = 0; c < k && !all_pairs && k > 2; c++) pass[j] |= in[c + j * k];
  }
}


//======================================================
// lefse() (lefse_run()).
//======================================================
static double number (const mi_frame_t *f, const char *arg, double hi, int hi_ok, const char *what) {
  double v;
  MI_DA_NUMBER(f, arg, v, mi_isfinite(v) && (hi == INFINITY || v > 0) && (hi_ok ? v <= hi : v < hi), "`%s` must be %s.", arg, what);
  return v;
}

static int whole (const mi_frame_t *f, const char *arg, int lo) {
  double v;
  MI_DA_NUMBER(f, arg, v, mi_isfinite(v) && v == floor(v) && v >= lo && v <= INT_MAX, "`%s` must be a whole number of at least %d.", arg, lo);
  return (int) v;
}

static mi_node *run_lefse (const mi_node *args) {

  static const char *const COUNTS[] = { "counts", NULL }, *const VARS[] = { "groups", "subgroups", NULL };
  mi_frame_t    f;
  mi_da_input_t in;
  mi_da_rows_t  r;
  mi_variable_t v;
  mi_factor_t   g, sg;
  mi_taxonomy_t t;
  clades_t      cl;
  memset(&in, 0, sizeof(in));
  memset(&cl, 0, sizeof(cl));
  mi_frame_begin(&f, "lefse", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  mi_zeros_arg(&f);
  const mi_node *orig = mi_frame_value(&f, "counts"), *taxonomy = mi_frame_value(&f, "taxonomy"), *t0 = mi_frame_value(&f, "total"), *subs = mi_frame_value(&f, "subgroups");
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mi_na_rule(&f, COUNTS, VARS, 0);
  mi_check_arg(&f, "cpus");
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "counts");   // (Those of the samples kept.)
  mi_check_arg(&f, "margin");
  mi_check_values(&f, MI_V_NUMERIC | MI_V_FINITE | MI_V_NONNEG);
  static const char *const SHARE = "a single number strictly between 0 and 1";
  in.alpha = number(&f, "alpha", 1, 0, SHARE);
  double w_alpha = number(&f, "wilcoxon_alpha", 1, 0, SHARE), fraction = number(&f, "boot_fraction", 1, 1, "a single number above 0 and at most 1");
  double lda_min = number(&f, "lda_threshold", INFINITY, 0, "a single finite number"), total = MI_NA_REAL;
  if (t0->type != MI_T_NULL) MI_DA_NUMBER(&f, "total", total, mi_isfinite(total) && total > 0, "`total` must be NULL or a single positive number.");
  int n_boot = whole(&f, "n_bootstraps", 1), least = whole(&f, "min_subgroup", 0);
  int by_wilcoxon = mi_flag_arg(&f, "wilcoxon"), all_pairs = mi_flag_arg(&f, "one_against_one"), same_only = mi_flag_arg(&f, "same_subgroups");
  in.p_adjust = mi_pairwise_method(&f, 1, 1);
  mi_da_names(&f, &in);

  // Classes and subgroups (lefse_groups()): each class's subgroup values, in
  // order.
  int                n = in.n, k, m;
  const char *const *samples = in.samples ? in.samples->v.s : NULL;
  groups_t           s;
  mi_test_groups(&f, samples, n, "`counts`", &v);
  mi_groups_read(v.values, "groups", &g);
  k = g.n_levels;
  if (k < 2) mi_input_error("groups", NULL, "`groups` must have at least two groups.");
  memset(&s, 0, sizeof(s));
  s.k   = k;
  s.sub = ints((size_t) n);
  sg.n_levels = 1;
  if (subs->type != MI_T_NULL) mi_groups_read(mi_sample_values(&f, "subgroups", samples, n, "`counts`"), "subgroups", &sg);
  int keys = k * sg.n_levels, *seen = ints((size_t) keys);
  s.sub_class = ints((size_t) keys);
  s.size      = ints((size_t) keys);
  if (subs->type != MI_T_NULL) s.sub_name = (const char **) mi_alloc((size_t) keys + 1, sizeof(char *));
  for (int c = 0; c < keys; c++) seen[c] = 0;
  for (int i = 0; i < n; i++) seen[s.sub[i] = g.code[i] * sg.n_levels + (s.sub_name ? sg.code[i] : 0)]++;
  for (int c = 0; c < keys; c++) if (seen[c]) {
    s.sub_class[s.n_sub] = c / sg.n_levels;
    s.size[s.n_sub]      = seen[c];
    if (s.sub_name) s.sub_name[s.n_sub] = sg.levels[c % sg.n_levels];
    seen[c] = s.n_sub++;
  }
  for (int i = 0; i < n; i++) s.sub[i] = seen[s.sub[i]];
  m = (int) (n * fraction);
  if (m <= k)
    mi_input_error("boot_fraction", NULL, "`boot_fraction` leaves %d samples per bootstrap subsample: it must leave more than the %d groups.", m, k);

  // With a taxonomy, the clades are tested instead of the features: their sums,
  // each sample rescaled by its rank-1 clades' total.
  da_table_t tab;
  double    *scale = &total;
  int        n_scale = 1, D, taxa = taxonomy->type != MI_T_NULL;
  if (taxa) {
    mi_taxonomy_read(taxonomy, orig, in.features, in.D, &t);
    read_clades(&t, &cl);
    double *div = clade_table(&f, &cl, n, in.D, t.n_ranks, &tab);
    in.features = cl.label;
    in.D        = cl.C;
    if (!mi_isnan(total)) {
      scale   = div;
      n_scale = n;
      for (int i = 0; i < n; i++) div[i] = div[i] == 0 ? 0 : total / div[i];
    }
  }
  else {
    init_n_ptrs(10);
    da_table_set(mi_table_matrix(&f.counts, f.margin), NORM_NONE, 0, f.cpus, &tab);
    free_all();
  }
  D = in.D;


  //--------------------------------------------------------
  // Kruskal-Wallis, Wilcoxon, and the LDA effect size.
  //--------------------------------------------------------
  double      *H = doubles((size_t) D), *means = doubles((size_t) D * (size_t) k), *p = doubles((size_t) D), *q = doubles((size_t) D);
  double      *score = doubles((size_t) D), *big = doubles((size_t) D);
  int         *fi = ints((size_t) D), *pass = ints((size_t) D), nf = 0, nl = 0, *size = ints((size_t) k), smallest = n;
  const char **enriched = (const char **) mi_alloc((size_t) D + 1, sizeof(char *));
  mi_node     *wil = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) D), *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, (size_t) D);
  lefse_kw(&tab, scale, n_scale, g.code, k, f.cpus, H, means);
  for (int j = 0; j < D; j++) p[j] = mi_pchisq(H[j], k - 1, 0, 0);
  mi_adjust_runs(p, 1, D, D, 1, in.p_adjust, q);
  for (int j = 0; j < D; j++) {
    const double *x = means + (size_t) j * (size_t) k;
    int           a = 0;
    for (int c = 1; c < k; c++) if (x[c] > x[a]) a = c;
    enriched[j]  = g.levels[a];
    big[j]       = log10(x[a] > 1 ? x[a] : 1);
    score[j]     = NAN;
    wil->v.i[j]  = MI_NA_INT;
    if (q[j] < in.alpha) fi[nf++] = j;
  }
  if (by_wilcoxon && nf) {
    wilcoxon(&f, &tab, &s, scale, n_scale, fi, nf, same_only, all_pairs, least, w_alpha, pass);
    for (int j = 0; j < nf; j++) { wil->v.i[fi[j]] = pass[j]; if (pass[j]) fi[nl++] = fi[j]; }
  }
  else nl = nf;
  if (nl) {
    int     np = k * (k - 1) / 2, *pa = ints((size_t) np), *pb = ints((size_t) np), least_cl, *drawn = ints((size_t) m * (size_t) n_boot);
    double *x = doubles((size_t) n * (size_t) nl), *effect = doubles((size_t) nl * (size_t) np);
    for (int a = 0, e = 0; a < k; a++) for (int b = a + 1; b < k; b++, e++) { pa[e] = a; pb[e] = b; }
    for (int c = 0; c < k; c++) size[c] = 0;
    for (int i = 0; i < n; i++) size[g.code[i]]++;
    for (int c = 0; c < k; c++) if (size[c] < smallest) smallest = size[c];
    least_cl = (int) (smallest * fraction * fraction * 0.5);
    lefse_columns(&tab, scale, n_scale, fi, nl, x);
    lefse_lda(x, n, nl, fi, 0, g.code, k, pa, pb, np, n_boot, m, least_cl > 1 ? least_cl : 1, NULL, f.seed, f.cpus, effect, drawn);
    for (int j = 0; j < nl; j++) {
      double most = effect[j];
      for (int e = 1; e < np; e++) if (effect[(size_t) e * (size_t) nl + (size_t) j] > most) most = effect[(size_t) e * (size_t) nl + (size_t) j];
      score[fi[j]] = log10(1 + most);
    }
  }
  for (int j = 0; j < D; j++) reject->v.i[j] = score[j] > lda_min;

  mi_da_rows(&r, &in, NULL, 1);
  mi_node *out = r.df;
  if (taxa) {
    mi_factor_t ranks = { D, ints((size_t) D), t.n_ranks, (const char **) t.ranks, 0, NULL, -1 };
    for (int j = 0; j < D; j++) ranks.code[j] = cl.rank[j] - 1;
    mi_df_add(out, "rank",  mi_factor_node(&ranks));
    mi_df_add(out, "clade", mi_strings(cl.name, D));
  }
  mi_df_add(out, "enriched",     mi_strings(enriched, D));
  mi_da_add(&r, "log_max_mean",  big);
  mi_da_add(&r, "kw_stat",       H);
  mi_da_add(&r, "p_value",       p);
  mi_da_add(&r, "p_adjusted",    q);
  mi_df_add(out, "wilcoxon",     wil);
  mi_da_add(&r, "lda_score",     score);
  mi_df_add(out, "reject",       reject);
  mi_df_built(out);
  // (`log_max_mean` has the features' names, which data.frame() makes the rows'.)
  int *hit, twice = 0;
  mi_match_names(in.features, D, in.features, D, &hit);
  for (int j = 0; j < D; j++) twice |= hit[j] != j;
  if (!twice) mi_set(out, "row.names", mi_strings(in.features, D));

  static const char *const BASE[] = { "data.frame", NULL }, *const KIND[] = { "lefse", "da", "features", NULL }, *const BAR[] = { "bar", NULL }, *const TREE[] = { "bar", "tree", NULL };
  mi_node *levels = mi_strings(g.levels, k);
#define SET(name, value) mi_set(out, name, value)
  SET("method",         mi_string(f.fn));
  SET("groups",         levels);
  SET("subgroups",      s.sub_name ? mi_strings(sg.levels, sg.n_levels) : NULL);
  SET("alpha",          mi_dbl(in.alpha));
  SET("wilcoxon_alpha", mi_dbl(w_alpha));
  SET("lda_threshold",  mi_dbl(lda_min));
  SET("n_bootstraps",   mi_int(n_boot));
  SET("boot_fraction",  mi_dbl(fraction));
  SET("total",          mi_dbl(total));
  SET("p_adjust",       mi_string(in.p_adjust));
  SET("log_base",       mi_dbl(MI_NA_REAL));
  SET("means",          mi_matrix(means, k, D, levels, mi_strings(in.features, D)));
  if (taxa) {
    SET("tree",         cl.tree);
    SET("ranks",        mi_strings(t.ranks, t.n_ranks));
  }
  SET("n_samples",      mi_int(n));
#undef SET
  mi_stamp_t stamp = { KIND, BASE, NULL, NULL, taxa ? TREE : BAR, NULL };
  mi_stamp(&f, out, &stamp);
  return out;
}

static const mi_arg_t ARGS_LEFSE[] = {
  MI_ARG("counts"), MI_ARG("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("subgroups"), MI_ARG_NULL("taxonomy"), MI_ARG_INT("margin", 1),
  MI_ARG_NULL("zeros"), MI_ARG_DBL("total", 1e6), MI_ARG_DBL("alpha", 0.05), MI_ARG_LGL("wilcoxon", 1), MI_ARG_DBL("wilcoxon_alpha", 0.05),
  MI_ARG_DBL("lda_threshold", 2), MI_ARG_INT("n_bootstraps", 30), MI_ARG_DBL("boot_fraction", 0.67), MI_ARG_INT("min_subgroup", 10),
  MI_ARG_LGL("one_against_one", 0), MI_ARG_LGL("same_subgroups", 0), MI_ARG_STR("p_adjust", "BH"), MI_ARG_INT("seed", 0), MI_ARG_NULL("split"),
  MI_ARG_CHOICES("split_adjust", "all level"), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_LEFSE[] = {
  { "lefse", run_lefse, ARGS_LEFSE },
  { NULL, NULL, NULL }
};

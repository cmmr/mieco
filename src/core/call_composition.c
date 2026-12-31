// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// plot_composition() by name: which features make the segments of the bars, in which
// order the samples are, and in which colours (call_drawn.h; the figure is
// plot_table.c's). Ported from mieco's own R code (MIT, the owner's),
// R/composition_barplot.r; the sums are composition_barplot.c's.

#include "call_drawn.h"
#include "call.h"
#include "stats.h"

//======================================================
// The segments (cb_select()): in stack order, the bottom
// first.
//======================================================
enum { FEATURE, GROUP_OTHER, OTHER };
typedef struct {
  int          K;
  const char **label;             // Each segment's name,
  int         *group;             // group (-1: none),
  int         *kind, *shade, *shades;   // kind; and its place among the shades of its group, from 1, and how many these are.
  int          n_groups;          // Drawn, the most abundant first.
  const char **name;              // Theirs.
  int         *of;                // Each feature's segment, or -1: in "Other", or in none.
  int          other;             // "Other"'s, or -1.
  int          n_heat, *heat, *row;   // The segments that are one feature, and each feature's among them, or -1.
} segments_t;

static void add (segments_t *g, const char *label, int group, int kind, int shade, int shades) {
  g->label[g->K]  = label;
  g->group[g->K]  = group;
  g->kind[g->K]   = kind;
  g->shade[g->K]  = shade;
  g->shades[g->K] = shades;
  g->K++;
}

// `most`: features to draw (of each group, where there are groups; NaN: the default).
static void select_features (const mi_frame_t *f, const double *means, const char *const *names, const mi_node *groups, double most, double most_groups, segments_t *g) {

  int     p = mi_n_features(f), *at, m = 0, rest = 0;
  size_t  size = 2 * (size_t) p + 2;
  double *key = dt_doubles((size_t) p);
  memset(g, 0, sizeof(*g));
  g->label  = pl_words((int) size);
  g->group  = mi_int_alloc(size); g->kind = mi_int_alloc(size); g->shade = mi_int_alloc(size); g->shades = mi_int_alloc(size);
  g->heat   = mi_int_alloc(size);
  g->of     = mi_int_alloc((size_t) p);
  g->row    = mi_int_alloc((size_t) p);
  g->other  = -1;
  for (int j = 0; j < p; j++) { key[j] = -means[j]; g->of[j] = g->row[j] = -1; }
  at = pl_order(key, p);   // The largest first; ties in order.

  if (IS_NULL(groups)) {
    if (mi_isnan(most)) most = 12;
    for (int k = 0; k < p; k++) {
      int j = at[k];
      if (!(means[j] > 0)) continue;
      if (m++ >= most) { rest = 1; continue; }
      g->of[j] = g->K;
      add(g, names[j], -1, FEATURE, 0, 0);
    }
  }
  else {
    dw_grouping_t of;
    dw_feature_groups(f, groups, &of);
    if (mi_isnan(most)) most = 4;
    double *sum = dt_doubles((size_t) of.n), *v = dt_doubles((size_t) p), *less = dt_doubles((size_t) of.n);
    char   *drawn = (char *) mi_alloc((size_t) of.n + 1, 1);
    memset(drawn, 0, (size_t) of.n + 1);
    for (int q = 0; q < of.n; q++) {
      int n = 0;
      for (int j = 0; j < p; j++) if (of.of[j] == q) v[n++] = means[j];
      sum[q]  = mi_sum(v, (size_t) n, 0);
      less[q] = -sum[q];
    }
    int *by = pl_order(less, of.n);
    g->name = pl_words(of.n);
    for (int i = 0; i < of.n; i++) {
      int q = by[i], k = 0, shown;
      if (!(sum[q] > 0) || g->n_groups >= most_groups) continue;
      drawn[q] = 1;
      for (int j = 0; j < p; j++) k += of.of[j] == q && means[j] > 0;
      shown = (int) fmin(k, most);
      m = 0;
      for (int i2 = 0; i2 < p; i2++) {
        int j = at[i2];
        if (of.of[j] != q || !(means[j] > 0)) continue;
        if (m++ < shown) { g->of[j] = g->K; add(g, names[j], g->n_groups, FEATURE, m, shown + 1); }
        else g->of[j] = g->K;   // (Of the segment that follows.)
      }
      if (k > shown) add(g, mi_text("Other %s", of.name[q]), g->n_groups, GROUP_OTHER, shown + 1, shown + 1);
      g->name[g->n_groups++] = of.name[q];
    }
    for (int j = 0; j < p; j++) rest |= !drawn[of.of[j]] && means[j] > 0;
  }
  if (rest) { g->other = g->K; add(g, "Other", -1, OTHER, 0, 0); }
  g->label = (const char **) mi_make_unique(g->label, g->K);
  for (int k = 0; k < g->K; k++) if (g->kind[k] == FEATURE) g->heat[g->n_heat++] = k;
  for (int r = 0; r < g->n_heat; r++) for (int j = 0; j < p; j++) if (g->of[j] == g->heat[r]) g->row[j] = r;
}


//======================================================
// Their colours (cb_colours()): microshades' scheme in hue,
// chroma and luminance, then the user's. `out`: as they were
// given, which the result has; `ink`: as the core has them.
//======================================================
static void segment_colors (const mi_frame_t *f, const segments_t *g, const char **out, const char **ink) {

  int            K = g->K, n = 0, *hit;
  const mi_node *col = mi_frame_value(f, "col"), *own = dw_colors(f);
  for (int k = 0; k < K; k++) n += g->kind[k] != OTHER;
  const char **pal = fig_palette(n);
  n = 0;
  for (int k = 0; k < K; k++) {
    out[k] = ink[k] = g->kind[k] == OTHER ? "grey80" : g->n_groups ? fig_hcl(15 + g->group[k] * (360.0 / g->n_groups), 55, 35 + (g->shade[k] - 1) * (45.0 / (g->shades[k] - 1))) : pal[n++];
    if (g->kind[k] == OTHER) ink[k] = fig_color(ink[k]);
  }
  if (IS_NULL(col)) return;
  if (col->type != MI_T_STRING && !(mi_is_numeric(col) && !mi_node_inherits(col, "factor"))) mi_input_error("col", NULL, "`col` must be a vector of colours.");
  const mi_node *names = mi_node_attr(col, "names");
  int            named = names && names->type == MI_T_STRING;
  for (size_t k = 0; named && k < names->n; k++) named = names->v.s[k] && *names->v.s[k];
  if (!named && (int) col->n != K) mi_input_error("col", NULL, "`col` must have one colour per segment (%d), or be named by segment.", K);
  if (named) {
    mi_names_t bad = { NULL, 0, 0 };
    mi_match_names(names->v.s, (int) names->n, g->label, K, &hit);
    for (size_t k = 0; k < names->n; k++) if (hit[k] < 0) mi_names_add(&bad, names->v.s[k]);
    if (bad.n) mi_input_error("col", NULL, "`col` names segments that are not drawn: %s.", mi_name_list(bad.s, bad.n));
  }
  const char   **given = mi_labels(col);
  const mi_node *c     = own ? fig_colors(own, "col") : NULL;
  if (own && !c) mi_input_error("col", NULL, "`col` must be a vector of colours.");
  for (size_t k = 0; c && k < col->n; k++) {
    int at = named ? hit[k] : (int) k;
    out[at] = given[k];
    ink[at] = c->v.s[c->n == 1 ? 0 : k];
  }
}


//======================================================
// The groups along the bars (cb_runs()), and the bars'
// places (cb_bars()).
//======================================================
typedef struct { int n, *start, *end; const char **label; } runs_t;   // From 1.

static void find_runs (const int *code, int m, const char *const *levels, runs_t *r) {
  memset(r, 0, sizeof(*r));
  if (!code) return;
  r->start = mi_int_alloc((size_t) m);
  r->end   = mi_int_alloc((size_t) m);
  r->label = pl_words(m);
  for (int k = 0; k < m; k++) {
    if (!k || code[k] != code[k - 1]) { r->start[r->n] = k + 1; r->label[r->n++] = levels[code[k]] ? levels[code[k]] : "NA"; }
    r->end[r->n - 1] = k + 1;
  }
}

static mi_node *runs_node (const runs_t *r) { return r->n ? mi_list(3, "starts", mi_ints(r->start, r->n), "ends", mi_ints(r->end, r->n), "labels", mi_strings(r->label, r->n)) : NULL; }

// The middles of m bars, 0.1 apart (none above 60), and one more width before each run but the
// first; `ends`, their left and right sides, or NULL.
static void bar_places (int m, const runs_t *r, double *mids, double *left, double *right) {
  double *to = dt_doubles((size_t) m);
  for (int k = 0, j = 1; k < m; k++) {
    to[k] = m > 60 ? 0 : 0.1;
    if (j < r->n && r->start[j] == k + 1) { to[k] += 1; j++; }
    to[k] += 1;
  }
  mi_cumsum(to, (size_t) m, mids);
  for (int k = 0; k < m; k++) {
    double end = mids[k];
    if (left) { left[k] = end - 1; right[k] = end; }
    mids[k] = end - 1 + 0.5;
  }
}


//======================================================
// What is said of them.
//======================================================
// cb_order_name(): how the samples are ordered, or NULL.
static const char *order_name (const char *clust, int grouped) {
  if (strcmp(clust, "none") == 0) return NULL;
  return mi_text("%s%s", strcmp(clust, "pcoa") == 0 ? "Samples ordered by Aitchison PCoA axis 1" : mi_text("Samples clustered by Aitchison distance (%s linkage)", clust), grouped ? " within groups" : "");
}

// cb_legend_entries(): each group's name, bold and without a box, before its segments.
static mi_node *legend_entries (const segments_t *g, const char *const *ink) {
  const char **text = pl_words(2 * g->K), **fill = pl_words(2 * g->K);
  int         *font = mi_int_alloc(2 * (size_t) g->K), n = 0;
  for (int k = 0; k < g->K; k++) {
    if (g->group[k] >= 0 && (!k || g->group[k] != g->group[k - 1])) { text[n] = g->name[g->group[k]]; fill[n] = NULL; font[n++] = 2; }
    text[n] = g->label[k]; fill[n] = ink[k]; font[n++] = 1;
  }
  return mi_list(3, "text", mi_strings(text, n), "fill", mi_strings(fill, n), "font", mi_ints(font, n));
}

// split_column(): the split's column beside these names.
static const char *split_column (const char *by, int grouped) {
  const char *s = by ? by : "split";
  while (pl_among(s, "sample feature proportion reason p_adjusted n_samples tested") || (grouped && strcmp(s, "group") == 0)) s = mi_text("split_%s", s);
  return s;
}

static mi_node *factor_of (const int *code, int n, const char *const *levels, int n_levels) {
  mi_factor_t g;
  memset(&g, 0, sizeof(g));
  g.n        = n;
  g.code     = (int *) code;
  g.n_levels = n_levels;
  g.levels   = (const char **) levels;
  return mi_factor_node(&g);
}


static mi_node *run_plot_composition (const mi_node *args) {

  static const char *const VARS[] = { "groups", NULL };
  mi_frame_t         f;
  mi_samples_of_t    s;
  mi_split_samples_t sp;
  dw_means_t         mt;
  segments_t         g;
  mi_frame_begin(&f, "plot_composition", args);
  const mi_node *fg = mi_frame_value(&f, "feature_groups"), *split = mi_frame_value(&f, "split");
  if (!IS_NULL(fg) && mi_frame_value(&f, "counts")) fg = mi_feature_rank(fg, mi_frame_value(&f, "counts"));
  dw_table(&f, 1);
  mi_check_arg(&f, "clust");
  const char *clust = f.clust ? f.clust : "none";
  int         heat  = mi_flag_arg(&f, "heatmap"), divided = !IS_NULL(split);
  if (heat && divided) {
    mi_condition_t c = { "The heatmap can't be drawn with the samples split into panels. Turn `heatmap` off, or draw the samples of one level of `split` on their own.",
                         "mieco_split_plot_error", "heatmap", NULL, NULL, 0, 0 };
    mi_raise(&c);
  }
  if (!divided) dw_split_only(&f);
  int            side = dw_side(&f);
  const mi_node *nf   = mi_frame_value(&f, "n_features");
  double         most = IS_NULL(nf) ? NAN : dw_at_least_one(&f, "n_features"), most_groups = dw_at_least_one(&f, "n_feature_groups");
  memset(&sp, 0, sizeof(sp));
  if (divided) {
    mi_split_samples(&f, VARS, &sp);
    mi_check_arg(&f, "counts");
    mi_check_arg(&f, "margin");
  }
  mi_check_values(&f, MI_V_FINITE | MI_V_NONNEG);

  dw_samples(&f, &s);
  dw_means(&f, &s, &mt);
  int m = mt.m, n = s.n;
  select_features(&f, mt.means, dw_features(&f), fg, most, most_groups, &g);

  // The samples' order: by `clust`, then by group, then by level.
  const mi_node *want = mi_frame_value(&f, "pseudocount");
  double         pc   = heat || (strcmp(clust, "none") != 0 && m >= 3) || !mi_is_auto(want) ? mi_log_pseudocount(&f, want, "the Aitchison ordering", MI_PC_CONSTANT) : 0;
  int           *at   = mi_int_alloc((size_t) m);
  memcpy(at, mt.keep, (size_t) m * sizeof(int));
  if (strcmp(clust, "none") != 0 && m >= 3) {
    size_t        k = 1, nv;
    const double *v = mi_table_values(&f.counts, &nv);
    while (k < nv && v[k] == v[0]) k++;
    if (pc != 0 || k < nv) {
      const mi_node *d = mi_call("aitchison", mi_list(4, "counts", mi_frame_value(&f, "counts"), "margin", mi_int(f.margin), "pseudocount", pc > 0 ? mi_dbl(pc) : NULL, "cpus", mi_int(f.cpus)), NULL);
      mi_dist_finite_of(d, n, "x");
      int *order = dw_order(dw_distances(d, mt.keep, m), m, clust, f.cpus, NULL, NULL);
      for (int j = 0; j < m; j++) at[j] = mt.keep[order[j] - 1];
    }
  }
  pl_groups_t gr;
  int         grouped = dw_groups(&f, &s, 1, &gr, NULL), *code = NULL;
  if (grouped) dw_by_code(at, m, gr.code, gr.n_levels);
  if (divided) dw_by_code(at, m, sp.level, sp.n_levels);
  if (grouped) { code = mi_int_alloc((size_t) m); for (int j = 0; j < m; j++) code[j] = gr.code[at[j]]; }

  // The segments' proportions, and the heat map's centred log ratios.
  int      K   = g.K;
  mi_pool *pool = mi_result_pool();
  mi_node *own = mi_node_new(pool, MI_T_STRING, (size_t) m), *labels = mi_strings(g.label, K), *P, *clr = NULL;
  for (int j = 0; j < m; j++) own->v.s[j] = mi_pool_string(pool, s.labels ? s.labels[at[j]] : mi_text("%d", at[j] + 1));
  P = mi_matrix(NULL, K, m, labels, own);
  if (heat) {
    const char **rows = pl_words(g.n_heat);
    for (int r = 0; r < g.n_heat; r++) rows[r] = g.label[g.heat[r]];
    clr = mi_matrix(NULL, g.n_heat, m, mi_strings(rows, g.n_heat), own);
  }
  dw_segments(&f, g.of, K, g.other, at, m, heat ? g.row : NULL, g.n_heat, pc, P->v.d, heat ? clr->v.d : NULL);
  if (heat) {
    double *mean = dt_doubles((size_t) g.n_heat);
    mi_row_sums(clr->v.d, (size_t) g.n_heat, (size_t) m, 1, 0, mean);
    for (int j = 0; j < m; j++) for (int r = 0; r < g.n_heat; r++) clr->v.d[r + (size_t) j * g.n_heat] -= mean[r];
  }
  const char **col = pl_words(K), **ink = pl_words(K);
  segment_colors(&f, &g, col, ink);

  const char *notes[2] = { order_name(clust, grouped), NULL };
  if (notes[0] && divided) notes[0] = mi_text("%s, over every level of %s", notes[0], sp.by ? sp.by : "split");
  if (g.other >= 0) {
    double *v = dt_doubles((size_t) m);
    for (int j = 0; j < m; j++) v[j] = P->v.d[g.other + (size_t) j * K];
    notes[1] = mi_text("'Other' holds %s%% of the total", pl_num(100 * mi_mean(v, (size_t) m, 0), 2));
  }
  const char *caption = pl_join(notes, 2), *by = dw_by(&f), *title = mi_text("Composition of %s%s", pl_plural(m, "Sample"), by);
  mi_node    *entries = legend_entries(&g, ink), *inks = mi_strings(ink, K), *drawn, *x = mi_node_new(pool, MI_T_DOUBLE, (size_t) m), *order = mi_node_new(pool, MI_T_INTEGER, (size_t) m);
  char       *shown   = (char *) mi_alloc((size_t) m + 1, 1);
  int        *level   = mi_int_alloc((size_t) m), n_shown = m;
  memset(shown, 1, (size_t) m + 1);
  for (int j = 0; j < m; j++) { order->v.i[j] = (divided ? sp.kept[at[j]] : at[j]) + 1; level[j] = divided ? sp.level[at[j]] : 0; }

  if (!divided) {
    runs_t r;
    find_runs(code, m, gr.levels, &r);
    bar_places(m, &r, x->v.d, NULL, NULL);
    drawn = mi_list(9, "proportions", P, "col", inks, "entries", entries, "runs", runs_node(&r), "clr", clr, "title", mi_string(title), "title_all", mi_string(title),
                    "caption", caption ? mi_string(caption) : NULL, "full", NULL);
  }
  else {
    // A panel per level: the samples of each are together. What is said under the bars goes by the
    // level with the most samples and the widest, and the narrowest place of each group's name.
    int            L = sp.n_levels, *from = mi_int_alloc((size_t) L + 1), n_pick, of, n_lab = 0;
    const int     *pick = dw_panels(&f, &sp, &n_pick, &of);
    runs_t        *r    = (runs_t *) mi_alloc((size_t) L + 1, sizeof(runs_t));
    double        *left = dt_doubles((size_t) m), *right = dt_doubles((size_t) m), *span = dt_doubles((size_t) m), *wide_of = dt_doubles((size_t) m), wide = 0;
    const char   **lab  = pl_words(m);
    int            fullest = 0;
    for (int k = 0, j = 0; k <= L; k++) { while (k && j < m && level[j] < k) j++; from[k] = k ? j : 0; }
    memset(shown, 0, (size_t) m + 1);
    for (int k = 0; k < L; k++) {
      int q = from[k + 1] - from[k];
      find_runs(code ? code + from[k] : NULL, q, gr.levels, &r[k]);
      if (q) bar_places(q, &r[k], x->v.d + from[k], left + from[k], right + from[k]);
    }
    for (int i = 0; i < n_pick; i++) {
      int k = pick[i], a = from[k], q = from[k + 1] - a;
      if (!q) continue;
      double w = right[a + q - 1] - left[a];
      memset(shown + a, 1, (size_t) q);
      fullest = q > fullest ? q : fullest;
      wide    = fmax(wide, w);
      for (int u = 0; u < r[k].n; u++) { lab[n_lab] = r[k].label[u]; span[n_lab] = right[a + r[k].end[u] - 1] - left[a + r[k].start[u] - 1] + 1; wide_of[n_lab++] = w; }
    }
    n_shown = 0;
    for (int j = 0; j < m; j++) { n_shown += shown[j]; if (!shown[j]) x->v.d[j] = MI_NA_REAL; }
    mi_node *full = mi_list(5, "most", mi_int(fullest), "wide", mi_dbl(wide), "label", n_lab ? mi_strings(lab, n_lab) : NULL, "span", n_lab ? dt_nums(span, (size_t) n_lab) : NULL,
                            "of", n_lab ? dt_nums(wide_of, (size_t) n_lab) : NULL);
    mi_node *fits = mi_node_new(pool, MI_T_LIST, (size_t) L), *info = mi_node_copy(pool, sp.info), *lev = mi_node_get(info, "levels");
    for (int k = 0; k < L; k++) {
      int q = from[k + 1] - from[k], a = from[k];
      if (!q) {
        mi_node_get(lev, "tested")->v.i[k] = 0;
        mi_node_get(lev, "reason")->v.s[k] = mi_pool_string(pool, "None of its samples has counts above 0.");
        continue;
      }
      const mi_node *names = mi_node_wrap(NULL, MI_T_STRING, own->v.s + a, (size_t) q);
      mi_node       *each  = mi_list(9, "proportions", mi_matrix(P->v.d + (size_t) a * K, K, q, labels, names), "col", inks, "entries", entries, "runs", runs_node(&r[k]), "clr", NULL,
                                     "title", mi_string(mi_text("Composition of %s%s", pl_plural(q, "Sample"), by)), "title_all", mi_string(title),
                                     "caption", caption ? mi_string(caption) : NULL, "full", full);
      mi_node_set_attr(pool, each, ".mieco", mi_list(1, "kind", mi_string("composition")));
      fits->v.list[k] = each;
    }
    mi_set(fits, "names", mi_strings(sp.levels, L));
    drawn = mi_node_new(pool, MI_T_LIST, 0);
    mi_set(drawn, "split", info);
    mi_set(drawn, "fits",  fits);
  }

  // What was drawn as a table (cb_table()): a row per sample and segment.
  size_t   R      = (size_t) n_shown * (size_t) K, i = 0;
  mi_node *sample = mi_node_new(pool, MI_T_STRING, R), *feature = mi_node_new(pool, MI_T_STRING, R), *share = mi_node_new(pool, MI_T_DOUBLE, R);
  int     *in     = mi_int_alloc(R), *lv = mi_int_alloc(R);
  for (int j = 0; j < m; j++) for (int k = 0; shown[j] && k < K; k++, i++) {
    sample->v.s[i]  = own->v.s[j];
    feature->v.s[i] = labels->v.s[k];
    share->v.d[i]   = P->v.d[k + (size_t) j * K];
    in[i]           = code ? code[j] : 0;
    lv[i]           = level[j];
  }
  mi_node *table = mi_df_new((int) R);
  if (divided) {
    // (Its attributes in the order that rep() leaves.)
    mi_node *of = factor_of(lv, (int) R, sp.levels, sp.n_levels), *lev = mi_node_attr(of, "levels");
    mi_node_set_attr(pool, of, "levels", NULL);
    mi_node_set_attr(pool, of, "levels", lev);
    mi_df_add(table, split_column(sp.by, grouped), of);
  }
  mi_df_add(table, "sample", sample);
  if (grouped) {
    // (Its levels: those that some sample has, without a missing one.)
    const char **used = pl_words(gr.n_levels);
    int         *to   = mi_int_alloc((size_t) gr.n_levels), k = 0;
    for (int q = 0; q < gr.n_levels; q++) {
      int has = 0;
      for (int j = 0; j < m && !has; j++) has = shown[j] && code[j] == q;
      to[q] = has && gr.levels[q] ? k : -1;
      if (to[q] >= 0) used[k++] = gr.levels[q];
    }
    for (size_t j = 0; j < R; j++) in[j] = to[in[j]];
    mi_df_add(table, "group", factor_of(in, (int) R, used, k));
  }
  mi_df_add(table, "feature",    feature);
  mi_df_add(table, "proportion", share);
  mi_df_built(table);

  mi_node *colors = mi_named(mi_strings(col, K), labels), *out;
  if (divided) out = mi_list(7, "proportions", P, "col", colors, "order", order, "x", x, "table", table, "level", factor_of(level, m, sp.levels, sp.n_levels), "split", sp.info);
  else if (heat) out = mi_list(6, "proportions", P, "col", colors, "order", order, "x", x, "table", table, "clr", clr);
  else out = mi_list(5, "proportions", P, "col", colors, "order", order, "x", x, "table", table);
  mi_node *own_args = dw_args(&f, "legend");
  if (!side) own_args->v.list[0] = mi_node_null(pool);
  return dw_figure(out, drawn, "composition", "composition", own_args);
}

static const mi_arg_t ARGS_COMPOSITION[] = {
  MI_ARG("counts"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_NULL("feature_groups"), MI_ARG_NULL("n_features"), MI_ARG_INT("n_feature_groups", 5), MI_ARG_STR("clust", "pcoa"),
  MI_ARG_LGL("heatmap", 0), MI_ARG_INT("margin", 1), MI_ARG_STR("pseudocount", "auto"), MI_ARG_STR("legend", "right"), MI_ARG_NULL("col"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARG("..."), MI_ARGS_END };

const mi_fn_t FNS_COMPOSITION[] = {
  { "plot_composition", run_plot_composition, ARGS_COMPOSITION },
  { NULL, NULL, NULL }
};

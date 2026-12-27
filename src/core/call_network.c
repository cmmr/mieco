// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Association networks by name (plans/core_call.md, "Family B7, as built"):
// assoc_network() and what is computed of one, assoc_network_compare(),
// assoc_network_diff(), assoc_network_random(), assoc_network_robustness(),
// assoc_network_vulnerability(), assoc_cohesion() and assoc_rmt(). Ported from
// mieco's own R code (MIT, the owner's), the files R/assoc_*.r of those names.
// The numbers are the kernels'.

#include "assoc.h"
#include "assoc_cohesion.h"
#include "assoc_network.h"
#include "assoc_rmt.h"
#include "call.h"
#include "call_tables.h"
#include "da_tests.h"
#include "linalg.h"
#include "network_random.h"
#include "network_robustness.h"
#include "ord.h"
#include "stats.h"

static const char *const FRAME[] = { "data.frame", NULL }, *const NONE[] = { NULL };
static const char CENTRALITIES[] = "degree betweenness closeness eigenvector";

// network_choice(): a string that is one of the words, as the argument has it.
static int choice (const mi_frame_t *f, const char *name, const char *words) {
  int         k = mi_one_of(mi_frame_value(f, name), words, 0);
  const char *all = "", *w;
  if (k >= 0) return k;
  for (int j = 0; (w = mi_word(words, j)) != NULL; j++) all = mi_text("%s%s\"%s\"", all, j ? ", " : "", w);
  mi_input_error(name, NULL, "`%s` must be one of %s.", name, all);
}

static double number_in (const mi_frame_t *f, const char *name, double lo, double hi, const char *what) {
  double v;
  if (!mi_one_number(mi_frame_value(f, name), &v) || v < lo || v > hi) mi_input_error(name, NULL, "`%s` must be a single number %s.", name, what);
  return v;
}

static int count_in (const mi_frame_t *f, const char *name, double lo, double hi, const char *what) {
  double v;
  if (!mi_one_number(mi_frame_value(f, name), &v) || !mi_isfinite(v) || v < lo || floor(v) != v || v > hi) mi_input_error(name, NULL, "`%s` must be a whole number %s.", name, what);
  return (int) v;
}

static mi_node *arg_node (const mi_frame_t *f, const char *name) { return mi_result_node(mi_frame_value(f, name)); }
static mi_node *arg_dbl  (const mi_frame_t *f, const char *name) { double v = 0; mi_one_number(mi_frame_value(f, name), &v); return mi_dbl(v); }

static mi_node *whole_node (const int *x, int n) { return mi_ints(x, n); }
static mi_node *flags_node (const int *x, int n) { mi_node *v = mi_ints(x, n); v->type = MI_T_LOGICAL; return v; }

// The title of a result that `x` was made from.
static const char *dist_title (const mi_node *x) { return mi_node_inherits(x, "dist") ? mi_own_title(x) : NULL; }

static void finish (const mi_frame_t *f, mi_node *x, const char *kind, const char *title, const char *from, const char *const *plots) {
  const char *const KIND[] = { kind, NULL };
  const mi_stamp_t  s      = { KIND, mi_node_inherits(x, "data.frame") ? FRAME : NONE, mi_title_of(title, from), NULL, plots, NULL };
  mi_stamp(f, x, &s);
}


//======================================================
// assoc_rmt()
//======================================================

// network_input()
static void network_input (const mi_node *x, mi_pairs_in_t *a) {
  if (x && mi_node_inherits(x, "dist")) {
    const mi_node *m  = mi_node_attr(x, "method");
    const char    *id = m && m->type == MI_T_STRING && m->n == 1 ? m->v.s[0] : NULL;
    int            is = mi_assoc_info(id);
    if (is && !(is & MI_SIMILARITY))
      mi_input_error("x", NULL, "`x` is from %s(), a dissimilarity, not an association on a correlation scale. Use rho_p(), or convert it to a similarity matrix with "
                     "1 on the diagonal, such as 1 / (1 + as.matrix(x)).", id);
  }
  mi_pairs_input(x, a);
  for (size_t k = 0; !a->method && k < a->P; k++) if (fabs(a->values[k]) > 1 + 1e-8) mi_input_error("x", NULL, "`x` must have values from -1 to 1.");
}

// rmt_none() and rmt_untested(), of a scan's columns.
static const char *rmt_none (const mi_node *scan, double alpha, int advice) {
  const double *t = mi_node_get(scan, "threshold")->v.d, *po = mi_node_get(scan, "p_poisson")->v.d, *goe = mi_node_get(scan, "p_goe")->v.d;
  int n = mi_df_rows(scan), first = 0, best = -1;
  while (first < n && !(goe[first] < alpha)) first++;
  if (first == n)
    return mi_text("At no cutoff did the eigenvalue spacings depart from the GOE (p < %s), so none ends the transition to the Poisson distribution%s.", mi_format(alpha),
                   advice ? ": try lower `thresholds`" : "");
  for (int k = first; k < n; k++) if (!mi_isnan(po[k]) && (best < 0 || po[k] > po[best])) best = k;
  return mi_text("At no cutoff from %s, where the eigenvalue spacings depart from the GOE, did they follow the Poisson distribution (p >= %s): the largest p-value was "
                 "%s, at %s.", mi_format(t[first]), mi_format(alpha), mi_format(mi_fprec(po[best], 3)), mi_format(t[best]));
}

static const char *rmt_untested (const mi_node *scan) {
  const double *t = mi_node_get(scan, "threshold")->v.d;
  int           lo = 0;
  for (int k = 1; k < mi_df_rows(scan); k++) if (t[k] < t[lo]) lo = k;
  return mi_text("No cutoff left 11 or more features with an association that strong, too few to test (the lowest, %s, left %d)", mi_format(t[lo]),
                 mi_node_get(scan, "n_nodes")->v.i[lo]);
}

// sort(unique(x)) of the numbers of argument `name`, from 0 to 1.
static double *from_0_to_1 (const mi_frame_t *f, const char *name, int *n) {
  const mi_node *x = mi_frame_value(f, name);
  const double  *v = mi_is_numeric(x) ? mi_doubles(x) : NULL;
  int            ok = v && x->n > 0;
  for (size_t k = 0; ok && k < x->n; k++) ok = v[k] >= 0 && v[k] <= 1;
  if (!ok) mi_input_error(name, NULL, "`%s` must be numbers from 0 to 1.", name);
  int     m = (int) x->n, u = 0, *at = mi_int_alloc((size_t) m);
  double *out = dt_doubles((size_t) m);
  mi_key_t key = { v, NULL, 0 };
  mi_order(&key, 1, m, at, mi_int_alloc((size_t) m));
  for (int k = 0; k < m; k++) if (!u || v[at[k]] != out[u - 1]) out[u++] = v[at[k]];
  *n = u;
  return out;
}

static mi_node *run_rmt (const mi_node *args) {

  mi_frame_t    f;
  mi_pairs_in_t a;
  int           nt;
  double        alpha;
  mi_frame_begin(&f, "assoc_rmt", args);
  const mi_node *x = mi_frame_value(&f, "x");
  double *t = from_0_to_1(&f, "thresholds", &nt);
  int gaussian = choice(&f, "unfold", "spline gaussian");
  if (!mi_one_number(mi_frame_value(&f, "alpha"), &alpha) || alpha <= 0 || alpha >= 1) mi_input_error("alpha", NULL, "`alpha` must be a single number above 0 and below 1.");
  mi_check_arg(&f, "cpus");
  network_input(x, &a);
  if (a.n < 11) mi_input_error("x", NULL, "`x` must have at least 11 features: the spacings of fewer eigenvalues are too few to test.");

  // Eigenvalues at each cutoff, then their spacings and tests.
  double  *v = dt_doubles(a.P), *edges = dt_doubles((size_t) nt), **ev = (double **) mi_alloc((size_t) nt + 1, sizeof(double *)), **sp = (double **) mi_alloc((size_t) nt + 1, sizeof(double *));
  int     *k = mi_int_alloc((size_t) nt), *n_sp = mi_int_alloc((size_t) nt);
  for (size_t e = 0; e < a.P; e++) v[e] = mi_isnan(a.values[e]) ? 0 : fabs(a.values[e]);
  assoc_rmt_count(v, a.n, t, nt, k, edges);
  for (int c = 0; c < nt; c++) ev[c] = dt_doubles((size_t) (k[c] > 1 ? k[c] : 0));
  assoc_rmt_eigenvalues(v, a.n, t, nt, k, f.cpus, ev);

  enum { CHI_PO, P_PO, CHI_GOE, P_GOE };
  mi_node *num[4], *whole[3];   // Edges, outliers, df.
  for (int c = 0; c < 4; c++) num[c]   = mi_node_new(mi_result_pool(), MI_T_DOUBLE,  (size_t) nt);
  for (int c = 0; c < 3; c++) whole[c] = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) nt);
  for (int c = 0; c < nt; c++) {
    double r[2][3];
    int    out = 0;
    sp[c]   = dt_doubles((size_t) k[c]);
    n_sp[c] = k[c] < 11 ? 0 : rmt_spacings(ev[c], k[c], gaussian, sp[c], &out);
    for (int g = 0; g < 2 && n_sp[c]; g++) rmt_chisq(sp[c], n_sp[c], g, r[g]);
    for (int g = 0; g < 2; g++) for (int j = 0; j < 2; j++) num[2 * g + j]->v.d[c] = n_sp[c] ? r[g][2 * j] : MI_NA_REAL;
    whole[0]->v.i[c] = (int) edges[c];
    whole[1]->v.i[c] = n_sp[c] ? out : MI_NA_INT;
    whole[2]->v.i[c] = n_sp[c] ? (int) r[0][1] : MI_NA_INT;
  }
  mi_node *out = mi_df_new(nt);
  mi_df_add(out, "threshold",     dt_nums(t, (size_t) nt));
  mi_df_add(out, "n_nodes",       whole_node(k, nt));
  mi_df_add(out, "n_edges",       whole[0]);
  mi_df_add(out, "n_outliers",    whole[1]);
  mi_df_add(out, "chisq_poisson", num[CHI_PO]);
  mi_df_add(out, "p_poisson",     num[P_PO]);
  mi_df_add(out, "chisq_goe",     num[CHI_GOE]);
  mi_df_add(out, "p_goe",         num[P_GOE]);
  mi_df_add(out, "df",            whole[2]);
  mi_df_built(out);

  // The cutoff: the first at which the Poisson fit isn't rejected, from where
  // the GOE fit first is.
  int           goe = -1, pick = -1, best = -1;
  const double *po = num[P_PO]->v.d, *pg = num[P_GOE]->v.d;
  for (int c = 0; c < nt; c++) {
    if (goe < 0 && pg[c] < alpha) goe = c;
    if (goe >= 0 && pick < 0 && po[c] >= alpha) pick = c;
    if (!mi_isnan(po[c]) && (best < 0 || po[c] > po[best])) best = c;
  }
  if (pick < 0) dt_warning(best >= 0 ? rmt_none(out, alpha, 1) : mi_text("%s: try lower `thresholds`.", rmt_untested(out)));
  else best = pick;
  mi_set(out, "threshold",          mi_node_double(mi_result_pool(), pick < 0 ? MI_NA_REAL : t[pick]));
  mi_set(out, "threshold_goe",      mi_node_double(mi_result_pool(), goe  < 0 ? MI_NA_REAL : t[goe]));
  mi_set(out, "alpha",              mi_dbl(alpha));
  mi_set(out, "unfold",             arg_node(&f, "unfold"));
  mi_set(out, "method",             mi_string("rmt"));
  mi_set(out, "spacings",           dt_nums(best < 0 ? t : sp[best], best < 0 ? 0 : (size_t) n_sp[best]));
  mi_set(out, "spacings_threshold", mi_node_double(mi_result_pool(), best < 0 ? MI_NA_REAL : t[best]));
  finish(&f, out, "assoc_rmt", "RMT Threshold", dist_title(x), NULL);
  return out;
}

static const mi_arg_t ARGS_RMT[] = { MI_ARG("x"), MI_ARG_SEQ("thresholds", 0.3, 0.99, 0.01), MI_ARG_STR("unfold", "spline"), MI_ARG_DBL("alpha", 0.01), MI_ARG_CPUS, MI_ARGS_END };

// network_rmt(): the scan, whose cutoff it must have.
static mi_node *rmt_cutoff (const mi_node *x, const mi_node *cpus) {
  mi_node     *args = mi_node_new(NULL, MI_T_LIST, IS_NULL(cpus) ? 1 : 2), *scan;
  mi_outcome_t o;
  double       alpha, t;
  mi_node_set(NULL, args, 0, "x", (mi_node *) x);
  if (!IS_NULL(cpus)) mi_node_set(NULL, args, 1, "cpus", (mi_node *) cpus);
  if (mi_call_apart("assoc_rmt", args, &scan, &o) != MI_OK) mi_outcome_raise(&o);
  scan = mi_result_node(scan);   // (Its warnings are the error's to say.)
  mi_one_number(mi_node_attr(scan, "alpha"), &alpha);
  if (!mi_one_number(mi_node_attr(scan, "threshold"), &t)) {
    int tested = 0;
    for (int c = 0; c < mi_df_rows(scan); c++) tested |= !mi_isnan(mi_node_get(scan, "p_poisson")->v.d[c]);
    mi_input_error("threshold", NULL, "`threshold = \"rmt\"` found no cutoff. %s Give `threshold` a number instead: the smallest association (absolute value, 0 to 1) that "
                   "makes an edge. assoc_rmt() shows the scan, and can scan other cutoffs.", tested ? rmt_none(scan, alpha, 0) : mi_text("%s.", rmt_untested(scan)));
  }
  return scan;
}


//======================================================
// assoc_network()
//======================================================
typedef struct { int from, to, k; double r, d; } edge_t;

// An association this close to 1 or -1 is 1 or -1, but for rounding.
#define NW_ONE 1e-12
static int by_place (const void *a, const void *b) {
  const edge_t *x = (const edge_t *) a, *y = (const edge_t *) b;
  return x->from != y->from ? (x->from > y->from) - (x->from < y->from) : x->to != y->to ? (x->to > y->to) - (x->to < y->to) : x->k - y->k;
}

static mi_node *run_network (const mi_node *args) {

  static const char *const PLOTS[] = { "network", "scatter", NULL }, *const ONE[] = { "network", NULL };
  static const char *const ROLES[] = { "peripheral", "connector", "module_hub", "network_hub", NULL };
  mi_frame_t    f;
  mi_pairs_in_t a;
  mi_selected_t sel;
  nw_analysis_t nw;
  double        v;
  mi_frame_begin(&f, "assoc_network", args);
  const mi_node *x = mi_frame_value(&f, "x"), *cut = mi_frame_value(&f, "threshold"), *hubs = mi_frame_value(&f, "hubs"), *cutoffs = mi_frame_value(&f, "role_cutoffs"), *flag;
  int rmt = cut->type == MI_T_STRING && cut->n == 1 && !cut->n_attr && cut->v.s[0] && strcmp(cut->v.s[0], "rmt") == 0, strict = 0;
  if (!mi_is_auto(cut) && !rmt && (!mi_one_number(cut, &v) || !mi_isfinite(v) || v < 0))
    mi_input_error("threshold", NULL, "`threshold` must be \"auto\", \"rmt\" or a single non-negative number.");
  double      alpha  = mi_pairs_alpha(&f);
  const char *adjust = mi_pairs_p_adjust(&f);
  int         sign   = choice(&f, "sign", "signed unsigned positive");
  memset(&nw, 0, sizeof(nw));
  nw.greedy = !choice(&f, "clusters", "greedy none");

  int         ok = hubs->type == MI_T_STRING && hubs->n > 0;
  mi_names_t  hub = { NULL, 0, 0 };
  for (size_t k = 0; ok && k < hubs->n; k++) {
    mi_node one = *hubs;
    one.n   = 1;
    one.v.s = hubs->v.s + k;
    int c = mi_one_of(&one, CENTRALITIES, 0);
    ok = c >= 0;
    if (ok) { nw.hubs[c] = 1; mi_names_add(&hub, hubs->v.s[k]); }
  }
  if (!ok) mi_input_error("hubs", NULL, "`hubs` must name one or more of \"degree\", \"betweenness\", \"closeness\", \"eigenvector\".");
  nw.hub_quantile = number_in(&f, "hub_quantile", 0, 1, "from 0 to 1");
  flag = mi_frame_value(&f, "weighted_degree");
  if (flag->type != MI_T_LOGICAL || flag->n != 1 || flag->v.i[0] == MI_NA_INT) mi_input_error("weighted_degree", NULL, "`weighted_degree` must be TRUE or FALSE.");
  nw.weighted_degree = flag->v.i[0];
  const double *c = mi_is_numeric(cutoffs) && cutoffs->n == 2 ? mi_doubles(cutoffs) : NULL;
  if (!c || !mi_isfinite(c[0]) || !mi_isfinite(c[1]) || c[1] < 0 || c[1] > 1)
    mi_input_error("role_cutoffs", NULL, "`role_cutoffs` must be two numbers: a within-module degree z-score, and a participation coefficient from 0 to 1.");
  nw.cutoffs[0] = c[0]; nw.cutoffs[1] = c[1];
  mi_check_arg(&f, "cpus");
  nw.cpus = f.cpus;

  network_input(x, &a);
  if (!mi_isnan(alpha) && !a.p_value)
    mi_input_error("alpha", NULL, "`alpha` needs p-values, and `x` has none. Use assoc_spearman() or assoc_pearson(), or sparcc() with `permutations`, to get them.");
  mi_node *scan = rmt ? rmt_cutoff(x, mi_frame_value(&f, "cpus")) : NULL;
  double   threshold;
  if (rmt) mi_one_number(mi_node_attr(scan, "threshold"), &threshold);
  else     threshold = mi_pairs_threshold(&f, x, a.method, cut, &strict);

  // Edges, in the order of their features. The share of positive ones is of
  // those that pass, before `positive` drops the negative ones (as NetCoMi's
  // "signedPos"). An edge of weight 0 (r = -1 with 'signed') is no edge.
  // (Two features in proportion have r = 1, whose distance 0 is not used by
  // paths, or 1 - 2^-53, whose distance is 1e-8, and closeness 1e7.)
  mi_pairs_select(&a, threshold, alpha, adjust, strict, &sel);
  edge_t *e = (edge_t *) mi_alloc((size_t) sel.k + 1, sizeof(edge_t));
  int     m = 0, n = a.n, passed = 0, positive = 0;
  for (int j = 0; j < sel.k; j++) {
    double r = a.values[sel.at[j]];
    if (r == 0) continue;
    passed++; positive += r > 0;
    if (sign == 2 && r <= 0) continue;
    r = r < NW_ONE - 1 ? -1 : r > 1 - NW_ONE ? 1 : r;
    edge_t one = { sel.pos_from[j], sel.pos_to[j], j, r, sign == 1 ? sqrt(1 - r * r) : sqrt(0.5 * (1 - r)) };
    if (one.d < 1) e[m++] = one;
  }
  qsort(e, (size_t) m, sizeof(edge_t), by_place);
  nw.positive_fraction = passed ? positive / (double) passed : MI_NA_REAL;

  mi_node *edges = mi_df_new(m), *side[2], *col[5], *up = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) m);
  int     *from  = mi_int_alloc((size_t) m), *to = mi_int_alloc((size_t) m);
  double  *d     = dt_doubles((size_t) m);
  for (int k = 0; k < 2; k++) side[k] = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) m);
  for (int k = 0; k < 5; k++) col[k]  = mi_node_new(mi_result_pool(), k || !a.whole ? MI_T_DOUBLE : MI_T_INTEGER, (size_t) m);
  for (int j = 0; j < m; j++) {
    int k = e[j].k, at = sel.at[k];
    from[j] = e[j].from - 1; to[j] = e[j].to - 1; d[j] = e[j].d;
    side[0]->v.s[j] = mi_pool_string(mi_result_pool(), sel.from[k]);
    side[1]->v.s[j] = mi_pool_string(mi_result_pool(), sel.to[k]);
    if (a.whole) col[0]->v.i[j] = (int) a.values[at]; else col[0]->v.d[j] = a.values[at];
    col[1]->v.d[j] = 1 - d[j];
    col[2]->v.d[j] = d[j];
    if (a.p_value) { col[3]->v.d[j] = a.p_value[at]; col[4]->v.d[j] = sel.p_adjusted[at]; }
    up->v.i[j] = a.values[at] > 0 ? 1 : -1;
  }
  mi_df_add(edges, "from",        side[0]);
  mi_df_add(edges, "to",          side[1]);
  mi_df_add(edges, "association", col[0]);
  mi_df_add(edges, "similarity",  col[1]);
  mi_df_add(edges, "distance",    col[2]);
  if (!m) up->type = MI_T_LOGICAL;   // (As ifelse() of nothing gives it.)
  mi_df_add(edges, "sign",        up);
  if (a.p_value) { mi_df_add(edges, "p_value", col[3]); mi_df_add(edges, "p_adjusted", col[4]); }
  else mi_df_built(edges);

  // The analysis.
  static const char *const COLUMNS[NW_NUMBERS] = { "degree", "betweenness", "closeness", "eigenvector", "within_module", "participation" };
  const char **labels = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  mi_node     *nodes = mi_df_new(n), *of[NW_NUMBERS], *role = mi_node_new(mi_result_pool(), MI_T_INTEGER, (size_t) n), *global = mi_node_new(mi_result_pool(), MI_T_DOUBLE, NW_GLOBAL);
  static const char *const FACTOR[] = { "factor", NULL };
  for (int j = 0; j < n; j++) labels[a.position[j] - 1] = a.labels[j];
  for (int k = 0; k < NW_NUMBERS; k++) { of[k] = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) n); nw.number[k] = of[k]->v.d; }
  nw.cluster = mi_int_alloc((size_t) n); nw.hub = mi_int_alloc((size_t) n); nw.in_lcc = mi_int_alloc((size_t) n); nw.role = role->v.i;
  network_analyze(n, m, from, to, d, &nw);
  for (int j = 0; j < n; j++) if (!role->v.i[j]) role->v.i[j] = MI_NA_INT;
  mi_set(role, "levels", mi_words(ROLES));
  mi_set(role, "class",  mi_words(FACTOR));
  memcpy(global->v.d, nw.global, sizeof(nw.global));
  mi_set(global, "names", mi_strings(NW_GLOBAL_NAMES, NW_GLOBAL));
  mi_df_add(nodes, "feature", mi_strings(labels, n));
  for (int k = 0; k < 4; k++) mi_df_add(nodes, COLUMNS[k], of[k]);
  mi_df_add(nodes, "cluster", whole_node(nw.cluster, n));
  for (int k = 4; k < NW_NUMBERS; k++) mi_df_add(nodes, COLUMNS[k], of[k]);
  mi_df_add(nodes, "role",    role);
  mi_df_add(nodes, "hub",     flags_node(nw.hub, n));
  mi_df_add(nodes, "in_lcc",  flags_node(nw.in_lcc, n));
  mi_df_built(nodes);

  mi_node       *net = mi_list(3, "edges", edges, "nodes", nodes, "global", global);
  const mi_node *ns  = mi_node_attr(x, "n_samples");
  mi_set(net, "class",        mi_words(ONE));
  mi_set(net, "method",       a.method ? mi_string(a.method) : NULL);
  mi_set(net, "n_samples",    ns && mi_is_numeric(ns) && ns->n == 1 ? mi_result_node(ns) : NULL);
  mi_set(net, "threshold",    mi_dbl(threshold));
  mi_set(net, "rmt",          scan);
  mi_set(net, "alpha",        mi_isnan(alpha) ? NULL : mi_dbl(alpha));
  mi_set(net, "p_adjust",     mi_isnan(alpha) ? NULL : arg_node(&f, "p_adjust"));
  mi_set(net, "sign",         arg_node(&f, "sign"));
  mi_set(net, "hubs",         mi_strings(hub.s, hub.n));
  mi_set(net, "hub_quantile", mi_dbl(nw.hub_quantile));
  mi_set(net, "role_cutoffs", mi_dbls(nw.cutoffs, 2));
  finish(&f, net, "network", "Association Network", dist_title(x), nw.greedy ? PLOTS : ONE);
  return net;
}

static const mi_arg_t ARGS_NETWORK[] = {
  MI_ARG("x"), MI_ARG_STR("threshold", "auto"), MI_ARG_NULL("alpha"), MI_ARG_STR("p_adjust", "BH"), MI_ARG_STR("sign", "signed"), MI_ARG_STR("clusters", "greedy"),
  MI_ARG_STR("hubs", "eigenvector"), MI_ARG_DBL("hub_quantile", 0.95), MI_ARG_LGL("weighted_degree", 0), MI_ARG_TWO("role_cutoffs", 2.5, 0.62), MI_ARG_CPUS, MI_ARGS_END };


//======================================================
// A network that is given: network_check() and
// network_linked().
//======================================================
static int is_network (const mi_node *x) {
  const mi_node *kind = x ? mi_node_get(mi_node_attr(x, ".mieco"), "kind") : NULL;
  int            is   = 0;
  for (size_t k = 0; kind && kind->type == MI_T_STRING && k < kind->n; k++) is |= strcmp(kind->v.s[k], "network") == 0;
  return is && mi_node_inherits(x, "mieco") && x->type == MI_T_LIST;
}

// The features (n), their names, and the edges (m) among the `k` of them that
// have some: these features' places, and the edges between those.
typedef struct {
  const mi_node *nodes, *edges;
  const char   **feature;
  int            n, m, k, *linked, *from, *to;
} net_t;

static void link_edges (net_t *g, const char **from, const char **to, int m) {
  int *at[2], *seen = mi_int_alloc((size_t) g->n);
  g->m = m;
  mi_match_names(from, m, g->feature, g->n, &at[0]);
  mi_match_names(to,   m, g->feature, g->n, &at[1]);
  memset(seen, 0, ((size_t) g->n + 1) * sizeof(int));
  for (int e = 0; e < m; e++) for (int s = 0; s < 2; s++) if (at[s][e] >= 0) seen[at[s][e]] = 1;
  g->linked = mi_int_alloc((size_t) g->n);
  g->k = 0;
  for (int i = 0; i < g->n; i++) if (seen[i]) { g->linked[g->k] = i; seen[i] = g->k++; }
  for (int e = 0; e < m; e++) for (int s = 0; s < 2; s++) at[s][e] = at[s][e] < 0 ? 0 : seen[at[s][e]];
  g->from = at[0]; g->to = at[1];
}

static void read_net (const mi_frame_t *f, net_t *g) {
  const mi_node *net = mi_frame_value(f, "net");
  if (!net) mi_error("argument \"net\" is missing, with no default");   // (R's own words.)
  memset(g, 0, sizeof(*g));
  if (is_network(net)) { g->nodes = mi_node_get(net, "nodes"); g->edges = mi_node_get(net, "edges"); }
  if (!g->nodes || !g->edges || !mi_node_inherits(g->nodes, "data.frame") || !mi_node_inherits(g->edges, "data.frame"))
    mi_input_error("net", NULL, "`net` must be a network from assoc_network().");
  g->feature = mi_labels(mi_node_get(g->nodes, "feature"));
  g->n       = mi_df_rows(g->nodes);
  link_edges(g, mi_labels(mi_node_get(g->edges, "from")), mi_labels(mi_node_get(g->edges, "to")), mi_df_rows(g->edges));
}

static int flag_arg (const mi_frame_t *f, const char *name) { return mi_flag_arg(f, name); }


//======================================================
// assoc_network_random()
//======================================================
static mi_node *run_random (const mi_node *args) {

  static const char *const PROPS[] = { "modularity", "clustering_coefficient", "transitivity", "average_path_length", NULL };
  mi_frame_t f;
  net_t      g;
  mi_frame_begin(&f, "assoc_network_random", args);
  read_net(&f, &g);
  int gnm = choice(&f, "model", "rewire gnm"), B = count_in(&f, "n_random", 1, 1e7, "from 1 to 1e7"), swaps = count_in(&f, "n_swaps", 1, 1e6, "from 1 to 1e6"),
      connected = flag_arg(&f, "connected");
  if (connected && gnm) mi_input_error("connected", NULL, "`connected = TRUE` is for `model = \"rewire\"` only.");
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  if (!g.m) mi_input_error("net", NULL, "The network has no edges.");
  if (!gnm && (g.k < 4 || g.m < 2))
    mi_input_error("net", NULL, "Rewiring needs a network of at least 4 features with edges and 2 edges; this one has %d and %d. Use `model = \"gnm\"`.", g.k, g.m);

  size_t   R    = (size_t) B, G = R + 1;
  double  *prop = dt_doubles(G * 4), *own = dt_doubles(R);
  mi_node *rand = mi_node_new(mi_result_pool(), MI_T_DOUBLE, R * 4), *out = mi_df_new(4), *col[5], *dn = mi_node_new(mi_result_pool(), MI_T_LIST, 2);
  network_random(g.k, g.m, g.from, g.to, gnm, B, swaps, connected, f.seed, f.cpus, prop, NULL);
  for (int c = 0; c < 5; c++) col[c] = mi_node_new(mi_result_pool(), MI_T_DOUBLE, 4);
  for (int j = 0; j < 4; j++) {
    double obs = prop[(size_t) j * G], *r = rand->v.d + (size_t) j * R, mean;
    memcpy(r, prop + (size_t) j * G + 1, R * sizeof(double));
    mi_col_sums(r, R, 1, 1, 0, &mean);
    for (size_t b = 0; b < R; b++) own[b] = r[b] - mean;
    col[0]->v.d[j] = obs;
    col[1]->v.d[j] = mean;
    col[2]->v.d[j] = B > 1 ? mi_sd(r, R, 0) : MI_NA_REAL;
    col[3]->v.d[j] = dt_perm_z(obs, r, B);
    col[4]->v.d[j] = dt_perm_p(obs - mean, own, B, DT_TWO_SIDED, DT_TOL);
  }
  static const char *const COLUMNS[] = { "observed", "random_mean", "random_sd", "z", "p_value" };
  mi_df_add(out, "property", mi_words(PROPS));
  for (int c = 0; c < 5; c++) mi_df_add(out, COLUMNS[c], col[c]);
  mi_df_built(out);

  // Small-world sigma (NetworkX's sigma()): transitivity and path length.
  const double *o = col[0]->v.d, *mu = col[1]->v.d, sigma = (o[2] / mu[2]) / (o[3] / mu[3]);
  const int     dim[] = { B, 4 };
  dn->v.list[1] = mi_words(PROPS);
  mi_set(rand, "dim",      mi_ints(dim, 2));
  mi_set(rand, "dimnames", dn);
  mi_set(out, "method",    mi_string("assoc_network_random"));
  mi_set(out, "model",     arg_node(&f, "model"));
  mi_set(out, "n_random",  mi_int(B));
  mi_set(out, "n_swaps",   gnm ? NULL : mi_int(swaps));
  mi_set(out, "connected", gnm ? NULL : arg_node(&f, "connected"));
  mi_set(out, "n_nodes",   mi_int(g.k));
  mi_set(out, "n_edges",   mi_int(g.m));
  mi_set(out, "sigma",     mi_node_double(mi_result_pool(), mi_isfinite(sigma) ? sigma : MI_NA_REAL));
  mi_set(out, "random",    rand);
  finish(&f, out, "network_random", "Random Networks", mi_own_title(mi_frame_value(&f, "net")), NULL);
  return out;
}

static const mi_arg_t ARGS_RANDOM[] = {
  MI_ARG("net"), MI_ARG_INT("n_random", 100), MI_ARG_STR("model", "rewire"), MI_ARG_INT("n_swaps", 10), MI_ARG_LGL("connected", 0), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };


//======================================================
// assoc_network_vulnerability()
//======================================================
static mi_node *run_vulnerability (const mi_node *args) {

  static const char *const PLOT[] = { "dotchart", NULL };
  mi_frame_t f;
  net_t      g;
  mi_frame_begin(&f, "assoc_network_vulnerability", args);
  read_net(&f, &g);
  int hops = !choice(&f, "lengths", "hops distance"), m = 0;
  mi_check_arg(&f, "cpus");

  const double *d   = mi_doubles(mi_node_get(g.edges, "distance"));
  double       *len = dt_doubles((size_t) g.m), eff = 0, top = MI_NA_REAL;
  if (!hops) {   // Without the edges of length 0.
    const char **s = mi_labels(mi_node_get(g.edges, "from")), **t = mi_labels(mi_node_get(g.edges, "to"));
    const char **s1 = (const char **) mi_alloc((size_t) g.m + 1, sizeof(char *)), **t1 = (const char **) mi_alloc((size_t) g.m + 1, sizeof(char *));
    for (int e = 0; e < g.m; e++) if (d[e] > 0) { s1[m] = s[e]; t1[m] = t[e]; len[m++] = d[e]; }
    link_edges(&g, s1, t1, m);
  }
  else for (int e = 0; e < g.m; e++) len[e] = 1;

  mi_node *v = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) g.n), *out = mi_df_new(g.n);
  for (int i = 0; i < g.n; i++) v->v.d[i] = MI_NA_REAL;
  if (g.k >= 2) {
    nw_graph_t gr;
    double    *without = dt_doubles((size_t) g.k), k = g.k;
    nw_graph_set(&gr, g.k, g.m, g.from, g.to, len);
    eff = network_efficiency(&gr, hops, f.cpus, without) / (k * (k - 1));
    for (int i = 0; i < g.k; i++) {
      double one = (eff - (g.k > 2 ? without[i] / ((k - 1) * (k - 2)) : 0)) / eff;
      v->v.d[g.linked[i]] = one;
      if (!mi_isnan(one) && !(one <= top)) top = one;
    }
  }
  mi_df_add(out, "feature",       mi_strings(g.feature, g.n));
  mi_df_add(out, "vulnerability", v);
  mi_df_built(out);
  mi_set(out, "method",        mi_string("assoc_network_vulnerability"));
  mi_set(out, "efficiency",    mi_dbl(eff));
  mi_set(out, "vulnerability", mi_node_double(mi_result_pool(), top));
  mi_set(out, "lengths",       arg_node(&f, "lengths"));
  // (A network without edges has no vulnerability to plot.)
  finish(&f, out, "network_vulnerability", "Vulnerability", mi_own_title(mi_frame_value(&f, "net")), mi_isnan(top) ? NONE : PLOT);
  return out;
}

static const mi_arg_t ARGS_VULNERABILITY[] = { MI_ARG("net"), MI_ARG_STR("lengths", "hops"), MI_ARG_CPUS, MI_ARGS_END };


//======================================================
// feature_mean_rel(): each feature's share of each
// sample's total, averaged over the samples with some, and
// how many samples it is in.
//======================================================
typedef struct { int n, D, *present; double *mean, *total; const mi_node *features, *samples; da_table_t t; } rel_t;
static void mean_rel (const mi_frame_t *f, rel_t *r) {
  const mi_node *v = f->counts.values;
  int ok = mi_is_numeric(v) || v->type == MI_T_LOGICAL;
  for (size_t k = 0; ok && k < v->n; k++) ok = v->type == MI_T_DOUBLE ? mi_isfinite(v->v.d[k]) && v->v.d[k] >= 0 : v->v.i[k] != MI_NA_INT && v->v.i[k] >= 0;
  if (!ok) mi_input_error("counts", NULL, "`counts` must have non-negative, finite values.");
  init_n_ptrs(10);
  da_table_set(mi_table_matrix(&f->counts, f->margin), NORM_NONE, 0, f->cpus, &r->t);
  free_all();
  r->n        = r->t.n;
  r->D        = r->t.D;
  r->mean     = dt_doubles((size_t) r->D);
  r->total    = dt_doubles((size_t) r->n);
  r->present  = mi_int_alloc((size_t) r->D);
  r->features = mi_table_names(&f->counts, 3 - f->margin);
  r->samples  = mi_table_names(&f->counts, f->margin);
  feature_rel_stats(&r->t, r->mean, r->present, r->total);
}


//======================================================
// assoc_network_robustness()
//======================================================
static int by_int (const void *a, const void *b) { return (*(const int *) a > *(const int *) b) - (*(const int *) a < *(const int *) b); }

static mi_node *run_robustness (const mi_node *args) {

  mi_frame_t f;
  net_t      g;
  int        nf;
  mi_frame_begin(&f, "assoc_network_robustness", args);
  read_net(&f, &g);
  int     removal = choice(&f, "removal", "random degree betweenness keystone");
  double *frac    = from_0_to_1(&f, "fractions", &nf);
  int     draws   = count_in(&f, "n_draws", 1, 1e7, "from 1 to 1e7"), weighted = flag_arg(&f, "weighted"), nat = flag_arg(&f, "natural_connectivity"), n = g.k;
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  if (!n) mi_input_error(NULL, NULL, "The network has no edges.");

  // Each linked feature's weight: its mean relative abundance.
  double *b = dt_doubles((size_t) n);
  for (int i = 0; i < n; i++) b[i] = 1;
  if (weighted) {
    if (IS_NULL(mi_frame_value(&f, "counts")))
      mi_input_error("weighted", NULL, "`weighted = TRUE` needs `counts`, the table the network was made from, for the features' mean relative abundances.");
    rel_t r;
    int  *at, miss = 1;
    mi_check_arg(&f, "counts");
    mi_check_arg(&f, "margin");
    mean_rel(&f, &r);
    const char **own = (const char **) mi_alloc((size_t) n, sizeof(char *));
    for (int i = 0; i < n; i++) own[i] = g.feature[g.linked[i]];
    if (r.features) miss = mi_match_names(own, n, r.features->v.s, r.D, &at);
    if (miss) mi_input_error("counts", NULL, "`counts` must have every feature of the network that has edges, with the same names.");
    for (int i = 0; i < n; i++) b[i] = r.mean[at[i]];
  }

  // Removal orders: random (the kernel's), or one targeted order.
  int *orders = NULL;
  if (removal) {
    double *key[3] = { dt_doubles((size_t) n), dt_doubles((size_t) n), dt_doubles((size_t) n) };
    const mi_node *role = mi_node_get(g.nodes, "role"), *within = mi_node_get(g.nodes, "within_module");
    const double  *by = mi_doubles(mi_node_get(g.nodes, removal == 2 ? "betweenness" : "degree")), *z = within ? mi_doubles(within) : NULL;
    int            none = 1;
    for (int i = 0; i < n && z; i++) none &= mi_isnan(z[g.linked[i]]);
    if (removal == 3 && (!role || none)) mi_input_error("removal", NULL, "`removal = \"keystone\"` needs the Zi-Pi roles of a network made with `clusters = \"greedy\"`.");
    for (int i = 0; i < n; i++) {
      int         at = g.linked[i];
      const char *is = removal == 3 ? mi_label(role, (size_t) at) : NULL;
      int         key_stone = is && strcmp(is, "peripheral") != 0;
      key[0][i] = removal == 3 && !key_stone;
      key[1][i] = key_stone ? -z[at] : 0;
      key[2][i] = -by[at];
    }
    mi_key_t keys[3] = { { key[0], NULL, 0 }, { key[1], NULL, 0 }, { key[2], NULL, 0 } };
    orders = mi_int_alloc((size_t) n);
    mi_order(keys, 3, n, orders, mi_int_alloc((size_t) n));
    draws = 1;
  }

  // The numbers removed: those asked for, and none and all (for the area).
  int *k_frac = mi_int_alloc((size_t) nf), *k_all = mi_int_alloc((size_t) nf + 2), nk = 0;
  for (int i = 0; i < nf; i++) k_all[i] = k_frac[i] = (int) mi_round_even(frac[i] * n);
  k_all[nf] = 0; k_all[nf + 1] = n;
  qsort(k_all, (size_t) nf + 2, sizeof(int), by_int);
  for (int i = 0; i < nf + 2; i++) if (!nk || k_all[i] != k_all[nk - 1]) k_all[nk++] = k_all[i];
  size_t        K = (size_t) nk, B = (size_t) draws;
  double       *res[3] = { dt_doubles(K * B), dt_doubles(K * B), nat ? dt_doubles(K * B) : NULL }, *r = dt_doubles((size_t) g.m), *row = dt_doubles(B), *mean = dt_doubles(K);
  const double *assoc  = mi_doubles(mi_node_get(g.edges, "association"));
  nw_graph_t    gr;
  for (int e = 0; e < g.m; e++) r[e] = assoc[e] < -1 ? -1 : assoc[e] > 1 ? 1 : assoc[e];
  nw_graph_set(&gr, n, g.m, g.from, g.to, r);
  network_robustness(&gr, b, k_all, nk, orders, draws, f.seed, f.cpus, res[0], res[1], res[2]);

  static const char *const COLUMNS[] = { "surviving", "surviving_sd", "lcc_fraction", "lcc_fraction_sd", "natural_connectivity", "natural_connectivity_sd" };
  const int dim[] = { nf, draws };
  mi_node  *out = mi_df_new(nf), *col[6], *kept = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) nf * B);
  int       half = -1;
  for (int c = 0; c < 6; c++) col[c] = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) nf);
  for (int i = 0; i < nf; i++) {
    int at = 0;
    while (k_all[at] != k_frac[i]) at++;
    for (int c = 0; c < 3; c++) {
      for (size_t j = 0; j < B; j++) {
        row[j] = res[c] && !mi_isnan(res[c][(size_t) at + j * K]) ? res[c][(size_t) at + j * K] : c == 2 ? MI_NA_REAL : res[c][(size_t) at + j * K];
        if (!c) kept->v.d[(size_t) i + j * (size_t) nf] = row[j];
      }
      mi_row_sums(row, 1, B, 1, 0, &col[2 * c]->v.d[i]);
      col[2 * c + 1]->v.d[i] = draws < 2 ? MI_NA_REAL : mi_sd(row, B, 0);
    }
    if (half < 0 && fabs(frac[i] - 0.5) < 1e-12) half = i;
  }
  mi_df_add(out, "fraction",  dt_nums(frac, (size_t) nf));
  mi_df_add(out, "n_removed", whole_node(k_frac, nf));
  for (int c = 0; c < 6; c++) mi_df_add(out, COLUMNS[c], col[c]);
  mi_df_built(out);

  // The robustness index: the area under the mean surviving fraction, over [0,
  // 1], from no node removed to all removed.
  double *part = dt_doubles((size_t) nf + 2), x0 = 0, y0;
  int     np = 0;
  mi_row_sums(res[0], K, B, 1, 0, mean);
  y0 = mean[0];
  for (int i = 0; i <= nf; i++) {
    double x1 = i < nf ? frac[i] : 1, y1;
    int    at = 0, k = i < nf ? k_frac[i] : n;
    if (x1 == x0) continue;
    while (k_all[at] != k) at++;
    y1 = mean[at];
    part[np++] = (x1 - x0) * (y1 + y0) / 2;
    x0 = x1; y0 = y1;
  }
  mi_set(kept, "dim", mi_ints(dim, 2));
  mi_set(out, "method",          mi_string("assoc_network_robustness"));
  mi_set(out, "removal",         arg_node(&f, "removal"));
  mi_set(out, "weighted",        arg_node(&f, "weighted"));
  mi_set(out, "n_draws",         mi_int(draws));
  mi_set(out, "robustness",      mi_dbl(mi_sum(part, (size_t) np, 0)));
  mi_set(out, "robustness_half", half < 0 ? NULL : mi_dbl(col[0]->v.d[half]));
  mi_set(out, "draws",           kept);
  finish(&f, out, "network_robustness", "Robustness", mi_own_title(mi_frame_value(&f, "net")), NULL);
  return out;
}

static const mi_arg_t ARGS_ROBUSTNESS[] = {
  MI_ARG("net"), MI_ARG_NULL("counts"), MI_ARG_STR("removal", "random"), MI_ARG_SEQ("fractions", 0.05, 1, 0.05), MI_ARG_INT("n_draws", 100), MI_ARG_LGL("weighted", 1),
  MI_ARG_INT("margin", 1), MI_ARG_LGL("natural_connectivity", 1), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };


//======================================================
// assoc_cohesion()
//======================================================

// cohesion_input(): a square matrix of associations by the features' names, p x p.
static const double *cohesion_input (const mi_node *x, int *p, const char ***names) {
  static const char *const MSG = "`x` must be an association result or a square numeric matrix with the features' names as row and column names.";
  if (mi_node_inherits(x, "dist")) {
    const mi_node *m = mi_node_attr(x, "method"), *size = mi_node_attr(x, "Size"), *lab = mi_node_attr(x, "Labels");
    const char    *id = m && m->type == MI_T_STRING && m->n == 1 ? m->v.s[0] : NULL;
    int            is = mi_assoc_info(id), n = size ? mi_int_of(size, 0) : 0;
    if (is && !(is & MI_SIMILARITY)) mi_input_error("x", NULL, "`x` is from %s(), a dissimilarity, not an association on a correlation scale.", id);
    if (!mi_is_numeric(x) || x->n != (size_t) n * (size_t) (n - 1) / 2) mi_input_error("x", NULL, "%s", MSG);
    const double *v = mi_doubles(x);
    double       *c = dt_doubles((size_t) n * (size_t) n);
    size_t        k = 0;
    for (int j = 0; j < n; j++) { c[(size_t) j * ((size_t) n + 1)] = 0; for (int i = j + 1; i < n; i++) c[i + (size_t) j * (size_t) n] = c[j + (size_t) i * (size_t) n] = v[k++]; }
    if (lab) *names = mi_labels(lab);
    else { *names = (const char **) mi_alloc((size_t) n + 1, sizeof(char *)); for (int j = 0; j < n; j++) (*names)[j] = mi_text("%d", j + 1); }
    *p = n;
    return c;
  }
  const mi_node *dim = mi_node_attr(x, "dim"), *dn = mi_node_attr(x, "dimnames");
  int            ok  = dim && dim->n == 2 && mi_is_numeric(x) && mi_int_of(dim, 0) == mi_int_of(dim, 1) && dn && dn->v.list[0]->type != MI_T_NULL &&
                       mi_node_identical(dn->v.list[0], dn->v.list[1]);
  if (!ok) mi_input_error("x", NULL, "%s", MSG);
  *p     = mi_int_of(dim, 0);
  *names = mi_labels(dn->v.list[0]);
  return mi_doubles(x);
}

static mi_node *run_cohesion (const mi_node *args) {

  mi_frame_t f;
  rel_t      s;
  mi_frame_begin(&f, "assoc_cohesion", args);
  if (mi_split_given(&f)) return mi_split_run(&f);
  const mi_node *x = mi_frame_value(&f, "x");
  int    shuffle = choice(&f, "null_model", "taxa_shuffle row_shuffle") + 1, draws = count_in(&f, "n_draws", 1, 1e6, "from 1 to 1e6"), n = 0, k = 0, lost = 0, p = 0;
  double persistence = number_in(&f, "persistence", 0, 1, "from 0 to 1"), least = number_in(&f, "min_abundance", 0, 1, "from 0 to 1");
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");
  mi_check_arg(&f, "counts");
  mi_check_arg(&f, "margin");
  mean_rel(&f, &s);
  int D = s.D, ns = s.n, *used = mi_int_alloc((size_t) ns), *keep = mi_int_alloc((size_t) D), *at = NULL, n_drop = 0;
  for (int i = 0; i < ns; i++) if (s.total[i] > 0) used[n++] = i;
  if (n < 3) mi_input_error("counts", NULL, "`counts` must have at least 3 samples with counts.");
  const char **feature = (const char **) mi_alloc((size_t) D + 1, sizeof(char *)), **sample = (const char **) mi_alloc((size_t) ns + 1, sizeof(char *)), **own = NULL,
             **kept = (const char **) mi_alloc((size_t) D + 1, sizeof(char *)), **drop = (const char **) mi_alloc((size_t) D + 1, sizeof(char *));
  for (int j = 0; j < D; j++)  feature[j] = s.features ? s.features->v.s[j] : mi_text("%d", j + 1);
  for (int i = 0; i < ns; i++) sample[i]  = s.samples  ? s.samples->v.s[i]  : mi_text("%d", i + 1);

  // Filters.
  const double *given = IS_NULL(x) ? NULL : cohesion_input(x, &p, &own);
  if (given) mi_match_names(feature, D, own, p, &at);
  for (int j = 0; j < D; j++) {
    int in = s.present[j] > ceil(persistence * n) && s.mean[j] >= least;
    if (in && at && at[j] < 0) { lost++; in = 0; }
    if (in) { kept[k] = feature[j]; keep[k++] = j; } else drop[n_drop++] = feature[j];
  }
  if (lost) mi_warning("%d feature%s of `counts` %s missing from `x` and %s dropped.", lost, lost > 1 ? "s" : "", lost > 1 ? "are" : "is", lost > 1 ? "were" : "was");
  if (k < 2) mi_input_error("persistence", NULL, "Fewer than two features pass the filters.");

  // Corrected correlations, of the samples with counts.
  size_t  N = (size_t) n, K = (size_t) k;
  double *rel = dt_doubles((size_t) ns * K), *ru = dt_doubles(N * K), *cc = dt_doubles(K * K), *v = dt_doubles(K), *conn[2], *coh[2];
  feature_rel_dense(&s.t, keep, k, rel);
  for (int j = 0; j < k; j++) for (int i = 0; i < n; i++) ru[i + (size_t) j * N] = rel[used[i] + (size_t) j * (size_t) ns];
  if (!given) {
    double *e = dt_doubles(K * K);
    mi_cor_matrix(ru, N, K, cc, dt_doubles(2 * K));
    cohesion_null(n, k, ru, shuffle, draws, f.seed, -1, f.cpus, e, NULL);
    for (size_t q = 0; q < K * K; q++) cc[q] = (mi_isnan(cc[q]) ? 0 : cc[q]) - e[q];
  }
  else for (int j = 0; j < k; j++) for (int i = 0; i < k; i++) {
    double r = given[at[keep[i]] + (size_t) at[keep[j]] * (size_t) p];
    cc[i + (size_t) j * K] = mi_isnan(r) ? 0 : r;
  }
  for (size_t j = 0; j < K; j++) cc[j * (K + 1)] = 0;

  // Connectedness (column i: focal feature i), and cohesion.
  mi_node *side[2], *links[2], *out = mi_df_new(ns), *con = mi_df_new(k);
  static const char *const SIDES[] = { "positive", "negative" };
  mi_df_add(out, "sample",  mi_strings(sample, ns));
  mi_df_add(con, "feature", mi_strings(kept, k));
  for (int g = 0; g < 2; g++) {
    conn[g] = dt_doubles(K); coh[g] = dt_doubles(N);
    for (size_t j = 0; j < K; j++) {
      size_t m = 0;
      for (size_t i = 0; i < K; i++) { double r = cc[i + j * K]; if (g ? r < 0 : r > 0) v[m++] = r; }
      conn[g][j] = m ? mi_mean(v, m, 0) : 0;
    }
    la_matmul(ru, n, k, conn[g], 1, coh[g]);
    side[g] = mi_node_new(mi_result_pool(), MI_T_DOUBLE, (size_t) ns);
    for (int i = 0; i < ns; i++) side[g]->v.d[i] = MI_NA_REAL;
    for (int i = 0; i < n; i++)  side[g]->v.d[used[i]] = coh[g][i];
    links[g] = dt_nums(conn[g], K);
    mi_df_add(out, SIDES[g], side[g]);
    mi_df_add(con, SIDES[g], links[g]);
  }
  mi_df_built(out);
  mi_df_built(con);
  mi_set(out, "method",        mi_string("assoc_cohesion"));
  mi_set(out, "connectedness", con);
  mi_set(out, "null_model",    given ? mi_string("custom") : arg_node(&f, "null_model"));
  mi_set(out, "n_draws",       given ? NULL : mi_int(draws));
  mi_set(out, "dropped",       mi_strings(drop, n_drop));
  finish(&f, out, "cohesion", "Cohesion", NULL, NULL);
  return out;
}

static const mi_arg_t ARGS_COHESION[] = {
  MI_ARG("counts"), MI_ARG_NULL("x"), MI_ARG_STR("null_model", "taxa_shuffle"), MI_ARG_INT("n_draws", 200), MI_ARG_DBL("persistence", 0.05), MI_ARG_DBL("min_abundance", 0),
  MI_ARG_INT("margin", 1), MI_ARG_INT("seed", 0), MI_ARG_NULL("data"), MI_ARG_NULL("split"), MI_ARG_CPUS, MI_ARGS_END };


//======================================================
// assoc_network_diff()
//======================================================
typedef struct { mi_pairs_in_t a; const mi_node *size; const double *each; double *r, *n; } diff_t;

static void diff_input (const mi_node *x, const char *name, diff_t *d) {
  if (x && mi_node_inherits(x, "dist")) {
    const mi_node *m  = mi_node_attr(x, "method");
    const char    *id = m && m->type == MI_T_STRING && m->n == 1 ? m->v.s[0] : NULL;
    int            is = mi_assoc_info(id);
    if (is && !(is & MI_FISHER_Z)) mi_input_error(name, NULL, "`%s` is from %s(), whose values are not Pearson-type correlations, so Fisher's z does not apply.", name, id);
  }
  if (!x) mi_error("argument \"%s\" is missing, with no default", name);   // (R's own words.)
  mi_pairs_input(x, &d->a);
  const mi_node *each = mi_node_attr(x, "n_pairs");
  d->size = mi_node_attr(x, "n_samples");
  d->each = each && mi_is_numeric(each) && each->n == d->a.P ? mi_doubles(each) : NULL;
}

// packed_in_order() and diff_n(): the values, and the sample sizes, by the places
// `target` of the features.
static void diff_order (diff_t *d, const int *target, const mi_node *sizes, size_t which, const char *name) {
  int n = d->a.n;
  double one = NAN;
  d->r = dt_doubles(d->a.P); d->n = dt_doubles(d->a.P);
  if (!d->each) {
    const mi_node *s = IS_NULL(sizes) ? d->size : sizes;
    if (IS_NULL(s)) mi_input_error(name, NULL, "`%s` has no `n_samples`: give the numbers of samples with `n_samples`.", name);
    size_t k = IS_NULL(sizes) || which < s->n ? (IS_NULL(sizes) ? 0 : which) : s->n - 1;
    one = mi_doubles(s)[k];
    if (one <= 3) mi_input_error(NULL, NULL, "Fisher's z needs more than 3 samples in each group.");
  }
  size_t k = 0;
  for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++, k++) {
    size_t to = dt_pair(n, target[i], target[j]);
    d->r[to] = d->a.values[k];
    d->n[to] = d->each ? (d->each[k] <= 3 ? MI_NA_REAL : d->each[k]) : one;
  }
}

static const char *method_name (const char *m) { return m ? mi_text("%s()", m) : "a matrix"; }

static mi_node *run_diff (const mi_node *args) {

  mi_frame_t f;
  diff_t     d[2];
  double     alpha;
  mi_frame_begin(&f, "assoc_network_diff", args);
  if (!mi_one_number(mi_frame_value(&f, "alpha"), &alpha) || alpha <= 0 || alpha > 1) mi_input_error("alpha", NULL, "`alpha` must be a single number above 0 and at most 1.");
  const char    *adjust = mi_pairs_p_adjust(&f);
  const mi_node *sizes  = mi_frame_value(&f, "n_samples"), *x = mi_frame_value(&f, "x");
  if (!IS_NULL(sizes) && (!mi_is_numeric(sizes) || sizes->n < 1 || sizes->n > 2 || mi_any_missing(sizes))) mi_input_error("n_samples", NULL, "`n_samples` must be NULL, or one or two numbers.");
  diff_input(x, "x", &d[0]);
  diff_input(mi_frame_value(&f, "y"), "y", &d[1]);
  const char *mx = d[0].a.method, *my = d[1].a.method;
  if (!mx != !my || (mx && strcmp(mx, my) != 0)) mi_input_error("x", NULL, "`x` and `y` must come from the same method; they are %s and %s.", method_name(mx), method_name(my));

  // Features, matched by name, in x's input order.
  int          n = d[0].a.n, *at, *own, *target = mi_int_alloc((size_t) n), bad = d[1].a.n != n;
  const char **lx = (const char **) mi_alloc((size_t) n + 1, sizeof(char *));
  for (int i = 0; i < n; i++) { target[i] = d[0].a.position[i] - 1; lx[target[i]] = d[0].a.labels[i]; }
  mi_match_names(lx, n, lx, n, &own);
  for (int i = 0; i < n; i++) bad |= own[i] != i;
  if (bad || mi_match_names(d[1].a.labels, n, lx, n, &at) || mi_match_names(lx, n, d[1].a.labels, n, &own))
    mi_input_error("x", NULL, "`x` and `y` must be over the same features (matched by name).");
  diff_order(&d[0], target, sizes, 0, "x");
  diff_order(&d[1], at,     sizes, 1, "y");

  size_t   P = d[0].a.P, k = 0;
  int      m = 0, beyond[2] = { 0, 0 };
  double  *z = dt_doubles(P), *p = dt_doubles(P), *q = dt_doubles(P);
  mi_node *side[2], *reject = mi_node_new(mi_result_pool(), MI_T_LOGICAL, P), *out = mi_df_new((int) P);
  for (int g = 0; g < 2; g++) side[g] = mi_node_new(mi_result_pool(), MI_T_STRING, P);
  for (k = 0; k < P; k++) { m += fabs(d[0].r[k]) >= 1 || fabs(d[1].r[k]) >= 1; for (int g = 0; g < 2; g++) beyond[g] |= fabs(d[g].r[k]) > 1; }
  if (m) mi_warning("%d pair%s a correlation of 1 or more in absolute value, so no Fisher z (NA).", m, m > 1 ? "s have" : " has");
  for (int g = 0; g < 2; g++) if (beyond[g]) mi_warning("NaNs produced");
  k = 0;
  for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++, k++) {
    double a = d[0].r[k], b = d[1].r[k];
    z[k] = fabs(a) >= 1 || fabs(b) >= 1 ? NAN : (atanh(a) - atanh(b)) / sqrt(1 / (d[0].n[k] - 3) + 1 / (d[1].n[k] - 3));
    if (!mi_isfinite(z[k])) z[k] = MI_NA_REAL;
    p[k] = mi_isnan(z[k]) ? MI_NA_REAL : 2 * mi_pnorm(-fabs(z[k]), 0, 1, 1, 0);
    side[0]->v.s[k] = mi_pool_string(mi_result_pool(), lx[i]);
    side[1]->v.s[k] = mi_pool_string(mi_result_pool(), lx[j]);
  }
  mi_p_adjust(p, (int) P, mi_p_adjust_method(adjust), 0, q, dt_doubles(mi_p_adjust_wlen((int) P)));
  for (k = 0; k < P; k++) reject->v.i[k] = !mi_isnan(q[k]) && q[k] <= alpha;
  mi_df_add(out, "feature1",      side[0]);
  mi_df_add(out, "feature2",      side[1]);
  mi_df_add(out, "association_x", dt_nums(d[0].r, P));
  mi_df_add(out, "association_y", dt_nums(d[1].r, P));
  mi_df_add(out, "z",             dt_nums(z, P));
  mi_df_add(out, "p_value",       dt_nums(p, P));
  mi_df_add(out, "p_adjusted",    dt_nums(q, P));
  mi_df_add(out, "reject",        reject);
  mi_df_built(out);
  mi_set(out, "method",   mx ? mi_string(mx) : NULL);
  mi_set(out, "alpha",    mi_dbl(alpha));
  mi_set(out, "p_adjust", arg_node(&f, "p_adjust"));
  finish(&f, out, "network_diff", "Differential Associations", dist_title(x), NULL);
  return out;
}

static const mi_arg_t ARGS_DIFF[] = { MI_ARG("x"), MI_ARG("y"), MI_ARG_DBL("alpha", 0.05), MI_ARG_STR("p_adjust", "BH"), MI_ARG_NULL("n_samples"), MI_ARGS_END };


//======================================================
// assoc_network_compare()
//======================================================

// adjusted_rand(): the adjusted Rand index (Hubert & Arabie 1985) of two
// labelings, codes from 0, `b` read in the order `p` (NULL: its own).
typedef struct { int n, ka, kb, *a, *b, *tab, *na, *nb; } labels_t;
static double pairs_in (const int *n, int k) { double s = 0; for (int i = 0; i < k; i++) s += (double) n[i] * (n[i] - 1.) / 2; return s; }
static double adjusted_rand (labels_t *l, const int *p) {
  if (l->n < 2) return MI_NA_REAL;
  memset(l->tab, 0, (size_t) l->ka * (size_t) l->kb * sizeof(int));
  for (int i = 0; i < l->n; i++) l->tab[l->a[i] + l->ka * l->b[p ? p[i] : i]]++;
  double sij = pairs_in(l->tab, l->ka * l->kb), sa = pairs_in(l->na, l->ka), sb = pairs_in(l->nb, l->kb), chance = sa * sb / (l->n * ((double) l->n - 1) / 2), most = (sa + sb) / 2;
  if (most == chance) return sij == chance ? 1 : MI_NA_REAL;
  return (sij - chance) / (most - chance);
}
static int recode (const int *x, int n, int **codes, int **count) {   // By the order in which they come: their counts are all that matters.
  int *u = mi_int_alloc((size_t) n), k = 0;
  *codes = mi_int_alloc((size_t) n); *count = mi_int_alloc((size_t) n);
  for (int i = 0; i < n; i++) {
    int j = 0;
    while (j < k && u[j] != x[i]) j++;
    if (j == k) { u[k] = x[i]; (*count)[k++] = 0; }
    (*codes)[i] = j;
    (*count)[j]++;
  }
  return k;
}

// The networks' centralities, x's less y's, feature by feature, and then their
// global properties' (stats_of()).
static double *difference (const mi_node *x, const mi_node *y, const char *const *features, int n) {
  const mi_node *nx = mi_node_get(x, "nodes"), *ny = mi_node_get(y, "nodes"), *gx = mi_node_get(x, "global"), *gy = mi_node_get(y, "global");
  int            G = (int) gx->n, *at, *g, own = mi_df_rows(nx);
  double        *d = dt_doubles(4 * (size_t) n + (size_t) G);
  mi_match_names(features, n, mi_labels(mi_node_get(ny, "feature")), mi_df_rows(ny), &at);
  mi_match_names(mi_node_attr(gx, "names")->v.s, G, mi_node_attr(gy, "names")->v.s, (int) gy->n, &g);
  for (int c = 0; c < 4; c++) {
    const double *a = mi_doubles(mi_node_get(nx, mi_word(CENTRALITIES, c))), *b = mi_doubles(mi_node_get(ny, mi_word(CENTRALITIES, c)));
    for (int i = 0; i < n && i < own; i++) d[i + c * n] = a[i] - (at[i] < 0 ? MI_NA_REAL : b[at[i]]);
  }
  for (int k = 0; k < G; k++) d[4 * n + k] = gx->v.d[k] - (g[k] < 0 ? MI_NA_REAL : gy->v.d[g[k]]);
  return d;
}

// A call of another function, whose messages are given once ("fn arg").
static mi_node *nested (const char *fn, const mi_node *args, mi_names_t *said) {
  mi_node     *res;
  mi_outcome_t o;
  int          status = mi_call_apart(fn, args, &res, &o);
  for (mi_said_t *w = o.said; w; w = w->next) {
    if (!w->is_message) { mi_warn(&w->warning); continue; }
    int had = said->n;
    mi_names_add(said, mi_text("%s %s", w->message.fn ? w->message.fn : "", w->message.arg ? w->message.arg : w->message.text));
    if (said->n > had) mi_message(&w->message);
  }
  if (status != MI_OK) mi_outcome_raise(&o);
  return res;
}

// network_group_test(): the p-values of `obs`, of `len` differences, when the
// samples' two groups are shuffled. *lev: their names.
static const mi_node *list_get (const mi_node *x, const char *name) { return x && x->type == MI_T_LIST && mi_node_attr(x, "names") ? mi_node_get(x, name) : NULL; }

static double *group_test (mi_frame_t *f, const char *method, const char *const *features, int n_features, const double *obs, int len, int B, mi_node **lev) {

  static const mi_arg_t    ARGS[] = { MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG("groups"), MI_ARG("data"), MI_ARGS_END };
  static const char *const COUNTS[] = { "counts", NULL }, *const GROUPS[] = { "groups", NULL };
  const mi_node *assoc = mi_frame_value(f, "assoc_args"), *network = mi_frame_value(f, "network_args"), *margin = list_get(assoc, "margin");
  mi_frame_t     g     = *f;
  g.table  = ARGS;
  g.n_args = 4;
  const mi_node *value[] = { mi_frame_value(f, "counts"), IS_NULL(margin) ? mi_int(1) : margin, mi_frame_value(f, "groups"), mi_frame_value(f, "data") };
  for (int a = 0; a < 4; a++) { g.value[a] = value[a]; g.given[a] = 1; }
  mi_check_arg(&g, "counts");
  mi_check_arg(&g, "margin");
  mi_na_rule(&g, COUNTS, GROUPS, 0);
  mi_check_arg(&g, "counts");
  mi_check_arg(&g, "margin");

  const mi_node *ids = mi_table_names(&g.counts, g.margin);
  int            n   = mi_n_samples(&g);
  mi_variable_t  v;
  mi_factor_t    fac;
  mi_test_groups(&g, ids ? ids->v.s : NULL, n, "`counts`", &v);
  mi_factor_read(v.values, "groups", &fac);
  if (fac.n_levels != 2) mi_input_error("groups", NULL, "`groups` must have exactly two different values.");
  *lev = mi_strings(fac.levels, 2);

  // The method's own arguments, and the networks'. (An argument without a name
  // is refused by either.)
  const mi_arg_t *table = mi_fn_args(method);
  int             seeded = 0;
  for (int a = 0; table[a].name; a++) seeded |= strcmp(table[a].name, "seed") == 0;
  mi_node *a_args = mi_node_new(NULL, MI_T_LIST, assoc->n + 3), *n_args = mi_node_new(NULL, MI_T_LIST, network->n + 1);
  size_t   na = 1, nn = 1, at_seed;
  mi_node_set(NULL, a_args, 0, "counts", mi_node_null(NULL));
  mi_node_set(NULL, n_args, 0, "x",      mi_node_null(NULL));
  for (size_t k = 0; k < assoc->n; k++) {
    const char *nm = mi_node_attr(assoc, "names") ? mi_node_attr(assoc, "names")->v.s[k] : "";
    if (strcmp(nm, "margin") != 0 && !(seeded && strcmp(nm, "seed") == 0)) mi_node_set(NULL, a_args, na++, nm, assoc->v.list[k]);
  }
  for (size_t k = 0; k < network->n; k++) {
    const char *nm = mi_node_attr(network, "names") ? mi_node_attr(network, "names")->v.s[k] : "";
    if (strcmp(nm, "x") != 0) mi_node_set(NULL, n_args, nn++, nm, network->v.list[k]);
  }
  mi_node_set(NULL, a_args, na++, "margin", mi_node_integer(NULL, g.margin));
  at_seed = na;
  if (seeded) mi_node_set(NULL, a_args, na++, "seed", mi_node_null(NULL));
  a_args->n = na; mi_node_attr(a_args, "names")->n = na;
  n_args->n = nn; mi_node_attr(n_args, "names")->n = nn;

  mi_samples_t  s;
  perm_source_t ps;
  mi_names_t    said = { NULL, 0, 0 };
  int          *perm = mi_int_alloc((size_t) n);
  char         *keep = (char *) mi_alloc((size_t) n + 1, 1);
  double       *got  = dt_doubles((size_t) B * (size_t) len), *p = dt_doubles((size_t) len);
  g.margin = g.counts.margin ? g.counts.margin : g.margin;
  mi_samples_read(&g, mi_frame_value(&g, "counts"), "counts", 0, &s);
  perm_source_set(&ps, n, NULL, NULL, f->seed);
  for (int b = 0; b < B; b++) {
    const mi_node *net[2];
    void          *mark = mi_mark();
    perm_source_get(&ps, b + 1, perm);
    if (seeded) a_args->v.list[at_seed] = mi_node_integer(NULL, pair_seed(f->seed, b + 1));
    for (int k = 0; k < 2; k++) {
      for (int i = 0; i < n; i++) keep[i] = fac.code[perm[i]] == k;
      a_args->v.list[0] = (mi_node *) mi_samples_keep(&s, keep);
      n_args->v.list[0] = nested(method, a_args, &said);
      net[k] = nested("assoc_network", n_args, &said);
    }
    const double *d = difference(net[0], net[1], features, n_features);
    for (int j = 0; j < len; j++) got[(size_t) b + (size_t) j * (size_t) B] = d[j];
    if (!said.n) mi_release(mark);   // (What was said is in this memory.)
    mi_check_interrupt();
  }
  for (int j = 0; j < len; j++) p[j] = dt_perm_p(obs[j], got + (size_t) j * (size_t) B, B, DT_TWO_SIDED, DT_TOL);
  return p;
}

static const int *ints_of (const mi_node *nodes, const char *name) {
  const mi_node *x = mi_node_get(nodes, name);
  return x->type == MI_T_LOGICAL ? x->v.i : mi_integers(x);
}

static mi_node *run_compare (const mi_node *args) {

  mi_frame_t f;
  mi_frame_begin(&f, "assoc_network_compare", args);
  const mi_node *x = mi_frame_value(&f, "x"), *y = mi_frame_value(&f, "y"), *counts = mi_frame_value(&f, "counts"), *groups = mi_frame_value(&f, "groups");
  if (!x || (is_network(x) && !y)) mi_error("argument \"%s\" is missing, with no default", x ? "y" : "x");   // (R's own words.)
  if (!is_network(x) || !is_network(y)) mi_input_error("x", NULL, "`x` and `y` must be networks from assoc_network().");
  double quantile = number_in(&f, "quantile", 0, 1, "from 0 to 1");
  int    B        = count_in(&f, "permutations", 0, 1e8, "from 0 to 1e8");
  const mi_node *aa = mi_frame_value(&f, "assoc_args"), *na = mi_frame_value(&f, "network_args");
  if (aa->type != MI_T_LIST || na->type != MI_T_LIST) mi_input_error("assoc_args", NULL, "`assoc_args` and `network_args` must be lists.");
  const char *adjust = mi_pairs_p_adjust(&f);
  mi_check_arg(&f, "seed");
  mi_check_arg(&f, "cpus");

  const mi_node *mx = mi_node_attr(x, "method"), *my = mi_node_attr(y, "method"), *nx = mi_node_get(x, "nodes"), *ny = mi_node_get(y, "nodes"), *gx = mi_node_get(x, "global"),
                *gy = mi_node_get(y, "global");
  if (!mx != !my || (mx && !mi_node_identical(mx, my))) mi_input_error("x", NULL, "`x` and `y` must be made from associations of the same method.");
  const char **fx = mi_labels(mi_node_get(nx, "feature")), **fy = mi_labels(mi_node_get(ny, "feature"));
  int          n  = mi_df_rows(nx), *at, *own, bad = mi_df_rows(ny) != n, G = (int) gx->n, *g;
  mi_match_names(fx, n, fx, n, &own);
  for (int i = 0; i < n; i++) bad |= own[i] != i;
  if (bad || mi_match_names(fx, n, fy, n, &at) || mi_match_names(fy, n, fx, n, &own)) mi_input_error("x", NULL, "`x` and `y` must be over the same features (matched by name).");

  // Observed differences.
  size_t        N = 4 * (size_t) n;
  const double *d = difference(x, y, fx, n);
  double       *a = dt_doubles(N), *b = dt_doubles(N), *ga = dt_doubles((size_t) G), *gb = dt_doubles((size_t) G);
  mi_node      *nodes = mi_df_new((int) N), *global = mi_df_new(G), *who = mi_node_new(mi_result_pool(), MI_T_STRING, N), *what = mi_node_new(mi_result_pool(), MI_T_STRING, N);
  for (int c = 0; c < 4; c++) {
    const char   *word = mi_pool_string(mi_result_pool(), mi_word(CENTRALITIES, c));
    const double *vx = mi_doubles(mi_node_get(nx, mi_word(CENTRALITIES, c))), *vy = mi_doubles(mi_node_get(ny, mi_word(CENTRALITIES, c)));
    for (int i = 0; i < n; i++) {
      a[i + c * n] = vx[i]; b[i + c * n] = vy[at[i]];
      who->v.s[i + c * n]  = mi_pool_string(mi_result_pool(), fx[i]);
      what->v.s[i + c * n] = word;
    }
  }
  mi_match_names(mi_node_attr(gx, "names")->v.s, G, mi_node_attr(gy, "names")->v.s, (int) gy->n, &g);
  for (int k = 0; k < G; k++) { ga[k] = gx->v.d[k]; gb[k] = g[k] < 0 ? MI_NA_REAL : gy->v.d[g[k]]; }
  mi_df_add(nodes,  "feature",    who);
  mi_df_add(nodes,  "centrality", what);
  mi_df_add(nodes,  "x",          dt_nums(a, N));
  mi_df_add(nodes,  "y",          dt_nums(b, N));
  mi_df_add(nodes,  "difference", dt_nums(d, N));
  mi_df_add(global, "property",   mi_strings(mi_node_attr(gx, "names")->v.s, G));
  mi_df_add(global, "x",          dt_nums(ga, (size_t) G));
  mi_df_add(global, "y",          dt_nums(gb, (size_t) G));
  mi_df_add(global, "difference", dt_nums(d + N, (size_t) G));

  // Jaccard indices of the most central sets, and of hubs.
  const int *hx = ints_of(nx, "hub"), *hy = ints_of(ny, "hub"), *cx = ints_of(nx, "cluster"), *cy = ints_of(ny, "cluster");
  int       *in[2] = { mi_int_alloc((size_t) n), mi_int_alloc((size_t) n) }, *y_cluster = mi_int_alloc((size_t) n), *y_hub = mi_int_alloc((size_t) n);
  mi_node   *jac = mi_df_new(5), *set = mi_node_new(mi_result_pool(), MI_T_STRING, 5), *num[3];
  for (int k = 0; k < 3; k++) num[k] = mi_node_new(mi_result_pool(), MI_T_DOUBLE, 5);
  for (int c = 0; c < 5; c++) {
    double both = 0, either = 0;
    set->v.s[c] = c < 4 ? mi_pool_string(mi_result_pool(), mi_word(CENTRALITIES, c)) : "hubs";
    if (c < 4) { network_above(a + c * n, n, quantile, in[0]); network_above(b + c * n, n, quantile, in[1]); }
    else for (int i = 0; i < n; i++) { in[0][i] = hx[i]; in[1][i] = hy[at[i]]; }
    for (int i = 0; i < n; i++) { both += in[0][i] && in[1][i]; either += in[0][i] || in[1][i]; }
    num[0]->v.d[c] = either == 0 ? 0 : both / either;
    num[1]->v.d[c] = mi_pbinom(both, either, 1. / 3, 1, 0);
    num[2]->v.d[c] = mi_pbinom(both - 1, either, 1. / 3, 0, 0);
  }
  mi_df_add(jac, "set",       set);
  mi_df_add(jac, "jaccard",   num[0]);
  mi_df_add(jac, "p_less",    num[1]);
  mi_df_add(jac, "p_greater", num[2]);
  mi_df_built(jac);

  // Adjusted Rand index, tested by permuting y's labels.
  labels_t l;
  for (int i = 0; i < n; i++) { y_cluster[i] = cy[at[i]]; y_hub[i] = hy[at[i]]; }
  l.n  = n;
  l.ka = recode(cx, n, &l.a, &l.na);
  l.kb = recode(y_cluster, n, &l.b, &l.nb);
  l.tab = mi_int_alloc((size_t) l.ka * (size_t) l.kb);
  double ari[2] = { adjusted_rand(&l, NULL), MI_NA_REAL };
  if (B && !mi_isnan(ari[0])) {
    perm_source_t ps;
    int          *perm = mi_int_alloc((size_t) n);
    double       *got  = dt_doubles((size_t) B);
    perm_source_set(&ps, n, NULL, NULL, f.seed);
    for (int k = 0; k < B; k++) { perm_source_get(&ps, k + 1, perm); got[k] = adjusted_rand(&l, perm); }
    ari[1] = dt_perm_p(ari[0], got, B, DT_TWO_SIDED, DT_TOL);
  }

  // Group-permutation tests.
  mi_node *lev = NULL;
  if (!IS_NULL(counts)) {
    if (IS_NULL(groups)) mi_input_error("counts", NULL, "`counts` needs `groups`: the samples' two groups.");
    if (!mx) mi_input_error(NULL, NULL, "The group-permutation tests re-estimate the associations, so `x` and `y` must be made from results of an association method, not matrices.");
    double *p = group_test(&f, mx->v.s[0], fx, n, d, (int) N + G, B, &lev), *q = dt_doubles(N);
    for (int c = 0; c < 4; c++) mi_p_adjust(p + c * n, n, mi_p_adjust_method(adjust), 0, q + c * n, dt_doubles(mi_p_adjust_wlen(n)));
    mi_df_add(nodes,  "p_value",    dt_nums(p, N));
    mi_df_add(nodes,  "p_adjusted", dt_nums(q, N));
    mi_df_add(global, "p_value",    dt_nums(p + N, (size_t) G));
  }
  else if (!IS_NULL(groups)) mi_input_error("groups", NULL, "`groups` needs `counts`: the count table both networks were made from.");

  static const char *const ARI[] = { "value", "p_value", NULL }, *const ONE[] = { "mieco", NULL };
  mi_node *clusters = mi_df_new(n), *rand = dt_nums(ari, 2);
  mi_set(rand, "names", mi_words(ARI));
  mi_df_add(clusters, "feature",   mi_strings(fx, n));
  mi_df_add(clusters, "cluster_x", whole_node(cx, n));
  mi_df_add(clusters, "cluster_y", whole_node(y_cluster, n));
  mi_df_add(clusters, "hub_x",     flags_node(hx, n));
  mi_df_add(clusters, "hub_y",     flags_node(y_hub, n));
  mi_df_built(clusters);
  mi_node *out = mi_list(7, "nodes", nodes, "global", global, "jaccard", jac, "ari", rand, "clusters", clusters, "edges_x", mi_result_node(mi_node_get(x, "edges")),
                         "edges_y", mi_result_node(mi_node_get(y, "edges")));
  mi_set(out, "class",        mi_words(ONE));
  mi_set(out, "method",       mx ? mi_result_node(mx) : NULL);
  mi_set(out, "quantile",     arg_dbl(&f, "quantile"));
  mi_set(out, "permutations", mi_int(B));
  mi_set(out, "groups",       lev);
  finish(&f, out, "network_compare", "Comparison", mi_own_title(x), NULL);
  return out;
}

static const mi_arg_t ARGS_COMPARE[] = {
  MI_ARG("x"), MI_ARG("y"), MI_ARG_DBL("quantile", 0.75), MI_ARG_INT("permutations", 999), MI_ARG_NULL("counts"), MI_ARG_NULL("groups"), MI_ARG_NULL("data"), MI_ARG_LIST("assoc_args"),
  MI_ARG_LIST("network_args"), MI_ARG_STR("p_adjust", "BH"), MI_ARG_INT("seed", 0), MI_ARG_CPUS, MI_ARGS_END };

const mi_fn_t FNS_NETWORK[] = {
  { "assoc_network",               run_network,       ARGS_NETWORK },
  { "assoc_network_compare",       run_compare,       ARGS_COMPARE },
  { "assoc_network_diff",          run_diff,          ARGS_DIFF },
  { "assoc_network_random",        run_random,        ARGS_RANDOM },
  { "assoc_network_robustness",    run_robustness,    ARGS_ROBUSTNESS },
  { "assoc_network_vulnerability", run_vulnerability, ARGS_VULNERABILITY },
  { "assoc_cohesion",              run_cohesion,      ARGS_COHESION },
  { "assoc_rmt",                   run_rmt,           ARGS_RMT },
  { NULL, NULL, NULL }
};

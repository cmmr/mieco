// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The alpha diversity metrics by name, for mi_call(): each handler is its
// function of R/alpha_div.r or R/phylo_structure.r, line for line.

#include "call.h"
#include "frame.h"
#include "alpha_div.h"
#include "phylo_structure.h"


//======================================================
// .Call(C_alpha_div, ...), as src/r_alpha_div.c does it,
// for a function with a tree or without.
//======================================================
static mi_node *alpha_kernel (const mi_frame_t *f, int algorithm, double param) {
  
  init_n_ptrs(16);
  
  int            by_tip = f->tree_node != NULL;
  ecomatrix_t   *em  = by_tip ? mi_table_by_tip(&f->counts, f->margin, &f->tree)
                              : mi_table_matrix(&f->counts, f->margin);
  ecotree_t     *et  = by_tip ? mi_tree_nodes(&f->tree) : NULL;
  const mi_node *ids = mi_table_names(&f->counts, f->margin);
  
  mi_pool *pool = mi_result_pool();
  mi_node *v    = mi_node_new(pool, MI_T_DOUBLE, em->n_samples);
  if (ids) mi_node_set_attr(pool, v, "names", mi_result_node(ids));
  
  alpha_div(algorithm, em, f->norm, f->cpus, param, et, v->v.d);
  
  free_all();
  return v;
}


//======================================================
// phylo_observed() (R/phylo_structure.r): the mean
// distance between the features of each sample (stat 0),
// or to the nearest one (1).
//======================================================
static mi_node *phylo_observed (mi_frame_t *f, int stat, int weighted) {

  mi_tree_or_dm(f);
  mi_check_arg(f, "counts");
  mi_check_arg(f, "margin");
  mi_check_arg(f, "cpus");
  mi_assert_numeric_counts(f);
  mi_taxa_t taxa;
  mi_taxa_read(f, 0, &taxa);

  int            by_row = f->margin == 1;
  int            n   = by_row ? f->counts.n_rows : f->counts.n_cols;
  int            D   = by_row ? f->counts.n_cols : f->counts.n_rows;
  const mi_node *ids = mi_table_names(&f->counts, f->margin);

  mi_pool *pool = mi_result_pool();
  mi_node *v    = mi_node_new(pool, MI_T_DOUBLE, (size_t) n);
  if (ids) mi_node_set_attr(pool, v, "names", mi_result_node(ids));

  // One feature has no distance to another.
  if (D < 2) {
    for (int i = 0; i < n; i++) v->v.d[i] = MI_NA_REAL;
    return v;
  }

  ps_table_t tab;
  init_n_ptrs(20);
  phylo_structure_table(mi_table_matrix(&f->counts, f->margin), D, &tab);
  free_all();

  // (Of the null models, which observed values have none of.)
  double *none = (double *) mi_alloc((size_t) n, 3 * sizeof(double));
  int    *zero = (int *)    mi_alloc((size_t) n, 2 * sizeof(int));
  phylo_structure(
    &tab, NULL, taxa.epar, taxa.echd, taxa.elen, taxa.dm, D, stat, weighted, PS_NONE, 0, 0, 0, f->cpus,
    zero, v->v.d, none, none + n, none + 2 * (size_t) n, zero + n );
  return v;
}


//======================================================
// alpha_values_result() (R/alpha_values.r). `order`, or
// NULL, is added to the title.
//======================================================
static mi_node *alpha_values_result (const mi_frame_t *f, mi_node *v, const char *id, const char *order) {
  
  static const char *const KIND[] = { "alpha", NULL };
  static const char *const BASE[] = { NULL };
  
  const char *title = mi_metric_name(id);
  if (order) title = mi_text("%s (%s)", title, order);
  
  mi_pool *pool = mi_result_pool();
  mi_node_set_attr(pool, v, "method", mi_node_string(pool, id));
  mi_new_mieco(f, v, KIND, title, NULL, BASE);
  return v;
}

static const char *q_order (const mi_frame_t *f) {
  return mi_text("q = %s", mi_format(f->q));
}

// Only when it is not the default (R's all.equal()).
static const char *theta_order (const mi_frame_t *f) {
  double diff = fabs(f->theta - 0.5);
  if (f->theta > 1.5e-8) diff /= f->theta;
  return diff > 1.490116119384765625e-8 ? mi_text("theta = %s", mi_format(f->theta)) : NULL;
}


//======================================================
// The functions' arguments.
//======================================================
static const mi_arg_t ARGS_ALPHA[] = {
  MI_ARG("counts"), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_ACE[] = {
  MI_ARG("counts"), MI_ARG_INT("cutoff", 10), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_CHAO1[] = {
  MI_ARG("counts"), MI_ARG_LGL("bias_corrected", 1), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_FISHER[] = {
  MI_ARG("counts"), MI_ARG_INT("digits", 3), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_Q[] = {
  MI_ARG("counts"), MI_ARG_DBL("q", 2), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_TREE[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_TREE_Q[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MI_ARG_DBL("q", 2), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_TREE_THETA[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MI_ARG_DBL("theta", 0.5), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };

static const mi_arg_t ARGS_TAXA[] = {
  MI_ARG("counts"), MI_ARG_NULL("tree"), MI_ARG_NULL("taxa_dm"), MI_ARG_INT("margin", 1), MI_ARG_CPUS, MI_ARGS_END };


//======================================================
// The functions.
//======================================================
static mi_node *run_ace (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "ace", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_assert_integer_counts(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_ACE, f.cutoff), "ace", NULL);
}

static mi_node *run_berger (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "berger", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_BERGER, 0), "berger", NULL);
}

static mi_node *run_brillouin (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "brillouin", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_assert_integer_counts(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_BRILLOUIN, 0), "brillouin", NULL);
}

static mi_node *run_chao1 (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "chao1", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_assert_integer_counts(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_CHAO1, f.bias_corrected), "chao1", NULL);
}

static mi_node *run_fisher (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "fisher", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_assert_integer_counts(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_FISHER, f.digits), "fisher", NULL);
}

static mi_node *run_inv_simpson (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "inv_simpson", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_INV_SIMPSON, 0), "inv_simpson", NULL);
}

static mi_node *run_margalef (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "margalef", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_assert_integer_counts(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_MARGALEF, 0), "margalef", NULL);
}

static mi_node *run_mcintosh (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "mcintosh", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_assert_integer_counts(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_MCINTOSH, 0), "mcintosh", NULL);
}

static mi_node *run_menhinick (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "menhinick", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_assert_integer_counts(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_MENHINICK, 0), "menhinick", NULL);
}

static mi_node *run_observed (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "observed", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_OBSERVED, 0), "observed", NULL);
}

static mi_node *run_shannon (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "shannon", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_SHANNON, 0), "shannon", NULL);
}

static mi_node *run_simpson (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "simpson", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_SIMPSON, 0), "simpson", NULL);
}

static mi_node *run_squares (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "squares", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_assert_integer_counts(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_SQUARES, 0), "squares", NULL);
}

static mi_node *run_dominance (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "dominance", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_DOMINANCE, 0), "dominance", NULL);
}

static mi_node *run_gini (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "gini", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_GINI, 0), "gini", NULL);
}

static mi_node *run_goods_coverage (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "goods_coverage", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_assert_integer_counts(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_GOODS, 0), "goods_coverage", NULL);
}

static mi_node *run_heip (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "heip", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_HEIP, 0), "heip", NULL);
}

static mi_node *run_hill (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "hill", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_HILL, f.q), "hill", q_order(&f));
}

static mi_node *run_mcintosh_evenness (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "mcintosh_evenness", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_assert_integer_counts(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_MCINTOSH_E, 0), "mcintosh_evenness", NULL);
}

static mi_node *run_pielou (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "pielou", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_PIELOU, 0), "pielou", NULL);
}

static mi_node *run_renyi (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "renyi", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_RENYI, f.q), "renyi", q_order(&f));
}

static mi_node *run_simpson_evenness (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "simpson_evenness", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_SIMPSON_E, 0), "simpson_evenness", NULL);
}

static mi_node *run_strong (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "strong", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_STRONG, 0), "strong", NULL);
}

static mi_node *run_tsallis (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "tsallis", args);
  mi_frame_norm(&f, NORM_PERCENT);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_TSALLIS, f.q), "tsallis", q_order(&f));
}

static mi_node *run_faith (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "faith", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_warn_unrooted(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_FAITH, 0), "faith", NULL);
}

static mi_node *run_hill_phylo (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "hill_phylo", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_warn_unrooted(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_HILL_PHYLO, f.q), "hill_phylo", q_order(&f));
}

static mi_node *run_shannon_phylo (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "shannon_phylo", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  mi_warn_unrooted(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_SHANNON_PHYLO, 0), "shannon_phylo", NULL);
}

static mi_node *run_bwpd (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "bwpd", args);
  mi_frame_norm(&f, NORM_NONE);
  mi_validate_args(&f);
  return alpha_values_result(&f, alpha_kernel(&f, ADIV_BWPD, f.theta), "bwpd", theta_order(&f));
}

static mi_node *run_mpd (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "mpd", args);
  return alpha_values_result(&f, phylo_observed(&f, 0, 0), "mpd", NULL);
}

static mi_node *run_weighted_mpd (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "weighted_mpd", args);
  return alpha_values_result(&f, phylo_observed(&f, 0, 1), "weighted_mpd", NULL);
}

static mi_node *run_mntd (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "mntd", args);
  return alpha_values_result(&f, phylo_observed(&f, 1, 0), "mntd", NULL);
}

static mi_node *run_weighted_mntd (const mi_node *args) {
  mi_frame_t f;
  mi_frame_begin(&f, "weighted_mntd", args);
  return alpha_values_result(&f, phylo_observed(&f, 1, 1), "weighted_mntd", NULL);
}

const mi_fn_t FNS_ALPHA[] = {
  { "ace",               run_ace,               ARGS_ACE },
  { "berger",            run_berger,            ARGS_ALPHA },
  { "brillouin",         run_brillouin,         ARGS_ALPHA },
  { "chao1",             run_chao1,             ARGS_CHAO1 },
  { "fisher",            run_fisher,            ARGS_FISHER },
  { "inv_simpson",       run_inv_simpson,       ARGS_ALPHA },
  { "margalef",          run_margalef,          ARGS_ALPHA },
  { "mcintosh",          run_mcintosh,          ARGS_ALPHA },
  { "menhinick",         run_menhinick,         ARGS_ALPHA },
  { "observed",          run_observed,          ARGS_ALPHA },
  { "shannon",           run_shannon,           ARGS_ALPHA },
  { "simpson",           run_simpson,           ARGS_ALPHA },
  { "squares",           run_squares,           ARGS_ALPHA },
  { "dominance",         run_dominance,         ARGS_ALPHA },
  { "gini",              run_gini,              ARGS_ALPHA },
  { "goods_coverage",    run_goods_coverage,    ARGS_ALPHA },
  { "heip",              run_heip,              ARGS_ALPHA },
  { "hill",              run_hill,              ARGS_Q },
  { "mcintosh_evenness", run_mcintosh_evenness, ARGS_ALPHA },
  { "pielou",            run_pielou,            ARGS_ALPHA },
  { "renyi",             run_renyi,             ARGS_Q },
  { "simpson_evenness",  run_simpson_evenness,  ARGS_ALPHA },
  { "strong",            run_strong,            ARGS_ALPHA },
  { "tsallis",           run_tsallis,           ARGS_Q },
  { "faith",             run_faith,             ARGS_TREE },
  { "hill_phylo",        run_hill_phylo,        ARGS_TREE_Q },
  { "shannon_phylo",     run_shannon_phylo,     ARGS_TREE },
  { "bwpd",              run_bwpd,              ARGS_TREE_THETA },
  { "mpd",               run_mpd,               ARGS_TAXA },
  { "weighted_mpd",      run_weighted_mpd,      ARGS_TAXA },
  { "mntd",              run_mntd,              ARGS_TAXA },
  { "weighted_mntd",     run_weighted_mntd,     ARGS_TAXA },
  { NULL, NULL, NULL }
};

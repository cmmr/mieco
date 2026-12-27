// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The plots of differential abundance (figure.h, plot.h): volcano, effect and MA
// plots, ranks (of an ordination's loadings too), dispersions, and voom's trend.
// Ported from mieco's own R code (da_plot(), R/plot_da.r; draw_volcano(),
// plot_da_scatter(), R/plot_tables.r; R/plot_rank.r; the plot_mieco_<kind>() of the
// methods' files), whose functions are named here.

#include "plot.h"
#include "dist.h"
#include "assoc.h"
#include "stats.h"

const char *pl_da_method (const char *id) {   // da_method_name()
  for (const mi_registry_t *m = MI_METHODS; id && m->id; m++) if (strcmp(m->div, "DA_TESTS") == 0 && strcmp(m->id, id) == 0) return m->name;
  return id ? id : "";
}


//======================================================
// One effect per feature, and what a plot says of it.
//======================================================
typedef struct {
  int          n;
  double      *est, *p, *sd, *mean;
  int         *reject, *robust, *tested;   // 1, 0, or -1: missing; NULL: the method has none.
  const char **feature;
  const char  *what, *est_lab, *sd_lab, *mean_lab, *extra;
  double      *lo, *hi;                   // Of a forest: each feature's interval,
  const char  *bars;                       // and what it is.
  int          part;                       // Of maaslin3()'s `what`: how long its ", abundance" is.
} da_t;

static int near_e (double b) { return fabs(b - exp(1)) < 1e-12; }

const char *pl_lfc_label (const mi_node *x) {
  double b = pl_number(x, "log_base");
  if (!mi_isfinite(b) || b <= 0 || b == 1 || near_e(b)) return "Log fold change";
  if (b == 2 || b == 10) return mi_text("Log%g fold change", b);
  return mi_text("Log fold change (base %g)", b);
}

static const char *norm_of (const mi_node *x) { const char *s = pl_text(x, "norm"); return s ? s : "none"; }
static const char *units (const mi_node *x) {   // da_norm_units()
  return near_e(pl_number(x, "log_base")) ? mi_text("%s, natural log", norm_of(x)) : norm_of(x);
}
static const char *effect_label (const mi_node *x, const char *what) {   // da_effect_label()
  const char *norm = norm_of(x);
  if (mi_isfinite(pl_number(x, "log_base"))) return mi_text("%s (%c%s, %s)", pl_lfc_label(x), what[0] - 'A' + 'a', what + 1, norm);
  return strcmp(norm, "none") == 0 ? what : mi_text("%s (%s)", what, norm);
}

static const char *two_groups (const mi_node *x, int bare) {   // da_plot_contrast()
  const mi_node *ct = pl_attr(x, "contrast"), *n = pl_attr(x, "n");
  if (!ct || ct->n != 2 || ct->type != MI_T_STRING) return NULL;
  const char *ref = ct->v.s[1] ? ct->v.s[1] : "all others";
  if (bare) return mi_text("%s vs %s", ct->v.s[0], ref);
  return !n || n->n != 2 ? NULL : mi_text("%s (n = %d) vs %s (n = %d)", ct->v.s[0], mi_int_of(n, 0), ref, mi_int_of(n, 1));
}

// da_rank_covariate(): the coefficient to draw: the user's, or else ANCOM-BC's
// first but the intercept, or for the others the first of the term of interest
// (da_term_covariate()).
const char *pl_covariate (const mi_node *x, const mi_node *given) {
  const mi_node *col = pl_column(x, "covariate");
  const char   **covs = NULL, *method = pl_text(x, "method"), *dflt = NULL;
  int            n    = col ? pl_unique(mi_labels(col), (int) col->n, &covs) : 0;
  if (given) {
    const char *s = given->type == MI_T_STRING && given->n == 1 ? given->v.s[0] : NULL;
    if (pl_find(covs, n, s) < 0) mi_input_error("covariate", NULL, "`covariate` must be one of %s.", mi_name_list(covs, n));
    return s;
  }
  if (!pl_among(method, "ancombc ancombc2")) {
    const mi_node *des = pl_attr(x, "design"), *asg = des ? pl_attr(des, "assign") : NULL, *term = des ? pl_attr(des, "term.labels") : NULL;
    const char    *g = pl_text(x, "term"), *const *cols = pl_columns(des);
    for (size_t t = 0; g && asg && cols && term && term->type == MI_T_STRING && t < term->n && !dflt; t++) {
      if (strcmp(term->v.s[t], g) != 0 && strcmp(term->v.s[t], mi_name_code(g)) != 0) continue;
      for (size_t j = 0; j < asg->n && !dflt; j++) if (mi_int_of(asg, j) == (int) t + 1 && pl_find(covs, n, cols[j]) >= 0) dflt = cols[j];
    }
  }
  for (int k = 0; k < n && !dflt; k++) if (strcmp(covs[k], "(Intercept)") != 0) dflt = covs[k];
  return dflt ? dflt : n ? covs[0] : NULL;
}

const char *pl_split_covariate (const mi_node *x, const pl_split_t *s, const mi_node *args, const char **skip) {
  (void) x;
  const mi_node *given = pl_given(args, "covariate");
  const char    *cov   = given && given->type == MI_T_STRING && given->n == 1 ? given->v.s[0] : NULL, **own = pl_words(s->n);
  mi_names_t     all   = { NULL, 0, 0 };
  int            m     = 0, most = 0, known = 0;
  for (int l = 0; l < s->n; l++) {
    const mi_node *fit = pl_split_own(s, l), *col = fit ? pl_column(fit, "covariate") : NULL;
    if (!col) continue;
    const char **u;
    int          k = pl_unique(mi_labels(col), (int) col->n, &u);
    for (int j = 0; j < k; j++) mi_names_add(&all, u[j]);
    if (!given) own[m++] = pl_covariate(fit, NULL);
  }
  for (int j = 0; j < m; j++) {   // The one that most levels have; of the same, the first.
    int count = 0, before = 0;
    for (int i = 0; i < j; i++) before |= strcmp(own[i], own[j]) == 0;
    for (int l = 0; l < s->n && !before; l++) {
      const mi_node *fit = pl_split_own(s, l), *col = fit ? pl_column(fit, "covariate") : NULL;
      count += col && pl_find(mi_labels(col), (int) col->n, own[j]) >= 0;
    }
    if (count > most) { most = count; cov = own[j]; }
  }
  known = cov && mi_names_find(&all, cov) >= 0;
  if (!known) mi_input_error("covariate", NULL, "`covariate` must be one of %s.", mi_name_list(all.s, all.n));
  for (int l = 0; l < s->n; l++) {
    const mi_node *fit = pl_split_own(s, l), *col = fit ? pl_column(fit, "covariate") : NULL;
    skip[l] = fit && !(col && pl_find(mi_labels(col), (int) col->n, cov) >= 0) ? mi_text("No coefficient \"%s\" in this level.", pl_term(cov)) : NULL;
  }
  return cov;
}

static void need_two_levels (const mi_node *x, const char *cov) {   // da_plot_binary()
  const mi_node     *des = pl_attr(x, "design");
  const char *const *cols = pl_columns(des);
  pl_matrix_t        m;
  int                j = cols && pl_matrix(des, &m) ? pl_find(cols, m.p, cov) : -1, ok = j >= 0, ones = 0;
  for (int i = 0; ok && i < m.n; i++) { double v = m.x[i + (size_t) j * m.n]; ok = v == 0 || v == 1; ones += v == 1; }
  if (!ok || !ones || ones == m.n)
    mi_input_error("type", NULL, "`type = \"effect\"` needs a two-level comparison (a design column of 0s and 1s), and `%s` isn't one; use \"ma\" or \"forest\".", cov);
}

static void need (const mi_node *x, const char *type, const char *of, const char *name, int column) {   // da_plot_need()
  if (strcmp(type, of) != 0 || (column ? pl_column(x, name) != NULL : pl_attr(x, name) != NULL)) return;
  mi_input_error(NULL, NULL, "This result has no `%s` %s, which `type = \"%s\"` plots: fit it again with this version of mieco.", name, column ? "column" : "attribute", type);
}

static double *per_feature (const mi_node *x, const char *name, int n) {   // An attribute with a value per feature.
  const mi_node *a = pl_attr(x, name);
  return a && mi_is_numeric(a) && (int) a->n == n ? (double *) mi_doubles(a) : NULL;
}

// da_plot_ftests(): da_lm()'s tests of whole terms, whose statistic has no
// direction.
static void read_terms (const mi_node *x, const pl_ctx_t *k, da_t *d) {
  const mi_node *col = pl_column(x, "term"), *given = pl_given(k->args, "covariate");
  int           *at  = NULL, n = pl_height(x);
  d->what = "the whole model";
  if (strcmp(k->type, "volcano") != 0 && strcmp(k->type, "ma") != 0)
    mi_input_error(NULL, NULL, "%s needs coefficients, with a direction: this da_lm() result has %s (`by = '%s'`). Fit it again with `by = 'onedf'`.",
                   mi_text("`type = \"%s\"`", k->type), pl_column(x, "f") ? "F-tests" : "tests of whole terms", pl_text(x, "by"));
  if (!col) { if (given) mi_input_error("covariate", NULL, "`covariate` names a term, and `by = 'overall'` tests none."); }
  else {
    const char **terms, *cov;
    int          m = pl_unique(mi_labels(col), n, &terms);
    if (!given) {
      const char *g = pl_text(x, "term");
      cov = g && pl_find(terms, m, mi_name_code(g)) >= 0 ? mi_name_code(g) : terms[0];
    }
    else {
      cov = given->type == MI_T_STRING && given->n == 1 ? given->v.s[0] : NULL;
      if (cov && pl_find(terms, m, cov) < 0) cov = mi_name_code(cov);
      if (pl_find(terms, m, cov) < 0) mi_input_error("covariate", NULL, "For F-tests, `covariate` must name a term: one of %s.", mi_name_list(terms, m));
    }
    n       = pl_rows(x, "term", cov, &at);
    d->what = cov;
  }
  const char *st = pl_column(x, "lrt") ? "lrt" : pl_column(x, "chisq") ? "chisq" : "f";
  d->n        = n;
  d->est      = pl_numbers(x, st, at, n);
  d->p        = pl_maybe(x, "p_adjusted", at, n);
  d->reject   = pl_column(x, "reject") ? pl_flags(x, "reject", at, n) : NULL;
  d->feature  = pl_strings(x, "feature", at, n);
  d->mean     = per_feature(x, "mean", n);
  d->est_lab  = st[0] == 'l' ? "Likelihood ratio statistic" : st[0] == 'c' ? "Wald chi-square statistic" : "F statistic";
  d->mean_lab = mi_text("Mean abundance (%s)", units(x));
}

// The features' intervals: those of the result, or by its standard errors and the
// distribution of its p-values.
static void read_intervals (const mi_node *x, const pl_ctx_t *k, da_t *d, const int *at, const char *model) {
  const char *kind = k->kind, *se = "se", *how = "unadjusted %s confidence intervals", *lev;
  int         n = d->n, own = pl_among(kind, "da_ttest da_lm dirmult_ttest limma limma_voom rademu");
  if (pl_given(k->args, "numerator") || pl_given(k->args, "denominator")) mi_input_error("numerator", NULL, "`numerator` and `denominator` are for `type = \"rank\"`.");
  if (own) {
    d->lo = pl_numbers(x, "ci_lower", at, n);
    d->hi = pl_numbers(x, "ci_upper", at, n);
    lev   = pl_pct(pl_number(x, "conf_level"));
    d->bars = mi_text(strcmp(kind, "dirmult_ttest") == 0 ? "envelope of the draws' %s intervals" : strcmp(kind, "rademu") == 0 ? "robust Wald %s confidence intervals" : "%s confidence intervals", lev);
    if (strcmp(kind, "rademu") == 0) {   // Untested, the features with the clearest estimates come first.
      int any = 0;
      for (int i = 0; i < n; i++) any |= d->tested[i] == 1;
      if (!any) {
        double *s = pl_numbers(x, "se", at, n), *p = pl_doubles((size_t) n);
        for (int i = 0; i < n; i++) p[i] = -fabs(d->est[i] / s[i]);
        d->p     = p;
        d->extra = "features with the largest estimates for their standard errors";
      }
    }
    return;
  }
  double        conf = pl_conf_arg(k->args, 0.95), *df = NULL, one = INFINITY;
  const mi_node *all = NULL;
  lev = pl_pct(conf);
  if (strcmp(kind, "deseq2") == 0) {
    int shr = pl_flag_arg(k->args, "shrunk", 1) && pl_column(x, "log2_fc_shrunk");
    se  = shr ? "lfc_se_shrunk" : "lfc_se";
    how = shr ? "%s posterior intervals" : "%s Wald confidence intervals";
  }
  else if (strcmp(kind, "corncob") == 0) { se = model[0] == 'a' ? "se" : "phi_se"; how = "Wald %s confidence intervals"; }
  else if (strcmp(kind, "maaslin3") == 0) {
    se = model[0] == 'a' ? "se_abundance" : "se_prevalence";
    if (model[0] == 'a') df = pl_numbers(x, "dof_abundance", at, n);
  }
  else if (strcmp(kind, "metagenomeseq") == 0)     how = "%s normal confidence intervals";
  else if (strcmp(kind, "metagenomeseq_zig") == 0) { df = pl_numbers(x, "df_total", at, n); how = "%s moderated t intervals"; }
  else if (strcmp(kind, "ancombc") == 0)           { all = pl_attr(x, "dof"); how = "unadjusted %s Wald intervals"; }
  else if (strcmp(kind, "fastancom") == 0)         all = pl_attr(x, "dof");
  else { df = pl_numbers(x, "dof", at, n); if (strcmp(kind, "dirmult_lm") == 0) how = "approximate %s confidence intervals"; }
  if (all && mi_is_numeric(all) && all->n) { if (all->n == 1) one = mi_doubles(all)[0]; else df = per_feature(x, "dof", n); }
  double *s = pl_numbers(x, se, at, n);
  d->lo = pl_doubles(2 * (size_t) n);
  d->hi = d->lo + n;
  for (int i = 0; i < n; i++) {
    double v = df ? df[i] : one, q = mi_isnan(v) || v <= 0 ? NAN : v == INFINITY ? mi_qnorm((1 + conf) / 2, 0, 1, 1, 0) : mi_qt((1 + conf) / 2, v, 1, 0);
    d->lo[i] = d->est[i] - q * s[i];
    d->hi[i] = d->est[i] + q * s[i];
  }
  d->bars = mi_text(how, lev);
}

// What plot_mieco_<kind>() gives da_plot(), by method.
static void read_da (const mi_node *x, const pl_ctx_t *k, da_t *d) {

  const char *kind = k->kind, *est = "log2_fc", *p = "p_adjusted", *reject = "reject", *type = k->type;
  int        *at   = NULL, n = pl_height(x), by_model = !pl_among(kind, "da_ttest da_wilcoxon dirmult_ttest metagenomeseq da_table");
  memset(d, 0, sizeof(*d));

  if (pl_among(kind, "da_ttest da_wilcoxon")) {
    if (strcmp(kind, "da_ttest") == 0) need(x, type, "effect", "pooled_sd", 1);
    need(x, type, "ma", "mean", 1);
  }
  if (strcmp(kind, "dirmult_ttest") == 0) { need(x, type, "effect", "pooled_sd", 1); need(x, type, "ma", "mean", 1); }
  if (pl_among(kind, "da_lm ancombc")) { need(x, type, "effect", "resid_sd", 0); need(x, type, "ma", "mean", 0); }
  if (strcmp(kind, "da_lm") == 0) {
    const char *by = pl_text(x, "by"), *method = pl_text(x, "method");
    if (method && strcmp(method, "da_lm") == 0 && by && strcmp(by, "onedf") != 0) { read_terms(x, k, d); return; }
  }
  if (strcmp(kind, "deseq2") == 0) (void) pl_flag_arg(k->args, "shrunk", 1);
  if (pl_among(kind, "linda dirmult_lm corncob maaslin2 maaslin3 deseq2 fastancom ancombc metagenomeseq metagenomeseq_zig")) (void) pl_conf_arg(k->args, 0.95);

  const char *cov = NULL, *model = NULL;
  if (strcmp(kind, "corncob") == 0) {
    model = pl_choice_arg(k->args, "model", "abundance variability", "abundance");
    if (model[0] == 'v' && !pl_true(x, "variability"))
      mi_input_error("model", NULL, "This result has no tests of variability to plot, only of abundance: run corncob again with `variability` turned on.");
  }
  if (strcmp(kind, "maaslin3") == 0) model = pl_choice_arg(k->args, "model", "abundance prevalence", "abundance");

  if (strcmp(kind, "da_table") == 0) {
    const mi_node *col = pl_column(x, "covariate"), *given = pl_given(k->args, "covariate");
    const char   **covs = NULL;
    int            m = col ? pl_unique(mi_labels(col), n, &covs) : 0;
    if (m) {
      cov = !given ? covs[0] : given->type == MI_T_STRING && given->n == 1 ? given->v.s[0] : NULL;
      if (pl_find(covs, m, cov) < 0) mi_input_error("covariate", NULL, "`covariate` must be one of %s.", mi_name_list(covs, m));
      n = pl_rows(x, "covariate", cov, &at);
    }
    else if (given) mi_input_error("covariate", NULL, "`covariate` is for a table with a `covariate` column.");
    est     = "effect";
    d->what = cov;
  }
  else if (by_model) {
    const mi_node *given = k->covariate ? mi_string(k->covariate) : pl_given(k->args, "covariate");
    if (strcmp(kind, "fastancom") == 0 && !given) {
      const char *g = pl_text(x, "term");
      if (g && pl_rows(x, "covariate", g, &at)) given = mi_string(g);
    }
    if (strcmp(kind, "rademu") == 0 && !given) {   // Those that were tested, if not the term of interest's.
      const char **all = pl_strings(x, "covariate", NULL, n), **f = pl_strings(x, "feature", NULL, n);
      double      *stat = pl_numbers(x, "statistic", NULL, n);
      const mi_node *conv = pl_attr(x, "converged");
      const char *const *cc = pl_columns(conv), *first = NULL;
      const char *own = pl_covariate(x, NULL);
      pl_matrix_t m = { 0, 0, NULL, NULL };
      int         own_tested = 0;
      const mi_node *dim = conv ? mi_node_attr(conv, "dim") : NULL, *dn = conv ? mi_node_attr(conv, "dimnames") : NULL;
      if (dim && dn && dn->n == 2 && dn->v.list[0]->type == MI_T_STRING) { m.n = mi_int_of(dim, 0); m.p = mi_int_of(dim, 1); m.rows = dn->v.list[0]->v.s; }
      for (int i = 0; i < n; i++) {
        int r = m.rows ? pl_find(m.rows, m.n, f[i]) : -1, c = cc ? pl_find(cc, m.p, all[i]) : -1;
        int yes = !mi_isnan(stat[i]) || (r >= 0 && c >= 0 && !mi_is_missing(conv, (size_t) r + (size_t) c * (size_t) m.n));
        if (!yes) continue;
        if (!first) first = all[i];
        own_tested |= own && strcmp(all[i], own) == 0;
      }
      if (first && !own_tested) given = mi_string(first);
    }
    cov     = pl_covariate(x, given);
    n       = pl_rows(x, "covariate", cov, &at);
    d->what = cov;
    if (strcmp(type, "effect") == 0) need_two_levels(x, cov);
  }
  else if (strcmp(kind, "metagenomeseq") != 0) d->what = two_groups(x, 0);

  // The effect's column, and the axis titles.
  d->est_lab = pl_lfc_label(x);
  if (strcmp(kind, "da_ttest") == 0) {
    est         = "diff";
    d->est_lab  = effect_label(x, "Difference in means");
    d->sd_lab   = mi_text("Pooled within-group standard deviation (%s)", units(x));
    d->mean_lab = mi_text("Mean abundance (%s)", units(x));
  }
  else if (strcmp(kind, "da_wilcoxon") == 0) {
    est         = "median_diff";
    d->est_lab  = effect_label(x, "Difference in medians");
    d->mean_lab = mi_text("Mean abundance (%s)", units(x));
  }
  else if (strcmp(kind, "dirmult_ttest") == 0) {
    d->sd_lab   = "Pooled within-group standard deviation (log2)";
    d->mean_lab = "Mean clr abundance (log2)";
  }
  else if (strcmp(kind, "da_lm") == 0) {
    est         = "estimate";
    d->est_lab  = effect_label(x, "Coefficient");
    d->sd_lab   = mi_text("Residual standard deviation (%s)", units(x));
    d->mean_lab = mi_text("Mean abundance (%s)", units(x));
  }
  else if (pl_among(kind, "linda dirmult_lm")) {
    if (kind[0] == 'd') {
      const char *sm = pl_text(x, "scale_model");
      est      = "estimate";
      d->extra = !sm ? NULL : strcmp(sm, "load") == 0 ? "scale model: measured load" : mi_text("scale model: %s, scale_sd = %s", sm, mi_format(pl_number(x, "scale_sd")));
    }
    d->sd_lab   = "Residual standard deviation (log2)";
    d->mean_lab = "Mean abundance (clr, log2)";
  }
  else if (strcmp(kind, "ancombc") == 0) {
    int v2 = pl_attr(x, "dof") != NULL;
    est         = "log_fc";
    d->robust   = pl_column(x, "reject_robust") ? pl_flags(x, "reject_robust", at, n) : NULL;
    d->sd_lab   = "Residual standard deviation (natural log)";
    d->mean_lab = mi_text("Mean abundance (%s, natural log)", v2 && pl_number(x, "pseudocount") == 0 ? "rclr" : "clr");
  }
  else if (strcmp(kind, "deseq2") == 0) {
    int shr = pl_flag_arg(k->args, "shrunk", 1) && pl_column(x, "log2_fc_shrunk");
    if (shr) { est = "log2_fc_shrunk"; d->est_lab = "Log2 fold change (shrunk)"; }
    d->mean_lab = "Mean of normalized counts (log2)";
  }
  else if (pl_among(kind, "edger edger_lrt edger_exact")) d->mean_lab = "Average log2 counts per million";
  else if (strcmp(kind, "limma_voom") == 0) d->mean_lab = "Average log2 counts per million";
  else if (strcmp(kind, "limma") == 0) {
    est         = "estimate";
    d->est_lab  = effect_label(x, "Coefficient");
    d->mean_lab = mi_text("Mean abundance (%s)", units(x));
  }
  else if (strcmp(kind, "metagenomeseq") == 0) {
    est         = "log_fc";
    d->mean_lab = "Mean log normalized abundance (positive values)";
  }
  else if (strcmp(kind, "metagenomeseq_zig") == 0) d->mean_lab = "Mean log2(count + 1)";
  else if (strcmp(kind, "fastancom") == 0) {
    d->mean_lab = "Mean abundance (log2)";
    double *v = pl_numbers(x, est, at, n);
    int     any = 0;
    for (int i = 0; v && i < n; i++) any |= mi_isfinite(v[i]);
    if (!any) mi_input_error("covariate", NULL, "`covariate = \"%s\"` is a global test, with no log2 fold changes: use plot_dotchart(), or a pairwise comparison.", cov);
  }
  else if (strcmp(kind, "corncob") == 0) {
    int ab = model[0] == 'a';
    est         = ab ? "estimate" : "phi_estimate";
    p           = ab ? "p_adjusted" : "phi_p_adjusted";
    reject      = ab ? "reject" : "phi_reject";
    d->est_lab  = ab ? "Log odds ratio (abundance)" : "Log odds ratio (over-dispersion)";
    d->mean_lab = "Mean relative abundance (log10)";
    if (!ab) d->what = mi_text("%s, variability", cov);
  }
  else if (strcmp(kind, "maaslin2") == 0) {
    double      b  = pl_number(x, "log_base");
    const char *tr = pl_text(x, "transform");
    est         = "coef";
    d->est_lab  = b == 2 ? "Coefficient (log2)" : tr && strcmp(tr, "logit") == 0 ? "Coefficient (logit)" : near_e(b) ? "Coefficient (natural log)"
      : tr && strcmp(tr, "ast") == 0 ? "Coefficient (arcsine square root)" : "Coefficient";
    d->mean_lab = "Mean abundance (transformed)";
  }
  else if (strcmp(kind, "maaslin3") == 0) {
    double b  = pl_number(x, "log_base");
    int    ab = model[0] == 'a', one = 1;
    est         = ab ? "coef_abundance" : "coef_prevalence";
    p           = ab ? "q_abundance" : "q_prevalence";
    reject      = ab ? "reject_abundance" : "reject_prevalence";
    d->est_lab  = !ab ? "Log odds ratio (prevalence)" : b == 2 ? "Coefficient (abundance, log2)" : near_e(b) ? "Coefficient (abundance, natural log)" : "Coefficient (abundance)";
    d->mean_lab = "Mean abundance where present (transformed)";
    d->what     = mi_text("%s, %s", cov, model);
    d->part     = (int) strlen(model) + 2;
    double *nul = pl_maybe(x, ab ? "null_abundance" : "null_prevalence", at, n), v = NAN;
    for (int i = 0; nul && i < n; i++) if (!mi_isnan(nul[i])) { if (mi_isnan(v)) v = nul[i]; else one &= nul[i] == v; }
    if (!mi_isnan(v) && one && v != 0) d->extra = k->one ? "tested against the median of each level" : mi_text("tested against the median, %.3g", v);
  }
  else if (strcmp(kind, "rademu") == 0) {
    est         = "estimate";
    d->est_lab  = "Log fold difference (natural log), relative to the typical feature";
    d->mean_lab = "Mean relative abundance (log10)";
  }
  else if (strcmp(kind, "da_table") == 0) {
    const char *nm = pl_text(x, "effect_name");
    if (!mi_isfinite(pl_number(x, "log_base"))) d->est_lab = nm ? mi_text("Effect (%s)", nm) : "Effect";
  }

  d->n       = n;
  d->est     = pl_numbers(x, est, at, n);
  d->p       = pl_maybe(x, p, at, n);
  d->reject  = pl_column(x, reject) ? pl_flags(x, reject, at, n) : NULL;
  d->feature = pl_strings(x, "feature", at, n);
  if (pl_among(kind, "edger edger_lrt edger_exact")) d->mean = pl_maybe(x, "log_cpm", at, n);
  else if (pl_among(kind, "da_ttest da_wilcoxon dirmult_ttest")) { d->mean = pl_maybe(x, "mean", at, n); d->sd = pl_maybe(x, "pooled_sd", at, n); }
  else { d->mean = per_feature(x, "mean", n); d->sd = per_feature(x, "resid_sd", n); }

  if (strcmp(kind, "da_table") == 0) {
    int any = 0;
    for (int i = 0; d->est && i < n; i++) any |= mi_isfinite(d->est[i]);
    if (!any) mi_input_error("x", NULL, "`x` has no finite `effect` to plot.");
  }
  if (strcmp(kind, "rademu") == 0) {   // rademu_was_tested()
    const mi_node     *conv = pl_attr(x, "converged"), *dim = conv ? mi_node_attr(conv, "dim") : NULL, *dn = conv ? mi_node_attr(conv, "dimnames") : NULL;
    const char *const *cc = pl_columns(conv);
    double            *stat = pl_numbers(x, "statistic", at, n);
    int                nr = dim ? mi_int_of(dim, 0) : 0, c = cc ? pl_find(cc, mi_int_of(dim, 1), cov) : -1, any = 0;
    d->tested = (int *) mi_alloc((size_t) n + 1, sizeof(int));
    for (int i = 0; i < n; i++) {
      int r = c >= 0 && dn->v.list[0]->type == MI_T_STRING ? pl_find(dn->v.list[0]->v.s, nr, d->feature[i]) : -1;
      d->tested[i] = !mi_isnan(stat[i]) || (r >= 0 && !mi_is_missing(conv, (size_t) r + (size_t) c * (size_t) nr));
      any |= d->tested[i];
    }
    if (!any && strcmp(type, "volcano") == 0) {
      const char **all = pl_strings(x, "covariate", NULL, pl_height(x)), **f = pl_strings(x, "feature", NULL, pl_height(x)), **said = pl_words(pl_height(x)), **u;
      double      *s2  = pl_numbers(x, "statistic", NULL, pl_height(x));
      int          m   = 0;
      for (int i = 0; i < pl_height(x); i++) {
        int r = dn && dn->v.list[0]->type == MI_T_STRING ? pl_find(dn->v.list[0]->v.s, nr, f[i]) : -1, j = cc ? pl_find(cc, mi_int_of(dim, 1), all[i]) : -1;
        if (!mi_isnan(s2[i]) || (r >= 0 && j >= 0 && !mi_is_missing(conv, (size_t) r + (size_t) j * (size_t) nr))) said[m++] = all[i];
      }
      m = pl_unique(said, m, &u);
      mi_input_error("covariate", NULL, "`covariate` \"%s\" was not tested, so it has no p-values to plot%s. To test it, run `rademu()` with \"%s\" in `score_tests`, "
                     "or with `score_tests = TRUE` for every covariate. Its estimates alone are in the forest, MA and rank plots.",
                     cov, m ? mi_text("; `score_tests` asked for %s only", mi_name_list(u, m)) : "", cov);
    }
  }
  if (strcmp(type, "forest") == 0) read_intervals(x, k, d, at, model);
}


//======================================================
// Titles.
//======================================================
static const char *da_title (const mi_node *x, const char *type) {   // da_plot_title()
  static const char *const NAMES[][2] = { { "forest", "Forest plot" }, { "volcano", "Volcano plot" }, { "effect", "Effect plot" }, { "ma", "MA plot" }, { "rank", "Rank plot" },
                                          { "dispersion", "Dispersion plot" } };
  const char *own = pl_title(x, NULL), *id = pl_text(x, "method");
  if (own) return own;
  if (pl_is(x, "da_table") && !(id && pl_da_method(id) != id)) return "Differential abundance";
  for (int k = 0; k < 6; k++) if (strcmp(NAMES[k][0], type) == 0) return mi_text("%s of %s", NAMES[k][1], pl_da_method(id));
  return NULL;
}

// term_label() of a comparison: its variables' levels as "diet = fibre", by the
// model's `xlevels`.
static const char *what_label (const mi_node *x, const char *what, int part) {
  if (!what) return NULL;
  size_t         len  = strlen(what) - (size_t) part;
  const char    *name = mi_text("%.*s", (int) len, what), *out = "";
  const mi_node *des  = pl_attr(x, "design"), *lev = des ? pl_attr(des, "xlevels") : NULL, *vars = lev ? mi_node_attr(lev, "names") : NULL;
  if (vars && lev->type == MI_T_LIST && !strchr(name, '`')) {
    for (const char *p = name; ; ) {
      size_t      m = strcspn(p, ":");
      const char *word = mi_text("%.*s", (int) m, p), *said = word;
      for (size_t v = 0; v < lev->n; v++) for (size_t j = 0; j < lev->v.list[v]->n; j++) {
        const char *l = lev->v.list[v]->type == MI_T_STRING ? lev->v.list[v]->v.s[j] : NULL;
        if (l && said == word && strcmp(mi_text("%s%s", vars->v.s[v], l), word) == 0) said = mi_text("%s = %s", vars->v.s[v], l);
      }
      out = mi_text("%s%s%s", out, p == name ? "" : ":", said);
      if (!p[m]) break;
      p += m + 1;
    }
    name = out;
  }
  return mi_text("%s%s", pl_term(name), what + len);
}

static int count_true (const int *v, int n, const int *among) {
  int m = 0;
  for (int i = 0; v && i < n; i++) m += v[i] == 1 && (!among || among[i] == 1);
  return m;
}

// da_plot_sub(): the comparison, and how many features were rejected out of
// all; in a panel the count alone, and the comparison for the figure.
static const char *da_sub (const mi_node *x, const pl_ctx_t *k, const da_t *d, const int *reject, const int *robust, const int *tested, int n, fig_chart_t *c) {
  int         n_tested = count_true(tested, n, NULL), none = tested && !n_tested, some = tested && n_tested && n_tested < n, all = some ? n_tested : n;
  int         yes = count_true(reject, n, some ? tested : NULL);
  const char *what = what_label(x, d->what, d->part), *s;
  if (k->one) {
    if (!pl_column(x, "covariate") && two_groups(x, 1)) what = two_groups(x, 1);
    c->about = what;
    if (none) return "Not tested";
    s = mi_text("%d of %d significant", yes, all);
    return robust ? mi_text("%s, %d robust", s, count_true(robust, n, NULL)) : s;
  }
  s = none ? "not tested, estimates only" : mi_text("%d of %d %sfeatures differentially abundant", yes, all, some ? "tested " : "");
  if (robust) s = mi_text("%s, %d robust to the pseudocount", s, count_true(robust, n, NULL));
  return what ? mi_text("%s: %s", what, s) : s;
}


//======================================================
// The names of points.
//======================================================
typedef struct { int n; const double *x, *y; const char **name; double most; } names_t;

// panel_point_labels(): those of a panel, the first that have room: each above
// its point, within the plot region, cut short when it is wider than it, and clear
// of the names before it.
static void paint_names (fig_t *f, const void *ctx) {
  const names_t *l = (const names_t *) ctx;
  double         r[4], h = fig_line(f, 0.75), most = l->most, halo = 0.012;
  fig_boxes_t    used = { NULL, 0, 0 };
  fig_region(f, r);
  for (int i = 0; i < l->n && most >= 1; i++) {
    if (!mi_isfinite(l->x[i]) || !mi_isfinite(l->y[i])) continue;
    double      px = fig_x(f, l->x[i]), py = fig_y(f, l->y[i]);
    const char *s  = fig_ellipsize(f, l->name[i], 0.9 * (r[1] - r[0]), 0.75, 1);
    double      w  = fig_width(f, s, 0.75, 1), x0 = fmin(fmax(px - w / 2, r[0] + 0.03), r[1] - w - 0.03);
    double      y0 = py + 0.05;   // (Below the point, when there is no room above it.)
    if (y0 + h > r[3]) y0 = py - 0.05 - h;
    int         hit = 0;
    for (int j = 0; j < used.n; j++) hit |= used.b[j].x0 < x0 + w && used.b[j].x1 > x0 && used.b[j].y0 < y0 + h && used.b[j].y1 > y0;
    if (hit) continue;
    fig_mark(f, "text", "labels", FIG_DATA, 1, "x", mi_dbl(fig_ux(f, x0)), "y", mi_dbl(fig_uy(f, y0)), "label", mi_string(s), "size", mi_dbl(0.75),
             "font", mi_int(1), "color", mi_string(f->d->fg), "h", mi_dbl(0), "v", mi_dbl(0), "angle", mi_dbl(0), "halo", mi_string("#FFFFFF"),
             "halo_width", fig_vec(&halo, 1), NULL);
    fig_box_t b = { x0, x0 + w, y0, y0 + h };
    fig_boxes_add(&used, b);
    most--;
  }
}

// da_plot_labels(): the `labels` features with the smallest `p` among `named`.
static void name_points (fig_chart_t *c, const pl_ctx_t *k, const double *x, const double *y, const double *p, const char **feature, const int *named, int n, double labels) {
  int *at = (int *) mi_alloc(3 * (size_t) n + 1, sizeof(int)), *order = at + n, m = 0;
  for (int i = 0; i < n; i++) if (named[i] == 1) at[m++] = i;
  if (!(labels > 0) || !m) return;
  double *v = pl_doubles(3 * (size_t) m), *px = v + m, *py = px + m;
  for (int j = 0; j < m; j++) v[j] = p ? p[at[j]] : NAN;
  mi_key_t key;
  memset(&key, 0, sizeof(key));
  key.d = v;
  mi_order(&key, 1, m, order, order + n);
  const char **s = pl_words(m);
  int          keep = !k->one && labels < m ? (int) labels : m;
  for (int j = 0; j < keep; j++) { px[j] = x[at[order[j]]]; py[j] = y[at[order[j]]]; s[j] = feature[at[order[j]]]; }
  if (k->one) {
    names_t *l = (names_t *) mi_alloc(1, sizeof(names_t)), l0 = { m, px, py, s, labels };
    *l = l0;
    fig_paint(c, 0, paint_names, l);
    return;
  }
  const char **color = pl_words(keep);
  for (int j = 0; j < keep; j++) color[j] = k->d->fg;
  fig_beside(c, "labels", px, py, s, keep, 3, 0.75, 1, color, 0);
}


//======================================================
// Volcano, effect and MA plots.
//======================================================
static void make_rank (const mi_node *x, pl_ctx_t *k, fig_chart_t *c, const da_t *d);

static void make_da (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  da_t           d;
  int            volcano = strcmp(k->type, "volcano") == 0, effect = strcmp(k->type, "effect") == 0;
  read_da(x, k, &d);
  double         labels = pl_count_arg(k->args, "labels", k->several ? 3 : 10);
  if (strcmp(k->type, "rank") == 0) { make_rank(x, k, c, &d); return; }
  if (pl_given(k->args, "numerator") || pl_given(k->args, "denominator"))
    mi_input_error("numerator", NULL, "`numerator` and `denominator` are for `type = \"rank\"`.");

  // The features with both values.
  const double *other = volcano ? d.est : effect ? d.sd : d.mean;
  int           n = 0;
  double       *px = pl_doubles(3 * (size_t) d.n), *py = px + d.n, *p = py + d.n;
  const char  **feature = pl_words(d.n), **color = pl_words(d.n);
  int          *shape = (int *) mi_alloc(4 * (size_t) d.n + 1, sizeof(int)), *named = shape + d.n, any = 0, any_p = 0;
  for (int i = 0; i < d.n; i++) {
    if (!mi_isfinite(d.est[i]) || !other || !mi_isfinite(other[i])) continue;
    int rej = d.reject && d.reject[i] == 1, rob = d.robust && d.robust[i] == 1;
    p[n]       = d.p ? d.p[i] : NAN;
    px[n]      = volcano ? d.est[i] : other[i];
    py[n]      = volcano ? (mi_isnan(p[n]) ? NAN : -log10(p[n] < DBL_MIN ? DBL_MIN : p[n])) : d.est[i];
    feature[n] = d.feature[i];
    color[n]   = rej ? FIG_HIGHLIGHT : FIG_MUTED;
    shape[n]   = d.robust && rej && !rob ? 1 : 16;
    named[n]   = d.robust ? rob : rej;
    any       |= named[n];
    any_p     |= !mi_isnan(p[n]);
    n++;
  }

  const char *notes[2] = { d.robust ? "filled: robust to the pseudocount" : NULL, d.extra };
  double      alpha = pl_number(x, "alpha");
  c->las               = 1;
  c->shows_p           = volcano || any_p;
  c->text[FIG_MAIN]    = da_title(x, k->type);
  c->text[FIG_SUB]     = da_sub(x, k, &d, d.reject, d.robust, d.tested, d.n, c);
  c->text[FIG_CAPTION] = fig_notes(notes, 2);
  c->text[FIG_XLAB]    = volcano ? d.est_lab : effect ? d.sd_lab : d.mean_lab;
  c->text[FIG_YLAB]    = !volcano ? d.est_lab : k->in_panel ? "-log10(adjusted p)" : FIG_MARKUP "-log_{10} (adjusted *p*)";
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  if (volcano || effect) { double zero = 0; fig_limits(volcano ? c->ylim : c->xlim, &zero, 1); }
  fig_limits(c->xlim, px, n);
  fig_limits(c->ylim, py, n);
  if (volcano) {
    // The names of the most significant features, above their points, have a line of
    // room at the top, clear of the subtitle; and in a panel the line at `alpha` is
    // always in view.
    double line = -log10(alpha);
    if (k->in_panel) fig_limits(c->ylim, &line, 1);
    if (labels > 0 && any) c->ylim[1] += 0.12 * (c->ylim[1] - c->ylim[0]);
  }

  fig_style_t s = { fig_ints(shape, n), NULL, fig_strs(color, n), NULL, NULL };
  fig_points(c, k->a, px, py, n, s);
  if (volcano) {
    fig_vline(c, "guide", 0, fig_color("grey70"), 1, "dotted");
    if (alpha > 0) fig_hline(c, "alpha", -log10(alpha), fig_color("grey40"), 1, "dashed");
  }
  else {
    fig_hline(c, "guide", 0, fig_color("grey70"), 1, "dotted");
    if (effect) for (int j = 1; j >= -1; j -= 2) fig_abline(c, "guide", 0, j, fig_color("grey40"), 1, "dashed");
  }
  name_points(c, k, px, py, p, feature, named, n, labels);
}


//======================================================
// Ranks: a bar per feature from 0 to its effect, sorted,
// the largest named at their ends (rank_layout(),
// plot_rank_bars()).
//======================================================
typedef struct { int n; double *x, *y; const char **name; } ranked_t;

// rank_label_y(): where the names go: over a bar above 0 and under one below it,
// each moved away from 0 as far as it takes to clear the names before it.
static void rank_places (const ranked_t *b, double half, double step, double *y) {
  double at = -INFINITY;
  for (int i = 0; i < b->n; i++) if (b->y[i] >= 0) at = y[i] = fmax(b->y[i] + half, at + step);
  at = INFINITY;
  for (int i = b->n - 1; i >= 0; i--) if (b->y[i] < 0) at = y[i] = fmin(b->y[i] - half, at - step);
}
// rank_label_step(): a line's share of the region, less where so many names would
// leave the bars under 30% of its height.
static double rank_step (int n, double h, double line) { return fmin(line, 0.7 * h / n); }

// rank_label_fit(): `ylim` with room for the names. (The room is in the units of
// the axis that it widens, so it is found by repetition.)
static double rank_room (fig_t *f, fig_frame_t *fr, const fig_args_t *a, const void *ctx, double *ylim) {
  (void) fr;
  (void) a;
  const ranked_t *b = (const ranked_t *) ctx;
  double          r[4], *y = pl_doubles((size_t) b->n), line = fig_line(f, 0.7), lo = ylim[0], hi = ylim[1];
  if (!b->n) return 0;
  fig_region(f, r);
  double h = r[3] - r[2], step = rank_step(b->n, h, line);
  for (int k = 0; k < 40; k++) {
    double u = (hi - lo) / h;
    rank_places(b, u * line / 2, u * step, y);
    lo = ylim[0];
    hi = ylim[1];
    for (int i = 0; i < b->n; i++) { lo = fmin(lo, y[i] - u * line / 2); hi = fmax(hi, y[i] + u * line / 2); }
  }
  ylim[0] = lo;
  ylim[1] = hi;
  return 0;
}

static void paint_rank (fig_t *f, const void *ctx) {   // rank_draw_labels()
  const ranked_t *b = (const ranked_t *) ctx;
  double          r[4], line = fig_line(f, 0.7);
  int             n = b->n, m = 0;
  fig_region(f, r);
  double  uy = (f->usr[3] - f->usr[2]) / (r[3] - r[2]), ux = (f->usr[1] - f->usr[0]) / (r[1] - r[0]), half = uy * line / 2;
  double *y = pl_doubles(6 * (size_t) n), *x = y + n, *s = x + n;
  const char **t = pl_words(n), **color = pl_words(n);
  rank_places(b, half, uy * rank_step(n, r[3] - r[2], line), y);
  for (int i = 0; i < n; i++) {
    int    up   = b->y[i] >= 0;
    double room = (up ? b->x[i] + 0.5 - f->usr[0] : f->usr[1] - b->x[i] + 0.5) / ux;
    t[i]     = fig_ellipsize(f, b->name[i], room - 0.05, 0.7, 1);
    double w = ux * fig_width(f, t[i], 0.7, 1), edge = y[i] - (up ? half : -half);
    x[i]     = up ? b->x[i] + 0.5 - w / 2 : b->x[i] - 0.5 + w / 2;
    color[i] = "#000000";
    if (fabs(edge - b->y[i]) > half / 2) { s[m] = b->x[i]; s[n + m] = b->y[i]; s[2 * n + m] = b->x[i]; s[3 * n + m] = edge; m++; }
  }
  if (m) fig_mark(f, "segments", "labels", FIG_DATA, 1, "x", fig_vec(s, m), "y", fig_vec(s + n, m), "x1", fig_vec(s + 2 * n, m), "y1", fig_vec(s + 3 * n, m),
                  "color", mi_string(FIG_MUTED), "width", mi_dbl(0.7), NULL);
  fig_label(f, "labels", x, y, t, n, color, 0.7, 1);
}

// Which features `numerator` and `denominator` select (rank_selection()): 1, 2, or 0.
static int *selected (const mi_node *args, const char *const *feature, int n, int *any) {
  static const char *const NAMES[] = { "numerator", "denominator" };
  int           *cls = (int *) mi_alloc((size_t) n + 1, sizeof(int)), shared = 0;
  const char   **both = pl_words(n);
  const mi_node *names = feature ? mi_strings(feature, n) : NULL;
  memset(cls, 0, ((size_t) n + 1) * sizeof(int));
  *any = 0;
  for (int j = 0; j < 2; j++) {
    const mi_node *x = pl_given(args, NAMES[j]);
    int           *at, m = x ? mi_feature_set_of(x, names, n, NAMES[j], "the result", &at) : 0;
    if (x) *any = 1;
    for (int i = 0; i < m; i++) { if (cls[at[i]]) both[shared++] = feature ? feature[at[i]] : mi_text("%d", at[i] + 1); cls[at[i]] = j + 1; }
  }
  if (shared)
    mi_input_error("numerator", NULL, "`numerator` and `denominator` must not share features, but they share %s: %s.",
                   shared == 1 ? "1 feature" : mi_text("%d features", shared), mi_name_list(both, shared));
  return cls;
}

// `name_any`: with nothing selected or rejected, the largest are named.
static void rank_bars (pl_ctx_t *k, fig_chart_t *c, const double *est, const char *const *feature, const int *reject, int has_reject, int n, double labels, int name_any,
                       int side, const char *missing, const char **omitted) {

  static const char *const PAL[] = { "grey85", "#B22222", "#3A5FCD", "grey30" };   // None, numerator, denominator, rejected
  int       sel, *cls = selected(k->args, feature, n, &sel), m = 0, *at = (int *) mi_alloc(3 * (size_t) n + 1, sizeof(int)), *order = at + n;
  double   *v = pl_doubles(4 * (size_t) n + 1), *x0 = v + n, *x1 = x0 + n, *y = x1 + n;
  mi_key_t  key;
  for (int i = 0; i < n; i++) {
    if (!sel) cls[i] = reject && reject[i] == 1 ? 3 : 0;
    if (mi_isfinite(est[i])) { v[m] = est[i]; at[m++] = i; }
  }
  if (!m) mi_input_error(NULL, NULL, "No feature has a finite effect to rank.");
  memset(&key, 0, sizeof(key));
  key.d = v;
  mi_order(&key, 1, m, order, order + n);

  const char **fill = pl_words(m), **said = pl_words(m);
  double      *size = pl_doubles((size_t) m), lim[2] = { 0, 0 };
  int         *cand = (int *) mi_alloc(4 * (size_t) m + 1, sizeof(int)), *by = cand + m, n_cand = 0, count[4] = { 0, 0, 0, 0 };
  char        *named = (char *) mi_alloc((size_t) m + 1, 1);
  for (int j = 0; j < m; j++) {
    int i = at[order[j]], q = cls[i];
    y[j]    = est[i];
    x0[j]   = j + 0.5;
    x1[j]   = j + 1.5;
    fill[j] = fig_color(!q && !sel && !has_reject ? FIG_MUTED : PAL[q]);
    said[j] = feature ? feature[i] : mi_text("%d", i + 1);
    count[q]++;
    if (sel ? q == 1 || q == 2 : has_reject ? q == 3 : name_any) { size[n_cand] = -fabs(est[i]); cand[n_cand++] = j; }
  }
  key.d = size;
  if (n_cand) mi_order(&key, 1, n_cand, by, by + m);
  memset(named, 0, (size_t) m + 1);
  for (int j = 0; j < n_cand && j < labels; j++) named[cand[by[j]]] = 1;
  ranked_t *b = (ranked_t *) mi_alloc(1, sizeof(ranked_t));
  b->n    = 0;
  b->x    = pl_doubles(2 * (size_t) m);
  b->y    = b->x + m;
  b->name = pl_words(m);
  for (int j = 0; j < m; j++) if (named[j]) { b->x[b->n] = j + 1; b->y[b->n] = y[j]; b->name[b->n++] = said[j]; }

  c->las      = 1;
  c->exact[0] = 1;
  c->xlim[0]  = 0.5;
  c->xlim[1]  = m + 0.5;
  fig_limits(lim, y, m);
  memcpy(c->ylim, lim, sizeof(lim));
  c->room              = rank_room;
  c->room_ctx          = b;
  c->text[FIG_XLAB]    = mi_text("Feature rank (of %d)", m);
  if (count[1] + count[2]) {
    static const char *const COLORS[] = { "#B22222", "#3A5FCD" };
    static const int         SQUARE[] = { 15 };
    const char             **labs = pl_words(2);
    labs[0] = mi_text("Numerator (%d)", count[1]);
    labs[1] = mi_text("Denominator (%d)", count[2]);
    pl_legend(c, side, labs, 2, COLORS, NULL);
    c->legend.shape   = SQUARE;
    c->legend.n_shape = 1;
  }
  double zero = 0;
  fig_add(c, 0, "rect", "bars", 1, "x", fig_vec(x0, m), "y", fig_vec(&zero, 1), "x1", fig_vec(x1, m), "y1", fig_vec(y, m), "fill", fig_strs(fill, m), "width", mi_dbl(1), NULL);
  fig_hline(c, "guide", 0, fig_color("grey40"), 1, NULL);
  if (b->n) fig_paint(c, 0, paint_rank, b);
  *omitted = m < n ? mi_text("%d feature%s with %s not shown", n - m, n - m == 1 ? "" : "s", missing) : NULL;
}

static void make_rank (const mi_node *x, pl_ctx_t *k, fig_chart_t *c, const da_t *d) {   // da_plot_rank()
  const char *omitted, *notes[2];
  int        *rej = (int *) mi_alloc(2 * (size_t) d->n + 1, sizeof(int)), *tested = d->tested ? rej + d->n : NULL, m = 0;
  rank_bars(k, c, d->est, d->feature, d->reject, d->reject != NULL, d->n, pl_count_arg(k->args, "labels", 10), 0, 1, "no estimate", &omitted);
  for (int i = 0; i < d->n; i++) if (mi_isfinite(d->est[i])) { rej[m] = d->reject ? d->reject[i] : 0; if (tested) tested[m] = d->tested[i]; m++; }
  notes[0] = omitted;
  notes[1] = d->extra;
  c->text[FIG_MAIN]    = da_title(x, "rank");
  c->text[FIG_SUB]     = da_sub(x, k, d, rej, NULL, tested, m, c);
  c->text[FIG_CAPTION] = fig_notes(notes, 2);
  c->text[FIG_YLAB]    = d->est_lab;
}

// ord_plot_rank(): an ordination's loadings on axes[[1]].
static void make_ord_rank (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  static const char *const GROUPS[] = { "hulls", "spiders" };
  const mi_node *ax = mi_node_get(k->args, "axes"), *load = pl_attr(x, "loadings"), *own;
  const char    *method = pl_text(x, "method"), *omitted, *nm;
  const double  *a = ax && mi_is_numeric(ax) ? mi_doubles(ax) : NULL;
  double         labels = pl_count_arg(k->args, "loadings", 10), level;
  int            over = ov_kind(mi_node_get(k->args, "ellipses"), mi_node_get(k->args, "conf_level"), &level) != OV_NONE;
  for (int j = 0; j < 2; j++) { own = pl_given(k->args, GROUPS[j]); over |= own && pl_flag(own) != 0; }
  if (pl_given(k->args, "arrows")) mi_input_error("arrows", NULL, "`arrows` are drawn over the samples, not in a rank plot.");
  if (over) mi_input_error("ellipses", NULL, "`ellipses`, `hulls` and `spiders` are drawn around samples, not in a rank plot.");
  if (ax && (!a || !ax->n)) mi_input_error("axes", NULL, "`axes` must be an axis number.");
  int         side = pl_legend_arg(mi_node_get(k->args, "legend"));
  pl_matrix_t m;
  if (!load || !pl_matrix(load, &m) || !m.n)
    mi_input_error(NULL, NULL, "This ordination has no feature loadings to rank: ranks need an ordination of a count table with a `loadings` attribute, "
                   "such as pca(), rpca(), rpca_phylo() or rda().");
  double at = a ? a[0] : 1;
  if (!mi_isfinite(at) || at != floor(at) || at < 1 || at > m.p) mi_input_error("axes", NULL, "`axes` must be an axis number from 1 to %d.", m.p);
  int                j  = (int) at - 1, n = m.n;
  const char *const *cn = pl_columns(load), *const *names = m.rows;
  nm = cn && cn[j] && *cn[j] ? cn[j] : NULL;
  if (!nm && (cn = pl_columns(x)) != NULL && cn[j] && *cn[j]) nm = cn[j];
  if (!nm) nm = mi_text("Axis %d", j + 1);
  const double *v = m.x + (size_t) j * m.n;
  pl_matrix_t   w;
  if (method && strcmp(method, "splsda") == 0 && pl_matrix(pl_attr(x, "weights"), &w)) {   // Those that the component keeps.
    double      *kept = pl_doubles((size_t) n);
    const char **s = pl_words(n);
    int          q = 0;
    for (int i = 0; i < w.n; i++) if (w.x[i + (size_t) j * w.n] != 0) { kept[q] = w.x[i + (size_t) j * w.n]; s[q++] = names ? names[i] : mi_text("%d", i + 1); }
    v     = kept;
    names = s;
    n     = q;
  }
  rank_bars(k, c, v, names, NULL, 0, n, labels, 1, side, "a non-finite loading", &omitted);
  c->text[FIG_MAIN]    = mi_text("Rank plot of %s", pl_title(x, pl_ord_method(method)));
  c->text[FIG_YLAB]    = mi_text("Loading on %s", nm);
  c->text[FIG_CAPTION] = omitted;
}


//======================================================
// Forests: an estimate with its interval per feature, of
// those with the smallest p-values, the largest at the top
// (draw_forest(), forest_axis()).
//======================================================
#define WIDE 20   // How many times as wide as the median one an interval is to be cut off.

typedef struct { int n; const double *lo, *hi, *y; const char *const *color; const char *cut; } bars_t;
static void paint_bars (fig_t *f, const void *ctx) {
  const bars_t *b = (const bars_t *) ctx;
  double        u0 = fmin(f->usr[0], f->usr[1]), u1 = fmax(f->usr[0], f->usr[1]), *v = pl_doubles(3 * (size_t) b->n), *w = v + b->n, *y = w + b->n;
  const char  **ink = pl_words(b->n);
  int           m = 0;
  for (int i = 0; i < b->n; i++) if (mi_isfinite(b->lo[i]) && mi_isfinite(b->hi[i])) { v[m] = fmax(b->lo[i], u0); w[m] = fmin(b->hi[i], u1); y[m] = b->y[i]; ink[m++] = b->color[i]; }
  if (m) fig_mark(f, "segments", "interval", FIG_DATA, 1, "x", fig_vec(v, m), "y", fig_vec(y, m), "x1", fig_vec(w, m), "y1", fig_vec(y, m), "color", fig_strs(ink, m), "width", mi_dbl(1.5), NULL);
  for (int i = 0; i < b->n; i++) if (b->cut[i]) for (int side = 0; side < 2; side++) {
    if (side ? !(b->hi[i] > u1) : !(b->lo[i] < u0)) continue;
    double tip = side ? fmin(b->hi[i], u1) : fmax(b->lo[i], u0), from = tip + (side ? -1 : 1) * (u1 - u0) / 50;
    fig_mark(f, "segments", "interval", FIG_DATA, 1, "x", mi_dbl(from), "y", mi_dbl(b->y[i]), "x1", mi_dbl(tip), "y1", mi_dbl(b->y[i]), "color", mi_string(b->color[i]), "width", mi_dbl(1.5),
             "head", mi_dbl(0.07), "head_angle", mi_dbl(30), "ends", mi_int(2), NULL);
  }
}

static void make_forest (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  da_t   d;
  double labels = pl_count_arg(k->args, "labels", 10), want = pl_count_arg(k->args, "n_features", 30);
  read_da(x, k, &d);
  (void) labels;
  if (want < 1) mi_input_error("n_features", NULL, "`n_features` must be at least 1.");
  // The smallest p-values, ties in their order, and those by their estimates.
  int     D = d.n, ok = 0, n;
  double *key = pl_doubles((size_t) D);
  int    *at  = (int *) mi_alloc((size_t) D + 1, sizeof(int));
  for (int i = 0; i < D; i++) if (mi_isfinite(d.est[i])) { key[ok] = d.p ? d.p[i] : NAN; at[ok++] = i; }
  int *o = pl_order(key, ok);
  n = want < ok ? (int) want : ok;
  double *est = pl_doubles(4 * (size_t) n), *lo = est + n, *hi = lo + n, *y = hi + n, *e0 = pl_doubles((size_t) n), *width = pl_doubles((size_t) n), xlim[2] = { 0, 0 };
  for (int j = 0; j < n; j++) e0[j] = d.est[at[o[j]]];
  int *by = pl_order(e0, n), m = 0, *shape = (int *) mi_alloc((size_t) n + 1, sizeof(int)), n_wide = 0;
  const char **name = pl_words(n), **ink = pl_words(n), **far = pl_words(n);
  char        *cut = (char *) mi_alloc((size_t) n + 1, 1);
  for (int j = 0; j < n; j++) {
    int i = at[o[by[j]]], rej = d.reject && d.reject[i] == 1;
    est[j]   = d.est[i];
    lo[j]    = d.lo[i];
    hi[j]    = d.hi[i];
    y[j]     = j + 1;
    name[j]  = d.feature[i];
    ink[j]   = rej ? FIG_HIGHLIGHT : FIG_MUTED;
    shape[j] = d.robust && rej && d.robust[i] != 1 ? 1 : 16;
    if (mi_isfinite(lo[j]) && mi_isfinite(hi[j])) width[m++] = hi[j] - lo[j];
  }
  // forest_axis(): fitted to all but the bars far wider than most, and the estimates in
  // them, unless those are far off.
  int   *w = pl_order(width, m);
  double mid = m ? width[w[(m + 1) / 2 - 1]] : 0;
  for (int j = 0; j < n; j++) {
    cut[j] = mi_isfinite(lo[j]) && mi_isfinite(hi[j]) && mid > 0 && hi[j] - lo[j] > WIDE * mid;
    if (!cut[j]) { double v[3] = { est[j], lo[j], hi[j] }; fig_limits(xlim, v, 3); }
  }
  double off = 2 * (xlim[1] - xlim[0]), in[2] = { xlim[0] - off, xlim[1] + off };
  for (int j = 0; j < n; j++) if (cut[j] && est[j] > in[0] && est[j] < in[1]) fig_limits(xlim, &est[j], 1);
  const double *lim = k->a->has_xlim ? k->a->xlim : xlim;
  for (int j = 0; j < n; j++) {
    cut[j] = cut[j] && (lo[j] < fmin(lim[0], lim[1]) || hi[j] > fmax(lim[0], lim[1]));
    if (cut[j]) far[n_wide++] = name[j];
  }
  memcpy(c->xlim, xlim, sizeof(xlim));
  c->ylim[0]     = 0.5;
  c->ylim[1]     = (n > 1 ? n : 1) + 0.5;
  c->las         = 1;
  c->no_ticks[1] = 1;
  c->left_names  = name;
  c->n_left      = n;
  c->left_size   = 0.8;
  c->left_more   = 0.3;
  const char *notes[5] = { mi_text("bars: %s", d.bars), d.robust ? "filled: robust to the pseudocount" : NULL, d.extra,
                           n_wide ? mi_text("cut off at the arrows, more than %d times as wide as most: %s", WIDE, mi_name_list(far, n_wide)) : NULL, n < ok ? mi_text("top %d shown", n) : NULL };
  c->text[FIG_MAIN]    = da_title(x, "forest");
  c->text[FIG_SUB]     = da_sub(x, k, &d, d.reject, d.robust, d.tested, D, c);
  c->text[FIG_XLAB]    = d.est_lab;
  c->text[FIG_YLAB]    = "";
  c->text[FIG_CAPTION] = fig_notes(notes, 5);
  fig_vline(c, "guide", 0, "#B3B3B3", 1, "dotted");
  for (int j = 0; j < n; j++) fig_hline(c, "rows", y[j], fig_color("grey90"), 1, "dotted");
  bars_t *b = (bars_t *) mi_alloc(1, sizeof(bars_t)), v = { n, lo, hi, y, ink, cut };
  *b = v;
  fig_paint(c, 0, paint_bars, b);
  if (n) {
    fig_add(c, 0, "points", "features", 1, "x", fig_vec(est, n), "y", fig_vec(y, n), "shape", fig_ints(shape, n), "size", mi_dbl(1), "color", fig_strs(ink, n), "width", mi_dbl(1), NULL);
    fig_axis_names(c, 2, y, name, n, 0.8, 1, 0);
  }
}


//======================================================
// Dispersions, and voom's trend.
//======================================================
static double quarter (double v) { return pow(v, 0.25); }
static double same (double v) { return v; }
static double root (double v) { return sqrt(v); }

static void small_points (const pl_ctx_t *k, fig_chart_t *c, const double *x, const double *y, int n) {
  fig_style_t s = { mi_int(16), mi_dbl(0.45), mi_string("#000000"), NULL, NULL };
  fig_points(c, k->a, x, y, n, s);
}

// A line through the points in the order of x.
static void trend_line (fig_chart_t *c, const double *x, const double *y, int n, const char *color) {
  int     *order = (int *) mi_alloc(2 * (size_t) n + 1, sizeof(int));
  double  *v = pl_doubles(2 * (size_t) n);
  mi_key_t key;
  memset(&key, 0, sizeof(key));
  key.d = x;
  if (n) mi_order(&key, 1, n, order, order + n);
  for (int i = 0; i < n; i++) { v[i] = x[order[i]]; v[n + i] = y[order[i]]; }
  if (n) fig_line_of(c, "trend", v, v + n, n, color, 2, NULL);
}

static void three_keys (fig_chart_t *c, const char *const *labels, const char *const *color, const int *shape, const char *const *dash) {
  pl_legend(c, 1, labels, 3, color, NULL);
  c->legend.shape   = shape;
  c->legend.n_shape = 3;
  c->legend.dash    = dash;
  c->legend.width   = 2;
}

static void make_dispersion (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {

  if (pl_given(k->args, "numerator") || pl_given(k->args, "denominator"))
    mi_input_error("numerator", NULL, "`numerator` and `denominator` are for `type = \"rank\"`.");
  const char *kind = k->kind;
  int         deseq = strcmp(kind, "deseq2") == 0, ql = strcmp(kind, "edger") == 0;
  const char *raw = deseq ? "disp_gene" : ql ? "s2" : "tagwise", *more = deseq ? "dispersion" : ql ? "s2_post" : "trended", *line = deseq ? "disp_trend" : ql ? "s2_prior" : "dispersion";
  const mi_node *m = pl_attr(x, "mean"), *g = pl_attr(x, raw), *p = pl_attr(x, more), *t = pl_attr(x, line);
  if (!m || !g || !p)   // # nocov start
    mi_input_error(NULL, NULL, "This result has no %sdispersions: fit it again with this version of mieco.", ql ? "quasi-" : "");   // # nocov end
  int           all = (int) m->n, n = 0, nt = 0, no = 0, per = t && (int) t->n == all && all > 1;
  const double *a = mi_doubles(m), *gv = mi_doubles(g), *pv = mi_doubles(p), *tv = t ? mi_doubles(t) : NULL;
  const mi_node *out = deseq ? pl_attr(x, "disp_outlier") : NULL;
  double      (*fn)(double) = deseq ? same : ql ? quarter : root;
  double       *v = pl_doubles(7 * (size_t) all), *y = v + all, *z = y + all, *tx = z + all, *ty = tx + all, *ox = ty + all, *oy = ox + all;
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  for (int i = 0; i < all; i++) {
    double at = deseq ? pow(2, a[i]) : a[i];
    if (!mi_isfinite(at) || (deseq && at <= 0) || !mi_isfinite(gv[i]) || !mi_isfinite(pv[i])) continue;
    v[n] = at;
    y[n] = fn(gv[i]);
    z[n] = fn(pv[i]);
    if (ql || deseq) { if (per && mi_isfinite(tv[i])) { tx[nt] = at; ty[nt++] = fn(tv[i]); } }
    if (out && out->type == MI_T_LOGICAL && out->v.i[i] == 1) { ox[no] = at; oy[no++] = fn(pv[i]); }
    n++;
  }
  if (deseq && !n) mi_input_error(NULL, NULL, "No feature has dispersions to plot.");
  fig_limits(c->xlim, v, n);
  fig_limits(c->ylim, y, n);
  fig_limits(c->ylim, z, n);
  c->las = 1;
  small_points(k, c, v, y, n);

  if (deseq) {
    static const char *const LABS[] = { "gene-wise", "trend", "final" }, *const COLS[] = { "#000000", "#FF0000", "#1E90FF" }, *const DASH[] = { NULL, "solid", NULL };
    static const int         DOT[]  = { 16, MI_NA_INT, 16 };
    fig_limits(c->ylim, ty, nt);
    c->log[0] = c->log[1] = 1;
    c->left              = 5.1;   // Room for the y axis's labels (1e-08).
    c->text[FIG_MAIN]    = da_title(x, "dispersion");
    c->text[FIG_XLAB]    = "Mean of normalized counts";
    c->text[FIG_YLAB]    = "Dispersion";
    c->text[FIG_SUB]     = mi_text("%d dispersion outliers", no);
    c->text[FIG_CAPTION] = mi_text("Fit: %s", pl_text(x, "fit_type"));
    three_keys(c, LABS, COLS, DOT, DASH);
    fig_dots(c, "final", v, z, n, 16, 0.45, COLS[2], 1);
    if (no) fig_dots(c, "outliers", ox, oy, no, 1, 1.6, COLS[2], 1);
    trend_line(c, tx, ty, nt, COLS[1]);
    return;
  }
  c->text[FIG_XLAB] = "Average log2 counts per million";
  const char *of = pl_da_method(pl_text(x, "method"));
  if (ql) {
    static const char *const LABS[] = { "Raw", "Squeezed", "Trend" }, *const COLS[] = { "#000000", "#FF0000", "#0000FF" }, *const DASH[] = { NULL, NULL, "solid" };
    static const int         DOT[]  = { 16, 16, MI_NA_INT };
    const mi_node *df = pl_attr(x, "df_prior");
    double        *w  = df ? pl_doubles(df->n) : NULL;
    const char    *said = !df ? "" : df->n > 1 ? mi_text("median %s", mi_format_to(mi_median(mi_doubles(df), (int) df->n, 1, w), 3)) : mi_format_to(pl_number(x, "df_prior"), 3);
    c->text[FIG_MAIN] = pl_title(x, mi_text("Quasi-dispersions of %s", of));
    c->text[FIG_YLAB] = "Quarter-root mean deviance";
    c->text[FIG_SUB]  = mi_text("NB dispersion %s; prior df %s", mi_format_to(pl_number(x, "dispersion"), 3), said);
    three_keys(c, LABS, COLS, DOT, DASH);
    fig_dots(c, "squeezed", v, z, n, 16, 0.45, COLS[1], 1);
    if (per) trend_line(c, tx, ty, nt, COLS[2]);
    else if (tv) fig_hline(c, "trend", quarter(tv[0]), COLS[2], 2, NULL);
    return;
  }
  static const char *const LABS[] = { "Tagwise", "Trend", "Common" }, *const COLS[] = { "#000000", "#0000FF", "#FF0000" }, *const DASH[] = { NULL, "solid", "solid" };
  static const int         DOT[]  = { 16, MI_NA_INT, MI_NA_INT };
  double                   cm = pl_number(x, "dispersion"), both[2] = { 0, sqrt(cm) };
  fig_limits(c->ylim, both, 2);
  c->text[FIG_MAIN] = pl_title(x, mi_text("Dispersions of %s", of));
  c->text[FIG_YLAB] = "Biological coefficient of variation";
  c->text[FIG_SUB]  = mi_text("Common dispersion %s; prior df %s", mi_format_to(cm, 3), mi_format_to(pl_number(x, "prior_df"), 3));
  three_keys(c, LABS, COLS, DOT, DASH);
  trend_line(c, v, z, n, COLS[1]);
  fig_hline(c, "common", sqrt(cm), COLS[2], 2, NULL);
}

static void make_voom (const mi_node *x, pl_ctx_t *k, fig_chart_t *c) {
  if (pl_given(k->args, "numerator") || pl_given(k->args, "denominator"))
    mi_input_error("numerator", NULL, "`numerator` and `denominator` are for `type = \"rank\"`.");
  const mi_node *xy = pl_attr(x, "voom_xy"), *ln = pl_attr(x, "voom_line"), *a = xy ? mi_node_get(xy, "x") : NULL, *b = ln ? mi_node_get(ln, "x") : NULL;
  if (!a || !b) mi_input_error(NULL, NULL, "This result has no voom trend: fit it again with this version of mieco."); // # nocov
  const double *y = mi_doubles(pl_need(mi_node_get(xy, "y"), "voom_xy", 1));
  (void) pl_need(mi_node_get(ln, "y"), "voom_line", 1);
  fig_limits_none(c->xlim);
  fig_limits_none(c->ylim);
  fig_limits(c->xlim, mi_doubles(a), (int) a->n);
  fig_limits(c->ylim, y, (int) a->n);
  c->las               = 1;
  c->text[FIG_MAIN]    = pl_title(x, mi_text("Mean-variance trend of %s", pl_da_method(pl_text(x, "method"))));
  c->text[FIG_XLAB]    = "log2( count size + 0.5 )";
  c->text[FIG_YLAB]    = "Sqrt( standard deviation )";
  c->text[FIG_CAPTION] = mi_text("Lowess span %s", mi_format_to(pl_number(x, "span"), 3));
  small_points(k, c, mi_doubles(a), y, (int) a->n);
  fig_line_of(c, "trend", mi_doubles(b), mi_doubles(mi_node_get(ln, "y")), (int) b->n, "#FF0000", 2, NULL);
}

const pl_plot_t PLOTS_DA[] = {
  { "ancombc da_ttest da_lm dirmult_ttest dirmult_lm linda", "volcano effect ma rank", make_da, NULL },
  { "da_wilcoxon fastancom deseq2 edger edger_lrt edger_exact limma limma_voom metagenomeseq metagenomeseq_zig corncob rademu maaslin2 maaslin3", "volcano ma rank", make_da, NULL },
  { "da_table", "volcano rank", make_da, NULL },
  { "ancombc da_ttest da_lm dirmult_ttest dirmult_lm linda fastancom deseq2 limma limma_voom metagenomeseq metagenomeseq_zig corncob rademu maaslin2 maaslin3", "forest", make_forest, NULL },
  { "ord", "rank", make_ord_rank, NULL },
  { "deseq2 edger edger_lrt edger_exact", "dispersion", make_dispersion, NULL },
  { "limma_voom", "voom", make_voom, NULL },
  { NULL, NULL, NULL, NULL }
};

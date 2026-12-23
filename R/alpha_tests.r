# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Tests of Alpha Diversity
#'
#' Classical tests of whether alpha diversity differs between groups of
#' samples, or changes with a numeric variable: Wilcoxon's rank-sum test
#' (`alpha_wilcoxon()`), Welch's t-test (`alpha_ttest()`), the
#' Kruskal-Wallis test with Dunn's post-hoc tests (`alpha_kruskal()`),
#' linear models, ANOVA and mixed models with a random intercept or random
#' slopes (`alpha_lm()`), and Spearman's or Pearson's correlation test
#' (`alpha_cor()`). Each tests every metric (column) of `x` separately, and
#' gives the results of base R's [stats::wilcox.test()], [stats::t.test()],
#' [stats::kruskal.test()], [stats::lm()] (with [stats::anova()],
#' [stats::drop1()] and [stats::confint()]) or [stats::cor.test()], and for
#' mixed models those of lmerTest and emmeans, computed in parallel C.
#' [alpha_test()] runs any of them by name.
#'
#' @param x  The alpha diversity values: a numeric vector with one value
#'        per sample (such as from [alpha_div()]), or a matrix or data frame
#'        with a row per sample and a column per metric (such as
#'        `sapply(c('shannon', 'observed'), alpha_div, counts = counts)`,
#'        [alpha_div_rarefied()] or [hill_standardize()]). Samples are
#'        matched to `data` and `groups` by name when both have names, else
#'        by position. Values that are not finite (`NA`, `NaN`, `Inf`) are
#'        missing: each metric is tested on the samples where it is finite,
#'        with a warning.
#'
#' @param groups  The grouping to compare (`alpha_cor()`: the numeric
#'        variable to correlate with): the name of a column of `data`, or a
#'        vector with one value per sample. `alpha_lm()`: one variable, as
#'        the whole model `~ groups`; not used with `formula`. Samples
#'        with a missing value (`NA`) are left out, with a warning.
#'
#' @param term  `alpha_lm()`, with `formula`: the name of its term of
#'        interest (the one `pairwise = TRUE` compares and [plot()] shows),
#'        a variable of `data` that is a term of `formula`. `NULL` (the
#'        default) for the first term.
#'
#' @param data  A data frame of sample metadata, with a row per sample,
#'        holding `groups` and the variables of `formula`. Its rows are
#'        matched to the samples of `x` by name when both have names, else
#'        by position. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param formula  `alpha_lm()`: the model, a one-sided formula over the
#'        columns of `data`, such as `~ treatment + age`, or the same as a
#'        string. Factors (and character or logical columns) are coded with
#'        treatment contrasts, their first level (in sorted order, or a
#'        factor's own order) the reference. One random intercept, such as
#'        `(1 | subject)`, makes it a linear mixed model, for repeated
#'        measures of the same subjects; random slopes, such as `(day |
#'        subject)`, also give each subject a line of its own over a numeric
#'        variable (see "Random slopes" below). A natural spline term, such as
#'        `splines::ns(day, 3)`, fits a smooth curve over a numeric variable
#'        instead of a straight line (see "Curves over time" below); mgcv's
#'        smooth terms (`s()`, `te()`, `ti()`, `t2()`) are [alpha_gam()]'s,
#'        and an error here. `NULL` (the default) is `~ groups`.
#'
#' @param contrast  `alpha_wilcoxon()`, `alpha_ttest()`: which two groups
#'        to compare, as `c(group1, group2)`; effects are `group1` minus
#'        `group2`. Use `NA` as `group2` to compare `group1` with all other
#'        samples pooled. `NULL` (the default) needs exactly two groups, and
#'        compares the first (in sorted order, or a factor's first level)
#'        with the second.
#'
#' @param pairwise  If `TRUE`, also compare every pair of groups, each with
#'        its p-values adjusted by `p_adjust` across the pairs of its metric.
#'        For `alpha_wilcoxon()` and `alpha_ttest()`, the result then has a
#'        row per metric and pair (each pair tested on its own two groups'
#'        samples); for `alpha_kruskal()` and `alpha_lm()`, the pairs are in
#'        the result's `pairwise` attribute (`alpha_lm()`: and each group's
#'        model mean in its `means` attribute; see "Model means, slopes and
#'        pairs" below). Default: `FALSE`.
#'
#' @param subjects  `alpha_wilcoxon()`, `alpha_ttest()`: for a paired test
#'        (before and after, two body sites of one person, twins), each
#'        sample's subject: the name of a column of `data`, or a vector with
#'        one value per sample, by the same rule as `groups`. Each subject
#'        must have at most one sample in each group compared; subjects with
#'        a sample in only one of them are left out, with a message. Then
#'        `alpha_wilcoxon()` is Wilcoxon's signed rank test and
#'        `alpha_ttest()` the paired t-test, of the differences between each
#'        subject's two samples (see "Paired and stratified tests" below).
#'        `NULL` (the default) for independent groups.
#'
#' @param strata  `alpha_wilcoxon()`: for a stratified (blocked) test, each
#'        sample's stratum (study, batch, country, sex), as `subjects`: the
#'        groups are compared within each stratum, and the strata's
#'        statistics combined, so that a difference between strata can't
#'        pass for a difference between groups (see "Paired and stratified
#'        tests" below). Not with `subjects`. For a t-test within strata,
#'        use `alpha_lm()` with the strata in `formula`, such as `~ group +
#'        study`. `NULL` (the default) for none.
#'
#' @param strata_method  `alpha_wilcoxon()`, with `strata`: which stratified
#'        test. `'coin'` (the default), coin's `wilcox_test(y ~ g |
#'        stratum)`, as in the meta-analyses of Wirbel et al. (2019): the
#'        ranks of all the values, their permutations restricted to within
#'        strata. `'within'`: ranks within each stratum, the strata's rank
#'        sums added. `'van_elteren'`: ranks within each stratum, each
#'        stratum's statistic weighted by \eqn{1 / (N_b + 1)}, \eqn{N_b} its
#'        number of samples, van Elteren's (1960) test, which weighs small
#'        strata more. See "Paired and stratified tests" below.
#'
#' @param at  `alpha_lm()`: where to compare the groups, or where to
#'        report the model's means: positions on the x-axis, such as `at =
#'        c(7, 28)` for days 7 and 28. The x-axis is `trend`'s variable;
#'        else `groups` itself, if numeric; else the numeric variable
#'        `groups` interacts with; else the formula's only numeric
#'        variable. To say which variable, or to fix several, give a list:
#'        `at = list(day = c(7, 28), diet = 'high')`. `NULL` (the default):
#'        where the comparison depends on a numeric variable, at its median
#'        (see "Model means, slopes and pairs" below).
#'
#' @param trend  `alpha_lm()`: the name of a numeric variable of `formula`,
#'        such as `trend = 'day'`, to compare the groups' slopes along it
#'        (how fast diversity changes per day) instead of their levels. A
#'        curve's slope changes along the curve, so it is taken at `at`
#'        (default: the variable's median). `NULL` (the default) compares
#'        levels.
#'
#' @param mu  `alpha_lm()`: the value that the coefficients (`by =
#'        'onedf'`), the model's means or slopes, and their pairwise
#'        differences are tested against. Default: `0`.
#'
#' @param alternative  `alpha_lm()`, with `mu`: `'two.sided'` (the
#'        default), `'less'` (is the estimate below `mu`?) or `'greater'`.
#'        One-sided tests get one-sided p-values and confidence intervals
#'        (one end infinite), as [stats::t.test()].
#'
#' @param p_adjust  How to adjust the p-values of the pairs (`pairwise =
#'        TRUE`), and of the levels (`split`); only with one of them: any method of [stats::p.adjust()] (`'holm'`, the default;
#'        `'BH'`; `'bonferroni'`; `'none'`; ...). Each metric's pairs (for
#'        `alpha_lm()`, at every `at` value) are one family; to adjust
#'        across metrics too, call [stats::p.adjust()] on the table's
#'        `p_value` column.
#'
#' @param split  To run the test separately within each level of a column of
#'        `data` (each body site, say): its name, or one value per sample, as
#'        `groups`. The result then has the rows of every level, with p-values
#'        adjusted over all of them, and its plots a panel per level: see
#'        "Splitting" below. Not the same as `strata`. `NULL` (the default)
#'        for one analysis of all the samples.
#'
#' @param split_adjust  With `split`: `'all'` (the default) adjusts the
#'        p-values by `p_adjust` over all the levels together, `'level'`
#'        within each level alone.
#'
#' @param conf_level  The confidence level of the intervals (`ci_lower`,
#'        `ci_upper`). Strictly between 0 and 1. Default: `0.95`.
#'
#' @param var_equal  `alpha_ttest()`: `FALSE` (the default) for Welch's
#'        t-test, `TRUE` for Student's, with a pooled variance.
#'
#' @param posthoc  `alpha_kruskal()` with `pairwise = TRUE`: how to compare
#'        each pair of groups: `'dunn'` (the default), Dunn's (1964) z-tests
#'        on the ranks of all samples; or `'kruskal'`, the Kruskal-Wallis
#'        test on each pair's samples alone, as QIIME 2's
#'        `alpha-group-significance`.
#'
#' @param by  `alpha_lm()`: what to test, as [permanova()]'s `by`:
#'        `'margin'` (the default, for every model) for an F-test of each
#'        term that can be dropped from the model, the others kept
#'        ([stats::drop1()]; for terms in no interaction, `car::Anova()`'s
#'        type II and III tests): a term inside an interaction, such as
#'        `group` in `group * day`, has no row of its own (use `'joint'`);
#'        `'terms'` for sequential F-tests of each term, in the order of
#'        `formula` (type I, [stats::anova()], with a `"Residuals"` row);
#'        `'joint'` for one F-test of the term of interest (`term`, else the
#'        first term) together with every term that contains it, such as
#'        `group` with `group:splines::ns(day, 3)`: does `term` make any
#'        difference at all? (see "Curves over time" below);
#'        `'overall'` for one F-test of the whole model; `'onedf'` for a
#'        t-test of each coefficient ([stats::summary.lm()]). Mixed models take
#'        `'margin'`, `'joint'` or `'onedf'`, and `'random'`
#'        for likelihood-ratio tests of the random effects, as lmerTest's
#'        `ranova()` (see "Maximum likelihood, the likelihood and tests of
#'        the random effects" below). With `statistic = 'lrt'`, mixed models
#'        also take `'terms'` and `'overall'`; with `'wald'`, `'overall'`.
#'        (Until 2026-12-16 the default was `'terms'` for linear models and
#'        `'margin'` for mixed ones; give `by = 'terms'` for the old
#'        tables.)
#'
#' @param statistic  `alpha_lm()`: the statistic the tests use. `'f'` (the
#'        default): F-tests of terms and t-tests of coefficients, means and
#'        pairs, as above. `'lrt'`: likelihood-ratio chi-square tests of
#'        whole terms, the model refitted without them by maximum likelihood
#'        (as `drop1(test = 'Chisq')`, `lmtest::lrtest()` and lme4's
#'        `anova(m0, m1)`; for `by` other than `'onedf'`, without `pairwise`,
#'        `at` or `trend`). `'wald'`: Wald chi-square tests of terms (as
#'        `car::Anova()` and `car::linearHypothesis(test = 'Chisq')`), and
#'        z-tests of coefficients, means and pairs (as emmeans' asymptotic
#'        ones). With `by = 'random'`, the tests are likelihood ratios
#'        whatever `statistic` (`'wald'` is an error). See "Likelihood-ratio
#'        and Wald chi-square tests" below.
#'
#' @param reml  `alpha_lm()`, for mixed models: `TRUE` (the default) to fit
#'        them by restricted maximum likelihood (REML), `FALSE` by maximum
#'        likelihood (ML), as `lme4::lmer(REML = )`. Least squares is both
#'        for a model without random effects, which `reml` leaves as it is.
#'        With random slopes, ML fits give no F- or t-tests (Kenward-Roger's
#'        need REML): only `by = 'random'`, or `statistic = 'lrt'` or
#'        `'wald'` (see below).
#'
#' @param method  `alpha_cor()`: `'spearman'` (the default; rank
#'        correlation) or `'pearson'`.
#'
#' @param cpus  How many threads to use. Results are identical for any
#'        number. Default: all available CPU cores ([n_cpus()]).
#'
#' @return A data frame, with a row per metric (and pair, term or
#'   coefficient), in the order of `x`'s columns, then of the pairs (in the
#'   groups' order: `"a"` with `"b"`, `"a"` with `"c"`, ..., `"b"` with
#'   `"c"`, ...) or of the terms. It is a mieco result (see [mieco]) of
#'   kinds `c("alpha_wilcoxon", "alpha_test")` (and `alpha_ttest`,
#'   `alpha_kruskal`, `alpha_lm` or `alpha_cor`; see [mieco_kinds]), whose
#'   plots are those of [alpha_test_plots]. Every result starts with `metric` (the column name
#'   of `x`, or for a vector, its variable name) and has a `p_value`
#'   column; pairwise results also `p_adjusted`. Missing results (a group
#'   without values, a constant metric) are `NaN`.
#'
#'   * `alpha_wilcoxon()`: `group1`, `group2`, `n1`, `n2` (each group's
#'     number of values), `w` (Wilcoxon's \eqn{W}: `group1`'s rank sum minus
#'     its smallest possible value), `auc` (\eqn{W / (n_1 n_2)}, the
#'     probability that a `group1` value is above a `group2` value, ties
#'     counting half), `median_diff` (`group1`'s median minus `group2`'s),
#'     `location_shift` (the Hodges-Lehmann estimate: the median of the
#'     \eqn{n_1 n_2} differences between the groups' values), `ci_lower`,
#'     `ci_upper` (its confidence interval), `p_value`.
#'   * `alpha_ttest()`: `group1`, `group2`, `n1`, `n2`, `mean1`, `mean2`,
#'     `diff` (`mean1 - mean2`), `ci_lower`, `ci_upper`, `t`, `dof`,
#'     `cohen_d` (`diff` divided by the pooled standard deviation, with
#'     \eqn{n_1 + n_2 - 2} degrees of freedom), `p_value`.
#'   * `alpha_wilcoxon()` with `subjects`: `group1`, `group2`, `n_pairs`
#'     (the subjects with a value in both groups), `v` (Wilcoxon's \eqn{V}:
#'     the sum of the ranks of the absolute differences that are positive;
#'     see "Paired and stratified tests" for zeros), `median_diff` (the
#'     median of the differences, `group1` minus `group2`),
#'     `pseudo_median` (the Hodges-Lehmann estimate: the median of the
#'     \eqn{n (n + 1) / 2} Walsh averages of the differences), `ci_lower`,
#'     `ci_upper` (its interval), `p_value`.
#'   * `alpha_ttest()` with `subjects`: `group1`, `group2`, `n_pairs`,
#'     `mean1`, `mean2` (the paired samples' means), `diff` (the mean
#'     difference), `ci_lower`, `ci_upper`, `t`, `dof` (\eqn{n - 1}),
#'     `cohen_d` (`diff` divided by the differences' standard deviation,
#'     \eqn{d_z}), `p_value`.
#'   * `alpha_wilcoxon()` with `strata`: `group1`, `group2`, `n1`, `n2`, `w`
#'     (`'coin'`: the unstratified \eqn{W}; else the strata's Mann-Whitney
#'     \eqn{U}, weighted and summed), `z`, `auc` (the strata's \eqn{U} summed, over their \eqn{n_1 n_2}
#'     summed: the probability that a `group1` value is above a `group2`
#'     value of the same stratum), `median_diff`, `p_value`.
#'   * `alpha_kruskal()`: `n`, `n_groups` (the groups with values), `h`
#'     (Kruskal-Wallis' \eqn{H}, corrected for ties), `dof`,
#'     `epsilon_squared` (\eqn{H (n + 1) / (n^2 - 1)}, Tomczak & Tomczak
#'     2014's effect size), `p_value`. With `pairwise = TRUE`, the
#'     `pairwise` attribute has `metric`, `group1`, `group2`, `n1`, `n2`,
#'     then for Dunn's tests `mean_rank1`, `mean_rank2`, `z`, and for
#'     `posthoc = 'kruskal'` `h`; then `p_value` and `p_adjusted`.
#'   * `alpha_lm()`: by `'terms'`, `'margin'` or `'joint'`, `term`, `df`,
#'     `sum_sq`, `mean_sq`, `f`, `den_df` and `p_value` (`'terms'` adds a
#'     `"Residuals"` row per metric, as `anova()`; `'joint'` has one row per
#'     metric, whose `term` lists the terms tested, such as `"group +
#'     group:splines::ns(day, 3)"`); by `'overall'`, `df`,
#'     `den_df`, `f`, `p_value`; by `'onedf'`, `covariate` (the design
#'     column, `'(Intercept)'` first), `estimate`, `se`, `t`, `dof`,
#'     `ci_lower`, `ci_upper`, `p_value`; by `'random'`, as lmerTest's
#'     `ranova()`, a `"<none>"` row per metric (the model as fitted) and a
#'     row per random term removed or reduced (`"(1 | subject)"`, `"day in
#'     (day | subject)"`), with `term`, `n_params` (the model's number of
#'     parameters), `log_lik` (its log-likelihood, by the fit's criterion),
#'     `aic`, `lrt` (twice the difference of log-likelihoods from the full
#'     model's), `df` (the difference of their numbers of parameters) and
#'     `p_value` (`lrt` against \eqn{\chi^2} with `df` degrees of
#'     freedom). With `statistic = 'lrt'`, `'terms'`, `'margin'`, `'joint'`
#'     and `'overall'` have `'random'`'s columns: a `"<none>"` row per
#'     metric (the model as fitted, by maximum likelihood; not for
#'     `'overall'`, which has no `term`) and a row per test, whose
#'     `n_params`, `log_lik` and `aic` are of the model the test compares
#'     against (without the term; for `'terms'`, with only the terms before
#'     it; for `'overall'`, the intercept alone, with the random term), then
#'     `lrt`, `df`, `p_value`. With `statistic = 'wald'`, `term`, `df`,
#'     `chisq` (the Wald chi-square) and `p_value` (`'overall'`: no `term`);
#'     by `'onedf'`, and in `pairwise` and `means`, `z` replaces `t`, and
#'     there is no `dof`. With `pairwise = TRUE`, the
#'     `pairwise` attribute has `metric`, a column per variable that `at`
#'     sets (such as `day`), `group1`, `group2`, `estimate` (the difference
#'     between the two groups' model means, or slopes with `trend`), `se`,
#'     `dof`, `t`, `ci_lower`, `ci_upper`, `cohen_d` (`estimate` divided by
#'     the residual standard deviation, as `emmeans::eff_size(emm, sigma =
#'     sigma(fit), edf = ...)`), `p_value`, `p_adjusted`. With `pairwise`,
#'     `at` or `trend`, the `means` attribute has `metric`, the `at`
#'     columns, `group` (each level of `groups`, when categorical),
#'     `estimate` (the model's mean, or slope), `se`, `dof`, `t`,
#'     `ci_lower`, `ci_upper`, `p_value`. Their `t` and `p_value` test
#'     against `mu`.
#'   * `alpha_cor()`: `n`, `estimate` (Spearman's \eqn{\rho} or Pearson's
#'     \eqn{r}), `statistic` (Spearman's \eqn{S}, or Pearson's \eqn{t}),
#'     `dof` (\eqn{n - 2}), `ci_lower`, `ci_upper` (Pearson's, by Fisher's
#'     z; `NaN` for Spearman's), `p_value`.
#'
#'   Attributes: `method` (the function's name); `values` (a list of `x`,
#'   the samples' values as tested, a matrix with a column per metric, and
#'   `groups`, their groups or variable, for [plot()][alpha_test_plots]); and as they apply,
#'   `contrast` (the two groups compared, when not pairwise), `conf_level`,
#'   `var_equal`, `paired` (`TRUE` with `subjects`), `strata_method` (with
#'   `strata`), `p_adjust` and `posthoc` (with `pairwise = TRUE`),
#'   `pairwise` (the pairs' table, `alpha_kruskal()` and `alpha_lm()`),
#'   and for `alpha_lm()`: `formula`, `term` (the term of interest: the
#'   `term` argument, or the variable of `groups`; `NULL` with `formula` and
#'   no `term`), `by`, `statistic` (when not `'f'`, nor `by = 'random'`), `mu`
#'   and `alternative` (when not `0` and
#'   `'two.sided'`), `trend`, `means`, and per metric (named by metric)
#'   `r_squared` and
#'   `adj_r_squared` (linear models) or `random` (the subjects' variable),
#'   `random_sd` and `resid_sd` (the random intercept's and the residuals'
#'   standard deviations; mixed models). With random slopes, `random_sd` is
#'   replaced by `random_effects`, a data frame with a row per metric and
#'   standard deviation or correlation, as `as.data.frame(lme4::VarCorr())`:
#'   `metric`, `var1`, `var2` (`NA` for a standard deviation), `sd_cor` (the
#'   standard deviation of `var1`'s random effects, or the correlation of
#'   `var1`'s and `var2`'s) and `singular` (`TRUE` for a fit on the
#'   boundary; see "Random slopes"). Every `alpha_lm()` result also has,
#'   per metric, `log_lik` (`logLik()` of its `lm()` or `lmer()` fit: of a
#'   REML fit, the REML log-likelihood), `n_params` (its number of
#'   parameters, `attr(logLik(), 'df')`), `aic` and `bic` (`AIC()`,
#'   `BIC()`); and mixed models `reml` (`TRUE` for REML fits).
#'
#'   With `split`, the same table for every level, with the split column
#'   first, `p_adjusted` after `p_value`, and `reason` last (why a level
#'   couldn't be tested): see "Splitting" below and [mieco_split].
#'
#' @inheritSection mieco_split Splitting
#'
#' @details
#' **The tests.** For each metric:
#'
#' * `alpha_wilcoxon()`: `wilcox.test(a, b, conf.int = TRUE)` of `group1`'s
#'   values `a` and `group2`'s `b`, two-sided, with its defaults as of R
#'   4.6.0: the exact p-value when both groups have fewer than 50 values
#'   (with ties, from the exact distribution given the ties), else the
#'   normal approximation, corrected for ties and continuity. The
#'   Hodges-Lehmann estimate is the median of the differences; without ties
#'   and with both groups under 50, its interval is the exact one
#'   (Hollander, Wolfe & Chicken 2014), as `wilcox.test()`'s; otherwise it is
#'   the interval of shifts that the normal approximation (with continuity
#'   correction) doesn't reject, solved exactly as order statistics of the
#'   differences, where `wilcox.test()` searches for it numerically with
#'   [stats::uniroot()] (so its ends, and its estimate, differ from these
#'   by up to about \eqn{10^{-4}} of the data's scale). With ties and both
#'   groups under 50, R 4.6.0 and later invert the exact test given the
#'   ties instead, and can give a narrower or wider interval.
#'   When no interval of differences reaches `conf_level` (very small
#'   groups), the interval is \eqn{(-\infty, \infty)}, as `wilcox.test()`'s
#'   from R 4.6.0 on (before, it gave the range of the differences).
#' * `alpha_ttest()`: `t.test(a, b, var.equal = var_equal, conf.level =
#'   conf_level)`. With a group of a single sample, Welch's test has no
#'   variance for it: its statistics are `NaN`, with a warning.
#' * `alpha_kruskal()`: `kruskal.test(values, groups)`: \eqn{H = (12 / (n (n
#'   + 1)) \sum_j R_j^2 / n_j - 3 (n + 1)) / (1 - \sum (t^3 - t) / (n^3 -
#'   n))}, with \eqn{R_j} group \eqn{j}'s rank sum and \eqn{t} the sizes of
#'   the ties, against \eqn{\chi^2} with (groups - 1) degrees of freedom.
#'   Dunn's (1964) test of groups \eqn{a} and \eqn{b} is \eqn{z = (\bar R_a
#'   - \bar R_b) / \sqrt{(n (n + 1) / 12 - \sum (t^3 - t) / (12 (n - 1)))
#'   (1 / n_a + 1 / n_b)}}, on the ranks of all samples, with a two-sided
#'   normal p-value, as scikit-posthocs' `posthoc_dunn()` and FSA's
#'   `dunnTest()`.
#' * `alpha_lm()`: `lm(values ~ ...)` with `formula`'s design; by
#'   `'terms'`, `anova()`; by `'margin'`, `drop1(test = 'F')`; by
#'   `'overall'`, `summary()`'s F-statistic; by `'joint'`, `anova(m0, m1)` of
#'   the model `m1` and the model `m0` without the terms tested; by
#'   `'onedf'`, `summary()`'s
#'   coefficients with `confint()`'s intervals. With `pairwise = TRUE`, the
#'   differences between each pair of `groups`' levels in the one fitted
#'   model, with its residual degrees of freedom, as
#'   `emmeans::pairs(emmeans(fit, ~ groups), adjust = 'none')`: covariates
#'   are held at the same values for both levels, and every sample informs
#'   the residual variance (see "Model means, slopes and pairs" below).
#' * `alpha_lm()` with `(1 | subject)`: a linear mixed model fitted by REML
#'   (as `lme4::lmer()`), with Satterthwaite's degrees of freedom for each
#'   coefficient and contrast (as lmerTest and `emmeans(..., lmer.df =
#'   'satterthwaite')`); by `'margin'`, lmerTest's `drop1()`: an F-test of
#'   each term's coefficients (by `'joint'`, of the coefficients of every
#'   term tested, as lmerTest's `contest(fit, L, joint = TRUE)`), with the denominator degrees of freedom of
#'   Fai & Cornelius (1996) for several (as lmerTest: 2 when a contrast's
#'   own degrees of freedom are 2 or fewer, and their common value when
#'   they are all equal). The subjects must not be determined by the fixed
#'   effects (as when each has a group of its own), or the random
#'   intercept's variance can't be estimated: that is an error. A fit whose
#'   random intercept has no variance (a singular fit) is the linear
#'   model's, with its standard errors.
#' * `alpha_lm()` with `reml = FALSE`: the same models fitted by maximum
#'   likelihood, as `lmerTest::lmer(REML = FALSE)`, with Satterthwaite's
#'   degrees of freedom from the ML fit (as lmerTest's for such a fit).
#' * `alpha_lm()` with random slopes, such as `(day | subject)`: the same
#'   REML fit as `lme4::lmer()`, with Kenward & Roger's (1997) standard
#'   errors and degrees of freedom (as lmerTest's `ddf = 'Kenward-Roger'`,
#'   pbkrtest's `vcovAdj()` and emmeans' default for `lmer()`): F-tests by
#'   `'margin'` and `'joint'` as lmerTest's `anova()` and `contest()` with
#'   `ddf = 'Kenward-Roger'`.
#' * `alpha_cor()`: `cor.test(values, groups, method, exact = FALSE)`:
#'   Pearson's t-test, with Fisher's z interval (for at least 4 samples);
#'   or Spearman's \eqn{\rho} of the average ranks, with the p-value of
#'   \eqn{t = \rho \sqrt{(n - 2) / (1 - \rho^2)}} (as SciPy's `spearmanr()`
#'   and QIIME 2's `alpha-correlation`; R's exact p-value for small samples
#'   without ties isn't computed).
#'
#' **Maximum likelihood, the likelihood and tests of the random effects**
#' (`alpha_lm()`, [da_lm()]). REML, the default, estimates the variances
#' without the bias that estimating the fixed effects puts into them, and
#' is what lme4 and lmerTest fit by default. Maximum likelihood (`reml =
#' FALSE`) estimates them a little smaller (at the same random-effect
#' variances, the residual variance by a factor of \eqn{(n - p) / n}), and
#' is needed to compare models with
#' different fixed effects by their likelihood or AIC (as
#' `lmerTest::step()` and `anova(m0, m1)` do).
#'
#' * *The fit.* The REML criterion (lme4's `REMLcrit()`) is
#'   \eqn{\log|S| + \log|M| + (n - p)(1 + \log(2 \pi r^2 / (n - p)))}, the
#'   deviance of ML (lme4's `deviance()`) \eqn{\log|S| + n (1 + \log(2
#'   \pi r^2 / n))} (Bates et al. 2015), with \eqn{S} from the random
#'   effects, \eqn{M} the fixed effects' information and \eqn{r^2} the
#'   penalized residual sum of squares. The residual variance is \eqn{r^2
#'   / (n - p)} or \eqn{r^2 / n}. With a random intercept, either is
#'   minimized exactly; Satterthwaite's degrees of freedom then come from
#'   the same criterion's derivatives (Kuznetsova et al. 2017), as
#'   lmerTest's do for a fit of either kind. A singular ML fit (no subject
#'   variance) has \eqn{n} degrees of freedom, as lmerTest's, where a
#'   singular REML fit has the linear model's \eqn{n - p}.
#' * *Random slopes.* Kenward and Roger's degrees of freedom and standard
#'   errors are defined for REML fits only, and lmerTest refuses them for
#'   an ML fit; so with random slopes and `reml = FALSE`, `by` must be
#'   `'random'` (and `pairwise`, `at` and `trend` are not available).
#' * *The likelihood.* `log_lik` is \eqn{-1/2} the criterion (for a REML
#'   fit, the REML log-likelihood, as lme4's `logLik()`); `n_params` counts
#'   the fixed effects, the random effects' variance parameters (1 for `(1
#'   | subject)`, 3 for `(day | subject)`, 2 for `(day || subject)`) and
#'   the residual variance; `aic` is \eqn{-2} `log_lik` \eqn{+ 2}
#'   `n_params` and `bic` \eqn{-2} `log_lik` \eqn{+ \log(n)} `n_params`.
#'   A linear model's are `logLik()`'s, `AIC()`'s and `BIC()`'s of its
#'   `lm()` (maximum likelihood, whatever `reml`). Compare REML
#'   likelihoods only between models with the same fixed effects.
#' * *Tests of the random effects* (`by = 'random'`), as lmerTest's
#'   `ranova()`: the model is refitted with the random term reduced or
#'   removed, by the same criterion (REML likelihood-ratio tests for a
#'   REML fit), and twice the difference in log-likelihood is compared
#'   with \eqn{\chi^2} on the difference in the number of parameters. `(1
#'   | subject)` is removed (leaving the linear model); `(day | subject)`
#'   and `(splines::ns(day, 2) | subject)` are reduced to `(1 | subject)`
#'   (2 and 5 degrees of freedom); `(day || subject)`, which lme4 writes as
#'   `(1 | subject) + (0 + day | subject)`, gets a row for each part. A
#'   variance of zero is on the boundary of its possible values, so the
#'   \eqn{\chi^2} p-value is conservative (about twice too large for one
#'   variance; Self & Liang 1987); like lmerTest, these make no correction.
#'   A singular fit's likelihood ratio is 0, with p = 1.
#'
#' **Likelihood-ratio and Wald chi-square tests** (`statistic`; `alpha_lm()`,
#' [da_lm()]). F-tests on Satterthwaite's or Kenward and Roger's degrees of
#' freedom are lmerTest's; many papers instead test the fixed effects of a
#' mixed model with a chi-square (Fox & Weisberg 2019):
#'
#' * `'lrt'`, the likelihood ratio: the model is refitted without the
#'   term (by `'margin'`), without the terms tested (`'joint'`), with the
#'   terms before it (`'terms'`, sequentially) or without any (`'overall'`),
#'   and twice the difference in log-likelihood is compared with
#'   \eqn{\chi^2} on the difference in parameters, as `drop1(fit, test =
#'   'Chisq')` and lme4's `anova(m0, m1, ...)`. Models with different fixed
#'   effects are compared by maximum likelihood, since their REML
#'   likelihoods aren't comparable: a REML fit (`reml = TRUE`) is refitted
#'   by ML for these tests, as lme4's `anova()` and `drop1()` do (so the
#'   tables equal those of `reml = FALSE`; the fit reported, its
#'   coefficients and `log_lik`, stays the REML fit). They are available
#'   with random slopes too.
#' * `'wald'`: \eqn{\chi^2 = (L b)' (L V L')^{-1} (L b)} of the term's
#'   coefficients \eqn{b} with the fit's own \eqn{V}, as `car::Anova(fit,
#'   test.statistic = 'Chisq')` and `car::linearHypothesis(fit, L, test =
#'   'Chisq')` (with random slopes, \eqn{V} is lme4's, not Kenward and
#'   Roger's adjusted one); and z-tests of coefficients, model means and
#'   pairs, with normal p-values and intervals, as `summary()` of an lme4
#'   fit, `confint(method = 'Wald')` and emmeans' `lmer.df =
#'   'asymptotic'`. Per-feature `lmer(REML = FALSE)` fits tested with
#'   `car::Anova()`, as some papers do, are `da_lm(by = 'margin',
#'   statistic = 'wald', reml = FALSE)`.
#' * *car's types.* `'margin'` tests the terms `drop1()` can drop, those
#'   not contained in another term; for those, car's type II and type III
#'   tests are the same. In a model without interactions that is every
#'   term: `car::Anova()`'s default table (type II), and type III's without
#'   its intercept row. car's rows for a term inside an interaction
#'   (`group` in `group * day`) test other hypotheses, not computed here;
#'   `'joint'` tests the term with its interactions. `'terms'` is type I;
#'   mixed models have it only as likelihood ratios (`'wald'` with
#'   `'terms'` is an error).
#' * *Linear models* (no random effects; `reml` changes nothing). R has two
#'   "Chisq" tests of a linear model: `drop1(lm, test = 'Chisq')` and
#'   `lmtest::lrtest()` compare log-likelihoods, \eqn{n \log(RSS_0 /
#'   RSS_1)}, which is `'lrt'`; `anova(m0, m1, test = 'Chisq')`, `anova()`
#'   of a gaussian `glm()` and car's tests scale the change in RSS by the
#'   full model's residual variance, which is `'wald'`, exactly `df` times
#'   the F-test's `f`.
#' * Chi-square tests ignore the uncertainty in the variance estimates that
#'   the F-tests' degrees of freedom allow for, so with few subjects their
#'   p-values are too small (Pinheiro & Bates 2000, for likelihood ratios
#'   of fixed effects). They suit large samples, and reproducing analyses
#'   that used them.
#' * Not available: likelihood ratios of single coefficients, means or
#'   pairs (`'lrt'` with `by = 'onedf'`, `pairwise`, `at` or `trend`: no
#'   reference refits a model per contrast), Wald tests of the random
#'   effects, and Wald tests of a mixed model by `'terms'`.
#'
#' **Paired and stratified tests.** With `subjects`, each subject's two
#' samples are paired, and the tests are of the differences \eqn{d}
#' (`group1`'s value minus `group2`'s), as `wilcox.test(a, b, paired =
#' TRUE, conf.int = TRUE)` and `t.test(a, b, paired = TRUE)` of the
#' subjects' values in the same order. A pair with a missing value is left
#' out of that metric's test.
#'
#' * The signed rank test, as `wilcox.test()` from R 4.6.0: with fewer than
#'   50 pairs, the exact p-value, from the distribution of \eqn{V} over the
#'   \eqn{2^n} signs of the ranks; with ties or zero differences, given
#'   them, the zeros ranked with the others and then left out (Pratt's
#'   ranks, which `v` then sums). With 50 pairs or more, the normal
#'   approximation of the ranks without the zeros, with tie and continuity
#'   corrections. Without ties or zeros and under 50 pairs, the interval is
#'   the exact one (as `wilcox.test()`'s); otherwise, the Walsh averages
#'   that the normal approximation (with continuity correction) doesn't
#'   reject, as order statistics. Where `wilcox.test()` finds the
#'   approximate interval and estimate with [stats::uniroot()], they
#'   differ from these by up to about \eqn{10^{-4}} of the data's scale;
#'   with ties or zeros and under 50 pairs, R 4.6.0 and later invert the
#'   exact test given the ties instead, as for the rank-sum test above.
#' * The paired t-test: the one-sample t-test of the differences.
#'
#' With `strata`, `alpha_wilcoxon()` compares the groups within strata, by
#' one of three tests (`strata_method`), each with the two-sided normal
#' p-value of \eqn{z = (W - E W) / \sqrt{\mathrm{Var}\, W}}, without
#' continuity correction:
#'
#' * `'coin'`, as coin's `wilcox_test(y ~ g | stratum, distribution =
#'   'asymptotic')`: \eqn{W} is the unstratified statistic, from the ranks
#'   \eqn{r} of all the values, and its mean and variance are those of
#'   permutations within the strata: \eqn{E W = \sum_b n_{1b} \bar r_b -
#'   n_1 (n_1 + 1) / 2} and \eqn{\mathrm{Var}\, W = \sum_b n_{1b} n_{2b}
#'   \sum_{i \in b} (r_i - \bar r_b)^2 / (N_b (N_b - 1))}.
#' * `'within'` and `'van_elteren'`: the values are ranked within each
#'   stratum, and the strata's Mann-Whitney \eqn{U_b = R_{1b} - n_{1b}
#'   (n_{1b} + 1) / 2} (\eqn{R_{1b}} `group1`'s rank sum in the stratum)
#'   summed with weights \eqn{w_b} (1, or van Elteren's \eqn{1 / (N_b +
#'   1)}): \eqn{W = \sum_b w_b U_b}, with mean \eqn{\sum_b w_b n_{1b}
#'   n_{2b} / 2} and variance \eqn{\sum_b w_b^2 n_{1b} n_{2b} / 12 \,
#'   ((N_b + 1) - \sum (t^3 - t) / (N_b (N_b - 1)))}.
#'
#' The ranks of all the values carry the strata's differences in level into
#' \eqn{W}, which the permutations within strata then allow for; ranks
#' within strata leave them out, and are the classical stratified test
#' (Hollander, Wolfe & Chicken 2014). Strata with samples of only one group
#' add nothing to the statistic's variance (a message counts them). With
#' one stratum, all three are the unstratified test's normal approximation
#' without continuity correction, with its `w` and `auc`.
#'
#' **Which test.** Wilcoxon's and Kruskal-Wallis' tests need no assumption
#' about the values' distribution; the t-test and linear models assume
#' roughly normal residuals, which Shannon diversity often has and
#' richness less often. Use `alpha_lm()` for covariates, and its random
#' intercept for repeated measures of the same subjects: their values are
#' correlated, and testing them as independent gives p-values that are
#' too small. Alpha diversity depends on sequencing depth, so test values
#' that are comparable across samples ([alpha_div_rarefied()],
#' [hill_standardize()]), or add log depth to the model. For ordered
#' groups (doses, stages): a trend across them, whether the means rise,
#' fall or peak, is [alpha_clme()]'s one-sided test; slopes along a
#' numeric variable are `alpha_lm()`'s `trend`.
#'
#' **Curves over time.** A numeric variable such as `day` enters a model as
#' a straight line: diversity rising or falling at a steady rate. Diversity
#' often does something else, such as dropping after antibiotics and then
#' recovering. A natural spline in `formula`, `splines::ns(day, 3)`, fits a
#' smooth curve instead. A natural spline is a chain of cubic pieces that
#' join smoothly at points called knots, and that is straight beyond the
#' first and last days, so the curve doesn't swing wildly at the ends.
#' `ns(day, 3)` turns `day` into 3 columns of the design (its degrees of
#' freedom: more columns allow more bends), and their coefficients together
#' trace the curve.
#'
#' * `~ group + splines::ns(day, 3)` gives the groups curves of the same
#'   shape, one shifted from the other; `~ group * splines::ns(day, 3)`
#'   gives each group a curve of its own. Add `(1 | subject)` when each
#'   subject was sampled several times.
#' * The spline's coefficients mean little one at a time: test terms as a
#'   whole. Two questions are common:
#'   - *Do the groups' curves differ at all?* `by = 'joint', term =
#'     'group'` tests the group effect and every group-by-spline
#'     coefficient together, in one F-test with one p-value. It is the
#'     question to ask first.
#'   - *Do they differ in shape?* `by = 'margin'`, the default, tests the
#'     interaction `group:splines::ns(day, 3)` alone: whether the curves differ beyond
#'     one being shifted from the other.
#'
#'   In simulated studies where both groups shared one curve (each subject
#'   sampled on 6 days, a random intercept per subject),
#'   `by = 'joint'` with `(1 | subject)` reported a difference 5.3% of the
#'   time with 6 subjects and 5.6% with 12 (a correct test: 5%). A
#'   likelihood-ratio test of the same question, which `anova()` of two
#'   `lme4::lmer()` fits gives, reported one 12.6% and 8.5% of the time,
#'   and the same F-test without `(1 | subject)`, treating every sample as
#'   a different subject, 21% and 18%. When each subject's curve also
#'   tilted its own way, which a random intercept doesn't describe,
#'   `by = 'joint'` reported a difference about 9% of the time.
#'   With `(day | subject)` (see "Random slopes" below), it reported one
#'   3.9% of the time with 6 subjects and 5.3% with 12.
#' * Each degree of freedom is one more coefficient for every group, so
#'   with few subjects keep it small: 2 to 4.
#' * `splines` comes with R. Write `splines::ns()`, or call
#'   `library(splines)` first.
#' * *`ns()` here or a GAM?* `ns()` in `alpha_lm()` fixes the curvature in
#'   advance, with exact F- and t-tests: best with few time points. For
#'   many time points or a long gradient, where the data should choose the
#'   smoothness, or for counts and proportions, [alpha_gam()] fits mgcv's
#'   GAMs (`s(day)`), whose tests of curves are approximate.
#'
#' **Model means, slopes and pairs** (`alpha_lm()`). `pairwise = TRUE`
#' compares the groups within the one fitted model, as emmeans does. Each
#' group's *model mean* is the model's prediction for that group, with the
#' other variables held at the same values for every group: a numeric
#' variable at its mean, a categorical one averaged over its levels (each
#' level counting equally). The `means` attribute lists these means, and
#' the `pairwise` attribute their differences.
#'
#' * *When the difference changes over time.* With `~ group * day` or `~
#'   group * splines::ns(day, 3)`, the groups' difference depends on the
#'   day. It is then taken at the median day, or at the days `at` gives:
#'   `at = c(7, 28)` gives a row per pair and day, with a `day` column. The
#'   p-values are adjusted over all those rows. When `groups` interacts
#'   with a categorical variable (`~ group * diet`), choose its levels with
#'   `at = list(diet = 'high')`.
#' * *Slopes.* `trend = 'day'` compares how fast each group changes per
#'   day, rather than its level: the slope of its curve, taken at the
#'   median day or at `at`. A straight line (`~ group * day`) has one slope
#'   per group, the same on every day, and no `day` column.
#' * *One curve.* Without `groups`, or with `pairwise = FALSE`, `at` alone
#'   gives the curve's means (or with `trend`, slopes) at those days, in
#'   the `means` attribute.
#' * *A value other than zero.* `mu` and `alternative` test against `mu`,
#'   one- or two-sided: the coefficients (`by = 'onedf'`), the means, and
#'   the pairs.
#' * *Effect size.* `cohen_d` is the difference divided by the residual
#'   standard deviation: how many "noise widths" apart the groups are. For
#'   a model of two groups alone, it is `alpha_ttest(var_equal = TRUE)`'s
#'   `cohen_d`.
#'
#' In simulated studies where both groups shared one curve (6 or 12
#' subjects, each sampled on 6 days, a random intercept per subject), with
#' `(1 | subject)` the pairs on day 7 or day 21 reported a difference 5.0%
#' to 5.7% of the time (a correct test: 5%), and the pairs of slopes 4.8% to
#' 5.2%. Without `(1 | subject)`, treating every sample as a different
#' subject, the pairs reported one 10% to 13% of the time, and the slopes
#' under 1% (a test that rarely finds anything, even when it is there).
#' When each subject's curve also tilted its own way, which a random
#' intercept doesn't describe, the rates ranged from 3.5% to 7.4%; with
#' `(day | subject)`, from 5.2% to 5.4% for the pairs on a day and 4.8% to
#' 5.4% for the slopes.
#'
#' **Random slopes** (`alpha_lm()`, [da_lm()]). A random intercept lets each
#' subject sit higher or lower than the rest, but every subject still
#' follows its group's curve. Often each subject also changes at a rate of
#' its own: one recovers faster than another. `(day | subject)` lets each
#' subject's line tilt as well (its *random slope*), and estimates how much
#' the subjects' intercepts and slopes vary, and how the two go together
#' (their correlation). The forms:
#'
#' * `(day | subject)`, the same as `(1 + day | subject)`: an intercept and a
#'   slope per subject, correlated.
#' * `(day || subject)`: the same, uncorrelated (one parameter fewer).
#' * `(splines::ns(day, 2) | subject)`: a curve per subject, rather than a
#'   line. Each degree of freedom adds a random column per subject, and
#'   with it more variances and correlations to estimate: at most 4 columns
#'   with the intercept.
#'
#' The variable must be numeric, the intercept is always included (`0 +` is
#' an error), and there must be more samples than random effects (subjects
#' times columns), as lme4 requires.
#'
#' *Degrees of freedom.* With random slopes, Satterthwaite's degrees of
#' freedom (used for `(1 | subject)`) make the F-tests of several
#' coefficients too generous: in the simulated studies above, the test of
#' whole curves reported a difference 8% to 9% of the time. Kenward and
#' Roger's correct it, also widening the standard errors a little for the
#' uncertainty in the estimated variances. With them, the test of whole
#' curves reported a difference 3.9% of the time with 6 subjects and 5.3%
#' with 12 (`(day || subject)`: 4.7% and 5.2%); when the subjects had no
#' slopes of their own, 2.5% and 3.7% (a little cautious, and closer to 5%
#' with `(1 | subject)`).
#' Models with only `(1 | subject)` keep Satterthwaite's, so their results
#' don't change.
#'
#' *Boundary (singular) fits.* With few subjects, the best fit often puts a
#' variance at zero or a correlation at -1 or 1: the data can't tell the
#' subjects' slopes apart from noise. In the simulations above, 38% of the
#' fits of `(day | subject)` with 6 subjects were on the boundary and 11%
#' with 12 (`(day || subject)`: 20% and 4%); when the subjects had no slopes
#' of their own, about two thirds.
#' Such a fit is lme4's estimate too, and its tests are still valid; it is
#' flagged in `random_effects`' `singular` column (as `lme4::isSingular()`),
#' without a warning. Consider `(day || subject)`, or `(1 | subject)`, when
#' most metrics are singular.
#'
#' The fits are those of `lm()` and `lme4::lmer()` with the same formula,
#' with one difference: the knots (by default at quantiles of `day`) are
#' placed once, on the samples tested, and every metric shares them. So a
#' metric with missing values keeps the other metrics' knots, where `lm()`
#' would place them on that metric's samples alone; and samples left out for
#' missing metadata are left out before the knots are placed, where `lm()`
#' places them first.
#'
#' **Differences from other implementations.**
#'
#' * dunn.test reports one-sided p-values, \eqn{P(Z \ge |z|)}, unless
#'   `altp = TRUE`; these are two-sided, as FSA's and scikit-posthocs'.
#' * QIIME 2's `alpha-group-significance` adjusts the pairs' p-values with
#'   Benjamini-Hochberg (`p_adjust = 'BH'`); the default here is Holm's.
#' * emmeans' default degrees of freedom for mixed models are
#'   Kenward-Roger's; with `(1 | subject)` these are Satterthwaite's
#'   (`lmer.df = 'satterthwaite'`), and with random slopes Kenward-Roger's.
#' * lme4 fits random slopes with a derivative-free optimizer, which stops
#'   when the deviance changes by less than about \eqn{10^{-6}}, and on the
#'   boundary sometimes short of the best fit (with a warning that it
#'   failed to converge). These fits use the deviance's exact gradient and
#'   two starting points, and reach lme4's deviance or a lower one; so
#'   their estimates differ from lme4's by about \eqn{10^{-6}}, and by more
#'   where lme4 stopped short (in the simulations above, a sixth to a third
#'   of the studies, by more than \eqn{10^{-6}} in the deviance).
#' * lme4 warns of a boundary fit ("boundary (singular) fit"); here it is
#'   the `singular` column of `random_effects`.
#' * lmerTest's `ranova()` accepts any random part; `by = 'random'` takes
#'   mieco's one random term, and with `||` only one variable's slope
#'   (mieco's `(splines::ns(day, 2) || subject)` makes every random column
#'   independent, which lme4's `||` doesn't, so lme4 has no such model).
#' * emmeans holds a numeric variable that `groups` interacts with at its
#'   mean, and averages over a categorical one (with a note that the
#'   results may mislead); here the first is at its median, and the second
#'   must be chosen with `at`.
#' * emmeans' `emtrends()` takes a slope as the change over a small step,
#'   `(f(x + h) - f(x)) / h`, which for a curve is off by about \eqn{h
#'   f''(x) / 2} (about \eqn{10^{-7}} of the slope of a 28-day spline);
#'   these slopes are exact to rounding (Richardson's extrapolation of
#'   central differences).
#' * The values that `at` doesn't set, such as other variables' means, come
#'   from all the samples tested, for every metric; emmeans, fitted to one
#'   metric with missing values, uses that metric's samples alone.
#' * rbiom's `adiv_stats()` adjusts the p-values of its whole table, and
#'   compares pairs by refitting the model to each pair's samples.
#'
#' **Computation.** Each metric is a task of its own in C (the ranks, the
#' Hodges-Lehmann order statistics, selected from the \eqn{n_1 n_2}
#' differences without forming them, and the least-squares and REML
#' fits), so results are identical for any number of `cpus`. The p-values
#' are those of base R to rounding (about \eqn{10^{-12}}).
#'
#' @references
#' `r mieco_refs('bates2015', 'dunn1964', 'fai1996', 'fox2019', 'hollander2014', 'kenward1997', 'kruskal1952', 'kuznetsova2017', 'pinheiro2000', 'self1987', 'tomczak2014', 'vanelteren1960')`
#'
#' @seealso [alpha_test()], [alpha_div()], [alpha_test_plots],
#'   [alpha_gam()] for generalized additive models (mgcv),
#'   [alpha_clme()] for order-restricted trend tests across ordered groups,
#'   [da_wilcoxon()] for the same tests of each feature of a count table.
#'
#' @export
#' @examples
#'     # Shannon diversity and richness of 24 samples in three groups.
#'     set.seed(1)
#'     counts <- matrix(rpois(24 * 30, 3), 24, 30)
#'     rownames(counts) <- paste0('S', 1:24)
#'     meta <- data.frame(
#'       row.names = rownames(counts),
#'       diet      = rep(c('A', 'B', 'C'), each = 8),
#'       subject   = rep(paste0('P', 1:8), 3),
#'       age       = rep(round(runif(8, 20, 60)), 3) )
#'     counts[meta$diet == 'C', 1:8] <- 0
#'     adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)
#'
#'     # Two groups.
#'     alpha_wilcoxon(adiv, 'diet', meta, contrast = c('A', 'C'))
#'
#'     # Every pair of groups.
#'     alpha_ttest(adiv, 'diet', meta, pairwise = TRUE)
#'
#'     # The same 8 subjects on every diet: paired tests.
#'     alpha_wilcoxon(adiv, 'diet', meta, contrast = c('A', 'C'), subjects = 'subject')
#'     alpha_ttest(adiv, 'diet', meta, pairwise = TRUE, subjects = 'subject')
#'
#'     # Samples sequenced in two runs: compared within each run.
#'     run <- rep(c('run1', 'run2'), 12)
#'     alpha_wilcoxon(adiv, 'diet', meta, contrast = c('A', 'C'), strata = run)
#'
#'     # All groups, with Dunn's tests of each pair.
#'     res <- alpha_kruskal(adiv, 'diet', meta, pairwise = TRUE)
#'     res
#'     plot(res, metric = 'observed')
#'
#'     # A linear model: an F-test of each term given the others (as
#'     # drop1(), the default), or sequential F-tests (as anova()).
#'     alpha_lm(adiv, ~ diet + age, meta)
#'     alpha_lm(adiv, ~ diet + age, meta, by = 'terms')
#'
#'     # Repeated measures of each subject: a random intercept.
#'     alpha_lm(adiv, ~ diet + age + (1 | subject), meta, term = 'diet', pairwise = TRUE)
#'
#'     # Fitted by maximum likelihood: does the subject matter (as
#'     # lmerTest's ranova())? Then the F-tests, and the likelihood.
#'     alpha_lm(adiv, ~ diet + age + (1 | subject), meta, by = 'random', reml = FALSE)
#'     res <- alpha_lm(adiv, ~ diet + age + (1 | subject), meta, reml = FALSE)
#'     attr(res, 'aic')
#'
#'     # Chi-square tests of the terms: likelihood ratios (as drop1(test =
#'     # 'Chisq')), and Wald's (as car::Anova()); z-tests of the pairs.
#'     alpha_lm(adiv, ~ diet + age + (1 | subject), meta, by = 'margin',
#'              statistic = 'lrt', reml = FALSE)
#'     alpha_lm(adiv, ~ diet + age + (1 | subject), meta, by = 'margin',
#'              statistic = 'wald', reml = FALSE)
#'     res <- alpha_lm(adiv, ~ diet + age + (1 | subject), meta, term = 'diet',
#'                     pairwise = TRUE, statistic = 'wald')
#'     attr(res, 'pairwise')
#'
#'     # A numeric variable.
#'     alpha_cor(adiv, 'age', meta)
#'
#'     # Curves over time: 10 subjects in two groups, each sampled on six
#'     # days. Each group gets a curve of its own (a natural spline with 3
#'     # degrees of freedom), and each subject a random intercept. First:
#'     # do the groups' curves differ at all? Then: do they differ in shape
#'     # (the interaction's row)?
#'     long <- data.frame(
#'       subject = rep(paste0('P', 1:10), each = 6),
#'       group   = factor(rep(c('ctrl', 'abx'), each = 30), c('ctrl', 'abx')),
#'       day     = rep(c(0, 3, 7, 14, 21, 28), 10) )
#'     dip     <- ifelse(long$group == 'abx', -sin(pi * pmin(long$day, 21) / 21), 0)
#'     shannon <- 3 + dip + rnorm(10)[rep(1:10, each = 6)] / 3 + rnorm(60) / 4
#'     curves <- ~ group * splines::ns(day, 3) + (1 | subject)
#'     alpha_lm(shannon, curves, long, term = 'group', by = 'joint')
#'     alpha_lm(shannon, curves, long)
#'
#'     # Then: on which days do the groups differ? And on day 7, is
#'     # diversity changing faster in one group than the other?
#'     res <- alpha_lm(shannon, curves, long, term = 'group', pairwise = TRUE, at = c(7, 21, 28))
#'     attr(res, 'pairwise')
#'     res <- alpha_lm(shannon, curves, long, term = 'group', pairwise = TRUE, at = 7, trend = 'day')
#'     attr(res, 'means')
#'
#'     # Each subject its own slope as well: Kenward-Roger's degrees of
#'     # freedom, and the subjects' standard deviations and correlation.
#'     slopes <- ~ group * splines::ns(day, 3) + (day | subject)
#'     res <- alpha_lm(shannon, slopes, long, term = 'group', by = 'joint')
#'     res
#'     attr(res, 'random_effects')
#'
alpha_wilcoxon <- function (
    x, groups, data = NULL, contrast = NULL, pairwise = FALSE,
    subjects = NULL, strata = NULL, strata_method = c('coin', 'within', 'van_elteren'),
    p_adjust = 'holm', conf_level = 0.95, split = NULL,
    split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  mieco_begin('alpha_wilcoxon')
  if (split_given(split, split_adjust)) return (split_run(environment()))

  if (missing(groups)) groups <- NULL
  p_given  <- !missing(p_adjust)
  sm_given <- !missing(strata_method)
  alpha_two_sample(environment(), 'alpha_wilcoxon', alpha_label(substitute(x)))
}


#' @rdname alpha_wilcoxon
#' @export
alpha_ttest <- function (
    x, groups, data = NULL, contrast = NULL, var_equal = FALSE,
    pairwise = FALSE, subjects = NULL, p_adjust = 'holm', conf_level = 0.95,
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  mieco_begin('alpha_ttest')
  if (split_given(split, split_adjust)) return (split_run(environment()))

  if (missing(groups)) groups <- NULL
  p_given <- !missing(p_adjust)
  alpha_two_sample(environment(), 'alpha_ttest', alpha_label(substitute(x)))
}


#' @rdname alpha_wilcoxon
#' @export
alpha_kruskal <- function (
    x, groups, data = NULL, pairwise = FALSE, posthoc = 'dunn',
    p_adjust = 'holm', split = NULL, split_adjust = c('all', 'level'),
    cpus = n_cpus() ) {
  mieco_begin('alpha_kruskal')
  if (split_given(split, split_adjust)) return (split_run(environment()))

  if (missing(groups)) groups <- NULL
  p_given  <- !missing(p_adjust)
  ph_given <- !missing(posthoc)
  alpha_kruskal_fit(environment(), alpha_label(substitute(x)))
}


#' @rdname alpha_wilcoxon
#' @export
alpha_lm <- function (
    x, formula = NULL, data = NULL, groups = NULL, term = NULL, by = 'margin',
    pairwise = FALSE, at = NULL, trend = NULL, p_adjust = 'holm', mu = 0,
    alternative = 'two.sided', conf_level = 0.95, statistic = c('f', 'lrt', 'wald'),
    reml = TRUE, split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  mieco_begin('alpha_lm')
  if (split_given(split, split_adjust)) return (split_run(environment()))
  groups <- da_term(formula, groups, term)

  p_given  <- !missing(p_adjust)
  alpha_lm_fit(environment(), alpha_label(substitute(x)))
}


#' @rdname alpha_wilcoxon
#' @export
alpha_cor <- function (
    x, groups, data = NULL, method = 'spearman', conf_level = 0.95,
    p_adjust = 'holm', split = NULL, split_adjust = c('all', 'level'),
    cpus = n_cpus() ) {
  mieco_begin('alpha_cor')
  if (split_given(split, split_adjust)) return (split_run(environment()))
  if (!missing(p_adjust))
    stop_input('`p_adjust` is only used with `split`.', arg = 'p_adjust')

  if (missing(groups)) groups <- NULL
  alpha_cor_fit(environment(), alpha_label(substitute(x)))
}



#------------------------------------------------------------------------------
# Input.
#------------------------------------------------------------------------------

# A vector's metric label: its variable name, or 'x'.
alpha_label <- function (expr) {
  if (is.name(expr)) as.character(expr) else 'x'
}


# `x` as an n x m double matrix, NaN where not finite. Returns list(X,
# metrics, samples).
alpha_values <- function (x, xname) {

  bad <- function () stop_input(
    '`x` must be a numeric vector with one value per sample, or a numeric ',
    'matrix or data frame with a row per sample and a column per metric.', arg = 'x' )

  if (is.data.frame(x)) {
    if (!length(x) || !all(vapply(x, is.numeric, logical(1)))) bad()
    samples <- if (.row_names_info(x) > 0) rownames(x) else NULL
    metrics <- names(x)
    X <- matrix(as.double(unlist(x, use.names = FALSE)), nrow(x), length(x))
  }
  else if (is.matrix(x)) {
    if (!is.numeric(x)) bad()
    samples <- rownames(x)
    metrics <- colnames(x)
    X <- matrix(as.double(x), nrow(x), ncol(x))
  }
  else if (is.atomic(x) && is.null(dim(x)) && is.numeric(x)) {
    # The values of alpha_div() and the metric functions name their metric
    # (?mieco_alpha); other vectors are named for their variable.
    samples <- names(x)
    metrics <- if (is_mieco(x, 'alpha')) attr(x, 'method', exact = TRUE) else xname
    X <- matrix(as.double(x), ncol = 1L)
  }
  else bad()

  if (ncol(X) < 1L) stop_input('`x` must have at least one metric (column).', arg = 'x')
  if (nrow(X) < 2L) stop_input('`x` must have at least two samples.', arg = 'x')

  if (is.null(metrics)) metrics <- as.character(seq_len(ncol(X)))
  blank <- is.na(metrics) | !nzchar(metrics)
  metrics[blank] <- as.character(which(blank))
  if (!is.null(samples) && (anyNA(samples) || anyDuplicated(samples))) {
    if (anyDuplicated(samples))
      stop_input('`x` has duplicate sample names.', arg = 'x')
    samples <- NULL
  }

  X[!is.finite(X)] <- NaN
  list(X = X, metrics = as.character(metrics), samples = samples)
}


# `data` as a data frame (a vector becomes its column `group`), or NULL.
alpha_data <- function (data) {
  if (is.null(data)) return (NULL)
  if (is.null(dim(data)) && is.atomic(data)) {
    nms  <- names(data)
    data <- data.frame(group = data, stringsAsFactors = FALSE)
    if (!is.null(nms) && !anyDuplicated(nms) && !anyNA(nms)) rownames(data) <- nms
  }
  if (!is.data.frame(data)) {
    if (!is.matrix(data))
      stop_input('`data` must be a data.frame, matrix, vector, or factor.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE)
  }
  data
}


# The variable `groups` (a column name of `data`, or values) for each
# sample of `x`. Returns list(values (one per sample, NA kept), name (the
# column's name, or NULL), data (aligned with the samples, or NULL)).
alpha_variable <- function (groups, data, n, samples) {

  if (is.null(groups))
    stop_input('`groups` is required: one value per sample, or a column name of `data`.', arg = 'groups')
  if (!is.atomic(groups) || !is.null(dim(groups)))
    stop_input(
      '`groups` must be a vector or factor with one value per sample, ',
      'or the name of a column of `data`.', arg = 'groups' )

  data <- alpha_data(data)
  idx  <- NULL
  if (!is.null(data)) {
    dn  <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx <- match_rows(samples, n, dn, nrow(data), ref = '`x`')
  }

  val  <- per_sample(groups, 'groups', data, idx, samples, n, ref = '`x`')
  name <- if (!is.null(data) && is.character(groups) && length(groups) == 1L &&
              groups %in% names(data)) groups

  val <- alpha_na_level(val)

  list(values = val, name = name, data = if (!is.null(data)) data[idx, , drop = FALSE])
}


# A factor's NA level (from addNA()) is a group like any other: "NA".
alpha_na_level <- function (val) {
  if (is.factor(val) && anyNA(levels(val))) {
    lev <- levels(val)
    lev[is.na(lev)] <- make.unique(c(lev[!is.na(lev)], 'NA'))[[sum(!is.na(lev)) + 1L]]
    levels(val) <- lev
  }
  val
}


# Samples with NA left out, with a warning naming `what`. Returns the
# logical vector of samples kept.
alpha_keep <- function (miss, what) {
  if (any(miss))
    warning(  # nocov start: na_rule() has left out the samples with NA before
      sum(miss), ' sample', if (sum(miss) > 1) 's', ' with a missing value ',
      '(NA) in ', what, if (sum(miss) > 1) ' were' else ' was', ' left out.',
      call. = FALSE )  # nocov end
  !miss
}


# One warning per metric with missing (non-finite) values.
alpha_missing_warning <- function (X, metrics) {
  nm <- colSums(is.na(X))
  for (j in which(nm > 0))
    warning(
      'Metric "', metrics[[j]], '": ', nm[[j]], ' sample', if (nm[[j]] > 1) 's',
      ' with a missing or non-finite value (NA, NaN, or Inf) ',
      if (nm[[j]] > 1) 'were' else 'was', ' left out of its test.', call. = FALSE )
}


# A categorical variable as a factor: a factor's levels (those used), FALSE
# before TRUE, or sorted values.
alpha_factor <- function (v) {
  if (is.factor(v)) return (droplevels(v))
  lev <- sort(unique(v), method = 'radix')
  factor(v, levels = lev, labels = as.character(lev))
}


alpha_conf_level <- function (v) {
  if (!is.numeric(v) || length(v) != 1L || is.na(v) || !(v > 0 && v < 1))
    stop_input('`conf_level` must be a single number strictly between 0 and 1.', arg = 'conf_level')
  as.double(v)
}


alpha_flag <- function (v, arg) {
  if (!isTRUE(v) && !isFALSE(v)) stop_input('`', arg, '` must be TRUE or FALSE.', arg = arg)
  v
}


# p.adjust() over the non-NaN p-values of each metric (`by`, its index).
alpha_adjust <- function (p, by, method) {
  out <- p
  for (k in unique(by)) {
    i  <- which(by == k & !is.na(p))
    # (Sidak's is the correlograms' own, not one of p.adjust()'s.)
    if (length(i)) out[i] <- if (method == 'sidak') 1 - (1 - p[i]) ^ length(i) else stats::p.adjust(p[i], method)
  }
  out
}


# Rows of a table built one comparison (pair, term) at a time, each a data
# frame with a row per metric, reordered by metric, then comparison.
alpha_rows <- function (parts) {
  out <- do.call(rbind, parts)
  m   <- nrow(parts[[1]])
  ord <- order(rep(seq_len(m), length(parts)), rep(seq_along(parts), each = m))
  out <- out[ord, , drop = FALSE]
  rownames(out) <- NULL
  out
}


# Double columns' NA as NaN.
alpha_nan <- function (df) {
  for (j in seq_along(df)) if (is.double(df[[j]])) df[[j]][is.na(df[[j]])] <- NaN
  df
}


# The result: `method`, then the given attributes in order, then `.mieco`,
# with the plots that its first metric has (alpha_plot_choices()).
alpha_result <- function (out, id, ..., .name = NULL) {
  out   <- alpha_nan(out)
  attrs <- list(...)
  attr(out, 'method') <- id
  for (a in names(attrs)) if (!is.null(attrs[[a]])) attr(out, a) <- attrs[[a]]
  vals  <- attr(out, 'values', exact = TRUE)
  first <- colnames(vals$x)[1]
  plots <- if (is.null(vals) || is.null(first)) character(0) else alpha_plot_choices(out, id, first)  # nocov: every test gives its values
  # Its default title: "Kruskal-Wallis Test of Shannon Diversity Index".
  mets  <- if (!is.null(vals)) colnames(vals$x)
  names <- alpha_metric_name(mets)
  auto  <- title_of(if (is.null(.name)) alpha_method_name(id) else .name,
                    if (length(names)) paste(names, collapse = ', '))
  new_mieco(out, c(id, 'alpha_test'), plots = plots, base = 'data.frame', auto_title = auto)
}


# The common part of the group tests: the values, the groups (NA left
# out), checks. `extra` names further per-sample arguments of env
# (`subjects`, `strata`), read by the same rule. Returns list(X, metrics,
# groups (factor, or numeric for alpha_cor()), name, extra (their values,
# for the samples kept)).
alpha_group_input <- function (env, xname, categorical = TRUE, extra = character(0)) {

  validate_cpus(env)
  na_rule(env, 'x', c('groups', extra))
  vals <- alpha_values(env$x, xname)
  n    <- nrow(vals$X)
  var  <- alpha_variable(env$groups, env$data, n, vals$samples)
  ex   <- lapply(stats::setNames(extra, extra), function (v)
    sample_values(env[[v]], v, env$data, n, vals$samples, '`x`') )

  keep <- alpha_keep(is.na(var$values),
    if (is.null(var$name)) '`groups`' else paste0('`data` column ', name_list(var$name)) )  # nocov: read only for alpha_keep()'s warning, which na_rule() forestalls
  for (v in extra) if (!is.null(ex[[v]]))
    keep <- keep & alpha_keep(is.na(ex[[v]]) & keep, paste0('`', v, '`'))
  ex <- lapply(ex, function (v) if (!is.null(v)) v[keep])
  X <- vals$X[keep, , drop = FALSE]
  g <- var$values[keep]

  if (categorical) {
    g <- alpha_factor(g)
    if (nlevels(g) < 2L)
      stop_input('`groups` must have at least two different values.', arg = 'groups')
  }
  else if (!is.numeric(g) || is.factor(g)) {
    stop_input(
      '`groups` must be numeric for a correlation; for categorical groups, ',
      'use alpha_wilcoxon(), alpha_kruskal(), or alpha_lm().', arg = 'groups' )
  }

  alpha_missing_warning(X, vals$metrics)
  list(X = X, metrics = vals$metrics, groups = g, name = var$name, extra = ex)
}



#------------------------------------------------------------------------------
# alpha_wilcoxon() and alpha_ttest().
#------------------------------------------------------------------------------
alpha_two_sample <- function (env, id, xname) {

  ttest <- id == 'alpha_ttest'
  conf_level <- alpha_conf_level(env$conf_level)
  pairwise   <- alpha_flag(env$pairwise, 'pairwise')
  p_method   <- pairwise_method(pairwise, env$p_adjust, env$p_given)
  if (ttest) var_equal <- alpha_flag(env$var_equal, 'var_equal')
  mode <- two_sample_mode(env)
  if (ttest && mode$type == 'paired' && var_equal)
    stop_input(
      '`var_equal` is for two independent groups: a paired t-test has one ',
      'variance, of the differences.', arg = 'var_equal' )

  inp <- alpha_group_input(env, xname, extra = switch(mode$type, paired = 'subjects', strata = 'strata'))
  X   <- inp$X
  g   <- inp$groups
  lev <- levels(g)
  m   <- ncol(X)


  #--------------------------------------------------------
  # The comparisons: each a side per sample (1, 2, or 0).
  #--------------------------------------------------------
  if (pairwise) {
    if (!is.null(env$contrast))
      stop_input('Give `contrast` or `pairwise = TRUE`, not both.')
    combos <- utils::combn(length(lev), 2L)
    gi     <- as.integer(g)
    sides  <- lapply(seq_len(ncol(combos)), function (k)
      ifelse(gi == combos[1, k], 1L, ifelse(gi == combos[2, k], 2L, 0L)) )
    g1 <- lev[combos[1, ]]
    g2 <- lev[combos[2, ]]
    contrast <- NULL
  }
  else {
    if (is.null(env$contrast) && length(lev) > 2L)
      stop_input(
        '`groups` has ', length(lev), ' groups: give `contrast = c(group1, ',
        'group2)` to compare two of them, or `pairwise = TRUE` to compare ',
        'every pair, or test them all with alpha_kruskal().', arg = 'groups' )
    ct <- if (is.null(env$contrast)) dirmult_contrast(g, lev[1:2]) else dirmult_contrast(g, env$contrast)
    sides    <- list(ct$side)
    g1       <- ct$contrast[[1]]
    g2       <- ct$contrast[[2]]
    contrast <- c(group1 = g1, group2 = g2)
  }


  #--------------------------------------------------------
  # Each comparison, every metric at once.
  #--------------------------------------------------------
  warned <- character(0)
  parts <- lapply(seq_along(sides), function (k) {

    side <- sides[[k]]
    if (mode$type != 'unpaired') {
      base <- data.frame(
        metric = inp$metrics, group1 = rep(g1[[k]], m), group2 = rep(g2[[k]], m),
        stringsAsFactors = FALSE )
      return (cbind(base, alpha_two_sample_more(X, side, mode, inp$extra, g1[[k]], g2[[k]], ttest, conf_level, env$cpus)))
    }
    st   <- two_sample_stats(X, side, ttest, if (ttest) var_equal, conf_level, env$cpus)

    base <- data.frame(
      metric = inp$metrics,
      group1 = rep(g1[[k]], m),
      group2 = rep(g2[[k]], m),
      n1     = as.integer(st$n1),
      n2     = as.integer(st$n2),
      stringsAsFactors = FALSE )

    if (ttest) {
      if (!var_equal) for (s in 1:2) {
        lab <- if (s == 1L) g1[[k]] else g2[[k]]
        if (sum(side == s) == 1L && !lab %in% warned) {
          warned <<- c(warned, lab)
          warning(
            'Group "', lab, '" has a single sample, so no variance: Welch\'s ',
            '`t`, p-values and intervals with it are NaN.', call. = FALSE )
        }
      }
      return (cbind(base, data.frame(
        st[c('mean1', 'mean2', 'diff', 'ci_lower', 'ci_upper', 't', 'dof', 'cohen_d', 'p_value')] )))
    }

    hl <- alpha_hodges_lehmann(X, side, st$n1, st$n2, st$exact, conf_level, env$cpus)
    cbind(base, data.frame(
      w              = st$w,
      auc            = st$auc,
      median_diff    = st$median_diff,
      location_shift = hl[, 1],
      ci_lower       = hl[, 2],
      ci_upper       = hl[, 3],
      p_value        = st$p_value ))
  })

  out <- alpha_rows(parts)
  if (pairwise)
    out$p_adjusted <- alpha_adjust(out$p_value, rep(seq_len(m), each = length(sides)), p_method)

  alpha_result(
    out, id,
    n_samples  = nrow(X),
    contrast   = contrast,
    var_equal  = if (ttest && mode$type != 'paired') var_equal,
    paired     = if (mode$type == 'paired') TRUE,
    strata_method = if (mode$type == 'strata') STRATA_METHODS[[mode$method + 1L]],
    conf_level = if (mode$type != 'strata' || ttest) conf_level,
    p_adjust   = p_method,
    values     = list(x = alpha_x(X, inp$metrics), groups = g, name = inp$name),
    .name      = two_sample_name(id, mode) )
}


# A two-sample test's name as its arguments make it: "Wilcoxon Signed-Rank
# Test" for alpha_wilcoxon(subjects = ), ...; NULL for the registry's.
two_sample_name <- function (id, mode) {
  wilcoxon <- id %in% c('alpha_wilcoxon', 'da_wilcoxon')
  switch(mode$type,
    paired = if (wilcoxon) 'Wilcoxon Signed-Rank Test' else 'Paired t-test',
    strata = c('Stratified Wilcoxon Rank-Sum Test', 'Stratified Wilcoxon Rank-Sum Test (Ranks Within Strata)',
               'van Elteren Test')[[mode$method + 1L]],
    NULL )
}


# The columns of a paired or stratified comparison (after metric, group1,
# group2), every metric at once.
alpha_two_sample_more <- function (X, side, mode, extra, g1, g2, ttest, conf_level, cpus) {

  if (mode$type == 'strata') {
    blk <- strata_index(side, extra$strata, g1, g2)
    sv  <- strat_values(.Call(C_strat_tests, X, as.integer(side), blk, mode$method, cpus))
    return (data.frame(
      n1 = as.integer(sv$n1), n2 = as.integer(sv$n2), w = sv$w, z = sv$z,
      auc = sv$auc, median_diff = sv$median_diff, p_value = sv$p ))
  }

  pr  <- paired_index(side, extra$subjects, g1, g2)
  res <- .Call(C_paired_tests, X, pr$i1, pr$i2, if (ttest) 2L else 1L, NULL, cpus)

  if (ttest) {
    tt <- paired_t_values(res, conf_level)
    return (data.frame(
      n_pairs = as.integer(res[, 1]), mean1 = res[, 4], mean2 = res[, 5],
      diff = tt$diff, ci_lower = tt$ci_lower, ci_upper = tt$ci_upper, t = tt$t,
      dof = tt$dof, cohen_d = tt$diff / tt$sd, p_value = tt$p ))
  }

  sr <- signrank_p(res)
  hl <- paired_hodges_lehmann(X, pr, res[, 1], res[, 11], sr$exact, conf_level, cpus)
  data.frame(
    n_pairs = as.integer(res[, 1]), v = sr$v, median_diff = res[, 10],
    pseudo_median = hl[, 1], ci_lower = hl[, 2], ci_upper = hl[, 3], p_value = sr$p )
}


# The two-sample statistics of alpha_wilcoxon(), alpha_ttest(),
# da_wilcoxon() and da_ttest(), per column of `Y`: the values (n x m, NaN
# missing), or for the da_ tests the counts table, list(counts, margin,
# norm, pseudocount), normalized by feature in C. `side` gives each sample's
# side (1, 2, or 0: left out). Returns a list of m-vectors: n1, n2 and
# `mean` (of the values of both sides); for Wilcoxon's test w, auc,
# median_diff, p_value and `exact` (the exact no-ties branch); for the
# t-test mean1, mean2, diff, ci_lower, ci_upper, t, dof, pooled_sd, cohen_d
# and p_value.
two_sample_stats <- function (Y, side, ttest, var_equal, conf_level, cpus) {

  if (!is.list(Y)) Y <- list(Y, 1L, 0L, 0)
  res <- .Call(C_da_tests, Y[[1]], Y[[2]], Y[[3]], Y[[4]], side, if (ttest) 2L else 1L, cpus)
  m1  <- res[, 1]
  m2  <- res[, 2]

  if (ttest) {
    tt   <- da_ttest_values(res, var_equal, conf_level)
    diff <- res[, 3] - res[, 4]
    return (list(
      n1 = m1, n2 = m2, mean1 = res[, 3], mean2 = res[, 4], diff = diff,
      ci_lower = tt$ci_lower, ci_upper = tt$ci_upper, t = tt$t, dof = tt$dof,
      pooled_sd = tt$pooled_sd, cohen_d = diff / tt$pooled_sd, p_value = tt$p,
      mean = res[, 7] ))
  }

  wp <- da_wilcox_p(res)
  list(
    n1 = m1, n2 = m2, w = wp$w, auc = wp$w / (m1 * m2),
    median_diff = res[, 5] - res[, 6], p_value = wp$p, exact = wp$exact,
    mean = res[, 9] )
}


# The values as kept, with the metrics' names.
alpha_x <- function (X, metrics) {
  colnames(X) <- metrics
  X
}


# The Hodges-Lehmann estimate (the median of the n1 n2 differences) and
# its interval, as order statistics of the differences. Exact without
# ties when both sides are under 50 (as wilcox.test() from R 4.6.2, from
# mieco's own distribution: wilcox_ci_rank()); otherwise the shifts that
# the normal approximation, with its continuity correction and variance
# corrected for the ties within each side, doesn't reject. When no
# interval of differences reaches the level (rank 0), (-Inf, Inf).
# Returns an m x 3 matrix.
alpha_hodges_lehmann <- function (X, side, m1, m2, exact, conf_level, cpus) {

  N  <- m1 * m2
  a2 <- (1 - conf_level) / 2
  kl <- rep(NaN, length(N))

  if (any(exact)) {
    key <- paste(m1, m2)
    for (k in unique(key[exact])) {
      i <- which(key == k & exact)
      kl[i] <- wilcox_ci_rank(a2, m1[[i[[1]]]], m2[[i[[1]]]])
    }
  }
  approx <- !exact & N > 0
  if (any(approx)) {
    t1 <- .Call(C_alpha_ranks, X, as.integer(side == 1L), 1L, cpus)$ties
    t2 <- .Call(C_alpha_ranks, X, as.integer(side == 2L), 1L, cpus)$ties
    nt <- m1 + m2
    sg <- sqrt(m1 * m2 / 12 * ((nt + 1) - (t1 + t2) / (nt * (nt - 1))))
    k  <- ceiling(N / 2 - stats::qnorm(1 - a2) * sg - 0.5)
    kl[approx] <- pmin(k, N)[approx]
  }

  # No interval of differences reaches the level: the whole line, as
  # wilcox.test() from R 4.6.0 on.
  out <- .Call(C_alpha_hl, X, as.integer(side), cbind(kl, N + 1 - kl), cpus)
  all <- !is.na(kl) & kl < 1 & N > 0
  out[all, 2] <- -Inf
  out[all, 3] <- Inf
  out
}



#------------------------------------------------------------------------------
# Paired and stratified tests (alpha_ and da_ wilcoxon and ttest).
#------------------------------------------------------------------------------

# The stratified rank-sum tests (`strata_method`), coded 0, 1, 2 in C.
STRATA_METHODS <- c('coin', 'within', 'van_elteren')

# Which test the arguments ask for: list(type = 'unpaired', 'paired' or
# 'strata', method (0, 1, 2: STRATA_METHODS)). env holds subjects, and for
# the Wilcoxon tests strata, strata_method and sm_given.
two_sample_mode <- function (env) {

  subjects <- env$subjects
  strata   <- if (exists('strata', envir = env, inherits = FALSE)) env$strata
  if (!is.null(subjects) && !is.null(strata))
    stop_input(
      'Give `subjects` (a paired test) or `strata` (a stratified test), not ',
      'both: neither test takes the other.' )

  method <- 0L
  if (exists('strata_method', envir = env, inherits = FALSE)) {
    sm <- env$strata_method
    if (!is.character(sm) || !length(sm) || anyNA(sm))
      stop_input("`strata_method` must be 'coin', 'within' or 'van_elteren'.", arg = 'strata_method')
    sm <- match.arg(tolower(sm[[1L]]), STRATA_METHODS)
    if (isTRUE(env$sm_given) && is.null(strata))
      stop_input('`strata_method` is only used with `strata`.', arg = 'strata_method')
    method <- match(sm, STRATA_METHODS) - 1L
  }

  list(
    type    = if (!is.null(subjects)) 'paired' else if (!is.null(strata)) 'strata' else 'unpaired',
    method  = method )
}


# A per-sample argument (`subjects`, `strata`) in the samples' order, by
# per_sample()'s rule, or NULL.
sample_values <- function (v, arg, data, n, samples, ref) {
  if (is.null(v)) return (NULL)  # nocov: its callers pass only arguments given
  data <- alpha_data(data)
  idx  <- NULL
  if (!is.null(data)) {
    dn  <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx <- match_rows(samples, n, dn, nrow(data), ref = ref)
  }
  per_sample(v, arg, data, idx, samples, n, ref = ref)
}


# The label of a comparison's second side, for messages.
side_label <- function (g2) {
  if (is.na(g2)) 'the other groups' else paste0('"', g2, '"')
}


# The pairs of one comparison: each subject with a sample on each side, in
# the subjects' order. `subj` holds each sample's subject (a factor, or
# values). Subjects with samples on one side only are left out, with a
# message; a subject with two samples on one side is an error. Returns
# list(i1, i2) (0-based samples of side 1 and side 2).
paired_index <- function (side, subj, g1, g2) {

  subj <- alpha_factor(subj)
  code <- as.integer(subj)
  w1   <- which(side == 1L)
  w2   <- which(side == 2L)
  c1   <- code[w1]
  c2   <- code[w2]

  for (s in 1:2) {
    cs <- if (s == 1L) c1 else c2
    if (anyDuplicated(cs))
      stop_input(
        'Subject "', levels(subj)[[cs[duplicated(cs)][[1L]]]], '" has more than ',
        'one sample in ', if (s == 1L) paste0('"', g1, '"') else side_label(g2),
        ': a paired test takes one sample per subject in each group.', arg = 'subjects' )
  }

  common  <- sort(intersect(c1, c2))
  dropped <- length(union(c1, c2)) - length(common)
  if (dropped)
    message(
      dropped, ' subject', if (dropped > 1) 's', ' with a sample in only one of "',
      g1, '" and ', side_label(g2), if (dropped > 1) ' were' else ' was',
      ' left out of the paired test.' )
  if (!length(common))
    stop_input(
      'No subject has a sample in both "', g1, '" and ', side_label(g2),
      ': a paired test needs subjects sampled in both groups.', arg = 'subjects' )

  list(i1 = w1[match(common, c1)] - 1L, i2 = w2[match(common, c2)] - 1L)
}


# Each sample's stratum for one comparison, as 0-based codes; strata with
# samples of one side only are counted in a message (they contribute
# nothing).
strata_index <- function (side, strata, g1, g2) {
  code <- as.integer(alpha_factor(strata)) - 1L
  on   <- side > 0L
  has1 <- unique(code[on & side == 1L])
  has2 <- unique(code[on & side == 2L])
  lone <- length(setdiff(union(has1, has2), intersect(has1, has2)))
  if (lone)
    message(
      lone, ' strat', if (lone > 1) 'a' else 'um', ' with samples of only one of "',
      g1, '" and ', side_label(g2), if (lone > 1) ' were' else ' was',
      ' left out of the stratified test.' )
  if (!length(intersect(has1, has2)))
    stop_input(
      'No stratum has samples of both "', g1, '" and ', side_label(g2),
      ': a stratified test compares the groups within strata.', arg = 'strata' )
  code
}


# The signed rank test of each column, from C_paired_tests()'s columns, as
# wilcox.test(paired = TRUE) from R 4.6.0: with fewer than 50 pairs, the
# exact p-value (given the ties and zeros, of the ranks with zeros, when
# there are any); else the normal approximation of the ranks without
# zeros, with tie and continuity corrections. Returns list(v, p, exact
# (the exact branch without ties or zeros)).
signrank_p <- function (res) {

  k   <- res[, 1]
  nnz <- res[, 2]
  ex  <- k >= 1 & k < 50
  v   <- p <- rep(NaN, length(k))

  if (any(ex)) {
    up    <- res[, 3] > res[, 9] / 2
    v[ex] <- res[ex, 3]
    p[ex] <- pmin(1, 2 * ifelse(up, res[, 8], res[, 7])[ex])
  }
  ap <- k >= 50
  if (any(ap)) {
    z  <- res[, 4] - nnz * (nnz + 1) / 4
    sg <- sqrt(nnz * (nnz + 1) * (2 * nnz + 1) / 24 - res[, 5] / 48)
    z  <- (z - sign(z) * 0.5) / sg
    v[ap] <- res[ap, 4]
    p[ap] <- (2 * pmin(stats::pnorm(z), stats::pnorm(z, lower.tail = FALSE)))[ap]
  }

  list(v = v, p = p, exact = ex & res[, 6] == 0)
}


# wilcox.test(paired = TRUE)'s exact interval without ties or zeros (R
# 4.6.2): the rank of its lower end among the n (n + 1) / 2 sorted Walsh
# averages, as wilcox_ci_rank() for the rank-sum test (qsignrank()).
signrank_ci_rank <- function (a2, n) {
  eps <- 10 * .Machine$double.eps
  cdf <- cumsum(.Call(C_signrank_dist, as.integer(n))[[1]])
  q   <- which(cdf >= a2 - eps)[[1]] - 1
  if (cdf[[q + 1]] <= a2 + eps) q <- q + 1
  q
}


# The paired t-test of each column, as t.test(paired = TRUE), from
# C_paired_tests()'s columns: NaN where t.test() stops (fewer than two
# pairs, or "data are essentially constant"). Returns list(diff, t, dof,
# p, ci_lower, ci_upper, sd).
paired_t_values <- function (res, conf_level) {

  k  <- res[, 1]
  md <- res[, 2]
  sd <- sqrt(res[, 3])
  se <- sd / sqrt(k)
  df <- k - 1

  const <- !is.na(se) & se < 10 * .Machine$double.eps * abs(md)
  bad   <- const | is.na(se) | k < 2
  se[bad] <- NaN
  df[bad] <- NaN

  tstat <- md / se
  cint  <- stats::qt(1 - (1 - conf_level) / 2, df)
  list(
    diff     = md,
    t        = tstat,
    dof      = df,
    p        = 2 * stats::pt(-abs(tstat), df),
    ci_lower = (tstat - cint) * se,
    ci_upper = (tstat + cint) * se,
    sd       = sd )
}


# The stratified rank-sum test of each column, from C_strat_tests()'s
# columns: z = (W - E W) / sd(W), W the weighted sum of the strata's
# Mann-Whitney U, with the normal approximation and no continuity
# correction (as coin's wilcox_test(y ~ g | block)). A column whose values
# all tie within every stratum gets a p-value of 1. Returns list(n1, n2,
# w, z, auc, median_diff, p, mean).
strat_values <- function (res) {

  used <- res[, 11]
  none <- !(used > 0)
  w    <- res[, 3]
  z    <- (w - res[, 4]) / sqrt(res[, 5])
  z[none | !(res[, 5] > 0)] <- NaN
  p    <- 2 * stats::pnorm(-abs(z))
  p[!none & !(res[, 5] > 0)] <- 1
  w[none] <- NaN

  list(
    n1 = res[, 1], n2 = res[, 2], w = w, z = z, auc = res[, 6] / res[, 7],
    median_diff = res[, 8] - res[, 9], p = p, mean = res[, 10] )
}


# The paired signed rank test's pseudo-median (the median of the Walsh
# averages) and its interval, as order statistics of the Walsh averages:
# exact without ties or zeros and under 50 pairs (as wilcox.test() from R
# 4.6.2, from mieco's own distribution); otherwise the shifts that the
# normal approximation (with continuity correction, and the variance
# corrected for the ties among the differences) doesn't reject. When none
# reaches the level, (-Inf, Inf). Returns an m x 3 matrix.
paired_hodges_lehmann <- function (X, pr, k, ties, exact, conf_level, cpus) {

  N  <- k * (k + 1) / 2
  a2 <- (1 - conf_level) / 2
  kl <- rep(NaN, length(N))

  for (kk in unique(k[exact])) kl[exact & k == kk] <- signrank_ci_rank(a2, kk)
  approx <- !exact & k > 0
  if (any(approx)) {
    sg <- sqrt(k * (k + 1) * (2 * k + 1) / 24 - ties / 48)
    q  <- ceiling(N / 2 - stats::qnorm(1 - a2) * sg - 0.5)
    kl[approx] <- pmin(q, N)[approx]
  }

  out <- .Call(C_paired_hl, X, pr$i1, pr$i2, cbind(kl, N + 1 - kl), cpus)
  all <- !is.na(kl) & kl < 1 & N > 0
  out[all, 2] <- -Inf
  out[all, 3] <- Inf
  out
}


# The generalized fold change of each column between the two sides.
validate_gfc_probs <- function (p) {
  if (!is.numeric(p) || !length(p) || anyNA(p) || any(p < 0 | p > 1))
    stop_input('`gfc_probs` must be a vector of probabilities, from 0 to 1.', arg = 'gfc_probs')
  as.double(p)
}



#------------------------------------------------------------------------------
# alpha_kruskal().
#------------------------------------------------------------------------------
alpha_kruskal_fit <- function (env, xname) {

  pairwise <- alpha_flag(env$pairwise, 'pairwise')
  p_method <- pairwise_method(pairwise, env$p_adjust, env$p_given)

  posthoc <- env$posthoc
  if (!is.character(posthoc) || length(posthoc) != 1L || is.na(posthoc) ||
      !posthoc %in% c('dunn', 'kruskal'))
    stop_input("`posthoc` must be 'dunn' or 'kruskal'.", arg = 'posthoc')
  if (!pairwise && env$ph_given)
    stop_input('`posthoc` is only used with `pairwise = TRUE`.', arg = 'posthoc')

  inp <- alpha_group_input(env, xname)
  X   <- inp$X
  g   <- inp$groups
  lev <- levels(g)
  G   <- length(lev)
  m   <- ncol(X)

  rk  <- .Call(C_alpha_ranks, X, as.integer(g), G, env$cpus)
  kw  <- kw_stat(rk)

  out <- data.frame(
    metric          = inp$metrics,
    n               = as.integer(kw$n),
    n_groups        = as.integer(kw$k),
    h               = kw$h,
    dof             = kw$k - 1,
    epsilon_squared = kw$h * (kw$n + 1) / (kw$n^2 - 1),
    p_value         = kw$p,
    stringsAsFactors = FALSE )


  #--------------------------------------------------------
  # Pairs: Dunn's z on the overall ranks, or Kruskal-Wallis
  # on each pair's samples.
  #--------------------------------------------------------
  pw <- NULL
  if (pairwise) {

    combos <- utils::combn(G, 2L)
    N      <- kw$n
    s2     <- N * (N + 1) / 12 - rk$ties / (12 * (N - 1))

    parts <- lapply(seq_len(ncol(combos)), function (k) {

      a  <- combos[1, k]
      b  <- combos[2, k]
      na <- rk$n[, a]
      nb <- rk$n[, b]
      base <- data.frame(
        metric = inp$metrics,
        group1 = rep(lev[[a]], m),
        group2 = rep(lev[[b]], m),
        n1     = as.integer(na),
        n2     = as.integer(nb),
        stringsAsFactors = FALSE )

      if (posthoc == 'dunn') {
        r1 <- rk$rank_sum[, a] / na
        r2 <- rk$rank_sum[, b] / nb
        z  <- (r1 - r2) / sqrt(s2 * (1 / na + 1 / nb))
        z[!(na > 0 & nb > 0)] <- NaN
        return (cbind(base, data.frame(
          mean_rank1 = r1,
          mean_rank2 = r2,
          z          = z,
          p_value    = 2 * stats::pnorm(-abs(z)) )))
      }

      gi    <- as.integer(g)
      codes <- ifelse(gi == a, 1L, ifelse(gi == b, 2L, 0L))
      kp    <- kw_stat(.Call(C_alpha_ranks, X, codes, 2L, env$cpus))
      cbind(base, data.frame(h = kp$h, p_value = kp$p))
    })

    pw <- alpha_nan(alpha_rows(parts))
    pw$p_adjusted <- alpha_adjust(pw$p_value, rep(seq_len(m), each = ncol(combos)), p_method)
  }

  alpha_result(
    out, 'alpha_kruskal',
    n_samples = nrow(X),
    posthoc  = if (pairwise) posthoc,
    p_adjust = p_method,
    pairwise = pw,
    values   = list(x = alpha_x(X, inp$metrics), groups = g, name = inp$name) )
}


# Kruskal-Wallis' H from C_alpha_ranks()'s result: list(n, k (groups with
# values), h, p).
kw_stat <- function (rk) {
  cnt <- rk$n
  N   <- rowSums(cnt)
  k   <- rowSums(cnt > 0)
  S   <- rowSums(ifelse(cnt > 0, rk$rank_sum^2 / cnt, 0))
  h   <- (12 * S / (N * (N + 1)) - 3 * (N + 1)) / (1 - rk$ties / (N^3 - N))
  h[k < 2] <- NaN
  p   <- stats::pchisq(h, k - 1, lower.tail = FALSE)
  list(n = N, k = k, h = h, p = p)
}



#------------------------------------------------------------------------------
# alpha_lm().
#------------------------------------------------------------------------------
alpha_lm_fit <- function (env, xname) {

  validate_cpus(env)
  conf_level <- alpha_conf_level(env$conf_level)
  pairwise   <- alpha_flag(env$pairwise, 'pairwise')
  p_method   <- pairwise_method(pairwise, env$p_adjust, env$p_given)
  by         <- lm_by(env$by)
  emm        <- lm_emm_args(env$at, env$trend, env$mu, env$alternative)
  reml       <- alpha_flag(env$reml, 'reml')
  statistic  <- lm_statistic(env$statistic)

  na_rule(env, 'x', c('formula', 'groups'))
  vals    <- alpha_values(env$x, xname)
  n       <- nrow(vals$X)
  samples <- vals$samples
  metrics <- vals$metrics

  # mgcv's smooth terms are alpha_gam()'s.
  sm <- gam_smooth_calls(env$formula)
  if (length(sm))
    stop_input(
      '`formula` has a smooth term (', sm[[1]], '): smooth terms (s(), te(), ',
      'ti(), t2()) are mgcv\'s, fitted by alpha_gam(), which chooses the ',
      'smoothness from the data. In alpha_lm(), use a natural spline, such as ',
      '`splines::ns(day, 3)`, for a curve whose flexibility you choose.', arg = 'formula' )

  rnd   <- formula_random(env$formula, slopes = TRUE)
  mixed <- !is.null(rnd$random)
  by    <- lm_by_mixed(by, mixed, statistic)

  emm_used <- pairwise || !is.null(emm$at) || !is.null(emm$trend)
  lm_statistic_check(statistic, by, emm_used)
  lm_mu_check(emm, by, statistic, emm_used)


  #--------------------------------------------------------
  # `data` aligned with the samples; `groups` values as its
  # column `group`; samples with NA in a variable left out.
  #--------------------------------------------------------
  formula <- rnd$fixed
  groups  <- env$groups
  if (is.null(formula) && is.null(groups))
    stop_input(
      '`formula` or `groups` is required, such as `formula = ~ treatment + age` ',
      'or `groups = "treatment"`.', arg = 'formula' )

  data <- alpha_data(env$data)
  idx  <- NULL
  if (!is.null(data)) {
    dn  <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx <- match_rows(samples, n, dn, nrow(data), ref = '`x`')
  }
  al <- if (!is.null(data)) data[idx, , drop = FALSE]

  if (!is.null(groups)) {
    if (!is.atomic(groups) || !is.null(dim(groups)))
      stop_input(
        '`groups` must be the name of a column of `data`, or a vector with ',
        'one value per sample.', arg = 'groups' )
    is_name <- is.character(groups) && length(groups) == 1L && !is.na(groups) &&
      !is.null(data) && groups %in% names(data)
    if (!is_name) {
      if (!is.null(formula))
        stop_input(
          '`term` must name the term of interest: a ',
          'column of `data` in `formula`.', arg = 'term' )
      if (!is.null(data) && 'group' %in% names(data))
        stop_input(
          '`data` already has a column named "group": give `groups` as the ',
          'name of a column of `data`.', arg = 'data' )
      gv <- per_sample(groups, 'groups', data, idx, samples, n, ref = '`x`')
      if (is.null(al)) al <- data.frame(group = gv, stringsAsFactors = FALSE)
      else             al[['group']] <- gv
      groups <- 'group'
    }
    if (is.null(formula))
      formula <- stats::as.formula(call('~', as.name(groups)), env = globalenv())
  }
  if (is.null(al))
    stop_input('`data` is required: a data.frame of sample metadata.', arg = 'data')

  f    <- formula
  if (is.character(f) && length(f) == 1L && !is.na(f))
    f <- formula_lang(f, names(al))
  vars <- intersect(unique(c(tryCatch(all.vars(f), error = function (e) character(0)), rnd$random, all.vars(rnd$rhs))), names(al))
  vna  <- vars[vapply(al[vars], anyNA, logical(1))]
  miss <- if (length(vna)) !stats::complete.cases(al[vna]) else logical(n)                           # nocov: na_rule() has left out the samples with NA
  keep <- alpha_keep(miss, paste0('`data` column', if (length(vna) > 1) 's', ' ', name_list(vna)))  # nocov: as above

  Y  <- vals$X[keep, , drop = FALSE]
  al <- al[keep, , drop = FALSE]
  ss <- if (!is.null(samples)) samples[keep]
  rownames(al) <- ss

  des <- da_design(formula, al, groups, ss, nrow(Y), 'A linear model')
  alpha_missing_warning(Y, metrics)

  res <- lm_models(Y, metrics, des, rnd, by, conf_level, pairwise, p_method, env$cpus, 'metric', emm, reml, statistic)
  fit <- res$fit

  # What plots show: the term of interest, or else the first term if it is
  # a variable.
  tl <- attr(des$X, 'term.labels')
  pv <- if (!is.null(des$groups)) des$groups else if (length(tl) && label_name(tl[[1]]) %in% names(des$data)) label_name(tl[[1]])

  nm <- function (v) stats::setNames(v, metrics)
  alpha_result(
    res$out, 'alpha_lm',
    n_samples     = nrow(Y),
    formula       = if (mixed) formula_with_random(des$formula, rnd$random, rnd$term) else des$formula,
    term          = des$groups,
    by            = by,
    statistic     = if (statistic != 'f' && by != 'random') statistic,
    conf_level    = conf_level,
    p_adjust      = p_method,
    mu            = if (emm$mu != 0) emm$mu,
    alternative   = if (emm$alternative != 'two.sided') emm$alternative,
    trend         = emm$trend,
    means         = res$means,
    pairwise      = res$pairwise,
    r_squared     = if (!mixed) nm(res$r2),
    adj_r_squared = if (!mixed) nm(res$adj_r2),
    random        = if (mixed) rnd$random,
    random_sd     = if (mixed && is.null(rnd$rhs)) nm(fit$theta * fit$sigma),
    random_effects = if (!is.null(rnd$rhs)) random_effects_table(fit, metrics, 'metric'),
    resid_sd      = if (mixed) nm(fit$sigma),
    reml          = if (mixed) reml,
    log_lik       = nm(res$lik$log_lik),
    n_params      = nm(res$lik$n_params),
    aic           = nm(res$lik$aic),
    bic           = nm(res$lik$bic),
    values        = list(
      x      = alpha_x(Y, metrics),
      groups = if (!is.null(pv)) des$data[[pv]],
      name   = pv ))
}


# `by` of alpha_lm() and da_lm(), checked.
lm_by <- function (by) {
  if (!is.character(by) || length(by) != 1L || is.na(by) ||
      !by %in% c('terms', 'margin', 'joint', 'overall', 'onedf', 'random'))
    stop_input("`by` must be 'terms', 'margin', 'joint', 'overall', 'onedf', or 'random'.", arg = 'by')
  by
}


# `by` for a mixed model, which has no sequential ('terms') or 'overall'
# F-tests. Its likelihood-ratio tests ('lrt') are of nested maximum
# likelihood fits, sequential ones too (lme4's anova(m0, m1, ...)), and its
# Wald tests of the full model's coefficients, so 'overall' but not
# 'terms'. A linear model has no random effects to test ('random').
lm_by_mixed <- function (by, mixed, statistic = 'f') {
  if (!mixed) {
    if (by == 'random')
      stop_input(
        "`by = 'random'` tests the random effects of a mixed model, and ",
        "`formula` has none (such as `(1 | subject)`).", arg = 'by' )
    return (by)
  }
  if (by == 'terms' && statistic == 'wald')
    stop_input(
      "Wald tests of a mixed model are of terms in the full model (`by = ",
      "'margin'` or 'joint', as car::Anova()); its sequential (type I) tests ",
      "are likelihood-ratio tests of nested fits: `statistic = 'lrt'` (as ",
      "lme4's anova(m0, m1, ...)).", arg = 'by' )
  if (by %in% c('terms', 'overall') && statistic == 'f')
    stop_input(
      "`by = '", by, "'` isn't available for mixed models (with a random ",
      "intercept): use 'margin', 'joint', 'onedf', or 'random', or ",
      if (by == 'terms') "`statistic = 'lrt'`" else "`statistic = 'lrt'` or 'wald'",
      " for chi-square tests.", arg = 'by' )
  by
}


# `statistic` of alpha_lm() and da_lm(), checked: 'f' (the default), 'lrt'
# or 'wald'.
lm_statistic <- function (v) {
  if (is.character(v) && identical(v, c('f', 'lrt', 'wald'))) return ('f')
  if (!is.character(v) || length(v) != 1L || is.na(v) || !v %in% c('f', 'lrt', 'wald'))
    stop_input("`statistic` must be 'f', 'lrt', or 'wald'.", arg = 'statistic')
  v
}


# `mu` and `alternative` of alpha_lm() and da_lm(): for their t- (or z-)
# tests only, of the coefficients and of the model's means and pairs.
lm_mu_check <- function (emm, by, statistic, emm_used) {
  if ((emm$mu != 0 || emm$alternative != 'two.sided') && by != 'onedf' && !emm_used)
    stop_input(
      "`mu` and `alternative` apply to ", if (statistic == 'wald') 'z' else 't', "-tests: of the coefficients (`by = ",
      "'onedf'`), and of the model's means and their pairs (`pairwise`, `at`, ",
      "`trend`). This call has ", if (statistic == 'f') 'F-tests' else 'tests of whole terms',
      " only.", arg = if (emm$mu != 0) 'mu' else 'alternative' )
  invisible(emm)
}


# What each statistic can test: likelihood ratios compare a model with the
# same model without whole terms, so they give no test of one coefficient
# or contrast ('onedf', pairs, means, slopes); the random effects' tests
# are likelihood ratios ('random'), never Wald tests.
lm_statistic_check <- function (statistic, by, emm_used) {
  if (statistic == 'lrt' && (by == 'onedf' || emm_used))
    stop_input(
      "`statistic = 'lrt'` tests whole terms, refitting the model without ",
      "them (`by = 'margin'`, 'terms', 'joint' or 'overall'); it has no ",
      "test of single coefficients (`by = 'onedf'`) or of the model's means ",
      "and their pairs (`pairwise`, `at`, `trend`). Use `statistic = 'wald'` ",
      "for z-tests of those, or 'f' for t-tests.", arg = 'statistic' )
  if (statistic == 'wald' && by == 'random')
    stop_input(
      "`by = 'random'` tests the random effects by likelihood ratios, as ",
      "lmerTest's ranova(); there is no Wald test of them. Use `statistic = ",
      "'lrt'` (or the default).", arg = 'statistic' )
  invisible(statistic)
}


#------------------------------------------------------------------------------
# The models of alpha_lm() and da_lm(): one design, fitted to every column.
#
#   Y           The values, n x m (NaN missing), or for da_lm() the counts
#               table, list(counts, margin, norm, pseudocount), which the
#               kernels normalize by feature without a dense copy.
#   labels      The m columns' names.
#   des         da_design()'s, for the n samples.
#   random      The random intercept's variable (a column of des$data), or
#               NULL.
#   by, conf_level, pairwise, p_method, cpus  As alpha_lm()'s.
#   unit        'metric' or 'feature', for messages.
#   emm         lm_emm_args()'s list(at, trend, mu, alternative), or NULL
#               for none.
#   reml        TRUE to fit mixed models by REML, FALSE by maximum
#               likelihood (no effect on linear models).
#   statistic   'f' (F- and t-tests), 'lrt' (likelihood-ratio tests of
#               whole terms, of maximum likelihood fits) or 'wald' (Wald
#               chi-square tests of terms, z-tests of coefficients and
#               contrasts); checked by lm_statistic_check().
#
# Returns list(out (a row per column and term, its first column `metric`),
# pairwise and means (or NULL), fit (the kernel's), r2, adj_r2, dfres
# (linear models' residual degrees of freedom, per column), lik (per
# column: log_lik, n_params, aic, bic)).
#------------------------------------------------------------------------------
lm_models <- function (Y, labels, des, random, by, conf_level, pairwise, p_method, cpus, unit, emm = NULL, reml = TRUE, statistic = 'f') {

  if (is.null(emm)) emm <- list(at = NULL, trend = NULL, mu = 0, alternative = 'two.sided')  # nocov: both callers pass `emm`

  metrics <- labels
  m   <- length(labels)
  X   <- des$X
  P   <- ncol(X)
  nk  <- nrow(X)
  asg <- attr(X, 'assign')
  tl  <- attr(X, 'term.labels')
  int <- as.integer(des$intercept >= 0L)
  dX  <- X
  attributes(dX) <- list(dim = dim(X))
  storage.mode(dX) <- 'double'
  covariates <- colnames(X)
  mixed  <- !is.null(random$random)
  slopes <- !is.null(random$rhs)
  wald   <- statistic == 'wald'
  lrt    <- statistic == 'lrt' && by != 'random'
  r2 <- adj_r2 <- dfres <- NULL


  #--------------------------------------------------------
  # The fits.
  #--------------------------------------------------------
  if (mixed) {
    v <- random$random
    if (!v %in% names(des$data))
      stop_input('Not found in `data`: ', name_list(v), arg = 'formula')
    idv <- des$data[[v]]
    if (anyNA(idv))
      stop_input('Missing values (NA) in `data` column ', name_list(v), arg = 'data', columns = v, class = 'mieco_na_error')  # nocov: na_rule() has left out the samples with NA
    codes <- as.integer(factor(as.character(idv)))
    J <- max(codes)
    if (J < 2L)
      stop_input('The random intercept\'s `', v, '` must have at least two values.', arg = 'formula')
    if (J >= nk)
      stop_input(
        'The random intercept\'s `', v, '` must have fewer values than there ',
        'are samples (', J, ' values, ', nk, ' samples).', arg = 'formula' )
    if (qr(dX)$rank < P)
      stop_input('A mixed model needs a design of full rank.', arg = 'formula')
    Z <- outer(codes, seq_len(J), '==') + 0
    if (qr(cbind(dX, Z))$rank == P)
      stop_input(
        'The random intercept\'s `', v, '` is confounded with the fixed ',
        'effects (they fix each of its values\' mean), so its variance ',
        'can\'t be estimated.', arg = 'formula' )

    if (slopes) {
      rz <- random_slope_z(random, des$data)
      q  <- ncol(rz$Z)
      if (nk <= J * q)
        stop_input(
          'Random slopes `', paste(deparse(random$term), collapse = ' '), '` need more samples ',
          'than random effects (', J, ' subjects x ', q, ' = ', J * q, '; ', nk, ' samples).', arg = 'formula' )
      if (!reml && statistic == 'f' && (by != 'random' || pairwise || !is.null(emm$at) || !is.null(emm$trend)))
        stop_input(
          "With random slopes, F- and t-tests use Kenward & Roger's degrees ",
          "of freedom, which are defined for REML fits only (as lmerTest's ",
          "`ddf = 'Kenward-Roger'`, which refuses a fit with `REML = FALSE`). ",
          "Use `reml = TRUE`, `by = 'random'` for likelihood-ratio tests of ",
          "the random effects, or `statistic = 'lrt'` or 'wald' for chi-square ",
          "tests of the fixed effects.", arg = 'reml' )
      if (by == 'random' && random$diag && q > 2L)
        stop_input(
          "`by = 'random'` with `||` takes one variable's slope, such as ",
          "`(day || subject)`: lme4 writes `", paste(deparse(random$term), collapse = ' '),
          "` as other terms than these fits.", arg = 'by' )
      fit <- .Call(C_alpha_lmm_slopes, dX, Y, codes, rz$Z, random$diag, NULL, reml, cpus)
      fit$z_names <- rz$names
      fit$diag    <- random$diag
    }
    else fit <- .Call(C_alpha_lmm, dX, Y, codes, reml, cpus)
    failed <- which(!is.finite(fit$sigma))
    if (length(failed))
      warning(
        'The mixed model could not be fitted to ', unit, if (length(failed) > 1) 's', ' ',
        name_list(metrics[failed]), ' (too few values, or too few subjects, ',
        'left): its results are NaN.', call. = FALSE )
    coef <- fit$coef
    if (slopes && (!reml || statistic != 'f')) {
      # An ML fit with random slopes (no Kenward-Roger), or Wald and
      # likelihood-ratio tests: the fit's own Var(b), as car's.
      V   <- fit$vcov
      dof <- matrix(NaN, m, P)
    }
    else if (slopes) {
      # Kenward-Roger's: Var(b) adjusted, and each coefficient's df.
      V   <- fit$vcov_adj
      dof <- vapply(seq_len(P), function (j) lmm_kr_df(replace(numeric(P), j, 1), fit), numeric(m))
      dim(dof) <- c(m, P)
    }
    else {
      V   <- fit$vcov
      dof <- fit$df
    }
  }
  else {
    fit   <- .Call(C_alpha_lm, dX, Y, 1e-7, cpus)
    dfres <- as.double(fit$n - fit$rank)
    dfres[!(dfres > 0)] <- NaN
    s2    <- fit$rss / dfres
    V     <- fit$xtxi * s2
    coef  <- fit$coef
    dof   <- matrix(dfres, m, P)

    int_eff <- if (int) fit$effects[, 1L] else 0
    mss     <- rowSums(fit$effects^2, na.rm = TRUE) - ifelse(is.na(int_eff), 0, int_eff^2)
    r2      <- mss / (mss + fit$rss)
    adj_r2  <- 1 - (1 - r2) * ((fit$n - int) / dfres)
  }


  #--------------------------------------------------------
  # The likelihood, per column: lme4's logLik() (of a REML
  # fit, the REML log-likelihood, -REMLcrit / 2), or
  # logLik(lm); its parameters (fixed effects, variance
  # parameters, sigma), AIC and BIC.
  #--------------------------------------------------------
  n_fit <- as.double(fit$n)
  if (mixed) {
    dev  <- fit$deviance
    npar <- P + (if (slopes) ncol(fit$theta) else 1) + 1
    npar <- rep(npar, m)
  }
  else {
    dev  <- n_fit * (log(2 * pi) + 1 + log(fit$rss / n_fit))
    npar <- as.double(fit$rank) + 1
  }
  dev[!is.finite(dev)] <- NaN
  lik <- list(
    log_lik  = -dev / 2,
    n_params = as.integer(npar),
    aic      = dev + 2 * npar,
    bic      = dev + log(n_fit) * npar )


  #--------------------------------------------------------
  # The table.
  #--------------------------------------------------------
  term_row <- function (term, df, sum_sq, f, den_df) {
    data.frame(
      metric  = metrics,
      term    = rep(term, m),
      df      = as.integer(df),
      sum_sq  = sum_sq,
      mean_sq = sum_sq / df,
      f       = f,
      den_df  = den_df,
      p_value = stats::pf(f, df, den_df, lower.tail = FALSE),
      stringsAsFactors = FALSE )
  }

  # A Wald chi-square test's row (`term` NULL for 'overall').
  chisq_row <- function (term, df, chisq) {
    chisq[!(df > 0)] <- NaN
    out <- data.frame(
      metric  = metrics,
      term    = rep(if (is.null(term)) '' else term, m),
      df      = as.integer(df),
      chisq   = chisq,
      p_value = stats::pchisq(chisq, df, lower.tail = FALSE),
      stringsAsFactors = FALSE )
    if (is.null(term)) out$term <- NULL
    out
  }

  # A likelihood-ratio test's row, as lmerTest's ranova() and lme4's
  # drop1(): the model compared against (its deviance dev0 and number of
  # parameters npar0, per column), and twice the difference in
  # log-likelihood from the larger model (dev1, npar1).
  lr_row <- function (term, dev0, npar0, dev1 = dev, npar1 = npar) {
    dev0[!is.finite(dev0)] <- NaN
    df  <- npar1 - npar0
    lrt <- dev0 - dev1
    lrt[!(df > 0)] <- NaN
    out <- data.frame(
      metric   = metrics,
      term     = rep(if (is.null(term)) '' else term, m),
      n_params = as.integer(npar0),
      log_lik  = -dev0 / 2,
      aic      = dev0 + 2 * npar0,
      lrt      = lrt,
      df       = as.integer(df),
      p_value  = stats::pchisq(lrt, df, lower.tail = FALSE),
      stringsAsFactors = FALSE )
    if (is.null(term)) out$term <- NULL
    out
  }

  # An F-test that the coefficients of design columns `cols` are all zero:
  # for linear models, the model refitted without them (anova() of the two
  # models); for mixed models, lmerTest's F-test of those coefficients
  # (Kenward-Roger's with random slopes), or the Wald chi-square test of
  # them, as car's.
  drop_test <- function (label, cols) {
    if (mixed) {
      L <- diag(P)[cols, , drop = FALSE]
      if (wald) {
        chi <- vapply(seq_len(m), function (i) lmm_wald(L, coef[i, ], V[i, , ]), numeric(1))
        return (chisq_row(label, rep(length(cols), m), chi))
      }
      res <- vapply(seq_len(m), function (i)
        if (slopes)
          lmm_ftest_kr(L, coef[i, ], fit$vcov[i, , ], V[i, , ], fit$kr_p[i, , , ], fit$kr_w[i, , ])
        else
          lmm_ftest(L, coef[i, ], V[i, , ], fit$dvdt[i, , ], fit$amat[i, ], fit$sigma[[i]]),
        numeric(2) )
      q  <- length(cols)
      ms <- res[1, ] * fit$sigma^2
      return (term_row(label, rep(q, m), ms * q, res[1, ], res[2, ]))
    }
    fr <- .Call(C_alpha_lm, dX[, -cols, drop = FALSE], Y, 1e-7, cpus)
    df <- fit$rank - fr$rank
    ss <- fr$rss - fit$rss
    ss[df == 0] <- NaN
    term_row(label, df, ss, (ss / df) / s2, dfres)
  }

  # The terms tested by 'margin' (those not contained in another term) and
  # by 'joint' (the term of interest, else the first term, and every term
  # that contains it: all of its variables are in that term).
  margin_terms <- function () {
    scope <- stats::drop.scope(stats::terms(des$formula))
    if (!length(scope))
      stop_input('`formula` has no terms to test.', arg = 'formula')
    match(scope, tl)
  }
  joint_terms <- function () {
    if (!length(tl))
      stop_input('`formula` has no terms to test.', arg = 'formula')
    ti    <- if (is.null(des$groups)) 1L else match(des$groups, gsub('`', '', tl, fixed = TRUE))
    fm    <- attr(stats::terms(des$formula), 'factors')
    inner <- fm[, ti] > 0
    which(vapply(seq_along(tl), function (j) all(fm[inner, j] > 0), logical(1)))
  }

  if (lrt) {
    # Likelihood-ratio tests of fixed terms, of maximum likelihood fits:
    # each model compared is fitted by ML to every column (a REML fit's
    # model refitted by ML as well, as lme4's drop1() and anova() do), its
    # deviance -2 logLik. A linear model's is logLik(lm)'s.
    ntheta <- if (!mixed) 0 else if (slopes) ncol(fit$theta) else 1
    cache  <- new.env(parent = emptyenv())
    ml_fit <- function (cols) {
      key <- paste0('c', paste(cols, collapse = ','))
      if (!is.null(cache[[key]])) return (cache[[key]])
      Xr <- dX[, cols, drop = FALSE]
      r  <- if (!mixed) {
        fr <- if (length(cols) == P) fit else .Call(C_alpha_lm, Xr, Y, 1e-7, cpus)
        nn <- as.double(fr$n)
        list(dev = nn * (log(2 * pi) + 1 + log(fr$rss / nn)), npar = as.double(fr$rank) + 1)
      }
      else {
        ff <- if (length(cols) == P && !reml) fit
              else if (slopes) .Call(C_alpha_lmm_slopes, Xr, Y, codes, rz$Z, random$diag, NULL, FALSE, cpus)
              else .Call(C_alpha_lmm, Xr, Y, codes, FALSE, cpus)
        list(dev = ff$deviance, npar = rep(length(cols) + ntheta + 1, m))
      }
      r$dev[!is.finite(r$dev)] <- NaN
      cache[[key]] <- r
      r
    }
    allc <- seq_len(P)
    full <- ml_fit(allc)
    test <- function (label, m0, m1 = allc) {
      a <- ml_fit(m0)
      b <- ml_fit(m1)
      lr_row(label, a$dev, a$npar, b$dev, b$npar)
    }
    parts <- if (by == 'terms') {
      if (!length(tl))
        stop_input('`formula` has no terms to test.', arg = 'formula')
      lapply(seq_along(tl), function (t) test(tl[[t]], which(asg < t), which(asg <= t)))
    }
    else if (by == 'margin') {
      lapply(margin_terms(), function (t) test(tl[[t]], which(asg != t)))
    }
    else if (by == 'joint') {
      tj <- joint_terms()
      list(test(paste(tl[tj], collapse = ' + '), which(!asg %in% tj)))
    }
    if (by == 'overall') {
      if (!any(asg > 0))
        stop_input('`formula` has no terms to test.', arg = 'formula')
      out <- test(NULL, which(asg == 0))
    }
    else {
      none <- lr_row('<none>', full$dev, full$npar)
      none$lrt <- none$p_value <- NaN
      none$df  <- NA_integer_
      out <- alpha_rows(c(list(none), parts))
    }
  }

  else if (by == 'terms') {
    parts <- lapply(seq_along(tl), function (t) {
      eff <- fit$effects[, asg == t, drop = FALSE]
      df  <- rowSums(!is.na(eff))
      ss  <- rowSums(eff^2, na.rm = TRUE)
      ss[df == 0] <- NaN
      term_row(tl[[t]], df, ss, (ss / df) / s2, dfres)
    })
    parts <- c(parts, list(data.frame(
      metric  = metrics,
      term    = rep('Residuals', m),
      df      = as.integer(fit$n - fit$rank),
      sum_sq  = fit$rss,
      mean_sq = fit$rss / dfres,
      f       = NaN,
      den_df  = NaN,
      p_value = NaN,
      stringsAsFactors = FALSE )))
    out <- alpha_rows(parts)
  }

  else if (by == 'margin') {
    parts <- lapply(margin_terms(), function (t) drop_test(tl[[t]], which(asg == t)))
    out <- alpha_rows(parts)
  }

  else if (by == 'joint') {
    tj  <- joint_terms()
    out <- drop_test(paste(tl[tj], collapse = ' + '), which(asg %in% tj))
  }

  else if (by == 'random') {
    # Likelihood-ratio tests of the random term, as lmerTest's ranova():
    # (1 | g) removed; (f | g) reduced to (1 | g); (f || g), lme4's (1 | g)
    # + (0 + f | g), each part tested. The reduced models are fitted by the
    # same criterion (REML or ML) to each column's own samples.
    v    <- random$random
    rows <- list()
    if (!slopes) {
      rows[[1]] <- list(term = paste0('(1 | ', v, ')'), dev = fit$deviance0, npar = P + 1)
    }
    else {
      ri  <- .Call(C_alpha_lmm, dX, Y, codes, reml, cpus)
      rhs <- attr(stats::terms(stats::as.formula(call('~', random$rhs))), 'term.labels')
      rhs <- paste(rhs, collapse = ' + ')
      if (!random$diag) {
        rows[[1]] <- list(term = paste(rhs, 'in', paste(deparse(random$term), collapse = ' ')),
                          dev = ri$deviance, npar = P + 2)
      }
      else {
        sl <- .Call(C_alpha_lmm_slopes, dX, Y, codes, rz$Z[, -1L, drop = FALSE], TRUE, NULL, reml, cpus)
        rows[[1]] <- list(term = paste0('(1 | ', v, ')'), dev = sl$deviance, npar = P + 2)
        rows[[2]] <- list(term = paste0(rhs, ' in (0 + ', rhs, ' | ', v, ')'),
                          dev = ri$deviance, npar = P + 2)
      }
    }
    none <- lr_row('<none>', dev, npar)
    none$lrt <- none$p_value <- NaN
    none$df  <- NA_integer_
    parts <- c(list(none), lapply(rows, function (r) lr_row(r$term, r$dev, rep(r$npar, m))))
    out <- alpha_rows(parts)
  }

  else if (by == 'overall') {
    if (mixed) {
      # Wald (the F-test of the whole model is for linear models): every
      # coefficient but the intercept.
      cols <- which(asg > 0)
      if (!length(cols))
        stop_input('`formula` has no terms to test.', arg = 'formula')
      out <- drop_test(NULL, cols)
    }
    else {
      df <- fit$rank - int
      f  <- (mss / df) / s2
      f[df == 0] <- NaN
      out <- data.frame(
        metric  = metrics,
        df      = as.integer(df),
        den_df  = dfres,
        f       = f,
        p_value = stats::pf(f, df, dfres, lower.tail = FALSE),
        stringsAsFactors = FALSE )
    }
  }

  else {
    # Every coefficient at once (m x P), as rows by metric, then
    # coefficient. A linear model's quantiles are one per metric. Wald's
    # are z-tests, as summary() of lme4's fit and lmtest's coeftest(df =
    # Inf).
    se  <- sqrt(vapply(seq_len(P), function (j) V[, j, j], numeric(m)))
    dim(se) <- c(m, P)
    byrow <- function (x) as.vector(t(x))
    if (wald) {
      zs  <- lm_zstats(coef, se, emm$mu, emm$alternative, conf_level)
      out <- data.frame(
        metric    = rep(metrics, each = P),
        covariate = rep(covariates, times = m),
        estimate  = byrow(coef),
        se        = byrow(se),
        z         = byrow(zs$z),
        ci_lower  = byrow(zs$lo),
        ci_upper  = byrow(zs$hi),
        p_value   = byrow(zs$p),
        stringsAsFactors = FALSE )
    }
    else {
      ts  <- lm_tstats(coef, se, if (mixed) dof else dfres, emm$mu, emm$alternative, conf_level)
      out <- data.frame(
        metric    = rep(metrics, each = P),
        covariate = rep(covariates, times = m),
        estimate  = byrow(coef),
        se        = byrow(se),
        t         = byrow(ts$t),
        dof       = byrow(dof),
        ci_lower  = byrow(ts$lo),
        ci_upper  = byrow(ts$hi),
        p_value   = byrow(ts$p),
        stringsAsFactors = FALSE )
    }
  }

  # A linear model's Wald chi-square tests of terms are its F-tests times
  # their degrees of freedom: the change in RSS over the full model's
  # residual variance, as anova(m0, m1, test = 'Chisq'), anova() of a
  # gaussian glm() and car's Anova(test.statistic = 'Chisq').
  if (wald && !mixed && by %in% c('terms', 'margin', 'joint', 'overall')) {
    if (!is.null(out$term)) out <- out[out$term != 'Residuals', , drop = FALSE]
    rownames(out) <- NULL
    keep <- c('metric', if (!is.null(out$term)) 'term', 'df')
    out  <- data.frame(out[keep], chisq = out$f * out$df, stringsAsFactors = FALSE)
    out$p_value <- stats::pchisq(out$chisq, out$df, lower.tail = FALSE)
  }


  #--------------------------------------------------------
  # The model's means (or slopes) of `groups`' levels and
  # their pairs: contrasts of the one model.
  #--------------------------------------------------------
  pw <- means <- NULL
  if (pairwise || !is.null(emm$at) || !is.null(emm$trend)) {

    gname <- des$groups
    if (pairwise && is.null(gname))
      stop_input('`pairwise = TRUE` needs `groups`: the factor whose levels to compare.', arg = 'pairwise')
    if (pairwise && is.null(attr(X, 'xlevels')[[gname]]))
      stop_input(
        '`pairwise = TRUE` compares the levels of a categorical `groups`, but `',
        gname, '` is numeric.', arg = 'pairwise' )

    gr  <- lm_grid(des, emm$at, emm$trend)
    tab <- lm_emm_tables(
      gr, metrics, coef, V, fit, dfres, mixed, if (mixed) fit$sigma else sqrt(s2),
      pairwise, emm, conf_level, p_method, wald )
    means <- tab$means
    pw    <- tab$pairwise
  }

  list(out = out, pairwise = pw, means = means, fit = fit, r2 = r2, adj_r2 = adj_r2, dfres = dfres, lik = lik)
}


# Kenward & Roger's (1997) F-test of the contrasts L b (l x p) of one
# metric's model with random slopes, from C_alpha_lmm_slopes()'s Phi
# (Var(b)), PhiA (adjusted), PP (p x p x K: Phi P_k Phi) and W (K x K). As
# pbkrtest's (lmerTest's `ddf = 'Kenward-Roger'`): Theta = L'(L Phi L')^-1
# L, A1 = sum W_ij tr(Theta Phi P_i Phi) tr(Theta Phi P_j Phi), A2 = sum
# W_ij tr(Theta Phi P_i Phi Theta Phi P_j Phi); F scaled by lambda, with
# m denominator degrees of freedom. One contrast: F = t^2 with t's df
# (lmm_kr_df()). Returns c(f, ddf).
lmm_ftest_kr <- function (L, b, Phi, PhiA, PP, W) {

  if (anyNA(b) || anyNA(PhiA) || anyNA(PP) || anyNA(W)) return (c(NaN, NaN))
  l  <- nrow(L)
  Lb <- drop(L %*% b)
  f  <- tryCatch(drop(Lb %*% solve(L %*% PhiA %*% t(L), Lb)) / l, error = function (e) NaN)
  if (l == 1L) {
    v <- drop(L %*% Phi %*% t(L))
    g <- vapply(seq_len(dim(PP)[3]), function (k) drop(L %*% PP[, , k] %*% t(L)), numeric(1))
    q <- drop(g %*% W %*% g)
    return (c(f, if (q > 0) 2 * v^2 / q else NaN))
  }

  Th <- tryCatch(t(L) %*% solve(L %*% Phi %*% t(L), L), error = function (e) NULL)
  if (is.null(Th)) return (c(NaN, NaN))
  K  <- dim(PP)[3]
  TP <- lapply(seq_len(K), function (k) Th %*% PP[, , k])
  tr <- vapply(TP, function (a) sum(diag(a)), numeric(1))
  A1 <- drop(tr %*% W %*% tr)
  A2 <- 0
  for (i in seq_len(K)) for (j in seq_len(K)) A2 <- A2 + W[i, j] * sum(TP[[i]] * t(TP[[j]]))

  B   <- (A1 + 6 * A2) / (2 * l)
  g   <- ((l + 1) * A1 - (l + 4) * A2) / ((l + 2) * A2)
  den <- 3 * l + 2 * (1 - g)
  c1  <- g / den
  c2  <- (l - g) / den
  c3  <- (l + 2 - g) / den
  Es  <- 1 / (1 - A2 / l)
  Vs  <- (2 / l) * (1 + c1 * B) / ((1 - c2 * B)^2 * (1 - c3 * B))
  rho <- Vs / (2 * Es^2)
  ddf <- 4 + (l + 2) / (l * rho - 1)
  lam <- ddf / (Es * (ddf - 2))
  if (!is.finite(ddf) || !(ddf > 0) || !is.finite(lam)) return (c(NaN, NaN))
  c(lam * f, ddf)
}


# The random slopes' standard deviations and correlations, per metric (or
# feature), as lme4's as.data.frame(VarCorr()): a row per standard
# deviation (var2 NA) and per correlation of two random columns (none for
# `||`).
random_effects_table <- function (fit, labels, unit) {
  nm <- fit$z_names
  q  <- length(nm)
  m  <- length(labels)
  pr <- cbind(seq_len(q), NA)
  if (!fit$diag)
    pr <- rbind(pr, do.call(rbind, lapply(seq_len(q - 1L), function (a) cbind(a, (a + 1L):q))))
  rows <- lapply(seq_len(nrow(pr)), function (r) {
    a  <- pr[r, 1]
    b  <- pr[r, 2]
    va <- fit$psi[, a, a]
    val <- if (is.na(b)) sqrt(pmax(va, 0)) else {
      vb <- fit$psi[, b, b]
      ifelse(va > 0 & vb > 0, fit$psi[, a, b] / sqrt(va * vb), NaN)
    }
    val[is.na(val)] <- NaN
    out <- data.frame(
      metric   = labels,
      var1     = rep(nm[[a]], m),
      var2     = rep(if (is.na(b)) NA_character_ else nm[[b]], m),
      sd_cor   = val,
      singular = fit$singular,
      stringsAsFactors = FALSE )
    names(out)[[1]] <- unit
    out
  })
  out <- do.call(rbind, rows)
  out <- out[order(match(out[[1]], labels)), , drop = FALSE]
  rownames(out) <- NULL
  out
}


# An F-test of the contrasts L b (q x p) of one metric's mixed model, as
# lmerTest's: F = (L b)' (L V L')^-1 (L b) / q, with Satterthwaite's
# denominator degrees of freedom for one contrast, and for several Fai &
# Cornelius' (1996): each eigen-direction of L V L' gets Satterthwaite's
# nu_k, E = sum nu_k / (nu_k - 2), and ddf = 2 E / (E - q); 2 when any
# nu_k <= 2, and the common nu_k when they are all equal (within 1e-6), as
# lmerTest's outputs show. Returns c(f, ddf).
lmm_ftest <- function (L, b, V, dV, A, sigma) {

  if (anyNA(b) || anyNA(V) || anyNA(dV) || anyNA(A) || !is.finite(sigma))
    return (c(NaN, NaN))

  Am  <- matrix(c(A[[1]], A[[2]], A[[2]], A[[3]]), 2L)
  sat <- function (l) {
    v <- drop(l %*% V %*% l)
    g <- c(drop(l %*% dV %*% l), 2 * v / sigma)
    q <- drop(g %*% Am %*% g)
    if (q > 0) 2 * v^2 / q else NaN
  }

  q  <- nrow(L)
  Lb <- drop(L %*% b)
  if (q == 1L) {
    l <- L[1, ]
    return (c(Lb^2 / drop(l %*% V %*% l), sat(l)))
  }

  e  <- eigen(L %*% V %*% t(L), symmetric = TRUE)
  PL <- t(e$vectors) %*% L
  f  <- sum(drop(t(e$vectors) %*% Lb)^2 / e$values) / q
  nu <- apply(PL, 1L, sat)
  if (anyNA(nu)) return (c(f, NaN))

  # Settled from lmerTest's outputs: equal nu_k (as a balanced design's
  # between-subject contrasts have) give that df; otherwise any nu_k <= 2
  # gives 2 (as does E <= q, which needs one).
  if (max(nu) - min(nu) <= 1e-6 * max(nu)) return (c(f, mean(nu)))
  if (any(nu <= 2)) return (c(f, 2))
  E <- sum(nu / (nu - 2))
  c(f, 2 * E / (E - q))
}



# The Wald chi-square statistic of the contrasts L b (q x p) of one
# metric's mixed model, (L b)' (L V L')^-1 (L b), with V the fit's own
# Var(b), as car's Anova() and linearHypothesis() (test = 'Chisq').
lmm_wald <- function (L, b, V) {
  if (anyNA(b) || anyNA(V)) return (NaN)
  Lb <- drop(L %*% b)
  tryCatch(drop(Lb %*% solve(L %*% V %*% t(L), Lb)), error = function (e) NaN)
}



#------------------------------------------------------------------------------
# alpha_cor().
#------------------------------------------------------------------------------
alpha_cor_fit <- function (env, xname) {

  conf_level <- alpha_conf_level(env$conf_level)
  method     <- env$method
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !method %in% c('spearman', 'pearson'))
    stop_input("`method` must be 'spearman' or 'pearson'.", arg = 'method')

  inp <- alpha_group_input(env, xname, categorical = FALSE)
  X   <- inp$X
  y   <- as.double(inp$groups)
  if (!all(is.finite(y)))
    stop_input('`groups` must not have infinite values.', arg = 'groups')

  res <- .Call(C_alpha_cor, X, y, method == 'spearman', env$cpus)
  n   <- res$n
  r   <- res$r
  r[n < 3L] <- NaN
  df  <- n - 2

  if (method == 'pearson') {
    stat <- sqrt(df) * r / sqrt(1 - r^2)
    z    <- atanh(r)
    se   <- 1 / sqrt(n - 3)
    zq   <- stats::qnorm((1 + conf_level) / 2)
    lo   <- ifelse(n > 3, tanh(z - zq * se), NaN)
    hi   <- ifelse(n > 3, tanh(z + zq * se), NaN)
    tt   <- stat
  }
  else {
    stat <- (n^3 - n) * (1 - r) / 6
    rr   <- 1 - 6 * stat / (n * (n^2 - 1))
    tt   <- rr / sqrt((1 - rr^2) / df)
    lo   <- hi <- rep(NaN, length(r))
  }
  p <- 2 * pmin(stats::pt(tt, df), stats::pt(tt, df, lower.tail = FALSE))
  p <- pmin(p, 1)

  out <- data.frame(
    metric    = inp$metrics,
    n         = as.integer(n),
    estimate  = r,
    statistic = stat,
    dof       = as.double(df),
    ci_lower  = lo,
    ci_upper  = hi,
    p_value   = p,
    stringsAsFactors = FALSE )

  alpha_result(
    out, 'alpha_cor',
    n_samples   = nrow(X),
    correlation = method,
    conf_level  = conf_level,
    values      = list(x = alpha_x(X, inp$metrics), groups = y, name = inp$name) )
}



#------------------------------------------------------------------------------
# Printing: the table (print_mieco), then a kruskal or lm result's pairs.
#------------------------------------------------------------------------------

print_mieco_alpha_test <- function (x, n = NULL, width = NULL, digits = 3L, ...) {
  print_alpha_test(x, n = n, width = width, digits = digits)
}


print_alpha_test <- function (x, n = NULL, width = NULL, digits = 3L) {

  df  <- mieco_plain(x)
  sym <- print_sym()
  parts <- if (is_mieco(x, 'split')) attr(x, 'split', exact = TRUE)
  if (!is.null(parts)) {
    x  <- print_split_tables(x)
    df <- mieco_plain(x)
  }
  cat(
    print_table_lines(
      df,
      c(sprintf('A data.frame: %d %s %d', nrow(df), sym$times, length(df)), alpha_print_label(x), print_split_label(parts)),
      n = n, width = width, digits = digits, below = clme_p_bounds(x, df),
      attrs = print_attrs(x, c('names', 'row.names', 'class')) ),
    sep = '\n' )
  gam  <- identical(attr(x, 'method', exact = TRUE), 'alpha_gam')
  clme <- identical(attr(x, 'method', exact = TRUE), 'alpha_clme')

  # alpha_gam()'s smooth terms.
  st <- attr(x, 'smooths', exact = TRUE)
  if (gam && is.data.frame(st)) {
    cat('\n')
    cat(
      print_table_lines(
        st,
        c(sprintf('A data.frame: %d %s %d', nrow(st), sym$times, length(st)),
          'Smooth terms (approximate p-values)'),
        n = n, width = width, digits = digits ),
      sep = '\n' )
  }

  # alpha_lm()'s model means or slopes, and what they are tested against.
  tr  <- attr(x, 'trend', exact = TRUE)
  mu  <- attr(x, 'mu', exact = TRUE)
  alt <- attr(x, 'alternative', exact = TRUE)
  against <- if (!is.null(mu) || !is.null(alt))
    paste0(', tested against ', if (is.null(mu)) 0 else format(mu),
           if (!is.null(alt)) paste0(' (', alt, ')'))
  mn <- attr(x, 'means', exact = TRUE)
  if (is.data.frame(mn)) {
    cat('\n')
    cat(
      print_table_lines(
        mn,
        c(sprintf('A data.frame: %d %s %d', nrow(mn), sym$times, length(mn)),
          if (gam) 'Fitted values (link and se_link on the link scale)'
          else if (clme) 'The levels\' means: constrained (estimate), unconstrained, and under the null'
          else paste0(if (is.null(tr)) 'Model means' else paste0('Slopes along ', tr), against)),
        n = n, width = width, digits = digits ),
      sep = '\n' )
  }

  # alpha_clme()'s individual tests, and covariates.
  cs <- if (clme) attr(x, 'constraints', exact = TRUE)
  if (is.data.frame(cs)) {
    pa  <- attr(x, 'p_adjust', exact = TRUE)
    adj <- if (is.null(pa) || pa == 'none') ' (p-values not adjusted)'
           else paste0(' (p-values adjusted by ', p_adjust_name(pa), ')')
    cat('\n')
    cat(
      print_table_lines(
        cs,
        c(sprintf('A data.frame: %d %s %d', nrow(cs), sym$times, length(cs)),
          paste0("The winning pattern's constraints, by Williams-type tests", adj)),
        n = n, width = width, digits = digits, below = clme_p_bounds(x, cs) ),
      sep = '\n' )
  }
  cf <- if (clme) attr(x, 'coef', exact = TRUE)
  if (is.data.frame(cf)) {
    cat('\n')
    cat(
      print_table_lines(
        cf,
        c(sprintf('A data.frame: %d %s %d', nrow(cf), sym$times, length(cf)), 'Covariates, in the constrained fit'),
        n = n, width = width, digits = digits ),
      sep = '\n' )
  }

  pw <- attr(x, 'pairwise', exact = TRUE)
  if (is.data.frame(pw)) {
    pa   <- attr(x, 'p_adjust', exact = TRUE)
    what <- if (identical(attr(x, 'posthoc', exact = TRUE), 'dunn')) "Dunn's tests"
            else if (identical(attr(x, 'posthoc', exact = TRUE), 'kruskal')) 'Kruskal-Wallis tests of each pair'
            else if (!is.null(tr)) paste0('Pairwise contrasts of the slopes along ', tr, against)
            else paste0('Pairwise contrasts', against)
    if (identical(attr(x, 'statistic', exact = TRUE), 'wald')) what <- paste(what, '(z-tests)')
    if (gam) what <- 'Pairwise differences of the curves (z-tests, on the link scale)'
    adj  <- if (is.null(pa) || pa == 'none') ' (p-values not adjusted)'
            else paste0(' (p-values adjusted by ', p_adjust_name(pa), ')')
    cat('\n')
    cat(
      print_table_lines(
        pw,
        c(sprintf('A data.frame: %d %s %d', nrow(pw), sym$times, length(pw)), paste0(what, adj)),
        n = n, width = width, digits = digits ),
      sep = '\n' )
  }
  if (!is.null(parts)) print_split_notes(x, width)
  invisible(x)
}


# The header of a printed result: the test's name (and for alpha_lm(),
# what it tested).
alpha_print_label <- function (x) {
  m <- attr(x, 'method', exact = TRUE)
  if (is.null(m)) return (NULL)
  nm <- alpha_method_name(m)
  if (m == 'alpha_cor') {
    cm <- attr(x, 'correlation', exact = TRUE)
    if (identical(cm, 'spearman')) nm <- "Spearman's rank correlation"
    if (identical(cm, 'pearson'))  nm <- "Pearson's correlation"
  }
  if (m == 'alpha_ttest' && isTRUE(attr(x, 'var_equal', exact = TRUE))) nm <- "Student's t-test"
  if (m == 'alpha_clme') {
    st <- attr(x, 'statistic', exact = TRUE)
    nb <- attr(x, 'n_bootstraps', exact = TRUE)
    nm <- paste0(
      nm, if (!is.null(attr(x, 'random', exact = TRUE))) ' with a random intercept', ': ',
      if (identical(st, 'williams')) "Williams-type statistic" else 'likelihood-ratio-type statistic',
      if (!is.null(nb)) paste0(', ', nb, ' bootstrap samples') )
  }
  if (m == 'alpha_gam') {
    fam <- attr(x, 'family', exact = TRUE)
    lnk <- attr(x, 'link', exact = TRUE)
    if (!is.null(fam))
      nm <- paste0(nm, ' (', fam, if (!is.null(lnk)) paste0(', ', lnk, ' link'), ')')
    nm <- paste0(nm, ': parametric coefficients')
  }
  if (m == 'alpha_lm') {
    mixed <- !is.null(attr(x, 'random', exact = TRUE))
    if (mixed) nm <- 'Linear Mixed Model'
    if (mixed && isFALSE(attr(x, 'reml', exact = TRUE))) nm <- paste(nm, '(maximum likelihood)')
    by <- attr(x, 'by', exact = TRUE)
    st <- attr(x, 'statistic', exact = TRUE)
    if (!is.null(by))
      nm <- paste0(nm, ': ', lm_by_label(by, if (is.null(st)) 'f' else st))
    if (mixed && identical(st, 'lrt') && !isFALSE(attr(x, 'reml', exact = TRUE)))
      nm <- paste(nm, '(of maximum likelihood refits)')
  }
  nm
}


# What alpha_lm()'s table holds, by `by` and `statistic`.
lm_by_label <- function (by, statistic) {
  if (by == 'random') return ('likelihood-ratio tests of the random effects')
  if (by == 'onedf')
    return (if (statistic == 'wald') 'coefficients (z-tests)' else 'coefficients')
  test <- switch(statistic, f = 'F-test', lrt = 'likelihood-ratio test', wald = 'Wald chi-square test')
  switch(by,
    terms   = paste0('sequential ', test, 's (type I)'),
    margin  = paste0(test, 's of each term (marginal)'),
    joint   = paste0('joint ', test, ' of a term and its interactions'),
    overall = paste0(test, ' of the model'),
    by )
}

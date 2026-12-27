# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Per-feature Wilcoxon, t and Linear Model Tests
#'
#' Tests each feature of a normalized count table for differential
#' abundance with a classical test: Wilcoxon's rank-sum test
#' (`da_wilcoxon()`), Welch's t-test (`da_ttest()`), or a linear model
#' (`da_lm()`), with the p-values adjusted for testing every feature. Each
#' gives, feature by feature, the results of base R's [stats::wilcox.test()],
#' [stats::t.test()] or [stats::lm()], computed in parallel C from a sparse
#' table without a dense copy. They are [alpha_wilcoxon()], [alpha_ttest()]
#' and [alpha_lm()] run on every feature's transformed values: the same
#' code, so `da_lm()` also takes a random intercept, `(1 | subject)`, or
#' random slopes, `(day | subject)`, F-tests of whole terms (`by`), and
#' each feature's model means and pairwise comparisons (`pairwise`, `at`,
#' `trend`).
#'
#' @inheritParams ancom
#'
#' @param counts  A numeric matrix of non-negative abundances (samples
#'        \eqn{\times} features), or any of the objects listed under **Input
#'        Types**. Negative values are allowed with `norm = 'none'`, for a
#'        table that is already transformed.
#'
#' @param contrast  Which samples to compare, as `c(treatment, reference)`,
#'        two values of `groups`. A positive effect means more abundant in
#'        the treatment group. Use `NA` as the reference to compare the
#'        treatment group with all other samples pooled; with two named
#'        groups, samples in other groups are left out. With `NULL` (the
#'        default), the treatment is the **first** group (in sorted order,
#'        or a factor's first level) and the reference is all other samples,
#'        as for [dirmult_ttest()].
#'
#' @param formula  `da_lm()`: the model, a one-sided formula over the columns of
#'        `data`, such as `~ status + age`, or the same as a string. It may
#'        hold interactions and functions, such as `log(age)`: see
#'        [mieco_formula]. Every factor (and character or logical column) is
#'        coded with treatment contrasts, its first level (in sorted order, or
#'        a factor's own order) the reference. `NULL` (the default) is
#'        `~ groups`.
#'
#' @param data  A data frame of sample metadata, with the variables of
#'        `groups` or `formula`. Its rows are matched to the samples of
#'        `counts` by name when both have names, else by position.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param groups  The grouping to compare: the name of a column of `data`,
#'        or a vector with one value per sample. `da_lm()`: one variable,
#'        as the whole model `~ groups`; not used with `formula`.
#'
#' @param term  `da_lm()`, with `formula`: the name of its term of interest
#'        (the one [plot()] shows by default), a variable of `data` that is
#'        a term of `formula`. `NULL` (the default) for the first term.
#'
#' @param by  `da_lm()`: what to test, as [alpha_lm()]'s `by`. `'onedf'`
#'        (the default) for a t-test of each coefficient: an effect with a
#'        direction and an interval, one row per feature and coefficient.
#'        The others give F-tests, one row per feature and term, which
#'        answer "does this term matter?" with one p-value however many
#'        coefficients it has (a factor with three levels, or a spline):
#'        `'margin'` for an F-test of each term that can be dropped from the
#'        model ([stats::drop1()]); `'terms'` for sequential F-tests, in the
#'        order of `formula` ([stats::anova()]); `'joint'` for one F-test of
#'        the term of interest (`term`, else the first term) together with
#'        every term that contains it, such as `group` with
#'        `group:splines::ns(day, 3)`: do the groups' curves differ at all?;
#'        `'overall'` for one F-test of the whole model. Mixed models take
#'        `'onedf'`, `'margin'` or `'joint'`, and `'random'` for
#'        likelihood-ratio tests of the random effects (as lmerTest's
#'        `ranova()`; see [alpha_lm()]).
#'
#' @param pairwise  `da_lm()`: if `TRUE`, also compare every pair of the
#'        term of interest's levels (`term`, or `groups`), feature by
#'        feature, within each feature's fitted model, as [alpha_lm()]'s
#'        `pairwise` (emmeans' `pairs()`): the `pairwise` attribute, and
#'        each level's model mean in the `means` attribute (see "Model
#'        means, slopes and pairs" in [alpha_lm()]). Their p-values are
#'        adjusted by `p_adjust` over the features, for each pair (at each
#'        `at` value). Default: `FALSE`.
#'
#' @param at  `da_lm()`: where to take the model means and pairs, as
#'        [alpha_lm()]'s `at`: positions on the x-axis, such as `at = c(7,
#'        28)`, or a list naming variables, such as `at = list(day = c(7,
#'        28), diet = 'high')`. `NULL` (the default): where the comparison
#'        depends on a numeric variable, at its median.
#'
#' @param trend  `da_lm()`: the name of a numeric variable of `formula`,
#'        such as `trend = 'day'`, for the slopes along it (each level's,
#'        and their pairwise differences) instead of the means, as
#'        [alpha_lm()]'s (emmeans' `emtrends()`). `NULL` (the default)
#'        compares means.
#'
#' @param mu  `da_lm()`: the value that the coefficients (`by =
#'        'onedf'`), the model means or slopes, and their pairwise
#'        differences are tested against. Default: `0`.
#'
#' @param alternative  `da_lm()`, with `mu`: `'two.sided'` (the default),
#'        `'less'` or `'greater'`; one-sided tests get one-sided p-values
#'        and intervals, as [stats::t.test()].
#'
#' @param statistic  `da_lm()`: the statistic of the tests, as
#'        [alpha_lm()]'s. `'f'` (the default): t- and F-tests. `'lrt'`:
#'        likelihood-ratio chi-square tests of whole terms, of maximum
#'        likelihood fits (by `'margin'`, `'terms'`, `'joint'` or
#'        `'overall'`, not `'onedf'`; a REML fit is refitted by ML, as
#'        lme4's `drop1()` and `anova()` do). `'wald'`: Wald chi-square tests
#'        of terms (as `car::Anova()`), and z-tests of the coefficients by
#'        `'onedf'`, and of the means and pairs. `'lrt'` has no test of
#'        coefficients, means or pairs (`pairwise`, `at`, `trend`). See
#'        "Likelihood-ratio and Wald chi-square tests" in [alpha_lm()].
#'
#' @param reml  `da_lm()`, for mixed models: `TRUE` (the default) to fit
#'        them by restricted maximum likelihood (REML), `FALSE` by maximum
#'        likelihood (ML), as `lme4::lmer(REML = )`. With random slopes, ML
#'        fits give no F- or t-tests: only `by = 'random'`, or `statistic =
#'        'lrt'` or `'wald'` (see [alpha_lm()]). No effect on models without
#'        random effects.
#'
#' @param norm  How to transform each sample before testing: `'clr'` (the
#'        default), `'log'` (log relative abundance, "log-TSS"), `'rclr'`,
#'        `'percent'` (relative abundance, "TSS"), a library-size
#'        normalization (`'css'`, `'tmm'`, `'rle'`, `'rle_poscounts'` or `'gmpr'`; see
#'        [size_factors()]), or any other choice of [normalize()] but
#'        `'chisq'`. With `'rclr'`, zeros are missing values, left out
#'        of their feature's test. See **Normalization**.
#'
#' @param pseudocount  For `norm = 'clr'` or `'log'`: the value added to
#'        every abundance before taking logs. `"auto"` (the default) adds nothing when `counts` has no zeros, else
#'        half the smallest value above zero, to two significant digits (0.5
#'        for counts), and says so (see [mieco_conditions]); `NULL` is the
#'        same. See
#'        **Pseudocount** below. Ignored for other norms.
#'
#' @param subjects  `da_wilcoxon()`, `da_ttest()`: for a paired test (before
#'        and after, two body sites of one person, twins), each sample's
#'        subject: the name of a column of `data`, or a vector with one
#'        value per sample, by the same rule as `groups`. Each subject must
#'        have at most one sample on each side of `contrast`; subjects with
#'        a sample on only one side are left out, with a message. Then
#'        `da_wilcoxon()` is Wilcoxon's signed rank test and `da_ttest()`
#'        the paired t-test, of each feature's differences between each
#'        subject's two samples (see [alpha_wilcoxon()]'s "Paired and
#'        stratified tests"). `NULL` (the default) for independent groups.
#'
#' @param strata  `da_wilcoxon()`: for a stratified (blocked) test, each
#'        sample's stratum (study, batch, country), as `subjects`: each
#'        feature is ranked within each stratum, and the strata's statistics
#'        combined, so that a difference between studies can't pass for a
#'        difference between groups, as in the meta-analyses of Wirbel et al.
#'        (2019). Not with `subjects`. For a t-test within strata, use
#'        `da_lm()` with the strata in `formula`. `NULL` (the default) for
#'        none.
#'
#' @param strata_method  `da_wilcoxon()`, with `strata`: which stratified
#'        test, as [alpha_wilcoxon()]'s: `'coin'` (the default; coin's
#'        `wilcox_test(y ~ g | stratum)`, as Wirbel et al. 2019), `'within'`
#'        (ranks within strata) or `'van_elteren'` (ranks within strata,
#'        weighted by \eqn{1 / (N_b + 1)}).
#'
#' @param gfc_probs  `da_wilcoxon()`: the quantiles of the generalized fold
#'        change (`gfc`), probabilities from 0 to 1. Default:
#'        `seq(0.1, 0.9, 0.05)`, SIAMCAT's `probs.fc`.
#'
#' @param var_equal  `da_ttest()`: `FALSE` (the default) for Welch's t-test,
#'        `TRUE` for Student's, with a pooled variance (`t.test()`'s
#'        `var.equal`).
#'
#' @param conf_level  The confidence level of the intervals (`ci_lower`,
#'        `ci_upper`). Strictly between 0 and 1. Default: `0.95`.
#'
#' @param alpha  The significance level of the adjusted p-values: `reject`
#'        is `p_adjusted <= alpha`. Strictly between 0 and 1. Default:
#'        `0.05`.
#'
#' @param p_adjust  How to adjust the p-values for testing every feature
#'        (separately for each covariate or term, in `da_lm()`, and for
#'        each of its model means and pairs): any method of
#'        [stats::p.adjust()] (`'BH'`, the default, as mieco's other DA
#'        methods and the benchmarks below; `'holm'`, `'hochberg'`,
#'        `'hommel'`, `'bonferroni'`, `'BY'`, `'fdr'`, `'none'`). `NaN`
#'        p-values are left out of the family.
#'
#' @param split  To run the method separately within each level of a column
#'        of `data` (each body site, say): its name, or one value per sample,
#'        as `groups`. The result then has the rows of every level, with
#'        p-values adjusted over all of them, and volcano and MA plots with a
#'        panel per level: see "Splitting" below, and [mieco_split], also for
#'        what it takes to run and for the features that a level lacks.
#'        Not the same as `strata`.
#'        `NULL` (the default) for one analysis of all the samples.
#'
#' @param split_adjust  With `split`: `'all'` (the default) adjusts the
#'        p-values by `p_adjust` over the features of all the levels
#'        together, `'level'` within each level alone.
#'
#' @return A mieco result (see [mieco]): a data frame with a row per
#'   feature (`da_lm()`: per feature and covariate, or term), in the order
#'   of `counts`, of kind `c("da_wilcoxon", "da", "features")`,
#'   `c("da_ttest", "da", "features")` or `c("da_lm", "da", "features")`
#'   (see [mieco_kinds]), whose plots are described in [da_ttest_plots].
#'   Every result starts with `feature`
#'   (the feature's name, or its index as text) and ends with `p_value`,
#'   `p_adjusted` (adjusted with `p_adjust`), and `reject` (`p_adjusted <=
#'   alpha`; `FALSE` where `NaN`). In between:
#'
#'   * `da_wilcoxon()`: `w`, Wilcoxon's \eqn{W} (`wilcox.test()`'s
#'     statistic: the treatment's rank sum minus its smallest possible
#'     value); `auc`, \eqn{W / (n_1 n_2)}, the probability that a
#'     treatment sample's value is above a reference sample's (ties count
#'     half); `median_diff`, the treatment's median minus the
#'     reference's; `gfc`, the generalized fold change (see **Generalized
#'     fold change**); and `mean`, the mean of both groups' values. With
#'     `strata`, `w` is the stratified test's statistic (see
#'     `strata_method`), followed by its `z`, and `auc` is within strata
#'     (the strata's \eqn{U} summed, over their \eqn{n_1 n_2} summed). With
#'     `subjects`: `v`, Wilcoxon's signed rank statistic \eqn{V} (the sum of
#'     the ranks of the absolute differences that are positive);
#'     `median_diff`, the median of the differences; `gfc`; `mean`.
#'   * `da_ttest()`: `diff`, the treatment's mean minus the reference's;
#'     `ci_lower`, `ci_upper`, its confidence interval; `t`; `dof`, the
#'     degrees of freedom (Welch-Satterthwaite's, or \eqn{n_1 + n_2 - 2});
#'     `pooled_sd`, the pooled within-group standard deviation; and `mean`,
#'     the mean of both groups' values. With `subjects`: `diff` is the mean
#'     difference, `dof` is \eqn{n - 1}, and `sd_diff`, the differences'
#'     standard deviation, replaces `pooled_sd`.
#'   * `da_lm()`: by `'onedf'`, `covariate`, the design column
#'     (`'(Intercept)'` first, then as [stats::model.matrix()] names them);
#'     `estimate`, its coefficient; `se`; `t`; for mixed models `dof`
#'     (Satterthwaite's degrees of freedom, or with random slopes
#'     Kenward-Roger's, which differ by coefficient);
#'     and `ci_lower`, `ci_upper`. Coefficients that can't be estimated (an
#'     aliased column, as `lm()`'s `NA`) are `NaN`. By `'margin'`,
#'     `'terms'` or `'joint'`, `term` (for `'joint'`, the terms tested,
#'     such as `"group + group:splines::ns(day, 3)"`), `df`, `sum_sq`,
#'     `mean_sq`, `f` (the F statistic), `den_df` (its denominator degrees
#'     of freedom); by `'overall'`, `df`, `den_df` and `f`. Unlike
#'     [alpha_lm()], `'terms'` has no `"Residuals"` rows: their degrees of
#'     freedom and standard deviation are the `dof` and `resid_sd`
#'     attributes. By `'random'`, as [alpha_lm()]'s without its `"<none>"`
#'     rows (the model's own likelihood is in the attributes): `term` (the
#'     random term removed or reduced), `n_params`, `log_lik`, `aic` (of
#'     the reduced model), `lrt`, `df`. With `statistic = 'lrt'`, the
#'     tests of fixed terms have the same columns (of the model each test
#'     compares against); with `statistic = 'wald'`, `term`, `df`, `chisq`
#'     (by `'overall'`, no `term`), and by `'onedf'` `z` replaces `t`, with
#'     no `dof`.
#'
#'     With `pairwise = TRUE`, the `pairwise` attribute has [alpha_lm()]'s
#'     pairs for each feature: `feature`, a column per variable that `at`
#'     sets, `group1`, `group2`, `estimate` (the difference between the two
#'     levels' model means, or slopes with `trend`, in the units of
#'     `norm`), `se`, `dof`, `t`, `ci_lower`, `ci_upper`, `cohen_d`,
#'     `p_value`, then `p_adjusted` (adjusted over the features, for each
#'     pair at each `at` value) and `reject`. With `pairwise`, `at` or
#'     `trend`, the `means` attribute has `feature`, the `at` columns,
#'     `group` (each level of the term of interest, when categorical),
#'     `estimate` (the model mean, or slope), `se`, `dof`, `t`,
#'     `ci_lower`, `ci_upper`, `p_value`, `p_adjusted` (over the features,
#'     for each mean) and `reject`. Rows are by feature, then pair or mean.
#'     With `statistic = 'wald'`, `z` replaces `t`, with no `dof`. These
#'     tables are plain data frames: [da_table()] and the plots read the
#'     main table only.
#'
#'   Effects are differences in the units of `norm`: of natural logs for
#'   `'clr'`, `'rclr'` and `'log'` (log fold changes; `'clr'` and `'rclr'`
#'   relative to each sample's geometric mean), of proportions for
#'   `'percent'`.
#'
#'   Attributes: `method` (the function's name), `norm`, `pseudocount`,
#'   `alpha`, `p_adjust`, `log_base` (`exp(1)` for the log norms, `NA`
#'   otherwise), and for `da_wilcoxon()` and `da_ttest()`: `contrast` (the
#'   treatment and reference groups; the reference is `NA` when all other
#'   samples were pooled) and `n` (the number of samples on each side; with
#'   `subjects`, of pairs), `paired` (`TRUE` with `subjects`) and
#'   `strata_method` (with `strata`); `da_wilcoxon()`: `gfc_probs`;
#'   `da_ttest()` and `da_lm()`: `conf_level`; `da_ttest()`: `var_equal`;
#'   `da_lm()`: `formula`, `term` (the term of interest: the `term`
#'   argument, or the variable of `groups`; `NULL` with `formula` and no
#'   `term`),
#'   `by`, `statistic` (when not `'f'`, nor `by = 'random'`), `mu` and
#'   `alternative` (when not `0` and `'two.sided'`), `trend`, `means` and
#'   `pairwise` (above), `design` (the model matrix), and per feature (named by feature):
#'   `dof` (the residual degrees of freedom; linear models), `mean` (the
#'   mean of its transformed values) and `resid_sd` (the residual standard
#'   deviation, `sigma()` of its `lm()` or `lmer()`), `log_lik`, `n_params`,
#'   `aic` and `bic` (as [alpha_lm()]'s: `logLik()`, its parameters,
#'   `AIC()` and `BIC()` of the feature's `lm()` or `lmer()`); for mixed
#'   models also `reml` (`TRUE` for REML fits), `random` (the subjects'
#'   variable) and per feature `random_sd` (the random intercept's
#'   standard deviation), or with random slopes `random_effects` (a data
#'   frame as [alpha_lm()]'s, with a `feature` column).
#'
#' @details
#' **The tests.** For each feature, the transformed values of the treatment
#' and reference samples are compared:
#'
#' * `da_wilcoxon()`: `wilcox.test(trt, ref)`, two-sided, with the defaults
#'   of R 4.6, whatever version of R is running: when both sides have fewer
#'   than 50 values, the exact p-value (with ties, from the exact
#'   distribution of the rank sum given the ties, as the Streitberg-Rohmel
#'   shift algorithm computes it; twice the smaller tail); otherwise the
#'   normal approximation, with the variance corrected for ties and a
#'   continuity correction. Before R 4.6, `wilcox.test()` used the normal
#'   approximation whenever there were ties, so its p-values differ there.
#'   Ties are equal values (with `norm = 'clr'`, all of a sample's zeros
#'   are one value, and zeros tie across samples only with `'percent'` or
#'   `'none'`). A feature whose values are all equal gets a p-value of 1.
#' * `da_ttest()`: `t.test(trt, ref, var.equal = var_equal, conf.level =
#'   conf_level)`.
#' * With `subjects`: `wilcox.test(trt, ref, paired = TRUE)` and
#'   `t.test(trt, ref, paired = TRUE)` of the subjects' values, as
#'   [alpha_wilcoxon()] and [alpha_ttest()] with `subjects`, which say how
#'   the signed rank test treats ties and zeros: a feature absent from both
#'   of a subject's samples has a difference of 0 there, which is ranked.
#'   Differences that only rounding separates tie, so that samples of one
#'   depth give the same result as counts (`norm = 'none'`) and as shares
#'   (`'percent'`). A pair with a missing value (with `'rclr'`) is left out
#'   of that feature's test.
#' * With `strata`: the stratified rank-sum test of [alpha_wilcoxon()], on
#'   each feature (normal approximation, as coin's `wilcox_test(y ~ g |
#'   stratum)`).
#' * `da_lm()`: `lm(y ~ ...)` of the feature's values `y` on the design of
#'   `formula`, every coefficient tested against 0 with its t statistic
#'   (`summary.lm()`), with intervals as [stats::confint()]. A factor with
#'   several levels gets a test per level against the reference (as
#'   ANCOM-BC); `by = 'margin'` tests the factor as a whole (as `drop1(fit,
#'   test = 'F')`). With `norm = 'rclr'`, each feature is fitted to the
#'   samples it was observed in, so its degrees of freedom (and, if a level
#'   has none of them, its aliased coefficients) are its own.
#' * `da_lm()` with one random intercept in `formula`, such as `~ group +
#'   day + (1 | subject)`, for repeated samples of the same subjects:
#'   `lmerTest::lmer(y ~ ...)` per feature, fitted by REML (or with `reml =
#'   FALSE`, by maximum likelihood), with Satterthwaite's degrees of
#'   freedom, as [alpha_lm()] (see there for the F-tests, singular fits and
#'   `by = 'random'`). Random slopes, such as `(day |
#'   subject)`, give each subject a line (or curve) of its own, with
#'   Kenward-Roger's degrees of freedom (see "Random slopes" in
#'   [alpha_lm()]). A feature whose model can't be fitted (too few values or
#'   subjects left, with `'rclr'`) gets `NaN` results, with a warning. A
#'   natural spline term, such as `splines::ns(day, 3)`, fits a curve over
#'   time instead of a straight line (see "Curves over time" in
#'   [alpha_lm()]).
#'
#' Where base R stops with an error, these give `NaN` statistics and
#' p-values (never rejected) for that feature: a side with no values (with
#' `'rclr'`) or a single value (Welch's t-test, with a warning when a whole
#' side of the contrast has one sample), or, for the t-test, a feature
#' whose values are constant ("data are essentially constant").
#'
#' **Normalization.** The tests compare relative abundances, not absolute
#' ones: with `'clr'`, relative to each sample's geometric mean, so that a
#' change in a few abundant features shifts every other feature a little
#' the other way; with `'percent'` or `'log'`, relative to each sample's
#' total. [ancombc()], [ancom()] and [dirmult_ttest()] deal with that
#' differently. In the benchmarks of Wirbel et al. (2024) on realistic
#' simulations, the Wilcoxon test, t-test and linear models were among the
#' few methods to control false discoveries, and adjusting the linear model
#' for confounders (`formula = ~ group + confounder`) mitigated them; they
#' found the clr *lowered* the Wilcoxon test's sensitivity, while log
#' relative abundances (`norm = 'log'`) raised the t-test's and the linear
#' model's. Pelto et al. (2025) found the Wilcoxon test on relative
#' abundances (`norm = 'percent'`) and the t-test among the most
#' replicable methods across 69 gut datasets. The default (`'clr'`)
#' follows the compositional reading of the other DA methods; try the
#' others with [da_test()].
#'
#' **Generalized fold change.** `gfc` is SIAMCAT's effect size (Wirbel et
#' al. 2019, 2021): the mean, over the quantiles \eqn{q} of `gfc_probs`, of
#' the treatment's quantile minus the reference's, \eqn{\frac{1}{|Q|}
#' \sum_q (Q_{trt}(q) - Q_{ref}(q))}, each by R's `quantile(type = 7)` of
#' the side's values in the units of `norm`. Unlike a difference of
#' medians, it still moves when most values are zeros. SIAMCAT's
#' `check.associations()` takes it of \eqn{\log_{10}} relative abundances
#' plus 1e-6: give those values, `log10(rel + 1e-6)`, with `norm = 'none'`
#' for SIAMCAT's `fc` and `auc`. (`norm = 'log'` with `pseudocount = 1e-6`
#' gives the same `gfc` times \eqn{\log 10}, to rounding, but its zeros
#' may not tie exactly across samples, which changes `auc` and the
#' p-values a little.) SIAMCAT's p-values are always the normal
#' approximation's (`wilcox.test(exact = FALSE)`); these are exact for small
#' groups. With `strata`, the quantiles are of each side's values over all
#' strata; with `subjects`, of the paired samples.
#'
#' **Computation.** The table is transformed per sample in C, without a
#' dense copy, and each feature is tested in parallel; each feature's
#' result depends only on its own values, so results are identical for any
#' number of `cpus`. The p-values, from the statistics, are those of base R
#' to rounding (about \eqn{10^{-12}}); `da_lm()` decomposes the design once
#' (a pivoted Householder QR, as `lm()`), and again per feature only for
#' features with missing values. The tests are those of the `alpha_`
#' functions, reading the transformed table feature by feature.
#'
#' @inheritSection pseudocount_section Pseudocount
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('streitberg1986', 'vanelteren1960', 'wirbel2019', 'wirbel2021', 'wirbel2024', 'pelto2025')`
#'
#' @seealso [da_test()], [ancombc()], [dirmult_ttest()], [ancom()],
#'   [normalize()], [replace_zeros()].
#'
#' @export
#' @examples
#'     # b1 and b2 are less abundant under treatment.
#'     x <- rbind(
#'       c( 20, 110, 100, 101, 100, 103, 104),
#'       c( 33, 110, 120, 100, 101, 100, 102),
#'       c( 12, 110, 100, 110, 100,  50,  90),
#'       c(202, 201,   9,  10,  10,  11,  11),
#'       c(200, 202,  10,  10,  13,  10,  10),
#'       c(203, 201,  14,  10,  10,  13,  12) )
#'     colnames(x) <- paste0('b', 1:7)
#'     grp <- rep(c('treatment', 'placebo'), each = 3)
#'
#'     da_ttest(x, grp, contrast = c('treatment', 'placebo'))
#'
#'     # With relative abundances (TSS), as the benchmarks.
#'     da_wilcoxon(x, grp, norm = 'percent', p_adjust = 'BH')
#'
#'     # Three subjects, sampled under treatment and placebo: paired tests.
#'     subj <- c('s1', 's2', 's3', 's1', 's2', 's3')
#'     da_wilcoxon(x, grp, subjects = subj, norm = 'log', pseudocount = 1)
#'     da_ttest(x, grp, subjects = subj, contrast = c('treatment', 'placebo'))
#'
#'     # Two studies: compared within each.
#'     study <- c('A', 'A', 'B', 'A', 'B', 'B')
#'     da_wilcoxon(x, grp, strata = study, pseudocount = 1)
#'
#'     # A linear model, adjusted for a covariate.
#'     meta <- data.frame(trt = grp, age = c(30, 41, 52, 33, 45, 50))
#'     res <- da_lm(x, ~ trt + age, meta, term = 'trt')
#'     res
#'     plot(res)
#'
#'     # Three samples from each of 8 mice: a random intercept per mouse,
#'     # and one F-test of diet's two coefficients per feature.
#'     set.seed(1)
#'     mice <- data.frame(
#'       mouse = rep(paste0('m', 1:8), each = 3),
#'       diet  = rep(c('chow', 'fat', 'fiber', 'chow'), each = 6),
#'       day   = rep(c(0, 7, 14), 8) )
#'     y <- matrix(rpois(24 * 10, 50), 24, dimnames = list(NULL, paste0('f', 1:10)))
#'     da_lm(y, ~ diet + day + (1 | mouse), mice, by = 'margin')
#'
#'     # Each mouse its own slope over the days, too.
#'     res <- da_lm(y, ~ diet + day + (day | mouse), mice, by = 'margin')
#'     attr(res, 'random_effects')
#'
#'     # Do the mice differ at all? Likelihood-ratio tests of the random
#'     # intercept, of maximum likelihood fits.
#'     da_lm(y, ~ diet + day + (1 | mouse), mice, by = 'random', reml = FALSE)
#'
#'     # Wald chi-square tests of each term (as car::Anova() of lme4's fit),
#'     # and likelihood-ratio tests, of maximum likelihood fits.
#'     da_lm(y, ~ diet + day + (1 | mouse), mice, by = 'margin', statistic = 'wald', reml = FALSE)
#'     da_lm(y, ~ diet + day + (1 | mouse), mice, by = 'margin', statistic = 'lrt', reml = FALSE)
#'
#'     # Every pair of diets, feature by feature (BH over the features for
#'     # each pair), and compact letters per feature.
#'     res <- da_lm(y, ~ diet + day + (1 | mouse), mice, term = 'diet', pairwise = TRUE)
#'     head(attr(res, 'pairwise'))
#'     pairwise_letters(res)
#'
da_wilcoxon <- function (
    counts, groups, data = NULL, contrast = NULL, subjects = NULL,
    strata = NULL, strata_method = c('coin', 'within', 'van_elteren'), margin = 1L,
    norm = 'clr', pseudocount = 'auto', zeros = NULL,
    gfc_probs = seq(0.1, 0.9, 0.05),
    alpha = 0.05, p_adjust = 'BH',
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('da_wilcoxon')
}


#' @rdname da_wilcoxon
#' @export
da_ttest <- function (
    counts, groups, data = NULL, contrast = NULL, subjects = NULL,
    margin = 1L, norm = 'clr', pseudocount = 'auto', zeros = NULL,
    var_equal = FALSE,
    conf_level = 0.95, alpha = 0.05, p_adjust = 'BH',
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('da_ttest')
}


#' @rdname da_wilcoxon
#' @export
da_lm <- function (
    counts, formula = NULL, data = NULL, groups = NULL, term = NULL,
    by = 'onedf', pairwise = FALSE, at = NULL, trend = NULL, mu = 0,
    alternative = 'two.sided', margin = 1L, norm = 'clr', pseudocount = 'auto',
    zeros = NULL, conf_level = 0.95, alpha = 0.05, p_adjust = 'BH',
    statistic = c('f', 'lrt', 'wald'), reml = TRUE,
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('da_lm')
}



#------------------------------------------------------------------------------
# Checks of the arguments the three tests share. Sets env's norm (to its
# code), pseudocount, margin, cpus, alpha, p_adjust (and conf_level when
# env has one). Returns list(D, n, features, samples, norm (the name),
# log_base).
#------------------------------------------------------------------------------
da_input <- function (env) {

  validate_counts(env)
  validate_margin(env)
  na_rule(env, 'counts', c('groups', 'formula', 'strata', 'subjects', 'subgroups', 'load'))
  validate_cpus(env)

  counts <- env$counts
  margin <- env$margin

  if (is.logical(counts) && is.matrix(counts)) {
    storage.mode(counts) <- 'double'
    env$counts <- counts
  }

  # Every normalization but 'chisq' (see FN_NORMS in schema_specs.r).
  norm  <- env$norm
  norms <- c('none', 'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'log',
             'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr')
  m <- if (is.character(norm) && length(norm) == 1L && !is.na(norm)) pmatch(tolower(norm), norms)
  if (length(m) != 1L || is.na(m))
    stop_input(
      "`norm` must be one of 'clr', 'log', 'rclr', 'percent', 'chord', ",
      "'hellinger', 'binary', 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', ",
      "or 'none'.", arg = 'norm' )
  norm_name <- norms[[m]]

  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (norm_name != 'none' && any(vals < 0))
    stop_input("`counts` must not contain negative values (except with norm = 'none').", arg = 'counts')
  remove('vals')

  validate_norm(env)
  validate_pseudocount(env)

  for (arg in c('alpha', 'conf_level')) {
    if (!exists(arg, envir = env, inherits = FALSE)) next
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || !(v > 0 && v < 1))
      stop_input('`', arg, '` must be a single number strictly between 0 and 1.', arg = arg)
    env[[arg]] <- as.double(v)
  }
  env$p_adjust <- pairwise_method(TRUE, env$p_adjust, TRUE)

  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )

  D <- as.integer(dims[[3L - margin]])
  n <- as.integer(dims[[margin]])
  if (D < 1L) stop_input('`counts` must have at least one feature.', arg = 'counts')  # nocov: validate_counts() needs one

  features <- if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]])
  list(
    D        = D,
    n        = n,
    features = if (is.null(features)) as.character(seq_len(D)) else features,
    samples  = if (length(dn[[margin]])) as.character(dn[[margin]]),
    norm     = norm_name,
    log_base = if (norm_name %in% c('clr', 'rclr', 'log')) exp(1) else NA_real_ )
}


# p.adjust() over the non-NaN p-values; reject where p_adjusted <= alpha.
da_adjust <- function (p, p_adjust, alpha) {
  padj <- p
  ok   <- !is.na(p)
  padj[ok] <- core_p_adjust(p[ok], p_adjust)
  list(p_adjusted = padj, reject = !is.na(padj) & padj <= alpha)
}

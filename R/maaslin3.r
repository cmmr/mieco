# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# maaslin3() is a port of MaAsLin 3 (maaslin3 1.4.0, Bioconductor; MIT,
# Copyright (c) 2025 Harvard School of Public Health; the notice is in
# src/core/maaslin3.c and inst/COPYRIGHTS): R/maaslin3.R maaslin_fit(),
# R/fit.R add_qvals(), create_combined_pval(),
# flag_abundance_turned_prevalence(), run_median_comparison(),
# restructured for mieco (see plans/maaslin3.md). The fits are in
# src/core/maaslin3.c.

#' Multivariable Association with Linear Models (MaAsLin 3)
#'
#' Tests each feature for association with the covariates of a model, twice
#' (Nickols et al. 2026): its **abundance** where it is present (a linear
#' model of its log2 relative abundance, zeros left out) and its
#' **prevalence** (a logistic model of whether it is present). Abundance
#' coefficients are tested against the median coefficient over all features
#' (the *median comparison*), which turns a change in relative abundance
#' into a statement about absolute abundance when the typical feature
#' doesn't change. A joint p-value combines the two models. A port of
#' maaslin3 1.4.0.
#'
#' @inheritParams da_wilcoxon
#'
#' @param counts  A numeric matrix of non-negative abundances (samples
#'        \eqn{\times} features), counts or proportions, or any of the
#'        objects listed under **Input Types**. A value of 0 means the
#'        feature is absent.
#'
#' @param formula  The model, a one-sided formula over the columns of `data`, such as
#'        `~ status + age`, or the same as a string. It may hold interactions
#'        and functions, such as `log(age)`: see [mieco_formula]. Every factor
#'        (and character or logical column) is coded with treatment contrasts,
#'        its first level (in sorted order, or a factor's own order) the
#'        reference. One random intercept may be added, as in lme4:
#'        `~ status + age + (1 | subject)` (see **Repeated measures**). `NULL`
#'        (the default) is `~ groups`.
#'
#' @param groups  One variable, as the whole model `~ groups`: the name of a
#'        column of `data`, or a vector with one value per sample. Not used
#'        with `formula`.
#'
#' @param term  With `formula`, the name of its term of interest (a fixed
#'        effect; the one [plot()] shows by default). `NULL` (the default)
#'        for the first term.
#'
#' @param norm  How abundances are normalized for the abundance model:
#'        `'percent'` (the default; each sample's values divided by its
#'        total, maaslin3's `'TSS'`), `'rclr'` (log ratios to the geometric
#'        mean of the sample's non-zero values, natural log; maaslin3's
#'        `'CLR'`), or `'none'`. Zeros are left out of the abundance model
#'        in every case.
#'
#' @param transform  `'log'` (the default): \eqn{\log_2} of the normalized
#'        values; or `'none'`. `'log'` can't be used with `norm = 'rclr'`,
#'        whose values are logs already.
#'
#' @param standardize  `TRUE` (the default, as maaslin3) to centre and scale
#'        every numeric variable of `formula` to unit standard deviation
#'        before fitting, so that their coefficients are per standard
#'        deviation; `FALSE` for coefficients per unit.
#'
#' @param augment  `TRUE` (the default, as maaslin3) to fit the prevalence
#'        model to augmented data, which keeps its estimates finite when a
#'        covariate separates the samples where a feature is present from
#'        those where it is absent (see **The prevalence model**).
#'
#' @param median_comparison_abundance,median_comparison_prevalence  Whether
#'        to test each model's coefficients against their median over the
#'        features (see **The median comparison**), rather than against 0.
#'        Defaults `TRUE` for abundance and `FALSE` for prevalence, as
#'        maaslin3.
#'
#' @param median_comparison_abundance_threshold,median_comparison_prevalence_threshold
#'        A coefficient within this distance of the median gets a p-value of
#'        1 in the median comparison (divided by the standard deviation of
#'        the design column when it isn't 0/1). Default `0`.
#'
#' @param subtract_median  `TRUE` to report the coefficients of a model
#'        with a median comparison minus that median; `FALSE` (the default)
#'        for the coefficients as fitted.
#'
#' @param warn_prevalence  `TRUE` (the default, as maaslin3) to flag
#'        prevalence associations that a stronger abundance association in
#'        the same direction may have caused (see **Flags**). Needs
#'        `transform = 'log'` and a `norm` other than `'rclr'`.
#'
#' @param small_random_effects  With a random intercept, `TRUE` to fit the
#'        prevalence model with its grouping as a fixed effect instead (as
#'        maaslin3's option of that name), which is better when the groups
#'        have few samples each (fewer than about 4). Default `FALSE`.
#'
#' @param n_draws  The number of Monte Carlo draws for the median
#'        comparison's covariances: 2 to 10,000,000. Default `10000`, as
#'        maaslin3.
#'
#' @param alpha  The significance level for `reject`, `reject_abundance`
#'        and `reject_prevalence` (maaslin3's `max_significance`). Default
#'        `0.05` (maaslin3: `0.1`).
#'
#' @param p_adjust  How to adjust the p-values for testing many features
#'        and covariates: any method of [stats::p.adjust()] (`'BH'`, the
#'        default, as mieco's other DA methods and maaslin3; `'holm'`,
#'        `'hochberg'`, `'hommel'`, `'bonferroni'`, `'BY'`, `'fdr'`,
#'        `'none'`). The abundance and prevalence p-values are adjusted
#'        together, as one family; the joint p-values separately.
#'
#' @param seed  An integer seed for the median comparison's Monte Carlo
#'        draws. Default `0`.
#'
#' @param split  To run the method separately within each level of a column
#'        of `data` (each body site, say): its name, or one value per sample,
#'        as `groups`. The result then has the rows of every level, with
#'        p-values adjusted over all of them, and volcano and MA plots with a
#'        panel per level: see "Splitting" below, and [mieco_split], also for
#'        what it takes to run and for the features that a level lacks.
#'        `NULL` (the default) for one analysis of all the samples.
#'
#' @param split_adjust  With `split`: `'all'` (the default) adjusts the
#'        p-values by `p_adjust` over the features of all the levels
#'        together, `'level'` within each level alone.
#'        With `'all'`, the abundance and prevalence models' p-values are
#'        adjusted together over the levels, as they are within one.
#'
#' @return A mieco result (see [mieco]): a data frame of kind
#'   `c("maaslin3", "da", "features")` (see [mieco_kinds]; its plots are
#'   described in [maaslin3_plots]) with
#'   a row per feature and covariate (every design column but the
#'   intercept), in the order of `counts`:
#'
#'   * `feature`, `covariate`: the feature's name (or its index as text),
#'     and the design column, as [stats::model.matrix()] names it
#'     (`'statusmoderate'`, `'age'`).
#'   * `coef_abundance`, `se_abundance`: the abundance model's coefficient
#'     (log2 fold change in relative abundance where present, with the
#'     default `norm` and `transform`) and its standard error.
#'   * `dof_abundance`: its degrees of freedom: the residual's, or with a
#'     random intercept Satterthwaite's.
#'   * `null_abundance`: the value it was tested against: the median, with
#'     a median comparison, else 0.
#'   * `p_abundance`, `q_abundance`: its p-value and adjusted p-value.
#'   * `coef_prevalence`, `se_prevalence`, `null_prevalence`,
#'     `p_prevalence`, `q_prevalence`: the same for the prevalence model
#'     (log odds ratios; Wald z-tests).
#'   * `n_nonzero`: the number of samples where the feature is present.
#'   * `flag_abundance`, `flag_prevalence`: maaslin3's error or warning for
#'     the fit, or `NA` (see **Flags**).
#'   * `p_value`, `p_adjusted`: the joint p-value of the two models and its
#'     adjustment.
#'   * `reject`: `TRUE` when the joint adjusted p-value is at most `alpha`,
#'     or either model's is (and that model has no flag): maaslin3's
#'     significant associations.
#'   * `reject_abundance`, `reject_prevalence`: each model's own decision
#'     (adjusted p-value at most `alpha`, no flag).
#'
#'   Values that can't be estimated are `NaN`. Attributes: `method`
#'   (`'maaslin3'`), `formula`, `term` (the term of interest, or `NULL`),
#'   `design` (the model matrix, standardized), `random` (with a random
#'   intercept: its grouping variable), `norm`, `transform`, `alpha`,
#'   `p_adjust`, `log_base` (of the abundance coefficients: `2` with
#'   `transform = 'log'`, `exp(1)` with `norm = 'rclr'`, else `NA`), and
#'   per feature (named by feature) `mean` (its mean transformed abundance
#'   where present), `prevalence` (the proportion of samples where it is
#'   present), `resid_sd` (the abundance model's residual standard
#'   deviation) and, with a random intercept, `random_sd` (the abundance
#'   model's random intercepts' standard deviation). [plot()] draws volcano,
#'   MA, forest and rank plots of either model
#'   ([maaslin3_plots]).
#'
#' @details
#' **The abundance model.** For each feature, its values are normalized
#' (`norm`), its zeros set aside, and the rest transformed (`transform`);
#' then a linear model of `formula` is fitted by least squares to the
#' samples where the feature is present, and each coefficient tested with
#' a t-test. A feature whose non-zero values are all the same (or that has
#' none) is flagged "All linear values are the same"; one present in no
#' sample at a factor's reference level, "No data points have the baseline
#' factor level"; one present at a single level of a factor, "contrasts can
#' be applied only to factors with 2 or more levels". Their abundance
#' results are `NaN`. A design column that is constant among a feature's
#' samples can't be estimated, and gets `NaN` with the flag "Fitting error
#' (NA p-value returned from fitting procedure)".
#'
#' **The prevalence model.** Each feature's presence (1) or absence (0) is
#' fitted to `formula` by logistic regression over all samples
#' (iteratively reweighted least squares, as [stats::glm()]), and tested
#' with Wald z-tests. With `augment = TRUE` the data are augmented first
#' (Nickols et al. 2026): every sample twice more, once present and once
#' absent, each copy with weight \eqn{p / (2n)} (\eqn{p} the number of
#' design columns besides the intercept, \eqn{n} the samples), which keeps
#' the estimates finite under separation. A feature present in every sample
#' or in none is flagged "All logistic values are the same". glm()'s
#' warnings become flags: "glm.fit: algorithm did not converge" (25
#' iterations), "glm.fit: fitted probabilities numerically 0 or 1
#' occurred".
#'
#' **The median comparison.** If most features don't change in absolute
#' abundance, the coefficients of relative abundance cluster around the
#' shift that the composition puts on all of them, so each coefficient
#' \eqn{\hat\beta_j} is tested against their median \eqn{m} over the
#' features whose own p-value is below 0.95: \eqn{t_j = (\hat\beta_j -
#' m)/\sqrt{se_j^2 + v_m - 2 c_j}}, with \eqn{v_m = \frac{\pi}{2}\,
#' \mathrm{var}(\hat\beta)/n} the median's asymptotic variance and \eqn{c_j}
#' its covariance with \eqn{\hat\beta_j}, estimated from `n_draws` Monte
#' Carlo draws of every coefficient from \eqn{N(\hat\beta_j, se_j^2)}. The
#' t-test has the model's degrees of freedom (the normal distribution for
#' prevalence). It is on by default for abundance only. Turn it off
#' (`median_comparison_abundance = FALSE`) for absolute abundances, such as
#' those of [qmp_scale()], or when many features are expected to change in
#' the same direction.
#'
#' **The joint p-value.** For each feature and covariate, \eqn{p =
#' 1 - (1 - \min(p_{abundance}, p_{prevalence}))^2} (the distribution of the
#' smaller of two independent uniform p-values, `pbeta(p, 1, 2)`), or the
#' p-value of the model that has one without a flag; adjusted with
#' `p_adjust` over all features and covariates.
#'
#' **Flags.** Besides the fitting problems above, as maaslin3:
#'
#' * A prevalence coefficient larger than 15 in absolute value, or a
#'   p-value below \eqn{10^{-10}}, of a feature present in under 5\% of
#'   the samples (and fewer than 50), or absent from under 5\% (and fewer
#'   than 50), is flagged as a likely misfit.
#' * With `warn_prevalence`: a prevalence association in the same direction
#'   as a stronger abundance association (of log2 proportions, without a
#'   median comparison) whose adjusted p-value is below `alpha` is flagged
#'   "Prevalence association possibly induced by stronger abundance
#'   association": a feature whose abundance drops can fall below detection
#'   in more samples. The flag leaves the prevalence p-value out of the joint
#'   p-value and out of `reject_prevalence`.
#' * With a random intercept whose groups have fewer than 4 samples on
#'   average, the prevalence rows are flagged "<4 average observations per
#'   random effect group often inflates coefficients and deflates p-values:
#'   consider setting small_random_effects=TRUE and see tutorial". This flag
#'   alone doesn't stop a rejection.
#'
#' A flag other than these two leaves the model's p-value out of the
#' adjustments.
#'
#' **Repeated measures.** With `(1 | id)` in `formula`, both models get a
#' random intercept for each value of `id` (a subject, say). The abundance
#' model is a linear mixed model fitted by restricted maximum likelihood
#' (REML), as lme4's `lmer()`, with Satterthwaite's degrees of freedom, as
#' lmerTest; mieco finds the REML optimum exactly (see [linda()]). The
#' prevalence model is a logistic mixed model fitted by the Laplace
#' approximation, as lme4's `glmer()`, at the lowest value of its criterion
#' over the random intercept's standard deviation and the coefficients;
#' its standard errors are those of glmer (from the criterion's Hessian, or
#' for a singular fit, whose standard deviation is below \eqn{10^{-4}},
#' from the penalized least squares). With few samples per group, consider
#' `small_random_effects = TRUE`.
#'
#' Some features have no such fit, and get `NaN` and a flag:
#'
#' * "Too few samples to tell the random intercept from the other terms and
#'   the residuals": the samples with the feature are too few, or of too few
#'   groups, for the abundance model. Every value of the random intercept's
#'   variance fits them equally well (two subjects, one in each of the
#'   groups compared), or the residual variance would be 0.
#' * "The covariates separate presence from absence, so the mixed model has no
#'   finite estimate: consider setting small_random_effects=TRUE": some
#'   combination of the covariates has the feature on one of its sides
#'   only (it is in every sample of one group, say), so that the larger the
#'   coefficient, the better the prevalence model fits. `augment` doesn't
#'   help here: glmer's likelihood is of the samples alone. With
#'   `small_random_effects = TRUE` the groups are fixed effects, and
#'   `augment` keeps the estimates finite.
#'
#' **Differences from maaslin3.** The results are those of maaslin3 1.4.0
#' with its filters off (to about \eqn{10^{-10}}; the median comparison's
#' p-values to about \eqn{10^{-8}}, the precision of the numerical t
#' integral maaslin3 uses), when its median comparison's draws are given
#' (see **Computation**), except that:
#'
#' * Every feature is reported. maaslin3's filters (`min_abundance`,
#'   `min_prevalence`, `max_prevalence`, `min_variance`) aren't ported:
#'   filter `counts` first. Even with them off, maaslin3 leaves out
#'   features with fewer than two non-zero values or all non-zero values
#'   equal (its `min_variance = 0`), and with `normalization = 'CLR'` those
#'   whose CLR values are all at most 0; here they are kept, and enter the
#'   adjustments and the median comparison through the model they have.
#' * The median comparison's draws come from PCG streams (`seed`), not R's
#'   random numbers, so its p-values agree with maaslin3's to Monte Carlo
#'   error (about 1\% relative), and are the same for any `cpus`.
#' * `alpha` defaults to `0.05` (maaslin3:
#'   `0.1`).
#' * Factor levels: a factor's own order, else sorted in the C locale;
#'   maaslin3 requires `reference` for a variable of more than two levels
#'   that isn't a factor.
#' * Missing values in `data` are an error (maaslin3 leaves those samples
#'   out of each fit).
#' * Of maaslin3's model terms, one random intercept, `(1 | id)`; not
#'   `group()`, `ordered()` or `strata()` terms, random slopes or several
#'   random effects. Not ported either: `feature_specific_covariate`,
#'   `unscaled_abundance`, contrast tests, `evaluate_only`, the plots and
#'   files, `zero_threshold` (zero is absent), and the `PLOG` transform
#'   (with zeros set aside it equals `LOG`).
#' * Mixed models are fitted at their exact optimum; lme4's optimizers stop
#'   a little short (maaslin3 keeps the first optimizer's fit that gives no
#'   warning), so results differ from maaslin3's by about \eqn{10^{-6}} for
#'   abundance and \eqn{10^{-4}} to \eqn{10^{-3}} for prevalence, more
#'   where glmer's first optimizer stops early on a flat criterion, or at a
#'   minimum that isn't the lowest.
#' * Features without a fit (see **Repeated measures**) have no numbers here.
#'   maaslin3 gives those that lme4's optimizer happened to stop at, which
#'   differ from computer to computer, with one of lme4's warnings as its
#'   `error` for the abundance model ("Hessian is numerically singular"), and
#'   often without one for the prevalence model: a coefficient of about 10
#'   with a standard error of 100 or more. lme4's other warnings aren't
#'   reproduced; a prevalence fit that doesn't converge here is flagged
#'   "The mixed model did not converge".
#' * The result is one data frame, a row per feature and covariate with
#'   both models side by side (maaslin3: a table per model, sorted by
#'   q-value).
#'
#' **Computation.** The table is read by feature from its sparse form, and
#' the features are fitted in parallel C, each from its own samples, so
#' results are identical for any number of `cpus`. The median comparison
#' draws each Monte Carlo draw from its own PCG stream (keyed by `seed`,
#' the model, the covariate and the draw), and sums the covariances in
#' blocks of draws in a fixed order.
#'
#' @section Same names in other packages:
#' maaslin3 (Bioconductor) has `maaslin3()`, the original.
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('nickols2026', 'mallick2021', 'bates2015', 'kuznetsova2017')`
#'
#' @seealso [da_test()], [linda()], [da_lm()], [ancombc2()].
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 40 samples, 30 features; f1 to f4 are more abundant in group b,
#'     # and f5 is more often absent there.
#'     set.seed(1)
#'     x <- matrix(rpois(40 * 30, 8) * rbinom(40 * 30, 1, 0.7), 40, 30)
#'     colnames(x) <- paste0('f', 1:30)
#'     meta <- data.frame(
#'       grp = rep(c('a', 'b'), each = 20),
#'       age = round(runif(40, 20, 60)) )
#'     x[21:40, 1:4] <- x[21:40, 1:4] * 5
#'     x[21:40, 5]   <- x[21:40, 5] * rbinom(20, 1, 0.2)
#'
#'     res <- maaslin3(x, ~ grp + age, meta, term = 'grp')
#'     res
#'     plot(res)
#'     plot(res, model = 'prevalence')
#'
#'     # As maaslin3's defaults would give it.
#'     maaslin3(x, ~ grp + age, meta, p_adjust = 'BH', alpha = 0.1)
#'
#'     # Two samples from each of 20 subjects: a random intercept per subject.
#'     meta$subject <- rep(sprintf('s%02d', 1:20), 2)
#'     maaslin3(x, ~ grp + age + (1 | subject), meta, term = 'grp')
#'
maaslin3 <- function (
    counts, formula = NULL, data = NULL, groups = NULL, term = NULL, margin = 1L,
    norm = 'percent', transform = 'log', standardize = TRUE, augment = TRUE,
    median_comparison_abundance = TRUE, median_comparison_prevalence = FALSE,
    median_comparison_abundance_threshold = 0,
    median_comparison_prevalence_threshold = 0, subtract_median = FALSE,
    warn_prevalence = TRUE, small_random_effects = FALSE, n_draws = 10000L,
    alpha = 0.05, p_adjust = 'BH', seed = 0L,
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('maaslin3')
}


# maaslin3's error texts, by the status src/core/maaslin3.c returns.
M3_TEXT <- c(
  same_abundance  = 'All linear values are the same',
  same_prevalence = 'All logistic values are the same',
  baseline        = 'No data points have the baseline factor level',
  one_level       = 'contrasts can be applied only to factors with 2 or more levels',
  one_group       = 'grouping factors must have > 1 sampled level',
  many_groups     = 'number of levels of each grouping factor must be < number of observations',
  failed          = 'The model could not be fitted',
  no_conv         = 'The mixed model did not converge',
  no_variance     = 'Too few samples to tell the random intercept from the other terms and the residuals',
  separated       = 'The covariates separate presence from absence, so the mixed model has no finite estimate: consider setting small_random_effects=TRUE',
  glm_conv        = 'glm.fit: algorithm did not converge',
  glm_01          = 'glm.fit: fitted probabilities numerically 0 or 1 occurred',
  na_p            = 'Fitting error (NA p-value returned from fitting procedure)',
  median_na       = 'P-value became NA in median comparison, try rerunning without the median comparison',
  rare            = 'A large coefficient (>15 in absolute value) or small p-value (< 10^-10) was obtained from a feature present in <5% of samples. Check this is intended.',
  common          = 'A large coefficient (>15 in absolute value) or small p-value (< 10^-10) was obtained from a feature present in >95% of samples. Check this is intended.',
  induced         = 'Prevalence association possibly induced by stronger abundance association',
  small_groups    = '<4 average observations per random effect group often inflates coefficients and deflates p-values: consider setting small_random_effects=TRUE and see tutorial' )


#' Plots of MaAsLin 3 Results
#'
#' `plot()` of a [maaslin3()] result draws [plot_volcano()] by default;
#' [plot_ma()], [plot_forest()] and [plot_rank()] are also available (see
#' [da_plots] for what they share).
#'
#' Views of a [maaslin3()] result for one covariate and one of its two
#' models, each feature a point (or a row), with the features that the
#' model declares associated (`reject_abundance` or `reject_prevalence`)
#' highlighted and the most significant of them named:
#'
#' * [plot_volcano()]: the coefficient against its adjusted
#'   p-value.
#' * [plot_ma()]: the coefficient against the feature's mean transformed
#'   abundance where present.
#' * [plot_forest()]: the coefficients and their confidence intervals of
#'   the `n_features` most significant features.
#' * [plot_rank()]: every feature's coefficient, sorted (see **Rank
#'   plots**).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `covariate`: Which covariate to plot, as named in the result's
#'   `covariate` column (such as `"statusmoderate"` or `"age"`). Defaults
#'   to the first column of the term of interest (the `term` attribute), or else to the
#'   first covariate.
#' * `model`: `"abundance"` (the default) or `"prevalence"`.
#' * `labels`: How many of the differentially abundant features to name (in
#'   the volcano, effect and MA plots), those with the smallest adjusted
#'   p-values. In the rank plot, the highlighted features with the largest
#'   effects. Default `10`; `0` for none.
#' * `n_features`: For [plot_forest()]: how many features to show, those
#'   with the smallest adjusted p-values (ties in the table's order).
#'   Default `30`; `Inf` for all.
#' * `conf_level`: For [plot_forest()]: the confidence level of the
#'   intervals. Default `0.95`.
#' * `numerator`, `denominator`: For [plot_rank()]: the features to
#'   highlight as the numerator (red) and denominator (blue) of a log ratio
#'   (see [da_plots]).
#' * `...`: Passed on to [graphics::plot.default()], such as `main`, `sub`,
#'   `xlab`, `xlim` or `cex`.
#'
#' @inheritSection da_ttest_plots Rank plots
#'
#' @details
#' Abundance coefficients are in the units of the result's `norm` and
#' `transform` (log2 by default, its `log_base`); prevalence coefficients
#' are log odds ratios.
#'
#' * **Volcano plot.** The y axis is \eqn{-\log_{10}} of the model's
#'   adjusted p-value (`q_abundance` or `q_prevalence`; 0 is drawn at the
#'   smallest positive double), with a dashed line at `alpha`.
#' * **MA plot.** The x axis is the feature's mean transformed abundance
#'   where present (the `mean` attribute).
#' * **Forest plot.** Bars over \eqn{\mathrm{coef} \pm q\,\mathrm{se}},
#'   with \eqn{q} the \eqn{(1 + }`conf_level`\eqn{)/2} quantile of the t
#'   distribution with `dof_abundance` degrees of freedom (abundance), or
#'   of the normal distribution (prevalence); they aren't adjusted for
#'   testing many features. With a median comparison, the coefficients were
#'   tested against the median (named in the subtitle), not against 0.
#'
#' Features whose values are `NaN` are left out. The subtitle names the
#' covariate and the model, and counts the features rejected.
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name maaslin3_plots
#' @examples
#'     set.seed(1)
#'     x <- matrix(rpois(30 * 25, 10) * rbinom(30 * 25, 1, 0.7), 30, 25)
#'     x[16:30, 1:3] <- x[16:30, 1:3] * 6
#'     res <- maaslin3(x, groups = rep(c('a', 'b'), each = 15))
#'     plot(res)
#'     plot(res, model = 'prevalence')
#'     plot(res, type = 'forest', n_features = 10)
#'     plot(res, type = 'rank', numerator = 1:3)
NULL


# The plots of maaslin3() results (?maaslin3_plots).
plot_mieco_maaslin3 <- function (
    x, covariate = NULL, model = c('abundance', 'prevalence'),
    type = c('volcano', 'ma', 'forest', 'rank'), labels = 10, n_features = 30,
    conf_level = 0.95, numerator = NULL, denominator = NULL, ... ) {

  model <- test_plot_type(model, c('abundance', 'prevalence'))

  covariate <- da_rank_covariate(x, covariate)

  if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
      !(conf_level > 0 && conf_level < 1))
    stop_input('`conf_level` must be a single number strictly between 0 and 1.', arg = 'conf_level')

  r   <- x[x$covariate == covariate, , drop = FALSE]
  ab  <- model == 'abundance'
  est <- if (ab) r$coef_abundance else r$coef_prevalence
  se  <- if (ab) r$se_abundance else r$se_prevalence
  q   <- if (ab) suppressWarnings(core_qt((1 + conf_level) / 2, r$dof_abundance))
         else core_qnorm((1 + conf_level) / 2)
  nul <- if (ab) r$null_abundance else r$null_prevalence
  nul <- unique(nul[!is.na(nul)])

  est_lab <- if (!ab) 'Log odds ratio (prevalence)'
    else {
      b <- attr(x, 'log_base', exact = TRUE)
      if (isTRUE(b == 2)) 'Coefficient (abundance, log2)'
      else if (isTRUE(abs(b - exp(1)) < 1e-12)) 'Coefficient (abundance, natural log)'
      else 'Coefficient (abundance)'
    }

  da_plot(
    x, labels, n_features, list(...),
    est = est, p = if (ab) r$q_abundance else r$q_prevalence,
    reject = if (ab) r$reject_abundance else r$reject_prevalence,
    feature = r$feature,
    lo = est - q * se, hi = est + q * se,
    what     = paste0(covariate, ', ', model),
    est_lab  = est_lab,
    interval = sprintf('unadjusted %s confidence intervals', plot_pct(conf_level)),
    num = numerator, den = denominator,
    extra = if (length(nul) == 1L && nul != 0) { if (panel_is_one()) 'tested against the median of each level' else sprintf('tested against the median, %.3g', nul) } )

  invisible(x)
}

# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# corncob, written clean room from Martin, Witten & Willis (2020), the
# documentation of corncob 0.4.2 and its outputs; corncob's code (GPL) was
# not read. How each rule was settled from outputs is recorded in
# plans/corncob.md. The per-feature fits are in src/core/corncob.c.


#' Beta-binomial Regression of Abundance and Variability (corncob)
#'
#' Tests each feature for differential abundance, and optionally for
#' differential variability, with corncob's beta-binomial regression
#' (Martin, Witten & Willis 2020): each feature's count out of its sample's
#' total is beta-binomial, with its mean relative abundance and its
#' over-dispersion each a logistic-linear model of the covariates. A
#' feature's abundance is then tested while its variability is modelled,
#' and the other way round.
#'
#' @inheritParams deseq2
#'
#' @param counts  A numeric matrix of counts (samples \eqn{\times}
#'        features), or any of the objects listed under **Input Types**.
#'        Whole numbers only: corncob models each count out of its sample's
#'        total, the sum of the sample's counts over every feature of the
#'        table (corncob's `M`). Features that are zero in every sample get
#'        `NA` results.
#'
#' @param formula  The abundance model, a one-sided formula over the columns of `data`,
#'        such as `~ status + age`, or the same as a string (corncob's
#'        `formula`). Factors (and character or logical columns) are coded
#'        with treatment contrasts, the first level (in sorted order, or a
#'        factor's own order) the reference. Fixed effects only. See
#'        [mieco_formula] for what a formula may hold. `NULL` (the default) is
#'        `~ groups`.
#'
#' @param phi_formula  The variability (over-dispersion) model, a
#'        one-sided formula over the columns of `data` (corncob's
#'        `phi.formula`). `NULL` (the default) is the abundance model, as in
#'        corncob's examples, so that a feature's abundance is tested while
#'        its variability may differ with the same covariates. `~ 1` gives
#'        every sample the same over-dispersion.
#'
#' @param lrt  `FALSE` (the default) for Wald tests of the coefficients
#'        (from the observed information), `TRUE` for likelihood ratio
#'        tests, each refitting the model without the coefficient (corncob's
#'        `test = "Wald"` and `"LRT"`).
#'
#' @param variability  `TRUE` to also test the coefficients of
#'        `phi_formula` (differential variability), reported in the columns
#'        `phi_*`. Default `FALSE`.
#'
#' @param n_draws  `0` (the default) for the tests' asymptotic p-values,
#'        or the number of parametric bootstrap draws (corncob's `boot =
#'        TRUE` with `B`): each test's statistic is recomputed on data drawn
#'        from the model fitted without the coefficient, and the p-value is
#'        \eqn{(b + 1) / (B + 1)}, \eqn{b} the draws at least as extreme as
#'        the data. Each test of each feature takes \eqn{B} more fits (two
#'        with `lrt = TRUE`).
#'
#' @param alpha  The significance level behind `reject` (and `phi_reject`).
#'        Default `0.05`, as corncob's `fdr_cutoff`.
#'
#' @param p_adjust  How to adjust the p-values over features, per covariate
#'        (and separately for the variability tests): `'BH'` (the default;
#'        corncob's `fdr = "fdr"`) or any other method of
#'        [stats::p.adjust()]. `NA` p-values are left out of the family.
#'
#' @param max_iters  The most Newton iterations of each fit. Default
#'        `100`.
#'
#' @param tol  The fits stop when a Newton step would raise the
#'        log-likelihood by less than `tol` (and take that step). Default
#'        `1e-10`.
#'
#' @param seed  An integer seed for the bootstrap draws. The same `seed`
#'        gives the same results, for any number of `cpus`.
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
#'
#' @return A mieco result (see [mieco]): a data frame of kind
#'   `c("corncob", "da", "features")` (see [mieco_kinds]; its plots are
#'   described in [corncob_plots]) with a row per feature and covariate (every
#'   column of the abundance design but the intercept; with `variability =
#'   TRUE`, also those of the variability design that the abundance design
#'   lacks), in the order of `counts`:
#'
#'   * `feature`: the feature's name, or its index as text.
#'   * `covariate`: the design column, as [stats::model.matrix()] names it
#'     (`'statussick'`, `'age'`).
#'   * `estimate`: the abundance coefficient, a log odds ratio (logit
#'     scale): for a rare feature, close to the natural log fold change of
#'     its relative abundance.
#'   * `se`: its standard error.
#'   * `statistic`: the Wald statistic \eqn{z}, or with `lrt = TRUE` the
#'     likelihood ratio \eqn{2 (\ell_1 - \ell_0)}.
#'   * `p_value`: its p-value (normal, \eqn{\chi^2_1}, or the bootstrap's).
#'   * `p_adjusted`: adjusted with `p_adjust`, per covariate.
#'   * `reject`: `p_adjusted < alpha` (`FALSE` where `NA`).
#'   * With `variability = TRUE`: `phi_estimate`, `phi_se`,
#'     `phi_statistic`, `phi_p_value`, `phi_p_adjusted` and `phi_reject`,
#'     the same for the coefficient of the variability model (logit of the
#'     over-dispersion \eqn{\phi}).
#'   * `reason`: why a feature has no tests (`NA` when it has them):
#'     `"zero"` (zero in every sample), `"separated"` (its presence is
#'     perfectly predicted by a design, so its estimates are infinite;
#'     corncob's discriminant taxa) or `"not converged"`.
#'
#'   Attributes: `method` (`'corncob'`), `formula`, `phi_formula`, `term`
#'   (the term of interest, or `NULL`), `design` and `phi_design` (the model
#'   matrices), `test` (`'wald'` or `'lrt'`), `variability`, `n_draws`,
#'   `seed`, `alpha`, `p_adjust`, `log_base` (`NA`: the effects are on the
#'   logit scale), `depth` (each sample's total, named by sample), and per
#'   feature (named by feature): `loglik` (the log-likelihood, with the
#'   binomial coefficients), `converged`, `coef_phi` (the variability
#'   model's coefficients, a feature \eqn{\times} column matrix, with
#'   `se_phi`) and `mean` (the log10 mean relative abundance). With
#'   `n_draws`, `n_draws_used` (feature \eqn{\times} test: the draws whose
#'   fits could be used; draws whose presence pattern makes a design
#'   separable are left out).
#'
#' @details
#' **The model.** The count \eqn{W_i} of a feature in sample \eqn{i}, out of
#' the sample's total \eqn{M_i}, is beta-binomial: binomial with a
#' probability drawn from a beta distribution of mean \eqn{\mu_i} and
#' over-dispersion \eqn{\phi_i}, so that \eqn{E(W_i) = M_i \mu_i} and
#' \eqn{\mathrm{Var}(W_i) = M_i \mu_i (1 - \mu_i) (1 + (M_i - 1) \phi_i)},
#' with \eqn{\mathrm{logit}(\mu_i) = x_i^\top \beta} (`formula`) and
#' \eqn{\mathrm{logit}(\phi_i) = z_i^\top \beta^*} (`phi_formula`). The
#' coefficients \eqn{\beta} describe differences in relative abundance;
#' \eqn{\beta^*} differences in how much it varies between samples beyond
#' sampling (the "Anna Karenina" pattern, where dysbiotic communities vary
#' more). Each is estimated while the other is modelled, so a change in
#' variability is not mistaken for one in abundance. Like the other DA
#' methods here, it compares abundances relative to each sample's total.
#'
#' **Fitting.** The parameters maximize the likelihood, by Newton steps on
#' the observed information (damped where a step would lower the
#' likelihood), from a binomial GLM's coefficients and a moment estimate of
#' \eqn{\phi}. The standard errors come from the inverse of the observed
#' information (corncob's model-based standard errors), and the Wald test
#' compares \eqn{\hat\beta_j / \mathrm{se}_j} with the normal
#' distribution, as corncob's `differentialTest()` and `waldchisq()` do.
#' The likelihood ratio test refits the model without the coefficient.
#'
#' **Separation.** When a feature is absent from every sample of a group,
#' or more generally when a direction of the design keeps the fit of the
#' samples where the feature is present and only lowers (raises) the mean
#' (variability) where it is absent, the likelihood has no maximum and the
#' estimates diverge. Such features are found exactly beforehand (by a
#' linear feasibility problem on the null space of the design over the
#' samples where the feature is present), and reported with `reason =
#' "separated"` and `NA` tests, as corncob filters its discriminant taxa.
#'
#' **Benchmarks.** corncob is one of the few methods that model
#' variability. In Nearing et al. (2022) its results resembled the other
#' count models', with many significant features and inflated false
#' discoveries on some data; Yang & Chen (2022) found it did not control
#' the FDR in some settings. Check its findings with [da_sensitivity()]
#' (which reruns it with `phi_formula = "~1"`) and with the plain tests
#' ([da_wilcoxon()], [da_lm()]).
#'
#' **Differences from corncob.** Written from corncob 0.4.2's
#' documentation and outputs (its code was not read). The fits are solved
#' to full precision (corncob's trust-region optimizer stops at its own
#' tolerance), so estimates and standard errors agree with corncob's to
#' about \eqn{10^{-6}}, not to rounding. Every coefficient is tested on its
#' own, with one row per feature and covariate (corncob's
#' `differentialTest()` tests the difference between two models, one
#' p-value per feature; for a term of one column, a two-level factor or a
#' number, the two agree). The Wald p-values are normal, as
#' `differentialTest()`'s; corncob's `summary()` of one fit uses a
#' t-distribution on \eqn{n - p - q} degrees of freedom. A bootstrap draw
#' that would be separated is left out (its count is in `n_draws_used`).
#' Not offered: robust (sandwich) standard errors, Rao score tests,
#' contrasts (`contrastsTest()`), links other than the logit, and
#' non-integer counts.
#'
#' **Computation.** The table is read by feature from its sparse form, and
#' every feature's fits run in C, threaded over features (`cpus`); results
#' are identical for any number of threads. The bootstrap draws of each
#' feature and test come from their own random number stream.
#'
#' @section Same names in other packages:
#' None known: corncob's own functions are `bbdml()` and
#' `differentialTest()`.
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('martin2020', 'nearing2022', 'yang2022', 'pelto2025')`
#'
#' @seealso [da_test()], [deseq2()], [da_sensitivity()], [corncob_plots].
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Counts of 40 features in 24 samples; features 1 to 4 more abundant
#'     # in 'case', features 5 and 6 more variable there.
#'     set.seed(1)
#'     n  <- 24
#'     g  <- rep(c('control', 'case'), each = n / 2)
#'     mu <- rep(exp(seq(-6, -3, length.out = 40)), each = n)
#'     mu <- matrix(mu, n, 40)
#'     mu[g == 'case', 1:4] <- mu[g == 'case', 1:4] * 3
#'     phi <- matrix(0.01, n, 40)
#'     phi[g == 'case', 5:6] <- 0.2
#'     p <- matrix(rbeta(n * 40, mu * (1 - phi) / phi, (1 - mu) * (1 - phi) / phi), n, 40)
#'     x <- matrix(rbinom(n * 40, 5000, p), n, 40, dimnames = list(NULL, paste0('f', 1:40)))
#'     meta <- data.frame(status = g)
#'
#'     res <- corncob(x, groups = 'status', data = meta, variability = TRUE, cpus = 1)
#'     head(res)
#'     res$feature[res$reject]
#'     res$feature[res$phi_reject]
#'
#'     # Likelihood ratio tests, the variability the same in every sample.
#'     corncob(x, ~ status, meta, phi_formula = ~ 1, lrt = TRUE, cpus = 1)
corncob <- function (
    counts, formula = NULL, data = NULL, groups = NULL, term = NULL,
    phi_formula = NULL, lrt = FALSE, variability = FALSE, n_draws = 0L,
    margin = 1L, alpha = 0.05, p_adjust = 'BH', max_iters = 100L,
    tol = 1e-10, seed = 0L,
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('corncob')
}


#' Plots of corncob Results
#'
#' `plot()` of a [corncob()] result draws [plot_volcano()] by default;
#' [plot_ma()], [plot_forest()] and [plot_rank()] are also available (see
#' [da_plots] for what each shows):
#'
#' * [plot_volcano()]: each feature's coefficient against its adjusted
#'   p-value.
#' * [plot_ma()]: the coefficient against the feature's mean relative
#'   abundance (log10).
#' * [plot_forest()]: the coefficients and their Wald confidence intervals
#'   of the `n_features` most significant features.
#' * [plot_rank()]: every feature's coefficient, sorted.
#'
#' The coefficients are on the logit scale: log odds ratios of the relative
#' abundance (`model = "abundance"`), or of the over-dispersion
#' (`"variability"`, for a result fitted with `variability = TRUE`).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `covariate`: Which covariate's coefficients to plot, as named in the
#'   result's `covariate` column. Defaults to the first column of the term
#'   of interest (the `term` attribute), or else to the first covariate.
#' * `model`: `"abundance"` (the default) or `"variability"`: which model's
#'   coefficients and tests to plot.
#' * `labels`: How many of the differentially abundant features to name (in
#'   the volcano and MA plots), those with the smallest adjusted p-values.
#'   In the rank plot, the highlighted features with the largest effects.
#'   Default `10`; `0` for none.
#' * `n_features`: For [plot_forest()]: how many features to show, those
#'   with the smallest adjusted p-values. Default `30`; `Inf` for all.
#' * `conf_level`: The confidence level of the forest plot's intervals.
#'   Default `0.95`.
#' * `numerator`, `denominator`: For [plot_rank()]: the features to
#'   highlight as the numerator (red) and denominator (blue) of a log ratio
#'   (see [da_plots]).
#' * `...`: Passed on to [graphics::plot.default()], such as `main`, `sub`,
#'   `xlab`, `xlim` or `cex`.
#'
#' @inheritSection da_ttest_plots Rank plots
#'
#' @return `x`, invisibly.
#'
#' @seealso [mieco_plots], [plot.mieco()]
#'
#' @name corncob_plots
#' @examples
#'     set.seed(1)
#'     n <- 20
#'     p <- matrix(rbeta(n * 30, 2, 200), n, 30)
#'     p[11:20, 1:3] <- p[11:20, 1:3] * 4
#'     x <- matrix(rbinom(n * 30, 3000, p), n, 30)
#'     res <- corncob(x, groups = rep(c('a', 'b'), each = 10), variability = TRUE, cpus = 1)
#'     plot(res)
#'     plot(res, type = 'forest')
#'     plot(res, model = 'variability')
NULL


# The plots of corncob() results (?corncob_plots).
plot_mieco_corncob <- function (
    x, covariate = NULL, model = c('abundance', 'variability'),
    type = c('volcano', 'ma', 'forest', 'rank'), labels = 10, n_features = 30,
    conf_level = 0.95, numerator = NULL, denominator = NULL, ... ) {

  model <- test_plot_type(model, c('abundance', 'variability'))
  ab    <- model == 'abundance'
  if (!ab && !isTRUE(attr(x, 'variability', exact = TRUE)))
    stop_input(
      'This result has no tests of variability to plot, only of abundance: ',
      'run corncob again with `variability` turned on.', arg = 'model' )

  if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
      !(conf_level > 0 && conf_level < 1))
    stop_input('`conf_level` must be a single number strictly between 0 and 1.', arg = 'conf_level')

  covariate <- da_rank_covariate(x, covariate)
  r   <- x[x$covariate == covariate, , drop = FALSE]
  pre <- if (ab) '' else 'phi_'
  est <- r[[paste0(pre, 'estimate')]]
  se  <- r[[paste0(pre, 'se')]]
  q   <- core_qnorm((1 + conf_level) / 2)

  da_plot(
    x, labels, n_features, list(...),
    est = est, p = r[[paste0(pre, 'p_adjusted')]], reject = r[[paste0(pre, 'reject')]],
    feature = r$feature,
    lo = est - q * se, hi = est + q * se,
    what     = if (ab) covariate else paste0(covariate, ', variability'),
    est_lab  = if (ab) 'Log odds ratio (abundance)' else 'Log odds ratio (over-dispersion)',
    interval = sprintf('Wald %s confidence intervals', plot_pct(conf_level)),
    num = numerator, den = denominator )

  invisible(x)
}

# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# ancombc() and ancombc2() are an R/C port of ancombc(), ancombc2() and
# _ancombc_core() from scikit-bio 0.7.4 (skbio/stats/composition/
# _ancombc.py, with _check_metadata(), _build_dmatrix() and
# _adjust_pvalues() from _utils.py), Copyright (c) 2013--, scikit-bio
# development team, under the BSD-3 license given in src/core/ancombc.c and
# inst/COPYRIGHTS. scikit-bio's code is itself derived from the R package
# ANCOMBC, Copyright (c) Huang Lin, under the Artistic License 2.0
# (full text in inst/COPYRIGHTS). This file is a modified version of that
# code (Artistic License 2.0, section 4): it builds the design with R's
# model.matrix() rather than patsy, computes the per-covariate statistics
# here and the fits in src/core/ancombc.c, takes scikit-bio's `aggregator` (and
# ANCOMBC's `aggregate_data`) as a second table, `bias_counts`, and returns
# mieco's per-feature table; the user-visible differences are listed under
# "Differences from scikit-bio and ANCOMBC" in the documentation below, and
# the rest in plans/ancombc.md.



#' Analysis of Compositions of Microbiomes with Bias Correction (ANCOM-BC)
#'
#' Estimates each feature's log fold change for every covariate of a linear
#' model, corrected for the bias that differing sampling fractions cause,
#' with standard errors and p-values (Lin & Peddada 2020, 2024).
#' `ancombc()` is ANCOM-BC; `ancombc2()` is ANCOM-BC2, which also corrects
#' each sample's logs for its estimated sampling fraction before refitting,
#' adds a variance floor for rare features, uses t tests, and by default
#' treats zeros as missing values instead of adding a pseudocount. Both
#' follow scikit-bio's `ancombc()` and `ancombc2()`.
#'
#' @inheritParams ancom
#'
#' @param counts  A numeric matrix of non-negative abundances (samples
#'        \eqn{\times} features), or any of the objects listed under **Input
#'        Types**. Counts, proportions, and the output of [replace_zeros()]
#'        are all accepted: each sample's scale is absorbed by its sampling
#'        fraction.
#'
#' @param formula  The model, a one-sided formula over the columns of `data`, such as
#'        `~ status + age`, or the same as a string (`'status + age'`, with or
#'        without the `~`). It may hold interactions (`status * age`),
#'        functions such as `log(age)`, and no intercept (`~ 0 + status`): see
#'        [mieco_formula]. Every factor is coded with treatment contrasts (see
#'        **Covariates**). `NULL` (the default) is `~ groups`: give `formula`,
#'        `groups`, or both.
#'
#' @param data  A data frame of sample metadata, with the variables of
#'        `formula`. Its rows are matched to the samples of `counts` by
#'        name when both have names (rows for other samples are left out),
#'        else by position. A single vector or factor is taken as one
#'        variable named `group`. Not needed when `groups` is given as one
#'        value per sample.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param groups  One variable, as the whole model: `groups` alone is
#'        `formula = ~ groups`, given as the name of a column of `data` or as
#'        one value per sample (which becomes the variable `group`), as for
#'        [da_test()]'s other methods. Not used with `formula`.
#'
#' @param term  With `formula`, the name of its term of interest: a variable
#'        of `data` that is a term of `formula`, the grouping the post-hoc
#'        tests ([ancombc_global()], [ancombc_pairwise()],
#'        [ancombc_dunnett()], [ancombc_trend()]) compare by default
#'        (scikit-bio's `grouping`), which must then be categorical with at
#'        least three levels. It doesn't change the fit. Default: `NULL`.
#'
#' @param pseudocount  The value added to every abundance before taking
#'        logs. For `ancombc()`, `"auto"` (the default) adds nothing when `counts` has no zeros, else
#'        half the smallest value above zero, to two significant digits (0.5
#'        for counts), and says so (see [mieco_conditions]); `NULL` is the
#'        same. For `ancombc2()`, the
#'        default `0` adds nothing and treats zeros as missing values, as
#'        scikit-bio and ANCOMBC do; a positive value is added to every
#'        value instead.
#'
#' @param bias_counts  `ancombc2()` only: the table to estimate the biases
#'        and the sampling fractions from, when it isn't `counts`: `NULL`
#'        (the default) for `counts` itself, or a table of the same samples
#'        with other features, such as the ASVs that `counts`' genera were
#'        summed from (ANCOMBC's `data`, with `counts` its `aggregate_data`
#'        or `tax_level`; scikit-bio's `aggregator`). Its samples are matched
#'        to those of `counts` by name when both have names (others are left
#'        out), else by position; it is read with `margin`, unless it is an
#'        object that sets its own. It must be on the scale of `counts`, as
#'        the sampling fractions it gives are subtracted from the logs of
#'        `counts`: the counts that `counts` was summed or filtered from,
#'        not proportions or a table rarefied separately. Each `pseudocount`
#'        (and each of `sensitivity`'s) is added to both tables. Not with
#'        `zeros`, which closes `counts` to proportions. See **The bias
#'        table**.
#'
#' @param var_quantile  `ancombc2()` only: the quantile of each covariate's
#'        coefficient variances (over the features) added to every variance
#'        of that covariate, which keeps rare features with tiny standard
#'        errors from looking significant (ANCOMBC's `s0_perc`). Between 0
#'        and 1; `0` turns it off. Default: `0.05`.
#'
#' @param max_iters  The most iterations of the bias-estimating EM
#'        algorithm, per covariate. Default: `100`, as in scikit-bio and
#'        ANCOMBC, which many covariates reach before the EM has converged:
#'        a warning then names them (see **Details**).
#'
#' @param tol  The EM's convergence tolerance, on the Euclidean norm of the
#'        change in its eight parameters. Default: `1e-5`.
#'
#' @param alpha  The significance level of the adjusted p-values: `reject`
#'        is `p_adjusted <= alpha`. Strictly between 0 and 1. Default:
#'        `0.05`.
#'
#' @param p_adjust  How to adjust the p-values for multiple testing, over
#'        the features, separately for each covariate: any method of
#'        [stats::p.adjust()] (`'BH'`, the default, `'holm'`, `'hochberg'`,
#'        `'hommel'`, `'bonferroni'`, `'BY'`, `'fdr'`, `'none'`).
#'
#' @param sensitivity  The pseudocount sensitivity analysis (see **False
#'        discoveries**): `TRUE` to refit with pseudocounts `0.1`, `0.5` and
#'        `1` added to every value, as ANCOMBC does (the default for
#'        `ancombc2()`, as in ANCOMBC); `FALSE` for none (the default for
#'        `ancombc()`, for which neither ANCOMBC nor scikit-bio offers it);
#'        or a vector of positive pseudocounts to use instead. The default
#'        pseudocounts are on the scale of counts: for proportions or other
#'        scaled values, give your own (a warning says so). With it, the
#'        table gains `passed_ss` and `reject_robust`. It takes one more fit
#'        per pseudocount. Not with `zeros`, which turns off `ancombc2()`'s
#'        default.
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
#'        With `'all'`, the sensitivity analysis adjusts each pseudocount's
#'        p-values over the levels too.
#'
#' @return A mieco result (see [mieco]): a data frame of kind
#'   `c("ancombc", "da", "features")` (see [mieco_kinds]; its plots are
#'   described in [ancombc_plots]), one
#'   row per feature and covariate (the covariates of the first feature,
#'   then those of the second, and so on), with columns:
#'
#'   * `feature`: the feature's name (its index, as text, when `counts` has
#'     no feature names).
#'   * `covariate`: the column of the design, as [stats::model.matrix()]
#'     names it: `(Intercept)`, `statusmoderate`, `age`, `statusmoderate:age`,
#'     ... (scikit-bio's `Intercept`, `status[T.moderate]`, ...).
#'   * `log_fc`: the bias-corrected coefficient, a natural-log fold change
#'     (scikit-bio's `Log(FC)`).
#'   * `se`: its standard error.
#'   * `w`: the test statistic, `log_fc / se`.
#'   * `p_value`: two-sided, from the standard normal (`ancombc()`) or a t
#'     distribution (`ancombc2()`).
#'   * `p_adjusted`: `p_value` adjusted with `p_adjust`, within each
#'     covariate.
#'   * `reject`: `TRUE` when `p_adjusted <= alpha`.
#'   * With `sensitivity`: `passed_ss`, `TRUE` when `reject` is the same in
#'     the fits at every pseudocount (ANCOMBC's `passed_ss`), and
#'     `reject_robust`, `reject & passed_ss` (ANCOMBC's `diff_robust`): the
#'     decisions to use.
#'
#'   A coefficient that can't be estimated (with zeros as missing values, a
#'   feature whose observed samples leave a factor with fewer than two
#'   levels, or no samples at all) has `NaN` for `log_fc`, `se` and `w`, a
#'   `p_value` of 1 (which counts in the adjustment) and `reject = FALSE`,
#'   as in scikit-bio and ANCOMBC.
#'
#'   Attributes:
#'
#'   * `method`: `'ancombc'` or `'ancombc2'`.
#'   * `formula`, `term` (the term of interest, or `NULL`), `alpha`,
#'     `p_adjust`, `max_iters`, `tol`,
#'     `pseudocount` (the value used), and for `ancombc2()` `var_quantile`.
#'   * `log_base`: `exp(1)`, the base of the logs in `log_fc` (natural
#'     logs).
#'   * The fit, for the post-hoc tests: `coef` (features \eqn{\times}
#'     covariates: the bias-corrected coefficients, including those that
#'     can't be estimated), `var` (their variances; for `ancombc2()`
#'     adjusted for the bias's uncertainty and `var_quantile`), `vcov`
#'     (features \eqn{\times} covariates \eqn{\times} covariates:
#'     each feature's covariance matrix, with `var` on its diagonal), `dof`
#'     (`NULL` for `ancombc()`; each feature's residual degrees of freedom
#'     for `ancombc2()`), `estimable` (`NULL` when every coefficient could
#'     be estimated, else a logical features \eqn{\times} covariates
#'     matrix), and `design` (the samples \eqn{\times} covariates model
#'     matrix, with [stats::model.matrix()]'s `assign` and `contrasts`
#'     attributes, the formula's `term.labels`, and `xlevels`, the levels
#'     of each factor).
#'   * `bias`: covariates \eqn{\times} 3, each covariate's estimated bias
#'     (`delta_em`, subtracted from the coefficients), its weighted least
#'     squares estimate (`delta_wls`) and that estimate's variance
#'     (`var_delta`); `n_iters`: the EM iterations run per covariate. With
#'     `bias_counts`, these are of its fit.
#'   * Per feature (named by feature), for the effect and MA plots
#'     ([ancombc_plots]): `resid_sd`, the residual standard
#'     deviation of the fit behind the variances, \eqn{\sqrt{\mathrm{RSS}
#'     / (n_{obs} - \mathrm{rank})}} over the feature's observed samples
#'     (ANCOM-BC: the initial fit, about each sample's estimated sampling
#'     fraction; ANCOM-BC2: the final fit), in natural logs; `NaN` for a
#'     fit that failed or has no residual degrees of freedom. For a design
#'     of one two-level factor, it is the pooled within-group standard
#'     deviation. And `mean`, the feature's mean clr value (natural logs,
#'     with `pseudocount`), or with zeros as missing values (`ancombc2()`,
#'     `pseudocount = 0`) its mean rclr value, over its observed samples.
#'   * `sample_fractions` (`ancombc2()`): each sample's estimated log
#'     sampling fraction (from `bias_counts`, when given).
#'   * With `sensitivity`: `sensitivity`, a list of `pseudocounts` and
#'     `fits` (the result of the same call at each of them, without a
#'     sensitivity analysis of its own), which the post-hoc tests repeat
#'     themselves on.
#'
#' @details
#' **The sampling fraction.** A sample's sequencing reads are an unknown
#' fraction of its community's absolute abundance, and that fraction differs
#' from sample to sample. In the log scale it shifts every feature of a
#' sample equally, so a naive log fold change between groups is off by the
#' groups' difference in mean log sampling fraction, the same for every
#' feature: ANCOM-BC estimates that shift (the bias) from the distribution
#' of all features' coefficients and removes it.
#'
#' With \eqn{L} the \eqn{n \times D} table of logs (natural logs of the
#' abundance plus `pseudocount`) and \eqn{X} the design:
#'
#' 1. Each feature's coefficients are fitted by least squares,
#'    \eqn{\hat\beta_f = X^+ L_f}, and each sample's mean residual over the
#'    features estimates its log sampling fraction. Each coefficient's
#'    variance is a sandwich estimate from the residuals around those.
#' 2. For each covariate, an EM algorithm fits a three-part normal mixture to
#'    the features' coefficients: null features, centred on the bias
#'    \eqn{\delta}, and features that decrease or increase. The bias is
#'    subtracted from that covariate's coefficients.
#' 3. `ancombc()` tests \eqn{W = \hat\beta / \mathrm{se}} against the
#'    standard normal.
#'
#' `ancombc2()` centres each feature's logs first; after step 2 it estimates
#' every sample's sampling fraction, subtracts it from the sample's logs,
#' and fits again (now without sample effects); it then widens each variance
#' to \eqn{(\mathrm{se} + \sqrt{\mathrm{var}_\delta})^2}, for the bias's
#' uncertainty, adds the `var_quantile` quantile of the covariate's
#' variances, and tests against a t distribution with each feature's
#' residual degrees of freedom (observed samples minus the rank of its
#' design). With zeros as missing values, each feature is fitted on its
#' observed samples, the sample effects and coefficients being refined in
#' turn (up to 20 rounds, to a tolerance of 0.01), as in ANCOMBC. Because
#' that fit stops early, rescaling some samples' abundances moves the results
#' a little (by up to about 0.1 in `log_fc` in a test with 30 samples), as it
#' does in scikit-bio and ANCOMBC; without missing values, any per-sample
#' scaling is absorbed exactly.
#'
#' **The bias table.** The bias and the sampling fractions are estimated
#' from the distribution of many features' coefficients: with few features
#' (ANCOMBC warns below 50), such as the genera or species of a 16S study,
#' the estimates are poor. `ancombc2()`'s `bias_counts` estimates them from
#' a finer table of the same samples instead, the ASVs say, and fits
#' `counts` with them, as ANCOMBC does with a `tax_level` or an
#' `aggregate_data`: steps 1 and 2 and the sampling fractions are of
#' `bias_counts`; then `counts`' logs, less those sampling fractions, are
#' fitted, and their variances widened with the biases' `var_delta`. The
#' features need not correspond: `counts` may be sums of `bias_counts`'
#' features, some of them, or others measured in the same samples on the
#' same scale. Aggregating first and calling `ancombc2()` on the sums
#' instead gives other results, as the bias is then estimated from the few
#' sums. `ancombc()` has no `bias_counts`: ANCOMBC's `ancombc()` estimates
#' everything from the aggregated table, which is what `ancombc()` on the
#' sums does.
#'
#' The EM stops after `max_iters` iterations even if it hasn't converged
#' (`attr(, 'n_iters')` shows how many ran). Its estimate can then differ
#' from ANCOMBC's by much more than when it converges (by 0.02 in one test),
#' and from the one it was approaching by up to 0.7 in another (a small table).
#' One warning a call, of class `mieco_not_converged` (see
#' [mieco_conditions]), names the covariates that this happened to, in the
#' fit itself or in the sensitivity analysis's. To go on, raise `max_iters`
#' until the warning goes, or raise `tol` for a less exact bias. In simulated
#' tables with three covariates, 93% of calls stopped at the default `100`,
#' 45% at `1000` and 3% at `10000`, which took 10 times as long.
#'
#' In each iteration the variances of the two non-null components are found
#' by maximizing their likelihood numerically: with the Nelder-Mead method, as
#' in scikit-bio, and then with Newton steps to the maximum itself, so that
#' the results don't depend on where the search happened to stop.
#'
#' @section False discoveries: the sensitivity analysis:
#'   **Without the sensitivity analysis, ANCOM-BC2's (and ANCOM-BC's)
#'   decisions can include a high proportion of false discoveries.** Taking
#'   logs needs something done about zeros, and the results can depend on
#'   that choice: a feature can be significant only because of how its
#'   zeros were treated. The analysis refits with each pseudocount in
#'   `sensitivity` added to every value and keeps a decision only if it is
#'   the same in every fit (`reject_robust`). ANCOMBC runs it by default and
#'   its authors strongly recommend it, unless power matters most; a 2026
#'   benchmark (preprint) found ANCOM-BC2's false discovery rate controlled
#'   with it and greatly inflated without it. Even so, in a comparison over
#'   69 gut microbiome datasets with ANCOMBC's default settings (Pelto et al.
#'   2025), ANCOM-BC2's findings replicated least often of 14 methods: treat
#'   them with caution, and compare them with another method's.
#'
#'   `ancombc2()` runs it by default, as ANCOMBC does; scikit-bio leaves it
#'   to the user (its results are the main columns, which it doesn't
#'   change). For `ancombc()` it is off by default, as neither reference
#'   offers it there; set `sensitivity = TRUE`. It follows ANCOMBC 2.10.1
#'   and later (and scikit-bio's example): each pseudocount is added to
#'   every value before the whole analysis, which is repeated, and the
#'   post-hoc tests ([ancombc_global()], ...) repeat themselves on each fit.
#'
#' @section Covariates:
#'   Character and logical variables become factors; every factor is coded
#'   with treatment contrasts, even an ordered one, and its unused levels are
#'   dropped. The **reference level** is a factor's first level, or for
#'   character variables the first value in sorted order (`sort(method =
#'   'radix')`, C-locale order, as scikit-bio's), so that the results match
#'   scikit-bio's. To choose the reference, make the variable a factor with
#'   that level first, e.g. with [stats::relevel()]. A numeric variable is
#'   one covariate, its slope.
#'
#'   With zeros as missing values (`ancombc2()`), a feature that is missing
#'   from every sample of a factor's reference level is fitted against its
#'   first observed level instead, and the coefficients re-expressed, as
#'   ANCOMBC does (not for factors in an interaction). A feature whose
#'   observed samples leave a factor with fewer than two levels can't be
#'   estimated (see **Value**).
#'
#' @section Differences from scikit-bio and ANCOMBC:
#'   The results are those of scikit-bio's `ancombc()` and `ancombc2()`
#'   (0.7.4), whose algorithm is followed step by step, including its
#'   reproduction of ANCOMBC's handling of zeros, failed fits and missing
#'   reference levels. The one difference is that mieco finishes the EM's
#'   numerical maximizations (see **Details**), which scikit-bio (with
#'   SciPy's Nelder-Mead) and ANCOMBC (with `nloptr`'s) leave a little short
#'   of the maximum, and now and then at a variance of 0 when a larger one is
#'   more likely. In simulated tables, that changes `log_fc` by less than
#'   `1e-6` for 6 covariates in 7, by up to `4e-4` for the others when the EM
#'   converges, and by up to `0.005` when it stops at `max_iters`.
#'   Also, unlike ANCOMBC:
#'
#'   * `var_quantile = 0` adds nothing, as in scikit-bio; ANCOMBC's
#'     `s0_perc = 0` adds the smallest variance.
#'   * The pseudoinverse is of the design itself, with numpy's cutoff;
#'     ANCOMBC inverts \eqn{X'X} with `MASS::ginv()`, whose tolerance drops
#'     columns of a badly scaled design (e.g. a covariate in the tens of
#'     thousands), and then gives wrong standard errors.
#'   * With zeros as missing values, a factor in an interaction is not
#'     re-expressed against a feature-local reference level (scikit-bio's
#'     choice), so such features' coefficients differ from ANCOMBC's.
#'
#'   And unlike both:
#'
#'   * The covariates are named as [stats::model.matrix()] names them, and
#'     ordered as in R (patsy puts categorical terms before numeric ones).
#'   * Zeros in `ancombc()`: scikit-bio refuses them; mieco applies its
#'     shared pseudocount rule (see `pseudocount`).
#'   * Aggregation (scikit-bio's `aggregator`, ANCOMBC's `tax_level` and
#'     `aggregate_data`) is `bias_counts`: give the aggregated table as
#'     `counts` and the table it came from as `bias_counts`. ANCOMBC's
#'     `struc_zero` finds structural zeros in the aggregated table and
#'     leaves those features out of it, not out of the table the bias comes
#'     from: to do the same, find them with [structural_zeros()] on
#'     `counts` and leave them out of `counts` only.
#'   * Not carried over: random effects (ANCOMBC's `rand_formula`),
#'     ANCOMBC's data preprocessing (`prv_cut`, `lib_cut`; see the
#'     examples) and its structural-zero detection (see
#'     [structural_zeros()]).
#'   * The sensitivity analysis is on by default for `ancombc2()`, as in
#'     ANCOMBC (scikit-bio: not built in), and available for `ancombc()`
#'     too (ANCOMBC: `ancombc2()` only).
#'   * A design with as many columns as samples, or more, is an error (the
#'     residuals would all be zero); a rank-deficient design gives a
#'     warning.
#'   * The p-values of each covariate are adjusted with [stats::p.adjust()]
#'     over the features whose p-value isn't `NaN`, as scikit-bio does.
#'
#' **Computation.** The per-feature fits and variances run in parallel C,
#' over blocks of features, and the EM in parallel over covariates. Results
#' are identical for any number of `cpus`, and for dense and sparse
#' `counts`. Memory: the \eqn{n \times D} table of logs, plus \eqn{P^2}
#' doubles per feature for the covariances (and, with zeros as missing,
#' each feature's masked-design decomposition).
#'
#' @section Same names in other packages:
#'   ANCOMBC (Bioconductor) has `ancombc()` and `ancombc2()`, the original
#'   implementations, which take a phyloseq or TreeSummarizedExperiment
#'   object and preprocess it; scikit-bio (Python) has the functions this
#'   follows.
#'
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('lin2020', 'lin2024', 'pelto2025', 'da_benchmark2026')`
#'
#' @seealso [ancom()], [dirmult_ttest()], [replace_zeros()].
#'
#' @export
#' @examples
#'     # scikit-bio's example: three disease states and age.
#'     x <- rbind(
#'       c(2, 0, 7, 0, 0, 2, 3, 2), c(0, 2, 0, 1, 1, 2, 0, 0),
#'       c(3, 1, 0, 9, 0, 1, 1, 0), c(2, 0, 1, 8, 1, 0, 11, 46),
#'       c(1, 0, 1, 1, 0, 0, 2, 2), c(0, 3, 22, 1, 1, 1, 3, 0),
#'       c(1, 7, 16, 1, 0, 0, 2, 2), c(0, 5, 6, 1, 2, 1, 0, 1),
#'       c(1, 7, 0, 2, 1, 0, 3, 2), c(0, 6, 4, 2, 0, 2, 2, 1),
#'       c(3, 13, 7, 0, 0, 0, 3, 9), c(1, 8, 5, 1, 0, 0, 0, 0),
#'       c(0, 5, 14, 1, 0, 1, 0, 1), c(5, 26, 3, 2, 0, 3, 1, 3),
#'       c(0, 18, 7, 0, 0, 3, 1, 0) )
#'     dimnames(x) <- list(paste0('S', 1:15), paste0('F', 1:8))
#'     meta <- data.frame(
#'       status = rep(c('mild', 'moderate', 'severe'), each = 5),
#'       age    = c(39, 19, 20, 31, 15, 37, 27, 47, 26, 23, 39, 48, 46, 33, 36),
#'       row.names = rownames(x) )
#'
#'     res <- ancombc(x + 1, ~ status + age, meta)
#'     res[res$reject & res$covariate != '(Intercept)', ]
#'
#'     # A volcano plot of one covariate, here the first: moderate vs mild.
#'     plot(res)
#'     plot(res, 'age')
#'
#'     # ANCOM-BC2, with zeros as missing values, and (by default) the
#'     # sensitivity analysis: only decisions that hold at pseudocounts 0.1,
#'     # 0.5 and 1 too are kept in `reject_robust`.
#'     res2 <- ancombc2(x, ~ status + age, meta, term = 'status')
#'     res2[res2$reject, ]
#'
#'     # Features summed into groups (genera, say), with the biases and
#'     # sampling fractions estimated from the features themselves (ANCOMBC's
#'     # tax_level): give the sums as `counts` and the features as
#'     # `bias_counts`.
#'     genus <- c('G1', 'G1', 'G2', 'G2', 'G2', 'G3', 'G3', 'G4')
#'     sums  <- t(rowsum(t(x), genus))
#'     ancombc2(sums, ~ status + age, meta, bias_counts = x)
#'
#'     # ANCOMBC's preprocessing, done first: keep features present in at
#'     # least 10% of samples (prv_cut = 0.1), and samples with at least 10
#'     # reads (lib_cut = 10).
#'     x <- x[, colMeans(x > 0) >= 0.1, drop = FALSE]
#'     x <- x[rowSums(x) >= 10, , drop = FALSE]
#'
ancombc <- function (
    counts, formula = NULL, data = NULL, groups = NULL, term = NULL, margin = 1L, pseudocount = 'auto',
    zeros = NULL, max_iters = 100L, tol = 1e-5, alpha = 0.05, p_adjust = 'BH',
    sensitivity = FALSE,
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  mieco_begin('ancombc')
  if (split_given(split, split_adjust)) return (split_run(environment()))
  groups <- da_term(formula, groups, term)
  da_zeros(environment())
  ancombc_zeros(environment())

  ancombc_fit(environment(), v2 = FALSE)
}



#' @rdname ancombc
#' @export
ancombc2 <- function (
    counts, formula = NULL, data = NULL, groups = NULL, term = NULL, margin = 1L, pseudocount = 0,
    zeros = NULL, bias_counts = NULL, var_quantile = 0.05, max_iters = 100L, tol = 1e-5,
    alpha = 0.05, p_adjust = 'BH', sensitivity = TRUE,
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  mieco_begin('ancombc2')
  if (split_given(split, split_adjust)) return (split_run(environment()))
  groups <- da_term(formula, groups, term)
  if (!is.null(zeros) && !is.null(bias_counts))
    stop_input(
      '`zeros` closes each sample of `counts` to proportions, which puts it on ',
      'another scale than `bias_counts`: give one of them.', arg = 'bias_counts' )
  da_zeros(environment())
  ancombc_zeros(environment())

  ancombc_fit(environment(), v2 = TRUE)
}



# With `zeros`, no pseudocount sensitivity analysis: the table has no zeros
# for a pseudocount to patch, and its values are proportions, not counts.
# ancombc2()'s default `sensitivity = TRUE` is dropped; one given is an
# error.
ancombc_zeros <- function (env) {
  if (is.null(env$zeros)) return (invisible())
  if (!eval(quote(missing(sensitivity)), env) && !isFALSE(env$sensitivity))
    stop_input(
      '`sensitivity` refits with pseudocounts, which `zeros` replaces: ',
      'give one of them.', arg = 'sensitivity' )
  env$sensitivity <- FALSE
  invisible()
}



ancombc_fit <- function (env, v2) {

  what <- if (v2) 'ANCOM-BC2' else 'ANCOM-BC'

  if (v2) {
    pc <- env$pseudocount
    if (!is.numeric(pc) || length(pc) != 1L || !is.finite(pc) || pc < 0)
      stop_input('`pseudocount` must be a single non-negative number.', arg = 'pseudocount')
  }

  margin_arg <- env$margin  # before an object in `counts` sets its own
  kept <- na_rule(env, 'counts', c('groups', 'formula'))
  info <- log_ratio_input(what, env = env, zero_ok = TRUE, dense_out = FALSE)
  bias_in <- if (v2) ancombc_bias_input(env, info, kept, margin_arg)
  counts      <- env$counts
  margin      <- env$margin
  pseudocount <- env$pseudocount
  cpus        <- env$cpus

  max_iters <- env$max_iters
  if (!is.numeric(max_iters) || length(max_iters) != 1L || !is.finite(max_iters) ||
      max_iters < 1 || max_iters %% 1 != 0 || max_iters > .Machine$integer.max)
    stop_input('`max_iters` must be a single positive integer.', arg = 'max_iters')
  max_iters <- as.integer(max_iters)

  tol <- env$tol
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0)
    stop_input('`tol` must be a single positive number.', arg = 'tol')
  tol <- as.double(tol)

  alpha <- env$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || !(alpha > 0 && alpha < 1))
    stop_input('`alpha` must be a single number strictly between 0 and 1.', arg = 'alpha')
  alpha <- as.double(alpha)

  var_quantile <- NULL
  if (v2) {
    var_quantile <- env$var_quantile
    if (!is.numeric(var_quantile) || length(var_quantile) != 1L ||
        is.na(var_quantile) || var_quantile < 0 || var_quantile > 1)
      stop_input('`var_quantile` must be a single number between 0 and 1.', arg = 'var_quantile')
    var_quantile <- as.double(var_quantile)
  }

  p_adjust <- pairwise_method(TRUE, env$p_adjust, TRUE)
  sens_pc  <- ancombc_sensitivity_arg(env$sensitivity)

  # The default pseudocounts are on the scale of counts.
  if (isTRUE(env$sensitivity)) {
    vals <- stored_values(counts)
    if (!is.null(bias_in) && all(vals == round(vals))) {
      vals <- stored_values(bias_in$counts)
      if (any(vals != round(vals)))
        warning(
          '`bias_counts` are not whole numbers, but the sensitivity analysis\'s ',
          'pseudocounts (0.1, 0.5, 1) are on the scale of counts: give ',
          '`sensitivity` pseudocounts on the scale of your data, or ',
          '`sensitivity = FALSE`.', call. = FALSE )
    }
    else if (any(vals != round(vals)))
      warning(
        '`counts` are not whole numbers, but the sensitivity analysis\'s ',
        'pseudocounts (0.1, 0.5, 1) are on the scale of counts: give ',
        '`sensitivity` pseudocounts on the scale of your data, or ',
        '`sensitivity = FALSE`.', call. = FALSE )
  }


  #--------------------------------------------------------
  # The design.
  #--------------------------------------------------------
  des <- da_design(env$formula, env$data, env$groups, info$samples, info$n, what)
  X   <- des$X
  n   <- info$n
  D   <- info$D
  P   <- ncol(X)
  covariates <- colnames(X)

  # The global pseudoinverse and the inverse Gram matrix's row sums, from
  # one SVD (_lstsq_dense()), with numpy.linalg.pinv()'s cutoff.
  sv   <- la_svd(X)
  dinv <- ifelse(sv$d > 1e-15 * max(sv$d), 1 / sv$d, 0)
  Xinv <- sv$v %*% (dinv * t(sv$u))
  gsum <- as.vector(sv$v %*% (dinv^2 * colSums(sv$v)))

  dX <- X
  attributes(dX) <- list(dim = dim(X))
  storage.mode(dX) <- 'double'
  storage.mode(Xinv) <- 'double'

  res <- .Call(
    C_ancombc, counts, margin, as.double(pseudocount), v2, dX, Xinv, gsum,
    des$factors, des$intercept, max_iters, tol, cpus,
    bias_in$counts, bias_in$margin, bias_in$idx )

  bad <- which(res$n_used == 0L)
  if (length(bad))
    stop_input(
      'No estimable features remain for covariate ', name_list(covariates[bad]),
      '. Consider a simpler model or a positive `pseudocount`.' )

  # The biases come from how the features vary around the model. When none
  # does (its variance zero, or rounding noise), there is nothing to
  # estimate them from: NaN, or noise. (A saturated model has no variance
  # either, and gives NaN p-values, as its `dof`.) Noise is judged against
  # the coefficients' own scale: its size differs between platforms (about
  # 1e-33 with x86's arithmetic for coefficients near 1), and a variance of
  # the bias that is real is many orders above 1e-14 of that scale.
  noise <- 1e-14 * max(1, res$beta^2, na.rm = TRUE)
  if (n > P && all(is.na(res$bias[, 1]) | res$bias[, 3] < noise))
    stop_input(
      'No feature of `', if (is.null(bias_in)) 'counts' else 'bias_counts', '` varies among samples ',
      'that are alike in the model, apart from the samples\' totals, so ', what, ' cannot ',
      'estimate the bias of each sample from it. Give a table of measured counts, ',
      'not one of group means or repeated values.',
      arg = if (is.null(bias_in)) 'counts' else 'bias_counts' )


  #--------------------------------------------------------
  # Bias correction, variances and degrees of freedom.
  #--------------------------------------------------------
  bias <- res$bias
  dimnames(bias) <- list(covariates, c('delta_em', 'delta_wls', 'var_delta'))

  if (!v2) {
    coef <- res$beta - rep(bias[, 'delta_em'], each = D)
    var  <- res$var
    dof  <- NULL
  }
  else {
    coef <- res$beta
    var  <- (sqrt(res$var) + rep(sqrt(bias[, 'var_delta']), each = D))^2
    if (var_quantile > 0)
      var <- var + rep(apply(var, 2L, np_quantile, var_quantile), each = D)

    if (!is.null(res$rank)) {
      n_obs <- n - res$n_missing
      dof   <- ifelse(n_obs > res$rank, as.double(n_obs - res$rank), NaN)
    }
    else {
      dof <- rep(if (n > P) as.double(n - P) else NaN, D)
    }
  }

  vcov <- res$vcov
  for (p in seq_len(P)) vcov[, p, p] <- var[, p]

  estimable <- NULL
  if (!is.null(res$valid))
    estimable <- matrix(res$valid, D, P)


  #--------------------------------------------------------
  # Statistics (_calc_statistics()).
  #--------------------------------------------------------
  lfc <- coef
  se  <- sqrt(var)
  if (!is.null(estimable)) {
    lfc[!estimable] <- NaN
    se[!estimable]  <- NaN
  }
  w <- lfc / se

  pval <- if (v2) suppressWarnings(2 * core_pt(abs(w), dof, lower.tail = FALSE))
          else    2 * core_pnorm(abs(w), lower.tail = FALSE)
  pval[is.na(pval)] <- NaN
  if (!is.null(estimable)) pval[!estimable] <- 1

  padj <- pval
  for (p in seq_len(P)) {
    ok <- !is.na(pval[, p])
    padj[ok, p] <- core_p_adjust(pval[ok, p], p_adjust)
  }
  reject <- !is.na(padj) & padj <= alpha


  #--------------------------------------------------------
  # The table, feature by feature.
  #--------------------------------------------------------
  features <- if (is.null(info$features)) as.character(seq_len(D)) else info$features
  byrow    <- function (m) as.vector(t(m))

  out <- data.frame(
    feature    = rep(features, each = P),
    covariate  = rep(covariates, times = D),
    log_fc     = byrow(lfc),
    se         = byrow(se),
    w          = byrow(w),
    p_value    = byrow(pval),
    p_adjusted = byrow(padj),
    reject     = byrow(reject),
    stringsAsFactors = FALSE )

  dn <- list(features, covariates)
  dimnames(coef) <- dn
  dimnames(var)  <- dn
  dimnames(vcov) <- list(features, covariates, covariates)
  if (!is.null(estimable)) dimnames(estimable) <- dn
  if (!is.null(dof)) names(dof) <- features

  # The residual standard deviation of the fit behind the variances (the
  # initial, theta-centred fit for ANCOM-BC; the final fit for ANCOM-BC2),
  # with each feature's observed samples and the rank of its design.
  rank_x   <- if (!is.null(res$rank)) res$rank else rep(sum(dinv > 0), D)
  n_obs    <- if (!is.null(res$n_missing)) n - res$n_missing else rep(n, D)
  resid_sd <- ifelse(n_obs > rank_x, sqrt(res$rss / (n_obs - rank_x)), NaN)
  resid_sd[is.na(resid_sd)] <- NaN
  mean_clr <- res$mean
  mean_clr[is.na(mean_clr)] <- NaN

  attr(out, 'method')      <- if (v2) 'ancombc2' else 'ancombc'
  attr(out, 'formula')     <- des$formula
  attr(out, 'term')        <- des$groups
  attr(out, 'alpha')       <- alpha
  attr(out, 'p_adjust')    <- p_adjust
  attr(out, 'log_base')    <- exp(1)
  attr(out, 'max_iters')   <- max_iters
  attr(out, 'tol')         <- tol
  if (v2) attr(out, 'var_quantile') <- var_quantile
  attr(out, 'pseudocount') <- pseudocount
  attr(out, 'coef')        <- coef
  attr(out, 'var')         <- var
  attr(out, 'vcov')        <- vcov
  attr(out, 'dof')         <- dof
  attr(out, 'estimable')   <- estimable
  attr(out, 'design')      <- X
  attr(out, 'bias')        <- bias
  attr(out, 'n_iters')     <- stats::setNames(res$n_iters, covariates)
  attr(out, 'resid_sd')    <- stats::setNames(resid_sd, features)
  attr(out, 'mean')        <- stats::setNames(mean_clr, features)
  if (v2) {
    sf <- res$theta
    if (!is.null(info$samples)) names(sf) <- info$samples
    attr(out, 'sample_fractions') <- sf
  }
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(out, c('ancombc', 'da', 'features'), base = 'data.frame')

  stuck <- covariates[!res$converged]
  sens  <- character(0)
  if (length(sens_pc)) {
    sens <- ancombc_sensitivity(out, env, v2, sens_pc, bias_in)
    out  <- sens$out
    sens <- sens$stuck
  }
  if (length(stuck) || length(sens)) ancombc_stopped_warning(what, stuck, sens, max_iters, tol)

  out
}


# One warning a call for the covariates whose EM stopped at `max_iters`
# before it converged: those of the fit itself (`stuck`), and those of the
# sensitivity analysis's fits (`sens`), whose own warnings are not given.
ancombc_stopped_warning <- function (what, stuck, sens, max_iters, tol) {
  covs  <- function (x) paste0('covariate', if (length(x) > 1L) 's', ' ', name_list(x))
  more  <- setdiff(sens, stuck)
  where <- c(
    if (length(stuck)) paste0('for ', covs(stuck), if (length(sens) && !length(more)) ' (in the sensitivity analysis too)'),
    if (length(more)) paste0('in the sensitivity analysis for ', covs(more)) )
  warning(mieco_condition(
    paste0(
      what, '\'s EM stopped at `max_iters` = ', max_iters, ' before it converged, ',
      paste(where, collapse = ', and '), '. The bias can then be far from the one it was approaching, and ',
      '`log_fc` and the p-values with it. Raise `max_iters` (10000 is usually enough), or raise `tol` (',
      format(tol), ') to accept a less exact bias.' ),
    c('mieco_not_converged', 'mieco_warning', 'warning', 'condition'),
    covariates = c(stuck, more), max_iters = max_iters, tol = tol ))
}



# `bias_counts` (ancombc2()), after na_rule() and log_ratio_input() have
# read `counts`: NULL when not given, else list(counts, margin, idx, sens):
# the table as the C code reads it, its margin, for each sample of `counts`
# its row in the table (1-based), and the table to give the sensitivity
# analysis's calls, which get `counts` as it is now (read with
# env$margin, its samples left out). It is read with `margin` (the
# argument, `margin_arg`), unless it is an object that sets its own (as
# validate_counts()), and checked as `counts` is. Its samples are matched
# to those of `counts` by name when both have names (others are left out),
# else by position, after leaving out the samples na_rule() left out of
# `counts` (`kept`).
ancombc_bias_input <- function (env, info, kept, margin_arg) {

  if (is.null(env$bias_counts)) return (NULL)

  be <- new.env(parent = environment(ancombc_bias_input))
  be$counts <- env$bias_counts
  be$margin <- margin_arg
  tryCatch(
    validate_counts(be),
    mieco_input_error = function (e)
      stop_input(
        '`bias_counts` must be a valid numeric matrix, with at least one ',
        'sample and one feature.', arg = 'bias_counts' ) )
  validate_margin(be)

  x <- be$counts
  if (is.logical(x) && is.matrix(x)) storage.mode(x) <- 'double'
  pkg  <- get_matrix_package(x)
  vals <- switch(pkg, base = x, slam = x$v, Matrix = x@x)
  if (!is.numeric(vals))
    stop_input('`bias_counts` must be numeric.', arg = 'bias_counts')
  if (!all(is.finite(vals)))
    stop_input('`bias_counts` must not contain NA, NaN, or infinite values.', arg = 'bias_counts')
  if (any(vals < 0))
    stop_input('`bias_counts` must not contain negative values.', arg = 'bias_counts')
  remove('vals')

  tab <- secom_table(x, '`bias_counts`', be)
  if (tab$D < 2L)
    stop_input('`bias_counts` must have at least 2 features for ANCOM-BC2.', arg = 'bias_counts')

  # By position, the samples na_rule() left out of `counts` go too.
  named <- !is.null(info$samples) && !is.null(tab$samples) &&
    (!all(grepl('^[0-9]+$', tab$samples)) || all(info$samples %in% tab$samples))
  sens <- env$bias_counts
  if (!named && !is.null(kept) && tab$n == length(kept)) {
    s <- na_input_samples(x, 'x', be, be$margin)
    x <- na_input_subset(s, kept)
    tab$n <- sum(kept)
    sens  <- x
  }

  idx <- match_rows(
    info$samples, info$n, tab$samples, tab$n,
    ref = '`counts`', what = '`bias_counts`', unit = 'sample' )

  if (be$margin != env$margin) sens <- table_t(x)

  list(counts = x, margin = be$margin, idx = as.integer(idx), sens = sens)
}



# The `sensitivity` argument as a vector of pseudocounts (empty for none).
ancombc_sensitivity_arg <- function (x) {
  if (isFALSE(x) || is.null(x)) return (numeric(0))
  if (isTRUE(x)) return (c(0.1, 0.5, 1))
  if (!is.numeric(x) || length(x) < 1L || any(!is.finite(x)) || any(x <= 0))
    stop_input(
      '`sensitivity` must be TRUE, FALSE, or a vector of positive ',
      'pseudocounts.', arg = 'sensitivity' )
  as.double(x)
}



# ANCOMBC's pseudocount sensitivity analysis (ancombc2(pseudo_sens = TRUE),
# 2.10.1 and later): the same call at each pseudocount in `pcs` (added to
# every value), then `passed_ss` (the decision is the same in every fit,
# the main one included) and `reject_robust` (reject & passed_ss). The fits
# are kept for the post-hoc tests. Returns list(out, stuck): the result, and
# the covariates whose EM stopped at `max_iters` in some fit.
ancombc_sensitivity <- function (out, env, v2, pcs, bias_in = NULL) {

  args <- list(
    counts = env$counts, formula = env$formula, data = env$data,
    margin = env$margin, max_iters = env$max_iters,
    tol = env$tol, alpha = env$alpha, p_adjust = env$p_adjust,
    sensitivity = FALSE, cpus = env$cpus )
  if (!is.null(bias_in)) args$bias_counts <- bias_in$sens
  # env$groups is the term of interest: `term` with a formula, else `groups`.
  if (is.null(env$formula)) args$groups <- env$groups else args$term <- env$groups
  if (v2) args$var_quantile <- env$var_quantile
  f <- if (v2) ancombc2 else ancombc

  # The main fit has already warned about its design.
  stuck <- character(0)
  fits  <- withCallingHandlers(
    lapply(pcs, function (pc) do.call(f, c(args, list(pseudocount = pc)))),
    warning = function (w) {
      if (inherits(w, 'mieco_not_converged')) stuck <<- union(stuck, w$covariates)
      invokeRestart('muffleWarning')
    })

  passed <- rep(TRUE, nrow(out))
  for (r in fits) passed <- passed & (r$reject == out$reject)
  out$passed_ss     <- passed
  out$reject_robust <- out$reject & passed

  attr(out, 'sensitivity') <- list(pseudocounts = pcs, fits = fits)
  list(out = out, stuck = stuck)
}



# numpy.nanquantile(x, q) with numpy's default ('linear') method, including
# its form of the interpolation, which differs from quantile(type = 7) by a
# rounding step.
np_quantile <- function (x, q) {
  x <- sort(x[!is.na(x)], method = 'radix')
  m <- length(x)
  if (m == 0L) return (NaN)
  vi <- (m - 1) * q
  if (vi >= m - 1) return (x[[m]])
  lo <- floor(vi)
  a  <- x[[lo + 1]]
  b  <- x[[lo + 2]]
  t  <- vi - lo
  d  <- b - a
  if (t >= 0.5) b - d * (1 - t) else a + d * t
}

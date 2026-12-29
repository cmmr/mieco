# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Sensitivity of a Differential Abundance Analysis
#'
#' Reruns a differential-abundance (DA) method of [da_test()] over the
#' settings that have no right value (the pseudocount, the treatment of
#' zeros, the normalization, the assumed variation in total load) and
#' reports, feature by feature, whether its decision holds in every run.
#'
#' @param counts  A numeric matrix of non-negative abundances (samples
#'        \eqn{\times} features), or any of the objects listed under **Input
#'        Types**.
#'
#' @param test   The name of a DA method, as for [da_test()], that has
#'        settings to vary (see **Settings**): any but [indicator_species()]
#'        and [metagenomeseq_zig()]. Flexible matching is supported.
#'
#' @param ...   The base run: everything [da_test()] takes after `test`
#'        (`groups`, `data`, `given`, `formula`) and the method's own
#'        arguments (`alpha`, `p_adjust`, `seed`, `cpus`, ...). A setting of
#'        the method (see **Settings**) given several values, or `TRUE`, is
#'        varied instead: `pseudocount = c(0.1, 0.5, 1)`, `norm = c("tmm",
#'        "css")`, `zeros = TRUE`. `NA` among the values stands for the base
#'        run's value. Given one value, a setting is part of the base run.
#'        Not `split`: give one level's samples instead.
#'        With no setting varied, the method's default settings are (see
#'        **Settings**).
#'
#' @param crossed  `FALSE` (the default) to vary one setting at a time
#'        around the base run; `TRUE` for every combination of the
#'        settings. The pseudocounts and the zero replacements are
#'        alternative treatments of the zeros, so they are not crossed with
#'        each other: each of them is crossed with the other settings.
#'
#' @return A mieco result (see [mieco]): a data frame of kind
#'   `"da_sensitivity"` (see [mieco_kinds]; its plots are described in
#'   [da_sensitivity_plots]), one row per feature (and covariate, for the model
#'   methods) and run, with columns:
#'
#'   * `feature`: the feature's name, as in the method's result.
#'   * `covariate`: for the model methods, the column of the design (for
#'     [fastancom()], the comparison); every covariate but the intercept is
#'     kept. `NA` for the group methods.
#'   * `run`: the run's number, `0` for the base run.
#'   * `parameter`: what the run changed: `'base'`, the setting's name
#'     (`'pseudocount'`, `'zeros'`, `'norm'`, ...), or, with `crossed =
#'     TRUE`, `'crossed'` for runs that change more than one.
#'   * `setting`: the run's setting in words, e.g. `"pseudocount = 0.5"`,
#'     `"zeros = mult"`, `"pseudocount = 0.5, scale_sd = 1"`, or `"base"`.
#'   * `effect`: the method's effect size, the column of its result named
#'     by `effect` in [list_da_tests()] (`log_fc`, `log2_fc`,
#'     `median_diff`, `diff`, `estimate`, ...); `NA` for [ancom()], which
#'     has none.
#'   * `p_adjusted`: the method's adjusted p-value (`NA` for [ancom()]).
#'   * `reject`: the method's own decision, its `reject` column (for
#'     ANCOM-BC, not `reject_robust`).
#'
#'   Attributes:
#'
#'   * `method`: the method's id, e.g. `'ancombc2'`.
#'   * `effect_name`: the name of the method's effect column (`NA` for
#'     ANCOM).
#'   * `alpha`: the base run's significance level.
#'   * `log_base`: the base of the effects' logs (`exp(1)`, `2`, or `NA`
#'     when the effects are not logs).
#'   * `covariate`: for the model methods, the covariate of the term of
#'     interest (the first column of `groups`'s term, else the first
#'     covariate that isn't the intercept), which `plot()` shows by default;
#'     `NULL` for the group methods.
#'   * `runs`: a data frame of the runs, with columns `run`, `parameter`, a
#'     column for each setting varied (`NA` where the run keeps the base
#'     run's) and `setting`.
#'   * `settings`: a list by setting varied of `values` (the values tried,
#'     in the order given, `NA` for the base run's) and `base` (the base
#'     run's value: the one given, else the method's default; `NULL` when
#'     the method works it out from the data, as for `pseudocount = "auto"`).
#'   * `skipped`: a data frame of the runs skipped because they failed
#'     (see **The runs**), with the columns of `runs` but `run`, and
#'     `reason`, the error's message; no rows when none was.
#'   * `fits`: the method's result of every run, a list in run order (the
#'     base run first). This can take much memory: one full result per
#'     run.
#'   * `summary`: a data frame with a row per feature (and covariate):
#'     `feature`, `covariate`, `n_runs` (the runs with a result for it),
#'     `n_reject` (those that reject it), `prop_reject` (their proportion),
#'     `passed` (`TRUE` when every run makes the same decision, rejected or
#'     not; `NA` when none tested it, as [rademu()]'s `score_tests` can say),
#'     `robust` (`passed` and rejected in the base run: the decisions
#'     to report), and `sign_stable` (`TRUE` when the effect has the same
#'     sign in every run where it is finite; `NA` without effects).
#'
#' @details
#'
#' **Why.** A DA result can hinge on a setting with no right value. The
#' ANCOM-BC2 authors strongly recommend their pseudocount sensitivity
#' analysis (Lin & Peddada 2024), and benchmarks find ANCOM-BC2's results
#' among the least replicable without it (Pelto et al. 2025). Assumptions
#' about the samples' total microbial load (the "scale") can break the
#' control of false discoveries in common tools (McGovern et al. 2023; Dos
#' Santos et al. 2026), and Nixon et al. (2025) recommend testing over a
#' range of scale uncertainties; a normalization is such an assumption. A
#' finding that holds over these settings is firmer than one that holds at
#' a single setting.
#'
#' **Settings.** Each method's settings are arguments of its own, listed
#' with the values tried for `TRUE` (bold: varied when the call varies
#' none; `list_da_tests()` lists them in `settings`, `default_settings` and
#' `setting_values`):
#'
#' | Method | Settings |
#' | :----- | :------- |
#' | [ancom()], [fastancom()] | **`pseudocount`** (0.1, 0.5, 1), **`zeros`** (every method of [list_zero_replacements()]) |
#' | [ancombc()], [ancombc2()] | **`pseudocount`** (0.1, 0.5, 1), `zeros` |
#' | [da_wilcoxon()], [da_ttest()], [da_lm()] | **`pseudocount`**, **`zeros`**, `norm` (`"clr"`, `"rclr"`, `"log"`) |
#' | [limma()] | **`pseudocount`**, **`zeros`**, `norm` (`"log"`, `"clr"`, `"rclr"`) |
#' | [dirmult_ttest()] | **`scale_sd`** (0, 0.25, 0.5, 1), `pseudocount` (the prior) |
#' | [dirmult_lm()] | **`scale_sd`**, `pseudocount`, `scale_model` (`"clr"`, `"tss"`) |
#' | [linda()] | **`zero_handling`** (`"pseudocount"`, `"imputation"`), **`zeros`**, `pseudocount` |
#' | [lefse()] | **`zeros`** |
#' | [maaslin2()] | **`norm`** (`"percent"`, `"css"`, `"tmm"`), **`zeros`**, `transform` (`"log"`, `"logit"`, `"ast"`) |
#' | [maaslin3()] | **`norm`** (`"percent"`, `"none"`) |
#' | [deseq2()], [deseq2_lrt()] | **`norm`** (`"rle_poscounts"`, `"tmm"`, `"css"`, `"gmpr"`), `fit_type` (`"parametric"`, `"local"`, `"mean"`) |
#' | [edger()], [edger_lrt()], [edger_exact()], [limma_voom()] | **`norm`** (`"tmm"`, `"rle_poscounts"`, `"css"`, `"gmpr"`, `"none"`) |
#' | [metagenomeseq()] | **`norm`** (`"css"`, `"tmm"`, `"rle_poscounts"`, `"gmpr"`, `"percent"`) |
#' | [corncob()] | **`phi_formula`** (`"~1"`) |
#' | [rademu()] | **`constraint_param`** (0.01, 0.1, 1) |
#'
#' Any of a setting's values can be given, not just these. The defaults
#' leave out a pseudocount that would change nothing: with a `norm` that
#' takes no logs. `da_sensitivity(counts, 'deseq2', 'status', meta)` reruns
#' DESeq2 with each of its size factors.
#'
#' **The runs.** The base run is `da_test(counts, test, ...)`, without the
#' settings varied. Each other run is the same call with one setting
#' changed (or, with `crossed = TRUE`, one combination of settings). A
#' value equal to the base run's (the one given, else the method's default)
#' is the base run, not run again. Every run uses the base run's `seed`, so
#' that the runs differ by their settings and not by random draws, and its
#' `cpus`; the results are identical for any `cpus`. A run that sets the
#' pseudocount drops the base run's `zeros`, and one that sets `zeros`
#' drops its `pseudocount`. Runs other than the base run of [ancombc()] and
#' [ancombc2()] are made with `sensitivity = FALSE`. Warnings from the runs
#' are given once each, and not when the base run already gave them.
#'
#' A run with a value that `da_sensitivity()` chose (those of a default
#' setting, or of a setting given `TRUE`) that fails on the data is
#' skipped, with a warning, and listed in `attr(x, "skipped")`: the `gbm`
#' zero replacement fails when a feature is found in only one sample, and
#' `gmpr` size factors when a sample shares too few features with the
#' others. A run that fails with only values the call gave is an error, as
#' is a call where only the base run could be made.
#'
#' **What each setting means.**
#'
#' * `pseudocount`: what it means differs by method. For [ancom()],
#'   [fastancom()], [da_wilcoxon()], [da_ttest()], [da_lm()] and [limma()]
#'   it is added to every value before the logs, to patch the zeros (for
#'   the last four, only with `norm = 'clr'` or `'log'`, the norms that take
#'   logs). For [ancombc()] and [ancombc2()] it is added to every value, as
#'   in ANCOMBC's own sensitivity analysis. For [dirmult_ttest()] and
#'   [dirmult_lm()] it is the Dirichlet prior, added to the counts before
#'   the posterior draws. For [linda()] it is added to every count when the
#'   zeros get a pseudocount (`zero_handling = 'pseudocount'`, or
#'   `'adaptive'` choosing it); when they are imputed, every run is the
#'   same. The default values (0.1, 0.5, 1) are on the scale of counts: a
#'   warning says so for other values.
#' * `zeros`: replaces the zeros with [replace_zeros()] instead of a
#'   pseudocount, for the methods that take any table of positive values.
#' * `scale_sd`: [dirmult_ttest()]'s and [dirmult_lm()]'s scale model, the
#'   standard deviation of the samples' log total load (ALDEx2's and
#'   ALDEx3's gamma): `0` assumes the loads are as the method's assumption
#'   puts them, larger values allow more variation and give wider intervals
#'   (and, for [dirmult_lm()], larger p-values). Not with [dirmult_lm()]'s
#'   `load`, whose error is `load_sd`.
#' * `norm`: the normalization, an assumption about each sample's total
#'   load (its scale): size factors for the count models, the log-ratio
#'   transform for the others.
#' * `phi_formula`: [corncob()]'s model of each feature's variability:
#'   the base run's (by default the abundance model, so that the
#'   variability may differ with the same covariates) against `"~1"`, the
#'   same variability in every sample, which is what the other count
#'   models assume. Any formulas of the variables in `data` can be given
#'   as strings.
#' * `constraint_param`: what [rademu()]'s estimates are relative to: the
#'   median of the features' log fold differences, smoothed over this
#'   distance. Each run repeats every score test, so start with a
#'   `score_tests` that names what you want to know.
#' * `zero_handling`, `transform`, `scale_model`, `fit_type`: as in
#'   [linda()], [maaslin2()], [dirmult_lm()] and [deseq2()].
#'
#' **Relation to ANCOMBC's `passed_ss`.** `summary$passed` is ANCOMBC's
#' `passed_ss` generalised to any method and setting: with `test =
#' 'ancombc2'` and its default settings (or `pseudocount = TRUE`), it is
#' exactly [ancombc2()]'s `passed_ss` (and `robust` its `reject_robust`).
#' These pseudocount runs are the fits behind `passed_ss`: when the base
#' run already made them (`sensitivity = TRUE`, [ancombc2()]'s default),
#' they are taken from it rather than fitted again. The ANCOMBC2
#' vignette's "sensitivity score" (the proportion of the pseudocount runs
#' whose adjusted p-value is above `alpha`) is `1 - prop_reject` over those
#' runs.
#'
#' **Plots.** `plot(x)` draws one of two displays (see
#' [da_sensitivity_plots]): [plot_heatmap()] (the default) shows each
#' feature's decision (rows) in every run (columns), coloured by the sign of
#' the effect where the run rejects it, with the features whose decision
#' never changes in bold; [plot_curve()] shows each feature's effect against one
#' setting's values, with filled points where the run rejects it (for
#' `scale_sd`, the display of ALDEx2's `plotGamma()`).
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('lin2024', 'nixon2025', 'dossantos2026', 'mcgovern2023', 'pelto2025')`
#'
#' @seealso [da_test()], [replace_zeros()], [da_sensitivity_plots];
#'   [ancombc2()]'s `sensitivity`.
#'
#' @export
#' @examples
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
#'     # Does the t-test's answer depend on the treatment of the zeros?
#'     # (Its default settings: the pseudocount and the zero replacement.)
#'     res <- da_sensitivity(x, 'da_ttest', grp, cpus = 1)
#'     res
#'     attr(res, 'summary')
#'     plot(res)
#'
#'     # The Dirichlet-multinomial t-test over scale uncertainties (gamma).
#'     res <- da_sensitivity(
#'       x, 'dirmult_ttest', grp, scale_sd = c(0, 0.5, 1, 2), n_draws = 32, cpus = 1 )
#'     plot(res, 'curve')
#'
da_sensitivity <- function (counts, test, ..., crossed = FALSE) {
  native_fn('da_sensitivity')
}


#' Plots of Differential Abundance Sensitivity Analyses
#'
#' `plot()` of a [da_sensitivity()] result calls [plot_heatmap()] by
#' default; [plot_curve()] is also available.
#'
#' * [plot_heatmap()]: which features each run rejects, a row per feature
#'   and a column per run (see **Heatmap**).
#' * [plot_curve()]: how each feature's effect changes with one setting, a
#'   line per feature (see **Curves**).
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `covariate`: For the model methods, which covariate to show: one of
#'   `x$covariate`. Default: the covariate of the term of interest
#'   (`attr(x, "covariate")`), or when [rademu()]'s `score_tests` left it out,
#'   the first that was tested. A covariate that no run tested has curves of
#'   its estimates, but no heatmap.
#' * `parameter`: One of the settings varied (`names(attr(x,
#'   "settings"))`), such as `"pseudocount"`, `"zeros"`, `"norm"` or
#'   `"scale_sd"`. For [plot_heatmap()], the runs to show: the base run and
#'   those that set it (with `crossed = TRUE`, alone or with other
#'   settings); default: every run. For [plot_curve()], the setting to draw
#'   the effects against; default: the first numeric one varied. With
#'   `crossed = TRUE`, the curves hold the other settings at their values in
#'   the first run that sets this one, as the caption says.
#' * `n_features`: The most features to show. Default: `30`.
#' * `...`: Further graphical parameters for [graphics::image()]
#'   ([plot_heatmap()]) or [graphics::plot()] ([plot_curve()]), such as
#'   `main`.
#'
#' @return `x`, invisibly.
#'
#' @details
#'
#' **Heatmap.** A row per feature (those rejected in at least one run: the
#' most often rejected first, then by the size of their effect in the base
#' run), a column per run (the base run first, then the runs of each
#' setting, separated by vertical lines, with the setting named above).
#' A cell is red when the run rejects the feature with a positive effect,
#' blue with a negative one, dark grey when the method gives no effect
#' (ANCOM), light grey when the run doesn't reject it, and white when the
#' run has no result for it. A feature's name is bold when every run makes
#' the same decision (`summary$passed`).
#'
#' **Curves.** For one setting, a line per feature (those rejected in the
#' base run, else in any run, the largest effects first) through its effect
#' at each of the setting's values, with filled points where the run
#' rejects it and hollow ones where it doesn't, and a dotted line at 0.
#' The base run is a point of the curve at its own value of the setting
#' (`attr(x, "settings")`), when it has one: not for a pseudocount the
#' method worked out from the data.
#' Names are bold as in the heatmap. Against `scale_sd`, this is the display of
#' ALDEx2's `plotGamma()`. ANCOM has no effects to draw.
#'
#' @seealso [da_sensitivity()], [mieco_plots], [plot.mieco()]
#'
#' @name da_sensitivity_plots
#' @examples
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
#'     res <- da_sensitivity(
#'       x, 'da_ttest', grp, pseudocount = c(0.01, 0.1, 0.5, 1, 5),
#'       zeros = TRUE, cpus = 1 )
#'     plot(res)
#'     plot_curve(res)
NULL


# The plots of da_sensitivity() results (?da_sensitivity_plots).
plot_mieco_da_sensitivity <- function (
    x, type = c('heatmap', 'curve'), covariate = NULL, parameter = NULL,
    n_features = 30, ...) drawn_by_core()

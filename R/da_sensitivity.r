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
  mieco_begin('da_sensitivity')

  method <- match_da_test(test)
  id     <- method$id
  args   <- da_sens_args(list(...), method)
  if (!is.null(args$split) || !is.null(args$split_adjust))
    stop_input(
      'da_sensitivity() takes no `split`: to see how sensitive one level\'s results are, give it ',
      'that level\'s samples alone.', arg = 'split' )

  if (!(isTRUE(crossed) || isFALSE(crossed)))
    stop_input('`crossed` must be TRUE or FALSE.', arg = 'crossed')

  plan <- da_sens_plan(method, args, crossed)
  args <- plan$args
  runs <- da_sens_runs(plan$grids, crossed)
  sets <- names(plan$grids)
  v2   <- id %in% c('ancombc', 'ancombc2')

  # The default pseudocounts are on the scale of counts.
  if (plan$default_pc) {
    input <- da_sens_input(counts, if (is.null(args$margin)) 1L else args$margin)
    vals  <- stored_values(input$counts)
    if (any(vals != round(vals)))
      warning(
        '`counts` are not whole numbers, but the default pseudocounts ',
        '(0.1, 0.5, 1) are on the scale of counts: give `pseudocount` ',
        'values on the scale of your data.', call. = FALSE )
  }


  #--------------------------------------------------------
  # The base run; its warnings are given as usual.
  #--------------------------------------------------------
  seen <- character(0)
  base <- withCallingHandlers(
    da_sens_call(counts, id, args),
    warning = function (w) seen <<- c(seen, conditionMessage(w)) )
  da_need_coef(base, 'da_sensitivity()')

  # ANCOM-BC's own sensitivity analysis: fits already made by the base run.
  own <- if (v2) attr(base, 'sensitivity', exact = TRUE) else NULL


  #--------------------------------------------------------
  # The other runs; their warnings are collected and given once. A run
  # that fails with a value da_sensitivity() chose (a default setting, or
  # one given TRUE) is skipped; with only values the call gave, it is an
  # error.
  #--------------------------------------------------------
  msgs <- character(0)
  fits <- vector('list', nrow(runs))
  fits[[1L]] <- base
  why  <- rep(NA_character_, nrow(runs))

  for (i in seq_len(nrow(runs))[-1L]) {

    set <- sets[vapply(sets, function (s) !is.na(runs[[s]][[i]]), logical(1))]

    # A pseudocount the base run's sensitivity analysis already fitted.
    if (!is.null(own) && identical(set, 'pseudocount')) {
      k <- match(runs$pseudocount[[i]], own$pseudocounts)
      if (!is.na(k)) { fits[[i]] <- own$fits[[k]]; next }
    }

    a <- args
    if (v2) a[['sensitivity']] <- FALSE
    for (s in set) a[[s]] <- runs[[s]][[i]]
    # Alternative treatments of the zeros: one replaces the other.
    if ('pseudocount' %in% set) a[['zeros']]       <- NULL
    if ('zeros'       %in% set) a[['pseudocount']] <- NULL

    warns <- character(0)
    fit   <- withCallingHandlers(
      tryCatch(da_sens_call(counts, id, a), error = function (e) e),
      warning = function (w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart('muffleWarning')
      })
    if (inherits(fit, 'error')) {
      if (!any(set %in% plan$chosen))
        restate_error(fit, paste0('The run with ', runs$setting[[i]], ' failed: ', conditionMessage(fit)))
      why[[i]] <- conditionMessage(fit)
      next
    }
    fits[[i]] <- fit
    msgs      <- c(msgs, warns)
  }

  for (m in setdiff(unique(msgs), seen)) warning(m, call. = FALSE)

  skip <- da_sens_skip(id, runs, why, plan)
  runs <- skip$runs
  fits <- fits[is.na(why)]


  #--------------------------------------------------------
  # The table: a row per feature [x covariate] x run.
  #--------------------------------------------------------
  eff <- method$effect
  out <- do.call(rbind, lapply(seq_along(fits), function (i) {
    f    <- fits[[i]]
    cov  <- if (is.null(f$covariate)) rep(NA_character_, nrow(f)) else as.character(f$covariate)
    keep <- is.na(cov) | cov != '(Intercept)'
    data.frame(
      feature    = as.character(f$feature)[keep],
      covariate  = cov[keep],
      run        = runs$run[[i]],
      parameter  = runs$parameter[[i]],
      setting    = runs$setting[[i]],
      effect     = if (is.na(eff)) rep(NA_real_, sum(keep)) else as.double(f[[eff]][keep]),
      p_adjusted = if (is.null(f$p_adjusted)) rep(NA_real_, sum(keep)) else as.double(f$p_adjusted[keep]),
      reject     = as.logical(f$reject[keep]),
      tested     = (if (is_mieco(f, 'rademu')) rademu_was_tested(f, attr(f, 'converged', exact = TRUE)) else rep(TRUE, nrow(f)))[keep],
      stringsAsFactors = FALSE )
  }))
  rownames(out) <- NULL
  tested        <- out$tested
  out$tested    <- NULL

  log_base <- attr(base, 'log_base', exact = TRUE)
  if (is.null(log_base))
    log_base <- switch(paste0('', method$base), e = exp(1), '2' = 2, NA_real_)  # nocov: only ancom and indicator_species give no log_base

  attr(out, 'method')      <- id
  attr(out, 'effect_name') <- eff
  attr(out, 'alpha')       <- attr(base, 'alpha', exact = TRUE)
  attr(out, 'log_base')    <- log_base
  attr(out, 'covariate')   <- if (method$design == 'model') da_term_covariate(base) else NULL
  attr(out, 'runs')        <- runs
  attr(out, 'settings')    <- skip$settings
  attr(out, 'skipped')     <- skip$skipped
  attr(out, 'fits')        <- fits
  attr(out, 'summary')     <- da_sens_summary(out, tested)
  # The curves are of effect sizes, which not every method has (ANCOM).
  out <- new_mieco(
    out, 'da_sensitivity', base = 'data.frame',
    plots = c('heatmap', if (!is.null(eff) && !is.na(eff)) 'curve') )

  out
}



# `...` with each name completed to the method's argument it partially
# matches (`pseudo = 1` becomes `pseudocount = 1`), so that a run's setting
# replaces it instead of being given twice.
da_sens_args <- function (args, method) {
  nms <- names(args)
  if (is.null(nms)) return (args)
  full <- unique(c('groups', 'data', 'given', 'formula', setdiff(method$params, '...')))
  for (i in which(nzchar(nms) & !nms %in% full)) {
    hit <- pmatch(nms[[i]], full)
    if (!is.na(hit)) nms[[i]] <- full[[hit]]
  }
  names(args) <- nms
  args
}


# One run: da_test() with these arguments. quote(counts), so that a large
# table isn't copied into the call.
da_sens_call <- function (counts, id, args) {
  do.call(da_test, c(list(quote(counts), id), args))
}


# The table as the methods read it (any input type as a matrix) and its
# margin, for the whole-number check.
da_sens_input <- function (counts, margin) {
  validate_counts()
  validate_margin()
  list(counts = counts, margin = margin)
}


# What to vary, from `...`: a setting of the method (DA_SETTINGS) given
# several values, or TRUE (its registry values); with none, the method's
# default settings. Returns list(args (the base run's: `...` without the
# settings varied), grids (by setting, the values to try in the order
# given, matched and checked, NA for the base run's value, at most once),
# base (by setting, the base run's value, or NULL when the method works it
# out from the data), default_pc (the pseudocounts are the registry's)).
da_sens_plan <- function (method, args, crossed) {

  id   <- method$id
  sets <- da_settings(id)

  # A method with nothing to vary (indicator_species, metagenomeseq_zig).
  if (!length(sets))
    stop_input(
      '`', id, '` has no settings that da_sensitivity() can vary. Methods ',
      'that have: ', paste(unique(DA_SETTINGS$id), collapse = ', '), '.', arg = 'test' )

  # A value of `...` that is a grid: TRUE, or two or more numbers (names)
  # for a number (name) setting. A numeric `norm` (DESeq2's size factors)
  # is a value, not a grid.
  is_grid <- function (v, type) {
    if (isTRUE(v)) return (TRUE)
    if (!is.atomic(v) || length(v) < 2L) return (FALSE)
    all(is.na(v)) || (if (type == 'number') is.numeric(v) else is.character(v))
  }

  grids <- list()
  dflt  <- character(0)
  nms   <- names(args)
  if (is.null(nms)) nms <- rep('', length(args))
  for (nm in intersect(nms, DA_SETTINGS$setting)) {
    v    <- args[[nm]]
    type <- DA_SETTINGS$type[[match(nm, DA_SETTINGS$setting)]]
    if (!is_grid(v, type)) next
    if (!nm %in% names(sets)) stop_input(da_sens_cant(id, nm, sets), arg = nm)
    if (isTRUE(v)) {
      v    <- sets[[nm]]$values
      dflt <- c(dflt, nm)
    }
    grids[[nm]] <- v
    args[[nm]]  <- NULL
  }

  auto <- !length(grids)
  if (auto) {
    for (nm in names(sets)) if (sets[[nm]]$default) grids[[nm]] <- sets[[nm]]$values
    dflt <- names(grids)
  }

  base <- lapply(stats::setNames(names(grids), names(grids)), function (nm) da_sens_base(method, args, nm))
  for (nm in names(grids))
    grids[[nm]] <- da_sens_grid(grids[[nm]], nm, sets[[nm]]$type, base[[nm]])

  # A pseudocount that changes nothing.
  if (!is.null(grids$pseudocount)) {
    why <- da_sens_pc_noop(method, args, grids, crossed)
    if (!is.null(why)) {
      if (!auto) stop_input('`pseudocount`: ', why, arg = 'pseudocount')
      grids$pseudocount <- NULL
    }
  }

  # A setting whose every value is the base run's.
  for (nm in names(grids))
    if (all(is.na(grids[[nm]]))) {
      if (!auto)
        stop_input(
          '`', nm, '`: every value is the base run\'s, so there is nothing ',
          'to vary.', arg = nm )
      grids[[nm]] <- NULL  # nocov: no method's default values are all its base run's
    }
  if (!length(grids))
    stop_input(  # nocov start: as above, and no default pseudocount grid is the only one dropped
      '`', id, '`: none of its default settings (', paste(names(sets)[vapply(sets, `[[`, NA, 'default')], collapse = ', '),
      ') would change the result. Give values to try for one of its ',
      'settings: ', paste(names(sets), collapse = ', '), '.', arg = 'test' )  # nocov end

  list(
    args       = args,
    grids      = grids,
    base       = base[names(grids)],
    chosen     = intersect(dflt, names(grids)),
    default_pc = 'pseudocount' %in% intersect(dflt, names(grids)) )
}


# The runs that failed (`why`, the error's message, NA for the runs made)
# taken out: a warning for each reason, the runs left renumbered, and the
# settings without the values (or the settings) no run is left with. An
# error when only the base run is left. Returns list(runs, settings (the
# result's attribute), skipped (the runs taken out, with `reason`)).
da_sens_skip <- function (id, runs, why, plan) {

  bad  <- which(!is.na(why))
  cols <- setdiff(names(runs), 'run')

  if (length(bad) && length(bad) == nrow(runs) - 1L)
    stop_input(
      'Only the base run of `', id, '` could be made, so there is nothing ',
      'to compare it with. ', paste0('The run with ', runs$setting[bad], ' failed: ', why[bad], collapse = ' '),
      arg = 'test' )

  for (m in unique(why[bad])) {
    s <- runs$setting[bad][why[bad] == m]
    warning(
      'da_sensitivity() skipped the run', if (length(s) > 1L) 's', ' with ',
      paste(s, collapse = '; '), ', which failed on these data: ', m,
      call. = FALSE )
  }

  skipped <- runs[bad, cols, drop = FALSE]
  skipped$reason <- why[bad]
  rownames(skipped) <- NULL

  if (length(bad)) runs <- runs[-bad, , drop = FALSE]
  runs$run <- seq_len(nrow(runs)) - 1L
  rownames(runs) <- NULL

  sets <- names(plan$grids)
  sets <- sets[vapply(sets, function (s) any(!is.na(runs[[s]])), logical(1))]
  runs <- runs[, c('run', 'parameter', sets, 'setting'), drop = FALSE]

  settings <- lapply(stats::setNames(sets, sets), function (s) {
    v <- plan$grids[[s]]
    list(values = v[is.na(v) | v %in% runs[[s]]], base = plan$base[[s]])
  })

  list(runs = runs, settings = settings, skipped = skipped)
}


# The error for a setting the method can't vary.
da_sens_cant <- function (id, nm, sets) {
  can <- DA_SETTINGS$id[DA_SETTINGS$setting == nm]
  paste0(
    '`', nm, '`: `', id, '` can\'t vary it',
    if (nm == 'zeros') ' (it models counts, or presence, so it needs the table\'s zeros)',
    '. Its settings: ', paste(names(sets), collapse = ', '), '. ',
    'Methods that can vary `', nm, '`: ', paste(can, collapse = ', '), '.' )
}


# The base run's value of a setting: the one given in `...`, else the
# method's default (the first of a vector of choices); NULL when it is
# worked out from the data (`pseudocount = "auto"`) or isn't a single value.
da_sens_base <- function (method, args, nm) {
  v <- if (nm %in% names(args)) args[[nm]]
       else tryCatch(eval(formals(method$func)[[nm]], baseenv()), error = function (e) NULL)
  if (identical(v, 'auto')) return (NULL)
  if (is.character(v) && length(v) > 1L) v <- v[[1L]]
  if (!is.atomic(v) || length(v) != 1L || is.na(v)) return (NULL)
  if (nm == 'zeros') v <- tryCatch(match_zero_replacement(v)$id, error = function (e) v)
  v
}


# One setting's grid, checked: numbers (non-negative; positive for
# pseudocounts) or names (zero replacements matched to their ids), not
# repeated, with every value equal to the base run's as NA, once.
da_sens_grid <- function (v, nm, type, base) {

  if (type == 'number') {
    x   <- suppressWarnings(as.double(v))
    fin <- x[!is.na(x)]
    if (!(is.numeric(v) || all(is.na(v))) || any(!is.finite(fin)) || any(fin < 0))
      stop_input(
        '`', nm, '` must be TRUE or a vector of ',
        if (nm == 'pseudocount') 'positive' else 'non-negative', ' numbers.', arg = nm )
    if (is.numeric(base)) x[!is.na(x) & x == base] <- NA
    if (nm == 'pseudocount' && any(x[!is.na(x)] == 0))
      stop_input('`pseudocount` must be TRUE or a vector of positive numbers.', arg = nm)
  }
  else {
    if (!(is.character(v) || all(is.na(v))))
      stop_input(  # nocov start: is_grid() takes only names, or NAs, as a grid of names
        '`', nm, '` must be TRUE or a vector of ',
        if (nm == 'zeros') 'the names of zero replacement methods (list_zero_replacements())'
        else 'names', '.', arg = nm )  # nocov end
    x  <- as.character(v)
    ok <- !is.na(x)
    if (nm == 'zeros')
      x[ok] <- vapply(x[ok], function (z) match_zero_replacement(z)$id, '', USE.NAMES = FALSE)
    if (is.character(base)) x[ok & tolower(x) == tolower(base)] <- NA
  }

  if (anyDuplicated(x[!is.na(x)]))
    stop_input('`', nm, '` must not repeat a value.', arg = nm)
  x[!(is.na(x) & duplicated(is.na(x)))]
}


# Why the pseudocount runs would all be the same, or NULL: a `norm`
# without logs (the base run's, and with `crossed` every norm varied), or
# linda()'s imputed zeros.
da_sens_pc_noop <- function (method, args, grids, crossed) {

  id <- method$id

  if ('norm' %in% method$params) {
    norms <- c(
      if ('norm' %in% names(args)) args$norm else eval(formals(method$func)$norm),
      if (crossed) grids$norm[!is.na(grids$norm)] )
    for (norm in norms) {
      if (!is.character(norm) || length(norm) != 1L) next  # nocov: every method's default norm is one name
      norm <- tryCatch(match.arg(tolower(norm), NORM_NAMES), error = function (e) NULL)
      if (!is.null(norm) && !norm %in% c('clr', 'log'))
        return (paste0(
          'with `norm = "', norm, '"`, `', id, '` adds no pseudocount, so ',
          'every run would be the same. Use `norm = "clr"` or `"log"`.' ))
    }
  }

  # linda() with imputed zeros adds no pseudocount either.
  if ('zero_handling' %in% method$params && 'zero_handling' %in% names(args)) {
    zh <- args$zero_handling
    if (is.character(zh) && length(zh) == 1L && !is.na(zh) &&
        nzchar(zh) && startsWith('imputation', tolower(zh)))
      return (paste0(
        'with `zero_handling = "imputation"`, `', id, '` adds no ',
        'pseudocount, so every run would be the same. Use ',
        '`zero_handling = "pseudocount"`.' ))
  }

  NULL
}


# The runs: a data frame of `run` (0 = base), `parameter`, a column per
# setting (`NA`: the base run's) and `setting`, the run in words. One
# setting at a time, or (`crossed`) every combination, with the
# pseudocounts and the zero replacements one factor (alternatives); a
# grid's NA (the base run's value) is a level of its factor.
da_sens_runs <- function (grids, crossed) {

  sets <- names(grids)

  # Each factor's levels: partial runs (named lists; list() is the base).
  level <- function (s) lapply(grids[[s]], function (v) if (is.na(v)) list() else stats::setNames(list(v), s))
  rows <- list(list())

  if (!crossed) {
    for (s in sets) rows <- c(rows, Filter(length, level(s)))
  }
  else {
    factors <- list()
    for (s in sets) {
      if (s == 'zeros' && 'pseudocount' %in% sets) next
      lv <- level(s)
      if (s == 'pseudocount' && 'zeros' %in% sets) {
        lv <- c(lv, level('zeros'))
        lv <- lv[!(lengths(lv) == 0L & duplicated(lengths(lv) == 0L))]
      }
      factors <- c(factors, list(lv))
    }
    combos <- list(list())
    for (f in factors)
      combos <- unlist(lapply(combos, function (cb) lapply(f, function (l) c(cb, l))), recursive = FALSE)
    rows <- c(rows, Filter(length, combos))
  }

  runs <- data.frame(run = seq_along(rows) - 1L, parameter = '', stringsAsFactors = FALSE)
  for (s in sets) {
    col <- if (is.numeric(grids[[s]])) NA_real_ else NA_character_
    col <- rep(col, length(rows))
    for (i in seq_along(rows)) if (!is.null(rows[[i]][[s]])) col[[i]] <- rows[[i]][[s]]
    runs[[s]] <- col
  }

  given <- vapply(sets, function (s) !is.na(runs[[s]]), logical(length(rows)))
  given <- matrix(given, nrow = length(rows))
  n_set <- rowSums(given)
  runs$parameter <- ifelse(
    n_set == 0L, 'base',
    ifelse(n_set == 1L, sets[max.col(given, 'first')], 'crossed') )
  runs$setting <- vapply(seq_along(rows), function (i) {
    s <- vapply(sets[given[i, ]], function (p) paste(p, '=', as.character(runs[[p]][[i]])), '')
    if (length(s)) paste(s, collapse = ', ') else 'base'
  }, '')

  runs[, c('run', 'parameter', sets, 'setting')]
}


# The per-feature [x covariate] summary of a da_sensitivity() table. `tested`,
# of each of its rows: whether the run tested it (radEmu's `score_tests`). What
# no run tested has no decisions to compare: `passed` is NA.
da_sens_summary <- function (x, tested) {

  key <- paste(x$feature, x$covariate, sep = '\r')
  lev <- unique(key)
  grp <- factor(key, lev)
  first <- match(lev, key)

  rej    <- x$reject %in% TRUE
  n_runs <- tabulate(grp, length(lev))
  n_rej  <- tabulate(grp[rej], length(lev))
  passed <- n_rej == 0L | n_rej == n_runs
  passed[tabulate(grp[tested], length(lev)) == 0L] <- NA

  base_rej <- rep(FALSE, length(lev))
  b <- x$run == 0L
  base_rej[match(key[b], lev)] <- rej[b]

  sgn <- split(x$effect, grp)
  sign_stable <- vapply(sgn, function (e) {
    e <- e[is.finite(e)]
    if (length(e)) length(unique(sign(e))) == 1L else NA
  }, NA, USE.NAMES = FALSE)

  data.frame(
    feature     = x$feature[first],
    covariate   = x$covariate[first],
    n_runs      = n_runs,
    n_reject    = n_rej,
    prop_reject = n_rej / n_runs,
    passed      = passed,
    robust      = passed & base_rej,
    sign_stable = sign_stable,
    stringsAsFactors = FALSE )
}


# A model method's covariate of interest: the first design column of the
# term the `term` attribute names, else the first column that isn't the
# intercept.
da_term_covariate <- function (fit) {
  covs <- unique(as.character(fit$covariate))
  g    <- attr(fit, 'term', exact = TRUE)
  des  <- attr(fit, 'design', exact = TRUE)
  asg  <- attr(des, 'assign')
  term <- attr(des, 'term.labels')
  fml  <- attr(fit, 'formula', exact = TRUE)
  if (is.null(term) && !is.null(fml)) term <- attr(stats::terms(fml), 'term.labels')
  term <- label_name(term)
  if (is.character(g) && length(g) == 1L && !is.null(asg) && g %in% term) {
    hit <- colnames(des)[asg == match(g, term)]
    hit <- hit[hit %in% covs]
    if (length(hit)) return (hit[[1L]])
  }
  rest <- setdiff(covs, '(Intercept)')
  if (length(rest)) rest[[1L]] else covs[[1L]]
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
    n_features = 30, ...) {

  type <- match.arg(type)
  n    <- plot_count(n_features, 'n_features')
  if (n < 1)
    stop_input('`n_features` must be at least 1.', arg = 'n_features')

  runs <- attr(x, 'runs', exact = TRUE)
  summ <- attr(x, 'summary', exact = TRUE)
  if (is.null(runs) || is.null(summ))
    stop_input('`x` has lost its `runs` or `summary` attribute.', arg = 'x')

  # The covariate (model methods): by default the term of interest's, or
  # if only others were tested (radEmu's `score_tests`), the first of those.
  covs   <- unique(x$covariate)
  tested <- intersect(covs, summ$covariate[!is.na(summ$passed)])
  if (all(is.na(covs))) {
    covariate <- NA_character_
  }
  else {
    if (is.null(covariate)) {
      covariate <- attr(x, 'covariate', exact = TRUE)
      if (is.null(covariate)) covariate <- covs[[1L]]
      if (length(tested) && !covariate %in% tested) covariate <- tested[[1L]]
    }
    if (!is.character(covariate) || length(covariate) != 1 || !covariate %in% covs)
      stop_input('`covariate` must be one of ', name_list(covs), '.', arg = 'covariate')
  }
  if (type == 'heatmap' && !is.na(covariate) && !covariate %in% tested)
    stop_input(
      '`covariate` "', covariate, '" was not tested, so no run has a decision to show',
      if (length(tested)) paste0('; `score_tests` asked for ', name_list(tested), ' only'), '. To test it, run ',
      '`da_sensitivity()` with "', covariate, '" in `score_tests`, or without `score_tests`. ',
      'Its estimates alone are in the curves.', arg = 'covariate' )
  in_cov <- function (v) if (is.na(covariate)) is.na(v) else v %in% covariate
  d    <- data.frame(unclass(x)[c('feature', 'run', 'effect', 'reject')], stringsAsFactors = FALSE)
  d    <- d[in_cov(x$covariate), , drop = FALSE]
  summ <- summ[in_cov(summ$covariate), , drop = FALSE]

  info <- list(
    alpha       = attr(x, 'alpha',       exact = TRUE),
    effect_name = attr(x, 'effect_name', exact = TRUE),
    log_base    = attr(x, 'log_base',    exact = TRUE),
    method      = attr(x, 'method',      exact = TRUE) )
  if (is.null(info$effect_name)) info$effect_name <- NA_character_

  args <- list(...)
  main <- da_sens_plot_title(x)

  if (type == 'heatmap') da_sens_plot_tiles(d, runs, summ, covariate, parameter, n, args, main, info)
  else                   da_sens_plot_traces(d, runs, attr(x, 'settings', exact = TRUE), summ, covariate, parameter, n, args, main, info)

  invisible(x)
}


# "Sensitivity of ANCOM-BC2": the method's display name from DA_TESTS.
da_sens_plot_title <- function (x) {
  plot_title(x, paste('Sensitivity of', da_method_name(attr(x, 'method', exact = TRUE))))
}


# Each feature's effect in the base run, by the summary's rows.
da_sens_base_effect <- function (x, summ) {
  b <- x[x$run == 0L, , drop = FALSE]
  b$effect[match(summ$feature, b$feature)]
}


da_sens_plot_tiles <- function (x, runs, summ, covariate, parameter, n, args, main, info) {

  varied <- setdiff(names(runs), c('run', 'parameter', 'setting'))
  if (!is.null(parameter)) {
    if (!is.character(parameter) || length(parameter) != 1 || !parameter %in% varied)
      stop_input('`parameter` must be one of ', name_list(varied), '.', arg = 'parameter')
    runs <- runs[runs$parameter == 'base' | !is.na(runs[[parameter]]), , drop = FALSE]
  }

  # (Features that `score_tests` left out have no decisions.)
  some <- anyNA(summ$passed)
  summ <- summ[!is.na(summ$passed), , drop = FALSE]

  # Features rejected in any run: most often first, then by base effect.
  eff0 <- da_sens_base_effect(x, summ)
  ord  <- order(-summ$prop_reject, -abs(eff0), seq_len(nrow(summ)), na.last = TRUE)
  ord  <- ord[summ$n_reject[ord] > 0L]
  none <- !length(ord)
  if (none) ord <- order(-abs(eff0), seq_len(nrow(summ)), na.last = TRUE)
  keep <- utils::head(ord, n)
  feats <- summ$feature[keep]

  # Cell codes: 1 rejected, negative; 2 not rejected; 3 rejected, positive;
  # 4 rejected, no effect; NA no result.
  m <- matrix(NA_integer_, length(feats), nrow(runs))
  i <- x$feature %in% feats & x$run %in% runs$run
  e <- x$effect[i]
  code <- ifelse(
    !(x$reject[i] %in% TRUE), 2L,
    ifelse(is.finite(e) & e < 0, 1L, ifelse(is.finite(e) & e > 0, 3L, 4L)) )
  m[cbind(match(x$feature[i], feats), match(x$run[i], runs$run))] <- code

  pal  <- grDevices::hcl.colors(11, 'Blue-Red 3')
  cols <- c(pal[[1L]], 'grey90', pal[[11L]], 'grey35')

  # Column labels: the setting's value (the full setting for crossed runs).
  labs <- vapply(seq_len(nrow(runs)), function (i) {
    p <- runs$parameter[[i]]
    if (p %in% c('base', 'crossed')) runs$setting[[i]] else as.character(runs[[p]][[i]])
  }, '')

  # The subtitle counts the features that make the same decision in every
  # run; the caption explains the colours and says what is left out.
  n_feat <- nrow(summ)
  n_pass <- sum(summ$passed & summ$n_reject > 0L)
  n_any  <- sum(summ$n_reject > 0L)
  alpha  <- info$alpha
  sub <- if (none) paste0('No ', if (some) 'tested ', 'feature rejected in any run')
         else sprintf('%d of the %d rejected in any run: the same decision in every run', n_pass, n_any)
  key <- sprintf(
    '%s; bold: the same decision in every run%s%s',
    if (is.na(info$effect_name)) 'Dark: rejected'
    else 'Red / blue: rejected, positive / negative effect',
    if (!is.na(covariate)) sprintf('; covariate %s', covariate) else '',
    if (!none && length(keep) < n_any) sprintf('; top %d of %d shown', length(keep), n_any) else '' )
  if (!is.null(alpha) && !is.na(info$effect_name))
    key <- sprintf('%s; alpha = %s', key, plot_num(alpha))

  # Room for the names on the left, the labels below (as dotchart() makes
  # it) and the caption under them, and the titles over the settings'
  # names: drawn here, as plot_do() would put them where those labels go.
  opar <- graphics::par('mai', 'mar')
  on.exit(graphics::par(opar))
  csi   <- graphics::par('csi')
  lu    <- csi * graphics::par('mex')
  linch <- max(graphics::strwidth(feats, 'inch', cex = 0.8, font = 2), 0, na.rm = TRUE)
  binch <- max(graphics::strwidth(labs,  'inch', cex = 0.8), 0, na.rm = TRUE)
  mai   <- graphics::par('mai')
  mai[2L] <- max(mai[2L], linch + 0.3)
  ann   <- !isFALSE(args[['ann']])
  tw    <- plot_title_w(mai[2L])
  tm    <- plot_text_par(args, 'main')
  ts    <- plot_text_par(args, 'sub')
  hmain <- plot_arg(args, 'main', main)
  hsub  <- plot_arg(args, 'sub', sub)
  hmain <- if (ann && plot_has_text(hmain)) plot_fit_text(hmain, tw, tm$cex, tm$font)
  hsub  <- if (ann && plot_has_text(hsub))  plot_fit_text(hsub, tw, ts$cex, ts$font)
  cap   <- plot_caption_text(plot_arg(args, 'caption', key), tw, args)
  args  <- plot_drop(args, c('main', 'sub', 'caption'))
  mai[1L] <- max(mai[1L], binch + 1.2 * csi + cap$height + 0.1, binch + 2.4 * csi)
  mai[3L] <- max(mai[3L], 1.2 * lu + plot_heads_h(hmain, hsub, tm, ts, lu) + 0.1, 3.2 * csi)
  graphics::par(mai = mai)

  rows <- rev(seq_along(feats))  # image() draws its first row at the bottom
  plot_do(
    graphics::image,
    c(list(seq_len(nrow(runs)), seq_along(feats), t(m[rows, , drop = FALSE])), args),
    list(
      col = cols, breaks = c(0.5, 1.5, 2.5, 3.5, 4.5),
      axes = FALSE, xlab = '', ylab = '' ))
  rg <- plot_region()
  plot_draw_heads(hmain, hsub, tm, ts, rg[[4L]] + 1.2 * lu)
  plot_draw_caption(cap$caption, cap$tc, rg[[3L]] - binch - 1.2 * csi)

  # Thin white lines between the cells.
  if (nrow(runs) > 1L)  graphics::abline(v = seq_len(nrow(runs) - 1L) + 0.5, col = 'white')
  if (length(feats) > 1L) graphics::abline(h = seq_len(length(feats) - 1L) + 0.5, col = 'white')

  plot_axis(1, at = seq_len(nrow(runs)), labels = labs, tick = FALSE, las = 2, cex.axis = 0.8)
  bold <- summ$passed[keep][rows] %in% TRUE
  at   <- seq_along(feats)
  if (any(bold))
    plot_axis(2, at = at[bold], labels = feats[rows][bold], tick = FALSE, las = 1, cex.axis = 0.8, font = 2)
  if (any(!bold))
    plot_axis(2, at = at[!bold], labels = feats[rows][!bold], tick = FALSE, las = 1, cex.axis = 0.8)
  graphics::box()

  # The settings' groups, separated and named above.
  grp   <- runs$parameter
  edges <- which(grp[-1L] != grp[-length(grp)])
  if (length(edges)) graphics::abline(v = edges + 0.5, lwd = 1.5)
  starts <- c(1L, edges + 1L)
  ends   <- c(edges, length(grp))
  graphics::mtext(grp[starts], side = 3, line = 0.2, at = (starts + ends) / 2, cex = 0.8)

  invisible(n_feat)
}


da_sens_plot_traces <- function (x, runs, settings, summ, covariate, parameter, n, args, main, info) {

  eff_name <- info$effect_name
  if (is.null(eff_name) || is.na(eff_name))
    stop_input(
      'plot_curve() draws effect sizes, and `',
      info$method, '` gives none: use plot_heatmap().' )

  varied <- setdiff(names(runs), c('run', 'parameter', 'setting'))
  if (is.null(parameter)) {
    num <- varied[vapply(varied, function (p) is.numeric(runs[[p]]), logical(1))]
    parameter <- if (length(num)) num[[1L]] else varied[[1L]]
  }
  if (!is.character(parameter) || length(parameter) != 1 || !parameter %in% varied)
    stop_input('`parameter` must be one of ', name_list(varied), '.', arg = 'parameter')

  # The runs of this setting, with the other settings held at their values
  # in the first run that sets it; among them, those that keep the base
  # run's value of it (the base run itself, one at a time) are drawn at
  # that value, when it is known.
  numeric <- is.numeric(runs[[parameter]])
  others  <- setdiff(varied, parameter)
  key     <- rep('', nrow(runs))
  for (o in others) key <- paste(key, runs[[o]], sep = '\r')
  first   <- which(!is.na(runs[[parameter]]))[[1L]]
  base_v  <- settings[[parameter]]$base
  if (numeric && !is.numeric(base_v)) base_v <- NULL
  if (!is.null(base_v) && parameter == 'pseudocount' && base_v <= 0) base_v <- NULL
  set <- !is.na(runs[[parameter]])
  sel <- key == key[[first]] & (set | (!numeric || !is.null(base_v)))
  held <- NULL
  for (o in others)
    if (!is.na(runs[[o]][[first]])) held <- c(held, paste(o, '=', as.character(runs[[o]][[first]])))
  if (length(held)) held <- paste(held, collapse = ', ')

  r <- runs[sel, , drop = FALSE]
  if (numeric) {
    xv <- ifelse(is.na(r[[parameter]]), if (is.null(base_v)) NA_real_ else base_v, r[[parameter]])
    labs <- NULL
  }
  else {
    # Categories in the order given; the base run's where it was given,
    # else first.
    lv <- settings[[parameter]]$values
    if (is.null(lv)) lv <- unique(r[[parameter]][!is.na(r[[parameter]])])
    if (any(is.na(r[[parameter]])) && !anyNA(lv)) lv <- c(NA, lv)
    xv   <- match(r[[parameter]], lv)
    labs <- ifelse(is.na(lv), if (is.character(base_v)) base_v else 'base', lv)
  }
  o  <- order(xv)
  r  <- r[o, , drop = FALSE]
  xv <- xv[o]

  # Features rejected in the base run, else in any run, else all; the
  # largest base effects first.
  eff0 <- da_sens_base_effect(x, summ)
  base_rej <- vapply(summ$feature, function (f) any(x$reject[x$run == 0L & x$feature == f] %in% TRUE), NA)
  pick <- if (any(base_rej)) base_rej else if (any(summ$n_reject > 0L)) summ$n_reject > 0L else rep(TRUE, nrow(summ))
  ord  <- order(-abs(eff0), seq_len(nrow(summ)), na.last = TRUE)
  ord  <- ord[pick[ord]]
  keep <- utils::head(ord, n)
  feats <- summ$feature[keep]

  y   <- matrix(NA_real_, length(feats), nrow(r))
  rej <- matrix(FALSE,    length(feats), nrow(r))
  i   <- x$feature %in% feats & x$run %in% r$run
  ij  <- cbind(match(x$feature[i], feats), match(x$run[i], r$run))
  y[ij]   <- x$effect[i]
  rej[ij] <- x$reject[i] %in% TRUE

  lb    <- info$log_base
  units <- if (is.null(lb) || is.na(lb)) '' else if (isTRUE(all.equal(lb, exp(1)))) ' (natural log)'
           else sprintf(' (log%s)', plot_num(lb))
  ylab  <- sprintf('%s%s%s', eff_name, units, if (is.na(covariate)) '' else paste(',', covariate))
  xlab  <- switch(parameter,
    pseudocount = 'Pseudocount', zeros = 'Zero replacement', scale_sd = 'scale_sd (gamma)',
    norm = 'Normalization', parameter )
  cap   <- sprintf(
    '%s%s%s',
    if (all(is.na(summ$passed))) 'Not tested: estimates only' else 'Filled: rejected; bold: the same decision in every run',
    if (is.null(held)) '' else sprintf('; with %s', held),
    if (length(keep) < sum(pick)) sprintf('; top %d of %d shown', length(keep), sum(pick)) else '' )

  colr <- plot_palette(max(length(feats), 1L))
  yr   <- range(c(0, y[is.finite(y)]))

  # Room for the names on the right.
  opar  <- graphics::par('mai', 'mar')
  on.exit(graphics::par(opar))
  rinch <- max(graphics::strwidth(feats, 'inch', cex = 0.7, font = 2), 0, na.rm = TRUE)
  mai   <- graphics::par('mai')
  mai[4L] <- max(mai[4L], rinch + 0.2)
  graphics::par(mai = mai)

  plot_do(
    graphics::plot, c(list(if (numeric) range(xv) else c(1, length(labs)), yr), args),
    list(
      type = 'n', xlab = xlab, ylab = ylab, main = main, caption = cap,
      log  = if (parameter == 'pseudocount') 'x' else '',
      xaxt = if (numeric) 's' else 'n' ))
  if (!numeric) plot_axis(1, at = seq_along(labs), labels = labs)
  graphics::abline(h = 0, lty = 3)

  bold <- summ$passed[keep] %in% TRUE
  for (k in seq_along(feats)) {
    graphics::lines(xv, y[k, ], col = colr[[k]])
    graphics::points(xv, y[k, ], col = colr[[k]], pch = ifelse(rej[k, ], 19, 1))
  }
  last <- y[, ncol(y)]
  ok   <- is.finite(last)
  if (any(ok))
    graphics::text(
      if (graphics::par('xlog')) 10^graphics::par('usr')[[2L]] else graphics::par('usr')[[2L]],
      last[ok], feats[ok], pos = 4, xpd = TRUE,
      cex = 0.7, col = colr[ok], font = ifelse(bold[ok], 2, 1) )

  invisible()
}

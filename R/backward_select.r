# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Backward Elimination of Model Terms
#'
#' Simplifies the linear or linear mixed model of [alpha_lm()] one term at a
#' time, as `lmerTest::step()`: first the random term, by a likelihood ratio
#' test, then the fixed terms, dropping the least significant (or the one
#' whose removal lowers the AIC or BIC most) while it is not significant,
#' never a term inside an interaction that stays. Each column of `x` (each
#' metric) is selected separately. **Read "Why not to trust the final
#' model" below before using it.**
#'
#' @param x  The alpha diversity values, as [alpha_lm()]'s: a numeric vector
#'        with one value per sample, or a matrix or data frame with a row
#'        per sample and a column per metric. Samples are matched to `data`
#'        by name when both have names, else by position. Each metric gets a
#'        selection of its own, on its samples with a finite value.
#'
#' @param formula  The full model, a one-sided formula over the columns of
#'        `data` (or the same as a string), as [alpha_lm()]'s: terms,
#'        interactions (`~ diet * age`), natural splines
#'        (`splines::ns(day, 3)`), and at most one random term: a random
#'        intercept such as `(1 | subject)`, or random slopes such as `(day
#'        | subject)` or `(day || subject)`.
#'
#' @param data  A data frame of sample metadata, with a row per sample,
#'        holding the variables of `formula`. Its rows are matched to the
#'        samples of `x` by name when both have names, else by position.
#'        Samples with a missing value (`NA`) in a variable of `formula` are
#'        left out, with a warning (see [mieco_missing]), before the first
#'        step: every model of a selection is fitted to the same samples.
#'
#' @param statistic  The tests of the fixed terms (with `criterion =
#'        'p_value'`), as [alpha_lm()]'s with `by = 'margin'`: `'f'` (the
#'        default), F-tests, as lmerTest's `drop1()` (Satterthwaite's
#'        degrees of freedom with a random intercept, Kenward and Roger's
#'        with random slopes) and `drop1(test = 'F')` of a linear model;
#'        `'lrt'`, likelihood ratio tests of maximum likelihood fits, as
#'        `drop1(test = 'Chisq')`; `'wald'`, Wald chi-square tests, as
#'        `car::Anova()`. Not with `criterion = 'aic'` or `'bic'`.
#'
#' @param criterion  How the fixed terms are eliminated. `'p_value'` (the
#'        default): the term with the largest p-value is dropped while that
#'        p-value is above `alpha`, as lmerTest's `step()`. `'aic'` or
#'        `'bic'`: the term whose removal lowers Akaike's or the Bayesian
#'        information criterion most is dropped while its removal does not
#'        raise it, as `stats::step()` and `MASS::stepAIC(direction =
#'        'backward')` (with `k = log(n)` for BIC), from maximum likelihood
#'        fits.
#'
#' @param alpha  The significance level of the fixed terms (lmerTest's
#'        `alpha.fixed`): a term is dropped when its p-value is above
#'        `alpha`, and kept when it is at most `alpha`. Only with `criterion
#'        = 'p_value'`. Default: `0.05`.
#'
#' @param alpha_random  The significance level of the random term
#'        (lmerTest's `alpha.random`): it is removed (random slopes: reduced
#'        to the random intercept, which is then tested in turn) when the
#'        likelihood ratio test's p-value is above `alpha_random`, whatever
#'        `criterion`. `NULL` keeps it (it is still tested), as lmerTest's
#'        `reduce.random = FALSE`. Default: `0.1`.
#'
#' @param keep  Fixed terms never to drop (lmerTest's `keep`), as they are
#'        written in `formula`'s terms, such as `c('age', 'diet:age')`. They
#'        are still tested, and their tests are in the final rows. Default:
#'        `NULL`.
#'
#' @param reml  `TRUE` (the default) to fit mixed models by REML, `FALSE` by
#'        maximum likelihood, as [alpha_lm()]'s `reml` (and its default). The F- and
#'        Wald tests are those of the fit, and the random term's likelihood
#'        ratio test is by the fit's criterion; likelihood ratio tests of
#'        fixed terms, AIC and BIC always compare maximum likelihood fits (a
#'        REML fit is refitted, as lme4's `drop1()` and `anova()` do). No
#'        effect on linear models.
#'
#' @param cpus  How many threads to use. Results are identical for any
#'        number. Default: all available CPU cores ([n_cpus()]).
#'
#' @return A mieco result (see [mieco]) of kind `backward_select`: a data
#'   frame with a row per test made, metric by metric, in the order made,
#'   and columns:
#'
#'   * `metric`: The column of `x`.
#'   * `step`: The round of tests: each term dropped has a round of its
#'     own, the random term's rounds first; the rows of the last round (the
#'     terms that stayed) share its number.
#'   * `term`: The term tested: the random term (`"(1 | subject)"`, or
#'     `"day in (day | subject)"` for the slopes), or a fixed term.
#'   * `df`: Its degrees of freedom.
#'   * The test's columns, as [alpha_lm()]'s: `f` and `den_df` (`statistic
#'     = 'f'`), `chisq` (`'wald'`), `lrt` (twice the log-likelihood ratio:
#'     the random term's tests, and `'lrt'`, `'aic'` and `'bic'`'s); with
#'     `criterion = 'aic'`, `aic` (the AIC of the model without the term)
#'     and `delta_aic` (that, less the current model's AIC); with `'bic'`,
#'     `bic` and `delta_bic`. A column that doesn't apply to a row (such as
#'     `f` for the random term) is `NA`.
#'   * `p_value`: The test's p-value.
#'   * `dropped`: `TRUE` for the term dropped at that step, `FALSE` for the
#'     rows of the last round.
#'
#'   Attributes:
#'
#'   * `formula`: The full model.
#'   * `final_formula`: A list of the selected models' formulas, named by
#'     metric (the random term included, if it stayed; `~ 1` when every
#'     term was dropped).
#'   * `final`: A list of the selected models' [alpha_lm()] results with
#'     `by = 'onedf'` (t-tests of the coefficients; z-tests with `statistic
#'     = 'wald'`, or with random slopes fitted by maximum likelihood), named
#'     by metric. Their p-values are not valid tests (see below).
#'   * `stop`: Why each metric's selection stopped, named by metric: `'no
#'     term above alpha'`, `'no term lowers the criterion'`, `'no terms
#'     left'`, or `'only kept terms left'`.
#'   * `n_samples`: The samples each metric's selection used.
#'   * `criterion`, `statistic`, `alpha`, `alpha_random`, `keep`, `reml`:
#'     As given.
#'
#' @details
#'
#' **Why not to trust the final model.** Backward elimination is for
#' reproducing analyses that used it, or for exploring. Its results are
#' optimistic:
#'
#' * *The p-values of the final model are not valid tests.* They are
#'   computed as if the model had been chosen before seeing the data, so
#'   they are too small, and the intervals too narrow; terms survive
#'   elimination because their p-values happened to be small (Harrell
#'   2015). Stepwise selection on pure noise keeps "significant" terms far
#'   more often than the nominal 5% (Mundry & Nunn 2009).
#' * *The estimates are biased away from zero*, for the same reason: a term
#'   stays when its estimate happened to be large.
#' * *The selection is unstable*: a few samples more or less, another
#'   criterion, or another order of nearly tied terms can give another
#'   model.
#' * *p-value thresholds are not a model selection criterion*, and AIC
#'   chooses models for prediction, not for inference (Whittingham et al.
#'   2006; Burnham & Anderson 2002).
#'
#' Prefer a model chosen in advance, keeping every term of interest, and
#' test its terms with `alpha_lm(by = 'margin')`; or compare a few candidate
#' models, fitted by maximum likelihood, by the `aic` attribute of
#' [alpha_lm()].
#'
#' **The procedure** (for each metric):
#'
#' 1. *The random term.* `alpha_lm(by = 'random')`'s likelihood ratio test
#'    of the random term, as lmerTest's `ranova()`. If its p-value is above
#'    `alpha_random`, it is removed and the model is a linear model from
#'    then on; random slopes are reduced to the random intercept, which is
#'    then tested the same way. `(day || subject)` has a test for each of
#'    its parts, and the least significant goes first.
#' 2. *The fixed terms.* `alpha_lm(by = 'margin')`'s test of each term that
#'    can be dropped: those not contained in another term (`drop1()`'s
#'    scope), so that `diet:age` goes before `diet` and `age` can. With
#'    `criterion = 'p_value'`, the term with the largest p-value is dropped
#'    if it is above `alpha`; with `'aic'` or `'bic'`, the term whose
#'    removal gives the lowest criterion is dropped if that is no higher
#'    than the current model's. `keep` terms are tested but never dropped.
#'    This repeats until no term is dropped, or none is left.
#' 3. *The final model*, fitted as `alpha_lm(by = 'onedf')`.
#'
#' Ties (p-values, or changes in the criterion, equal to within a relative
#' \eqn{10^{-8}}) go to the term listed first in the formula's terms (in
#' the order [stats::terms()] gives them: main effects, then interactions),
#' as `which.max()` over `drop1()`'s rows would choose. A term whose test is `NaN` (a term of a linear model aliased with
#' others, which adds nothing) is dropped first. The AIC and BIC are
#' \eqn{-2 \log L + k p}, with \eqn{\log L} the maximum log-likelihood,
#' \eqn{p} the number of parameters, and \eqn{k} 2 or \eqn{\log n}, as
#' [stats::AIC()] and [stats::BIC()]. A tie with the current model (to
#' \eqn{10^{-7}}) drops the term.
#'
#' **Differences from lmerTest's step()**
#'
#' * The result is the table of the tests made, in order, with `step`
#'   counting both parts; lmerTest has a table for each part, numbering
#'   the terms eliminated and giving 0 to those kept. `final_formula`
#'   keeps the terms in the formula's order, where lmerTest puts the random
#'   term before the interactions.
#' * With random slopes, the F-tests use Kenward and Roger's degrees of
#'   freedom, as `step(ddf = 'Kenward-Roger')` (lmerTest's default is
#'   Satterthwaite's), so they need a REML fit (`reml = TRUE`) unless the
#'   slopes are dropped first.
#' * One random term (lmerTest takes several). `(day || subject)` whose
#'   random intercept is less significant than its slope would leave `(0 +
#'   day | subject)`, which [alpha_lm()] doesn't fit: an error.
#' * Samples with missing values in any variable of `formula` are left out
#'   before the first step.
#' * Likelihood ratio and Wald tests of the fixed terms, and AIC and BIC,
#'   are added; with them, the random term is still tested by its
#'   likelihood ratio at `alpha_random`.
#' * Several metrics at once, each its own selection.
#'
#' Results are those of [alpha_lm()] at each step. On the test designs
#' (data-raw/expected/backward_select.r in the source), the same terms were
#' dropped in the same order as by lmerTest's `step()`, with F statistics,
#' degrees of freedom and p-values within about \eqn{10^{-7}} of lmerTest's
#' with a random intercept (its degrees of freedom come from numerical
#' derivatives) and \eqn{10^{-4}} with random slopes (lme4's fit), and
#' those of linear models within rounding of R's.
#'
#' **Same names in other packages.** `stats::step()`, `MASS::stepAIC()` and
#' `lmerTest::step()` do backward elimination; vegan's `ordistep()` and
#' mieco's [forward_select()] select the constraints of an ordination. None
#' of them is named `backward_select()`.
#'
#' **Computation.** Each step is one call of [alpha_lm()], which fits the
#' models in C; results are identical for any number of `cpus`.
#'
#' @references
#' `r mieco_refs('burnham2002', 'harrell2015', 'kuznetsova2017', 'mundry2009', 'whittingham2006')`
#'
#' @seealso [alpha_lm()], [forward_select()] for the constraints of an
#'   ordination.
#'
#' @export
#' @examples
#'     # Shannon diversity of 12 subjects, each sampled 5 times.
#'     set.seed(1)
#'     meta <- data.frame(
#'       subject = rep(paste0('P', 1:12), each = 5),
#'       diet    = rep(c('A', 'B', 'C'), 20),
#'       age     = rep(round(runif(12, 20, 60)), each = 5),
#'       bmi     = rnorm(60, 25, 3) )
#'     shannon <- 3 + 0.4 * (meta$diet == 'B') + rnorm(12)[rep(1:12, each = 5)] / 2 + rnorm(60) / 3
#'
#'     # Fitted by maximum likelihood, as lmerTest::step() of an
#'     # lmer(REML = FALSE) fit.
#'     res <- backward_select(shannon, ~ diet * age + bmi + (1 | subject), meta)
#'     res
#'     attr(res, 'final_formula')
#'
#'     # Never drop age; eliminate by AIC instead.
#'     backward_select(shannon, ~ diet * age + bmi + (1 | subject), meta, keep = 'age')
#'     backward_select(shannon, ~ diet * age + bmi + (1 | subject), meta, criterion = 'aic')
#'
backward_select <- function (
    x, formula, data, statistic = c('f', 'lrt', 'wald'),
    criterion = c('p_value', 'aic', 'bic'), alpha = 0.05, alpha_random = 0.1,
    keep = NULL, reml = TRUE, cpus = n_cpus() ) {
  mieco_begin('backward_select')

  validate_cpus()
  stat_given <- !missing(statistic)
  statistic  <- lm_statistic(statistic)
  criterion  <- bsel_criterion(criterion)
  reml       <- alpha_flag(reml, 'reml')

  if (criterion != 'p_value' && stat_given)
    stop_input(
      "`statistic` chooses the tests of `criterion = 'p_value'`; with '",
      criterion, "', terms are eliminated by the ", toupper(criterion),
      " of maximum likelihood fits, without tests.", arg = 'statistic' )
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha > 1)
    stop_input('`alpha` must be a number greater than 0 and at most 1.', arg = 'alpha')
  if (!is.null(alpha_random) && (
      !is.numeric(alpha_random) || length(alpha_random) != 1L || is.na(alpha_random) ||
      alpha_random <= 0 || alpha_random > 1 ))
    stop_input('`alpha_random` must be a number greater than 0 and at most 1, or NULL.', arg = 'alpha_random')
  if (!is.null(keep) && (!is.character(keep) || anyNA(keep) || !length(keep)))
    stop_input('`keep` must be the names of terms of `formula`, or NULL.', arg = 'keep')

  if (missing(formula) || is.null(formula))
    stop_input('`formula` is required: the full model, such as `~ diet + age + (1 | subject)`.', arg = 'formula')
  if (missing(data) || is.null(data))
    stop_input('`data` is required: a data.frame of the variables of `formula`.', arg = 'data')
  formula <- bsel_formula(formula, data_cols(data))


  #--------------------------------------------------------
  # The samples: `data` aligned with `x`; samples with NA in
  # a variable of the full model left out, once.
  #--------------------------------------------------------
  xname <- alpha_label(substitute(x))
  na_rule(environment(), 'x', 'formula')
  vals    <- alpha_values(x, xname)
  Y       <- vals$X
  n       <- nrow(Y)
  metrics <- vals$metrics
  samples <- vals$samples

  data <- alpha_data(data)
  dn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
  idx  <- match_rows(samples, n, dn, nrow(data), ref = '`x`')
  al   <- data[idx, , drop = FALSE]
  if (is.null(samples)) samples <- as.character(seq_len(n))
  rownames(al) <- samples
  rownames(Y)  <- samples
  alpha_missing_warning(Y, metrics)


  #--------------------------------------------------------
  # The model's parts: fixed terms, intercept, random term.
  #--------------------------------------------------------
  rnd    <- formula_random(formula, slopes = TRUE)
  tt     <- stats::terms(rnd$fixed)
  labels <- attr(tt, 'term.labels')
  int    <- attr(tt, 'intercept') == 1L
  rterm  <- if (!is.null(rnd$random)) {
    if (is.null(rnd$term)) call('(', call('|', 1, as.name(rnd$random))) else rnd$term
  }
  if (!length(labels) && is.null(rterm))
    stop_input('`formula` has no terms to select from.', arg = 'formula')

  if (!is.null(keep)) {
    miss <- keep[!bsel_label(keep) %in% bsel_label(labels)]
    if (length(miss))
      stop_input(
        '`keep` must name fixed terms of `formula` (', paste(labels, collapse = ', '),
        '); not ', name_list(miss), '.', arg = 'keep' )
  }

  fixed_stat <- if (criterion == 'p_value') statistic else 'lrt'
  env        <- environment(formula)


  #--------------------------------------------------------
  # Each metric's selection.
  #--------------------------------------------------------
  select_one <- function (j) {

    ok <- !is.na(Y[, j])
    yj <- Y[ok, j, drop = FALSE]
    colnames(yj) <- metrics[[j]]
    dj <- al[ok, , drop = FALSE]
    nj <- nrow(yj)

    fit <- function (labs, rt, by, st)
      alpha_lm(yj, bsel_make(labs, rt, int, env), data = dj, by = by,
               statistic = st, reml = reml, cpus = cpus)

    rows <- list()
    step <- 0L
    add  <- function (tab, dropped)
      rows[[length(rows) + 1L]] <<- bsel_rows(tab, metrics[[j]], step, dropped)


    # The random term: tested, and removed or reduced while not
    # significant at alpha_random.
    rt <- rterm
    while (!is.null(rt)) {
      step <- step + 1L
      tab  <- as.data.frame(fit(labels, rt, 'random', 'lrt'))
      tab  <- tab[tab$term != '<none>', , drop = FALSE]
      w    <- bsel_worst(tab$p_value)
      if (is.null(alpha_random) || !(is.na(tab$p_value[w]) || tab$p_value[w] > alpha_random)) {
        add(tab, FALSE)
        break
      }
      add(tab[w, , drop = FALSE], TRUE)
      rt <- bsel_reduce(rt, tab$term[w])
    }

    slopes <- !is.null(rt) && !bsel_intercept_only(rt)
    if (slopes && !reml && fixed_stat == 'f' && length(labels))
      stop_input(
        "The random slopes stayed, and with random slopes the F-tests use ",
        "Kenward & Roger's degrees of freedom, which need a REML fit: use ",
        "`reml = TRUE`, or `statistic = 'lrt'` or 'wald', or `criterion = ",
        "'aic'` or 'bic'.", arg = 'reml' )


    # The fixed terms.
    labs   <- labels
    reason <- 'no terms left'
    while (length(labs)) {
      step <- step + 1L
      tab  <- as.data.frame(fit(labs, rt, 'margin', fixed_stat))
      none <- tab[tab$term == '<none>', , drop = FALSE]
      tab  <- tab[tab$term != '<none>', , drop = FALSE]
      rownames(tab) <- NULL

      if (criterion != 'p_value') {
        k     <- if (criterion == 'aic') 2 else log(nj)
        crit0 <- -2 * none$log_lik + k * none$n_params
        tab$crit  <- -2 * tab$log_lik + k * tab$n_params
        tab$delta <- tab$crit - crit0
      }

      cand <- which(!bsel_label(tab$term) %in% bsel_label(keep))
      if (!length(cand)) {
        reason <- 'only kept terms left'
        add(tab, FALSE)
        break
      }

      if (criterion == 'p_value') {
        w    <- cand[bsel_worst(tab$p_value[cand])]
        drop <- is.na(tab$p_value[w]) || tab$p_value[w] > alpha
        if (!drop) reason <- 'no term above alpha'
      }
      else {
        d    <- tab$delta[cand]
        d[is.na(d)] <- -Inf
        w    <- cand[bsel_worst(-d, scale = max(1, abs(crit0)))]
        drop <- !(tab$delta[w] > 1e-7)
        if (is.na(drop)) drop <- TRUE
        if (!drop) reason <- 'no term lowers the criterion'
      }

      if (!drop) {
        add(tab, FALSE)
        break
      }
      add(tab[w, , drop = FALSE], TRUE)
      labs <- labs[bsel_label(labs) != bsel_label(tab$term[w])]
    }


    # The final model.
    final_stat <- if (statistic == 'wald' || (slopes && !reml)) 'wald' else 'f'
    list(
      rows    = rows,
      formula = bsel_make(labs, rt, int, env),
      final   = fit(labs, rt, 'onedf', final_stat),
      stop    = reason,
      n       = nj )
  }

  res <- lapply(seq_along(metrics), select_one)


  #--------------------------------------------------------
  # The table: the columns this call's tests have.
  #--------------------------------------------------------
  out <- do.call(rbind, unlist(lapply(res, `[[`, 'rows'), recursive = FALSE))
  rownames(out) <- NULL
  cols <- c(
    'metric', 'step', 'term', 'df',
    if (criterion == 'p_value' && statistic == 'f') c('f', 'den_df'),
    if (criterion == 'p_value' && statistic == 'wald') 'chisq',
    if (!is.null(rterm) || criterion != 'p_value' || statistic == 'lrt') 'lrt',
    if (criterion != 'p_value') c(criterion, paste0('delta_', criterion)),
    'p_value', 'dropped' )
  if (criterion != 'p_value') {
    names(out)[names(out) == 'crit']  <- criterion
    names(out)[names(out) == 'delta'] <- paste0('delta_', criterion)
  }
  out <- out[cols]

  nm <- function (v) stats::setNames(v, metrics)
  attr(out, 'formula')       <- formula
  attr(out, 'final_formula') <- nm(lapply(res, `[[`, 'formula'))
  attr(out, 'final')         <- nm(lapply(res, `[[`, 'final'))
  attr(out, 'stop')          <- nm(vapply(res, `[[`, '', 'stop'))
  attr(out, 'n_samples')     <- nm(vapply(res, `[[`, 0L, 'n'))
  attr(out, 'criterion')     <- criterion
  attr(out, 'statistic')     <- if (criterion == 'p_value') statistic
  attr(out, 'alpha')         <- if (criterion == 'p_value') alpha
  attr(out, 'alpha_random')  <- if (!is.null(rterm)) alpha_random
  attr(out, 'keep')          <- keep
  attr(out, 'reml')          <- if (!is.null(rterm)) reml

  names <- METRICS$name[match(metrics, METRICS$id)]
  names[is.na(names)] <- metrics[is.na(names)]
  new_mieco(
    out, 'backward_select', base = 'data.frame',
    auto_title = title_of('Backward Elimination', paste(names, collapse = ', ')) )
}



#------------------------------------------------------------------------------
# Helpers.
#------------------------------------------------------------------------------

# `criterion`, checked: 'p_value' (the default), 'aic' or 'bic'.
bsel_criterion <- function (v) {
  if (is.character(v) && identical(v, c('p_value', 'aic', 'bic'))) return ('p_value')
  if (!is.character(v) || length(v) != 1L || is.na(v) || !v %in% c('p_value', 'aic', 'bic'))
    stop_input("`criterion` must be 'p_value', 'aic', or 'bic'.", arg = 'criterion')
  v
}


# `formula` as a one-sided formula (a string is parsed, as alpha_lm()'s;
# `cols`, the columns of `data`, for its error).
bsel_formula <- function (f, cols = NULL) {
  txt <- f
  if (is.character(f) && length(f) == 1L && !is.na(f)) {
    f <- formula_lang(f, cols)
    f <- if (!is.null(f)) tryCatch(eval(f, globalenv()), error = function (e) NULL)
  }
  if (!inherits(f, 'formula'))
    stop_input(
      '`formula` must be a formula, such as `~ diet + age + (1 | subject)`.',
      backtick_hint(txt, cols), arg = 'formula' )
  if (length(f) != 2L)
    stop_input('`formula` must be one-sided (`~ diet + age`): the values are `x`.', arg = 'formula')
  f
}


# Term labels compared: without backticks and spaces, an interaction's
# variables in sorted order (`b:a` is `a:b`).
bsel_label <- function (v) {
  if (!length(v)) return (character(0))
  v <- gsub('[` ]', '', v)
  vapply(strsplit(v, '(?<!:):(?!:)', perl = TRUE), function (p) paste(sort(p), collapse = ':'), '')
}


# The model of fixed terms `labs` (with or without the intercept) and the
# random term `rt` (a call, or NULL).
bsel_make <- function (labs, rt, int, env) {
  parts <- c(labs, if (!is.null(rt)) paste(deparse(rt, width.cutoff = 500L), collapse = ' '))
  if (!length(parts)) parts <- '1'
  else if (!length(labs)) parts <- c('1', parts)
  f <- stats::reformulate(parts, intercept = int)
  environment(f) <- env
  f
}


# The index of the largest of `p` (NaN the largest), ties within a relative
# 1e-8 (of `scale`, if given) going to the first.
bsel_worst <- function (p, scale = NULL) {
  q <- p
  q[is.na(q)] <- Inf
  top <- max(q)
  if (is.infinite(top)) return (which(q == top)[[1]])
  tol <- 1e-8 * (if (is.null(scale)) max(abs(top), .Machine$double.xmin) else scale)
  which(q >= top - tol)[[1]]
}


# Is the random term a random intercept, (1 | s)?
bsel_intercept_only <- function (rt) {
  inner <- rt[[2L]]
  identical(inner[[1L]], as.name('|')) && identical(inner[[2L]], 1)
}


# The random term after its test `label` was dropped: NULL (the random
# intercept removed), or (1 | s) (random slopes reduced).
bsel_reduce <- function (rt, label) {
  if (bsel_intercept_only(rt)) return (NULL)
  inner <- rt[[2L]]
  id    <- inner[[3L]]
  if (startsWith(label, '(1 |'))
    stop_input(
      'The random intercept of `', paste(deparse(rt), collapse = ' '), '` is less ',
      'significant than its slopes, so backward elimination would remove it and ',
      'leave the slopes alone, `(0 + ...)`, which alpha_lm() does not fit. Use ',
      '`(', paste(deparse(inner[[2L]]), collapse = ' '), ' | ', as.character(id),
      ')` (correlated), or `alpha_random = NULL` to keep the random term.',
      arg = 'formula' )
  call('(', call('|', 1, id))
}


# A round of tests (alpha_lm()'s table, rows `tab`) as the result's rows:
# every column any test has, NA where it doesn't apply.
bsel_rows <- function (tab, metric, step, dropped) {
  col <- function (nm, type = NA_real_)
    if (!is.null(tab[[nm]])) tab[[nm]] else rep(type, nrow(tab))
  data.frame(
    metric  = rep(metric, nrow(tab)),
    step    = rep(as.integer(step), nrow(tab)),
    term    = tab$term,
    df      = as.integer(tab$df),
    f       = col('f'),
    den_df  = col('den_df'),
    chisq   = col('chisq'),
    lrt     = col('lrt'),
    crit    = col('crit'),
    delta   = col('delta'),
    p_value = tab$p_value,
    dropped = rep(dropped, nrow(tab)),
    stringsAsFactors = FALSE )
}



print_mieco_backward_select <- function (x, digits = 4L, ...) {

  crit  <- attr(x, 'criterion')
  stat  <- attr(x, 'statistic')
  how   <- if (crit == 'p_value')
    sprintf('%s, dropped while p > %s', switch(stat, f = 'F-tests', lrt = 'likelihood ratio tests', wald = 'Wald chi-square tests'),
            format(attr(x, 'alpha')))
  else sprintf('%s of maximum likelihood fits, dropped while it does not rise', toupper(crit))
  cat(sprintf('Backward elimination of model terms: %s\n', how))
  if (!is.null(attr(x, 'alpha_random')))
    cat(sprintf('Random term: likelihood ratio test (%s), removed while p > %s\n',
                if (isTRUE(attr(x, 'reml'))) 'REML' else 'ML', format(attr(x, 'alpha_random'))))
  else if (!is.null(attr(x, 'reml')))
    cat('Random term: kept (alpha_random = NULL)\n')
  if (length(attr(x, 'keep')))
    cat(sprintf('Never dropped: %s\n', paste(attr(x, 'keep'), collapse = ', ')))

  df  <- as.data.frame(unclass(x)[names(x)], stringsAsFactors = FALSE)
  ff  <- attr(x, 'final_formula')
  for (m in unique(df$metric)) {
    cat(sprintf('\n%s (%d samples)\n', m, attr(x, 'n_samples')[[m]]))
    d <- df[df$metric == m, setdiff(names(df), 'metric'), drop = FALSE]
    # Each number to `digits` significant digits on its own; blank where a
    # column doesn't apply to the row.
    for (j in names(d)) if (is.double(d[[j]]))
      d[[j]] <- ifelse(is.na(d[[j]]), '', formatC(d[[j]], digits = digits, format = 'g'))
    rownames(d) <- NULL
    print(d)
    cat(sprintf('Final model: %s\n', paste(deparse(ff[[m]], width.cutoff = 500L), collapse = ' ')))
  }
  cat('\nThe final models\' p-values ignore the selection: they are not valid tests (see ?backward_select).\n')

  invisible(x)
}

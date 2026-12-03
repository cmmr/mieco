# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' One Number per Subject
#'
#' For repeated measures: reduces each subject's samples to one number (the
#' mean, the slope over time, the area under the curve, or the change from
#' baseline), so that an ordinary test of one value per subject can follow,
#' such as [alpha_wilcoxon()] or [alpha_ttest()]. This is the "summary
#' measures" analysis of serial measurements (Matthews et al. 1990), the
#' safest repeated-measures analysis for small studies.
#'
#' @param x  The values: a numeric vector with one value per sample (such as
#'        from [alpha_div()]), or a matrix or data frame with a row per
#'        sample and a column per metric (such as
#'        `sapply(c('shannon', 'observed'), alpha_div, counts = counts)`).
#'        Samples are matched to `data`, `subjects` and `states` by name when
#'        both have names, else by position. Values that are not finite
#'        (`NA`, `NaN`, `Inf`) are missing: each subject's summary uses its
#'        other samples, with a warning.
#'
#' @param subjects  The subject of each sample: whatever was sampled
#'        repeatedly (a person, a mouse, a plot of soil, a bioreactor). One
#'        value per sample, or the name of a column of `data`.
#'
#' @param states  The time of each sample, as a number (days, weeks, or
#'        visit numbers): one value per sample, or the name of a column of
#'        `data`. Not needed for `measure = 'mean'`.
#'
#' @param data  A data frame of sample metadata, with a row per sample,
#'        holding `subjects` and `states` when they are column names. Its
#'        rows are matched to the samples of `x` by name when both have
#'        names, else by position. Its columns that have one value for
#'        every subject (such as each subject's group) are kept in the
#'        result. Default: `NULL`.
#'        Samples with a missing value (`NA`) in `subjects` or `states` are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param measure  The number each subject gets, from its own samples:
#'        * `'mean'` (the default): the average of its values.
#'        * `'slope'`: how fast its values rise (or fall, if negative) per
#'          unit of `states`: the slope of the least-squares straight line
#'          through them.
#'        * `'auc'`: the area under its curve (the values joined by straight
#'          lines in time order), divided by the time from its first sample
#'          to its last: the curve's average height. Dividing makes a
#'          subject followed for 21 days comparable with one followed for
#'          28; the plain area grows with the length of follow-up.
#'        * `'change'`: its value at its last time point minus its value at
#'          `baseline`.
#'
#' @param baseline  For `measure = 'change'`: the time point to measure
#'        change from, one of the values of `states`. `NULL` (the default)
#'        for each subject's own first time point. A subject with no sample
#'        at `baseline` gets `NA`.
#'
#' @return A data frame with a row per subject, its row names the subjects
#'   (in the order of their factor levels, or sorted). Its columns:
#'   * The subject: named as the column of `data` that `subjects` names,
#'     else `subject`.
#'   * Every other column of `data` that has a single value within each
#'     subject (such as its group, sex or treatment), except `states`'s.
#'   * `n_samples`: the number of the subject's samples.
#'   * One column per metric of `x` (named as `x`'s columns, or for a
#'     vector, its variable name): the subject's summary.
#'
#'   A subject that has too few values for `measure` gets `NA`, with a
#'   warning: `'slope'` and `'auc'` need two or more time points, and
#'   `'change'` a value at `baseline` and at a later time point. Attributes:
#'   `measure`, and `baseline` when given.
#'
#' @details
#' **Why one number per subject.** Samples from the same subject are alike:
#' a subject with high diversity on day 0 tends to have high diversity on
#' day 7 too. Tests that treat each sample as independent then see more
#' evidence than there is, and give p-values that are too small. Reducing
#' each subject to one number leaves values that really are independent,
#' one per subject, so an ordinary test (Wilcoxon's, the t-test) is
#' correct, whatever the number of samples per subject and however the
#' samples within a subject are related. A mixed model ([alpha_lm()] with
#' `(1 | subject)`) uses more of the data, but it relies on assumptions
#' about how each subject's samples vary, which few subjects can't check.
#'
#' **Choosing the measure.** Pick the one that answers the study's question,
#' before looking at the results: `'mean'` for "is diversity higher in one
#' group overall?", `'slope'` for "does it rise or fall faster?", `'auc'`
#' for the overall level when subjects were followed for different times
#' or sampled at different times, and `'change'` for "how much did it move
#' from before the treatment?". Trying several and reporting the smallest
#' p-value gives too many false positives.
#'
#' **Details of the measures.** Each uses the subject's samples with a
#' finite value. Several samples of a subject at one time point are averaged
#' first for `'auc'` and `'change'`; `'mean'` and `'slope'` use every
#' sample. `'slope'` is `coef(lm(value ~ state))[2]` of the subject's
#' samples. The area of `'auc'` is the trapezoidal rule over the subject's
#' time points.
#'
#' @references
#' Matthews, J. N. S., Altman, D. G., Campbell, M. J., & Royston, P. (1990).
#' Analysis of serial measurements in medical research. *BMJ*, 300,
#' 230-235. \doi{10.1136/bmj.300.6719.230}
#'
#' @seealso [alpha_wilcoxon()] and [alpha_ttest()] to compare the groups'
#'   summaries; [alpha_lm()] with `(1 | subject)` for a mixed model of the
#'   samples themselves; [first_differences()] for each subject's change
#'   between consecutive time points.
#'
#' @family longitudinal
#' @export
#' @examples
#'     # Ten subjects in two groups, each sampled on four to six days.
#'     set.seed(1)
#'     meta <- data.frame(
#'       subject = rep(sprintf('P%02d', 1:10), each = 6),
#'       group   = rep(c('ctrl', 'abx'), each = 30),
#'       day     = rep(c(0, 3, 7, 14, 21, 28), 10) )
#'     meta <- meta[-c(6, 17, 18, 40), ]
#'     rownames(meta) <- paste0('S', seq_len(nrow(meta)))
#'     dip  <- ifelse(meta$group == 'abx', -sin(pi * pmin(meta$day, 21) / 21), 0)
#'     adiv <- cbind(
#'       shannon  = 3 + dip + rnorm(nrow(meta)) / 4,
#'       observed = round(80 + 25 * dip + rnorm(nrow(meta), 0, 8)) )
#'     rownames(adiv) <- rownames(meta)
#'
#'     # Each subject's average diversity over its follow-up.
#'     s <- subject_summary(adiv, 'subject', 'day', meta, measure = 'auc')
#'     s
#'
#'     # Then a test with one value per subject.
#'     alpha_wilcoxon(s[colnames(adiv)], 'group', s)
#'
#'     # Change from day 0.
#'     subject_summary(adiv, 'subject', 'day', meta, measure = 'change', baseline = 0)
#'
subject_summary <- function (
    x, subjects, states = NULL, data = NULL, measure = 'mean', baseline = NULL ) {
  mieco_begin('subject_summary')

  xname   <- alpha_label(substitute(x))
  measure <- long_choice(measure, 'measure', c('mean', 'slope', 'auc', 'change'))
  if (missing(subjects)) subjects <- NULL
  if (!is.null(baseline) && measure != 'change')
    stop_input("`baseline` is for `measure = 'change'`.", arg = 'baseline')
  if (!is.null(baseline) && (!is.numeric(baseline) || length(baseline) != 1L || !is.finite(baseline)))
    stop_input('`baseline` must be one number: one of the values of `states`.', arg = 'baseline')

  na_rule(environment(), 'x', c('subjects', 'states'))
  vals    <- alpha_values(x, xname)
  X       <- vals$X
  n       <- nrow(X)
  metrics <- vals$metrics
  inp     <- c(long_data(data, vals$samples, n, '`x`'), list(labels = vals$samples, n = n, ref = '`x`'))

  sv <- long_var(subjects, 'subjects', inp)
  if (is.null(states)) {
    if (measure != 'mean')
      stop_input('`states` is required for `measure = \'', measure, '\'`: the time of each sample.', arg = 'states')
    st <- NULL
    tv <- list(col = NULL)
  }
  else {
    tv <- long_var(states, 'states', inp)
    st <- tv$val
    if (!is.numeric(st) || is.factor(st))
      stop_input('`states` must be numeric, such as days or visit numbers.', arg = 'states')
    if (!all(is.finite(st)))
      stop_input('`states` must be finite numbers.', arg = 'states')
    st <- as.double(st)
    if (!is.null(sv$col) && identical(sv$col, tv$col))
      stop_input('`subjects` and `states` must be different columns.', arg = 'subjects')
    if (!is.null(baseline) && !baseline %in% st)
      stop_input('`baseline` must be one of the values of `states`: ', format(baseline), ' is not.', arg = 'baseline')
  }

  lev   <- long_levels(sv$val)
  code  <- match(as.character(sv$val), lev)
  S     <- length(lev)
  first <- match(seq_len(S), code)


  #--------------------------------------------------------
  # Each subject's summary of each metric.
  #--------------------------------------------------------
  one <- function (y, t) {
    if (!length(y)) return (NA_real_)
    if (measure == 'mean') return (sum(y) / length(y))
    if (measure == 'slope') {
      if (length(unique(t)) < 2L) return (NA_real_)
      tc <- t - sum(t) / length(t)
      return (sum(tc * (y - sum(y) / length(y))) / sum(tc^2))
    }
    # Replicates at one time point averaged, in time order.
    tu <- sort(unique(t))
    v  <- vapply(tu, function (u) { w <- y[t == u]; sum(w) / length(w) }, numeric(1))
    if (measure == 'auc') {
      k <- length(tu)
      if (k < 2L) return (NA_real_)
      return (sum(diff(tu) * (v[-1L] + v[-k]) / 2) / (tu[[k]] - tu[[1L]]))
    }
    b <- if (is.null(baseline)) tu[[1L]] else baseline
    i <- match(b, tu)
    k <- length(tu)
    if (is.na(i) || i == k) return (NA_real_)
    v[[k]] - v[[i]]
  }

  res <- matrix(NA_real_, S, length(metrics))
  for (j in seq_along(metrics)) {
    y  <- X[, j]
    ok <- !is.nan(y)
    m  <- sum(!ok)
    if (m)
      warning(
        'Metric ', name_list(metrics[[j]]), ': ', m, ' sample', if (m > 1L) 's',
        ' with a missing or non-finite value (NA, NaN, or Inf) ',
        if (m > 1L) 'were' else 'was', " left out of ", if (m > 1L) 'their subjects\'' else 'its subject\'s',
        ' summary.', call. = FALSE )
    for (s in seq_len(S)) {
      i <- which(code == s & ok)
      res[s, j] <- one(y[i], if (!is.null(st)) st[i])
    }
    bad <- which(is.na(res[, j]))
    if (length(bad))
      warning(
        'Metric ', name_list(metrics[[j]]), ': ', length(bad), ' subject',
        if (length(bad) > 1L) 's have' else ' has', " too few values for `measure = '", measure, "'` (",
        switch(measure,
          mean   = 'no values',
          slope  = 'it needs two or more time points',
          auc    = 'it needs two or more time points',
          change = 'it needs a value at the baseline and at a later time point' ),
        '), so ', if (length(bad) > 1L) 'their' else 'its', ' summary is NA: ',
        name_list(lev[bad]), '.', call. = FALSE )
  }


  #--------------------------------------------------------
  # The table: the subject, `data`'s columns that are
  # constant within each subject, n_samples, the metrics.
  #--------------------------------------------------------
  scol <- if (is.null(sv$col)) 'subject' else sv$col
  out  <- data.frame(row.names = lev, check.names = FALSE)
  out[[scol]] <- if (is.factor(sv$val)) factor(lev, levels = lev) else sv$val[first]

  reserved <- c(scol, 'n_samples', metrics)
  if (anyDuplicated(reserved))
    stop_input(
      'A metric of `x` has the name of another column of the result (',
      name_list(unique(reserved[duplicated(reserved)])), '): rename it.', arg = 'x' )

  if (!is.null(inp$data)) {
    dd <- inp$data[inp$idx, , drop = FALSE]
    for (k in setdiff(names(dd), c(reserved, tv$col))) {
      v <- dd[[k]]
      if (!is.atomic(v) || !is.null(dim(v))) next
      same <- all(vapply(split(seq_len(n), code), function (i) length(unique(v[i])) == 1L, logical(1)))
      if (same) out[[k]] <- v[first]
    }
  }

  out[['n_samples']] <- tabulate(code, S)
  for (j in seq_along(metrics)) out[[metrics[[j]]]] <- res[, j]

  attr(out, 'measure') <- measure
  if (!is.null(baseline)) attr(out, 'baseline') <- baseline
  out
}

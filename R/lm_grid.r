# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# alpha_lm()'s model means and slopes, and their pairwise differences, at
# chosen values of the other variables: emmeans' emmeans(), emtrends() and
# pairs() of the one fitted model.
#
# The reference grid is emmeans': every combination of the term of
# interest's levels and the values in `at`; other numeric variables at
# their mean over the samples tested, other categorical variables averaged
# over their levels with equal weights. Two differences, both decided with
# the user (D5, 2026-12-02): a numeric variable the comparison depends on
# (one the term of interest interacts with, or `trend` when it enters
# through a spline or another function) defaults to its median, not its
# mean; and a categorical variable the term of interest interacts with
# must be fixed in `at` (emmeans averages over it, with a note).
#------------------------------------------------------------------------------


# alpha_lm()'s `at`, `trend`, `mu` and `alternative`, checked.
lm_emm_args <- function (at, trend, mu, alternative) {

  if (!is.null(at)) {
    if (is.list(at) && !is.data.frame(at)) {
      nms <- names(at)
      if (!length(at) || is.null(nms) || any(is.na(nms) | !nzchar(nms)) || anyDuplicated(nms))
        stop_input(
          '`at` must be a numeric vector of positions, such as `at = c(7, 28)`, ',
          'or a list naming variables, such as `at = list(day = c(7, 28))`.', arg = 'at' )
      for (v in nms) {
        a <- at[[v]]
        if (!is.atomic(a) || !is.null(dim(a)) || !length(a) || anyNA(a))
          stop_input('`at$', v, '` must be a vector of values, without NA.', arg = 'at')
      }
    }
    else if (!is.numeric(at) || !is.null(dim(at)) || !length(at) || !all(is.finite(at)))
      stop_input(
        '`at` must be a numeric vector of positions, such as `at = c(7, 28)`, ',
        'or a list naming variables, such as `at = list(day = c(7, 28))`.', arg = 'at' )
  }

  if (!is.null(trend) && (!is.character(trend) || length(trend) != 1L || is.na(trend) || !nzchar(trend)))
    stop_input('`trend` must be the name of a numeric variable of `formula`, such as `trend = "day"`.', arg = 'trend')

  if (!is.numeric(mu) || length(mu) != 1L || !is.finite(mu))
    stop_input('`mu` must be a single finite number.', arg = 'mu')

  alts <- c('two.sided', 'less', 'greater')
  if (!is.character(alternative) || length(alternative) != 1L || !alternative %in% alts)
    stop_input("`alternative` must be 'two.sided', 'less', or 'greater'.", arg = 'alternative')

  list(at = at, trend = trend, mu = as.double(mu), alternative = alternative)
}

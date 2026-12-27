# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Rank plots (`type = "rank"` of the DA and ordination plot methods) and the
# rankings behind them, which log_ratio_features() also reads. Qurro's
# display rules (Fedarko et al. 2020; Qurro 0.9.0, BSD-3), not its code:
# features sorted ascending by their differential or loading, one bar each,
# with the numerator and denominator of a log ratio highlighted.


# The covariate of a model DA result (with a `covariate` column) to plot or
# rank: `covariate` if given, checked; else ANCOM-BC's first covariate that
# isn't the intercept, or for the others the first column of the term of
# interest (da_term_covariate()).
da_rank_covariate <- function (x, covariate) {
  covs <- unique(as.character(x$covariate))
  if (is.null(covariate)) {
    if (isTRUE(attr(x, 'method', exact = TRUE) %in% c('ancombc', 'ancombc2'))) {
      covariate <- setdiff(covs, '(Intercept)')
      covariate <- if (length(covariate)) covariate[[1]] else covs[[1]]
    }
    else covariate <- da_term_covariate(x)
  }
  if (!is.character(covariate) || length(covariate) != 1 || !covariate %in% covs)
    stop_input('`covariate` must be one of ', name_list(covs), '.', arg = 'covariate')
  covariate
}


# `numerator` and `denominator` are only for rank plots.
rank_only <- function (type, num, den) {
  if (!identical(type, 'rank') && (!is.null(num) || !is.null(den)))
    stop_input('`numerator` and `denominator` are for `type = "rank"`.', arg = 'numerator')
  invisible()
}

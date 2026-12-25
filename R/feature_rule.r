# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The one rule that filter_features(), core_features(), core_abundance()
# and shared_features() read `detection` and `prevalence` by (the owner's
# decisions, 2026-12-16 and 2026-12-17; see plans/filter_features.md,
# plans/core_features.md and plans/feature_selection_api.md), and
# filter_features()' `total`. The functions differ only in `prevalence`'s
# default: 1 for the filter (anything observed) and for shared_features()
# (a group has what it was seen in), 0.5 for the core (a majority).
#
#  * `detection`: 0 is any non-zero value (> 0); a fraction (above 0, below
#    1) is a share of the sample's total; 1 or more is in the table's units.
#    Inclusive (>=), except 0.
#  * `prevalence`: 0 is no condition; a fraction is a share of the samples
#    (at least ceiling(p n), p n rounded to remove floating-point error); a
#    whole number of 1 or more is a number of samples; `Inf` is every
#    sample (of each group, whatever the groups' sizes: the owner's
#    decision, 2026-12-17). Inclusive (>=).
#  * `total` (filter_features() only): 0 is no condition; a fraction is a
#    share of the table's total (the feature's sum over the sum of every
#    value); 1 or more is the feature's sum in the table's units. Inclusive.
#
# Exactly 1 is a count for all three. The kernel, C_feature_prevalence(),
# counts values strictly above each limit, so it is given the largest double
# below each threshold (ac_below()).



# A detection threshold or grid of them (`grid = TRUE`), checked. A grid
# holds one kind, fractions or values of 1 or more (and 0), as the kernel
# reads a table in one unit at a time.
fr_detection <- function (x, arg = 'detection', grid = FALSE) {
  ok <- is.numeric(x) && is.null(dim(x)) && length(x) >= 1L && (grid || length(x) == 1L) &&
    all(is.finite(x)) && all(x >= 0)
  if (!ok)
    stop_input(
      '`', arg, '` must be ', if (grid) 'NULL or numbers' else 'a single number',
      ' of at least 0: 0 (any non-zero value), a fraction below 1 (a share of ',
      'each sample\'s total), or 1 or more (in the table\'s units).', arg = arg )
  if (grid && fr_mixed(x))
    stop_input(
      '`', arg, '` mixes fractions below 1 (shares of each sample\'s total) ',
      'with values of 1 or more (in the table\'s units): give one kind ',
      '(0 may go with either).', arg = arg )
  as.double(x)
}


# A prevalence threshold or grid of them (`grid = TRUE`), checked. A grid
# may mix fractions and numbers of samples: each asks for its own number.
fr_prevalence <- function (x, arg = 'prevalence', grid = FALSE) {
  ok <- is.numeric(x) && is.null(dim(x)) && length(x) >= 1L && (grid || length(x) == 1L) &&
    !anyNA(x) && all(x >= 0) && all(x < 1 | x == Inf | x %% 1 == 0)
  if (!ok)
    stop_input(
      '`', arg, '` must be ', if (grid) 'NULL or numbers' else 'a single number',
      ' of at least 0: a fraction below 1 (a share of the samples), a ',
      'whole number of samples (1 or more), or Inf (every sample).', arg = arg )
  as.double(x)
}


# A total threshold, checked: a single number of at least 0.
fr_total <- function (x, arg = 'total') {
  if (!(is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x) && x >= 0))
    stop_input(
      '`', arg, '` must be a single number of at least 0: 0 (no condition), ',
      'a fraction below 1 (a share of the table\'s total), or 1 or more (a ',
      'feature\'s sum, in the table\'s units).', arg = arg )
  as.double(x)
}


# Which features reach `total`, from their sums `sums` (in the table's
# units): a count is compared with the sum, a fraction with the sum's share
# of `grand`, the sum of the whole table. The share is a correctly rounded
# quotient, so for whole numbers a feature exactly at a decimal share (75 of
# 75,000 at 0.001) is kept. A table summing to 0 keeps nothing for a
# fraction.
fr_total_keep <- function (sums, total, grand = core_sum(sums)) {
  if (total == 0) return (rep(TRUE, length(sums)))
  if (total >= 1) return (sums >= total)
  if (!(grand > 0)) return (rep(FALSE, length(sums)))
  sums / grand >= total
}


# TRUE for the fractions: above 0 and below 1.
fr_frac <- function (x) x > 0 & x < 1

# TRUE when `x` holds both fractions and values of 1 or more.
fr_mixed <- function (x) any(fr_frac(x)) && any(x >= 1)


# The kernel's strict limits for detection thresholds `d`: 0 stays 0 (above
# 0), and any other value v becomes the largest double below it (at least v).
fr_cut <- function (d) {
  out <- d
  out[d > 0] <- ac_below(d[d > 0])
  out
}


# The number of samples of `n` that prevalence `p` asks for: 0 for 0; for a
# fraction, at least p * n (rounded to remove floating-point error), and at
# least 1; a whole number as it is; all `n` for Inf. Vectorized over `p` or
# `n`.
fr_need <- function (p, n) {
  m   <- max(length(p), length(n))
  p   <- rep_len(as.double(p), m)
  n   <- rep_len(as.double(n), m)
  out <- p                                      # 0, or a number of samples
  f   <- fr_frac(p)
  out[f] <- pmax(1, ceiling(p[f] * n[f] - 1e-9 * pmax(1, n[f])))
  a   <- p == Inf
  out[a] <- n[a]
  out
}


# A detection threshold in words: "> 0", ">= 10% of the sample", ">= 5".
fr_det_text <- function (d) {
  if (d == 0) '> 0'
  else if (d < 1) paste0('>= ', fr_num(100 * d), '% of the sample')
  else paste('>=', fr_num(d))
}


# The rule in words, e.g. ">= 10% of the sample in >= 4 samples", or
# "> 0 in >= 10% of samples (3 of 30)" (the samples asked for, when `n` is
# given), with ", total >= 10" or ", total >= 0.005% of the table" for a
# `total`.
fr_text <- function (detection, prevalence, n = NULL, total = 0) {
  tot <- if (total == 0) NULL
         else if (total < 1) paste0('total >= ', fr_num(100 * total), '% of the table')
         else paste('total >=', fr_num(total))
  if (prevalence == 0)
    return (if (is.null(tot)) 'none (prevalence = 0)' else tot)
  where <- if (prevalence == Inf)
             paste0('every sample', if (!is.null(n)) paste0(' (', n, ' of ', n, ')'))
           else if (prevalence < 1)
             paste0(
               '>= ', fr_num(100 * prevalence), '% of samples',
               if (!is.null(n)) paste0(' (', fr_need(prevalence, n), ' of ', n, ')') )
           else paste('>=', fr_num(prevalence), if (prevalence == 1) 'sample' else 'samples')
  paste(c(paste(fr_det_text(detection), 'in', where), tot), collapse = ', ')
}


# The warning when no feature passes: the rule, and, when a count (1 or
# more) was given for a table with no value above 1 (relative abundances),
# a hint that a count is in the table's units.
fr_empty_warning <- function (what, rule, vals, counts_given) {
  hint <- counts_given && !any(vals > 1, na.rm = TRUE)
  warning(
    what, ' (', rule, ').',
    if (hint)
      paste0(
        ' No value of `counts` is above 1, and a threshold of 1 or more is ',
        'in the table\'s units: for a share, give a fraction below 1.' ),
    call. = FALSE )
}


fr_num <- function (x) format(x, digits = 15)


# Detection limits as axis labels: "0", "0.1%", "5".
fr_det_label <- function (d) {
  vapply(d, function (v) {
    if (v == 0) '0'
    else if (v < 1) paste0(trimws(formatC(100 * v, digits = 2L, format = 'g')), '%')
    else trimws(formatC(v, digits = 3L, format = 'g'))
  }, character(1))
}

# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The one rule that filter_features() and core_features() (with
# core_abundance()) read `detection` and `prevalence` by (the owner's
# decisions, 2026-12-16; see plans/filter_features.md and
# plans/core_features.md). The two differ only in `prevalence`'s default:
# 1 for the filter (anything observed), 0.5 for the core (a majority).
#
#  * `detection`: 0 is any non-zero value (> 0); a fraction (above 0, below
#    1) is a share of the sample's total; 1 or more is in the table's units.
#    Inclusive (>=), except 0.
#  * `prevalence`: 0 is no condition; a fraction is a share of the samples
#    (at least ceiling(p n), p n rounded to remove floating-point error); a
#    whole number of 1 or more is a number of samples. Inclusive (>=).
#
# Exactly 1 is a count for both. The kernel, C_feature_prevalence(), counts
# values strictly above each limit, so it is given the largest double below
# each threshold (ac_below()).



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
    all(is.finite(x)) && all(x >= 0) && all(x < 1 | x %% 1 == 0)
  if (!ok)
    stop_input(
      '`', arg, '` must be ', if (grid) 'NULL or numbers' else 'a single number',
      ' of at least 0: a fraction below 1 (a share of the samples), or a ',
      'whole number of samples (1 or more).', arg = arg )
  as.double(x)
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
# least 1; a whole number as it is. Vectorized over `p` or `n`.
fr_need <- function (p, n) {
  m   <- max(length(p), length(n))
  p   <- rep_len(as.double(p), m)
  n   <- rep_len(as.double(n), m)
  out <- p                                      # 0, or a number of samples
  f   <- fr_frac(p)
  out[f] <- pmax(1, ceiling(p[f] * n[f] - 1e-9 * pmax(1, n[f])))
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
# given).
fr_text <- function (detection, prevalence, n = NULL) {
  if (prevalence == 0) return ('none (prevalence = 0)')
  where <- if (prevalence < 1)
             paste0(
               '>= ', fr_num(100 * prevalence), '% of samples',
               if (!is.null(n)) paste0(' (', fr_need(prevalence, n), ' of ', n, ')') )
           else paste('>=', fr_num(prevalence), if (prevalence == 1) 'sample' else 'samples')
  paste(fr_det_text(detection), 'in', where)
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

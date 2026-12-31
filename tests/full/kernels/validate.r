# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/validate.r, for the tests alone: README.md, here.

# The size-factor norms, and how their errors name them.
SF_NORM_LABELS <- c(
  css = 'CSS', tmm = 'TMM', rle = 'RLE', rle_poscounts = 'RLE (poscounts)',
  gmpr = 'GMPR' )

validate_pseudocount <- function (env = parent.frame()) {
  with(env, {
    
    if (!(identical(norm, NORM_CLR) || identical(norm, NORM_LOG))) {

      # sqrt() of a negative proportion would be NaN.
      if (identical(norm, NORM_HELLINGER) && isTRUE(any(stored_values(counts) < 0)))
        stop_input('`counts` contains negative values; cannot perform Hellinger normalization.', arg = 'counts')

      # sqrt() of a negative feature total would be NaN.
      if (identical(norm, NORM_CHISQ) && isTRUE(any(stored_values(counts) < 0)))
        stop_input('`counts` contains negative values; cannot perform chi-square normalization.', arg = 'counts')

      # Size factors are defined for counts.
      if (norm >= NORM_CSS && isTRUE(any(stored_values(counts) < 0)))
        stop_input('`counts` contains negative values; cannot perform ',
             SF_NORM_LABELS[[NORM_NAMES[[norm + 1L]]]], ' normalization.', arg = 'counts')

      pseudocount <- 0
    }

    else {
      pseudocount <- log_pseudocount(
        counts, pseudocount,
        if (identical(norm, NORM_CLR)) 'CLR normalization' else 'log normalization' )
    }
  })
}

# The number of samples of the count table `counts` in `env` (on
# env$margin), after validate_counts(), validate_margin() and na_rule():
# the `n_samples` a result reports (?mieco_missing).
env_n_samples <- function (env) {
  counts <- env$counts
  dims   <- switch(
    get_matrix_package(counts),
    base   = dim(counts),
    slam   = c(counts$nrow, counts$ncol),
    Matrix = counts@Dim )
  as.integer(dims[[env$margin]])
}


# The number of samples of a count table (already through validate_counts())
# and their names (NULL if none), for per_sample().
count_samples <- function (counts, margin) {
  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  labels <- if (length(dn[[margin]])) as.character(dn[[margin]])
  list(n = as.integer(dims[[margin]]), labels = labels)
}

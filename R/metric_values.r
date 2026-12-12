# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# What values a metric is defined for (METRICS$values) and what a `norm`
# gives (NORMS$negative), and the checks that hold them together:
#
#   metric_norm_why()      The reason a metric refuses some norms, for the
#                          schema's rules (beta_norm_rules()).
#   metric_values_check()  In a metric's function: refuses a `norm` that
#                          gives negative values, or a table that has them,
#                          for a metric of abundances ("nonneg").
#   dist_values_check()    After the distances are computed: warns of any
#                          that aren't finite, or are negative, naming the
#                          samples (a mieco_invalid_distances warning).
#   dist_finite_check()    Before clustering: an input error naming the
#                          samples whose distances aren't finite.
#------------------------------------------------------------------------------


# The metrics whose dissimilarities can be negative by definition: the
# Morisita index exceeds 1 for small samples.
METRICS_NEGATIVE_OK <- 'morisita'


# What to use instead of a metric of abundances, after a `norm` (or a
# table) with negative values.
metric_values_instead <- function (norm) {
  switch(
    norm,
    clr  = "Use Euclidean distance on CLR values: the Aitchison distance (`metric = 'aitchison'`, or `metric = 'euclidean', norm = 'clr'`).",
    rclr = "Use Euclidean distance on RCLR values: the robust Aitchison distance (`metric = 'robust_aitchison'`, or `metric = 'euclidean', norm = 'rclr'`).",
    log  = "Use a metric for any values, such as `metric = 'euclidean'`, or a `norm` without logs, such as 'percent'.",
    "Use a metric for any values, such as `metric = 'euclidean'`." )
}


# The reason metric `m` refuses the norms it does (beta_norm_rules()).
metric_norm_why <- function (m) {
  name <- METRICS$name[match(m, METRICS$id)]
  if (m == 'mahalanobis_distance')
    return (paste0(
      name, ' needs an invertible covariance of the features, which is singular ',
      'when every sample\'s values add up to the same total (proportions, CLR, ',
      'RCLR and chi-square values, and rarefied counts)' ))
  neg <- NORMS$id[NORMS$negative]
  paste0(
    name, ' needs non-negative values, and ', name_list(neg),
    ' give negative ones; for log ratios, use the Aitchison distance ',
    "(`metric = 'aitchison'`, or 'euclidean' with `norm = 'clr'`) or ",
    "`metric = 'robust_aitchison'`" )
}


# In the function of metric `metric` (an ID), after validate_args(): a
# metric of abundances refuses a `norm` that gives negative values, and a
# table with negative values (unless `norm = 'binary'` makes them 0 or 1);
# any other metric, the norms it doesn't take (FN_NORMS), with the reason.
metric_values_check <- function (metric, env = parent.frame()) {
  name <- METRICS$name[match(metric, METRICS$id)]
  norm <- get0('norm', envir = env, inherits = FALSE)
  if (is.numeric(norm)) norm <- NORM_NAMES[norm + 1L]
  if (!is.character(norm) || length(norm) != 1L) norm <- 'none'
  if (!identical(METRICS$values[match(metric, METRICS$id)], 'nonneg')) {
    ok <- FN_NORMS[[metric]]
    if (is.function(ok)) ok <- ok()
    if (!is.null(ok) && !norm %in% ok)
      stop_input('`norm = \'', norm, '\'` can\'t be used with ', name, ': ', metric_norm_why(metric), '.', arg = 'norm')
    return (invisible())
  }
  if (norm %in% NORMS$id[NORMS$negative])
    stop_input(
      name, ' needs non-negative values; `norm = \'', norm, '\'` gives negative ones. ',
      metric_values_instead(norm), arg = 'norm' )
  if (norm != 'binary' && isTRUE(any(stored_values(get('counts', envir = env)) < 0)))
    stop_input(
      name, ' needs non-negative values; `counts` has negative ones. ',
      metric_values_instead('none'), arg = 'counts' )
  invisible()
}


# The samples (labels, or positions) of elements `k` of a packed distance
# triangle of `n` samples: a two-column matrix, one row per element.
dist_pair_samples <- function (k, n, labels = NULL) {
  # Element k (1-based) of column-major lower triangle: pair (i, j), i > j.
  j <- integer(length(k))
  i <- integer(length(k))
  start <- c(0L, cumsum(seq.int(n - 1L, 1L)))
  for (t in seq_along(k)) {
    jj    <- findInterval(k[[t]] - 1L, start)
    j[[t]] <- jj
    i[[t]] <- jj + (k[[t]] - start[[jj]])
  }
  lab <- if (is.null(labels)) as.character(seq_len(n)) else as.character(labels)
  cbind(lab[j], lab[i])
}


# The pairs of samples named in a message: "'A' and 'B'", up to `max`.
dist_pairs_text <- function (pairs, max = 3L) {
  m   <- min(nrow(pairs), max)
  txt <- paste0("'", pairs[seq_len(m), 1L], "' and '", pairs[seq_len(m), 2L], "'")
  txt <- paste(txt, collapse = '; ')
  if (nrow(pairs) > m) txt <- paste0(txt, '; and ', nrow(pairs) - m, ' more')
  txt
}


# After distances `d` of metric `metric` are computed: a warning (class
# mieco_invalid_distances, with the samples involved) when some aren't
# finite (NaN or infinite; NA, a pair not asked for, is left alone), or
# are negative for a metric that can't be.
dist_values_check <- function (d, metric) {
  v    <- as.vector(d)
  n    <- attr(d, 'Size', exact = TRUE)
  name <- METRICS$name[match(metric, METRICS$id)]
  if (is.null(n) || !length(v)) return (invisible())
  bad  <- which(is.nan(v) | is.infinite(v))
  what <- 'not finite (NaN or infinite)'
  if (!length(bad) && !metric %in% METRICS_NEGATIVE_OK) {
    # (Rounding error leaves zeros a little below 0.)
    tol  <- 1e-10 * max(1, abs(v), na.rm = TRUE)
    bad  <- which(!is.na(v) & v < -tol)
    what <- 'negative'
  }
  if (!length(bad)) return (invisible())
  pairs <- dist_pair_samples(bad, n, attr(d, 'Labels', exact = TRUE))
  one   <- length(bad) == 1L
  warning(mieco_condition(
    paste0(
      length(bad), if (one) ' distance of ' else ' distances of ',
      if (is.na(name)) 'the metric' else name, if (one) ' is ' else ' are ', what, ', between ',
      dist_pairs_text(pairs), '. The metric may not be defined for these values ',
      '(check `norm` and the table); clustering and ordination need finite ones.' ),
    c('mieco_invalid_distances', 'mieco_warning', 'warning', 'condition'),
    samples = unique(as.vector(pairs)) ))
  invisible()
}


# Before clustering distances `d`: an input error (of `arg`) naming the
# samples whose distances are not finite.
dist_finite_check <- function (d, arg = 'x') {
  v   <- as.vector(d)
  bad <- which(is.nan(v) | is.infinite(v))
  if (!length(bad)) return (invisible())
  pairs <- dist_pair_samples(bad, attr(d, 'Size', exact = TRUE), attr(d, 'Labels', exact = TRUE))
  m <- attr(d, 'method', exact = TRUE)
  nm <- if (is.character(m) && length(m) == 1L) METRICS$name[match(m, METRICS$id)] else NA
  stop_input(
    'The samples can\'t be clustered: ', length(bad),
    if (length(bad) == 1L) ' distance is' else ' distances are',
    ' not finite (NaN or infinite), between ', dist_pairs_text(pairs), '.',
    if (!is.na(nm)) paste0(' ', nm, ' may not be defined for these values: check its `norm`.'),
    arg = arg, samples = unique(as.vector(pairs)) )
}

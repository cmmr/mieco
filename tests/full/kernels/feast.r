# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# feast() is written from the FEAST paper (Shenhav et al. 2019, Methods and
# the Supplementary Note on the EM derivation) and FEAST's README and Rd
# files only. FEAST's code is CC BY-NC-SA 4.0 and was not read. The EM is in
# src/core/feast.c; see plans/source_tracking.md.
#
# From R/feast.r, for the tests alone: README.md, here.

# feast() for the tests: returns list(result, trace, counts): each sink's
# log-likelihood at the start and at every check (NA after the iterations
# between checks), and the table the EM used (rarefied with `depth`).
feast_details <- function (
    counts, sources, data = NULL, margin = 1L, environments = FALSE,
    depth = NULL, max_iters = 1000L, tol = 1e-6, seed = 0L, cpus = n_cpus() ) {

  if (missing(sources)) sources <- NULL
  feast_fit(environment(), details = TRUE)
}

feast_fit <- function (env, details = FALSE) {

  inp     <- source_counts(env)
  counts  <- inp$counts
  margin  <- inp$margin
  n       <- inp$n
  samples <- inp$samples


  #--------------------------------------------------------
  # Settings.
  #--------------------------------------------------------
  environments <- env$environments
  if (!is.logical(environments) || length(environments) != 1L || is.na(environments))
    stop_input('`environments` must be TRUE or FALSE.', arg = 'environments')

  depth <- env$depth
  if (!is.null(depth)) {
    if (!is.numeric(depth) || length(depth) != 1L || is.na(depth) || depth %% 1 != 0 ||
        depth < 1 || depth > .Machine$integer.max)
      stop_input('`depth` must be a single positive integer, or NULL for no rarefaction.', arg = 'depth')
    depth <- as.integer(depth)
  }

  max_iters <- env$max_iters
  if (!is.numeric(max_iters) || length(max_iters) != 1L || is.na(max_iters) ||
      max_iters %% 1 != 0 || max_iters < 1 || max_iters > 1e8)
    stop_input('`max_iters` must be a single integer from 1 to 1e8.', arg = 'max_iters')
  max_iters <- as.integer(max_iters)

  tol <- env$tol
  if (!is.numeric(tol) || length(tol) != 1L || is.na(tol) || !is.finite(tol) || tol <= 0)
    stop_input('`tol` must be a single positive number.', arg = 'tol')
  tol <- as.double(tol)


  #--------------------------------------------------------
  # Sources and sinks.
  #--------------------------------------------------------
  lab  <- source_labels(env, samples, n)
  envs <- attr(lab, 'envs')
  sample_names <- if (is.null(samples)) as.character(seq_len(n)) else samples

  src_rows  <- which(!is.na(lab))
  sink_rows <- which(is.na(lab))
  if (length(sink_rows) == 0L)
    stop_input('`sources` has no sinks (NA values): give each sink NA.', arg = 'sources')

  if (environments) {
    cols    <- envs
    src_idx <- match(lab, envs) - 1L
  }
  else {
    cols    <- sample_names[src_rows]
    src_idx <- rep(NA_integer_, n)
    src_idx[src_rows] <- seq_along(src_rows) - 1L
  }
  src_idx[is.na(src_idx)] <- -1L
  K <- length(cols)
  if ('Unknown' %in% cols)
    if (environments) unknown_source_error() else unknown_source_error('the sample')


  #--------------------------------------------------------
  # Depths, and rarefaction.
  #--------------------------------------------------------
  sums <- sample_sums(counts, margin)
  if (any(sums > .Machine$integer.max))
    stop_input('A sample has more than 2^31 - 1 reads.', arg = 'counts')

  if (!is.null(depth)) {
    low <- src_rows[sums[src_rows] < depth]
    if (length(low))
      stop_input(
        sprintf(
          '%d source sample%s %s fewer than `depth` (%d) reads (the shallowest has %s): %s',
          length(low), if (length(low) == 1) '' else 's', if (length(low) == 1) 'has' else 'have',
          depth, format(min(sums[low])), name_list(sample_names[low]) ),
        arg = 'depth', samples = sample_names[low] )

    if (is.matrix(counts)) {
      if (!is.double(counts)) counts[] <- as.double(counts)
    }
    else if (inherits(counts, 'simple_triplet_matrix')) {
      if (!is.double(counts$v)) counts$v <- as.double(counts$v)
    }
    counts <- .Call(C_rarefy, counts, depth, env$seed, margin, env$cpus)
    sums   <- pmin(sums, depth)
  }

  src_sums <- vapply(seq_len(K), function (i) sum(sums[src_idx == i - 1L]), 0)
  if (any(src_sums == 0)) {
    bad <- cols[src_sums == 0]
    stop_input(
      'Source', if (length(bad) == 1) ' ' else 's ', name_list(bad),
      if (length(bad) == 1) ' has' else ' have', ' no reads.', arg = 'sources' )
  }

  low <- if (is.null(depth)) sums[sink_rows] == 0 else sums[sink_rows] < depth
  if (any(low)) {
    why <- if (is.null(depth)) 'no reads' else sprintf('fewer than `depth` (%d) reads', depth)
    if (all(low))
      stop_input(
        sprintf('Every sink has %s.', why),
        arg = if (is.null(depth)) 'counts' else 'depth', samples = sample_names[sink_rows] )
    warn_sinks_dropped(sample_names[sink_rows][low], why)
    sink_rows <- sink_rows[!low]
  }


  #--------------------------------------------------------
  # Fit.
  #--------------------------------------------------------
  res <- .Call(
    C_feast, counts, margin, src_idx, K, sink_rows - 1L, max_iters, tol,
    details, env$cpus )

  rows <- sample_names[sink_rows]
  out  <- res$alpha
  dimnames(out) <- list(rows, c(cols, 'Unknown'))
  attr(out, 'n_iters')   <- stats::setNames(res$n_iters, rows)
  attr(out, 'converged') <- stats::setNames(res$converged, rows)
  attr(out, 'log_lik')   <- stats::setNames(res$log_lik, rows)
  attr(out, 'method')    <- 'feast'
  out <- new_mieco(out, 'source', base = c('matrix', 'array'))

  if (!details) return (list(result = out))

  trace <- lapply(seq_along(rows), function (k) res$trace[seq_len(res$n_iters[[k]] + 1L), k])
  names(trace) <- rows
  list(result = out, trace = trace, counts = counts)
}

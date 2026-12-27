# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# sourcetracker() follows SourceTracker2 2.0.1-dev (BSD-3; Copyright (c)
# 2016, Biota Technology): gibbs_helper() in sourcetracker/_gibbs.py, and
# collapse_source_data(), gibbs() and collate_gibbs_results() in
# sourcetracker/_sourcetracker.py. Its sampler is ported to C in
# src/core/sourcetracker.c, whose header holds that license in full. See
# inst/COPYRIGHTS.
#
# From R/sourcetracker.r, for the tests alone: README.md, here.

# sourcetracker() for the tests: returns list(result, collapsed, sources,
# sinks, draws, passes): the pooled environments before and after
# rarefaction (E x F), the rarefied sinks (sinks x F), the per-draw read
# counts (V x draws x sinks) and each pass's draw flag.
sourcetracker_details <- function (
    counts, sources, data = NULL, margin = 1L,
    depth = 1000L, sink_depth = depth,
    alpha1 = 1e-3, alpha2 = 0.1, beta = 10,
    n_restarts = 10L, n_draws = 1L, n_burnin = 100L, thin = 1L,
    loo = FALSE, features = FALSE, seed = 0L, cpus = n_cpus() ) {

  force(sink_depth)
  if (missing(sources)) sources <- NULL
  sourcetracker_fit(environment(), details = TRUE)
}

# Which passes of a chain are followed by a draw, as SourceTracker2's
# gibbs_sampler(): n_burnin + (n_draws - 1) * thin + 1 passes, and a draw
# after pass p (1-based) when p > n_burnin and (p - n_burnin - 1) %% thin is 0.
st_draw_passes <- function (n_burnin, n_draws, thin) {
  p <- seq_len(n_burnin + (n_draws - 1L) * thin + 1L)
  as.integer(p > n_burnin & (p - n_burnin - 1L) %% thin == 0L)
}

sourcetracker_fit <- function (env, details = FALSE) {

  inp      <- source_counts(env)
  counts   <- inp$counts
  margin   <- inp$margin
  n        <- inp$n
  F        <- inp$F
  samples  <- inp$samples
  features <- inp$features


  #--------------------------------------------------------
  # Settings.
  #--------------------------------------------------------
  one_num <- function (arg, ok, what) {
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || !is.finite(v) || !ok(v))
      stop_input('`', arg, '` must be ', what, '.', arg = arg)
    as.double(v)
  }
  one_int <- function (arg, min, max = .Machine$integer.max) {
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v %% 1 != 0 || v < min || v > max)
      stop_input(
        '`', arg, '` must be a single integer ',
        if (min == 0) 'of at least 0' else 'greater than 0',
        if (max < .Machine$integer.max) paste(' and at most', max), '.', arg = arg )
    as.integer(v)
  }
  one_depth <- function (arg) {
    v <- env[[arg]]
    if (is.null(v)) return (0L)
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v %% 1 != 0 ||
        v < 1 || v > .Machine$integer.max)
      stop_input('`', arg, '` must be a single positive integer, or NULL for no rarefaction.', arg = arg)
    as.integer(v)
  }
  one_flag <- function (arg) {
    v <- env[[arg]]
    if (!is.logical(v) || length(v) != 1L || is.na(v))
      stop_input('`', arg, '` must be TRUE or FALSE.', arg = arg)
    v
  }

  alpha1     <- one_num('alpha1', function (v) v >= 0, 'a single non-negative number')
  alpha2     <- one_num('alpha2', function (v) v > 0,  'a single positive number')
  beta       <- one_num('beta',   function (v) v > 0,  'a single positive number')
  n_restarts <- one_int('n_restarts', 1, 2^24 - 1)
  n_draws    <- one_int('n_draws', 1)
  n_burnin   <- one_int('n_burnin', 0)
  thin       <- one_int('thin', 1)
  depth      <- one_depth('depth')
  sink_depth <- one_depth('sink_depth')
  loo        <- one_flag('loo')
  features_  <- one_flag('features')
  seed       <- env$seed
  cpus       <- env$cpus

  n_passes <- n_burnin + (n_draws - 1) * thin + 1
  if (n_passes > 1e8 || as.double(n_restarts) * n_draws > .Machine$integer.max)   # (An integer a pass.)
    stop_input('`n_burnin`, `n_draws`, `thin` and `n_restarts` give too many passes or draws.', arg = 'n_burnin')
  passes <- st_draw_passes(n_burnin, n_draws, thin)


  #--------------------------------------------------------
  # Sources and sinks.
  #--------------------------------------------------------
  lab  <- source_labels(env, samples, n)
  envs <- attr(lab, 'envs')
  E    <- length(envs)
  if ('Unknown' %in% envs)
    unknown_source_error()

  env_idx <- match(lab, envs) - 1L
  env_idx[is.na(env_idx)] <- -1L

  sink_rows <- which(is.na(lab))
  if (!loo && length(sink_rows) == 0L)
    stop_input('`sources` has no sinks (NA values). Use `loo = TRUE` to track each environment against the others.', arg = 'sources')

  sample_names <- if (is.null(samples)) as.character(seq_len(n)) else samples

  n_sinks <- if (loo) E else length(sink_rows)
  if (as.double(n_sinks) * n_restarts * n_draws * (E + 1) > 5e8)   # (2 GB of integers.)
    stop_input('Too many sinks and draws: lower `n_restarts` or `n_draws`.', arg = 'n_restarts')


  #--------------------------------------------------------
  # Pool the environments, and check the depths.
  #--------------------------------------------------------
  collapsed <- .Call(C_st_collapse, counts, margin, env_idx, E)
  env_sums  <- rowSums(collapsed)

  if (any(env_sums > .Machine$integer.max))
    stop_input('A source environment has more than 2^31 - 1 reads after pooling.')
  if (depth > 0L && any(env_sums < depth)) {
    low <- envs[env_sums < depth]
    stop_input(sprintf(
      '%d source environment%s %s fewer than `depth` (%d) reads after pooling (the shallowest has %s): %s',
      length(low), if (length(low) == 1) '' else 's', if (length(low) == 1) 'has' else 'have',
      depth, format(min(env_sums)), name_list(low) ), arg = 'depth')
  }
  if (any(env_sums == 0) && (loo || alpha1 == 0))
    stop_input(
      'Source environment', if (sum(env_sums == 0) == 1) ' ' else 's ',
      name_list(envs[env_sums == 0]), ' ha', if (sum(env_sums == 0) == 1) 's' else 've',
      ' no reads after pooling', if (!loo) ', so `alpha1` must be positive', '.', arg = 'sources' )

  if (!loo) {
    sums <- sample_sums(counts, margin)[sink_rows]
    if (any(sums > .Machine$integer.max))
      stop_input('A sink has more than 2^31 - 1 reads.')
    low <- if (sink_depth > 0L) sums < sink_depth else sums == 0
    if (any(low)) {
      why <- if (sink_depth > 0L) sprintf('fewer than `sink_depth` (%d) reads', sink_depth) else 'no reads'
      if (all(low))
        stop_input(sprintf(
          'Every sink has %s (the deepest has %s). Lower `sink_depth`, or give NULL not to rarefy them.',
          why, format(max(sums)) ), arg = 'sink_depth', samples = sample_names[sink_rows])
      # Left out, as rarefy() leaves out samples below its depth.
      warn_sinks_dropped(sample_names[sink_rows][low], why)
      sink_rows <- sink_rows[!low]
    }
  }


  #--------------------------------------------------------
  # Sample.
  #--------------------------------------------------------
  res <- .Call(
    C_sourcetracker, counts, margin, sink_rows - 1L, collapsed, depth,
    sink_depth, alpha1, alpha2, beta, n_restarts, passes, loo, features_,
    seed, details, cpus )

  draws <- res$draws                 # V x D x sinks
  D     <- dim(draws)[[2]]
  K     <- dim(draws)[[3]]
  V     <- dim(draws)[[1]]
  cols  <- c(envs, 'Unknown')
  rows  <- if (loo) envs else sample_names[sink_rows]

  prop <- matrix(0, K, E + 1L, dimnames = list(rows, cols))
  sds  <- prop
  for (j in seq_len(K)) {
    d   <- matrix(as.double(draws[, , j]), V, D)
    tot <- colSums(d)
    p   <- d / rep(tot, each = V)
    m   <- rowSums(d) / sum(tot)
    s   <- sqrt(core_row_sums((p - m)^2) / D)
    at  <- if (loo) c(seq_len(E)[-j], E + 1L) else seq_len(E + 1L)
    prop[j, at] <- m
    sds[j, at]  <- s
  }

  out <- prop
  attr(out, 'sd')      <- sds
  attr(out, 'n_draws') <- D

  if (features_) {
    fts <- lapply(seq_len(K), function (j) {
      f  <- res$features[[j]] / D
      at <- if (loo) c(seq_len(E)[-j], E + 1L) else seq_len(E + 1L)
      m  <- matrix(0, E + 1L, F, dimnames = list(cols, features))
      m[at, ] <- f
      m
    })
    names(fts) <- rows
    attr(out, 'features') <- fts
  }

  attr(out, 'method') <- 'sourcetracker'
  out <- new_mieco(out, 'source', base = c('matrix', 'array'))

  if (!details) return (list(result = out))

  dimnames(collapsed)   <- list(envs, features)
  dimnames(res$sources) <- list(envs, features)
  if (!loo) dimnames(res$sinks) <- list(rows, features)
  list(
    result    = out,
    collapsed = collapsed,
    sources   = res$sources,
    sinks     = if (loo) res$sources else res$sinks,
    draws     = draws,
    passes    = passes )
}

# Checks a source-tracking function's `counts`, `margin`, `cpus` and `seed`
# (in env, as validate_*() do): whole, finite, non-negative numbers. Returns
# list(counts, margin, n (samples), F (features), samples, features (names
# or NULL)).
source_counts <- function (env) {

  validate_counts(env)
  validate_margin(env)
  validate_cpus(env)
  validate_seed(env)

  counts <- env$counts
  margin <- env$margin

  if (is.logical(counts) && is.matrix(counts)) {
    storage.mode(counts) <- 'double'
    env$counts <- counts
  }

  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')
  if (!all(vals %% 1 == 0))
    stop_input('`counts` must be whole numbers (integers).', arg = 'counts')
  remove('vals')

  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  list(
    counts   = counts,
    margin   = margin,
    n        = as.integer(dims[[margin]]),
    F        = as.integer(dims[[3L - margin]]),
    samples  = if (length(dn[[margin]]))      as.character(dn[[margin]]),
    features = if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]]) )
}

# A source with the name that results give to the unknown source: `where`
# says what to rename.
unknown_source_error <- function (where = 'it in `sources`') stop_input(
  'A source can\'t be called "Unknown": the result gives that name to the unknown ',
  'source. Rename ', where, '.', arg = 'sources' )

# A source-tracking function's `sources` (in env, with `data`): each
# sample's label as a character vector, NA for sinks, with attribute `envs`,
# the environments in order (a factor's levels, unused ones dropped, else
# sorted in the C locale). An error when no sample is a source.
source_labels <- function (env, samples, n) {

  data <- env$data
  idx  <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop_input('`data` must be a data.frame.', arg = 'data')
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    dn_data <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx  <- match_rows(samples, n, dn_data, nrow(data), ref = '`counts`')
  }
  if (is.null(env$sources))
    stop_input('`sources` is required: one value per sample (NA for sinks), or a column name of `data`.', arg = 'sources')
  lab <- per_sample(env$sources, 'sources', data, idx, samples, n, ref = '`counts`')

  if (is.factor(lab)) {
    envs <- levels(droplevels(lab[!is.na(lab)]))
    lab  <- as.character(lab)
  }
  else {
    lab  <- as.character(lab)
    envs <- sort(unique(lab[!is.na(lab)]), method = 'radix')
  }
  if (length(envs) == 0L)
    stop_input('`sources` has no source samples: give each source sample its environment, and NA for sinks.', arg = 'sources')
  attr(lab, 'envs') <- envs
  lab
}

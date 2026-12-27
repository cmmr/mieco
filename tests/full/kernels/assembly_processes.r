# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/assembly_processes.r, for the tests alone: README.md, here.

# A distance-matrix vector v (over the whole triangle) as a mieco dist.
assembly_dist <- function (v, n, samples) {
  attr(v, 'Size')   <- n
  attr(v, 'Labels') <- samples
  attr(v, 'Diag')   <- FALSE
  attr(v, 'Upper')  <- FALSE
  v <- new_mieco(v, 'dist', base = 'dist')
  v
}

# Checks a count, `n_draws`.
assembly_n_draws <- function (n_draws, min = 1) {
  if (!is.numeric(n_draws) || length(n_draws) != 1 || !is.finite(n_draws) ||
      n_draws < min || n_draws %% 1 != 0 || n_draws > 1e8)
    stop_input('`n_draws` must be a whole number from ', min, ' to 1e8.', arg = 'n_draws')
  as.integer(n_draws)
}

# The counts, tree or taxa_dm, and pairs, ready for C_beta_phylo().
# `env` holds counts, tree, taxa_dm, margin, pairs, seed (optional), cpus.
bphylo_inputs <- function (env = parent.frame()) {

  if (!is.null(env$tree) && !is.null(env$taxa_dm))
    stop_input('Give either `tree` or `taxa_dm`, not both.')
  use_dm <- !is.null(env$taxa_dm)

  validate_counts(env)
  validate_margin(env)
  na_rule(env, 'counts', 'groups')
  validate_cpus(env)
  validate_pairs(env)
  if (exists('seed', envir = env, inherits = FALSE)) validate_seed(env)

  counts <- env$counts
  margin <- env$margin
  tree   <- if (use_dm) NULL else env$tree

  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }

  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals)) stop_input('`counts` must be numeric.', arg = 'counts')

  n        <- as.integer(dims[[1]])
  D        <- as.integer(dims[[2]])
  samples  <- if (length(dn[[1]])) as.character(dn[[1]])
  features <- if (length(dn[[2]])) as.character(dn[[2]])

  epar <- echd <- elen <- NULL
  dm   <- numeric(0)
  if (use_dm) {
    dm <- phylo_taxa_dm(env$taxa_dm, features, D, FALSE)$dm
  }
  else {
    if (is.null(tree))
      stop_input(
        '`tree` or `taxa_dm` is required: a phylo object whose tips are the ',
        'taxa of `counts` (or a phyloseq, rbiom, TreeSummarizedExperiment or ',
        'moxi object that holds one), or the dissimilarities among the taxa.', arg = 'tree' )
    tree <- moxi_tree(tree)
    if (!inherits(tree, 'phylo') || is.null(tree$tip.label))
      stop_input('`tree` is not a valid phylo object.', arg = 'tree')
    if (is.null(features))
      stop_input('`counts` must have taxa names, to match them to the tips of `tree`.', arg = 'counts')
    if (is.null(tree$edge.length) || anyNA(tree$edge.length))
      stop_input('`tree` must have branch lengths, with none missing.', arg = 'tree')
    if (!is.numeric(tree$edge.length) || any(tree$edge.length < 0))
      stop_input('`tree` must not have negative branch lengths.', arg = 'tree')
    if (D >= 2L) {
      tr   <- philr_tree(tree, features)
      epar <- tr$edge_par
      echd <- tr$edge_child
      elen <- tr$edge_len
    }
    else {
      if (length(setdiff(features, as.character(tree$tip.label))))
        philr_tree(tree, features) # for its error message
    }
  }

  pairs <- env$pairs
  if (!is.null(pairs)) pairs <- sort(unique(as.double(pairs)))

  list(
    counts = counts, margin = margin, n = n, D = D, samples = samples,
    features = features, epar = epar, echd = echd, elen = elen,
    dm = if (is.null(epar)) dm else NULL, pairs = pairs, cpus = env$cpus,
    seed = if (exists('seed', envir = env, inherits = FALSE)) env$seed else 0L )
}

bphylo_call <- function (inp, stat, weighted, n_draws = 0L, perms = NULL) {
  .Call(
    C_beta_phylo, inp$counts, inp$margin, inp$epar, inp$echd, inp$elen,
    inp$dm, as.integer(stat), as.logical(weighted), inp$pairs,
    as.integer(n_draws), as.double(inp$seed), as.integer(inp$cpus), perms )
}

# beta_nti(); `null_perms`, an internal hook for exact comparisons: an
# n_draws x D integer matrix, row r giving for each taxon (in the order of
# counts' columns) the 1-based position of the taxon whose tip it takes.
beta_nti_core <- function (
    counts, tree, taxa_dm, weighted, n_draws, margin, pairs, seed, cpus,
    null_perms = NULL ) {

  if (!is.logical(weighted) || length(weighted) != 1 || is.na(weighted))
    stop_input('`weighted` must be TRUE or FALSE.', arg = 'weighted')
  n_draws <- assembly_n_draws(n_draws)
  inp     <- bphylo_inputs()

  perms <- NULL
  if (!is.null(null_perms)) {
    null_perms <- as.matrix(null_perms)
    if (ncol(null_perms) != inp$D)
      stop_input('`null_perms` must have one column per taxon.', arg = 'null_perms') # nocov
    n_draws <- nrow(null_perms)
    perms   <- as.integer(t(null_perms) - 1L)
  }

  res  <- bphylo_call(inp, 1L, weighted, n_draws, perms)
  z    <- (res$obs - res$mean) / res$sd
  same <- which(res$sd == 0 & res$n_used > 1)
  if (length(same)) {
    tol     <- 1e-12 * pmax(abs(res$obs[same]), abs(res$mean[same]))
    dev     <- res$obs[same] - res$mean[same]
    z[same] <- ifelse(abs(dev) <= tol, 0, sign(dev) * Inf)
  }

  d <- assembly_dist(z, inp$n, inp$samples)
  attr(d, 'method')    <- 'beta_nti'
  attr(d, 'beta_mntd') <- res$obs
  attr(d, 'null_mean') <- res$mean
  attr(d, 'null_sd')   <- res$sd
  attr(d, 'n_draws')   <- n_draws
  attr(d, 'weighted')  <- weighted
  set_mieco(d, title = ASSEMBLY_DISTS$beta_nti$title)
}

# raup_crick_bray() (mode 0) and raup_crick_null() (mode 1).
# `null_tables`, an internal hook for exact comparisons: a list of n_draws
# null tables, each a matrix of samples x taxa (columns in the order of
# counts'), used instead of drawing them.
raup_crick_core <- function (
    counts, mode, n_draws, margin, pairs, seed, cpus, null_tables = NULL ) {

  n_draws <- assembly_n_draws(n_draws)
  validate_counts()
  validate_margin()
  validate_cpus()
  validate_seed()
  validate_pairs()

  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals)) stop_input('`counts` must be numeric.', arg = 'counts')
  if (mode == 0L && any(vals %% 1 != 0, na.rm = TRUE))
    stop_input(
      '`counts` must be whole numbers (counts of individuals) for ',
      'raup_crick_bray(): rarefy them first, with rarefy().', arg = 'counts' )
  remove('vals')

  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }
  n       <- as.integer(dims[[1]])
  D       <- as.integer(dims[[2]])
  samples <- if (length(dn[[1]])) as.character(dn[[1]])
  if (!is.null(pairs)) pairs <- sort(unique(as.double(pairs)))

  sup <- NULL
  if (!is.null(null_tables)) {
    n_draws <- length(null_tables)
    sup <- do.call(rbind, lapply(null_tables, as.matrix))
    storage.mode(sup) <- 'double'
  }

  res <- .Call(
    C_raup_crick, counts, margin, as.integer(mode), pairs, n_draws,
    as.double(seed), as.integer(cpus), sup )

  if (mode == 0L) {
    alpha <- (res$lt + res$eq / 2) / n_draws
    d <- assembly_dist(2 * alpha - 1, n, samples)
    attr(d, 'method')  <- 'raup_crick_bray'
    attr(d, 'bray')    <- res$obs
    attr(d, 'n_draws') <- n_draws
    return (set_mieco(d, title = ASSEMBLY_DISTS$raup_crick_bray$title))
  }

  # A pair with an empty sample: NA.
  rich  <- if (n > 0) phylo_richness(counts, margin, n) else integer(0) # nocov (validate_counts() requires a sample)
  v     <- (res$eq + res$gt + 1) / (n_draws + 1)
  empty <- rich == 0
  if (any(empty) && n > 1) {
    ij <- which(lower.tri(matrix(0, n, n)), arr.ind = TRUE)
    v[empty[ij[, 1]] | empty[ij[, 2]]] <- NA_real_
  }
  d <- assembly_dist(v, n, samples)
  attr(d, 'method')  <- 'raup_crick_null'
  attr(d, 'shared')  <- as.integer(res$obs)
  attr(d, 'n_draws') <- n_draws
  set_mieco(d, title = ASSEMBLY_DISTS$raup_crick_null$title)
}

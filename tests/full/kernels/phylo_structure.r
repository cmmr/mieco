# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# From R/phylo_structure.r, for the tests alone: README.md, here.

# C codes of the null models (src/core/phylo_structure.c).
PHYLO_NULLS <- c(
  taxa_labels = 1L, richness = 2L, frequency = 3L, sample_pool = 4L,
  phylogeny_pool = 5L, independent_swap = 6L, trial_swap = 7L, exact = 8L )

# Models that draw from every tip of the tree (or label of taxa_dm).
PHYLO_ALL_TIPS <- c('taxa_labels', 'phylogeny_pool', 'exact')

phylo_null_model <- function (null_model, stat) {
  ok <- names(PHYLO_NULLS)
  if (stat == 1L) ok <- setdiff(ok, 'exact')
  key <- function (s) gsub('[._ ]', '', tolower(s))
  i <- if (is.character(null_model) && length(null_model) == 1 && !is.na(null_model))
    match(key(null_model), key(ok))
  if (is.null(i) || is.na(i)) {
    msg <- paste0("`null_model` must be one of ", name_list(ok, max = 10), ".")
    if (identical(key(null_model), 'exact'))
      msg <- paste(msg, 'No exact null moments are implemented for MNTD.')
    stop_input(msg, arg = 'null_model')
  }
  ok[[i]]
}

phylo_ses <- function (
    counts, tree, taxa_dm, stat, weighted, null_model, n_draws, n_swaps,
    margin, seed, cpus, null_tables = NULL ) {

  if (!is.logical(weighted) || length(weighted) != 1 || is.na(weighted))
    stop_input('`weighted` must be TRUE or FALSE.', arg = 'weighted')
  model <- phylo_null_model(null_model, stat)

  if (!is.numeric(n_draws) || length(n_draws) != 1 || !is.finite(n_draws) ||
      n_draws < 1 || n_draws %% 1 != 0 || n_draws > 1e8)
    stop_input('`n_draws` must be a whole number from 1 to 1e8.', arg = 'n_draws')
  if (!is.numeric(n_swaps) || length(n_swaps) != 1 || !is.finite(n_swaps) ||
      n_swaps < 0 || n_swaps %% 1 != 0 || n_swaps > .Machine$integer.max)
    stop_input('`n_swaps` must be a whole number of at least 0.', arg = 'n_swaps')
  n_draws <- as.integer(n_draws)
  n_swaps <- as.integer(n_swaps)

  res <- phylo_core(
    counts, tree, taxa_dm, stat, weighted, model, n_draws, n_swaps,
    margin, seed, cpus, null_tables )

  if (isTRUE(res$nested) && model %in% c('independent_swap', 'trial_swap') &&
      is.null(null_tables))
    warning(
      'No swap is possible: every pair of samples is nested (one holds all ',
      'the taxa of the other), so every null table is the observed one.',
      call. = FALSE )

  exact <- model == 'exact'
  z     <- (res$obs - res$mean) / res$sd
  used  <- if (exact) rep(NA_integer_, length(res$obs)) else res$n_used
  p     <- if (exact) rep(NA_real_, length(res$obs)) else res$rank / (used + 1)

  df <- data.frame(
    sample    = if (is.null(res$samples)) as.character(seq_along(res$obs)) else res$samples,
    n_taxa    = res$n_taxa,
    obs       = res$obs,
    null_mean = res$mean,
    null_sd   = res$sd,
    z         = z,
    index     = -z,
    rank      = res$rank,
    p_value   = p,
    n_draws   = used,
    stringsAsFactors = FALSE )
  names(df)[[7]] <- if (stat == 0L) 'nri' else 'nti'

  method <- if (stat == 0L) 'mpd_ses' else 'mntd_ses'
  attr(df, 'method')     <- method
  attr(df, 'null_model') <- model
  attr(df, 'n_draws')    <- if (exact) NA_integer_ else n_draws
  if (model %in% c('independent_swap', 'trial_swap')) attr(df, 'n_swaps') <- n_swaps
  attr(df, 'weighted')   <- weighted
  new_mieco(
    df, method, base = 'data.frame',
    title = if (stat == 0L) 'Net Relatedness Index (NRI)' else 'Nearest Taxon Index (NTI)' )
}

# The work shared by the six functions.
#
#   stat         0L MPD, 1L MNTD.
#   model        'none' (observed only) or a name of PHYLO_NULLS.
#   null_tables  Internal hook, for exact comparisons with other software:
#                a list of n_draws matrices (samples x taxa, rows in the
#                order of `counts`' samples, columns named by tips of `tree`
#                or labels of `taxa_dm`), used as the random communities
#                instead of drawing them. `model` is then only a label.
#
# Returns list(samples, n_taxa, obs, mean, sd, rank, n_used, nested).
phylo_core <- function (
    counts, tree, taxa_dm, stat, weighted, model, n_draws, n_swaps, margin,
    seed, cpus, null_tables = NULL ) {

  if (!is.null(tree) && !is.null(taxa_dm))
    stop_input('Give either `tree` or `taxa_dm`, not both.')
  use_dm <- !is.null(taxa_dm)

  validate_counts()
  validate_margin()
  validate_seed()
  validate_cpus()

  if (use_dm) tree <- NULL  # An embedded tree isn't used.

  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }

  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  remove('vals')

  n        <- as.integer(dims[[1]])
  D        <- as.integer(dims[[2]])
  samples  <- if (length(dn[[1]])) as.character(dn[[1]])
  features <- if (length(dn[[2]])) as.character(dn[[2]])

  supplied <- !is.null(null_tables)
  all_tips <- supplied || model %in% PHYLO_ALL_TIPS


  # The labels of the taxa that distances are needed for: the table's
  # taxa first (in order), then the other tips, for the models that use
  # them.
  epar <- echd <- elen <- dm <- NULL
  if (use_dm) {
    tdm    <- phylo_taxa_dm(taxa_dm, features, D, all_tips)
    dm     <- tdm$dm
    labels <- tdm$labels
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
      stop_input(
        '`counts` must have taxa names, to match them to the tips of `tree`.', arg = 'counts' )
    tips   <- as.character(tree$tip.label)
    labels <- if (all_tips) c(features, setdiff(tips, features)) else features
    if (is.null(tree$edge.length) || anyNA(tree$edge.length))
      stop_input('`tree` must have branch lengths, with none missing.', arg = 'tree')
    if (!is.numeric(tree$edge.length) || any(tree$edge.length < 0))
      stop_input('`tree` must not have negative branch lengths.', arg = 'tree')
    if (length(labels) >= 2L) {
      tr   <- philr_tree(tree, labels)
      epar <- tr$edge_par
      echd <- tr$edge_child
      elen <- tr$edge_len
    }
    else if (length(setdiff(features, tips)))
      philr_tree(tree, labels) # for its error message
  }
  T <- length(labels)


  # Supplied random communities: one table of n_draws x n rows, with the
  # T labels as columns.
  sup <- NULL
  if (supplied) {
    if (!is.list(null_tables) || length(null_tables) < 1L)
      stop_input('`null_tables` must be a list of tables.', arg = 'null_tables') # nocov
    n_draws <- length(null_tables)
    sup <- matrix(0, n * n_draws, T)
    for (r in seq_len(n_draws)) {
      x <- as.matrix(null_tables[[r]])
      j <- match(colnames(x), labels)
      if (nrow(x) != n || anyNA(j))  # nocov start: internal hook, given well-formed tables
        stop_input('`null_tables[[', r, ']]` must have one row per sample and columns ',
             'named by tips.')  # nocov end
      sup[(r - 1L) * n + seq_len(n), j] <- x
    }
    model <- 'supplied'
  }

  code <- switch(model, none = 0L, supplied = 9L, PHYLO_NULLS[[model]])

  if (T < 2L) {
    # At most one taxon: every MPD and MNTD is NA.
    ntaxa <- if (n > 0) phylo_richness(counts, margin, n) else integer(0) # nocov (validate_counts() requires a sample)
    na    <- rep(NA_real_, n)
    return (list(
      samples = samples, n_taxa = ntaxa, obs = na, mean = na, sd = na,
      rank = na, n_used = rep(0L, n), nested = TRUE ))
  }

  res <- .Call(
    C_phylo_structure, counts, margin, epar, echd, elen, dm, T,
    as.integer(stat), as.logical(weighted), code, as.integer(n_draws),
    as.integer(n_swaps), as.double(seed), as.integer(cpus), sup )

  c(list(samples = samples), res)
}

# Each sample's number of non-zero values.
phylo_richness <- function (counts, margin, n) {
  m <- as.matrix(counts)
  if (margin == 2L) m <- t(m)
  as.integer(rowSums(m > 0))
}

# taxa_dm as a packed lower triangle over its labels: the taxa of `counts`
# first, in order, then (with all_tips) its other labels.
phylo_taxa_dm <- function (taxa_dm, features, D, all_tips) {

  v <- tryCatch(
    dist_vector(taxa_dm),
    error = function (e)
      restate_error(e, gsub('`dm`', '`taxa_dm`', conditionMessage(e), fixed = TRUE), arg = 'taxa_dm') )

  if (anyNA(v$dm) || any(!is.finite(v$dm)) || any(v$dm < 0))  # nocov start: dist_vector() checks these
    stop_input('`taxa_dm` must have finite, non-negative values.', arg = 'taxa_dm')  # nocov end

  labels <- if (!is.null(v$labels)) as.character(v$labels)

  if (is.null(labels) || is.null(features)) {
    if (v$n != D)
      stop_input(
        '`taxa_dm` must have one row per taxon of `counts` (', D, '), or ',
        'labels to match them by.', arg = 'taxa_dm' )
    return (list(dm = v$dm, labels = if (is.null(features)) as.character(seq_len(D)) else features))
  }

  if (anyDuplicated(labels))
    stop_input('`taxa_dm` has duplicated labels: ',
      dQuote(labels[anyDuplicated(labels)], FALSE), '.', arg = 'taxa_dm')
  if (anyDuplicated(features))
    stop_input('`counts` has duplicated taxa names: ',
      dQuote(features[anyDuplicated(features)], FALSE), '.', arg = 'counts')

  missing <- setdiff(features, labels)
  if (length(missing))
    stop_input(
      length(missing), ' tax', if (length(missing) > 1) 'a' else 'on', ' of `counts` ',
      if (length(missing) > 1) 'are' else 'is', ' not in `taxa_dm`: ',
      paste(dQuote(utils::head(missing, 5), FALSE), collapse = ', '),
      if (length(missing) > 5) sprintf(', and %d more', length(missing) - 5), '.' )

  keep <- if (all_tips) c(features, setdiff(labels, features)) else features
  i    <- match(keep, labels)
  if (identical(i, seq_len(v$n))) return (list(dm = v$dm, labels = keep))

  # Reorder (and subset): element (r, c), r > c, of the packed triangle.
  n   <- v$n
  K   <- length(keep)
  pos <- function (r, c) (c - 1) * n - (c - 1) * c / 2 + (r - c)
  rc  <- which(lower.tri(matrix(0, K, K)), arr.ind = TRUE)
  a   <- i[rc[, 1]]
  b   <- i[rc[, 2]]
  list(dm = v$dm[pos(pmax(a, b), pmin(a, b))], labels = keep)
}

# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written from the papers (Dufrene & Legendre 1997; De Caceres & Legendre
# 2009; De Caceres, Legendre & Moretti 2010; Tichy & Chytry 2006) and from
# the outputs and documentation of indicspecies::multipatt() and
# strassoc() (GPL; no code from them). See plans/indicator_species.md.
#
# From R/indicator_species.r, for the tests alone: README.md, here.

# indicator_species(), and every combination's value (for tests): returns
# list(result, strength (features x combinations considered, named)).
indicator_species_details <- function (
    counts, groups, data = NULL, margin = 1L,
    index = c('indval_g', 'indval', 'r', 'r_g'),
    min_order = 1L, max_order = NULL, combinations = NULL,
    negative = FALSE, alpha = 0.05, p_adjust = 'BH',
    permutations = 999L, strata = NULL, seed = 0L, cpus = n_cpus() ) {

  if (missing(groups)) groups <- NULL
  indsp_run(environment(), keep_str = TRUE)
}

#------------------------------------------------------------------------------
# The checks, the C call, and the result.
#------------------------------------------------------------------------------
indsp_run <- function (env, keep_str = FALSE) {

  validate_counts(env)
  validate_margin(env)
  na_rule(env, 'counts', c('groups', 'strata'))
  validate_seed(env)
  validate_cpus(env)

  counts <- env$counts
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  margin <- env$margin

  index <- indsp_index(env$index)

  negative <- env$negative
  if (!isTRUE(negative) && !isFALSE(negative))
    stop_input('`negative` must be TRUE or FALSE.', arg = 'negative')
  if (negative && !index %in% c('r', 'r_g'))
    stop_input(
      "`negative = TRUE` is only for `index = 'r'` or `'r_g'`: the ",
      'indicator values are never negative.', arg = 'negative' )

  alpha <- env$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha >= 1)
    stop_input('`alpha` must be a single number strictly between 0 and 1.', arg = 'alpha')

  p_adjust <- pairwise_method(TRUE, env$p_adjust, TRUE)


  # Dimensions and names, with samples first.
  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )

  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }

  n <- as.integer(dims[[1]])
  D <- as.integer(dims[[2]])
  if (D < 1L) stop_input('`counts` must have at least one feature.', arg = 'counts') # nocov: validate_counts() refuses empty tables
  features <- if (length(dn[[2]])) as.character(dn[[2]]) else as.character(seq_len(D))

  pm <- perm_matrix(env$permutations, n)


  #--------------------------------------------------------
  # Each sample's group (and stratum), in counts' order.
  #--------------------------------------------------------
  des <- test_group_values(env$groups, env$data, n, dn[[1]], env$strata, ref = '`counts`')
  val <- des$groups
  lev <- if (is.factor(val)) levels(val) else sort(unique(val), method = 'radix')
  gi  <- match(val, lev)
  lev <- as.character(lev)
  K   <- length(lev)

  if (K < 2L)
    stop_input('`groups` must have at least two different values.', arg = 'groups')
  if (K > 30L)
    stop_input('`groups` has ', K, ' groups; at most 30 are allowed.', arg = 'groups')

  if (!is.null(pm$perms) && !is.null(des$strata))
    stop_input('Give `strata` or a `permutations` matrix, not both.')

  cmb <- indsp_combos(K, lev, index, env$min_order, env$max_order, env$combinations)


  #--------------------------------------------------------
  # The indices, best combinations, and permutation counts.
  #--------------------------------------------------------
  res <- .Call(
    C_indicator_species, counts, margin, as.integer(gi - 1L), K,
    as.integer(cmb$mask), match(index, INDSP_INDICES) - 1L, negative,
    pm$perms, des$strata, env$seed, pm$n_perm, keep_str, env$cpus )

  best <- res$best
  p    <- if (pm$n_perm > 0L) (res$count + 1) / (pm$n_perm + 1) else rep(NA_real_, D)
  p[is.na(res$count)] <- NA_real_
  padj <- core_p_adjust(p, p_adjust)
  ind  <- index %in% c('indval', 'indval_g')

  out <- data.frame(
    feature        = features,
    combination    = cmb$name[best],
    combination_id = cmb$id[best],
    n_groups       = cmb$n_groups[best],
    stat           = res$stat,
    a              = if (ind) res$a else rep(NA_real_, D),
    b              = if (ind) res$b else rep(NA_real_, D),
    p_value        = p,
    p_adjusted     = padj,
    reject         = !is.na(padj) & padj <= alpha,
    stringsAsFactors = FALSE )
  out$stat[is.na(best)] <- NA_real_

  means <- t(res$means)
  dimnames(means) <- list(lev, features)

  attr(out, 'method')       <- 'indicator_species'
  attr(out, 'index')        <- index
  attr(out, 'groups')       <- lev
  attr(out, 'combinations') <- stats::setNames(cmb$id, cmb$name)
  attr(out, 'alpha')        <- as.double(alpha)
  attr(out, 'p_adjust')     <- p_adjust
  attr(out, 'n_perm')       <- pm$n_perm
  attr(out, 'permutation')  <- if (!is.null(pm$perms)) 'supplied matrix'
                               else if (!is.null(des$strata)) 'within strata'
                               else 'free'
  attr(out, 'means')        <- means
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(out, c('indicator_species', 'da', 'features'), base = 'data.frame')

  strength <- NULL
  if (keep_str) {
    strength <- res$str
    dimnames(strength) <- list(features, cmb$name)
  }

  list(result = out, strength = strength)
}

INDSP_INDICES <- c('indval', 'indval_g', 'r', 'r_g')   # The C code's order.

# The association index, from `index`: mieco's ids, or indicspecies'
# names ('IndVal.g', 'r.g'), ignoring case and anything but letters.
indsp_index <- function (index) {

  if (identical(index, c('indval_g', 'indval', 'r', 'r_g'))) return ('indval_g')

  msg <- "`index` must be one of 'indval_g', 'indval', 'r', or 'r_g'."
  if (!is.character(index) || length(index) != 1L || is.na(index))
    stop_input(msg, arg = 'index')

  i <- match(gsub('[^a-z]', '', tolower(index)), c('indval', 'indvalg', 'r', 'rg'))
  if (is.na(i)) stop_input(msg, arg = 'index')
  INDSP_INDICES[[i]]
}

#------------------------------------------------------------------------------
# The combinations of groups to consider, in indicspecies' order (by size,
# then lexicographically by the groups' positions). Returns list(mask (bit
# k - 1: group k), id (the position among all 2^K - 1), name ("a+b"),
# n_groups).
#------------------------------------------------------------------------------
indsp_combos <- function (K, lev, index, min_order, max_order, combinations) {

  whole <- function (v, arg) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 1 || v > .Machine$integer.max || v %% 1 != 0)
      stop_input('`', arg, '` must be a whole number of at least 1.', arg = arg)
    as.integer(v)
  }
  min_order <- whole(min_order, 'min_order')
  max_order <- if (is.null(max_order)) K else whole(max_order, 'max_order')

  if (max_order > K)
    stop_input('`max_order` must be at most the number of groups (', K, ').', arg = 'max_order')
  if (min_order > max_order)
    stop_input('`min_order` must not be larger than `max_order` (', max_order, ').', arg = 'min_order')

  # The correlations are undefined for the combination of all the groups.
  corr <- index %in% c('r', 'r_g')
  if (corr) max_order <- min(max_order, K - 1L)
  if (min_order > max_order)
    stop_input(
      "With `index = '", index, "'`, the combination of all the groups ",
      "can't be tested (there are no other samples): `min_order` must be ",
      'less than the number of groups (', K, ').', arg = 'min_order' )

  if (is.null(combinations)) {

    n_comb <- sum(choose(K, min_order:max_order))
    if (n_comb > 2^20)
      stop_input(
        K, ' groups have ', format(n_comb, big.mark = ',', scientific = FALSE),
        ' combinations of ', min_order, ' to ', max_order, ' groups, more ',
        'than 2^20: set `max_order` or `combinations`.', arg = 'max_order' )

    parts <- lapply(min_order:max_order, function (size) {
      m <- utils::combn(K, size)
      list(
        mask = as.integer(colSums(matrix(2^(m - 1), nrow = size))),
        id   = as.integer(indsp_offset(K, size) + seq_len(ncol(m))),
        name = apply(matrix(lev[m], nrow = size), 2L, paste, collapse = '+'),
        size = rep(size, ncol(m)) )
    })
    return (list(
      mask     = unlist(lapply(parts, `[[`, 'mask')),
      id       = unlist(lapply(parts, `[[`, 'id')),
      name     = unlist(lapply(parts, `[[`, 'name')),
      n_groups = unlist(lapply(parts, `[[`, 'size')) ))
  }


  # Named or numbered combinations.
  n_all <- 2^K - 1
  if (is.numeric(combinations)) {
    ok <- !is.na(combinations) & combinations %% 1 == 0 & combinations >= 1 & combinations <= n_all
    if (!length(combinations) || !all(ok))
      stop_input(
        '`combinations` must be names of groups or combinations, or ',
        'whole numbers from 1 to ', n_all, ' (the combination ids).', arg = 'combinations' )
    sets <- lapply(combinations, indsp_unrank, K = K)
  }
  else if (is.character(combinations) || is.factor(combinations)) {
    combinations <- as.character(combinations)
    if (!length(combinations) || anyNA(combinations))
      stop_input('`combinations` must not be empty or contain NAs.', arg = 'combinations')
    sets <- lapply(combinations, function (s) {
      set <- indsp_parse(s, lev, seq_len(K))
      if (is.null(set))
        stop_input(
          '`combinations`: "', s, '" is not a group or a combination of ',
          'groups joined with "+". The groups are ',
          paste0('"', utils::head(lev, 10), '"', collapse = ', '),
          if (K > 10) sprintf(', and %d more', K - 10), '.', arg = 'combinations' )
      sort(set)
    })
  }
  else {
    stop_input(
      '`combinations` must be NULL, names of groups or combinations ',
      '(such as "a+b"), or combination ids.', arg = 'combinations' )
  }

  size <- lengths(sets)
  keep <- size >= min_order & size <= max_order
  sets <- sets[keep]
  if (!length(sets))
    stop_input(
      'None of `combinations` has ', min_order, ' to ', max_order, ' groups',
      if (corr) " (the combination of all the groups can't be tested with correlations)",
      '.', arg = 'combinations' )

  id   <- vapply(sets, indsp_rank, double(1), K = K)
  o    <- order(id)
  o    <- o[!duplicated(id[o])]
  sets <- sets[o]

  list(
    mask     = vapply(sets, function (s) as.integer(sum(2^(s - 1))), integer(1)),
    id       = as.integer(id[o]),
    name     = vapply(sets, function (s) paste(lev[s], collapse = '+'), ''),
    n_groups = lengths(sets) )
}

# How many combinations have fewer than `size` of K groups.
indsp_offset <- function (K, size) sum(choose(K, seq_len(size - 1L)))

# The id of a combination (sorted group positions) among all 2^K - 1.
indsp_rank <- function (set, K) {
  size <- length(set)
  r    <- 0
  prev <- 0L
  for (j in seq_len(size)) {
    v <- prev + 1L
    while (v < set[[j]]) { r <- r + choose(K - v, size - j); v <- v + 1L }
    prev <- set[[j]]
  }
  indsp_offset(K, size) + r + 1
}

# The combination (sorted group positions) with id `id`.
indsp_unrank <- function (id, K) {
  size <- 1L
  while (id > indsp_offset(K, size + 1L)) size <- size + 1L
  r    <- id - indsp_offset(K, size) - 1
  set  <- integer(size)
  prev <- 0L
  for (j in seq_len(size)) {
    v <- prev + 1L
    while (choose(K - v, size - j) <= r) { r <- r - choose(K - v, size - j); v <- v + 1L }
    set[[j]] <- v
    prev <- v
  }
  set
}

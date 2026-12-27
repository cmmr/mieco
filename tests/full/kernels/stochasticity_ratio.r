# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# stochasticity_ratio() is written from Ning et al. (2019, PNAS, Eqs. 1-15),
# Liang et al. (2020) and NST's help pages. NST (GPL-2) was run only for its
# outputs: tNST(), cNST() and nst.boot(), and taxo.null()'s null tables; its
# code was not read. The draws are in src/core/stochasticity_ratio.c.
#
# From R/stochasticity_ratio.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# stochasticity_ratio(). Internal hooks for exact comparisons:
#   null_tables  A list of n_draws null tables, each samples x features
#                (columns in counts' order), used instead of drawing them.
#   boot_draws   A list with one integer matrix per group (in the order of
#                the result's rows): n_bootstraps rows of the group's q
#                members drawn (1-based positions among its samples, in the
#                table's order), used instead of drawing them.
#   round_size   The most draws in a round (0: as memory allows): rounds
#                smaller than n_draws make the draws twice.
#------------------------------------------------------------------------------
sr_core <- function (
    counts, groups, data, metric, null_model, abundance_weighted, n_draws,
    compare, n_bootstraps, p_adjust, margin, seed, cpus,
    null_tables = NULL, boot_draws = NULL, round_size = 0L ) {

  metric     <- decay_choice(metric, c('jaccard', 'bray'), 'metric')
  null_model <- decay_choice(null_model, c('pf', 'pe', 'ff'), 'null_model')
  p_adjust   <- decay_choice(p_adjust, stats::p.adjust.methods, 'p_adjust')
  for (a in c('abundance_weighted', 'compare')) {
    v <- get(a)
    if (!isTRUE(v) && !isFALSE(v)) stop_input('`', a, '` must be TRUE or FALSE.', arg = a)
  }
  if (!is.numeric(n_draws) || length(n_draws) != 1 || !is.finite(n_draws) ||
      n_draws < 1 || n_draws %% 1 != 0 || n_draws > 1e5)
    stop_input('`n_draws` must be a whole number from 1 to 1e5.', arg = 'n_draws')
  n_draws <- as.integer(n_draws)
  if (!is.numeric(n_bootstraps) || length(n_bootstraps) != 1 || !is.finite(n_bootstraps) ||
      n_bootstraps < 1 || n_bootstraps %% 1 != 0 || n_bootstraps > 1e5)
    stop_input('`n_bootstraps` must be a whole number from 1 to 1e5.', arg = 'n_bootstraps')
  n_bootstraps <- as.integer(n_bootstraps)

  validate_counts()
  validate_margin()
  na_rule(environment(), 'counts', 'groups')
  validate_cpus()
  validate_seed()


  #--------------------------------------------------------
  # The table: numbers of at least 0, whole with abundances,
  # and no empty sample.
  #--------------------------------------------------------
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals)) stop_input('`counts` must be numeric.', arg = 'counts')
  if (anyNA(vals) || any(!is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (any(vals < 0)) stop_input('`counts` must not contain negative values.', arg = 'counts')
  if (abundance_weighted && any(vals %% 1 != 0))
    stop_input(
      '`counts` must be whole numbers (counts of individuals) with ',
      '`abundance_weighted = TRUE`: rarefy them first, with rarefy(), or use ',
      '`abundance_weighted = FALSE`.', arg = 'counts' )
  remove('vals')

  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }
  n      <- as.integer(dims[[1]])
  labels <- if (length(dn[[1]])) as.character(dn[[1]])
  if (n < 2) stop_input('`counts` must have at least two samples.', arg = 'counts')

  empty <- which(sample_totals(counts, margin) <= 0)
  if (length(empty))
    stop_input(
      if (length(empty) == 1) 'Sample ' else 'Samples ',
      name_list(if (is.null(labels)) empty else labels[empty]),
      if (length(empty) == 1) ' has' else ' have', ' no counts: remove ',
      if (length(empty) == 1) 'it' else 'them', ' first.',
      arg = 'counts', samples = if (!is.null(labels)) labels[empty] )


  #--------------------------------------------------------
  # The groups.
  #--------------------------------------------------------
  if (is.null(groups)) {
    gf  <- factor(rep.int(1L, n))
    lev <- NA_character_
  }
  else {
    gv  <- test_group_values(groups, data, n, labels, ref = '`counts`')$groups
    gf  <- droplevels(sorted_factor(gv, exclude = NULL))
    lev <- levels(gf)
  }
  G <- nlevels(gf)
  q <- as.vector(table(gf))
  if (all(q < 2))
    stop_input('No group has two or more samples, so there are no pairs to compare.', arg = 'groups')
  if (any(q < 2))
    warning(
      if (sum(q < 2) == 1) 'Group ' else 'Groups ', name_list(lev[q < 2]),
      if (sum(q < 2) == 1) ' has' else ' have',
      ' one sample, so no pairs: its ratios are NA.', call. = FALSE )

  B <- if (compare) n_bootstraps else 0L


  #--------------------------------------------------------
  # Supplied null tables and resamples (internal hooks).
  #--------------------------------------------------------
  sup <- NULL
  if (!is.null(null_tables)) {
    n_draws <- length(null_tables)
    sup <- do.call(rbind, lapply(null_tables, as.matrix))
    storage.mode(sup) <- 'double'
  }
  bsup <- NULL
  if (!is.null(boot_draws) && B > 0) {
    B    <- nrow(boot_draws[[1]])
    bsup <- unlist(lapply(seq_len(G), function (g) {
      m <- boot_draws[[g]]
      if (q[[g]] < 2) return (integer(0))
      as.vector(t(m)) - 1L
    }))
    bsup <- as.integer(bsup)
  }


  #--------------------------------------------------------
  # The draws.
  #--------------------------------------------------------
  res <- .Call(
    C_stochasticity_ratio, counts, margin, as.integer(gf) - 1L,
    as.integer(c(
      if (metric == 'jaccard') 0L else 1L, abundance_weighted,
      switch(null_model, pf = 0L, pe = 1L, ff = 2L), n_draws, B, cpus, G, 0L, round_size )),
    as.double(seed), sup, bsup )

  # Per (group, replicate): ST, NST, MST from the weighted sums.
  ratios <- function (t) {
    sw <- res$sw[t]
    st <- ifelse(sw > 0, res$s_st[t] / sw, NA_real_)
    ms <- ifelse(sw > 0, res$s_mst[t] / sw, NA_real_)
    dn <- res$s_xid[t] - res$mn[t]
    ns <- ifelse(sw > 0 & dn != 0, 1 - (res$s_xi[t] - res$mn[t]) / dn, NA_real_)
    list(st = st, nst = ns, mst = ms)
  }
  obs_t <- (seq_len(G) - 1L) * (B + 1L) + 1L
  obs   <- ratios(obs_t)

  out <- data.frame(
    group     = lev,
    n_samples = q,
    n_pairs   = as.integer(q * (q - 1) / 2),
    st        = obs$st,
    nst       = obs$nst,
    mst       = obs$mst,
    stringsAsFactors = FALSE )

  lab <- if (is.null(labels)) as.character(seq_len(n)) else labels
  pg  <- rep(seq_len(G), q * (q - 1) / 2)
  pairs <- data.frame(
    item1           = lab[res$i],
    item2           = lab[res$j],
    group           = if (is.null(groups)) rep(NA_character_, length(res$i)) else lev[pg],
    similarity      = res$sim,
    null_similarity = res$mean,
    st              = res$st,
    mst             = res$mst,
    stringsAsFactors = FALSE )


  #--------------------------------------------------------
  # Bootstrap summaries and comparisons.
  #--------------------------------------------------------
  boot <- comp <- bvals <- NULL
  if (B > 0) {
    idx   <- c('st', 'nst', 'mst')
    bvals <- stats::setNames(lapply(idx, function (ix) {
      m <- matrix(NA_real_, B + 1L, G, dimnames = list(NULL, lev))
      for (g in seq_len(G)) m[, g] <- ratios((g - 1L) * (B + 1L) + seq_len(B + 1L))[[ix]]
      m
    }), idx)

    boot <- do.call(rbind, lapply(idx, function (ix) do.call(rbind, lapply(seq_len(G), function (g) {
      v <- bvals[[ix]][, g]
      v <- v[!is.na(v)]
      qs <- if (length(v)) core_quantile(v, c(0, 0.25, 0.5, 0.75, 1)) else rep(NA_real_, 5)
      data.frame(
        group = lev[[g]], index = ix, observed = out[[ix]][[g]],
        mean = if (length(v)) core_mean(v) else NA_real_,
        sd = if (length(v) > 1) core_sd(v) else NA_real_,
        min = qs[[1]], q25 = qs[[2]], median = qs[[3]], q75 = qs[[4]], max = qs[[5]],
        stringsAsFactors = FALSE )
    }))))
    rownames(boot) <- NULL

    if (G >= 2) {
      pr   <- utils::combn(G, 2)
      comp <- do.call(rbind, lapply(idx, function (ix) {
        d <- data.frame(
          index = ix, group1 = lev[pr[1, ]], group2 = lev[pr[2, ]],
          difference = out[[ix]][pr[1, ]] - out[[ix]][pr[2, ]],
          p_value = NA_real_, stringsAsFactors = FALSE )
        for (k in seq_len(ncol(pr)))
          d$p_value[[k]] <- sr_boot_p(bvals[[ix]][, pr[1, k]], bvals[[ix]][, pr[2, k]], d$difference[[k]])
        d$p_adjusted <- core_p_adjust(d$p_value, p_adjust)
        d
      }))
      rownames(comp) <- NULL
    }
  }

  attr(out, 'metric') <- if (abundance_weighted) c(jaccard = 'ruzicka', bray = 'bray')[[metric]]
                         else c(jaccard = 'jaccard', bray = 'sorensen')[[metric]]
  attr(out, 'null_model')         <- null_model
  attr(out, 'abundance_weighted') <- abundance_weighted
  attr(out, 'n_draws')            <- n_draws
  attr(out, 'n_bootstraps')       <- if (B > 0) B
  attr(out, 'p_adjust')           <- if (!is.null(comp)) p_adjust
  attr(out, 'pairs')              <- pairs
  attr(out, 'bootstrap')          <- boot
  attr(out, 'comparisons')        <- comp
  attr(out, 'bootstrap_values')   <- bvals

  new_mieco(
    out, 'stochasticity_ratio', base = 'data.frame',
    plots = if (B > 0) c('bar', 'box') else 'bar' )
}

# For tests: the first `n` null tables stochasticity_ratio() draws for a
# table (samples x features) with `seed`, as matrices.
sr_null_tables <- function (counts, null_model = 'pf', abundance_weighted = TRUE, n = 1L, seed = 0L) {
  counts <- as.matrix(counts)
  storage.mode(counts) <- 'double'
  .Call(
    C_stochasticity_ratio, counts, 1L, integer(nrow(counts)),
    as.integer(c(0L, abundance_weighted, switch(null_model, pf = 0L, pe = 1L, ff = 2L),
                 n, 0L, 1L, 1L, n, 0L)),
    as.double(seed), NULL, NULL )
}

# The bootstrap p-value of two groups' values (each with the observed value
# first): twice the share of all pairs (a, b) whose difference a - b is 0 or
# of the other sign than the observed difference d, at most 1; 1 when d = 0
# or there are no values. NST's one-tailed p.count is the share.
sr_boot_p <- function (v1, v2, d) {
  v1 <- v1[!is.na(v1)]
  v2 <- sort(v2[!is.na(v2)])
  if (!length(v1) || !length(v2) || is.na(d) || d == 0) return (if (is.na(d)) NA_real_ else 1)
  n2 <- length(v2)
  # Pairs with a <= b (d > 0) or a >= b (d < 0).
  cnt <- if (d > 0) sum(n2 - findInterval(v1, v2, left.open = TRUE))
         else sum(findInterval(v1, v2))
  min(1, 2 * cnt / (as.double(length(v1)) * n2))
}

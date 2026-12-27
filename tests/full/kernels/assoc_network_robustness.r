# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The robustness and vulnerability of an association network, written from
# the papers cited below. The implementations (Yuan et al.'s scripts and
# ggClusterNet, unlicensed; igraph, GPL) were run for their outputs only;
# none of their source was read. See plans/network_roles.md and
# src/core/network_robustness.c.
#
# From R/assoc_network_robustness.r, for the tests alone: README.md, here.

# assoc_network_robustness(), with an internal hook: `orders`, a matrix of
# removal orders (one column per draw, of the linked features' positions in
# net$nodes, 1-based), replacing the random ones (for exact comparisons
# with other software).
network_robustness_core <- function (
    net, counts = NULL, removal = 'random', fractions = seq(0.05, 1, by = 0.05),
    n_draws = 100L, weighted = TRUE, margin = 1L, natural_connectivity = TRUE,
    seed = 0L, cpus = n_cpus(), orders = NULL ) {

  #--------------------------------------------------------
  # Arguments.
  #--------------------------------------------------------
  network_check(net)
  removal <- network_choice(removal, c('random', 'degree', 'betweenness', 'keystone'), 'removal')

  if (!is.numeric(fractions) || length(fractions) < 1L || anyNA(fractions) ||
      any(fractions < 0) || any(fractions > 1))
    stop_input('`fractions` must be numbers from 0 to 1.', arg = 'fractions')
  fractions <- sort(unique(as.double(fractions)))

  if (!is.numeric(n_draws) || length(n_draws) != 1L || !is.finite(n_draws) ||
      n_draws < 1 || n_draws %% 1 != 0 || n_draws > 1e7)
    stop_input('`n_draws` must be a whole number from 1 to 1e7.', arg = 'n_draws')
  n_draws <- as.integer(n_draws)

  if (!is.logical(weighted) || length(weighted) != 1L || is.na(weighted))
    stop_input('`weighted` must be TRUE or FALSE.', arg = 'weighted')

  if (!is.logical(natural_connectivity) || length(natural_connectivity) != 1L ||
      is.na(natural_connectivity))
    stop_input('`natural_connectivity` must be TRUE or FALSE.', arg = 'natural_connectivity')

  validate_seed()
  validate_cpus()

  feats <- net$nodes$feature
  e     <- net$edges
  g     <- network_linked(feats, e$from, e$to)
  n     <- length(g$nodes)
  if (n == 0L) stop_input('The network has no edges.')


  #--------------------------------------------------------
  # Each linked feature's weight: its mean relative abundance.
  #--------------------------------------------------------
  b <- rep(1, n)
  if (weighted) {
    if (is.null(counts))
      stop_input(
        '`weighted = TRUE` needs `counts`, the table the network was made ',
        'from, for the features\' mean relative abundances.', arg = 'weighted' )
    ab <- feature_mean_rel(counts, margin, cpus)
    if (is.null(ab$features) || !all(feats[g$nodes] %in% ab$features))
      stop_input(
        '`counts` must have every feature of the network that has edges, ',
        'with the same names.', arg = 'counts' )
    b <- ab$mean[match(feats[g$nodes], ab$features)]
  }


  #--------------------------------------------------------
  # Removal orders: random (in C), or one targeted order.
  #--------------------------------------------------------
  if (removal != 'random') {
    nd  <- net$nodes[g$nodes, , drop = FALSE]
    key <- switch(
      removal,
      degree      = list(-nd$degree),
      betweenness = list(-nd$betweenness),
      keystone    = {
        if (is.null(nd$role) || all(is.na(nd$within_module)))
          stop_input(
            '`removal = "keystone"` needs the Zi-Pi roles of a network made ',
            'with `clusters = "greedy"`.', arg = 'removal' )
        ks <- !is.na(nd$role) & nd$role != 'peripheral'
        list(!ks, ifelse(ks, -nd$within_module, 0), -nd$degree)
      } )
    orders  <- matrix(do.call(order, c(key, list(seq_len(n)))), ncol = 1L)
    n_draws <- 1L
  }
  else if (!is.null(orders)) {
    orders  <- matrix(match(orders, g$nodes), nrow = n)
    n_draws <- ncol(orders)
  }

  # The numbers removed: those asked for, and none and all (for the area).
  k_frac <- as.integer(round(fractions * n))
  k_all  <- sort(unique(c(0L, k_frac, n)))
  nc     <- natural_connectivity

  res <- .Call(
    C_network_robustness, n, g$from - 1L, g$to - 1L,
    as.double(pmin(pmax(e$association, -1), 1)), as.double(b), k_all,
    if (is.null(orders)) NULL else orders - 1L, n_draws, seed, nc, cpus )

  idx  <- match(k_frac, k_all)
  surv <- res[[1]][idx, , drop = FALSE]
  lcc  <- res[[2]][idx, , drop = FALSE]
  nat  <- if (nc) res[[3]][idx, , drop = FALSE] else matrix(NA_real_, length(idx), n_draws)
  nat[is.nan(nat)] <- NA_real_

  row_sd <- function (m) if (n_draws < 2L) rep(NA_real_, nrow(m)) else core_row_sds(m)
  out <- data.frame(
    fraction                = fractions,
    n_removed               = k_frac,
    surviving               = core_row_means(surv),
    surviving_sd            = row_sd(surv),
    lcc_fraction            = core_row_means(lcc),
    lcc_fraction_sd         = row_sd(lcc),
    natural_connectivity    = core_row_means(nat),
    natural_connectivity_sd = row_sd(nat) )

  # The robustness index: the area under the mean surviving fraction, over
  # [0, 1], from no node removed to all removed.
  xs   <- c(0, fractions, 1)
  ys   <- core_row_means(res[[1]])[match(c(0L, k_frac, n), k_all)]
  keep <- !duplicated(xs)
  xs   <- xs[keep]
  ys   <- ys[keep]
  area <- core_sum(diff(xs) * (ys[-1] + ys[-length(ys)]) / 2)

  half <- which(abs(fractions - 0.5) < 1e-12)

  out <- new_mieco(out, 'network_robustness', base = 'data.frame')
  attr(out, 'method')     <- 'assoc_network_robustness'
  attr(out, 'removal')    <- removal
  attr(out, 'weighted')   <- weighted
  attr(out, 'n_draws')    <- n_draws
  attr(out, 'robustness') <- area
  if (length(half)) attr(out, 'robustness_half') <- out$surviving[[half[[1]]]]
  attr(out, 'draws') <- unname(surv)
  set_mieco(out, title = title_of('Robustness', mieco_title(net)))
}

# Stops unless `net` is a network from assoc_network().
network_check <- function (net) {
  if (!is_mieco(net, 'network') || !is.list(net) ||
      !is.data.frame(net$nodes) || !is.data.frame(net$edges))
    stop_input('`net` must be a network from assoc_network().', arg = 'net')
  invisible(net)
}

# The features with edges, as positions in `feats` (in its order), and the
# edges between them as 1-based positions among those.
network_linked <- function (feats, from, to) {
  nodes <- which(feats %in% c(from, to))
  list(nodes = nodes, from = match(from, feats[nodes]), to = match(to, feats[nodes]))
}

# Each feature's mean relative abundance (its share of each sample's total,
# averaged over the samples with a non-zero total), prevalence (samples it
# is in) and names.
feature_mean_rel <- function (counts, margin = 1L, cpus = n_cpus()) {

  validate_counts()
  validate_margin()

  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals) && !is.logical(vals) || !all(is.finite(vals)) || any(vals < 0))
    stop_input('`counts` must have non-negative, finite values.', arg = 'counts')
  remove('vals')

  res <- .Call(C_feature_rel_stats, counts, margin, cpus)
  dn  <- switch(
    get_matrix_package(counts),
    base   = dimnames(counts),
    slam   = counts$dimnames,
    Matrix = counts@Dimnames )
  f   <- if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]])
  s   <- if (length(dn[[margin]]))      as.character(dn[[margin]])
  list(
    features  = f,
    samples   = s,
    mean      = res[[1]],
    n_present = res[[2]],
    totals    = res[[3]] )
}

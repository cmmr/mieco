# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# An association network's properties against random networks, as the MENA
# pipeline reports them. The random graphs are a C port of NetworkX's
# random_reference() and gnm_random_graph() (BSD-3), and the small-world
# coefficient follows NetworkX's sigma(); igraph (GPL) was run for its
# outputs only. See plans/network_null_models.md and src/core/network_random.c.
#
# From R/assoc_network_random.r, for the tests alone: README.md, here.

# assoc_network_random(), with an internal hook: `edges = TRUE` adds each
# network's edges (the observed first, then the random ones; matrices of
# the linked features' positions) as attribute `edges`, for the tests.
network_random_core <- function (
    net, n_random = 100L, model = 'rewire', n_swaps = 10L, connected = FALSE,
    seed = 0L, cpus = n_cpus(), edges = FALSE ) {

  #--------------------------------------------------------
  # Arguments.
  #--------------------------------------------------------
  network_check(net)
  model <- network_choice(model, c('rewire', 'gnm'), 'model')

  if (!is.numeric(n_random) || length(n_random) != 1L || !is.finite(n_random) ||
      n_random < 1 || n_random %% 1 != 0 || n_random > 1e7)
    stop_input('`n_random` must be a whole number from 1 to 1e7.', arg = 'n_random')
  n_random <- as.integer(n_random)

  if (!is.numeric(n_swaps) || length(n_swaps) != 1L || !is.finite(n_swaps) ||
      n_swaps < 1 || n_swaps %% 1 != 0 || n_swaps > 1e6)
    stop_input('`n_swaps` must be a whole number from 1 to 1e6.', arg = 'n_swaps')
  n_swaps <- as.integer(n_swaps)

  if (!is.logical(connected) || length(connected) != 1L || is.na(connected))
    stop_input('`connected` must be TRUE or FALSE.', arg = 'connected')
  if (connected && model == 'gnm')
    stop_input('`connected = TRUE` is for `model = "rewire"` only.', arg = 'connected')

  validate_seed()
  validate_cpus()

  feats <- net$nodes$feature
  e     <- net$edges
  g     <- network_linked(feats, e$from, e$to)
  n     <- length(g$nodes)
  m     <- length(g$from)
  if (m == 0L) stop_input('The network has no edges.', arg = 'net')
  if (model == 'rewire' && (n < 4L || m < 2L))
    stop_input(
      'Rewiring needs a network of at least 4 features with edges and 2 ',
      'edges; this one has ', n, ' and ', m, '. Use `model = "gnm"`.', arg = 'net' )


  #--------------------------------------------------------
  # The observed network's properties and the random
  # networks', in C.
  #--------------------------------------------------------
  res <- .Call(
    C_network_random, n, as.integer(g$from - 1L), as.integer(g$to - 1L),
    if (model == 'rewire') 0L else 1L, n_random, n_swaps, connected,
    as.integer(seed), cpus, isTRUE(edges) )

  props <- c('modularity', 'clustering_coefficient', 'transitivity', 'average_path_length')
  obs   <- res[[1]][1L, ]
  rand  <- res[[1]][-1L, , drop = FALSE]
  dimnames(rand) <- list(NULL, props)

  mu <- core_col_means(rand)
  sd <- if (n_random > 1L) core_col_sds(rand) else rep(NA_real_, 4L)
  z  <- perm_z(obs, rand)
  p  <- vapply(seq_along(props), function (j)
    perm_p(obs[[j]] - mu[[j]], rand[, j] - mu[[j]], 'two.sided'), numeric(1))

  out <- data.frame(
    property    = props,
    observed    = obs,
    random_mean = mu,
    random_sd   = sd,
    z           = z,
    p_value     = p,
    stringsAsFactors = FALSE )

  # Small-world sigma (NetworkX's sigma()): transitivity and path length.
  sig <- (obs[[3]] / mu[[3]]) / (obs[[4]] / mu[[4]])

  out <- new_mieco(out, 'network_random', base = 'data.frame')
  attr(out, 'method')   <- 'assoc_network_random'
  attr(out, 'model')    <- model
  attr(out, 'n_random') <- n_random
  if (model == 'rewire') {
    attr(out, 'n_swaps')   <- n_swaps
    attr(out, 'connected') <- connected
  }
  attr(out, 'n_nodes') <- n
  attr(out, 'n_edges') <- m
  attr(out, 'sigma')   <- if (is.finite(sig)) sig else NA_real_
  attr(out, 'random')  <- rand
  if (isTRUE(edges)) attr(out, 'edges') <- res[[2]]
  set_mieco(out, title = title_of('Random Networks', mieco_title(net)))
}

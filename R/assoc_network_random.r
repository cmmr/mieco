# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# An association network's properties against random networks, as the MENA
# pipeline reports them. The random graphs are a C port of NetworkX's
# random_reference() and gnm_random_graph() (BSD-3), and the small-world
# coefficient follows NetworkX's sigma(); igraph (GPL) was run for its
# outputs only. See plans/network_null_models.md and src/core/network_random.c.



#' Network Properties Against Random Networks
#'
#' Compares an association network's modularity, clustering and path
#' length with those of random networks of the same size: networks rewired
#' with every feature's number of edges kept (Maslov & Sneppen 2002), as
#' the MENA pipeline does (Deng et al. 2012), or Erdős-Rényi networks with
#' the same numbers of features and edges. Each property is reported as
#' observed against the random networks' mean and standard deviation, with
#' a z-score, as papers report them ("modularity 0.75 against 0.41 ± 0.01
#' in random networks"), with the small-world coefficient \eqn{\sigma}
#' (Humphries & Gurney 2008).
#'
#' @param net  An association network from [assoc_network()].
#'
#' @param n_random  How many random networks. Default `100`, as MENA.
#'
#' @param model  How the random networks are made: `'rewire'` (the
#'        default), by swapping the ends of pairs of edges, which keeps
#'        every feature's degree (NetworkX's `random_reference()`); or
#'        `'gnm'`, Erdős-Rényi networks with the same numbers of features
#'        and edges (NetworkX's `gnm_random_graph()`, igraph's
#'        `sample_gnm()`).
#'
#' @param n_swaps  For `'rewire'`: how many times each edge is rewired, on
#'        average (NetworkX's `niter`). Default `10`.
#'
#' @param connected  For `'rewire'`: if `TRUE`, a swap that would cut the
#'        network apart is undone, so the random networks have the
#'        observed network's components or fewer (NetworkX's
#'        `connectivity`). Default `FALSE`. Slower: each swap is checked by
#'        a search.
#'
#' @param seed  An integer seed for the random networks. Default `0L`.
#'
#' @param cpus  How many threads to use (one random network each). Results
#'        are the same for any number.
#'
#' @return A data frame, a mieco result of kind `network_random` (see
#'   [mieco]), one row per property: `property`, `observed` (of the
#'   network, unweighted), `random_mean` and `random_sd` (over the random
#'   networks), `z` (\eqn{(observed - mean) / sd}) and `p_value`. The
#'   properties:
#'
#'   * `modularity`: Newman's modularity of the clusters found by the
#'     greedy algorithm of [assoc_network()] (`clusters = 'greedy'`), with
#'     every edge weighing 1.
#'   * `clustering_coefficient`: the mean of the nodes' local clustering
#'     coefficients (the share of a node's pairs of neighbours that are
#'     neighbours), over the nodes with two neighbours or more.
#'   * `transitivity`: three times the triangles over the connected
#'     triples (the global clustering coefficient).
#'   * `average_path_length`: the mean number of edges on the shortest
#'     path between two features, over the pairs joined by a path.
#'
#'   Attributes: `method` (`"assoc_network_random"`), `model`, `n_random`,
#'   `n_swaps` and `connected` (for `'rewire'`), `n_nodes` and `n_edges`
#'   (of the network compared), `sigma` (the small-world coefficient, see
#'   **Details**), and `random` (a matrix of each random network's
#'   properties: one row per network, one column per property). Its title
#'   is "Random Networks of" the network's title.
#'
#'   `plot()` draws the random networks' values with the observed ones
#'   ([plot_null()]; see [network_random_plots]).
#'
#' @details
#' **The network compared** is the network's features with at least one
#' edge, as in MENA's networks, and its edges, unweighted: each edge counts
#' 1, whatever its association. So `observed` can differ from the weighted
#' `clustering_coefficient`, `average_path_length` and `modularity` of
#' `net$global`, which use the edges' weights and lengths (and count every
#' feature).
#'
#' **Rewiring** (NetworkX's `random_reference()`): each of `n_swaps`
#' \eqn{\times} the number of edges iterations draws two edges \eqn{(a, b)}
#' and \eqn{(c, d)} at random (each edge as one of its two ends, so every
#' end equally likely) and replaces them with \eqn{(a, d)} and \eqn{(c,
#' b)}, unless the four nodes are not all different or either new edge
#' already exists; it gives up after \eqn{\lfloor 2m / (n - 1) \rfloor}
#' such tries (for \eqn{n} features and \eqn{m} edges), as NetworkX does,
#' or after 100 times as many draws (a network in which no swap is
#' possible, such as a star, would otherwise draw for ever). Needs 4
#' features and 2 edges or more. **Erdős-Rényi** (`gnm_random_graph()`):
#' pairs of features drawn uniformly until \eqn{m} distinct ones are
#' edges.
#'
#' **Tests.** `p_value` is two-sided: the share of the random networks, with
#' the observed one, whose value is at least as far from the random mean as
#' the observed value, \eqn{(b + 1) / (n_{random} + 1)}. `z` is `NA` when the
#' random values don't vary (as when no swap is possible).
#'
#' **Small-world coefficient** (Humphries & Gurney 2008, as NetworkX's
#' `sigma()`): \eqn{\sigma = (C / C_r) / (L / L_r)}, with \eqn{C} the
#' transitivity, \eqn{L} the average path length, and \eqn{C_r},
#' \eqn{L_r} their means over the random networks. A network with
#' \eqn{\sigma > 1} is commonly called small-world. `NA` when \eqn{C_r} is
#' 0.
#'
#' **Random streams.** Random network \eqn{b} is drawn from its own random
#' stream, so results are the same for any `cpus`; they differ from
#' NetworkX's and igraph's, whose random numbers differ, but have the same
#' distribution (tested over 1,000 networks).
#'
#' **Size.** Each random network takes about \eqn{O(n (n + m))} time for
#' its paths and \eqn{O(n m)} for its clusters, and they are split over
#' `cpus` threads: 100 random networks of 500 features and 2,000 edges take
#' about 3 seconds on 4 threads, and of 1,000 features and 4,000 edges about
#' 9. `connected = TRUE` adds a search per swap: about 5 times as long.
#'
#' **Differences from NetworkX** (3.7): `random_reference()` draws its
#' second edge end from a list of neighbours in the order edges were
#' added; here, from the edge ends directly (the same distribution).
#' Its iterations have no cap on draws. `sigma()` raises an error for a
#' network that is not connected; here the path length is over the pairs
#' joined by a path.
#'
#' @references
#' `r mieco_refs('maslov2002', 'erdos1959', 'humphries2008', 'hagberg2008', 'newman2006', 'clauset2004', 'deng2012')`
#'
#' @seealso [assoc_network()], [assoc_rmt()], [assoc_network_robustness()].
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 30), 60, 30)
#'     for (g in 0:2) basis[, g * 8 + 1:8] <- basis[, g * 8 + 1:8] + rnorm(60)
#'     counts <- matrix(
#'       rpois(1800, exp(basis + 3)), 60, 30,
#'       dimnames = list(NULL, paste0('OTU', 1:30)) )
#'     net <- assoc_network(assoc_pearson(counts, norm = 'log'), threshold = 0.4)
#'
#'     rn <- assoc_network_random(net, n_random = 50)
#'     rn
#'     attr(rn, 'sigma')
#'     plot(rn)
#'
#'     # Erdos-Renyi networks with as many features and edges.
#'     assoc_network_random(net, n_random = 50, model = 'gnm')
#'
assoc_network_random <- function (
    net, n_random = 100L, model = 'rewire', n_swaps = 10L, connected = FALSE,
    seed = 0L, cpus = n_cpus() ) {
  mieco_begin('assoc_network_random')

  network_random_core(
    net = net, n_random = n_random, model = model, n_swaps = n_swaps,
    connected = connected, seed = seed, cpus = cpus )
}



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



# The header of print().
network_random_label <- function (x) {
  title <- plot_title(x, 'Random Networks')
  sig   <- attr(x, 'sigma', exact = TRUE)
  if (is.null(sig)) return (title)
  c(title, sprintf(
    '%d features, %d edges against %s; small-world sigma %s',
    as.integer(attr(x, 'n_nodes', exact = TRUE)), as.integer(attr(x, 'n_edges', exact = TRUE)),
    network_random_what(x), plot_num(sig) ))
}

# "100 rewired networks (10 swaps per edge)".
network_random_what <- function (x) {
  nr <- attr(x, 'n_random', exact = TRUE)
  if (identical(attr(x, 'model', exact = TRUE), 'gnm'))
    sprintf('%d Erdos-Renyi networks', nr)
  else sprintf(
    '%d rewired networks (%d swaps per edge%s)', nr, attr(x, 'n_swaps', exact = TRUE),
    if (isTRUE(attr(x, 'connected', exact = TRUE))) ', kept connected' else '' )
}



#' Plots of a Comparison with Random Networks
#'
#' `plot()` of an [assoc_network_random()] result draws [plot_null()]: for
#' each property, a histogram of the random networks' values, with a line
#' at the observed network's.
#'
#' @section Arguments:
#' Given to `plot()` or to [plot_null()], after `x`:
#'
#' * `which`: which properties to draw, one or more of `'modularity'`,
#'   `'clustering_coefficient'`, `'transitivity'` and
#'   `'average_path_length'` (default all four, in a grid).
#' * `...`: passed on to [graphics::hist()], such as `main`, `sub`,
#'   `caption`, `col` or `breaks`.
#'
#' @details
#' Each panel's title is the property, with its z-score and p-value; the
#' plot's title is the result's (see [mieco]), its subtitle the small-world
#' coefficient \eqn{\sigma}, and its caption how the random networks were
#' made. The x axis spans the random values and the observed one.
#'
#' @return `x`, invisibly.
#'
#' @seealso [assoc_network_random()], [mieco_plots]
#'
#' @name network_random_plots
#' @examples
#'     set.seed(1)
#'     basis <- matrix(rnorm(60 * 30), 60, 30)
#'     for (g in 0:2) basis[, g * 8 + 1:8] <- basis[, g * 8 + 1:8] + rnorm(60)
#'     counts <- matrix(rpois(1800, exp(basis + 3)), 60, 30,
#'                      dimnames = list(NULL, paste0('OTU', 1:30)))
#'     net <- assoc_network(assoc_pearson(counts, norm = 'log'), threshold = 0.4)
#'     rn  <- assoc_network_random(net, n_random = 50)
#'     plot(rn)
#'     plot_null(rn, which = 'modularity')
#'
NULL


# Draws an assoc_network_random() result (see ?network_random_plots).
plot_mieco_network_random <- function (
    x, which = c('modularity', 'clustering_coefficient', 'transitivity', 'average_path_length'), ... ) {

  args  <- list(...)
  props <- c('modularity', 'clustering_coefficient', 'transitivity', 'average_path_length')
  if (!is.character(which) || length(which) < 1L || anyNA(which) || !all(which %in% props))
    stop_input('`which` must name one or more of ', paste0('"', props, '"', collapse = ', '), '.', arg = 'which')
  which <- unique(which)
  labs  <- c(
    modularity = 'Modularity', clustering_coefficient = 'Clustering coefficient',
    transitivity = 'Transitivity', average_path_length = 'Average path length' )

  rand  <- attr(x, 'random', exact = TRUE)
  df    <- as.data.frame(unclass(x))
  title <- plot_arg(args, 'main', plot_title(x, 'Random Networks'))
  sub   <- plot_arg(args, 'sub', sprintf('Small-world sigma = %s', plot_num(attr(x, 'sigma', exact = TRUE))))
  cap   <- plot_arg(args, 'caption', sprintf(
    '%s; red lines: the network (%d features, %d edges)', plot_capitalise(network_random_what(x)),
    as.integer(attr(x, 'n_nodes', exact = TRUE)), as.integer(attr(x, 'n_edges', exact = TRUE)) ))
  args  <- plot_drop(args, c('main', 'sub', 'caption'))
  multi <- length(which) > 1L

  if (multi) {
    # The panels in a grid, under one title with the subtitle under it,
    # and over one caption, in the outer margins.
    ann <- !isFALSE(args[['ann']])
    ts  <- plot_text_par(args, 'sub')
    tc  <- plot_caption_par()
    sh  <- if (ann && plot_has_text(sub)) 1.2 * ts$cex else 0
    ch  <- if (ann && plot_has_text(cap)) 0.5 + 1.1 * tc$cex else 0
    nc  <- if (length(which) > 2L) 2L else length(which)
    old <- graphics::par(
      mfrow = c(ceiling(length(which) / nc), nc), oma = c(ch, 0, 2.5 + sh, 0) )
    on.exit(graphics::par(old))
  }

  for (w in which) {
    i    <- match(w, df$property)
    v    <- rand[, w]
    v    <- v[is.finite(v)]
    obs  <- df$observed[[i]]
    brk  <- graphics::hist(v, breaks = plot_arg(args, 'breaks', 'Sturges'), plot = FALSE)$breaks
    head <- sprintf('%s: z = %s, p = %s', labs[[w]], plot_num(df$z[[i]]), plot_p(df$p_value[[i]]))
    plot_do(
      graphics::hist, c(list(v), args),
      list(
        main = if (multi) head else title,
        sub  = if (!multi) sub, caption = if (!multi) cap,
        xlab = labs[[w]], xlim = range(brk, if (is.finite(obs)) obs),
        col = 'grey85', border = 'grey45', las = 1 ))
    if (w == which[[1]]) x0 <- plot_outer_left()
    if (is.finite(obs)) graphics::abline(v = obs, col = PLOT_HIGHLIGHT, lwd = 2)
  }

  if (multi) {
    graphics::mtext(title, side = 3, outer = TRUE, line = 0.5 + sh, font = 2, cex = 1.2, adj = 0, at = x0)
    if (sh > 0)
      graphics::mtext(sub, side = 3, outer = TRUE, line = 0.3, adj = 0, at = x0,
                      cex = ts$cex, font = ts$font, col = ts$col )
    if (ch > 0)
      graphics::mtext(cap, side = 1, outer = TRUE, line = 0.1, adj = 0, at = x0,
                      cex = tc$cex, font = tc$font, col = tc$col )
  }

  invisible(x)
}

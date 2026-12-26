# (Validation tier. The build tier's tests/full/build/test-native_network.r has every
# argument, error and awkward input.)

# Association networks by name in the C core against the R functions, over random
# tables and arguments: 4,500 calls. Each must give the same object to the last bit, or
# the same error, and the same warnings and messages.
source('../native_forms.r', local = TRUE)
set.seed(20261228)
may   <- function (p = 0.3) runif(1) < p
one   <- function (...) pick(list(...))[[1L]]
quiet <- function (x) suppressWarnings(suppressMessages(x))

# Associations of a random table, of any kind.
assocs <- function (x = native_random(n = pick(c(5, 8, 12, 24)), D = pick(c(3:8, 12, 15, 25, 40)), faults = 0)) {
  clust <- if (may(0.2)) 'average'
  r <- switch(pick(1:7),
    quiet(assoc_pearson(x, norm = 'percent')), quiet(assoc_spearman(x)), if (ncol(x) > 3) quiet(sparcc(x + 1, n_draws = 2, permutations = 3)) else rho_p(x + 1), rho_p(x + 1), quiet(stats::cor(x + rnorm(length(x)))),
    quiet(secom_spearman(x + 1, n_splits = 2, n_thresholds = 5)), quiet(assoc_pearson(x + 1, norm = 'log')))
  if (is.null(clust) || !inherits(r, 'dist') || anyNA(r)) return (r)
  quiet(assoc_pearson(x + 1, norm = 'clr', clust = clust))
}
network_args <- function () {
  a <- list(threshold = pick(c(0, 0.2, 0.3, 0.5, 0.8)))
  if (may(0.2)) a$threshold <- one('auto', 'rmt', NULL, 1)
  if (may()) a$sign            <- pick(c('signed', 'unsigned', 'positive'))
  if (may()) a$clusters        <- pick(c('greedy', 'none'))
  if (may()) a$hubs            <- pick(c('degree', 'betweenness', 'closeness', 'eigenvector'), pick(1:4))
  if (may()) a$hub_quantile    <- pick(c(0, 0.5, 0.9, 1))
  if (may()) a$weighted_degree <- TRUE
  if (may()) a$role_cutoffs    <- c(pick(c(0, 1, 2)), pick(c(0, 0.3, 0.6)))
  if (may(0.15)) a$alpha       <- pick(c(0.05, 0.5))
  if (may(0.15)) a$p_adjust    <- pick(stats::p.adjust.methods)
  a
}
network <- function (r = assocs()) {
  a <- network_args()
  a$threshold <- pick(c(0, 0.2, 0.4)); a$alpha <- NULL
  quiet(do.call(assoc_network, c(list(r), a)))
}

native_sweep(function () c(list('assoc_network', x = assocs()), network_args()), 1500)

native_sweep(function () {
  a <- list('assoc_rmt', x = assocs(native_random(n = pick(c(12, 24, 40)), D = pick(c(9, 12, 15, 25, 40, 60)), faults = 0)))
  if (may(0.5)) a$thresholds <- one(seq(0, 0.6, 0.05), 0.4, c(0.9, 0.1), 0)
  if (may(0.5)) a$unfold     <- pick(c('spline', 'gaussian'))
  if (may())    a$alpha      <- pick(c(0.05, 0.5))
  a
}, 600)

native_sweep(function () {
  net <- network()
  fn  <- pick(c('assoc_network_random', 'assoc_network_robustness', 'assoc_network_vulnerability'))
  a   <- list(fn, net = net)
  if (fn == 'assoc_network_vulnerability') { if (may(0.5)) a$lengths <- pick(c('hops', 'distance')); return (a) }
  if (may()) a$seed <- pick(1:9)
  if (fn == 'assoc_network_random') {
    a$n_random <- pick(c(1, 3, 10))
    if (may()) a$model     <- pick(c('rewire', 'gnm'))
    if (may()) a$n_swaps   <- pick(c(1, 3))
    if (may()) a$connected <- TRUE
    return (a)
  }
  a$n_draws <- pick(c(1, 2, 5))
  if (may(0.7)) a$removal   <- pick(c('random', 'degree', 'betweenness', 'keystone'))
  if (may(0.5)) a$fractions <- one(c(0.5, 0.1), seq(0, 1, 0.1), 1, runif(5), 0)
  if (may())    a$natural_connectivity <- FALSE
  if (may(0.7)) a$weighted <- FALSE
  if (is.null(a$weighted) || may(0.2)) {
    x <- matrix(rpois(6 * nrow(net$nodes), 9), 6, dimnames = list(NULL, sample(net$nodes$feature)))
    if (may()) { a$counts <- native_formed(t(x)); a$margin <- 2L } else a$counts <- native_formed(x)
  }
  a
}, 1000)

native_sweep(function () {
  x <- native_random(faults = 0.02)
  n <- nrow(x)
  a <- list('assoc_cohesion', counts = native_formed(x), n_draws = pick(c(1, 2, 5)))
  if (may()) { a$counts <- native_formed(t(x)); a$margin <- 2L }
  if (may(0.4)) a$null_model    <- pick(c('taxa_shuffle', 'row_shuffle'))
  if (may())    a$persistence   <- pick(c(0, 0.5, 0.9))
  if (may())    a$min_abundance <- pick(c(0.01, 0.1))
  if (may())    a$seed          <- pick(1:9)
  if (may() && ncol(x) > 2 && !anyNA(x) && all(x >= 0 & is.finite(x))) a$x <- one(quiet(assoc_spearman(x[, -1L, drop = FALSE] + 1L)), quiet(assoc_pearson(x + 1L)), stats::cor(x + rnorm(length(x))))
  if (may(0.4)) {
    g <- rep_len(c('b', 'a', if (may(0.3)) 'c'), n)
    if (may()) g[sample.int(n, 1L)] <- NA
    if (may(0.5) && !is.null(rownames(x))) { a$data <- data.frame(s = g, row.names = rownames(x)); a$split <- 's' } else a$split <- g
  }
  a
}, 700)

native_sweep(function () {
  x <- native_random(n = pick(c(8, 12, 24)), D = pick(c(3:8, 12)), faults = 0) + 1L
  if (is.null(colnames(x))) colnames(x) <- paste0('t', seq_len(ncol(x)))
  y <- x[, sample(ncol(x)), drop = FALSE] + rpois(length(x), 3)
  f <- pick(list(assoc_pearson, assoc_spearman, function (v) secom_pearson(v, n_splits = 2, n_thresholds = 5), if (ncol(x) > 3) function (v) sparcc(v, n_draws = 2) else assoc_pearson))[[1L]]
  r <- quiet(f(x)); s <- quiet(f(y))
  if (may()) {
    a <- list('assoc_network_diff', x = r, y = s)
    if (may(0.5)) a$alpha     <- pick(c(0.1, 0.9))
    if (may())    a$p_adjust  <- pick(stats::p.adjust.methods)
    if (may())    a$n_samples <- one(5, c(10, 20))
    return (a)
  }
  if (anyNA(r) || anyNA(s)) return (list('assoc_network_diff', x = r, y = s))
  a <- list('assoc_network_compare', x = quiet(assoc_network(r, threshold = 0.2)), y = quiet(assoc_network(s, threshold = 0.2)), permutations = pick(c(0, 3, 19)))
  if (may()) a$quantile <- pick(c(0, 0.5, 1))
  if (may()) a$seed     <- pick(1:9)
  if (may() && attr(r, 'method') != 'sparcc') {
    a$counts       <- native_formed(x)
    a$groups       <- rep_len(c('p', 'q'), nrow(x))
    a$permutations <- 3
    a$network_args <- list(threshold = 0.2)
    a$assoc_args   <- if (startsWith(attr(r, 'method'), 'assoc')) list(norm = pick(c('percent', 'none'))) else list()
    if (may()) a$p_adjust <- 'holm'
  }
  a
}, 700)

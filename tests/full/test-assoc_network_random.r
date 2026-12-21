#test_that("assoc_network_random", {

  # assoc_network_random(): the observed properties against igraph's, the
  # random networks' against NetworkX's over 1,000 networks
  # (data-raw/expected/network_random.r, .py), the generators' invariants,
  # base-R versions of the summaries, edge cases, determinism and argument
  # checks.

  ref <- readRDS(file.path('expected', 'network_random.rds'))

  # A network from an edge list (all nodes with edges).
  edge_net <- function (n, ed) {
    m <- diag(n)
    m[ed] <- m[ed[, 2:1, drop = FALSE]] <- 0.8
    dimnames(m) <- list(paste0('v', 1:n), paste0('v', 1:n))
    assoc_network(m, threshold = 0.1, cpus = 1)
  }

  # An edge list's degrees, and whether it has loops or duplicates.
  degrees <- function (ed, n) tabulate(c(ed), n)
  simple  <- function (ed) all(ed[, 1] != ed[, 2]) &&
    !anyDuplicated(paste(pmin(ed[, 1], ed[, 2]), pmax(ed[, 1], ed[, 2])))

  one <- edge_net(ref$one$n, ref$one$edges)
  two <- edge_net(ref$two$n, ref$two$edges)

  props <- c('modularity', 'clustering_coefficient', 'transitivity', 'average_path_length')


  #----------------------------------------------------------------
  # The observed network: igraph's transitivity, mean local
  # transitivity, mean distance and fast-greedy modularity.
  #----------------------------------------------------------------
  for (nm in c('one', 'two')) {
    net <- if (nm == 'one') one else two
    x   <- assoc_network_random(net, n_random = 5, cpus = 1)
    expect_equal(setNames(x$observed, props), ref[[nm]]$igraph, tolerance = 1e-12, info = nm)
  }


  #----------------------------------------------------------------
  # The generators: rewiring keeps every degree and makes no loops or
  # duplicates; G(n, m) has m edges, none twice, no loops; kept
  # connected, a connected network stays so.
  #----------------------------------------------------------------
  n <- ref$one$n
  m <- nrow(ref$one$edges)
  d <- degrees(ref$one$edges, n)
  x <- network_random_core(one, n_random = 20, edges = TRUE, cpus = 1)
  e <- attr(x, 'edges')
  expect_identical(length(e), 21L)
  expect_true(all(e[[1]] == ref$one$edges))
  for (b in 2:21) {
    expect_identical(degrees(e[[b]], n), d)
    expect_true(simple(e[[b]]))
  }
  expect_true(sum(vapply(2:21, function (b) !identical(e[[b]], e[[1]]), TRUE)) == 20)

  x <- network_random_core(one, n_random = 20, model = 'gnm', edges = TRUE, cpus = 1)
  for (b in 2:21) {
    eb <- attr(x, 'edges')[[b]]
    expect_identical(dim(eb), c(m, 2L))
    expect_true(simple(eb) && all(eb >= 1 & eb <= n))
  }

  x <- network_random_core(one, n_random = 20, connected = TRUE, edges = TRUE, cpus = 1)
  for (b in 2:21) {
    eb <- attr(x, 'edges')[[b]]
    expect_identical(degrees(eb, n), d)
    expect_identical(length(unique(network_components(n, eb[, 1], eb[, 2]))), 1L)
  }

  # Each random network's properties are those of its edges, as the
  # observed network's are.
  x  <- network_random_core(two, n_random = 4, model = 'gnm', edges = TRUE, cpus = 1)
  for (b in 2:5) {
    eb <- attr(x, 'edges')[[b]]
    nb <- edge_net(ref$two$n, eb)
    expect_equal(network_random_core(nb, n_random = 1, model = 'gnm', cpus = 1)$observed,
                 unname(attr(x, 'random')[b - 1, ]), tolerance = 1e-14)
  }


  #----------------------------------------------------------------
  # The properties by hand (base R) on a small graph.
  #----------------------------------------------------------------
  ed  <- rbind(c(1, 2), c(1, 3), c(2, 3), c(3, 4), c(4, 5), c(5, 6), c(4, 6), c(6, 7), c(8, 9))
  g   <- edge_net(9, ed)
  A   <- matrix(0, 9, 9)
  A[ed] <- A[ed[, 2:1]] <- 1
  k   <- rowSums(A)
  tri <- diag(A %*% A %*% A) / 2
  cc  <- ifelse(k >= 2, 2 * tri / (k * (k - 1)), NA)
  # Shortest paths by repeated products.
  D <- matrix(Inf, 9, 9)
  diag(D) <- 0
  P <- diag(9)
  for (s in 1:8) {
    P <- (P %*% A) > 0
    D[P & is.infinite(D)] <- s
  }
  off <- row(D) != col(D) & is.finite(D)
  x   <- assoc_network_random(g, n_random = 9, cpus = 1)
  expect_equal(x$observed[[2]], mean(cc, na.rm = TRUE), tolerance = 1e-14)
  expect_equal(x$observed[[3]], sum(tri) / (sum(k * (k - 1)) / 2), tolerance = 1e-14)
  expect_equal(x$observed[[4]], mean(D[off]), tolerance = 1e-14)

  # Modularity: Newman's Q of assoc_network()'s greedy merges with unit
  # weights.
  mem <- .Call(C_network_greedy, 9L, as.integer(ed[, 1] - 1L), as.integer(ed[, 2] - 1L), rep(1, 9))[[1]]
  q   <- sum(A * outer(mem, mem, '==') - outer(k, k) / sum(k) * outer(mem, mem, '==')) / sum(k)
  expect_equal(x$observed[[1]], q, tolerance = 1e-14)

  # Summaries.
  r <- attr(x, 'random')
  expect_identical(dim(r), c(9L, 4L))
  expect_identical(colnames(r), props)
  expect_equal(x$random_mean, unname(colMeans(r)), tolerance = 1e-14)
  expect_equal(x$random_sd, unname(apply(r, 2, sd)), tolerance = 1e-14)
  ok <- x$random_sd > 1e-12
  expect_equal(x$z[ok], ((x$observed - x$random_mean) / x$random_sd)[ok], tolerance = 1e-12)
  pv <- sapply(1:4, function (j) (sum(abs(r[, j] - x$random_mean[j]) >= abs(x$observed[j] - x$random_mean[j]) - 1e-8) + 1) / 10)
  expect_equal(x$p_value, pv)
  expect_equal(attr(x, 'sigma'),
               (x$observed[[3]] / x$random_mean[[3]]) / (x$observed[[4]] / x$random_mean[[4]]))


  #----------------------------------------------------------------
  # The result.
  #----------------------------------------------------------------
  x <- assoc_network_random(one, n_random = 30, cpus = 1)
  expect_true(is_mieco(x, 'network_random') && is.data.frame(x))
  expect_identical(names(x), c('property', 'observed', 'random_mean', 'random_sd', 'z', 'p_value'))
  expect_identical(x$property, props)
  expect_identical(attr(x, 'method'), 'assoc_network_random')
  expect_identical(attr(x, 'model'), 'rewire')
  expect_identical(attr(x, 'n_random'), 30L)
  expect_identical(attr(x, 'n_swaps'), 10L)
  expect_false(attr(x, 'connected'))
  expect_identical(attr(x, 'n_nodes'), ref$one$n)
  expect_identical(attr(x, 'n_edges'), nrow(ref$one$edges))
  expect_true(attr(x, 'sigma') > 1)
  expect_true(all(x$p_value[1:3] == 1 / 31) && all(x$z[1:3] > 3))
  expect_identical(get_mieco(x, 'plots'), 'null')
  expect_identical(mieco_title(x), 'Random Networks of Association Network')
  out <- utils::capture.output(print(x))
  expect_true(any(grepl('Random Networks', utils::capture.output(print(x[1:2, ])))))
  expect_true(any(grepl('23 features, 51 edges against 30 rewired networks (10 swaps per edge); small-world sigma', out, fixed = TRUE)))
  xg <- assoc_network_random(one, n_random = 30, model = 'gnm', cpus = 1)
  expect_null(attr(xg, 'n_swaps'))
  expect_null(attr(xg, 'connected'))
  expect_true(any(grepl('against 30 Erdos-Renyi networks', utils::capture.output(print(xg)), fixed = TRUE)))
  xc <- assoc_network_random(one, n_random = 5, connected = TRUE, cpus = 1)
  expect_true(any(grepl('kept connected', utils::capture.output(print(xc)), fixed = TRUE)))
  expect_true(any(grepl('rewired with every node\'s degree kept', methods_text(x))))
  expect_true(any(grepl('Erdos-Renyi', methods_text(xg))))

  # The seed, and cpus 1 and 2.
  expect_identical(assoc_network_random(one, n_random = 30, cpus = 2), x)
  expect_false(identical(assoc_network_random(one, n_random = 30, seed = 1L, cpus = 1)$random_mean, x$random_mean))

  # A network of one random network: no sd, no z.
  x1 <- assoc_network_random(one, n_random = 1, cpus = 1)
  expect_true(all(is.na(x1$random_sd)) && all(is.na(x1$z)))
  expect_true(all(x1$p_value %in% c(0.5, 1)))


  #----------------------------------------------------------------
  # Edge cases: no swap possible (a star); a complete network; a
  # network with a feature without edges; a network without edges.
  #----------------------------------------------------------------
  star <- edge_net(6, cbind(1, 2:6))
  xs   <- assoc_network_random(star, n_random = 10, cpus = 1)
  expect_true(all(attr(xs, 'random')[, 4] == xs$observed[[4]]))
  expect_true(all(is.na(xs$z)) && all(xs$p_value == 1))
  expect_true(is.na(attr(xs, 'sigma')))   # transitivity 0
  comp <- edge_net(5, t(utils::combn(5, 2)))
  xk   <- network_random_core(comp, n_random = 3, model = 'gnm', edges = TRUE, cpus = 1)
  expect_true(all(attr(xk, 'random')[, 3] == 1))
  expect_identical(nrow(attr(xk, 'edges')[[2]]), 10L)
  xr   <- assoc_network_random(comp, n_random = 3, cpus = 1)
  expect_identical(unname(attr(xr, 'random')[1, ]), xr$observed)
  iso  <- diag(5)
  iso[1, 2] <- iso[2, 1] <- iso[3, 4] <- iso[4, 3] <- 0.9
  tri3 <- iso
  tri3[3, 4] <- tri3[4, 3] <- 0
  tri3[2, 3] <- tri3[3, 2] <- 0.9
  dimnames(iso) <- list(letters[1:5], letters[1:5])
  ni   <- assoc_network(iso, threshold = 0.5)
  expect_identical(attr(assoc_network_random(ni, 3, model = 'gnm', cpus = 1), 'n_nodes'), 4L)
  expect_identical(attr(assoc_network_random(ni, 3, cpus = 1), 'n_edges'), 2L)
  expect_error(assoc_network_random(assoc_network(tri3, threshold = 0.5), 3), 'Rewiring needs a network of at least 4 features with edges and 2 edges')
  expect_error(assoc_network_random(assoc_network(diag(3) + 0 * matrix(1, 3, 3))), 'The network has no edges')


  #----------------------------------------------------------------
  # Plots.
  #----------------------------------------------------------------
  grDevices::pdf(NULL)
  expect_identical(plot(x), x)
  expect_identical(plot_null(x, which = 'modularity'), x)
  expect_identical(plot_null(x, which = c('transitivity', 'average_path_length'), main = 'M', caption = ''), x)
  expect_identical(plot(xs), xs)
  expect_identical(plot_null(x, sub = '', caption = ''), x)
  expect_error(plot(x, which = 'x'), '`which` must name one or more of')
  grDevices::dev.off()


  #----------------------------------------------------------------
  # Arguments.
  #----------------------------------------------------------------
  expect_error(assoc_network_random(list()), '`net` must be a network from assoc_network()')
  expect_error(assoc_network_random(one, model = 'x'), '`model` must be one of')
  expect_error(assoc_network_random(one, n_random = 0), '`n_random` must be a whole number')
  expect_error(assoc_network_random(one, n_random = 1.5), '`n_random` must be a whole number')
  expect_error(assoc_network_random(one, n_swaps = 0), '`n_swaps` must be a whole number')
  expect_error(assoc_network_random(one, connected = NA), '`connected` must be TRUE or FALSE')
  expect_error(assoc_network_random(one, model = 'gnm', connected = TRUE), '`connected = TRUE` is for `model = "rewire"` only')
  expect_error(assoc_network_random(one, seed = 'a'), 'seed')
  expect_error(assoc_network_random(one, cpus = 0), 'cpus')


# ---- validation ----

  # NetworkX's random networks (1,000 of each model): the same means of
  # every property within Monte Carlo error (|z| < 4), and sds within 15%.
  for (nm in c('one', 'two')) {
    net <- if (nm == 'one') one else two
    nx  <- ref[[nm]]$networkx
    for (md in c('rewire', 'rewire_connected', 'gnm')) {
      x <- assoc_network_random(
        net, n_random = 1000, model = if (md == 'gnm') 'gnm' else 'rewire',
        connected = md == 'rewire_connected', cpus = 2 )
      y  <- nx[nx$model == md, ]
      se <- sqrt(x$random_sd^2 / 1000 + y$sd^2 / 1000)
      ok <- y$sd > 0
      expect_true(all(abs(x$random_mean - y$mean)[ok] < 4 * se[ok]), info = paste(nm, md, 'means'))
      expect_true(all(abs(x$random_sd / y$sd - 1)[ok] < 0.15), info = paste(nm, md, 'sds'))
      expect_equal(x$random_mean[!ok], y$mean[!ok], info = paste(nm, md, 'constant'))
    }
  }

  # cpus 1, 2 and 4, each model.
  for (md in c('rewire', 'gnm')) {
    x1 <- assoc_network_random(one, n_random = 200, model = md, cpus = 1)
    expect_identical(assoc_network_random(one, n_random = 200, model = md, cpus = 2), x1)
    expect_identical(assoc_network_random(one, n_random = 200, model = md, cpus = 4), x1)
  }
  x1 <- assoc_network_random(two, n_random = 200, connected = TRUE, cpus = 1)
  expect_identical(assoc_network_random(two, n_random = 200, connected = TRUE, cpus = 4), x1)

#})

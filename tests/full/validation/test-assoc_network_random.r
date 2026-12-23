# (Validation tier. The build tier's tests/full/build/test-assoc_network_random.r has the rest.)

#test_that("assoc_network_random", {

  # assoc_network_random(): the observed properties against igraph's, the
  # random networks' against NetworkX's over 1,000 networks
  # (data-raw/expected/network_random.r, .py), the generators' invariants,
  # base-R versions of the summaries, edge cases, determinism and argument
  # checks.

  ref <- readRDS(file.path('..', 'expected', 'network_random.rds'))

  # A network from an edge list (all nodes with edges).
  edge_net <- function (n, ed) {
    m <- diag(n)
    m[ed] <- m[ed[, 2:1, drop = FALSE]] <- 0.8
    dimnames(m) <- list(paste0('v', 1:n), paste0('v', 1:n))
    assoc_network(m, threshold = 0.1, cpus = 1)
  }

  one <- edge_net(ref$one$n, ref$one$edges)
  two <- edge_net(ref$two$n, ref$two$edges)


  #----------------------------------------------------------------
  # Plots.
  #----------------------------------------------------------------
  grDevices::pdf(NULL)
  grDevices::dev.off()


  #----------------------------------------------------------------
  # Arguments.
  #----------------------------------------------------------------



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

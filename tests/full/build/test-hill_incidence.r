# (Build tier. The validation tier's tests/full/validation/test-hill_incidence.r has the rest.)

#test_that("hill extrapolation of incidence data", {

  # hill_extrapolation(incidence = TRUE) and hill_standardize(incidence =
  # TRUE): point estimates against iNEXT 3.0.2's iNEXT(), estimateD() and
  # DataInfo() with datatype = 'incidence_freq'; the bootstrap's standard
  # errors exactly, given iNEXT's own draws, and by distribution with
  # mieco's draws; identities with the abundance code,
  # species_accumulation() and species_pool(); determinism; edge cases,
  # errors, printing and plotting.
  # Fixtures: data-raw/expected/hill_incidence.r.

  exit_if_not(requireNamespace("Matrix", quietly = TRUE))

  fx   <- readRDS('../expected/hill_incidence.rds')
  cpus <- 2L

  # A samples x features table (and each sample's group) with the incidence
  # frequencies of `freq` (iNEXT's incidence_freq vectors: T, then the
  # Y_i): feature i is in Y_i of its group's T samples, spread out, with
  # counts other than 1 (only presence matters).
  build <- function (freq) {
    D   <- max(lengths(freq)) - 1L
    tab <- list(); grp <- character(0)
    for (g in names(freq)) {
      T <- freq[[g]][[1]]; Y <- freq[[g]][-1]
      m <- matrix(0, T, D)
      for (i in seq_along(Y)) if (Y[[i]] > 0)
        m[((7L * i + seq_len(Y[[i]])) %% T) + 1L, i] <- 1 + (i %% 3)
      tab[[g]] <- m
      grp <- c(grp, rep(g, T))
    }
    x <- do.call(rbind, tab)
    dimnames(x) <- list(sprintf('u%04d', seq_len(nrow(x))), sprintf('f%04d', seq_len(D)))
    list(x = x, groups = grp)
  }



  # Point estimates against iNEXT(). ====

  tabs <- lapply(fx$freq, build)



  # Determinism, table types, groups. ====

  b  <- tabs$sim


  # Edge cases. ====


  # A group of one sample: the observed values only, with a warning.
  x1 <- rbind(b$x[1:3, ], b$x[4, , drop = FALSE])
  g1 <- c('a', 'a', 'a', 'z')
  expect_warning(he <- hill_extrapolation(x1, incidence = TRUE, groups = g1, n_bootstraps = 5, cpus = cpus), "group of one sample \\('z'\\)")

  # A group with no incidences: no estimates, with a warning.
  x0 <- rbind(b$x[1:3, ], 0, 0)
  g0 <- c('a', 'a', 'a', 'e', 'e')
  expect_warning(hs <- hill_standardize(x0, incidence = TRUE, groups = g0, depth = 2, n_bootstraps = 0, cpus = cpus), 'no incidences')
  expect_warning(he <- hill_extrapolation(matrix(0, 4, 3), incidence = TRUE, groups = c(1, 1, 2, 2), n_bootstraps = 3, cpus = cpus), '2 groups with no incidences')



  # Errors. ====

  b <- tabs$edge
  expect_error(hill_extrapolation(b$x, groups = b$groups), 'only with `incidence = TRUE`')
  expect_error(hill_extrapolation(b$x, incidence = 'yes'), '`incidence` must be TRUE or FALSE')



  # hill_standardize(), alpha_test(), printing and plotting. ====

  b  <- tabs$ant
  hs <- hill_standardize(b$x, incidence = TRUE, groups = b$groups, depth = 100, n_bootstraps = 10, cpus = cpus)
  expect_true(any(grepl('at 1 sampling unit$', capture.output(print(
    hill_standardize(b$x, incidence = TRUE, groups = b$groups, depth = 1, n_bootstraps = 0, cpus = cpus) )))))

  # alpha_test() takes it, one row per group.
  elev <- c(h1070m = 1070, h1500m = 1500, h2000m = 2000, h500m = 500, h50m = 50)[rownames(hs)]
  at <- alpha_test(hs, 'cor', groups = elev)
  expect_identical(attr(at, '.mieco')$plots, 'scatter')

  he  <- hill_extrapolation(b$x, incidence = TRUE, groups = b$groups, n_bootstraps = 5, cpus = cpus)
  expect_identical(mieco:::hx_plot_labels('depth', 0, 0.95, TRUE, TRUE)$xlab, 'Number of sampling units')
  grDevices::pdf(NULL)
  for (ty in c('depth', 'completeness', 'coverage'))
    expect_identical(plot(he, by = ty, q = 1, samples = c('h50m', 'h500m')), he)

#})

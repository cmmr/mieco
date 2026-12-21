# (Build tier. The validation tier's tests/full/validation/test-species_accumulation.r has the rest.)

# The alpha metrics' values as plain named vectors (their class and
# attributes are tested in test-alpha_values.r).
plain_alpha_metrics()

#test_that("species accumulation", {

  # species_accumulation(), species_pool() and species_pool_accumulation():
  # every method against vegan 2.7-8's specaccum(), specpool(), poolaccum()
  # and estaccumR() (random orders given vegan's own permutation matrix);
  # Chao2 against iNEXT 3.0.2, ICE and Chao2 against SpadeR 0.1.1 (both
  # print 3 decimals); identities with plain-R double sums, the alpha
  # metrics and rarefaction_curve(); groups; determinism; edge cases,
  # errors, printing and plotting.
  # Fixtures: data-raw/expected/species_accumulation.r.

  exit_if_not(requireNamespace("Matrix", quietly = TRUE))

  fx   <- readRDS('../expected/species_accumulation.rds')
  cpus <- 2L


  # Against vegan. ====

  v <- fx$pool_groups



  # Identities. ====

  sim <- fx$tables$sim

  # Each order's pool estimates are species_pool() of its first m samples.
  ord <- c(7, 3, 22, 41, 1, 13, 60, 18, 5, 33)
  pm  <- matrix(c(ord, setdiff(seq_len(60), ord)), 1)

  # The abundance estimators are chao1() and ace() of the pooled reads.
  for (bc in c(TRUE, FALSE)) {
    ea <- species_pool_accumulation(sim, permutations = pm, abundance = TRUE, bias_corrected = bc, cpus = cpus)
    for (m in c(1, 2, 5, 10)) {
      pooled <- matrix(colSums(sim[ord[seq_len(m)], , drop = FALSE]), 1)
      z <- ea[ea$sites == m, ]
      expect_equal(z$mean, c(observed(pooled), chao1(pooled, bias_corrected = bc), ace(pooled)),
                   tolerance = 1e-14, info = paste(m, bc))
    }
  }



  # Groups. ====

  grp <- rep(c('b', 'a', NA, 'c'), length.out = 60)
  g_of <- function (lv) sim[which(grp == lv), , drop = FALSE]
  e <- species_accumulation(sim, conditioned = FALSE, gamma = 'ice', groups = grp, cpus = cpus)
  expect_identical(e$sd[e$group == 'c'],
                   species_accumulation(g_of('c'), conditioned = FALSE, gamma = 'ice', cpus = cpus)$sd)

  meta <- data.frame(arm = grp, row.names = paste0('S', 1:60))
  simn <- sim; rownames(simn) <- paste0('S', 1:60)



  # Edge cases. ====

  # One sample: a one-point curve; no pool estimates.
  one <- sim[1, , drop = FALSE]
  expect_warning(p <- species_pool(one, cpus = cpus), 'One sample: no pool estimates')
  expect_warning(
    p <- species_pool(sim[1:3, ], groups = c('x', 'y', 'y'), cpus = cpus),
    "1 group of one sample \\('x'\\)" )
  expect_warning(
    z <- species_pool_accumulation(sim[1:5, ], groups = c(1, 1, 2, 2, 2), cpus = cpus),
    "1 group with fewer than `min_sites`" )
  expect_warning(
    z <- species_pool_accumulation(sim[1:7, ], groups = c(1, 1, 2, 2, 3, 3, 3), cpus = cpus),
    "2 groups with fewer than `min_sites`" )
  expect_warning(
    p <- species_pool(sim[1:3, ], groups = c('x', 'y', 'z'), cpus = cpus),
    "3 groups of one sample" )
  si <- slam::as.simple_triplet_matrix(sim)
  si$v <- as.integer(si$v)
  expect_identical(species_accumulation(si, 'rarefaction', cpus = cpus),
                   species_accumulation(sim, 'rarefaction', cpus = cpus))

  # One order: no sd.
  e <- species_accumulation(sim, 'random', permutations = 1, cpus = cpus)
  expect_identical(sa_plot_labels(e)$caption, 'Random (1 order)')


  # Errors. ====

  expect_error(species_accumulation(sim, conditioned = NA), '`conditioned` must be TRUE or FALSE')
  expect_error(species_accumulation(sim, 'random', permutations = 0), 'at least 1')
  expect_error(species_pool_accumulation(sim, permutations = 0), 'at least 1')
  expect_error(species_pool(-sim), 'negative')
  sna <- sim; sna[1, 1] <- NA
  expect_error(species_pool(sna), 'missing values')
  expect_error(species_pool(matrix('a', 2, 2)), 'numeric')
  expect_error(species_pool(simn, groups = 'arm', data = meta[, 1]), 'data.frame')
  expect_error(species_pool(sim, conf_level = 1), '`conf_level`')
  expect_error(species_pool_accumulation(sim, min_sites = 0), '`min_sites` must be NULL or a whole number')



  # Printing and plotting. ====

  e <- species_accumulation(sim, groups = grp, cpus = cpus)
  pa <- species_pool_accumulation(simn, 'arm', meta, permutations = 5, cpus = cpus)

  labs <- function (me) sa_plot_labels(species_accumulation(sim, me, permutations = 5, cpus = cpus))
  expect_identical(labs('coleman')$caption, 'Coleman')
  expect_identical(labs('rarefaction')$caption, 'Rarefaction of pooled reads')
  expect_null(sa_plot_labels(data.frame())$caption)

  grDevices::pdf(NULL)
  r1 <- species_accumulation(sim, 'random', groups = grp, permutations = 5, cpus = cpus)
  expect_identical(plot(e), e)
  expect_identical(plot(e, ci = 0, col = 1:3, legend = NULL, main = 'x'), e)
  expect_identical(plot(r1, type = 'box', group = 'c'), r1)
  expect_identical(plot(r1, type = 'box', group = 2, col = 'red'), r1)
  r0 <- species_accumulation(sim, 'random', permutations = 5, cpus = cpus)
  expect_identical(plot(r0, type = 'box'), r0)
  expect_identical(plot_box(r0), r0)
  expect_identical(plot_curve(r0), r0)
  expect_identical(attr(r0, '.mieco')$plots, c('curve', 'box'))
  expect_identical(attr(e, '.mieco')$plots, 'curve')
  expect_identical(attr(pa, '.mieco')$plots, 'curve')
  expect_null(attr(species_pool(sim, cpus = cpus), '.mieco')$plots)
  expect_identical(plot(species_accumulation(one, cpus = cpus)), species_accumulation(one, cpus = cpus))
  expect_identical(plot(species_accumulation(sim, 'collector', cpus = cpus)), species_accumulation(sim, 'collector', cpus = cpus))
  expect_identical(plot(pa), pa)
  expect_identical(plot(pa, group = 'c', estimators = c('chao2', 'ice'), col = 2:3), pa)
  pa1 <- species_pool_accumulation(sim, permutations = 3, min_sites = 60, cpus = cpus)
  expect_identical(plot(pa1), pa1)
  expect_error(plot_box(e), 'cannot draw')
  expect_error(mieco:::plot_mieco_species_accumulation(e, type = 'box'), 'needs `method = "random"`')
  expect_error(plot(e, ci = -1), '`ci`')
  expect_error(plot(e, type = 'pie'))
  expect_error(mieco:::plot_mieco_species_accumulation(e, type = 'pie'), '`type`')
  expect_error(plot(r1, type = 'box', group = 'z'), '`group` must be one of "a", "b", "c"')
  expect_error(plot(e[0, ]), 'no rows')
  expect_error(plot(pa, estimators = 'chao1'), '`estimators` must be some of')
  expect_error(plot(z <- suppressWarnings(species_pool_accumulation(sim[1:2, ], cpus = cpus))), 'no rows')

#})

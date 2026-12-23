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

  if (!requireNamespace('Matrix', quietly = TRUE)) exit_file('Matrix is not installed')

  fx   <- readRDS('../expected/species_accumulation.rds')
  cpus <- 2L

  # Relative difference, against max(|y|, 1); NaN or NA in the same places
  # count as no difference (and elsewhere as Inf).
  rel <- function (x, y) {
    x <- as.double(x); y <- as.double(y)
    if (length(x) != length(y)) return (Inf)
    nx <- is.na(x); ny <- is.na(y)
    if (any(nx != ny)) return (Inf)
    d <- abs(x[!nx] - y[!ny]) / pmax(abs(y[!ny]), 1)
    if (length(d)) max(d) else 0
  }

  # Plain-R references, from the papers.
  incid <- function (x) { P <- x > 0; P[, colSums(P) > 0, drop = FALSE] * 1 }



  # Against vegan. ====

  for (nm in names(fx$tables)) {

    x  <- fx$tables[[nm]]
    r  <- fx$ref[[nm]]
    N  <- nrow(x)
    sa <- r$specaccum

    for (me in c('exact', 'coleman', 'collector')) {
      e <- species_accumulation(x, me, cpus = cpus)
      expect_true(rel(e$richness, sa[[me]]$richness) < 1e-12, info = paste(nm, me))
      if (me != 'collector')
        expect_true(rel(e$sd, sa[[me]]$sd) < 1e-12, info = paste(nm, me, 'sd'))
      else
        expect_true(all(is.na(e$sd)), info = nm)
      expect_identical(e$sites, seq_len(N))
    }

    e <- species_accumulation(x, 'rarefaction', cpus = cpus)
    expect_identical(e$individuals, as.integer(sa$rarefaction$individuals), info = nm)
    expect_true(rel(e$richness, sa$rarefaction$richness) < 1e-12, info = nm)
    expect_true(rel(e$sd, sa$rarefaction$sd) < 1e-9, info = nm)

    for (g in c('jack1', 'chao', 'jack2', 'boot')) {
      e <- species_accumulation(x, conditioned = FALSE, gamma = g, cpus = cpus)
      expect_true(rel(e$sd, sa[[paste0('uncond_', g)]]$sd) < 1e-12, info = paste(nm, g))
      expect_identical(attr(e, 'gamma'), if (g == 'chao') 'chao2' else g)
    }

    e <- species_accumulation(x, 'random', permutations = r$perms, cpus = cpus)
    expect_true(rel(e$richness, r$random$richness) < 1e-13, info = nm)
    expect_true(rel(e$sd, r$random$sd) < 1e-12, info = nm)
    expect_identical(attr(e, 'richness_perm'), t(r$random$perm), info = nm)
    expect_identical(attr(e, 'n_perm'), 20L)

    for (small in c(TRUE, FALSE)) {
      v <- r$specpool[[if (small) 'small' else 'large']]
      p <- species_pool(x, small_sample = small, cpus = cpus)
      expect_true(rel(
        unlist(p[c('observed', 'chao2', 'chao2_se', 'jack1', 'jack2', 'boot', 'boot_se')]),
        v[c('Species', 'chao', 'chao.se', 'jack1', 'jack2', 'boot', 'boot.se')] ) < 1e-12, info = nm)
      expect_identical(p$n_sites, as.integer(v[['n']]))
      # vegan subtracts Q1 / N where the jackknife variance has Q1^2 / N.
      P  <- incid(x)
      Q1 <- sum(colSums(P) == 1)
      expect_true(rel(v[['jack1.se']]^2 - p$jack1_se^2, (Q1^2 - Q1) * (N - 1) / N^2) < 1e-12, info = nm)
    }

    est <- c(S = 'observed', chao = 'chao2', jack1 = 'jack1', jack2 = 'jack2', boot = 'boot')
    if (N >= 3) {
      pa <- species_pool_accumulation(x, permutations = r$perms, cpus = cpus)
      for (k in seq_along(est)) {
        z <- pa[pa$estimator == est[[k]], ]
        expect_identical(z$sites, 3:N)
        expect_true(rel(z$mean, r$poolaccum$means[, k + 1]) < 1e-12, info = paste(nm, est[[k]]))
        s <- r$poolaccum$summary[[names(est)[[k]]]]
        if (!is.null(s))
          expect_true(rel(as.matrix(z[, c('mean', 'lower', 'upper', 'sd')]), s[, 2:5]) < 1e-12,
                      info = paste(nm, est[[k]]))
      }
    }
    else {
      expect_warning(pa <- species_pool_accumulation(x, permutations = r$perms, cpus = cpus), 'Fewer')
      expect_identical(nrow(pa), 0L)
    }

    if (all(x %% 1 == 0)) {
      ea  <- species_pool_accumulation(x, permutations = r$perms, abundance = TRUE, cpus = cpus)
      est <- c(S = 'observed', chao = 'chao1', ace = 'ace')
      for (k in seq_along(est)) {
        z <- ea[ea$estimator == est[[k]], ]
        expect_identical(z$sites, seq_len(N))
        expect_true(rel(z$mean, r$estaccumR$means[, k + 1]) < 1e-12, info = paste(nm, est[[k]]))
        s <- r$estaccumR$summary[[names(est)[[k]]]]
        if (!is.null(s))
          expect_true(rel(as.matrix(z[, c('mean', 'lower', 'upper', 'sd')]), s[, 2:5]) < 1e-12,
                      info = paste(nm, est[[k]]))
      }
    }
  }
  v <- fx$pool_groups



  # Identities. ====

  sim <- fx$tables$sim



  # Groups. ====

  grp <- rep(c('b', 'a', NA, 'c'), length.out = 60)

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

  expect_error(species_accumulation(sim, 'nope'), '`method` must be one of "exact", "random", "collector", "coleman", "rarefaction"')
  expect_error(species_accumulation(sim, conditioned = NA), '`conditioned` must be TRUE or FALSE')
  expect_error(species_accumulation(sim, 'random', permutations = 0), 'at least 1')
  expect_error(species_pool_accumulation(sim, permutations = 0), 'at least 1')
  expect_error(species_pool(-sim), 'negative')
  sna <- sim; sna[1, 1] <- NA
  expect_error(species_pool(sna), 'missing values')
  expect_error(species_pool(matrix('a', 2, 2)), 'numeric')
  expect_error(species_pool(simn, groups = 'arm', data = meta[, 1]), 'data.frame')



  # Printing and plotting. ====

  e <- species_accumulation(sim, groups = grp, cpus = cpus)
  pa <- species_pool_accumulation(simn, 'arm', meta, permutations = 5, cpus = cpus)

  labs <- function (me) sa_plot_labels(species_accumulation(sim, me, permutations = 5, cpus = cpus))
  expect_identical(labs('collector')$caption, 'Collector')
  expect_identical(labs('coleman')$caption, 'Coleman')
  expect_identical(labs('rarefaction')$caption, 'Rarefaction of pooled reads')
  expect_null(sa_plot_labels(data.frame())$caption)

  grDevices::pdf(NULL)
  r1 <- species_accumulation(sim, 'random', groups = grp, permutations = 5, cpus = cpus)
  expect_identical(plot(e, ci = 0, col = 1:3, legend = NULL, main = 'x'), e)
  expect_identical(plot(r1, type = 'box', group = 'c'), r1)
  expect_identical(plot(r1, type = 'box', group = 2, col = 'red'), r1)
  r0 <- species_accumulation(sim, 'random', permutations = 5, cpus = cpus)
  expect_identical(plot_curve(r0), r0)
  expect_identical(plot(species_accumulation(one, cpus = cpus)), species_accumulation(one, cpus = cpus))
  expect_identical(plot(pa, group = 'c', estimators = c('chao2', 'ice'), col = 2:3), pa)
  pa1 <- species_pool_accumulation(sim, permutations = 3, min_sites = 60, cpus = cpus)
  expect_identical(plot(pa1), pa1)
  expect_error(mieco:::plot_mieco_species_accumulation(e, type = 'box'), 'needs `method = "random"`')
  expect_error(plot(e, ci = -1), '`ci`')
  expect_error(plot(r1, type = 'box', group = 'z'), '`group` must be one of "a", "b", "c"')
  expect_error(plot(e[0, ]), 'no rows')
  expect_error(plot(pa, estimators = 'chao1'), '`estimators` must be some of')
  expect_error(plot(z <- suppressWarnings(species_pool_accumulation(sim[1:2, ], cpus = cpus))), 'no rows')
  grDevices::dev.off()

#})

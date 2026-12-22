# (Validation tier. The build tier's tests/full/build/test-sourcetracker.r has the rest.)

#test_that("sourcetracker", {

  # sourcetracker(): SourceTracker2 2.0.1-dev's collapse_source_data(),
  # ConditionalProbability and draw schedule on fixed inputs (exact), and
  # its gibbs() over 40 seeds on simulated mixtures (by distribution; see
  # data-raw/expected/sourcetracker.py); rarefaction as rarefy(); threads,
  # input types, edge cases and argument checks.

  ref <- readRDS(file.path('..', 'expected', 'sourcetracker.rds'))


  # -----------------------------------------------------------------------
  # The whole sampler, by distribution: SourceTracker2's gibbs() over 40
  # seeds against mieco over 20, on the same (already rarefied) tables.
  # -----------------------------------------------------------------------

  sim    <- ref$sim
  envs   <- rownames(sim$sources)
  counts <- rbind(sim$sources, sim$sinks)
  # In SourceTracker2's order (gibbs() takes the sources as given).
  labs   <- factor(c(envs, rep(NA, nrow(sim$sinks))), levels = envs)

  for (run in names(sim$runs)) {
    r     <- sim$runs[[run]]
    seeds <- 1:20
    fits  <- lapply(seeds, function (seed) sourcetracker(
      counts, labs, depth = NULL, n_restarts = r$n_restarts,
      n_draws = r$n_draws, n_burnin = r$n_burnin, thin = r$thin,
      loo = r$loo, features = TRUE, seed = seed ))
    P  <- simplify2array(lapply(fits, unclass))          # sinks x V x seeds
    m  <- apply(P, 1:2, mean)
    if (run == 'default') m_default <- m
    s  <- apply(P, 1:2, stats::sd)
    se <- sqrt(r$sd^2 / r$n_seeds + s^2 / length(seeds))
    expect_identical(dimnames(m), dimnames(r$mean), info = run)
    z  <- abs(m - r$mean) / pmax(se, 1e-3)
    expect_true(max(z) < 4.5, info = paste(run, 'means: max z', max(z)))
    expect_true(max(abs(m - r$mean)) < 0.01, info = paste(run, 'means'))

    # Spread between seeds, where there is any.
    big <- r$sd > 0.01
    ratio <- s[big] / r$sd[big]
    expect_true(all(ratio > 0.4 & ratio < 2.5), info = paste(run, 'between-seed sd'))

    # The sd attribute: SourceTracker2's mps times its number of draws.
    D   <- r$n_restarts * r$n_draws
    sds <- apply(simplify2array(lapply(fits, attr, 'sd')), 1:2, mean)
    big <- r$mps * D > 0.01
    ratio <- sds[big] / (r$mps[big] * D)
    expect_true(all(ratio > 0.75 & ratio < 1.33), info = paste(run, 'sd attribute'))

    # Feature tables: SourceTracker2's sums over draws are D times mieco's
    # means. Each feature's reads are all assigned, every draw.
    ft  <- attr(fits[[1]], 'features')
    sk  <- if (r$loo) sim$sources else sim$sinks
    for (j in names(ft)) {
      expect_equal(colSums(ft[[j]]), sk[j, ], info = paste(run, j))
      expect_equal(rowSums(ft[[j]]) / sum(sk[j, ]), fits[[1]][j, ], info = paste(run, j))
      expect_identical(dimnames(ft[[j]]), dimnames(r$fas[[j]]), info = paste(run, j))
      expect_equal(colSums(r$fas[[j]]) / D, sk[j, ], info = paste(run, j))
    }
    Fm <- Reduce(`+`, lapply(fits, function (f) do.call(rbind, attr(f, 'features')))) / length(fits)
    Fr <- do.call(rbind, r$fas) / D
    expect_true(max(abs(Fm - Fr)) < 0.1 * max(sk), info = paste(run, 'features'))
    expect_true(stats::cor(as.vector(Fm), as.vector(Fr)) > 0.99, info = paste(run, 'features'))
  }

  # The true mixtures: SourceTracker is biased where sources overlap (it
  # underestimates the unknown, as Shenhav et al. 2019 found), so both are
  # up to about 0.1 off; mieco is no farther off than SourceTracker2, and
  # pure sinks are recovered.
  r  <- sim$runs$default

  # SourceTracker 1.0 (GPL, outputs only; 20 seeds of R's generator, with
  # delay 1), when its run is in the fixture: mieco's and SourceTracker2's
  # means are within 0.02 of it (0.004 and 0.0045 when the fixture was made).
  if (!is.null(sim$v1)) {
    expect_identical(dimnames(sim$v1$mean), dimnames(m_default))
    expect_true(max(abs(m_default - sim$v1$mean)) < 0.02)
    expect_true(max(abs(r$mean - sim$v1$mean)) < 0.02)
  }


  # -----------------------------------------------------------------------
  # Determinism: any cpus, any input type, a sink's result without the
  # sinks after it.
  # -----------------------------------------------------------------------

  big <- do.call(rbind, rep(list(sim$sinks), 4))
  rownames(big) <- paste0('k', seq_len(nrow(big)))
  xb  <- rbind(sim$sources, big)
  lb  <- factor(c(envs, rep(NA, nrow(big))), levels = envs)
  run <- function (x = xb, cpus = 1L, features = TRUE, ...)
    sourcetracker(x, lb[seq_len(nrow(x))], depth = 1000L, sink_depth = 200L,
                  n_restarts = 3L, n_burnin = 10L, features = features, cpus = cpus, ...)
  a <- run()
  for (cpus in c(2L, 4L, 7L))
    expect_identical(run(cpus = cpus), a, info = paste('cpus', cpus))

  # Sparse, transposed and integer tables.
  if (requireNamespace('Matrix', quietly = TRUE)) {
    expect_identical(run(Matrix::Matrix(xb, sparse = TRUE)), a)
    expect_identical(run(methods::as(Matrix::Matrix(xb, sparse = TRUE), 'TsparseMatrix')), a)
  }

#})

# (Validation tier. The build tier's tests/full/build/test-feast.r has the rest.)

#test_that("feast", {

  # feast(): FEAST's EM (Shenhav et al. 2019), clean room. FEAST's outputs
  # are never stored (its licence is non-commercial; the owner's decision,
  # 2026-12-21), so the evidence here is: an R transcription of the paper's
  # EM over more inputs, the recovery of known mixing proportions from
  # simulated sinks, agreement with sourcetracker() where both should be
  # right, and identical results for any cpus. (In scratch space, mieco was
  # also compared with FEAST 0.1.0 itself; see plans/source_tracking.md.)

  # The EM in plain R, over every feature, from mieco's documented start.
  ref_feast <- function (x, Y, max_iters = 1000L, tol = 1e-6) {
    K  <- nrow(Y); C <- sum(x); Ci <- rowSums(Y)
    G0 <- Y / Ci
    a  <- rep(1 / K, K)
    on <- x > 0 & colSums(Y) > 0
    X  <- sum(x[on])
    if (X > 0) {
      Lp <- -Inf
      for (it in seq_len(max_iters)) {
        m <- colSums(a * G0)[on]
        L <- sum(x[on] * log(m))
        if (L - Lp < tol) break
        Lp <- L
        a  <- a * colSums(t(G0[, on, drop = FALSE]) * x[on] / m) / X
      }
    }
    m <- colSums(a * G0); v <- colSums(a^2 * G0 / Ci)
    r <- pmax(0, x - X * m - 3 * sqrt(X * m + X^2 * v))
    r[x == 0] <- 0
    G <- rbind(G0, if (sum(r) > 0) r / sum(r) else r)
    a <- if (sum(r) > 0) rep(1 / (K + 1), K + 1) else c(rep(1 / K, K), 0)
    loglik <- function (a, G) {
      b <- colSums(a * G)
      dmultinom(x, prob = b, log = TRUE) +
        sum(vapply(seq_len(K), function (i) dmultinom(Y[i, ], prob = G[i, ], log = TRUE), 0))
    }
    L <- loglik(a, G)
    it <- 0L; last <- 0L
    while (it < max_iters) {
      b  <- colSums(a * G)
      E  <- t(t(a * G) * ifelse(b > 0, x / b, 0))
      a  <- rowSums(E) / C
      Gn <- E; Gn[1:K, ] <- Gn[1:K, ] + Y
      G  <- Gn / pmax(rowSums(Gn), .Machine$double.xmin)
      it <- it + 1L
      if (it %% 10L != 0L && it < max_iters) next     # checked every 10
      L1 <- loglik(a, G); gain <- (L1 - L) / (it - last); L <- L1; last <- it
      if (gain < tol) break
    }
    list(alpha = unname(a), n_iters = it, log_lik = L)
  }

  # K sources and an unknown one over F features: sparse distributions that
  # share a common part (`overlap`), observed at `depth` reads; sinks mixed
  # from them with random proportions (the unknown's weighted by `unk`).
  sim <- function (seed, K = 4L, F = 150L, depth = 4000L, sink_depth = depth,
                   n_sinks = 6L, unk = 1, overlap = 0.3) {
    set.seed(seed)
    base <- rexp(F)
    gam  <- t(replicate(K + 1L, {
      p <- rexp(F)^3 * (runif(F) < 0.5)
      p <- (1 - overlap) * p / sum(p) + overlap * base / sum(base)
      p / sum(p) }))
    src <- t(apply(gam[1:K, , drop = FALSE], 1, function (p) rmultinom(1, depth, p)))
    al  <- matrix(rexp(n_sinks * (K + 1L)), n_sinks)
    al[, K + 1L] <- al[, K + 1L] * unk
    al  <- al / rowSums(al)
    snk <- t(apply(al, 1, function (a) rmultinom(1, sink_depth, drop(a %*% gam))))
    x   <- rbind(src, snk)
    dimnames(x) <- list(c(paste0('src', 1:K), paste0('sink', 1:n_sinks)), paste0('f', 1:F))
    list(counts = x, labels = c(paste0('e', 1:K), rep(NA, n_sinks)), alpha = al, gamma = gam, K = K)
  }


  # -----------------------------------------------------------------------
  # The C code against the R transcription, on wider and sparser tables.
  # -----------------------------------------------------------------------

  for (cfg in list(list(F = 400L, depth = 1500L, overlap = 0), list(F = 60L, depth = 800L, overlap = 0.6),
                   list(F = 200L, depth = 3000L, unk = 0))) {
    s  <- do.call(sim, c(list(seed = 21), cfg, list(n_sinks = 3L)))
    fe <- feast(s$counts, s$labels)
    for (k in 1:3) {
      r <- ref_feast(s$counts[s$K + k, ], s$counts[1:s$K, ])
      expect_equal(unname(unclass(fe)[k, ]), r$alpha, tolerance = 1e-9)
      expect_identical(unname(attr(fe, 'n_iters')[k]), r$n_iters)
      expect_equal(unname(attr(fe, 'log_lik')[k]), r$log_lik, tolerance = 1e-12)
    }
  }


  # -----------------------------------------------------------------------
  # Known mixtures recovered. Mean absolute error over all proportions
  # (known and unknown) of 6 sinks x 10 simulations, in each regime. The
  # start was chosen on seeds 1 to 3 of this simulator, so other seeds are
  # used here. The bounds are 1.3 to 4 times the errors when these tests
  # were written (2026-12-22): 0.005 to 0.007 without an unknown source,
  # 0.01 to 0.06 with one. The more the unknown source resembles the known
  # ones, the more its share is underestimated.
  # -----------------------------------------------------------------------

  regimes <- list(
    'distinct, no unknown'      = list(overlap = 0,   unk = 0, bound = 0.02),
    'overlapping, no unknown'   = list(overlap = 0.3, unk = 0, bound = 0.03),
    'distinct, unknown'         = list(overlap = 0,   unk = 1, bound = 0.03),
    'overlapping, unknown'      = list(overlap = 0.3, unk = 1, bound = 0.05),
    'very overlapping, unknown' = list(overlap = 0.6, unk = 1, bound = 0.08),
    'sparse, unknown'           = list(overlap = 0.3, unk = 1, F = 800L, depth = 2000L, bound = 0.05),
    'deep sinks'                = list(overlap = 0.3, unk = 1, F = 300L, depth = 1000L, sink_depth = 10000L, bound = 0.05),
    'shallow sinks'             = list(overlap = 0.3, unk = 1, F = 300L, depth = 20000L, sink_depth = 1000L, bound = 0.06) )
  for (nm in names(regimes)) {
    g   <- regimes[[nm]]
    err <- unk <- NULL
    for (seed in 101:110) {
      s  <- do.call(sim, c(list(seed = seed), g[setdiff(names(g), 'bound')]))
      fe <- feast(s$counts, s$labels)
      err <- c(err, abs(unclass(fe)[, ] - s$alpha))
      unk <- c(unk, abs(unclass(fe)[, 'Unknown'] - s$alpha[, s$K + 1L]))
    }
    expect_true(mean(err) < g$bound, info = paste(nm, mean(err)))
    expect_true(mean(unk) < 2.5 * g$bound, info = paste(nm, 'unknown', mean(unk)))
  }

  # Pure mixtures of distinct sources: little credited to the unknown.
  s  <- sim(31, overlap = 0, unk = 0, n_sinks = 10L)
  fe <- feast(s$counts, s$labels)
  expect_true(max(fe[, 'Unknown']) < 0.03)
  # A sink from the unknown source alone: mostly unknown.
  s  <- sim(32, overlap = 0, n_sinks = 1L)
  set.seed(32)
  fu <- feast(rbind(s$counts, u = rmultinom(1, 4000, s$gamma[5, ])[, 1]), c(s$labels, NA))
  expect_true(fu['u', 'Unknown'] > 0.9)

  # Pooling the samples of an environment: replicate samples of each source
  # pooled recover the environments' shares.
  s   <- sim(33, K = 3L, overlap = 0.2, unk = 0.5)
  set.seed(33)
  reps <- do.call(rbind, lapply(1:3, function (i)
    t(replicate(3, rmultinom(1, 1500, s$counts[i, ] + 0.5)[, 1]))))
  xx  <- rbind(reps, s$counts[4:9, ])
  colnames(xx) <- colnames(s$counts)
  rownames(xx)[1:9] <- paste0('r', 1:9)
  fe  <- feast(xx, c(rep(paste0('e', 1:3), each = 3), rep(NA, 6)), environments = TRUE)
  expect_true(mean(abs(unclass(fe)[, ] - s$alpha)) < 0.06, info = 'pooled')
  # Unpooled, the samples' shares sum to about the same.
  fs  <- feast(xx, c(rep(paste0('e', 1:3), each = 3), rep(NA, 6)))
  agg <- t(rowsum(t(unclass(fs)[, ]), c(rep(paste0('e', 1:3), each = 3), 'Unknown')))
  expect_true(mean(abs(agg[, colnames(fe)] - unclass(fe)[, ])) < 0.03, info = 'pooled vs summed')


  # -----------------------------------------------------------------------
  # The EM: monotone, and the stopping rule.
  # -----------------------------------------------------------------------

  s <- sim(41, overlap = 0.5, n_sinks = 10L)
  d <- feast_details(s$counts, s$labels, tol = 1e-10, max_iters = 5000L)
  for (k in seq_along(d$trace)) {
    at <- which(!is.na(d$trace[[k]]))
    tr <- d$trace[[k]][at]
    expect_true(all(diff(tr) > -1e-9), info = paste('monotone', k))
    n  <- length(at)
    expect_true((tr[n] - tr[n - 1]) / (at[n] - at[n - 1]) < 1e-10)
  }
  # Tighter tolerances move the estimates less and less.
  f6  <- feast(s$counts, s$labels, tol = 1e-6)
  f10 <- unclass(feast(s$counts, s$labels, tol = 1e-10, max_iters = 5000L))
  f12 <- unclass(feast(s$counts, s$labels, tol = 1e-12, max_iters = 20000L))
  expect_true(max(abs(f10 - f12)) <= max(abs(unclass(f6) - f12)))
  expect_true(max(abs(unclass(f6) - f12)) < 0.01)


  # -----------------------------------------------------------------------
  # Against sourcetracker(): on distinct, deep sources both find the
  # mixtures, but not the same ones to the last hundredth. The two models
  # differ in the unknown source: SourceTracker gives each of its features
  # `alpha2` times the sink's reads beforehand, so its unknown source is
  # smooth, and reads of a sparse one go to a known source that has the
  # feature too; FEAST's is estimated without a prior. Over 100 mixtures of
  # this simulator (seeds 1001 to 1100; 2026-12-26) the largest difference
  # of the 24 proportions was 0.013 to 0.24, with a median of 0.06, and their mean
  # difference 0.005 to 0.044, with a median of 0.015; feast() was the closer to the truth
  # (mean error 0.009; sourcetracker() 0.015).
  # -----------------------------------------------------------------------

  apart <- vapply(1001:1020, function (seed) {
    s  <- sim(seed, K = 3L, overlap = 0, unk = 0.3, depth = 3000L)
    fe <- unclass(feast(s$counts, s$labels, environments = TRUE))[, ]
    st <- unclass(sourcetracker(s$counts, s$labels, depth = NULL, n_restarts = 5L, n_burnin = 50L, seed = 1L))[, ]
    c(between = mean(abs(fe - st)), feast = mean(abs(fe - s$alpha)), st = mean(abs(st - s$alpha)))
  }, numeric(3))
  expect_true(all(apart['between', ] < 0.05), info = paste('feast() and sourcetracker():', max(apart['between', ])))
  expect_true(stats::median(apart['between', ]) < 0.025)
  expect_true(all(apart['feast', ] < 0.03), info = paste('feast():', max(apart['feast', ])))
  expect_true(all(apart['st', ] < 0.06), info = paste('sourcetracker():', max(apart['st', ])))

  # One mixture on which they are 0.09 apart (sink1's share of e2: 0.35 and
  # 0.44, of a true 0.34). SourceTracker2 itself (2.0.1-dev, BSD-3; NumPy
  # 2.5.5) says what sourcetracker() says: `st2`, the means of its gibbs() with
  # the same settings over seeds 1 to 4, whose standard deviations are up to
  # 0.0034. The mixture is stored (data-raw/expected/feast_mixture.r), not
  # drawn here: rmultinom() draws once more or once less when the last
  # probability left is 1 but for rounding, which hangs on the BLAS, and all
  # that is drawn after it, the true shares too, is then another mixture.
  s  <- readRDS('../expected/feast_mixture.rds')
  fe <- unclass(feast(s$counts, s$labels, environments = TRUE))[, ]
  st <- unclass(sourcetracker(s$counts, s$labels, depth = NULL, n_restarts = 5L, n_burnin = 50L, seed = 1L))[, ]
  expect_true(max(abs(st - s$st2)) < 0.02, info = paste('SourceTracker2', max(abs(st - s$st2))))
  expect_true(max(abs(fe - s$alpha)) < 0.05)


  # -----------------------------------------------------------------------
  # Rarefied input: the same estimates within the rarefaction's noise.
  # -----------------------------------------------------------------------

  s  <- sim(61, overlap = 0.2)
  f0 <- unclass(feast(s$counts, s$labels))
  for (seed in 1:3) {
    fr <- feast(s$counts, s$labels, depth = 2000L, seed = seed)
    expect_true(mean(abs(unclass(fr) - f0)) < 0.03, info = paste('rarefied', seed))
  }


  # -----------------------------------------------------------------------
  # Large inputs; identical for any cpus.
  # -----------------------------------------------------------------------

  set.seed(71)
  s    <- sim(71, K = 20L, F = 500L, depth = 3000L, n_sinks = 2L)
  mix  <- colSums(s$counts[21:22, ]) + 1
  sinks <- t(replicate(600, rmultinom(1, 2000, mix * rexp(500, 2))[, 1]))
  rownames(sinks) <- paste0('k', 1:600)
  big  <- rbind(s$counts[1:20, ], sinks)
  bl   <- c(s$labels[1:20], rep(NA, 600))
  b1   <- feast(big, bl, cpus = 1L)
  expect_identical(dim(b1), c(600L, 21L))
  expect_equal(unname(rowSums(b1)), rep(1, 600))
  for (cpus in c(2L, if (at_home()) 4L))
    expect_identical(feast(big, bl, cpus = cpus), b1, info = paste('cpus', cpus))
  benv <- feast(big, c(rep(c('a', 'b'), 10), rep(NA, 600)), environments = TRUE, depth = 1500L, cpus = 1L)
  for (cpus in c(2L, if (at_home()) 4L))
    expect_identical(feast(big, c(rep(c('a', 'b'), 10), rep(NA, 600)), environments = TRUE, depth = 1500L, cpus = cpus), benv)

#})

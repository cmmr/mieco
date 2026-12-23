# (Build tier. The validation tier's tests/full/validation/test-feast.r has the rest.)

#test_that("feast", {

  # feast(): FEAST's EM (Shenhav et al. 2019), clean room. FEAST's outputs
  # are never stored (its licence is non-commercial; the owner's decision,
  # 2026-12-21), so these tests rest on an R transcription of the paper's
  # EM and of mieco's documented start, the likelihood itself, exact
  # mixtures, and invariants. See plans/source_tracking.md.

  # The EM in plain R, over every feature (the C code works on the sink's
  # features only, with the rest in closed form): the paper's E and M steps,
  # from mieco's documented start.
  ref_feast <- function (x, Y, max_iters = 1000L, tol = 1e-6) {
    K  <- nrow(Y); C <- sum(x); Ci <- rowSums(Y)
    G0 <- Y / Ci
    # The known sources' mixture, distributions fixed.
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
    # The likelihood is checked every 10 iterations, and at max_iters.
    L <- loglik(a, G); trace <- L
    it <- 0L; last <- 0L; conv <- FALSE
    while (it < max_iters) {
      b  <- colSums(a * G)
      E  <- t(t(a * G) * ifelse(b > 0, x / b, 0))      # x_j p(i | j)
      a  <- rowSums(E) / C
      Gn <- E; Gn[1:K, ] <- Gn[1:K, ] + Y
      G  <- Gn / pmax(rowSums(Gn), .Machine$double.xmin)
      it <- it + 1L
      if (it %% 10L != 0L && it < max_iters) { trace <- c(trace, NA); next }
      L1 <- loglik(a, G); trace <- c(trace, L1)
      gain <- (L1 - L) / (it - last); L <- L1; last <- it
      if (gain < tol) { conv <- TRUE; break }
    }
    list(alpha = unname(a), n_iters = it, converged = conv, log_lik = L, trace = trace)
  }

  # Sources over 30 features, overlapping, and sinks mixed from them and
  # from an unknown source; integer counts.
  mk_tables <- function (seed, K = 3L, F = 30L, depth = 2000L, n_sinks = 4L, unk = 0.3) {
    set.seed(seed)
    gam <- t(replicate(K + 1L, { p <- rexp(F)^2 * (runif(F) < 0.6) + 0.01 * (runif(F) < 0.3); p / sum(p) }))
    src <- t(apply(gam[1:K, , drop = FALSE], 1, function (p) rmultinom(1, depth, p)))
    al  <- matrix(rexp(n_sinks * (K + 1L)), n_sinks)
    al[, K + 1L] <- al[, K + 1L] * unk
    al  <- al / rowSums(al)
    snk <- t(apply(al, 1, function (a) rmultinom(1, depth, drop(a %*% gam))))
    x   <- rbind(src, snk)
    dimnames(x) <- list(c(paste0('src', 1:K), paste0('sink', 1:n_sinks)), paste0('f', 1:F))
    list(counts = x, labels = c(paste0('e', 1:K), rep(NA, n_sinks)), alpha = al, K = K)
  }


  # -----------------------------------------------------------------------
  # The EM, against the R transcription: proportions, iterations,
  # convergence and the log-likelihood (multinomial coefficients included).
  # -----------------------------------------------------------------------

  for (seed in 1:3) {
    s  <- mk_tables(seed)
    fe <- feast_details(s$counts, s$labels, cpus = 1L)
    a  <- fe$result
    for (k in 1:4) {
      r <- ref_feast(s$counts[s$K + k, ], s$counts[1:s$K, ])
      expect_equal(unname(unclass(a)[k, ]), r$alpha, tolerance = 1e-10, info = paste(seed, k))
      expect_identical(unname(attr(a, 'n_iters')[k]), r$n_iters)
      expect_identical(unname(attr(a, 'converged')[k]), r$converged)
      expect_equal(unname(attr(a, 'log_lik')[k]), r$log_lik, tolerance = 1e-12)
      expect_equal(unname(fe$trace[[k]]), r$trace, tolerance = 1e-12)
      # EM never lowers the likelihood.
      expect_true(all(diff(as.vector(na.omit(fe$trace[[k]]))) > -1e-9))
    }
  }

  # max_iters caps it, and converged says so.
  s  <- mk_tables(4)
  f1 <- feast_details(s$counts, s$labels, max_iters = 1L)
  r  <- ref_feast(s$counts[4, ], s$counts[1:3, ], max_iters = 1L)
  expect_equal(unname(unclass(f1$result)[1, ]), r$alpha, tolerance = 1e-10)
  expect_identical(unname(attr(f1$result, 'n_iters')), rep(1L, 4))
  expect_identical(unname(attr(f1$result, 'converged')), rep(FALSE, 4))
  expect_identical(lengths(f1$trace, use.names = FALSE), rep(2L, 4))
  # A looser tol stops sooner.
  f2 <- feast(s$counts, s$labels, tol = 1)
  expect_true(all(attr(f2, 'n_iters') <= attr(feast(s$counts, s$labels), 'n_iters')))


  # -----------------------------------------------------------------------
  # Exact mixtures are recovered; sinks no source explains are unknown.
  # -----------------------------------------------------------------------

  y <- rbind(
    a = c(400, 300, 200, 100,   0,   0,   0, 0),
    b = c(  0, 100, 200, 300, 400,   0,   0, 0),
    c = c(  0,   0,   0, 100, 200, 300, 400, 0) )
  ex <- rbind(y,
    s1 = 2 * y['a', ] + y['b', ],                    # 2/3 a, 1/3 b
    s2 = y['a', ] + y['b', ] + 2 * y['c', ],         # 1/4, 1/4, 1/2
    s3 = 3 * y['c', ],                               # all c
    s4 = c(0, 0, 0, 0, 0, 0, 0, 500),                # nothing known
    s5 = y['a', ] + c(0, 0, 0, 0, 0, 0, 0, 1000) )   # half unknown
  el <- c('a', 'b', 'c', rep(NA, 5))
  fx <- feast(ex, el, tol = 1e-12, max_iters = 20000L)
  truth <- rbind(
    c(2/3, 1/3, 0, 0), c(1/4, 1/4, 1/2, 0), c(0, 0, 1, 0), c(0, 0, 0, 1), c(1/2, 0, 0, 1/2) )
  expect_true(max(abs(unclass(fx)[, ] - truth)) < 1e-6)
  expect_identical(unname(unclass(fx)[1:3, 'Unknown']), c(0, 0, 0))
  expect_identical(unname(unclass(fx)[4, ]), c(0, 0, 0, 1))
  expect_true(all(attr(fx, 'converged')))

  # A sink that is one source sample's own counts: that source.
  fs <- feast(rbind(y, s = y['b', ]), c('a', 'b', 'c', NA))
  expect_true(fs[1, 'b'] > 1 - 1e-6)


  # -----------------------------------------------------------------------
  # Invariants: permuting the sources permutes the columns; pooling equals
  # summing the samples first; adding a sink changes no other sink.
  # -----------------------------------------------------------------------

  s   <- mk_tables(5, K = 4L)
  fp  <- feast(s$counts, s$labels, tol = 1e-12, max_iters = 5000L)
  o   <- c(3, 1, 4, 2)
  fq  <- feast(s$counts[c(o, 5:8), ], s$labels[c(o, 5:8)], tol = 1e-12, max_iters = 5000L)
  expect_equal(unclass(fq)[, c(paste0('src', 1:4), 'Unknown')], unclass(fp)[, ], tolerance = 1e-6, check.attributes = FALSE)

  pl  <- c('x', 'y', 'x', 'y', rep(NA, 4))
  fe1 <- feast(s$counts, pl, environments = TRUE)
  pooled <- rbind(x = colSums(s$counts[c(1, 3), ]), y = colSums(s$counts[c(2, 4), ]), s$counts[5:8, ])
  fe2 <- feast(pooled, c('x', 'y', rep(NA, 4)))
  expect_equal(unclass(fe1)[, ], unclass(fe2)[, ], tolerance = 1e-12, check.attributes = FALSE)
  expect_identical(colnames(fe1), c('x', 'y', 'Unknown'))
  expect_identical(attr(fe1, 'n_iters'), attr(fe2, 'n_iters'))
  # A factor's levels set the order of the environments.
  fe3 <- feast(s$counts, factor(pl, levels = c('y', 'x')), environments = TRUE)
  expect_identical(colnames(fe3), c('y', 'x', 'Unknown'))
  expect_equal(unclass(fe3)[, c('x', 'y', 'Unknown')], unclass(fe1)[, ], tolerance = 1e-8, check.attributes = FALSE)

  # Each sink on its own.
  part <- feast(s$counts[c(1:4, 6), ], s$labels[c(1:4, 6)], tol = 1e-12, max_iters = 5000L)
  expect_identical(unclass(part)[1, ], unclass(fp)[2, ])


  # -----------------------------------------------------------------------
  # Determinism and input types.
  # -----------------------------------------------------------------------

  set.seed(11)
  bs  <- mk_tables(6, K = 3L, n_sinks = 2L)
  big <- rbind(bs$counts[1:3, ], t(replicate(120, rmultinom(1, 500, colSums(bs$counts[4:5, ]) + 1)[, 1])))
  rownames(big)[4:123] <- paste0('k', 1:120)
  bl  <- c(bs$labels[1:3], rep(NA, 120))
  b1  <- feast(big, bl, cpus = 1L)
  expect_identical(feast(big, bl, cpus = 2L), b1)
  expect_identical(nrow(b1), 120L)

  s  <- mk_tables(7)
  f0 <- feast(s$counts, s$labels)
  expect_identical(no_mieco(feast(t(s$counts), s$labels, margin = 2L)), no_mieco(f0))
  xi <- s$counts; storage.mode(xi) <- 'integer'
  expect_identical(feast(xi, s$labels), f0)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(no_mieco(feast(Matrix::Matrix(s$counts, sparse = TRUE), s$labels)), no_mieco(f0))
  if (requireNamespace('slam', quietly = TRUE)) {
    expect_identical(no_mieco(feast(slam::as.simple_triplet_matrix(s$counts), s$labels)), no_mieco(f0))
    # A triplet table's repeated entries are summed, in sources and sinks.
    tm <- slam::as.simple_triplet_matrix(s$counts)
    k  <- which(tm$i %in% c(1L, 5L))[1:2]
    tm2 <- tm; tm2$v[k] <- tm$v[k] - 1
    tm2$i <- c(tm2$i, tm$i[k]); tm2$j <- c(tm2$j, tm$j[k]); tm2$v <- c(tm2$v, rep(1, 2))
    expect_equal(no_mieco(feast(tm2, s$labels)), no_mieco(f0), tolerance = 1e-12)
    # Integer triplets, rarefied.
    ti <- slam::as.simple_triplet_matrix(xi)
    expect_identical(no_mieco(feast(ti, s$labels, depth = 1500L, seed = 3L)), no_mieco(feast(s$counts, s$labels, depth = 1500L, seed = 3L)))
  }
  # Logical input: presence counts as one read.
  expect_true(is_mieco(feast(s$counts > 5, s$labels), 'source'))

  # Rarefied: each sample as rarefy() rarefies it.
  fd <- feast_details(s$counts, s$labels, depth = 1500L, seed = 3L)
  expect_identical(unname(as.matrix(fd$counts)), unname(as.matrix(rarefy(s$counts, 1500L, seed = 3L))))
  expect_false(identical(feast(s$counts, s$labels, depth = 1500L, seed = 4L), fd$result))
  expect_identical(no_mieco(feast(s$counts, s$labels, depth = 1500L, seed = 3L)), no_mieco(fd$result))
  # A depth equal to every sample's own depth changes nothing.
  expect_identical(no_mieco(feast(s$counts, s$labels, depth = 2000L)), no_mieco(f0))


  # -----------------------------------------------------------------------
  # The result.
  # -----------------------------------------------------------------------

  expect_true(is_mieco(f0, 'source') && is.matrix(f0) && is.numeric(f0))
  expect_identical(class(f0), c('mieco', 'matrix', 'array'))
  expect_identical(attr(f0, '.mieco')$fn, 'feast')
  expect_identical(attr(f0, '.mieco')$plots, 'bar')
  expect_identical(dimnames(f0), list(paste0('sink', 1:4), c(paste0('src', 1:3), 'Unknown')))
  expect_equal(unname(rowSums(f0)), rep(1, 4))
  expect_true(all(f0 >= 0))
  expect_identical(attr(f0, 'method'), 'feast')
  expect_identical(names(attr(f0, 'n_iters')), rownames(f0))
  expect_true(is.integer(attr(f0, 'n_iters')) && is.logical(attr(f0, 'converged')) && is.double(attr(f0, 'log_lik')))
  expect_null(attr(f0, 'sd'))
  expect_identical(result_parts(f0), c('proportions', 'fit'))
  df <- as.data.frame(f0)
  expect_identical(names(df), c('sample', colnames(f0)))
  ft <- as.data.frame(f0, part = 'fit')
  expect_identical(names(ft), c('sample', 'n_iters', 'converged', 'log_lik'))
  expect_identical(ft$n_iters, unname(attr(f0, 'n_iters')))
  fn <- f0; dimnames(fn) <- list(NULL, colnames(f0))
  expect_identical(as.data.frame(fn, part = 'fit')$sample, as.character(1:4))
  mt <- paste(methods_text(f0), collapse = ' ')
  expect_true(grepl('estimated with FEAST', mt) && grepl('Shenhav', mt))
  expect_identical(attr(feast(s$counts, s$labels, environments = TRUE), '.mieco')$history[[1]]$args$environments, TRUE)

  out <- utils::capture.output(print(f0))
  expect_true(any(grepl('Source contributions (FEAST)', out, fixed = TRUE)))
  expect_false(any(grepl('draws', out)))
  grDevices::pdf(NULL)
  v <- withVisible(plot(f0))
  expect_true(identical(v$value, f0) && !v$visible)
  expect_true(identical(withVisible(plot_bar(f0, horiz = TRUE))$visible, FALSE))
  grDevices::dev.off()
  expect_identical(source_tracker_name('feast'), 'FEAST')


  # -----------------------------------------------------------------------
  # Edge cases.
  # -----------------------------------------------------------------------

  small <- rbind(
    a1 = c(50, 30, 20, 0, 0), a2 = c(40, 40, 20, 0, 0),
    b1 = c(0, 10, 20, 70, 0), b2 = c(0, 20, 10, 70, 0),
    s1 = c(25, 20, 20, 35, 0), s2 = c(0, 0, 0, 0, 100) )
  sl <- c('a', 'a', 'b', 'b', NA, NA)

  # One source.
  f1 <- feast(small[c(1, 5, 6), ], c('a', NA, NA))
  expect_identical(colnames(f1), c('a1', 'Unknown'))
  expect_equal(unname(rowSums(f1)), c(1, 1))
  expect_identical(unname(unclass(f1)[2, ]), c(0, 1))
  # Sources named by sample; environments by label; data columns.
  expect_identical(colnames(feast(small, sl)), c('a1', 'a2', 'b1', 'b2', 'Unknown'))
  meta <- data.frame(env = sl, row.names = rownames(small))
  expect_identical(no_mieco(feast(small, 'env', meta)), no_mieco(feast(small, sl)))
  expect_identical(no_mieco(feast(small, setNames(rev(sl), rev(rownames(small))))), no_mieco(feast(small, sl)))
  # Unnamed tables: samples named by position.
  fu <- feast(unname(small), sl)
  expect_identical(dimnames(fu), list(c('5', '6'), c('1', '2', '3', '4', 'Unknown')))
  # A sample named "Unknown" is fine as an environment's member, not as a
  # source of its own.
  su <- small; rownames(su)[1] <- 'Unknown'
  expect_error(feast(su, sl), 'called "Unknown": .* Rename the sample')
  expect_true(is_mieco(feast(su, sl, environments = TRUE), 'source'))
  expect_error(feast(small, c('Unknown', sl[-1]), environments = TRUE), 'Rename it in `sources`')


  # -----------------------------------------------------------------------
  # Errors and warnings.
  # -----------------------------------------------------------------------

  expect_error(feast(small, sl, depth = 101L), '4 source samples have fewer than `depth` \\(101\\) reads \\(the shallowest has 100\\)')
  s7 <- small; s7['a1', ] <- s7['a1', ] * 2
  expect_error(feast(s7[c(1, 3, 5, 6), ], c('a', 'b', NA, NA), depth = 150L), "1 source sample has fewer than `depth` \\(150\\) reads \\(the shallowest has 100\\): 'b1'")
  w <- tryCatch(feast(small, sl, depth = 101L), error = identity)
  expect_identical(w$samples, c('a1', 'a2', 'b1', 'b2'))
  s6 <- small; s6['s1', ] <- s6['s1', ] / 5
  expect_warning(
    fw <- feast(s6, sl, depth = 100L),
    "1 sink has fewer than `depth` (100) reads, and was left out: 's1'.", fixed = TRUE, class = 'mieco_sinks_dropped' )
  expect_identical(rownames(fw), 's2')
  expect_warning(
    fz <- feast(rbind(small, s3 = 0), c(sl, NA)),
    "1 sink has no reads, and was left out: 's3'.", fixed = TRUE, class = 'mieco_sinks_dropped' )
  expect_identical(no_mieco(fz), no_mieco(feast(small, sl)))
  expect_error(feast(rbind(small[1:4, ], s3 = 0), c(sl[1:4], NA)), 'Every sink has no reads')
  expect_error(suppressWarnings(feast(s6[c(1:5), ], sl[1:5], depth = 100L)), 'Every sink has fewer than `depth`')
  expect_error(feast(rbind(small, z = 0), c(sl, 'z')), "Source 'z' has no reads")
  expect_error(feast(rbind(small, z = 0, y = 0), c(sl, 'z', 'z'), environments = TRUE), "Source 'z' has no reads")
  expect_error(feast(rbind(small, z = 0, y = 0), c(sl, 'z', 'y')), "Sources 'z', 'y' have no reads")
  expect_error(feast(small, rep('a', 6)), 'no sinks')
  expect_error(feast(small, rep(NA, 6)), 'no source samples')
  expect_error(feast(small), '`sources` is required')
  expect_error(feast_details(small), '`sources` is required')
  expect_error(feast(small, sl[1:5]), '`sources`')
  expect_error(feast(small + 0.5, sl), 'whole numbers')
  expect_error(feast(-small, sl), 'negative')
  hugem <- small; hugem[5, 1:2] <- 2e9
  expect_error(feast(hugem, sl), 'more than 2\\^31 - 1 reads')
  for (bad in list(NA, 'yes', c(TRUE, FALSE)))
    expect_error(feast(small, sl, environments = bad), '`environments` must be TRUE or FALSE')
  for (bad in list(0, -1, 1.5, NA, 'a', c(1, 2)))
    expect_error(feast(small, sl, depth = bad), '`depth` must be a single positive integer')
  for (bad in list(0, 1.5, NA, 'a', 1e9))
    expect_error(feast(small, sl, max_iters = bad), '`max_iters`')
  for (bad in list(0, -1, NA, Inf, 'a', c(1, 2)))
    expect_error(feast(small, sl, tol = bad), '`tol`')
  expect_error(feast(small, sl, seed = 1.5), '`seed`')
  expect_error(feast(small, sl, cpus = 0), '`cpus`')

#})

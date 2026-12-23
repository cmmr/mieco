# (Build tier. The validation tier's tests/full/validation/test-phate.r has the rest.)

#test_that("phate", {

  # phate() is written from Moon et al. (2019) alone. The reference
  # implementation is under a non-commercial licence, so none of its outputs
  # are stored (the owner's decision, 2026-12-21; plans/phate.md): these
  # tests rest on small cases worked out by hand, closed forms, an R
  # transcription of the paper's equations, and invariants.

  # The potential distances, straight from C: list(potential, t, entropy,
  # membership, top, vne_ok). t = 0 chooses it.
  pot <- function (dm, k = 5L, decay = 40, t = 0L, gamma = 1, cpus = 1L)
    .Call(C_phate, as.double(dm), attr(dm, 'Size'), as.integer(k), decay,
          as.integer(t), 100L, (1 - gamma) / 2, cpus)

  # The same in R, from the paper's equations 1 to 6 and 20.
  ref_operator <- function (D, k, decay) {
    n   <- nrow(D)
    eps <- vapply(seq_len(n), function (i) sort(D[i, -i])[[k]], 0)
    G   <- exp(-(D / eps)^decay)
    G[D == 0] <- 1
    G[G < 1e-4] <- 0
    K   <- (G + t(G)) / 2
    list(K = K, P = K / rowSums(K))
  }
  ref_pot <- function (dm, k = 5, decay = 40, t = 1, gamma = 1) {
    P <- ref_operator(as.matrix(dm), k, decay)$P
    R <- P
    for (i in seq_len(t - 1)) R <- R %*% P
    h <- (1 - gamma) / 2
    as.vector(dist(if (h == 0) -log(R + 2^-26) else R^h / h))
  }
  ref_entropy <- function (dm, k = 5, decay = 40) {
    K   <- ref_operator(as.matrix(dm), k, decay)$K
    s   <- sqrt(rowSums(K))
    lam <- abs(eigen(K / outer(s, s), symmetric = TRUE, only.values = TRUE)$values)
    vapply(1:100, function (t) { p <- lam^t / sum(lam^t); p <- p[p > 0]; -sum(p * log(p)) }, 0)
  }
  ref_knee <- function (H) {
    err <- function (i) sum(abs(stats::lm.fit(cbind(1, i), H[i])$residuals))
    e   <- vapply(2:99, function (t) err(1:t) + err(t:100), 0)
    which(e <= min(e) + 1e-9 * max(H))[[1]] + 1L
  }


  #--------------------------------------------------
  # By hand: samples at 0, 1 and 3 on a line, with one
  # neighbour each, so bandwidths of 1, 1 and 2, and a
  # Gaussian kernel. exp(-3^2) is above the threshold.
  #--------------------------------------------------
  dm3 <- dist(c(0, 1, 3))
  a   <- exp(-1)                            # samples 1 and 2
  b   <- (exp(-9) + exp(-9 / 4)) / 2        # samples 1 and 3
  c   <- (exp(-4) + exp(-1)) / 2            # samples 2 and 3
  P   <- rbind(c(1, a, b) / (1 + a + b), c(a, 1, c) / (1 + a + c), c(b, c, 1) / (1 + b + c))
  # gamma = -1: distances between the probabilities themselves.
  expect_equal(pot(dm3, 1, 2, 1, -1)$potential, as.vector(dist(P)), tolerance = 1e-14)
  # Two steps; square roots (twice the Hellinger distance, times sqrt(2)); logarithms.
  P2  <- P %*% P
  expect_equal(pot(dm3, 1, 2, 2,  0)$potential, 2 * as.vector(dist(sqrt(P2))), tolerance = 1e-14)
  expect_equal(pot(dm3, 1, 2, 2,  1)$potential, as.vector(dist(log(P2 + 2^-26))), tolerance = 1e-14)
  rm(a, b, c)


  #--------------------------------------------------
  # Closed forms. Samples all at the same distance:
  # every pair is linked by a = exp(-1), and P has the
  # eigenvalues 1, and n - 1 times r = (1 - a) / (1 +
  # (n - 1) a). Rows of P^t differ by r^t in two places.
  #--------------------------------------------------
  n  <- 12L
  dq <- stats::as.dist(matrix(3, n, n))
  a  <- exp(-1)
  r  <- (1 - a) / (1 + (n - 1) * a)
  x  <- pot(dq, 5, 40, 2, -1)
  expect_equal(x$potential, rep(sqrt(2) * r^2, n * (n - 1) / 2), tolerance = 1e-12)
  expect_null(x$entropy)
  H  <- pot(dq)$entropy
  p0 <- 1 / (1 + (n - 1) * r^(1:5)); p1 <- r^(1:5) * p0
  expect_equal(H[1:5], -(p0 * log(p0) + (n - 1) * p1 * log(p1)), tolerance = 1e-10)

  # The paper's full circle (Supplementary Figure 2A). Each sample is linked
  # to the one before and after it by a, so P's eigenvalues are
  # (1 + 2 a cos(2 pi j / n)) / (1 + 2 a), and the embedding is a circle.
  n    <- 100L
  th   <- 2 * pi * seq_len(n) / n
  ring <- cbind(cos(th), sin(th))
  x    <- pot(dist(round(ring, 12)), 2)
  lam  <- (1 + 2 * a * cos(2 * pi * seq_len(n) / n)) / (1 + 2 * a)
  expect_equal(
    x$entropy,
    vapply(1:100, function (t) { p <- lam^t / sum(lam^t); -sum(p * log(p)) }, 0),
    tolerance = 1e-10 )
  expect_identical(x$t, ref_knee(x$entropy))
  y <- phate(dist(round(ring, 12)), n_neighbors = 2)
  radius <- sqrt(rowSums(y^2))
  expect_true(diff(range(radius)) < 1e-6 * mean(radius))
  expect_true(cor(dist(y), dist(ring)) > 1 - 1e-6)
  rm(a, H, lam, x, y)


  #--------------------------------------------------
  # Against the R transcription, over the options.
  #--------------------------------------------------
  dm <- bray(iris[, 1:4])
  expect_equal(pot(dm, 5, 40, 20)$potential, ref_pot(dm, 5, 40, 20), tolerance = 1e-12)
  expect_equal(pot(dm, 12, 3, 4, 0.5)$potential, ref_pot(dm, 12, 3, 4, 0.5), tolerance = 1e-12)
  x <- pot(dm, 10)
  expect_equal(x$entropy, ref_entropy(dm, 10), tolerance = 1e-10)
  expect_identical(x$t, ref_knee(ref_entropy(dm, 10)))
  expect_true(x$vne_ok)

  # Duplicates: more of them than neighbours, so bandwidths of 0.
  dd <- dist(rep(c(1, 2, 3, 5, 8), each = 4))
  x  <- pot(dd, 3, 2, 3)
  expect_identical(x$membership, rep(1:5, each = 4))
  expect_equal(x$potential, ref_pot(dd, 3, 2, 3), tolerance = 1e-12)


  #--------------------------------------------------
  # The result.
  #--------------------------------------------------
  expect_message(phate(dm, n_neighbors = 30), '^t = [0-9]+: the knee of the von Neumann entropy.$', class = 'mieco_auto')
  p <- suppressMessages(phate(dm, n_neighbors = 30))
  x <- pot(dm, 30)

  expect_identical(dim(p), c(150L, 2L))
  expect_identical(colnames(p), c('PHATE1', 'PHATE2'))
  expect_identical(
    names(attributes(no_mieco(p))),
    c('dim', 'dimnames', 'method', 'eig', 'prop', 't', 'n_neighbors', 'decay', 'gamma', 'stress',
      'converged', 'n_iters', 'components', 'membership', 'entropy', 'class') )
  expect_identical(attr(p, 'method'), 'phate')
  expect_identical(attr(p, 'eig'),  c(NA_real_, NA_real_))
  expect_identical(attr(p, 't'), x$t)
  expect_identical(attr(p, 'entropy'), x$entropy)
  expect_identical(attr(p, 'n_neighbors'), 30L)
  expect_identical(attr(p, 'decay'), 40)
  expect_identical(attr(p, 'gamma'), 1)
  expect_identical(attr(p, 'components'), 1L)
  expect_identical(attr(p, 'membership'), rep(1L, 150))
  expect_equal(unname(colMeans(p)), c(0, 0))

  # The last step is mds() of the potential distances, from the PCoA start.
  V <- structure(x$potential, Size = 150L, class = 'dist')
  m <- mds(V, n_starts = 0)
  expect_identical(as.vector(p), as.vector(m))
  expect_identical(attr(p, 'stress'),    attr(m, 'stress'))
  expect_identical(attr(p, 'converged'), attr(m, 'converged'))
  expect_identical(attr(p, 'n_iters'),   attr(m, 'n_iters'))
  expect_equal(attr(p, 'stress'), sqrt(sum((dist(p) - V)^2) / sum(V^2)), tolerance = 1e-6)

  # A given t: no entropy, and the same as when it was chosen.
  pt <- phate(dm, n_neighbors = 30, t = x$t)
  expect_null(attr(pt, 'entropy'))
  expect_identical(as.vector(pt), as.vector(p))

  # Title, methods, plot.
  expect_identical(
    mieco_title(p),
    'Potential of Heat-diffusion for Affinity-based Trajectory Embedding of Bray-Curtis Dissimilarity' )
  expect_identical(no_mieco(suppressMessages(dist_ord(dm, 'PHATE', n_neighbors = 30))), no_mieco(p))
  txt <- paste(format(methods_text(p)), collapse = ' ')
  expect_true(grepl('phate(', txt, fixed = TRUE))
  expect_true(grepl('Moon', txt, fixed = TRUE))
  grDevices::pdf(NULL)
  expect_silent(plot(p, 'Species', iris))
  grDevices::dev.off()
  expect_true(grepl('^Stress = 0\\.', ord_subtitle(p)))
  expect_identical(ord_caption(pt), sprintf('30 nearest neighbours, decay 40, %d diffusion steps', x$t))
  expect_error(ord_biplot(p, iris[, 1:4]))

  # Names kept, from a matrix too; more axes; n_axes capped.
  M  <- as.matrix(dm)[1:12, 1:12]
  dimnames(M) <- list(paste0('s', 1:12), paste0('s', 1:12))
  p3 <- phate(M, n_axes = 3, n_neighbors = 4, t = 3)
  expect_identical(rownames(p3), paste0('s', 1:12))
  expect_identical(names(attr(p3, 'membership')), paste0('s', 1:12))
  expect_identical(ncol(p3), 3L)
  expect_identical(ncol(phate(dm3, n_axes = 5, t = 1)), 2L)

  # The scale of dm doesn't matter.
  expect_identical(as.vector(phate(dm * 1024, 2, 30, t = 5)), as.vector(phate(dm, 2, 30, t = 5)))


  #--------------------------------------------------
  # Threads, and R's random numbers untouched.
  #--------------------------------------------------
  set.seed(1)
  big <- dist(matrix(rnorm(260 * 4), 260) + 4 * seq(0, 1, length.out = 260))
  rs  <- .Random.seed
  b1  <- phate(big, cpus = 1)
  expect_identical(phate(big, cpus = 2), b1)
  expect_identical(.Random.seed, rs)
  rm(rs)


  #--------------------------------------------------
  # Separate groups: a warning, and each group's
  # samples together. (Zero blocks in the matrix whose
  # eigenvalues are taken once crashed its reduction.)
  #--------------------------------------------------
  two <- dist(c(1:8, 101:108, 201:209))
  expect_warning(g <- phate(two, n_neighbors = 2), '3 connected components')
  expect_identical(attr(g, 'components'), 3L)
  expect_identical(attr(g, 'membership'), rep(1:3, c(8, 8, 9)))
  expect_true(all(is.finite(g)))
  cl <- stats::cutree(stats::hclust(dist(g), 'single'), 3)
  expect_identical(as.vector(cl), rep(1:3, c(8, 8, 9)))


  #--------------------------------------------------
  # Small inputs.
  #--------------------------------------------------
  p1 <- phate(stats::as.dist(matrix(0, 1, 1)))
  expect_identical(dim(p1), c(1L, 0L))
  expect_identical(attr(p1, 't'), NA_integer_)
  expect_identical(attr(p1, 'components'), 1L)
  p0 <- phate(stats::as.dist(matrix(0, 0, 0)))
  expect_identical(dim(p0), c(0L, 0L))
  expect_identical(attr(p0, 'components'), 0L)

  # Two samples: linked by exp(-1), and their coordinates half the
  # potential distance from the center.
  p2 <- phate(dist(1:2), t = 1)
  q  <- log(c(1, exp(-1)) / (1 + exp(-1)) + 2^-26)
  expect_equal(as.vector(p2), c(1, -1) * sqrt(2) * diff(rev(q)) / 2, tolerance = 1e-8)

  # Too few neighbours: said for "auto", a warning for a number.
  expect_message(phate(dist(c(1, 2, 4, 8)), t = 1), 'n_neighbors = 3: there are 3 other samples.', fixed = TRUE)
  expect_warning(phate(dist(c(1, 2, 4, 8)), n_neighbors = 9, t = 1), 'more than the 3 other samples; using 3')

  # Potential distances with one dimension (two places, each with two
  # samples): the second axis starts from random numbers, and shrinks.
  d2  <- dist(c(1, 1, 2, 2))
  s1  <- phate(d2, n_neighbors = 3, t = 1)
  expect_identical(phate(d2, n_neighbors = 3, t = 1), s1)
  expect_identical(ncol(s1), 2L)
  expect_true(max(abs(s1[, 2])) < 0.01 * max(abs(s1[, 1])))


  #--------------------------------------------------
  # Invalid input.
  #--------------------------------------------------
  expect_error(phate(dm, n_axes = 0),        '`n_axes` must be')
  expect_error(phate(dm, n_neighbors = 0),   '`n_neighbors` must be')
  expect_error(phate(dm, n_neighbors = 2.5), '`n_neighbors` must be')
  expect_error(phate(dm, decay = 0),         '`decay` must be')
  expect_error(phate(dm, decay = Inf),       '`decay` must be')
  expect_error(phate(dm, t = 0),             '`t` must be')
  expect_error(phate(dm, t = 1.5),           '`t` must be')
  expect_error(phate(dm, t = 'knee'),        '`t` must be')
  expect_error(phate(dm, gamma = 1.1),       '`gamma` must be')
  expect_error(phate(dm, gamma = -2),        '`gamma` must be')
  expect_error(phate(dm, seed = 0.5))
  expect_error(phate(dm, cpus = 0))
  expect_error(phate(dist(c(1, 2, NA))),     '`dm` must not contain')
  expect_error(phate(dist(c(1, 1, 1))),      'at least one distance greater than 0')
  # So many steps that the walk has forgotten its start.
  expect_error(phate(dq, t = 50),            'no longer depends on where it started')

#})

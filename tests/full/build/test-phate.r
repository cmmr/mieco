# (Build tier. The validation tier's tests/full/validation/test-phate.r has the rest.)

#test_that("phate", {

source('../figure_parts.r', local = TRUE)

  # phate() is written from Moon et al. (2019) and from a specification of
  # what the reference implementation, PHATE, computes. PHATE is under a
  # non-commercial licence, so none of its outputs are stored (the owner's
  # decision, 2026-12-21; plans/phate.md): these tests rest on small cases
  # worked out by hand, closed forms, an R transcription of the specified
  # equations, and invariants.

  # The potential distances, straight from C: list(potential, t, entropy,
  # membership, top, vne_ok). t = 0 chooses it.
  pot <- function (dm, k = 5L, decay = 40, t = 0L, gamma = 1, cpus = 1L)
    .Call(C_phate, as.double(dm), attr(dm, 'Size'), as.integer(k), decay,
          as.integer(t), 100L, (1 - gamma) / 2, cpus)

  # The same in R, from the specified equations.
  ref_operator <- function (D, k, decay) {
    n   <- nrow(D)
    eps <- vapply(seq_len(n), function (i) sort(D[i, -i])[[k]], 0)
    G   <- exp(-(D / eps)^decay)
    G[D == 0] <- 1
    G[G < 1e-4] <- 0
    K   <- (G + t(G)) / 2
    K / rowSums(K)
  }
  ref_pot <- function (P, t = 1, gamma = 1) {
    R <- P
    for (i in seq_len(t - 1)) R <- R %*% P
    h <- (1 - gamma) / 2
    as.vector(dist(if (h == 0) -log(R + 1e-7) else R^h / h))
  }
  # After 1 to 100 steps, from the singular values.
  ref_entropy <- function (P) {
    s <- svd(P, 0, 0)$d
    vapply(1:100, function (x) { q <- s^x / sum(s^x) + 2^-52; -sum(q * log(q)) }, 0)
  }
  # The positions x are 0 to 99, and the knee's is t. The second line is
  # fitted from x - 1, and its errors counted from x.
  ref_knee <- function (H) {
    x   <- 0:99
    fit <- function (i) stats::lm.fit(cbind(1, x[i]), H[i])$residuals
    e   <- vapply(1:98, function (b) sum(abs(fit(x <= b))) + sum(abs(fit(x >= b - 1)[-1])), 0)
    which(e <= min(e) + 1e-9 * max(H))[[1]]
  }
  # SMACOF from eigenvectors times eigenvalues, and the Procrustes fit, of the
  # potential distances in mieco's steps (plans/perturbation.md, "PHATE's saddles").
  ref_embed <- function (V, n, k = 2) {
    step <- 2^(floor(log2(max(V))) + 1 - 30)
    V  <- floor(V / step + 0.5 + 1e-6) * step
    V  <- as.matrix(structure(V, Size = n, class = 'dist'))
    J  <- diag(n) - 1 / n
    e  <- eigen(J %*% V^2 %*% J, symmetric = TRUE)
    o  <- order(-abs(e$values))[seq_len(k)]
    y0 <- vapply(o, function (j) {
      v <- e$vectors[, j]
      e$values[[j]] * v * sign(v[[which(abs(v) >= max(abs(v)) * (1 - 1e-8))[[1]]]])
    }, numeric(n))
    y  <- y0; S <- NA; steps <- 0L
    repeat {
      d <- as.matrix(dist(y))
      B <- ifelse(d > 0, V / d, 0)
      y <- (rowSums(B) * y - B %*% y) / n
      d <- as.matrix(dist(y))
      last  <- S
      S     <- sum((V - d)^2) / 2
      steps <- steps + 1L
      if (steps == 3000L || (steps > 1L && (last - S) / (sum(d^2) / 2) < 1e-6)) break
    }
    unit <- function (m) { m <- scale(m, scale = FALSE)[, , drop = FALSE]; m / sqrt(sum(m^2)) }
    y    <- unit(y)
    sv   <- svd(crossprod(unit(y0), y))
    list(y = unname(sum(sv$d) * y %*% sv$v %*% t(sv$u)), steps = steps, stress = sqrt(S / (sum(V^2) / 2)))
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
  expect_equal(pot(dm3, 1, 2, 2,  1)$potential, as.vector(dist(log(P2 + 1e-7))), tolerance = 1e-14)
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
  # (1 + 2 a cos(2 pi j / n)) / (1 + 2 a), and its singular values the same.
  # The embedding is a circle.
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
  D  <- as.matrix(dm)
  expect_equal(pot(dm, 5, 40, 20)$potential, ref_pot(ref_operator(D, 5, 40), 20), tolerance = 1e-12)
  expect_equal(pot(dm, 12, 3, 4, 0.5)$potential, ref_pot(ref_operator(D, 12, 3), 4, 0.5), tolerance = 1e-12)
  x <- pot(dm, 10)
  H <- ref_entropy(ref_operator(D, 10, 40))
  expect_equal(x$entropy, H, tolerance = 1e-7)
  expect_identical(x$t, ref_knee(H))
  expect_true(x$vne_ok)

  # Duplicates: more of them than neighbours, so bandwidths of 0.
  dd <- dist(rep(c(1, 2, 3, 5, 8), each = 4))
  x  <- pot(dd, 3, 2, 3)
  expect_identical(x$membership, rep(1:5, each = 4))
  expect_equal(x$potential, ref_pot(ref_operator(as.matrix(dd), 3, 2), 3), tolerance = 1e-12)

  # The embedding.
  for (k in 2:3) {
    x <- pot(dm, 30, 40, 5)
    r <- ref_embed(x$potential, 150, k)
    p <- phate(dm, n_axes = k, n_neighbors = 30, t = 5)
    expect_equal(unname(unclass(p)[, ]), r$y, tolerance = 1e-8)
    expect_identical(attr(p, 'n_iters'), r$steps)
    expect_equal(attr(p, 'stress'), r$stress, tolerance = 1e-8)
  }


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
  expect_true(attr(p, 'converged'))

  # Centered, without units, and signed so that each axis's largest
  # coordinate is negative.
  expect_equal(unname(colMeans(p)), c(0, 0))
  expect_true(sum(p^2) <= 1 && sum(p^2) > 0.5)
  expect_true(min(p[, 1]) < -max(p[, 1]))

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
  expect_identical(ncol(phate(dm3, n_axes = 5, n_neighbors = 1, t = 1)), 2L)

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

  # Two samples: at unit sum of squares, around 0. One neighbour is the
  # least there is.
  p2 <- phate(dist(1:2), t = 1)
  expect_equal(as.vector(p2), c(-1, 1) / sqrt(2), tolerance = 1e-12)
  expect_identical(attr(p2, 'n_neighbors'), 1L)

  # At most n - 2 neighbours: said for "auto", a warning for a number.
  expect_message(phate(dist(c(1, 2, 4, 8)), t = 1), 'n_neighbors = 2: there are 4 samples.', fixed = TRUE)
  expect_warning(phate(dist(c(1, 2, 4, 8)), n_neighbors = 3, t = 1), 'too many for 4 samples; using 2')
  expect_silent(phate(dist(c(1, 2, 4, 8)), n_neighbors = 2, t = 1))

  # `gamma` just below 1.
  expect_warning(x <- phate(dm3, n_neighbors = 1, t = 2, gamma = 0.995), 'using 0.99')
  expect_identical(attr(x, 'gamma'), 0.99)
  expect_identical(as.vector(x), as.vector(phate(dm3, n_neighbors = 1, t = 2, gamma = 0.99)))

  # Potential distances with one dimension (two places, each with two
  # samples): the second axis is 0.
  s1 <- phate(dist(c(1, 1, 2, 2)), n_neighbors = 2, t = 1)
  expect_equal(unname(unclass(s1)[, ]), cbind(c(-1, -1, 1, 1) / 2, 0), tolerance = 1e-12)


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
  expect_error(phate(dm, cpus = 0))
  expect_error(phate(dist(c(1, 2, NA))),     '`dm` must not contain')
  expect_error(phate(dist(c(1, 1, 1))),      'at least one distance greater than 0')
  # So many steps that the walk has forgotten its start.
  expect_error(phate(dq, t = 50),            'no longer depends on where it started')

#})

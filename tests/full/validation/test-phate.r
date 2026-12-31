# (Validation tier. The build tier's tests/full/build/test-phate.r has the rest.)

#test_that("phate", {

  # phate() is written from Moon et al. (2019) and from a specification of
  # what the reference implementation computes, none of whose outputs are
  # stored (its licence is non-commercial; the owner's decision, 2026-12-21;
  # plans/phate.md). The evidence that it is right: an R transcription of
  # the specified equations over many configurations, and the paper's own
  # measure of quality on data whose shape is known.

  quiet <- function (expr) suppressMessages(suppressWarnings(expr))
  pot   <- function (dm, k = 5L, decay = 40, t = 0L, gamma = 1, cpus = 1L)
    .Call(C_phate, as.double(dm), attr(dm, 'Size'), as.integer(k), decay,
          as.integer(t), 100L, (1 - gamma) / 2, cpus)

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


  # A tree like the paper's artificial tree (Online Methods, "Construction
  # of the Artificial Tree Test Case"): each branch moves along 4 dimensions
  # of its own, from the end of its parent (0: the root), with noise.
  # Returns the distances and the distances along the tree.
  tree_data <- function (seed, parent = c(0, 1, 1, 2, 2), m = 40, len = 3, sd = 0.15) {
    set.seed(seed)
    nb  <- length(parent)
    s   <- seq(0, 1, length.out = m)
    # along[i, b]: how far sample i has gone down branch b.
    along <- matrix(0, nb * m, nb)
    for (b in seq_len(nb)) {
      rows <- (b - 1) * m + seq_len(m)
      along[rows, b] <- s
      a <- parent[[b]]
      while (a > 0) { along[rows, a] <- 1; a <- parent[[a]] }
    }
    X <- along[, rep(seq_len(nb), each = 4)] * len
    list(
      dm       = dist(X + stats::rnorm(length(X), 0, sd)),
      geodesic = dist(along, 'manhattan'),
      branch   = rep(seq_len(nb), each = m) )
  }


  #--------------------------------------------------
  # The R transcription, over datasets and options.
  #--------------------------------------------------
  set.seed(4)
  sets <- list(
    iris   = bray(iris[, 1:4]),
    tree   = tree_data(1)$dm,
    noise  = dist(matrix(rnorm(120 * 6), 120)),
    groups = dist(matrix(rnorm(90 * 3), 90) + 30 * rep(1:3, 30)),
    dups   = dist(rep(c(1, 2, 3, 5, 8, 9), each = 7)) )

  for (nm in names(sets)) {
    dm <- sets[[nm]]
    D  <- as.matrix(dm)
    for (k in c(3, 5, 15)) for (decay in c(2, 10, 40)) {
      info <- paste(nm, k, decay)
      P <- ref_operator(D, k, decay)
      x <- pot(dm, k, decay)
      expect_equal(x$entropy, ref_entropy(P), tolerance = 1e-7, info = info)
      expect_identical(x$t, ref_knee(x$entropy), info = info)
      for (gamma in c(-1, 0, 0.5, 1)) for (t in c(1, 7, 30)) {
        # Relative to the potentials: as the walks even out, the distances
        # between them shrink to rounding.
        x <- pot(dm, k, decay, t, gamma)
        expect_true(max(abs(x$potential - ref_pot(P, t, gamma))) < 1e-12 * x$top, info = paste(info, gamma, t))
      }
      # The embedding, in as many steps, where its axes are well defined.
      if (nm %in% c('iris', 'tree', 'noise') && decay > 2) for (gamma in c(0, 1)) {
        r <- ref_embed(pot(dm, k, decay, 7, gamma)$potential, nrow(D))
        p <- quiet(phate(dm, n_neighbors = k, decay = decay, t = 7, gamma = gamma))
        expect_equal(unname(unclass(p)[, ]), r$y, tolerance = 1e-6, info = paste(info, gamma))
        expect_identical(attr(p, 'n_iters'), r$steps, info = paste(info, gamma))
      }
    }
  }


  #--------------------------------------------------
  # Large n: threads, and the eigenvalues of a matrix
  # in blocks, against R's solver.
  #--------------------------------------------------
  set.seed(2)
  X   <- matrix(rnorm(700 * 5), 700)
  X[, 1] <- X[, 1] * 6
  big <- dist(X)
  p   <- quiet(phate(big, cpus = 1))
  for (cpus in c(2, 4)) expect_identical(quiet(phate(big, cpus = cpus)), p, info = cpus)
  X[401:700, 2] <- X[401:700, 2] + 100
  big <- dist(X)
  expect_equal(pot(big, cpus = 2L)$entropy, ref_entropy(ref_operator(as.matrix(big), 5, 40)), tolerance = 1e-7)
  for (cpus in c(1, 4)) for (gamma in c(-1, 0.5)) expect_identical(
    pot(big, 5, 3, 12, gamma, as.integer(cpus)), pot(big, 5, 3, 12, gamma, 2L), info = paste(cpus, gamma) )


  #--------------------------------------------------
  # Known shapes. The paper's measure (DEMaP) is the
  # rank correlation of the plot's distances with those
  # along the noiseless shape.
  #--------------------------------------------------
  demap <- function (x, geodesic) cor(as.vector(dist(x)), as.vector(geodesic), method = 'spearman')

  # A single trajectory, three branches from one point, and a tree of five,
  # each from five draws of the noise.
  shapes <- list(
    line = list(parent = 0,             m = 150, sd = 0.15, least = 0.9),
    star = list(parent = c(0, 0, 0),    m = 70,  sd = 0.3,  least = 0.9),
    tree = list(parent = c(0, 1, 1, 2, 2), m = 40, sd = 0.4, least = 0.8) )
  for (nm in names(shapes)) {
    sh <- shapes[[nm]]
    q  <- vapply(1:5, function (seed) {
      z <- tree_data(seed, sh$parent, sh$m, sd = sh$sd)
      demap(quiet(phate(z$dm)), z$geodesic)
    }, 0)
    expect_true(mean(q) > sh$least, info = paste(nm, paste(round(q, 3), collapse = ' ')))
  }

  # A half circle (Supplementary Figure 2A), which the paper compares with a
  # diffusion map: distances on the plot follow the arc, and better.
  th   <- seq(0, pi, length.out = 100)
  half <- dist(cbind(cos(th), sin(th)))
  q    <- demap(quiet(phate(half)), dist(th))
  expect_true(q > 0.95)
  expect_true(q > demap(quiet(diffusion_map(half, n_axes = 2)), dist(th)))

  # Neighbours kept: trustworthiness (Venna & Kaski 2001) at 10 neighbours.
  trust <- function (dm, x, k = 10) {
    n  <- nrow(x)
    rk <- t(apply(as.matrix(dm), 1, rank, ties.method = 'first')) - 1
    y  <- as.matrix(dist(x)); diag(y) <- -1
    s  <- 0
    for (i in seq_len(n)) { nb <- order(y[i, ])[2:(k + 1)]; s <- s + sum(pmax(rk[i, nb] - k, 0)) }
    1 - 2 * s / (n * k * (2 * n - 3 * k - 1))
  }
  z <- tree_data(1)
  expect_true(trust(z$dm, quiet(phate(z$dm))) > 0.9)
  expect_true(trust(sets$iris, quiet(phate(sets$iris))) > 0.9)

  # The embedding fits the potential distances: better with more axes, and
  # its distances go with them.
  V  <- pot(z$dm)$potential
  st <- vapply(1:4, function (k) attr(quiet(phate(z$dm, n_axes = k)), 'stress'), 0)
  expect_true(all(diff(st) < 0))
  expect_true(cor(as.vector(dist(quiet(phate(z$dm)))), V) > 0.9)

  # The plot is much the same for times around the chosen one.
  t0 <- attr(quiet(phate(z$dm)), 't')
  y0 <- quiet(phate(z$dm))
  for (t in round(t0 * c(0.7, 1.5)))
    expect_true(cor(dist(quiet(phate(z$dm, t = t))), dist(y0)) > 0.9, info = t)

#})

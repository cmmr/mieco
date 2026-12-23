# (Validation tier. The build tier's tests/full/build/test-assoc_rmt.r has the rest.)

#test_that("assoc_rmt", {

  # assoc_rmt() and assoc_network(threshold = 'rmt'): against RMThreshold's
  # outputs (data-raw/expected/assoc_rmt.r), against base-R versions of the
  # unfolding and the tests, and their edge cases, determinism and argument
  # checks.


  # A correlation-like matrix from a symmetric one: scaled into [-1, 1]
  # off the diagonal, 1 on it.
  as_assoc <- function (a, s = max(abs(a)) * 1.001) {
    m <- a / s
    diag(m) <- 1
    dimnames(m) <- list(paste0('F', seq_len(nrow(m))), paste0('F', seq_len(nrow(m))))
    m
  }


  #----------------------------------------------------------------
  # The limits: a GOE matrix's spacings are the GOE's, a block-diagonal
  # matrix of small independent blocks has Poisson spacings.
  #----------------------------------------------------------------
  set.seed(7)
  g   <- matrix(rnorm(200 * 200), 200)
  bd <- matrix(0, 200, 200)
  for (b in 0:49) {
    i <- b * 4 + 1:4
    a <- matrix(rnorm(16), 4)
    bd[i, i] <- a + t(a)
  }


  #----------------------------------------------------------------
  # The result.
  #----------------------------------------------------------------


  # A title from a feature_assoc() result; alpha moves the cutoff.
  set.seed(1)
  basis <- matrix(rnorm(60 * 60), 60, 60)
  for (g in 0:3) basis[, g * 8 + 1:8] <- basis[, g * 8 + 1:8] + 1.5 * rnorm(60)
  cnt <- matrix(rpois(3600, exp(basis + 3)), 60, 60, dimnames = list(NULL, paste0('T', 1:60)))


  #----------------------------------------------------------------
  # Plots.
  #----------------------------------------------------------------
  grDevices::pdf(NULL)
  bd4 <- matrix(0, 420, 420)
  for (b in 0:104) {
    i <- b * 4 + 1:4
    a <- matrix(rnorm(16), 4)
    bd4[i, i] <- a + t(a)
  }
  grDevices::dev.off()


  #----------------------------------------------------------------
  # Arguments.
  #----------------------------------------------------------------



  # cpus 1, 2 and 4, on a larger matrix, both unfoldings.
  set.seed(11)
  big <- abs(cor(matrix(rnorm(80 * 300), 80)))
  for (g in 0:9) big[g * 12 + 1:12, g * 12 + 1:12] <- 0.7 + 0.2 * big[g * 12 + 1:12, g * 12 + 1:12]
  diag(big) <- 1
  big[lower.tri(big)] <- t(big)[lower.tri(big)]
  for (unf in c('spline', 'gaussian')) {
    b1 <- suppressWarnings(assoc_rmt(big, unfold = unf, cpus = 1))
    expect_identical(suppressWarnings(assoc_rmt(big, unfold = unf, cpus = 2)), b1)
    expect_identical(suppressWarnings(assoc_rmt(big, unfold = unf, cpus = 4)), b1)
  }

  # How often each limit is rejected at alpha = 0.01, on matrices of
  # either kind and of several sizes: near 1% when true, near 100% when
  # false (but for the smallest, where the tests have little power).
  set.seed(12)
  for (k in c(60, 200, 600)) {
    rej <- replicate(20, {
      g  <- matrix(rnorm(k * k), k)
      bd <- matrix(0, k, k)
      for (b in 0:(k / 4 - 1)) {
        i <- b * 4 + 1:4
        a <- matrix(rnorm(16), 4)
        bd[i, i] <- a + t(a)
      }
      xg <- suppressWarnings(assoc_rmt(as_assoc((g + t(g)) / 2), 0, cpus = 2))
      xp <- suppressWarnings(assoc_rmt(as_assoc(bd), 0, cpus = 2))
      c(xg$p_goe < 0.01, xg$p_poisson < 0.01, xp$p_poisson < 0.01, xp$p_goe < 0.01)
    })
    rate <- rowMeans(rej)
    expect_true(rate[[1]] <= 0.15 && rate[[3]] <= 0.15, info = paste('false rejections', k))
    expect_true(rate[[2]] >= if (k > 100) 1 else 0.6, info = paste('GOE: Poisson rejected', k))
    expect_true(rate[[4]] >= if (k > 100) 1 else 0.6, info = paste('Poisson: GOE rejected', k))
  }

#})

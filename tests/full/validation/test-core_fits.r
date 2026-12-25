# (Validation tier.)
#
# Kernels that take their fits and quantiles from the core's shared ones
# (linalg.h, stats.h), against R's: metagenomeseq()'s logistic regressions
# (glm.fit()), the quantiles of species_accumulation(), core_features() and
# volatility() (quantile(type = 7)). And which covariates ancombc() says
# stopped at `max_iters`. plans/core_linalg.md, "Decided and built".

quiet <- function (expr) suppressMessages(suppressWarnings(expr))
q7    <- function (x, p) stats::quantile(x, p, names = FALSE)

set.seed(42)

# metagenomeseq(): every feature's zero part. A feature that a group or the
# scaling factor separates has coefficients that hang on the last bits of
# exp() and log(), so on another platform only the rest are held to 1e-11.
worst <- c(all = 0, joined = 0)
for (i in 1:60) {
  n  <- 2L * sample(8:40, 1)
  D  <- sample(c(30L, 80L, 200L), 1)
  g  <- rep(c('a', 'b'), each = n / 2)
  mu <- exp(stats::rnorm(D, 1, 1.5))
  p0 <- stats::runif(D, 0, 0.7)
  x  <- sapply(seq_len(D), function (j) stats::rnbinom(n, mu = mu[[j]], size = 0.7) * (stats::runif(n) > p0[[j]]))
  x[g == 'a', 1:3] <- x[g == 'a', 1:3] + 1L
  x[1, ] <- x[1, ] + 1L
  dimnames(x) <- list(paste0('s', seq_len(n)), paste0('f', seq_len(D)))
  x <- x[, colSums(x > 0) > 1L]

  r  <- quiet(metagenomeseq_details(x, groups = g, cpus = 1L))
  nf <- attr(r$result, 'norm_factors')
  X  <- cbind(1, as.double(g == 'b'), log(nf / stats::median(nf)))
  B  <- quiet(t(apply(x > 0, 2L, function (y) stats::glm.fit(X, as.double(y), family = stats::binomial())$coefficients)))
  A  <- r$fit$fitzero[, 1:3]
  e  <- apply(abs(A - B) / pmax(abs(B), 1), 1L, max)
  joined <- apply(abs(B), 1L, max) < 10
  worst  <- pmax(worst, c(max(e), max(e[joined], 0)))
}
expect_true(worst[['all']] < 1e-3,     info = paste('furthest of all:', worst[['all']]))
expect_true(worst[['joined']] < 1e-11, info = paste('furthest of the rest:', worst[['joined']]))


# Quantiles: the same bits as quantile()'s, over plain values, ties, sparse
# tables and one value.
bad <- c(summary = 0L, prevalence = 0L, volatility = 0L)
for (i in 1:2000) {
  n <- sample(1:60, 1)
  m <- matrix(stats::rnorm(3 * n), n)
  if (i %% 3 == 0) m <- round(3 * m)
  p <- if (i %% 50 == 0) c(0, 1) else stats::runif(2)
  a <- .Call(C_species_summary, m, p, 1L)[3:4, , drop = FALSE]
  if (!identical(a, unname(apply(m, 2L, q7, p)))) bad[[1L]] <- bad[[1L]] + 1L

  # (The bootstrap means of three equal values are that value.)
  v <- stats::rnorm(1)
  a <- .Call(C_volatility_ci, rep(v, 3), c(0L, 3L), c(20L, i, 0L), stats::runif(1))
  if (max(abs(a - v)) > 4e-16 * max(1, abs(v))) bad[[3L]] <- bad[[3L]] + 1L
}
for (i in 1:300) {
  n <- sample(2:40, 1)
  D <- sample(2:30, 1)
  x <- matrix(stats::rpois(n * D, 5) * (stats::runif(n * D) < 0.6), n) + diag(1, n, D)
  x[, 1] <- x[, 1] + 1
  p <- c(0, 0.25, 0.5, 1, stats::runif(3))
  k <- .Call(C_feature_prevalence, x, 1L, NORM_PERCENT, rep(0L, n), 1L, 0, p, 1L)
  a <- unlist(k[vapply(k, length, 1L) == D * length(p)], use.names = FALSE)
  if (!identical(as.vector(a), as.vector(t(apply(x / rowSums(x), 2L, q7, p))))) bad[[2L]] <- bad[[2L]] + 1L
}
expect_identical(bad, c(summary = 0L, prevalence = 0L, volatility = 0L))


# ancombc(): the covariates named are those that go on when they may.
for (i in 1:25) {
  n <- 4L * sample(5:12, 1)
  D <- sample(c(30L, 100L), 1)
  x <- matrix(stats::rnbinom(n * D, mu = rep(exp(stats::rnorm(D, 2)), each = n), size = 0.8), n) + 1
  dimnames(x) <- list(paste0('s', seq_len(n)), paste0('f', seq_len(D)))
  d <- data.frame(g = rep(c('a', 'b'), n / 2), z = stats::rnorm(n), row.names = rownames(x))
  run <- function (m) {
    stuck <- character(0)
    r <- withCallingHandlers(ancombc(x, ~ g + z, d, max_iters = m, cpus = 1L), mieco_not_converged = function (w) {
      stuck <<- c(stuck, w$covariates)
      invokeRestart('muffleWarning') })
    list(n = attr(r, 'n_iters'), stuck = stuck)
  }
  a <- run(60L)
  b <- run(61L)
  expect_identical(a$stuck, names(b$n)[b$n == 61L], info = i)
}

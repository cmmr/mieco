# For the build and validation tiers' test-core_ancombc.r: the M-step of
# ancombc()'s bias EM (src/core/ancombc.c, ancombc_kappa()), which minimises
#
#   f(x) = 0.5 sum(resp (sq / (var + x) + log(var + x))),  x >= 0,
#
# held to the conditions for a minimum; and how far whole results move when
# only the order of the arithmetic does.

kappa_c <- function (var, sq, resp, x0)
  .Call(C_core_ancombc_kappa, as.double(var), as.double(sq), as.double(resp), as.double(x0))

# The derivative of f at x, as a share of its terms' sum.
kappa_slope <- function (x, var, sq, resp) {
  v <- var + x
  sum(resp * (1 / v - sq / v^2)) / sum(resp * (1 / v + sq / v^2))
}

kappa_f <- function (x, var, sq, resp) 0.5 * sum(resp * (sq / (var + x) + log(var + x)))

# Random M-steps, on every scale an EM meets: `var` over up to six orders,
# weights down to 1e-12, and starts at 0, at next to nothing and far off.
random_kappa <- function () {
  m   <- sample(c(1L, 2L, 5L, 20L, 200L), 1L)
  var <- 10^stats::runif(m, -stats::runif(1L, 0, 4), stats::runif(1L, 0, 2))
  k   <- sample(c(0, 1e-3, 0.1, 1, 30), 1L)
  list(
    var  = var,
    sq   = (var + k) * stats::rchisq(m, 1),
    resp = if (stats::runif(1L) < 0.5) stats::runif(m) else 10^stats::runif(m, -12, 0),
    x0   = sample(c(0, 1e-9, 1e-7, 10^stats::runif(1L, -5, 3)), 1L) )
}

# Names of what is wrong with the minimum of `a`; none when nothing is.
kappa_wrong <- function (a) {
  x <- with(a, kappa_c(var, sq, resp, x0))
  s <- with(a, kappa_slope(x, var, sq, resp))
  f <- function (x) with(a, kappa_f(x, var, sq, resp))
  c('not finite'  = !is.finite(x) || x < 0,
    'slope'       = x > 0 && abs(s) > 1e-14,
    'bound'       = x == 0 && s < -1e-15,
    'above start' = f(x) > f(a$x0) + 1e-13 * (1 + abs(f(a$x0))) )
}

# Fits of `fn` with the features in another order, whose sums are then added
# in another order: how far biases (absolutely) and p-values (as a share)
# move.
order_moves <- function (fn, x, ...) {
  a <- fn(x, ..., sensitivity = FALSE, cpus = 1L)
  b <- fn(x[, sample(ncol(x))], ..., sensitivity = FALSE, cpus = 1L)
  b <- b[match(paste(a$feature, a$covariate), paste(b$feature, b$covariate)), ]
  bias <- function (r) attr(r, 'bias')[, 'delta_em']
  p    <- abs(b$p_value / a$p_value - 1)
  list(a = a, b = b, bias = max(abs(bias(a) - bias(b))), p = max(p[a$p_value > 1e-300], na.rm = TRUE))
}

# A table of `n` samples of `D` features in three groups.
random_table <- function (n, D) {
  g   <- rep(c('a', 'b', 'c'), length.out = n)
  eff <- matrix(0, 3L, D)
  eff[2L, seq_len(D %/% 8L)] <- stats::rnorm(D %/% 8L, 1, 1)
  eff[3L, D %/% 5L + seq_len(D %/% 8L)] <- -1
  mu  <- exp(outer(stats::rnorm(n, 0, 0.7), stats::rnorm(D, 2, 1.6), '+') + eff[match(g, c('a', 'b', 'c')), ])
  x   <- matrix(stats::rnbinom(n * D, mu = mu, size = 1.5), n, D)
  dimnames(x) <- list(paste0('S', seq_len(n)), paste0('F', seq_len(D)))
  list(x = x[, colSums(x > 0) > 5], data = data.frame(g = g, z = stats::rnorm(n), row.names = rownames(x)))
}

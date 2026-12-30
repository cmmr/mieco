# The core's random numbers (src/core/random.h): larger samples over a grid of
# parameters, the independence of streams, permutation p-values against exact
# ones, and R's generator under every function of the package. The build
# tier's test-core_random.r has the quick checks.

source('../core_random.r', local = TRUE)
source('../schema_probes.r', local = TRUE)
source('../regression.r', local = TRUE)


# Distributions: p-values that are themselves uniform. ====

ks <- function (x, ...) suppressWarnings(stats::ks.test(x, ...))$p.value
p <- numeric(0)
for (s in 1:20) {
  p <- c(p, ks(core_draws(5e4, 'unif', 0, s), 'punif'), ks(core_draws(5e4, 'norm', 0, s), 'pnorm'),
            ks(core_draws(5e4, 'exp', 0, s), 'pexp'))
  for (a in c(0.01, 0.3, 0.99, 1, 1.01, 3, 40, 1e4)) p <- c(p, ks(core_draws(5e4, 'gamma', a, s, 7), 'pgamma', a))
  for (m in c(0.01, 1, 5, 9.99, 10, 10.5, 30, 100, 900)) p <- c(p, fits(core_draws(5e4, 'pois', m, s, 8), 0:1500, dpois(0:1500, m)))
}
# (A shape of 0.01 gives draws below the smallest double, which are 0.)
expect_true(min(p) > 1e-6, info = min(p))
expect_true(ks(p, 'punif') > 1e-4, info = ks(p, 'punif'))
# The log of a gamma draw is that draw's.
for (a in c(0.3, 2, 50))
  expect_equal(exp(core_draws(1000, 'log_gamma', a, 4L)), core_draws(1000, 'gamma', a, 4L), tolerance = 1e-13)

# Weighted samples against R's sample(prob =), by the chance of every ordered
# triple.
w  <- c(0.5, 3, 1e-3, 1, 7, 2)
tr <- as.matrix(expand.grid(1:6, 1:6, 1:6))
tr <- tr[apply(tr, 1, anyDuplicated) == 0, ]
pr <- apply(tr, 1, function (t) prod(w[t] / (sum(w) - c(0, cumsum(w[t])[1:2]))))
s  <- core_samples(6, 3, w, 2e5, 3L)
expect_true(fits(s[1, ] * 100 + s[2, ] * 10 + s[3, ], tr %*% c(100, 10, 1), pr) > 1e-4)


# Streams are independent. ====

# Over 300 seeds, the number of 999 permutations in which a statistic reaches
# a cut-off varies as it does for independent ones, and seeds s and s + 1 or
# s + 2 have nothing in common. (Before 2026-12-25: correlations up to 0.09
# over 4,000 seeds.)
n <- 10L
v <- c(0.3, 1.9, 0.2, 4.1, 2.2, 0.7, 3.3, 1.1, 0.9, 2.8)
beyond <- vapply(0:1999, function (s) {
  pm <- .Call(mieco:::C_perm_indices, n, 999L, NULL, s)
  sum(colSums(matrix(v[pm[1:5, ]], 5)) >= 9.5 - 1e-9)
}, 0)
# (Some of the sums are 9.5 but for the rounding of R's own, which is another where it
# has no long doubles, as on Arm.)
exact <- mean(utils::combn(v, 5, sum) >= 9.5 - 1e-9)
expect_true(abs(mean(beyond) / 999 - exact) < 4 * sqrt(exact * (1 - exact) / 999 / 2000))
expect_true(abs(var(beyond) / (999 * exact * (1 - exact)) - 1) < 4 * sqrt(2 / 2000))
for (lag in 1:3) expect_true(abs(cor(beyond[-seq_len(lag)], head(beyond, -lag))) < 4 / sqrt(2000), info = lag)


# R's generator, under every function that has a probe. ====

kinds  <- RNGkind()
state0 <- r_state()$seed
fx <- schema_fixtures()
grDevices::pdf(NULL)
# (mgcv's smooths, in alpha_gam() and ord_surface(), are the only fits that use
# R's generator; mieco gives it back as it was.)
for (fn in regression_fns()) expect_identical(state_problems(fn, fx), character(0), info = fn)
grDevices::dev.off()
suppressWarnings(RNGkind(kinds[[1]], kinds[[2]], kinds[[3]]))
if (is.null(state0)) suppressWarnings(rm('.Random.seed', envir = globalenv())) else
  assign('.Random.seed', state0, envir = globalenv())

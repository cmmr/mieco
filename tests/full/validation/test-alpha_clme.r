# alpha_clme() against CLME 2.0-13 (data-raw/expected/alpha_clme.r): the
# estimates, standard errors, intervals, statistics, variances, the
# bootstrap on given draws, and p-values to Monte Carlo error; then large
# inputs, thread counts, and the test's size.

ref <- readRDS('../expected/alpha_clme.rds')

fit <- function (cs, ..., patterns = cs$patterns) {
  if (identical(patterns, 'matrix')) {
    patterns <- matrix(0, 4, 6)
    patterns[cbind(1:4, c(1, 2, 4, 5))] <- -1
    patterns[cbind(1:4, c(2, 3, 5, 6))] <- 1
  }
  alpha_clme_details(
    cs$data$y, stats::as.formula(paste('~', cs$rhs)), cs$data, patterns = patterns,
    nodes = cs$nodes, statistic = cs$statistic, var_equal = cs$var_equal, ... )
}


#--------------------------------------------------
# Estimates and statistics, against CLME run to convergence (its own
# stopping rule can end after one step: ?alpha_clme, "Differences").
# `m_singular`'s subject variance goes to 0, in CLME as 1 / steps, so CLME
# is still on its way there after its 3,000; below, that fit is checked
# against the model without subjects.
#--------------------------------------------------
for (id in names(ref$cases)) {
  cs  <- ref$cases[[id]]
  r   <- fit(cs, n_bootstraps = 1)
  m   <- attr(r, 'means')
  co  <- attr(r, 'coef')
  tol <- if (id == 'm_singular') 5e-3 else if (cs$mixed) 1e-8 else 1e-10
  K   <- nrow(m)
  expect_equal(c(m$estimate, co$estimate), cs$theta, tolerance = tol, info = id)
  expect_equal(m$null, cs$null[1:K], tolerance = tol, info = id)
  expect_equal(c(m$se, co$se), cs$se, tolerance = tol, info = id)
  # (confint() rounds to 3 decimals.)
  if (id != 'm_singular')
    expect_true(max(abs(cbind(m$ci_lower, m$ci_upper) - cs$ci[1:K, ])) < 5.01e-4, info = id)
  expect_equal(as.vector(attr(r, 'resid_var')), cs$ssq, tolerance = tol, info = id)
  if (cs$mixed && id != 'm_singular')
    expect_equal(unname(attr(r, 'random_var')), cs$tsq, tolerance = tol, info = id)
  # (With two levels CLME returns its one statistic twice.)
  ind <- if (K == 2L) unique(cs$ind) else cs$ind
  expect_equal(attr(r, 'constraints')$w, ind, tolerance = 10 * tol, info = id)
  if (id == 'pooled') {
    # CLME's rounding noise, where every level is pooled: 0 here.
    expect_true(cs$stat < 1e-15)
    expect_identical(c(r[[3]], r$p_value), c(0, 1))
  }
  else expect_equal(r[[3]], cs$stat, tolerance = 10 * tol, info = id)
}
cs <- ref$cases$m_singular
r  <- fit(cs, n_bootstraps = 1)
cs$rhs <- 'g + x'
expect_identical(attr(r, 'random_var')[[1]], 0)
expect_equal(attr(r, 'means'), attr(fit(cs, n_bootstraps = 1), 'means'), tolerance = 1e-10)
expect_true(ref$cases$m_singular$tsq < 1e-2)


#--------------------------------------------------
# The bootstrap on given draws: CLME's converged statistic of each sample.
# p = the share of the samples at least as large as the observed
# statistic, so one sample at a time says on which side each falls.
#--------------------------------------------------
for (id in names(ref$boot)) {
  cs   <- ref$cases[[id]]
  bt   <- ref$boot[[id]]
  side <- vapply(seq_len(ncol(bt$index)), function (b)
    fit(cs, n_bootstraps = 1, boot_index = bt$index[, b, drop = FALSE])$p_value, 0)
  if (id == 'pooled') expect_identical(side, rep(1, length(side)))
  else expect_identical(side, as.numeric(bt$stat >= cs$stat), info = id)
}


#--------------------------------------------------
# Each package's own random numbers, 10,000 samples each (CLME at its
# defaults, whose earlier stop changes these p-values by less than their
# Monte Carlo error).
#--------------------------------------------------
for (id in names(ref$monte_carlo)) {
  mc <- ref$monte_carlo[[id]]
  r  <- fit(ref$cases[[id]], n_bootstraps = 10000)
  p  <- c(r$p_value, attr(r, 'constraints')$p_value)
  q  <- c(mc$p, mc$p_ind)
  expect_true(all(abs(p - q) <= 4 * sqrt(2 * pmax(q * (1 - q), 1e-4) / 10000)), info = id)
}


#--------------------------------------------------
# Threads: several metrics, a random intercept, large n.
#--------------------------------------------------
set.seed(3)
n <- 1200
d <- data.frame(g = factor(sample(5, n, TRUE)), x = rnorm(n), s = sample(200, n, TRUE))
Y <- vapply(1:3, function (i) 5 + 0.05 * i * as.integer(d$g) + rnorm(200)[d$s] + rnorm(n), numeric(n))
colnames(Y) <- c('a', 'b', 'c')
for (f in list(~ g + x, ~ g + x + (1 | s))) for (ve in c(TRUE, FALSE)) {
  one <- alpha_clme(Y, f, d, var_equal = ve, patterns = c('increasing', 'umbrella', 'tree'), n_bootstraps = 300, cpus = 1)
  for (cpus in c(2, 4))
    expect_identical(alpha_clme(Y, f, d, var_equal = ve, patterns = c('increasing', 'umbrella', 'tree'), n_bootstraps = 300, cpus = cpus), one)
}


#--------------------------------------------------
# The size of the test with Williams' statistic, the default: data without
# differences. (The LRT-type statistic doesn't hold its level: ?alpha_clme,
# "Which statistic", and plans/clme.md.)
#--------------------------------------------------
set.seed(4)
n <- 48
M <- 1000
d <- data.frame(g = factor(rep(1:4, 12)), s = rep(1:12, each = 4))
E <- matrix(10 + rnorm(n * M), n)
U <- matrix(rnorm(12 * M), 12)[d$s, ]
for (mixed in c(FALSE, TRUE)) {
  p <- alpha_clme(if (mixed) E + U else E, if (mixed) ~ g + (1 | s) else ~ g, d,
                  n_bootstraps = 400)$p_value
  expect_true(abs(mean(p <= 0.05) - 0.05) < 0.03, info = mixed)
  expect_true(abs(mean(p <= 0.5) - 0.5) < 0.07, info = mixed)
}

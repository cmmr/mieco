# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Reference values for rademu(): radEmu 2.3.2.0 (CRAN, MIT) on simulated
# counts. Run with radEmu and dplyr (which it needs for zero comparisons)
# installed in a scratch library:
#
#   R_LIBS=<scratch> Rscript data-raw/expected/rademu.r
#
# radEmu fits its null models by one of three algorithms, whatever is asked
# for: the augmented Lagrangian for fewer than 20 taxa; the "discrete" one
# for a design with as many distinct rows as columns and fewer than 150
# taxa; the "constraint sandwich" otherwise. Each case below names the one
# it reaches. The cases run in parallel (RADEMU_CORES, default 3), each
# saved to RADEMU_DIR (default: a temporary directory) as it ends; a file
# already there is not run again.

suppressPackageStartupMessages(library(radEmu))
stopifnot(packageVersion('radEmu') == '2.3.2.0')

# n x J overdispersed counts with zeros; the first three taxa differ
# between the samples with g = 'b' and the others.
make_counts <- function (n, J, seed, b, depth = 400, zeros = 0.15) {
  set.seed(seed)
  mu <- exp(stats::rnorm(J, 0, 1.3))
  p  <- matrix(rep(mu, each = n), n, J)
  p[b, 1:3] <- p[b, 1:3] * 4
  p  <- p * matrix(stats::rgamma(n * J, 2, 2), n, J)
  p  <- p / rowSums(p) * depth * stats::runif(n, 0.5, 2)
  x  <- matrix(stats::rpois(n * J, p), n, J)
  x[matrix(stats::runif(n * J) < zeros, n, J)] <- 0
  dimnames(x) <- list(paste0('s', seq_len(n)), paste0('t', seq_len(J)))
  x
}

run <- function (Y, formula, data, ..., tests = NULL) {
  X <- stats::model.matrix(formula, data)
  if (is.null(tests)) tests <- expand.grid(j = seq_len(ncol(Y)), k = seq.int(2, ncol(X)))
  secs <- system.time(
    fit <- suppressMessages(emuFit(Y = Y, X = X, test_kj = tests, match_row_names = FALSE, return_wald_p = TRUE, ...)) )[[3]]
  zc <- fit$coef$zero_comparison
  list(
    coef = data.frame(
      covariate = fit$coef$covariate, feature = fit$coef$category, estimate = fit$coef$estimate,
      se = fit$coef$se, lower = fit$coef$lower, upper = fit$coef$upper, stat = fit$coef$score_stat,
      p = fit$coef$pval, wald_p = fit$coef$wald_p,
      zero_comparison = if (is.null(zc)) FALSE else zc, stringsAsFactors = FALSE ),
    B = unname(fit$B), z = unname(as.vector(fit$z_hat)),
    niter = fit$score_test_hyperparams$niter, converged = fit$score_test_hyperparams$converged,
    secs = secs )
}

cases <- list()
add <- function (name, Y, data, formula, ...)
  cases[[name]] <<- list(name = name, Y = Y, data = data, formula = formula, args = list(...))

# Fewer than 20 taxa: the augmented Lagrangian. Two groups; a covariate.
d1 <- data.frame(g = rep(c('a', 'b'), each = 10), age = round(sin(1:20) * 10 + 40), id = rep(1:10, 2))
Y1 <- make_counts(20, 15, 1, d1$g == 'b')
add('lagrange', Y1, d1, '~ g')
add('lagrange_age', Y1, d1, '~ g + age')
add('lagrange_subject', Y1, d1, '~ g', cluster = d1$id)

# Without the penalty (its limit on the coefficients is 50, whatever
# `max_abs_B` says).
Y1p <- Y1; Y1p[Y1p == 0] <- 1
add('plain', Y1, d1, '~ g + age', penalize = FALSE)
add('plain_positive', Y1p, d1, '~ g', penalize = FALSE)

# Groups alone, 20 taxa or more: the discrete algorithm. In the second, the
# last two taxa are absent from groups a and b (zero comparisons).
Y2 <- make_counts(20, 24, 2, d1$g == 'b')
add('discrete', Y2, d1, '~ g')
add('discrete_subject', Y2, d1, '~ g', cluster = d1$id)
d3 <- data.frame(g = rep(c('a', 'b', 'c'), each = 7))
Y3 <- make_counts(21, 22, 3, d3$g == 'b')
Y3[d3$g != 'c', 21:22] <- 0
Y3[15:16, 21:22] <- c(5, 1, 0, 2)
add('zero_comparison', Y3, d3, '~ g')

# A numeric covariate: the constraint sandwich.
add('sandwich', Y2, d1, '~ g + age')
add('sandwich_subject', Y2, d1, '~ age', cluster = d1$id)
add('sandwich_param', Y2, d1, '~ age', constraint_param = 0.5)

# The same for groups with 150 taxa or more, and for three groups and a
# numeric covariate: a few tests each. (radEmu refuses the calendar years.)
Y4 <- make_counts(20, 160, 4, d1$g == 'b', depth = 3000, zeros = 0.3)
Y4 <- Y4[, colSums(Y4) > 0]
add('sandwich_groups', Y4, d1, '~ g', tests = data.frame(j = c(1, 40, 90, 150), k = 2))
d5 <- data.frame(g = d3$g, year = rep(-3:3, 3))
Y5 <- make_counts(21, 30, 5, d3$g == 'b')
add('sandwich_year', Y5, d5, '~ g + year', tests = data.frame(j = c(1, 2, 10, 20, 30, 5), k = c(2, 3, 4, 2, 3, 4)))

dir <- Sys.getenv('RADEMU_DIR', tempfile('rademu'))
dir.create(dir, showWarnings = FALSE)
out <- parallel::mclapply(cases, mc.cores = as.integer(Sys.getenv('RADEMU_CORES', '3')), mc.preschedule = FALSE, function (x) {
  file <- file.path(dir, paste0(x$name, '.rds'))
  if (!file.exists(file)) {
    res <- do.call(run, c(list(x$Y, stats::as.formula(x$formula), x$data), x$args))
    saveRDS(c(x[c('Y', 'data', 'formula')], res), file)
  }
  readRDS(file)
})

for (nm in names(out)) cat(sprintf('%-18s %7.1f s, %s\n', nm, out[[nm]]$secs, paste(names(table(out[[nm]]$converged)), table(out[[nm]]$converged), collapse = ', ')))

saveRDS(out, 'tests/full/expected/rademu.rds', version = 2)

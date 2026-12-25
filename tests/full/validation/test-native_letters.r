# (Validation tier. The build tier's tests/full/build/test-native_letters.r and
# test-native_power.r have every argument, error and awkward input.)

# pairwise_letters() by name in the C core against the R function: 3,000 random
# patterns of differences among 2 to 14 groups, as a table (of several tests), a
# matrix or a vector, and the letters of 600 random results. Then 1,000 closed forms
# of alpha_power(). Each must give the same object to the last bit, or the same
# error, and the same warnings and messages.
set.seed(20261227)
pick <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]

random_pairs <- function () {
  k <- pick(2:14)
  g <- pick(list(letters[1:k], paste0('g', sample(k)), as.character(sample(100L, k))))[[1L]]
  m <- utils::combn(k, 2L)
  p <- if (runif(1) < 0.5) runif(ncol(m)) ^ pick(1:4) else ifelse(runif(ncol(m)) < pick(c(0.05, 0.3, 0.7)), 0.01, 0.5)
  if (runif(1) < 0.2) p[sample.int(length(p), 1L)] <- NA
  if (runif(1) < 0.2) p <- p < 0.05
  o <- if (runif(1) < 0.3) sample.int(ncol(m)) else seq_len(ncol(m))
  x <- switch(pick(1:3),
    stats::setNames(p, paste(g[m[1L, ]], g[m[2L, ]], sep = '-'))[o],
    { x <- matrix(if (is.logical(p)) NA else NA_real_, k, k, dimnames = list(g, g)); x[t(m[2:1, , drop = FALSE])] <- p; if (runif(1) < 0.3) x <- t(x); x },
    { t <- data.frame(group1 = g[m[1L, ]], group2 = g[m[2L, ]], p_value = p, stringsAsFactors = FALSE)[o, ]
      if (runif(1) < 0.3) t <- rbind(cbind(metric = 'x', t), cbind(metric = 'y', transform(t, p_value = rev(p_value))))
      if (is.numeric(p) && runif(1) < 0.3) t$p_adjusted <- pmin(1, t$p_value * 2)
      t })
  args <- list('pairwise_letters', x)
  names(args) <- c('', 'x')
  if (runif(1) < 0.4) args$alpha <- pick(c(0.01, 0.1, 0.5))
  if (runif(1) < 0.3) args$sweep <- FALSE
  if (runif(1) < 0.4) args$order_by <- pick(list(pick(g, pick(seq_len(k))), stats::setNames(round(runif(k), 1), sample(g))))[[1L]]
  if (runif(1) < 0.3) args$decreasing <- FALSE
  args
}
for (batch in 1:30) expect_identical(native_differ(lapply(stats::setNames(nm = 1:100), function (i) random_pairs())), character(0), info = batch)

random_result <- function () {
  n    <- pick(c(12, 20, 40))
  x    <- matrix(rnorm(n * 3) + rep(pick(0:3, n, replace = TRUE), 3), n, dimnames = list(NULL, c('shannon', 'a', 'b')))
  if (runif(1) < 0.3) x[sample.int(length(x), 3L)] <- NA
  meta <- data.frame(g = rep_len(letters[1:pick(2:5)], n), s = rep_len(c('u', 'v'), n)[order(runif(n))], day = rnorm(n), stringsAsFactors = FALSE)
  fn   <- pick(c('alpha_kruskal', 'alpha_wilcoxon', 'alpha_ttest', 'alpha_lm'))
  args <- list(x = x, groups = 'g', data = meta, pairwise = TRUE)
  if (runif(1) < 0.4) args$split <- 's'
  res  <- tryCatch(suppressWarnings(do.call(fn, args)), error = function (e) NULL)
  c(list('pairwise_letters', x = res, alpha = pick(c(0.05, 0.3, 0.8))), if (runif(1) < 0.5) list(order_by = pick(c('mean', 'median'))), if (runif(1) < 0.3) list(column = 'p_value'))
}
for (batch in 1:6) expect_identical(native_differ(lapply(stats::setNames(nm = 1:100), function (i) random_result())), character(0), info = batch)


random_power <- function () {
  args <- list('alpha_power')
  G    <- pick(c(2L, 2L, 3:6))
  if (runif(1) < 0.4) {
    args$effect_size <- pick(c(0.05, 0.1, 0.25, 0.5, 0.8, 1.3, 4, runif(1)))
    args$groups      <- G
  }
  else {
    n <- pick(c(6, 9, 20, 50))
    args$x      <- if (runif(1) < 0.5) rnorm(n) + rep_len(seq_len(G), n) / 2 else matrix(rpois(n * 3, 8), n, dimnames = list(NULL, c('a', 'shannon', 'c')))
    args$groups <- rep_len(letters[1:G], n)
    if (runif(1) < 0.2) args$groups[sample.int(n, 1L)] <- NA
    if (runif(1) < 0.2) args$split <- rep_len(c('u', 'u', 'v', 'v', 'w'), n)
  }
  if (runif(1) < 0.4) args$power <- pick(c(0.5, 0.8, 0.9, 0.99))
  if (runif(1) < 0.3) args$alpha <- pick(c(0.001, 0.01, 0.1))
  if (runif(1) < 0.3) args$sizes <- if (runif(1) < 0.5) pick(2:200, 4L) else matrix(pick(2:60, 3L * G, replace = TRUE), 3L)
  if (runif(1) < 0.2) args$test  <- 'alpha_lm'
  args
}
for (batch in 1:10) expect_identical(native_differ(lapply(stats::setNames(nm = 1:100), function (i) random_power())), character(0), info = batch)

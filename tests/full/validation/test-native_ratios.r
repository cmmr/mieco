# (Validation tier. The build tier's tests/full/build/test-native_ratios.r has every
# argument, error and awkward input.)

# Log ratios of sets of features, and a table's zeros, by name in the C core against
# the R functions, over random tables and arguments: 6,000 calls. Each must give the
# same object to the last bit, or the same error, and the same warnings and messages.
source('../native_forms.r', local = TRUE)
set.seed(20261228)
may <- function (p = 0.3) runif(1) < p
one <- function (...) pick(list(...))[[1L]]

a_side <- function (x, from) {
  k <- pick(from, min(length(from), pick(c(1, 1, 2, 3, 5))))
  if (may(0.05)) return (one(0, 99, c(1, 1), 'zz', NA, integer(0)))
  if (is.null(colnames(x)) || may()) return (if (may(0.2)) seq_len(ncol(x)) %in% k else k)
  if (may(0.1)) factor(colnames(x)[k]) else colnames(x)[k]
}

of_a_table <- function () {
  fn   <- pick(c('log_ratio', 'log_ratio', 'balance', 'balance', 'variation_array', 'zero_pattern'))
  x    <- native_random()
  args <- list(fn, counts = x)
  if (fn %in% c('log_ratio', 'balance')) {
    # (A split of the features, so that the sides share none but by a mistake.)
    top <- seq_len(ncol(x)) %in% pick(seq_len(ncol(x)), pick(seq_len(ncol(x) - 1L)))
    args$numerator   <- a_side(x, which(top))
    args$denominator <- a_side(x, which(!top | may(0.03)))
  }
  if (may()) { args$counts <- t(x); args$margin <- 2L }
  args$counts <- native_formed(args$counts)
  if (fn != 'zero_pattern' && may()) args['pseudocount'] <- list(one('auto', 1, 0.5, 0, NULL, 0L, 2L))
  if (fn == 'variation_array' && may(0.5)) args$clust <- pick(DIST_CLUST)
  args
}
native_sweep(of_a_table, 4500L)

# Results to rank: ordinations and tables of tests, made once each, and vectors.
fits <- lapply(1:12, function (i) {
  n <- pick(c(8, 12, 20)); D <- pick(c(4:9, 15))
  x <- matrix(rpois(n * D, 6), n, dimnames = list(paste0('s', seq_len(n)), if (i %% 4L) paste0('f', seq_len(D))))
  d <- data.frame(g = rep(c('a', 'b'), length.out = n), h = rep(c('p', 'q', 'r'), length.out = n), z = rnorm(n), row.names = rownames(x))
  suppressWarnings(suppressMessages(switch(1L + i %% 6L,
    pca(x, norm = 'clr'), linda(x, ~ g + z, d), da_lm(x, ~ h + z, d, term = pick(c('h', 'z'))), rda(x, ~ g + z, d), ancombc(x, ~ h, d), da_wilcoxon(x, d$g) )))
})
a_ranking <- function () {
  x <- if (may(0.4)) pick(fits)[[1L]] else {
    v <- switch(pick(1:4), rnorm(pick(1:30)), round(rnorm(pick(2:30))), sample(pick(2:20)), replace(rnorm(12), pick(1:12, 3L), c(NA, Inf, NaN)))
    if (may(0.6)) names(v) <- paste0('f', sample(length(v)))
    v
  }
  args <- list('log_ratio_features', x = x)
  if (may(0.6)) args['n'] <- list(one('auto', 1, 2L, 3, 7, 0, 1.5, NULL))
  if (inherits(x, 'data.frame') && may()) args$covariate <- pick(c('gb', 'z', 'hq', 'nobody'))
  if (is_mieco(x, 'ord') && may(0.5)) args$axes <- pick(c(1, 2, 3, 9))
  args
}
native_sweep(a_ranking, 1500L)

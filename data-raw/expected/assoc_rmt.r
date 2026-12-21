# Writes tests/full/expected/assoc_rmt.rds: reference outputs for
# assoc_rmt() (plans/network_null_models.md, item 109).
#
# Reference, run for its outputs only (GPL; no source was read):
# RMThreshold 1.1 (CRAN), whose functions are called as their Rd pages
# describe them:
#
#   * rm.ev.unfold(): the eigenvalues of a matrix (with
#     `discard.outliers = FALSE`, every eigenvalue, scaled to a largest of
#     1), and its unfolded spacings without the outliers (Gaussian kernel,
#     bandwidth "nrd0").
#   * rm.get.threshold(): over a scan of cutoffs, its distances
#     (Kullback-Leibler) from the spacings' distribution to the Wigner
#     surmise and to the exponential, and the p-values of its
#     Kolmogorov-Smirnov tests of exponentiality.
#
# The matrices are the absolute values that assoc_rmt() thresholds, as
# RMThreshold cuts the matrix it is given (|value| below the cutoff to 0)
# and keeps the signs: `discard.zeros = TRUE` drops the rows left without
# values off the diagonal, as assoc_rmt() does.
#
# Matrices (all with 1 on the diagonal, values rounded to 3 decimals):
#
#   * `block`: 4 blocks of 30 features, each an Erdos-Renyi graph with
#     edge probability 0.3 (values 0.8), plus symmetric Gaussian noise of
#     sd 0.1 everywhere off the diagonal, as RMThreshold's own example
#     (rm.get.threshold()'s, with 4 blocks of 250 and noise of sd 0.1).
#   * `noise`: |cor()| of 40 samples of 60 independent normal features.
#
# Run from the package root, with RMThreshold and mieco installed:
#
#     Rscript data-raw/expected/assoc_rmt.r

suppressPackageStartupMessages(library(RMThreshold))

make_block <- function () {
  set.seed(109)
  k <- 4L
  b <- 30L
  n <- k * b
  m <- matrix(0, n, n)
  for (g in seq_len(k)) {
    idx <- (g - 1L) * b + seq_len(b)
    a   <- matrix(stats::runif(b * b) < 0.3, b, b)
    a[lower.tri(a, diag = TRUE)] <- FALSE
    a   <- a | t(a)
    m[idx, idx] <- 0.8 * a
  }
  e <- matrix(stats::rnorm(n * n, sd = 0.1), n, n)
  e[lower.tri(e)] <- t(e)[lower.tri(e)]
  m <- pmin(pmax(m + e, -1), 1)
  diag(m) <- 1
  m <- round(m, 3)
  dimnames(m) <- list(paste0('F', seq_len(n)), paste0('F', seq_len(n)))
  m
}

make_noise <- function () {
  set.seed(1109)
  x <- matrix(stats::rnorm(40 * 60), 40, 60)
  m <- round(cor(x), 3)
  diag(m) <- 1
  dimnames(m) <- list(paste0('F', 1:60), paste0('F', 1:60))
  m
}

# The thresholded |m|, without the rows left with nothing off the diagonal
# (as rm.denoise.mat() and rm.discard.zeros() make it).
cut_at <- function (m, t) {
  a <- rm.denoise.mat(abs(m), threshold = t)
  rm.discard.zeros(a, silent = TRUE)
}

quiet <- function (expr) {
  out <- NULL
  utils::capture.output(out <- suppressMessages(suppressWarnings(expr)))
  out
}

old <- setwd(tempdir())

ref <- list()
for (nm in c('block', 'noise')) {

  m <- if (nm == 'block') make_block() else make_noise()

  cuts <- c(0.15, 0.3, 0.5)
  eig  <- lapply(cuts, function (t) {
    a <- quiet(cut_at(m, t))
    u <- quiet(rm.ev.unfold(a, unfold.method = 'gaussian', discard.outliers = FALSE, silent = TRUE))
    o <- quiet(rm.ev.unfold(a, unfold.method = 'gaussian', discard.outliers = TRUE, silent = TRUE))
    list(threshold = t, n = nrow(a), eigenvalues = sort(u$eigenvalues),
         spacings_gaussian = o$ev.spacing, n_outliers = o$nr.outliers.removed)
  })

  # rm.get.threshold() takes an interval within the values off the
  # diagonal.
  top  <- min(0.85, floor(100 * max(abs(m[lower.tri(m)]))) / 100 - 0.05)
  scan <- lapply(c('gaussian', 'spline'), function (unf) {
    r <- quiet(rm.get.threshold(
      abs(m), interval = c(0.05, top), nr.thresholds = 17, unfold.method = unf,
      dist.method = 'KLD', discard.zeros = TRUE, discard.outliers = TRUE,
      interactive = FALSE, plot.comp = FALSE, save.fit = FALSE, plot.spacing = FALSE ))
    data.frame(
      threshold   = r$tested.thresholds,
      dist_wigner = r$dist.Wigner,
      dist_expon  = r$dist.Expon,
      p_ks        = r$p.ks,
      unfold      = unf )
  })

  ref[[nm]] <- list(
    matrix = m[lower.tri(m)], n = nrow(m), labels = rownames(m),
    eigen = eig, scan = do.call(rbind, scan) )
}

setwd(old)
ref$version <- as.character(utils::packageVersion('RMThreshold'))
saveRDS(ref, 'tests/full/expected/assoc_rmt.rds', version = 2, compress = 'xz')

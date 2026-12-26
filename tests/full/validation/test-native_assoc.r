# (Validation tier. The build tier's tests/full/build/test-native_assoc.r and
# test-native_cross.r have every argument, error and awkward input.)

# The associations among features, and between two tables, by name in the C core
# against the R functions, over random tables and arguments: 6,000 calls. Each must
# give the same object to the last bit, or the same error, and the same warnings and
# messages.
source('../native_forms.r', local = TRUE)
set.seed(20261227)
may  <- function (p = 0.3) runif(1) < p
one  <- function (...) pick(list(...))[[1L]]
FNS1 <- c('vlr', 'rho_p', 'phi_s', 'sparcc', 'spiec_easi_mb', 'spiec_easi_glasso', 'secom_pearson', 'secom_spearman', 'secom_dcor')

within_table <- function () {
  fn   <- pick(FNS1)
  x    <- native_random(D = pick(c(3:8, 12, 20, 55)))
  n    <- nrow(x); D <- ncol(x)
  args <- list(fn, counts = x)
  if (may()) { args$counts <- t(x); args$margin <- 2L }
  args$counts <- native_formed(args$counts)
  if (may()) args$clust <- pick(DIST_CLUST)
  if (fn %in% FNS1[1:3] && may()) args['pseudocount'] <- list(one('auto', 1, 0.5, 0, NULL))
  if (fn %in% FNS1[2:3] && may(0.5)) args$denominator <- one(1, 2:3, 'f1', c('f2', 'f1'), seq_len(D) < 3, seq_len(D) == 2, c(1, 1), 99, NA)
  if (!fn %in% FNS1[1:3] && may()) args$seed <- one(1L, 5, -3)
  if (fn == 'sparcc') {
    args$n_draws <- pick(c(1, 2, 5, 11))
    if (may()) args$max_exclusions      <- pick(c(0, 1, 100))
    if (may()) args$exclusion_threshold <- pick(c(0, 0.3, Inf))
    if (may()) args$permutations        <- pick(c(1, 9))
  }
  if (startsWith(fn, 'spiec')) {
    args$n_subsamples <- pick(2:8)
    if (may())     args$n_lambdas        <- pick(c(1, 2, 5, 10))
    if (may())     args$lambda_min_ratio <- pick(c(0.5, 0.01, 1e-5))
    if (may(0.15)) args$lambda           <- one(c(0.5, 0.1), 0.3, c(0.1, 0.2), 0, c(3, 2))
    if (may())     args$max_instability  <- pick(c(0.01, 0.2, 1))
    if (may())     args$subsample_size   <- pick(c(2, 3, 5, 10))
    if (may(0.2))  args$max_iters        <- pick(c(1, 3))
    if (may())     args$tol              <- 1e-3
    if (may())     args['pseudocount']   <- list(one(NULL, 0.5, 'auto'))
    if (fn == 'spiec_easi_mb' && may()) args$rule <- pick(c('and', 'or', 'a'))
  }
  if (startsWith(fn, 'secom')) {
    if (may()) args$pseudocount   <- pick(c(0, 1, 0.1))
    if (may()) args$winsorize     <- one(c(0, 1), c(0.1, 0.8), c(0.5, 0.5))
    if (may()) args$max_bias_corr <- pick(c(0, 0.2, 0.9, Inf))
    if (may(0.4)) {
      b <- native_random(n, pick(c(3, 20, 60)))
      if (!is.null(rownames(x)) && may(0.8)) { rownames(b) <- rownames(x); if (may(0.5)) b <- b[sample(n), , drop = FALSE] }
      args$bias_counts <- native_formed(if (identical(args$margin, 2L)) t(b) else b)
    }
    if (fn == 'secom_dcor') args$permutations <- pick(c(0, 1, 9))
    else { if (may()) args$n_thresholds <- pick(c(1, 2, 3, 30)); if (may()) args$n_splits <- pick(c(1, 3)) }
  }
  args
}

norms <- c('none', 'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'log', 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', 'perc', 'x')
between_tables <- function () {
  fn   <- pick(c('cross_assoc', 'cross_assoc', 'halla', 'halla', 'assoc_spearman', 'assoc_pearson'))
  x    <- native_random(faults = 0.02)
  n    <- nrow(x); D <- ncol(x)
  own  <- function (v) { if (!is.null(rownames(x)) && may(0.6)) { if (is.null(dim(v))) names(v) <- rownames(x) else rownames(v) <- rownames(x); if (may(0.5)) v <- if (is.null(dim(v))) v[sample(n)] else v[sample(n), , drop = FALSE] }; v }
  gaps <- function (v, p = 0.1) { if (may(p)) v[sample.int(length(v), pick(1:2))] <- NA; v }
  args <- if (fn %in% c('cross_assoc', 'halla')) list(fn, x = x) else list(fn, counts = x)
  if (may()) { args[[2L]] <- t(x); args$margin <- 2L }
  args[[2L]] <- native_formed(args[[2L]])
  if (may(0.6)) args$norm <- pick(norms)
  if (may(0.2)) args['pseudocount'] <- list(one('auto', NULL, 0.5, 1))
  data <- data.frame(a = rnorm(n), b = gaps(round(rnorm(n), 1), 0.4), d = rpois(n, 2), g = pick(c('u', 'v', 'w'), n, replace = TRUE), h = gaps(rep_len(c('p', 'q'), n)), k = 1, l = rnorm(n) > 0, stringsAsFactors = FALSE)
  data <- own(data)
  if (fn != 'halla') {
    if (may(0.4)) args$permutations <- one(1, 19, t(replicate(5, sample(n))))
    if (may())    args$seed         <- one(1L, 7, -2)
    if (may())    args$strata       <- if (is.null(args$x)) own(gaps(data$h)) else one(data$h, own(data$g))
  }
  if (is.null(args$x)) {
    if (may()) args$clust <- pick(DIST_CLUST)
    return (args)
  }
  args$y <- switch(pick(1:6),
    c('a', 'b', 'd', 'a')[seq_len(pick(1:4))], own(as.matrix(data[c('a', 'b', 'd', 'l')])), own(data[c('b', 'k', 'l')]), own(gaps(rnorm(n))), own(gaps(matrix(rpois(n * 5, 2), n))), native_formed(own(matrix(rpois(n * 4, 3), n, dimnames = list(NULL, letters[1:4])))))
  if (is.character(args$y) || may()) args$data <- data
  if (may(0.2)) args$y_norm   <- pick(c('percent', 'clr', 'none', 'log', 'tss', 'binary'))
  if (may(0.5)) args$method   <- pick(c('pearson', 'spearman', 'Pearson', if (fn == 'cross_assoc') 'kendall'))
  if (may())    args$alpha    <- pick(c(0.2, 0.5))
  if (may())    args$p_adjust <- pick(stats::p.adjust.methods)
  if (fn == 'cross_assoc') {
    if (may(0.4)) { args$given <- one(~ b, 'b', ~ a + g, c('a', 'h'), own(rnorm(n)), own(data[c('b', 'g')]), 'k', ~ a * d, own(as.matrix(data[c('a', 'd')])), factor(data$g)); if (inherits(args$given, 'formula') || is.character(args$given)) args$data <- data }
    if (may(0.2)) args$min_samples <- pick(c(3, 5, 10))
    if (may(0.2) && !is.null(args$data)) args$strata <- 'g'
    return (args)
  }
  if (may()) args$fnr            <- pick(c(0, 0.5, 0.9))
  if (may()) args$rank_by        <- pick(c('best', 'average'))
  if (may()) args$gini_tolerance <- pick(c(0, 0.5))
  if (may()) args$linkage        <- pick(c('average', 'complete', 'single', 'weighted'))
  if (may()) args$max_freq       <- pick(c(0.3, 0.8))
  args
}

native_sweep(within_table,   3000)
native_sweep(between_tables, 3000)

# assoc_pairs() of random correlations.
native_sweep(function () {
  own <- native_random(faults = 0, D = pick(4:12))
  p   <- pick(c(0, 9))
  x <- switch(pick(1:3), suppressWarnings(tryCatch(sparcc(own, n_draws = 2, permutations = p, clust = 'average'), error = function (e) sparcc(own, n_draws = 2, permutations = p))),
              suppressWarnings(stats::cor(native_random(faults = 0))), assoc_spearman(native_random(faults = 0)))
  args <- list('assoc_pairs', x = x)
  if (may(0.7)) args$threshold <- pick(c(0, 0.2, 0.5, 1))
  if (may()) args$alpha    <- pick(c(0.05, 0.5, 1))
  if (may()) args$p_adjust <- pick(stats::p.adjust.methods)
  args
}, 500)

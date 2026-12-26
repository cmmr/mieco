# (Validation tier. The build tier's tests/full/build/test-native_decontam.r has
# every argument, error and awkward input.)

# decontam(), decontam_not() and size_factors() by name in the C core against the
# R functions, over random tables and arguments: 3,000 calls. Each must give the
# same object to the last bit, or the same error, and the same warnings and messages.
source('../native_forms.r', local = TRUE)
set.seed(20261230)
may <- function (p = 0.3) runif(1) < p

random_call <- function () {
  n <- pick(4:40)
  X <- native_random(n = n, D = pick(1:10), faults = 0.02)
  if (is.null(rownames(X)) || anyDuplicated(rownames(X))) rownames(X) <- NULL
  if (may(0.2)) X[sample.int(n, pick(1:2)), ] <- 0
  fn <- pick(c('decontam', 'decontam', 'decontam', 'decontam_not', 'size_factors'))
  a  <- list(fn, counts = native_formed(X))
  if (fn == 'size_factors') return (c(a, list(norm = pick(c('css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', 'percent')))))
  data <- data.frame(neg = sample(c(TRUE, FALSE), n, TRUE), conc = signif(rexp(n) + 0.01, 3), run = sample(c('x', 'y', 'z')[1:pick(1:3)], n, TRUE), stringsAsFactors = FALSE)
  if (may(0.1)) data$neg[sample.int(n, 1L)] <- NA
  if (may(0.05)) data[[pick(c('conc', 'run'))]][sample.int(n, 1L)] <- NA
  if (may(0.2)) data$run <- factor(data$run, levels = c('z', 'w', 'y', 'x'))
  if (!is.null(rownames(X)) && may(0.7)) { rownames(data) <- rownames(X); if (may()) data <- data[sample.int(n), , drop = FALSE] }
  by  <- may(0.7)
  col <- function (nm) if (by) nm else data[[nm]]
  if (by) a$data <- data
  a$neg <- col('neg')
  if (may(0.2)) a$norm <- 'none'
  if (may()) a$threshold <- pick(c(0, 0.05, 0.3, 1))
  if (fn == 'decontam') {
    if (may(0.6)) a$conc <- col('conc')
    if (may(0.1)) a$neg  <- NULL
    if (may(0.5)) a$method <- pick(c('frequency', 'prevalence', 'combined', 'minimum', 'either', 'both'), prob = if (is.null(a$conc)) c(1, 9, 1, 1, 1, 1) else rep(1, 6))
    if (may(0.5)) a$batch <- col('run')
    if (may(0.5)) a$batch_combine <- pick(c('product', 'fisher'))
  }
  a
}
native_sweep(random_call, 3000)

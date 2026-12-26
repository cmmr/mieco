# (Validation tier. The build tier's tests/full/build/test-native_feature_volatility.r
# has every argument, error and awkward input.)

# feature_volatility() by name in the C core against the R function, over random
# tables, samples and settings: 1,000 calls (MIECO_NATIVE_CALLS). Each must give the same
# object to the last bit, or the same error, and the same warnings and messages.
set.seed(20261227)
pick  <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
maybe <- function (p) runif(1) < p

random_call <- function () {
  n <- pick(c(4:40, 12:40)); p <- pick(c(1:4, 5:25))
  X <- matrix(rnbinom(n * p, mu = rep(exp(rnorm(p, 2)), each = n), size = pick(c(0.5, 2))), n)
  if (maybe(0.3)) X <- X + 0.5
  if (maybe(0.05)) X[1L, ] <- 0
  t <- pick(pick(list(0:3, c(0, 1.5, 9), c(2, 1)))[[1L]], n, replace = TRUE)
  X[, 1L] <- X[, 1L] + round(8 * t)
  dimnames(X) <- list(if (maybe(0.8)) paste0('s', sample(n)), if (maybe(0.8)) paste0('f', sample(p)))
  w <- pick(letters[1:5], n, replace = TRUE)
  args <- list('feature_volatility', counts = X, subjects = w, states = t, n_trees = pick(c(1L, 3L, 8L)), n_bootstraps = pick(c(5L, 40L)), cpus = 1L)
  add  <- function (q, name, values) if (maybe(q)) args[[name]] <<- pick(values)[[1L]]
  add(0.1, 'subjects', list(NULL)); if (maybe(0.4)) args$groups <- pick(list(pick(c('u', 'v'), n, replace = TRUE), factor(pick(1:3, n, replace = TRUE))))[[1L]]
  add(0.4, 'n_features', c(1, 3, Inf)); add(0.5, 'test_size', c(0, 0.1, 0.5, 0.7)); add(0.3, 'importance', 'permutation'); add(0.4, 'norm', c('clr', 'none', 'log', 'hellinger', 'binary', 'rclr', 'chord')); add(0.3, 'seed', c(3L, -8L)); add(0.2, 'conf_level', c(0.5, 0.99))
  if (maybe(0.4)) { args$rfe <- TRUE; add(0.6, 'rfe_step', c(0.3, 1, 4)); add(0.4, 'rfe_folds', c(2, 4)) }
  add(0.3, 'max_features', c('sqrt', 'log2', '0.5')); add(0.2, 'min_samples_leaf', c(2, 5)); add(0.2, 'max_depth', c(1, 3)); add(0.2, 'n_folds', c(2, 3)); add(0.1, 'max_samples', c(0.5, 3)); add(0.1, 'keep_forest', FALSE)
  if (maybe(0.05)) args$states[2L] <- NA
  if (maybe(0.3)) { args$data <- data.frame(t = args$states, g = pick(c('a', 'b'), n, replace = TRUE), row.names = rownames(X), stringsAsFactors = FALSE); args$states <- 't'; args$groups <- 'g' }
  if (maybe(0.15)) { args$counts <- t(args$counts); args$margin <- 2L }
  if (maybe(0.2) && requireNamespace('Matrix', quietly = TRUE)) args$counts <- methods::as(Matrix::Matrix(args$counts + 0, sparse = TRUE), 'CsparseMatrix')
  args
}

calls <- as.integer(Sys.getenv('MIECO_NATIVE_CALLS', '1000'))
ok    <- 0L
for (batch in seq_len(ceiling(calls / 100))) {
  cases <- lapply(stats::setNames(nm = 1:100), function (i) random_call())
  expect_identical(native_differ(cases), character(0), info = paste('batch', batch))
  for (case in cases[1:20]) ok <- ok + is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error)
}
expect_true(ok > 0.4 * 20 * ceiling(calls / 100), info = paste(ok, 'results of', 20 * ceiling(calls / 100)))

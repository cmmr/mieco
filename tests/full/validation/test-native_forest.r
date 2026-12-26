# (Validation tier. The build tier's tests/full/build/test-native_forest.r has the
# arguments, errors and awkward inputs.)

# random_forest(), elastic_net(), coda_lasso() and coda_lasso_pairwise() by name in the C
# core against the R functions, over random tables and arguments: 500 calls each
# (MIECO_NATIVE_CALLS). Each must give the same object to the last bit, or the same
# error, and the same warnings and messages.
set.seed(20270102)
pick  <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
maybe <- function (p) runif(1) < p
sparse <- function (x) Matrix::sparseMatrix(row(x)[x != 0], col(x)[x != 0], x = x[x != 0] + 0, dims = dim(x), dimnames = dimnames(x))

random_call <- function (fn) {
  n <- pick(c(4:40, 15:40)); p <- pick(c(2:4, 5:25)); k <- if (fn == 'random_forest') pick(2:4) else 2L
  g <- sample.int(k, n, replace = TRUE)
  X <- matrix(rnbinom(n * p, mu = pick(c(3, 20)) * exp(pick(c(0, 0.6, 1.5)) * matrix(rnorm(k * p), k)[g, , drop = FALSE]), size = pick(c(0.5, 2))), n, p)
  storage.mode(X) <- pick(c('integer', 'double'))
  if (maybe(0.1)) X <- X + 0.5
  if (maybe(0.1)) X[, 2L] <- 3
  if (maybe(0.05)) X[sample.int(n, 1L), ] <- 0
  if (maybe(0.8)) rownames(X) <- paste0('s', sample(n))
  if (maybe(0.8)) colnames(X) <- paste0('f', sample(p))
  y <- if (maybe(0.4)) pick(list(X[, 1L] + rnorm(n), round(rnorm(n), 1), sample.int(9L, n, replace = TRUE)))[[1L]] else pick(list(letters[g], factor(letters[g], levels = rev(letters[1:4])), g == 1L, if (k == 2L) factor(g) else letters[g], factor(letters[g], ordered = TRUE)))[[1L]]
  if (maybe(0.08)) y[sample.int(n, 1L)] <- NA
  if (maybe(0.1)) names(y) <- rownames(X)
  args <- list(fn, counts = X, y = y, cpus = 1L)
  add  <- function (q, name, values) if (name %in% names(formals(fn)) && maybe(q)) args[[name]] <<- pick(values)[[1L]]
  add(0.5, 'norm', c('clr', 'log', 'percent', 'none', 'hellinger', 'rclr'))
  add(0.15, 'pseudocount', c(1, 0.1))
  add(0.5, 'n_folds', if (fn == 'random_forest') c(0L, 2L, 3L, 5L) else c(2L, 3L, 5L, n))
  add(0.3, 'seed', c(1L, 7, -2L))
  if (maybe(0.15)) args$folds <- pick(list(sample.int(3L, n, replace = TRUE), pick(c('u', 'v'), n, replace = TRUE), factor(sample.int(3L, n, replace = TRUE))))[[1L]]
  if (fn == 'random_forest') {
    args$n_trees <- pick(c(1L, 5L, 20L, 40L)); add(0.3, 'max_features', list(1, 0.5, 'log2', 'all', c(1, 2), c('sqrt', 'all'))); add(0.3, 'min_samples_leaf', list(2, 5L, c(1, 3))); add(0.2, 'min_samples_split', c(4L, 10)); add(0.2, 'max_depth', c(1L, 3L))
    if (!is.numeric(y)) { add(0.3, 'criterion', 'entropy'); add(0.3, 'class_weight', list('balanced', 'balanced_subsample', c(a = 2, b = 0.5))) }
    add(0.2, 'max_samples', c(0.5, 5, 0.9)); add(0.4, 'importance', c('permutation', 'both')); add(0.2, 'keep_forest', FALSE)
  } else {
    args$n_lambdas <- pick(c(2L, 6L, 15L)); add(0.5, 'l1_ratio', c(0, 0.2, 0.7, 1)); add(0.3, 'standardize', c(TRUE, FALSE)); add(0.4, 'select', c('min', '1se')); add(0.2, 'lambda', list(0.1, c(0.3, 0.1, 0.02))); add(0.2, 'lambda_min_ratio', c(0.5, 0.05)); add(0.15, 'max_iters', c(5L, 40L)); add(0.15, 'tol', c(1e-3, 1e-5))
    if (is.numeric(y) && maybe(0.1)) args$family <- 'gaussian'
    if (maybe(0.4)) {
      Z <- data.frame(age = round(rnorm(n), 2), sex = pick(c('f', 'm'), n, replace = TRUE), site = factor(sample.int(3L, n, replace = TRUE)), row.names = rownames(X), stringsAsFactors = FALSE)
      if (maybe(0.15)) Z$age[sample.int(n, 1L)] <- NA
      if (maybe(0.15)) Z$twice <- Z$age * 2
      if (maybe(0.3)) args$given <- Z[pick(names(Z), 2L)] else { args$data <- Z; args$given <- pick(list('age', c('sex', 'age'), ~ age, ~ age * sex, ~ ., ~ poly(age, 2) + site, 'site'))[[1L]] }
    }
  }
  if (is.null(args$data) && maybe(0.2)) {
    args$data <- data.frame(out = y, half = pick(c('u', 'v', NA), n, replace = TRUE, prob = c(5, 5, 1)), row.names = rownames(X), stringsAsFactors = FALSE)
    args$y <- 'out'
    if (fn == 'random_forest' && maybe(0.6)) { args$split <- 'half'; args$folds <- NULL }
  }
  if (maybe(0.15)) { args$counts <- t(args$counts); args$margin <- 2L }
  else if (maybe(0.2) && requireNamespace('Matrix', quietly = TRUE)) args$counts <- sparse(args$counts)
  args
}

calls <- as.integer(Sys.getenv('MIECO_NATIVE_CALLS', '500'))
fns   <- strsplit(Sys.getenv('MIECO_NATIVE_FNS', 'random_forest elastic_net coda_lasso coda_lasso_pairwise'), ' ')[[1L]]
for (fn in fns) {
  ok <- 0L
  for (batch in seq_len(ceiling(calls / 100))) {
    cases <- lapply(stats::setNames(nm = 1:100), function (i) random_call(fn))
    expect_identical(native_differ(cases), character(0), info = paste(fn, batch))
    for (case in cases[1:20]) ok <- ok + is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error)
  }
  expect_true(ok > 0.4 * 20 * ceiling(calls / 100), info = paste(fn, ok, 'results of', 20 * ceiling(calls / 100)))
}

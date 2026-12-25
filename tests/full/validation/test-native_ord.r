# (Validation tier. The build tier's tests/full/build/test-native_ord.r has every
# argument, error and awkward input.)

# The ordinations by name in the C core against the R functions, over random data,
# models and arguments: 6,000 calls. Each must give the same object to the last bit,
# or the same error, and the same warnings and messages.
set.seed(20261225)
pick  <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
maybe <- function (p) runif(1) < p

# A table of n samples: counts, proportions, numbers of any sign, or tied ones.
random_table <- function (n, p = pick(c(1:3, 5, 8, 12, 30, 70)), positive = FALSE, odd = 0.02) {
  x <- switch(pick(if (positive) 1:4 else 1:6),
    matrix(rpois(n * p, 3), n), matrix(rnbinom(n * p, size = 0.4, mu = 20), n), matrix(rexp(n * p), n), matrix(rpois(n * p, 0.7), n) + 0,
    matrix(rnorm(n * p), n), matrix(rnorm(n * p, 1e5, 1e-2), n))
  if (maybe(0.7) && positive) x[, 1L] <- x[, 1L] + 1
  if (maybe(0.1)) x <- x[sample.int(n, n, replace = TRUE), , drop = FALSE]
  if (maybe(odd)) x[sample.int(length(x), 1L)] <- pick(c(NA, Inf, -1))
  dimnames(x) <- list(if (maybe(0.8)) paste0('s', seq_len(n)), if (maybe(0.8)) paste0('f', seq_len(p)))
  x
}

random_dist <- function (n) {
  x <- random_table(n, p = pick(c(2:4, 8, 20)), positive = TRUE, odd = 0)
  d <- if (n < 2L) stats::dist(x) else switch(pick(1:5), stats::dist(x), stats::dist(x, 'manhattan'), suppressWarnings(bray(x)), stats::dist(sqrt(abs(x))) / 50, stats::dist(x)^2)
  if (maybe(0.15)) as.matrix(d) else d
}

random_data <- function (n) {
  group <- function (k = pick(2:4)) {
    g <- sample.int(k, n, replace = TRUE)
    g <- switch(pick(1:6), g, letters[g], factor(letters[g], levels = letters[6:1]), g > 1, factor(letters[g], levels = letters[1:k], ordered = TRUE), as.Date('2024-02-28') + g)
    if (maybe(0.1)) g[sample.int(n, 1L)] <- NA
    g
  }
  data.frame(g = group(), h = group(), x = rnorm(n), y = round(rexp(n), 1), s = letters[sample.int(pick(1:3), n, replace = TRUE)], stringsAsFactors = FALSE)
}

FORMS <- c('g', 'g + h', 'g * h', 'g + x', 'x', 'x + y', 'g:x', 'log(y + 1)', 'poly(x, 2)', 'g + Condition(h)', 'x + Condition(g)', 'Condition(g)', 'g + Condition(x + y)', 'factor(g)', '.', 'I(x^2) + g', '1', 'z')

random_call <- function () {

  n    <- pick(c(1:6, 8, 10, 10, 12, 15, 20, 20, 30, 45, 60))
  data <- random_data(n)
  fn   <- pick(c('pca', 'ca', 'dca', 'dpcoa', 'rda', 'cca', 'rda', 'cca', 'pcoa', 'nmds', 'mds', 'dbrda', 'capscale', 'dbrda', 'capda', 'capda', 'procrustes', 'procrustes_test', 'coinertia', 'coinertia', 'ord_biplot'))
  args <- list(fn)
  has  <- names(formals(fn))

  if (fn %in% c('pca', 'ca', 'dca', 'dpcoa', 'rda', 'cca')) args$counts <- random_table(n, positive = !fn %in% c('pca', 'rda') || maybe(0.5))
  if ('dm' %in% has) args$dm <- random_dist(n)
  x <- if (!is.null(args$counts)) args$counts else if (!is.null(args$dm)) as.matrix(args$dm) else random_table(n)
  if (!is.null(rownames(x)) && maybe(0.7)) {
    rownames(data) <- rownames(x)
    if (maybe(0.4)) data <- data[sample.int(n), , drop = FALSE]
  }
  if (!is.null(args$counts) && maybe(0.2)) {
    args$counts <- t(args$counts)
    args$margin <- 2L
  }
  if (!is.null(args$counts) && maybe(0.15) && !anyNA(args$counts) && requireNamespace('Matrix', quietly = TRUE)) args$counts <- methods::as(Matrix::Matrix(args$counts, sparse = TRUE), 'CsparseMatrix')
  if (fn %in% c('pca', 'rda') && maybe(0.4)) args$norm <- pick(list_norms())
  if (fn %in% c('pca', 'rda') && maybe(0.3)) args$scale <- TRUE
  if (fn == 'dca') { if (maybe(0.3)) args$downweight <- TRUE; if (maybe(0.3)) args$n_segments <- pick(10:46); if (maybe(0.3)) args$n_rescales <- pick(0:6) }
  if (fn == 'dpcoa') {
    p <- if (identical(args$margin, 2L)) nrow(args$counts) else ncol(args$counts)
    args$taxa_dm <- stats::dist(matrix(rnorm(p * 3), p))
    if (maybe(0.2)) args$taxa_dm <- args$taxa_dm^2
  }
  if (fn == 'pcoa' && maybe(0.6)) args$correction <- pick(c('lingoes', 'cailliez', 'none'))
  if (fn %in% c('nmds', 'mds')) { args$n_starts <- pick(0:2); args$max_iters <- pick(c(0, 5, 40)); if (maybe(0.3)) args$tol <- 1e-3 }
  if (fn == 'nmds' && maybe(0.4)) args$ties <- 'secondary'

  # The model.
  if (fn %in% c('rda', 'cca', 'dbrda', 'capscale')) {
    if (maybe(0.7)) {
      f <- pick(FORMS)
      args$formula <- if (maybe(0.8)) stats::as.formula(paste('~', f)) else paste('~', f)
      args$data    <- data
    }
    else if (maybe(0.8)) { args$groups <- pick(c('g', 'h', 'x')); args$data <- data }
    else if (fn %in% c('dbrda', 'capscale')) args$groups <- data$g
  }
  if (fn == 'capda') {
    args$groups <- 'g'
    args$data   <- data
    if (maybe(0.3)) args$n_pcoa_axes   <- pick(1:4)
    if (maybe(0.2)) args$max_pcoa_axes <- pick(1:9)
    if (maybe(0.2)) args$strata <- 's'
  }

  # Pairs.
  if (fn %in% c('procrustes', 'procrustes_test')) {
    side <- function () switch(pick(1:4), random_table(n), random_dist(n), suppressWarnings(tryCatch(pcoa(random_dist(n)), error = function (e) matrix(1, n, 1))), as.data.frame(random_table(n)))
    args$ord    <- side()
    args$target <- side()
    if (maybe(0.2)) args$axes <- pick(1:4, pick(1:3))
    if (fn == 'procrustes') { if (maybe(0.4)) args$symmetric <- TRUE; if (maybe(0.3)) args$dilate <- FALSE }
    else if (maybe(0.3)) args$strata <- data$s
  }
  if (fn == 'coinertia') {
    args$x <- if (maybe(0.3)) random_dist(n) else random_table(n, positive = maybe(0.6))
    args$y <- if (maybe(0.3)) random_dist(n) else if (maybe(0.2)) c('x', 'y') else random_table(n, positive = maybe(0.6))
    if (is.character(args$y)) args$data <- data
    if (inherits(args$x, 'dist') || nrow(args$x) == ncol(args$x) || maybe(0.4)) NULL else args$x_method <- pick(c('pca', 'pca_scaled', 'ca'))
    if (!is.character(args$y) && !inherits(args$y, 'dist') && maybe(0.4)) args$y_method <- pick(c('pca', 'pca_scaled', 'ca'))
  }
  if (fn == 'ord_biplot') {
    counts <- random_table(n, positive = TRUE, odd = 0)
    split  <- if (maybe(0.3)) data$s
    args$ord    <- suppressWarnings(tryCatch(switch(pick(1:3), pca(counts, split = split), pcoa(suppressWarnings(euclidean(counts)), split = split), counts + 0), error = function (e) counts))
    args$counts <- if (maybe(0.8)) counts else random_table(n, positive = TRUE)
    if (maybe(0.3)) args$norm <- pick(c('percent', 'clr', 'hellinger'))
    if (maybe(0.2)) args$axes <- 1
  }

  if ('permutations' %in% has) args$permutations <- pick(c(0, 1, 5, 19, 19))
  if ('seed' %in% has && maybe(0.3)) args$seed <- pick(1:99)
  if ('n_axes' %in% has && maybe(0.5)) args$n_axes <- pick(c(1:6, 100))
  if ('split' %in% has && maybe(0.25)) {
    if (is.null(args$data)) args$data <- data
    args$split <- if (maybe(0.8)) 's' else args$data$s
    if ('split_adjust' %in% has && maybe(0.3)) args$split_adjust <- 'level'
    if ('p_adjust' %in% has && maybe(0.3)) args$p_adjust <- pick(stats::p.adjust.methods)
  }
  args
}

came <- logical(0)
for (batch in 1:60) {
  cases <- lapply(stats::setNames(nm = 1:100), function (i) random_call())
  expect_identical(native_differ(cases), character(0), info = batch)
  if (batch <= 10) for (case in cases) {
    o    <- call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))
    came <- c(came, stats::setNames(is.null(o$error), case[[1L]]))
  }
}
# (Of 1,000 of them.) Most give a result, whatever the function.
share <- tapply(unname(came), names(came), mean)
expect_true(length(share) == 16L && all(share > 0.4) && mean(came) > 0.6 && mean(came) < 0.95, info = paste(names(share), round(share, 2), collapse = ' '))


# Larger ones, and any number of threads.
X    <- matrix(rnbinom(300 * 400, size = 0.3, mu = 30), 300, dimnames = list(paste0('s', 1:300), paste0('f', 1:400)))
X[, 1L] <- X[, 1L] + 1L
meta <- data.frame(row.names = rownames(X), g = rep(letters[1:4], 75), b = rep(1:3, each = 100), x = rnorm(300))
D    <- bray(X)
for (args in list(
  list('pca', counts = X, norm = 'clr'), list('ca', counts = X), list('dca', counts = X), list('rda', counts = X, formula = ~ g + Condition(x), data = meta, norm = 'hellinger'),
  list('cca', counts = X, formula = ~ g * x, data = meta, permutations = 49), list('pcoa', dm = D, correction = 'cailliez'), list('nmds', dm = D, n_starts = 2, max_iters = 50),
  list('mds', dm = D, n_starts = 2, max_iters = 50), list('dbrda', dm = D, formula = ~ g + x, data = meta), list('capscale', dm = D, groups = 'g', data = meta, split = 'b'),
  list('capda', dm = D, groups = 'g', data = meta, permutations = 99), list('procrustes_test', ord = D, target = X, permutations = 99), list('coinertia', x = X, y = D, permutations = 99),
  list('ord_biplot', ord = pcoa(D), counts = X, norm = 'percent') ))
  for (cpus in 1:2) expect_true(native_agrees(args[[1L]], c(args[-1L], list(cpus = cpus))), info = paste(args[[1L]], cpus))

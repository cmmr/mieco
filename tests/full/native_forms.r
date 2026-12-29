# What the tests of native functions of family B7 share (plans/core_call.md):
# count tables in every form, odd values for any argument, and random tables.

# `X`, a matrix of whole numbers with names, in every form that a table may have.
native_tables <- function (X) {
  n <- nrow(X); p <- ncol(X)
  out <- list(
    ints     = X,
    doubles  = X + 0,
    flags    = X > stats::median(X),
    bare     = unname(X),
    no_rows  = `rownames<-`(X, NULL),
    no_cols  = `colnames<-`(X, NULL),
    twice    = `colnames<-`(X, rep_len(c('a', 'a', 'b', 'c'), p)),
    na_cols  = `colnames<-`(X, replace(colnames(X), 2L, NA)),
    na_rows  = `rownames<-`(X, replace(rownames(X), 3L, NA)),
    one      = X[, 1L, drop = FALSE],
    few      = X[1:3, ],
    three    = X[, 1:3],
    no_zeros = X + 1L,
    constant = X * 0 + 3,
    flat     = replace(X, col(X) == 2L, 4L),
    zeros    = X * 0,
    empty    = replace(X, row(X) == 5L, 0L),
    absent   = replace(X, col(X) == 3L, 0L),
    frame    = as.data.frame(X),
    missing  = replace(X, 3L, NA),
    infinite = replace(X + 0, 3L, Inf),
    negative = replace(X, 3L, -1L),
    parts    = X / 7,
    percent  = normalize(X, 'percent'),
    clr      = suppressMessages(normalize(X, 'clr')),
    rarefied = suppressWarnings(rarefy(X, depth = 5)),
    vector   = X[, 1L],
    none     = X[, 0L],
    no_row   = X[0L, ],
    text     = matrix('a', n, 2L),
    list     = as.list(X[, 1L]),
    null     = NULL )
  if (requireNamespace('Matrix', quietly = TRUE)) {
    # (One that stores nothing above zero isn't here: "Where the two differ".)
    dgT <- Matrix::sparseMatrix(row(X)[X > 0], col(X)[X > 0], x = X[X > 0] + 0, dims = dim(X), dimnames = dimnames(X))
    out$dgC <- dgT
    out$dge <- Matrix::Matrix(X + 0, sparse = FALSE)
    dgT     <- methods::as(dgT, 'TsparseMatrix')
    out$dgT <- dgT
    k <- 1:3
    dgT@i <- c(dgT@i, dgT@i[k]); dgT@j <- c(dgT@j, dgT@j[k]); dgT@x <- c(dgT@x, dgT@x[1:2], 1)
    out$repeats <- dgT
  }
  if (requireNamespace('slam', quietly = TRUE)) {
    out$slam      <- slam::as.simple_triplet_matrix(X)
    out$bare_slam <- slam::as.simple_triplet_matrix(unname(X))
  }
  out
}

# The same with samples in columns, of those with two dimensions.
native_turned <- function (tables)
  lapply(tables[lengths(lapply(tables, dim)) == 2L & !names(tables) %in% c('percent', 'clr', 'rarefied')], function (x)
    if (inherits(x, 'simple_triplet_matrix')) slam::as.simple_triplet_matrix(t(as.matrix(x))) else if (isS4(x)) Matrix::t(x) else t(x))

# Objects that hold the table (and `meta`, about its samples).
native_objects <- function (X, meta = data.frame(row.names = rownames(X), a = seq_len(nrow(X)))) list(
  rbiom   = structure(list(counts = t(X + 0), metadata = cbind(.sample = rownames(meta), meta)), class = 'rbiom'),
  moxi    = moxi_object(X, data = meta),
  flipped = moxi_object(t(X), data = meta, flip = TRUE) )

NATIVE_BAD <- list(
  null = NULL, na = NA, na_real = NA_real_, na_text = NA_character_, two = c(1, 2), none = integer(0), no_text = character(0), text = 'a', flag = TRUE, not = FALSE,
  flags = c(TRUE, FALSE), half = 0.5, zero = 0, one = 1, whole = 2L, three = 3, inf = Inf, minus = -1, less = -Inf, nan = NaN, list = list(1), factor = factor('a'),
  empty = '', auto = 'auto', named = c(a = 1), pair = c(a = 0.1, b = 0.9), text_named = c(a = 'average'), formula = y ~ x, matrix = matrix(TRUE), numbers = matrix(0.5),
  none_text = 'none', pcoa = 'pcoa', date = as.Date('2024-01-01'), upper = 'BH', bonf = 'bonferroni', frame = data.frame(a = 1), falling = c(3, 2.5, 1) )

# The cases: `fn` with `args`, and in turn each of `vals` as its argument `arg`.
native_cases <- function (fn, args, arg, vals = NATIVE_BAD)
  lapply(vals, function (v) { a <- c(list(fn), args[names(args) != arg]); a[arg] <- list(v); a })

# Random tables of counts, some with a fault, in any form.
pick <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
native_sparse <- function (x) {
  at <- which(is.na(x) | x != 0, arr.ind = TRUE)
  Matrix::sparseMatrix(at[, 1L], at[, 2L], x = as.double(x[at]), dims = dim(x), dimnames = if (is.null(dimnames(x))) list(NULL, NULL) else dimnames(x))
}
NATIVE_FORMS <- c(if (requireNamespace('Matrix', quietly = TRUE)) c('dgC', 'dgT'), if (requireNamespace('slam', quietly = TRUE)) 'slam', rep('base', 3L))
native_formed <- function (x) {
  form <- pick(NATIVE_FORMS)
  # (Of a sparse table that stores nothing, base R's range() warns.)
  if (!any(x != 0, na.rm = TRUE)) form <- 'base'
  switch(form, dgC = native_sparse(x), dgT = methods::as(native_sparse(x), 'TsparseMatrix'), slam = slam::as.simple_triplet_matrix(x), x)
}
native_random <- function (n = pick(c(3:6, 8, 12, 20, 40)), D = pick(c(2:8, 12, 20)), faults = 0.03) {
  N <- n * D
  x <- switch(pick(1:4), matrix(rpois(N, 3), n), matrix(rpois(N, 200), n), matrix(as.double(rnbinom(N, 1, mu = 8)), n), matrix(rpois(N, exp(rnorm(N, 3, 1))), n))
  if (D > 3 && runif(1) < 0.5) x[, 2L] <- x[, 1L] + rpois(n, 1)
  if (runif(1) < faults) x[, 1L] <- 0
  if (runif(1) < faults) x[1L, ] <- 0
  if (runif(1) < faults) x <- x / 3
  if (runif(1) < faults) x[sample.int(N, 1L)] <- pick(c(NA, -1, Inf))
  if (runif(1) < 0.8) rownames(x) <- pick(list(paste0('s', seq_len(n)), sample(n)))[[1L]]
  if (runif(1) < 0.8) colnames(x) <- paste0('f', sample(D))
  x
}

# `n` calls that `random_call()` makes, in batches: which differ; and how many
# give a result, of those looked at.
native_sweep <- function (random_call, n, batch = 100L) {
  kinds <- c(result = 0L, error = 0L)
  for (b in seq_len(ceiling(n / batch))) {
    cases <- lapply(stats::setNames(nm = seq_len(batch)), function (i) random_call())
    expect_identical(native_differ(cases), character(0), info = b)
    for (case in cases[seq_len(batch %/% 5L)]) {
      o <- if (is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error)) 'result' else 'error'
      kinds[[o]] <- kinds[[o]] + 1L
    }
  }
  expect_true(kinds[['result']] > kinds[['error']], info = paste(kinds, collapse = ' '))
}

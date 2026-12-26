# (Validation tier. The build tier's tests/full/build/test-native_varpart.r has the
# arguments, errors and awkward inputs.)

# varpart() and varpart_hierarchical() by name in the C core against the R
# functions, over random tables, distances, sets and arguments: 2,000 calls. Each
# must give the same object to the last bit, or the same error, and the same warnings
# and messages.
set.seed(20261229)
pick <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
one  <- function (x) pick(x)[[1L]]

random_call <- function (fn) {

  n <- pick(6:40); D <- pick(2:9)
  y <- matrix(switch(pick(1:3), rpois(n * D, 5), rnbinom(n * D, 1, mu = 9), round(rexp(n * D), 2)), n)
  if (runif(1) < 0.7) rownames(y) <- paste0('s', sample(n))
  if (runif(1) < 0.7) colnames(y) <- paste0('f', seq_len(D))
  data <- data.frame(
    ph = rnorm(n, 7), temp = round(rnorm(n, 15, 4)), g = pick(letters[1:3], n, replace = TRUE), h = factor(pick(c('u', 'v'), n, replace = TRUE), levels = c('v', 'w', 'u')),
    wet = runif(n) < 0.5, `Body Site` = pick(c('skin', 'gut'), n, replace = TRUE), lon = runif(n), check.names = FALSE, stringsAsFactors = FALSE )
  data$twice <- 2 * data$ph + 1
  if (runif(1) < 0.15) { v <- one(names(data)); data[[v]][sample.int(n, pick(1:2))] <- NA }
  if (!is.null(rownames(y)) && runif(1) < 0.7) {
    rownames(data) <- rownames(y)
    if (runif(1) < 0.5) data <- data[sample.int(n), , drop = FALSE]
  }

  args <- list(fn, x = switch(pick(c(1L, 1L, 2L, 3L)), y, stats::dist(y), as.data.frame(y)))
  if (is.matrix(args$x) && runif(1) < 0.15) { args$x <- t(args$x); args$margin <- 2L }
  dist <- inherits(args$x, 'dist')
  set  <- function () switch(pick(c(1:3, 1:3, 4:9)),
    stats::as.formula(one(c('~ ph + temp', '~ g', '~ `Body Site`', '~ g * ph', '~ log(temp + 50)', '~ poly(lon, 2)', '~ wet', '~ twice', '~ ph')), env = globalenv()),
    data[pick(names(data), pick(1:3))], stats::setNames(data[[one(c('ph', 'g', 'h', 'wet'))]], if (runif(1) < 0.5) rownames(data)), as.matrix(data[c('ph', 'lon')]),
    data$temp, matrix(rnorm(n * 2L), n), one(list(~ nothing, ~ Condition(ph) + temp, ph ~ temp, as.Date('2024-01-01') + 1:n, NULL, 'ph', 1:3)), rep(1, n), data['lon'] )
  k <- if (fn == 'varpart') pick(c(1:5, 2:4, 2:4)) else pick(c(1L, 1:6))
  if (runif(1) < 0.4) {
    args$sets <- stats::setNames(lapply(seq_len(k), function (i) if (runif(1) < 0.3) one(list('~ ph + g', ~ temp, '~ g:ph', '~ (ph')) else pick(names(data), pick(1:3))), make.unique(pick(c('env', 'space', 'a b', 'c', 'd', 'e'), k, replace = runif(1) < 0.1)))
    if (runif(1) < 0.05) args$sets <- one(list(list(), 'ph', list('ph', 'temp'), list(a = 1, b = 'ph')))
  }
  else {
    sets <- lapply(seq_len(k), function (i) set())
    if (runif(1) < 0.5) names(sets) <- pick(c('env', 'space', 'site', 'other', '', 'more'), k, replace = runif(1) < 0.1)
    args <- c(args, sets)
  }
  if (runif(1) < 0.95) args$data <- data
  if (!dist && runif(1) < 0.6 || runif(1) < 0.05) args$norm <- pick(c('hellinger', 'percent', 'clr', 'log', 'none', 'chord'))
  if (runif(1) < 0.1)  args$pseudocount <- pick(c(0.5, 1))
  if (!dist && (is.null(args$norm) || runif(1) < 0.1) && runif(1) < 0.4) {
    args$chisquare    <- TRUE
    args$permutations <- one(list(19, 50L, 50L, t(replicate(9, sample.int(n))), 0))
  }
  if (runif(1) < 0.3) args$seed <- pick(c(1L, 5, -2))
  if (fn == 'varpart') return (args)
  if (runif(1) < 0.3) args$adjusted <- FALSE
  if (runif(1) < 0.4) args$test_permutations <- one(list(19, 40L, 1, t(replicate(9, sample.int(n)))))
  args
}

sizes <- c(varpart = 10L, varpart_hierarchical = 10L)
for (fn in names(sizes)) {
  kinds <- c(result = 0L, error = 0L)
  for (batch in seq_len(sizes[[fn]])) {
    cases <- lapply(stats::setNames(nm = 1:100), function (i) random_call(fn))
    expect_identical(native_differ(cases), character(0), info = paste(fn, batch))
    for (case in cases[1:20]) {
      o <- if (is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error)) 'result' else 'error'
      kinds[[o]] <- kinds[[o]] + 1L
    }
  }
  # About half of them give a result.
  expect_true(min(kinds) > 0.25 * sum(kinds), info = paste(fn, paste(kinds, collapse = ' ')))
}


# forward_select(): random candidates, of which some count.
random_forward <- function () {
  a <- random_call('varpart')
  a <- c(list('forward_select'), a[names(a) %in% c('x', 'data', 'margin', 'norm', 'pseudocount', 'seed')])
  if (is.null(a$data)) return (a)
  if (is.matrix(a$x) && is.null(a$margin) && nrow(a$x) == nrow(a$data) && runif(1) < 0.6) a$x[, 1L] <- a$x[, 1L] + round(9 * (a$data$g %in% 'a') + 20 * pmax(a$data$lon, 0, na.rm = TRUE))
  if (runif(1) < 0.7) a$formula <- one(list(~ g + lon + ph, ~ ph + temp + g + h + wet, ~ g * lon + ph, '~ g + lon', ~ lon + g + Condition(ph), ~ twice + ph + g, ~ poly(lon, 2) + g + temp, ~ wet, ~ nothing, ~ g:h + lon))
  if (inherits(a$formula, 'formula')) environment(a$formula) <- globalenv()
  a$permutations <- one(list(0, 19L, 49L, 99))
  if (runif(1) < 0.6) a$alpha <- pick(c(0.2, 0.5, 1))
  if (runif(1) < 0.3) a$global_test <- FALSE
  if (runif(1) < 0.2) a$max_vars <- pick(1:3)
  if (runif(1) < 0.2) a$strata <- pick(c('wet', 'h'))
  a
}
kinds <- 0L
for (batch in 1:15) {
  cases <- lapply(stats::setNames(nm = 1:100), function (i) random_forward())
  expect_identical(native_differ(cases), character(0), info = paste('forward_select', batch))
  for (case in cases[1:20]) kinds <- kinds + is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error)
}
expect_true(kinds > 100L, info = paste(kinds, 'results of 300'))

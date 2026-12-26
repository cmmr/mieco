# (Validation tier. The build tier's tests/full/build/test-native_lm.r has the
# arguments, errors and awkward inputs.)

# alpha_clme() by name in the C core against the R function, over random data,
# models, patterns and arguments: 2,000 calls. Each must give the same object to the
# last bit, or the same error, and the same warnings and messages.
set.seed(20261228)
pick <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
one  <- function (x) pick(x)[[1L]]

random_call <- function (fn = 'alpha_clme') {

  K <- pick(c(2:4, 3:4)); J <- pick(3:12); n <- J * pick(2:5); m <- pick(1:3)
  y <- matrix(rnorm(n * m), n) + rnorm(J)[rep_len(seq_len(J), n)] * pick(0:2)
  dose <- if (runif(1) < 0.8) sample(rep_len(seq_len(K), n)) else sample.int(K, n, replace = TRUE)
  y    <- y + dose * pick(c(0, 0.5, -1))
  if (runif(1) < 0.1)  y <- round(y)
  if (runif(1) < 0.25) y[sample.int(length(y), ceiling(length(y) / 12))] <- NA
  if (runif(1) < 0.7)  rownames(y) <- paste0('s', sample(n))
  if (runif(1) < 0.8)  colnames(y) <- pick(c('shannon', 'observed', 'a', 'b'), m)
  lev  <- c('none', 'low', 'mid', 'high')[seq_len(K)]
  data <- data.frame(
    dose = switch(pick(c(1L, 1L, 1L, 1L, 1L, 2L, 3L, 4L)), factor(lev[dose], levels = lev), c(0, 2.5, 5, 10)[dose], factor(lev[dose], levels = c(lev, if (runif(1) < 0.3) 'more')), lev[dose]),
    age  = pick(c(20, 30, 35, 41, 55), n, replace = TRUE),   # few values: without `term`, each is a group of `~ age + dose`
    sex = pick(c('f', 'm'), n, replace = TRUE), s = sample(rep_len(letters[1:pick(1:3)], n)), stringsAsFactors = FALSE )
  data$id <- one(list(function (i) i, function (i) paste0('P', i), factor))(rep_len(seq_len(J), n))
  if (runif(1) < 0.1) { v <- one(names(data)); data[[v]][sample.int(n, 1L)] <- NA }
  if (!is.null(rownames(y)) && runif(1) < 0.7) rownames(data) <- rownames(y)

  txt  <- paste('~', paste(c(one(list('dose', 'dose', 'dose', c('dose', 'age'), c('dose', 'age', 'sex'), c('age', 'dose'), 'dose * sex', c('age', 'sex'), '.', c('dose', 'log(age)'))),
                             if (runif(1) < 0.55) one(c('(1 | id)', '(1 | id)', '(1 | id)', '(1 | id)', '(age | id)', '(1 | nobody)', '(1 | sex)'))), collapse = ' + '))
  args <- list(fn, x = if (runif(1) < 0.2) y[, 1L] else if (runif(1) < 0.2) as.data.frame(y) else y)
  if (runif(1) < 0.85) {
    args <- c(args, list(formula = if (runif(1) < 0.5) stats::as.formula(txt, env = globalenv()) else txt, data = data))
    if (runif(1) < 0.7) args$term <- pick(c('dose', 'dose', 'dose', 'dose', 'dose', 'sex'))
  }
  else if (runif(1) < 0.7) args <- c(args, list(groups = 'dose', data = data))
  else args$groups <- data$dose
  args$n_bootstraps <- pick(c(1L, 20, 40L))
  if (runif(1) < 0.6) args$patterns <- one(list(
    'increasing', 'decreasing', 'umbrella', 'valley', 'tree', 'tree_decreasing', c('increasing', 'umbrella'), c(up = 'increasing', down = 'decreasing'), c(a = 'umbrella', a = 'valley', 'umbrella'),
    list('tree', up = 'increasing'), `colnames<-`(diff(diag(K)), rev(lev)), diff(diag(K)), list(last = diff(diag(K))[1L, , drop = FALSE], 'decreasing'), -diff(diag(K)), 'upward', diag(K), list(1, 'tree') ))
  if (any(grepl('tree|umb|val', unlist(args$patterns))) && runif(1) < 0.5 || runif(1) < 0.03) args$nodes <- one(list(1, 2L, 'low', c('none', 'low'), c(2, 2, 1), 9, 'x', 1.5, TRUE))
  if (runif(1) < 0.4)  args$statistic  <- pick(c('williams', 'lrt'))
  if (runif(1) < 0.25) args$var_equal  <- FALSE
  if (runif(1) < 0.3)  args$p_adjust   <- pick(stats::p.adjust.methods)
  if (runif(1) < 0.2)  args$conf_level <- pick(c(0.5, 0.8, 0.99))
  if (runif(1) < 0.4)  args$seed       <- pick(c(1L, 7, -3))
  if (runif(1) < 0.2)  { args$split <- if (runif(1) < 0.8) 's' else data$s; if (runif(1) < 0.3) args$split_adjust <- pick(c('all', 'level')) }
  args
}

sizes <- c(alpha_clme = 20L)
kinds <- c(result = 0L, error = 0L)
for (batch in seq_len(sizes[[1L]])) {
  cases <- lapply(stats::setNames(nm = 1:100), function (i) random_call())
  expect_identical(native_differ(cases), character(0), info = batch)
  for (case in cases[1:20]) {
    o <- if (is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error)) 'result' else 'error'
    kinds[[o]] <- kinds[[o]] + 1L
  }
}
# About half of them give a result.
expect_true(min(kinds) > 0.25 * sum(kinds), info = paste(kinds, collapse = ' '))

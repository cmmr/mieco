# (Validation tier. The build tier's tests/full/build/test-native_lm.r has every
# argument, error and awkward input.)

# alpha_lm(), da_lm() and backward_select() by name in the C core against the R
# functions, over random data, models and arguments: 6,000 calls. Each must give the
# same object to the last bit, or the same error, and the same warnings and messages.
set.seed(20261227)
accent <- if (l10n_info()[['UTF-8']]) '\u00e9' else 'e'
pick <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
one  <- function (x) pick(x)[[1L]]
MI_BY <- c('terms', 'margin', 'joint', 'overall', 'onedf', 'random')
norms <- c('none', 'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'log', 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr')

# Metadata of n samples of a study with J subjects, whose variables have the
# names that the formulas below use: g, h, f and s categorical, day, age and w
# numbers, id the subjects.
random_data <- function (n, J) {
  group <- function (k) {
    g <- if (runif(1) < 0.8) sample(rep_len(seq_len(k), n)) else sample.int(k, n, replace = TRUE)
    switch(pick(1:4), letters[g], factor(letters[g], levels = letters[6:1]), g > 1, factor(letters[g], levels = sample(letters[1:k]), ordered = TRUE))
  }
  id   <- rep_len(seq_len(J), n)
  data <- data.frame(
    g = group(pick(2:4)), h = group(2L), f = if (runif(1) < 0.5) group(3L) else letters[id %% 3L + 1L], s = group(pick(1:3)),
    day = pick(c(0, 1, 3, 7, 14, 28), n, replace = TRUE), age = round(rnorm(n, 40, 9), pick(0:2)), w = if (runif(1) < 0.5) rnorm(n) else sample.int(5L, n, replace = TRUE),
    when = as.Date('2024-02-28') + sample.int(9L, n, replace = TRUE), `Body Site` = group(2L), check.names = FALSE, stringsAsFactors = FALSE )
  data$id <- switch(pick(1:3), id, paste0('P', id), factor(id))
  v <- one(names(data))
  if (runif(1) < 0.15) data[[v]][sample.int(n, pick(1:2))] <- NA
  data
}

# A model's formula, and the variables that `term`, `at` and `trend` may name.
random_formula <- function (random = TRUE) {
  terms <- one(list('g', 'g', 'h', c('g', 'age'), c('g', 'h'), 'g * h', 'g * day', 'g * day', c('g * day', 'age'), 'g * h * day', 'f * age', 'day', c('day', 'age'), 'age * day',
                    c('g', 'log(age)'), c('g', 'splines::ns(day, 2)'), 'g * ns(day, 2)', c('g', 'poly(age, 2)'), c('g', 'I(age^2)', 'age'), 'g:h', c('g:day', 'g'), '`Body Site` * w',
                    c('g', 'when'), c('g', 'factor(day)'), c('(g + h + day)^2'), 'g / h', c('0', 'g', 'age'), c('g', 'age - 1'), c('g', 's'), 'scale(age) * g', '1', '.', c('g', 'nothing'), c('g', 'rank(age)')))
  bars  <- if (random && runif(1) < 0.55) one(c('(1 | id)', '(1 | id)', '(1 | id)', '(day | id)', '(day || id)', '(age | id)', '(w || id)', '(ns(day, 2) | id)', '(1 | g)', '(1 | nobody)'))
  txt   <- paste('~', paste(c(terms, bars), collapse = ' + '))
  if (runif(1) < 0.05) txt <- paste('y', txt)
  if (runif(1) < 0.6) stats::as.formula(txt, env = globalenv()) else txt
}

random_at <- function () one(list(
  7, 7, c(0, 7), c(3, 3, 1), list(day = c(7, 28)), list(day = 3), list(age = 40), list(h = 'a'), list(h = c('b', 'a'), day = 3), list(g = 'a'), list(w = 1:2, `Body Site` = 'b'), list(day = 'a') ))

random_call <- function (fn) {

  J  <- pick(3:12)
  n  <- J * pick(2:6) - pick(0:1)
  da <- fn == 'da_lm'
  m  <- if (da) pick(c(1:6, 12)) else pick(1:3)
  data <- random_data(n, J)
  y  <- if (da) matrix(switch(pick(1:3), rpois(n * m, 5), rnbinom(n * m, 1, mu = 9), rpois(n * m, 60)), n)
        else matrix(rnorm(n * m), n) + rnorm(J)[rep_len(seq_len(J), n)] * pick(c(0, 1, 1, 3)) + 0.05 * data$age * pick(0:1)
  if (!da && runif(1) < 0.2)  y <- round(y, 1)
  if (!da && runif(1) < 0.25) y[sample.int(length(y), ceiling(length(y) / 12))] <- pick(c(NA, NaN, Inf))
  if (runif(1) < 0.8) rownames(y) <- pick(list(paste0('s', seq_len(n)), sample(n), paste0(accent, n:1)))[[1L]]
  if (runif(1) < 0.8) colnames(y) <- if (runif(1) < 0.1) pick(c('a', 'b'), m, replace = TRUE) else if (da) paste0('f', sample(m)) else pick(c('shannon', 'observed', 'a', 'b'), m)
  if (!is.null(rownames(y)) && runif(1) < 0.7) {
    rownames(data) <- rownames(y)
    if (runif(1) < 0.5) data <- data[sample.int(n), , drop = FALSE]
  }

  args <- list(fn)
  args[[if (da) 'counts' else 'x']] <- if (da) y else if (runif(1) < 0.2) as.data.frame(y) else if (runif(1) < 0.2) y[, 1L] else y
  if (da && runif(1) < 0.2) { args$counts <- t(y); args$margin <- 2L }

  if (fn == 'backward_select') {
    args <- c(args, list(formula = random_formula(), data = data))
    if (runif(1) < 0.6) args$statistic <- pick(c('f', 'lrt', 'wald')) else if (runif(1) < 0.6) args$criterion <- pick(c('aic', 'bic'))
    if (runif(1) < 0.4) args$alpha        <- pick(c(0.01, 0.2, 0.5, 1))
    if (runif(1) < 0.5) args['alpha_random'] <- list(one(list(NULL, 0.5, 1, 1)))
    if (runif(1) < 0.3) args$keep         <- one(list('g', 'age', c('g', 'day'), 'day:g', 'Body Site', 'none'))
    if (runif(1) < 0.3) args$reml         <- FALSE
    return (args)
  }

  if (runif(1) < 0.8) {
    args <- c(args, list(formula = random_formula(), data = data))
    # (A variable of the formula, but for a few.)
    has  <- intersect(c('g', 'h', 'f', 'day', 'Body Site'), all.vars(stats::as.formula(args$formula)))
    if (runif(1) < 0.5) args$term <- if (length(has) && runif(1) < 0.9) pick(has[c(1L, 1L, seq_along(has))]) else pick(c('g', 'nobody'))
  }
  else if (runif(1) < 0.7) args <- c(args, list(groups = pick(c('g', 'h', 'day', 'Body Site')), data = data))
  else args$groups <- if (runif(1) < 0.5) data$g else stats::setNames(data$g, rownames(y))
  # (Mostly what goes together: tests of terms with likelihood ratios, F-tests of
  # a mixed model by 'margin' or 'joint', 'random' for a mixed model only.)
  mixed <- any(grepl('|', format(args$formula), fixed = TRUE))
  if (runif(1) < 0.7)  args$by          <- if (runif(1) < 0.1) pick(MI_BY) else pick(if (mixed) MI_BY[c(2:3, 5:6)] else MI_BY[1:5])
  if (runif(1) < 0.4)  args$statistic   <- if (identical(args$by, 'onedf') || da && is.null(args$by)) pick(c('f', 'wald', 'wald')) else pick(c('f', 'lrt', 'wald'))
  if (identical(args$statistic, 'lrt') && runif(1) < 0.9) return (c(args, if (da) list(norm = pick(norms))))
  if (runif(1) < 0.35 && !is.null(c(args$term, args$groups)) || runif(1) < 0.03) args$pairwise <- TRUE
  if (runif(1) < 0.2)  args$at          <- random_at()
  if (runif(1) < 0.12) args$trend       <- if (is.null(args$formula)) 'day' else pick(c(intersect(c('day', 'age', 'w'), all.vars(stats::as.formula(args$formula))), 'day', 'h'))
  tested <- identical(args$by, 'onedf') || da && is.null(args$by) || isTRUE(args$pairwise) || !is.null(args$at) || runif(1) < 0.1
  if (tested && runif(1) < 0.2) args$mu          <- pick(c(0.5, -1))
  if (tested && runif(1) < 0.2) args$alternative <- pick(c('less', 'greater'))
  if (runif(1) < 0.2)  args$reml        <- FALSE
  if (runif(1) < 0.2)  args$conf_level  <- pick(c(0.5, 0.8, 0.99))
  if ((da || isTRUE(args$pairwise)) && runif(1) < 0.3) args$p_adjust <- pick(stats::p.adjust.methods)
  if (runif(1) < 0.15) {
    args$split <- if (runif(1) < 0.8) 's' else data$s
    if (runif(1) < 0.3) args$split_adjust <- pick(c('all', 'level'))
  }
  if (da) {
    if (runif(1) < 0.6)  args$norm  <- pick(norms)
    if (runif(1) < 0.1)  args$zeros <- pick(c('mult', 'czm', 'gbm', 'sq', 'bl'))
    if (is.null(args$zeros) && runif(1) < 0.1) args$pseudocount <- pick(c(0.5, 1))
    if (runif(1) < 0.2)  args$alpha <- pick(c(0.01, 0.5, 0.9))
  }
  args
}

sizes <- c(alpha_lm = 25L, da_lm = 25L, backward_select = 10L)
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

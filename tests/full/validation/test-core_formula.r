# The core's model formulas (src/core/formula.h) beyond the vectors that
# tests/full/build/test-core_formula.r runs: random formulas and text, and
# large ones. There is no reference here: R's terms() and model.matrix() are
# not asked (plans/core_formula.md says why), so these are what must hold of
# any formula by plans/formula_spec.md: one text for one expression however it
# was written, a design that follows its rows, a matrix that is the product of
# its variables' columns. And the arithmetic against R's own: colMeans(),
# scale().

if (!requireNamespace('jsonlite', quietly = TRUE)) exit_file('jsonlite is not installed')

source('../core_formula.r')
spec <- formula_spec()
main <- spec$frames$main
set.seed(20261225)

fails <- function (id, bad) expect_identical(as.character(bad), character(0), info = paste(c(id, utils::head(bad, 10L)), collapse = '\n'))


#------------------------------------------------------------------------------
# Random formulas, of every operator and the names that need care.
#------------------------------------------------------------------------------
LEAVES <- c('a', 'b', 'c', 's', 'l', 'o', 'x', 'z', '`Body Site`', '`Age (yr)`', '1', '0', 'I(x^2)', 'I(x*l - z)', 'offset(i)')
OPS    <- c('+', '+', '+', '+', ':', ':', '*', '*', '/', '%in%', '-', '^')
draw   <- function (x) x[[sample.int(length(x), 1L)]]
expr   <- function (depth) {
  if (depth == 0L || runif(1L) < 0.2) return (draw(LEAVES))
  op <- draw(OPS)
  if (op == '^') return (sprintf('(%s)^%d', expr(depth - 1L), sample(2:3, 1L)))
  wrap <- function (e) if (runif(1L) < 0.6 && !e %in% LEAVES) paste0('(', e, ')') else e
  paste(wrap(expr(depth - 1L)), op, wrap(expr(depth - 1L)))
}
random <- unique(paste('~', vapply(1:4000, function (k) expr(4L), '')))


# However it is spaced: newlines after operators, and comments.
respaced <- function (f) {
  f <- gsub(' ([-+*:/^]|%in%) ', '\\1\n  ', f)
  paste0('\t', sub('^~ ', '~ # one side\n', f), '  # the end')
}
fails('spaces', unlist(lapply(random, function (f) {
  one <- core_formula('text', formula = f)$text
  two <- core_formula('text', formula = respaced(f))$text
  if (!identical(one, two) || !identical(one, core_formula('text', formula = one)$text)) f
})))

# The design, column by column, from the terms' `factors` and the names of
# section 6.3, by section 6.2's rule. Few rows, and at most 200 columns.
category <- function (d, v) is.factor(d[[v]]) || is.character(d[[v]]) || is.logical(d[[v]])
part <- function (d, v, code) {
  plain <- label_name(v)
  if (startsWith(v, 'I(')) return (structure(list(with(d, eval(str2lang(v)))), names = v))
  x <- d[[plain]]
  if (!category(d, plain)) return (structure(list(as.double(x)), names = v))
  lev <- if (is.factor(x)) levels(x) else if (is.logical(x)) c(FALSE, TRUE) else sort(unique(x), method = 'radix')
  use <- if (code == 2L) lev else lev[-1L]
  structure(lapply(use, function (k) as.double(x == k)), names = paste0(v, use))
}
by_hand <- function (d, t) {
  X     <- if (t$intercept) list(`(Intercept)` = rep(1, nrow(d))) else list()
  first <- !t$intercept
  for (k in seq_along(t$labels)) {
    block <- NULL
    for (j in which(t$factors[, k] > 0L)) {
      v    <- t$rows[[j]]
      code <- t$factors[j, k]
      if (first && !startsWith(v, 'I(') && category(d, label_name(v))) { code <- 2L; first <- FALSE }
      p     <- part(d, v, code)
      block <- if (is.null(block)) p else
        unlist(lapply(names(p), function (q) structure(lapply(block, `*`, p[[q]]), names = paste0(names(block), ':', q))), recursive = FALSE)
    }
    X <- c(X, block)
  }
  X
}
n_designs <- 0L
fails('designs', unlist(lapply(random, function (f) {
  t <- core_formula('terms', formula = f)$terms
  if (is.null(t) || length(t$labels) > 40L || any(t$order > 4L)) return (NULL)
  now <- core_formula('design', formula = f, data = main, contrasts_ordered = 'contr.treatment')
  if (!is.null(now$error)) return (paste(f, now$error$message))
  n_designs <<- n_designs + 1L
  X <- by_hand(main, t)
  D <- now$design
  if (length(X) != ncol(D)) return (paste(f, 'columns'))
  if (!length(X)) return (NULL)
  if (!identical(names(X), colnames(D))) return (paste(f, 'names'))
  if (!identical(as.vector(unlist(X, use.names = FALSE)), as.vector(D))) return (paste(f, 'values'))

  # The model of its labels, none dropped, is the same terms.
  same <- core_formula('drop', formula = f, drop = integer(0))
  if (!setequal(vapply(strsplit(same$terms$labels, ':', fixed = TRUE), function (s) paste(sort(s), collapse = ':'), ''),
                vapply(strsplit(t$labels, ':', fixed = TRUE), function (s) paste(sort(s), collapse = ':'), ''))) return (paste(f, 'labels'))

  # Rows as given: those of the whole design.
  at  <- sample.int(nrow(main), 7L, replace = TRUE)
  sub <- core_formula('design', formula = gsub('\\bs\\b|`Body Site`', 'b', f), data = main, rows = at - 1L)$design
  all <- core_formula('design', formula = gsub('\\bs\\b|`Body Site`', 'b', f), data = main)$design
  if (!identical(as.vector(sub), as.vector(all[at, ]))) paste(f, 'rows')
})))
expect_true(n_designs > 1500L)


#------------------------------------------------------------------------------
# Random text: an answer or an error that says something, never a crash.
#------------------------------------------------------------------------------
PIECES <- c(LEAVES, OPS, OPS, '(', ')', '(', ')', '~', '|', '||', ',', '`', '\\', '"', '\'', '#', '\n', ';', '[', ']', '[[', ']]', '{', '}', '$', '@',
            '::', '%%', '%/%', '%*%', '%', '=', '==', '<-', '->', '|>', '!', '&', '2', '1e', '0x', '0x1F', '1L', '2a', '..1', '...', '.', 'if', 'NULL',
            'NA', 'TRUE', 'log(', 'I(', 'Condition(', 'offset(', '\u00e9', 'x\u00b2', '\r')
stages <- vapply(1:30000, function (k) {
  f   <- paste0('~ ', paste(sample(PIECES, sample.int(9L, 1L), replace = TRUE), collapse = draw(c('', ' '))))
  now <- core_formula('design', formula = f, data = main)
  for (fn in c('model_design', 'da_design', 'batch_covariates', 'formula_random')) core_formula(fn, formula = f, data = main, slopes = 1L)
  if (is.null(now$error)) 'ok' else if (is.character(now$error$message) && nzchar(now$error$message)) now$error$stage else 'silent'
}, '')
expect_true(all(c('ok', 'parse', 'terms', 'outside', 'design') %in% stages) && !'silent' %in% stages, info = paste(names(table(stages)), table(stages)))


#------------------------------------------------------------------------------
# Large ones.
#------------------------------------------------------------------------------
wide <- as.data.frame(matrix(rnorm(20 * 3000), 20))
now  <- core_formula('design', formula = '~ .', data = wide)
expect_identical(dim(now$design), c(20L, 3001L))
expect_identical(as.vector(now$design[, -1L]), as.vector(as.matrix(wide)))
now  <- core_formula('terms', formula = '~ .^2', data = wide[1:300])
expect_identical(length(now$terms$labels), 300L + 44850L)
expect_true(all(now$terms$factors %in% 0:1))
now  <- core_formula('terms', formula = '~ (a + b + c + d + e + f + g + h + i + j)^10')
expect_identical(now$terms$order, rep(1:10, choose(10, 1:10)))
expect_identical(core_formula('terms', formula = '~ (a + b + c + d + e + f + g + h + i + j)^10', max_terms = 1000L)$error$message,
                 '`formula` has more than 1000 terms.')


#------------------------------------------------------------------------------
# Means and scaled columns against R's. (mean(), whose second pass over the values adds
# back what the first sum lost: colMeans() has none, and is off by more where R has no
# long doubles, as on Arm.)
#------------------------------------------------------------------------------
worst <- c(mean = 0, centred = 0, scale = 0)
for (k in 1:3000) {
  n <- sample(c(2:12, 50, 333), 1L)
  x <- switch(sample.int(4L, 1L), rnorm(n), rexp(n) * 10^sample(-8:8, 1L), round(rnorm(n, 50, 20), 1), c(1e8, -1e8, rnorm(n)))
  m <- mean(x)
  worst[['mean']] <- max(worst[['mean']], abs(core_formula('mean', x = x)$mean - m) / (.Machine$double.eps * max(abs(x))))
  d <- core_formula('model_design', formula = '~ x', data = data.frame(x = x))$x
  worst[['centred']] <- max(worst[['centred']], abs(as.vector(d) - (x - m)) / (.Machine$double.eps * max(abs(x))))
  if (n > 3L) {
    d <- core_formula('da_design', formula = '~ x', data = data.frame(x = x), standardize = 1L)$x[, 2L]
    s <- as.vector(scale(x))
    worst[['scale']] <- max(worst[['scale']], abs(d - s) / (.Machine$double.eps * max(abs(s), 1)))
  }
}
# (Centred: the mean's difference, and the rounding of the two subtractions.)
expect_true(worst[['mean']] <= 1 && worst[['centred']] <= 2 && worst[['scale']] <= 16, info = paste(names(worst), worst, collapse = '; '))

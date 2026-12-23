# (Build tier. The validation tier's tests/full/validation/test-conditions.r has the rest.)

# mieco's classed conditions (?mieco_conditions): the classes, their fields,
# and that a caller can handle them by class.

set.seed(7)
cnt <- matrix(
  rpois(12 * 5, 20), 12, 5,
  dimnames = list(paste0('S', 1:12), paste0('F', 1:5)) )
meta <- data.frame(
  row.names = rownames(cnt),
  g  = rep(c('a', 'b'), 6),
  ph = round(rnorm(12, 7, 0.5), 2),
  stringsAsFactors = FALSE )
dm <- bray(cnt)

catch <- function (expr) tryCatch(expr, condition = function (e) e)


#--------------------------------------------------
# The constructors.
#--------------------------------------------------
e <- catch(mieco:::stop_input('`x` must be positive.', arg = 'x', samples = 'S1', columns = 'ph'))
expect_inherits(e, c('mieco_input_error', 'mieco_error', 'error', 'condition'))
expect_identical(class(e), c('mieco_input_error', 'mieco_error', 'error', 'condition'))
expect_identical(conditionMessage(e), '`x` must be positive.')
expect_null(conditionCall(e))
expect_identical(e$arg, 'x')
expect_identical(e$samples, 'S1')
expect_identical(e$columns, 'ph')

e <- catch(mieco:::stop_input('a', 'b', 1L, arg = 'x', class = 'mieco_na_error'))
expect_identical(class(e), c('mieco_na_error', 'mieco_input_error', 'mieco_error', 'error', 'condition'))
expect_identical(conditionMessage(e), 'ab1')

e <- catch(mieco:::stop_mieco('The fit failed.'))
expect_identical(class(e), c('mieco_error', 'error', 'condition'))
expect_null(e$arg)

w <- catch(mieco:::warn_na_dropped('msg', 'S2', 'g', 1L, 11L))
expect_identical(class(w), c('mieco_na_dropped', 'mieco_warning', 'warning', 'condition'))
expect_identical(w[c('samples', 'columns', 'n_dropped', 'n_used')],
                 list(samples = 'S2', columns = 'g', n_dropped = 1L, n_used = 11L))

# try() and plain error handlers still see an error.
expect_error(mieco:::stop_input('`x` is wrong.', arg = 'x'), '`x` is wrong.', fixed = TRUE)
expect_error(mieco:::stop_input('`x` is wrong.', arg = 'x'), class = 'mieco_input_error')
expect_true(inherits(try(mieco:::stop_mieco('no'), silent = TRUE), 'try-error'))


#--------------------------------------------------
# Shared validators: an input error naming the argument.
#--------------------------------------------------
arg_of <- function (expr) {
  e <- catch(expr)
  expect_inherits(e, 'mieco_input_error')
  e$arg
}
expect_identical(arg_of(shannon(cnt, cpus = 0)), 'cpus')
expect_identical(arg_of(shannon(cnt, margin = 3)), 'margin')
expect_identical(arg_of(bray(cnt, pairs = 'x')), 'pairs')
expect_identical(arg_of(rarefy(cnt, depth = -1)), 'depth')
expect_identical(arg_of(rarefy(cnt, seed = 0.5)), 'seed')
expect_identical(arg_of(permanova(dm, 'g', meta, permutations = -1)), 'permutations')
expect_identical(arg_of(da_test(cnt, 'nope', 'g', meta)), 'test')
expect_identical(arg_of(dist_test(dm, 'nope', 'g', meta)), 'test')

# The messages are clean: no leftover stopifnot() text.
e <- catch(shannon(cnt, cpus = 0))
expect_false(grepl('is not TRUE', conditionMessage(e), fixed = TRUE))
expect_true(startsWith(conditionMessage(e), '`cpus`'))


#--------------------------------------------------
# Matching metadata to samples: mieco_match_error, with the samples.
#--------------------------------------------------
e <- catch(permanova(dm, 'g', meta[-(1:2), ]))
expect_inherits(e, c('mieco_match_error', 'mieco_input_error', 'mieco_error'))
expect_identical(e$arg, 'data')
expect_identical(e$samples, c('S1', 'S2'))

e <- catch(permanova(dm, stats::setNames(meta$g, paste0('X', 1:12))))
expect_inherits(e, 'mieco_match_error')
expect_identical(e$arg, 'groups')
expect_identical(length(e$samples), 12L)

e <- catch(permanova(dm, meta$g[-1]))
expect_inherits(e, 'mieco_match_error')
expect_identical(e$arg, 'groups')
expect_null(e$samples)

e <- catch(da_test(cnt, 'wilcoxon', 'g', meta[-3, ]))
expect_inherits(e, 'mieco_match_error')
expect_identical(e$samples, 'S3')

# A column that isn't there: an input error naming the argument.
e <- catch(permanova(dm, 'habitat', meta))
expect_inherits(e, 'mieco_input_error')
expect_identical(e$arg, 'groups')

e <- catch(alpha_test(shannon(cnt), 'kruskal', 'habitat', meta))
expect_inherits(e, 'mieco_input_error')


#--------------------------------------------------
# Missing values: the warning and the errors.
#--------------------------------------------------
mna <- meta
mna$g[4] <- NA
expect_warning(permanova(dm, 'g', mna, permutations = 9, cpus = 1), class = 'mieco_na_dropped')
expect_warning(permanova(dm, 'g', mna, permutations = 9, cpus = 1), class = 'mieco_warning')
expect_silent(withCallingHandlers(
  permanova(dm, 'g', mna, permutations = 9, cpus = 1),
  mieco_na_dropped = function (w) invokeRestart('muffleWarning') ))

e <- catch(first_differences(shannon(cnt), rep(1:6, 2), c(NA, rep(1:2, each = 6)[-1])))
expect_inherits(e, c('mieco_na_error', 'mieco_input_error', 'mieco_error'))


#--------------------------------------------------
# Handled by class, as in ?mieco_conditions.
#--------------------------------------------------
res <- tryCatch(
  permanova(dm, 'habitat', meta),
  mieco_input_error = function (e) paste('bad', e$arg) )
expect_identical(res, 'bad groups')

res <- tryCatch(
  permanova(dm, 'g', meta[-1, ]),
  mieco_match_error = function (e) e$samples,
  mieco_input_error = function (e) 'other' )
expect_identical(res, 'S1')


#--------------------------------------------------
# What "auto" chose: a message of class mieco_auto, printed to the
# standard output, muffled as any message; said once per call; recorded in
# the history as the value chosen.
#--------------------------------------------------
m <- tryCatch(rarefy(cnt), mieco_auto = function (m) m)
expect_identical(class(m), c('mieco_auto', 'message', 'condition'))
expect_identical(names(m), c('message', 'call', 'fn', 'arg', 'value', 'columns'))
expect_identical(m[c('fn', 'arg', 'columns')], list(fn = 'rarefy', arg = 'depth', columns = NULL))
expect_true(grepl('^depth = [0-9]+: the smallest that keeps 10% of the observations[.]$', conditionMessage(m)))
expect_true(nchar(conditionMessage(m)) <= 80L)
out <- capture.output(r <- rarefy(cnt), type = 'output')
expect_identical(out, conditionMessage(m))
expect_identical(capture.output(r0 <- suppressMessages(rarefy(cnt))), character(0))
expect_identical(capture.output(r0 <- withCallingHandlers(rarefy(cnt), message = function (m) invokeRestart('muffleMessage'))), character(0))
expect_identical(attr(r, '.mieco')$history[[1L]]$args$depth, m$value)
expect_identical(no_mieco(r), no_mieco(rarefy(cnt, depth = m$value)))
expect_identical(no_mieco(suppressMessages(rarefy(cnt, depth = NULL))), no_mieco(r))
expect_message(alpha_power(shannon(cnt), meta$g), '^test = alpha_ttest: there are 2 groups[.]$', class = 'mieco_auto')

# Once per call: a line said again in the same call is not repeated.
twice <- function (x) {
  mieco_begin('twice')
  say_auto('k', 2L, auto_line('k', 2L, 'a reason'))
  say_auto('k', 2L, auto_line('k', 2L, 'a reason'))
  new_mieco(data.frame(x = x), 'twice', base = 'data.frame')
}
expect_identical(capture.output(t2 <- twice(1)), 'k = 2: a reason.')
expect_identical(attr(t2, '.mieco')$history[[1L]]$args$k, 2L)
expect_true(mieco_resolve('random_forest', list(y = 'g', n_folds = 'auto'))$ok)
expect_true(mieco_resolve('random_forest', list(y = 'g', n_folds = list('auto')))$ok)
expect_true(mieco_resolve('random_forest', list(y = 'g', n_folds = NULL))$ok)
expect_false(mieco_resolve('random_forest', list(y = 'g', n_folds = 'many'))$ok)
expect_identical(mieco_check('rarefy', list(depth = 'auto'))$depth, 'auto')

# A package that isn't installed: an error of its own class, naming it.
e <- tryCatch(need_package('mieco.no.such.package', 'f'), error = function (e) e)
expect_true(inherits(e, 'mieco_dependency_error'))
expect_identical(e$package, 'mieco.no.such.package')
# A choice recorded outside any mieco function: nothing to record it in.
expect_identical(record_auto('x', 3), 3)

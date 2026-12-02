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
expect_warning(permanova(dm, 'g', mna, permutations = 10, cpus = 1), class = 'mieco_na_dropped')
expect_warning(permanova(dm, 'g', mna, permutations = 10, cpus = 1), class = 'mieco_warning')
expect_silent(withCallingHandlers(
  permanova(dm, 'g', mna, permutations = 10, cpus = 1),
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

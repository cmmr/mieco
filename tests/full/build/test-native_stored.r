# The functions whose body is a call of the core's (native_fn(), R/native_call.r),
# and those that will be, against what their R code gives or gave: results, errors, warnings and
# messages, in every case of the parity tests that they had
# (data-raw/expected/native_stored.r; plans/core_call.md, "R functions as calls
# of the native ones").

files  <- sub('^native_(.*)[.]rds$', '\\1', list.files(file.path('..', 'expected'), '^native_.*[.]rds$'))
stored <- character(0)
for (f in setdiff(files, 'predict')) {
  expect_identical(native_stored_differ(f), character(0), info = f)
  stored <- c(stored, readRDS(file.path('..', 'expected', paste0('native_', f, '.rds')))$fns)
}
expect_identical(setdiff(native_functions(), stored), character(0))


# What a stored case can't hold: how the call was written, and from where.
n    <- 24L
wave <- function (k, m = 97) ((seq_len(n) * k) %% m) / m
meta <- data.frame(g = rep(c('b', 'a', 'c'), n / 3), id = rep(1:8, 3), age = 20 + 40 * wave(31), s = rep(c('p', 'q'), each = n / 2), stringsAsFactors = FALSE)
shan <- 2 + wave(13) + (meta$g == 'a') / 2
f    <- ~ g + age

# A vector is called by its variable, wherever the call is made; anything else, "x".
via  <- function (values, ...) alpha_lm(values, ...)
expect_identical(alpha_lm(shan, f, meta)$metric, c('shan', 'shan'))
expect_identical(alpha_lm(shan + 0, f, meta)$metric, c('x', 'x'))
expect_identical(via(shan, f, data = meta)$metric, c('values', 'values'))
expect_identical(do.call(alpha_lm, list(shan, f, meta))$metric, c('x', 'x'))
expect_identical(lapply(list(shan), alpha_lm, f, meta)[[1L]]$metric, c('x', 'x'))
expect_identical(alpha_lm(shan, f, meta, split = 's')$metric, rep('shan', 4L))
expect_identical(unique(backward_select(shan, f, meta)$metric), 'shan')
expect_identical(alpha_test(shan, 'lm', 'g', meta)$metric, 'shan')

# Its history has the arguments that were given, and not the others.
step <- function (x) attr(x, '.mieco')$history[[1L]]
expect_identical(step(alpha_lm(shan, f, meta)), list(fn = 'alpha_lm', args = list(formula = '~g + age'), omitted = c('x', 'data')))
expect_identical(step(alpha_lm(shan, f, meta, by = 'terms', term = NULL, conf_level = 0.95))$args, list(formula = '~g + age', by = 'terms'))

# A formula's environment is the caller's, in every part of the result.
expect_identical(environment(attr(alpha_lm(shan, f, meta), 'formula')), environment(f))
r <- backward_select(shan, f, meta)
expect_identical(environment(attr(r, 'formula')), environment(f))
expect_identical(environment(attr(r, 'final_formula')[[1L]]), environment(f))

# Errors and warnings name no internal function.
caught <- function (expr) tryCatch(expr, error = identity, warning = identity)
expect_null(conditionCall(caught(alpha_lm(shan, ~ nothing, meta))))
expect_null(conditionCall(caught(alpha_lm(replace(shan, 2L, NA), f, meta))))
expect_inherits(caught(alpha_lm(shan, f, meta, nothing = 1)), 'simpleError')
expect_identical(conditionCall(caught(native_run('.fail', list(how = 'error'), NULL, from = quote(mine(1))))), quote(mine(1)))
expect_identical(conditionMessage(caught(alpha_lm(shan, f, stop('mine')))), 'mine')

# Any number of threads.
for (fn in c('alpha_lm', 'backward_select'))
  expect_identical(no_mieco(do.call(fn, list(shan, ~ g + age + (1 | id), meta, cpus = 1L))), no_mieco(do.call(fn, list(shan, ~ g + age + (1 | id), meta, cpus = 2L))), info = fn)

# Values that only R can put in order: times, whose text goes by their zone (an
# hour of autumn comes twice there), and a class of someone's own.
meta$t <- as.POSIXct('2025-11-02 04:30:00', tz = 'UTC') + rep(c(3600, 0, 7200, 5400), each = 6)
attr(meta$t, 'tzone') <- 'America/New_York'
r <- alpha_lm(shan, ~ g, meta, split = 't')
expect_identical(levels(r$t), levels(alpha_factor(meta$t)))
expect_identical(r$p_value, alpha_lm(shan, ~ g, transform(meta, t = alpha_factor(t)), split = 't')$p_value)
expect_identical(attr(alpha_lm(shan, groups = 't', data = meta), 'values')$groups, meta$t)

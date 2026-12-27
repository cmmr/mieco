# mieco_resolve() and mieco_check() answer as the R code did that they replaced: 2,843
# random calls of 389 functions, good and bad (tests/full/expected/schema_calls.rds, of
# mieco 98e2cac6, with that code's answers; plans/core_schema.md, "Parity"). The new
# fields of a problem (`code`, ...) are left out of the comparison.
#
# A function that gains an argument, or a message that changes on purpose, changes answers
# too: `Rscript data-raw/schema_calls.r` shows each that did, and stores the new ones.

stored <- readRDS('../expected/schema_calls.rds')

old_fields <- function (r) {
  r$problems <- lapply(r$problems, `[`, c('arg', 'message', 'type'))
  r
}
answers <- function (one) {
  z <- one$call
  z['data'] <- stored$data[one$data]
  ask <- function (f) suppressWarnings(tryCatch(do.call(f, z, quote = TRUE), error = function (e) list(ERR = conditionMessage(e), arg = e$arg, cls = class(e)[1L])))
  list(resolve = ask(mieco_resolve), check = ask(mieco_check))
}

now   <- lapply(stored$calls, answers)
fns   <- vapply(stored$calls, function (one) one$call$fn, '')
wrong <- function (what, f = identity) {
  bad <- !mapply(function (a, b) identical(f(a[[what]]), b[[what]]), now, stored$calls)
  sprintf('%s (call %d)', fns[bad], which(bad))
}
expect_identical(wrong('resolve', old_fields), character(0))
expect_identical(wrong('check'), character(0))

# Each problem has a code of the documented ones, and names only what is text.
problems <- unlist(lapply(now, function (a) a$resolve$problems), recursive = FALSE)
codes    <- vapply(problems, function (p) p$code, '')
CODES    <- c('missing', 'unknown_argument', 'r_only', 'null', 'wrong_type', 'wrong_length', 'too_many', 'out_of_range', 'not_a_choice', 'unknown_column',
              'column_type', 'unknown_level', 'unknown_feature', 'unknown_rank', 'formula', 'conflict', 'design', 'column_levels', 'level_samples',
              'missing_values', 'column_order', 'column_varies', 'split_column', 'split_levels', 'split_empty', 'data_values', 'data_tree', 'data_samples',
              'data_features', 'bad_request', 'bad_data', 'bad_kind')
expect_identical(setdiff(codes, CODES), character(0))
expect_true(length(unique(codes)) >= 24L)
expect_identical(setdiff(unlist(lapply(problems, names)), c('arg', 'message', 'type', 'code', 'columns', 'levels', 'features')), character(0))
expect_true(all(vapply(problems, function (p) all(vapply(p[-(1:4)], function (v) is.character(v) && length(v) > 0L, NA)), NA)))

# mieco_check()'s error is the first problem, with all of them.
bad <- Filter(function (k) !now[[k]]$resolve$ok, seq_along(now))[1:200]
for (k in bad) {
  z <- stored$calls[[k]]$call
  z['data'] <- stored$data[stored$calls[[k]]$data]
  e <- tryCatch(suppressWarnings(do.call(mieco_check, z, quote = TRUE)), error = identity)
  p <- now[[k]]$resolve$problems
  expect_identical(e$problems, p, info = fns[k])
  expect_identical(list(e$arg, e$code, e$columns, e$levels, e$features), list(p[[1L]]$arg, p[[1L]]$code, p[[1L]]$columns, p[[1L]]$levels, p[[1L]]$features), info = fns[k])
}

# Where the answers differ from the old code's, on purpose.
# An index that no table has was NA, with a warning.
expect_false(mieco_resolve('plot_box', list(features = 1e12), list(n_features = 10L), 'da')$ok)
# Values that no argument takes are refused, whatever they are; functions stopped it.
for (junk in list(quote(f(x)), sum, 1 + 2i, as.name('a'), list(list(list(1)))))
  for (a in c('groups', 'formula', 'contrast', 'permutations')) {
    r <- mieco_resolve('permanova', stats::setNames(list(junk), a))
    expect_false(r$ok, info = paste(a, class(junk)[1L]))
    expect_identical(names(r), c('fn', 'method', 'ok', 'args', 'problems', 'notes', 'params', 'choices'))
  }

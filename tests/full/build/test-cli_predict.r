# `mieco predict`: what a fitted model, read from a file, says of new samples is what predict()
# gives in R, whatever the order of the samples' metadata. (That the two programs of that name do
# the same is in test-cli_c.r, on the commands of cli_predict_cases().)

source('../cli_probes.r', local = TRUE)

old <- setwd(tempdir())
put  <- function (file, df) writeLines(cli_table_text(df), file, sep = '')
runs <- function (...) {
  r <- cli_try('predict', ...)
  expect_identical(r$status, 0L, info = paste(c(..., r$said), collapse = ' '))
  r
}
table_of <- function (x) cli_table(structure(x, .mieco = list(kind = 'table')))

set.seed(3)
x    <- matrix(rpois(30 * 8, 6) + 1, 30, 8, dimnames = list(paste0('s', 1:30), paste0('f', 1:8)))
g    <- rep(c('ill', 'well'), 15)
x[g == 'ill', 1:2] <- x[g == 'ill', 1:2] + 6
meta <- data.frame(row.names = rownames(x), g = g, age = round(stats::rnorm(30), 3), arm = rep(c('u', 'v', 'w'), 10), stringsAsFactors = FALSE)
old_x <- x[1:20, ]
new_x <- x[21:30, ]
old_m <- meta[1:20, ]
new_m <- meta[21:30, ]
quiet <- function (expr) suppressWarnings(suppressMessages(expr))
models <- quiet(list(
  classes  = random_forest(old_x, 'g', old_m, n_trees = 9L, n_folds = 0L, cpus = 1L),
  numbers  = random_forest(old_x, 'age', old_m, n_trees = 9L, n_folds = 0L, cpus = 1L),
  coda     = coda_lasso(old_x, 'g', old_m, given = ~ age + arm, n_folds = 3L, n_lambdas = 5L),
  pairwise = coda_lasso_pairwise(old_x, 'g', old_m, n_folds = 3L, n_lambdas = 5L),
  elastic  = elastic_net(old_x, 'age', old_m, given = old_m['arm'], n_folds = 3L, n_lambdas = 5L),
  splsda   = splsda(old_x, 'g', old_m, norm = 'clr'),
  diablo   = diablo(list(one = old_x[, 1:4], two = old_x[, 5:8]), 'g', old_m) ))
for (nm in names(models)) write_result(models[[nm]], paste0(nm, '.moxi'))
put('new.tsv', table_of(new_x))
put('rows.tsv', cli_ids(new_x, 'sample'))
put('one.tsv', table_of(new_x[, 1:4]))
put('two.tsv', table_of(new_x[, 5:8]))
put('meta.tsv', id_frame(new_m[c(7, 2, 9, 1, 10, 3, 5, 4, 8, 6), ], 'id'))


#------------------------------------------------------------------------------
# The table is that of what R gives, and the result file holds it.
#------------------------------------------------------------------------------
frame_of <- function (v) {
  if (is.data.frame(v)) return (cbind(data.frame(sample = rownames(v), stringsAsFactors = FALSE), v))
  if (is.list(v)) return (do.call(rbind, lapply(names(v), function (b) cbind(data.frame(block = b, stringsAsFactors = FALSE), frame_of(v[[b]])))))
  if (is.matrix(v)) return (cbind(data.frame(sample = rownames(v), stringsAsFactors = FALSE), as.data.frame(v)))
  data.frame(sample = names(v), predicted = unname(v), stringsAsFactors = FALSE)
}
blocks <- c('one=one.tsv', 'two=two.tsv')
tabs   <- list(one = new_x[, 1:4], two = new_x[, 5:8])
calls  <- list(
  list('classes', list()), list('classes', list(type = 'prob')), list('numbers', list()), list('coda', list(data = new_m)), list('coda', list(data = new_m, type = 'response')),
  list('pairwise', list(type = 'response')), list('elastic', list(given = new_m['arm'])), list('splsda', list()), list('splsda', list(type = 'scores')), list('splsda', list(type = 'dummy', n_axes = 1)),
  list('splsda', list(prediction = 'centroids')), list('splsda', list(prediction = 'mahalanobis', n_axes = 1)),
  list('diablo', list()), list('diablo', list(type = 'blocks')), list('diablo', list(type = 'scores')), list('diablo', list(type = 'dummy', n_axes = 1)),
  list('diablo', list(vote = 'majority', prediction = 'centroids')) )
for (call in calls) {
  nm    <- call[[1L]]
  args  <- call[[2L]]
  want  <- quiet(do.call(predict, c(list(models[[nm]], if (nm == 'diablo') tabs else new_x), args)))
  words <- unlist(lapply(names(args), function (a) c(paste0('--', a), if (is.data.frame(args[[a]])) 'meta.tsv' else as.character(args[[a]]))))
  info  <- paste(c(nm, words), collapse = ' ')
  r     <- runs('--model', paste0(nm, '.moxi'), '--counts', if (nm == 'diablo') blocks else 'new.tsv', words, '--out', '-', '--result', 'said.moxi')
  expect_identical(r$out, sub('\n$', '', cli_table_text(frame_of(want))), info = info)
  expect_identical(cli_plain(read_result('said.moxi')), cli_plain(want), info = info)
}
# The new samples' study goes with their predictions, not the model's.
runs('--model', 'classes.moxi', '--counts', 'new.tsv', '--result', 'said.moxi')
expect_identical(rownames(moxi_part(read_moxi('said.moxi'), 'counts')), rownames(new_x))

# Of samples in rows; and of a study in one file, whose metadata has the covariates.
want <- runs('--model', 'coda.moxi', '--counts', 'new.tsv', '--data', 'meta.tsv')$out
expect_identical(runs('--model', 'coda.moxi', '--counts', 'rows.tsv', '--samples', 'rows', '--data', 'meta.tsv')$out, want)
expect_identical(cli_try('convert', '--counts', 'new.tsv', '--data', 'meta.tsv', '--out', 'study.moxi')$status, 0L)
expect_identical(runs('--model', 'coda.moxi', '--counts', 'study.moxi')$out, want)
expect_identical(cli_try('run', 'said.moxi')$out, runs('--model', 'classes.moxi', '--counts', 'new.tsv')$out)

# A result that is no model.
write_result(bray(new_x), 'bray.moxi')
r <- cli_try('predict', '--model', 'bray.moxi', '--counts', 'new.tsv')
expect_identical(r$status, 2L)
for (fn in c('coda_lasso', 'coda_lasso_pairwise', 'diablo', 'elastic_net', 'random_forest', 'splsda')) expect_true(grepl(paste0(fn, '()'), r$said, fixed = TRUE), info = fn)
expect_error(native_call('.predict_new', model = bray(new_x), counts = new_x), '`model` is not a fitted model')
expect_error(native_call('.predict_new', model = models$classes), '`counts` (the new samples) is required', fixed = TRUE)


#------------------------------------------------------------------------------
# What describes it: every argument that a method of predict() has, with its default.
#------------------------------------------------------------------------------
entry <- mieco_schema('predict')
expect_false('predict' %in% names(mieco_schema()))   # (Those are the functions, and nothing else.)
expect_identical(vapply(entry$params, `[[`, '', 'name'), c('model', 'counts', '...'))
has <- sub('^predict_mieco_', '', grep('^predict_mieco_', ls(asNamespace('mieco')), value = TRUE))
expect_identical(names(entry$kinds), sort(has, method = 'radix'))
for (kind in names(entry$kinds)) {
  args <- entry$kinds[[kind]]$args
  fmls <- formals(get(paste0('predict_mieco_', kind), asNamespace('mieco')))
  expect_identical(vapply(args, `[[`, '', 'name'), setdiff(names(fmls), c('object', 'counts', '...')), info = kind)
  for (a in args) {
    info <- paste(kind, a$name)
    expect_true(nzchar(a$desc), info = info)
    if (a$name != 'cpus') expect_equal(a$default, eval(fmls[[a$name]])[1L], info = info)
    # Every choice is one, and nothing else is.
    if (a$name %in% c('type', 'prediction', 'vote')) {
      nm <- c(coda_lasso = 'coda', coda_lasso_pairwise = 'pairwise', diablo = 'diablo', elastic_net = 'elastic', random_forest = 'classes', splsda = 'splsda')[[kind]]
      given <- if (nm == 'coda') list(data = new_m) else if (nm == 'elastic') list(given = new_m['arm'])
      try_it <- function (v) quiet(do.call(predict, c(list(models[[nm]], if (nm == 'diablo') tabs else new_x), given, stats::setNames(list(v), a$name))))
      for (v in a$choices) expect_silent(try_it(v), info = paste(info, v))
      expect_error(try_it('none'), class = 'mieco_input_error', info = info)
    }
  }
}
expect_identical(mieco_check('predict', list(type = 'pr'), kind = models$classes), list(type = 'prob'))
expect_error(mieco_check('predict', list(type = 'link'), kind = models$classes), '`type` must be one of: class, prob')
expect_error(mieco_check('predict', list(vote = 'majority'), kind = 'splsda'), 'has no argument `vote` for a result of kind "splsda"')
expect_error(mieco_check('predict', list(), kind = 'pcoa'), '`model` is not a fitted model (it is of kind "pcoa")', fixed = TRUE)
expect_error(mieco_check('predict', list(), kind = c('random_forest', 'model', 'split')), 'is the result of a call with `split`')
expect_identical(mieco_check('predict', list(type = 'link')), list(type = 'link'))
expect_error(mieco_check('predict', list(nope = 1)), 'has no argument `nope` for any kind of result')


#------------------------------------------------------------------------------
# feature_volatility()'s settings of the forest: `...` names them, the command has them as
# flags, and the function takes these and no others.
#------------------------------------------------------------------------------
dots <- Find(function (p) p$name == '...', mieco_schema('feature_volatility')$params)
expect_identical(dots$via, 'random_forest')
said <- tryCatch(feature_volatility(old_x, states = 'age', data = old_m, nope = 1), error = conditionMessage)
said <- sub('^.*random_forest\\(\\): ', '', said)
expect_identical(dots$choices, regmatches(said, gregexpr('(?<=`)[a-z_]+(?=`)', said, perl = TRUE))[[1L]])
specs <- cli_specs('feature_volatility')
expect_true(all(dots$choices %in% names(specs)))
expect_false('class_weight' %in% names(specs))
expect_identical(specs$n_folds$default, 0L)
own <- specs[setdiff(dots$choices, 'n_folds')]
for (nm in names(own)) expect_identical(own[[nm]], schema_spec('random_forest', nm), info = nm)
quiet({
  a <- feature_volatility(old_x, subjects = rep(1:5, 4), states = 'age', data = old_m, n_trees = 5L, n_bootstraps = 9L, cpus = 1L)
  b <- feature_volatility(old_x, subjects = rep(1:5, 4), states = 'age', data = old_m, n_trees = 5L, n_bootstraps = 9L, cpus = 1L, n_folds = 0L)
})
expect_identical(a$features, b$features)
expect_identical(a$forest$predictions, b$forest$predictions)
expect_error(mieco_check('feature_volatility', list(subjects = 'arm', states = 'age', class_weight = 'balanced')), 'has no argument `class_weight`')
expect_error(mieco_check('feature_volatility', list(subjects = 'arm', states = 'age', max_depth = 0)), '`max_depth` must be at least 1')

setwd(old)

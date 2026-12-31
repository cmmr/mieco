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
expect_identical(runs('--model', 'coda.moxi', '--counts', 'new.tsv', '--given', 'study.moxi')$out, want)
expect_identical(cli_try('run', 'said.moxi')$out, runs('--model', 'classes.moxi', '--counts', 'new.tsv')$out)

#------------------------------------------------------------------------------
# The covariates' rows are the samples' by name, in R as on the command line, in any order and
# with others among them; by position only where one side has no names.
#------------------------------------------------------------------------------
turned <- meta[c(25:30, 3, 24:21), ]
bare   <- structure(new_m, row.names = seq_len(nrow(new_m)))
for (nm in c('coda', 'elastic')) for (arg in c('data', 'given')) {
  says <- function (x, d, ...) do.call(predict, c(list(models[[nm]], x), stats::setNames(list(d), arg), list(...)))
  info <- paste(nm, arg)
  want <- says(new_x, new_m)
  expect_true(length(unique(want)) > 1L, info = info)
  expect_identical(says(new_x, turned), want, info = info)
  expect_identical(says(t(new_x), turned, margin = 2L), want, info = info)
  expect_identical(says(new_x, bare), want, info = info)
  expect_identical(says(new_x, cbind(bare, .sample = rownames(new_m))[10:1, ]), want, info = info)
  expect_identical(says(new_x[10:1, ], new_m), rev(want), info = info)
  expect_identical(says(unname(new_x), new_m[10:1, ]), unname(says(new_x, bare[10:1, ])), info = info)   # (The order that they are in.)
  e <- tryCatch(says(new_x, turned[-1L, ]), error = identity)
  expect_inherits(e, 'mieco_match_error', info = info)
  expect_identical(list(conditionMessage(e), e$arg, e$samples), list(paste0("1 sample in `counts` has no row in `", arg, "`: 's25'"), arg, 's25'), info = info)
  expect_error(says(new_x, old_m), '10 samples in `counts` have no row in', info = info)
  expect_error(says(new_x, bare[1:3, ]), 'has 3 rows, but `counts` has 10 samples', info = info)
}


#------------------------------------------------------------------------------
# A covariate of another type than in the fit: which, what it is, and what it was.
#------------------------------------------------------------------------------
old_m$sick <- rep(c(TRUE, FALSE, FALSE, TRUE), 5L)
new_m$sick <- rep(c(FALSE, TRUE), 5L)
model <- quiet(coda_lasso(old_x, 'g', old_m, given = ~ age + arm + sick, n_folds = 3L, n_lambdas = 5L))
want  <- predict(model, new_x, new_m)
wrong <- function (..., of = model) {
  d <- new_m
  d[names(list(...))] <- list(...)
  e <- tryCatch(predict(of, new_x, d), error = identity)
  expect_inherits(e, 'mieco_input_error')
  expect_identical(e$arg, 'data')
  c(sub('^The covariates in `data` must have the types that they had in the fit: ', '', conditionMessage(e)), e$columns)
}
expect_identical(wrong(age = as.character(new_m$age)),     c("'age' is text, not numbers.", 'age'))
expect_identical(wrong(age = 'old'),                       c("'age' is text, not numbers.", 'age'))
expect_identical(wrong(age = factor(new_m$arm)),           c("'age' is categories, not numbers.", 'age'))
expect_identical(wrong(age = new_m$sick),                  c("'age' is true or false, not numbers.", 'age'))
expect_identical(wrong(arm = 1:10),                        c("'arm' is numbers, not categories ('u', 'v', 'w').", 'arm'))
expect_identical(wrong(arm = new_m$sick),                  c("'arm' is true or false, not categories ('u', 'v', 'w').", 'arm'))
expect_identical(wrong(sick = 'yes'),                      c("'sick' is text, not true or false.", 'sick'))
expect_identical(wrong(age = 'a', arm = 0.5, sick = 0),    c("'age' is text, not numbers; 'arm' is numbers, not categories ('u', 'v', 'w'); 'sick' is numbers, not true or false.", 'age', 'arm', 'sick'))
# What is no matter of types stays as it was: a new level, and text that says the same.
expect_identical(wrong(arm = 'x'), 'factor arm has new levels x')
expect_identical(predict(model, new_x, transform(new_m, arm = factor(arm), sick = as.character(sick))), want)
# In a function; and by its name, which is no word.
model <- quiet(coda_lasso(old_x, 'g', data.frame(old_m, `the arm` = old_m$arm, check.names = FALSE), given = ~ log(age + 9) + `the arm`, n_folds = 3L, n_lambdas = 5L))
expect_identical(wrong(age = 'a', `the arm` = new_m$arm, of = model), c("'age' is text, not numbers.", 'age'))
expect_identical(wrong(`the arm` = 1, of = model),                    c("'the arm' is numbers, not categories ('u', 'v', 'w').", 'the arm'))
# A sample without a value has no prediction, nor has any when none has one.
model <- models$coda
some  <- predict(model, new_x, transform(new_m, age = ifelse(seq_along(age) == 2L, NA, age)))
expect_identical(is.na(unname(some)), 1:10 == 2L)
expect_true(all(is.na(predict(model, new_x, transform(new_m, age = NA)))))
expect_identical(names(predict(model, new_x, transform(new_m, age = NA))), rownames(new_x))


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

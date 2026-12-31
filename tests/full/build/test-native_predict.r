# predict() of every kind of model, whose methods are calls of the core's `.predict`
# (native_predict(), R/native_call.r; plans/core_call.md, "Family B11, as built"),
# against what their R code gave: 24 models and 700 random calls of them, with
# their results, errors, warnings and messages (data-raw/expected/native_predict.r).

ref <- readRDS(file.path('..', 'expected', 'native_predict.rds'))
for (fn in c('random_forest', 'coda_lasso', 'coda_lasso_pairwise', 'elastic_net', 'splsda', 'diablo'))
  expect_true(any(grepl('native_predict', deparse(body(get(paste0('predict_mieco_', fn))))), fixed = TRUE), info = fn)

# What differs from then: base R's words for a `type` that is none, and for a missing
# value of a selected feature, are mieco's now; and too few rows of covariates, which are matched
# to the samples by name where both have names, are refused in the words of every other function.
reworded <- function (then, now) identical(then$error[[1L]], 'simpleError') && inherits(structure(1, class = now$error), 'mieco_input_error') &&
  (startsWith(then$message, "'arg' should be one of") && startsWith(now$message, '`type` must be one of') ||
   then$message == 'missing value where TRUE/FALSE needed' && now$message == '`counts` must not contain NA, NaN, or infinite values.') ||
  identical(then$message, '`data` (or `given`) must have one row per new sample.') && now$error[[1L]] == 'mieco_match_error' && grepl('^`data` has [0-9]+ rows?, but `counts` has ', now$message)
differ <- Filter(function (i) {
  case <- ref$cases[[i]]
  now  <- unclass(call_outcome(do.call(predict, c(list(ref$fits[[case$model]]), case$args), quote = TRUE)))
  !(if (NATIVE_LAST_BIT) isTRUE(all.equal(case$outcome, now, tolerance = 1e-13)) else identical(case$outcome, now)) && !reworded(case$outcome, now)
}, seq_along(ref$cases))
for (i in differ) cat('predict():', i, ref$cases[[i]]$model, '\n')
expect_identical(differ, integer(0))

# A model that something has damaged, or that is none: an error, and no crash.
X   <- matrix(rep(c(3, 0, 7, 1, 12, 5, 2), 24), 24, 7, dimnames = list(paste0('n', 1:24), paste0('f', 1:7)))
rf  <- ref$fits$rf_class
bad <- list(
  offsets = function (t) { t$offsets[2L] <- 1000L; t }, child = function (t) { t$left[1L] <- 10000L; t }, parent = function (t) { t$right[t$right > 0L] <- 0L; t },
  feature = function (t) { t$feature[1L] <- 99L; t }, short = function (t) { t$threshold <- t$threshold[-1L]; t }, value = function (t) { t$value <- t$value[1L, , drop = FALSE]; t }, none = function (t) list() )
for (nm in names(bad)) { x <- rf; x$forest$trees <- bad[[nm]](x$forest$trees); expect_error(suppressWarnings(predict(x, X)), 'must be a random_forest() result', fixed = TRUE, info = nm) }
sp <- ref$fits$splsda_1
for (nm in c('weights', 'loadings', 'y_loadings', 'center', 'groups', 'norm')) { x <- sp; attr(x, nm) <- NULL; expect_error(predict(x, X), 'must be an splsda() result', fixed = TRUE, info = nm) }
x <- sp; attr(x, 'weights') <- attr(x, 'weights')[-1L, ]; expect_error(predict(x, X), 'must be an splsda() result', fixed = TRUE)
x <- ref$fits$diablo_1; x$scores[[2L]] <- unclass(x$scores[[2L]])[, 1L, drop = FALSE]; expect_error(predict(x, list(b = X)), 'must be a diablo() result', fixed = TRUE)
expect_error(native_call('.predict', object = shannon(X), counts = X), 'This result is not a model')
expect_error(native_call('.predict', counts = X), 'This result is not a model')

# Any number of threads; and the user's own call in an error of base R's.
expect_identical(suppressWarnings(predict(rf, X, cpus = 2L)), suppressWarnings(predict(rf, X, cpus = 1L)))
expect_identical(suppressWarnings(predict(rf, X, 'prob')), suppressWarnings(predict(rf, counts = X, type = 'prob')))

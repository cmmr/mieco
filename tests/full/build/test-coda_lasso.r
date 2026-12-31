# (Build tier. The validation tier's tests/full/validation/test-coda_lasso.r has the rest.)

#test_that("coda_lasso", {

# Inputs and reference results, written by data-raw/expected/coda_lasso.r
# (zeroSum 2.0.7, coda4microbiome 0.2.4, glmnet).
ref <- readRDS(file.path('..', 'expected', 'coda_lasso.rds'))

# Largest absolute difference, relative to the reference's scale.
close_to <- function (a, b, tol) {
  a <- as.vector(a); b <- as.vector(b)
  length(a) == length(b) && max(abs(a - b)) <= tol * max(1, abs(b))
}

zs_args <- function (cs, cpus = 2L) {
  d  <- ref[[cs$data]]
  yy <- if (cs$family == 'binomial') d$yb else d$y
  args <- list(counts = d$x, y = yy, family = cs$family, l1_ratio = cs$alpha,
               standardize = cs$standardize, lambda = cs$lambda, folds = d$foldid,
               cpus = cpus)
  if (cs$given) { args$data <- d$z; args$given <- ~ age + sex }
  if (cs$pseudocount > 0) args$pseudocount <- cs$pseudocount
  args
}

# '1se': zeroSum's rule (the lambda no smaller than the best whose CV error
# is closest to the best plus its SD).
cs  <- ref$zs$gaussian
fit <- do.call(coda_lasso, c(zs_args(cs), list(select = '1se')))
expect_equal(which(attr(fit, 'path')$lambda == attr(fit, 'lambda')), cs$lambda_1se_index)
cs  <- ref$zs$gaussian_given
fit <- do.call(coda_lasso, c(zs_args(cs), list(select = '1se')))
expect_equal(which(attr(fit, 'path')$lambda == attr(fit, 'lambda')), cs$lambda_1se_index)

# zeroSum's default lambda path (n >= p: down to 1e-4).
fit <- coda_lasso(ref$small$x, ref$small$y, folds = ref$small$foldid, cpus = 2)
expect_equal(attr(fit, 'path')$lambda, ref$zs_path, tolerance = 1e-12)

# Without the constraint (elastic_net()'s solver), glmnet's lasso.
L   <- log(ref$small$x)
gn  <- ref$glmnet_nozs
out <- cl_zerosum(L, ref$small$y, NULL, ref$small$foldid, 5L, FALSE, 1, gn$lambda,
                            100L, NULL, FALSE, 'min', 1e-13, 1e5L, 2L, zero_sum = FALSE)
expect_true(close_to(out$coef_path, gn$coef[-1, ], 1e-5))
expect_true(close_to(out$intercept, gn$coef[1, ], 1e-5))


# --- coda4microbiome and glmnet ---------------------------------------------

for (nm in names(ref$c4m)) {
  cs <- ref$c4m[[nm]]
  if (cs$family == 'binomial') { x <- ref$c4m_bin$x; y <- factor(ref$c4m_bin$yb) }
  else                         { x <- ref$small$x;   y <- ref$small$y }
  fit  <- coda_lasso_pairwise(x, y, given = cs$covar, folds = cs$foldid, cpus = 2)
  path <- attr(fit, 'path')
  r    <- cs$result

  # glmnet's path (including where it stops early), CV curve and choice.
  expect_equal(path$lambda, cs$lambda, tolerance = 1e-12, info = nm)
  expect_true(close_to(path$cv_error, cs$cvm, 2e-2), info = nm)
  expect_true(close_to(path$cv_se, cs$cvsd, 2e-2), info = nm)
  expect_equal(attr(fit, 'lambda'), cs$lambda_1se, tolerance = 1e-12, info = nm)
  expect_equal(attr(fit, 'cv_measure'),
               if (cs$family == 'binomial') 'auc' else 'mse', info = nm)

  # The coefficients: glmnet at thresh = 1e-14, and at its default 1e-7.
  cp <- attr(fit, 'coef_path')
  expect_true(close_to(cp, cs$beta_tight, 1e-2), info = nm)
  expect_true(close_to(cp, cs$beta, 1e-2), info = nm)
  expect_true(max(abs(colSums(cp))) < 1e-12, info = nm)

  # coda_glmnet()'s summary: taxa, rescaled coefficients, predictions.
  b   <- fit$coefficient
  sel <- which(b != 0)
  expect_identical(sel, r$taxa.num, info = nm)
  expect_true(close_to(2 * b[sel] / sum(abs(b[sel])), r$`log-contrast coefficients`, 2e-3), info = nm)
  expect_true(close_to(attr(fit, 'fitted')$link, r$predictions, 1e-2), info = nm)
  perf <- attr(fit, 'performance')
  if (cs$family == 'binomial') {
    expect_equal(perf[['auc']],       r$`apparent AUC`, tolerance = 1e-6, info = nm)
    expect_equal(perf[['cv_auc']],    r$`mean cv-AUC`,  tolerance = 1e-6, info = nm)
    expect_equal(perf[['cv_auc_se']], r$`sd cv-AUC`,    tolerance = 1e-6, info = nm)
  }
  else {
    expect_equal(perf[['r_squared']], r$`apparent Rsq`, tolerance = 1e-3, info = nm)
    expect_equal(perf[['cv_mse']],    r$`mean cv-MSE`,  tolerance = 2e-2, info = nm)
    expect_equal(perf[['cv_mse_se']], r$`sd cv-MSE`,    tolerance = 2e-2, info = nm)
  }
}

# The covariates' offset model is coda4microbiome's lm() / glm().
cs  <- ref$c4m$gaussian_covar
fit <- coda_lasso_pairwise(ref$small$x, ref$small$y, given = cs$covar, folds = cs$foldid, cpus = 1)
expect_equal(unname(attr(fit, 'covariates')),
             unname(stats::coef(stats::lm(ref$small$y ~ age + sex, cs$covar))), tolerance = 1e-10)


# --- The two functions agree in one case -------------------------------------

# A pure lasso without standardization: pairwise at 2 lambda = constrained
# at lambda (the cheapest theta for a beta has |theta|_1 = |beta|_1 / 2).
# (zeroSum's tolerance is on the cost; the coefficients agree less closely.)
lcost <- function (f, l) {
  b <- f$coefficient
  mean((ref$small$y - attr(f, 'intercept') - log(ref$small$x) %*% b)^2) / 2 + l * sum(abs(b))
}
for (l in c(0.3, 0.1, 0.03)) {
  a <- coda_lasso(ref$small$x, ref$small$y, lambda = l, n_folds = 0, cpus = 1)
  b <- coda_lasso_pairwise(ref$small$x, ref$small$y, lambda = 2 * l, n_folds = 0, l1_ratio = 1,
                           standardize = FALSE, tol = 1e-14, cpus = 1)
  expect_true(abs(lcost(a, l) - lcost(b, l)) < 1e-7 * lcost(b, l), info = l)
  expect_true(close_to(b$coefficient, a$coefficient, 5e-3), info = l)
  expect_identical(b$selected, a$selected, info = l)
}


# --- Invariants --------------------------------------------------------------

x <- ref$small$x
y <- ref$small$y
yb <- factor(ifelse(ref$small$yb == 1, 'case', 'control'), c('control', 'case'))

# Scale invariance: counts or proportions, the same fit.
f1 <- coda_lasso(x, y, n_folds = 5, cpus = 1)
f2 <- coda_lasso(x / rowSums(x), y, n_folds = 5, cpus = 1)
expect_true(close_to(f1$coefficient, f2$coefficient, 1e-6))
expect_true(close_to(attr(f1, 'path')$lambda, attr(f2, 'path')$lambda, 1e-10))
expect_warning(f1 <- coda_lasso_pairwise(x, yb, n_folds = 5, cpus = 1), 'Fewer than 10 samples per fold')
f2 <- suppressWarnings(coda_lasso_pairwise(x * 1e3, yb, n_folds = 5, cpus = 1))
expect_true(close_to(f1$coefficient, f2$coefficient, 1e-6))
expect_true(all(abs(colSums(attr(f1, 'coef_path'))) < 1e-12))

# Sparse and dense input agree (and margin = 2).
xz <- x
xz[sample(length(xz), 200)] <- 0
slam_x <- structure(
  list(i = which(xz != 0, arr.ind = TRUE)[, 1], j = which(xz != 0, arr.ind = TRUE)[, 2],
       v = xz[xz != 0], nrow = nrow(xz), ncol = ncol(xz), dimnames = dimnames(xz)),
  class = 'simple_triplet_matrix' )
fd <- coda_lasso(xz, y, pseudocount = 0.5, n_folds = 5, cpus = 1)
expect_identical(no_mieco(coda_lasso(t(xz), y, margin = 2, pseudocount = 0.5, n_folds = 5, cpus = 1)), no_mieco(fd))
# Binomial folds are stratified by class.
fo <- attr(coda_lasso(x, yb, n_folds = 4, cpus = 1), 'folds')
expect_true(all(abs(table(fo, yb)[, 1] - 5) <= 1))


# --- Results -------------------------------------------------------------------

# (With these folds the lambda of the smallest error selects features.)
fit <- coda_lasso(x, yb, n_folds = 5, seed = 1, cpus = 1)
expect_identical(class(fit), c('mieco', 'data.frame'))
expect_identical(attr(fit, '.mieco')$kind, c('coda_lasso', 'model', 'features'))
expect_identical(attr(fit, '.mieco')$fn, 'coda_lasso')
expect_identical(attr(fit, '.mieco')$plots, c('signature', 'path', 'cv', 'pr'))
# The argument given, and what "auto" chose.
expect_identical(attr(fit, '.mieco')$history[[1]]$args[c('n_folds', 'family')], list(n_folds = 5, family = 'binomial'))
expect_identical(attr(coda_lasso_pairwise(x, yb, n_folds = 5, n_lambdas = 5, cpus = 1), '.mieco')$kind,
                 c('coda_lasso_pairwise', 'model', 'features'))
# predict() of a result that isn't a model.
expect_error(predict(bray(x), x), 'not a model')
expect_identical(names(fit), c('feature', 'coefficient', 'selected'))
expect_identical(fit$feature, colnames(x))
expect_identical(fit$selected, fit$coefficient != 0)
expect_identical(attr(fit, 'method'), 'coda_lasso')
expect_identical(attr(fit, 'family'), 'binomial')
expect_identical(attr(fit, 'select'), 'min')
expect_identical(attr(fit, 'y'), yb)
expect_identical(names(attr(fit, 'performance')),
                 c('auc', 'cv_auc', 'cv_auc_se', 'auprc', 'cv_auprc', 'cv_auprc_se'))
expect_identical(names(attr(fit, 'fitted')), c('sample', 'link', 'probability'))
expect_identical(attr(fit, 'fitted')$sample, rownames(x))
expect_identical(dim(attr(fit, 'coef_path')), c(ncol(x), nrow(attr(fit, 'path'))))

# predict() reproduces the fitted values, for both functions.
expect_equal(unname(predict(fit, x)), attr(fit, 'fitted')$link, tolerance = 1e-12)
expect_equal(unname(predict(fit, x, type = 'response')), attr(fit, 'fitted')$probability,
             tolerance = 1e-12)
expect_equal(unname(predict(fit, x[, rev(colnames(x))])), attr(fit, 'fitted')$link, tolerance = 1e-12)
expect_equal(unname(predict(fit, unname(x))), attr(fit, 'fitted')$link, tolerance = 1e-12)
fg <- coda_lasso_pairwise(x, y, data = ref$small$z, given = ~ age + sex, n_folds = 5, cpus = 1)
expect_equal(unname(predict(fg, x, data = ref$small$z)), attr(fg, 'fitted')$link, tolerance = 1e-12)
expect_true(all(c('numerator', 'denominator', 'coefficient') == names(attr(fg, 'pairs'))))
expect_true(all(attr(fg, 'pairs')$coefficient != 0))
expect_error(predict(fit, x[, 1:3]), 'lacks')

# print() and the family from y.
expect_stdout(print(fit), 'Compositional Lasso')
expect_stdout(print(fit, n = 1), 'and [0-9]+ more')
expect_stdout(print(elastic_net(x, y, n_folds = 5, cpus = 1)), 'Positive')
# predict() of a fit that adjusted for `given`: the new samples' covariates
# are needed, one row each.
expect_error(predict(fg, x), "supply the new samples' `data`", fixed = TRUE)
expect_error(predict(fg, x, data = ref$small$z[1:3, ]), "37 samples in `counts` have no row in `data`: ", fixed = TRUE, class = 'mieco_match_error')
gv <- ref$c4m$gaussian_covar$covar
fv <- coda_lasso_pairwise(x, y, given = gv, n_folds = 5, cpus = 1)
expect_error(predict(fv, x), 'supply the new samples\' `given` (or `data`)', fixed = TRUE)
expect_equal(unname(predict(fv, x, given = gv)), attr(fv, 'fitted')$link, tolerance = 1e-12)
# `data` without row names: rows in the samples' order.
z0 <- ref$small$z; rownames(z0) <- NULL
expect_equal(attr(coda_lasso_pairwise(x, y, data = z0, given = ~ age + sex, n_folds = 5, cpus = 1), 'fitted')$link,
             attr(fg, 'fitted')$link, tolerance = 1e-12)


# --- Edge cases and errors -----------------------------------------------------

expect_warning(fc <- coda_lasso(x, rep(2, 40), n_folds = 5, cpus = 1), 'constant')
expect_true(all(attr(fc, 'coef_path') == 0) && attr(fc, 'intercept') == 2)
expect_warning(fc <- coda_lasso_pairwise(x, rep(2, 40), n_folds = 5, cpus = 1), 'constant')
expect_true(all(fc$coefficient == 0))

# p = 2: the single log ratio.
f2 <- coda_lasso(x[, 1:2], y, n_folds = 5, cpus = 1)
expect_true(nrow(f2) == 2L && abs(sum(f2$coefficient)) < 1e-12)
f2 <- coda_lasso_pairwise(x[, 1:2], y, n_folds = 5, cpus = 1)
expect_true(nrow(f2) == 2L && abs(sum(f2$coefficient)) < 1e-12)

# A class smaller than n_folds.
y3 <- factor(c(rep('a', 36), rep('b', 4)))
expect_warning(coda_lasso(x, y3, n_folds = 5, cpus = 1), 'smallest class')
withCallingHandlers(coda_lasso(x, y3, cpus = 1), mieco_auto = function (x) {
  if (identical(x$arg, 'n_folds')) m <<- x
  invokeRestart('muffleMessage') })
expect_identical(m[c('fn', 'arg', 'value')], list(fn = 'coda_lasso', arg = 'n_folds', value = 4L))
expect_identical(conditionMessage(m), 'n_folds = 4: the smallest class has 4 samples.')
expect_message(fn_ <- suppressWarnings(coda_lasso(x[1:4, ], c(1.5, 2, 3, 5), cpus = 1)), 'n_folds = 4: there are 4 samples.')
expect_identical(sort(unique(attr(fn_, 'folds'))), 1:4)
expect_error(coda_lasso(x[1:4, ], c(1.5, 2, 3, 5), n_folds = 10, cpus = 1), 'larger than the number of samples')

expect_error(coda_lasso(x, factor(rep(c('a', 'b', 'c'), length.out = 40)), cpus = 1), 'three|3 classes')
expect_error(coda_lasso(x, y, folds = factor(rep(1:2, 20), levels = 1:3), cpus = 1), 'Every fold')
expect_error(coda_lasso(x, y, n_folds = 0, cpus = 1), 'cross-validation')
expect_error(coda_lasso(x, y, l1_ratio = 2, cpus = 1), 'l1_ratio')
expect_error(coda_lasso(x, y, n_folds = 41, cpus = 1), 'n_folds')
expect_error(coda_lasso(x, cpus = 1), '`y` is required')
expect_error(coda_lasso(x, y, family = 'binomial', cpus = 1), 'binomial')
expect_error(coda_lasso(x, yb, family = 'gaussian', cpus = 1), 'numeric')
expect_error(coda_lasso(x[, 1, drop = FALSE], y, cpus = 1), 'two features')
expect_error(coda_lasso(x, y, select = 'max', cpus = 1))
expect_error(coda_lasso_pairwise(x, cpus = 1), '`y` is required')
expect_error(coda_lasso(x[1:2, ], y[1:2], cpus = 1), 'at least three samples')
expect_error(coda_lasso(x, y, standardize = NA, cpus = 1), '`standardize` must be TRUE or FALSE')
expect_error(coda_lasso(x, y, tol = 0, cpus = 1), '`tol` must be a positive number')
expect_error(coda_lasso(x, y, lambda_min_ratio = 1, cpus = 1), '`lambda_min_ratio` must be a number between 0 and 1')
expect_error(coda_lasso(x, y, lambda = -1, cpus = 1), '`lambda` must be non-negative numbers')
expect_error(coda_lasso(x, y, max_iters = 0, cpus = 1), '`max_iters` must be a whole number of at least 1')
expect_error(coda_lasso(x, y, n_folds = 2.5, cpus = 1), '`n_folds` must be a whole number[.]')
expect_error(coda_lasso(x, 'out', data = list(out = y), cpus = 1), '`data` must be a data.frame')
expect_error(suppressWarnings(coda_lasso(x, c(y[1:2], rep(NA, 38)), cpus = 1)), 'at least three samples')
expect_warning(coda_lasso(x, y, folds = c(NA, rep(1:3, length.out = 39)), cpus = 1), class = 'mieco_na_dropped')
expect_error(coda_lasso(x, y, folds = rep(1, 40), cpus = 1), 'at least two folds')
expect_error(coda_lasso(x, factor(rep('a', 40)), cpus = 1), '`y` must have two classes')
expect_error(coda_lasso(x, rep(0, 40), family = 'binomial', cpus = 1), '`y` must have two classes')
expect_error(coda_lasso(x, replace(y, 1, Inf), cpus = 1), '`y` must be finite')
expect_error(coda_lasso(x, as.complex(y), cpus = 1), '`y` must be a vector')
# Folds that train on fewer than two samples, or on one class.
expect_error(coda_lasso(x[1:3, ], y[1:3], n_folds = 2, cpus = 1), 'at least two samples to train on')
expect_error(coda_lasso(x, yb, folds = ifelse(yb == 'case', 1, rep(2:3, 20)), cpus = 1),
             'training samples of fold 1 all have one class')
# n_folds = 1 means no cross-validation: then a single lambda.
f0 <- coda_lasso(x, y, lambda = 0.1, n_folds = 1, cpus = 1)
expect_identical(no_mieco(f0), no_mieco(coda_lasso(x, y, lambda = 0.1, n_folds = 0, cpus = 1)))
# Without cross-validation, no CV plot; with a single lambda, no path.
expect_identical(attr(f0, '.mieco')$plots, 'signature')
# A character y is binomial, its classes sorted.
fch <- coda_lasso(x, as.character(yb), n_folds = 5, n_lambdas = 5, cpus = 1)
expect_identical(levels(attr(fch, 'y')), c('case', 'control'))
# No dimnames: features F1, F2, ...
expect_identical(coda_lasso(unname(x), y, lambda = 0.1, n_folds = 0, cpus = 1)$feature,
                 sprintf('F%d', seq_len(ncol(x))))

# `given`, in every form, and its errors.
z <- ref$small$z
expect_error(coda_lasso(x, y, given = ~ age, cpus = 1), 'formula, but `data` is not given')
expect_error(coda_lasso(x, y, data = z, given = y ~ age, cpus = 1), 'one-sided formula')
expect_error(coda_lasso(x, y, given = 'age', cpus = 1), 'names columns, but `data` is not given')
expect_error(coda_lasso(x, y, data = z, given = c('age', 'bmi', 'ht'), cpus = 1), "names 'bmi', 'ht', not columns of `data`")
expect_error(coda_lasso(x, y, data = z, given = 'bmi', cpus = 1), "names 'bmi', not column of `data`")
expect_error(coda_lasso(x, y, given = list(1), cpus = 1), '`given` must be a formula, column names')
expect_error(coda_lasso(x, y, data = z, given = ~ 1, cpus = 1), '`given` has no covariates')
# (Results compared without given_model, whose terms keep their environment.)
nogm <- function (f) { attr(f, 'given_model') <- NULL; f }
fgm <- nogm(coda_lasso(x, y, given = as.matrix(z['age']), lambda = 0.1, n_folds = 0, cpus = 1))
expect_identical(no_mieco(fgm), no_mieco(nogm(coda_lasso(x, y, data = z, given = 'age', lambda = 0.1, n_folds = 0, cpus = 1))))
# Duplicated row names are ignored: rows are then matched by position.
zd <- z['age']; attr(zd, 'row.names') <- rep('s', 40)
expect_identical(nogm(coda_lasso(x, y, given = zd, lambda = 0.1, n_folds = 0, cpus = 1)), fgm)
zn <- z; zn$age[c(2, 7)] <- NA
expect_warning(fna <- coda_lasso(x, y, data = zn, given = 'age', lambda = 0.1, n_folds = 0, cpus = 1),
               class = 'mieco_na_dropped')
expect_identical(nrow(attr(fna, 'fitted')), 38L)

# A constant y without cross-validation; standardize on and off.
fc0 <- suppressWarnings(coda_lasso(x, rep(2, 40), lambda = 1, n_folds = 0, cpus = 1))
expect_identical(attr(fc0, 'path')$cv_error, NA_real_)
fs1 <- coda_lasso(x, y, standardize = TRUE, n_folds = 5, n_lambdas = 10, cpus = 1)
expect_true(abs(sum(fs1$coefficient)) < 1e-10)
fs2 <- coda_lasso_pairwise(x, y, standardize = FALSE, n_folds = 5, n_lambdas = 10, cpus = 1)
expect_true(abs(sum(fs2$coefficient)) < 1e-10)
# One lambda, cross-validated.
fl <- coda_lasso_pairwise(x, y, lambda = 0.05, n_folds = 4, cpus = 1)
expect_identical(nrow(attr(fl, 'path')), 1L)
expect_true(is.finite(attr(fl, 'path')$cv_error))
# max_iters reached: the path stops there, or fails at its first lambda.
expect_warning(coda_lasso_pairwise(x, y, max_iters = 3, n_folds = 4, n_lambdas = 10, cpus = 1),
               '`max_iters` was reached before convergence')
expect_error(suppressWarnings(coda_lasso_pairwise(x, y, lambda = 0.001, max_iters = 1, n_folds = 4, cpus = 1)),
             '`max_iters` was reached at the first `lambda`')

# Without the zero-sum constraint (the glmnet cross-check), lambda_max is
# glmnet's: max |g_j| / alpha.
L  <- log(x)
g  <- drop(crossprod(L, (y - mean(y)) / nrow(L)))
expect_equal(cl_zs_lambda_max(L, y, NULL, FALSE, 0.5, FALSE, FALSE), max(abs(g)) / 0.5, tolerance = 1e-12)

# predict(): samples in columns; its errors.
expect_equal(predict(fit, t(x), margin = 2), predict(fit, x), tolerance = 1e-12)
expect_error(predict(fit), '`counts` [(]the new samples[)] is required')
expect_error(predict(fit, unname(x[, -1])), 'no feature names and 29 features; the fit has 30')
fpc <- coda_lasso(x, y, lambda = 0.01, n_folds = 0, cpus = 1)
x0 <- x; x0[, fpc$feature[fpc$selected][1]] <- 0
expect_error(predict(fpc, x0), 'zeros in selected features')

# print() and plot() of a result that lost its method, and of a fit with
# nothing selected.
part <- fit; attr(part, 'method') <- NULL
expect_stdout(print(part), 'feature')
expect_error(plot(part), 'not a whole coda_lasso[(][)] result')
expect_stdout(print(coda_lasso(x, y, lambda = 100, n_folds = 0, cpus = 1)), 'Numerator .*: none')
zn <- data.frame(age = z$age)
zn$age[2] <- NA
expect_warning(coda_lasso(x, y, given = zn, lambda = 0.1, n_folds = 0, cpus = 1),
               'Left out 1 sample with NA in `given`')
z3 <- data.frame(a = z$age, b = 2 * z$age, c = 3 * z$age)
expect_warning(coda_lasso(x, y, given = z3, lambda = 0.1, n_folds = 0, cpus = 1),
               "covariates 'b', 'c': linear combinations of the others")
# The default lambda path: down to 0.01 when n < p; binomial with `given`;
# a ridge (l1_ratio = 0).
fw <- coda_lasso(x[1:20, ], y[1:20], n_folds = 4, cpus = 1)
expect_equal(min(attr(fw, 'path')$lambda) / max(attr(fw, 'path')$lambda), 0.01, tolerance = 1e-12)
fbg <- coda_lasso(x, yb, data = z, given = ~ age, n_folds = 4, n_lambdas = 5, cpus = 1)
expect_identical(names(attr(fbg, 'covariates')), 'age')
fr <- coda_lasso(x, y, l1_ratio = 0, n_folds = 4, n_lambdas = 5, cpus = 1)
expect_identical(nrow(attr(fr, 'path')), 5L)
# select = 'min' for the pairwise fit, by AUC and by MSE.
fpa <- coda_lasso_pairwise(x, yb, n_folds = 4, select = 'min', n_lambdas = 10, cpus = 1)
expect_identical(attr(fpa, 'cv_measure'), 'auc')
p <- attr(fpa, 'path')
expect_identical(attr(fpa, 'lambda'), p$lambda[which.max(p$cv_error)])
fpm <- coda_lasso_pairwise(x, y, n_folds = 4, select = 'min', n_lambdas = 10, cpus = 1)
p <- attr(fpm, 'path')
expect_identical(attr(fpm, 'lambda'), p$lambda[which.min(p$cv_error)])
# predict() from sparse counts; and a formula `given` needs `data`.
expect_equal(predict(fd, slam_x), predict(fd, xz), tolerance = 1e-12)
if (requireNamespace('Matrix', quietly = TRUE))
  expect_equal(predict(fd, Matrix::Matrix(xz, sparse = TRUE)), predict(fd, xz), tolerance = 1e-12)
ff <- coda_lasso(x, y, data = z, given = ~ age + sex, lambda = 0.1, n_folds = 0, cpus = 1)
expect_error(predict(ff, x), "supply the new samples' `data`[.]")


# --- Plots ---------------------------------------------------------------------

pdf(NULL)
mfrow <- par('mfrow')
fa <- coda_lasso(x, y, n_folds = 5, cpus = 1)
expect_identical(withVisible(plot(fa))$visible, FALSE)
expect_identical(plot(fa), fa)
expect_identical(plot(fit, n_features = 2), fit)
# Statistics in the subtitle, notes in the caption (grey): the texts the
# plot draws with text() or mtext(), sorted by colour.
heads <- function (x, ...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  grDevices::dev.control('enable')
  plot(x, ...)
  out <- list(sub = character(0), caption = character(0))
  for (cl in grDevices::recordPlot()[[1]]) {
    a  <- cl[[2]]
    nm <- a[[1]]$name
    if (!nm %in% c('C_text', 'C_mtext')) next
    lab <- if (nm == 'C_text') a[[3]] else a[[2]]
    col <- if (nm == 'C_text') a[[9]] else a[[10]]
    k   <- if (isTRUE(col %in% c('grey30', '#4D4D4D'))) 'caption' else 'sub'
    if (is.character(lab)) out[[k]] <- c(out[[k]], gsub('\n', ' ', lab))
  }
  out
}
# The signature's fit in the subtitle of its panel; what is left out in the
# caption of the bars.
h <- heads(fit, n_features = 1)
expect_true(any(grepl('^Apparent ', h$sub)))
n_sel <- sum(fit$coefficient != 0)
if (n_sel > 1) expect_true(sprintf('1 of %d selected features shown', n_sel) %in% h$caption)
expect_false(any(grepl('^Apparent ', h$caption)))
expect_identical(plot(fa, type = 'path'), fa)
expect_identical(plot(fit, type = 'cv'), fit)
expect_identical(plot(fa, type = 'cv'), fa)       # mse
expect_identical(plot(fpa, type = 'cv'), fpa)     # auc
fn <- coda_lasso(x, y, lambda = 100, n_folds = 0, cpus = 1)
expect_true(all(fn$coefficient == 0))
expect_identical(plot(fn), fn)
expect_error(plot_cv(fn), 'cannot draw')
expect_error(plot_path(fn), 'cannot draw')
expect_error(core_figure(fn, 'cv'), 'no cross-validation')
expect_error(core_figure(fn, 'path'), 'single lambda')
expect_error(plot(fa, n_features = 0), 'n_features')
expect_identical(par('mfrow'), mfrow)

# Other inputs, on the probes' data: sparse tables give the dense table's
# fit; a logical `y`, and 0/1 with family = 'binomial', are two classes.
local({
  fx <- local({ source('../schema_probes.r', local = TRUE); schema_fixtures() })
  f0 <- suppressMessages(coda_lasso(fx$counts, 'x', fx$meta, n_folds = 3, cpus = 1L))
  for (sp in list(slam::as.simple_triplet_matrix(fx$counts), Matrix::Matrix(fx$counts, sparse = TRUE)))
    expect_identical(no_mieco(suppressMessages(coda_lasso(sp, 'x', fx$meta, n_folds = 3, cpus = 1L))), no_mieco(f0))
  fl <- suppressMessages(coda_lasso(fx$counts, fx$meta$grp == 'a', n_folds = 3, cpus = 1L))
  expect_identical(attr(fl, 'family'), 'binomial')
  fb <- suppressMessages(coda_lasso(fx$counts, as.numeric(fx$meta$grp == 'a'), family = 'binomial', n_folds = 3, cpus = 1L))
  expect_identical(attr(fb, 'family'), 'binomial')
})


#------------------------------------------------------------------------------
# At the largest lambda nothing is selected: the largest gradient is at the
# threshold but for rounding, which used to give some features a coefficient
# of 1e-17 (and the constant fit an R^2 of rounding noise).
#------------------------------------------------------------------------------
for (s in c(1:8, 14)) {
  set.seed(s)
  y0 <- rnorm(20)
  x0 <- matrix(rpois(20 * 8, 6) + 1, 20)
  for (fn in list(coda_lasso_pairwise, elastic_net, coda_lasso)) {
    r0 <- suppressMessages(fn(x0, y0, n_folds = 3, n_lambdas = 5, lambda_min_ratio = 0.5, cpus = 1L))
    expect_identical(attr(r0, 'path')$n_selected[1], 0)
    if (!any(r0$selected)) expect_identical(attr(r0, 'performance')[['r_squared']], 0)
  }
}

#})

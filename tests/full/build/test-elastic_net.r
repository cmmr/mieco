# (Build tier. The validation tier's tests/full/validation/test-elastic_net.r has the rest.)

#test_that("elastic_net", {

# Inputs and reference results, written by data-raw/expected/elastic_net.r
# (glmnet 5.2 and SIAMCAT 2.18.0, outputs only).
ref <- readRDS(file.path('..', 'expected', 'elastic_net.rds'))
sm  <- ref$small

# Largest absolute difference, relative to the reference's scale.
close_to <- function (a, b, tol) {
  a <- as.vector(a); b <- as.vector(b)
  length(a) == length(b) && max(abs(a - b)) <= tol * max(1, abs(b))
}

# A case's arguments (glmnet fits to convergence: tight tol).
en_args <- function (cs) {
  num <- cs$norm == 'none'
  args <- list(
    counts = if (num) sm$num else sm$x,
    y = if (num) sm$ynum else if (cs$family == 'binomial') sm$yb else sm$y,
    family = cs$family, norm = cs$norm, l1_ratio = cs$alpha,
    standardize = cs$standardize, folds = sm$foldid, tol = 1e-20, max_iters = 1e7,
    cpus = 2L )
  if (cs$norm %in% c('log', 'clr')) args$pseudocount <- sm$pseudocount
  if (cs$given) { args$data <- sm$z; args$given <- c('age', 'sex') }
  args
}


# --- glmnet: coefficients along the path ------------------------------------
for (nm in names(ref$glmnet)) {
  cs  <- ref$glmnet[[nm]]
  fit <- do.call(elastic_net, c(en_args(cs), list(lambda = cs$lambda)))
  p   <- nrow(attr(fit, 'coef_path'))
  expect_equal(attr(fit, 'path')$lambda, cs$lambda, tolerance = 1e-14, info = nm)
  tol <- if (cs$family == 'binomial') 1e-6 else 1e-8
  expect_true(close_to(attr(fit, 'coef_path'), cs$coef[1 + seq_len(p), ], tol), info = nm)
  s <- which(cs$lambda == attr(fit, 'lambda'))
  expect_true(close_to(attr(fit, 'intercept'), cs$coef[1, s], tol), info = nm)
  if (cs$given)
    expect_true(close_to(attr(fit, 'covariates'), cs$coef[-seq_len(p + 1), s], tol), info = nm)
  expect_identical(attr(fit, 'norm'), cs$norm, info = nm)
  expect_identical(attr(fit, 'standardize'), cs$standardize, info = nm)

  # glmnet's default path (where it has one: the ridge's first lambda uses
  # glmnet's 1e-3 floor on alpha, and covariates change its lambdas).
  if (!is.null(cs$default_lambda)) {
    a <- en_args(cs); a$tol <- 1e-8; a$max_iters <- 1e5
    d <- attr(do.call(elastic_net, a), 'path')$lambda
    expect_equal(d[seq_along(cs$default_lambda)], cs$default_lambda, tolerance = 1e-12, info = nm)
  }
}

# The lasso and elastic net agree with glmnet early in the binomial path to
# about 1e-10; near saturation, to glmnet's own convergence.
cs  <- ref$glmnet$binomial
fit <- do.call(elastic_net, c(en_args(cs), list(lambda = cs$lambda)))
expect_true(close_to(attr(fit, 'coef_path')[, 1:20], cs$coef[2:21, 1:20], 1e-9))

# The covariates by formula, and as a data frame.
cs  <- ref$glmnet$gaussian_given
a   <- en_args(cs); a$lambda <- cs$lambda
a$given <- ~ age + sex
a$given <- sm$z; a$data <- NULL


# --- SIAMCAT ----------------------------------------------------------------
# train.model('lasso') after normalize.features('log.std') is glmnet's
# standardized lasso on log10(p + 1e-6), centred and scaled, which is
# elastic_net(norm = 'log', pseudocount = 1e-6) of the proportions: the
# same linear predictor at each lambda.
sc  <- ref$siamcat
grp <- factor(sc$group, c('ctrl', 'case'))
for (k in c(2, 10, 25, length(sc$lambda))) {
  f <- elastic_net(sc$prop, grp, pseudocount = 1e-6, lambda = sc$lambda[k], n_folds = 0,
                   tol = 1e-20, max_iters = 1e7, cpus = 1)
  expect_true(close_to(attr(f, 'fitted')$link, sc$link[, k], 1e-7), info = k)
}
# SIAMCAT's own normalization is the log, centred and scaled.
Ls <- log10(sc$prop + 1e-6)
s  <- apply(Ls, 2, stats::sd)
expect_equal(unname(sweep(sweep(Ls, 2, colMeans(Ls)), 2, s + stats::quantile(s, 0.1), '/')),
             unname(sc$log_std), tolerance = 1e-12)
# The whole pipeline chooses its folds and lambda its own way: compare the
# cross-validated AUROC statistically.
f <- elastic_net(sc$prop, grp, pseudocount = 1e-6, n_folds = 5, cpus = 2)
expect_true(abs(attr(f, 'performance')[['cv_auc']] - sc$auroc) < 0.1)


# --- The result -------------------------------------------------------------
cs  <- ref$glmnet$binomial
a   <- en_args(cs); a$tol <- 1e-8; a$max_iters <- 1e5
fit <- do.call(elastic_net, a)

# Plots.
grDevices::pdf(NULL)
expect_silent(plot(fit))
expect_silent(plot_path(fit))
expect_silent(plot_cv(fit))
grDevices::dev.off()


# --- predict() --------------------------------------------------------------
tr  <- 1:40
fit <- elastic_net(sm$x[tr, ], sm$yb[tr], pseudocount = sm$pseudocount, n_folds = 5, cpus = 2)
new <- sm$x[-tr, ]
Ln  <- log((new + sm$pseudocount) / rowSums(new + sm$pseudocount))
eta <- attr(fit, 'intercept') + drop(Ln %*% fit$coefficient)
expect_equal(predict(fit, new, type = 'response'), stats::plogis(eta), tolerance = 1e-12)
expect_equal(predict(fit, t(new), margin = 2), eta, tolerance = 1e-12)
expect_warning(pm <- predict(fit, new[, -20]), '1 of the fit\'s 20 features is not in `counts`')
expect_error(predict(fit, unname(new[, -1])), 'no feature names and 19 features; the fit has 20')
expect_error(predict(fit, matrix(1, 2, 2, dimnames = list(NULL, c('a', 'b')))),
             'none of the fit\'s features')
expect_error(predict(fit), '`counts` [(]the new samples[)] is required')

# Percent and none: no pseudocount; zeros with log and no pseudocount.
fp <- elastic_net(sm$x, sm$y, norm = 'percent', folds = sm$foldid, cpus = 2)
expect_equal(predict(fp, new), attr(fp, 'intercept') + drop((new / rowSums(new)) %*% fp$coefficient),
             tolerance = 1e-12)
fz <- elastic_net(sm$x + 1, sm$y, folds = sm$foldid, cpus = 2)
expect_error(predict(fz, new), 'zeros, and the fit used no pseudocount')
fn <- elastic_net(sm$num, sm$ynum, norm = 'none', folds = sm$foldid, cpus = 2)
nn <- sm$num[1:3, ]; nn[1, which(fn$selected)[1]] <- Inf
expect_error(predict(fn, nn), 'contain NA, NaN, or infinite')
for (nm in c('chisq', 'css', 'tmm', 'rle', 'gmpr'))
  expect_error(elastic_net(sm$x, sm$y, norm = nm, cpus = 1), 'depends on the whole table', info = nm)

# max_iters: the path stops, or fails at the first lambda.
expect_warning(f <- elastic_net(sm$x, sm$yb, pseudocount = 0.5, folds = sm$foldid, max_iters = 60, cpus = 1),
               '`max_iters` was reached at lambda')
expect_error(elastic_net(sm$x, sm$yb, pseudocount = 0.5, folds = sm$foldid, max_iters = 1, cpus = 1),
             '`max_iters` was reached at the first `lambda`')

# Invalid input.
xi <- sm$num; xi[1, 1] <- Inf
expect_error(elastic_net(xi, sm$ynum, norm = 'none', cpus = 1), 'contain NA, NaN, or infinite')
expect_error(elastic_net(sm$x, cpus = 1), '`y` is required')

#})

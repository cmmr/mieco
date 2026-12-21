# (Validation tier. The build tier's tests/full/build/test-elastic_net.r has the rest.)

#test_that("elastic_net", {

# Inputs and reference results, written by data-raw/expected/elastic_net.r
# (glmnet 5.2 and SIAMCAT 2.18.0, outputs only).
ref <- readRDS(file.path('..', 'expected', 'elastic_net.rds'))
sm  <- ref$small

max_cpus <- 4L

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

# The covariates by formula, and as a data frame.
cs  <- ref$glmnet$gaussian_given
a   <- en_args(cs); a$lambda <- cs$lambda
f1  <- do.call(elastic_net, a)
a$given <- ~ age + sex
expect_identical(do.call(elastic_net, a)$coefficient, f1$coefficient)
a$given <- sm$z; a$data <- NULL
expect_identical(do.call(elastic_net, a)$coefficient, f1$coefficient)


# --- The result -------------------------------------------------------------
cs  <- ref$glmnet$binomial
a   <- en_args(cs); a$tol <- 1e-8; a$max_iters <- 1e5
fit <- do.call(elastic_net, a)
expect_true(is_mieco(fit, 'elastic_net') && is_mieco(fit, 'model') && is_mieco(fit, 'features'))
expect_identical(attr(fit, 'method'), 'elastic_net')
expect_identical(names(fit), c('feature', 'coefficient', 'selected'))
expect_identical(fit$feature, colnames(sm$x))
expect_identical(attr(fit, 'cv_measure'), 'deviance')
expect_identical(levels(attr(fit, 'y')), c('case', 'ctrl'))
expect_identical(attr(fit, 'pseudocount'), sm$pseudocount)
out <- capture.output(print(fit))
expect_true(any(grepl('^Elastic Net, binomial y', out)))
expect_true(any(grepl('^Positive', out)) && any(grepl('^Negative', out)))
expect_false(any(grepl('Numerator', out)))

# Plots.
grDevices::pdf(NULL)
expect_silent(plot(fit))
expect_silent(plot_path(fit))
expect_silent(plot_cv(fit))
grDevices::dev.off()

# The same for any number of threads, and on every run.
for (fam in c('gaussian', 'binomial')) {
  a <- en_args(ref$glmnet[[fam]]); a$tol <- 1e-8; a$max_iters <- 1e5; a$folds <- NULL
  a$cpus <- 1L
  f1 <- do.call(elastic_net, a)
  for (cpus in c(1L, 2L, max_cpus)) {
    a$cpus <- cpus
    expect_identical(do.call(elastic_net, a), f1, info = paste(fam, cpus))
  }
}

#})

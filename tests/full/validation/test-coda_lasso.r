# (Validation tier. The build tier's tests/full/build/test-coda_lasso.r has the rest.)

#test_that("coda_lasso", {

# Inputs and reference results, written by data-raw/expected/coda_lasso.r
# (zeroSum 2.0.7, coda4microbiome 0.2.4, glmnet).
ref <- readRDS(file.path('..', 'expected', 'coda_lasso.rds'))

max_cpus <- 4L

# Largest absolute difference, relative to the reference's scale.
close_to <- function (a, b, tol) {
  a <- as.vector(a); b <- as.vector(b)
  length(a) == length(b) && max(abs(a - b)) <= tol * max(1, abs(b))
}

# zeroSum's cost at (b0, beta): -loglik / n + the elastic net, with the
# ridge term over sd(y) (gaussian) and penalty weights v.
zs_cost <- function (X, y, b0, b, lambda, alpha, family, v = rep(1, length(b))) {
  eta <- drop(b0 + X %*% b)
  if (family == 'gaussian') {
    sdy <- sqrt(mean((y - mean(y))^2))
    mean((y - eta)^2) / 2 + lambda * ((1 - alpha) / (2 * sdy) * sum((v * b)^2) + alpha * sum(v * abs(b)))
  }
  else
    -mean(y * eta - log1p(exp(eta))) + lambda * ((1 - alpha) / 2 * sum((v * b)^2) + alpha * sum(v * abs(b)))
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


# --- zeroSum: coefficients, costs, CV errors and the chosen lambda -----------

for (nm in names(ref$zs)) {
  cs  <- ref$zs[[nm]]
  fit <- do.call(coda_lasso, zs_args(cs))
  d   <- ref[[cs$data]]
  p   <- ncol(d$x)
  cp  <- attr(fit, 'coef_path')
  path <- attr(fit, 'path')
  zb  <- cs$coef[2:(p + 1), , drop = FALSE]

  # The coefficients agree to zeroSum's convergence (precision 1e-8 on the
  # cost): the solution is flat in some directions.
  expect_true(close_to(cp, zb, if (cs$family == 'binomial') 5e-3 else 2e-3), info = nm)
  expect_true(max(abs(colSums(cp))) < 1e-10, info = nm)
  expect_equal(path$lambda, cs$lambda, tolerance = 1e-14, info = nm)
  expect_true(close_to(path$cv_error, cs$cv[, 3], 5e-3), info = nm)
  expect_true(close_to(path$cv_se, cs$cv[, 4], 5e-3), info = nm)
  if (nm != 'big') expect_equal(path$n_selected, colSums(zb != 0), info = nm)
  expect_equal(which(path$lambda == attr(fit, 'lambda')), cs$lambda_min_index, info = nm)

  # Both reach the same cost, to far tighter than the coefficients agree.
  if (!cs$given) {
    X  <- log(d$x + cs$pseudocount)
    yy <- if (cs$family == 'binomial') d$yb else d$y
    v  <- if (cs$standardize) sqrt(colMeans(sweep(X, 2, colMeans(X))^2)) else rep(1, p)
    for (l in unique(c(1L, cs$lambda_min_index, length(cs$lambda)))) {
      f1 <- do.call(coda_lasso, utils::modifyList(zs_args(cs), list(lambda = cs$lambda[l], folds = NULL, n_folds = 0)))
      ce <- zs_cost(X, yy, attr(f1, 'intercept'), f1$coefficient, cs$lambda[l], cs$alpha, cs$family, v)
      cz <- zs_cost(X, yy, cs$coef[1, l], zb[, l], cs$lambda[l], cs$alpha, cs$family, v)
      expect_true(abs(ce - cz) < 1e-6 * abs(cz), info = paste(nm, l))
    }
  }
}

# The covariates' coefficients (unpenalized, outside the constraint).
for (nm in c('gaussian_given', 'binomial_given')) {
  cs  <- ref$zs[[nm]]
  fit <- do.call(coda_lasso, zs_args(cs))
  s   <- cs$lambda_min_index
  expect_true(close_to(attr(fit, 'covariates'), cs$coef[32:33, s], 5e-3), info = nm)
  expect_equal(names(attr(fit, 'covariates')), c('age', 'sexm'), info = nm)
  expect_true(close_to(attr(fit, 'intercept'), cs$coef[1, s], 5e-3), info = nm)
}

# Without the constraint (elastic_net()'s solver), glmnet's lasso.
L   <- log(ref$small$x)
gn  <- ref$glmnet_nozs
out <- mieco:::cl_zerosum(L, ref$small$y, NULL, ref$small$foldid, 5L, FALSE, 1, gn$lambda,
                            100L, NULL, FALSE, 'min', 1e-13, 1e5L, 2L, zero_sum = FALSE)


# --- Invariants --------------------------------------------------------------

x <- ref$small$x
y <- ref$small$y
yb <- factor(ifelse(ref$small$yb == 1, 'case', 'control'), c('control', 'case'))

# Identical for any number of threads.
for (fn in list(coda_lasso, coda_lasso_pairwise)) {
  r1 <- suppressWarnings(fn(x, yb, n_folds = 5, cpus = 1))
  for (cpus in 2:max_cpus) expect_identical(suppressWarnings(fn(x, yb, n_folds = 5, cpus = cpus)), r1)
  r1 <- fn(x, y, n_folds = 5, l1_ratio = 0.5, cpus = 1)
  for (cpus in 2:max_cpus) expect_identical(fn(x, y, n_folds = 5, l1_ratio = 0.5, cpus = cpus), r1)
}

# Sparse and dense input agree (and margin = 2).
xz <- x
xz[sample(length(xz), 200)] <- 0
slam_x <- structure(
  list(i = which(xz != 0, arr.ind = TRUE)[, 1], j = which(xz != 0, arr.ind = TRUE)[, 2],
       v = xz[xz != 0], nrow = nrow(xz), ncol = ncol(xz), dimnames = dimnames(xz)),
  class = 'simple_triplet_matrix' )
fd <- coda_lasso(xz, y, pseudocount = 0.5, n_folds = 5, cpus = 1)
expect_identical(coda_lasso(slam_x, y, pseudocount = 0.5, n_folds = 5, cpus = 1), fd)
if (requireNamespace('Matrix', quietly = TRUE)) {
  mx <- Matrix::Matrix(xz, sparse = TRUE)
  expect_identical(coda_lasso_pairwise(mx, y, pseudocount = 0.5, n_folds = 5, cpus = 1),
                   coda_lasso_pairwise(xz, y, pseudocount = 0.5, n_folds = 5, cpus = 1))
}
expect_message(coda_lasso(xz, y, n_folds = 5, cpus = 1), 'pseudocount = ', class = 'mieco_auto')

# The same seed, the same folds; another seed, other folds.
expect_identical(attr(coda_lasso(x, yb, cpus = 1), 'folds'), attr(coda_lasso(x, yb, cpus = 1), 'folds'))
expect_false(identical(attr(coda_lasso(x, yb, seed = 1, cpus = 1), 'folds'),
                       attr(coda_lasso(x, yb, cpus = 1), 'folds')))


# --- Results -------------------------------------------------------------------

fit <- coda_lasso(x, yb, n_folds = 5, cpus = 1)
expect_identical(attr(fit, 'fitted')$sample, rownames(x))
fg <- coda_lasso(x, y, data = ref$small$z, given = c('age', 'sex'), n_folds = 5, cpus = 1)
expect_equal(unname(predict(fg, x, data = ref$small$z)), attr(fg, 'fitted')$link, tolerance = 1e-12)
fg <- coda_lasso(x, y, given = ref$small$z, n_folds = 5, cpus = 1)
expect_equal(unname(predict(fg, x, given = ref$small$z)), attr(fg, 'fitted')$link, tolerance = 1e-12)
expect_error(predict(fg, x), '`given`')

# `y` as a column of `data`, NA in y left out.
md <- data.frame(row.names = rownames(x), out = y)
md$out[3] <- NA
expect_warning(f1 <- coda_lasso(x, 'out', md, n_folds = 5, cpus = 1), class = 'mieco_na_dropped')
expect_identical(nrow(attr(f1, 'fitted')), 39L)
expect_false(rownames(x)[3] %in% attr(f1, 'fitted')$sample)
expect_stdout(print(fg), 'Numerator')
expect_identical(attr(coda_lasso(x, y > median(y), n_folds = 5, cpus = 1), 'family'), 'binomial')
expect_identical(attr(coda_lasso(x, ref$small$yb, family = 'binomial', n_folds = 5, cpus = 1), 'family'),
                 'binomial')

# A class smaller than n_folds.
y3 <- factor(c(rep('a', 36), rep('b', 4)))
for (f in list(coda_lasso, coda_lasso_pairwise, elastic_net)) {
  expect_message(fn_ <- suppressWarnings(f(x, y3, cpus = 1)), 'n_folds = 4', class = 'mieco_auto')
  expect_identical(attr(fn_, 'folds'), attr(suppressWarnings(f(x, y3, n_folds = 4, cpus = 1)), 'folds'))
}
expect_message(fn_ <- suppressWarnings(coda_lasso(x, y, cpus = 1)), '^n_folds = 10[.]$', class = 'mieco_auto')
expect_identical(sort(unique(attr(fn_, 'folds'))), 1:10)

# Collinear covariates are dropped.
z2 <- data.frame(row.names = rownames(x), a = ref$small$z$age, b = 2 * ref$small$z$age)
expect_warning(fz <- coda_lasso(x, y, given = z2, n_folds = 5, cpus = 1), 'linear combination')
expect_identical(names(attr(fz, 'covariates')), 'a')

# `given`, in every form, and its errors.
z <- ref$small$z
expect_error(predict(fg, x, given = z[1:3, ]), 'one row per new sample')

# `data` and `given` without row names (matched by position); one sample
# with NA in `given`; two collinear covariates dropped.
fp <- coda_lasso(x, 'out', data.frame(out = unname(y)), lambda = 0.1, n_folds = 0, cpus = 1)
expect_identical(attr(fp, 'fitted')$sample, rownames(x))


# --- Plots ---------------------------------------------------------------------

pdf(NULL)
seed <- if (exists('.Random.seed', globalenv())) get('.Random.seed', globalenv()) else NULL
mfrow <- par('mfrow')
fa <- coda_lasso(x, y, n_folds = 5, cpus = 1)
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
    k   <- if (identical(col, 'grey30')) 'caption' else 'sub'
    if (is.character(lab)) out[[k]] <- c(out[[k]], gsub('\n', ' ', lab))
  }
  out
}
expect_identical(plot(fg), fg)
fn <- coda_lasso(x, y, lambda = 100, n_folds = 0, cpus = 1)
expect_identical(plot(fn), fn)
expect_error(plot_cv(fn), 'cannot draw')
expect_error(plot_path(fn), 'cannot draw')
expect_error(plot_mieco_coda_lasso(fn, type = 'cv'), 'no cross-validation')
expect_error(plot_mieco_coda_lasso(fn, type = 'path'), 'single lambda')
expect_error(plot(fa, n_features = 0), 'n_features')
expect_identical(par('mfrow'), mfrow)
expect_identical(if (exists('.Random.seed', globalenv())) get('.Random.seed', globalenv()) else NULL, seed)

#})

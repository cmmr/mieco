# Writes tests/full/expected/elastic_net.rds: inputs and reference results
# for test-elastic_net.r, so that the tests need no reference package.
#
# Run from the package root, with the references installed:
#
#     R_LIBS=<lib> Rscript data-raw/expected/elastic_net.r
#
# References (outputs only; both are GPL):
#   * glmnet 5.2: glmnet() on the same normalized tables, with thresh =
#     1e-22, along given lambda paths; and its default lambda path.
#   * SIAMCAT 2.18.0: normalize.features(norm.method = 'log.std') and, on its
#     normalized table, glmnet()'s lasso as train.model(method = 'lasso')
#     fits it (cv.glmnet() with standardize = TRUE); and the whole pipeline's
#     cross-validated AUROC.
#
# Fields of the .rds:
#
#   small   list(x (50 x 20 counts, with zeros, S01..S50 x T01..T20), y
#           (gaussian), yb ('ctrl' / 'case'), z (data frame: age, sex),
#           foldid (1..5), pseudocount (0.5), num (50 x 12 numeric table, with
#           negative values))
#   glmnet  named list of cases: list(norm, family, alpha, standardize, given,
#           lambda (mieco's scale), coef ((p+1) x L, intercept first),
#           default_lambda (glmnet's default path; NULL with `given`))
#   siamcat list(prop (60 x 25 proportions, rows summing to 1), group,
#           log_std (SIAMCAT's normalized table, samples x features), lambda,
#           link (60 x L: the linear predictor of glmnet's fit on log_std),
#           auroc (the pipeline's mean cross-validated AUROC), auroc_sd)

suppressPackageStartupMessages({
  library(glmnet)
  library(SIAMCAT)
})
stopifnot(packageVersion('glmnet') == '5.2', packageVersion('SIAMCAT') == '2.18.0')

ctl <- list(thresh = 1e-22, maxit = 1e9)


# --- Inputs -----------------------------------------------------------------

set.seed(20261208)
n <- 50; p <- 20
mu <- rep(exp(rnorm(p, 3, 1)), each = n)
x  <- matrix(rnbinom(n * p, mu = mu, size = 2), n, p)
dimnames(x) <- list(sprintf('S%02d', 1:n), sprintf('T%02d', 1:p))
pc <- 0.5
Llog <- log((x + pc) / rowSums(x + pc))
y  <- 1.2 * Llog[, 'T03'] - 0.8 * Llog[, 'T08'] + 0.5 * Llog[, 'T15'] + rnorm(n, sd = 0.6)
yb <- ifelse(Llog[, 'T03'] - Llog[, 'T08'] + rnorm(n, sd = 1.2) > stats::median(Llog[, 'T03'] - Llog[, 'T08']),
             'case', 'ctrl')
z  <- data.frame(age = round(rnorm(n, 50, 10)), sex = sample(c('f', 'm'), n, TRUE),
                 row.names = rownames(x))
foldid <- sample(rep(1:5, length.out = n))
num <- matrix(rnorm(n * 12), n, 12, dimnames = list(rownames(x), sprintf('V%02d', 1:12)))
ynum <- num[, 1] - 0.5 * num[, 2] + rnorm(n, sd = 0.5)
stopifnot(all(tapply(yb, foldid, function (v) length(unique(v))) == 2))
small <- list(x = x, y = y, yb = yb, z = z, foldid = foldid, pseudocount = pc,
              num = num, ynum = ynum)


# The normalized tables, as mieco's normalize() defines them.
normed <- function (norm) switch(norm,
  log     = Llog,
  clr     = log(x + pc) - rowMeans(log(x + pc)),
  percent = x / rowSums(x),
  none    = num )


# --- glmnet -----------------------------------------------------------------

gn_case <- function (norm, family, alpha, std, given = FALSE) {
  X  <- normed(norm)
  yy <- if (norm == 'none') ynum else if (family == 'binomial') factor(yb, c('case', 'ctrl')) else y
  pf <- rep(1, ncol(X))
  if (given) {
    Z  <- stats::model.matrix(~ age + sex, z)[, -1]
    X  <- cbind(X, Z)
    pf <- c(pf, rep(0, ncol(Z)))
  }
  # glmnet's default path (without covariates: glmnet rescales the penalty
  # factors to sum to the number of columns, which changes its lambdas).
  d <- glmnet(X, yy, family = family, alpha = alpha, standardize = std,
              penalty.factor = pf)
  lam <- d$lambda
  if (length(lam) > 40) lam <- lam[seq(1, length(lam), length.out = 40)]
  # mieco's lambda for the same fit (see ?elastic_net, glmnet's rescaling).
  scale <- ncol(X) / sum(pf)
  f <- glmnet(X, yy, family = family, alpha = alpha, standardize = std,
              penalty.factor = pf, lambda = lam, control = ctl)
  list(norm = norm, family = family, alpha = alpha, standardize = std, given = given,
       lambda = lam * scale, coef = rbind(f$a0, as.matrix(f$beta)),
       default_lambda = if (given) NULL else d$lambda)
}

cases <- list(
  gaussian         = gn_case('log',     'gaussian', 1,   TRUE),
  gaussian_enet    = gn_case('clr',     'gaussian', 0.5, FALSE),
  gaussian_ridge   = gn_case('log',     'gaussian', 0,   TRUE),
  gaussian_percent = gn_case('percent', 'gaussian', 0.8, TRUE),
  gaussian_none    = gn_case('none',    'gaussian', 0.3, TRUE),
  binomial         = gn_case('log',     'binomial', 1,   TRUE),
  binomial_enet    = gn_case('clr',     'binomial', 0.5, TRUE),
  binomial_raw     = gn_case('log',     'binomial', 1,   FALSE),
  gaussian_given   = gn_case('log',     'gaussian', 1,   TRUE, given = TRUE),
  binomial_given   = gn_case('log',     'binomial', 0.7, TRUE, given = TRUE) )
# The ridge's default path starts where glmnet's 1e-3 floor on alpha puts
# it; mieco's floor is zeroSum's 0.01.
cases$gaussian_ridge$default_lambda <- NULL


# --- SIAMCAT ----------------------------------------------------------------

set.seed(20261209)
ns <- 60; ps <- 25
grp  <- rep(c('ctrl', 'case'), each = ns / 2)
cnt  <- matrix(rnbinom(ns * ps, mu = rep(exp(rnorm(ps, 4, 1.5)), each = ns), size = 1), ns, ps)
cnt[grp == 'case', 1:3] <- cnt[grp == 'case', 1:3] * 4
dimnames(cnt) <- list(sprintf('P%02d', 1:ns), sprintf('F%02d', 1:ps))
prop <- cnt / rowSums(cnt)

meta <- data.frame(group = grp, row.names = rownames(prop))
sc <- siamcat(feat = t(prop), meta = meta,
              label = create.label(meta = meta, label = 'group', case = 'case', verbose = 0),
              verbose = 0)
sc <- normalize.features(sc, norm.method = 'log.std', feature.type = 'original',
                         norm.param = list(log.n0 = 1e-6, sd.min.q = 0.1), verbose = 0)
log_std <- t(get.norm_feat.matrix(sc))[rownames(prop), colnames(prop)]

# The lasso as train.model() fits it, on the whole table.
yy  <- factor(grp, c('ctrl', 'case'))
fl  <- glmnet(log_std, yy, family = 'binomial', alpha = 1)
lam <- fl$lambda[seq(1, min(40, length(fl$lambda)))]
f   <- glmnet(log_std, yy, family = 'binomial', alpha = 1, lambda = lam, control = ctl)
link <- unname(as.matrix(predict(f, log_std, type = 'link')))

# The whole pipeline: its cross-validated AUROC (its folds and lambda rule
# are its own, so the test compares statistically).
set.seed(1)
sc <- create.data.split(sc, num.folds = 5, num.resample = 3, verbose = 0)
sc <- train.model(sc, method = 'lasso', verbose = 0)
sc <- make.predictions(sc, verbose = 0)
sc <- evaluate.predictions(sc, verbose = 0)
ev <- eval_data(sc)
aurocs <- vapply(ev$roc.all, function (r) as.numeric(r$auc), numeric(1))

siamcat <- list(prop = prop, group = grp, log_std = log_std, lambda = lam,
                link = link, auroc = as.numeric(ev$auroc), auroc_sd = stats::sd(aurocs))
cat('SIAMCAT AUROC:', siamcat$auroc, '+/-', siamcat$auroc_sd, '\n')


saveRDS(list(small = small, glmnet = cases, siamcat = siamcat),
        'tests/full/expected/elastic_net.rds', version = 2)
cat('Wrote tests/full/expected/elastic_net.rds:',
    file.size('tests/full/expected/elastic_net.rds'), 'bytes\n')

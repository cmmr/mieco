# (Build tier.) mieco's R functions take their formulas and design matrices
# from the core (R/formula.r, plans/core_formula.md): the rules that hold for
# all of them, and their designs against R's own.

if (!requireNamespace('splines', quietly = TRUE)) exit_file('splines is not installed')
source('../formula_functions.r', local = TRUE)

n  <- 24L
md <- data.frame(
  grp   = rep(c('b', 'B', 'a'), 8), stage = factor(rep(c('lo', 'mid', 'hi'), each = 8), levels = c('lo', 'mid', 'hi'), ordered = TRUE),
  age   = c(21, 34, 55, 41, 28, 63, 19, 47, 33, 52, 60, 25, 38, 44, 30, 57, 23, 36, 49, 61, 27, 39, 45, 58),
  ph    = c(6.5, 7, 7.5, 6, 5.5, 7.25, 8, 6.75) + rep(c(0, 0.125, -0.25), each = 8), flag = rep(c(TRUE, FALSE, FALSE, TRUE), 6),
  year  = rep(c(2020, 2019), 12), `Body Site` = rep(c('skin', 'gut', 'oral', 'gut'), 6), stringsAsFactors = FALSE, check.names = FALSE,
  row.names = paste0('s', 1:24) )
set.seed(1)
cnt <- matrix(rpois(n * 8, 20), n, 8, dimnames = list(rownames(md), paste0('f', 1:8)))
dm  <- bray(cnt)
x   <- shannon(cnt)


#------------------------------------------------------------------------------
# The designs, against R's.
#------------------------------------------------------------------------------
FORMULAS <- c(
  '~ grp', '~ stage', '~ grp*stage - 1', '~ age*grp', '~ flag + `Body Site`', '~ 0 + stage:age', '~ (grp + flag + age)^2', '~ grp/age', '~ grp %in% flag',
  '~ I(age^2) + ph', '~ log(age) + grp', '~ log(age, 2)*flag', '~ log10(ph) + log1p(age) + log2(ph)', '~ exp(ph) + sqrt(age)', '~ abs(ph - 7):grp', '~ I(log(age)^2)',
  '~ scale(age)', '~ scale(age, scale = FALSE)*grp', '~ poly(age, 2)', '~ grp*poly(age, degree = 3)', '~ poly(ph, 2, raw = TRUE)', '~ splines::ns(age, 3)*grp',
  '~ ns(age, knots = c(30, 45))', '~ bs(age, 4)', '~ factor(year)*age', '~ as.factor(year) - 1', '~ cbind(age, ph) + grp', '~ poly(log(age), 2):flag', '~ 1' )
for (f in FORMULAS) expect_identical(check_design(f, md), character(0))
expect_true(WORST_OFF$da_design < 1e-13, info = WORST_OFF$da_design)

# A matrix as a column of `data` is one variable, its columns named as R's.
m2 <- md
m2$geo  <- cbind(lat = md$ph * 2, lon = md$age / 3)
m2$bare <- unname(m2$geo)
m2$one  <- m2$geo[, 1, drop = FALSE]
for (f in c('~ geo', '~ geo*grp - 1', '~ bare + one')) expect_identical(check_design(f, m2), character(0))
m2$geo[5, 2] <- NA
expect_error(model_design(m2, ~ geo, n = n), 'Missing values (NA) in `data` column: \'geo\'', fixed = TRUE, class = 'mieco_na_error')
# Columns that hold no such values may stand by, where no formula names them.
m2$notes <- lapply(1:n, identity)
m2$when  <- as.POSIXlt(rep('2026-01-01', n), tz = 'UTC')
expect_identical(model_design(m2, ~ grp, n = n)$x, model_design(md, ~ grp, n = n)$x)
expect_error(model_design(m2, ~ grp + notes, n = n), 'Column \'notes\' of `data` must have one number', fixed = TRUE)

# `data` shuffled, and with more rows, is matched to the samples by name.
now <- model_design(rbind(md, extra = md[1, ])[c(25, 24:1), ], ~ grp + age, labels = rownames(md), n = n)
expect_identical(now$x, model_design(md, ~ grp + age, labels = rownames(md), n = n)$x)
expect_identical(now$idx, 25:2)


#------------------------------------------------------------------------------
# Text levels by code point, whatever the locale; treatment contrasts,
# whatever the options, for ordered factors too.
#------------------------------------------------------------------------------
levels_of <- function () c(
  colnames(model_design(md, ~ grp, n = n)$x), colnames(da_design(~ grp, md, NULL, NULL, n, 'A model')$X)[-1],
  colnames(batch_covariates(~ grp, md, seq_len(n), n)), colnames(given_design(~ grp, md)$x),
  levels(sorted_factor(md$grp)), alpha_lm(x, ~ grp, md, by = 'onedf', cpus = 1)$covariate[-1] )
want <- c('grpa', 'grpb', 'grpa', 'grpb', 'grpa', 'grpb', 'grpa', 'grpb', 'B', 'a', 'b', 'grpa', 'grpb')
expect_identical(levels_of(), want)
was <- Sys.getlocale('LC_COLLATE')
for (l in c('en_US.UTF-8', 'C.UTF-8', 'English_United States.utf8', 'de_DE.UTF-8'))
  if (nzchar(suppressWarnings(Sys.setlocale('LC_COLLATE', l)))) expect_identical(levels_of(), want, info = l)
invisible(Sys.setlocale('LC_COLLATE', was))
expect_identical(level_codes(md$grp), rep(c(2L, 0L, 1L), 8))
expect_identical(level_codes(c(10, 9, 10, -1)), c(2L, 1L, 2L, 0L))
expect_identical(level_codes(md$stage), rep(0:2, each = 8L))

coded <- function () list(
  model_design(md, ~ stage, n = n)$x, da_design(~ stage, md, NULL, NULL, n, 'A model')$X, batch_covariates(~ stage, md, seq_len(n), n), given_design(~ stage, md)$x )
one <- coded()
expect_identical(lapply(one, function (X) setdiff(colnames(X), '(Intercept)')), rep(list(c('stagemid', 'stagehi')), 4))
old <- options(contrasts = c('contr.sum', 'contr.helmert'))
expect_identical(coded(), one)
options(old)
# A factor's own contrasts are not read either.
m2 <- md
stats::contrasts(m2$stage) <- stats::contr.sum(3)
expect_identical(given_design(~ stage, m2)$x, one[[4L]])
expect_identical(rownames(permanova(dm, ~ stage, md, by = 'onedf', permutations = 0, cpus = 1)$table)[1:2], c('stagemid', 'stagehi'))


#------------------------------------------------------------------------------
# A function that the core does not have, and offset(), in every function that
# takes a formula: an input error, that names the term and the argument.
#------------------------------------------------------------------------------
md$y <- md$age
CALLS <- list(
  permanova    = function (f) permanova(dm, f, md, permutations = 9, cpus = 1),
  dbrda        = function (f) dbrda(dm, f, md, cpus = 1),
  capscale     = function (f) capscale(dm, f, md, cpus = 1),
  rda          = function (f) rda(cnt, f, md, cpus = 1),
  cca          = function (f) cca(cnt, f, md, cpus = 1),
  envfit       = function (f) envfit(pcoa(dm, cpus = 1), md, formula = f, permutations = 9, cpus = 1),
  bioenv       = function (f) bioenv(dm, md, f, cpus = 1),
  forward      = function (f) forward_select(dm, f, md, permutations = 9, cpus = 1),
  mrm          = function (f) mantel_regression(dm, data = md, formula = f, permutations = 9, cpus = 1),
  mirkat       = function (f) mirkat(dm, 'y', md, formula = f, cpus = 1),
  alpha_lm     = function (f) alpha_lm(x, f, md, cpus = 1),
  alpha_clme   = function (f) alpha_clme(x, f, md, term = 'stage', cpus = 1),
  da_lm        = function (f) da_lm(cnt, f, md, cpus = 1),
  linda        = function (f) linda(cnt, f, md, cpus = 1),
  ancombc2     = function (f) ancombc2(cnt, f, md, cpus = 1),
  corncob      = function (f) corncob(cnt, f, md, cpus = 1),
  deseq2       = function (f) deseq2(cnt, f, md, cpus = 1),
  maaslin3     = function (f) maaslin3(cnt, f, md, cpus = 1),
  fastancom    = function (f) fastancom(cnt, f, md, cpus = 1),
  combat       = function (f) combat(log(cnt + 1), 'flag', data = md, formula = f, cpus = 1) )
for (fn in names(CALLS)) for (as in list(identity, function (f) paste(deparse(f), collapse = ' '))) {
  f <- if (fn == 'alpha_clme') ~ stage + cut(age, 3) else ~ age + cut(age, 3)
  e <- tryCatch(suppressWarnings(CALLS[[fn]](as(f))), error = identity)
  expect_true(inherits(e, 'mieco_input_error'), info = fn)
  expect_true(startsWith(conditionMessage(e), '`formula` can\'t hold `cut(age, 3)`: a formula takes columns of `data`, arithmetic'), info = paste(fn, conditionMessage(e)))
  expect_identical(e$arg, 'formula', info = fn)
  f <- if (fn == 'alpha_clme') ~ stage + offset(ph) else ~ age + offset(ph)
  expect_error(suppressWarnings(CALLS[[fn]](as(f))), 'can\'t hold `offset()`', fixed = TRUE, class = 'mieco_input_error', info = fn)
}
arg_of <- function (expr) tryCatch(expr, error = function (e) c(e$arg, sub('`: a formula .*', '', conditionMessage(e))))
expect_identical(arg_of(coda_lasso(cnt, md$age, data = md, given = ~ rank(ph), cpus = 1)), c('given', '`given` can\'t hold `rank(ph)'))
expect_identical(arg_of(cross_assoc(cnt, md['age'], data = md, given = ~ rank(ph), cpus = 1)), c('given', '`given` can\'t hold `rank(ph)'))
expect_identical(arg_of(deseq2_lrt(cnt, ~ grp + age, md, reduced = ~ rank(age), cpus = 1)), c('reduced', '`reduced` can\'t hold `rank(age)'))

# Nothing of the R session's is looked up: neither its functions, nor its
# variables.
log <- function (...) stop('R\'s log() was called')
k   <- 3
expect_identical(as.vector(da_design(~ log(age), md, NULL, NULL, n, 'A model')$X[, 2]), base::log(md$age))
rm(log)
expect_error(permanova(dm, ~ age + k, md), 'Not found in `data`: \'k\'', fixed = TRUE)
expect_error(alpha_lm(x, ~ ns(age, k), md), '`df` must be a whole number', fixed = TRUE)
expect_error(alpha_lm(x, ~ I(age^k), md), 'Not found in `data`: \'k\'', fixed = TRUE)


#------------------------------------------------------------------------------
# Names that hold what a name in code escapes.
#------------------------------------------------------------------------------
ODD <- c('a`b', 'a\\b', 'a\tb', 'a\nb', 'it\'s', 'pH:water', 'Body Site', 'TRUE', 'x')
expect_identical(label_name(name_code(ODD)), ODD)
expect_identical(name_code(c(NA, 'x', 'a`b')), c(NA, 'x', '`a\\`b`'))
expect_identical(name_code(c(u = 'x y')), c(u = '`x y`'))
expect_identical(label_name(c('log(x)', 'a:b', '`a b`:c')), c('log(x)', 'a:b', '`a b`:c'))
for (nm in ODD) {
  d <- stats::setNames(md[c('grp', 'age')], c(nm, 'age'))
  r <- alpha_lm(x, paste('~', name_code(nm), '+ age'), d, term = nm, pairwise = TRUE, cpus = 1)
  expect_identical(nrow(attr(r, 'pairwise')), 3L, info = nm)
  expect_identical(attr(r, 'term'), nm)
  expect_identical(length(da_design(NULL, d, nm, NULL, n, 'A model')$factors), 1L, info = nm)
  expect_identical(permanova(dm, nm, d, permutations = 0, cpus = 1)$F[[1]], permanova(dm, 'grp', md, permutations = 0, cpus = 1)$F[[1]], info = nm)
}


#------------------------------------------------------------------------------
# New values keep the fit's centres, knots and levels: a model's means along a
# curve, and the prediction of a fit adjusted for covariates.
#------------------------------------------------------------------------------
for (f in c('~ grp*splines::ns(age, 3)', '~ grp*poly(age, 2)', '~ grp + scale(age)', '~ grp*bs(age, 4)', '~ grp*(age + I(age^2))', '~ grp*log(age)')) {
  fml <- eval(str2lang(f))
  environment(fml) <- R_ENV
  m   <- attr(alpha_lm(x, f, md, term = 'grp', at = list(age = c(25, 50)), cpus = 1), 'means')
  fit <- stats::lm(stats::update(fml, x ~ .), transform(md, x = x, grp = factor(grp, c('B', 'a', 'b'))))
  expect_equal(m$estimate, unname(stats::predict(fit, data.frame(age = m$age, grp = factor(m$group, c('B', 'a', 'b'))))), tolerance = 1e-9, info = f)
}
g   <- ~ ns(age, 2) + grp + scale(ph)
fit <- given_design(g, md)
expect_equal(given_design(fit$text, md[c(5, 2, 20), ], fit$xlevels, fit$fit)$x[, -1], fit$x[c(5, 2, 20), ], tolerance = 1e-12)
expect_error(given_design(fit$text, transform(md, grp = 'new'), fit$xlevels, fit$fit), 'has new levels new')
# A row with a missing covariate is missing whole; and places no knot.
m2 <- md
m2$ph[3] <- NA
now <- given_design(~ ph + ns(age, 2), m2)
expect_identical(which(is.na(now$x), arr.ind = TRUE)[, 'row'], rep(3L, 3L))


#------------------------------------------------------------------------------
# Terms.
#------------------------------------------------------------------------------
terms_at <- function (x, labels) formula_call('model', formula = paste('~', paste(labels, collapse = ' + ')), keep_order = 1L, find = x)$at
expect_identical(terms_at(c('b:a', 'Body Site', 'Body Site:a', 'zz', 'I( x^2 )', '`Body Site`'), c('`Body Site`', 'a:b', '`Body Site`:a', 'I(x^2)')), c(2L, 1L, 3L, NA, 4L, 1L))
upper <- c('~ a*b*c', '~ a:b + c', '~ a:b:c + a', '~ a/b', '~ a + b:c', '~ a:b:c + a:b + c', '~ a*ns(x, 2)')
for (u in upper) {
  tt  <- stats::terms(eval(str2lang(u)))
  lab <- attr(tt, 'term.labels')
  for (s in seq_len(2^length(lab)) - 1L) {
    now <- which(bitwAnd(s, 2^(seq_along(lab) - 1L)) > 0)
    # R's asks for a model that respects the hierarchy.
    cur <- if (length(now)) stats::reformulate(lab[now]) else ~ 1
    want <- tryCatch(stats::add.scope(cur, tt), error = function (e) NULL)
    if (!is.null(want)) expect_identical(lab[terms_addable(lab, now)], want, info = paste(u, deparse(cur)))
  }
}
expect_identical(formula_model('~ a*b + c')$droppable, c('c', 'a:b'))

# A formula as text, numbers to the bit.
f <- ~ I(age * 0.12345678901234567) + `Body Site`
expect_identical(as.vector(da_design(f, md, NULL, NULL, n, 'A model')$X[, 2]), md$age * 0.12345678901234567)
expect_null(formula_text(1))
expect_null(formula_text(NULL))
expect_error(model_design(md, 1, n = n), '`formula` must be a formula', fixed = TRUE)

# `.` in the schema's reading of a formula.
expect_identical(core_value(list(type = 'model', model = list(random = 'none', condition = TRUE, splines = FALSE)), '~ . - age', list(columns = list(age = list(class = 'numeric')))), '~. - age')
expect_error(mieco_check('permanova', list(formula = '~ grp + cut(age, 3)'), data = md), 'can\'t hold `cut(age, 3)`', fixed = TRUE)

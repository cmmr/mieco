# Writes tests/full/expected/backward_select.rds: backward elimination of
# the terms of linear and linear mixed models, for test-backward_select.r
# (backward_select()).
#
# Run from the package root:
#
#     Rscript data-raw/expected/backward_select.r
#
# with lme4, lmerTest, pbkrtest and car on the library path (GPL: run for
# their outputs only).
#
# Data, simulated here and stored in the fixture:
#
#   d   72 samples: 12 subjects of 6, factors a (3 levels) and b (2), numeric
#       x1 to x4. Responses: y1 (a subject effect, x1 and a:b), y2 (no
#       subject effect: the random intercept is dropped and selection goes
#       on with linear models; x2 matters), y3 (noise: everything is
#       dropped), y4 (strong effects of a, x1 and x2: nothing is dropped).
#   ds  60 samples: 10 subjects on days 0 to 25, group (2 levels), numeric
#       w. Responses: s1 (random slopes kept), s2 (slopes dropped, the
#       intercept kept; also with uncorrelated slopes, `||`).
#   dt  48 samples: 8 subjects of 6, in pairs whose u and v are swapped and
#       whose responses are equal, so that u and v have the same test in
#       exact arithmetic: a tie, decided by rounding in the reference.
#
# References:
#
# * lmerTest::step() (lmerTest 3.x), its random and fixed tables and
#   get_model(): of lmer(REML = FALSE) and lmer(REML = TRUE) fits; with
#   keep; with reduce.random = FALSE; random slopes that stay with ddf =
#   'Kenward-Roger' (REML; mieco's F-tests with random slopes are Kenward
#   and Roger's), and random slopes reduced to the random intercept with
#   the default, Satterthwaite's. Fits with a tight optimizer.
# * Loops written here (no reference package has them built in), dropping
#   the term with the largest p-value while it is above 0.05, or the
#   lowest criterion while it is no higher than the current model's:
#   drop1(test = 'F') of linear models (lmerTest's continuation),
#   likelihood ratios 2 (logLik(fit) - logLik(update(fit, . ~ . - term)))
#   of lm() and of lmer(REML = FALSE) fits (lme4's drop1(test = 'Chisq')
#   is checked against them), car::Anova(test.statistic = 'Chisq') (type
#   II, the terms drop1() can drop), and AIC() / BIC() of the reduced fits.
# * stats::step(direction = 'backward', k = 2 and log(n)) of the linear
#   models: the terms it drops, in order, and its final formula, checked
#   against the AIC and BIC loops.

suppressPackageStartupMessages({
  library(lme4); library(lmerTest); library(car)
})

tight <- lmerControl(optimizer = 'nloptwrap', optCtrl = list(xtol_abs = 1e-12, ftol_abs = 1e-14, maxeval = 1e5),
                     check.conv.singular = 'ignore', check.conv.grad = 'ignore', check.conv.hess = 'ignore')
quiet <- function (e) suppressWarnings(suppressMessages(e))


#------------------------------------------------------------------------------
# Data.
#------------------------------------------------------------------------------
set.seed(20261216)
n <- 72
d <- data.frame(
  s  = paste0('S', rep(1:12, each = 6)),
  a  = sample(c('x', 'y', 'z'), n, TRUE),
  b  = sample(c('u', 'v'), n, TRUE),
  x1 = round(rnorm(n), 3), x2 = round(rnorm(n), 3),
  x3 = round(rnorm(n), 3), x4 = round(rnorm(n), 3),
  stringsAsFactors = FALSE )
subj <- rnorm(12)[as.integer(factor(d$s))]
d$y1 <- round(2 + 0.5 * d$x1 + 0.9 * (d$a == 'y' & d$b == 'v') + 0.8 * subj + rnorm(n), 4)
d$y2 <- round(1 + 0.45 * d$x2 + rnorm(n), 4)
d$y3 <- round(rnorm(n), 4)
d$y4 <- round(3 + 1.2 * (d$a == 'z') + 0.8 * d$x1 - 0.7 * d$x2 + 0.6 * subj + rnorm(n) / 2, 4)
rownames(d) <- paste0('d', seq_len(n))

ns <- 60
ds <- data.frame(
  s     = paste0('P', rep(1:10, each = 6)),
  group = rep(c('ctrl', 'trt'), each = 30),
  day   = rep(c(0, 3, 7, 14, 20, 25), 10),
  w     = round(rnorm(ns), 3),
  stringsAsFactors = FALSE )
ri <- rnorm(10); rs <- rnorm(10) / 10
id <- as.integer(factor(ds$s))
ds$s1 <- round(1 + 0.05 * ds$day + ri[id] + rs[id] * ds$day + rnorm(ns) / 2, 4)
ds$s2 <- round(1 + 0.3 * (ds$group == 'trt') + ri[id] + rnorm(ns) / 2, 4)
rownames(ds) <- paste0('t', seq_len(ns))

# Pairs with u and v swapped, the same response and the same subject.
np <- 24
u0 <- round(rnorm(np), 3); v0 <- round(rnorm(np), 3)
g0 <- sample(c('p', 'q'), np, TRUE)
y0 <- round(rnorm(np) + rnorm(8)[rep(1:8, each = 3)], 4)
dt <- data.frame(
  s = paste0('Q', rep(rep(1:8, each = 3), 2)),
  u = c(u0, v0), v = c(v0, u0), g = c(g0, g0), y = c(y0, y0),
  stringsAsFactors = FALSE )
rownames(dt) <- paste0('p', seq_len(2 * np))


#------------------------------------------------------------------------------
# lmerTest::step(): its path as one table, in the order of the tests: the
# random part's eliminations, its final rows, then the fixed part's.
#------------------------------------------------------------------------------
step_path <- function (st) {
  rt  <- as.data.frame(st$random)
  rt  <- rt[rownames(rt) != '<none>', , drop = FALSE]
  rt  <- rt[order(rt$Eliminated == 0, rt$Eliminated), , drop = FALSE]
  ran <- if (nrow(rt)) data.frame(
    part = 'random', term = rownames(rt), df = as.integer(rt$Df), f = NA_real_, den_df = NA_real_,
    lrt = rt$LRT, p_value = rt[['Pr(>Chisq)']], dropped = rt$Eliminated > 0, stringsAsFactors = FALSE )
  ft  <- as.data.frame(st$fixed)
  ft  <- ft[order(ft$Eliminated == 0, ft$Eliminated), , drop = FALSE]
  lin <- 'Sum of Sq' %in% names(ft)
  fix <- if (nrow(ft)) data.frame(
    part = 'fixed', term = rownames(ft), df = as.integer(if (lin) ft$Df else ft$NumDF),
    f = ft[['F value']], den_df = if (lin) NA_real_ else ft$DenDF, lrt = NA_real_,
    p_value = ft[['Pr(>F)']], dropped = ft$Eliminated > 0, stringsAsFactors = FALSE )
  out <- rbind(ran, fix)
  rownames(out) <- NULL
  list(path = out, final = deparse_rhs(formula(get_model(st))))
}

deparse_rhs <- function (f) {
  tl <- attr(terms(f), 'term.labels')
  sort(gsub(' ', '', tl))
}

run_step <- function (f, data, reml, ...) {
  # The data in the call itself, for step()'s update() calls.
  m  <- quiet(do.call(lmerTest::lmer, list(formula = f, data = data, REML = reml, control = tight)))
  st <- quiet(lmerTest::step(m, ...))
  step_path(st)
}


#------------------------------------------------------------------------------
# The loops: from a fit (lm, or lmer by ML), each round tests the terms
# drop1() can drop.
#------------------------------------------------------------------------------
drop_terms <- function (fit) drop.scope(terms(fit))

refit <- function (fit, term) {
  f <- update(formula(fit), as.formula(paste('. ~ . -', term)))
  quiet(update(fit, f))
}

round_tests <- function (fit, statistic) {
  sc <- drop_terms(fit)
  if (statistic == 'wald') {
    # A linear model: car's Wald chi-square of the same model as a gaussian
    # glm() (the change in RSS over the residual variance).
    if (!inherits(fit, 'merMod'))
      fit <- glm(formula(fit), family = gaussian, data = eval(fit$call$data))
    av <- as.data.frame(car::Anova(fit, type = 2, test.statistic = if (inherits(fit, 'merMod')) 'Chisq' else 'Wald'))
    av <- av[sc, , drop = FALSE]
    return (data.frame(term = sc, df = as.integer(av$Df), stat = av$Chisq,
                       den_df = NA_real_, p_value = av[['Pr(>Chisq)']], crit = NA_real_,
                       stringsAsFactors = FALSE))
  }
  rows <- lapply(sc, function (t) {
    r  <- refit(fit, t)
    ll <- 2 * (as.numeric(logLik(fit)) - as.numeric(logLik(r)))
    dfl <- attr(logLik(fit), 'df') - attr(logLik(r), 'df')
    if (statistic == 'f') {
      a <- anova(r, fit)
      data.frame(term = t, df = as.integer(a$Df[2]), stat = a$F[2], den_df = a$Res.Df[2],
                 p_value = a[['Pr(>F)']][2], crit = NA_real_, stringsAsFactors = FALSE)
    }
    else data.frame(term = t, df = as.integer(dfl), stat = ll, den_df = NA_real_,
                    p_value = pchisq(ll, dfl, lower.tail = FALSE),
                    crit = if (statistic == 'aic') AIC(r) else if (statistic == 'bic') BIC(r) else NA_real_,
                    stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

ref_loop <- function (fit, statistic, alpha = 0.05, keep = character(0)) {
  path <- list()
  stp  <- 0L
  repeat {
    if (!length(drop_terms(fit))) break
    stp <- stp + 1L
    tab <- round_tests(fit, statistic)
    cur <- if (statistic == 'aic') AIC(fit) else if (statistic == 'bic') BIC(fit) else NA_real_
    tab$delta <- tab$crit - cur
    cand <- which(!tab$term %in% keep)
    if (!length(cand)) { tab$dropped <- FALSE; path[[stp]] <- tab; break }
    if (statistic %in% c('aic', 'bic')) {
      w    <- cand[which.min(tab$delta[cand])]
      drop <- tab$delta[w] <= 1e-7
    }
    else {
      w    <- cand[which.max(tab$p_value[cand])]
      drop <- tab$p_value[w] > alpha
    }
    if (!drop) { tab$dropped <- FALSE; path[[stp]] <- tab; break }
    tab$dropped <- FALSE
    tab$dropped[w] <- TRUE
    path[[stp]] <- tab[w, , drop = FALSE]
    fit <- refit(fit, tab$term[w])
  }
  out <- do.call(rbind, path)
  rownames(out) <- NULL
  list(path = out, final = deparse_rhs(formula(fit)))
}


#------------------------------------------------------------------------------
# The cases.
#------------------------------------------------------------------------------
cases <- list()
add <- function (name, data, y, formula, args, ref) {
  cases[[name]] <<- list(data = data, y = y, formula = formula, args = args, path = ref$path, final = ref$final)
  cat(sprintf('%-22s final: ~ %s\n', name, paste(ref$final, collapse = ' + ')))
}
mf <- function (y, rhs) as.formula(paste(y, '~', rhs))

full_d  <- 'a * b + x1 + x2 + x3 + x4 + (1 | s)'
small_d <- 'a + x1 + x2 + (1 | s)'

# lmerTest::step(), F-tests.
add('ml_kept',      'd', 'y1', full_d, list(reml = FALSE), run_step(mf('y1', full_d), d, FALSE))
add('reml_kept',    'd', 'y1', full_d, list(reml = TRUE),  run_step(mf('y1', full_d), d, TRUE))
add('ml_dropped',   'd', 'y2', full_d, list(reml = FALSE), run_step(mf('y2', full_d), d, FALSE))
add('reml_dropped', 'd', 'y2', full_d, list(reml = TRUE),  run_step(mf('y2', full_d), d, TRUE))
add('ml_all',       'd', 'y3', full_d, list(reml = FALSE), run_step(mf('y3', full_d), d, FALSE))
add('ml_none',      'd', 'y4', small_d, list(reml = FALSE), run_step(mf('y4', small_d), d, FALSE))
add('ml_keep',      'd', 'y1', full_d, list(reml = FALSE, keep = c('x3', 'a:b')),
    run_step(mf('y1', full_d), d, FALSE, keep = c('x3', 'a:b')))
add('ml_norandom',  'd', 'y2', full_d, list(reml = FALSE, alpha_random = NULL),
    run_step(mf('y2', full_d), d, FALSE, reduce.random = FALSE))
add('ml_y4_full',   'd', 'y4', full_d, list(reml = FALSE), run_step(mf('y4', full_d), d, FALSE))
add('slopes_kept',  'ds', 's1', 'group * day + w + (day | s)', list(reml = TRUE),
    run_step(mf('s1', 'group * day + w + (day | s)'), ds, TRUE, ddf = 'Kenward-Roger'))
# The slopes are dropped before the fixed terms are tested, so these are
# Satterthwaite's F-tests (step()'s default), as mieco's of a random
# intercept.
add('slopes_dropped', 'ds', 's2', 'group * day + w + (day | s)', list(reml = TRUE),
    run_step(mf('s2', 'group * day + w + (day | s)'), ds, TRUE))
# Uncorrelated slopes: the slope's part goes first, then the intercept is
# tested again.
add('diag_dropped', 'ds', 's2', 'group + day + (day || s)', list(reml = TRUE),
    run_step(mf('s2', 'group + day + (day || s)'), ds, TRUE))
add('tie',          'dt', 'y', 'g + u + v + (1 | s)', list(reml = FALSE),
    run_step(mf('y', 'g + u + v + (1 | s)'), dt, FALSE))

# Linear models: the loops, and stats::step().
lin_rhs <- 'a * b + x1 + x2 + x3 + x4'
for (yv in c('y1', 'y2')) {
  fit <- lm(mf(yv, lin_rhs), data = d)
  for (st in c('f', 'lrt', 'wald', 'aic', 'bic')) {
    args <- if (st %in% c('aic', 'bic')) list(criterion = st) else list(statistic = st)
    add(sprintf('lm_%s_%s', yv, st), 'd', yv, lin_rhs, args, ref_loop(fit, st))
  }
  for (k in c('aic', 'bic')) {
    sf <- step(fit, direction = 'backward', trace = 0, k = if (k == 'aic') 2 else log(nrow(d)))
    gone <- trimws(sub('^- ', '', as.character(sf$anova$Step[-1])))
    loop <- cases[[sprintf('lm_%s_%s', yv, k)]]
    stopifnot(identical(gone, as.character(loop$path$term[loop$path$dropped])),
              identical(deparse_rhs(formula(sf)), loop$final))
    cases[[sprintf('lm_%s_%s', yv, k)]]$step_dropped <- gone
  }
}

# Mixed models (random intercept kept by its likelihood ratio test): the
# loops on lmer(REML = FALSE).
fit_ml <- quiet(lme4::lmer(mf('y1', full_d), data = d, REML = FALSE, control = tight))
stopifnot(as.data.frame(lmerTest::ranova(lmerTest::as_lmerModLmerTest(fit_ml)))[2, 'Pr(>Chisq)'] <= 0.1)
d1 <- as.data.frame(drop1(fit_ml, test = 'Chisq'))
for (st in c('lrt', 'wald', 'aic', 'bic')) {
  args <- c(list(reml = FALSE), if (st %in% c('aic', 'bic')) list(criterion = st) else list(statistic = st))
  add(sprintf('lmm_%s', st), 'd', 'y1', full_d, args, ref_loop(fit_ml, st))
}
# lme4's drop1() agrees with the loop's first round.
r1 <- round_tests(fit_ml, 'lrt')
stopifnot(all(abs(d1[r1$term, 'LRT'] - r1$stat) < 1e-6))

# The same, by REML: likelihood ratios and AIC compare ML refits; Wald
# tests are of the REML fit.
fit_reml <- quiet(lme4::lmer(mf('y1', full_d), data = d, REML = TRUE, control = tight))
add('lmm_wald_reml', 'd', 'y1', full_d, list(reml = TRUE, statistic = 'wald'), ref_loop(fit_reml, 'wald'))

# A matrix of responses: each column's own step().
cases$matrix <- list(
  data = 'd', y = c('y1', 'y2', 'y3', 'y4'), formula = small_d, args = list(reml = FALSE),
  paths = lapply(c(y1 = 'y1', y2 = 'y2', y3 = 'y3', y4 = 'y4'), function (yv) run_step(mf(yv, small_d), d, FALSE)) )


ref <- list(
  data  = list(d = d, ds = ds, dt = dt),
  cases = cases,
  versions = c(
    R        = as.character(getRversion()),
    lme4     = as.character(packageVersion('lme4')),
    lmerTest = as.character(packageVersion('lmerTest')),
    pbkrtest = as.character(packageVersion('pbkrtest')),
    car      = as.character(packageVersion('car')) ) )

saveRDS(ref, file.path('tests', 'full', 'expected', 'backward_select.rds'), version = 2)

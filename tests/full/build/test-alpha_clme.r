# alpha_clme(): order-restricted trend tests (CLME). The build tier:
# argument checks, the result contract, the constrained fit against a plain
# search over every pooling, pooled levels (p = 1), ordering, missing
# values, names, the plot, and cpus. Parity with CLME itself is in the
# validation tier.

set.seed(1)
n <- 40
d <- data.frame(
  row.names = sprintf('S%02d', 1:n),
  dose = factor(rep(c('none', 'low', 'mid', 'high'), c(12, 8, 11, 9)), levels = c('none', 'low', 'mid', 'high')),
  age  = round(runif(n, 20, 60)),
  sex  = rep(c('f', 'm'), n / 2),
  subj = rep(sprintf('P%d', 1:10), 4),
  stringsAsFactors = FALSE )
k <- as.integer(d$dose)
Y <- cbind(
  shannon  = c(3, 3.4, 3.2, 3.9)[k] + d$age / 100 + round(rnorm(n, 0, 0.5), 3),
  observed = c(60, 50, 55, 40)[k] + round(rnorm(n, 0, 8)) )
rownames(Y) <- rownames(d)
B <- 60L
run <- function (x = Y, formula = ~ dose + age, data = d, ..., n_bootstraps = B, cpus = 1L)
  alpha_clme(x, formula, data, ..., n_bootstraps = n_bootstraps, cpus = cpus)


#--------------------------------------------------
# The result.
#--------------------------------------------------
res <- run()
expect_identical(class(res), c('mieco', 'data.frame'))
expect_identical(attr(res, '.mieco')$kind, c('alpha_clme', 'alpha_test'))
expect_identical(attr(res, '.mieco')$plots, 'box')
expect_identical(names(res), c('metric', 'pattern', 'w', 'p_value'))
expect_identical(res$metric, c('shannon', 'observed'))
expect_identical(res$pattern, c('increasing', 'decreasing'))
expect_true(all(res[[3]] > 0) && all(res$p_value * B == round(res$p_value * B)))
expect_identical(attr(res, 'method'), 'alpha_clme')
expect_identical(attr(res, 'n_samples'), 40L)
expect_identical(attr(res, 'term'), 'dose')
expect_identical(attr(res, 'statistic'), 'williams')
expect_identical(attr(res, 'n_bootstraps'), B)
expect_identical(attr(res, 'n'), c(shannon = 40L, observed = 40L))
expect_null(attr(res, 'random_var'))
expect_null(attr(res, 'var_equal'))
expect_identical(names(attr(res, 'patterns')), c('increasing', 'decreasing'))
expect_equal(attr(res, 'patterns')$decreasing,
             matrix(c(1, 0, 0, -1, 1, 0, 0, -1, 1, 0, 0, -1), 3, dimnames = list(NULL, levels(d$dose))))
expect_identical(result_parts(res), c('tests', 'means', 'constraints', 'coef'))
expect_identical(class(as.data.frame(res)), 'data.frame')
expect_identical(names(attributes(as.data.frame(res))), c('names', 'row.names', 'class'))
m <- as.data.frame(res, part = 'means')
expect_identical(m, attr(res, 'means'))
expect_identical(names(m), c('metric', 'group', 'estimate', 'unconstrained', 'null', 'se', 'ci_lower', 'ci_upper'))
expect_identical(m$group, rep(levels(d$dose), 2))
expect_equal(m$ci_upper - m$estimate, qnorm(0.975) * m$se)
cs <- as.data.frame(res, part = 'constraints')
expect_identical(cs$contrast, c('low - none', 'mid - low', 'high - mid', 'none - low', 'low - mid', 'mid - high'))
expect_true(all(cs$estimate >= 0) && all(cs$w >= 0) && all(cs$p_value[cs$w == 0] == 1))
expect_equal(cs$p_adjusted, c(p.adjust(cs$p_value[1:3], 'holm'), p.adjust(cs$p_value[4:6], 'holm')))
expect_identical(attr(res, 'coef')$covariate, c('age', 'age'))
expect_identical(result_parts(run(formula = NULL, groups = 'dose')), c('tests', 'means', 'constraints'))
expect_equal(attr(run(p_adjust = 'none'), 'constraints')$p_adjusted, cs$p_value)

tab <- alpha_table(res)
expect_identical(tab$comparison, res$pattern)
expect_identical(tab$statistic, res[[3]])
expect_identical(attr(tab, 'statistic_name'), 'w')

out <- capture.output(print(res))
expect_true(any(grepl('Order-Restricted Trend Test (CLME): Williams-type statistic, 60 bootstrap samples', out, fixed = TRUE)))
expect_true(any(grepl('constrained (estimate), unconstrained', out, fixed = TRUE)))
expect_true(any(grepl("Williams-type tests (p-values adjusted by Holm's method)", out, fixed = TRUE)))
expect_true(any(grepl('Covariates, in the constrained fit', out, fixed = TRUE)))
wres <- run(formula = ~ dose + (1 | subj), statistic = 'lrt', p_adjust = 'none')
expect_identical(names(wres)[[3]], 'lrt')
expect_identical(alpha_table(wres)$statistic, wres$lrt)
out <- capture.output(print(wres))
expect_true(any(grepl('with a random intercept: likelihood-ratio-type statistic', out, fixed = TRUE)))
expect_true(any(grepl('Williams-type tests (p-values not adjusted)', out, fixed = TRUE)))

# Titles and the methods paragraph, for diversities and other values.
sh  <- shannon(big_mtx[1:40, ])
rr  <- alpha_clme(sh, groups = d$dose, n_bootstraps = 5, cpus = 1L)
expect_identical(rr$metric, 'shannon')
expect_identical(attr(rr, '.mieco')$title, 'Order-Restricted Trend Test (CLME) of Shannon Diversity Index')
txt <- methods_text(rr)[['text']]
expect_true(grepl('Alpha diversity was tested by', txt, fixed = TRUE) && grepl('alpha_clme', txt, fixed = TRUE))
expect_true(all(c('farnan2014', 'jelsema2016') %in% names(methods_text(rr))))
ctrl <- rep(c('ctrl', 'case'), each = 20)
ds  <- dysbiosis_score(bray(big_mtx[1:40, ] + matrix(1:200 %% 7, 40)), ctrl, 'ctrl')
rr  <- alpha_clme(ds, groups = d$dose, n_bootstraps = 5, cpus = 1L)
expect_identical(attr(rr, '.mieco')$title, 'Order-Restricted Trend Test (CLME) of Dysbiosis Score')
expect_true(grepl('Dysbiosis Score was tested by', methods_text(rr)[['text']], fixed = TRUE))

# The wrapper gives the same.
expect_equal(no_mieco(alpha_test(Y, 'clme', 'dose', d, given = 'age', n_bootstraps = B, cpus = 1L)), no_mieco(res))
expect_identical(match_alpha_test('CLME')$id, 'alpha_clme')
expect_identical(match_alpha_test('order-restricted')$id, 'alpha_clme')


#--------------------------------------------------
# The constrained fit is the least squares fit among
# those that satisfy the pattern: against every way of
# pooling neighbouring levels.
#--------------------------------------------------
pools <- function (y, X2, up = TRUE) {
  best <- NULL
  for (b in 0:7) {
    blk <- cumsum(c(1, bitwAnd(b, c(1, 2, 4)) > 0))
    X   <- cbind(outer(blk[k], seq_len(max(blk)), '==') + 0, X2)
    cf  <- qr.coef(qr(X), y)
    th  <- cf[blk]
    if (any((if (up) diff(th) else -diff(th)) < -1e-9)) next
    r <- sum((y - X %*% cf)^2)
    if (is.null(best) || r < best$rss) best <- list(rss = r, th = unname(th), b = unname(cf[-seq_len(max(blk))]))
  }
  best
}
X2   <- cbind(d$age)
up   <- run(Y[, 'shannon'], patterns = 'increasing', statistic = 'lrt')
want <- pools(Y[, 'shannon'], X2)
m    <- attr(up, 'means')
X    <- cbind(outer(k, 1:4, '==') + 0, X2)
V    <- want$rss / n * solve(crossprod(X))
expect_equal(m$estimate, want$th)
expect_equal(attr(up, 'coef')$estimate, want$b)
expect_equal(attr(up, 'resid_var')[[1]], want$rss / n)
expect_equal(m$unconstrained, unname(qr.coef(qr(X), Y[, 'shannon'])[1:4]))
expect_equal(m$null, rep(sum(want$th * tabulate(k)) / n, 4))
expect_equal(m$se, sqrt(diag(V))[1:4])
dd <- m$estimate - m$null
expect_equal(up[[3]], 2 * drop(dd %*% V[1:4, 1:4] %*% dd))
se <- function (a, b) sqrt(V[a, a] + V[b, b] - 2 * V[a, b])
expect_equal(attr(up, 'constraints')$w, (m$estimate[2:4] - m$estimate[1:3]) / c(se(1, 2), se(2, 3), se(3, 4)))
w  <- run(Y[, 'shannon'], patterns = 'increasing')
expect_identical(names(w)[[3]], 'w')
expect_equal(w$w, (m$estimate[[4]] - m$estimate[[1]]) / se(1, 4))
expect_equal(attr(w, 'constraints')$p_value, attr(up, 'constraints')$p_value)

# Its own variance per level: the fixed point of sigma_j^2 = RSS_j / n_j
# and the fit weighted by their inverses.
v  <- run(Y[, 'shannon'], patterns = 'increasing', var_equal = FALSE)
mv <- attr(v, 'means')
expect_false(attr(v, 'var_equal'))
expect_identical(dim(attr(v, 'resid_var')), c(1L, 4L))
r  <- Y[, 'shannon'] - mv$estimate[k] - attr(v, 'coef')$estimate * d$age
expect_equal(attr(v, 'resid_var')[1, ], c(tapply(r^2, d$dose, mean)))
wt <- 1 / attr(v, 'resid_var')[1, ][k]
expect_equal(sum(wt * r * d$age), 0, tolerance = 1e-6)
expect_true(attr(v, 'n_iters')[[1]] > 1L)


#--------------------------------------------------
# Every level pooled: statistic 0, p = 1.
#--------------------------------------------------
fall <- run(Y[, 'observed'], formula = ~ dose, patterns = 'increasing')
expect_identical(fall[[3]], 0)
expect_identical(fall$p_value, 1)
expect_identical(attr(fall, 'constraints')$p_value, c(1, 1, 1))
expect_identical(length(unique(attr(fall, 'means')$estimate)), 1L)
fall <- run(Y[, 'observed'], formula = ~ dose + (1 | subj), patterns = 'increasing')
expect_identical(c(fall[[3]], fall$p_value), c(0, 1))


#--------------------------------------------------
# A random intercept.
#--------------------------------------------------
mx <- run(formula = ~ dose + age + sex + (1 | subj))
expect_identical(names(attr(mx, 'random_var')), colnames(Y))
expect_true(all(attr(mx, 'random_var') >= 0) && all(is.finite(mx[[3]])))
expect_identical(attr(mx, 'random'), 'subj')
expect_true(grepl('(1 | subj)', paste(deparse(attr(mx, 'formula')), collapse = ''), fixed = TRUE))
expect_identical(attr(mx, 'coef')$covariate[1:2], c('age', 'sexm'))
# Rescaling the values: the estimates scale, the LRT-type statistic by its
# fourth power, Williams' and the p-value not at all.
m2 <- alpha_clme_details(2 * Y[, 'shannon'], ~ dose + (1 | subj), d, statistic = 'lrt', n_bootstraps = B, cpus = 1L)
m1 <- alpha_clme_details(Y[, 'shannon'], ~ dose + (1 | subj), d, statistic = 'lrt', n_bootstraps = B, cpus = 1L)
expect_equal(attr(m2, 'means')$estimate, 2 * attr(m1, 'means')$estimate)
expect_equal(m2[[3]], 16 * m1[[3]])
expect_equal(m2$p_value, m1$p_value)
expect_equal(run(2 * Y, formula = ~ dose + (1 | subj))$w, run(formula = ~ dose + (1 | subj))$w)
mv <- run(formula = ~ dose + (1 | subj), var_equal = FALSE)
expect_identical(dim(attr(mv, 'resid_var')), c(2L, 4L))
expect_true(all(attr(mv, 'resid_var') > 0))

# The fit is where the iteration of Farnan et al.'s Algorithm A.1 stops
# changing: one step of it from the result stays there. (y with positive
# and with negative means: CLME's rule could stop short of it for the
# latter.)
step <- function (y, r, vg) {
  m  <- attr(r, 'means')$estimate
  b  <- c(m, attr(r, 'coef')$estimate)
  X  <- cbind(outer(k, 1:4, '==') + 0, d$age)
  U  <- outer(d$subj, unique(d$subj), '==') + 0
  s2 <- as.vector(attr(r, 'resid_var')); t2 <- attr(r, 'random_var')[[1]]
  Pi <- solve(t2 * tcrossprod(U) + diag(s2[vg]))
  e  <- y - drop(X %*% b)
  G  <- Pi %*% e %*% t(e) %*% Pi - Pi
  t1 <- m + drop(crossprod(X[, 1:4], Pi %*% e)) / tapply(1 / s2[vg], k, sum)
  wt <- diag(crossprod(X, Pi %*% X))[1:4]
  bl <- match(m, unique(m))
  list(theta = as.vector(tapply(wt * t1, bl, sum) / tapply(wt, bl, sum))[bl], raw = as.vector(t1),
       slope = sum(d$age * (Pi %*% e)), gradient = as.vector(crossprod(X[, 1:4], Pi %*% e)),
       ssq = s2 + s2^2 / tabulate(vg) * tapply(diag(G), vg, sum), tsq = t2 + t2^2 / 10 * sum(diag(crossprod(U, G %*% U))))
}
subj_y <- Y[, 'shannon'] + rep(c(-1, .5, .8, 0, -.4, 1, .2, -.6, .3, -.8), 4)
for (ve in c(TRUE, FALSE)) for (shift in c(0, -20)) {
  y  <- subj_y + shift
  r  <- run(y, formula = ~ dose + age + (1 | subj), patterns = 'increasing', var_equal = ve, n_bootstraps = 1)
  mn <- attr(r, 'means')$estimate
  a  <- step(y, r, if (ve) rep(1L, n) else k)
  expect_true(all(diff(mn) >= 0) && any(diff(mn) == 0))
  if (ve) {
    expect_equal(a$theta, mn, tolerance = 1e-8)
    # A pooled pair violates the order before the projection.
    expect_true(all(diff(a$raw)[diff(mn) == 0] <= 1e-8))
  }
  else {
    # With a variance per level, the constrained generalised least squares
    # fit: its gradient is 0 over each pooled set, and pulls the set's
    # levels against the order.
    set <- split(a$gradient, match(mn, mn))
    expect_equal(vapply(set, sum, 0), rep(0, length(set)), tolerance = 1e-6, check.attributes = FALSE)
    expect_true(all(unlist(lapply(set, cumsum)) >= -1e-6))
  }
  expect_equal(a$slope, 0, tolerance = 1e-4)   # (a sum of 40 products of about 40)
  expect_equal(as.vector(a$ssq), as.vector(attr(r, 'resid_var')), tolerance = 1e-6)
  expect_equal(a$tsq, attr(r, 'random_var')[[1]], tolerance = 1e-6)
  if (shift == 0) r0 <- r
  else {   # Shifting the values shifts the means, and nothing else.
    expect_equal(mn, attr(r0, 'means')$estimate - 20, tolerance = 1e-8)
    expect_equal(r$w, r0$w, tolerance = 1e-8)
  }
}
# Means that satisfy the pattern: the maximum likelihood fit of the mixed
# model.
y  <- subj_y + 2 * k
r  <- run(y, formula = ~ dose + age + (1 | subj), patterns = 'increasing', n_bootstraps = 1)
ml <- alpha_lm(y, ~ dose + age + (1 | subj), d, by = 'onedf', reml = FALSE, cpus = 1L)
expect_equal(attr(r, 'means')$estimate, attr(r, 'means')$unconstrained)
expect_equal(diff(attr(r, 'means')$estimate), diff(c(0, ml$estimate[2:4])), tolerance = 1e-5)
expect_equal(attr(r, 'random_var')[[1]], attr(ml, 'random_sd')[[1]]^2, tolerance = 1e-5)
expect_equal(attr(r, 'resid_var')[[1]], attr(ml, 'resid_sd')[[1]]^2, tolerance = 1e-5)
# No variance among subjects: the fit without them.
y  <- Y[, 'shannon'] - ave(residuals(lm(Y[, 'shannon'] ~ d$dose + d$age)), d$subj)
r  <- run(y, formula = ~ dose + age + (1 | subj), patterns = 'increasing', n_bootstraps = 1)
r0 <- run(y, patterns = 'increasing', n_bootstraps = 1)
expect_identical(attr(r, 'random_var')[[1]], 0)
expect_equal(attr(r, 'means'), attr(r0, 'means'), tolerance = 1e-8)
expect_equal(r$w, r0$w, tolerance = 1e-8)

# Given draws: a bootstrap sample of the first subject's effect and the
# first sample's residual everywhere is a constant added to the null fit.
ix <- matrix(1L, 10 + n, 3)
gi <- alpha_clme_details(Y[, 'shannon'], ~ dose + (1 | subj), d, n_bootstraps = 3, cpus = 1L, boot_index = ix)
expect_identical(gi$p_value, 0)
gi <- alpha_clme_details(Y[, 'shannon'], ~ dose, d, n_bootstraps = 3, cpus = 1L, boot_index = ix[1:n, ], var_equal = FALSE)
# (With a variance per level, a constant of its own in each: levels that
# differ, without any residual.)
expect_identical(gi$p_value, 1)


#--------------------------------------------------
# Patterns and nodes.
#--------------------------------------------------
lab <- function (...) names(attr(run(Y[, 1], ..., n_bootstraps = 1), 'patterns'))
expect_identical(lab(patterns = 'umbrella'), c('umbrella (low)', 'umbrella (mid)'))
expect_identical(lab(patterns = c('valley', 'increasing'), nodes = 'mid'), c('valley (mid)', 'increasing'))
expect_identical(lab(patterns = 'tree'), 'tree (none)')
expect_identical(lab(patterns = 'tree_decreasing', nodes = c(4, 1)), c('tree_decreasing (high)', 'tree_decreasing (none)'))
expect_identical(lab(patterns = list(up = 'increasing', at = 'umbrella')), c('up', 'at (low)', 'at (mid)'))
expect_identical(lab(patterns = list(first = 'tree')), 'first')
A  <- rbind(c(-1, 1, 0, 0), c(0, 0, -1, 1))
expect_identical(lab(patterns = A), 'pattern1')
expect_identical(lab(patterns = list(A, pairs = A, 'increasing', 'increasing')), c('pattern1', 'pairs', 'increasing', 'increasing 1'))
contr <- function (...) attr(run(Y[, 1], ..., n_bootstraps = 1), 'constraints')$contrast
expect_identical(contr(patterns = 'umbrella', nodes = 'mid'), c('low - none', 'mid - low', 'mid - high'))
expect_identical(contr(patterns = 'valley', nodes = 1), c('low - none', 'mid - low', 'high - mid'))
expect_identical(contr(patterns = 'umbrella', nodes = 4), c('low - none', 'mid - low', 'high - mid'))
expect_identical(contr(patterns = 'tree', nodes = 'low'), c('none - low', 'mid - low', 'high - low'))
expect_identical(contr(patterns = 'tree_decreasing'), c('none - low', 'none - mid', 'none - high'))
expect_identical(contr(patterns = A), c('low - none', 'high - mid'))
# A matrix with the levels' names, in another order.
An <- A[, 4:1]; colnames(An) <- rev(levels(d$dose))
expect_identical(attr(run(Y[, 1], patterns = An, n_bootstraps = 1), 'constraints'),
                 attr(run(Y[, 1], patterns = A, n_bootstraps = 1), 'constraints'))
# 'increasing' as a matrix is 'increasing'.
inc <- cbind(-diag(3), 0) + cbind(0, diag(3))
expect_equal(run(Y[, 1], patterns = inc, statistic = 'lrt')$lrt, up$lrt)
# With covariates, the plot's means are at the covariates' averages.
expect_equal(attr(up, 'values')$offset, c(x = mean(d$age) * want$b))
expect_null(attr(r2 <- run(Y[, 1], formula = ~ dose, n_bootstraps = 1), 'values')$offset)
# alpha_table() reads alpha_lm()'s likelihood ratios too.
lr <- alpha_lm(Y, ~ dose + age, d, statistic = 'lrt', cpus = 1L)
expect_identical(alpha_table(lr)$statistic, lr$lrt)
# An umbrella and a tree satisfy their constraints.
e <- attr(run(Y[, 2], patterns = 'umbrella', nodes = 'mid'), 'means')$estimate
expect_true(e[[1]] <= e[[2]] && e[[2]] <= e[[3]] && e[[3]] >= e[[4]])
e <- attr(run(Y[, 2], patterns = 'tree', nodes = 'low', statistic = 'lrt'), 'means')$estimate
expect_true(all(e >= e[[2]]))

# A numeric term: its sorted values; levels, not their labels' order.
num <- c(0, 5, 10, 100)[k]
r1  <- alpha_clme(Y[, 1], groups = num, n_bootstraps = 20, cpus = 1L)
r2  <- alpha_clme(Y[, 1], groups = d$dose, n_bootstraps = 20, cpus = 1L)
expect_identical(attr(r1, 'means')$group, c('0', '5', '10', '100'))
expect_identical(r1[[3]], r2[[3]])
rev_d <- transform(d, dose = factor(dose, rev(levels(dose))))
expect_equal(run(Y[, 1], data = rev_d, patterns = 'decreasing')[[3]], w[[3]])
# The term's place in the formula, and the formula as text.
expect_equal(run(Y[, 1], formula = '~ age + dose', term = 'dose', patterns = 'increasing')[[3]], w[[3]])
# Two levels.
two <- d$dose %in% c('none', 'high')
r2  <- alpha_clme(Y[two, 1], groups = droplevels(d$dose[two]), n_bootstraps = 20, cpus = 1L)
expect_identical(r2$pattern, 'increasing')
expect_identical(nrow(attr(r2, 'constraints')), 1L)


#--------------------------------------------------
# Names, alignment and missing values.
#--------------------------------------------------
expect_equal(no_mieco(run(data = d[n:1, ])), no_mieco(res))
odd <- d; names(odd)[1:2] <- c('Dose (mg)', 'Age yr')
ro  <- alpha_clme(Y, ~ `Dose (mg)` + `Age yr`, odd, n_bootstraps = B, cpus = 1L)
expect_identical(attr(ro, 'term'), 'Dose (mg)')
expect_equal(ro[[3]], res[[3]])

dna <- d; dna$age[3] <- NA
expect_warning(rn <- run(data = dna), 'left out')
expect_identical(attr(rn, 'n_samples'), 39L)
Yna <- cbind(Y, bad = replace(Y[, 1], k == 2, NA), flat = 1)
Yna[5, 1] <- NA
wn  <- character(0)
rn  <- withCallingHandlers(
  run(Yna, formula = ~ dose + age + (1 | subj)),
  warning = function (w) { wn <<- c(wn, conditionMessage(w)); invokeRestart('muffleWarning') } )
expect_true(any(grepl('Metric "bad" can\'t be fitted', wn, fixed = TRUE)))
expect_true(any(grepl('Metric "flat" can\'t be fitted', wn, fixed = TRUE)))
expect_identical(is.nan(rn[[3]]), c(FALSE, FALSE, TRUE, TRUE))
expect_identical(is.nan(rn$p_value), c(FALSE, FALSE, TRUE, TRUE))
expect_identical(rn$pattern[3:4], c(NA_character_, NA_character_))
expect_identical(attr(rn, 'n')[['shannon']], 39L)
# A metric's missing values leave out those samples only.
one <- run(Y[-5, 'shannon'], formula = ~ dose + age + (1 | subj), data = d[-5, ])
expect_equal(rn[[3]][[1]], one[[3]])
# A subject all of whose values are missing.
Yp <- replace(Y[, 1], d$subj == 'P3', NA)
expect_equal(suppressWarnings(run(Yp, formula = ~ dose + (1 | subj)))[[3]],
             run(Yp[!is.na(Yp)], formula = ~ dose + (1 | subj), data = d[!is.na(Yp), ])[[3]])


#--------------------------------------------------
# The seed, R's generator, threads.
#--------------------------------------------------
had <- exists('.Random.seed', globalenv())
if (had) before <- get('.Random.seed', globalenv())
expect_identical(run(seed = 3)$p_value, run(seed = 3)$p_value)
expect_identical(exists('.Random.seed', globalenv()), had)
if (had) expect_identical(get('.Random.seed', globalenv()), before)
seeds <- vapply(1:5, function (s) run(Y[, 1], seed = s, n_bootstraps = 200, patterns = 'decreasing', formula = ~ age + dose, term = 'dose')$p_value, 0)
expect_true(all(seeds == 1))
ps <- vapply(1:4, function (s) attr(run(Y[, 1], seed = s, n_bootstraps = 200), 'constraints')$p_value[[1]], 0)
expect_true(length(unique(ps)) > 1L)
expect_identical(run(formula = ~ dose + age + (1 | subj), n_bootstraps = 600, cpus = 1L),
                 run(formula = ~ dose + age + (1 | subj), n_bootstraps = 600, cpus = 2L))


#--------------------------------------------------
# The plot.
#--------------------------------------------------
pdf(NULL)
expect_identical(plot(res), res)
expect_silent(plot_box(res, metric = 'observed', main = 'A', caption = 'B'))
expect_silent(plot(res, metric = 2))
expect_silent(plot(wres))
expect_silent(plot(run(Y[, 1], patterns = 'tree', nodes = 'low')))
expect_silent(suppressWarnings(plot(run(Yna), metric = 'bad')))
expect_error(plot(res, metric = 'none'), 'must be one of')
dev.off()
expect_identical(alpha_plot_sub(res, 'alpha_clme', 'shannon'),
                 sprintf("increasing: Williams' W = %s, %s", alpha_fmt(res$w[[1]]), alpha_fmt_p(res$p_value[[1]], 1 / B)))
expect_true(startsWith(alpha_plot_sub(wres, 'alpha_clme', 'shannon'), 'increasing: LRT-type statistic = '))


#--------------------------------------------------
# A p-value of 0 is below 1 / n_bootstraps: the number is kept, and
# print(), the plot and as.data.frame() say the bound. The levels are 10
# residual SDs apart, so no bootstrap sample reaches the statistic.
#--------------------------------------------------
far  <- k * 10 + rep(c(-0.5, 0.5), n / 2)
sure <- run(far, ~ dose, patterns = 'increasing', n_bootstraps = 100)
expect_identical(sure$p_value, 0)
expect_equal(attr(sure, 'p_value_bound'), 0.01)
expect_equal(as.data.frame(sure)$p_value_bound, 0.01)
expect_equal(attr(alpha_table(sure), 'p_value_bound'), 0.01)
cs <- as.data.frame(sure, part = 'constraints')
expect_identical(names(attr(sure, 'constraints')), setdiff(names(cs), c('p_value_bound', 'p_adjusted_bound')))
expect_identical(cs$p_adjusted, c(0, 0, 0))
expect_equal(cs$p_adjusted_bound, rep(0.03, 3))       # Holm's, of three 0.01
out <- capture.output(print(sure))
expect_true(any(grepl(' <0.01$', out)) && sum(grepl('<0.01 +<0.03$', out)) == 3L)
expect_true(endsWith(alpha_plot_sub(sure, 'alpha_clme', sure$metric), ', p < 0.01'))
expect_identical(alpha_fmt_p(0, 1e-5), 'p < 0.001')
# Other results print their p-values as they are.
expect_null(clme_p_bounds(alpha_kruskal(Y, d$dose, cpus = 1L), Y))
# The plot's line is solid only where the bound is 0.05 or less.
line_types <- function (B) {
  pdf(NULL)
  on.exit(dev.off())
  dev.control('enable')
  plot(run(far, ~ dose, patterns = 'increasing', n_bootstraps = B))
  unlist(lapply(grDevices::recordPlot()[[1]], function (cl)
    if (identical(cl[[2]][[1]]$name, 'C_segments') && identical(cl[[2]][[6]], '#B2182B')) cl[[2]][[7]]))
}
expect_equal(line_types(100), rep('solid', 3))
expect_equal(line_types(60),  rep('solid', 3))   # 3 / 60 = 0.05
expect_equal(line_types(50),  rep('dashed', 3))

# The levels in the order tested, in the history and the methods text.
expect_identical(attr(res, '.mieco')$history[[1]]$levels, list(dose = levels(d$dose)))
mt <- methods_text(alpha_test(Y[, 1], 'clme', 'dose', d, n_bootstraps = 9, cpus = 1L))[['text']]
expect_true(grepl('with the levels of "dose" in the order "none", "low", "mid" and "high"', mt, fixed = TRUE), info = mt)


#--------------------------------------------------
# Refused arguments.
#--------------------------------------------------
expect_error(run(formula = NULL), '`formula` or `groups` is required')
expect_error(run(data = NULL), '`data` is required')
expect_error(run(formula = ~ sex + age), 'must be a factor')
expect_error(run(formula = ~ log(age) + dose), '`term` is required')
expect_error(run(term = 'sex'), '`term` must be a variable of `formula`')
expect_error(run(term = d$dose), '`term` must name the term of interest')
expect_error(run(formula = ~ dose * age), 'must not be in an interaction')
expect_error(run(formula = ~ dose:sex + age, term = 'dose'), 'must be a main effect')
expect_error(run(formula = ~ dose + dose2, data = transform(d, dose2 = dose == 'low')), 'confounded')
expect_error(run(formula = ~ dose + (age | subj)), 'one random intercept')
expect_error(run(formula = ~ dose + (1 | nobody)), 'Not found in `data`')
expect_error(run(formula = ~ dose + (1 | id), data = cbind(d, id = 1:n)), 'more than one sample')
expect_error(run(formula = ~ dose + (1 | id), data = cbind(d, id = 1)), 'at least two subjects')
expect_error(run(data = d[d$dose != 'low', ], x = Y[d$dose != 'low', ]), "Level 'low' of `dose` has no samples")
expect_error(run(data = d[k > 2, ], x = Y[k > 2, ]), "Levels 'none', 'low' of `dose` have no samples")
i1 <- c(which(k != 2), 13)
expect_error(run(Y[i1, ], data = d[i1, ], var_equal = FALSE), 'at least two samples')
expect_error(alpha_clme(Y[1:12, ], groups = droplevels(d$dose[1:12])), 'at least two levels')
expect_error(alpha_clme(Y, groups = list(1)), '`groups` must be the name')
expect_error(alpha_clme(Y, groups = d$dose, data = data.frame(group = 1:n)), 'already has a column named "group"')
expect_true(is_mieco(alpha_clme(Y, groups = d$dose, data = d, n_bootstraps = 1), 'alpha_clme'))
expect_error(run(patterns = 'up'), '`patterns` must be names')
expect_error(run(patterns = NULL), '`patterns` must be names')
expect_error(run(patterns = 1), '`patterns` must be names')
expect_error(run(patterns = list(TRUE)), '`patterns` must be names')
expect_error(run(patterns = matrix(1, 1, 4)), 'a column per level')
expect_error(run(patterns = matrix(c(1, -1, 0), 1)), 'a column per level')
expect_error(run(patterns = 'tree', nodes = 'huge'), '`nodes` must be levels of the term')
expect_error(run(patterns = 'tree', nodes = 5), '`nodes` must be levels of the term')
expect_error(run(patterns = 'tree', nodes = TRUE), '`nodes` must be levels of the term')
expect_error(run(nodes = 2), '`nodes` is only used')
expect_error(alpha_clme(Y[two, 1], groups = droplevels(d$dose[two]), patterns = 'umbrella'), 'a level between the first and the last')
expect_error(run(statistic = 'f'), "`statistic` must be 'williams' or 'lrt'")
expect_error(run(var_equal = NA), '`var_equal` must be TRUE or FALSE')
expect_error(run(n_bootstraps = 0), '`n_bootstraps` must be a whole number')
expect_error(run(p_adjust = 'x'), '`p_adjust` must be one of')
expect_error(run(conf_level = 1), '`conf_level` must be')
expect_error(run(seed = 'a'), '`seed` must be an integer')


#--------------------------------------------------
# var_equal = FALSE with a level that the covariates can fit exactly: its
# variance is at the floor, the weights a million apart. The fits converge
# to rounding (they ran to the 5,000-step cap: a minute per metric), and
# every bootstrap sample is fitted (half were not, and were counted as
# below the observed statistic).
#--------------------------------------------------
tiny <- function (n, seed) {
  set.seed(seed)
  s <- data.frame(dose = factor(rep_len(1:6, n)), x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n), x4 = rnorm(n))
  s$y <- rnorm(n) + as.integer(s$dose) / 10
  alpha_clme(s$y, ~ dose + x1 + x2 + x3 + x4, s, term = 'dose', var_equal = FALSE, n_bootstraps = B, cpus = 1L)
}
r <- tiny(24, 3)
expect_true(min(attr(r, 'resid_var')) < 1e-5 * max(attr(r, 'resid_var')))
expect_true(attr(r, 'n_iters') < 500)
expect_true(tiny(18, 3)$p_value > 0.5)   # (0.3 with the failed fits)


#--------------------------------------------------
# The schema: a good request and bad ones.
#--------------------------------------------------
ok <- mieco_check('alpha_clme', list(
  formula = '~ dose + age + (1 | subj)', term = 'dose', patterns = c('increasing', 'umbrella'),
  nodes = 'low', statistic = 'williams', n_bootstraps = 100 ), data = d)
expect_identical(ok$patterns, c('increasing', 'umbrella'))
expect_true(is_mieco(do.call(alpha_clme, c(list(x = Y, data = d, cpus = 1L), ok)), 'alpha_clme'))
bad <- function (..., msg) expect_error(mieco_check('alpha_clme', list(...), data = d), msg)
bad(groups = 'dose', patterns = 'up', msg = 'must be one of: increasing')
bad(groups = 'dose', n_bootstraps = 0, msg = 'must be at least 1')
bad(groups = 'dose', formula = '~ dose', msg = 'groups')
bad(groups = 'sex', msg = 'must be a factor, its levels in order, or numeric: "sex" has categories without an order')
bad(formula = '~ sex + age', term = 'sex', msg = 'must be a factor')
expect_identical(mieco_data(data = d)$columns$sex$factor, FALSE)
expect_identical(mieco_data(data = d)$columns$dose$factor, TRUE)
expect_error(mieco_check('alpha_clme', list(groups = 'a'), data = list(columns = list(a = list(class = 'categorical', factor = 'x')))), '`data$columns$a$factor` must be TRUE or FALSE', fixed = TRUE)
expect_true(grepl('is a factor (its levels in order) or numeric', rule_text(when_ordered('groups')), fixed = TRUE))
bad(term = 'dose', msg = 'at least one of')
bad(formula = '~ dose + (age | subj)', term = 'dose', msg = 'a random intercept only')


#--------------------------------------------------
# A number of many values as the ordered term: said
# before the bootstrap.
#--------------------------------------------------
said <- function (expr) { w <- character(0); withCallingHandlers(expr, warning = function (e) { w <<- c(w, conditionMessage(e)); invokeRestart('muffleWarning') }); w }
many <- data.frame(age = rep(1:11, 3), h = factor(rep(1:11, 3)), dose = rep(1:3, each = 11))
out  <- (1:33 * 17) %% 23 + many$age / 5
w <- said(alpha_clme(out, ~ age + dose, many, n_bootstraps = 5, cpus = 1))
expect_identical(w, paste0(
  '`age` has 11 different values, and each of them is a group to put in order, which makes the bootstrap slow. It was taken as the first term of `formula`: ',
  'name the variable whose groups have an order with `term`. For the trend of a number, use alpha_lm(); for fewer groups, cut().' ))
expect_true(grepl('slow. For the trend', said(alpha_clme(out, groups = 'age', data = many, n_bootstraps = 5, cpus = 1)), fixed = TRUE))
expect_identical(said(alpha_clme(out, ~ age + dose, many, term = 'dose', n_bootstraps = 5, cpus = 1)), character(0))
expect_identical(said(alpha_clme(out, groups = 'h', data = many, n_bootstraps = 5, cpus = 1)), character(0))
expect_identical(said(alpha_clme(out[-c(11, 22, 33)], groups = 'age', data = many[-c(11, 22, 33), ], n_bootstraps = 5, cpus = 1)), character(0))

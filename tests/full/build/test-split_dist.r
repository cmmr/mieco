# `split` on the tests of distances (?mieco_split, "Tests of distances"): the
# contract, the adjustment, and the dot chart. What every split result shares
# is in test-split.r; sweeps are in the validation tier.

ns <- asNamespace('mieco')
op <- options(mieco.plot_note = FALSE)

set.seed(8)
n    <- 72
meta <- data.frame(
  row.names = paste0('S', 1:n), `Body Site` = rep(c('oral', 'gut', 'skin'), each = 24),
  diet = rep(c('b', 'a', 'c'), 24), arm = rep(c('x', 'y'), 36), age = round(runif(n, 20, 70)), ph = round(rnorm(n, 7, 0.4), 2),
  subj = rep(paste0('p', 1:36), each = 2), check.names = FALSE, stringsAsFactors = FALSE )
meta$visit <- rep(c('v1', 'v2'), 36)
meta$treat <- rep(rep(c('t', 'u'), each = 2), 18)
site <- meta$`Body Site`
with_col <- function (nm, v) { meta[[nm]] <- v; meta }
cts  <- matrix(rpois(n * 12, 15), n, 12, dimnames = list(rownames(meta), paste0('F', 1:12)))
cts[site == 'gut' & meta$arm == 'x', 1:4] <- cts[site == 'gut' & meta$arm == 'x', 1:4] * 3L
dm   <- bray(cts, cpus = 1)
bare <- function (x) { attr(x, '.mieco')$history <- NULL; x }
one  <- meta
one$arm[site == 'oral']  <- 'x'
one$diet[site == 'oral'] <- 'a'
P <- 59
S <- 'Body Site'


# The table: a row per level. ====

res <- permanova(dm, 'arm', meta, permutations = P, split = S, cpus = 1)
expect_true(is_mieco(res, 'permanova') && is_mieco(res, 'test') && is_mieco(res, 'split'))
expect_identical(class(res), c('mieco', 'data.frame'))
expect_identical(names(res), c(S, 'test', 'stat_name', 'statistic', 'r_squared', 'p_value', 'p_adjusted', 'z', 'n_perm', 'n_samples', 'reason'))
expect_identical(as.character(res[[S]]), c('gut', 'oral', 'skin'))
expect_identical(res$n_samples, rep(24L, 3))
expect_equal(res$p_adjusted, p.adjust(res$p_value, 'holm'))
expect_true(res$p_value[1] <= 0.05)
expect_identical(attr(res, 'method'), 'permanova')
expect_identical(attr(res, 'permutation'), 'free')
expect_identical(attr(res, 'by'), 'overall')
expect_identical(result_parts(res), c('test', 'table', 'levels'))
expect_identical(attr(res, '.mieco')$title, 'Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity, Split by Body Site')
expect_identical(attr(res, '.mieco')$plots, c('dotchart', 'null'))
expect_identical(rownames(as.data.frame(res)), c('1', '2', '3'))


# Each level is the call on its own samples, a permutation test too. ====

calls <- list(
  permanova = function (d, m, ...) permanova(d, 'arm', m, pairwise = TRUE, permutations = P, seed = 3, cpus = 1, ...),
  terms     = function (d, m, ...) permanova(d, ~ diet + ph, m, by = 'terms', permutations = P, cpus = 1, ...),
  second    = function (d, m, ...) permanova(d, m$arm, permutations = P, cpus = 1, ...),
  strata    = function (d, m, ...) permanova(d, 'visit', m, strata = 'subj', permutations = P, cpus = 1, ...),
  plots     = function (d, m, ...) permanova(d, 'treat', m, plots = 'subj', permutations = P, cpus = 1, ...),
  anosim    = function (d, m, ...) anosim(d, 'diet', m, pairwise = TRUE, permutations = P, cpus = 1, ...),
  mrpp      = function (d, m, ...) mrpp(d, 'diet', m, weights = 'n-1', permutations = P, cpus = 1, ...),
  permdisp  = function (d, m, ...) permdisp(d, 'diet', m, type = 'median', pairwise = TRUE, permutations = P, cpus = 1, ...),
  mantel    = function (d, m, ...) mantel(d, 'age', m, method = 'spearman', permutations = P, cpus = 1, ...),
  partial   = function (d, m, ...) mantel_partial(d, 'age', 'ph', m, alternative = 'two.sided', permutations = P, cpus = 1, ...),
  mirkat    = function (d, m, ...) mirkat(d, 'arm', m, formula = ~ age, cpus = 1, ...),
  mirkat_p  = function (d, m, ...) mirkat(d, 'age', m, p_method = 'permutation', permutations = P, cpus = 1, ...) )
for (id in names(calls)) {
  f <- calls[[id]]
  # (Values given for the samples can't be named by a column.)
  s <- suppressWarnings(if (id == 'second') f(dm, meta, split = site) else f(dm, meta, split = S))
  for (l in c('gut', 'skin')) {
    k <- site == l
    expect_equal(bare(split_level(s, l)), bare(suppressWarnings(f(bray(cts[k, ], cpus = 1), meta[k, ]))), tolerance = 1e-12, info = paste(id, l))
  }
  expect_equal(s$p_adjusted, p.adjust(s$p_value, 'holm'), info = id)
}

# `strata` and `split` together.
s <- calls$strata(dm, meta, split = S)
expect_identical(attr(s, 'permutation'), 'within strata')
expect_identical(attr(calls$plots(dm, meta, split = S), 'permutation'), 'whole plots')
expect_error(permanova(dm, 'arm', meta, strata = S, split = S), 'makes one test of all the samples')
expect_error(permanova(dm, 'arm', meta, plots = S, split = S), '`split` and `plots` both use', fixed = TRUE)
expect_error(mantel(dm, 'age', meta, split = 'age'), 'different values among 72 samples|`split` and `y` both use')

# The wrapper; other ways to give the model; the same for any `cpus`.
expect_identical(bare(dist_test(dm, 'permanova', 'arm', meta, permutations = P, split = S, cpus = 1))$p_adjusted, res$p_adjusted)
expect_identical(dist_test(dm, 'anosim', 'arm', meta, permutations = P, split = S, cpus = 1), anosim(dm, 'arm', meta, permutations = P, split = S, cpus = 1))
expect_equal(as.data.frame(permanova(dm ~ arm, meta, permutations = P, split = S, cpus = 1)), as.data.frame(res))
expect_equal(as.data.frame(permanova(dm, ~ arm, meta, permutations = P, split = S, cpus = 1)), as.data.frame(res))
expect_equal(as.data.frame(permanova(as.matrix(dm), groups = 'arm', data = meta, permutations = P, split = S, cpus = 1)), as.data.frame(res))
d2  <- ifelse(meta$arm == 'x', c('a', 'b', 'b', 'a'), c('b', 'c', 'c', 'b'))     # three categories, two in each arm
expect_error(dist_test(dm, 'mirkat', d2), 'has 3 categories')
expect_true(all(!is.na(dist_test(dm, 'mirkat', d2, split = meta$arm, cpus = 1)$p_value)))
big <- bray(big_mtx, cpus = 1)
g   <- rep(c('u', 'v'), 52); sp <- rep(1:2, each = 52)
expect_identical(anosim(big, g, permutations = 199, split = sp, cpus = 1), anosim(big, g, permutations = 199, split = sp, cpus = 2))

# Without `split`, nothing changes.
expect_identical(anosim(dm, 'arm', meta, permutations = P, cpus = 1), anosim(dm, 'arm', meta, permutations = P, split = NULL, cpus = 1))


# The other tables, and their families. ====

tm <- calls$terms(dm, meta, split = S)
tb <- as.data.frame(tm, part = 'table')
expect_identical(names(tb), c(S, 'term', 'df', 'sum_sq', 'r_squared', 'f', 'p_value', 'p_adjusted', 'reason'))
for (t in c('diet', 'ph')) expect_equal(tb$p_adjusted[tb$term == t], p.adjust(tb$p_value[tb$term == t], 'holm'))
expect_true(all(is.na(tb$p_adjusted[tb$term == 'Total'])))

pd <- suppressWarnings(calls$permdisp(dm, meta, split = S))
pw <- as.data.frame(pd, part = 'pairwise')
expect_identical(nrow(pw), 9L)
expect_equal(pw$p_adjusted,      p.adjust(pw$p_value, 'holm'))
expect_equal(pw$p_adjusted_perm, p.adjust(pw$p_value_perm, 'holm'))
expect_identical(attr(pd, 'type'), 'median')
lv <- permdisp(dm, 'diet', meta, pairwise = TRUE, p_adjust = 'BH', permutations = P, split = S, split_adjust = 'level', cpus = 1)
expect_identical(lv$p_adjusted, lv$p_value)
lp <- as.data.frame(lv, part = 'pairwise')
for (l in unique(site)) for (a in c('', '_perm')) {
  i <- lp[[S]] == l
  expect_equal(lp[[paste0('p_adjusted', a)]][i], p.adjust(lp[[paste0('p_value', a)]][i], 'BH'))
}

mk <- mirkat(list(bray = dm, canb = canberra(cts, cpus = 1)), 'arm', one, permutations = P, split = S, cpus = 1)
kn <- as.data.frame(mk, part = 'kernels')
expect_identical(kn$metric[kn[[S]] == 'gut'], c('bray', 'canb'))
for (m in c('bray', 'canb')) { i <- kn$metric %in% m; expect_equal(kn$p_adjusted[i], p.adjust(kn$p_value[i], 'holm')) }
expect_identical(as.data.frame(split_level(mk, 'gut'), part = 'kernels')$metric, c('bray', 'canb'))
expect_equal(mrpp(dm, 'arm', meta, permutations = P, split = S, cpus = 1)$a[1],
             mrpp(bray(cts[site == 'gut', ], cpus = 1), 'arm', meta[site == 'gut', ], permutations = P, cpus = 1)$A)
expect_identical(attr(calls$mantel(dm, meta, split = S), 'correlation'), 'spearman')

pl <- pairwise_letters(calls$anosim(dm, meta, split = S))
expect_identical(names(pl), c(S, 'group', 'letters'))


# Levels that can't be tested: errors, and results with nothing in them. ====

bad <- permanova(dm, 'arm', one, permutations = P, split = S, cpus = 1)
i   <- bad[[S]] == 'oral'
expect_true(is.na(bad$p_value[i]) && is.na(bad$statistic[i]))
expect_identical(bad$test, rep('permanova', 3))
expect_identical(bad$stat_name, rep('F', 3))
expect_identical(bad$reason[i], "'arm' is 'x' in all of its samples, so there is nothing to compare.")
expect_equal(bad$p_adjusted[!i], p.adjust(bad$p_value[!i], 'holm'))
expect_error(permanova(dm, ~ arm + ph, transform(meta, arm = 'x'), permutations = P), "'arm' has only one")
expect_error(permanova(dm, ~ arm + diet, transform(meta, arm = 'x', diet = 'x'), permutations = P), "'arm', 'diet' have only one")
expect_silent(r <- mrpp(dm, 'diet', one, permutations = P, split = S, cpus = 1))
expect_identical(r$reason[i], "'diet' is 'a' in all of its samples, so there is nothing to compare.")
expect_identical(as.data.frame(r, part = 'levels')$tested, !i)
expect_silent(r <- permdisp(dm, 'diet', one, permutations = P, split = S, cpus = 1))
expect_true(grepl("'diet' is 'a' in all", r$reason[i], fixed = TRUE))
u <- ns$split_untestable
expect_identical(conditionMessage(u(list(fit = list(statistic = c(F = NaN)), said = list(), n = 3L))$error), 'Its statistic is undefined.')
expect_error(permdisp(dm, 'diet', with_col('diet', 'a'), permutations = P, split = S, cpus = 1), 'only one group')


# Permutations: too few for so many tests; a matrix. ====

expect_warning(permanova(dm, 'arm', meta, permutations = 39, split = S, cpus = 1),
               'With 39 permutations, p-values are known to 0.025 at best: adjusted over 3 tests, none is below 0.05. Give at least `permutations = 59`', fixed = TRUE)
expect_silent(permanova(dm, 'arm', meta, permutations = 59, split = S, cpus = 1))
expect_silent(permanova(dm, 'arm', meta, permutations = 39, split = S, split_adjust = 'level', cpus = 1))
expect_silent(permanova(dm, 'arm', meta, permutations = 39, p_adjust = 'BH', split = S, cpus = 1))
expect_warning(anosim(dm, 'diet', meta, pairwise = TRUE, permutations = P, split = S, cpus = 1), 'over 9 tests.*permutations = 179')
expect_silent(mirkat(dm, 'arm', meta, split = S, permutations = 9, cpus = 1))    # none are used
expect_silent(z <- permanova(dm, 'arm', meta, permutations = 0, split = S, cpus = 1))
expect_true(all(is.na(z$p_value)) && all(is.finite(z$statistic)))
expect_error(permanova(dm, 'arm', meta, permutations = t(replicate(9, sample(n))), split = S), 'which can\'t follow the split', fixed = TRUE)


# Arguments. ====

for (f in list(mirkat, function (...) mantel(...), function (dm, y, ...) mantel_partial(dm, y, 'ph', ...)))
  expect_error(f(dm, 'age', meta, p_adjust = 'BH'), '`p_adjust` is only used with `split`', fixed = TRUE)
expect_error(anosim(dm, 'arm', meta, p_adjust = 'BH'), 'only used with `pairwise = TRUE`', fixed = TRUE)
expect_error(permanova(dm, 'arm', meta, split_adjust = 'level'), 'only used with `split`')
expect_error(anosim(dm, 1:5, split = site), '`groups` has 5 values', fixed = TRUE)   # its own error
expect_error(permanova(dm, 'arm', meta, split = 'nope'), 'must be the name of a column')


# print(), history, methods. ====

out <- function (x, ...) paste(capture.output(print(x, width = 200, ...)), collapse = '\n')
o   <- out(bad)
for (s in c('# Split by Body Site: 3 levels', 'Permutations: 59 (free)', "Not tested: 'oral' (see `reason`).",
            'permanova(dm, ~ arm * `Body Site`, data, by = "margin").', "P-values adjusted by Holm's method over the 2 levels tested."))
  expect_true(grepl(s, o, fixed = TRUE), info = s)
expect_false(grepl('# Terms', o, fixed = TRUE))                                  # one term says no more
expect_true(grepl('# Terms', out(tm), fixed = TRUE))
expect_true(grepl('in one model of all the samples', out(tm), fixed = TRUE))
expect_true(grepl('# Pairwise comparisons', out(pd), fixed = TRUE))
expect_true(grepl('# Each distance matrix', out(mk), fixed = TRUE))
expect_false(grepl('Permutations', out(z), fixed = TRUE))
expect_true(grepl(signif(res$r_squared[1], 6), out(res, digits = 6), fixed = TRUE))
expect_true(grepl(', strata = "subj")', out(calls$strata(dm, meta, split = S)), fixed = TRUE))
expect_true(grepl(', plots = "subj")', out(calls$plots(dm, meta, split = S)), fixed = TRUE))
expect_true(grepl('~ age * `Body Site`', out(calls$mantel(dm, meta, split = S)), fixed = TRUE))
expect_identical(attr(res, '.mieco')$history[[2]]$split, list(by = S, n_levels = 3L, n_tested = 3L, adjust = 'all', p_adjust = 'holm'))
txt <- methods_text(res)[['text']]
expect_true(grepl('separately in each of 3 levels of "Body Site", with p-values adjusted by Holm\'s method over all the levels', txt, fixed = TRUE))
expect_true(grepl('59 permutations', txt, fixed = TRUE))


# The figures. ====

# Every string that text() draws, its lines joined.
words <- function (expr, w = 9, h = 7) {
  grDevices::pdf(NULL, w, h)
  tryCatch({
    grDevices::dev.control('enable')
    force(expr)
    out <- unlist(lapply(grDevices::recordPlot()[[1]], function (op) {
      a <- as.list(op[[2]])
      if (identical(a[[1]]$name, 'C_text')) as.character(a[[3]])
    }))
  }, finally = grDevices::dev.off())
  gsub('\n', ' ', out, fixed = TRUE)
}
has <- function (w, s) any(grepl(s, w, fixed = TRUE))

w <- words(plot(bad))
expect_true(all(c('gut', 'oral', 'skin', 'n', 'adjusted p', '24') %in% w))
expect_true(has(w, 'R-squared: share of the variation explained by arm'))
expect_true(has(w, "Not tested: 'arm' is 'x' in all"))
expect_true(has(w, 'grey: 95% of the permutations') && has(w, 'over the 2 levels tested'))
v <- withVisible(plot_dotchart(res, panels = c('skin', 'gut'), max_panels = 1, main = 'Mine', caption = 'Cap', col = 'red', pch = 17, cex = 2))
expect_true(identical(v$value, res) && !v$visible)
w <- words(plot_dotchart(res, panels = 'skin', main = 'Mine'))
expect_true('Mine' %in% w && !'gut' %in% w)
labels <- c(anosim = 'ANOSIM R of diet', mrpp = "MRPP's A", permdisp = 'F: differences in dispersion', mantel = 'Mantel correlation r with age',
            partial = 'Partial Mantel correlation r with age', mirkat = '-log10(adjusted p-value) of arm')
for (id in names(labels)) {
  r <- suppressWarnings(calls[[id]](dm, meta, split = S))
  expect_true(has(words(plot(r)), labels[[id]]), info = id)
  for (p in attr(r, '.mieco')$plots) expect_silent({ grDevices::pdf(NULL); get(paste0('plot_', p))(r); grDevices::dev.off() }, info = paste(id, p))
}
expect_true(has(words(plot(mirkat(dm, 'arm', meta, split = S, p_adjust = 'none', cpus = 1))), '-log10(p-value)'))
expect_true(has(words(plot(permanova(dm, ~ arm + ph, meta, permutations = P, split = S, cpus = 1))), 'variation explained'))
expect_true('p' %in% words(plot(permanova(dm, 'arm', meta, permutations = P, p_adjust = 'none', split = S, cpus = 1))))
expect_false(has(words(plot(z)), 'grey'))
expect_error(plot_dotchart(bad, panels = 'oral'), 'None of these levels could be tested')
expect_error(plot_dotchart(res, shared_axes = 'x'), '`shared_axes` is for plots with a panel per level')
expect_error(plot_dotchart(split_level(res, 'gut')), 'cannot draw')

# A row's effect size, and the range of its permutations.
pt <- ns$split_test_point
f1 <- ns$split_fit(res, 1L)
expect_equal(f1$p_adjusted, res$p_adjusted[1])
q1 <- pt(f1, 'permanova')
expect_equal(q1$value, res$r_squared[1])
# R-squared of a permuted F: one factor of two groups has 1 and n - 2 degrees of freedom.
fp <- attr(f1, 'f_perm')
expect_equal(c(q1$lo, q1$hi), c(min(fp / (fp + 22)), quantile(fp / (fp + 22), 0.95, names = FALSE)))
# With conditions, whose share isn't the model's to explain.
fc <- permanova(dm, ~ arm + Condition(diet), meta, permutations = P, cpus = 1)
fc$p_adjusted <- 0.5
q2 <- pt(fc, 'permanova')
expect_true(q2$lo >= 0 && q2$hi < 1 - as.data.frame(fc, part = 'table')$r_squared[1])
ml <- function (a) { m <- mantel(dm, 'age', meta, alternative = a, permutations = P, cpus = 1); m$p_adjusted <- 1; list(pt(m, 'mantel'), attr(m, 'r_perm')) }
m <- ml('less');      expect_equal(c(m[[1]]$lo, m[[1]]$hi), c(quantile(m[[2]], 0.05, names = FALSE), max(m[[2]])))
m <- ml('two.sided'); expect_equal(m[[1]]$lo, -m[[1]]$hi)

# Many levels: a row each, as many as the page holds.
many <- rep(sprintf('L%02d', 1:18), each = 4)
rm18 <- suppressWarnings(anosim(dm, meta$arm, permutations = 19, split = many, cpus = 1))
expect_identical(sum(sprintf('L%02d', 1:18) %in% words(plot(rm18))), 18L)
expect_true(has(words(plot(rm18), 4, 3), 'the first '))
expect_true(has(words(plot(rm18, max_panels = 5)), 'the first 5 of 18 levels'))

# Bars and histograms, in panels.
mr <- mrpp(dm, 'diet', with_col('diet', ifelse(site == 'gut' & meta$diet == 'c', 'a', meta$diet)), permutations = P, split = S, cpus = 1)
w  <- words(plot_bar(mr))
expect_true(all(c('a', 'b', 'c', 'gut', 'oral', 'skin') %in% w))            # a place for the group that one lacks
expect_true(has(w, 'delta = ') && has(w, 'P-values adjusted'))
w  <- words(plot_bar(suppressWarnings(permdisp(dm, 'diet', one, permutations = P, split = S, cpus = 1))))
expect_true(has(w, "Not tested: 'diet' is 'a' in all"))
w  <- words(plot(res, main = '', xlab = ''))
expect_true(!has(w, 'PERMANOVA') && 'gut' %in% w)
nl <- res                                                                    # a level whose permutations gave no statistic
attr(attr(nl, 'fits')$oral, '.mieco')$plots <- character(0)
expect_true(has(words(plot_null(nl)), 'It has nothing to draw here.'))
expect_identical(ns$split_own_plots('nope'), character(0))
w  <- words(plot_null(res))
expect_true(has(w, 'red line: observed') && !has(w, 'z = NA'))
expect_true(has(words(plot_null(res, panels = 'gut')), 'Body Site: gut'))
b  <- ns$panel_bars(c(a = 1, b = 2))
expect_identical(b, list(values = c(a = 1, b = 2)))
expect_identical(ns$split_axes(c('permanova', 'test'), 'null'), 'x')


# The schema. ====

e <- mieco_schema('permanova')$split
expect_identical(e, list(max_columns = 1L, adjust = TRUE, plots = list(dotchart = 'combined', null = 'panels')))
expect_identical(names(mieco_schema('permdisp')$split$plots), c('dotchart', 'bar', 'null'))
k <- mieco_schema('plot_dotchart')$kinds
expect_true(isTRUE(k$test$split_only) && !k$test$default)
expect_identical(k$test$split$shows, 'combined')
expect_null(k$ancom$split_only)
expect_silent(mieco_check('plot_dotchart', list(max_panels = 20), kind = res))
expect_silent(mieco_check('plot_dotchart', list(), kind = attr(res, '.mieco')$kind))
expect_error(mieco_check('plot_dotchart', list(), kind = split_level(res, 'gut')), 'cannot draw')
expect_error(mieco_check('plot_dotchart', list(), kind = c('permanova', 'test')), 'only when it was made with `split`', fixed = TRUE)
expect_true(mieco_resolve('anosim', list(groups = 'arm', split = S, p_adjust = 'BH'), meta)$ok)
expect_true(mieco_resolve('mirkat', list(groups = 'diet', split = 'arm'), meta)$ok)
expect_false(mieco_resolve('mirkat', list(groups = 'diet'), meta)$ok)
expect_false(mieco_resolve('mantel', list(y = 'age', split = 'age'), meta)$ok)
expect_identical(mieco_schema('mirkat')$returns$parts, c('test', 'kernels', 'levels'))
options(op)

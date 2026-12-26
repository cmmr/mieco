# `split` (R/split.r, ?mieco_split): one analysis per level of a column,
# combined into one result. The figures are in test-plot_panels.r; sweeps
# over levels, tests and plots in the validation tier.

source('../figure_parts.r', local = TRUE)

set.seed(3)
n    <- 60
meta <- data.frame(
  row.names   = paste0('S', 1:n),
  `Body Site` = rep(c('oral', 'gut', 'skin'), each = 20),
  diet        = rep(c('b', 'a', 'c', 'a'), 15),
  arm         = rep(c('x', 'y'), 30),
  subj        = rep(paste0('p', 1:10), each = 2, times = 3),
  age         = round(runif(n, 20, 70)),
  check.names = FALSE, stringsAsFactors = FALSE )
adiv <- cbind(shannon = rnorm(n, 3) + (meta$diet == 'a') * (meta$`Body Site` == 'gut') * 2, observed = rpois(n, 40) + 0)
rownames(adiv) <- rownames(meta)
site <- meta$`Body Site`
dl   <- function (df) { df[] <- lapply(df, function (v) if (is.factor(v)) droplevels(v) else v); df }

# A result without its history, to compare with one made another way.
# (Its formula keeps the environment it was written in.)
bare <- function (x) {
  attr(x, '.mieco')$history <- NULL
  if (!is.null(attr(x, 'formula'))) environment(attr(x, 'formula')) <- globalenv()
  x
}


# The table: every level's rows, the split column first, reason last. ====

res <- alpha_kruskal(adiv, 'diet', meta, pairwise = TRUE, split = 'Body Site', cpus = 1)
expect_true(is_mieco(res, 'alpha_kruskal') && is_mieco(res, 'alpha_test') && is_mieco(res, 'split'))
expect_identical(class(res), c('mieco', 'data.frame'))
expect_identical(names(res), c('Body Site', 'metric', 'n', 'n_groups', 'h', 'dof', 'epsilon_squared', 'p_value', 'p_adjusted', 'reason'))
expect_identical(res$`Body Site`, factor(rep(c('gut', 'oral', 'skin'), each = 2)))   # sorted
expect_true(all(is.na(res$reason)) && is.character(res$reason))
expect_identical(attr(res, 'method'), 'alpha_kruskal')
expect_identical(attr(res, 'n_samples'), 60L)
expect_identical(attr(res, 'posthoc'), 'dunn')

pw <- attr(res, 'pairwise')
expect_identical(names(pw)[1], 'Body Site')
expect_identical(names(pw)[ncol(pw)], 'reason')
expect_identical(nrow(pw), 18L)

# A factor's own order; levels without samples are no levels.
m2 <- meta
m2$`Body Site` <- factor(m2$`Body Site`, c('skin', 'nose', 'oral', 'gut'))
r2 <- alpha_kruskal(adiv, 'diet', m2, split = 'Body Site', cpus = 1)
expect_identical(levels(r2$`Body Site`), c('skin', 'oral', 'gut'))


# Adjustment. ====

for (k in c('shannon', 'observed')) {
  i <- res$metric == k
  expect_equal(res$p_adjusted[i], p.adjust(res$p_value[i], 'holm'))
  i <- pw$metric == k
  expect_equal(pw$p_adjusted[i], p.adjust(pw$p_value[i], 'holm'))
}

lv <- alpha_kruskal(adiv, 'diet', meta, pairwise = TRUE, split = 'Body Site', split_adjust = 'level', p_adjust = 'BH', cpus = 1)
expect_identical(lv$p_value, res$p_value)
expect_identical(lv$p_adjusted, lv$p_value)            # one test per level and metric
pl <- attr(lv, 'pairwise')
for (l in unique(site)) for (k in c('shannon', 'observed')) {
  i <- pl$`Body Site` == l & pl$metric == k
  expect_equal(pl$p_adjusted[i], p.adjust(pl$p_value[i], 'BH'))
}

# A model: each term's tests are a family; the means' and the pairs' too.
lm1 <- alpha_lm(adiv, ~ diet + age, meta, term = 'diet', pairwise = TRUE, split = 'Body Site', p_adjust = 'BH', cpus = 1)
for (k in c('shannon', 'observed')) {
  for (t in c('diet', 'age')) {
    i <- lm1$metric == k & lm1$term == t
    expect_identical(sum(i), 3L)
    expect_equal(lm1$p_adjusted[i], p.adjust(lm1$p_value[i], 'BH'))
  }
  for (a in c('pairwise', 'means')) {
    tb <- attr(lm1, a)
    i  <- tb$metric == k
    expect_equal(tb$p_adjusted[i], p.adjust(tb$p_value[i], 'BH'))
  }
}
expect_identical(names(attr(lm1, 'formula')), NULL)
expect_true(inherits(attr(lm1, 'formula'), 'formula'))


# Each level's own result is the call on its samples. ====

calls <- list(
  function (x, m, ...) alpha_kruskal(x, 'diet', m, pairwise = TRUE, cpus = 1, ...),
  function (x, m, ...) alpha_wilcoxon(x, 'arm', m, cpus = 1, ...),
  function (x, m, ...) alpha_wilcoxon(x, 'diet', m, pairwise = TRUE, p_adjust = 'BH', cpus = 1, ...),
  function (x, m, ...) alpha_wilcoxon(x, 'arm', m, subjects = 'subj', cpus = 1, ...),
  function (x, m, ...) alpha_wilcoxon(x, 'arm', m, strata = 'subj', cpus = 1, ...),
  function (x, m, ...) alpha_ttest(x, 'arm', m, var_equal = TRUE, cpus = 1, ...),
  function (x, m, ...) alpha_cor(x, 'age', m, method = 'pearson', cpus = 1, ...),
  function (x, m, ...) alpha_lm(x, ~ arm + (1 | subj), m, term = 'arm', pairwise = TRUE, cpus = 1, ...),
  function (x, m, ...) alpha_clme(x, groups = 'dose', data = m, n_bootstraps = 100, seed = 5, cpus = 1, ...) )
m3 <- meta
m3$dose <- factor(m3$diet, c('c', 'a', 'b', 'z'))
expect_error(calls[[9]](adiv, m3), 'has no samples')   # (unsplit, an unused level is an error)
for (f in calls) {
  s <- f(adiv, m3, split = 'Body Site')
  for (l in unique(site)) {
    k <- site == l
    expect_identical(bare(split_level(s, l)), bare(f(adiv[k, ], dl(m3[k, ]))), info = paste(deparse(body(f)), collapse = ''))
  }
}

# Whatever the other levels are, and in whatever order (the seeds too).
clme <- calls[[9]]
s1 <- clme(adiv, m3, split = 'Body Site')
k  <- site != 'oral'
s2 <- clme(adiv[rev(which(k)), ][rownames(adiv)[k], ], m3[k, ], split = 'Body Site')
expect_identical(split_level(s1, 'skin'), split_level(s2, 'skin'))
m4 <- m3
m4$`Body Site` <- factor(site, c('skin', 'oral', 'gut'))
expect_identical(split_level(s1, 'gut'), split_level(clme(adiv, m4, split = 'Body Site'), 'gut'))

# The same for any `cpus` (100 metrics start the threads).
big <- matrix(rnorm(n * 120), n, 120, dimnames = list(rownames(meta), paste0('m', 1:120)))
expect_identical(alpha_kruskal(big, 'diet', meta, split = 'Body Site', cpus = 1),
                 alpha_kruskal(big, 'diet', meta, split = 'Body Site', cpus = 2))

# Without `split`, nothing changes.
expect_identical(alpha_kruskal(adiv, 'diet', meta, cpus = 1), alpha_kruskal(adiv, 'diet', meta, split = NULL, cpus = 1))
expect_false(is_mieco(alpha_kruskal(adiv, 'diet', meta, cpus = 1), 'split'))

# The wrapper passes `split` on, by itself and with `split_adjust` in `...`.
expect_identical(alpha_test(adiv, 'kruskal', 'diet', meta, pairwise = TRUE, split = 'Body Site', cpus = 1), res)
expect_identical(
  alpha_test(adiv, 'lm', 'diet', meta, given = 'age', split = 'Body Site', split_adjust = 'level', cpus = 1)$p_adjusted,
  alpha_lm(adiv, ~ diet + age, meta, split = 'Body Site', cpus = 1)$p_value )


# Values in place of a column; a vector's name; other forms. ====

shan <- adiv[, 'shannon']
v <- alpha_wilcoxon(shan, meta$arm, split = site, cpus = 1)
expect_identical(names(v)[1:2], c('split', 'metric'))
expect_identical(unique(v$metric), 'shan')
expect_equal(v$p_value, alpha_wilcoxon(adiv, 'arm', meta, split = 'Body Site', cpus = 1)$p_value[c(1, 3, 5)])
expect_identical(attr(v, 'split')$by, NULL)
expect_identical(alpha_wilcoxon(adiv[, 'shannon'], meta$arm, split = site, cpus = 1)$metric, rep('x', 3))
expect_identical(levels(alpha_wilcoxon(shan, meta$diet, split = rep(1:2, each = 30) == 1, contrast = c('a', NA), cpus = 1)$split), c('FALSE', 'TRUE'))
z <- shannon(big_mtx)
expect_identical(alpha_cor(z, 1:104 + 0, split = rep(c(7, 21), 52), cpus = 1)$metric, rep('shannon', 2))

# Numbers are levels in their order, named by themselves.
days <- alpha_cor(adiv, 'age', cbind(meta, day = rep(c(14, 7), 30)), split = 'day', cpus = 1)
expect_identical(levels(days$day), c('7', '14'))
expect_identical(split_level(days, 14), split_level(days, '14'))
expect_identical(split_level(days, 1), split_level(days, '7'))
expect_identical(split_level(days, factor('7')), split_level(days, 1))

# A column whose name the tables have.
nm <- alpha_kruskal(adiv, 'diet', cbind(meta, metric = site), split = 'metric', cpus = 1)
expect_identical(names(nm)[1:2], c('split_metric', 'metric'))
expect_identical(names(as.data.frame(nm, part = 'levels'))[1], 'split_metric')


# Levels that can't be tested. ====

m5 <- meta
m5$diet[site == 'oral'] <- 'a'
expect_silent(bad <- alpha_kruskal(adiv, 'diet', m5, pairwise = TRUE, split = 'Body Site', cpus = 1))
i <- bad$`Body Site` == 'oral'
expect_identical(bad$metric[i], c('shannon', 'observed'))
expect_true(all(is.na(bad$p_value[i])) && all(is.na(bad$p_adjusted[i])))
expect_true(all(bad$reason[i] == "'diet' is 'a' in all of its samples, so there is nothing to compare."))
expect_true(all(is.na(bad$reason[!i])))
expect_equal(bad$p_adjusted[!i & bad$metric == 'shannon'], p.adjust(bad$p_value[!i & bad$metric == 'shannon'], 'holm'))
bp <- attr(bad, 'pairwise')
expect_identical(sum(bp$`Body Site` == 'oral'), 2L)
expect_true(all(!is.na(bp$reason[bp$`Body Site` == 'oral'])))
lt <- as.data.frame(bad, part = 'levels')
expect_identical(names(lt), c('Body Site', 'n_samples', 'tested', 'reason'))
expect_identical(lt$tested, c(TRUE, FALSE, TRUE))
expect_identical(lt$n_samples, c(20L, 20L, 20L))
expect_error(split_level(bad, 'oral'), "Level 'oral' of 'Body Site' has no result", fixed = TRUE)

# A level of one sample, and one whose samples all have a missing value.
m6 <- meta
m6$`Body Site`[1:19] <- 'gut'
m6$diet[site == 'skin'] <- NA
w <- NULL
one <- withCallingHandlers(
  alpha_kruskal(adiv, 'diet', m6, split = 'Body Site', cpus = 1),
  warning = function (e) { w <<- c(w, list(e)); invokeRestart('muffleWarning') })
expect_identical(length(w), 1L)
expect_true(inherits(w[[1]], 'mieco_na_dropped'))
lt <- as.data.frame(one, part = 'levels')
expect_identical(lt$n_samples, c(39L, 1L, 0L))
expect_true(identical(lt$reason[2], 'It has one sample, and at least two are needed.'))
expect_true(grepl('missing value', lt$reason[3]))

# Missing values of the split itself: one warning, that names its column.
m7 <- meta
m7$`Body Site`[1:3] <- NA
expect_warning(s <- alpha_kruskal(adiv, 'diet', m7, split = 'Body Site', cpus = 1), "column 'Body Site' were left out")
expect_identical(attr(s, 'n_samples'), 57L)
s7 <- addNA(factor(m7$`Body Site`))
expect_warning(alpha_kruskal(adiv, meta$diet, split = as.character(s7), cpus = 1), '`split` were left out')
expect_silent(s <- alpha_kruskal(adiv, meta$diet, split = s7, cpus = 1))   # a level of its own, as for `groups`
expect_identical(as.data.frame(s, part = 'levels')$n_samples, c(20L, 17L, 20L, 3L))
expect_identical(levels(s$split), c('gut', 'oral', 'skin', 'NA'))

# Every level fails: the function's own error, for a mistyped argument.
e <- tryCatch(alpha_kruskal(adiv, 'diet', meta, pairwise = TRUE, posthoc = 'x', split = 'Body Site', cpus = 1), error = identity)
expect_true(inherits(e, 'mieco_input_error'))
expect_identical(conditionMessage(e), "`posthoc` must be 'dunn' or 'kruskal'.")
m8 <- meta
m8$diet <- ifelse(site == 'gut', 'a', meta$diet)
m8 <- m8[site == 'gut' | 1:n == 21 | 1:n == 1, ]
expect_error(alpha_kruskal(adiv[rownames(m8), ], 'diet', m8[order(m8$`Body Site`), ], split = 'Body Site', cpus = 1),
             "None of the 2 levels of 'Body Site' could be tested. In 'gut'", fixed = TRUE)
# An error that isn't mieco's: as it is when every level has it, else a
# reason, and a warning.
expect_error(alpha_lm(adiv, ~ nosuchfun(diet), meta, split = 'Body Site', cpus = 1), 'nosuchfun')
m0 <- meta
m0$age[site == 'gut'] <- 40
p2 <- alpha_lm(adiv, ~ diet + poly(age, 2), m0, split = 'Body Site', cpus = 1)
expect_identical(as.data.frame(p2, part = 'levels')$tested, c(FALSE, TRUE, TRUE))
expect_true(grepl('degree must be less than the number of its different values, 1', as.data.frame(p2, part = 'levels')$reason[[1L]], fixed = TRUE))

# Warnings and messages: each once, naming the levels.
x9 <- adiv
x9[c('S1', 'S2', 'S21', 'S22'), 'shannon'] <- NA
expect_warning(alpha_kruskal(x9, 'diet', meta, split = 'Body Site', cpus = 1),
               'In 2 of the 3 levels of \'Body Site\' (\'gut\', \'oral\'): Metric "shannon": 2 samples', fixed = TRUE)
x9['S41', 'shannon'] <- x9['S42', 'shannon'] <- NA
expect_warning(alpha_kruskal(x9, 'diet', meta, split = 'Body Site', cpus = 1), "In every level of 'Body Site': Metric", fixed = TRUE)
m9 <- meta
m9$subj[2] <- 'q'
expect_message(alpha_ttest(adiv, 'arm', m9, subjects = 'subj', split = 'Body Site', cpus = 1), "In 1 of the 3 levels of 'Body Site' ('oral'): ", fixed = TRUE)


# Arguments. ====

ak <- function (...) alpha_kruskal(adiv, 'diet', meta, ..., cpus = 1)
expect_error(ak(split_adjust = 'level'), '`split_adjust` is only used with `split`', fixed = TRUE)
expect_error(ak(split = 'Body Site', split_adjust = 'x'), "must be 'all'")
expect_error(ak(split = 'Body Site', p_adjust = 'x'), '`p_adjust` must be one of')
expect_error(ak(split = 'nope'), 'must be the name of a column')
expect_error(ak(split = list(1)), 'must be the name of a column')
expect_error(ak(split = c('Body Site', 'arm')), 'interaction(data[["Body Site"]], data[["arm"]])', fixed = TRUE)
expect_error(ak(split = rep(NA, n)), 'none are left|no values')
expect_error(ak(split = 'diet'), '`split` and `groups` both use', fixed = TRUE)
expect_error(ak(split = 'age'), 'different values among 60 samples')
expect_error(alpha_wilcoxon(adiv, 'arm', meta, strata = 'subj', split = 'subj', cpus = 1), 'makes one test of all the samples')
expect_error(alpha_lm(adiv, '~ arm + diet', meta, split = 'diet', cpus = 1), '`split` and `formula`', fixed = TRUE)
expect_error(alpha_lm(adiv, '~ arm +', meta, split = 'diet', cpus = 1))
expect_error(alpha_kruskal(list(1), 'diet', meta, split = 'arm'), "`x` can't be split", fixed = TRUE)
expect_error(alpha_cor(adiv, 'age', meta, p_adjust = 'BH'), 'only used with `split`')
expect_silent(ak(split_adjust = 'all'))
expect_error(split_level(alpha_kruskal(adiv, 'diet', meta, cpus = 1), 'gut'), 'was not made with `split`')
for (l in list('x', 9, NA, character(0), c('gut', 'oral'), list('gut')))
  expect_error(split_level(res, l), "`level` must be a level of 'Body Site'", fixed = TRUE)
expect_identical(split_level(res[1:2, ], 'gut'), split_level(res, 'gut'))   # rows are still the result
lost <- res
attr(lost, 'split') <- NULL
expect_error(split_level(lost, 'gut'), 'has lost its `split` attribute')
expect_stdout(print(lost))
expect_identical(result_parts(lost), c('tests', 'pairwise'))

# Too few bootstrap samples for the number of tests.
expect_warning(alpha_clme(adiv, groups = 'dose', data = m3, n_bootstraps = 100, split = 'Body Site', cpus = 1),
               'adjusted over 6 tests, none above 0 is below 0.05. Give at least `n_bootstraps = 120`', fixed = TRUE)
expect_silent(alpha_clme(adiv, groups = 'dose', data = m3, n_bootstraps = 120, split = 'Body Site', cpus = 1))
expect_silent(alpha_clme(adiv, groups = 'dose', data = m3, n_bootstraps = 100, split = 'Body Site', p_adjust = 'BH', cpus = 1))


# A bootstrap p-value of 0 is below 1 / n_bootstraps, adjusted over the
# levels too: in the tables, print() and the plot.
hi <- adiv
hi[, 'shannon'] <- 3 + as.integer(m3$dose) * (site == 'gut') + rnorm(n) / 10
cb <- suppressWarnings(alpha_clme(hi, groups = 'dose', data = m3, n_bootstraps = 100, split = 'Body Site', cpus = 1))
d  <- as.data.frame(cb)
expect_identical(rev(names(d))[1:3], c('reason', 'p_adjusted_bound', 'p_value_bound'))
i  <- d$metric == 'shannon'
expect_equal(d$p_value[i][1], 0)
expect_equal(d$p_adjusted_bound[i], p.adjust(pmax(d$p_value[i], 0.01), 'holm'))
expect_equal(d$p_adjusted_bound[i][1], 0.03)
k  <- as.data.frame(cb, part = 'constraints')
i  <- k$metric == 'shannon'
expect_equal(k$p_adjusted_bound[i], p.adjust(pmax(k$p_value[i], 0.01), 'holm'))
expect_true(grepl('<0.03', paste(capture.output(print(cb, width = 200)), collapse = ' '), fixed = TRUE))
f  <- asNamespace('mieco')$split_fit(cb, 1L)
expect_equal(f$p_adjusted_bound[1], 0.03)
expect_true(grepl('p < 0.03', alpha_says(f, 'shannon'), fixed = TRUE))
c1 <- suppressWarnings(alpha_clme(hi, groups = 'dose', data = m3, n_bootstraps = 100, split = 'Body Site', split_adjust = 'level', cpus = 1))
expect_equal(as.data.frame(c1)$p_adjusted_bound, pmax(as.data.frame(c1)$p_value, 0.01))
k1 <- as.data.frame(c1, part = 'constraints')
i  <- k1$metric == 'shannon' & k1$`Body Site` == 'gut'
expect_equal(k1$p_adjusted_bound[i], p.adjust(pmax(k1$p_value[i], 0.01), 'holm'))
expect_true(grepl('with the levels of "dose" in the order "c", "a" and "b"', methods_text(cb)[['text']], fixed = TRUE))


# Reading it: parts, history, methods, print, the other tables. ====

expect_identical(result_parts(res), c('tests', 'pairwise', 'levels'))
expect_identical(result_parts(v), c('tests', 'levels'))
d <- as.data.frame(res)
expect_identical(class(d), 'data.frame')
expect_identical(names(attributes(d)), c('names', 'row.names', 'class')[match(names(attributes(d)), c('names', 'row.names', 'class'))])
expect_identical(as.data.frame(res, part = 'tests'), d)
expect_equal(as.data.frame(res, part = 'pairwise'), pw)
expect_error(as.data.frame(res, part = 'x'), 'has no part')
expect_identical(result_parts(split_level(res, 'gut')), c('tests', 'pairwise'))
expect_equal(as.data.frame(split_level(res, 'gut'), part = 'pairwise'), attr(split_level(res, 'gut'), 'pairwise'))

h <- attr(res, '.mieco')$history
expect_identical(length(h), 1L)
expect_identical(h[[1]]$args$split, 'Body Site')
expect_identical(h[[1]]$split, list(by = 'Body Site', n_levels = 3L, n_tested = 3L, adjust = 'all', p_adjust = 'holm'))
h <- attr(split_level(res, 'gut'), '.mieco')$history
expect_identical(h[[1]]$split, list(by = 'Body Site', level = 'gut'))
expect_null(h[[1]]$args$split)
expect_identical(attr(res, '.mieco')$title, 'Kruskal-Wallis Test of Shannon Diversity Index, Observed Features, Split by Body Site')
expect_identical(attr(v, '.mieco')$title, 'Wilcoxon Rank-Sum Test of shan, Split')

txt <- function (x) methods_text(x)[['text']]
expect_true(grepl("split = 'Body Site'); ", txt(res), fixed = TRUE))
expect_true(grepl('separately in each of 3 levels of "Body Site", with p-values adjusted by Holm\'s method over all the levels', txt(res), fixed = TRUE))
expect_true(grepl('3 levels of "Body Site" (2 could be tested), with', txt(bad), fixed = TRUE))
expect_true(grepl('Benjamini-Hochberg within each level', txt(lv), fixed = TRUE))
expect_true(grepl('of a grouping of the samples', txt(v), fixed = TRUE))
expect_true(grepl('in the samples whose "Body Site" is "gut"', txt(split_level(res, 'gut')), fixed = TRUE))
expect_true(grepl('in the samples of the group "gut"', txt(split_level(v, 'gut')), fixed = TRUE))
no <- alpha_kruskal(adiv, 'diet', meta, split = 'Body Site', p_adjust = 'none', cpus = 1)
expect_true(grepl('p-values not adjusted', txt(no), fixed = TRUE))

out <- function (x, ...) paste(capture.output(print(x, ...)), collapse = '\n')
o <- out(bad, width = 200)
expect_true(grepl('# Split by Body Site: 3 levels', o, fixed = TRUE))
expect_true(grepl("P-values adjusted by Holm's method over the 2 levels tested.", o, fixed = TRUE))
expect_true(grepl("Not tested: 'oral' (see `reason`).", o, fixed = TRUE))
expect_true(grepl('alpha_lm(x, ~ diet * `Body Site`, data).', o, fixed = TRUE))
expect_true(grepl('reason', o, fixed = TRUE))
expect_false(grepl('reason', out(res, width = 200), fixed = TRUE))   # nothing to say
expect_true(grepl('P-values not adjusted.', out(no, width = 200), fixed = TRUE))
expect_true(grepl('within each level.', out(lv, width = 200), fixed = TRUE))
expect_true(grepl('in one model of all the samples (see ?mieco_split)', out(v, width = 200), fixed = TRUE))
expect_true(grepl('~ diet * `Body Site` + age', out(lm1, width = 200), fixed = TRUE))
o <- out(alpha_ttest(adiv, 'arm', meta, subjects = 'subj', split = 'Body Site', cpus = 1), width = 200)
expect_true(grepl('~ arm * `Body Site` + (1 | subj)', o, fixed = TRUE))
o <- out(alpha_wilcoxon(adiv, 'arm', meta, strata = 'subj', split = 'Body Site', cpus = 1), width = 200)
expect_true(grepl('~ arm * `Body Site` + subj', o, fixed = TRUE))
single <- alpha_kruskal(adiv, 'diet', cbind(meta, all = 'one'), pairwise = TRUE, split = 'all', cpus = 1)
o <- out(single, width = 200)
expect_true(grepl('over the level.', o, fixed = TRUE) && !grepl('interaction', o, fixed = TRUE))

at <- alpha_table(res)
expect_identical(names(at)[1:3], c('Body Site', 'metric', 'comparison'))
expect_identical(at$p_adjusted, res$p_adjusted)
pl <- pairwise_letters(res)
expect_identical(names(pl), c('Body Site', 'metric', 'group', 'letters'))
expect_identical(nrow(pl), 18L)
i <- pw$`Body Site` == 'gut' & pw$metric == 'shannon'
j <- pl$`Body Site` == 'gut' & pl$metric == 'shannon'
expect_identical(pl$letters[j], pairwise_letters(data.frame(pw[i, c('group1', 'group2', 'p_adjusted')]))$letters)
p1 <- pairwise_letters(alpha_kruskal(shan, 'diet', meta, pairwise = TRUE, split = 'Body Site', cpus = 1))
expect_identical(names(p1), c('Body Site', 'group', 'letters'))

# One level, and a level named by values: their messages.
expect_warning(alpha_kruskal(x9, 'diet', cbind(meta, all = 'one'), split = 'all', cpus = 1), "In the level of 'all' ('one'): Metric", fixed = TRUE)
none <- alpha_kruskal(shan, m5$diet, split = site, cpus = 1)
expect_error(split_level(none, 'oral'), "Level 'oral' of `split` has no result", fixed = TRUE)

# Tables that not every level has, or with other columns.
st <- asNamespace('mieco')$split_stack
z  <- st(list(a = data.frame(k = 'u', v = 1, stringsAsFactors = FALSE), b = data.frame(k = c('u', 'w'), z = 2:3, stringsAsFactors = FALSE), c = NULL), c('a', 'b', 'c', 'd'), 'by', c(NA, NA, NA, 'why'), 'k')
expect_identical(names(z), c('by', 'k', 'v', 'z', 'reason'))
expect_identical(as.character(z$by), c('a', 'b', 'b', 'd', 'd'))
expect_identical(z$k, c('u', 'u', 'w', 'u', 'w'))
expect_identical(z$v, c(1, NA, NA, NA, NA))
expect_identical(z$z, c(NA, 2L, 3L, NA, NA))
expect_identical(z$reason, c(NA, NA, NA, 'why', 'why'))
# Several columns name a row: each combination that a level has.
z  <- st(list(a = data.frame(k = 'u', q = 'x', v = 1, reason = 'own', stringsAsFactors = FALSE), b = data.frame(k = c('u', 'w'), v = 2:3)), c('a', 'b', 'c'), 'by', c(NA, NA, 'why'), c('k', 'q', 'none'))
expect_identical(z$k[z$by == 'c'], c('u', 'u', 'w'))
expect_identical(z$q[z$by == 'c'], c('x', NA, NA))
expect_identical(z$reason, c('own', NA, NA, 'why', 'why', 'why'))

# A setting that "auto" chooses is said for each level.
auto <- function (level) { mieco_begin('alpha_kruskal'); say_auto('posthoc', level, paste0('posthoc = ', level, '.')) }
ns   <- asNamespace('mieco')
got  <- character(0)
hear <- function (cnd) { got <<- c(got, conditionMessage(cnd)); invokeRestart('muffleMessage') }
outer <- function () {
  .mieco_step <- list(fn = 'alpha_kruskal', step = list(fn = 'alpha_kruskal'))
  one <- function (l) { .mieco_split_level <- TRUE; auto(l) }
  one('a'); one('b')
}
withCallingHandlers(outer(), mieco_auto = hear)
expect_identical(got, c('posthoc = a.', 'posthoc = b.'))


# alpha_gam(): its smooth terms and curves, each level's. ====

if (requireNamespace('mgcv', quietly = TRUE)) {
  g <- alpha_gam(shan, ~ arm + s(age, k = 4), meta, term = 'arm', pairwise = TRUE, split = 'Body Site')
  expect_identical(result_parts(g), c('tests', 'smooths', 'pairwise', 'means', 'curves', 'levels'))
  sm <- as.data.frame(g, part = 'smooths')
  expect_equal(sm$p_adjusted, p.adjust(sm$p_value, 'holm'))
  expect_identical(nrow(as.data.frame(g, part = 'curves')), 600L)
  expect_true(grepl('see ?mieco_split', out(g, width = 200), fixed = TRUE))
  k <- site == 'oral'
  sh <- shan[k]; shan0 <- shan; shan <- sh
  expect_equal(bare(split_level(g, 'oral')), bare(alpha_gam(shan, ~ arm + s(age, k = 4), meta[k, ], term = 'arm', pairwise = TRUE)))
  shan <- shan0

  # A level whose values are all the same has no curve.
  y  <- replace(shan, site == 'skin', 3)
  g2 <- suppressWarnings(alpha_gam(y, ~ arm + s(age, k = 4), meta, term = 'arm', split = 'Body Site'))
  expect_identical(unique(as.character(as.data.frame(g2, part = 'curves')$`Body Site`)), c('gut', 'oral'))
}


# The schema. ====

e <- mieco_schema('alpha_kruskal')$split
expect_identical(e, list(max_columns = 1L, adjust = TRUE, plots = list(box = 'panels', forest = 'combined', scatter = 'panels')))
expect_identical(mieco_schema('alpha_clme')$split$plots, list(box = 'panels'))
expect_true(mieco_schema('alpha_test')$split$adjust)
expect_null(mieco_schema('pairwise_letters')$split)
takes <- names(Filter(function (f) 'split' %in% names(formals(f)), mget(getNamespaceExports('mieco'), ns, mode = 'function', ifnotfound = NA)))
follow <- names(Filter(function (s) isTRUE(s$follows), ns$SPLIT_FNS))   # their `ord` is what is split
expect_identical(sort(takes), sort(c('alpha_test', 'dist_test', 'da_test', 'dist_ord', 'count_ord', names(ns$SPLIT_DRAWERS), setdiff(names(ns$SPLIT_FNS), follow))))
s <- mieco_schema('plot_box')$kinds
expect_identical(s$alpha_test$split$shows, 'panels')
expect_identical(s$alpha_test$split$shared_axes, 'both')
expect_identical(vapply(s$alpha_test$split$args, `[[`, '', 'name'), c('panels', 'max_panels', 'shared_axes'))
expect_true(all(nzchar(vapply(s$alpha_test$split$args, `[[`, '', 'desc'))))
expect_null(s$types$split)                                     # not a result of `split`
f <- mieco_schema('plot_forest')$kinds
expect_identical(vapply(f$alpha_test$split$args, `[[`, '', 'name'), c('panels', 'max_panels'))
expect_null(f$da_ttest$split)

ok <- function (...) mieco_resolve('alpha_kruskal', list(groups = 'diet', ...), meta)
expect_true(ok(split = 'Body Site', split_adjust = 'level', p_adjust = 'BH')$ok)
expect_false(ok()$params$split_adjust$active)
expect_true(ok(split = 'Body Site')$params$p_adjust$active)
bad1 <- ok(split = 'diet')
expect_identical(bad1$problems[[1]]$arg, 'split')
expect_true(grepl('both use "diet"', bad1$problems[[1]]$message))
expect_false(mieco_resolve('alpha_lm', list(formula = '~ diet + arm', split = 'arm'), meta)$ok)
expect_true(mieco_resolve('alpha_lm', list(formula = '~ diet + arm', split = 'Body Site'), meta)$ok)
expect_false(mieco_resolve('alpha_test', list(test = 'alpha_wilcoxon', groups = 'diet'), meta)$ok)
expect_true(mieco_resolve('alpha_test', list(test = 'alpha_wilcoxon', groups = 'diet', split = 'arm'), meta)$ok)

expect_silent(mieco_check('plot_box', list(panels = 'gut', max_panels = 4), kind = res))
expect_silent(mieco_check('plot_box', list(shared_axes = 'y'), kind = attr(res, '.mieco')$kind))
expect_silent(mieco_check('plot_box', list(shared_axes = 'y')))
expect_error(mieco_check('plot_box', list(shared_axes = 'z'), kind = res), 'shared_axes')
expect_error(mieco_check('plot_box', list(panels = 'gut'), kind = split_level(res, 'gut')), 'has no argument')
expect_error(mieco_check('plot_rank', list(), kind = c('da_ttest', 'da', 'split')), "can't show a split result", fixed = TRUE)


# Why a level has no result, in words for someone who may not know the call
# (R/split_reasons.r): from the messages that the functions give.
facts <- list(labels = SPLIT_ARG_WORDS, same = c("'arm'" = "'x'", "'age'" = '50'), n = 12L)
facts$labels[c('groups', 'y', 'sources')] <- c("'arm'", "'age'", "'src'")
why <- function (msg, n = 12L, same = facts$same) split_why(msg, list(labels = facts$labels, same = same, n = n))
x_only <- "'arm' is 'x' in all of its samples, so there is nothing to compare."
for (m in c('`groups` must have at least two different values.', "A categorical variable in `formula` has a single value: 'arm'",
            "The model needs categories to compare, and 'arm' has only one.", 'All samples are in one group, so there is nothing to test.',
            'edger_exact() compares two groups, and `groups` has 1: choose two with `contrast = c(treatment, reference)`.'))
  expect_identical(why(m), x_only, info = m)
expect_identical(why('`y` has the same distance between every pair of samples, so it has no correlation with anything.'), "'age' is 50 in all of its samples, so there is nothing to compare.")
expect_identical(why('`y` has the same distance between every pair of samples.', same = character(0)), 'Every pair of its samples is at the same distance, so there is nothing to compare.')
says <- list(
  list('limma needs more samples than design columns: 2 samples, 2 columns.', 2L, 'It has 2 samples, too few for this model: it needs more than 2, one for each of its coefficients.'),
  list('lda() needs more samples than groups: 2 samples, 2 groups.', 2L, 'It has 2 samples in 2 groups, and more samples than groups are needed.'),
  list('capda() needs at least two more samples than groups to choose `n_pcoa_axes` (3 samples, 2 groups); or give `n_pcoa_axes`.', 3L, 'It has 3 samples in 2 groups, and at least two more samples than groups are needed.'),
  list('The model has no residual degrees of freedom, so it cannot be tested.', 2L, 'It has 2 samples, too few for this model: none are left over to measure the variation within groups.'),
  list('Every group has only one sample: ANOSIM needs groups with replicates.', 2L, 'Each of its groups has one sample, and at least one needs two or more.'),
  list('metagenomeseq() needs at least 4 samples in the two groups.', 2L, 'It has 2 samples in the two groups, and at least 4 are needed.'),
  list('`n_folds` (2) is larger than every class.', 4L, 'None of its groups has a sample for each fold of the cross-validation.'),
  list('`boot_fraction` leaves 1 samples per bootstrap subsample: it must leave more than the 2 groups.', 2L, 'It has 2 samples, too few for the bootstrap: a subsample must have more samples than there are groups.'),
  list('`counts` has 12 samples with no observations (all zero), which CA cannot place: S1. Remove them first.', 12L, 'None of its samples has any counts.'),
  list('`counts` has 2 samples with no observations (all zero), which CA cannot place: S1, S2. Remove them first.', 12L, '2 of its 12 samples have no counts: S1, S2: leave them out first.'),
  list('Every sample in `counts` is empty (no counts).', 12L, 'None of its samples has any counts.'),
  list('Fewer than `min_sites` (3) samples: no rows.', 2L, 'It has 2 samples, and at least 3 are needed.'),
  list('`dm` must have at least 3 samples.', 1L, 'It has one sample, and at least 3 are needed.'),
  list('`counts` must have at least two samples.', 1L, 'It has one sample, and at least two are needed.'),
  list('All distances in `dm` are 0, so there is nothing to test.', 9L, "Its samples don't differ: every distance between them is 0."),
  list('`ord` has no variation: every sample is at the same point.', 9L, "Its samples don't differ, so there is nothing to compare."),
  list('`target` has no variation: every sample is at the same point.', 9L, "Its samples don't differ in what they are compared with, so there is nothing to compare."),
  list('`x` must not contain NA, NaN, or infinite values.', 9L, 'Some of its values are missing or infinite.'),
  list('Too few samples (2) for PaCMAP: with these `n_neighbors`, each sample would get no neighbour pairs.', 2L, 'It has 2 samples, too few for PaCMAP with these settings.'),
  list('No pairs of samples: no subject has samples at two states that are compared.', 9L, 'None of its subjects has samples at two time points to compare.'),
  list('The pooled within-group covariance is singular (9 samples): LDA needs more. Use fewer features, or capda().', 9L, 'The pooled within-group covariance is singular (9 samples): LDA needs more.'),
  list('No feature passes the filters (min_abundance = 0): lower them.', 9L, 'No feature passes the filters in this level.'),
  list('`axes` must be distinct column numbers or names of `ord`, between 1 and 1.', 2L, 'Its ordination has one axis, and two are needed.'),
  list('`sources` has no sinks (NA values): give each sink NA.', 9L, "It has no sinks: every one of its samples has a value of 'src'."),
  list('Its statistic is undefined.', 9L, 'Its statistic is undefined.'),
  list('the table has no covariance with `groups`, says lda()', 9L, "The table has no covariance with 'arm', says lda."),
  list('Group "a" has only 1 sample: the default sizes draw at least 2. Give `sizes`, or `replace = TRUE`.', 3L, 'Group "a" has only 1 sample: the default sizes draw at least 2.'),
  list('With `plots`, whole plots are exchanged, so (...). "time" changes within plot "S1" ("1", "2"). To test it (...).', 9L,
       "'time' changes within the plots, so it can't be tested by exchanging these as a whole."),
  list('With `plots`, whole plots are exchanged, so (...). `groups` changes within plot "S1" ("1", "2"). To test it (...).', 9L,
       "'arm' changes within the plots, so it can't be tested by exchanging these as a whole."),
  list('A sum of `counts` is odd', 9L, 'A sum of the table is odd.') )
for (z in says) {
  expect_identical(why(z[[1]], z[[2]]), z[[3]], info = z[[1]])
  expect_true(reads_well(why(z[[1]], z[[2]])), info = z[[1]])
}
expect_identical(split_flag_text(c('Filtered: min_variance', 'zero', NA, 'other')),
                 c('Filtered: it varies too little in this level.', 'It is absent from every sample of this level.', NA, 'other'))
expect_true(all(reads_well(SPLIT_FLAGS)))
# Groups given as values have no column's name.
r <- alpha_kruskal(adiv, m5$diet, split = site, cpus = 1)
expect_identical(unique(r$reason[r$split == 'oral']), "All of its samples have the same value ('a'), so there is nothing to compare.")

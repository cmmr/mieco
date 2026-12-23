# `split` on the differential abundance methods (?mieco_split, "Differential
# abundance"): the table, the adjustment and the decisions made again from it,
# the features that a level lacks, and the volcano and MA panels. Every method
# on more data is in the validation tier.

ns <- asNamespace('mieco')
op <- options(mieco.plot_note = FALSE)

set.seed(21)
n    <- 60
meta <- data.frame(
  row.names = paste0('S', 1:n), `Body Site` = rep(c('oral', 'gut', 'skin'), each = 20),
  diet = rep(c('b', 'a'), 30), dose = rep(c('lo', 'mid', 'hi', 'mid'), 15), age = round(runif(n, 20, 70)),
  subj = rep(paste0('p', 1:30), each = 2), batch = rep(rep(c('u', 'v'), each = 2), 15), check.names = FALSE, stringsAsFactors = FALSE )
site <- meta$`Body Site`
with_col <- function (nm, v) { meta[[nm]] <- v; meta }
S    <- 'Body Site'
D    <- 14
cts  <- matrix(rnbinom(n * D, mu = rep(c(200, 120, 90, 80, 60, 50, 40, 40, 30, 30, 20, 20, 15, 10), each = n), size = 3), n, D,
               dimnames = list(rownames(meta), paste0('F', 1:D)))
up   <- site == 'gut' & meta$diet == 'b'
cts[up, 1:4] <- cts[up, 1:4] * 6L
cts[site == 'skin', c('F5', 'F13')] <- 0L       # absent from the skin
cts[site == 'gut',  'F14'] <- 9L                # nothing to test in the gut
quiet <- function (e) suppressWarnings(suppressMessages(e))
bare  <- function (x) {
  attr(x, '.mieco')$history <- NULL
  for (a in c('formula', 'phi_formula')) if (!is.null(attr(x, a))) environment(attr(x, a)) <- globalenv()
  x
}
here <- function (l) { k <- site == l; x <- cts[k, ]; list(x[, colSums(x) > 0], meta[k, ]) }


# The table: every level's features, the split column first, reason last. ====

res <- quiet(da_ttest(cts, 'diet', meta, split = S, cpus = 1))
expect_true(is_mieco(res, 'da_ttest') && is_mieco(res, 'da') && is_mieco(res, 'features') && is_mieco(res, 'split'))
expect_identical(names(res), c(S, 'feature', 'diff', 'ci_lower', 'ci_upper', 't', 'dof', 'pooled_sd', 'mean', 'p_value', 'p_adjusted', 'reject', 'reason'))
expect_identical(nrow(res), as.integer(3 * D))
expect_identical(as.character(unique(res[[S]])), c('gut', 'oral', 'skin'))
expect_identical(attr(res, 'method'), 'da_ttest')
expect_identical(attr(res, 'contrast'), c(treatment = 'a', reference = NA))
expect_identical(attr(res, 'n_samples'), 60L)
expect_identical(attr(res, '.mieco')$plots, c('volcano', 'ma'))
expect_identical(result_parts(res), c('tests', 'levels'))

# The features that a level lacks: rows after its own, with a reason.
sk <- as.data.frame(res)[res[[S]] == 'skin', ]
expect_identical(sk$feature, c(setdiff(paste0('F', 1:D), c('F5', 'F13')), 'F5', 'F13'))
expect_true(all(is.na(sk[13:14, c('diff', 'p_value', 'p_adjusted', 'reject')])))
expect_identical(sk$reason, rep(c(NA, 'Absent: 0 in every sample of this level.'), c(12, 2)))

# One family: every feature of every level.
expect_equal(res$p_adjusted, p.adjust(res$p_value, 'BH'))
expect_identical(res$reject, ifelse(is.na(res$p_value), NA, res$p_adjusted <= 0.05))
lv <- quiet(da_ttest(cts, 'diet', meta, split = S, split_adjust = 'level', p_adjust = 'holm', cpus = 1))
for (l in unique(site)) { i <- lv[[S]] == l; expect_equal(lv$p_adjusted[i], p.adjust(lv$p_value[i], 'holm')) }

# A level's own result: the call on its samples, and the features they have.
for (l in unique(site)) expect_identical(bare(split_level(res, l)), bare(quiet(da_ttest(here(l)[[1]], 'diet', here(l)[[2]], cpus = 1))))
expect_identical(quiet(da_ttest(cts, 'diet', meta, cpus = 1)), quiet(da_ttest(cts, 'diet', meta, split = NULL, cpus = 1)))

# The wrapper; features in columns; sparse tables; no names; a subject's pairs.
expect_identical(quiet(da_test(cts, 'da_ttest', 'diet', meta, split = S, cpus = 1)), res)
same <- function (x, ...) expect_equal(as.data.frame(quiet(da_ttest(x, 'diet', meta, split = S, cpus = 1, ...))), as.data.frame(res))
same(t(cts), margin = 2)
ij  <- which(cts != 0, arr.ind = TRUE)
stm <- structure(list(i = ij[, 1], j = ij[, 2], v = cts[ij], nrow = n, ncol = D, dimnames = dimnames(cts)), class = 'simple_triplet_matrix')
same(stm)
stm$i <- ij[, 2]; stm$j <- ij[, 1]; stm$nrow <- D; stm$ncol <- n; stm$dimnames <- rev(dimnames(cts))
same(stm, margin = 2)
if (requireNamespace('Matrix', quietly = TRUE)) same(Matrix::Matrix(cts, sparse = TRUE))
nn <- quiet(da_ttest(unname(cts), meta$diet, split = site, cpus = 1))
expect_identical(nn$feature, sub('F', '', res$feature))
stm$dimnames <- NULL
expect_identical(quiet(da_ttest(stm, meta$diet, split = site, margin = 2, cpus = 1))$feature, nn$feature)
nf <- function (x, kind, margin) { s <- ns$split_name_features(list(xs = list(list(x = x, kind = kind, margin = margin)))); s$xs[[1]]$x }
expect_identical(nf(stm, 'slam', 1L)$dimnames[[2]], as.character(1:60))
if (requireNamespace('Matrix', quietly = TRUE))
  expect_identical(quiet(da_ttest(Matrix::Matrix(unname(cts), sparse = TRUE), meta$diet, split = site, cpus = 1))$feature, nn$feature)
expect_identical(da_wilcoxon(cts > 60, 'diet', meta, norm = 'none', split = S, cpus = 1)$feature[1:2], c('F1', 'F2'))
pr <- quiet(da_wilcoxon(cts, 'diet', meta, subjects = 'subj', split = S, cpus = 1))
expect_true(attr(pr, 'paired') && 'v' %in% names(pr))
st <- quiet(da_wilcoxon(cts, 'diet', meta, strata = 'batch', split = S, cpus = 1))
expect_identical(attr(st, 'strata_method'), 'coin')
expect_equal(as.data.frame(split_level(st, 'oral')), as.data.frame(quiet(da_wilcoxon(here('oral')[[1]], 'diet', here('oral')[[2]], strata = 'batch', cpus = 1))))
expect_error(da_wilcoxon(cts, 'diet', meta, strata = S, split = S), 'makes one test of all the samples')

# What mieco did to the table goes to each level.
nz <- quiet(da_ttest(replace_zeros(cts + 1, 'mult'), 'diet', meta, split = S, cpus = 1))
h  <- vapply(attr(split_level(nz, 'gut'), '.mieco')$history, `[[`, '', 'fn')
expect_true(length(h) == 2L && startsWith(h[1], 'replace_zeros') && h[2] == 'da_ttest')

# The same for any `cpus`.
b2 <- do.call(cbind, lapply(1:40, function (k) big_mtx[c(k:104, seq_len(k - 1L)), ] + k))
colnames(b2) <- paste0('G', seq_len(ncol(b2)))
g <- rep(c('u', 'v'), 52)
expect_identical(linda(b2, groups = g, split = rep(1:2, each = 52), cpus = 1), linda(b2, groups = g, split = rep(1:2, each = 52), cpus = 2))


# A model: a family for each coefficient, over the levels. ====

li <- quiet(linda(cts, ~ diet + age, meta, term = 'diet', split = S, cpus = 1))
for (cv in c('dietb', 'age')) { i <- li$covariate == cv; expect_equal(li$p_adjusted[i], p.adjust(li$p_value[i], 'BH')) }
expect_identical(nrow(li), as.integer(6 * D))
expect_identical(li$covariate[li[[S]] == 'skin' & li$feature == 'F5'], c('dietb', 'age'))

# Tables beside the main one: the pairs and means of da_lm(), each apart over
# the features and levels, also at each value of `at`.
lm1 <- quiet(da_lm(cts, ~ dose * age, meta, term = 'dose', pairwise = TRUE, at = c(30, 50), split = S, cpus = 1))
expect_identical(result_parts(lm1), c('tests', 'pairwise', 'means', 'levels'))
for (p in c('pairwise', 'means')) {
  tb  <- as.data.frame(lm1, part = p)
  key <- do.call(paste, tb[intersect(c('age', 'group', 'group1', 'group2'), names(tb))])
  expect_identical(length(unique(key)), 6L, info = p)
  for (k in unique(key)) {
    i <- key == k
    expect_equal(tb$p_adjusted[i], p.adjust(tb$p_value[i], 'BH'), info = paste(p, k))
    expect_identical(tb$reject[i], tb$p_adjusted[i] <= 0.05, info = paste(p, k))
  }
}
f1 <- quiet(da_lm(cts, ~ dose + age, meta, by = 'terms', split = S, cpus = 1))
for (t in c('dose', 'age')) { i <- f1$term == t; expect_equal(f1$p_adjusted[i], p.adjust(f1$p_value[i], 'BH')) }
expect_identical(as.data.frame(split_level(lm1, 'gut'), part = 'means')$feature[1], 'F1')
pl <- pairwise_letters(lm1)
expect_identical(names(pl)[1], S)

ed <- quiet(edger(cts, groups = 'dose', data = meta, split = S, cpus = 1))
ft <- as.data.frame(ed, part = 'f_test')
expect_equal(ft$p_adjusted, p.adjust(ft$p_value, 'BH'))
expect_identical(as.data.frame(split_level(ed, 'gut'), part = 'f_test')$feature[1], 'F1')
expect_identical(result_parts(quiet(edger_lrt(cts, groups = 'dose', data = meta, split = S, cpus = 1))), c('tests', 'lr_test', 'levels'))


# Decisions made again from the p-values adjusted over the levels. ====

# DESeq2 rejects below alpha; what its filter leaves out of a level stays out.
de <- quiet(deseq2(cts, groups = 'diet', data = meta, split = S, cpus = 1))
i  <- !is.na(de$p_adjusted)
expect_equal(de$p_adjusted[i], p.adjust(de$p_value[i], 'BH'))
expect_identical(de$reject[i], de$p_adjusted[i] < 0.05)
fs <- list(l = structure(data.frame(feature = c('a', 'b', 'c'), covariate = 'x', p_value = c(0.01, 0.5, NA), p_adjusted = c(0.01, NA, NA), reject = c(TRUE, FALSE, FALSE), stringsAsFactors = FALSE),
                         alpha = 0.05, cooks_outlier = c(a = FALSE, b = FALSE, c = TRUE)))
z  <- ns$split_da_rows(lapply(fs, as.data.frame), fs, c('a', 'b', 'c'))$l
expect_identical(z$reason, c(NA, 'Left out of the adjustment by independent filtering.', "It has an outlier (Cook's distance)."))
z  <- ns$split_p_adjust(cbind(by = 'l', z), 'covariate', 'by', 'all', 'BH', fits = fs)
expect_identical(z$p_adjusted, c(0.01, NA, NA))
expect_identical(z$reject, c(TRUE, FALSE, FALSE))

# ALDEx's interval must exclude 0 too.
dt <- quiet(dirmult_ttest(cts, 'diet', meta, n_draws = 16, split = S, cpus = 1))
expect_equal(dt$p_adjusted, p.adjust(dt$p_value, 'BH'))
expect_identical(dt$reject, dt$p_adjusted <= 0.05 & (dt$ci_lower > 0 | dt$ci_upper < 0))
expect_true(any(dt$reject, na.rm = TRUE) && anyNA(dt$reject))
z  <- data.frame(p_adjusted = c(0.01, 0.01, NA), ci_lower = c(-1, 1, NA), ci_upper = c(1, 2, NA), reject = c(FALSE, FALSE, NA))
expect_identical(ns$split_decide_dirmult_ttest(z, fs, 'by', 'BH')$reject, c(FALSE, TRUE, NA))

# ANCOM-BC2's robust decisions: the same with each pseudocount, all adjusted
# over the levels.
ab <- quiet(ancombc2(cts, groups = 'diet', data = meta, sensitivity = c(0.5, 1), split = S, cpus = 1))
i  <- ab$covariate == 'dietb' & is.na(ab$reason)
expect_equal(ab$p_adjusted[i], p.adjust(ab$p_value[i], 'BH'))
sens <- lapply(1:2, function (k) {
  p <- unlist(lapply(c('gut', 'oral', 'skin'), function (l) {
    f <- attr(split_level(ab, l), 'sensitivity')$fits[[k]]
    f$p_value[f$covariate == 'dietb']
  }))
  p.adjust(p, 'BH') <= 0.05
})
expect_identical(ab$passed_ss[i], sens[[1]] == ab$reject[i] & sens[[2]] == ab$reject[i])
expect_identical(ab$reject_robust[i], ab$reject[i] & ab$passed_ss[i])
expect_null(quiet(ancombc(cts, groups = 'diet', data = meta, split = S, cpus = 1))$passed_ss)
expect_error(ancombc_global(ab), 'is a split result', fixed = TRUE)
expect_error(ancombc2(cts, groups = 'diet', data = meta, bias_counts = unname(cts), split = S), 'must both have sample names')
bc <- quiet(ancombc2(cts, groups = 'diet', data = meta, bias_counts = cts, sensitivity = FALSE, split = S, cpus = 1))
expect_equal(bc$p_value, ab$p_value)

# MaAsLin 3: its two models are one family; all coefficients of MaAsLin 2.
m3 <- quiet(maaslin3(cts, ~ diet + age, meta, split = S, cpus = 1))
p  <- c(ifelse(is.na(m3$q_abundance), NA, m3$p_abundance), ifelse(is.na(m3$q_prevalence), NA, m3$p_prevalence))
expect_equal(c(m3$q_abundance, m3$q_prevalence)[!is.na(p)], p.adjust(p[!is.na(p)], 'BH'))
expect_equal(m3$p_adjusted[!is.na(m3$p_value)], p.adjust(m3$p_value[!is.na(m3$p_value)], 'BH'))
expect_true(all(m3$reject[m3$reject_abundance %in% TRUE]) && any(m3$reject_abundance, na.rm = TRUE))
expect_true(any(grepl('^All ', m3$reason) | is.na(m3$reason)))
m2 <- quiet(maaslin2(cts, ~ diet + age, meta, split = S, cpus = 1))
expect_equal(m2$p_adjusted[!is.na(m2$p_value)], p.adjust(m2$p_value[!is.na(m2$p_value)], 'BH'))
expect_identical(m2$reason[m2[[S]] == 'gut' & m2$feature == 'F14' & m2$covariate == 'dietb'], 'Filtered: it varies too little in this level.')

# corncob: its two models, each a family; its own reasons.
cc <- quiet(corncob(cts, groups = 'diet', data = meta, phi_formula = ~ diet, variability = TRUE, split = S, cpus = 1))
i  <- cc$covariate == 'dietb'
expect_equal(cc$phi_p_adjusted[i], p.adjust(cc$phi_p_value[i], 'BH'))
expect_identical(cc$phi_reject[i], ifelse(is.na(cc$reject[i]), NA, !is.na(cc$phi_p_adjusted[i]) & cc$phi_p_adjusted[i] < 0.05))
expect_identical(sum(names(cc) == 'reason'), 1L)
expect_null(quiet(corncob(cts[, 1:4], groups = 'diet', data = meta, split = S, cpus = 1))$phi_p_value)

# The other methods: each level's own result, stacked. (All of it is checked in
# the validation tier.)
few <- cts[, 1:5]
for (id in c('deseq2_lrt', 'dirmult_lm', 'edger_exact', 'limma', 'limma_voom', 'metagenomeseq_zig', 'rademu')) {
  f <- function (m, x, ...) quiet(do.call(id, c(list(x, groups = 'diet', data = m, cpus = 1), if (id == 'dirmult_lm') list(n_draws = 4), list(...))))
  r <- f(meta, few, split = S)
  k <- site == 'oral'
  expect_equal(bare(split_level(r, 'oral')), bare(f(meta[k, ], few[k, ])), info = id)
  expect_equal(sum(r[[S]] == 'oral') * 3L, nrow(r), info = id)
}


# Methods whose decisions can't be pooled. ====

an <- quiet(ancom(cts, 'diet', meta, split = S, cpus = 1))
expect_identical(attr(an, 'split')$adjust, 'level')
expect_identical(an$reject[an[[S]] == 'gut'], quiet(ancom(here('gut')[[1]], 'diet', here('gut')[[2]], cpus = 1))$reject)
expect_error(ancom(cts, 'diet', meta, split = S, split_adjust = 'all'), 'ancom() decides within each level', fixed = TRUE)
expect_silent(quiet(ancom(cts, 'diet', meta, split = S, split_adjust = 'level', cpus = 1)))
expect_error(plot(an), 'no plot that shows every level: take one out with split_level()', fixed = TRUE)
expect_error(plot_dotchart(an), "can't show a split result", fixed = TRUE)
fa <- quiet(fastancom(cts, groups = 'diet', data = meta, split = S, cpus = 1))
expect_equal(fa$p_adjusted[!is.na(fa$p_value)], p.adjust(fa$p_value[!is.na(fa$p_value)], 'BH'))
expect_identical(fa$reject[fa[[S]] == 'gut'], quiet(fastancom(here('gut')[[1]], groups = 'diet', data = here('gut')[[2]], cpus = 1))$reject)
tx <- paste0('k__K;p__P', rep(1:3, length.out = D), ';g__', colnames(cts))
le <- quiet(lefse(cts, 'diet', meta, taxonomy = tx, n_bootstraps = 4, split = S, cpus = 1))
k  <- here('skin')
expect_equal(bare(split_level(le, 'skin')), bare(quiet(lefse(k[[1]], 'diet', k[[2]], taxonomy = tx[colnames(cts) %in% colnames(k[[1]])], n_bootstraps = 4, cpus = 1))))
i  <- grepl('^Absent', le$reason)
expect_true(any(grepl('F5$', le$feature[i])) && !anyNA(le$rank[i]) && all(endsWith(le$feature[i], le$clade[i])))
expect_error(lefse(cts, 'diet', meta, taxonomy = TRUE, split = S), 'needs a taxonomy table')
is <- quiet(indicator_species(cts, 'diet', meta, permutations = 19, split = S, cpus = 1))
expect_identical(attr(is, 'permutation'), 'free')
expect_true('Its best combination is every group, which has no test.' %in% is$reason)
expect_warning(indicator_species(cts, 'diet', meta, max_order = 1, permutations = 19, p_adjust = 'holm', split = S, cpus = 1), 'With 19 permutations, p-values are known to 0.05 at best')


# Levels and features that can't be tested; other comparisons. ====

m5 <- meta
m5$diet[site == 'oral'] <- 'a'
bad <- quiet(linda(cts, ~ diet + age, m5, term = 'diet', split = S, cpus = 1))
i   <- bad[[S]] == 'oral'
expect_identical(sum(i), as.integer(2 * D))                                  # every feature and coefficient of the others
expect_true(all(is.na(bad$p_value[i])) && all(!is.na(bad$reason[i])))
expect_equal(bad$p_adjusted[bad$covariate == 'age'], p.adjust(bad$p_value[bad$covariate == 'age'], 'BH'))
expect_identical(quiet(edger(cts, groups = 'diet', data = m5, split = S, cpus = 1))$reason[1], NA_character_)
fl <- quiet(edger(cbind(cts, rare = rep(c(1L, 0L, 0L), 20)), groups = 'diet', data = meta, split = S, cpus = 1))
expect_identical(unique(fl$reason[fl$feature == 'rare']), 'Filtered: too few counts in this level.')
expect_identical(da_ttest(cts, 'diet', meta, norm = 'none', split = S, cpus = 1)$reason[14], 'It could not be tested in this level.')

# Another reference in one level; other pairs in a test of two groups.
m6 <- meta
m6$dose[site == 'skin' & m6$dose == 'hi'] <- 'lo'
expect_warning(r6 <- linda(cts, groups = 'dose', data = m6, split = S, cpus = 1),
               "In 1 of the 3 levels of 'Body Site' ('skin'), the coefficients of 'dose' are differences from 'lo', as 'hi' has no samples there", fixed = TRUE)
expect_warning(da_ttest(cts, 'dose', m6, norm = 'log', pseudocount = 1, split = S, cpus = 1),
               "compare different groups: 'hi' with all others in 'gut', 'oral'; 'lo' with all others in 'skin'", fixed = TRUE)
expect_null(attr(quiet(da_ttest(cts, 'dose', m6, split = S, cpus = 1)), 'contrast'))
expect_silent(metagenomeseq(cts + 1, 'dose', m6, contrast = c('mid', 'lo'), split = S, cpus = 1))
expect_warning(metagenomeseq(cts + 1, 'dose', with_col('dose', ifelse(site == 'gut' & meta$dose == 'hi', 'mid', ifelse(site != 'gut' & meta$dose == 'lo', 'mid', meta$dose))), split = S, cpus = 1),
               "'mid' with 'lo' in 'gut'|'lo' with 'mid' in 'gut'")
expect_silent(suppressMessages(da_lm(cts, ~ dose, m6, by = 'terms', split = S, cpus = 1)))          # no coefficients

# da_table(), and what else reads a result.
dt1 <- da_table(li)
expect_identical(names(dt1), c(S, 'feature', 'covariate', 'effect', 'p_value', 'p_adjusted', 'reject', 'reason'))
expect_identical(dt1$p_adjusted, li$p_adjusted)
expect_error(plot_volcano(dt1), 'has every level of "Body Site"', fixed = TRUE)
expect_error(log_ratio_features(li), '`x` is a split result, with 3 levels', fixed = TRUE)
expect_error(da_sensitivity(cts, 'linda', 'diet', meta, split = S), 'da_sensitivity() takes no `split`', fixed = TRUE)
for (p in c('forest', 'rank', 'effect')) expect_error(get(paste0('plot_', p))(res), 'use plot_volcano(), plot_ma()', fixed = TRUE, info = p)

out <- function (x, ...) paste(capture.output(print(x, n = 2, width = 250, ...)), collapse = '\n')
o   <- out(res)
for (s in c('# Welch t-test', '# Split by Body Site: 3 levels', 'P-values adjusted by Benjamini-Hochberg over the 3 levels.',
            '2 of the 42 rows are of features that their level lacks', 'da_lm(counts, ~ diet * `Body Site`, data).'))
  expect_true(grepl(s, o, fixed = TRUE), info = s)
expect_true(grepl('linda(counts, ~ diet * `Body Site` + age, data)', out(li), fixed = TRUE))
expect_true(grepl('+ (1 | subj), data)', out(pr), fixed = TRUE))
expect_true(grepl('* `Body Site` + batch, data)', out(st), fixed = TRUE))
expect_true(grepl('Decided within each level: ANCOM counts', out(an), fixed = TRUE))
expect_true(grepl('`reject` is not decided by `p_adjusted`', out(fa), fixed = TRUE))
expect_true(grepl('Model means', out(lm1), fixed = TRUE) && grepl('F-tests of all the contrasts together', out(ed), fixed = TRUE))
expect_true(grepl('Likelihood-ratio tests of all the contrasts', out(quiet(edger_lrt(cts, groups = 'dose', data = meta, split = S, cpus = 1))), fixed = TRUE))
expect_false(grepl('F-tests', out(fl), fixed = TRUE))                                               # of one contrast, the same again
one <- cts
one[site == 'skin', 'F13'] <- 1L
expect_true(grepl('1 of the 42 rows is of a feature that its level lacks', out(quiet(da_ttest(one, 'diet', meta, split = S, cpus = 1))), fixed = TRUE))
expect_true(grepl('Benjamini-Hochberg over all the levels', methods_text(li)[['text']], fixed = TRUE))


# Volcano and MA plots in panels. ====

# Every string that text() draws, its lines joined.
words <- function (expr, w = 9, h = 7) {
  grDevices::pdf(NULL, w, h)
  tryCatch({
    grDevices::dev.control('enable')
    force(expr)
    out <- unlist(lapply(grDevices::recordPlot()[[1]], function (op) {
      a <- as.list(op[[2]])
      if (identical(a[[1]]$name, 'C_text') && !identical(a[[9]], 'white')) as.character(a[[3]])
    }))
  }, finally = grDevices::dev.off())
  gsub('\n', ' ', out, fixed = TRUE)
}
has <- function (w, s) any(grepl(s, w, fixed = TRUE))

w <- words(plot(li))
expect_true(all(c('gut', 'oral', 'skin', '-log10(adjusted p)', 'diet = b', 'Volcano plot of LinDA, Split by Body Site') %in% w))
expect_true(has(w, ' of 12 significant') && has(w, 'P-values adjusted by Benjamini-Hochberg over the 3 levels'))
named <- function (w) length(unique(grep('^F[0-9]+$', w, value = TRUE)))
expect_true(named(w) >= 1L && named(w) <= 3L)
expect_identical(named(words(plot_volcano(li, labels = 0))), 0L)
grDevices::pdf(NULL)
plot_volcano(quiet(linda(cts, ~ age, meta, split = S, cpus = 1)))                                     # nothing found: alpha's line is still there
expect_true(par('usr')[4] >= -log10(0.05))
grDevices::dev.off()
expect_true('age' %in% words(plot_ma(li, covariate = 'age')))
expect_true(has(words(plot_volcano(li, panels = 'gut')), 'features differentially abundant'))        # one level: an ordinary plot
expect_true('a vs all others' %in% words(plot(res)))
expect_true('mid vs lo' %in% words(plot_ma(quiet(da_wilcoxon(cts, 'dose', meta, contrast = c('mid', 'lo'), split = S, cpus = 1)))))
expect_true(has(words(plot(ab)), ' robust'))
expect_error(plot_volcano(li, covariate = 'nope'), '`covariate` must be one of')

# The coefficient that most levels have; a level without it says so.
expect_identical(ns$split_covariate(r6)$covariate, 'dosemid')
sc <- ns$split_covariate(r6, 'doselo')
expect_identical(sc$skip, c(NA, NA, 'No coefficient "doselo" in this level.'))
expect_true(has(words(plot(r6, covariate = 'doselo')), 'No coefficient "doselo" in this level.'))
expect_true(has(words(plot(r6)), 'dose = mid'))
expect_true(all(is.na(ns$split_covariate(bad, 'age')$skip)))

# Each method's plots draw on one page.
for (r in list(res, li, lm1, f1, ed, de, dt, ab, m2, m3, cc, fa)) for (p in attr(r, '.mieco')$plots)
  expect_silent({ grDevices::pdf(NULL); get(paste0('plot_', p))(r); grDevices::dev.off() }, info = paste(attr(r, 'method'), p))

# Names in a panel: within it, clear of each other, the first that have room.
grDevices::pdf(NULL, 4, 4)
plot(0:1, 0:1)
nm <- function (...) { grDevices::dev.control('enable'); plot(0:1, 0:1); ns$panel_point_labels(...)
  unlist(lapply(grDevices::recordPlot()[[1]], function (op) { a <- as.list(op[[2]]); if (identical(a[[1]]$name, 'C_text') && !identical(a[[9]], 'white')) a[[3]] })) }
expect_identical(nm(c(0, 0.02, 1, NA, 0.5), c(0, 0, 1, 1, 0.5), c('one', 'two', 'three', 'none', 'four'), 3), c('one', 'three', 'four'))
expect_true(grepl('...', nm(0.5, 0.5, strrep('long name ', 30), 1), fixed = TRUE))
grDevices::dev.off()


# The schema. ====

expect_identical(mieco_schema('linda')$split, list(max_columns = 1L, adjust = TRUE, plots = list(volcano = 'panels', ma = 'panels')))
expect_identical(mieco_schema('ancom')$split[1:2], list(max_columns = 1L, adjust = FALSE))
expect_identical(length(mieco_schema('lefse')$split$plots), 0L)
expect_true(mieco_schema('da_test')$split$adjust)
expect_true(mieco_resolve('edger_exact', list(groups = 'dose', split = S), meta)$ok)
expect_false(mieco_resolve('edger_exact', list(groups = 'dose'), meta)$ok)
expect_false(mieco_resolve('corncob', list(groups = 'diet', phi_formula = '~ batch', split = 'batch'), meta)$ok)
expect_silent(mieco_check('plot_volcano', list(panels = 'gut', labels = 2), kind = li))
options(op)

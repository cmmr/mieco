# The rule for missing metadata (?mieco_missing): samples with NA in a
# variable the call uses are left out, with one warning of class
# mieco_na_dropped, the input subset too, and the number of samples used
# reported. Checked against the same call on the complete samples, for each
# wrapper family, and the exceptions' errors (class mieco_na_error).

set.seed(42)
cnt <- matrix(
  rpois(16 * 6, 20), 16, 6,
  dimnames = list(paste0('S', 1:16), paste0('F', 1:6)) )
cnt[1:8, 1] <- cnt[1:8, 1] + 30
meta <- data.frame(
  row.names = rownames(cnt),
  g   = rep(c('a', 'b'), 8),
  g3  = rep(c('a', 'b', 'c', 'a'), 4),
  ph  = round(rnorm(16, 7, 0.5), 2),
  age = round(runif(16, 20, 60)),
  st  = rep(1:4, each = 4),
  stringsAsFactors = FALSE )
mna <- meta
mna$g[c(3, 10)] <- NA
mna$ph[5]       <- NA
keep_g  <- !is.na(mna$g)
keep_gp <- !is.na(mna$g) & !is.na(mna$ph)
dm      <- bray(cnt)


# The warning: its class, fields and message; and the result of `expr`.
na_warning <- function (expr) {
  w <- NULL
  r <- withCallingHandlers(expr, mieco_na_dropped = function (cnd) {
    w <<- cnd
    invokeRestart('muffleWarning') })
  list(result = r, warning = w)
}



#--------------------------------------------------
# The warning and its fields.
#--------------------------------------------------
x <- na_warning(permanova(dm, 'g', mna, permutations = 99, seed = 1, cpus = 1))
w <- x$warning
expect_inherits(w, c('mieco_na_dropped', 'mieco_warning', 'warning', 'condition'))
expect_identical(w$samples, c('S3', 'S10'))
expect_identical(w$columns, 'g')
expect_identical(w$n_dropped, 2L)
expect_identical(w$n_used, 14L)
expect_identical(
  conditionMessage(w),
  "2 samples with a missing value (NA) in `data` column 'g' were left out: 'S3', 'S10'. 14 samples remain." )

# Exactly one warning, even with several columns.
ws <- character(0)
withCallingHandlers(
  permanova(dm, ~ g + ph, mna, permutations = 9, cpus = 1),
  warning = function (cnd) { ws <<- c(ws, conditionMessage(cnd)); invokeRestart('muffleWarning') })
expect_identical(length(ws), 1L)
expect_true(grepl("`data` columns 'g', 'ph' were left out: 'S3', 'S5', 'S10'. 13 samples remain.", ws, fixed = TRUE))

# Values given directly are named by argument; their sample names come from `dm`.
x <- na_warning(permdisp(dm, mna$g, permutations = 9, cpus = 1))
expect_identical(x$warning$columns, 'groups')
expect_true(grepl('in `groups` were left out', conditionMessage(x$warning), fixed = TRUE))
expect_identical(x$result$n_samples, 14L)

# A column of `data` and an argument given as values.
x <- na_warning(permanova(dm, 'g', mna, strata = c(NA, meta$st[-1]), permutations = 9, cpus = 1))
expect_identical(x$warning$columns, c('g', 'strata'))
expect_identical(x$warning$samples, c('S1', 'S3', 'S10'))
expect_true(grepl("`data` column 'g' and `strata`", conditionMessage(x$warning), fixed = TRUE))

# Unused columns of `data` don't matter.
expect_silent(permanova(dm, 'g3', mna, permutations = 9, cpus = 1))

# A factor's NA level is a value, not a missing one.
fna <- meta
fna$g <- addNA(factor(mna$g))
expect_silent(permanova(dm, 'g', fna, permutations = 9, cpus = 1))

# Every sample missing, or a permutations matrix: an error.
mall <- meta
mall$g <- NA
e <- tryCatch(permanova(dm, 'g', mall, permutations = 9, cpus = 1), error = function (e) e)
expect_inherits(e, c('mieco_na_error', 'mieco_input_error', 'mieco_error', 'error'))
expect_identical(e$arg, 'data')
expect_identical(e$columns, 'g')
perms <- t(replicate(5, sample(16)))
e <- tryCatch(permanova(dm, 'g', mna, permutations = perms, cpus = 1), error = function (e) e)
expect_inherits(e, 'mieco_na_error')
expect_identical(e$arg, 'permutations')
expect_identical(e$samples, c('S3', 'S10'))



#--------------------------------------------------
# dist_test(): the same as on the complete samples.
#--------------------------------------------------
dk  <- bray(cnt[keep_g, ])
dkp <- bray(cnt[keep_gp, ])
core <- function (r) r[c('statistic', 'p_value', 'z', 'n_perm', 'n_samples')]

for (test in c('permanova', 'anosim', 'mrpp', 'permdisp')) {
  r1 <- suppressWarnings(dist_test(dm, test, 'g', mna, permutations = 99, seed = 1, cpus = 1))
  r2 <- dist_test(dk, test, 'g', meta[keep_g, ], permutations = 99, seed = 1, cpus = 1)
  expect_identical(core(r1), core(r2), info = test)
  expect_identical(r1$n_samples, 14L, info = test)
  expect_identical(as.data.frame(r1)$n_samples, 14L, info = test)
}

# With `given`: both columns count.
r1 <- suppressWarnings(dist_test(dm, 'permanova', 'g', mna, given = 'ph', permutations = 99, seed = 1, cpus = 1))
r2 <- dist_test(dkp, 'permanova', 'g', meta[keep_gp, ], given = 'ph', permutations = 99, seed = 1, cpus = 1)
expect_identical(core(r1), core(r2))
expect_identical(r1$n_samples, 13L)

# Mantel tests: `y` or `given` a column with NA.
keep_p <- !is.na(mna$ph)
r1 <- suppressWarnings(mantel(dm, 'ph', mna, permutations = 99, seed = 1, cpus = 1))
r2 <- mantel(bray(cnt[keep_p, ]), 'ph', meta[keep_p, ], permutations = 99, seed = 1, cpus = 1)
expect_identical(core(r1), core(r2))
r1 <- suppressWarnings(mantel_partial(dm, 'age', 'ph', mna, permutations = 99, seed = 1, cpus = 1))
r2 <- mantel_partial(bray(cnt[keep_p, ]), 'age', 'ph', meta[keep_p, ], permutations = 99, seed = 1, cpus = 1)
expect_identical(core(r1), core(r2))
expect_identical(r1$n_samples, 15L)

# Distances as `y` are subset too, by name.
yd <- euclidean(cnt)
r1 <- suppressWarnings(mantel(dm, yd, strata = c(1, NA, rep(1:2, 7)), permutations = 99, seed = 1, cpus = 1))
r2 <- mantel(bray(cnt[-2, ]), euclidean(cnt[-2, ]), strata = c(1, rep(1:2, 7)), permutations = 99, seed = 1, cpus = 1)
expect_identical(core(r1), core(r2))

# Several distance matrices (mirkat()).
r1 <- suppressWarnings(mirkat(list(dm, jaccard(cnt)), 'ph', mna, permutations = 99, seed = 1, cpus = 1))
r2 <- mirkat(list(bray(cnt[keep_p, ]), jaccard(cnt[keep_p, ])), 'ph', meta[keep_p, ], permutations = 99, seed = 1, cpus = 1)
expect_identical(core(r1), core(r2))



#--------------------------------------------------
# dist_ord() and count_ord(): fewer rows.
#--------------------------------------------------
o1 <- suppressWarnings(dist_ord(dm, 'dbrda', 'g', mna))
o2 <- dist_ord(dk, 'dbrda', 'g', meta[keep_g, ])
expect_equal(o1, o2)
expect_identical(rownames(o1), rownames(cnt)[keep_g])
expect_warning(dist_ord(dm, 'capda', 'g', mna, permutations = 9), class = 'mieco_na_dropped')

o1 <- suppressWarnings(count_ord(cnt, 'rda', 'g', mna, given = 'ph'))
o2 <- count_ord(cnt[keep_gp, ], 'rda', 'g', meta[keep_gp, ], given = 'ph')
expect_equal(o1, o2)
expect_identical(nrow(o1), 13L)

o1 <- suppressWarnings(count_ord(cnt[, 1:3], 'lda', 'g', mna))
o2 <- count_ord(cnt[keep_g, 1:3], 'lda', 'g', meta[keep_g, ])
expect_equal(o1, o2)

# Samples on columns (margin = 2), and a sparse table.
o1 <- suppressWarnings(count_ord(t(cnt), 'cca', 'g', mna, margin = 2L))
o2 <- count_ord(cnt[keep_g, ], 'cca', 'g', meta[keep_g, ])
expect_equal(no_mieco(o1), no_mieco(o2))   # the history keeps `margin`
expect_identical(attr(o1, '.mieco')$history[[1]]$args$margin, 2L)
sp <- slam_like <- structure(
  list(i = row(cnt)[cnt > 0], j = col(cnt)[cnt > 0], v = cnt[cnt > 0],
       nrow = nrow(cnt), ncol = ncol(cnt), dimnames = dimnames(cnt)),
  class = 'simple_triplet_matrix' )
o1 <- suppressWarnings(count_ord(sp, 'rda', 'g', mna))
o2 <- count_ord(cnt[keep_g, ], 'rda', 'g', meta[keep_g, ])
expect_equal(o1, o2)



#--------------------------------------------------
# alpha_test(): n_samples, and the same values. (The complete samples'
# values come from the subset counts: `a[-4]` would be plain numbers,
# without the metric's name.)
#--------------------------------------------------
a <- shannon(cnt)
r1 <- suppressWarnings(alpha_test(a, 'kruskal', 'g3', within(mna, g3[4] <- NA)))
r2 <- alpha_test(shannon(cnt[-4, ]), 'kruskal', 'g3', meta[-4, ])
expect_equal(r1, r2)
expect_identical(attr(r1, 'n_samples'), 15L)

r1 <- suppressWarnings(alpha_test(a, 'lm', 'g', mna, given = 'ph'))
r2 <- alpha_test(shannon(cnt[keep_gp, ]), 'lm', 'g', meta[keep_gp, ], given = 'ph')
expect_equal(r1, r2)
expect_identical(attr(r1, 'n_samples'), 13L)

x <- na_warning(alpha_wilcoxon(a, 'g', mna))
expect_identical(x$warning$samples, c('S3', 'S10'))
expect_identical(attr(x$result, 'n_samples'), 14L)

# Unnamed values: samples by position.
x <- na_warning(alpha_ttest(unname(a), mna$g))
expect_identical(x$warning$samples, c(3L, 10L))
expect_identical(attr(x$result, 'n_samples'), 14L)



#--------------------------------------------------
# da_test(): n_samples, and the same results.
#--------------------------------------------------
for (test in c('wilcoxon', 'ttest', 'linda', 'ancombc', 'dirmult_ttest', 'edger_exact')) {
  r1 <- suppressWarnings(da_test(cnt, test, 'g', mna, cpus = 1))
  r2 <- da_test(cnt[keep_g, ], test, 'g', meta[keep_g, ], cpus = 1)
  expect_equal(r1, r2, info = test)
  expect_identical(attr(r1, 'n_samples'), 14L, info = test)
}
r1 <- suppressWarnings(da_test(cnt, 'lm', 'g', mna, given = 'ph', cpus = 1))
r2 <- da_test(cnt[keep_gp, ], 'lm', 'g', meta[keep_gp, ], given = 'ph', cpus = 1)
expect_equal(r1, r2)
expect_identical(attr(r1, 'n_samples'), 13L)

# `data` without row names: matched by position, and subset with the counts.
mpos <- mna
rownames(mpos) <- NULL
r1 <- suppressWarnings(da_test(cnt, 'wilcoxon', 'g', mpos, cpus = 1))
r2 <- da_test(cnt[keep_g, ], 'wilcoxon', 'g', meta[keep_g, ], cpus = 1)
expect_equal(r1, r2)

# A random intercept's grouping variable counts too.
mr <- meta
mr$subject <- rep(paste0('p', 1:8), 2)
mr$subject[7] <- NA
x <- na_warning(alpha_lm(a, ~ g + (1 | subject), mr))
expect_identical(x$warning$columns, 'subject')
expect_identical(x$warning$samples, 'S7')



#--------------------------------------------------
# Other functions that follow the rule.
#--------------------------------------------------
expect_warning(simper(cnt, 'g', mna, permutations = 9, cpus = 1), class = 'mieco_na_dropped')
expect_warning(core_features(cnt, 'g', mna), class = 'mieco_na_dropped')
expect_warning(bioenv(dm, ~ ph + age, mna), class = 'mieco_na_dropped')
r <- suppressWarnings(varpart(dm, ~ ph, ~ age, data = mna, permutations = 0))
expect_warning(varpart(dm, ~ ph, ~ age, data = mna, permutations = 0), class = 'mieco_na_dropped')
expect_warning(forward_select(dm, ~ ph + age, mna, permutations = 9, cpus = 1), class = 'mieco_na_dropped')
expect_warning(cross_assoc(cnt[, 1:3], meta['age'], given = mna['ph']), class = 'mieco_na_dropped')

# A formula's `.` stands for every other column, so a missing value in any of
# them counts, whatever the function: the same result as with the columns
# named, but for the history and what it keeps of the formula's text.
mdot <- mna[c('g', 'ph', 'age')]
mdot$g <- factor(mdot$g)
expect_identical(formula_columns(age ~ ., names(mdot)), c('age', 'g', 'ph'))
expect_identical(formula_columns(~ ph + ., names(mdot)), c('ph', 'g', 'age'))
expect_identical(formula_columns(~ ph + nothing, names(mdot)), 'ph')
expect_identical(formula_columns(. ~ ph, names(mdot)), 'ph')
calls <- list(
  alpha_lm   = function (f, d) alpha_lm(a, f, d),
  alpha_clme = function (f, d) alpha_clme(a, f, d, term = 'g', n_bootstraps = 9),
  da_lm      = function (f, d) da_lm(cnt, f, d),
  rda        = function (f, d) rda(cnt, data = d, formula = f),
  dbrda      = function (f, d) dbrda(dm, data = d, formula = f),
  permanova  = function (f, d) permanova(dm, data = d, formula = f, permutations = 19, seed = 1),
  mirkat     = function (f, d) mirkat(dm, 'g', d, formula = f, permutations = 19, seed = 1),
  linda      = function (f, d) linda(cnt, f, d),
  ancombc    = function (f, d) ancombc(cnt, f, d),
  deseq2     = function (f, d) deseq2(cnt, f, d),
  corncob    = function (f, d) corncob(cnt, f, d),
  bioenv     = function (f, d) bioenv(dm, d[-1L], if ('.' %in% all.vars(f)) f else ~ ph + age),
  forward    = function (f, d) forward_select(dm, f, d, permutations = 19, seed = 1),
  backward   = function (f, d) backward_select(a, f, d),
  alpha_test = function (f, d) alpha_test(a, 'lm', 'g', d, formula = f),
  split      = function (f, d) da_lm(cnt, f, d, split = meta$g3 == 'a') )
for (nm in names(calls)) {
  one <- na_warning(calls[[nm]](~ ., mdot))
  two <- na_warning(calls[[nm]](~ g + ph + age, mdot))
  expect_identical(one$warning$samples, if (nm == 'bioenv') 'S5' else c('S3', 'S5', 'S10'), info = nm)
  expect_identical(one$warning$columns, if (nm == 'bioenv') 'ph' else c('g', 'ph'), info = nm)
  expect_identical(lapply(as.data.frame(one$result), c), lapply(as.data.frame(two$result), c), info = nm)
}
# The core has the same rule.
mdot$day <- as.Date('2026-01-01') + mdot$age
cases <- unlist(lapply(list(~ ., ~ ph + ., ~ . - g, g ~ ., '~ .', ~ .^2, ~ . + nothing, ~ log(.), ~ . + (1 | g)), function (f) list(
  c('alpha_lm', list(x = a), list(formula = f)), c('backward_select', list(x = a), list(formula = f)), c('alpha_clme', list(x = a), list(formula = f, term = 'g', n_bootstraps = 9)),
  c('da_lm', list(counts = cnt), list(formula = f)), c('linda', list(counts = cnt), list(formula = f)), c('ancombc', list(counts = cnt), list(formula = f)), c('corncob', list(counts = cnt), list(formula = '~ g', phi_formula = if (is.character(f)) f else `environment<-`(f, globalenv()))),
  c('rda', list(counts = cnt), list(formula = f)), c('dbrda', list(dm = dm), list(formula = f)), c('permanova', list(dm = dm), list(formula = f, permutations = 19)),
  c('mirkat', list(dm = dm), list(groups = 'g', formula = f, permutations = 19)), c('bioenv', list(dm = dm), list(formula = f)), c('varpart', list(x = dm), list(~ g, f, permutations = 0)) )), recursive = FALSE)
names(cases) <- paste(vapply(cases, `[[`, '', 1L), seq_along(cases))
expect_identical(native_differ(lapply(cases, function (k) c(k, list(data = mdot[c('g', 'ph', 'age')])))), character(0))
expect_identical(native_differ(lapply(cases, function (k) c(k, list(data = mdot[c('ph', 'age', 'day')])))), character(0))
mdot$day <- NULL
# (As R's own model frames have it, a column taken out again counts too.)
expect_identical(na_warning(alpha_lm(a, ~ . - g, mdot))$warning$samples, c('S3', 'S5', 'S10'))

# assembly_processes(): from the counts, or from the given betaNTI and
# RC_bray (distances, or square matrices), the same as on the complete
# samples.
tr <- read_tree('((F1:1,F2:1):1,((F3:1,F4:1):1,(F5:1,F6:1):1):1);')
r  <- na_warning(assembly_processes(cnt, tr, groups = 'g', data = mna, n_draws = 9))
expect_identical(r$warning$samples, c('S3', 'S10'))
expect_identical(no_mieco(r$result), no_mieco(assembly_processes(cnt[keep_g, ], tr, groups = 'g', data = meta[keep_g, ], n_draws = 9)))
bn <- beta_nti(cnt, tr, n_draws = 9)
rc <- raup_crick_bray(cnt, n_draws = 9)
sub  <- function (d) stats::as.dist(as.matrix(d)[keep_g, keep_g])
full <- assembly_processes(beta_nti = sub(bn), rc_bray = sub(rc), groups = 'g', data = meta[keep_g, ])
expect_identical(no_mieco(na_warning(assembly_processes(beta_nti = bn, rc_bray = rc, groups = 'g', data = mna))$result), no_mieco(full))
expect_identical(no_mieco(na_warning(assembly_processes(beta_nti = as.matrix(bn), rc_bray = as.matrix(rc), groups = 'g', data = mna))$result),
                 no_mieco(full))



#--------------------------------------------------
# The exceptions: an error of class mieco_na_error.
#--------------------------------------------------
na_error <- function (expr) tryCatch(expr, mieco_na_error = function (e) e)

lm_meta <- data.frame(
  subject = rep(paste0('p', 1:8), each = 2),
  state   = rep(1:2, 8),
  shannon = a )
lm_meta$subject[4] <- NA
e <- na_error(first_differences('shannon', 'subject', 'state', lm_meta))
expect_inherits(e, c('mieco_na_error', 'mieco_input_error', 'mieco_error'))
expect_identical(e$samples, 'S4')
expect_identical(e$columns, 'subject')

bmeta <- meta
bmeta$batch <- rep(c('x', 'y'), each = 8)
bmeta$batch[2] <- NA
e <- na_error(combat(cnt, 'batch', data = bmeta))
expect_inherits(e, 'mieco_na_error')
expect_identical(e$arg, 'batch')
expect_identical(e$samples, 'S2')

e <- na_error(qmp_scale(cnt, c(NA, rep(1e6, 15))))
expect_inherits(e, 'mieco_na_error')
expect_identical(e$arg, 'load')

# envfit(): na.rm = TRUE (the default) leaves the sample out with the
# classed warning, as na_rule(); na.rm = FALSE refuses it.
ord <- pcoa(dm)
e <- na_error(envfit(ord, mna['ph'], na.rm = FALSE, permutations = 9, cpus = 1))
expect_inherits(e, 'mieco_na_error')
r <- na_warning(envfit(ord, mna['ph'], permutations = 9, cpus = 1))
expect_identical(r$warning$samples, rownames(mna)[is.na(mna$ph)])
expect_identical(r$warning$columns, 'ph')
expect_true(grepl("in `data` column 'ph' was left out", conditionMessage(r$warning), fixed = TRUE))

e <- na_error(procrustes_test(ord, pcoa(euclidean(cnt)), strata = c(NA, meta$st[-1]), permutations = 9))
expect_inherits(e, 'mieco_na_error')
expect_identical(e$arg, 'strata')

e <- na_error(moran_i(mna$ph, euclidean(cbind(1:16, meta$age)), permutations = 9))
expect_inherits(e, 'mieco_na_error')
expect_identical(e$samples, 5L)

e <- na_error(dbmem(cbind(x = 1:16, y = c(3, NA, 1:14))))
expect_inherits(e, 'mieco_na_error')

bm <- rep(c('x', 'y'), each = 8)
bm[3] <- NA
e <- na_error(mmuphin(cnt, bm))
expect_inherits(e, 'mieco_na_error')
expect_identical(e$samples, 'S3')

e <- na_error(decontam(cnt, neg = rep(c(TRUE, FALSE), 8), batch = bm, cpus = 1))
expect_inherits(e, 'mieco_na_error')
expect_identical(e$arg, 'batch')
expect_identical(e$samples, 'S3')

vd <- data.frame(subject = rep(paste0('p', 1:8), each = 2), state = rep(1:2, 8), shannon = a)
vd$state[6] <- NA
# volatility() leaves the sample out (it pairs no samples), as with the
# values given directly; first_distances() refuses it.
r <- na_warning(volatility('shannon', 'subject', 'state', data = vd, n_bootstraps = 10))
expect_identical(r$warning$columns, 'state')
expect_identical(r$warning$samples, 'S6')
expect_identical(no_mieco(r$result), no_mieco(volatility('shannon', 'subject', 'state', data = vd[-6, ], n_bootstraps = 10)))
r <- na_warning(volatility(vd$shannon, vd$subject, vd$state, n_bootstraps = 10))
expect_identical(r$warning$columns, 'states')
expect_identical(no_mieco(r$result), no_mieco(volatility(vd$shannon[-6], vd$subject[-6], vd$state[-6], n_bootstraps = 10)))
e <- na_error(volatility('shannon', 'subject', 'state', data = vd[6, ]))
expect_inherits(e, 'mieco_na_error')
e <- na_error(first_distances(dm, vd$subject, vd$state))
expect_identical(e$samples, 'S6')
expect_identical(e$arg, 'states')



#--------------------------------------------------
# na_rule() itself, on the inputs it reads.

# Inputs that disagree on the number of samples: left to the function.
e <- list2env(list(x = cnt, ord = cnt[1:4, ], g = mna$g))
expect_null(na_rule(e, c('x', 'ord'), 'g'))
# A dist whose size doesn't match its length, or a non-square matrix as
# distances: unread.
e <- list2env(list(dm = structure(1:4, Size = 3L, class = 'dist'), g = c('a', NA, 'b')))
expect_null(na_rule(e, 'dm', 'g'))
e <- list2env(list(dm = matrix(1, 3, 4), g = c('a', NA, 'b')))
expect_null(na_rule(e, 'dm', 'g'))

# A square matrix of distances; `data` as a named vector.
sq  <- as.matrix(dm)
e   <- list2env(list(dm = sq, data = stats::setNames(mna$g, rownames(cnt)), groups = 'group'))
w   <- na_warning(na_rule(e, 'dm', 'groups'))
expect_identical(e$dm, sq[keep_g, keep_g])
expect_identical(e$data, stats::setNames(mna$g[keep_g], rownames(cnt)[keep_g]))

# Distances as a per-sample argument, matched by name.
e <- list2env(list(dm = dm, other = dm, g = mna$g))
w <- na_warning(na_rule(e, 'dm', c('g', 'other')))
expect_identical(attr(e$other, 'Labels'), rownames(cnt)[keep_g])
ud <- dm; attr(ud, 'Labels') <- NULL
e <- list2env(list(dm = dm, other = ud, g = mna$g))
w <- na_warning(na_rule(e, 'dm', c('g', 'other')))
expect_identical(attr(e$other, 'Size'), sum(keep_g))
# Several distance matrices (mirkat()); one sample left.
e <- list2env(list(dm = list(dm, dm), g = replace(rep(NA, 16), 1, 'a')))
w <- na_warning(na_rule(e, 'dm', 'g'))
expect_identical(attr(e$dm[[2]], 'Size'), 1L)
expect_identical(length(e$dm[[1]]), 0L)

# Count tables of other kinds, on either margin.
if (requireNamespace('slam', quietly = TRUE)) {
  st <- slam::as.simple_triplet_matrix(t(cnt))
  e  <- list2env(list(counts = st, margin = 2L, g = mna$g))
  w  <- na_warning(na_rule(e, 'counts', 'g'))
  expect_identical(as.matrix(e$counts), t(cnt)[, keep_g])
}
rb <- structure(list(counts = t(cnt), metadata = NULL), class = 'rbiom')
e  <- list2env(list(x = rb, g = mna$g))
w  <- na_warning(na_rule(e, 'x', 'g', margin = 2L))
expect_identical(unname(as.matrix(e$x)), unname(t(cnt)[, keep_g]))
# Blocks of count tables (diablo()), their margin from the function.
e <- list2env(list(counts = list(a = cnt, b = cnt), margin = 1L, g = mna$g))
w <- na_warning(na_rule(e, 'counts', 'g'))
expect_identical(e$counts$b, cnt[keep_g, ])
e <- list2env(list(counts = list(a = cnt, b = cnt), g = mna$g))
w <- na_warning(na_rule(e, 'counts', 'g', margin = 1L))
expect_identical(e$counts$b, cnt[keep_g, ])

# A permutations matrix can't follow one sample left out, or two.
e <- list2env(list(dm = dm, g = replace(meta$g, 2, NA), permutations = matrix(1:16, 1)))
expect_error(na_rule(e, 'dm', 'g'), 'but 1 has a missing value', class = 'mieco_na_error')
e <- list2env(list(dm = dm, g = mna$g, permutations = matrix(1:16, 1)))
expect_error(na_rule(e, 'dm', 'g'), 'but 2 have a missing value', class = 'mieco_na_error')

# (Build tier. The validation tier's tests/full/validation/test-result_contract.r has the rest.)

# What every result gives a program that builds on mieco (such as atima):
# a methods sentence with references, a title, a history that re-runs the
# call, and a table from as.data.frame(). One block per gap that atima
# reported when building its pages (the item numbers are its report's).

set.seed(11)
rc_counts <- matrix(
  stats::rnbinom(30 * 40, mu = 30, size = 0.6), 30, 40,
  dimnames = list(sprintf('S%02d', 1:30), sprintf('OTU%02d', 1:40)) )
rc_counts[, 1:5] <- rc_counts[, 1:5] + 50L
rc_meta <- data.frame(
  row.names = rownames(rc_counts),
  site      = rep(c('gut', 'skin', 'oral'), each = 10),
  sex       = rep(c('F', 'M'), 15),
  ph        = seq(5, 8, length.out = 30),
  stringsAsFactors = FALSE )
rc_rare <- rarefy(rc_counts, depth = min(rowSums(rc_counts)), seed = 1)


#------------------------------------------------------------------------------
# Item 2: hill_standardize() describes standardization.
#------------------------------------------------------------------------------
local({
  hs  <- hill_standardize(rc_rare[1:4, ], n_bootstraps = 2)
  txt <- methods_text(hs)[['text']]
  expect_true(grepl('Hill numbers were standardized to a common sample coverage', txt, fixed = TRUE))
  expect_false(grepl('Interpolated and extrapolated', txt, fixed = TRUE))
  hs  <- hill_standardize(rc_rare[1:4, ], depth = 100, n_bootstraps = 2)
  expect_true(grepl('to a common sequencing depth', methods_text(hs)[['text']], fixed = TRUE))
})


#------------------------------------------------------------------------------
# Item 4: a history records the arguments `...` passes to a method, so that
# it re-runs the call.
#------------------------------------------------------------------------------
local({
  ds <- da_sensitivity(rc_counts, 'da_wilcoxon', groups = 'sex', data = rc_meta, pseudocount = c(0.5, 1))
  h  <- attr(ds, '.mieco')$history
  st <- h[[length(h)]]
  expect_identical(st$fn, 'da_sensitivity')
  expect_identical(st$args$groups, 'sex')
  expect_identical(st$args$pseudocount, c(0.5, 1))
  expect_true(all(c('counts', 'data') %in% st$omitted))

  # Re-running from the history gives the same result.
  again <- do.call(da_sensitivity, c(list(rc_counts), st$args, list(data = rc_meta)))
  expect_identical(as.data.frame(again), as.data.frame(ds))

  # mantel_regression()'s unnamed distance matrices are inputs.
  mr <- mantel_regression(bray(rc_rare), jaccard(rc_rare), permutations = 9, seed = 1)
  h  <- attr(mr, '.mieco')$history
  expect_true(length(h[[length(h)]]$inputs) >= 1L)
})


#------------------------------------------------------------------------------
# Item 5: core_abundance() returns a result, as core_features() does.
#------------------------------------------------------------------------------
local({
  ca <- core_abundance(rc_rare, prevalence = 0.8)
  expect_true(is_mieco(ca, 'core_abundance') && is_mieco(ca, 'alpha'))
  expect_identical(attr(ca, '.mieco')$fn, 'core_abundance')
  expect_identical(vapply(attr(ca, '.mieco')$history, `[[`, '', 'fn'), c('rarefy', 'core_abundance'))
  expect_identical(names(ca), rownames(rc_rare))
  expect_true(grepl('core features', methods_text(ca)[['text']], fixed = TRUE))
  # Sample values: alpha_test() takes them.
  expect_true(is_mieco(alpha_test(ca, 'alpha_kruskal', 'site', rc_meta), 'alpha_test'))
  expect_identical(mieco_schema('core_abundance')$returns$kind, c('core_abundance', 'alpha'))
})


#------------------------------------------------------------------------------
# Item 6: a table's columns are named for what they hold, with the samples'
# or features' ids as a column, not for the call that made them.
#------------------------------------------------------------------------------
local({
  a  <- shannon(rc_rare)
  d  <- as.data.frame(a)
  expect_identical(names(d), c('sample', 'shannon'))
  expect_identical(d$sample, rownames(rc_rare))
  expect_identical(rownames(d), as.character(seq_len(nrow(d))))
  ad <- as.data.frame(alpha_div(rc_rare, 'simpson'))
  expect_identical(names(ad)[[1]], 'sample')
  expect_false(any(grepl('(', names(ad), fixed = TRUE)))
  lr <- as.data.frame(log_ratio(rc_rare, 'OTU01', 'OTU02', pseudocount = 1))
  expect_identical(names(lr)[[1]], 'sample')
  expect_identical(ncol(lr), 2L)
  # In data.frame() and cbind(): one column, as before.
  df <- data.frame(shannon = a, site = rc_meta$site)
  expect_identical(names(df), c('shannon', 'site'))
  expect_identical(df$shannon, unname(alpha_plain(a)))
  expect_identical(rownames(df), names(a))
  expect_identical(names(cbind(rc_meta, shannon = a)), c(names(rc_meta), 'shannon'))
  # Ordination scores: a sample column, then the axes.
  o <- as.data.frame(pcoa(bray(rc_rare)))
  expect_identical(names(o)[[1]], 'sample')
  expect_identical(o$sample, rownames(rc_rare))
  # Zero patterns.
  zp <- zero_pattern(rc_counts)
  expect_identical(names(as.data.frame(zp)), c('sample', 'pattern'))
  expect_true(all(c('pattern', 'n_samples') %in% names(as.data.frame(zp, part = 'patterns'))))
  # Test tables: plain column names, no backticks in the terms.
  meta <- rc_meta; meta$`Body Site` <- meta$site
  p  <- permanova(bray(rc_rare), ~ `Body Site` + ph, meta, by = 'terms', permutations = 9, seed = 1)
  tb <- as.data.frame(p, part = 'table')
  expect_true(all(c('term', 'df', 'sum_sq', 'r_squared', 'f', 'p_value') %in% names(tb)))
  expect_true('Body Site' %in% tb$term)
  # Pairwise PERMANOVA on a column whose name has a space.
  pp <- permanova(bray(rc_rare), ~ `Body Site`, meta, permutations = 9, seed = 1, pairwise = TRUE)
  expect_identical(nrow(as.data.frame(pp, part = 'pairwise')), 3L)
  # The methods text.
  expect_identical(names(as.data.frame(methods_text(p))), c('key', 'text'))
})


#------------------------------------------------------------------------------
# Items 7 and 8: distances as a table of pairs.
#------------------------------------------------------------------------------
local({
  d  <- bray(rc_rare[1:5, ])
  pd <- as.data.frame(d)
  expect_identical(names(pd), c('item1', 'item2', 'bray'))
  expect_identical(nrow(pd), 10L)
  expect_identical(pd$item1[1:4], rep('S01', 4))
  expect_identical(pd$item2[1:4], c('S02', 'S03', 'S04', 'S05'))
  expect_equal(pd$bray[[2]], as.matrix(d)['S03', 'S01'])
  # Feature associations: their p values per pair too.
  fa <- feature_assoc(rc_rare[, 1:5], method = 'rho_p')
  fd <- as.data.frame(fa)
  expect_identical(names(fd)[1:2], c('item1', 'item2'))
  expect_identical(nrow(fd), 10L)
  expect_identical(names(fd)[[3]], 'rho_p')
  # beta_partition(): sample pairs and each component.
  bp <- as.data.frame(beta_partition(rc_rare[1:4, ]))
  expect_identical(names(bp)[1:2], c('item1', 'item2'))
  expect_identical(nrow(bp), 6L)
  expect_identical(ncol(bp), 5L)
  expect_identical(bp$item1[[1]], 'S01')
})


#------------------------------------------------------------------------------
# Item 9: nodf() is one row.
#------------------------------------------------------------------------------
local({
  nd <- as.data.frame(nodf(rc_rare > 0))
  expect_identical(nrow(nd), 1L)
  expect_identical(ncol(nd), length(nodf(rc_rare > 0)))
  bm <- as.data.frame(beta_partition_multi(rc_rare))
  expect_identical(nrow(bm), 1L)
})


#------------------------------------------------------------------------------
# Items 10 and 11: results of several tables have parts, listed by
# result_parts() and the schema's `returns`.
#------------------------------------------------------------------------------
local({
  rf <- random_forest(rc_rare, rc_meta$site, n_trees = 50, seed = 1)
  expect_identical(result_parts(rf)[[1]], 'importance')
  for (p in result_parts(rf)) {
    d <- as.data.frame(rf, part = p)
    expect_true(is.data.frame(d) && nrow(d) > 0L, info = p)
  }
  expect_identical(as.data.frame(rf), as.data.frame(rf, part = 'importance'))
  expect_identical(names(as.data.frame(rf))[[1]], 'feature')
  expect_true(all(c('observed', 'predicted', 'n') %in% names(as.data.frame(rf, part = 'confusion'))))
  rn <- random_forest(rc_rare, rc_meta$ph, n_trees = 50, seed = 1)
  expect_false('confusion' %in% result_parts(rn))
  expect_true(is.data.frame(as.data.frame(rn)))

  # A part the result does not have.
  expect_error(as.data.frame(rf, part = 'nope'), 'has no part "nope"')
  expect_error(as.data.frame(bray(rc_rare), part = 'scores'), 'leave `part` out')

  # Longitudinal results.
  lm <- data.frame(
    subject = rep(sprintf('p%d', 1:10), each = 3),
    time    = rep(1:3, 10),
    group   = rep(c('a', 'b'), each = 15),
    shannon = alpha_plain(shannon(rc_rare)) )
  v <- volatility('shannon', 'subject', 'time', groups = 'group', data = lm)
  expect_true(length(result_parts(v)) >= 2L)
  for (p in result_parts(v)) expect_true(is.data.frame(as.data.frame(v, part = p)), info = p)
  fv <- feature_volatility(rc_rare[, 1:10], 'subject', 'time', data = lm, n_trees = 20, seed = 1)
  expect_identical(result_parts(fv)[[1]], 'features')
  for (p in result_parts(fv)) expect_true(is.data.frame(as.data.frame(fv, part = p)), info = p)
  pr <- principal_response_curves(rc_rare[, 1:10], 'group', 'time', data = lm, permutations = 0)
  expect_identical(result_parts(pr)[[1]], 'coefficients')
  for (p in result_parts(pr)) expect_true(is.data.frame(as.data.frame(pr, part = p)), info = p)

  # The schema lists the parts.
  expect_identical(mieco_schema('random_forest')$returns$parts,
                   c('importance', 'predictions', 'performance', 'confusion', 'roc'))
  expect_identical(mieco_schema('volatility')$returns$parts, c('means', 'trajectories', 'global'))
  expect_null(mieco_schema('bray')$returns$parts)
})


#------------------------------------------------------------------------------
# Item 13: plot_ternary()'s `fill` is a number, and features mode needs a
# grouping of exactly three levels.
#------------------------------------------------------------------------------
local({
  p <- Filter(function (p) p$name == 'fill', mieco_schema('plot_ternary')$params)[[1]]
  expect_identical(p$type, 'number')
  expect_identical(p$default, 0)
  p <- Filter(function (p) p$name == 'fill', mieco_schema('plot_scatter')$kinds$ord$args)[[1]]
  expect_identical(p$default, 0)

  meta <- rc_meta
  meta$two <- rep(c('a', 'b'), 15)
  expect_silent(mieco_check('plot_ternary', list(groups = 'site'), meta))
  expect_error(mieco_check('plot_ternary', list(groups = 'two'), meta),
               '`groups` must have exactly 3 levels when `parts` is not given')
  expect_error(mieco_check('plot_ternary', list(), meta), '`groups` must have exactly 3 levels')
  expect_silent(mieco_check('plot_ternary', list(parts = c('OTU01', 'OTU02', 'OTU03'), groups = 'two'), meta))
  # Without `data`, a column name can't be counted: left to the function.
  expect_silent(mieco_check('plot_ternary', list(groups = 'two')))
  # As the data say it, from JSON.
  info <- list(columns = list(g = list(class = 'categorical', levels = c('a', 'b'))))
  expect_error(mieco_check('plot_ternary', list(groups = 'g'), info), 'exactly 3 levels')
})


#------------------------------------------------------------------------------
# Item 17: a wrapper's arguments are checked against the method chosen.
#------------------------------------------------------------------------------
local({
  meta <- rc_meta
  meta$subj <- rep(sprintf('p%d', 1:10), 3)
  chk <- function (...) mieco_check(..., data = meta)
  expect_error(chk('da_test', list(test = 'da_wilcoxon', groups = 'sex', given = 'ph')),
               '`da_wilcoxon` takes one variable, `groups`, and no `given`', class = 'mieco_input_error')
  expect_silent(chk('da_test', list(test = 'da_lm', groups = 'sex', given = 'ph')))
  expect_error(chk('da_test', list(test = 'deseq2', formula = '~ sex + (1 | subj)')), 'takes no random effects')
  expect_silent(chk('da_test', list(test = 'linda', formula = '~ sex + (1 | subj)')))
  expect_error(chk('da_test', list(test = 'linda', formula = '~ sex + (ph | subj)')), 'random intercept')
  expect_silent(chk('da_test', list(test = 'da_lm', formula = '~ sex + (ph | subj)')))
  expect_silent(chk('da_test', list(test = 'da_wilcoxon', formula = '~ sex')))
  expect_error(chk('da_test', list(test = 'da_wilcoxon', formula = '~ sex + ph')), 'one variable only')
  expect_error(chk('dist_test', list(test = 'anosim', groups = c('sex', 'site'))), 'not several')
  expect_error(chk('dist_ord', list(method = 'pcoa', groups = 'sex')), 'takes no `groups`')
  # As the functions do.
  expect_error(da_test(rc_counts, 'da_wilcoxon', 'sex', meta, given = 'ph'), class = 'mieco_input_error')
})


#------------------------------------------------------------------------------
# Item 18: da_sensitivity()'s `...` takes several values, or TRUE, for the
# settings the method chosen can vary, and one value for the others.
#------------------------------------------------------------------------------
local({
  expect_error(mieco_check('da_sensitivity', list(test = 'deseq2', pseudocount = TRUE)),
               'has no argument `pseudocount`', class = 'mieco_input_error')
  expect_error(mieco_check('da_sensitivity', list(test = 'edger', zeros = TRUE)), 'has no argument `zeros`')
  expect_silent(mieco_check('da_sensitivity', list(test = 'limma', groups = 'g', zeros = TRUE)))
  expect_silent(mieco_check('da_sensitivity', list(test = 'limma', groups = 'g', zeros = c('mult', 'gbm'))))
  expect_silent(mieco_check('da_sensitivity', list(test = 'deseq2', groups = 'g', norm = c('tmm', 'css'))))
  expect_silent(mieco_check('da_sensitivity', list(test = 'dirmult_ttest', groups = 'g', scale_sd = c(0, 1))))
  expect_error(mieco_check('da_sensitivity', list(test = 'da_ttest', groups = 'g', alpha = c(0.05, 0.1))), 'at most 1 value')
  expect_error(mieco_check('da_test', list(test = 'limma', zeros = c('mult', 'gbm'))), 'at most 1 value')
  # `zeros` and the pseudocount: alternatives, in the methods' rules.
  expect_error(mieco_check('da_ttest', list(groups = 'sex', zeros = 'mult', pseudocount = 1), data = rc_meta), '`pseudocount`')
  expect_silent(mieco_check('da_ttest', list(groups = 'sex', zeros = 'mult'), data = rc_meta))
  f  <- list_da_tests('func')
  both <- names(f)[vapply(f, function (x) all(c('pseudocount', 'zeros') %in% names(formals(x))), logical(1))]
  expect_identical(sort(DA_PSEUDOCOUNT_ZEROS), sort(both))
})


#------------------------------------------------------------------------------
# Item 19: a choice whose default is NULL describes NULL, which a form
# offers as one more option.
#------------------------------------------------------------------------------
local({
  p <- Filter(function (p) p$name == 'test', mieco_schema('alpha_power')$params)[[1]]
  expect_identical(p$default, 'auto')
  expect_true(is.character(p$auto) && grepl('t-test for two groups', p$auto, fixed = TRUE))
})


#------------------------------------------------------------------------------
# Item 20: assoc_network_compare()'s counts go to the networks' method.
#------------------------------------------------------------------------------
local({
  p <- Filter(function (p) p$name == 'counts', mieco_schema('assoc_network_compare')$params)[[1]]
  expect_true(grepl('association method', p$note, fixed = TRUE))
})


#------------------------------------------------------------------------------
# Item 22: a sample the C code refuses is named, not numbered.
#------------------------------------------------------------------------------
local({
  cz <- rc_counts
  cz[12, ] <- 0L
  for (t in c('edger', 'limma_voom', 'edger_exact', 'edger_lrt')) {
    e <- tryCatch(suppressWarnings(da_test(cz, t, 'sex', rc_meta)), error = identity)
    expect_inherits(e, 'mieco_input_error', info = t)
    expect_true(grepl('^Sample "S12" has no counts', conditionMessage(e)), info = t)
    expect_identical(e$samples, 'S12', info = t)
  }
  # Size factors (DESeq2's, CSS) already named it: now an input error too.
  e <- tryCatch(suppressWarnings(da_test(cz, 'deseq2', 'site', rc_meta)), error = identity)
  expect_inherits(e, 'mieco_input_error')
  expect_identical(e$samples, 'S12')
  # Other errors pass through unchanged.
  e <- tryCatch(c_sample_error(stop('Something else'), 'S1'), error = identity)
  expect_identical(conditionMessage(e), 'Something else')
  expect_false(inherits(e, 'mieco_input_error'))
  e <- tryCatch(c_sample_error(stop('Sample 3 has no counts'), c('a', 'b')), error = identity)
  expect_identical(conditionMessage(e), 'Sample 3 has no counts')
})


#------------------------------------------------------------------------------
# Item 23: the pseudocount "auto" chose is said plainly, in a message
# classed with its value.
#------------------------------------------------------------------------------
local({
  z <- rc_counts
  z[1, 1] <- 0L
  w <- tryCatch(aitchison(z), mieco_auto = identity)
  expect_inherits(w, 'message')
  expect_identical(w[c('fn', 'arg', 'value')], list(fn = 'aitchison', arg = 'pseudocount', value = min(z[z > 0]) / 2))
  m <- conditionMessage(w)
  expect_identical(m, 'pseudocount = 0.5: half the smallest value above zero.')
  expect_silent(aitchison(z, pseudocount = 1))
})


#------------------------------------------------------------------------------
# Item 25: the schema refuses mirkat with more than 2 groups, and
# mantel_regression with no formula.
#------------------------------------------------------------------------------
local({
  d <- schema_data(rc_meta)
  expect_error(mieco_check('mirkat', list(groups = 'site'), rc_meta), 'at most 2')
  expect_silent(mieco_check('mirkat', list(groups = 'sex'), rc_meta))
  expect_error(mieco_check('dist_test', list(test = 'mirkat', groups = 'site'), rc_meta), 'at most 2')
  expect_silent(mieco_check('dist_test', list(test = 'permanova', groups = 'site'), rc_meta))
  # `...` (more distances) is R-only, so mieco_check() can't know whether
  # the R side gives it: the rule is in the schema, and the function
  # refuses a call with neither.
  r <- Filter(function (r) identical(r$any_of, c('...', 'formula')), mieco_schema('mantel_regression')$rules)
  expect_identical(length(r), 1L)
  expect_silent(mieco_check('mantel_regression', list(formula = '~ ph'), rc_meta))
  expect_error(mantel_regression(bray(rc_rare)), 'formula', class = 'mieco_input_error')
})


#------------------------------------------------------------------------------
# Item 26: sourcetracker() leaves out sinks shallower than `sink_depth`,
# with a warning.
#------------------------------------------------------------------------------
local({
  src <- c(rep(c('gut', 'skin'), each = 10), rep(NA, 10))
  d   <- sort(rowSums(rc_counts)[21:30])
  sd  <- as.integer(d[[3]])               # two sinks are shallower
  low <- names(d)[1:2]
  w <- tryCatch(sourcetracker(rc_counts, src, depth = NULL, sink_depth = sd, n_restarts = 2L, n_burnin = 5L), warning = identity)
  expect_inherits(w, 'mieco_sinks_dropped')
  expect_identical(sort(w$samples), sort(low))
  x <- suppressWarnings(sourcetracker(rc_counts, src, depth = NULL, sink_depth = sd, n_restarts = 2L, n_burnin = 5L))
  expect_identical(sort(rownames(x)), sort(setdiff(rownames(rc_counts)[21:30], low)))
  expect_error(
    sourcetracker(rc_counts, src, depth = NULL, sink_depth = max(d) + 1L),
    'Every sink has fewer than', class = 'mieco_input_error' )
})

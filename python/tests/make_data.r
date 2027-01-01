# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Writes python/tests/data/: small tables, and result files made from them by
# the command line of the R package installed (plans/cli.md). Each result file
# holds the call that made it, which test_parity.py runs again in Python.
#
#   Rscript python/tests/make_data.r
#
# Run it again when a result of the R package or the format of its files
# changes; the files are committed.

library(mieco)

here <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE))
dir  <- file.path(dirname(normalizePath(here)), 'data')
unlink(dir, recursive = TRUE)
dir.create(dir)
setwd(dir)
# (What the files say of the run that wrote them: when, with what and for how long. Told, so that a file is the same
# until its result changes.)
Sys.setenv(SOURCE_DATE_EPOCH = '1700000000', MIECO_STEP_ENVIRONMENT = '{"made":"by make_data.r"}', MIECO_STEP_DURATION = '1.5')

run <- function (...) {
  words  <- c(...)
  status <- system2(system.file('exec', 'mieco', package = 'mieco'), shQuote(words))
  if (status != 0L) stop('status ', status, ': mieco ', paste(words, collapse = ' '))
}
# The result of `fn` as <name>.moxi. (These tables have their samples in rows,
# where the command line looks for them in columns.)
result <- function (name, fn, ...)
  run(fn, ..., if ('--counts' %in% c(...)) c('--samples', 'rows'), '--result', paste0(name, '.moxi'))
# The same for a table with its samples in columns and `margin = 2`, for which
# the command line has no flag: made here, with the call that it stands for.
turned <- function (name, fn, file, ...) {
  x <- t(as.matrix(utils::read.delim(file, row.names = 1L, check.names = FALSE, encoding = 'UTF-8')))
  x <- do.call(fn, c(list(t(x), margin = 2L), list(...)))
  mieco:::cli_result_write(x, list(
    mieco_call = 1, mieco_version = as.character(utils::packageVersion('mieco')), fn = fn,
    inputs = list(counts = list(file = file)), args = c(list(margin = 2), list(...)) ), paste0(name, '.moxi'))
}
# Written byte by byte: write.table() would write UTF-8 as the locale has it.
table_file <- function (x, file) {
  cells <- rbind(c('', colnames(x)), cbind(rownames(x), vapply(as.data.frame(x), as.character, character(nrow(x)))))
  cells[is.na(cells)] <- 'NA'
  con <- file(file, 'wb')
  on.exit(close(con))
  writeLines(enc2utf8(apply(cells, 1L, paste, collapse = '\t')), con, useBytes = TRUE)
}


#------------------------------------------------------------------------------
# Inputs.
#------------------------------------------------------------------------------
otus    <- paste0('OTU', 1:7)
samples <- c('Saliva', 'Gums', 'Nose', 'Stool', 'S 5', 'S\u00e9', 'S7', 'S8')
# Fixed numbers, not R's generator, whose stream could change.
m <- matrix((1:56 * 7919L) %% 101L, 8, 7, dimnames = list(samples, otus))
m[m > 60L] <- 0L
table_file(m, 'counts.tsv')
table_file(t(m), 'turned.tsv')
table_file(m / 7, 'decimals.tsv')
# 50 samples have 1,225 distances.
table_file(matrix((1:200 * 104729L) %% 97L, 50, 4, dimnames = list(paste0('s', 1:50), otus[1:4])), 'many.tsv')

meta <- data.frame(
  site = c('a', 'b', 'a', 'b', 'a', 'b', 'a', 'b'), dose = c(1, 2.5, NA, 4, 5, 6, 7, 8),
  day = c(1:7, NA), used = c(TRUE, FALSE, NA, TRUE, TRUE, FALSE, TRUE, TRUE), row.names = samples )
table_file(meta, 'meta.tsv')

newick <- '(((OTU1:0.5,OTU2:0.25):0.125,OTU3:1.1):0.3,((OTU4:0.7,OTU5:0.2):0.4,(OTU6:0.6,OTU7:0.9):0.35):0.45);'
writeLines(newick, 'tree.nwk')
# The same as a result file, for programs that don't read Newick.
mieco:::cli_result_write(read_tree(newick), list(fn = 'read_tree'), 'tree.moxi')


#------------------------------------------------------------------------------
# Alpha diversity: every metric.
#------------------------------------------------------------------------------
schema <- mieco_schema()
for (e in schema) {
  if (!identical(e$returns$kind, 'alpha') || !is.null(e$wrapper$methods)) next
  params <- vapply(e$params, `[[`, '', 'name')
  if (!'counts' %in% params || e$fn %in% c('alpha_div', 'alpha_div_rarefied')) next
  result(e$fn, e$fn, '--counts', 'counts.tsv', if ('tree' %in% params) c('--tree', 'tree.nwk'))
}
result('alpha_div',        'alpha_div', '--counts', 'counts.tsv', '--metric', 'simpson')
result('alpha_div-tree',   'alpha_div', '--counts', 'counts.tsv', '--metric', 'MPD', '--tree', 'tree.nwk')
turned('shannon-turned',   'shannon',   'turned.tsv')
result('shannon-decimals', 'shannon',   '--counts', 'decimals.tsv')
result('hill-q',           'hill',      '--counts', 'counts.tsv',   '--q', '1')


#------------------------------------------------------------------------------
# Distances: every metric. (Two that `counts` is not fit for, having samples
# that share no feature, or fewer than features, have a table of their own.)
#------------------------------------------------------------------------------
table_file(m[, 1:4] + 1L, 'positive.tsv')
own <- c(bhattacharyya = 'positive.tsv', mahalanobis_distance = 'positive.tsv')
for (fn in list_metrics('beta', val = 'id'))
  result(fn, fn, '--counts', if (fn %in% names(own)) own[[fn]] else 'counts.tsv',
         if ('tree' %in% names(formals(fn))) c('--tree', 'tree.nwk'))
result('beta_div',      'beta_div',  '--counts', 'counts.tsv', '--metric', 'bray')
result('beta_div-tree', 'beta_div',  '--counts', 'counts.tsv', '--metric', 'philr', '--tree', 'tree.nwk')
turned('bray-turned',   'bray',      'turned.tsv', norm = 'percent')
result('bray-decimals', 'bray',      '--counts', 'decimals.tsv')
result('bray-many',     'bray',      '--counts', 'many.tsv')
result('bray-pairs',    'bray',      '--counts', 'counts.tsv', '--pairs', '1', '9', '2', '--clust', 'false')
result('bray-average',  'bray',      '--counts', 'counts.tsv', '--clust', 'average')
result('bray-pcoa',     'bray',      '--counts', 'decimals.tsv', '--clust', 'pcoa')
result('jaccard-ward',  'jaccard',   '--counts', 'many.tsv', '--clust', 'ward.D2')   # Many ties.
result('unifrac-complete', 'weighted_unifrac', '--counts', 'counts.tsv', '--tree', 'tree.nwk', '--clust', 'complete')
result('bray-tmm',      'bray',      '--counts', 'counts.tsv', '--norm', 'TMM')
result('aitchison-given',     'aitchison',           '--counts', 'counts.tsv',   '--pseudocount', '0.5')
result('euclidean-log',       'euclidean',           '--counts', 'decimals.tsv', '--norm', 'log')
result('minkowski-power',     'minkowski',           '--counts', 'counts.tsv',   '--power', '3')
# Distances among the features, in place of a tree.
result('features',            'jaccard',             '--counts', 'turned.tsv')
result('mntd-taxa_dm',        'mntd',                '--counts', 'counts.tsv',   '--taxa_dm', 'features.moxi')
result('beta_mpd-taxa_dm',    'beta_mpd',            '--counts', 'counts.tsv',   '--taxa_dm', 'features.moxi', '--pairs', '4', '2', '2')
result('generalized-alpha',   'generalized_unifrac', '--counts', 'counts.tsv',   '--tree', 'tree.nwk', '--alpha', '1')


#------------------------------------------------------------------------------
# Tests of alpha diversity: metadata, groups of every type, pairs of samples,
# strata, and a split.
#------------------------------------------------------------------------------
ids     <- sprintf('P%02d', 1:24)
metrics <- cbind(shannon = ((1:24 * 7919L) %% 101L) / 16, observed = (1:24 * 31L) %% 9L, mine = ((1:24 * 53L) %% 47L) / 4)
rownames(metrics) <- ids
table_file(metrics, 'metrics.tsv')
cohort <- data.frame(
  two = rep(c('skin', 'gut'), 12), three = rep(c('b', 'a', 'c'), 8), dose = rep(c(10, 2.5), 12), day = rep(c(3L, 1L), each = 12), used = rep(c(TRUE, FALSE), 12),
  subject = rep(1:12, each = 2), block = rep(c('p', 'q', 'r'), each = 8), gap = replace(rep(c('x', 'y'), 12), c(2, 5), NA),
  `Body Site` = c(rep(c('\u00e9t\u00e9', '\u4e2d'), 11), '\u4e2d', '\u4e2d'), part = rep(c('left', 'right', 'none'), c(12, 11, 1)), row.names = ids, check.names = FALSE )
table_file(cohort[24:1, ], 'cohort.tsv')
test <- function (name, fn, ...) result(name, fn, '--x', 'metrics.tsv', '--data', 'cohort.tsv', ...)
for (fn in c('alpha_wilcoxon', 'alpha_ttest', 'alpha_kruskal')) {
  test(paste0(fn, '-two'),   fn, '--groups', 'two')
  test(paste0(fn, '-dose'),  fn, '--groups', 'dose')
  test(paste0(fn, '-used'),  fn, '--groups', 'used')
  test(paste0(fn, '-gap'),   fn, '--groups', 'gap')
  test(paste0(fn, '-site'),  fn, '--groups', 'Body Site')
  test(paste0(fn, '-pairs'), fn, '--groups', 'three', '--pairwise', 'true', '--p_adjust', 'BH')
  test(paste0(fn, '-split'), fn, '--groups', 'gap', '--split', 'part')
  test(paste0(fn, '-split_pairs'), fn, '--groups', 'three', '--pairwise', 'true', '--split', 'part', '--split_adjust', 'level')
  result(paste0(fn, '-alpha'), fn, '--x', 'shannon.moxi', '--data', 'meta.tsv', '--groups', 'site')
}
test('alpha_wilcoxon-subjects', 'alpha_wilcoxon', '--groups', 'two', '--subjects', 'subject', '--conf_level', '0.9')
test('alpha_wilcoxon-strata',   'alpha_wilcoxon', '--groups', 'two', '--strata', 'block', '--strata_method', 'van_elteren')
test('alpha_wilcoxon-contrast', 'alpha_wilcoxon', '--groups', 'three', '--contrast', 'b', 'a')
test('alpha_ttest-subjects',    'alpha_ttest',    '--groups', 'two', '--subjects', 'subject')
test('alpha_ttest-var_equal',   'alpha_ttest',    '--groups', 'two', '--var_equal', 'true')
test('alpha_kruskal-posthoc',   'alpha_kruskal',  '--groups', 'three', '--pairwise', 'true', '--posthoc', 'kruskal')
test('alpha_cor',               'alpha_cor',      '--groups', 'dose')
test('alpha_cor-pearson',       'alpha_cor',      '--groups', 'subject', '--method', 'pearson', '--conf_level', '0.8')
test('alpha_cor-split',         'alpha_cor',      '--groups', 'subject', '--split', 'block', '--p_adjust', 'BH')
test('alpha_power',             'alpha_power',    '--groups', 'two')
test('alpha_power-three',       'alpha_power',    '--groups', 'three', '--power', '0.8')
test('alpha_power-split',       'alpha_power',    '--groups', 'two', '--split', 'block', '--sizes', '5', '10')
result('alpha_power-effect',    'alpha_power',    '--effect_size', '0.5', '--power', '0.8')

# Letters of what came out of these.
result('letters',        'pairwise_letters', '--x', 'alpha_kruskal-pairs.moxi')
result('letters-mean',   'pairwise_letters', '--x', 'alpha_ttest-pairs.moxi', '--order_by', 'mean', '--alpha', '0.5')
result('letters-named',  'pairwise_letters', '--x', 'alpha_ttest-pairs.moxi', '--order_by', 'c', '--column', 'p_value', '--sweep', 'false')
result('letters-split',  'pairwise_letters', '--x', 'alpha_kruskal-split_pairs.moxi', '--alpha', '0.3')


#------------------------------------------------------------------------------
# Tests of features: norms, zeros replaced, and levels that lack a feature.
#------------------------------------------------------------------------------
gut <- matrix((1:(24 * 7) * 7919L) %% 31L, 24, 7, dimnames = list(ids, otus))
gut[gut < 6L]  <- 0L
gut[1:12, 2L] <- 0L
table_file(gut, 'gut.tsv')
da <- function (name, fn, ...) result(name, fn, '--counts', 'gut.tsv', '--data', 'cohort.tsv', ...)
for (fn in c('da_wilcoxon', 'da_ttest')) {
  da(fn,                      fn, '--groups', 'two')
  da(paste0(fn, '-gap'),      fn, '--groups', 'gap', '--norm', 'percent', '--p_adjust', 'holm')
  da(paste0(fn, '-contrast'), fn, '--groups', 'three', '--contrast', 'b', 'a', '--norm', 'tmm')
  da(paste0(fn, '-subjects'), fn, '--groups', 'two', '--subjects', 'subject', '--norm', 'rclr')
  da(paste0(fn, '-zeros'),    fn, '--groups', 'two', '--zeros', 'gbm')
  da(paste0(fn, '-split'),    fn, '--groups', 'two', '--split', 'part', '--pseudocount', '1')
  da(paste0(fn, '-split_zeros'), fn, '--groups', 'two', '--split', 'day', '--zeros', 'sq', '--split_adjust', 'level')
}
da('da_wilcoxon-strata',  'da_wilcoxon', '--groups', 'two', '--strata', 'block', '--strata_method', 'within', '--gfc_probs', '0.25', '0.75')
da('da_ttest-var_equal',  'da_ttest',    '--groups', 'day', '--var_equal', 'true', '--alpha', '0.5')


#------------------------------------------------------------------------------
# Models of counts: 20 features of 24 samples, one absent, one from some levels,
# and one with an outlier.
#------------------------------------------------------------------------------
reads <- matrix((1:(24 * 20) * 7919L) %% 61L, 24, 20, dimnames = list(ids, sprintf('T%02d', 1:20))) * rep(rep(c(1L, 3L, 20L, 2L), 5), each = 24)
reads[reads %% 5L == 0L] <- 0L
reads[, 4L]    <- 0L
reads[1:12, 6] <- 0L
reads[4L, 3L]  <- 9000L
table_file(reads, 'reads.tsv')
model <- function (name, fn, ...) result(name, fn, '--counts', 'reads.tsv', '--data', 'cohort.tsv', ...)
for (fn in c('deseq2', 'edger', 'edger_lrt', 'limma', 'limma_voom')) {
  model(fn,                      fn, '--groups', 'two')
  model(paste0(fn, '-model'),    fn, '--formula', '~ day + three', '--term', 'three', '--p_adjust', 'holm')
  model(paste0(fn, '-contrast'), fn, '--formula', '~ gap + three', '--term', 'three', '--contrast', 'c', 'b')
  model(paste0(fn, '-split'),    fn, '--groups', 'two', '--split', 'day')
}
model('deseq2-shrunk',      'deseq2',      '--groups', 'three', '--shrink', 'apeglm', '--norm', 'css', '--min_replicates', '3')
model('deseq2-threshold',   'deseq2',      '--groups', 'two', '--lfc_threshold', '1', '--alternative', 'greater', '--norm', 'gmpr', '--independent_filter', 'false')
model('deseq2_lrt',         'deseq2_lrt',  '--formula', '~ day + three', '--reduced', '~ day')
model('deseq2_lrt-default', 'deseq2_lrt',  '--groups', 'two', '--fit_type', 'mean', '--split', 'day')
model('edger-robust',       'edger',       '--groups', 'three', '--robust', 'true', '--filter', 'false')
model('edger_exact',        'edger_exact', '--groups', 'two')
model('edger_exact-pair',   'edger_exact', '--groups', 'three', '--contrast', 'a', 'c', '--norm', 'none', '--split', 'day')
model('limma-trend',        'limma',       '--groups', 'three', '--trend', 'true', '--norm', 'clr', '--zeros', 'czm')
model('limma_voom-span',    'limma_voom',  '--groups', 'two', '--span', '0.7', '--filter', 'false')
for (fn in c('metagenomeseq_zig', 'corncob', 'linda', 'maaslin2', 'fastancom', 'ancombc', 'ancombc2')) {
  model(paste0(fn, '-model'),  fn, '--formula', '~ day + three', '--term', 'three', '--p_adjust', 'holm')
  model(paste0(fn, '-split'),  fn, '--groups', 'two', '--split', 'day')
}
for (fn in c('metagenomeseq', 'ancom', 'lefse')) model(fn, fn, '--groups', 'two', '--split', 'day')
model('metagenomeseq_zig-default', 'metagenomeseq_zig', '--groups', 'three', '--df_method', 'default', '--css_offset', 'false')
model('corncob-lrt',        'corncob',     '--formula', '~ day', '--phi_formula', '~ two', '--lrt', 'true', '--variability', 'true')
model('corncob-draws',      'corncob',     '--groups', 'two', '--n_draws', '5', '--seed', '3')
model('linda-random',       'linda',       '--formula', '~ two + (1 | day)', '--zero_handling', 'imputation')
model('maaslin2-random',    'maaslin2',    '--formula', '~ two + (1 | day)', '--norm', 'clr', '--transform', 'none')
model('maaslin3',           'maaslin3',    '--formula', '~ two + day', '--n_draws', '20', '--seed', '4')
model('maaslin3-random',    'maaslin3',    '--formula', '~ two + (1 | day)', '--n_draws', '20')
model('maaslin3-split',     'maaslin3',    '--groups', 'two', '--split', 'day', '--n_draws', '20', '--warn_prevalence', 'false')
model('fastancom-zeros',    'fastancom',   '--groups', 'three', '--zeros', 'czm')
model('ancom-kruskal',      'ancom',       '--groups', 'three', '--sig_test', 'kruskal', '--pseudocount', '0.5')
model('ancombc-sensitive',  'ancombc',     '--groups', 'three', '--sensitivity', 'true', '--split', 'day')
model('lefse-subgroups',    'lefse',       '--groups', 'three', '--subgroups', 'two', '--min_subgroup', '2', '--alpha', '0.5', '--wilcoxon_alpha', '0.4', '--lda_threshold', '1')
result('ancombc2-three',    'ancombc2', '--counts', 'reads.tsv', '--data', 'cohort.tsv', '--groups', 'three')
for (fn in c('ancombc_global', 'ancombc_pairwise', 'ancombc_dunnett', 'ancombc_trend'))
  result(fn, fn, '--fit', 'ancombc2-three.moxi', '--alpha', '0.2', if (fn %in% c('ancombc_dunnett', 'ancombc_trend')) c('--n_bootstraps', '20'))
clades <- paste(rep(c('P1', 'P2'), 10), rep(paste0('C', 1:5), each = 4), c('G1', 'G2', rep('', 2), paste0('G', 5:20)), sep = ';')
model('lefse-taxonomy',     'lefse',       '--groups', 'two', '--taxonomy', clades, '--alpha', '0.5', '--wilcoxon', 'false', '--lda_threshold', '1')
model('structural_zeros',   'structural_zeros', '--groups', 'three', '--neg_lb', 'true')


#------------------------------------------------------------------------------
# Tables made of tables: norms, rarefying, loads, sums, filters, log ratios, zeros.
#------------------------------------------------------------------------------
tab <- function (name, fn, ...) result(name, fn, '--counts', 'gut.tsv', ...)
for (norm in c('percent', 'clr', 'tmm')) tab(paste0('normalize-', norm), 'normalize', '--norm', norm)
result('normalize-decimals', 'normalize', '--counts', 'decimals.tsv', '--norm', 'log')
turned('normalize-turned',   'normalize', 'turned.tsv', norm = 'hellinger')
tab('rarefy-auto',           'rarefy', '--seed', '3')
turned('rarefy-turned',      'rarefy', 'turned.tsv', depth = 60L)
turned('rarefy-coverage',    'rarefy', 'turned.tsv', coverage = 0.9, drop = FALSE)
tab('qmp_scale',             'qmp_scale',  '--load', 'dose', '--data', 'cohort.tsv')
tab('qmp_rarefy',            'qmp_rarefy', '--load', 'subject', '--data', 'cohort.tsv', '--seed', '11')
turned('count_rollup',       'count_rollup', 'turned.tsv', feature_groups = c('b', 'A', 'a', NA, 'b', 'Unassigned', 'A'))
tab('filter_features',       'filter_features', '--prevalence', '0.75', '--detection', '0.05')
tab('filter_features-other', 'filter_features', '--prevalence', '20', '--other', 'true')
tab('filter_features-names', 'filter_features', '--total', '0.1', '--value', 'names')
tab('percentile_norm',       'percentile_norm', '--groups', 'two', '--control', 'gut', '--batch', 'day', '--data', 'cohort.tsv', '--min_controls', '5')
tab('alr',                   'alr', '--denominator', 'OTU3')
tab('log_ratio',             'log_ratio', '--numerator', 'OTU1', '--denominator', 'OTU3', 'OTU5')
tab('log_ratio-many',        'log_ratio', '--numerator', 'OTU1', 'OTU2', 'OTU4', '--denominator', 'OTU6', 'OTU7', '--pseudocount', '0.5')
tab('balance',               'balance', '--numerator', 'OTU1', 'OTU2', '--denominator', 'OTU6')
tab('variation_array',       'variation_array')
tab('variation_array-order', 'variation_array', '--clust', 'average', '--pseudocount', '1')
tab('zero_pattern',          'zero_pattern')
tab('ilr',                   'ilr', '--pseudocount', '0.5')
tab('philr',                 'philr', '--tree', 'tree.nwk')
tab('philr-weights',         'philr', '--tree', 'tree.nwk', '--part_weights', 'enorm.x.gm.counts', '--ilr_weights', 'blw')
for (method in c('mult', 'czm', 'gbm', 'sq', 'bl')) tab(paste0('replace_zeros_', method), paste0('replace_zeros_', method))
tab('replace_zeros',         'replace_zeros', '--method', 'geom')


#------------------------------------------------------------------------------
# Ordinations: of a table and of distances, with a model and without, of two
# configurations, and splits.
#------------------------------------------------------------------------------
result('gut_dist', 'bray', '--counts', 'gut.tsv')
ord <- function (name, fn, ...) result(name, fn, '--counts', 'gut.tsv', '--data', 'cohort.tsv', ...)
dm  <- function (name, fn, ...) result(name, fn, '--dm', 'gut_dist.moxi', '--data', 'cohort.tsv', ...)
for (fn in c('pca', 'ca', 'dca')) {
  result(fn, fn, '--counts', 'gut.tsv')
  ord(paste0(fn, '-split'), fn, '--split', 'block', '--n_axes', '2')
}
result('pca-clr',         'pca',        '--counts', 'counts.tsv', '--norm', 'clr', '--scale', 'true')
result('log_ratio_features',    'log_ratio_features', '--x', 'pca.moxi', '--n', '2', '--axes', '2')
result('log_ratio_features-da', 'log_ratio_features', '--x', 'linda-model.moxi')
result('dpcoa',           'dpcoa',      '--counts', 'counts.tsv', '--tree', 'tree.nwk')
for (fn in c('rda', 'cca')) {
  ord(fn,                    fn, '--formula', '~ two + dose + Condition(day)', '--n_axes', '5')
  ord(paste0(fn, '-split'),  fn, '--groups', 'two', '--split', 'block')
  ord(paste0(fn, '-gap'),    fn, '--groups', 'gap')
}
for (fn in c('dbrda', 'capscale')) {
  dm(fn,                     fn, '--formula', '~ `Body Site` * day')
  dm(paste0(fn, '-split'),   fn, '--groups', 'two', '--split', 'day')
}
dm('capda',               'capda',      '--groups', 'three', '--strata', 'block', '--permutations', '19')
dm('capda-split',         'capda',      '--groups', 'two', '--split', 'day', '--permutations', '19')
dm('pcoa-cailliez',       'pcoa',       '--correction', 'cailliez', '--n_axes', '30')
dm('pcoa-split',          'pcoa',       '--split', 'part')
dm('nmds',                'nmds',       '--n_starts', '2')
dm('mds',                 'mds',        '--n_starts', '1', '--max_iters', '50', '--split', 'day')
result('procrustes',      'procrustes', '--ord', 'pca.moxi', '--target', 'gut_dist.moxi')
result('procrustes_test', 'procrustes_test', '--ord', 'pca.moxi', '--target', 'gut_dist.moxi', '--data', 'cohort.tsv', '--split', 'day', '--permutations', '99')
result('coinertia',       'coinertia',  '--x', 'gut_dist.moxi', '--y', '@pca.moxi', '--permutations', '19')
result('coinertia-names', 'coinertia',  '--x', 'pca.moxi', '--y', 'dose', 'day', 'subject', '--data', 'cohort.tsv', '--permutations', '19', '--split', 'two')
result('ord_biplot',       'ord_biplot', '--ord', 'pca.moxi', '--counts', 'gut.tsv')
result('ord_biplot-split', 'ord_biplot', '--ord', 'pcoa-split.moxi', '--counts', 'gut.tsv', '--norm', 'percent')


#------------------------------------------------------------------------------
# Linear and mixed models, selection, an ordered term, and variance
# partitioning.
#------------------------------------------------------------------------------
test('alpha_lm',             'alpha_lm', '--formula', '~ three * dose + day')
test('alpha_lm-groups',      'alpha_lm', '--groups', 'three', '--by', 'terms')
test('alpha_lm-onedf',       'alpha_lm', '--formula', '~ gap + `Body Site`', '--by', 'onedf', '--mu', '1', '--alternative', 'less')
test('alpha_lm-pairs',       'alpha_lm', '--formula', '~ three * subject + day', '--term', 'three', '--pairwise', 'true', '--at', '2', '9')
test('alpha_lm-trend',       'alpha_lm', '--formula', '~ two * poly(subject, 2)', '--term', 'two', '--trend', 'subject', '--at', '3')
test('alpha_lm-lrt',         'alpha_lm', '--formula', '~ three + dose', '--statistic', 'lrt', '--by', 'overall')
test('alpha_lm-mixed',       'alpha_lm', '--formula', '~ three + dose + (1 | subject)', '--by', 'onedf')
test('alpha_lm-wald',        'alpha_lm', '--formula', '~ three + dose + (1 | subject)', '--statistic', 'wald', '--reml', 'false')
test('alpha_lm-random',      'alpha_lm', '--formula', '~ three + (1 | subject)', '--by', 'random')
test('alpha_lm-split',       'alpha_lm', '--formula', '~ gap', '--split', 'block')
test('backward_select',      'backward_select', '--formula', '~ three * dose + day + (1 | subject)')
test('backward_select-aic',  'backward_select', '--formula', '~ three * dose + day', '--criterion', 'aic', '--keep', 'dose')
test('alpha_clme',           'alpha_clme', '--formula', '~ day + dose', '--term', 'day', '--n_bootstraps', '50')
test('alpha_clme-patterns',  'alpha_clme', '--groups', 'subject', '--patterns', 'umbrella', 'tree', '--nodes', '3', '5', '--n_bootstraps', '40', '--statistic', 'lrt', '--seed', '4')
test('alpha_clme-split',     'alpha_clme', '--groups', 'day', '--split', 'two', '--n_bootstraps', '100')
da('da_lm',                  'da_lm', '--formula', '~ two + dose')
da('da_lm-pairs',            'da_lm', '--formula', '~ three + day', '--term', 'three', '--pairwise', 'true', '--norm', 'percent', '--by', 'margin')
da('da_lm-mixed',            'da_lm', '--formula', '~ three + (1 | subject)', '--norm', 'log', '--pseudocount', '1')
da('da_lm-split',            'da_lm', '--groups', 'three', '--split', 'day', '--norm', 'percent')
vary <- function (name, ...) result(name, ..., '--x', 'gut.tsv', '--samples', 'rows', '--data', 'cohort.tsv')
vary('varpart',              'varpart', '--sets', 'who=two', 'who=three', 'when=day', '--norm', 'hellinger')
vary('varpart-cca',          'varpart', '--sets', 'who=two', 'who=three', 'when=day', 'dose=dose', '--chisquare', 'true', '--permutations', '19')
vary('varpart_hierarchical', 'varpart_hierarchical', '--sets', 'who=two', 'who=three', 'when=day', 'dose=subject', '--test_permutations', '29', '--seed', '3')
result('varpart-dist',       'varpart', '--x', 'gut_dist.moxi', '--data', 'cohort.tsv', '--sets', 'who=two', 'who=three', 'when=day')
result('gut-dbrda',          'dbrda', '--dm', 'gut_dist.moxi', '--data', 'cohort.tsv', '--formula', '~ three + day')
result('vif',                'vif', '--ord', 'gut-dbrda.moxi')


#------------------------------------------------------------------------------
# Tests of distances: groups and models, pairs, strata, whole plots, splits, and
# what distances are compared with.
#------------------------------------------------------------------------------
result('gut-bray',      'bray',      '--counts', 'gut.tsv')
result('gut-euclidean', 'euclidean', '--counts', 'gut.tsv')
result('mantel_given',  'jaccard',   '--counts', 'gut.tsv')
dt <- function (name, fn, ...) result(name, fn, '--dm', 'gut-bray.moxi', '--data', 'cohort.tsv', if (fn != 'bioenv') c('--permutations', '99'), ...)
for (fn in c('permanova', 'anosim', 'mrpp', 'permdisp')) {
  dt(paste0(fn, '-groups'), fn, '--groups', 'two', '--seed', '4')
  dt(paste0(fn, '-pairs'),  fn, '--groups', 'three', '--pairwise', 'true', '--strata', 'block')
  dt(paste0(fn, '-gap'),    fn, '--groups', 'gap', '--split', 'day')
}
dt('permanova-terms',     'permanova', '--formula', '~ three * dose + Condition(`Body Site`)', '--by', 'terms')
dt('permanova-margin',    'permanova', '--formula', '~ three + subject', '--by', 'margin', '--strata', 'block')
dt('permanova-plots',     'permanova', '--groups', 'day', '--plots', 'subject')
dt('mrpp-weights',        'mrpp',      '--groups', 'three', '--weights', 'n-1')
dt('permdisp-median',     'permdisp',  '--groups', 'three', '--type', 'median', '--bias_adjust', 'true', '--pairwise', 'true')
dt('mantel-column',       'mantel',    '--y', 'subject', '--method', 'kendall', '--strata', 'block', '--alternative', 'two.sided')
dt('mantel-split',        'mantel',    '--y', 'subject', '--method', 'spearman', '--split', 'day')
dt('mantel_partial',      'mantel_partial', '--y', 'subject', '--given', 'dose')
dt('mantel_correlogram',  'mantel_correlogram', '--y', 'subject', '--method', 'spearman')
dt('mantel_correlogram-split', 'mantel_correlogram', '--y', 'subject', '--split', 'block', '--progressive', 'false', '--n_classes', '3')
dt('mantel_regression',   'mantel_regression', '--formula', '~ subject + three + dose', '--backward', 'true', '--alpha', '0.2')
dt('bioenv',              'bioenv', '--formula', '~ subject + dose + day')
dt('bioenv-all',          'bioenv', '--metric', 'gower', '--method', 'pearson')
dt('distance_decay',      'distance_decay', '--space', 'subject', '--groups', 'two', '--n_draws', '50')
dt('distance_decay-glm',  'distance_decay', '--space', 'subject', '--model', 'exponential', '--fit', 'glm', '--split', 'day')
dt('mirkat',              'mirkat', '--groups', 'two', '--formula', '~ subject')
dt('mirkat-permutation',  'mirkat', '--groups', 'subject', '--p_method', 'permutation', '--split', 'day')
dt('dist_test',           'dist_test', '--test', 'adonis', '--groups', 'two', '--given', 'subject')
# (Two matrices of distances, which the command line doesn't take.)
of_results <- function (name, fn, files, ...) {
  x <- do.call(fn, c(lapply(files, function (f) mieco:::cli_result_read(f, 'dm')$value), list(...)))
  mieco:::cli_result_write(x, list(
    mieco_call = 1, mieco_version = as.character(utils::packageVersion('mieco')), fn = fn,
    inputs = lapply(files, function (f) list(file = f)), args = list(...) ), paste0(name, '.moxi'))
}
two <- list(dm = 'gut-bray.moxi', y = 'gut-euclidean.moxi')
of_results('mantel-dist',         'mantel',             two, method = 'spearman', permutations = 99L)
of_results('mantel_partial-dist', 'mantel_partial',     c(two, given = 'mantel_given.moxi'), permutations = 99L, seed = 3L)
of_results('correlogram-dist',    'mantel_correlogram', two, permutations = 99L)
of_results('regression-dist',     'mantel_regression',  two, permutations = 99L)


#------------------------------------------------------------------------------
# Phylogenetic structure and turnover against null models; trees.
#------------------------------------------------------------------------------
phylo <- function (name, fn, ...) result(name, fn, '--counts', 'counts.tsv', '--n_draws', '29', ...)
for (fn in c('mpd_ses', 'mntd_ses')) {
  phylo(fn,                    fn, '--tree', 'tree.nwk')
  phylo(paste0(fn, '-swap'),   fn, '--tree', 'tree.nwk', '--null_model', 'independent_swap', '--n_swaps', '50', '--seed', '3')
}
phylo('mpd_ses-exact',      'mpd_ses',  '--taxa_dm', 'features.moxi', '--null_model', 'exact', '--weighted', 'true')
phylo('beta_nti',           'beta_nti', '--tree', 'tree.nwk')
phylo('beta_nti-pairs',     'beta_nti', '--taxa_dm', 'features.moxi', '--pairs', '7', '2', '--weighted', 'false', '--seed', '5')
phylo('raup_crick_bray',    'raup_crick_bray')
phylo('raup_crick_null',    'raup_crick_null', '--pairs', '1', '4', '9')
phylo('assembly_processes', 'assembly_processes', '--tree', 'tree.nwk', '--data', 'meta.tsv', '--groups', 'site', '--nti_threshold', '1')
phylo('assembly_processes-split', 'assembly_processes', '--tree', 'tree.nwk', '--data', 'meta.tsv', '--split', 'site', '--rc_threshold', '0.5')
phylo('icamp',              'icamp', '--tree', 'tree.nwk', '--data', 'meta.tsv', '--groups', 'site', '--max_distance', '1.5', '--min_bin_size', '2', '--index', 'ses_rc')
result('phylo_signal',       'phylo_signal', '--counts', 'counts.tsv', '--tree', 'tree.nwk', '--data', 'meta.tsv', '--formula', '~ dose + day', '--n_classes', '3', '--permutations', '99')
result('phylo_signal-split', 'phylo_signal', '--counts', 'counts.tsv', '--taxa_dm', 'features.moxi', '--data', 'meta.tsv', '--n_classes', 'auto', '--method', 'spearman', '--p_adjust', 'BH', '--split', 'site', '--permutations', '19')
phylo('icamp-dm',           'icamp', '--taxa_dm', 'features.moxi', '--min_bin_size', '1', '--conf_threshold', '0.6')
# (The command line has no functions whose result is a tree: test_trees.py.)
tree <- read_tree(newick)
tree$node.label <- c('root', paste0('n', 2:tree$Nnode))
trees <- list(
  given = tree, midpoint = root_midpoint(tree), by_edge = root_midpoint(tree, edge_labels = TRUE), pruned = prune_tree(tree, c('OTU5', 'OTU1', 'OTU2')),
  kept = prune_tree(tree, 'OTU4', root = 'keep'), table = prune_tree(tree, m[, c(1, 6, 7)]) )
for (nm in names(trees)) mieco:::cli_result_write(trees[[nm]], list(fn = 'prune_tree'), paste0('tree-', nm, '.moxi'))


#------------------------------------------------------------------------------
# Community ecology: features and samples.
#------------------------------------------------------------------------------
eco <- function (name, fn, ...) result(name, fn, '--counts', 'gut.tsv', ...)
eco('nodf',               'nodf')
eco('weighted_nodf',      'weighted_nodf', '--order', 'false', '--wbinary', 'true')
eco('nodf_test',          'nodf_test', '--n_draws', '49')
eco('nodf_test-weighted', 'nodf_test', '--n_draws', '29', '--weighted', 'true', '--null_model', 'r1', '--alternative', 'two.sided', '--seed', '2')
eco('niche_breadth',      'niche_breadth', '--index', 'hurlbert', '--groups', 'three', '--data', 'cohort.tsv')
eco('niche_breadth-binary', 'niche_breadth', '--index', 'feinsinger', '--norm', 'binary')
eco('niche_breadth_test', 'niche_breadth_test', '--n_draws', '49', '--groups', 'gap', '--data', 'cohort.tsv')
eco('niche_breadth_community', 'niche_breadth_community', '--index', 'shannon')
eco('simper',             'simper', '--groups', 'three', '--data', 'cohort.tsv', '--permutations', '49', '--norm', 'percent')
eco('simper-strata',      'simper', '--groups', 'two', '--data', 'cohort.tsv', '--permutations', '49', '--strata', 'block', '--p_adjust', 'holm')
eco('indicator_species',  'indicator_species', '--groups', 'three', '--data', 'cohort.tsv', '--permutations', '49')
eco('indicator_species-combinations', 'indicator_species', '--groups', 'three', '--data', 'cohort.tsv', '--permutations', '49', '--index', 'r', '--combinations', 'a', 'b+c', '--negative', 'true')
eco('indicator_species-split', 'indicator_species', '--groups', 'two', '--data', 'cohort.tsv', '--permutations', '99', '--split', 'day')

# The core microbiome, and models of how communities change.
eco('core_features',         'core_features')
eco('core_features-groups',  'core_features', '--groups', 'three', '--data', 'cohort.tsv', '--detection', '0.05', '--prevalence', '0.6', '--detections', '0.01', '0.1', '--prevalences', '0.5', '3')
eco('core_features-split',   'core_features', '--data', 'cohort.tsv', '--split', 'two', '--detection', '10')
eco('core_abundance',        'core_abundance', '--groups', 'two', '--data', 'cohort.tsv')
eco('abundance_classes',     'abundance_classes', '--groups', 'day', '--data', 'cohort.tsv', '--abundant', '0.3', '--rare', '0.1')
eco('abundance_classes-mean', 'abundance_classes', '--rule', 'mean', '--abundant', '0.15')
eco('core_occupancy',        'core_occupancy')
eco('core_occupancy-groups', 'core_occupancy', '--groups', 'three', '--data', 'cohort.tsv', '--rule', 'elbow', '--max_rank', '5')
eco('shared_features',       'shared_features', '--groups', 'three', '--data', 'cohort.tsv', '--detection', '12', '--prevalence', '0.5')
eco('neutral_model',         'neutral_model')
eco('neutral_model-groups',  'neutral_model', '--groups', 'two', '--data', 'cohort.tsv', '--conf_level', '0.8')
eco('neutral_model-split',   'neutral_model', '--split', 'two', '--data', 'cohort.tsv')
eco('stochasticity_ratio',   'stochasticity_ratio', '--groups', 'two', '--data', 'cohort.tsv', '--n_draws', '29', '--n_bootstraps', '19')
eco('stochasticity_ratio-bray', 'stochasticity_ratio', '--metric', 'bray', '--null_model', 'ff', '--n_draws', '19', '--compare', 'false', '--split', 'block', '--data', 'cohort.tsv')
eco('titan',                 'titan', '--gradient', 'subject', '--data', 'cohort.tsv', '--permutations', '29', '--n_bootstraps', '19')


#------------------------------------------------------------------------------
# Curves of species and of diversity against sampling effort.
#------------------------------------------------------------------------------
eco('species_accumulation',             'species_accumulation')
eco('species_accumulation-random',      'species_accumulation', '--method', 'random', '--groups', 'two', '--data', 'cohort.tsv', '--permutations', '19', '--split', 'day')
eco('species_accumulation-rarefaction', 'species_accumulation', '--method', 'rarefaction', '--groups', 'three', '--data', 'cohort.tsv')
eco('species_pool',                     'species_pool', '--groups', 'three', '--data', 'cohort.tsv', '--conf_level', '0.8')
eco('species_pool_accumulation',        'species_pool_accumulation', '--permutations', '19', '--abundance', 'true', '--groups', 'two', '--data', 'cohort.tsv')
eco('hill_extrapolation',               'hill_extrapolation', '--n_depths', '6', '--n_bootstraps', '9')
eco('hill_extrapolation-incidence',     'hill_extrapolation', '--n_depths', '6', '--n_bootstraps', '9', '--incidence', 'true', '--groups', 'two', '--data', 'cohort.tsv', '--split', 'day', '--conf_level', '0.8')
eco('hill_standardize',                 'hill_standardize', '--n_bootstraps', '9')
eco('rarefaction_curve',                'rarefaction_curve', '--metric', 'observed', 'shannon', '--times', '3', '--n_depths', '4', '--split', 'two', '--data', 'cohort.tsv')
eco('alpha_div_rarefied',               'alpha_div_rarefied', '--metric', 'chao1', '--times', '5', '--sd', 'true', '--average', 'median')
eco('hill_standardize-incidence',       'hill_standardize', '--n_bootstraps', '0', '--incidence', 'true', '--groups', 'three', '--data', 'cohort.tsv', '--depth', '6')


#------------------------------------------------------------------------------
# Dirichlet-multinomial models, radEmu, and the wrappers that run a method by name;
# forward selection, power by resampling, and distances of rarefied tables.
#------------------------------------------------------------------------------
model('dirmult_ttest',       'dirmult_ttest', '--groups', 'two', '--n_draws', '9')
model('dirmult_ttest-scale', 'dirmult_ttest', '--groups', 'three', '--contrast', 'c', 'b', '--scale_sd', '0.5', '--n_draws', '9', '--split', 'day', '--alpha', '0.5')
model('dirmult_lm',          'dirmult_lm',    '--formula', '~ dose + three', '--n_draws', '9', '--seed', '3')
model('dirmult_lm-load',     'dirmult_lm',    '--groups', 'two', '--n_draws', '9', '--load', 'dose', '--load_sd', '0.3', '--se_type', 'hc0')
model('dirmult_lm-random',   'dirmult_lm',    '--formula', '~ two + (1 | three)', '--n_draws', '9', '--scale_model', 'tss')
few <- reads[, 5:12] + 1L; few[1:9, 2L] <- 0L
table_file(few, 'few.tsv')
few_model <- function (name, fn, ...) result(name, fn, '--counts', 'few.tsv', '--data', 'cohort.tsv', ...)
few_model('rademu',          'rademu',  '--groups', 'two')
few_model('rademu-some',     'rademu',  '--formula', '~ day + two', '--score_tests', 'day', '--subjects', 'three')
few_model('rademu-split',    'rademu',  '--groups', 'two', '--split', 'day', '--score_tests', 'false')
few_model('da_test-given',   'da_test', '--test', 'limma', '--groups', 'two', '--given', 'day', '--norm', 'clr')
few_model('da_test-formula', 'da_test', '--test', 'da_ttest', '--formula', '~ two', '--split', 'day')
result('alpha_test-given',   'alpha_test', '--x', 'metrics.tsv', '--data', 'cohort.tsv', '--test', 'lm', '--groups', 'three', '--given', 'day')
result('alpha_power-draws',  'alpha_power', '--x', 'metrics.tsv', '--data', 'cohort.tsv', '--groups', 'two', '--test', 'wilcoxon', '--n_draws', '20')
result('alpha_power-kruskal', 'alpha_power', '--x', 'metrics.tsv', '--data', 'cohort.tsv', '--groups', 'three', '--test', 'kruskal', '--n_draws', '20', '--sizes', '4', '7')
result('few-bray',           'bray', '--counts', 'few.tsv')
result('permanova_power',    'permanova_power', '--dm', 'few-bray.moxi', '--data', 'cohort.tsv', '--groups', 'two', '--n_draws', '9', '--permutations', '29', '--sizes', '5', '9')
result('forward_select',     'forward_select', '--x', 'few.tsv', '--samples', 'rows', '--data', 'cohort.tsv', '--norm', 'hellinger', '--permutations', '19', '--alpha', '1')
result('forward_select-dist', 'forward_select', '--x', 'few-bray.moxi', '--data', 'cohort.tsv', '--formula', '~ two + dose + Condition(day)', '--permutations', '19', '--alpha', '1')
result('beta_div_rarefied',  'beta_div_rarefied', '--counts', 'counts.tsv', '--metric', 'bray', '--times', '5', '--sd', 'true', '--clust', 'average')
result('beta_div_rarefied-medoid', 'beta_div_rarefied', '--counts', 'counts.tsv', '--metric', 'weighted_unifrac', '--tree', 'tree.nwk', '--times', '5', '--average', 'medoid', '--depth', '40')


# Embeddings of distances.
embed <- function (name, fn, ...) result(name, fn, '--dm', 'few-bray.moxi', ...)
embed('tsne',                 'tsne',          '--max_iters', '40')
embed('tsne-hut',             'tsne',          '--max_iters', '40', '--gradient', 'barnes_hut', '--init', 'random', '--seed', '4')
embed('umap',                 'umap',          '--n_epochs', '20')
embed('umap-pcoa',            'umap',          '--n_epochs', '20', '--init', 'pcoa', '--n_neighbors', '6', '--split', 'day', '--data', 'cohort.tsv')
embed('largevis',             'largevis',      '--n_epochs', '20')
embed('pacmap',               'pacmap',        '--n_iters', '20', '20', '40')
embed('phate',                'phate')
embed('phate-t',              'phate',         '--t', '4', '--gamma', '0', '--n_axes', '3')
embed('diffusion_map',        'diffusion_map')
embed('diffusion_map-kernel', 'diffusion_map', '--kernel', 'adaptive', '--t', '2')
embed('isomap',               'isomap',        '--n_neighbors', '4')
embed('isomap-radius',        'isomap',        '--radius', '0.5')
embed('dist_ord-mds',         'dist_ord',      '--method', 'mds')
embed('dist_ord-dbrda',       'dist_ord',      '--method', 'dbrda', '--formula', '~ two + dose', '--data', 'cohort.tsv', '--split', 'day')
few_model('count_ord-pca',    'count_ord',     '--method', 'pca', '--norm', 'clr', '--split', 'day')
few_model('count_ord-rda',    'count_ord',     '--method', 'rda', '--formula', '~ two + dose')


# Discriminant analysis, community types and source tracking.
table_file(reads[, 1:6] + 1L, 'first.tsv')
result('lda',                 'lda',           '--counts', 'first.tsv', '--data', 'cohort.tsv', '--groups', 'three', '--norm', 'log')
few_model('plsda',            'plsda',         '--groups', 'three', '--norm', 'clr', '--split', 'day')
few_model('oplsda',           'oplsda',        '--groups', 'two', '--n_orthogonal', '2')
few_model('splsda',           'splsda',        '--groups', 'three', '--n_features', '5', '3')
few_model('splsda_tune',      'splsda_tune',   '--groups', 'two', '--n_features', '2', '5', '--n_repeats', '3', '--prediction', 'centroids')
blocks <- c('--counts', 'few=few.tsv', 'first=first.tsv', '--data', 'cohort.tsv', '--groups', 'two')
result('diablo',              'diablo',        blocks, '--n_features', '4', '--design', 'full')
result('diablo_tune',         'diablo_tune',   blocks, '--n_features', '2', '4', '--n_repeats', '1', '--n_folds', '3')
result('dmm',                 'dmm',           '--counts', 'few.tsv', '--n_types', '1', '2', '--max_iters', '100')
result('enterotype',          'enterotype',    '--x', 'few-bray.moxi', '--counts', 'few.tsv', '--n_types', '2', '3')
table_file(mieco::valencia_centroids[c(1, 3, 8), 1:12], 'centroids.tsv')
table_file(structure(reads[, 1:6], dimnames = list(rownames(reads), colnames(mieco::valencia_centroids)[c(1:5, 30)])), 'vaginal.tsv')
result('valencia',            'valencia',      '--counts', 'vaginal.tsv', '--centroids', 'centroids.tsv')
few_model('sourcetracker',    'sourcetracker', '--sources', 'three', '--loo', 'true', '--depth', '30', '--n_restarts', '3', '--n_burnin', '10', '--features', 'true')
result('random_forest',       'random_forest', '--counts', 'few.tsv', '--data', 'cohort.tsv', '--y', 'three', '--n_trees', '5', '--max_features', '2', '4', '--importance', 'both')
result('random_forest-split', 'random_forest', '--counts', 'few.tsv', '--data', 'cohort.tsv', '--y', 'dose', '--n_trees', '5', '--split', 'day', '--n_folds', '2')
result('valencia-own',        'valencia',      '--counts', 'vaginal.tsv')   # (The package's own centroids.)


# Robust Aitchison PCA.
result('rpca',                'rpca',          '--counts', 'counts.tsv', '--n_axes', '2', '--distances', 'true')
few_model('rpca-split',       'rpca',          '--n_axes', '2', '--split', 'day')
result('rpca_phylo',          'rpca_phylo',    '--counts', 'counts.tsv', '--tree', 'tree.nwk', '--n_axes', '2', '--node_counts', 'true')
result('rpca_joint',          'rpca_joint',    '--counts', 'few=few.tsv', 'first=first.tsv', '--shared_names', 'suffix', '--n_test_samples', '3', '--n_axes', '2', '--distances', 'true')
result('count_ord-rpca_phylo', 'count_ord',    '--method', 'rpca_phylo', '--counts', 'counts.tsv', '--tree', 'tree.nwk', '--n_axes', '2')
result('elastic_net',         'elastic_net',   '--counts', 'few.tsv', '--data', 'cohort.tsv', '--y', 'two', '--n_lambdas', '5', '--n_folds', '3', '--given', 'day', 'three')
result('coda_lasso',          'coda_lasso',    '--counts', 'few.tsv', '--data', 'cohort.tsv', '--y', 'dose', '--n_lambdas', '5', '--n_folds', '3', '--given', 'day', 'three')
result('coda_lasso_pairwise', 'coda_lasso_pairwise', '--counts', 'few.tsv', '--data', 'cohort.tsv', '--y', 'two', '--n_lambdas', '5', '--n_folds', '3')


# What fitted models say of new samples: predict-<model>-<type>.moxi, of the model in
# <model>.moxi and the table in new.tsv (test_results.py).
few_model('elastic_net-given', 'elastic_net',  '--y', 'dose', '--given', 'day', 'two', '--n_lambdas', '5', '--n_folds', '3')
new <- (reads[c(3, 1, 7, 5, 2), ncol(reads):1] * 3L + 2L) %/% 2L
rownames(new) <- paste0('new', 1:5)
table_file(new, 'new.tsv')
new_meta <- utils::read.delim('cohort.tsv', row.names = 1L, stringsAsFactors = FALSE)[c(2, 9, 4, 1, 7), c('day', 'two', 'three')]
rownames(new_meta) <- rownames(new)
table_file(new_meta, 'new_meta.tsv')
predicted <- function (model, ...) {
  fit  <- mieco:::cli_result_read(paste0(model, '.moxi'), 'x')$value
  args <- list(...)
  x    <- if (is.list(fit) && is.list(fit$scores)) list(few = new, first = new) else new
  out  <- suppressMessages(suppressWarnings(do.call(predict, c(list(fit, x), args))))
  mieco:::cli_result_write(out, list(fn = 'predict'), paste0('predict-', model, '-', args$type, '.moxi'))
}
for (type in c('class', 'prob'))                       predicted('random_forest', type = type)
for (type in c('class', 'scores', 'dummy'))           predicted('splsda', type = type, prediction = 'centroids')
for (type in c('class', 'blocks', 'scores', 'dummy')) predicted('diablo', type = type, vote = 'majority')
predicted('coda_lasso', type = 'link', data = new_meta)
for (type in c('link', 'response'))                   predicted('coda_lasso_pairwise', type = type)
predicted('elastic_net-given', type = 'link', data = new_meta)
few_model('feast',            'feast',         '--sources', 'gap', '--depth', '20', '--split', 'day')


#------------------------------------------------------------------------------
# Results of other shapes: a table of counts, a matrix with attributes, data
# frames and lists.
#------------------------------------------------------------------------------
result('rarefy',     'rarefy',     '--counts', 'counts.tsv', '--depth', '50')
result('pcoa',       'pcoa',       '--dm', 'bray.moxi', '--n_axes', '2')
result('permanova',  'permanova',  '--dm', 'bray.moxi', '--formula', '~ site + day', '--data', 'meta.tsv', '--permutations', '99')
result('alpha_test', 'alpha_test', '--x', 'shannon.moxi', '--test', 'kruskal', '--groups', 'site', '--data', 'meta.tsv')
result('da_test',    'da_test',    '--counts', 'counts.tsv', '--groups', 'site', '--data', 'meta.tsv', '--test', 'da_wilcoxon')

# Their tables, for to_frame().
run('shannon', '--counts', 'counts.tsv', '--samples', 'rows', '--out', 'shannon.out.tsv')
run('bray',    '--counts', 'counts.tsv', '--samples', 'rows', '--out', 'bray.out.tsv')
run('da_test', '--counts', 'counts.tsv', '--samples', 'rows', '--groups', 'site', '--data', 'meta.tsv', '--test', 'da_wilcoxon', '--out', 'da_test.out.tsv')


#------------------------------------------------------------------------------
# Associations among features and between two tables, and networks. (counts.tsv
# has too few samples for most of a network; this has 24, of 9 features.)
#------------------------------------------------------------------------------
W <- matrix((1:216 * 7919L) %% 211L, 24, 9, dimnames = list(sprintf('w%02d', 1:24), paste0('T', 1:9)))
W[W > 150L] <- 0L
W[, 2L]     <- W[, 1L] + 1:3
W[, 5L]     <- 160L - W[, 4L]
table_file(W, 'wide.tsv')
wide_meta <- data.frame(age = (1:24 * 37) %% 53, ph = replace((1:24 * 17) %% 23 / 4, 5L, NA), site = rep(c('gut', 'skin', 'oral'), 8), day = rep(1:4, 6),
                        subject = rep(paste0('p', 1:6), each = 4), batch = rep(c('b1', 'b2'), each = 12), row.names = rownames(W))
table_file(wide_meta, 'wide_meta.tsv')
wide <- function (name, fn, ...) result(name, fn, '--counts', 'wide.tsv', ...)
wide('vlr',             'vlr')
wide('rho_p',           'rho_p', '--denominator', 'T3', '--clust', 'average')
wide('phi_s',           'phi_s', '--pseudocount', '0.5')
wide('sparcc',          'sparcc', '--n_draws', '10', '--permutations', '19', '--clust', 'complete', '--seed', '4')
wide('spiec_easi_mb',   'spiec_easi_mb', '--n_subsamples', '6', '--rule', 'and')
wide('spiec_easi_glasso', 'spiec_easi_glasso', '--n_subsamples', '6')
wide('secom_pearson',   'secom_pearson', '--n_splits', '4', '--n_thresholds', '20')
wide('secom_spearman',  'secom_spearman', '--pseudocount', '1', '--clust', 'pcoa')
wide('secom_dcor',      'secom_dcor', '--permutations', '19', '--winsorize', '0.1', '0.9')
wide('assoc_spearman',  'assoc_spearman', '--permutations', '19')
wide('assoc_pearson',   'assoc_pearson', '--norm', 'log', '--clust', 'ward.D2')
wide('feature_assoc',   'feature_assoc', '--method', 'sparcc')
result('assoc_pairs',   'assoc_pairs', '--x', 'assoc_spearman.moxi', '--threshold', '0.2')
result('assoc_pairs-p', 'assoc_pairs', '--x', 'assoc_pearson.moxi', '--threshold', '0', '--alpha', '0.5')
# (The command line has no two tables of one call: made here.)
of_values <- function (name, fn, files, ...) {
  x <- do.call(fn, c(lapply(files, function (f) if (endsWith(f, 'moxi')) mieco:::cli_result_read(f, 'x')$value else as.matrix(utils::read.delim(f, row.names = 1L))), list(...)))
  mieco:::cli_result_write(x, list(
    mieco_call = 1, mieco_version = as.character(utils::packageVersion('mieco')), fn = fn,
    inputs = lapply(files, function (f) list(file = f)), args = list(...) ), paste0(name, '.moxi'))
}
table_file(cbind(W[, c(1L, 4L)] * 2L, new = (1:24 * 31L) %% 17L), 'other.tsv')
both <- list(x = 'wide.tsv', y = 'other.tsv')
of_values('cross_assoc',         'cross_assoc', both, permutations = 19L, seed = 2L)
of_values('cross_assoc-kendall', 'cross_assoc', both, method = 'kendall', norm = 'none', y_norm = 'clr')
of_values('halla',               'halla',       both, alpha = 0.5)
of_values('halla-mean',          'halla',       both, alpha = 0.5, rank_by = 'average', linkage = 'single', method = 'pearson')
result('assoc_network',         'assoc_network', '--x', 'assoc_spearman.moxi', '--threshold', '0.2')
result('assoc_network-unsigned', 'assoc_network', '--x', 'assoc_pearson.moxi', '--threshold', '0.3', '--sign', 'unsigned', '--weighted_degree', '--hubs', 'degree', 'closeness')
result('assoc_network-none',    'assoc_network', '--x', 'assoc_spearman.moxi', '--threshold', '0.3', '--clusters', 'none')
nets <- list(x = 'assoc_network.moxi', y = 'assoc_network-other.moxi')
wide('assoc_spearman-raw',      'assoc_spearman', '--norm', 'none')
result('assoc_network-other',   'assoc_network', '--x', 'assoc_spearman-raw.moxi', '--threshold', '0.2')
of_values('assoc_network_compare', 'assoc_network_compare', nets, permutations = 19L)
of_values('assoc_network_diff',    'assoc_network_diff', list(x = 'assoc_spearman.moxi', y = 'assoc_spearman-raw.moxi'), alpha = 0.1)
of_net <- function (name, fn, ...) of_values(name, fn, list(net = 'assoc_network.moxi'), ...)
of_net('assoc_network_random',        'assoc_network_random', n_random = 5L)
of_net('assoc_network_robustness',    'assoc_network_robustness', n_draws = 3L, weighted = FALSE)
of_values('assoc_network_robustness-weighted', 'assoc_network_robustness', list(net = 'assoc_network.moxi', counts = 'wide.tsv'), n_draws = 3L, fractions = c(0.5, 0.25))
of_net('assoc_network_vulnerability', 'assoc_network_vulnerability', lengths = 'distance')
wide('assoc_cohesion',          'assoc_cohesion', '--n_draws', '5')
wide('assoc_cohesion-split',    'assoc_cohesion', '--n_draws', '5', '--split', 'batch', '--data', 'wide_meta.tsv')
table_file(matrix((1:480 * 7919L) %% 211L, 24, 20, dimnames = list(sprintf('w%02d', 1:24), paste0('T', 1:20))), 'broad.tsv')
result('broad',                 'assoc_pearson', '--counts', 'broad.tsv', '--norm', 'percent')
result('assoc_rmt',             'assoc_rmt', '--x', 'broad.moxi', '--thresholds', '0', '0.1', '0.2', '0.3')
result('assoc_rmt-gaussian',    'assoc_rmt', '--x', 'broad.moxi', '--thresholds', '0', '0.1', '0.2', '0.3', '--unfold', 'gaussian')
of_values('secom-bias',          'secom_pearson', list(counts = 'wide.tsv', bias_counts = 'other.tsv'), n_splits = 3L)

# Samples of subjects over time, and dysbiosis scores, of the same tables.
long <- c('--subjects', 'subject', '--states', 'day', '--data', 'wide_meta.tsv')
result('first_differences',        'first_differences', '--x', 'ph', long)
result('first_differences-split',  'first_differences', '--x', 'age', long, '--baseline', '1', '--split', 'batch')
result('wide_dm',                  'bray', '--counts', 'wide.tsv')
result('first_distances',          'first_distances', '--dm', 'wide_dm.moxi', long)
result('first_distances-random',   'first_distances', '--dm', 'wide_dm.moxi', '--subjects', 'batch', '--states', 'day', '--data', 'wide_meta.tsv', '--replicates', 'random', '--seed', '3')
result('volatility',               'volatility', '--x', 'ph', long, '--groups', 'batch', '--n_bootstraps', '50')
result('volatility-split',         'volatility', '--x', 'age', long, '--n_bootstraps', '20', '--split', 'batch')
result('ctf',                      'ctf', '--counts', 'wide.tsv', long, '--n_axes', '2', '--n_starts', '3')
result('feature_volatility',       'feature_volatility', '--counts', 'wide.tsv', long, '--groups', 'batch', '--n_trees', '5', '--n_bootstraps', '20', '--n_features', '4')
result('feature_volatility-rfe',   'feature_volatility', '--counts', 'wide.tsv', long, '--n_trees', '3', '--n_bootstraps', '20', '--rfe', 'true', '--rfe_step', '4', '--rfe_folds', '3', '--importance', 'permutation', '--norm', 'clr')
wide('nmit',                       'nmit', '--subjects', 'subject', '--data', 'wide_meta.tsv')
wide('nmit-nuclear',               'nmit', '--subjects', 'subject', '--data', 'wide_meta.tsv', '--method', 'spearman', '--matrix_norm', 'nuclear', '--norm', 'clr', '--clust', 'average')
result('dysbiosis_score',          'dysbiosis_score', '--dm', 'wide_dm.moxi', '--groups', 'site', '--control', 'gut', '--data', 'wide_meta.tsv', '--subjects', 'subject')
result('dysbiosis_score-split',    'dysbiosis_score', '--dm', 'wide_dm.moxi', '--groups', 'site', '--control', 'gut', '--data', 'wide_meta.tsv', '--average', 'mean', '--split', 'batch')

# Where the samples are, the partition of their dissimilarity, one number per subject,
# the power of a comparison of compositions, and a test at several settings.
table_file(matrix(c((1:24 * 53L) %% 90L - 30, (1:24 * 29L) %% 60L - 20.5), 24, dimnames = list(rownames(W), c('lon', 'lat'))), 'places.tsv')
result('geo_dist',                 'geo_dist', '--space', '@places.tsv')
result('geo_dist-geodesic',        'geo_dist', '--space', '@places.tsv', '--method', 'geodesic', '--units', 'm')
result('dbmem',                    'dbmem', '--space', '@places.tsv')
result('dbmem-all',                'dbmem', '--space', 'day', 'age', '--data', 'wide_meta.tsv', '--autocor', 'all', '--threshold', '20')
result('moran_i',                  'moran_i', '--x', 'age', '--space', '@wide_dm.moxi', '--data', 'wide_meta.tsv', '--permutations', '19')
result('moran_i-style',            'moran_i', '--x', 'age', '--space', '@wide_dm.moxi', '--data', 'wide_meta.tsv', '--permutations', '19', '--style', 'variance', '--alternative', 'two.sided', '--seed', '3')
wide('beta_partition',             'beta_partition', '--index', 'bray', '--clust', 'average')
wide('beta_partition-split',       'beta_partition', '--split', 'batch', '--data', 'wide_meta.tsv')
wide('beta_partition_multi',       'beta_partition_multi', '--index', 'jaccard', '--n_sites', '5', '--n_draws', '9')
wide('beta_partition_multi-split', 'beta_partition_multi', '--index', 'ruzicka', '--split', 'batch', '--data', 'wide_meta.tsv')
result('subject_summary',          'subject_summary', '--x', 'places.tsv', long, '--measure', 'slope')
result('subject_summary-change',   'subject_summary', '--x', 'places.tsv', long, '--measure', 'change', '--baseline', '1')
wide('composition_power',          'composition_power', '--groups', 'site', '--data', 'wide_meta.tsv', '--n_draws', '20', '--sizes', '3', '6')
wide('da_sensitivity',             'da_sensitivity', '--test', 'da_ttest', '--groups', 'batch', '--data', 'wide_meta.tsv', '--zeros', 'true')
wide('da_sensitivity-crossed',     'da_sensitivity', '--test', 'da_lm', '--formula', '~ batch + ph', '--data', 'wide_meta.tsv', '--norm', 'clr', 'log', '--pseudocount', '0.5', '1', '--crossed')

# Contaminants, by the concentration of DNA (`age`) and the negative controls.
control <- function (name, fn, ...) of_values(name, fn, list(counts = 'wide.tsv'), neg = wide_meta$batch == 'b1' & wide_meta$day < 3, ...)
control('decontam',                'decontam', conc = wide_meta$age + 1)
control('decontam-batches',        'decontam', conc = wide_meta$age + 1, method = 'either', threshold = c(0.1, 0.5), batch = rep(c('u', 'v'), 12), batch_combine = 'fisher')
wide('decontam-frequency',         'decontam', '--conc', 'day', '--data', 'wide_meta.tsv', '--batch', 'site', '--norm', 'none')
control('decontam_not',            'decontam_not')
wide('size_factors',               'size_factors', '--norm', 'tmm')
wide('size_factors-css',           'size_factors', '--norm', 'css')

# Batch corrections, principal response curves (batches as the treatments) and
# fitted variables, of the same tables.
batch <- c('--batch', 'batch', '--data', 'wide_meta.tsv')
wide('combat',                     'combat', batch, '--formula', '~ site', '--norm', 'clr')
wide('combat-mean',                'combat', '--batch', 'site', '--data', 'wide_meta.tsv', '--mean_only', '--ref_batch', 'skin')
wide('combat_seq',                 'combat_seq', batch, '--shrink', '--seed', '3')
wide('mmuphin',                    'mmuphin', batch, '--formula', '~ age')
wide('conqur',                     'conqur', batch, '--taus', '0.25', '0.5', '0.75', '--ref_batch', 'b2')
wide('conqur-lasso',               'conqur', batch, '--taus', '0.25', '0.5', '0.75', '--quantile_type', 'lasso', '--interpolate', '--seed', '2')
wide('conqur_tune',                'conqur_tune', batch, '--taus', '0.25', '0.5', '0.75', '--prevalence', '0', '0.8', '1')
wide('batch_correct',              'batch_correct', '--method', 'combat', batch)
wide('principal_response_curves',  'principal_response_curves', '--treatment', 'batch', '--time', 'day', '--data', 'wide_meta.tsv', '--norm', 'hellinger', '--n_axes', '2', '--permutations', '19')
wide('principal_response_curves-plots', 'principal_response_curves', '--treatment', 'batch', '--time', 'day', '--data', 'wide_meta.tsv', '--plots', 'subject', '--permutations', '19', '--control', 'b2')
result('wide_ord',                 'pcoa', '--dm', 'wide_dm.moxi')
result('envfit',                   'envfit', '--ord', 'wide_ord.moxi', '--data', 'wide_meta.tsv', '--permutations', '19')
result('envfit-both',              'envfit', '--ord', 'wide_ord.moxi', '--data', 'wide_meta.tsv', '--formula', '~ site + log(age + 1)', '--strata', 'batch', '--counts', 'wide.tsv', '--norm', 'clr', '--permutations', '19')
result('wide_ord-split',           'pcoa', '--dm', 'wide_dm.moxi', '--split', 'batch', '--data', 'wide_meta.tsv')
result('envfit-split',             'envfit', '--ord', 'wide_ord-split.moxi', '--data', 'wide_meta.tsv', '--formula', '~ age + site', '--permutations', '99')


#------------------------------------------------------------------------------
# Results read again, and what mieco has. (methods_text() names who ran the analyses:
# test_results.py.)
#------------------------------------------------------------------------------
result('alpha_table',         'alpha_table', '--x', 'alpha_kruskal-pairs.moxi')
result('alpha_table-split',   'alpha_table', '--x', 'alpha_kruskal-split.moxi')
result('alpha_table-pairs',   'alpha_table', '--x', 'alpha_ttest-pairs.moxi')
result('da_table',            'da_table',    '--x', 'da_ttest.moxi')
result('da_table-split',      'da_table',    '--x', 'da_wilcoxon-split.moxi')
result('split_level',         'split_level', '--x', 'alpha_kruskal-split.moxi', '--level', 'left')
for (fn in grep('^list_', getNamespaceExports('mieco'), value = TRUE))
  result(fn, fn, if (fn == 'list_methods') c('--wrapper', 'normalize'), if (fn == 'list_references') c('--keys', 'zhou2022b', 'bray1957'))
result('list_metrics-alpha',  'list_metrics', '--div', 'alpha', '--phylo', 'true', '--nm', 'id')
result('list_metrics-list',   'list_metrics', '--div', 'beta', '--val', 'list', '--weighted', 'false')
result('list_norms-names',    'list_norms',   '--val', 'name', '--nm', 'id', '--kind', 'log_ratio')
result('list_dist_tests-func', 'list_dist_tests', '--val', 'func', '--groups', 'numeric')
for (one in list(
  c('match_alpha_test', '--test', 'Kruskal-Wallis'), c('match_batch_correction', '--method', 'ComBat-seq'), c('match_count_ord', '--method', 'PCA'),
  c('match_da_test', '--test', 'ANCOM-BC2'), c('match_dist_ord', '--method', 'cap'), c('match_dist_test', '--test', 'adonis2', '--groups', 'categorical'),
  c('match_feature_assoc', '--method', 'SparCC'), c('match_metric', '--metric', 'chao', '--div', 'beta', '--phylo', 'false'), c('match_norm', '--norm', 'TSS'),
  c('match_zero_replacement', '--method', 'Bayes-Laplace') )) result(one[[1L]], one)


#------------------------------------------------------------------------------
# What nodes can hold, whether or not a result has it.
#------------------------------------------------------------------------------
x <- seq(0.1, 200, length.out = 1001)
x[c(3, 5, 7, 9)] <- c(NA, NaN, Inf, -Inf)
nodes <- list(
  null      = NULL,
  logical   = c(TRUE, NA, FALSE),
  integer   = c(a = 1L, b = NA, c = -5L, 100000L),
  double    = c(0.1, NA, NaN, Inf, -Inf, -0, 1e5, 1e15, 1e22, 1/3, 2^53 + 2, .Machine$double.xmin, 5e-324, 1e-5),
  string    = c('a', NA, 'NA', '', 'caf\u00e9 \u4e2d \U1F9A0', '"\\/\b\f\n\r\t\001\033\177'),
  empty     = list(logical(0), integer(0), double(0), character(0), list(), stats::setNames(list(), character(0))),
  factor    = factor(c('x', NA, 'y'), levels = c('y', 'x', 'z')),
  ordered   = factor(c('lo', 'hi'), levels = c('lo', 'hi'), ordered = TRUE),
  frame     = data.frame(n = 1:3, t = c('a', NA, 'b'), f = factor(c('u', 'v', 'u')), stringsAsFactors = FALSE),
  rows      = data.frame(x = c(0.5, NA), row.names = c('r1', 'r2')),
  no_rows   = data.frame(x = double(0)),
  matrix    = matrix(1:6, 2, dimnames = list(NULL, c('a', 'b', 'c'))),
  axes      = matrix(c(TRUE, NA), 1, dimnames = list(row = 'r', col = c('p', 'q'))),
  text      = matrix(c('a', 'b', NA, 'd'), 2),
  array     = array(1:8, c(2, 2, 2)),
  long      = x,
  whole     = as.double(1:1001),
  dist      = stats::dist(matrix(c(0, 3, 4, 0, 1, 1), 3, dimnames = list(c('p', 'q', 'r'), NULL))),
  formula   = y ~ x + `Body Site`,
  call      = quote(f(x, n = 2)),
  attribute = structure(1.5, units = 'cm', extra = list(1L, 'b')) )
attr(nodes$dist, 'call') <- NULL
mieco:::cli_result_write(nodes, list(fn = 'nodes'), 'nodes.moxi')


#------------------------------------------------------------------------------
# A study whose attributes have names of any kind, as the moxi package wrote it. (It is no
# result file, so it isn't among them.)
#------------------------------------------------------------------------------
dir.create('studies')
invisible(file.copy('../../../tests/full/expected/read_moxi_keys.moxi', 'studies/named.moxi'))


#------------------------------------------------------------------------------
# What mieco_resolve() says of calls (test_schema.py): those of
# tests/full/expected/schema_calls.rds that JSON can hold as they are.
#------------------------------------------------------------------------------
stored <- readRDS('../../../tests/full/expected/schema_calls.rds')
named  <- function (x) is.null(x) || (is.list(x) && !is.data.frame(x) && (!length(x) || (!is.null(names(x)) && all(nzchar(names(x))) && !anyDuplicated(names(x)))))
simple <- function (x) {
  if (is.list(x)) return (!length(setdiff(names(attributes(x)), 'names')) && length(x) > 0L && all(vapply(x, simple, NA)))
  is.null(x) || (is.atomic(x) && is.null(attributes(x)) && length(x) > 0L && !anyNA(x) && !(is.numeric(x) && any(is.infinite(x))))
}
calls <- list()
for (one in stored$calls) {
  z    <- one$call
  data <- stored$data[[one$data]]
  if (!named(z$args) || !length(z$args) || !all(vapply(z$args, simple, NA)) || !named(data) || !(is.null(data) || simple(data)) || !is.null(z$labels)) next
  # (Without these names a dict is a table, whose names are its columns'.)
  if (!all(names(data) %in% c('columns', 'features', 'tips', 'ranks', 'n_samples', 'n_features', 'tree', 'values'))) next
  if (!(is.null(z$kind) || (is.character(z$kind) && !anyNA(z$kind))) || !(is.null(z$supplies) || (is.character(z$supplies) && length(z$supplies)))) next
  r <- suppressWarnings(mieco_resolve(z$fn, z$args, data, z$kind, z$supplies))
  calls[[length(calls) + 1L]] <- list(
    fn = z$fn, args = z$args, data = data, kind = z$kind, supplies = z$supplies, ok = r$ok,
    problems = lapply(r$problems, function (p) { for (f in intersect(c('columns', 'levels', 'features'), names(p))) p[[f]] <- as.list(p[[f]]); p }),
    off = lapply(Filter(function (p) !p$active, r$params), `[[`, 'why'),
    out = lapply(r$choices, function (ch) Filter(Negate(is.null), ch)) )
}
con <- file('schema_calls.json', 'wb')
writeLines(c('[', paste0(vapply(calls[seq_len(min(600L, length(calls)))], mieco:::json_text, ''), c(rep(',', min(600L, length(calls)) - 1L), '')), ']'), con, useBytes = TRUE)
close(con)

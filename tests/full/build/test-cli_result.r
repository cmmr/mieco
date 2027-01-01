# Result files, moxi files (plans/core_moxi.md, 4): a result of every kind comes back as
# it was, and is in the file by the format's own conventions too, beside the study.
# (The validation tier's test-cli.r writes and reads a result of every function.)

source('../schema_probes.r', local = TRUE)
source('../cli_probes.r', local = TRUE)

fx  <- cli_fixtures()
dir <- tempfile('results')
dir.create(dir)
to  <- file.path(dir, 'x.moxi')
trip <- function (x, study = list()) {
  cli_result_write(x, list(mieco_call = 1, fn = 'none'), to, study)
  cli_result_read(to, 'x')$value
}


#------------------------------------------------------------------------------
# A result of every kind.
#------------------------------------------------------------------------------
kinds <- character(0)
for (fn in c(
  'shannon', 'alpha_kruskal', 'alpha_lm', 'bray', 'beta_partition', 'pcoa', 'dbrda', 'ca', 'cca', 'envfit', 'coinertia', 'ord_biplot', 'dbmem', 'permanova', 'mantel', 'distance_decay',
  'mantel_correlogram', 'da_wilcoxon', 'ancombc_global', 'simper', 'enterotype', 'assoc_network', 'assoc_network_compare', 'random_forest', 'rarefy', 'normalize', 'combat', 'log_ratio',
  'zero_pattern', 'varpart', 'vif', 'nodf', 'mpd_ses', 'variation_array', 'alpha_power', 'pairwise_letters', 'structural_zeros', 'root_midpoint', 'list_methods', 'log_ratio_features', 'size_factors' )) {
  x <- suppressWarnings(suppressMessages(eval(SCHEMA_PROBES[[fn]], fx)))
  kinds <- c(kinds, mieco_kind(x))
  expect_identical(cli_plain(trip(x)), cli_plain(x), info = fn)
  # With the study too, whose axes have names of the result's.
  expect_identical(cli_plain(trip(x, list(counts = fx$counts, data = fx$meta))), cli_plain(x), info = paste(fn, 'and its study'))
  expect_identical(moxi_part(read_moxi(to, matrix = 'counts'), 'counts'), fx$counts + 0L, info = fn)
}
expect_identical(setdiff(c('alpha', 'alpha_test', 'dist', 'ord', 'test', 'features', 'types', 'network', 'model', 'table', 'batch', 'log_ratio'), kinds), character(0))


#------------------------------------------------------------------------------
# What other programs see.
#------------------------------------------------------------------------------
study <- list(counts = fx$counts, data = fx$meta)
seen  <- function (x, matrix) { trip(x, study); unclass(moxi_part(read_moxi(to, matrix = matrix, sparse = FALSE), 'counts')) }
bc    <- bray(fx$counts)

# Alpha diversity is a column of the samples' metadata; a table, a matrix.
trip(shannon(fx$counts), study)
got <- moxi_part(read_moxi(to), 'data')
expect_identical(got$shannon, as.vector(shannon(fx$counts)))
expect_identical(got$grp, as.data.frame(fx$meta)$grp)
pc <- normalize(fx$counts, 'percent')
expect_identical(as.vector(seen(pc, 'normalize')), as.vector(pc))
# So are coordinates, over the axes. Distances have samples on both sides, which no
# table of counts has: read_moxi() says so.
xy <- pcoa(bc)
expect_identical(as.vector(seen(xy, 'pcoa')), as.vector(xy))
expect_error(seen(bc, 'bray'), '"bray" is a table of "samples" by "samples"', fixed = TRUE)


#------------------------------------------------------------------------------
# Which part of a file an argument takes: the result or the study.
#------------------------------------------------------------------------------
takes <- function (x, wants, alone = FALSE) cli_takes(x, wants, alone)
expect_true(takes(bc, 'dist') && takes(pc, 'counts') && !takes(bc, 'counts') && takes(bc, 'counts', TRUE) && takes(bc, c('counts', 'dist')))
expect_true(!takes(bc, 'metadata') && takes(eval(SCHEMA_PROBES$enterotype, fx), 'metadata') && !takes(bc, 'tree') && takes(fx$tree, 'tree') && takes(1, 'values'))
expect_true(takes(shannon(fx$counts), c('values', 'counts')) && !takes(shannon(fx$counts), 'counts') && takes(pcoa(bc), c('tree', 'matrix')) && !takes(bc, c('tree', 'result')))
# (A LEfSe result of features with a taxonomy has a cladogram, for plot_tree().)
clades <- suppressWarnings(lefse(fx$cz, 'grp', fx$meta, n_bootstraps = 5L, taxonomy = paste0('k__K;p__P', rep(1:3, 4), ';g__', colnames(fx$cz))))
expect_true(takes(clades, c('tree', 'ordination', 'result')))

trip(bc)
expect_true(cli_result_read(to, 'x')$alone)
trip(bc, study)
expect_false(cli_result_read(to, 'x')$alone)
expect_null(cli_result_read(to, 'x', value = FALSE)$value)


#------------------------------------------------------------------------------
# A file whose name ends in .gz, one of another program, and one cut short.
#------------------------------------------------------------------------------
gz <- file.path(dir, 'x.moxi.gz')
cli_result_write(bc, list(fn = 'bray'), gz)
expect_identical(readBin(gz, 'raw', 2L), as.raw(c(0x1f, 0x8b)))
expect_identical(cli_result_read(gz, 'x')$value, bc)
expect_null(cli_result_read(system.file('extdata', 'example.moxi', package = 'mieco'), 'x'))
bytes <- readBin(to, 'raw', file.size(to))
writeBin(bytes[1:900], to)
expect_error(cli_result_read(to, 'x'), 'moxi file', class = 'mieco_input_error')
unlink(dir, recursive = TRUE)

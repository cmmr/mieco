# write_result() and read_result(): results of many classes (of every function: the
# validation tier's test-result_file.r), names of files, and what is no result file.

source('../schema_probes.r', local = TRUE)
source('../result_file.r', local = TRUE)

seen <- result_trips(c(
  'shannon', 'alpha_kruskal', 'alpha_lm', 'bray', 'beta_partition', 'pcoa', 'dbrda', 'cca', 'envfit', 'coinertia', 'ord_biplot', 'permanova', 'distance_decay', 'da_wilcoxon',
  'enterotype', 'assoc_network', 'assoc_network_compare', 'splsda', 'rarefy', 'normalize', 'combat', 'log_ratio', 'vif', 'alpha_power', 'root_midpoint', 'list_methods', 'read_moxi' ))
expect_identical(setdiff(c('mieco', 'data.frame', 'matrix', 'dist', 'phylo', 'moxi', 'alpha', 'ord', 'test', 'features', 'types', 'network', 'model', 'table', 'batch', 'log_ratio'), seen), character(0))

# With its history: the same sentences. A level's results, and a sparse table.
X    <- mieco::ex_counts
file <- tempfile(fileext = '.moxi.gz')
ord  <- pcoa(bray(X, norm = 'percent'), n_axes = 2)
write_result(ord, file)
expect_identical(readBin(file, 'raw', 2L), as.raw(c(0x1f, 0x8b)))
expect_identical(read_result(file), ord)
expect_identical(methods_text(read_result(file)), methods_text(ord))
expect_silent(write_result(1:3, file))   # In its place.
expect_identical(read_result(file), 1:3)
expect_identical(names(shannon(X)), names({ write_result(shannon(X), file); read_result(file) }))

# A split result.
meta <- data.frame(row.names = rownames(X), g = rep_len(c('a', 'b'), nrow(X)))
by   <- alpha_ttest(shannon(X), rep_len(c('u', 'u', 'v', 'v'), nrow(X)), meta, split = 'g')
write_result(by, file)
expect_identical(read_result(file), by)
write_result(shannon(X), file)

# What is none.
expect_error(write_result(ord), '`file` must be the name of a file.', class = 'mieco_input_error')
expect_error(write_result(file = file), '`x` is required', class = 'mieco_input_error')
expect_error(write_result(ord, '-'), '`file` must be the name of a file.', class = 'mieco_input_error')
expect_error(write_result(ord, tempdir()), 'is a folder', class = 'mieco_input_error')
expect_error(write_result(list(sum), file), 'can\'t hold an R object of type "builtin"', class = 'mieco_input_error')
expect_identical(names(shannon(X)), names(read_result(file)))   # (The file that was there stays.)
expect_error(read_result(NA), '`file` must be the name of a file.', class = 'mieco_input_error')
expect_error(read_result(tempfile()), 'there is no file', class = 'mieco_input_error')
expect_error(read_result(system.file('extdata', 'example.moxi', package = 'mieco')), 'a moxi file without a result: read it with read_moxi().', fixed = TRUE, class = 'mieco_input_error')
writeLines('a\tb', file)
expect_error(read_result(file), 'not a result file', class = 'mieco_input_error')
unlink(file)

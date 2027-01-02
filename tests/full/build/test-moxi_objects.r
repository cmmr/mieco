# A moxi object as the study of a call: its columns, by their names, for the subjects, the times, the
# batches and the negative controls. The same call with plain tables is the reference. An argument that is
# not given is not given, whatever the object says of itself. And that the class "moxi" is no trouble beside
# the moxi package's.

counts <- matrix(c(12, 3, 0, 7, 5, 9, 2, 0, 1, 14, 6, 8, 4, 0, 11, 2, 9, 5, 3, 3, 8, 1, 0, 6, 7, 2, 10, 4, 5, 13, 0, 9),
                 8, 4, dimnames = list(paste0('S', 1:8), paste0('F', 1:4)))
meta <- data.frame(
  row.names = rownames(counts), who = rep(c('anna', 'ben'), 4), day = rep(c(0, 7, 14, 21), each = 2), arm = rep(c('x', 'y'), 4),
  other = c('p', 'q', 'q', 'p', 'p', 'q', 'q', 'p'), conc = 1:8 + 0.5,
  neg = c(TRUE, FALSE, FALSE, NA, TRUE, FALSE, NA, FALSE),
  samp_category = c('negative control', 'sample', 'sample', 'Other', 'negative control', 'sample', NA, 'sample'), stringsAsFactors = FALSE )

x <- moxi_object(counts, meta)

bare  <- function (x) {
  x <- no_mieco(x)
  if (is.list(x) && is_mieco(x$forest)) x$forest <- no_mieco(x$forest)
  if (is_mieco(attr(x, 'dm'))) attr(x, 'dm') <- no_mieco(attr(x, 'dm'))
  if (!is.null(attr(x, 'fits'))) attr(x, 'fits') <- lapply(attr(x, 'fits'), no_mieco)
  x
}
same  <- function (a, b, info = NULL) expect_identical(bare(a), bare(b), info = info)
args  <- function (x) { h <- attr(x, '.mieco')$history; h[[length(h)]]$args }


# The functions that need them. ====

dm <- bray(counts)
a  <- shannon(counts)
same(nmit(x, 'who'), nmit(counts, 'who', meta))
expect_identical(as.vector(ctf(x, 'who', 'day', n_axes = 1)), as.vector(ctf(counts, 'who', 'day', meta, n_axes = 1)))
same(feature_volatility(x, 'who', 'day', seed = 1)$samples, feature_volatility(counts, 'who', 'day', data = meta, seed = 1)$samples)
same(principal_response_curves(x, 'arm', 'day', permutations = 0, plots = 'who'), principal_response_curves(counts, 'arm', 'day', meta, permutations = 0, plots = 'who'))
same(first_distances(dm, 'who', 'day', x), first_distances(dm, 'who', 'day', meta))
same(first_differences(a, 'who', 'day', x), first_differences(a, 'who', 'day', meta))
same(volatility(a, 'who', 'day', data = x), volatility(a, 'who', 'day', data = meta))
for (m in c('mean', 'slope', 'auc', 'change')) same(subject_summary(a, 'who', if (m != 'mean') 'day', x, measure = m), subject_summary(a, 'who', if (m != 'mean') 'day', meta, measure = m), info = m)
same(nmit(counts, 'who', x), nmit(counts, 'who', meta))
expect_identical(args(nmit(x, 'who'))$subjects, 'who')
expect_identical(args(first_distances(dm, 'who', 'day', x))[c('subjects', 'states')], list(subjects = 'who', states = 'day'))

# One that is missing is missing, and the tests that can be paired are not, whatever the object's attributes
# are called.
y <- x
y$attributes[c('subject_key', 'time_key', 'batch_key')] <- c('who', 'day', 'arm')
for (z in list(x, y)) {
  for (f in list(function () nmit(z), function () nmit(z, NULL), function () first_distances(dm, data = z), function () ctf(z, n_axes = 1), function () subject_summary(a, data = z)))
    expect_error(f(), '`subjects` is required', class = 'mieco_input_error', info = deparse(body(f)))
  expect_error(first_distances(dm, 'who', data = z), '`states` is required', class = 'mieco_input_error')
  expect_error(subject_summary(a, 'who', data = z, measure = 'slope'), '`states` is required', class = 'mieco_input_error')
  expect_error(principal_response_curves(z, 'arm', permutations = 0), '`time` is required', class = 'mieco_input_error')
  expect_error(combat(z), '`batch` is required', class = 'mieco_input_error')
  expect_error(decontam_not(z), '`neg` is required', class = 'mieco_input_error')
  expect_silent(got <- da_ttest(z, 'arm', pseudocount = 1))
  same(got, da_ttest(counts, 'arm', meta, pseudocount = 1))
  expect_error(mieco_check('nmit', list(), z), '`nmit()` needs `subjects`.', fixed = TRUE, class = 'mieco_input_error')
  expect_identical(mieco_check('nmit', list(subjects = 'who'), z), list(subjects = 'who'))
  expect_identical(mieco_check('alpha_wilcoxon', list(groups = 'arm'), z), list(groups = 'arm'))
}
expect_identical(names(mieco_data(y)), names(mieco_data(counts, meta)))


# MIxS's words for the negative controls. ====

same(decontam_not(counts, 'samp_category', meta), decontam_not(counts, meta$neg))
same(decontam_not(x, 'samp_category'), decontam_not(counts, meta$neg))
same(decontam_not(counts, factor(meta$samp_category)), decontam_not(counts, meta$neg))
expect_identical(attr(suppressMessages(decontam(x, conc = 'conc', neg = 'samp_category')), 'test'), 'combined')
expect_identical(attr(suppressMessages(decontam(x, conc = 'conc')), 'test'), 'frequency')
# (Of nothing but those words; and not when all are missing.)
expect_error(decontam_not(counts, 'arm', meta), 'must be logical', class = 'mieco_input_error')
for (v in list(rep(c('sample', 'blank'), 4), rep(NA_character_, 8))) expect_error(decontam_not(counts, v), class = 'mieco_input_error')
grDevices::pdf(NULL)
expect_identical(plot_frequency(x, 'F1', 'conc', 'samp_category')$neg, meta$neg)
expect_silent(drawn <- plot_frequency(x, 'F1', 'conc'))
expect_identical(drawn$neg, rep(FALSE, 8))
grDevices::dev.off()


# Written and read: each column as it is, subjects and batches among them. ====

file <- tempfile(fileext = '.moxi')
put  <- function (...) { biom_convert(list(...), 'moxi', file); read_moxi(file) }
y    <- put(counts = counts, data = meta)
expect_identical(vapply(y$axes, `[[`, NA, 'feature'), c(samples = FALSE, features = TRUE))
expect_identical(sort(names(y$attributes)), c('file_writer', 'file_written'))   # (No default, nor anything else.)
expect_identical(sample_data(y), meta)
same(nmit(y, 'who'), nmit(counts, 'who', meta))
own  <- transform(meta, who = c(3L, 1L, NA, 1L, 3L, 1L, 3L, 2L), arm = factor(arm, levels = c('y', 'x')), day = as.Date('2026-01-01') + day, run = rep(c(2L, 10L), 4))
expect_identical(sample_data(put(counts = counts, data = own)), own)
same(combat(put(counts = counts, data = own), 'run', norm = 'log'), combat(counts, 'run', data = own, norm = 'log'))


# A user's own attributes, of any name (data-raw/expected/read_moxi.r). ====

# Written again they are as they were, on everything; and in the file of a result, beside mieco's own.
named <- file.path('..', 'expected', 'read_moxi_keys.moxi')
x     <- read_moxi(named)
of    <- function (x) c(
  list(x$attributes[!names(x$attributes) %in% c('file_written', 'file_writer', 'derived_from', 'default') & !startsWith(names(x$attributes), 'mieco:')],
       x$axes$samples$field_info[['Body Site']]$attributes),
  lapply(list(x$axes$samples, x$axes$features, x$matrices[['matrix']], x$hierarchies$taxonomy, x$trees$phylogeny), `[[`, 'attributes') )
expect_true(all(c('Sampling Site', 'pH (water)', 'default_x', 'Default', ' ', intToUtf8(c(0x6E29, 0x5EA6))) %in% names(of(x)[[1L]])))
expect_true(all(lengths(of(x)) > 0L))
expect_identical(of(put(file = named)), of(x))
expect_identical(cli_main(c('bray', '--counts', named, '--result', file, '--out', tempfile())), 0L)
y <- read_moxi(file)
expect_identical(of(y), of(x))
expect_true('mieco:fn' %in% names(y$attributes))
expect_identical(as.vector(read_result(file)), as.vector(bray(x)))
unlink(file)


# The moxi package's class. ====

# Where that package is installed, both can be loaded: objects of either are the other's.
# (In an R of its own, as its methods for the class stay registered.)
if (nzchar(system.file(package = 'moxi')) && utils::packageVersion('moxi') >= '0.10.0') {
  code <- tempfile(fileext = '.r')
  writeLines(con = code, c(sprintf('.libPaths(%s)', paste(deparse(.libPaths()), collapse = '')), "
    library(mieco)
    library(moxi)
    same    <- function (a, b) stopifnot(identical(as.vector(a), as.vector(b)))
    stopifnot(!length(intersect(getNamespaceExports('mieco'), getNamespaceExports('moxi'))))
    counts  <- matrix((1:32 * 7) %% 11, 8, 4, dimnames = list(paste0('S', 1:8), paste0('F', 1:4)))
    meta    <- data.frame(who = rep(c('anna', 'ben'), 4), day = rep(c(0, 7, 14, 21), each = 2), row.names = rownames(counts), stringsAsFactors = FALSE)
    meta$samp_category <- rep(c('negative control', 'sample'), c(2, 6))
    example <- system.file('extdata', 'example.moxi', package = 'mieco')
    ours    <- read_moxi(example)
    theirs  <- moxi_read(example)
    stopifnot(identical(structure(ours, class = 'moxi'), theirs))
    text    <- format(theirs, width = 80)   # (Theirs is the first class of both.)
    stopifnot(identical(utils::capture.output(print(theirs)), text), identical(utils::capture.output(print(ours)), text))
    same(bray(theirs), bray(ours))
    x       <- moxi_new(counts, samples = meta)
    same(nmit(x, 'who'), nmit(counts, 'who', meta))
    same(decontam_not(x, 'samp_category')$p, decontam_not(counts, meta$samp_category == 'negative control')$p)
    file    <- tempfile(fileext = '.moxi')
    moxi_write(ours, file)
    stopifnot(identical(read_moxi(file)$matrices, ours$matrices))
    mieco:::biom_convert(list(counts = counts, data = meta), 'moxi', file)
    stopifnot(moxi_validate(file), identical(moxi_read(file)$axes$samples$fields$who, meta$who))
    # A sparse matrix without its missing cells, with the mark that says so.
    few     <- matrix(NA_real_, 40, 20, dimnames = list(paste0('S', 1:40), paste0('F', 1:20)))
    few[c(1, 41, 799)] <- c(3, 0, 5)
    moxi_write(moxi_new(few), file)
    if (requireNamespace('Matrix', quietly = TRUE)) {
      s <- moxi_matrix(file, sparse = TRUE)
      stopifnot(isS4(s), identical(attr(s, 'moxi_implicit'), 'missing'))
      same(observed(s), observed(few))
      same(observed(moxi_read(file, sparse = TRUE)), observed(few))
    }
    cat('done')"))
  out <- suppressWarnings(system2(file.path(R.home('bin'), 'Rscript'), c('--vanilla', shQuote(code)), stdout = TRUE, stderr = TRUE))
  expect_identical(utils::tail(out, 1L), 'done', info = paste(out, collapse = '\n'))
  unlink(code)
}

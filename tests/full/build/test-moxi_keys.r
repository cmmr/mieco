# What a moxi object says of its samples stands for arguments that a call lacks: its
# keys (`subject_key`, `time_key`) for `subjects`, `states` and `time`, and MIxS's
# `samp_category` for the negative controls. The same call with them named is the
# reference. And that the class "moxi" is no trouble beside the moxi package's.

counts <- matrix(c(12, 3, 0, 7, 5, 9, 2, 0, 1, 14, 6, 8, 4, 0, 11, 2, 9, 5, 3, 3, 8, 1, 0, 6, 7, 2, 10, 4, 5, 13, 0, 9),
                 8, 4, dimnames = list(paste0('S', 1:8), paste0('F', 1:4)))
meta <- data.frame(
  row.names = rownames(counts), who = rep(c('anna', 'ben'), 4), day = rep(c(0, 7, 14, 21), each = 2), arm = rep(c('x', 'y'), 4),
  other = c('p', 'q', 'q', 'p', 'p', 'q', 'q', 'p'), conc = 1:8 + 0.5,
  neg = c(TRUE, FALSE, FALSE, NA, TRUE, FALSE, NA, FALSE),
  samp_category = c('negative control', 'sample', 'sample', 'Other', 'negative control', 'sample', NA, 'sample'), stringsAsFactors = FALSE )

plain <- moxi_object(counts, meta[names(meta) != 'samp_category'])
x     <- plain
x$attributes$subject_key <- 'who'
x$attributes$time_key    <- 'day'
same  <- function (a, b, info = NULL) expect_identical(no_mieco(a), no_mieco(b), info = info)
args  <- function (x) { h <- attr(x, '.mieco')$history; h[[length(h)]]$args }


# The columns, by what they are for. ====

expect_null(moxi_roles(plain))
expect_identical(moxi_roles(x), c(subject = 'who', time = 'day'))
y <- x
y$axes$sample$attributes$time_key <- 'conc'   # The samples' own comes first.
expect_identical(moxi_roles(y), c(time = 'conc', subject = 'who'))
y$attributes$subject_key <- 'patient'         # The file's is of another table.
expect_identical(moxi_roles(y), c(time = 'conc'))
z <- moxi_object(counts, meta)
expect_identical(moxi_roles(z), c(controls = 'samp_category'))
z$axes$sample$fields$samp_category[] <- 'sample'
expect_null(moxi_roles(z))
expect_null(moxi_roles(moxi_object(counts)))
expect_true('keys: subject = who, time = day' %in% utils::capture.output(print(structure(x, class = c('moxi', 'mieco')))))


# The functions that need them. ====

dm <- bray(counts)
a  <- shannon(counts)
same(nmit(x), nmit(counts, 'who', meta))
expect_identical(as.vector(ctf(x, n_axes = 1)), as.vector(ctf(counts, 'who', 'day', meta, n_axes = 1)))
same(feature_volatility(x, seed = 1)$samples, feature_volatility(counts, 'who', 'day', data = meta, seed = 1)$samples)
same(principal_response_curves(x, 'arm', permutations = 0), principal_response_curves(counts, 'arm', 'day', meta, permutations = 0))
same(first_distances(dm, data = x), first_distances(dm, 'who', 'day', meta))
same(first_differences(a, data = x), first_differences(a, 'who', 'day', meta))
same(volatility(a, data = x), volatility(a, 'who', 'day', data = meta))
for (m in c('mean', 'slope', 'auc', 'change')) same(subject_summary(a, data = x, measure = m), subject_summary(a, 'who', if (m != 'mean') 'day', meta, measure = m), info = m)
same(nmit(counts, data = x), nmit(counts, 'who', meta))

# The record of the call names the column, as if the caller had.
expect_identical(args(nmit(x))$subjects, 'who')
expect_identical(args(first_distances(dm, data = x))[c('subjects', 'states')], list(subjects = 'who', states = 'day'))

# One that is given is used, and one of them alone may be; NULL is given, too.
same(nmit(x, 'other'), nmit(counts, 'other', meta))
same(first_distances(dm, 'other', data = x), first_distances(dm, 'other', 'day', meta))
expect_error(nmit(x, NULL), '`subjects` is required', class = 'mieco_input_error')
same(volatility(a, NULL, data = x), volatility(a, NULL, 'day', data = meta))
# A data frame says nothing of its columns, nor does an object without keys.
expect_error(nmit(x, data = meta), '`subjects`', class = 'mieco_input_error')
expect_error(nmit(plain), '`subjects`', class = 'mieco_input_error')

# A test that does without subjects isn't made a paired one.
same(alpha_wilcoxon(a, 'arm', x), alpha_wilcoxon(a, 'arm', meta))
same(da_wilcoxon(x, 'arm'), da_wilcoxon(counts, 'arm', meta))


# The negative controls. ====

z <- moxi_object(counts, meta)
expect_identical(category_negative(meta$samp_category), meta$neg)
expect_identical(category_negative(factor(meta$samp_category)), meta$neg)
for (v in list(c('sample', 'blank'), c(NA_character_, NA), 1:2, NULL)) expect_null(category_negative(v))
same(decontam_not(z), decontam_not(counts, meta$neg))
same(decontam_not(counts, 'samp_category', meta), decontam_not(counts, meta$neg))
same(decontam_not(counts, factor(meta$samp_category)), decontam_not(counts, meta$neg))
same(decontam(z, method = 'prevalence'), decontam(counts, neg = 'neg', data = meta, method = 'prevalence'))
expect_identical(attr(suppressMessages(decontam(z, conc = 'conc')), 'test'), 'combined')
expect_identical(attr(suppressMessages(decontam(z, conc = 'conc', neg = NULL)), 'test'), 'frequency')
expect_identical(attr(suppressMessages(decontam(plain, conc = 'conc')), 'test'), 'frequency')
expect_identical(args(decontam_not(z))$neg, 'samp_category')
expect_error(decontam_not(plain), '`neg` is required', class = 'mieco_input_error')
expect_error(decontam_not(counts, 'arm', meta), 'must be logical', class = 'mieco_input_error')
grDevices::pdf(NULL)
expect_identical(plot_frequency(z, 'F1', 'conc')$neg, meta$neg)
expect_identical(plot_frequency(z, 'F1', 'conc', NULL)$neg, rep(FALSE, 8))
grDevices::dev.off()


# Written: `mieco convert --keys`, and the core's own (biom_convert()). ====

file <- tempfile(fileext = '.moxi')
put  <- function (...) { biom_convert(list(...), 'moxi', file); read_moxi(file) }
y    <- put(counts = counts, data = meta, keys = c(subject = 'who', time = 'day'))
expect_identical(y$attributes[c('subject_key', 'time_key')], list(subject_key = 'who', time_key = 'day'))
expect_identical(vapply(y$axes, `[[`, '', 'role'), c(sample = 'sample', subject = 'subject', feature = 'feature'))
expect_identical(row.names(y$axes$subject$fields), c('anna', 'ben'))
expect_identical(sample_data(y), meta)
same(nmit(y), nmit(counts, 'who', meta))
# Subjects that are numbers or a factor become their names; times keep their type.
own  <- transform(meta, who = c(3L, 1L, NA, 1L, 3L, 1L, 3L, 2L), arm = factor(arm, levels = c('y', 'x')), day = as.Date('2026-01-01') + day)
expect_identical(sample_data(put(counts = counts, data = own, keys = c(subject = 'who')))$who, c('3', '1', NA, '1', '3', '1', '3', '2'))
expect_identical(sample_data(put(counts = counts, data = own, keys = list(time = 'day', subject = 'arm')))[c('day', 'arm')], transform(own[c('day', 'arm')], arm = as.character(arm)))
for (bad in list(c(subject = 'zz'), c(time = 'who'), c(time = 'neg'), c(day = 'day'), 'who', c(time = 'day', time = 'conc'), list(time = 1), c(time = NA_character_)))
  expect_error(put(counts = counts, data = meta, keys = bad), '`keys`', class = 'mieco_input_error', info = toString(bad))

# To a file that is there: all of it stays, and the keys are its own unless they are
# other tables' too. (Its subjects are those of the table that it has, where these are all.)
edge <- file.path('..', 'expected', 'read_moxi.moxi')
was  <- read_moxi(edge)
now  <- put(file = edge, matrix = 'part', keys = c(subject = 'site', time = 'dose'))
expect_identical(names(now$matrices), names(was$matrices))
for (part in c('matrices', 'trees', 'hierarchies')) expect_identical(now[[part]], was[[part]], info = part)
expect_identical(now$attributes$time_key, 'dose')
expect_identical(sample_data(read_moxi(file, 'whole'))$site, as.character(sample_data(read_moxi(edge, 'whole'))$site))
types <- file.path('..', 'expected', 'read_moxi_types.moxi')
now  <- put(file = types, keys = c(subject = 'who', time = 'time'))
expect_identical(now$axes$sample$attributes$time_key, 'time')
expect_identical(now$attributes$time_key, 'date')
expect_identical(moxi_roles(now)[c('subject', 'time')], c(subject = 'who', time = 'time'))
expect_identical(sum(vapply(now$axes, `[[`, '', 'role') == 'subject'), 1L)
# One column can't be both: in the call, or by what the file says already.
expect_error(put(counts = counts, data = meta, keys = c(subject = 'day', time = 'day')), 'both the subject and the time', class = 'mieco_input_error')
held <- tempfile(fileext = '.moxi')
biom_convert(list(counts = counts, data = meta, keys = c(time = 'day')), 'moxi', held)
for (more in list(list(), list(data = meta)))
  expect_error(biom_convert(c(list(file = held, keys = c(subject = 'day')), more), 'moxi', tempfile()), 'both the subject and the time', class = 'mieco_input_error')
# New metadata: a key goes with its column, and stays where the column does.
expect_identical(put(file = held, data = meta[c('who', 'day')], keys = c(subject = 'who'))$attributes[c('subject_key', 'time_key')], list(subject_key = 'who', time_key = 'day'))
expect_null(put(file = held, data = meta['arm'])$attributes$time_key)
unlink(c(file, held))


# The moxi package's class. ====

# Where that package is installed, both can be loaded: objects of either are the other's.
# (In an R of its own, as its methods for the class stay registered.)
if (nzchar(system.file(package = 'moxi')) && utils::packageVersion('moxi') >= '0.6.0') {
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
    x       <- moxi_new(counts, samples = meta, keys = c(subject = 'who', time = 'day'))
    same(nmit(x), nmit(counts, 'who', meta))
    same(decontam_not(x)$p, decontam_not(counts, meta$samp_category == 'negative control')$p)
    file    <- tempfile(fileext = '.moxi')
    moxi_write(ours, file)
    stopifnot(identical(read_moxi(file)$matrices, ours$matrices))
    mieco:::biom_convert(list(counts = counts, data = meta, keys = c(subject = 'who', time = 'day')), 'moxi', file)
    stopifnot(moxi_validate(file), identical(moxi_keys(moxi_read(file)), c(subject = 'who', time = 'day')))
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

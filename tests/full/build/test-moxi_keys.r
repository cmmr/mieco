# What a moxi object says of its samples stands for arguments that a call lacks, when
# key defaults are on (?mieco_key_defaults): its keys (`subject_key`, `time_key`,
# `batch_key`) for `subjects`, `plots`, `states`, `time` and `batch`, and MIxS's
# `samp_category` for the negative controls. The same call with them named is the
# reference; off, it is that without them. A message and the history say what was taken. And that the class "moxi" is no trouble beside the moxi package's.

was_on  <- options(mieco.key_defaults = NULL)
was_env <- Sys.getenv('MIECO_KEY_DEFAULTS', NA)
Sys.unsetenv('MIECO_KEY_DEFAULTS')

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
# (The forest of feature_volatility(), and each fit of a split, and the distances of ctf(), have the history too.)
bare  <- function (x) {
  x <- no_mieco(x)
  if (is.list(x) && is_mieco(x$forest)) x$forest <- no_mieco(x$forest)
  if (is_mieco(attr(x, 'dm'))) attr(x, 'dm') <- no_mieco(attr(x, 'dm'))
  if (!is.null(attr(x, 'fits'))) attr(x, 'fits') <- lapply(attr(x, 'fits'), no_mieco)
  x
}
same  <- function (a, b, info = NULL) expect_identical(bare(a), bare(b), info = info)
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
y$axes$sample$attributes$time_key <- NA_character_   # An axis can say that it has no such key.
expect_null(moxi_roles(y))
y$axes$sample$attributes <- list(subject_key = NA)
y$attributes[c('subject_key', 'batch_key')] <- c('who', 'arm')
expect_identical(moxi_roles(y), c(time = 'day', batch = 'arm'))
y$attributes$time_key <- NA_character_               # Of the file, as if it weren't there.
expect_identical(moxi_roles(y), c(batch = 'arm'))
expect_null(moxi_roles(moxi_object(counts)))
expect_true('keys: subject = who, time = day' %in% utils::capture.output(print(structure(x, class = c('moxi', 'mieco')))))


# The functions that need them. ====

options(mieco.key_defaults = TRUE)

dm <- bray(counts)
a  <- shannon(counts)
same(nmit(x), nmit(counts, 'who', meta))
expect_identical(as.vector(ctf(x, n_axes = 1)), as.vector(ctf(counts, 'who', 'day', meta, n_axes = 1)))
same(feature_volatility(x, seed = 1)$samples, feature_volatility(counts, 'who', 'day', data = meta, seed = 1)$samples)
same(principal_response_curves(x, 'arm', permutations = 0), principal_response_curves(counts, 'arm', 'day', meta, permutations = 0, plots = 'who'))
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

# A file without the key says so where the argument can't be done without.
expect_error(nmit(plain), 'The file has no `subject_key` that says which column it is, either', class = 'mieco_input_error')
expect_error(first_distances(dm, data = plain), 'no `subject_key`', class = 'mieco_input_error')
expect_error(first_distances(dm, 'who', data = plain), 'no `time_key`', class = 'mieco_input_error')
expect_error(principal_response_curves(plain, 'arm', permutations = 0), 'no `time_key`', class = 'mieco_input_error')
expect_error(ctf(plain, n_axes = 1), 'no `subject_key`', class = 'mieco_input_error')
expect_error(subject_summary(a, 'who', data = plain, measure = 'slope'), 'no `time_key`', class = 'mieco_input_error')
expect_error(combat(plain), 'no `batch_key`', class = 'mieco_input_error')
expect_error(decontam_not(plain), 'no column `samp_category` with a "negative control"', class = 'mieco_input_error')
expect_false(grepl('file', conditionMessage(tryCatch(nmit(counts, data = meta), error = identity))))   # (A data frame isn't one.)


# Every argument that a key stands for, of every function: on, what is taken, what is
# said, and what the history says; off, that nothing is. ====

# Sixteen samples of eight people, each on two days, with a treatment of their own, `fixed`.
set.seed(4)
big   <- matrix(rnbinom(16 * 8, mu = 30, size = 2), 16, 8, dimnames = list(paste0('S', 1:16), paste0('F', 1:8)))
big[3, 4] <- 0   # (ctf() needs one.)
pairs <- data.frame(
  row.names = rownames(big), who = rep(paste0('p', 1:8), 2), day = rep(c(0, 7), each = 8), arm = rep(c('x', 'y'), each = 8), fixed = rep(c('u', 'v'), 8),
  run = rep(rep(c('r1', 'r2'), each = 2), 4), conc = 1:16 + 0.5, samp_category = rep(c('negative control', 'sample', 'sample', 'negative control'), 4), stringsAsFactors = FALSE )
w <- moxi_object(big, pairs)
w$attributes[c('subject_key', 'time_key', 'batch_key')] <- c('who', 'day', 'run')
D <- bray(big)
A <- shannon(big)
heard <- function (call) {   # The value (or an error), and what mieco_keys said.
  said  <- NULL
  value <- withCallingHandlers(suppressWarnings(tryCatch(call, error = identity)), message = function (m) {
    if (inherits(m, 'mieco_keys')) said <<- c(said, list(m))
    invokeRestart('muffleMessage')
  })
  list(value = value, said = said)
}
WORD <- c(subjects = 'subject_key', plots = 'subject_key', states = 'time_key', time = 'time_key', batch = 'batch_key', neg = 'samp_category')
COL  <- c(subjects = 'who', plots = 'who', states = 'day', time = 'day', batch = 'run', neg = 'samp_category')
last <- function (x) { h <- attr(x, '.mieco')$history; if (length(h)) h[[length(h)]] }
SEEN <- character(0)

# `f(x, d, ...)`: a call with the counts `x` and the metadata `d`. `of`: the arguments that
# the keys give; `needs`: those of them that it can't do without; `more`: what is said beside.
taken <- function (f, of, needs = NULL, more = NULL, counts_too = 'x' %in% all.names(body(f))) {
  info <- deparse(body(f))[[1L]]
  SEEN <<- c(SEEN, paste(as.character(body(f)[[1L]]), of))
  want <- heard(do.call(f, c(list(big, pairs), as.list(COL[of]))))$value
  expect_false(inherits(want, 'error'), info = info)
  for (d in c(list(list(big, w)), if (counts_too) list(list(w, NULL)))) {
    options(mieco.key_defaults = TRUE)
    got <- heard(do.call(f, d))
    if (inherits(got$value, 'error')) { expect_identical(conditionMessage(got$value), '', info = info); next }
    same(got$value, want, info = info)
    expect_identical(length(got$said), 1L, info = info)
    m <- got$said[[1L]]
    expect_identical(m$value[of], COL[of], info = info)
    for (nm in of) expect_true(grepl(sprintf("%s: column '%s' (the file's %s)", nm, COL[[nm]], if (nm == 'neg') 'negative controls' else WORD[[nm]]), m$message, fixed = TRUE), info = info)
    for (x in more) expect_true(grepl(x, m$message, fixed = TRUE), info = info)
    # (subject_summary() returns a plain data frame, without a history.)
    if (is_mieco(want)) {
      h <- last(got$value)
      expect_identical(unlist(h$args[of]), COL[of], info = info)
      expect_identical(h$keys[of], as.list(WORD[of]), info = info)
      expect_true(h$key_defaults, info = info)
      g <- last(want)
      expect_identical(h$args[order(names(h$args))], g$args[order(names(g$args))], info = info)
      expect_true(any(grepl("# From the file's keys: ", utils::capture.output(print(got$value)), fixed = TRUE)), info = info)
      text <- methods_text(got$value)[[1L]]
      for (nm in of) expect_true(grepl(sprintf("%s = '%s'", nm, COL[[nm]]), text, fixed = TRUE), info = info)
    }

    options(mieco.key_defaults = FALSE)
    off <- heard(do.call(f, d))
    expect_null(off$said, info = info)
    if (length(needs)) {
      expect_inherits(off$value, 'mieco_input_error', info = info)
      expect_identical(off$value$arg, needs[[1L]], info = info)
      expect_true(grepl(sprintf("The file has %s '%s', which is taken only when key defaults are on: with --key-defaults or MIECO_KEY_DEFAULTS=1",
                                if (needs[[1L]] == 'neg') 'negative controls in column' else sprintf('the `%s`', WORD[[needs[[1L]]]]), COL[[needs[[1L]]]]), conditionMessage(off$value), fixed = TRUE), info = info)
    }
    else {
      ref <- heard(f(big, pairs))$value
      if (inherits(ref, 'error')) expect_identical(conditionMessage(off$value), conditionMessage(ref), info = info)
      else {
        same(off$value, ref, info = info)
        # (`omitted` has `data` where it was given apart from the counts.)
        expect_identical(last(off$value)[c('fn', 'args', 'keys')], last(ref)[c('fn', 'args', 'keys')], info = info)
      }
    }
  }
  options(mieco.key_defaults = TRUE)
}
PAIRED <- 'so the test is paired: give NULL for an unpaired one'
WHOLE  <- 'so whole subjects are permuted: give NULL to permute samples'
taken(function (x, d, ...) alpha_wilcoxon(A, 'arm', d, ...), 'subjects', more = PAIRED)
taken(function (x, d, ...) alpha_ttest(A, 'arm', d, ...), 'subjects', more = PAIRED)
taken(function (x, d, ...) da_wilcoxon(x, 'arm', d, ...), 'subjects', more = PAIRED)
taken(function (x, d, ...) da_ttest(x, 'arm', d, ...), 'subjects', more = PAIRED)
taken(function (x, d, ...) alpha_test(A, 'wilcoxon', 'arm', d, ...), 'subjects', more = PAIRED)
taken(function (x, d, ...) da_test(x, 'da_ttest', 'arm', d, ...), 'subjects', more = PAIRED)
taken(function (x, d, ...) da_sensitivity(x, 'da_ttest', groups = 'arm', data = d, ...), 'subjects', more = PAIRED)
taken(function (x, d, ...) alpha_wilcoxon(A, 'arm', d, split = 'fixed', ...), 'subjects', more = PAIRED)
taken(function (x, d, ...) dysbiosis_score(D, 'fixed', 'u', d, ...), 'subjects', more = 'leaves out the controls of its own subject')
taken(function (x, d, ...) rademu(x, groups = 'fixed', data = d, ...), 'subjects', more = 'repeated measures')
taken(function (x, d, ...) permanova(D, ~ fixed, d, permutations = 9, ...), 'plots', more = WHOLE)
taken(function (x, d, ...) dist_test(D, 'permanova', 'fixed', d, permutations = 9, ...), 'plots', more = WHOLE)
taken(function (x, d, ...) principal_response_curves(x, 'fixed', data = d, permutations = 9, ...), c('plots', 'time'), needs = 'time', more = WHOLE)
taken(function (x, d, ...) nmit(x, data = d, ...), 'subjects', needs = 'subjects')
taken(function (x, d, ...) ctf(x, data = d, n_axes = 1, ...), c('subjects', 'states'), needs = 'subjects')
taken(function (x, d, ...) feature_volatility(x, data = d, seed = 1, ...), c('subjects', 'states'), needs = 'states')
taken(function (x, d, ...) first_distances(D, data = d, ...), c('subjects', 'states'), needs = 'subjects')
taken(function (x, d, ...) first_differences(A, data = d, ...), c('subjects', 'states'), needs = 'subjects')
taken(function (x, d, ...) volatility(A, data = d, ...), c('subjects', 'states'), needs = 'states')
taken(function (x, d, ...) subject_summary(A, data = d, ...), 'subjects', needs = 'subjects')
taken(function (x, d, ...) subject_summary(A, data = d, measure = 'slope', ...), c('subjects', 'states'), needs = 'subjects')
taken(function (x, d, ...) decontam(x, conc = 'conc', data = d, ...), c('batch', 'neg'), more = c('each batch is scored on its own and the scores combined: give NULL', 'give NULL for none'))
taken(function (x, d, ...) decontam_not(x, data = d, ...), 'neg', needs = 'neg')
grDevices::pdf(NULL)
taken(function (x, d, ...) plot_frequency(x, 'F1', 'conc', data = d, ...), 'neg', more = 'give NULL for none')
grDevices::dev.off()
taken(function (x, d, ...) batch_correct(x, 'combat_seq', data = d, ...), 'batch', needs = 'batch')
taken(function (x, d, ...) combat(x, data = d, norm = 'log', ...), 'batch', needs = 'batch')
taken(function (x, d, ...) combat_seq(x, data = d, ...), 'batch', needs = 'batch')
taken(function (x, d, ...) conqur(x, data = d, ...), 'batch', needs = 'batch')
taken(function (x, d, ...) conqur_tune(x, data = d, ...), 'batch', needs = 'batch')
taken(function (x, d, ...) mmuphin(x, data = d, ...), 'batch', needs = 'batch')
taken(function (x, d, ...) percentile_norm(x, groups = 'fixed', control = 'u', data = d, min_controls = 2, ...), 'batch', more = 'give NULL for one batch')

# These are all of them: a function with such an argument is here.
has <- lapply(stats::setNames(nm = native_functions()), function (fn) intersect(names(WORD), native_takes(fn)))
expect_identical(setdiff(unlist(lapply(names(has), function (fn) paste(rep(fn, length(has[[fn]])), has[[fn]]))), SEEN), character(0))

# One that is given is used, NULL too: nothing is taken, and nothing said.
silent <- function (call, ref) {
  got <- heard(call)
  expect_null(got$said)
  same(got$value, heard(ref)$value)
  expect_null(last(got$value)$keys)
}
silent(alpha_wilcoxon(A, 'arm', w, subjects = NULL), alpha_wilcoxon(A, 'arm', pairs))
silent(da_ttest(w, 'arm', subjects = NULL), da_ttest(big, 'arm', pairs))
silent(da_test(w, 'da_ttest', 'arm', subjects = NULL), da_ttest(big, 'arm', pairs))
silent(rademu(w, groups = 'fixed', subjects = NULL), rademu(big, groups = 'fixed', data = pairs))
silent(permanova(D, ~ arm, w, permutations = 9, plots = NULL), permanova(D, ~ arm, pairs, permutations = 9))
silent(decontam(w, conc = 'conc', neg = NULL, batch = NULL), decontam(big, conc = 'conc', data = pairs))
silent(dysbiosis_score(D, 'fixed', 'u', w, subjects = pairs$fixed), dysbiosis_score(D, 'fixed', 'u', pairs, subjects = pairs$fixed))
silent(percentile_norm(w, NULL, 'fixed', 'u', min_controls = 2), percentile_norm(big, NULL, 'fixed', 'u', pairs, min_controls = 2))
expect_error(combat(w, NULL), '`batch` is required', class = 'mieco_input_error')
# Nor with `strata`, or a matrix of permutations.
silent(da_wilcoxon(w, 'arm', strata = 'fixed'), da_wilcoxon(big, 'arm', pairs, strata = 'fixed'))
silent(permanova(D, ~ arm, w, permutations = 9, strata = 'who'), permanova(D, ~ arm, pairs, permutations = 9, strata = 'who'))
orders <- rbind(16:1, c(2:16, 1L))
silent(permanova(D, ~ arm, w, permutations = orders), permanova(D, ~ arm, pairs, permutations = orders))
# What changes within a subject can't be tested by permuting whole ones: the error says what to do.
expect_error(suppressMessages(permanova(D, ~ arm, w, permutations = 9)), 'give `strata` in place of `plots`', class = 'mieco_input_error')
# `strata`, blocks of any kind, is never taken.
silent(anosim(D, 'arm', w, permutations = 9), anosim(D, 'arm', pairs, permutations = 9))


# The switch. ====

on <- function () length(heard(da_ttest(w, 'arm'))$said) == 1L
for (v in list(NULL, FALSE, TRUE)) for (env in list(NA, '', '0', 'false', 'FALSE', '1', 'true', 'True')) {
  options(mieco.key_defaults = v)
  if (is.na(env)) Sys.unsetenv('MIECO_KEY_DEFAULTS') else Sys.setenv(MIECO_KEY_DEFAULTS = env)
  expect_identical(on(), if (is.null(v)) env %in% c('1', 'true', 'True') else v, info = paste(deparse(v), env))
}
options(mieco.key_defaults = NULL)
Sys.setenv(MIECO_KEY_DEFAULTS = 'yes')
expect_error(da_ttest(w, 'arm'), 'MIECO_KEY_DEFAULTS must be 1 or true, or 0 or false, not "yes"', class = 'mieco_input_error')
expect_silent(suppressMessages(da_ttest(big, 'arm', pairs, pseudocount = 1)))   # (Nothing asks.)
Sys.unsetenv('MIECO_KEY_DEFAULTS')
options(mieco.key_defaults = 'yes')
expect_error(da_ttest(w, 'arm'), '`mieco.key_defaults` must be TRUE or FALSE', class = 'mieco_input_error')
options(mieco.key_defaults = TRUE)


# mieco_check(), mieco_resolve() and mieco_data() know the keys. ====

for (d in list(w, mieco_data(w))) {
  expect_identical(mieco_check('nmit', list(), d), list(subjects = 'who'))
  expect_identical(mieco_check('first_distances', list(), d)[c('subjects', 'states')], list(subjects = 'who', states = 'day'))
  expect_identical(mieco_check('da_test', list(test = 'da_ttest', groups = 'arm'), d)$subjects, 'who')
  expect_identical(mieco_check('decontam_not', list(), d), list(neg = 'samp_category'))
  expect_identical(mieco_check('combat', list(), d), list(batch = 'run'))
  r <- mieco_resolve('alpha_wilcoxon', list(groups = 'arm'), d)
  expect_identical(r$args, list(groups = 'arm', subjects = 'who'))
  expect_identical(r$notes[[1L]]$arg, 'subjects')
  expect_true(grepl(PAIRED, r$notes[[1L]]$message, fixed = TRUE))
  expect_null(mieco_check('alpha_wilcoxon', list(groups = 'arm', subjects = NULL), d)$subjects)
  expect_identical(mieco_check('nmit', list(subjects = 'fixed'), d), list(subjects = 'fixed'))
  expect_identical(length(mieco_resolve('nmit', list(), d, supplies = 'subjects')$notes), 0L)
  options(mieco.key_defaults = FALSE)
  expect_error(mieco_check('nmit', list(), d), "`nmit()` needs `subjects`. The file has the `subject_key` 'who', which is taken only when", class = 'mieco_input_error', fixed = TRUE)
  expect_identical(mieco_check('alpha_wilcoxon', list(groups = 'arm'), d), list(groups = 'arm'))
  options(mieco.key_defaults = TRUE)
}
expect_identical(mieco_data(w)$keys, list(subject = 'who', time = 'day', batch = 'run', controls = 'samp_category'))
expect_null(mieco_data(big, pairs)$keys)
for (d in list(plain, mieco_data(plain))) expect_error(mieco_check('nmit', list(), d), 'needs `subjects`. The file has no `subject_key`', class = 'mieco_input_error')
expect_error(mieco_check('nmit', list(), meta), 'needs `subjects`.$', class = 'mieco_input_error')
expect_error(mieco_check('nmit', list(), list(keys = list(who = 'x'))), '`data$keys` must name columns', class = 'mieco_input_error', fixed = TRUE)


# MIxS's words for the negative controls. ====

z <- moxi_object(counts, meta)
expect_identical(category_negative(meta$samp_category), meta$neg)
expect_identical(category_negative(factor(meta$samp_category)), meta$neg)
for (v in list(c('sample', 'blank'), c(NA_character_, NA), 1:2, NULL)) expect_null(category_negative(v))
same(decontam_not(counts, 'samp_category', meta), decontam_not(counts, meta$neg))
same(decontam_not(counts, factor(meta$samp_category)), decontam_not(counts, meta$neg))
expect_identical(attr(suppressMessages(decontam(z, conc = 'conc')), 'test'), 'combined')
expect_identical(attr(suppressMessages(decontam(z, conc = 'conc', neg = NULL)), 'test'), 'frequency')
expect_error(decontam_not(counts, 'arm', meta), 'must be logical', class = 'mieco_input_error')
grDevices::pdf(NULL)
drawn <- heard(plot_frequency(z, 'F1', 'conc'))
expect_identical(drawn$value$neg, meta$neg)
expect_identical(conditionMessage(drawn$said[[1L]]), "neg: column 'samp_category' (the file's negative controls): give NULL for none.")
expect_null(heard(plot_frequency(z, 'F1', 'conc', NULL))$said)
options(mieco.key_defaults = FALSE)
drawn <- heard(plot_frequency(z, 'F1', 'conc'))
expect_identical(drawn$value$neg, rep(FALSE, 8))
expect_null(drawn$said)
expect_identical(attr(suppressMessages(decontam(z, conc = 'conc')), 'test'), 'frequency')
options(mieco.key_defaults = TRUE)
grDevices::dev.off()


# Written: `mieco convert --keys`, and the core's own (biom_convert()). ====

file <- tempfile(fileext = '.moxi')
put  <- function (...) { biom_convert(list(...), 'moxi', file); read_moxi(file) }
y    <- put(counts = counts, data = meta, keys = c(subject = 'who', time = 'day'))
expect_identical(y$attributes[c('subject_key', 'time_key')], list(subject_key = 'who', time_key = 'day'))
expect_identical(vapply(y$axes, `[[`, NA, 'feature'), c(sample = FALSE, subject = FALSE, feature = TRUE))
expect_identical(row.names(y$axes$subject$fields), c('anna', 'ben'))
expect_identical(sample_data(y), meta)
same(nmit(y), nmit(counts, 'who', meta))
# Subjects that are numbers or a factor become their names; times keep their type.
own  <- transform(meta, who = c(3L, 1L, NA, 1L, 3L, 1L, 3L, 2L), arm = factor(arm, levels = c('y', 'x')), day = as.Date('2026-01-01') + day)
expect_identical(sample_data(put(counts = counts, data = own, keys = c(subject = 'who')))$who, c('3', '1', NA, '1', '3', '1', '3', '2'))
expect_identical(sample_data(put(counts = counts, data = own, keys = list(time = 'day', subject = 'arm')))[c('day', 'arm')], transform(own[c('day', 'arm')], arm = as.character(arm)))
for (bad in list(c(subject = 'zz'), c(time = 'who'), c(time = 'neg'), c(day = 'day'), 'who', c(time = 'day', time = 'conc'), list(time = 1), c(time = NA_character_), c(batch = 'neg'), c(batch = 'arm', subject = 'arm')))
  expect_error(put(counts = counts, data = meta, keys = bad), '`keys`', class = 'mieco_input_error', info = toString(bad))

# Batches are names: text and a factor as they are, whole numbers as a factor in their order.
runs <- transform(meta, run = rep(c(2L, 10L), 4), plate = factor(rep(c('q', 'p'), 4), levels = c('q', 'p')))
y    <- put(counts = counts, data = runs, keys = c(batch = 'run'))
expect_identical(y$attributes$batch_key, 'run')
expect_identical(sample_data(y)$run, factor(runs$run))
expect_identical(sample_data(put(counts = counts, data = runs, keys = c(batch = 'plate')))$plate, runs$plate)
same(combat(y, norm = 'log'), combat(counts, 'run', data = runs, norm = 'log'))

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
expect_identical(sum(grepl('^subject', names(now$axes))), 1L)
# One column can't be both: in the call, or by what the file says already.
expect_error(put(counts = counts, data = meta, keys = c(subject = 'day', time = 'day')), 'both the subject and the time', class = 'mieco_input_error')
held <- tempfile(fileext = '.moxi')
biom_convert(list(counts = counts, data = meta, keys = c(time = 'day')), 'moxi', held)
for (more in list(list(), list(data = meta)))
  expect_error(biom_convert(c(list(file = held, keys = c(subject = 'day')), more), 'moxi', tempfile()), 'both the subject and the time', class = 'mieco_input_error')
# New metadata: a key goes with its column, and stays where the column does.
expect_identical(put(file = held, data = meta[c('who', 'day')], keys = c(subject = 'who'))$attributes[c('subject_key', 'time_key')], list(subject_key = 'who', time_key = 'day'))
expect_null(put(file = held, data = meta['arm'])$attributes$time_key)
unlink(held)


# A user's own attributes, of any name (data-raw/expected/read_moxi.r). ====

# Written again they are as they were, on everything, with a key added or not; and in the
# file of a result, beside mieco's own.
named <- file.path('..', 'expected', 'read_moxi_keys.moxi')
x     <- read_moxi(named)
of    <- function (x) c(
  list(x$attributes[!names(x$attributes) %in% c('file_written', 'file_writer', 'derived_from', 'subject_key', 'default') & !startsWith(names(x$attributes), 'mieco:')],
       x$axes$sample$field_info[['Body Site']]$attributes),
  lapply(list(x$axes$sample, x$axes$feature, x$matrices[['matrix']], x$hierarchies$taxonomy, x$trees$phylogeny), `[[`, 'attributes') )
expect_true(all(c('Sampling Site', 'pH (water)', 'default_x', 'Default', ' ', intToUtf8(c(0x6E29, 0x5EA6))) %in% names(of(x)[[1L]])))
expect_true(all(lengths(of(x)) > 0L))
expect_identical(of(put(file = named)), of(x))
y <- put(file = named, keys = c(subject = 'who'))
expect_identical(of(y), of(x))
expect_identical(y$attributes[['subject_key']], 'who')
expect_identical(cli_main(c('bray', '--counts', named, '--result', file, '--out', tempfile())), 0L)
y <- read_moxi(file)
expect_identical(of(y), of(x))
expect_true('mieco:fn' %in% names(y$attributes))
expect_identical(as.vector(read_result(file)), as.vector(bray(x)))
unlink(file)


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
    options(mieco.key_defaults = TRUE)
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

options(was_on)
if (!is.na(was_env)) Sys.setenv(MIECO_KEY_DEFAULTS = was_env)

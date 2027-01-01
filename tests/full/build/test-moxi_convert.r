# A file that is made from a moxi file keeps all that it holds, but for what the call gives in
# the place of a part (src/core/moxi_derive.c; plans/core_moxi.md, 7): `mieco convert` and the
# result files. convert_study.moxi has something of everything (data-raw/expected/convert_study.r).
# Both programs are held to one another, and to the bytes that they write, in test-cli_c.r.

# (What the files say of when they were made; and of how long it took, which is else left out with that.)
was_told <- Sys.getenv('MIECO_STEP_DURATION', NA)
Sys.setenv(MIECO_STEP_DURATION = '2.5')
was_epoch <- Sys.getenv('SOURCE_DATE_EPOCH', NA)
Sys.setenv(SOURCE_DATE_EPOCH = '1700000000')

full <- file.path('..', 'expected', 'convert_study.moxi')
was  <- read_moxi(full)
out  <- tempfile(fileext = '.moxi')
back <- tempfile(fileext = '.moxi')
put  <- function (...) { biom_convert(list(...), 'moxi', out); read_moxi(out) }
run  <- function (...) { expect_identical(cli_main(c(...)), 0L, info = toString(c(...))); read_moxi(out) }
tsv  <- function (x) { file <- tempfile(fileext = '.tsv'); utils::write.table(x, file, sep = '\t', quote = FALSE, col.names = NA); file }
nwk  <- function (x) { file <- tempfile(fileext = '.nwk'); writeLines(x, file); file }

# What the file says of itself is another's; all else is compared. `steps`: those that were added.
SELF <- c('file_written', 'file_writer', 'file_author', 'derived_from')
kept <- function (x, leave = NULL) {
  x$sha256     <- NULL
  x$attributes <- x$attributes[!names(x$attributes) %in% c(SELF, leave)]
  x$attributes <- x$attributes[order(names(x$attributes), method = 'radix')]
  x$history    <- x$history_info <- NULL
  x$version    <- NULL
  x
}
# The members in this order, and no name of the computer or of who uses it.
ENVIRONMENT <- paste0(
  '{"os":"', c(Linux = 'Linux', Darwin = 'macOS', Windows = 'Windows')[[Sys.info()[['sysname']]]], '","arch":"', sub('arm64', 'aarch64', sub('x86-64', 'x86_64', Sys.info()[['machine']])),
  '","mieco":"', utils::packageVersion('mieco'), '","core":"', native_version(), '","binding":{"name":"R","version":"', R.version$major, '.', R.version$minor,
  '"},"packages":{"moxi-c":"', sub('.*moxi-c ([0-9.]+).*', '\\1', local({ biom_convert(list(file = full), 'moxi', out); read_moxi(out)$attributes$file_writer })), '"}}' )
steps_kept <- function (now, was, info = NULL) {
  n <- if (is.null(was$history)) 0L else nrow(was$history)
  expect_identical(nrow(now$history), n + 1L, info = info)
  for (nm in names(was$history)) expect_identical(unclass(now$history[[nm]])[seq_len(n)], unclass(was$history[[nm]])[seq_len(n)], info = c(info, nm))
  for (nm in names(was$history_info)) expect_identical(now$history_info[[nm]], was$history_info[[nm]], info = c(info, nm))
  last <- lapply(now$history, function (v) v[[n + 1L]])
  expect_identical(now$attributes$derived_from, was$sha256, info = info)
  expect_identical(last$inputs, was$sha256, info = info)
  expect_identical(last[c('tool', 'version', 'action')], list(tool = 'mieco', version = as.character(utils::packageVersion('mieco')), action = 'convert'), info = info)
  expect_equal(as.numeric(last$time), 1.7e9, info = info)
  expect_identical(last$environment, ENVIRONMENT, info = info)
  expect_equal(last$duration, 2.5, info = info)
  last
}


# Nothing given: every file as it was. ====

files <- c(
  list.files(file.path('..', 'expected'), '[.]moxi$', full.names = TRUE), system.file('extdata', 'example.moxi', package = 'mieco'),
  if (nzchar(Sys.getenv('MOXI_TESTDATA'))) list.files(file.path(Sys.getenv('MOXI_TESTDATA'), 'valid'), '[.]moxi$', full.names = TRUE) )
expect_true(length(files) >= 5L)
for (file in files) {
  x <- suppressWarnings(read_moxi(file))
  y <- suppressWarnings(put(file = file))
  expect_identical(kept(y), kept(x), info = file)
  steps_kept(y, x, info = file)
}
last <- steps_kept(put(file = full), was)
expect_identical(last[c('parameters', 'citations')], list(parameters = '{}', citations = character(0)))
expect_true(is.na(last$operator))   # (A column of the user's own.)
expect_identical(kept(run('convert', '--counts', full, '--out', out)), kept(was))

# Twice: each file names the one before, and the history has both steps.
file.copy(out, back, overwrite = TRUE)
y <- run('convert', '--counts', back, '--out', out)
expect_identical(kept(y), kept(was))
expect_identical(y$history$action, c('dada', 'merge', 'convert', 'convert'))
expect_identical(y$history$inputs[[3L]], was$sha256)
expect_identical(y$attributes$derived_from, read_moxi(back)$sha256)

# A matrix that is named is the one that the new file uses by default, as with read_moxi().
y <- run('convert', '--counts', paste0(full, '::proteome'), '--out', out)
expect_identical(kept(y, 'default'), kept(was, 'default'))
expect_identical(y$attributes$default, 'proteome')
expect_identical(steps_kept(y, was)$parameters, '{"default":"proteome"}')


# Metadata, tree and keys: these, and nothing else. ====

more <- data.frame(
  row.names = c('s2', 's1', 's3', 's4', 's5', 's6'), subject = c('anna', 'anna', 'ben', 'ben', 'cleo', NA), site = c('skin', 'gut', 'skin', 'oral', NA, 'gut'),
  ph = c(5, 6, 7, NA, 8, 9), plate = c('p1', 'p1', 'p2', 'p2', 'p1', 'p2'), depth = 1:6, new = letters[1:6], stringsAsFactors = FALSE)
y    <- NULL
expect_message(y <- put(file = full, data = more), 'no `time_key` any more: `data` has no column "date"', fixed = TRUE)
same <- function (y, leave) {
  for (part in setdiff(c('axes', 'matrices', 'trees', 'hierarchies', 'attributes'), leave)) expect_identical(kept(y)[[part]], kept(was)[[part]], info = part)
}
same(y, c('axes', 'matrices'))   # (The subjects' table, with one that no sample is of, among them.)
expect_identical(y$axes[-1L], was$axes[-1L])
expect_identical(y$axes$sample$attributes[['Collected By']], 'A. B.')
# In place of all columns of the samples, and of one of a matrix's own that has the name of a new one.
expect_identical(sort(names(y$axes$sample$fields)), sort(names(more)))
expect_identical(names(y$matrices[['16s']]$row_fields), 'run_date')
expect_identical(y$matrices[c('proteome', 'runs')], was$matrices[c('proteome', 'runs')])
expect_identical(y$matrices[['16s']][c('values', 'col_fields', 'attributes')], was$matrices[['16s']][c('values', 'col_fields', 'attributes')])
at <- row.names(was$axes$sample$fields)
for (nm in c('ph', 'new', 'depth')) expect_identical(as.vector(y$axes$sample$fields[[nm]]), more[at, nm], info = nm)
# What the file says of a column holds for the new one: that it refers to a table, its unit, a key.
expect_identical(attr(y$axes$sample$fields$site, 'moxi_ref'), 'site')
expect_identical(sample_data(y)$site, more[at, 'site'])
expect_identical(y$axes$sample$field_info$ph, list(attributes = was$axes$sample$field_info$ph$attributes))   # (Its reasons were the old values'.)
expect_identical(y$axes$sample$field_info$site, was$axes$sample$field_info$site)
expect_identical(moxi_roles(y), c(subject = 'subject', batch = 'plate'))
expect_identical(attr(y$axes$sample$fields$subject, 'moxi_ref'), 'subject')
expect_identical(steps_kept(y, was)$parameters, '{"data":["subject","site","ph","plate","depth","new"]}')
# A site that the table hasn't: text.
y <- suppressMessages(put(file = full, data = transform(more, site = 'nose')))
expect_identical(y$axes$sample$fields$site, rep('nose', 6L))
# A column that says what the file does stays as it is, its type and its reasons among it.
y <- put(file = full, data = sample_data(was))
expect_identical(kept(y), kept(was))
y <- put(file = full, data = transform(sample_data(was), ph = ph + 1))
expect_identical(y$axes$sample$fields[c('subject', 'date', 'plate', 'site')], was$axes$sample$fields[c('subject', 'date', 'plate', 'site')])
expect_identical(y$axes$sample$fields$ph, was$axes$sample$fields$ph + 1)
# Rows without names are those of the matrix, or of the samples.
y <- suppressMessages(put(file = full, matrix = 'proteome', data = structure(list(v = 1:4), row.names = 1:4, class = 'data.frame')))
expect_identical(y$axes$sample$fields[c('s4', 's2', 's1', 's3'), 'v'], 1:4)
# Rows of other samples are said, and samples without one have missing values.
expect_message(y <- put(file = full, data = data.frame(row.names = c('s1', 'x', 'y'), date = as.Date('2027-01-01') + 0:2)),
               '`data`: 2 rows are of samples that the file doesn\'t have, and were left out: \'x\', \'y\'.', fixed = TRUE)
expect_identical(y$axes$sample$fields$date, as.Date(c('2027-01-01', NA, NA, NA, NA, NA)))
expect_identical(y$attributes$time_key, 'date')

# A tree, in place of the one of the features of the matrix.
y <- put(file = full, tree = read_tree('((asv1:1,asv2:2)a:1,(asv3:1,(asv4:1,asv5:2)b:1)c:3);'))
same(y, 'trees')
expect_identical(sort(names(y$trees)), c('clusters', 'phylogeny'))
expect_identical(y$trees$clusters, was$trees$clusters)
expect_identical(y$trees$phylogeny$attributes, list())   # (They were of the old one.)
expect_identical(moxi_part(y, 'tree')$tip.label, paste0('asv', 1:5))
expect_identical(steps_kept(y, was)$parameters, '{"tree":true}')
y <- put(file = full, matrix = 'proteome', tree = read_tree('((prot1:1,prot2:2):1,prot3:1);'))
expect_identical(y$trees[names(y$trees) != 'phylogeny'], structure(list(), names = character(0)), info = 'the one of the proteins was the only one')
expect_identical(vapply(y$trees, `[[`, '', 'axis'), c(phylogeny = 'asv', phylogeny = 'protein'))
# Tips that are no features are left out, and said; distances are as they were.
big <- read_tree('(((asv1:1,x1:2)a:1,asv2:1)b:2,((asv3:1,x2:4)c:0.5,(x3:1,x4:1)d:1)e:3,(asv4:2,asv5:1)f:1);')
expect_message(y <- put(file = full, tree = big), '`tree`: 4 of its 9 tips are no feature of the file, and were left out: \'x1\', \'x2\', \'x3\', \'x4\'.', fixed = TRUE)
tr <- moxi_part(y, 'tree')
expect_identical(sort(tr$tip.label), paste0('asv', 1:5))
counts <- was$matrices[['16s']]$values
for (fn in list(faith, weighted_unifrac, unweighted_unifrac))
  expect_equal(as.vector(suppressWarnings(fn(counts, tree = tr))), as.vector(suppressWarnings(fn(counts, tree = big))))
expect_error(put(file = full, tree = read_tree('(x1:1,x2:1);')), 'none of its tips is a feature', class = 'mieco_input_error')
expect_error(put(file = full, tree = 'x'), 'no tree that a file can hold', class = 'mieco_input_error')
# A file without features gets those of the tree.
write_result(bray(counts), back)
y <- put(file = back, tree = read_tree('(x1:1,x2:1);'))
expect_identical(vapply(y$axes, `[[`, NA, 'feature'), c(sample = FALSE, feature = TRUE))
expect_identical(row.names(y$axes$feature$fields), c('x1', 'x2'))

# A taxonomy, in place of theirs: only by name, for the bindings.
tax <- matrix(c('A', 'A', 'B', 'x', 'y', 'z'), 3L, dimnames = list(paste0('asv', 1:3), c('Phylum', 'Species')))
y   <- put(file = full, taxonomy = tax)
same(y, c('axes', 'hierarchies'))
expect_identical(y$axes[names(y$axes) != 'asv'], was$axes[names(was$axes) != 'asv'])
expect_identical(y$hierarchies$families, was$hierarchies$families)
expect_identical(y$hierarchies$taxonomy$levels, c('Phylum', 'Species'))
expect_identical(y$axes$asv$fields$Phylum, c('A', 'A', 'B', NA, NA))

# Keys, alone and with new metadata. (The batch's alone was ignored.)
y <- put(file = full, keys = c(batch = 'site'))
same(y, 'axes')   # (The file's own stays for its other tables: this is the samples'.)
expect_identical(y$axes[-1L], was$axes[-1L])
expect_identical(y$axes$sample[c('fields', 'field_info')], was$axes$sample[c('fields', 'field_info')])
expect_identical(y$axes$sample$attributes[['batch_key']], 'site')
expect_identical(steps_kept(y, was)$parameters, '{"keys":{"batch":"site"}}')
y <- suppressMessages(put(file = full, data = more, keys = c(batch = 'new')))
expect_identical(moxi_roles(y)[c('subject', 'batch')], c(subject = 'subject', batch = 'new'))

# A classification of the samples goes with its columns, and is said.
expect_message(y <- put(file = full, data = sample_data(was)[c('subject', 'date')]), 'The classification \'plates\' of the samples was left out', fixed = TRUE)
expect_identical(names(y$hierarchies), c('taxonomy', 'families'))


# Other files: their histories and hashes. ====

named <- file.path('..', 'expected', 'read_moxi_keys.moxi')
expect_message(y <- put(file = named, data = sample_data(was), others = c(data = full)), 'The history of the file of `data`: its column \'operator\' was left out', fixed = TRUE)
expect_identical(y$attributes$derived_from, c(read_moxi(named)$sha256, was$sha256))
expect_identical(y$history$action, c('dada', 'merge', 'convert'))
expect_identical(y$history$inputs, c(was$history$inputs, list(y$attributes$derived_from)))
for (nm in c('time', 'tool', 'version', 'parameters', 'citations', 'environment', 'duration'))
  expect_identical(unclass(y$history[[nm]])[1:2], unclass(was$history[[nm]])[1:2], info = nm)
# Steps that two files have in common are there once.
put(file = full)
file.copy(out, back, overwrite = TRUE)
y <- put(file = full, data = sample_data(was), others = c(data = back))
expect_identical(y$history$action, c('dada', 'merge', 'convert', 'convert'))
expect_identical(y$attributes$derived_from, c(was$sha256, read_moxi(back)$sha256))
# A table of counts with metadata from a file: that is its parent. And without any, no history.
y <- run('convert', '--counts', tsv(t(counts)), '--data', full, '--out', out)
expect_identical(y$attributes$derived_from, was$sha256)
expect_identical(y$history$action, c('dada', 'merge', 'convert'))
y <- run('convert', '--counts', tsv(t(counts)), '--out', out)
expect_null(y$history)
expect_null(y$attributes$derived_from)


# To BIOM: what it has no place for is said. ====

says <- function (x, to) {
  said <- character(0)
  withCallingHandlers(biom_convert(x, to), message = function (m) { said <<- c(said, conditionMessage(m)); invokeRestart('muffleMessage') })
  said
}
said <- says(list(file = full), 'json')
expect_identical(length(said), 1L)
for (words in c('no place for it: the matrices \'proteome\', \'runs\'; the trees \'phylogeny\', \'clusters\'; the tables \'subject\', \'protein\', \'run\', \'site\', \'medication\'; the classifications \'families\', \'plates\'; 1 feature that the matrix doesn\'t have;',
                'the reasons for missing values', '\'pH (water)\'', '\'unit\'', 'the history.'))
  expect_true(grepl(words, said, fixed = TRUE), info = words)
expect_false(grepl('samples\' column|identifier|file_', said))
expect_true(grepl('a BIOM table of text has no place for it: .*the samples\' columns \'subject\', \'date\'', says(list(file = full), 'table')))
expect_identical(says(list(counts = counts, margin = 1L), 'json'), character(0))
expect_true(grepl('the tree \'phylogeny\'.$', trimws(says(list(counts = counts, margin = 1L, tree = moxi_part(was, 'tree')), 'json'))))
# write_biom() of a moxi object says the same of it.
file <- tempfile(fileext = '.biom')
text <- tryCatch(write_biom(was, file), message = conditionMessage)
for (words in c('the matrices \'proteome\', \'runs\'', 'the trees \'phylogeny\', \'clusters\'', 'the tables \'subject\', \'protein\', \'run\', \'site\', \'medication\'', 'the classifications \'families\', \'plates\'', '\'Sampling Site\'', '\'unit\'', 'the history'))
  expect_true(grepl(words, text, fixed = TRUE), info = words)
expect_silent(write_biom(counts, file))


# Result files. ====

# All of the study goes along; the step has what to cite and what was read.
res  <- tempfile(fileext = '.moxi')
step <- function (x, nm) x$history[[nm]][[nrow(x$history)]]
expect_identical(cli_main(c('bray', '--counts', full, '--result', res, '--out', tempfile())), 0L)
y <- read_moxi(res)
expect_identical(y$axes, was$axes)
expect_identical(y$matrices[names(was$matrices)], was$matrices)
expect_identical(y[c('trees', 'hierarchies')], was[c('trees', 'hierarchies')])
expect_identical(kept(y)$attributes[names(kept(was)$attributes)], kept(was)$attributes)
expect_identical(y$history$action, c('dada', 'merge', 'bray'))
expect_identical(step(y, 'inputs'), was$sha256)
expect_identical(step(y, 'citations'), unname(unclass(methods_text(read_result(res)))[-1L]))
expect_identical(y$attributes$derived_from, was$sha256)
# The next one, with the metadata from the first file: it has both files, and each step once.
dm <- res
res <- tempfile(fileext = '.moxi')
expect_identical(cli_main(c('permanova', '--dm', dm, '--data', full, '--formula', '~ site', '--permutations', '9', '--result', res, '--out', tempfile())), 0L)
z <- read_moxi(res)
expect_identical(z$history$action, c('dada', 'merge', 'bray', 'permanova'))
expect_identical(step(z, 'inputs'), c(y$sha256, was$sha256))
expect_identical(z$attributes$derived_from, c(y$sha256, was$sha256))
expect_identical(z$axes[names(was$axes)[-1L]], was$axes[-1L])
expect_identical(z$axes$sample$fields[names(was$axes$sample$fields)], was$axes$sample$fields)
expect_identical(z$axes$sample$field_info, was$axes$sample$field_info)
# A tree that was given takes the place of the file's: the result was made with it.
file <- nwk('((asv1:1,asv2:2):1,(asv3:1,asv4:1):2);')
expect_identical(cli_main(c('faith', '--counts', full, '--tree', file, '--result', res, '--out', tempfile())), 0L)
z <- read_moxi(res)
expect_equal(as.vector(faith(z)), as.vector(read_result(res)))
expect_identical(z$trees$clusters, was$trees$clusters)
# One of other features can't: the result is written all the same, and that is said.
expect_message(.Call(C_mieco_call, '.write_result', list(x = bray(counts), out = res, date = 0, file = full, tree = read_tree('(x1:1,x2:1);')), 1L),
               'none of its tips is a feature of the study', fixed = TRUE)
expect_identical(read_moxi(res)$trees, was$trees)
# New metadata: columns of the same names are replaced, and the others stay.
file <- tsv(data.frame(row.names = paste0('s', 1:6), ph = 1:6, arm = c('x', 'y')))
expect_identical(cli_main(c('permanova', '--dm', dm, '--data', file, '--groups', 'arm', '--permutations', '9', '--result', res, '--out', tempfile())), 0L)
z <- read_moxi(res)
expect_identical(as.vector(z$axes$sample$fields$ph), 1:6)
expect_identical(z$axes$sample$field_info$ph$attributes, was$axes$sample$field_info$ph$attributes)
expect_identical(z$axes$sample$fields[c('subject', 'date', 'plate', 'site')], was$axes$sample$fields[c('subject', 'date', 'plate', 'site')])
# Without a study: what was read isn't known, and for a table of text it is that no file of moxi's was.
write_result(bray(counts), res)
expect_null(step(read_moxi(res), 'inputs'))
expect_identical(length(step(read_moxi(res), 'citations')), 1L)
expect_identical(cli_main(c('bray', '--counts', tsv(t(counts)), '--result', res, '--out', tempfile())), 0L)
expect_identical(step(read_moxi(res), 'inputs'), character(0))

# A result file converted stays one; a table of counts that is its result is the new file's default.
y <- run('convert', '--counts', dm, '--out', out)
expect_identical(kept(y), kept(read_moxi(dm)))
expect_identical(read_result(out), read_result(dm))
expect_identical(cli_main(c('rarefy', '--counts', full, '--depth', '5', '--result', res, '--out', tempfile())), 0L)
y <- run('convert', '--counts', res, '--out', out)
expect_identical(kept(y, 'default'), kept(read_moxi(res), 'default'))
expect_identical(y$attributes$default, 'rarefy')
expect_identical(unclass(read_result(out)), unclass(read_result(res)))
# New metadata that take the place of the result's own values: it goes, and that is said.
expect_identical(cli_main(c('shannon', '--counts', full, '--result', res, '--out', tempfile())), 0L)
expect_message(y <- put(file = res, data = more), 'The result in the file was left out: its values were the column "shannon" of the samples', fixed = TRUE)
expect_false(any(startsWith(names(y$attributes), 'mieco:')))
expect_error(read_result(out), 'without a result', class = 'mieco_input_error')

# What a step says of its run. ====

# A result of R's own says how long its call took, which the result itself doesn't: the
# package knows the last ones, also of a copy and of one with another attribute.
Sys.unsetenv(c('MIECO_STEP_DURATION', 'SOURCE_DATE_EPOCH'))
said <- function (x, nm) { write_result(x, res); step(read_moxi(res), nm) }
bc   <- bray(counts)
copy <- bc
attr(copy, 'note') <- 'mine'
expect_true(said(bc, 'duration') >= 0 && said(bc, 'duration') < 60)
expect_identical(said(copy, 'duration'), said(bc, 'duration'))
expect_identical(said(bc, 'environment'), ENVIRONMENT)
expect_true(abs(as.numeric(said(bc, 'time')) - as.numeric(Sys.time())) < 600)
expect_identical(attributes(bray(counts)), attributes(bc))
# Not of an equal one that it didn't make, nor after many others.
expect_null(said(unserialize(serialize(bc, NULL)), 'duration'))
for (k in 1:64) observed(counts)
expect_null(said(bc, 'duration'))
if (requireNamespace('mgcv', quietly = TRUE)) {
  ph  <- seq(5, 8, length.out = 20)
  gam <- alpha_gam(sin(ph) + c(0.1, -0.1), groups = ph)
  expect_true(said(gam, 'duration') > 0)
  expect_true(endsWith(said(gam, 'environment'), paste0(',"mgcv":"', utils::packageVersion('mgcv'), '"}}')))
}

# Two runs of one command: the same content, and their own times.
text <- function (file, plain = TRUE) .Call(C_mieco_call, '.moxi_text', list(file = file, plain = plain), 1L)
invisible(run('convert', '--counts', full, '--out', back))
y <- run('convert', '--counts', full, '--out', out)
expect_true(step(y, 'duration') > 0 && step(y, 'duration') < 60)
expect_identical(text(out), text(back))
expect_false(identical(text(out, plain = FALSE), text(back, plain = FALSE)))
# That text has everything else: the older steps' own members, for one. And another value is another text.
for (words in c('12.5', '{\\"R\\": \\"4.3.3\\"}', '"Sampling Site"', 'not_collected', 'asv" of features', 'level "Genus", its confidence "sure"', ' lengths float64', '(some)'))
  expect_true(grepl(words, text(out), fixed = TRUE), info = words)
expect_false(grepl('file_written', text(out), fixed = TRUE))
biom_convert(list(file = full, keys = c(batch = 'site')), 'moxi', back)
expect_false(identical(text(out), text(back)))

# With SOURCE_DATE_EPOCH, the same bytes: the time is that, and no duration is written. What the
# environment variables of the tests say is written as it is.
Sys.setenv(SOURCE_DATE_EPOCH = '1700000000')
invisible(run('convert', '--counts', full, '--out', back))
y <- run('convert', '--counts', full, '--out', out)
expect_identical(unname(tools::md5sum(out)), unname(tools::md5sum(back)))
expect_true(is.na(step(y, 'duration')))
expect_identical(step(y, 'environment'), ENVIRONMENT)
Sys.setenv(MIECO_STEP_DURATION = '0.25', MIECO_STEP_ENVIRONMENT = 'mine')
y <- run('convert', '--counts', full, '--out', out)
expect_identical(list(step(y, 'duration'), step(y, 'environment')), list(0.25, 'mine'))
Sys.unsetenv('MIECO_STEP_ENVIRONMENT')
for (bad in c('x', '-1', 'Inf', '1s')) {
  Sys.setenv(MIECO_STEP_DURATION = bad)
  expect_error(put(file = full), 'MIECO_STEP_DURATION must be a number of seconds', class = 'mieco_input_error', info = bad)
}

unlink(c(out, back, res, dm))
if (is.na(was_told)) Sys.unsetenv('MIECO_STEP_DURATION') else Sys.setenv(MIECO_STEP_DURATION = was_told)
if (is.na(was_epoch)) Sys.unsetenv('SOURCE_DATE_EPOCH') else Sys.setenv(SOURCE_DATE_EPOCH = was_epoch)

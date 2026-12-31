# (Validation tier. The build tier's tests/full/build/test-cli_c.r has every rule
# once.)

# The command-line program in C beside R's, on random tables and trees: every
# function, with every normalization, clustering and order of samples, whole
# numbers and others, small tables and a larger one, and on damaged files.

source('../schema_probes.r', local = TRUE)
source('../cli_probes.r', local = TRUE)
source('../cli_c.r', local = TRUE)
if (!nzchar(CLI_C)) exit_file('MIECO_CLI does not name the program in C')

set.seed(20261225)
dir <- tempfile('cli_c')
dir.create(dir)
# The program runs all that is native.
all   <- names(json_parse(paste(system2(CLI_C, 'schema', stdout = TRUE), collapse = '\n')))
plots <- setdiff(grep('^plot_', all, value = TRUE), NATIVE_DRAWS)   # (Of results.)
expect_identical(sort(setdiff(all, plots)), sort(setdiff(native_functions(), names(CLI_REASONS))))
expect_true(length(plots) > 40L)
fns   <- intersect(all, c(list_metrics('alpha', 'id'), 'alpha_div', list_metrics('beta', 'id'), 'beta_div'))
expect_true(length(fns) > 80L)
norms <- list_norms('id')

for (round in 1:3) {
  n <- c(9L, 2L, 60L)[[round]]
  p <- c(14L, 5L, 120L)[[round]]
  x <- cli_random_table(n, p)
  y <- cli_random_table(n, p, 3)
  cli_put_file(dir, 'whole.tsv', cli_table_lines(t(x), '#OTU ID'))
  cli_put_file(dir, 'parts.tsv', cli_table_lines(y))
  cli_put_file(dir, 't.nwk', cli_random_tree(sample(c(colnames(x), 'zz', 'y1'))))
  cli_put_file(dir, 'dm.tsv', cli_table_lines(as.matrix(stats::dist(matrix(stats::runif(2 * p), p, dimnames = list(colnames(x), NULL)))), ''))

  for (fn in fns) {
    specs <- names(cli_specs(fn))
    more  <- switch(fn, alpha_div = c('--metric', 'shan'), beta_div = c('--metric', 'Bray'))
    tree  <- if ('tree' %in% specs) c('--tree', 't.nwk')
    dist  <- mieco_schema(fn)$returns$kind[[1L]] == 'dist'
    for (f in c('whole.tsv', 'parts.tsv')) {
      words <- c(fn, '--counts', f, if (f == 'parts.tsv') c('--samples', 'rows'), tree, more)
      expect_both(dir, c(words, '--out', 'new.tsv', '--result', 'new.moxi', '--call', 'newc.json', if (dist) c('--part', 'matrix', 'newm.tsv')))
      if (round == 3L) next
      if ('norm' %in% specs)  for (norm in norms) expect_both(dir, c(words, '--norm', norm, '--result', 'new.moxi.gz', '--messages', 'json'))
      if ('clust' %in% specs) for (cl in c('average', 'complete', 'single', 'ward.D', 'Ward.D2', 'mcquitty', 'median', 'centroid', 'pcoa', 'false')) expect_both(dir, c(words, '--clust', cl, '--result', 'new.moxi'))
      if ('pairs' %in% specs) expect_both(dir, c(words, '--pairs', if (n > 2L) c('3', '1', '7') else '1', '--result', 'new.moxi'))
    }
    if ('taxa_dm' %in% specs && is.null(more)) expect_both(dir, c(fn, '--counts', 'whole.tsv', '--taxa_dm', 'dm.tsv', '--result', 'new.moxi'))
    if (round == 1L) expect_both(dir, c(fn, '--help'))
  }
  for (m in list_metrics('alpha', 'id')) expect_both(dir, c('alpha_div', '--counts', 'whole.tsv', '--metric', m, '--tree', 't.nwk', '--result', 'new.moxi'))
  for (m in list_metrics('beta', 'id'))  expect_both(dir, c('beta_div',  '--counts', 'whole.tsv', '--metric', m, '--tree', 't.nwk', '--result', 'new.moxi'))
}

# The tests of alpha diversity: random metadata, with missing values, groups of
# every type and size, and random flags, most of them valid.
one <- function (x) sample(x, 1L)
for (i in 1:1500) {
  fn   <- one(c('alpha_wilcoxon', 'alpha_ttest', 'alpha_kruskal'))
  n    <- sample(4:24, 1L)
  ids  <- paste0('S', seq_len(n))
  gaps <- function (x, p = 0.05) replace(x, stats::runif(length(x)) < p, one(c('', 'NA')))
  x    <- matrix(round(stats::rnorm(2L * n, 3), one(0:3)), n, dimnames = list(ids, c('shannon', 'chao1')))[, seq_len(one(1:2)), drop = FALSE]
  if (stats::runif(1) < 0.2) x[sample(length(x), 1L)] <- NA
  k    <- one(2:4)
  meta <- cbind(
    two = gaps(sample(c('b', 'a'), n, TRUE)), many = gaps(sample(c('x', 'Y', '\u00e9', '10')[seq_len(k)], n, TRUE)), num = gaps(sample(c('10', '2', '1.5', '2.0'), n, TRUE)), lgl = gaps(sample(c('TRUE', 'false'), n, TRUE)),
    block = gaps(sample(c('u', 'v', 'w'), n, TRUE), 0.02), subject = gaps(rep(paste0('p', seq_len(n)), each = 2L, length.out = n), 0.02), pair = rep(c('a', 'b'), length.out = n) )
  rows <- sample(c(ids, if (stats::runif(1) < 0.3) 'S99'))
  if (stats::runif(1) < 0.05) rows <- rows[-1L]
  cli_put_file(dir, 'x.tsv', cli_table_lines(x))
  cli_put_file(dir, 'm.tsv', c(paste(c('id', colnames(meta)), collapse = '\t'), paste(rows, apply(meta[pmin(match(rows, ids, 1L), n), , drop = FALSE], 1L, paste, collapse = '\t'), sep = '\t')))
  g    <- one(c('two', 'many', 'num', 'lgl', 'pair'))
  both <- g %in% c('two', 'pair')
  words <- c(fn, '--x', 'x.tsv', '--data', 'm.tsv', '--groups', g, '--messages', 'json',
    if (g == 'num' && stats::runif(1) < 0.5) c('--data.categorical', 'num'), if (g == 'many' && stats::runif(1) < 0.2) c('--data.levels', 'many', '10', 'x', 'Y'),
    if (stats::runif(1) < (if (both) 0.2 else 0.6)) c('--pairwise', if (stats::runif(1) < 0.3) c('--p_adjust', one(c('BH', 'none', 'hommel', 'b')))),
    if (fn != 'alpha_kruskal' && !both && stats::runif(1) < 0.4) c('--contrast', one(c('x', '10', '2', 'TRUE')), if (stats::runif(1) < 0.7) one(c('Y', '1.5', 'FALSE', 'x'))),
    if (fn != 'alpha_kruskal' && stats::runif(1) < 0.3) c('--subjects', one(c('subject', 'block'))), if (fn == 'alpha_wilcoxon' && stats::runif(1) < 0.3) c('--strata', 'block', if (stats::runif(1) < 0.5) c('--strata_method', one(c('coin', 'within', 'van_elteren')))),
    if (fn == 'alpha_ttest' && stats::runif(1) < 0.3) '--var_equal', if (fn == 'alpha_kruskal' && stats::runif(1) < 0.2) c('--posthoc', one(c('dunn', 'kruskal'))),
    if (stats::runif(1) < 0.3) c('--split', one(c('block', 'two', 'many', 'num', 'subject')), if (stats::runif(1) < 0.3) c('--split_adjust', 'level')), if (stats::runif(1) < 0.1) c('--data.missing', 'NA', 'u'),
    '--out', 'new.tsv', '--result', 'new.moxi' )
  expect_both(dir, words)
}

# Files with a few bytes changed: the same outcome in both. (What a file is
# says its first letter: a table or a tree that is no longer one is refused in
# words of its own.)
x <- cli_random_table(5, 6)
base <- list(tsv = charToRaw(paste0(paste(cli_table_lines(t(x), '#OTU ID'), collapse = '\n'), '\n')), nwk = charToRaw(cli_random_tree(colnames(x))))
cli_put_file(dir, 'whole.tsv', base$tsv)
for (i in 1:600) {
  kind <- names(base)[[1L + (i %% 2L)]]
  b    <- base[[kind]]
  for (k in seq_len(sample(3L, 1L))) {
    at <- sample(length(b), 1L)
    b  <- switch(sample(3L, 1L), replace(b, at, as.raw(sample(c(9L, 10L, 13L, 33:126), 1L))), b[-at], append(b, b[max(1L, at - 5L):at], at))
  }
  cli_put_file(dir, 'bad.dat', b)
  words <- if (kind == 'tsv') c('jaccard', '--counts', 'bad.dat', '--result', 'new.moxi') else c('faith', '--counts', 'whole.tsv', '--tree', 'bad.dat', '--result', 'new.moxi')
  # (R reads a tree only when it begins with "(" or "[".)
  if (kind == 'nwk' && !rawToChar(b[[1L]]) %in% c('(', '[')) next
  expect_both(dir, words)
}

# Moxi files and gzipped ones, damaged likewise.
moxi <- cli_read_bytes(system.file('extdata', 'example.moxi', package = 'mieco'))
gz   <- cli_unbase64(CLI_GZ)
for (i in 1:600) {
  b <- list(moxi, gz)[[1L + i %% 2L]]
  for (k in seq_len(sample(2L, 1L))) {
    at <- sample(9:length(b), 1L)
    b  <- switch(sample(3L, 1L), replace(b, at, as.raw(sample(0:255, 1L))), b[-at], utils::head(b, at))
  }
  cli_put_file(dir, 'bad.dat', b)
  expect_both(dir, c('observed', '--counts', 'bad.dat', '--result', 'new.moxi', '--messages', 'json'))
}


#------------------------------------------------------------------------------
# Every function, with random words for its arguments: `mieco check`, whose problems
# must be the same, all of them and in the same order, and the commands themselves.
#------------------------------------------------------------------------------
fx     <- suppressWarnings(cli_fixtures())
files  <- cli_fixture_files(fx)
for (nm in names(files)) cli_put_file(dir, nm, files[[nm]])
probes <- SCHEMA_PROBES
probes[names(CLI_PROBES)] <- CLI_PROBES
cols   <- c('grp', 'x', 'g3', 'subj', 'day', 'one', 'miss', 'tf', 'two', 'Body Site', 'key', 'nope')
some   <- function (x, k = 1L) sample(x, min(k, length(x)))

# Words for an argument: of its own type more often than not, and in its limits or
# just outside.
random_words <- function (s) {
  ids  <- if (is.null(s$from)) as.character(s$choices) else vapply(s$choices, `[[`, '', 'id')
  ids  <- ids[!is.na(ids)]   # (A default that no word gives: list_metrics()'s `div`.)
  odd  <- list(
    function () some(cols), function () some(cols, 2L), function () some(c('-1', '0', '1', '2', '3', '0.5', '1e6', 'Inf', 'NaN', '1.5', '100', 'auto')), function () some(c('0', '1', '2', '5', '0.3', '0.9'), 2L),
    function () some(c('true', 'false')), function () 'zzz', function () character(0) )
  own  <- switch(
    s$type,
    choice  = list(function () some(c(ids, substr(ids, 1L, 3L), toupper(ids))), function () some(ids, 2L)),
    integer = , number = list(function () as.character(some(c(s$min, s$max, (s$min %||% 0) + 1, (s$min %||% 1) - 1, 10, 0.5, 0.05)))),
    logical = list(function () some(c('true', 'false', 'TRUE', 'F'))),
    samples = , columns = list(function () some(cols), function () some(cols, 3L), function () '@g20.tsv', function () as.character(1:20)),
    levels  = list(function () c('a', 'b'), function () some(c('a', 'b', 'c', 'd', 'k', '1', '2'), 2L), function () some(c('a', 'b', '2'))),
    model   = , formula = list(function () some(c(
      '~ grp', '~ grp + x', '~ grp * x', '~ x + (1 | subj)', '~ x + (x | subj)', '~ nope', 'grp', '~ `Body Site`', '~ Body Site', '~ Condition(g3) + x', '~ ns(x, 2)', '~ log(x+1)',
      '~ .', '~ miss + x', 'y ~ x', '~', '~ one', '~ s(x)', '~ x + (1|one)' ))),
    column_sets = list(function () c('a=x', 'b=grp'), function () 'a=x', function () c('a=~ x + day', 'b=grp', 'a=one'), function () c('a=nope', 'b=x'), function () 'x'),
    features    = list(function () some(c('F1', 'F2', 'nope'), 2L), function () some(c('1', '2', '99', '0'))),
    string      = list(function () some(c('grp', 'g3', 'x', 'a'))),
    list        = list(function () c('x=0.5', 'day=1', 'day=3'), function () c('0.5', '1')) )
  # (Settings that da_sensitivity() varies, NA being the base run's; numbers and words together.)
  if (isTRUE(s$vary)) own <- c(own, function () some(c('NA', 'NA', '0.5', '1', '~ 1', '~ x', ids[1:2]), 3L))
  if (length(ids) && 'number' %in% s$forms) own <- c(own, function () some(c('0.5', '1', '-1', ids), 3L))
  all <- c(odd, rep(own, 3L))
  all[[sample(length(all), 1L)]]()
}

for (fn in setdiff(intersect(all, names(probes)), plots)) {
  given <- cli_words(cli_flags(sub(paste0(dir, '/'), '', cli_command(fn, probes[[fn]], fx, dir), fixed = TRUE)[-1L]))
  given$cpus <- NULL
  if ('data' %in% names(cli_specs(fn))) given$data <- 'm20.tsv'
  sel <- cli_selector(fn)
  for (k in 1:13) {
    w <- given
    if (!is.null(sel)) w[[sel]] <- some(vapply(cli_specs(fn)[[sel]]$choices, `[[`, '', 'id'))
    specs <- Filter(function (s) cli_file_form(s) != 'path' && s$name != 'cpus' && (s$type != 'list' || s$name == 'at'), cli_specs(fn, if (!is.null(sel)) w[[sel]]))
    for (s in specs[sample(length(specs), min(length(specs), sample(4L, 1L)))]) w[s$name] <- list(random_words(s))
    none <- if (stats::runif(1) < 0.15 && length(specs)) some(names(specs))
    if (length(none)) w[[none]] <- NULL
    if (stats::runif(1) < 0.05 && length(w)) w[[sample(length(w), 1L)]] <- NULL
    words <- c(fn, unlist(lapply(names(w), function (nm) c(paste0('--', nm), w[[nm]]))), if (length(none)) c('--null', none))
    expect_both(dir, if (k <= 10L) c('check', words) else c(words, if (fn %in% NATIVE_DRAWS) c('--plot', 'new.svg'), '--messages', 'json'))
  }
}


# The plots too, each of a result that has it, in a file.
source('../plot_results.r', local = TRUE)
jobs <- plot_jobs()
for (j in jobs) {
  fn <- paste0('plot_', j$type)
  if (!fn %in% plots) next
  if (inherits(try(suppressWarnings(suppressMessages(write_result(j$x, file.path(dir, 'x.moxi')))), silent = TRUE), 'try-error')) next
  specs <- cli_specs(fn)
  first <- names(specs)[[1L]]
  more  <- Filter(function (s) cli_file_form(s) != 'path' && s$name != first, lapply(stats::setNames(nm = names(specs)), function (nm) c(specs[[nm]], if (is.null(specs[[nm]]$name)) list(name = nm))))
  for (k in 1:2) {
    w <- c(fn, paste0('--', first), 'x.moxi', '--data', 'm20.tsv')
    if (!'data' %in% names(specs)) w <- w[1:3]
    for (s in more[sample(length(more), sample(3L, 1L))]) w <- c(w, paste0('--', s$name), random_words(s))
    expect_both(dir, c('check', w))
  }
}


#------------------------------------------------------------------------------
# The other kinds of files, damaged: metadata, distances, results, trees that a
# function gives back.
#------------------------------------------------------------------------------
commands <- list(
  m20.tsv     = c('permanova', '--dm', 'bray20.moxi', '--groups', 'grp', '--permutations', '9', '--data', 'bad.dat'),
  tax20.tsv   = c('lefse', '--counts', 'n20.tsv', '--data', 'm20.tsv', '--groups', 'grp', '--n_bootstraps', '2', '--taxonomy', 'bad.dat'),
  perms20.tsv = c('mantel', '--dm', 'bray20.moxi', '--y', 'x', '--data', 'm20.tsv', '--permutations', '@bad.dat'),
  xy20.tsv    = c('mantel_correlogram', '--dm', 'bray20.moxi', '--permutations', '9', '--y', '@bad.dat'),
  bray20.moxi = c('pcoa', '--dm', 'bad.dat', '--out', '-'),
  pcoa20.moxi = c('envfit', '--data', 'm20.tsv', '--formula', '~ x', '--permutations', '9', '--ord', 'bad.dat'),
  kw20.moxi   = c('pairwise_letters', '--x', 'bad.dat'),
  net20.moxi  = c('assoc_network_vulnerability', '--x', 'bad.dat') )
for (i in 1:800) {
  nm <- names(commands)[[1L + i %% length(commands)]]
  b  <- files[[nm]]
  if (!is.raw(b)) b <- charToRaw(paste0(paste(b, collapse = '\n'), '\n'))
  for (k in seq_len(sample(2L, 1L))) {
    at <- sample(if (endsWith(nm, '.moxi')) 9:length(b) else seq_along(b), 1L)
    b  <- switch(sample(3L, 1L), replace(b, at, if (endsWith(nm, '.moxi')) as.raw(sample(0:255, 1L)) else as.raw(sample(c(9L, 10L, 33:126), 1L))), b[-at], utils::head(b, at))
  }
  cli_put_file(dir, 'bad.dat', b)
  expect_both(dir, c(commands[[nm]], '--messages', 'json'))
}


#------------------------------------------------------------------------------
# Figures: the same files of both programs, SVG, PDF and PNG.
#------------------------------------------------------------------------------
local({
  pc <- c('pcoa', '--dm', 'bray20.moxi', '--data', 'm20.tsv')
  figures <- c(
    lapply(c('grp', 'g3', 'x', 'day', 'tf', 'miss', 'Body Site'), function (g) c(pc, '--plot.groups', g)),
    lapply(c('confidence', 'prediction', 'data', 'sd', 'se', 'ehull'), function (e) c(pc, '--plot.groups', 'grp', '--plot.ellipses', e)),
    lapply(list(c('--plot.hulls'), c('--plot.spiders'), c('--plot.legend', 'false'), c('--plot.pch', '1', '17'), c('--plot.cex', '1.5'), c('--plot.axes', '2', '3'), c('--plot.main', 'A < B & "C"', '--plot.sub', 'sub', '--plot.caption', 'cap'),
                c('--plot.xlab', 'x', '--plot.ylab', 'y'), c('--plot.width', '4', '--plot.height', '9')), function (w) c(pc, '--plot.groups', 'g3', w)),
    list(c(pc, '--split', 'g3'), c(pc, '--split', 'grp', '--plot.groups', 'tf', '--plot.shared_axes', 'both'), c(pc, '--split', 'grp', '--plot.panels', 'b'),
         c('pca', '--counts', 'n20.tsv', '--norm', 'clr'), c('pca', '--counts', 'n20.tsv', '--norm', 'clr', '--plot.loadings', '4', '--plot.scaling', 'covariance'), c('cca', '--counts', 'n20.tsv', '--data', 'm20.tsv', '--formula', '~ grp + x', '--plot.biplot'),
         c('procrustes_test', '--ord', 'bray20.moxi', '--target', 'pcoa20.moxi', '--permutations', '9'), c('coinertia', '--x', 'n20.tsv', '--y', 'x', 'day', '--data', 'm20.tsv', '--plot.groups', 'grp')) )
  for (words in figures) expect_identical(figures_differ(dir, words), '', info = paste(words, collapse = ' '))
})
expect_identical(cli_plots_differ(jobs), character(0))

# ... and every one of them as PDF and PNG beside the SVG (src/cli/tests/figures.py: the same
# marks to 0.011 points, letters to 0.02, and what poppler draws, where it is installed).
python <- Sys.which('python3')
script <- file.path('..', '..', '..', 'src', 'cli', 'tests', 'run_cases.py')
if (nzchar(python) && file.exists(script)) {
  words <- character()
  for (k in seq_along(jobs)) {
    j    <- jobs[[k]]
    file <- paste0('x', k, '.moxi')
    if (!paste0('plot_', j$type) %in% schema_functions()) next
    if (inherits(try(suppressWarnings(suppressMessages(write_result(j$x, file.path(dir, file)))), silent = TRUE), 'try-error')) next
    # (Refused, where it needs more than the result, as a map does its coordinates.)
    w <- c(paste0('plot_', j$type), if (j$type == 'tree') '--tree' else '--x', file)
    if (cli_run_in(dir, 'C', c(w, '--plot', 'new.svg'), as_is = TRUE)$status == 0L) words <- c(words, paste(w, collapse = '\t'))
  }
  expect_true(length(words) > 600L)
  writeLines(words, file.path(dir, 'figures.txt'))
  said <- suppressWarnings(system2(python, shQuote(c(script, CLI_C, '--figures', dir, 'figures.txt')), stdout = TRUE, stderr = TRUE))
  expect_true(any(grepl(' 0 failed', said, fixed = TRUE)), info = paste(said, collapse = '\n'))
}
unlink(dir, recursive = TRUE)

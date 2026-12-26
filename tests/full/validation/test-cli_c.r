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
# (Those that the program says it runs, of all that are native.)
fns   <- names(json_parse(paste(system2(CLI_C, 'schema', stdout = TRUE), collapse = '\n')))
fns   <- Filter(function (fn) 'counts' %in% names(cli_specs(fn)), fns)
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
    dist  <- schema_entry(fn)$returns$kind[[1L]] == 'dist'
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
unlink(dir, recursive = TRUE)

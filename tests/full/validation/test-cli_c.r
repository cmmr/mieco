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
fns   <- native_functions()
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
      expect_both(dir, c(words, '--out', 'new.tsv', '--result', 'new.json', '--call', 'newc.json', if (dist) c('--part', 'matrix', 'newm.tsv')))
      if (round == 3L) next
      if ('norm' %in% specs)  for (norm in norms) expect_both(dir, c(words, '--norm', norm, '--result', 'new.json.gz', '--messages', 'json'))
      if ('clust' %in% specs) for (cl in c('average', 'complete', 'single', 'ward.D', 'Ward.D2', 'mcquitty', 'median', 'centroid', 'pcoa', 'false')) expect_both(dir, c(words, '--clust', cl, '--result', '-'))
      if ('pairs' %in% specs) expect_both(dir, c(words, '--pairs', if (n > 2L) c('3', '1', '7') else '1', '--result', '-'))
    }
    if ('taxa_dm' %in% specs && is.null(more)) expect_both(dir, c(fn, '--counts', 'whole.tsv', '--taxa_dm', 'dm.tsv', '--result', '-'))
    if (round == 1L) expect_both(dir, c(fn, '--help'))
  }
  for (m in list_metrics('alpha', 'id')) expect_both(dir, c('alpha_div', '--counts', 'whole.tsv', '--metric', m, '--tree', 't.nwk', '--result', '-'))
  for (m in list_metrics('beta', 'id'))  expect_both(dir, c('beta_div',  '--counts', 'whole.tsv', '--metric', m, '--tree', 't.nwk', '--result', '-'))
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
  words <- if (kind == 'tsv') c('jaccard', '--counts', 'bad.dat', '--result', '-') else c('faith', '--counts', 'whole.tsv', '--tree', 'bad.dat', '--result', '-')
  # (R reads a tree only when it begins with "(" or "[".)
  if (kind == 'nwk' && !rawToChar(b[[1L]]) %in% c('(', '[')) next
  expect_both(dir, words)
}
unlink(dir, recursive = TRUE)

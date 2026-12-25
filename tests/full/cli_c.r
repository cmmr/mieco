# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The two programs called `mieco` side by side: R's (mieco_cli(), run in this
# process) and the one in C (src/cli/, built by CMake), which needs no R. The
# same words must give the same exit status, the same bytes on the standard
# output and in every file, and the same errors, warnings and notes. For
# test-cli_c.r of both tiers. plans/cli_native.md has what differs by design,
# which is what differs() below takes out before it compares.
#
# MIECO_CLI names the program in C; without it, the tests that need it are
# left out.

CLI_C <- Sys.getenv('MIECO_CLI')


cli_bytes <- function (file) {
  con <- if (endsWith(file, '.gz')) gzfile(file, 'rb') else base::file(file, 'rb')
  on.exit(close(con))
  out <- list()
  while (length(b <- readBin(con, 'raw', 1048576L))) out[[length(out) + 1L]] <- b
  as.raw(unlist(out))
}

# What the program in C doesn't write, by design: the methods paragraph of a
# result file, which names R's version; and in the help, its own flags for
# figures and metadata.
differs <- function (lines) {
  lines <- lines[!startsWith(lines, '"methods":')]
  flags <- which(startsWith(lines, 'What to write ('))
  if (length(flags)) lines <- lines[seq_len(flags[[1L]] - 1L)]
  lines[!startsWith(lines, 'Plots (--plot.type)')]
}

cli_lines <- function (raw) {
  txt <- rawToChar(raw)
  c(differs(strsplit(txt, '\n', fixed = TRUE, useBytes = TRUE)[[1L]]), if (endsWith(txt, '\n')) 'end' else 'no end')
}

# Runs the words in the folder `dir`, by "R" or by "C": list(status, out,
# said, files), `files` the content of those that it wrote there.
cli_run_in <- function (dir, by, words) {
  old <- setwd(dir)
  on.exit(setwd(old))
  if (by == 'R') r <- cli_try(words)
  else {
    err <- tempfile()
    out <- tempfile()
    on.exit(unlink(c(err, out)), add = TRUE)
    status <- system2(CLI_C, shQuote(words), stdout = out, stderr = err)
    r <- list(status = status, said = readLines(err, encoding = 'UTF-8'), out = readLines(out, encoding = 'UTF-8', warn = FALSE))
  }
  r$out <- differs(r$out)
  new   <- list.files('.', '^new', all.files = TRUE)
  r$files <- lapply(stats::setNames(nm = sort(new)), function (f) cli_lines(cli_bytes(f)))
  left  <- list.files('.', '^[.]mieco', all.files = TRUE)
  if (length(left)) r$left <- left
  unlink(new)
  r
}

# Both programs, on the same files. Files to write are named new*. `said`:
# whether the text of messages is compared too, or only their number, level,
# class and argument.
cli_both <- function (dir, words, said = TRUE) {
  r <- cli_run_in(dir, 'R', words)
  c <- cli_run_in(dir, 'C', words)
  if (!said) {
    bare   <- function (x) vapply(x, function (l) sub('"message":".*?[^\\\\]"', '', l, perl = TRUE), '', USE.NAMES = FALSE)
    r$said <- bare(r$said)
    c$said <- bare(c$said)
  }
  list(R = r, C = c)
}

# The first place where the two differ, for a test's report.
cli_first <- function (b) {
  for (k in names(b$R)) if (!identical(b$R[[k]], b$C[[k]])) {
    show <- function (x) paste(substr(utils::head(unlist(x), 40L), 1L, 300L), collapse = '\n')
    x <- unlist(b$R[[k]]); y <- unlist(b$C[[k]])
    if (length(x) == length(y)) { d <- which(x != y); x <- x[d]; y <- y[d] }
    return (paste0(k, '\n-- R:\n', show(x), '\n-- C:\n', show(y)))
  }
  ''
}

expect_both <- function (dir, words, status = NULL, said = TRUE) {
  b <- cli_both(dir, words, said)
  expect_identical(b$C, b$R, info = paste0(paste(c('mieco', words), collapse = ' '), '\n', cli_first(b)))
  if (!is.null(status)) expect_identical(b$R$status, status, info = paste(c('mieco', words), collapse = ' '))
  invisible(b)
}


#------------------------------------------------------------------------------
# Files to run them on.
#------------------------------------------------------------------------------
cli_put_file <- function (dir, name, ...) {
  con <- file(file.path(dir, name), 'wb')
  on.exit(close(con))
  x <- c(...)
  if (is.raw(x)) writeBin(x, con) else writeLines(enc2utf8(x), con, sep = '\n', useBytes = TRUE)
}

# A table of counts, `n` samples by `p` features, and a tree of the features.
cli_random_table <- function (n, p, digits = NULL) {
  x <- matrix(stats::rnbinom(n * p, mu = 5, size = 0.4), n, dimnames = list(paste0('S', seq_len(n)), paste0('F', seq_len(p))))
  x[rowSums(x) == 0, 1L] <- 1L
  if (!is.null(digits)) x <- round(x * stats::runif(n * p, 0.5, 1.5), digits)
  x
}

cli_random_tree <- function (tips) {
  x <- paste0(tips, ':', signif(stats::runif(length(tips), 0.01, 2), 4))
  while (length(x) > 1L) {
    i <- sample(length(x), 2L)
    x <- c(x[-i], paste0('(', x[[i[[1L]]]], ',', x[[i[[2L]]]], ')', if (length(x) > 2L) paste0(':', signif(stats::runif(1L, 0.01, 2), 4))))
  }
  paste0(x, ';')
}

# A table of text of the matrix `x`, its rows as rows.
cli_table_lines <- function (x, corner = 'id') {
  c(paste(c(corner, colnames(x)), collapse = '\t'), paste(rownames(x), apply(x, 1L, function (v) paste(number_text(v), collapse = '\t')), sep = '\t'))
}


# The files of cli_cases(), each a vector of lines, and the same for all: the
# program in C is tested on them without R too (src/cli/tests/cases.json).
cli_case_files <- function () {
  x <- matrix(c(4L, 0L, 12L, 3L, 0L, 1L,  0L, 7L, 2L, 0L, 5L, 1L,  9L, 1L, 0L, 0L, 2L, 30L,  1L, 1L, 0L, 6L, 0L, 0L,  0L, 15L, 3L, 2L, 8L, 0L),
              5L, 6L, byrow = TRUE, dimnames = list(paste0('S', 1:5), paste0('F', 1:6)))
  d <- matrix(c(0, 0.5, 1.25, 2, 0.1, 3,  0.5, 0, 0.75, 1, 1.5, 2,  1.25, 0.75, 0, 0.3, 0.4, 2.5,  2, 1, 0.3, 0, 0.6, 1.1,  0.1, 1.5, 0.4, 0.6, 0, 0.9,  3, 2, 2.5, 1.1, 0.9, 0), 6L,
              dimnames = list(colnames(x), colnames(x)))
  p <- which(lower.tri(d), arr.ind = TRUE)
  # 48 samples: 1,128 distances, which a result file has as base64.
  wide <- matrix((seq_len(48 * 5) * 7919L) %% 23L, 48L, dimnames = list(paste0('W', 1:48), paste0('F', 1:5)))
  tree <- '((F1:0.1,F2:0.25):0.3,((F3:0.5,F4:0.05):0.2,(F5:1,F6:0.75)n:0.1):0.05);'
  list(
    biom.tsv    = c('# Constructed from biom file', paste0(cli_table_lines(t(x), '#OTU ID'), '\t', c('taxonomy', rep('k__A; p__B', 6L)))),
    cols.tsv    = cli_table_lines(t(x), ''),
    rows.tsv    = cli_table_lines(x),
    parts.tsv   = cli_table_lines(t(x / 8), 'feature'),
    wide.tsv    = cli_table_lines(t(wide)),
    na.tsv      = c('id\tS1\tS2', 'F1\t1\tNA', 'F2\t2\t3'),
    text.tsv    = c('id\tS1\tS2', 'F1\t1\tx', 'F2\t2\t3'),
    ragged.tsv  = c('id\tS1\tS2', 'F1\t1\t2', 'F2\t2'),
    twice.tsv   = c('id\tS1\tS2', 'F1\t1\t2', 'F1\t2\t1'),
    csv.tsv     = c('id,S1,S2', 'F1,1,2'),
    empty.tsv   = character(0),
    minus.tsv   = c('id\tS1\tS2', 'F1\t1\t-2', 'F2\t2\t3'),
    zeros.tsv   = c('id\tS1\tS2', 'F1\t1\t0', 'F2\t2\t0'),
    'na me.tsv' = c('id\tS\u00e91\t"S ""2"""', 'F 1\t1\t0', 'F2\t2\t3'),
    square.tsv  = cli_table_lines(d, ''),
    pairs.tsv   = c('item1\titem2\tdist\tother', paste(colnames(d)[p[, 1L]], colnames(d)[p[, 2L]], number_text(d[p]), 1, sep = '\t')),
    off.tsv     = c('\tF1\tF2', 'F1\t0\t1', 'F2\t2\t0'),
    tree.nwk    = tree,
    under.nwk   = c('[a comment]', '((F_1:1,F2:2):0.5,', "'it''s':1);"),
    bad.nwk     = '((F1:1,F2:2);',
    under.tsv   = c('id\tS1\tS2', 'F_1\t1\t2', 'F2\t0\t3', "it's\t4\t1"),
    unrooted.nwk = '(F1:1,F2:1,(F3:1,F4:2):5,F5:1,F6:2);',
    call.json   = '{"mieco_call":1,"fn":"minkowski","inputs":{"counts":{"file":"rows.tsv","samples":"rows"}},"args":{"power":2.50,"norm":["TSS"]}}',
    late.json   = '{"mieco_call":2,"fn":"bray"}',
    more.json   = '{"mieco_call":1,"fn":"bray","arg":{}}',
    none.json   = '{"mieco_call":1}',
    nofile.json = '{"mieco_call":1,"fn":"bray","inputs":{"counts":{}}}',
    side.json   = '{"mieco_call":1,"fn":"bray","inputs":{"counts":{"file":"rows.tsv","samples":"left"}}}',
    margin.json = '{"mieco_call":1,"fn":"bray","inputs":{"counts":{"file":"rows.tsv"}},"args":{"margin":1}}',
    other.json  = '{"mieco_call":1,"fn":"bray","inputs":{"counts":{"file":"cols.tsv"}},"args":{"k":1}}',
    list.json   = '{"mieco_call":1,"fn":"bray","args":[1]}',
    gone.json   = '{"mieco_call":1,"fn":"bray","inputs":{"counts":{"file":"no such file.tsv","md5":"0"}},"args":{}}',
    again.json  = paste0('{"mieco_call":1,"fn":"mpd","inputs":{"counts":{"file":"cols.tsv","md5":"0"},"taxa_dm":{"file":"gone.dist.json","call":',
                         '{"mieco_call":1,"fn":"euclidean","inputs":{"counts":{"file":"cols.tsv","samples":"rows"}},"args":{}}}},"args":{}}'),
    broken.json = '{"mieco_result":1,"value":{"type":"double","values":[1,2',
    plain.json  = '{"a":1}',
    norm.json   = paste0('{"mieco_result":1,"value":{"type":"double","class":["mieco","matrix","array"],"dim":[2,3],"dimnames":[["S1","S2"],["F1","F2","F3"]],',
                         '"values":[0.5,0.25,0.5,0.25,0,0.5],"attributes":{".mieco":{"type":"list","names":["fn","kind","title","norm","history"],"values":[',
                         '{"type":"string","values":["normalize"]},{"type":"string","values":["table"]},{"type":"string","values":["Relative Abundance"]},',
                         '{"type":"string","values":["percent"]},{"type":"list","values":[{"type":"list","names":["fn","args"],"values":[',
                         '{"type":"string","values":["normalize"]},{"type":"list","names":["norm"],"values":[{"type":"string","values":["percent"]}]}]}]}]}}}}') )
}

# Commands on them. Those that fail say so in the same words.
cli_cases <- function () {
  b   <- c('--counts', 'biom.tsv')
  r   <- c('--counts', 'rows.tsv', '--samples', 'rows')
  t   <- c('--tree', 'tree.nwk')
  all <- c('--out', 'new.tsv', '--result', 'new.json', '--call', 'newcall.json')
  # (The native functions that the program in C runs: not yet those of the
  # samples' metadata, or of another function's result. data-raw/cli_schema.r has the same rule.)
  c_fns <- Filter(function (fn) {
    entry <- schema_entry(fn)
    takes <- vapply(entry$params, `[[`, '', 'name')
    is.null(cli_selector(fn)) && is.null(entry$split) && is.null(entry$plot) && !'data' %in% takes && 'counts' %in% takes
  }, native_functions())
  tree_fns <- Filter(function (fn) 'tree' %in% names(cli_specs(fn)), c_fns)

  # Every function: its table, its result file and its record.
  each <- lapply(c_fns, function (fn) c(
    fn, b, if (fn %in% tree_fns) t, switch(fn, alpha_div = c('--metric', 'shan'), beta_div = c('--metric', 'Bray Curtis')), all,
    if (schema_entry(fn)$returns$kind[[1L]] == 'dist') c('--part', 'matrix', 'newm.tsv') ))

  c(each, list(
    # Where the samples are, and what else a table can be.
    c('shannon', '--counts', 'cols.tsv'), c('shannon', r), c('shannon', b, '--samples', 'columns'), c('shannon', '--counts', 'rows.tsv'),
    c('shannon', b, '--samples', 'rows'), c('shannon', b, '--samples', 'left'), c('shannon', b, '--samples'), c('shannon', '--samples', 'rows'),
    c('faith', '--counts', 'rows.tsv', t), c('faith', '--counts', 'cols.tsv', t, '--samples', 'rows'), c('faith', r, t), c('shannon', b, '--margin', '2'),
    c('euclidean', '--counts', 'wide.tsv', '--result', 'new.json'), c('euclidean', '--counts', 'parts.tsv', '--result', '-'),
    c('euclidean', '--counts', 'na.tsv', '--messages', 'json'), c('bray', '--counts', 'na me.tsv', '--result', '-'), c('bray', '--counts', 'na me.tsv::a'),
    c('bray', '--counts', 'text.tsv'), c('bray', '--counts', 'ragged.tsv'), c('bray', '--counts', 'twice.tsv'), c('bray', '--counts', 'csv.tsv'),
    c('bray', '--counts', 'empty.tsv'), c('bray', '--counts', 'minus.tsv', '--norm', 'hellinger', '--messages', 'json'), c('bray', '--counts', 'zeros.tsv', '--messages', 'json'),
    c('bray', '--counts', 'tree.nwk'), c('bray', '--counts', 'none.tsv', '--messages', 'json'), c('bray', '--counts', '.'), c('bray', '--counts', ''),
    c('bray', '--counts', 'norm.json', '--result', '-'), c('aitchison', '--counts', 'norm.json'), c('bray', '--counts', 'norm.json', '--norm', 'tmm', '--messages', 'json'),
    c('bray', '--counts', 'broken.json'), c('bray', '--counts', 'plain.json'), c('bray', '--counts', 'call.json', '--messages', 'json'),
    # Trees and distances of the features.
    c('faith', '--counts', 'under.tsv', '--tree', 'under.nwk'), c('faith', '--counts', 'under.tsv', '--tree', 'under.nwk', '--tree.underscores', 'true', '--result', '-'),
    c('faith', '--counts', 'under.tsv', '--tree', 'under.nwk', '--tree.underscores', 'x'), c('faith', b, '--tree.underscores', 'true'), c('faith', b, '--tree', 'bad.nwk', '--messages', 'json'),
    c('faith', b, '--tree', 'cols.tsv'), c('faith', b, '--tree', 'unrooted.nwk', '--messages', 'json'), c('faith', b, '--messages', 'json'), c('weighted_unifrac', b, '--tree', 'unrooted.nwk'),
    c('mpd', b, '--taxa_dm', 'square.tsv', '--result', '-'), c('weighted_mpd', b, '--taxa_dm', 'pairs.tsv::dist', '--result', '-'), c('mpd', b, '--taxa_dm', 'pairs.tsv'),
    c('mpd', b, '--taxa_dm', 'off.tsv'), c('mpd', b, '--taxa_dm', 'cols.tsv'), c('mpd', b, '--taxa_dm', 'tree.nwk'), c('mpd', b, t, '--taxa_dm', 'square.tsv'), c('mpd', b),
    # Arguments.
    c('bray', b, '--norm', 'Relative', '--clust', 'AVERAGE', '--pairs', '1', '2', '10', '--result', '-'), c('bray', b, '--norm', 'clr'), c('alt_gower', b, '--norm', 'log', '--messages', 'json'),
    c('alt_gower', b, '--norm', 'log', '--pseudocount', '0.5', '--result', '-'), c('alt_gower', b, '--norm', 'log', '--pseudocount', '0'), c('alt_gower', b, '--norm', 'foo'),
    c('euclidean', b, '--clust', 'ward.D2', '--part', 'matrix', '-'), c('euclidean', b, '--clust', 'pcoa'), c('euclidean', b, '--clust', 'false', '--call', '-'), c('euclidean', b, '--clust', 'true'),
    c('euclidean', b, '--clust', 'c'), c('euclidean', b, '--pairs', 'true', rep('false', 9L)), c('euclidean', b, '--pairs', 'true'), c('euclidean', b, '--pairs', '11'),
    c('euclidean', b, '--pairs', '0'), c('euclidean', b, '--pairs', '1.5'), c('euclidean', b, '--pairs', 'x'), c('euclidean', b, '--null', 'pairs', 'clust', '--call', '-'),
    c('hill', b, '--q', 'Inf', '--result', '-'), c('hill', b, '--q', '-1'), c('hill', b, '--q', '1', '2'), c('hill', b, '--q', 'abc'), c('hill', b, '--q'), c('hill', b, '--q', '+3', '--call', '-'),
    c('fisher', b, '--digits', '5'), c('fisher', b, '--digits', '2.5'), c('fisher', b, '--digits', '11'), c('ace', b, '--cutoff', '3'), c('chao1', b, '--bias-corrected', 'False', '--call', '-'),
    c('bwpd', b, t, '--theta', '0.25'), c('bwpd', b, t, '--theta', '2'), c('minkowski', b, '--power', '3'), c('minkowski', b, '--power', '0'), c('generalized_unifrac', b, t, '--alpha', '1'),
    c('alpha_div', b), c('alpha_div', b, '--metric', 'foo'), c('alpha_div', b, '--metric', 'bray'), c('beta_div', b, '--metric', 'bray', '--norm', 'clr'), c('beta_div', b, '--metric', 'UNIFRAC', t),
    # The program's own flags.
    c('bray', b, '--cpus', '2'), c('bray', b, '--cpus', '0'), c('bray', b, '--cpus', '1', '2'), c('bray', b, '--out', 'new.tsv', '--out', 'newb.tsv'), c('bray', b, '--out', 'new.tsv', '--result', 'new.tsv'),
    c('bray', b, '--out', 'no folder/new.tsv'), c('bray', b, '--out', '.'), c('bray', b, '--result', 'new.json.gz', '--out', 'new.tsv.gz'), c('bray', b, '--part', 'scores', 'new.tsv'), c('bray', b, '--part', 'matrix'),
    c('shannon', b, '--part', 'matrix', 'new.tsv'), c('bray', b, '--messages', 'xml'), c('bray', b, '--null', 'norm'), c('bray', b, '--null', 'foo'), c('bray', b, '--data.numeric', 'a'),
    c('bray', b, '--plot.type', 'heatmap'), c('bray', b, '--plot', '-'), c('shannon', b, '--plot', 'new.svg'), c('bray', b, '--nrom', 'clr'), c('bray', b, 'x'), c('bray', 'x'), c('bray', b, '--'),
    c('bray'), c('bray', '--messages', 'json'), 'brey', c('bray-curtis', '--help'), '-x', 'read_tree', '--version', c('bray', '--help'), c('help', 'mpd'), c('alpha-div', '--help'),
    # Records.
    c('run', 'call.json', all), c('run', 'call.json', '--power', '3', '--counts', 'cols.tsv', '--call', '-'), c('run', 'late.json'), c('run', 'more.json'), c('run', 'none.json'), c('run', 'nofile.json'),
    c('run', 'side.json'), c('run', 'margin.json'), c('run', 'other.json'), c('run', 'list.json'), c('run', 'gone.json'), c('run', 'again.json', '--result', '-'), c('run', 'plain.json'), 'run',
    c('run', 'cols.tsv'), c('run', 'broken.json'), c('run', 'missing.json'),
    # Checks.
    c('check', 'bray', b, '--norm', 'tss'), c('check', 'minkowski', b, '--power', '0', '--norm', 'foo', '--pairs', '0'), c('check', 'alpha_div', b), c('check', 'bray', '--counts', 'none.tsv'),
    c('check', 'bray', '--counts', 'text.tsv'), c('check', 'call.json'), c('check', 'mpd', b, t, '--taxa_dm', 'square.tsv'), c('check', 'bray'), 'check' ))
}

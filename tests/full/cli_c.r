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

# What the program in C doesn't write, by design: in the help, its own flags for
# figures and metadata. (And the methods paragraph of a result file, which names R's
# version: cli_run_in() has R's program leave it out.)
differs <- function (lines) {
  flags <- which(startsWith(lines, 'What to write ('))
  if (length(flags)) lines <- lines[seq_len(flags[[1L]] - 1L)]
  plots <- which(startsWith(lines, 'Plots (--plot.type)'))
  if (length(plots)) lines <- lines[-c(plots, if (lines[[plots - 1L]] == '') plots - 1L)]
  lines
}

# Bytes as base64.
BASE64 <- charToRaw('ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/')
cli_base64 <- function (b) {
  pad <- (3L - length(b) %% 3L) %% 3L
  v   <- matrix(c(as.integer(b), integer(pad)), 3L)
  v   <- v[1L, ] * 65536L + v[2L, ] * 256L + v[3L, ]
  out <- BASE64[1L + rbind(v %/% 262144L, v %/% 4096L %% 64L, v %/% 64L %% 64L, v %% 64L)]
  if (pad) out[length(out) + 1L - seq_len(pad)] <- charToRaw('=')
  rawToChar(out)
}

# The lines of a file; one that is no text is one line of base64.
cli_lines <- function (raw) {
  if (any(raw == 0)) return (paste0('base64:', cli_base64(raw)))
  txt   <- rawToChar(raw)
  lines <- strsplit(txt, '\n', fixed = TRUE, useBytes = TRUE)[[1L]]
  Encoding(lines) <- 'UTF-8'
  c(differs(lines), if (endsWith(txt, '\n')) 'end' else 'no end')
}

# Runs the words in the folder `dir`, by "R" or by "C": list(status, out,
# said, files), `files` the content of those that it wrote there.
cli_run_in <- function (dir, by, words, as_is = FALSE) {
  old  <- setwd(dir)
  time <- Sys.getenv('SOURCE_DATE_EPOCH', NA)
  on.exit({ setwd(old); if (is.na(time)) Sys.unsetenv('SOURCE_DATE_EPOCH') else Sys.setenv(SOURCE_DATE_EPOCH = time) })
  Sys.setenv(SOURCE_DATE_EPOCH = '1700000000')   # (The time that files say they were written.)
  op   <- options(mieco.cli_methods = FALSE)     # (Which only R's program has.)
  on.exit(options(op), add = TRUE)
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
  r$files <- lapply(stats::setNames(nm = sort(new)), function (f) if (as_is) cli_bytes(f) else cli_lines(cli_bytes(f)))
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
# program in C is tested on them without R too (src/cli/tests/cases.json). Raw
# vectors are files that are no text.
cli_unbase64 <- function (x) {
  v <- match(strsplit(x, '')[[1L]], strsplit(rawToChar(BASE64), '')[[1L]]) - 1L
  pad <- sum(is.na(v))
  v[is.na(v)] <- 0L
  v <- matrix(v, 4L)
  v <- v[1L, ] * 262144L + v[2L, ] * 4096L + v[3L, ] * 64L + v[4L, ]
  b <- as.raw(rbind(v %/% 65536L, v %/% 256L %% 256L, v %% 256L))
  b[seq_len(length(b) - pad)]
}

# A table of 40 features by 3 samples, gzipped.
CLI_GZ <- paste0(
  'H4sIAAAAAAAC/yXQMQ7CQAxE0dp7CiQusLYDgR6tREURuP9VmJ9Rio3A+8zn+vn+Lu9XHBlHxdFjZVR03Maq2PRaY3WknvtYm76YoZkbR+xj3ZmIbaxdw5oa66Fjcv2pieZ6Tn1Q3E/s',
  'BEjwiZDoDZHwhZH4CZIsmKfChj4VVtSpsCNRih0Tpfz7pZQDKHGBlHKClHKDlHIEiitQnIHiDintDv4Qd0hpd0hpd0hpd0hpd0hpd6C4A8UdKO6QsrljH39YjXh3mAEAAA==' )

cli_read_bytes <- function (file) readBin(file, 'raw', file.size(file))

# The result file of a command on the table `x`, its samples in rows, as the program
# in C writes it (without `methods`), dated as the tests are.
cli_result_bytes <- function (x, ...) {
  dir <- tempfile('result')
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  cli_put_file(dir, 'x.tsv', cli_table_lines(t(x)))
  utils::tail(cli_run_in(dir, 'R', c(..., '--counts', 'x.tsv', '--result', 'new.moxi'), as_is = TRUE)$files, 1L)[[1L]]
}

# A tree as a result file, which no command of either program writes.
cli_tree_bytes <- function (newick) {
  time <- Sys.getenv('SOURCE_DATE_EPOCH', NA)
  file <- tempfile()
  on.exit({ unlink(file); if (is.na(time)) Sys.unsetenv('SOURCE_DATE_EPOCH') else Sys.setenv(SOURCE_DATE_EPOCH = time) })
  Sys.setenv(SOURCE_DATE_EPOCH = '1700000000')
  cli_result_write(read_tree(newick), list(fn = 'read_tree', args = list()), file)
  cli_read_bytes(file)
}

cli_case_files <- function () {
  x <- matrix(c(4L, 0L, 12L, 3L, 0L, 1L,  0L, 7L, 2L, 0L, 5L, 1L,  9L, 1L, 0L, 0L, 2L, 30L,  1L, 1L, 0L, 6L, 0L, 0L,  0L, 15L, 3L, 2L, 8L, 0L),
              5L, 6L, byrow = TRUE, dimnames = list(paste0('S', 1:5), paste0('F', 1:6)))
  d <- matrix(c(0, 0.5, 1.25, 2, 0.1, 3,  0.5, 0, 0.75, 1, 1.5, 2,  1.25, 0.75, 0, 0.3, 0.4, 2.5,  2, 1, 0.3, 0, 0.6, 1.1,  0.1, 1.5, 0.4, 0.6, 0, 0.9,  3, 2, 2.5, 1.1, 0.9, 0), 6L,
              dimnames = list(colnames(x), colnames(x)))
  p <- which(lower.tri(d), arr.ind = TRUE)
  # 48 samples: 1,128 distances, which a result file has as base64.
  wide <- matrix((seq_len(48 * 5) * 7919L) %% 23L, 48L, dimnames = list(paste0('W', 1:48), paste0('F', 1:5)))
  tree <- '((F1:0.1,F2:0.25):0.3,((F3:0.5,F4:0.05):0.2,(F5:1,F6:0.75)n:0.1):0.05);'
  # 12 samples with metadata: two metrics, a value of which is missing; a row
  # for a sample that has none, and rows in another order.
  a    <- cbind(shannon = c(1.5, 2.25, 1.75, 2.5, 3.125, 0.5, 2, 1, 2.75, 3.5, 0.75, 1.25), observed = c(10, 12, 9, NA, 20, 3, 14, 7, 15, 22, 5, 8))
  rownames(a) <- paste0('P', 1:12)
  long <- matrix((seq_len(12 * 5) * 7919L) %% 23L, 12L, dimnames = list(rownames(a), paste0('F', 1:5)))
  meta <- c(
    'sample-id\tarm\tsite\tdose\tsubject\tblock\tflag\tday\tempty\tBody Site\tsize',
    'P12\tcase\tskin\t10\ts6\tb1\tTRUE\t2020-01-01\t\tn\u00e9\tlarge', 'P1\tcontrol\tgut\t1\ts1\tb1\tTRUE\t3\t\tgut\tsmall', 'P2\tcase\tgut\t10\ts1\tb1\tFALSE\t4\t\tgut\tlarge',
    'P3\tcontrol\tgut\t2\ts2\tb1\ttrue\t5\t\tskin\tmedium', 'P4\tcase\tskin\t10\ts2\tb2\tFalse\t6\t\tskin\tsmall', 'P5\tcase\tgut\t1.5\ts3\tb2\tTRUE\tND\t\toral\tmedium',
    'P6\tcontrol\tskin\t2\ts3\tb2\tTRUE\t8\t\toral\tsmall', 'P7\tcase\toral\t1\ts4\tb1\tNA\t9\t\t\tlarge', 'P8\tcontrol\toral\t10\ts4\tb2\tFALSE\t10\t\tgut\tmedium',
    'P9\tcase\tgut\t1.5\ts5\tb1\tFALSE\t11\t\tgut\tsmall', 'P10\tcontrol\t\t2\ts5\tb1\tTRUE\t12\t\tskin\tlarge', 'P11\tcontrol\toral\t1\ts6\tb2\tTRUE\t13\t\tskin\tsmall',
    'P0\tother\tnose\t99\ts0\tb9\tTRUE\t14\t\tskin\tsmall' )
  moxi <- c('../expected/read_moxi.moxi', 'tests/full/expected/read_moxi.moxi')
  list(
    biom.tsv    = c('# Constructed from biom file', paste0(cli_table_lines(t(x), '#OTU ID'), '\t', c('taxonomy', rep('k__A; p__B', 6L)))),
    study.biom  = paste0('{"id": "A1", "format": "Biological Observation Matrix 1.0.0", "type": "OTU table", "matrix_type": "sparse", "matrix_element_type": "int",',
                         '"shape": [2, 3], "data": [[0,0,5],[0,2,1],[1,1,7],[1,2,null]], "rows": [{"id": "F1", "metadata": {"taxonomy": ["k__A", "p__B"]}},',
                         '{"id": "F2", "metadata": {"taxonomy": ["k__A", "p__"]}}], "columns": [{"id": "S1", "metadata": {"site": "gut", "ph": 6.5}},',
                         '{"id": "S2", "metadata": {"site": "skin", "ph": null}}, {"id": "S3", "metadata": {"site": "gut", "ph": 7}}]}'),
    twice.biom  = c('#OTU ID\tS1\tS1', 'F1\t1\t2'),
    norows.biom = '#OTU ID\tS1\tS2',
    words.biom  = c('#OTU ID\tS1\tS2', 'F1\t1\tx'),
    two.biom    = as.raw(c(0x89, 0x48, 0x44, 0x46, 0x0D, 0x0A, 0x1A, 0x0A, 0, 0, 1)),
    small.tsv   = c('id\tsite\tday', 'S3\tgut\t1', 'S1\t\t2'),
    small.nwk   = '((F1:1,F2:2)x:0.5,F9:1);',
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
    # Metadata, and what goes with it.
    alpha.tsv   = cli_table_lines(a, 'sample'),
    alpha.moxi  = cli_result_bytes(long, 'shannon'),
    meta.tsv    = meta,
    q2.tsv      = append(meta, '#q2:types\tcategorical\tcategorical\tcategorical\tcategorical\tnumeric\tother\tcategorical\t\t\t', 1L),
    q2b.tsv     = c('id\tdose\tarm', '#q2:types\tcategorical\t', paste(rownames(a), c('10', '9', '9.0', 'NaN'), c('x', 'y'), sep = '\t')),
    q2none.tsv  = c('id\tS1', '#q2:types\tnumeric'),
    groups.tsv  = c('id\tg', paste(rownames(a), c('u', 'v', 'w'), sep = '\t')),
    pairs2.tsv  = c('id\tg\th', paste(rownames(a)[-1L], c('u', 'v'), 1:11, sep = '\t')),
    edge.tsv    = c('id\tv', 's1\t1', 's2\t2', 's3\t3', 's4\t4'),
    body.tsv    = c('id\tv', 'Stool\t1', 'Nose\t2', 'Gums\t3', 'Saliva\t4'),
    types.json  = paste0('{"mieco_call":1,"fn":"alpha_kruskal","inputs":{"x":{"file":"alpha.tsv"},"data":{"file":"meta.tsv","categorical":["dose"],"levels":{"size":["small","medium","large"]},"missing":["ND","s1"]}},',
                         '"args":{"groups":"dose","pairwise":true}}'),
    badtype.json = '{"mieco_call":1,"fn":"alpha_kruskal","inputs":{"x":{"file":"alpha.tsv"},"data":{"file":"meta.tsv","numeric":["site"]}},"args":{"groups":["site"]}}',
    values.json = paste0('{"mieco_call":1,"fn":"alpha_ttest","inputs":{"x":{"file":"alpha.tsv"}},"args":{"groups":["a","b","a","b","a","b","a","b","a","b","a","b"]}}'),
    # Moxi files, and gzipped ones.
    study.moxi  = cli_read_bytes(system.file('extdata', 'example.moxi', package = 'mieco')),
    edge.moxi   = cli_read_bytes(moxi[file.exists(moxi)][[1L]]),
    cut.moxi    = utils::head(cli_read_bytes(system.file('extdata', 'example.moxi', package = 'mieco')), 1500L),
    gz.dat      = cli_unbase64(CLI_GZ),
    cut.dat     = utils::head(cli_unbase64(CLI_GZ), 150L),
    end.dat     = utils::head(cli_unbase64(CLI_GZ), -4L),
    bz2.dat     = charToRaw('BZh91AY&SY and more'),
    noname.nwk  = '((F1:1,F2:2):0.5,(F3:1,F4:1,:2):1,(F5:1,F6:1):1);',
    # What both programs had wrong.
    onlytax.tsv = c('#OTU ID\ttaxonomy', 'F1\tk__A', 'F2\tk__B'),
    tax.tsv     = c('feature\tS1\tS2\ttaxonomy', 'F1\t1\t2\t', 'F2\t3\t4\tk__A; p__B'),
    lineage.tsv = c('feature\tS1\tS2\tConsensus Lineage', 'F1\t1\t2\t7', 'F2\t3\t4\t8'),
    lone.tsv    = c('id\ttaxonomy', 'F1\tk__A'),
    id.tsv      = c('id\tid\tS2\tfeature', 'F1\t1\t2\t9', 'F2\t3\t4\t0'),
    three.tsv   = c('id\tS1\tS2\tS3', 'F1\t1\t2\t9', 'F2\t3\t4\t0'),
    norm.moxi   = cli_result_bytes(x[1:2, 1:3], 'normalize', '--norm', 'percent'),
    tree.moxi   = cli_tree_bytes('((F1:1,F2:2):0.5,(F3:1,F4:1):1,(F5:1,F6:1):1);'))
}

# Commands on them. Those that fail say so in the same words.
cli_cases <- function () {
  b   <- c('--counts', 'biom.tsv')
  r   <- c('--counts', 'rows.tsv', '--samples', 'rows')
  t   <- c('--tree', 'tree.nwk')
  all <- c('--out', 'new.tsv', '--result', 'new.moxi', '--call', 'newcall.json')
  x   <- c('--x', 'alpha.tsv')
  m   <- c('--data', 'meta.tsv')
  # (But the native functions that the program in C does not run yet:
  # CLI_C_LATER of data-raw/cli_schema.r.)
  c_fns    <- Filter(function (fn) 'counts' %in% names(cli_specs(fn)),
                     setdiff(native_functions(), c('da_wilcoxon', 'da_ttest', 'alpha_cor', 'pairwise_letters', 'alpha_power',
                        'alpha_lm', 'da_lm', 'backward_select', 'alpha_clme', 'varpart', 'varpart_hierarchical', 'vif',
                       'normalize', 'rarefy', 'qmp_scale', 'qmp_rarefy', 'count_rollup', 'filter_features', 'percentile_norm', 'alr', 'ilr', 'philr',
                       'replace_zeros', 'replace_zeros_mult', 'replace_zeros_czm', 'replace_zeros_gbm', 'replace_zeros_sq', 'replace_zeros_bl',
                       'permanova', 'anosim', 'mrpp', 'permdisp', 'mantel', 'mantel_partial', 'mantel_correlogram', 'mantel_regression', 'bioenv',
                       'distance_decay', 'mirkat', 'dist_test',
                       'ca', 'capda', 'capscale', 'cca', 'coinertia', 'dbrda', 'dca', 'dpcoa', 'mds', 'nmds', 'ord_biplot', 'pca', 'pcoa', 'procrustes', 'procrustes_test', 'rda',
                       'vlr', 'rho_p', 'phi_s', 'sparcc', 'spiec_easi_mb', 'spiec_easi_glasso', 'secom_pearson', 'secom_spearman', 'secom_dcor', 'assoc_spearman', 'assoc_pearson',
                       'feature_assoc', 'assoc_pairs', 'cross_assoc', 'halla',
                       'assoc_network', 'assoc_network_compare', 'assoc_network_diff', 'assoc_network_random', 'assoc_network_robustness', 'assoc_network_vulnerability',
                       'assoc_cohesion', 'assoc_rmt',
                       'log_ratio', 'balance', 'log_ratio_features', 'variation_array', 'zero_pattern',
                 'first_differences', 'first_distances', 'volatility', 'nmit', 'dysbiosis_score', 'decontam', 'decontam_not', 'size_factors',
                 'batch_correct', 'combat', 'combat_seq', 'mmuphin', 'conqur', 'conqur_tune', 'principal_response_curves', 'envfit',
                       'mpd_ses', 'mntd_ses', 'beta_nti', 'raup_crick_bray', 'raup_crick_null', 'assembly_processes', 'icamp', 'phylo_signal', 'read_tree', 'root_midpoint', 'prune_tree',
                       'nodf', 'weighted_nodf', 'nodf_test', 'niche_breadth', 'niche_breadth_test', 'niche_breadth_community', 'simper', 'indicator_species',
                       'core_features', 'core_abundance', 'abundance_classes', 'core_occupancy', 'shared_features', 'neutral_model', 'stochasticity_ratio', 'titan',
                       'species_accumulation', 'species_pool', 'species_pool_accumulation', 'hill_extrapolation', 'hill_standardize', 'rarefaction_curve', 'alpha_div_rarefied',
                       'deseq2', 'deseq2_lrt', 'edger', 'edger_lrt', 'edger_exact', 'limma', 'limma_voom',
                       'metagenomeseq', 'metagenomeseq_zig', 'corncob', 'linda', 'maaslin2', 'maaslin3', 'fastancom', 'ancom', 'ancombc', 'ancombc2',
                       'ancombc_global', 'ancombc_pairwise', 'ancombc_dunnett', 'ancombc_trend', 'structural_zeros', 'lefse',
                 # Their wrapper and the last of its methods; power, and selection by permutations.
                 'dirmult_ttest', 'dirmult_lm', 'rademu', 'da_test', 'alpha_test', 'permanova_power', 'forward_select', 'beta_div_rarefied',
                 # Embeddings.
                 'tsne', 'umap', 'largevis', 'pacmap', 'phate', 'diffusion_map', 'isomap', 'dist_ord', 'count_ord',
                 # Learning.
                 'lda', 'plsda', 'oplsda', 'splsda', 'splsda_tune', 'diablo', 'diablo_tune', 'dmm', 'enterotype', 'valencia', 'sourcetracker', 'feast',
                 'random_forest', 'elastic_net', 'coda_lasso', 'coda_lasso_pairwise')))
  tree_fns <- Filter(function (fn) 'tree' %in% names(cli_specs(fn)), c_fns)

  # Every function: its table, its result file and its record.
  each <- lapply(c_fns, function (fn) c(
    fn, b, if (fn %in% tree_fns) t, switch(fn, alpha_div = c('--metric', 'shan'), beta_div = c('--metric', 'Bray Curtis')), all,
    if (schema_entry(fn)$returns$kind[[1L]] == 'dist') c('--part', 'matrix', 'newm.tsv') ))

  # The tests of alpha diversity, whose metadata has its types from the flags.
  w     <- function (fn, ...) c(fn, x, m, ...)
  tests <- unlist(lapply(c('alpha_wilcoxon', 'alpha_ttest', 'alpha_kruskal'), function (fn) c(list(
    w(fn, '--groups', 'arm', all), w(fn, '--groups', 'arm', '--messages', 'json'), w(fn, '--groups', 'site', '--pairwise', all), w(fn, '--groups', 'site'),
    w(fn, '--groups', 'arm', '--split', 'site', all, '--messages', 'json'), w(fn, '--groups', 'arm', '--split', 'block', '--split_adjust', 'level', '--p-adjust', 'BH', '--result', 'new.moxi'),
    w(fn, '--groups', 'size', '--data.levels', 'size', 'small', 'medium', 'large', '--pairwise', '--p-adjust', 'none', '--call', '-'),
    w(fn, '--groups', 'dose', '--data.categorical', 'dose', '--pairwise', '--result', 'new.moxi'), c(fn, '--x', 'alpha.moxi', m, '--groups', 'arm', '--result', 'new.moxi'),
    c(fn, x, '--groups', '@groups.tsv', '--pairwise', '--result', 'new.moxi'), c(fn, '--help') ),
    if (fn != 'alpha_kruskal') list(
      w(fn, '--groups', 'arm', '--subjects', 'subject', all, '--messages', 'json'), w(fn, '--groups', 'site', '--contrast', 'gut', 'skin', '--result', 'new.moxi'), w(fn, '--groups', 'site', '--contrast', 'oral'),
      w(fn, '--groups', 'site', '--split', 'arm', '--pairwise', '--out', 'new.tsv') ))), recursive = FALSE)

  c(each, tests, list(
    # ... and their arguments.
    w('alpha_wilcoxon', '--groups', 'arm', '--strata', 'site', all), w('alpha_wilcoxon', '--groups', 'arm', '--strata', 'block', '--strata-method', 'van', '--result', 'new.moxi'),
    w('alpha_wilcoxon', '--groups', 'arm', '--strata', 'block', '--split', 'flag'), w('alpha_wilcoxon', '--groups', 'arm', '--strata', 'block', '--subjects', 'subject'),
    w('alpha_ttest', '--groups', 'arm', '--var-equal', '--conf_level', '0.9'), w('alpha_ttest', '--groups', 'arm', '--var-equal', '--subjects', 'subject'), w('alpha_ttest', '--groups', 'arm', '--conf_level', '1'),
    w('alpha_wilcoxon', '--groups', 'arm', '--pairwise', '--contrast', 'case', 'control'), w('alpha_wilcoxon', '--groups', 'arm', '--contrast', 'case', 'controls', 'other'), w('alpha_wilcoxon', '--groups', 'arm', '--contrast', 'case', 'controls'),
    w('alpha_wilcoxon', '--groups', 'dose'), w('alpha_wilcoxon', '--groups', 'dose', '--contrast', '1', '10'), w('alpha_wilcoxon', '--groups', 'flag'), w('alpha_wilcoxon', '--groups', 'empty'),
    w('alpha_kruskal', '--groups', 'site', '--pairwise', '--part', 'pairwise', '-'), w('alpha_kruskal', '--groups', 'site', '--part', 'pairwise', '-'), w('alpha_kruskal', '--groups', 'site', '--part', 'tests', 'new.tsv'),
    w('alpha_kruskal', '--groups', 'site', '--part', 'levels', '-'), w('alpha_ttest', '--groups', 'arm', '--part', 'pairwise', '-'), w('alpha_kruskal', '--groups', 'site', '--split', 'arm', '--pairwise', '--part', 'pairwise', '-'),
    w('alpha_kruskal', '--groups', 'site', '--pairwise', '--posthoc', 'kruskal', '--result', 'new.moxi'), w('alpha_kruskal', '--groups', 'site', '--posthoc', 'dunn'), w('alpha_kruskal', '--groups', 'site', '--null', 'split', '--cpus', '1'),
    w('alpha_kruskal', '--groups', 'place'), w('alpha_kruskal', '--groups', 'site', 'arm'), w('alpha_kruskal'), c('alpha_kruskal', x, '--groups', 'site'), c('alpha_kruskal', m, '--groups', 'site'),
    w('alpha_kruskal', '--groups', 'site', '--split', 'site'), w('alpha_kruskal', '--groups', 'site', '--split', 'subject'), w('alpha_kruskal', '--groups', 'site', '--split', 'day'), w('alpha_kruskal', '--groups', 'arm', '--split', 'empty'),
    w('alpha_kruskal', '--groups', 'block', '--split', 'arm', 'flag'), w('alpha_wilcoxon', '--groups', '@groups.tsv', '--split', 'arm', '--contrast', 'u', 'v', '--messages', 'json'), w('alpha_kruskal', '--groups', 'arm', '--margin', '1'),
    w('alpha_kruskal', '--groups', 'arm', '--samples', 'rows'), w('alpha_kruskal', '--groups', 'arm', '--plot', '-'), w('alpha_kruskal', '--groups', 'arm', '--tree.underscores'),
    # Values per sample from a file.
    c('alpha_ttest', x, '--groups', '@pairs2.tsv'), c('alpha_ttest', x, '--groups', '@pairs2.tsv::g', '--messages', 'json'), c('alpha_ttest', x, '--groups', '@pairs2.tsv::z'), w('alpha_ttest', '--groups', '@pairs2.tsv::g'),
    c('alpha_ttest', x, '--groups', '@groups.tsv', 'arm'), c('alpha_ttest', x, '--groups', '@@arm'), w('alpha_ttest', '--groups', '@@arm'), c('alpha_ttest', x, '--groups', '@tree.nwk'), c('alpha_ttest', x, '--groups', '@study.moxi'), c('run', 'values.json', '--result', 'new.moxi'),
    # The columns' types.
    w('alpha_kruskal', '--groups', 'day', '--data.missing', 'ND', '--data.numeric', 'day'), w('alpha_kruskal', '--groups', 'day', '--data.missing', 'ND', '2020-01-01', '--data.numeric', 'day', '--call', '-'),
    w('alpha_kruskal', '--groups', 'site', '--data.missing', 'gut', '--data.missing', 'oral', '--result', 'new.moxi'), w('alpha_kruskal', '--groups', 'size', '--data.levels', 'size', 'small', 'large'),
    w('alpha_kruskal', '--groups', 'size', '--data.levels', 'size', 'small', 'large', 'small'), w('alpha_kruskal', '--groups', 'size', '--data.levels', 'size', 'small', '--data.levels', 'size', 'large'),
    w('alpha_kruskal', '--groups', 'size', '--data.levels', 'size'), w('alpha_kruskal', '--groups', 'size', '--data.categorical', 'sizes'), w('alpha_kruskal', '--groups', 'Body Site', '--result', 'new.moxi'),
    c('alpha_kruskal', '--data.numeric', 'a', x, '--groups', '@groups.tsv'), c('alpha_kruskal', x, '--data', 'q2.tsv', '--groups', 'dose', '--pairwise', '--result', 'new.moxi'), c('alpha_kruskal', x, '--data', 'q2.tsv', '--groups', 'block'),
    c('alpha_kruskal', x, '--data', 'q2b.tsv', '--groups', 'dose', '--pairwise', '--p_adjust', 'fdr'), c('alpha_kruskal', x, '--data', 'q2none.tsv', '--groups', 'S1'), c('run', 'types.json', '--result', 'new.moxi'), c('run', 'badtype.json'),
    c('run', 'types.json', '--data.missing', 'none', '--groups', 'size', '--call', '-'), c('check', 'types.json'), c('alpha_kruskal', x, '--data', 'alpha.moxi', '--groups', 'arm'), c('alpha_kruskal', '--x', 'text.tsv', m, '--groups', 'arm'),
    c('check', w('alpha_wilcoxon', '--groups', 'site', '--strata', 'site', '--subjects', 'subject', '--conf_level', '7')), c('check', w('alpha_wilcoxon', '--groups', 'site', '--split', 'site', '--contrast', 'x', '--p-adjust', 'x')),
    # Moxi files.
    c('faith', '--counts', 'study.moxi', all), c('unifrac', '--counts', 'study.moxi::16s', all, '--part', 'matrix', 'newm.tsv'), c('shannon', '--counts', 'study.moxi::18s'), c('faith', '--counts', 'study.moxi', '--tree', 'tree.nwk', '--messages', 'json'),
    c('mpd', '--counts', 'study.moxi', '--taxa_dm', 'square.tsv'), c('mpd', '--counts', 'study.moxi', '--result', 'new.moxi'), c('shannon', '--counts', 'cut.moxi', '--messages', 'json'), c('shannon', '--counts', 'edge.moxi'),
    c('shannon', '--counts', 'edge.moxi::whole', '--result', 'new.moxi'), c('bray', '--counts', 'edge.moxi::genes', '--result', 'new.moxi'), c('faith', '--counts', 'edge.moxi::whole', '--result', 'new.moxi'), c('faith', '--counts', 'edge.moxi::genes'),
    c('faith', '--counts', 'edge.moxi::present', '--result', 'new.moxi'), c('shannon', '--counts', 'edge.moxi::distance'), c('shannon', '--counts', 'edge.moxi::missing', '--messages', 'json'), c('shannon', '--counts', 'edge.moxi::zz'), c('mpd', b, '--taxa_dm', 'study.moxi'),
    c('faith', '--counts', 'cols.tsv', '--tree', 'study.moxi'), c('faith', b, '--tree', 'edge.moxi::genes'), c('faith', b, '--tree', 'study.moxi', '--data.numeric', 'age'),
    c('alpha_kruskal', '--x', 'body.tsv', '--data', 'study.moxi', '--groups', 'habitat', '--result', 'new.moxi'), c('alpha_kruskal', '--x', 'body.tsv', '--data', 'study.moxi', '--groups', 'collected', '--result', 'new.moxi'), c('alpha_kruskal', '--x', 'groups.tsv', '--data', 'study.moxi', '--groups', 'habitat'), c('alpha_kruskal', '--x', 'edge.tsv', '--data', 'edge.moxi', '--groups', 'site'), c('alpha_kruskal', '--x', 'edge.tsv', '--data', 'edge.moxi::whole', '--groups', 'site', '--result', 'new.moxi'),
    c('alpha_kruskal', '--x', 'edge.tsv', '--data', 'edge.moxi::whole', '--groups', 'control'), c('alpha_kruskal', '--x', 'edge.tsv', '--data', 'edge.moxi::whole', '--groups', 'zz'),
    # Result files: the result where an argument takes its kind, else the study in it.
    c('bray', b, '--result', '-'), c('faith', b, '--tree', 'tree.moxi', all), c('faith', '--counts', 'norm.moxi', '--tree', 'tree.moxi'), c('shannon', '--counts', 'alpha.moxi', '--result', 'new.moxi'),
    c('shannon', '--counts', 'norm.moxi::counts', '--result', 'new.moxi'), c('shannon', '--counts', 'norm.moxi::normalize'), c('mpd', b, '--taxa_dm', 'alpha.moxi'), c('run', 'alpha.moxi', '--counts', 'cols.tsv', '--result', 'new.moxi'),
    c('run', 'study.moxi'), c('alpha_kruskal', '--x', 'alpha.moxi', '--data', 'alpha.moxi', '--groups', 'arm'), c('convert', '--counts', 'norm.moxi', '--out', 'new.biom'), c('convert', '--counts', 'alpha.moxi', '--out', 'new.moxi'),
    # BIOM tables, JSON and text, and what is none.
    c('shannon', '--counts', 'study.biom', all), c('bray', '--counts', 'twice.biom'), c('bray', '--counts', 'norows.biom', '--messages', 'json'), c('bray', '--counts', 'words.biom', '--messages', 'json'),
    c('bray', '--counts', 'two.biom'), c('bray', '--counts', 'plain.json'), c('faith', b, '--tree', 'study.biom'), c('mpd', b, '--taxa_dm', 'biom.tsv'), c('check', 'bray', '--counts', 'study.biom'),
    c('alpha_kruskal', '--x', 'alpha.tsv', '--data', 'study.biom', '--groups', 'site'), c('alpha_kruskal', '--x', 'study.biom', '--groups', 'site', '--data', 'meta.tsv'),
    # From one form to another.
    c('convert', '--counts', 'study.biom', '--out', 'new.moxi'), c('convert', '--counts', 'study.biom', '--out', 'new.tsv'), c('convert', b, '--out', 'new.biom'), c('convert', b, '--to', 'biom', '--out', '-'),
    c('convert', b, '--out', 'new.moxi.gz'), c('convert', '--counts', 'study.biom', '--data', 'small.tsv', '--tree', 'small.nwk', '--out', 'new.moxi', '--data.categorical', 'site'),
    c('convert', r, '--data', 'study.moxi', '--tree', 'tree.nwk', '--to', 'moxi', '--out', 'new.dat'), c('convert', '--counts', 'na.tsv', '--out', 'new.json'), c('convert', '--counts', 'parts.tsv', '--to', 'table', '--out', 'new.x.gz'),
    c('convert', '--counts', 'study.moxi', '--out', 'new.json'), c('convert', '--counts', 'study.moxi', '--out', 'new.moxi'), c('convert', '--counts', 'edge.moxi::whole', '--out', 'new.json'),
    c('convert', '--counts', 'edge.moxi::missing', '--out', 'new.txt'), c('convert', '--counts', 'edge.moxi::present', '--tree', 'study.moxi', '--out', 'new.moxi'), c('convert', '--counts', 'edge.moxi'),
    c('convert', '--counts', 'edge.moxi', '--out', 'new.moxi'), c('convert', '--counts', 'cut.moxi', '--out', 'new.moxi'), c('convert', '--counts', 'two.biom', '--out', 'new.moxi'), c('convert', '--counts', 'twice.tsv', '--out', 'new.moxi'),
    c('convert', '--help'), 'convert', c('convert', b), c('convert', b, '--out', 'new.dat'), c('convert', b, '--out', '-', '--to', 'moxi'), c('convert', b, '--to', 'x', '--out', 'new.x'), c('convert', b, '--to', '--out', 'new.x'),
    c('convert', b, '--to', 'moxi', '--to', 'biom'), c('convert', b, '--out', 'new.moxi', '--call', 'new.json'), c('convert', b, '--out', 'new.moxi', '--cutoff', '2'), c('convert', b, '--out', 'no folder/new.moxi'),
    c('convert', '--counts', 'biom.tsv', '--samples', 'rows', '--out', 'new.moxi'), c('convert', '--counts', 'rows.tsv', '--data', 'body.tsv', '--tree', 'study.biom', '--out', 'new.moxi'),
    c('convert', '--counts', 'cols.tsv', '--samples', 'rows', '--tree', 'tree.nwk', '--out', 'new.moxi'), c('convert', b, '--tree', 'bad.nwk', '--out', 'new.moxi'), c('convert', '--counts', 'text.tsv', '--out', 'new.moxi'),
    # Gzipped files, whole and damaged.
    c('bray', '--counts', 'gz.dat', '--result', 'new.moxi'), c('bray', '--counts', 'cut.dat', '--messages', 'json'), c('bray', '--counts', 'end.dat'), c('bray', '--counts', 'bz2.dat'), c('run', 'cut.dat'),
    # The schema.
    c('schema', 'bray'), c('schema', 'alpha-kruskal'), c('schema', 'faith', 'mpd', 'alpha_wilcoxon'), c('schema', 'brey'), c('schema', '--out', 'x'), c('schema', 'bray', '-x'), c('schema', 'bray', 'read_trees'),
    # What was wrong once.
    c('faith', b, '--tree', 'noname.nwk'),
    c('ace', b, '--cutoff', '1e10'), c('ace', b, '--cutoff', '2147483647'), c('faith', '--counts', 'under.tsv', '--tree', 'under.nwk', '--tree.underscores', '--call', '-'), c('mpd', b, '--null', 'tree', '--taxa_dm', 'square.tsv'),
    c('bray', '--counts', 'onlytax.tsv'), c('bray', '--counts', 'q2none.tsv'), c('bray', '--counts', 'tax.tsv', all), c('bray', '--counts', 'tax.tsv', '--samples', 'rows'), c('bray', '--counts', 'tax.tsv', '--samples', 'columns'),
    c('bray', '--counts', 'lineage.tsv'), c('shannon', '--counts', 'lineage.tsv', '--samples', 'rows', '--result', 'new.moxi'), c('bray', '--counts', 'lone.tsv'), c('bray', '--counts', 'id.tsv', '--part', 'matrix', '-'),
    c('bray', '--counts', 'three.tsv', '--clust', 'average', all),
    # Where the samples are, and what else a table can be.
    c('shannon', '--counts', 'cols.tsv'), c('shannon', r), c('shannon', b, '--samples', 'columns'), c('shannon', '--counts', 'rows.tsv'),
    c('shannon', b, '--samples', 'rows'), c('shannon', b, '--samples', 'left'), c('shannon', b, '--samples'), c('shannon', '--samples', 'rows'),
    c('faith', '--counts', 'rows.tsv', t), c('faith', '--counts', 'cols.tsv', t, '--samples', 'rows'), c('faith', r, t), c('shannon', b, '--margin', '2'),
    c('euclidean', '--counts', 'wide.tsv', '--result', 'new.moxi'), c('euclidean', '--counts', 'parts.tsv', '--result', 'new.moxi'),
    c('euclidean', '--counts', 'na.tsv', '--messages', 'json'), c('bray', '--counts', 'na me.tsv', '--result', 'new.moxi'), c('bray', '--counts', 'na me.tsv::a'),
    c('bray', '--counts', 'text.tsv'), c('bray', '--counts', 'ragged.tsv'), c('bray', '--counts', 'twice.tsv'), c('bray', '--counts', 'csv.tsv'),
    c('bray', '--counts', 'empty.tsv'), c('bray', '--counts', 'minus.tsv', '--norm', 'hellinger', '--messages', 'json'), c('bray', '--counts', 'zeros.tsv', '--messages', 'json'),
    c('bray', '--counts', 'tree.nwk'), c('bray', '--counts', 'none.tsv', '--messages', 'json'), c('bray', '--counts', '.'), c('bray', '--counts', ''),
    c('bray', '--counts', 'norm.moxi', '--result', 'new.moxi'), c('aitchison', '--counts', 'norm.moxi'), c('bray', '--counts', 'norm.moxi', '--norm', 'tmm', '--messages', 'json'),
    c('bray', '--counts', 'broken.json'), c('bray', '--counts', 'plain.json'), c('bray', '--counts', 'call.json', '--messages', 'json'),
    # Trees and distances of the features.
    c('faith', '--counts', 'under.tsv', '--tree', 'under.nwk'), c('faith', '--counts', 'under.tsv', '--tree', 'under.nwk', '--tree.underscores', 'true', '--result', 'new.moxi'),
    c('faith', '--counts', 'under.tsv', '--tree', 'under.nwk', '--tree.underscores', 'x'), c('faith', b, '--tree.underscores', 'true'), c('faith', b, '--tree', 'bad.nwk', '--messages', 'json'),
    c('faith', b, '--tree', 'cols.tsv'), c('faith', b, '--tree', 'unrooted.nwk', '--messages', 'json'), c('faith', b, '--messages', 'json'), c('weighted_unifrac', b, '--tree', 'unrooted.nwk'),
    c('mpd', b, '--taxa_dm', 'square.tsv', '--result', 'new.moxi'), c('weighted_mpd', b, '--taxa_dm', 'pairs.tsv::dist', '--result', 'new.moxi'), c('mpd', b, '--taxa_dm', 'pairs.tsv'),
    c('mpd', b, '--taxa_dm', 'off.tsv'), c('mpd', b, '--taxa_dm', 'cols.tsv'), c('mpd', b, '--taxa_dm', 'tree.nwk'), c('mpd', b, t, '--taxa_dm', 'square.tsv'), c('mpd', b),
    # Arguments.
    c('bray', b, '--norm', 'Relative', '--clust', 'AVERAGE', '--pairs', '1', '2', '10', '--result', 'new.moxi'), c('bray', b, '--norm', 'clr'), c('alt_gower', b, '--norm', 'log', '--messages', 'json'),
    c('alt_gower', b, '--norm', 'log', '--pseudocount', '0.5', '--result', 'new.moxi'), c('alt_gower', b, '--norm', 'log', '--pseudocount', '0'), c('alt_gower', b, '--norm', 'foo'),
    c('euclidean', b, '--clust', 'ward.D2', '--part', 'matrix', '-'), c('euclidean', b, '--clust', 'pcoa'), c('euclidean', b, '--clust', 'false', '--call', '-'), c('euclidean', b, '--clust', 'true'),
    c('euclidean', b, '--clust', 'c'), c('euclidean', b, '--pairs', 'true', rep('false', 9L)), c('euclidean', b, '--pairs', 'true'), c('euclidean', b, '--pairs', '11'),
    c('euclidean', b, '--pairs', '0'), c('euclidean', b, '--pairs', '1.5'), c('euclidean', b, '--pairs', 'x'), c('euclidean', b, '--null', 'pairs', 'clust', '--call', '-'),
    c('hill', b, '--q', 'Inf', '--result', 'new.moxi'), c('hill', b, '--q', '-1'), c('hill', b, '--q', '1', '2'), c('hill', b, '--q', 'abc'), c('hill', b, '--q'), c('hill', b, '--q', '+3', '--call', '-'),
    c('fisher', b, '--digits', '5'), c('fisher', b, '--digits', '2.5'), c('fisher', b, '--digits', '11'), c('ace', b, '--cutoff', '3'), c('chao1', b, '--bias-corrected', 'False', '--call', '-'),
    c('bwpd', b, t, '--theta', '0.25'), c('bwpd', b, t, '--theta', '2'), c('minkowski', b, '--power', '3'), c('minkowski', b, '--power', '0'), c('generalized_unifrac', b, t, '--alpha', '1'),
    c('alpha_div', b), c('alpha_div', b, '--metric', 'foo'), c('alpha_div', b, '--metric', 'bray'), c('beta_div', b, '--metric', 'bray', '--norm', 'clr'), c('beta_div', b, '--metric', 'UNIFRAC', t),
    # The program's own flags.
    c('bray', b, '--cpus', '2'), c('bray', b, '--cpus', '0'), c('bray', b, '--cpus', '1', '2'), c('bray', b, '--out', 'new.tsv', '--out', 'newb.tsv'), c('bray', b, '--out', 'new.tsv', '--result', 'new.tsv'),
    c('bray', b, '--out', 'no folder/new.tsv'), c('bray', b, '--out', '.'), c('bray', b, '--result', 'new.moxi.gz', '--out', 'new.tsv.gz'), c('bray', b, '--part', 'scores', 'new.tsv'), c('bray', b, '--part', 'matrix'),
    c('shannon', b, '--part', 'matrix', 'new.tsv'), c('bray', b, '--messages', 'xml'), c('bray', b, '--null', 'norm'), c('bray', b, '--null', 'foo'), c('bray', b, '--data.numeric', 'a'),
    c('bray', b, '--plot.type', 'heatmap'), c('bray', b, '--plot', '-'), c('shannon', b, '--plot', 'new.svg'), c('bray', b, '--nrom', 'clr'), c('bray', b, 'x'), c('bray', 'x'), c('bray', b, '--'),
    c('bray'), c('bray', '--messages', 'json'), 'brey', c('bray-curtis', '--help'), '-x', 'read_tree', '--version', c('bray', '--help'), c('help', 'mpd'), c('alpha-div', '--help'),
    # Records.
    c('run', 'call.json', all), c('run', 'call.json', '--power', '3', '--counts', 'cols.tsv', '--call', '-'), c('run', 'late.json'), c('run', 'more.json'), c('run', 'none.json'), c('run', 'nofile.json'),
    c('run', 'side.json'), c('run', 'margin.json'), c('run', 'other.json'), c('run', 'list.json'), c('run', 'gone.json'), c('run', 'again.json', '--result', 'new.moxi'), c('run', 'plain.json'), 'run',
    c('run', 'cols.tsv'), c('run', 'broken.json'), c('run', 'missing.json'),
    # Checks.
    c('check', 'bray', b, '--norm', 'tss'), c('check', 'minkowski', b, '--power', '0', '--norm', 'foo', '--pairs', '0'), c('check', 'alpha_div', b), c('check', 'bray', '--counts', 'none.tsv'),
    c('check', 'bray', '--counts', 'text.tsv'), c('check', 'call.json'), c('check', 'mpd', b, t, '--taxa_dm', 'square.tsv'), c('check', 'bray'), 'check' ))
}

# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The two programs called `mieco` side by side: R's (mieco_cli(), run in this
# process) and the one in C (src/cli/, built by CMake), which needs no R. The
# same words must give the same exit status, the same bytes on the standard
# output and in every file, and the same errors, warnings and notes. For
# test-cli_c.r of both tiers. plans/cli_native.md has what differs by design: of
# that, the sentence of a methods paragraph that names what ran the analyses, R's
# version for one, is that of the program in C here (cli_run_in()).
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

cli_md5 <- function (raw) {
  file <- tempfile()
  on.exit(unlink(file))
  writeBin(raw, file)
  unname(tools::md5sum(file))
}

# The format of a figure's file, or NULL.
cli_figure_kind <- function (raw) {
  for (nm in c('PDF', 'PNG')) if (identical(raw[2:4], charToRaw(nm))) return (tolower(nm))
  if (identical(raw[1:5], charToRaw('<svg '))) 'svg'
}

# The lines of a file; one that is no text is its MD5. A figure is one word (its MD5 is beside
# it, in cli_run_in(); src/cli/tests/figures.py holds PDF and PNG to SVG).
cli_lines <- function (raw) {
  if (!is.null(kind <- cli_figure_kind(raw))) return (kind)
  if (any(raw == 0)) return (paste0('md5:', cli_md5(raw)))
  txt   <- rawToChar(raw)
  lines <- strsplit(txt, '\n', fixed = TRUE, useBytes = TRUE)[[1L]]
  Encoding(lines) <- 'UTF-8'
  c(lines, if (endsWith(txt, '\n')) 'end' else 'no end')
}

# What files say of the run that wrote them: when, with what and for how long (moxi's U3.6;
# src/core/step_ran.h). Every run has others, so the programs are told these, and their
# files are then the same bytes. run_cases.py has them too.
CLI_TOLD <- c(SOURCE_DATE_EPOCH = '1700000000', MIECO_STEP_ENVIRONMENT = '{"made":"for the tests"}', MIECO_STEP_DURATION = '1.5')
cli_told <- function (expr) {
  was <- Sys.getenv(names(CLI_TOLD), NA, names = TRUE)
  on.exit({ Sys.unsetenv(names(was)[is.na(was)]); if (!all(is.na(was))) do.call(Sys.setenv, as.list(was[!is.na(was)])) })
  do.call(Sys.setenv, as.list(CLI_TOLD))
  expr
}

# The MD5 of what a moxi file says (`.moxi_text`, src/core/moxi_text.h), but for when, with what and how
# long it was made: the same for files of the same content, in the same order, whatever their bytes.
cli_content <- function (file) cli_md5(charToRaw(enc2utf8(.Call(C_mieco_call, '.moxi_text', list(file = file, plain = TRUE), 1L))))

# Runs the words in the folder `dir`, by "R" or by "C": list(status, out,
# said, files, figures, content), `files` the content of those that it wrote there, `figures`
# the MD5 of those that are figures, and `content`, of `mieco convert`, cli_content() of its moxi file.
cli_run_in <- function (dir, by, words, as_is = FALSE) cli_told(cli_run_told(dir, by, words, as_is))
cli_run_told <- function (dir, by, words, as_is) {
  old  <- setwd(dir)
  on.exit(setwd(old))
  op   <- options(mieco.cli_methods = FALSE)     # (No word of R in methods_text().)
  on.exit(options(op), add = TRUE)
  if (by == 'R') r <- cli_try(words)
  else {
    err <- tempfile()
    out <- tempfile()
    on.exit(unlink(c(err, out)), add = TRUE)
    status <- system2(CLI_C, shQuote(words), stdout = out, stderr = err)
    r <- list(status = status, said = readLines(err, encoding = 'UTF-8'), out = readLines(out, encoding = 'UTF-8', warn = FALSE))
  }
  new   <- list.files('.', '^new', all.files = TRUE)
  bytes   <- lapply(stats::setNames(nm = sort(new, method = 'radix')), cli_bytes)
  r$files <- if (as_is) bytes else lapply(bytes, cli_lines)
  figures <- bytes[!vapply(lapply(bytes, cli_figure_kind), is.null, NA)]
  if (length(figures)) r$figures <- vapply(figures, cli_md5, '')
  if (identical(words[[1L]], 'convert') && file.exists('new.moxi')) r$content <- cli_content('new.moxi')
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
# in C writes it, dated as the tests are.
cli_result_bytes <- function (x, ...) {
  dir <- tempfile('result')
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  cli_put_file(dir, 'x.tsv', cli_table_lines(t(x)))
  utils::tail(cli_run_in(dir, 'R', c(..., '--counts', 'x.tsv', '--result', 'new.moxi'), as_is = TRUE)$files, 1L)[[1L]]
}

# A tree as a result file, which no command of either program writes.
cli_tree_bytes <- function (newick) {
  file <- tempfile()
  on.exit(unlink(file))
  cli_told(cli_result_write(read_tree(newick), list(fn = 'read_tree', args = list()), file))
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
  named <- sub('read_moxi.moxi', 'read_moxi_keys.moxi', moxi, fixed = TRUE)
  full  <- sub('read_moxi.moxi', 'convert_study.moxi', moxi, fixed = TRUE)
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
    named.moxi  = cli_read_bytes(named[file.exists(named)][[1L]]),
    full.moxi   = cli_read_bytes(full[file.exists(full)][[1L]]),
    full.tsv    = c('id\tsubject\tdate\tph\tdepth\tsite\trun', 's2\tben\t2026-02-01\t5.5\t11\tgut\ta', 's1\tanna\t2026-02-02\t5.6\t12\tskin\tb', 's9\tcleo\t2026-02-03\t5.7\t13\tgut\tc'),
    full.nwk    = '((asv1:1,asv9:2)a:1,(asv2:1,asv3:1)b:2,asv5:3);',
    full2.nwk   = '((asv1:1,asv2:2):1,(asv3:1,asv4:1):2);',
    dist.moxi   = cli_result_bytes(matrix(c(3L, 1L, 0L, 5L, 2L, 2L, 7L, 0L, 1L, 4L, 4L, 1L, 6L, 2L, 0L, 3L, 1L, 8L), 6L, dimnames = list(paste0('s', 1:6), paste0('asv', 1:3))), 'bray'),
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
  # (Those that every function has: what else each takes is in cli_probe_cases().)
  c_fns    <- c(list_metrics('alpha', 'id'), 'alpha_div', list_metrics('beta', 'id'), 'beta_div')
  c_fns    <- intersect(native_functions(), c_fns)
  tree_fns <- Filter(function (fn) 'tree' %in% names(cli_specs(fn)), c_fns)

  # Every function: its table, its result file and its record.
  each <- lapply(c_fns, function (fn) c(
    fn, b, if (fn %in% tree_fns) t, switch(fn, alpha_div = c('--metric', 'shan'), beta_div = c('--metric', 'Bray Curtis')), all,
    if (mieco_schema(fn)$returns$kind[[1L]] == 'dist') c('--part', 'matrix', 'newm.tsv') ))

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
    # What a lister gives for each method, under one another.
    c('list_norms', '--val', 'list'), c('list_metrics', '--val', 'list', '--phylo', 'true', '--nm', 'name'), c('list_dist_tests', '--val', 'list', '--groups', 'numeric', all),
    c('list_metrics', '--div', 'alpha', '--true_metric', 'true', '--val', 'list'), c('list_alpha_tests', '--val', 'list', '--null', 'nm'),
    # ... and their arguments.
    w('alpha_wilcoxon', '--groups', 'arm', '--strata', 'site', all), w('alpha_wilcoxon', '--groups', 'arm', '--strata', 'block', '--strata-method', 'van', '--result', 'new.moxi'),
    w('alpha_wilcoxon', '--groups', 'arm', '--strata', 'block', '--split', 'flag'), w('alpha_wilcoxon', '--groups', 'arm', '--strata', 'block', '--subjects', 'subject'),
    w('alpha_ttest', '--groups', 'arm', '--var-equal', '--conf_level', '0.9'), w('alpha_ttest', '--groups', 'arm', '--var-equal', '--subjects', 'subject'), w('alpha_ttest', '--groups', 'arm', '--conf_level', '1'),
    w('alpha_wilcoxon', '--groups', 'arm', '--pairwise', '--contrast', 'case', 'control'), w('alpha_wilcoxon', '--groups', 'arm', '--contrast', 'case', 'controls', 'other'), w('alpha_wilcoxon', '--groups', 'arm', '--contrast', 'case', 'controls'),
    w('alpha_wilcoxon', '--groups', 'dose'), w('alpha_wilcoxon', '--groups', 'dose', '--contrast', '1', '10'), w('alpha_wilcoxon', '--groups', 'flag'), w('alpha_wilcoxon', '--groups', 'empty'),
    w('alpha_kruskal', '--groups', 'site', '--pairwise', '--part', 'pairwise', '-'), w('alpha_kruskal', '--groups', 'site', '--part', 'pairwise', '-'), w('alpha_kruskal', '--groups', 'site', '--part', 'tests', 'new.tsv'),
    w('alpha_kruskal', '--groups', 'site', '--part', 'levels', '-'), w('alpha_kruskal', '--groups', 'arm', '--split', 'site', '--part', 'levels', '-'), w('alpha_ttest', '--groups', 'arm', '--part', 'pairwise', '-'), w('alpha_kruskal', '--groups', 'site', '--split', 'arm', '--pairwise', '--part', 'pairwise', '-'),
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
    c('da_wilcoxon', '--counts', 'study.moxi', '--groups', 'zzz', '--messages', 'json'), c('da_lm', '--counts', 'study.moxi', '--formula', '~ zzz'), c('run', 'study.moxi'), c('alpha_kruskal', '--x', 'alpha.moxi', '--data', 'alpha.moxi', '--groups', 'arm'), c('convert', '--counts', 'norm.moxi', '--out', 'new.biom'), c('convert', '--counts', 'alpha.moxi', '--out', 'new.moxi'),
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
    # (Attributes of any name.)
    c('convert', '--counts', 'named.moxi', '--out', 'new.moxi'), c('convert', '--counts', 'named.moxi', '--keys', 'subject=who', '--out', 'new.moxi'), c('bray', '--counts', 'named.moxi', '--result', 'new.moxi'),
    # (All that a file holds, but what the call replaces; the histories and hashes of every file that was read.)
    c('convert', '--counts', 'full.moxi', '--out', 'new.moxi'), c('convert', '--counts', 'full.moxi::proteome', '--out', 'new.moxi'),
    c('convert', '--counts', 'full.moxi', '--data', 'full.tsv', '--tree', 'full.nwk', '--keys', 'batch=run', '--out', 'new.moxi'),
    c('convert', '--counts', 'full.moxi', '--keys', 'batch=site', '--out', 'new.moxi'), c('convert', '--counts', 'full.moxi', '--data', 'full.moxi', '--out', 'new.moxi'),
    c('convert', '--counts', 'named.moxi', '--data', 'full.moxi', '--out', 'new.moxi'), c('convert', '--counts', 'full.moxi', '--data', 'named.moxi', '--messages', 'json', '--out', 'new.moxi'),
    c('convert', '--counts', 'full.moxi', '--out', 'new.biom'), c('convert', '--counts', 'full.moxi', '--out', 'new.tsv'), c('convert', '--counts', 'full.moxi::proteome', '--out', 'new.biom'),
    c('convert', '--counts', 'full.moxi', '--tree', 'tree.nwk', '--out', 'new.moxi'), c('convert', '--counts', 'norm.moxi', '--out', 'new.moxi'), c('convert', '--counts', 'dist.moxi', '--out', 'new.moxi'),
    c('faith', '--counts', 'full.moxi', '--tree', 'full.nwk'), c('bray', '--counts', 'full.moxi', '--result', 'new.moxi'), c('rarefy', '--counts', 'full.moxi', '--depth', '5', '--result', 'new.moxi'),
    c('permanova', '--dm', 'dist.moxi', '--formula', '~ site', '--data', 'full.moxi', '--permutations', '9', '--seed', '1', '--result', 'new.moxi'),
    c('faith', '--counts', 'full.moxi', '--tree', 'full2.nwk', '--result', 'new.moxi'), c('bray', '--counts', 'rows.tsv', '--samples', 'rows', '--result', 'new.moxi'),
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


#------------------------------------------------------------------------------
# The other functions, on files made of schema_probes.r's data.
#------------------------------------------------------------------------------

# A file as the program on R writes it, with `--result`, in the folder `dir`.
cli_made <- function (dir, ...) {
  r <- cli_run_in(dir, 'R', c(..., '--result', 'new.moxi'), as_is = TRUE)
  if (r$status) stop(paste(r$said, collapse = '\n'))
  r$files[['new.moxi']]
}

# 20 samples of 12 features ("20"), with metadata of every kind of column; 12 of 30
# ("12"); a study in one moxi file; and results of all kinds that others take.
cli_fixture_files <- function (fx = cli_fixtures()) {

  dir <- tempfile('fixtures')
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  out <- list()
  put <- function (name, x) { out[[name]] <<- x; cli_put_file(dir, name, x) }
  tsv <- function (name, df) put(name, sub('\n$', '', cli_table_text(df)))
  res <- function (name, ...) put(name, cli_made(dir, ...))

  meta <- cbind(fx$meta, one = 'k', miss = replace(fx$meta$grp, 3L, NA), tf = rep(c(TRUE, FALSE), 10L), two = c('a', rep('b', 19L)),
                `Body Site` = rep(c('x', 'y', 'z', 'x'), 5L), key = rownames(fx$meta), stringsAsFactors = FALSE)
  ids  <- rownames(meta)
  tsv('n20.tsv', cli_table(structure(fx$counts, .mieco = list(kind = 'table'))))
  tsv('m20.tsv', id_frame(meta, 'id'))
  tsv('g20.tsv', data.frame(id = ids, grp = meta$grp, stringsAsFactors = FALSE))
  tsv('x12.tsv', cli_table(structure(fx$xd, .mieco = list(kind = 'table'))))
  tsv('m12.tsv', data.frame(id = rownames(fx$xd), gap = round(sin(1:12), 3), three = rep(c('a', 'b', 'c'), 4L), two = rep(c('u', 'v'), 6L), stringsAsFactors = FALSE))
  tsv('a20.tsv', cli_ids(fx$adiv, 'sample'))
  tsv('xy20.tsv', data.frame(id = ids, lon = 1:20, lat = (1:20)^2 / 10, stringsAsFactors = FALSE))
  tsv('pi2.tsv', data.frame(group = c('a', 'b'), t1 = c(0.5, 0.4), t2 = c(0.3, 0.4), t3 = 0.2, stringsAsFactors = FALSE))
  tsv('mix20.tsv', data.frame(id = ids, grp = meta$grp, v = 1:20, stringsAsFactors = FALSE))
  tsv('load20.tsv', data.frame(id = ids, load = seq(1, 2, length.out = 20) * 1e9, stringsAsFactors = FALSE))
  tsv('perms20.tsv', cbind(data.frame(id = paste0('p', 1:9), stringsAsFactors = FALSE), as.data.frame(t(vapply(1:9, function (i) (seq_len(20) * c(1L, 2L, 4L, 5L, 8L, 10L, 11L, 13L, 16L)[[i]]) %% 21L, 1:20 + 0)))))
  tsv('tax20.tsv', data.frame(feature = colnames(fx$counts), Phylum = rep(c('P1', 'P2'), 6L), Genus = paste0('G', rep(1:4, 3L)), stringsAsFactors = FALSE))
  put('n20.moxi', {
    r <- cli_run_in(dir, 'R', c('convert', '--counts', 'n20.tsv', '--data', 'm20.tsv', '--out', 'new.moxi'), as_is = TRUE)
    r$files[['new.moxi']]
  })
  # A study that says whose each sample is, when it was taken and in which batch it was
  # processed, and which are the negative controls, in MIxS's words; and a table that is mostly missing, which the
  # file stores without the missing cells.
  tsv('v20.tsv', data.frame(id = ids, who = rep(paste0('p', 1:5), 4L), visit = rep(1:4, each = 5L), plate = rep(1:2, 10L), word = rep(c('w1', 'w2', 'w3', 'w4'), each = 5L), grp = meta$grp,
                            samp_category = c('negative control', 'negative control', rep('sample', 15L), 'PCR standard', 'negative control', 'negative control'), conc = 1:20 / 4, stringsAsFactors = FALSE))
  put('v20.moxi', {
    r <- cli_run_in(dir, 'R', c('convert', '--counts', 'n20.tsv', '--data', 'v20.tsv', '--keys', 'subject=who', 'time=visit', 'batch=plate', '--out', 'new.moxi'), as_is = TRUE)
    r$files[['new.moxi']]
  })
  few <- replace(fx$counts, TRUE, NA)
  few[cbind(c(1, 1, 5, 20), c(2, 3, 1, 12))] <- c(4, 0, 2.5, 7)
  tsv('few20.tsv', cli_table(structure(few, .mieco = list(kind = 'table'))))
  put('few20.moxi', {
    r <- cli_run_in(dir, 'R', c('convert', '--counts', 'few20.tsv', '--out', 'new.moxi'), as_is = TRUE)
    r$files[['new.moxi']]
  })
  res('bray20.moxi',  'bray', '--counts', 'n20.moxi')
  res('pcoa20.moxi',  'pcoa', '--dm', 'bray20.moxi')
  res('split20.moxi', 'pcoa', '--dm', 'bray20.moxi', '--split', 'grp', '--data', 'n20.moxi')
  res('norm20.moxi',  'normalize', '--counts', 'n20.moxi', '--norm', 'clr')
  res('rare20.moxi',  'rarefy', '--counts', 'n20.moxi', '--depth', '30')
  res('rda20.moxi',   'rda', '--counts', 'norm20.moxi', '--formula', '~ grp + x', '--data', 'm20.tsv')
  res('kw20.moxi',    'alpha_kruskal', '--x', 'a20.tsv', '--data', 'm20.tsv', '--groups', 'g3', '--pairwise')
  res('perm20.moxi',  'permanova', '--dm', 'bray20.moxi', '--groups', 'grp', '--data', 'm20.tsv', '--permutations', '9')
  res('spar20.moxi',  'sparcc', '--counts', 'n20.tsv', '--n_draws', '2')
  res('net20.moxi',   'assoc_network', '--x', 'spar20.moxi', '--threshold', '0.2')

  # A model of each kind, and new samples (`mieco predict`): their features in another order,
  # with one that the models don't know (and, in fresh6.tsv, without one that they do), and
  # their metadata in another order too.
  new  <- cbind(fx$counts[c(2, 5, 9, 14, 17, 20), c(12:7, 1:6)], other = 1:6) + 1L
  rownames(new) <- paste0('N', 1:6)
  more <- data.frame(id = rownames(new), x = round(cos(1:6), 3), grp = rep(c('a', 'b'), 3L), stringsAsFactors = FALSE)
  table_of <- function (x) cli_table(structure(x, .mieco = list(kind = 'table')))
  tsv('whole6.tsv', table_of(new))
  tsv('fresh6.tsv', table_of(new[, -12]))
  tsv('mfresh6.tsv', more[6:1, ])
  tsv('mless6.tsv', more[c('id', 'grp')])
  tsv('mfresh5.tsv', more[c(6, 2:4, 1), ])
  tsv('left20.tsv', table_of(fx$counts[, 1:6]))
  tsv('right20.tsv', table_of(fx$counts[, 7:12]))
  tsv('left6.tsv', table_of(new[, 7:11]))
  tsv('right6.tsv', table_of(new[6:1, 1:6]))
  tsv('mtext6.tsv', transform(more, x = paste0(x, 'mm')))
  study <- function (name, ...) put(name, cli_run_in(dir, 'R', c('convert', ..., '--out', 'new.moxi'), as_is = TRUE)$files[['new.moxi']])
  study('whole6.moxi',  '--counts', 'whole6.tsv',  '--data', 'mfresh6.tsv')
  study('left20.moxi',  '--counts', 'left20.tsv',  '--data', 'm20.tsv')
  study('right20.moxi', '--counts', 'right20.tsv')
  study('right6.moxi',  '--counts', 'right6.tsv')
  n  <- c('--counts', 'n20.tsv')
  m  <- c('--data', 'm20.tsv')
  of <- c('--n_folds', '3', '--n_lambdas', '5')
  res('forest20.moxi',  'random_forest', n, m, '--y', 'grp', '--n_trees', '5', '--n_folds', '0')
  res('numbers20.moxi', 'random_forest', n, m, '--y', 'x', '--n_trees', '5', '--n_folds', '0')
  res('no_trees20.moxi', 'random_forest', n, m, '--y', 'x', '--n_trees', '5', '--n_folds', '0', '--keep_forest', 'false')
  res('split_rf20.moxi', 'random_forest', n, m, '--y', 'x', '--n_trees', '5', '--n_folds', '0', '--split', 'grp')
  res('coda20.moxi',    'coda_lasso', n, m, '--y', 'grp', '--given', 'x', of)
  res('pairwise20.moxi', 'coda_lasso_pairwise', n, m, '--y', 'grp', of)
  res('elastic20.moxi', 'elastic_net', n, m, '--y', 'grp', '--given', '@g20.tsv', of)
  res('splsda20.moxi',  'splsda', n, m, '--groups', 'g3', '--norm', 'clr')
  res('diablo20.moxi',  'diablo', '--counts', 'left=left20.tsv', 'right=right20.tsv', m, '--groups', 'g3')
  out
}

# Commands on them, and on some of cli_case_files().
cli_fixture_cases <- function () {
  n  <- c('--counts', 'n20.tsv')
  s  <- c('--counts', 'n20.moxi')
  two <- c('--counts', 'left=left20.moxi', 'right=right20.moxi')
  m  <- c('--data', 'm20.tsv')
  dm <- c('--dm', 'bray20.moxi')
  a  <- c('--x', 'a20.tsv')
  r  <- c('--result', 'new.moxi', '--call', '-')
  v  <- c('--counts', 'v20.moxi')
  p  <- c('--permutations', '9')
  on <- '--key-defaults'
  svg <- c('--plot', 'new.svg')
  pc  <- c('pcoa', dm, svg)
  models <- c('deseq2', 'deseq2_lrt', 'edger', 'edger_lrt', 'limma', 'limma_voom')
  d  <- function (fn, ...) c(fn, '--counts', 'x12.tsv', '--data', 'm12.tsv', if (startsWith(fn, 'deseq2')) c('--fit_type', 'mean'), ...)

  c(unlist(lapply(models, function (fn) list(
      # A contrast of a variable that is not the formula's first.
      d(fn, '--formula', '~ gap + three', '--contrast', 'c', 'b', r), d(fn, '--formula', '~ two + three', '--contrast', 'c', 'z') )), recursive = FALSE),
    unlist(lapply(c('ancombc', 'ancombc2'), function (fn) list(
      # Pseudocounts of one's own.
      c(fn, n, m, '--groups', 'grp', '--sensitivity', '0.1', '1', r), c(fn, n, m, '--groups', 'grp', '--sensitivity', '0'), c(fn, n, m, '--groups', 'grp', '--sensitivity', 'false', '--out', '-') )), recursive = FALSE),
    list(
    d('deseq2', '--formula', '~ gap', '--contrast', 'c', 'b'), d('edger', '--formula', '~ three', '--term', 'three', '--contrast', 'c', 'a', '--out', '-'),
    d('deseq2', '--groups', 'two', '--norm', 'iterate', r), d('deseq2', '--groups', 'two', '--norm', 'TMM', '--out', '-'), d('deseq2', '--groups', 'two', '--norm', 'xx'),
    # A taxonomy from a file, as lineages, or that of the study.
    c('lefse', n, m, '--groups', 'grp', '--n_bootstraps', '3', '--taxonomy', 'tax20.tsv', r), c('lefse', n, m, '--groups', 'grp', '--n_bootstraps', '3', '--taxonomy', '@tax20.tsv', '--out', '-'),
    c('lefse', n, m, '--groups', 'grp', '--taxonomy', 'none.tsv'), c('lefse', n, m, '--groups', 'grp', '--taxonomy', 'true'), c('lefse', '--help'),
    c('lefse', n, m, '--groups', 'grp', '--n_bootstraps', '3', '--taxonomy', paste0('k__K;p__P', rep(1:3, 4L), ';g__F', 1:12), r),
    c('count_rollup', '--counts', 'study.moxi', '--feature_groups', 'Phylum', '--out', '-', '--result', 'new.moxi'), c('count_rollup', '--counts', 'study.moxi', '--feature_groups', 'Phylumx'), c('count_rollup', s, '--feature_groups', 'Phylum'),
    # The distances that a result was made from.
    c('permanova', '--dm', 'perm20.moxi::bray', '--groups', 'grp', m, p, r), c('permanova', '--dm', 'perm20.moxi::zz', '--groups', 'grp', m), c('permanova', '--dm', 'perm20.moxi::counts', '--groups', 'grp', m),
    c('permanova', '--dm', 'perm20.moxi', '--groups', 'grp', m), c('varpart', '--x', 'perm20.moxi::bray', '--sets', 'a=grp', 'b=x', m, '--out', '-'), c('shannon', '--counts', 'perm20.moxi::bray'),
    # The metadata in the file of the counts.
    c('da_ttest', s, '--groups', 'grp', r), c('da_lm', s, '--formula', '~ x + grp', '--term', 'grp', r), c('da_ttest', s, '--groups', 'nope'), c('cca', s, '--formula', '~ grp', p, r), c('pca', s, '--split', 'grp', r),
    c('pca', s, '--split', 'grp', '--data', 'n20.moxi', '--part', 'levels', '-'), c('batch_correct', s, '--method', 'combat', '--batch', 'grp', '--norm', 'clr', r), c('core_features', s, '--groups', 'grp', r),
    # What the study says of its samples, in place of an argument that isn't given: only with
    # --key-defaults (or the environment variable, which test-cli_c.r sets), and then said.
    c('nmit', v), c('nmit', v, on, r), c('nmit', v, '--key-defaults', 'false'), c('nmit', v, '--key-defaults', 'maybe'), c('nmit', v, on, '--subjects', 'grp', '--call', '-'), c('nmit', v, on, '--call', '-'),
    c('nmit', v, on, '--null', 'subjects'), c('nmit', n, '--data', 'v20.tsv', on), c('nmit', n, '--data', 'v20.moxi', on, r), c('nmit', v, '--data', 'v20.tsv', on), c('nmit', '--counts', 'n20.moxi', on), c('nmit', '--counts', 'n20.moxi'),
    c('check', 'nmit', v), c('check', 'nmit', v, on), c('check', 'nmit', '--counts', 'n20.moxi', on), c('check', 'da_ttest', v, '--groups', 'word', '--contrast', 'w1', 'w2', on), c('check', 'da_ttest', v, '--groups', 'word', '--contrast', 'w1', 'w2'),
    c('da_ttest', v, '--groups', 'word', '--contrast', 'w1', 'w2', r), c('da_ttest', v, '--groups', 'word', '--contrast', 'w1', 'w2', on, r), c('da_ttest', v, '--groups', 'word', '--contrast', 'w1', 'w2', on, '--null', 'subjects', r),
    c('da_test', v, '--test', 'da_wilcoxon', '--groups', 'word', '--contrast', 'w1', 'w2', on, r), c('da_wilcoxon', v, '--groups', 'word', '--contrast', 'w1', 'w2', '--strata', 'plate', on, '--call', '-'),
    c('da_sensitivity', v, '--test', 'da_ttest', '--groups', 'word', '--contrast', 'w1', 'w2', on, r), c('alpha_wilcoxon', '--x', '@a20.tsv', '--data', 'v20.moxi', '--groups', 'word', '--contrast', 'w1', 'w2', on, r),
    c('alpha_test', '--x', '@a20.tsv', '--test', 'ttest', '--data', 'v20.moxi', '--groups', 'word', '--contrast', 'w1', 'w2', on, '--call', '-'), c('permanova', dm, '--data', 'v20.moxi', '--formula', '~ word', on), c('permanova', dm, '--data', 'v20.moxi', '--formula', '~ word', p, r),
    c('permanova', dm, '--data', 'v20.moxi', '--groups', 'who', '--permutations', '9', on), c('dysbiosis_score', dm, '--data', 'v20.moxi', '--groups', 'grp', '--control', 'a', on, r), c('rademu', v, '--groups', 'grp', on, '--call', '-'),
    c('first_distances', dm, '--data', 'v20.moxi', on, r), c('first_distances', dm, '--data', 'v20.moxi', '--states', 'word', on), c('first_differences', '--x', '@a20.tsv', '--data', 'v20.moxi', on, r), c('volatility', '--x', '@a20.tsv', '--data', 'v20.moxi', '--n_bootstraps', '20', on, '--out', '-'),
    c('subject_summary', a, '--data', 'v20.moxi', '--measure', 'slope', on, r), c('subject_summary', a, '--data', 'v20.moxi', on, r), c('ctf', v, on, r), c('principal_response_curves', v, '--treatment', 'grp', p, '--null', 'plots', on, r),
    c('decontam_not', v, on, r), c('decontam_not', v), c('decontam', v, '--conc', 'conc', on, r), c('decontam', v, '--conc', 'conc', '--null', 'batch', 'neg', on, r), c('decontam', v, '--conc', 'conc', r), c('decontam_not', n, '--data', 'v20.tsv', '--neg', 'samp_category', '--out', '-'), c('decontam_not', n, '--data', 'v20.tsv', '--neg', 'word'),
    c('combat_seq', v, on, r), c('combat_seq', v), c('percentile_norm', v, '--groups', 'grp', '--control', 'a', '--min_controls', '2', on, r), c('batch_correct', v, '--method', 'combat', '--norm', 'clr', on, '--call', '-'), c('da_wilcoxon', v, '--groups', 'grp', r),
    # ... and how a file is told: new, or one that has something to say already.
    c('convert', n, '--data', 'v20.tsv', '--keys', 'subject=who', 'time=visit', '--out', 'new.moxi'), c('convert', v, '--keys', 'subject=word', '--out', 'new.moxi'), c('convert', v, '--keys', 'batch=grp', '--out', 'new.moxi'), c('convert', n, '--data', 'v20.tsv', '--keys', 'batch=conc', '--out', 'new.moxi'), c('convert', v, '--keys', 'batch=who', '--out', 'new.moxi'), c('convert', v, '--data', 'm20.tsv', '--out', 'new.moxi'),
    c('convert', v, '--data', 'v20.tsv', '--keys', 'time=conc', '--out', 'new.moxi'), c('convert', v, '--keys', 'time=who', '--out', 'new.moxi'), c('convert', v, '--keys', 'subject=zz', '--out', 'new.moxi'), c('convert', v, '--keys', 'day=visit', '--out', 'new.moxi'),
    c('convert', v, '--keys', 'visit', '--out', 'new.moxi'), c('convert', v, '--keys', 'time=visit', 'time=conc', '--out', 'new.moxi'), c('convert', v, '--keys', 'time=visit', '--out', 'new.biom'), c('convert', v, '--keys', 'time=visit', '--keys', 'time=conc', '--out', 'new.moxi'),
    c('alpha_wilcoxon', a, '--data', 'v20.tsv', '--groups', 'grp', '--result', 'new.moxi'),
    # A table that is mostly missing.
    c('observed', '--counts', 'few20.moxi', r), c('bray', '--counts', 'few20.moxi', '--result', 'new.moxi'), c('convert', '--counts', 'few20.moxi', '--out', 'new.tsv'), c('convert', '--counts', 'few20.moxi', '--out', 'new.biom'), c('convert', '--counts', 'few20.tsv', '--out', 'new.moxi'),
    # Trees written and read, and a file that has one.
    c('prune_tree', '--tree', 'study.moxi', '--tips', '@study.moxi', '--out', 'new.nwk', r), c('prune_tree', '--tree', 'tree.nwk', '--tips', 'F1', 'F3', 'F6'), c('prune_tree', '--tree', 'tree.nwk', '--tips', '@biom.tsv', '--out', 'new.nwk.gz'), c('prune_tree', '--tree', 'tree.nwk', '--tips', 'zz'),
    c('root_midpoint', '--tree', 'tree.nwk', '--out', '-', '--result', 'new.moxi'), c('philr', '--counts', 'study.moxi', r), c('ilr', '--counts', 'cols.tsv', '--basis', 'tree.nwk', r), c('ilr', '--counts', 'cols.tsv', '--basis', 'cols.tsv'),
    # A table written back, on the side that it came from.
    c('normalize', n, '--norm', 'hellinger', '--out', '-'), c('normalize', n), c('normalize', '--counts', 'rows.tsv', '--samples', 'rows', '--norm', 'percent', '--out', '-'), c('normalize', s, '--samples', 'rows', '--norm', 'percent', '--out', '-'), c('normalize', n, '--norm', 'xx'),
    c('rarefy', n, '--depth', '30', '--coverage', '0.9'), c('rarefy', s, '--coverage', '0.9', '--out', '-'), c('replace_zeros', '--counts', 'cols.tsv', '--method', 'czm', '--out', '-'), c('replace_zeros', '--counts', 'cols.tsv', '--method', 'czm', '--help'),
    # Results given to other functions, and what isn't one that they take.
    c('envfit', '--ord', 'pcoa20.moxi', '--data', 'pcoa20.moxi', '--formula', '~ grp + x', p, r), c('envfit', '--ord', 'split20.moxi', '--formula', '~ x', m, p, '--part', 'levels', '-', '--result', 'new.moxi'), c('envfit', '--ord', 'n20.tsv', m),
    c('ord_biplot', '--ord', 'pcoa20.moxi', '--counts', 'pcoa20.moxi', '--out', '-', '--result', 'new.moxi'), c('ord_biplot', '--ord', 'split20.moxi', s, '--out', '-'), c('vif', '--ord', 'rda20.moxi', '--out', '-'), c('vif', '--ord', 'pcoa20.moxi'),
    c('pcoa', '--dm', 'split20.moxi'), c('bray', '--counts', 'split20.moxi'), c('bray', '--counts', 'kw20.moxi'), c('permanova', '--dm', 'kw20.moxi', '--groups', 'grp', m), c('da_lm', '--counts', 'rare20.moxi', '--groups', 'grp'), c('da_lm', '--counts', 'rare20.moxi', '--groups', 'grp', '--data', 'rare20.moxi', r),
    c('da_ttest', '--counts', 'bray20.moxi::bray', '--groups', 'grp', m), c('pca', '--counts', 'norm20.moxi', r), c('plsda', '--counts', 'bray20.moxi', '--groups', 'grp', m, '--split', 'tf', '--norm', 'clr', r), c('procrustes', '--ord', 'pcoa20.moxi', '--target', 'rda20.moxi', r), c('procrustes_test', '--ord', 'bray20.moxi', '--target', 'pcoa20.moxi', p, r),
    c('coinertia', '--x', 'pcoa20.moxi', '--y', 'x', 'day', m, p, r), c('coinertia', '--x', 'n20.tsv', '--y', '@bray20.moxi', p, '--part', 'test', '-'), c('coinertia', '--x', 'a20.tsv', '--y', 'x', m),
    c('pairwise_letters', '--x', 'kw20.moxi', r), c('pairwise_letters', '--x', 'bray20.moxi'), c('niche_breadth_community', s, '--breadth', 'kw20.moxi'), c('assoc_pairs', '--x', 'spar20.moxi', '--threshold', '0.3', '--out', '-'), c('assoc_pairs', '--x', 'n20.tsv'),
    # Tables of variables, of coordinates and of permutations.
    c('distance_decay', dm, '--space', '@xy20.tsv', p, '--n_draws', '9', r), c('mantel', dm, '--y', '@bray20.moxi', p, r), c('mantel', dm, '--y', 'x', m, '--permutations', '@perms20.tsv', '--out', '-'), c('mantel', dm, '--y', 'grp', m),
    c('mantel_correlogram', dm, '--y', '@xy20.tsv', p, r), c('cross_assoc', '--x', 'n20.tsv', '--y', 'x', 'day', m, r), c('cross_assoc', '--x', 'n20.tsv', '--y', '@mix20.tsv', '--out', '-'), c('cross_assoc', '--x', 'n20.tsv', '--y', '@xy20.tsv'), c('cross_assoc', '--x', 'n20.tsv', '--y', '@n20.tsv', r),
    c('cross_assoc', '--x', 'n20.tsv', '--y', '@xy20.tsv', '--samples', 'rows'), c('halla', '--x', 'n20.tsv', '--y', '@n20.tsv', r), c('halla', '--x', 'n20.tsv', '--y', 'x', 'grp', m),
    # Several tables; sets of columns; named values.
    c('mirkat', '--dm', 'a=perm20.moxi::bray', 'b=bray20.moxi', '--groups', 'x', '--data', 'perm20.moxi', r), c('mirkat', '--dm', 'a=bray20.moxi', 'a=bray20.moxi', '--groups', 'x', m), c('mirkat', '--dm', 'bray20.moxi', 'bray20.moxi', '--groups', 'x', m),
    c('bray', '--counts', 'a=n20.tsv', 'b=n20.moxi'), c('varpart', '--x', 'n20.tsv', '--sets', 'a=~ grp', 'b=x', 'b=day', m, r), c('varpart', '--x', 'n20.tsv', '--sets', 'a=grp', m), c('varpart', '--x', 'n20.tsv', '--sets', 'grp', 'x', m),
    c('varpart', '--x', 'n20.tsv', '--sets', 'a=nope', 'b=x', m), c('varpart_hierarchical', '--x', 'n20.moxi', '--sets', 'a=grp', 'b=x', r), c('alpha_lm', a, '--formula', '~ grp + x', '--term', 'grp', '--at', 'x=0.2', 'x=0.5', '--pairwise', m, r),
    c('assoc_network_compare', '--x', 'net20.moxi', '--y', 'net20.moxi', p, n, '--groups', 'grp', m, '--assoc_args', 'n_draws=2', '--network_args', 'threshold=0.2', r),
    c('assoc_network_compare', '--x', 'net20.moxi', '--y', 'net20.moxi', '--assoc_args', 'margin=2'),
    # Values per sample, and features by name.
    c('qmp_scale', s, '--load', '@load20.tsv', '--out', '-'), c('qmp_scale', s, '--load', 'x'), c('qmp_scale', s, '--load', as.character(1:20 * 1000), '--result', 'new.moxi'), c('first_differences', '--x', '@a20.tsv::shannon', '--subjects', 'subj', '--states', 'day', m, r), c('first_differences', '--x', 'x', '--subjects', 'subj', '--states', 'day', m, '--out', '-'),
    c('alr', s, '--denominator', 'F1', r), c('alr', s, '--denominator', 'zz'), c('core_abundance', s, '--features', 'F1', 'F2', '--out', '-'), c('percentile_norm', s, '--groups', 'grp', '--control', 'a', '--batch', 'g3', '--min_controls', '2', r),
    # Wrappers.
    c('dist_test', dm, '--test', 'mantel_partial', '--groups', 'x', '--given', 'day', m, p, r), c('dist_test', dm, '--test', 'perman', '--groups', 'grp', '--by', 'terms', m, p, r), c('dist_test', dm, '--test', 'xx', '--groups', 'grp'),
    c('dist_test', dm, '--groups', 'grp', m), c('dist_test', dm, '--test', 'permanova', '--groups', 'grp', '--weights', 'n'), c('dist_test', '--help'), c('dist_test', '--test', 'mrpp', '--help'), c('feature_assoc', s, '--method', 'spearman', p, '--out', '-'),
    c('check', 'dist_test', dm, '--test', 'mirkat', '--groups', 'grp', '--formula', '~ (1|subj)', m), c('check', 'dist_test', dm, '--test', 'anosim', '--formula', '~ grp + x', '--given', 'x', m), c('check', 'dist_test', dm, '--test', 'mantel', '--groups', 'grp', '--split', 'subj', m),
    # A note that names columns.
    c('envfit', '--ord', 'pcoa20.moxi', m, p, '--messages', 'json', r),
    # A formula where columns are usual: one word that starts with `~`.
    c('cross_assoc', '--x', 'n20.tsv', '--y', 'x', m, '--given', '~ grp', r), c('cross_assoc', '--x', 'n20.tsv', '--y', 'x', m, '--given', '~  log(day+1)+ grp', '--call', '-', r), c('cross_assoc', '--x', 'n20.tsv', '--y', 'x', m, '--given', 'grp ~ day'),
    # Several tables, of which some are studies.
    c('diablo', two, m, '--groups', 'grp', '--out', 'new.tsv', r), c('diablo', two, '--data', 'left20.moxi', '--groups', 'grp', '--norm', 'clr', '--out', 'new.tsv', r), c('diablo', two, '--groups', 'grp'), c('diablo', '--counts', 'left=left20.moxi', 'right=right20.tsv', m, '--groups', 'grp', '--out', 'new.tsv', r),
    c('diablo_tune', two, m, '--groups', 'grp', '--n_features', '2', '4', '--n_folds', '3', '--n_repeats', '2', '--out', 'new.tsv', r), c('rpca_joint', two, '--out', 'new.tsv', r), c('rpca_joint', '--counts', 'left=left20.tsv', 'right=right20.moxi', '--out', 'new.tsv', r),
    c('elastic_net', s, '--y', 'x', '--given', '~ grp', '--n_lambdas', '4', '--n_folds', '3', r), c('coda_lasso', s, '--y', 'x', '--given', '~ nope'), c('coda_lasso_pairwise', s, '--y', 'x', '--given', '~ grp +'), c('check', 'coda_lasso', s, '--y', 'x', '--given', '~ grp', 'day'),
    # Formulas and rules.
    c('permanova', dm, '--formula', '~ `Body Site` * x', '--by', 'terms', m, p, r), c('permanova', dm, '--formula', '~ Body Site', m), c('permanova', dm, '--formula', '~ x + (1 | subj)', m), c('permanova', dm, '--formula', '~ x', '--groups', 'grp', m),
    c('permanova', dm, m), c('permanova', dm, '--groups', 'x', '--plots', 'subj', m), c('permanova', dm, '--groups', 'one', m), c('check', 'permanova', dm, '--groups', 'grp', '--strata', 'miss', '--split', 'grp', m), c('permanova', dm, '--groups', 'miss', m, p, '--messages', 'json'),
    c('alpha_lm', a, '--formula', '~ x + (day | subj)', m, '--part', 'random_effects', '-'), c('check', 'alpha_lm', a, '--formula', '~ x + (day | subj)', '--split', 'subj', '--term', 'grp', m), c('alpha_clme', a, '--groups', 'g3', m), c('check', 'neutral_model', n, '--groups', 'two', m),
    c('check', 'lefse', n, '--groups', 'one', m), c('check', 'nmit', n, '--subjects', 'miss', m), c('check', 'core_occupancy', '--counts', 'three.tsv'), c('alpha_power', a, '--groups', '@g20.tsv', '--sizes', '5', '--n_draws', '5', '--out', '-'),
    # Places, power without a pilot, one number per subject, and a test at several settings.
    c('geo_dist', '--space', '@xy20.tsv', '--units', 'm', r), c('geo_dist', '--space', 'lat', 'lon', '--data', 'xy20.tsv'), c('geo_dist', '--space', 'lon', 'lat', '--data', 'xy20.tsv', '--method', 'geodesic', '--out', '-'), c('geo_dist', '--space', '@xy20.tsv', '--radius', '6371000'),
    c('dbmem', '--space', '@xy20.tsv', '--autocor', 'all', '--out', '-', '--result', 'new.moxi'), c('dbmem', '--space', '@bray20.moxi', r), c('dbmem', '--space', 'x', 'grp', m), c('moran_i', '--x', 'x', '--space', '@xy20.tsv', m, p, r), c('moran_i', '--x', 'x', '--space', 'day', m), c('moran_i', '--x', 'grp', '--space', '@bray20.moxi', m),
    c('composition_power', '--pi', 'pi2.tsv', '--theta', '0.02', '--depths', '500', '--sizes', '5', '10', '--n_draws', '9', r), c('composition_power', '--pi', 'pi2.tsv', '--theta', '0.02'), c('composition_power', n, '--groups', 'grp', m, '--n_draws', '5', '--messages', 'json', '--out', '-'),
    c('subject_summary', a, '--subjects', 'subj', '--states', 'day', m, '--measure', 'slope', r), c('subject_summary', a, '--subjects', 'subj', m, '--measure', 'auc'), c('beta_partition', s, '--index', 'bray', '--split', 'grp', '--clust', 'average', r), c('beta_partition_multi', n, '--n_sites', '30'),
    c('da_sensitivity', s, '--test', 'ttest', '--groups', 'grp', '--zeros', 'mult', 'gbm', '--pseudocount', '0.5', '1', '--out', 'new.tsv', r), c('da_sensitivity', s, '--test', 'ttest', '--groups', 'grp', '--zeros', 'true', '--pseudocount', '0.5', '--out', 'new.tsv', r), c('da_sensitivity', s, '--test', 'ttest', '--groups', 'grp', '--zeros', 'mult', '--pseudocount', '0.5', '1', '--crossed', '--out', 'new.tsv', r),
    c('da_sensitivity', s, '--test', 'ttest', '--groups', 'grp', '--zeros', 'mult', '--pseudocount', '0.5'), c('check', 'da_sensitivity', s, '--test', 'da_ttest', '--groups', 'grp', '--zeros', 'mult', 'gbm', '--pseudocount', '0.5', '1'), c('da_sensitivity', s, '--test', 'da_lm', '--formula', '~ x + grp', '--norm', 'clr', 'log', '--pseudocount', 'true', '--crossed', r), c('da_sensitivity', s, '--test', 'linda', '--groups', 'grp', '--norm', 'clr', 'log'),
    c('da_sensitivity', s, '--test', 'indicator_species', '--groups', 'grp'), c('da_sensitivity', s, '--test', 'edger', '--groups', 'grp', '--split', 'g3'), c('da_sensitivity', '--test', 'linda', '--help'), c('check', 'da_sensitivity', s, '--test', 'da_ttest', '--groups', 'grp', '--zeros', 'mult', 'xx'),
    # (NA among the values: the base run's.)
    c('da_sensitivity', s, '--test', 'ttest', '--groups', 'grp', '--pseudocount', 'NA', '0.5', '--zeros', 'mult', 'NA', '--crossed', '--out', 'new.tsv', r), c('da_sensitivity', s, '--test', 'da_lm', '--groups', 'grp', '--pseudocount', '0.5', '--norm', 'LOG', 'NA', 'clr', '--out', 'new.tsv', r),
    c('check', 'da_sensitivity', s, '--test', 'ttest', '--groups', 'grp', '--pseudocount', '1', 'NA', '--zeros', 'NA', 'NA'), c('da_sensitivity', s, '--test', 'ttest', '--groups', 'grp', '--pseudocount', 'NA'), c('check', 'da_sensitivity', s, '--test', 'ttest', '--groups', 'grp', '--pseudocount', 'NA', '-1', '--alpha', 'NA', '0.1'),
    c('da_sensitivity', s, m, '--test', 'corncob', '--groups', 'grp', '--phi_formula', '~ 1', 'NA', '~ x', '--out', 'new.tsv', r), c('check', 'da_sensitivity', s, m, '--test', 'corncob', '--groups', 'grp', '--phi_formula', '~ 1', '~ grp+x'), c('check', 'da_sensitivity', s, m, '--test', 'corncob', '--groups', 'grp', '--phi_formula', '~ 1', '~ nope'),
    # Numbers and words together.
    c('random_forest', s, m, '--y', 'grp', '--n_trees', '5', '--n_folds', '0', '--max_features', '0.3', 'sqrt', '1', '--out', 'new.tsv', r), c('check', 'random_forest', s, m, '--y', 'grp', '--max_features', 'LOG2', '.5'), c('random_forest', s, m, '--y', 'grp', '--max_features', '-1', 'sqrt'), c('random_forest', s, m, '--y', 'grp', '--max_features', '0.3', 'some'),
    # Records.
    c('run', 'pcoa20.moxi', '--n_axes', '1', '--call', '-'), c('run', 'rda20.moxi', r), c('check', 'pcoa20.moxi'), c('schema', 'dist_test'), c('schema', 'permanova'),
    # Figures.
    pc, c(pc, '--plot.groups', 'grp'), c(pc, '--plot.groups', 'grp', m, '--out', '-'), c(pc, m, '--plot.groups', 'zz'), c(pc, m, '--plot.groups', 'g3', '--plot.ellipses', 'hull'), c(pc, m, '--plot.groups', 'g3', '--plot.ellipses', 'conf', '--messages', 'json'),
    c(pc, '--plot.panels', 'a'), c(pc, m, '--split', 'grp', '--plot.panels', 'a', '--plot.main', 'A <b>'), c(pc, '--plot.width', 'x'), c(pc, '--plot.width', '0.01'), c(pc, '--plot.type', 'heatmap'), c(pc, '--plot.cex', '2'), c(pc, '--plot.cex', 'x'),
    c(pc, '--plot.main', 'a', 'b'), c(pc, '--plot.axes', '9', '8'), c(pc, '--plot.groups', '@g20.tsv'), c(pc, '--plot.data', 'm20.tsv', '--plot.groups', 'x', '--plot.col', 'viridis'), c(pc, '--plot.data', 'no.tsv', '--plot.groups', 'x'), c(pc, '--plot.nope', '1'),
    c('rda', n, m, '--formula', '~ grp + x', svg, '--plot.groups', 'grp', '--plot.biplot'), c('pca', n, '--norm', 'clr', svg, '--plot.loadings', '3', '--plot.scaling', 'symm'), c('coinertia', '--x', 'n20.tsv', '--y', 'x', 'day', m, svg, '--plot.type', 'scatter'),
    c('procrustes_test', '--ord', 'bray20.moxi', '--target', 'pcoa20.moxi', p, svg), c('pcoa', dm, '--plot', 'new.xyz'), c('pcoa', dm, '--plot', 'newfig', '--plot.format', 'SVG'), c(pc, '--out', 'new.svg'),
    c('pcoa', dm, '--plot', 'new.pdf'), c('pcoa', dm, '--plot', 'new.png', '--plot.dpi', '50', m, '--plot.groups', 'g3'), c('pcoa', dm, '--plot', 'new.dat', '--plot.format', 'PDF', '--plot.width', '4', '--out', 'new.tsv'),
    c('plot_scatter', '--x', 'pcoa20.moxi', '--plot', 'new.PNG', '--main', 'A'), c('plot_heatmap', '--x', 'bray20.moxi', '--plot', 'new.pdf'), c('pcoa', dm, '--plot', 'new.png', '--plot.dpi', '0'), c('pcoa', dm, '--plot', 'new.png', '--plot.dpi', 'x'),
    # A plot of a result in a file.
    c('plot_scatter', '--x', 'pcoa20.moxi', svg), c('plot-scatter', '--x', 'pcoa20.moxi', svg, '--groups', 'g3', m, '--ellipses', 'conf', '--main', 'A', '--out', '-', '--call', 'newc.json'), c('plot_scatter', '--x', 'pcoa20.moxi', svg, '--groups', 'g3'),
    c('plot_scatter', '--x', 'pcoa20.moxi'), c('plot_scatter', svg), c('plot_scatter', '--x', 'n20.tsv', svg), c('plot_scatter', '--x', 'no.moxi', svg), c('plot_scatter', '--x', 'bray20.moxi', svg), c('plot_box', '--x', 'pcoa20.moxi', svg, '--messages', 'json'),
    c('plot_scatter', '--x', 'pcoa20.moxi', svg, '--panels', 'a'), c('plot_scatter', '--x', 'split20.moxi', svg, '--panels', 'a', '--shared_axes', 'x'), c('check', 'plot_scatter', '--x', 'pcoa20.moxi', '--panels', 'a', '--axes', 'x', '--groups', 'zz', m), c('check', 'plot_volcano', '--x', 'pcoa20.moxi'),
    c('check', 'plot_scatter', '--x', 'pcoa20.moxi', '--axes', '2', '3'), c('plot_scatter', '--x', 'pcoa20.moxi', svg, '--plot.main', 'A'), c('plot_scatter', '--x', 'pcoa20.moxi', svg, '--plot.type', 'scatter', '--plot.width', '5'), c('plot_scatter', '--x', 'pcoa20.moxi', '--plot', 'new.xyz'),
    c('plot_scatter', '--x', 'pcoa20.moxi', svg, '--nope', '1'), c('plot_scatter', '--x', 'pcoa20.moxi', svg, '--part', 'x', '-'), c('plot_heatmap', '--x', 'bray20.moxi', svg, '--col', 'Viridis'), c('plot_heatmap', '--x', 'bray20.moxi', svg, '--col', 'red'),
    c('plot_box', '--x', 'kw20.moxi', svg, '--p_max', '1', '--plot.width', '5', r), c('plot_box', '--x', 'kw20.moxi', svg, '--p_max', '3'), c('plot_network', '--x', 'net20.moxi', svg, '--labels', 'false', '--curved'), c('plot_curve', '--x', 'pcoa20.moxi', svg, '--samples', 'a'),
    c('plot_scatter', '--help'), c('help', 'plot_curve'), c('plot_tree', '--help'), c('schema', 'plot_volcano'),
    # A plot of a table, and the table that is drawn.
    c('plot_composition', s, svg), c('plot_composition', n, m, '--groups', 'g3', svg, '--out', '-', '--result', 'new.moxi'), c('plot_composition', s, '--split', 'grp', '--groups', 'g3', svg, '--out', 'new.tsv'), c('plot_composition', s, '--split', 'miss', svg, '--messages', 'json'),
    c('plot_composition', s, '--heatmap', '--n_features', '4', '--clust', 'average', svg, '--main', 'A <b>', '--xlab', 'x', '--col', 'green', 'gray', 'blue', '#010203', 'red'), c('plot_composition', s, '--heatmap', '--split', 'grp', svg), c('plot_composition', s, svg, '--n_features', '0'),
    c('plot_composition', s, svg, '--plot.main', 'A'), c('plot_composition', s), c('plot_composition', s, svg, '--groups', 'zz'), c('plot_composition', '--help'), c('check', 'plot_composition', s, '--clust', 'x'), c('check', 'plot_composition', s, '--groups', 'grp', '--main', 'A'),
    c('plot_composition', s, svg, '--null', 'legend', '--plot.width', '5', '--plot.height', '4', '--part', 'x', '-'), c('plot-abundance', s, svg, '--out', '-', '--result', 'new.moxi'), c('plot_abundance', s, '--groups', 'grp', '--annotations', 'x', 'g3', '--norm', 'clr', '--cell_values', svg),
    c('plot_abundance', s, '--split', 'grp', '--group_means', svg, '--out', 'new.tsv'), c('plot_abundance', n, '--dm', 'bray20.moxi', '--n_features', '5', '--other', '--col', 'viridis', svg, '--caption', 'C'), c('plot_abundance', s, '--metric', 'unweighted_unifrac', svg), c('plot_abundance', s, '--null', 'clust', svg, '--out', 'new.tsv', '--call', '-'),
    c('plot_ternary', n, m, '--parts', 'F1', 'F2', 'F3', '--groups', 'grp', '--ellipses', 'conf', '--center', svg, '--out', '-', '--result', 'new.moxi'), c('plot_ternary', n, m, '--groups', 'Body Site', '--labels', '3', svg, '--out', 'new.tsv'), c('plot_ternary', n, m, '--groups', 'grp', svg),
    # Features by their names, colours by what they are of, and parts that are summed.
    c('plot_abundance', s, svg, '--n_features', 'F3', 'F1', '--out', '-', '--call', 'newc.json'), c('plot_abundance', s, svg, '--n_features', 'F3', 'nope'), c('plot_abundance', s, svg, '--n_features', '3', '4'), c('plot_abundance', '--help'),
    c('plot_composition', s, '--n_features', '3', '--col', 'Other=black', 'F1=#ff0000', svg, '--out', 'new.tsv', '--call', '-', '--result', 'new.moxi'), c('plot_composition', s, svg, '--col', 'nope=black'), c('plot_composition', s, svg, '--col', 'Other=black', 'red'),
    c('plot_composition', s, svg, '--col', 'Other=black', 'Other=red'), c('check', 'plot_composition', s, '--col', 'Other=black'), c('coda_dendrogram', n, m, '--groups', 'grp', '--col', 'b=red', 'a=#0000ff', svg),
    c('plot_ternary', n, m, '--parts', 'one=F1', 'two=F2', 'one=F3', 'rest=F4', '--groups', 'grp', '--col', 'b=red', 'a=blue', svg, '--out', '-', '--call', 'newc.json', '--result', 'new.moxi'), c('plot_ternary', n, '--parts', 'a=F1', 'b=F2', svg), c('plot_ternary', n, '--parts', 'a=F1', 'b=F2', 'c=nope', svg),
    c('plot_ternary', n, '--parts', 'a=F1', 'b=F2', 'F3', svg), c('check', 'plot_ternary', n, '--parts', 'a=F1', 'b=F2', 'c=F3'), c('plot_ternary', '--help'),
    c('coda_dendrogram', s, svg, '--out', '-', '--result', 'new.moxi'), c('coda_dendrogram', n, m, '--groups', 'grp', '--type', 'mean', '--horiz', 'false', '--limits', '-2', '2', '--main', 'M', svg), c('coda_dendrogram', '--counts', 'cols.tsv', '--tree', 'tree.nwk', svg, '--out', 'new.tsv'),
    c('plot_frequency', n, m, '--features', 'F1', 'F5', '--conc', '@load20.tsv', svg, '--out', '-', '--result', 'new.moxi'), c('plot_frequency', n, m, '--features', 'F1', '--conc', 'x', svg), c('plot_frequency', n, m, '--features', 'F1', svg), c('plot_frequency', '--counts', 'v20.moxi', '--features', 'F2', '--conc', 'conc', on, svg, '--out', '-') ),
    # Names whose digits say which.
    if ('da_test' %in% native_functions()) lapply(c('ANCOM-BC2', 'ancom-bc', 'ALDEx3', 'MaAsLin 2', 'MaAsLin 4', 'maaslin', 'pcoa'), function (x) c('check', 'da_test', n, m, '--groups', 'grp', '--test', x)))
}

# One command of every function that the program in C runs, and of those that split
# one more: the probes of schema_probes.r, with every table that their results have.
# list(files, cases); each content is in one file.
# What fitted models say of new samples.
cli_predict_cases <- function () {
  p <- function (model, ...) c('predict', '--model', paste0(model, '20.moxi'), '--counts', ...)
  n <- 'fresh6.tsv'
  w <- 'whole6.tsv'
  m <- c('--data', 'mfresh6.tsv')
  r <- c('--out', '-', '--result', 'new.moxi')
  b <- c('left=left6.tsv', 'right=right6.tsv')
  list(
    p('forest', n, r), p('forest', n, '--type', 'prob', r), p('forest', n, '--type', 'prob', '--cpus', '2', '--out', 'new.tsv', '--call', 'newc.json'), p('forest', 'whole6.moxi', r),
    p('forest', 'n20.moxi'), p('numbers', n, r), p('numbers', n, '--type', 'prob'),
    # The covariates are found by the samples' names, wherever they are.
    p('coda', w, m, r), p('coda', w, m, '--type', 'response', r), p('coda', w, '--given', 'mfresh6.tsv'), p('coda', w, '--given', 'whole6.moxi'), p('coda', w, '--given', 'mless6.tsv'), p('coda', w, '--data', 'mless6.tsv', '--messages', 'json'), p('coda', 'whole6.moxi', r), p('coda', w, '--data', 'whole6.moxi'), p('coda', w), p('coda', n, m), p('coda', w, '--data', 'mfresh5.tsv'),
    p('coda', w, '--data', 'mtext6.tsv'), p('coda', w, '--data', 'mtext6.tsv', '--messages', 'json'),
    p('coda', 'whole6.moxi', '--data', 'mfresh5.tsv', '--messages', 'json'), p('coda', 'n20.tsv', '--data', 'm20.tsv', '--key-defaults'),
    p('pairwise', w, r), p('pairwise', w, m), p('elastic', w, '--given', 'mfresh6.tsv', r), p('elastic', w, m, '--type', 'resp', '--cpus', '1'),
    p('splsda', w, r), p('splsda', n), p('splsda', w, '--type', 'scores', r), p('splsda', w, '--type', 'dummy', '--n_axes', '1', r), p('splsda', w, '--prediction', 'mahalanobis'), p('splsda', w, '--prediction', 'centroids', '--null', 'n_axes'),
    p('diablo', b, r), p('diablo', b, '--type', 'blocks', r), p('diablo', b, '--type', 'scores', '--n_axes', '1', r), p('diablo', b, '--type', 'dummy', r), p('diablo', b[[2L]], '--vote', 'majority', '--prediction', 'centroids'), p('diablo', b[[1L]], 'right=right6.moxi', r),
    # What is refused.
    p('diablo', n), p('diablo', 'left=left6.tsv', 'none=right6.tsv'), p('diablo', b, '--n_axes', '9'), p('splsda', b), p('splsda', 'left=left6.tsv'), p('splsda', w, '--samples', 'rows'), p('splsda', w, '--margin', '2'),
    p('forest', n, '--type', 'link'), p('forest', n, '--vote', 'majority'), p('forest', n, m), p('forest', n, '--nope', '1'), p('forest', n, '--n_axe', '1'), p('forest', 'mfresh6.tsv'), p('forest', 'bray20.moxi::bray'),
    p('no_trees', n), p('split_rf', n), p('pcoa', n), p('bray', n, '--messages', 'json'), p('net', n), p('n', n), p('none', n), c('predict', '--model', n, '--counts', n), c('predict', '--counts', n), p('forest', n, '--plot', 'new.svg'), p('forest', n, '--part', 'x', '-'),
    c('predict', '--model', 'forest20.moxi'), c('predict', '--model', 'a=forest20.moxi', 'b=splsda20.moxi', '--counts', n), c('predikt', '--model', n),
    # What describes it.
    c('predict', '--help'), c('help', 'predict'), c('schema', 'predict'), c('schema', 'predict', 'bray'), c('check', p('splsda', w, '--type', 'scores')), c('check', p('splsda', w, '--type', 'prob', '--vote', 'majority', '--n_axes', '0')),
    c('check', p('pcoa', n)), c('check', p('coda', w, m)),
    # The forest's settings of feature_volatility().
    c('feature_volatility', '--counts', 'n20.tsv', '--data', 'm20.tsv', '--subjects', 'subj', '--states', 'day', '--n_trees', '5', '--n_bootstraps', '9', '--max_features', 'sqrt', '--min_samples_leaf', '2', '--min_samples_split', '5',
      '--max_depth', '2', '--criterion', 'squared_error', '--max_samples', '0.8', '--n_folds', '2', '--keep_forest', 'false', r),
    c('feature_volatility', '--counts', 'n20.tsv', '--data', 'm20.tsv', '--states', 'day', '--subjects', 'subj', '--class_weight', 'balanced'), c('check', 'feature_volatility', '--counts', 'n20.tsv', '--data', 'm20.tsv', '--states', 'day', '--subjects', 'subj', '--max_depth', '0'),
    c('feature_volatility', '--help') )
}

cli_probe_cases <- function (fx = cli_fixtures()) {
  dir <- tempfile('probes')
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  fns   <- setdiff(native_functions(), names(CLI_REASONS))
  first <- SCHEMA_PROBES
  first[names(CLI_PROBES)] <- CLI_PROBES
  cases <- unlist(lapply(list(first, SPLIT_PROBES), function (probes) lapply(intersect(fns, names(probes)), function (fn) {
    # (A gzipped or a second name isn't needed: `fn-arg.tsv`.)
    words <- sub(paste0(dir, '/'), '', cli_command(fn, probes[[fn]], fx, dir), fixed = TRUE)
    kind  <- mieco_schema(fn)$returns
    plot  <- cli_draws(fn)
    x     <- if (!plot) suppressWarnings(suppressMessages(eval(probes[[fn]], fx)))
    parts <- c(if (is_mieco(x)) intersect(result_parts(x), kind$parts), if (inherits(x, 'dist')) 'matrix')
    c(words, if (plot) c('--plot', 'new.svg'), '--out', 'new.tsv', '--result', 'new.moxi', unlist(lapply(parts, function (p) c('--part', p, paste0('new-', p, '.tsv')))))
  })), recursive = FALSE)
  names <- sort(list.files(dir), method = 'radix')
  sums  <- unname(tools::md5sum(file.path(dir, names)))
  same  <- names[match(sums, sums)]
  cases <- lapply(cases, function (w) {
    for (i in which(same != names)) w <- ifelse(gsub('^(@|[^=]*=)', '', w) == names[[i]], paste0(sub(paste0(names[[i]], '$'), '', w), same[[i]]), w)
    w
  })
  keep <- unique(same)
  text <- function (f) { b <- cli_read_bytes(file.path(dir, f)); if (any(b == 0)) b else readLines(file.path(dir, f), encoding = 'UTF-8') }
  list(files = lapply(stats::setNames(nm = keep), text), cases = cases)
}


# All of these: list(files, cases, close), `close` the cases of functions that fit
# models, whose numbers may differ by more elsewhere (1e-10 of themselves was the most,
# in edger() on Windows' own exp() and log()).
cli_shared <- function () cli_told({
  fx <- suppressWarnings(cli_fixtures())
  p  <- cli_probe_cases(fx)
  own <- c(cli_cases(), cli_fixture_cases(), cli_predict_cases())
  list(files = c(cli_case_files(), cli_fixture_files(fx), p$files), cases = c(own, p$cases), close = length(cli_cases()) + seq_len(length(own) - length(cli_cases()) + length(p$cases)))
})

# The plots of results (plot_jobs(), plot_results.r) that the two programs draw otherwise,
# each of a result in a file.
cli_plots_differ <- function (jobs) {
  dir <- tempfile('plots')
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  out <- character()
  for (j in jobs) {
    if (!paste0('plot_', j$type) %in% schema_functions()) next
    # (One with a model of mgcv's can't be in a file.)
    if (inherits(try(suppressWarnings(suppressMessages(write_result(j$x, file.path(dir, 'x.moxi')))), silent = TRUE), 'try-error')) next
    # (Refused by both, where it needs more than the result, as a map does its coordinates.)
    d <- figures_differ(dir, c(paste0('plot_', j$type), if (j$type == 'tree') '--tree' else '--x', 'x.moxi', '--plot.width', '9', '--plot.height', '8'))
    if (d != '') out <- c(out, paste(j$name, j$type, d))
  }
  out
}

# What the program `by` gives for each of the shared commands.
cli_shared_run <- function (shared, by) {
  dir <- tempfile('shared')
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  for (nm in names(shared$files)) cli_put_file(dir, nm, shared$files[[nm]])
  lapply(shared$cases, function (words) cli_run_in(dir, by, words))
}


#------------------------------------------------------------------------------
# What differs between the figures of a command (--plot is added) by the two programs, in
# each format: '' for nothing. The core lays them out and writes them in both, so the files
# are the same bytes, and so is what is said.
#------------------------------------------------------------------------------
figures_differ <- function (dir, words, formats = c('svg', 'pdf', 'png')) {
  out <- character()
  for (f in formats) {
    r <- lapply(c('R', 'C'), function (by) cli_run_in(dir, by, c(words, '--plot', paste0('new.', f), if (f == 'png') c('--plot.dpi', '50'))))
    if (!identical(r[[1L]], r[[2L]])) out <- c(out, paste0(f, ': ', cli_first(list(R = r[[1L]], C = r[[2L]]))))
    else if (r[[1L]]$status == 0L && !identical(r[[1L]]$files[[1L]], f)) out <- c(out, paste0(f, ': no figure'))
  }
  paste(out, collapse = '; ')
}

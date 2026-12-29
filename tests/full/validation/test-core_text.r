# (Validation tier. The build tier's tests/full/build/test-core_text.r has every
# rule once.)

# The core's readers and writers of files against R's, on random files: tables
# with every kind of cell and of damage, trees, JSON, and numbers of all sizes.

source('../core_text.r', local = TRUE)
set.seed(20261225)
pick <- function (x, ...) x[[sample.int(length(x), 1L, ...)]]


#------------------------------------------------------------------------------
# Numbers: as text, and back.
#------------------------------------------------------------------------------
bits <- function (n) readBin(as.raw(sample(0:255, 8L * n, TRUE)), 'double', n, 8L)
x <- c(bits(40000), 10^stats::runif(20000, -310, 308), round(stats::runif(20000, 0, 1e4), 2), stats::rnorm(20000), sample(1e6, 20000), 2^(-1074:1023),
       as.vector(outer(1:9, 10^(-30:30))), 1e15 + -3:3, 2^53 + -4:4)
x <- x[is.finite(x)]
few <- as.list(x[sample(length(x), 1000L)])
same_node(few, 'numbers')
same_node(x, 'a vector')
text <- paste0(paste(c('id\tv', paste0('r', seq_along(x), '\t', number_text(x))), collapse = '\n'), '\n')
got  <- as.vector(core_text('.read_table', text = text))
near <- function (got, want) identical(is.finite(got), is.finite(want)) && all(abs(got - want) <= pmax(2^-1074, 2^-52 * abs(want)), na.rm = TRUE)
# (R 3.6's Windows, with an older C library, doesn't get every number back from
# the 17 digits that it writes, in R or in the core.)
if (.Platform$OS.type == 'windows' && getRversion() < '4.2.0') expect_true(near(got, x)) else
  expect_identical(got, x)
for (digits in c(3, 9, 15, 17, 20, 40)) {
  txt <- sprintf('%.*e', digits, x)
  got <- as.vector(core_text('.read_table', text = paste0(paste(c('id\tv', paste0('r', seq_along(x), '\t', txt)), collapse = '\n'), '\n')))
  want <- strtod(txt)
  # Windows: MinGW's strtod(), the core's, takes the 16 digits of the double
  # just below a power of 2 for the power (3.839223843572815e-239), one unit
  # in the last place up; R's reader there is another. So as near as that.
  if (.Platform$OS.type == 'windows') expect_true(near(got, want), info = digits)
  else                                expect_identical(got, want, info = digits)
}


#------------------------------------------------------------------------------
# Tables: cells of every kind, and damage.
#------------------------------------------------------------------------------
CELLS <- c('0', '1', '12', '-3', '+4', '1.5', '.5', '5.', '1e3', '1E-2', '', 'NA', '"7"', '"NA"', 'Inf', '-Inf', 'NaN', '2147483647', '2147483648', '1e999')
ODD   <- c('x', '1,5', ' 1', '0x1', '1e', '"1', '1"', '""', '""""', '+', '.', '-NaN', 'na', 'TRUE', '1 ', '1\r')
random_table <- function () {
  n <- sample(0:6, 1L); p <- sample(1:6, 1L)
  whole <- stats::runif(1) < 0.4
  cells <- matrix(if (whole) sample(CELLS[1:5], n * p, TRUE) else sample(CELLS, n * p, TRUE), n)
  if (n && stats::runif(1) < 0.2) cells[sample(n * p, 1L)] <- pick(ODD)
  ids  <- paste0(sample(c('S', 'a b', '"q"', '#'), 1L), seq_len(n)); cols <- paste0('F', seq_len(p))
  if (stats::runif(1) < 0.1 && n) ids[sample(n, 1L)]  <- pick(c('S1', '', ids[[1L]], '"S1"'))
  if (stats::runif(1) < 0.1)      cols[sample(p, 1L)] <- pick(c('F1', '', 'taxonomy', '"x ""y"""', cols[[1L]]))
  if (stats::runif(1) < 0.1)      cols[[p]] <- pick(c('taxonomy', 'Taxonomy', 'Consensus Lineage'))
  corner <- pick(c('id', '', '#id', '#x', 'item1', '"#OTU ID"'))
  rows   <- if (n) paste(ids, apply(cells, 1L, paste, collapse = '\t'), sep = '\t')
  if (stats::runif(1) < 0.05 && n) rows[sample(n, 1L)] <- pick(c('S9', 'S9\t1\t2\t3\t4\t5\t6\t7\t8', 'x\ty'))
  if (stats::runif(1) < 0.1 && n) rows <- append(rows, pick(c('', '# c', '\r')), sample(0:n, 1L))
  head <- paste(c(if (stats::runif(1) < 0.9) corner, cols), collapse = '\t')
  out  <- paste(c(if (stats::runif(1) < 0.2) pick(c('# made by hand', '', '#')), head, rows), collapse = pick(c('\n', '\n', '\r\n')))
  if (stats::runif(1) < 0.8) paste0(out, '\n') else out
}
for (i in 1:4000) {
  text <- random_table()
  same_matrix(text)
}

# Metadata: columns of every type, and every way to say one.
# (In a locale without UTF-8, R writes a letter that it lacks as "<U+00E9>" in
# its messages, so there is none here.)
UTF8   <- if (l10n_info()[['UTF-8']]) '\u00e9' else 'z'
VALUES <- list(c('1', '2', '10', '-3', '+4'), c('1.5', '1', '1.0', '1e1', 'NaN', 'Inf'), c('TRUE', 'False', 'true'), c('T', 'F', 'TRUE'), c('b', 'a', 'B', UTF8, '1', '"q"'), character(0))
for (i in 1:3000) {
  n    <- sample(1:8, 1L); p <- sample(1:5, 1L)
  cols <- paste0('c', seq_len(p))
  none <- pick(list(NULL, NULL, 'ND', c('ND', '1')))
  cell <- matrix(vapply(seq_len(p), function (j) {
    from <- c(pick(VALUES), '', 'NA', if (stats::runif(1) < 0.3) 'ND', if (stats::runif(1) < 0.05) 'odd')
    sample(from, n, TRUE)
  }, character(n)), n)
  text <- paste(c(paste(c('id', cols), collapse = '\t'),
                  if (stats::runif(1) < 0.3) paste(c('#q2:types', sample(c('categorical', 'numeric', 'Numeric', '', 'x'), p, TRUE)), collapse = '\t'),
                  paste(paste0('S', seq_len(n)), apply(cell, 1L, paste, collapse = '\t'), sep = '\t')), collapse = '\n')
  say <- list(missing = none)
  if (stats::runif(1) < 0.4) say$categorical <- sample(c(cols, if (stats::runif(1) < 0.1) 'zz'), 1L)
  if (stats::runif(1) < 0.3) say$numeric     <- sample(cols, 1L)
  if (stats::runif(1) < 0.3) say$levels      <- stats::setNames(list(sample(unique(c(cell, 'z')))), pick(cols))
  do.call(same_data, c(list(text), say[lengths(say) > 0L]))
  same_values(text, pick(c(list(NULL), as.list(cols))))
}

# Distances, square and as pairs, in any order; whole, or a little off.
for (i in 1:1500) {
  n    <- sample(2:7, 1L)
  ids  <- sample(c(LETTERS[1:n]))
  m    <- matrix(round(stats::runif(n * n), pick(0:3)), n, dimnames = list(ids, ids))
  m    <- m * lower.tri(m); m <- m + t(m)
  off  <- stats::runif(1) < 0.3
  if (stats::runif(1) < 0.1) m[2, 1] <- m[1, 2] <- pick(c(NA, Inf, -1))
  if (stats::runif(1) < 0.5) {
    if (off) m[sample(n, 1L), sample(n, 1L)] <- pick(c(1, 1e-9, NA, Inf))
    if (stats::runif(1) < 0.1) colnames(m)[[1L]] <- 'Z'
    m <- m[sample(n), sample(n), drop = FALSE]
    text <- paste(c(paste(c('', colnames(m)), collapse = '\t'), paste(rownames(m), apply(m, 1L, function (v) paste(number_text(v), collapse = '\t')), sep = '\t')), collapse = '\n')
    same_dist(text)
  } else {
    at <- which(lower.tri(m), arr.ind = TRUE)
    at <- at[sample(nrow(at)), , drop = FALSE]
    turn <- stats::runif(nrow(at)) < 0.5
    at[turn, ] <- at[turn, 2:1]
    if (off) at <- at[sample(nrow(at), max(1L, nrow(at) + pick(c(-1L, 0L))), replace = TRUE), , drop = FALSE]
    text <- paste(c('item1\titem2\tv\tw', paste(ids[at[, 1L]], ids[at[, 2L]], number_text(m[at]), 1, sep = '\t')), collapse = '\n')
    same_dist(text, pick(list('v', 'w', NULL, 'q')))
  }
}


#------------------------------------------------------------------------------
# JSON: random values, and texts with a character changed.
#------------------------------------------------------------------------------
random_value <- function (depth = 0) {
  k <- sample(if (depth > 4) 5L else 9L, 1L)
  one <- function () pick(list('1', '-2.5', '1e-3', '"a"', '"\\u00e9 \\"q\\""', 'true', 'false', 'null', '"NaN"', '0.1'))
  if (k <= 3L) return (one())
  n <- sample(0:4, 1L)
  if (k <= 5L) return (paste0('[', paste(replicate(n, pick(list(one(), one(), '1', '2'))), collapse = ','), ']'))
  if (k <= 7L) return (paste0('[', paste(replicate(n, random_value(depth + 1)), collapse = ', '), ']'))
  paste0('{', paste0(if (n) paste0('"k', seq_len(n), '": '), replicate(n, random_value(depth + 1)), collapse = ',')[n > 0], '}')
}
for (i in 1:2500) {
  text <- random_value()
  same_json(text)
  ch <- strsplit(text, '')[[1L]]
  j  <- sample(length(ch), 1L)
  ch[[j]] <- pick(c('', '[', ']', '{', '}', ',', ':', '"', '\\', '0', 'x', ' ', '\n', '-'))
  same_json(paste(ch, collapse = ''))
}


#------------------------------------------------------------------------------
# Trees: random ones, and with a character changed.
#------------------------------------------------------------------------------
random_tree <- function (n) {
  lab <- replicate(n, pick(c('A', 'b_c', "'it''s'", "'x (1)'", 'x y', '', '[c]d', '1')))
  x   <- paste0(lab, ifelse(stats::runif(n) < 0.8, paste0(':', signif(stats::runif(n), 3)), ''))
  while (length(x) > 1L) {
    k <- min(length(x), sample(2:3, 1L))
    i <- sample(length(x), k)
    x <- c(x[-i], paste0('(', paste(x[i], collapse = pick(c(',', ' , ', ',\n'))), ')', pick(c('', 'n', 'in_1', ':0.5', "'q':1e-2"))))
  }
  paste0(x, ';')
}
for (i in 1:2000) {
  text <- random_tree(sample(2:9, 1L))
  if (!startsWith(text, '(')) next
  under <- i %% 2L == 0L
  same_tree(text, under)
  ch <- strsplit(text, '')[[1L]]
  ch[[sample(2:length(ch), 1L)]] <- pick(c('', '(', ')', ',', ':', ';', "'", '[', ']', ' ', 'x'))
  same_tree(paste(ch, collapse = ''), under)
}


#------------------------------------------------------------------------------
# Results: every metric's, as a node, there and back, and as a table.
#------------------------------------------------------------------------------
counts <- matrix(stats::rnbinom(60 * 40, mu = 4, size = 0.3), 60, dimnames = list(paste0('S', 1:60), paste0('F', 1:40)))
counts[, 1L] <- counts[, 1L] + 1L
for (m in c('shannon', 'observed', 'chao1', 'fisher', 'simpson'))         same_node(alpha_div(counts, m), m)
for (m in c('bray', 'jaccard', 'euclidean', 'aitchison', 'chao_jaccard')) {
  d <- suppressMessages(suppressWarnings(beta_div(counts, m)))
  same_node(d, m)
  for (square in c(FALSE, TRUE))
    expect_identical(core_text('.write_table', x = d, square = square), paste(cli_table_text(cli_table(d, if (square) 'matrix')), collapse = ''), info = m)
}

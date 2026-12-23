# read_moxi(): the example file against the datasets it was made from
# (data-raw/example_moxi.r); a file with the format's other possibilities,
# whose contents are written out here (data-raw/expected/read_moxi.r);
# damaged files; and, in a checkout of github.com/cmmr/moxi next to
# mieco's, moxi's real datasets against their plain-text dump.

ex_counts <- mieco::ex_counts
ex_tree   <- mieco::ex_tree

example <- system.file('extdata', 'example.moxi', package = 'mieco')
edge    <- file.path('expected', 'read_moxi.moxi')
PARTS   <- c('counts', 'data', 'taxonomy', 'tree', 'features', 'matrix', 'attributes', 'matrix_attributes', 'sha256')

# The sum of the branch lengths between each pair of tips (and from each tip
# to the root, on the diagonal), by tip label: the same for two trees that
# differ only in how their nodes are numbered.
tip_paths <- function (tree) {
  n   <- length(tree$tip.label)
  up  <- integer(max(tree$edge))
  len <- numeric(max(tree$edge))
  up[tree$edge[, 2]]  <- tree$edge[, 1]
  len[tree$edge[, 2]] <- if (is.null(tree$edge.length)) 1 else tree$edge.length
  paths <- lapply(seq_len(n), function (i) {
    p <- integer(0)
    while (i > 0L) { p <- c(p, i); i <- up[[i]] }
    p
  })
  o <- order(tree$tip.label, method = 'radix')
  d <- outer(o, o, Vectorize(function (i, j)
    if (i == j) sum(len[paths[[i]]]) else sum(len[setdiff(union(paths[[i]], paths[[j]]), intersect(paths[[i]], paths[[j]]))])))
  dimnames(d) <- list(tree$tip.label[o], tree$tip.label[o])
  d
}

# Numbered as read_tree() numbers trees: preorder.
expect_preorder <- function (tree, info = '') {
  n <- length(tree$tip.label)
  e <- tree$edge
  expect_identical(typeof(e), 'integer', info = info)
  expect_identical(attributes(tree), list(names = names(tree), class = 'phylo', order = 'cladewise'), info = info)
  expect_identical(nrow(e), n + tree$Nnode - 1L, info = info)
  expect_identical(e[e[, 2] <= n, 2], seq_len(n), info = info)
  expect_identical(c(n + 1L, e[e[, 2] > n, 2]), n + seq_len(tree$Nnode), info = info)
  # Each edge starts at the end of the one before it, or at one of its ancestors.
  up <- integer(max(e)); up[e[, 2]] <- e[, 1]
  ok <- TRUE
  for (i in seq_len(min(nrow(e), 2000L))[-1L]) {
    a <- e[i - 1L, 2]
    while (a > 0L && a != e[i, 1]) a <- up[[a]]
    ok <- ok && a > 0L
  }
  expect_true(ok, info = info)
}



# The example file. ====

x <- read_moxi(example)
expect_identical(names(x), PARTS)
expect_identical(typeof(x$counts), 'integer')
expect_identical(x$counts + 0, ex_counts)
expect_identical(x$matrix, '16s')
expect_identical(read_moxi(example, '16s'), x)
expect_identical(read_moxi(example, verify = FALSE), x)

expect_identical(x$data, data.frame(
  row.names = rownames(ex_counts),
  habitat   = factor(c('oral', 'oral', 'nasal', 'gut'), levels = c('oral', 'nasal', 'gut')),
  age       = c(34L, 41L, 29L, 38L),
  collected = as.Date(c('2024-03-04', '2024-03-04', '2024-03-05', NA)) ))

expect_identical(dimnames(x$taxonomy), list(colnames(ex_counts), c('Phylum', 'Class', 'Order', 'Family')))
expect_identical(x$taxonomy[['Haemophilus', 'Family']], 'Pasteurellaceae')
expect_identical(dimnames(x$features), list(colnames(ex_counts), 'gram_stain'))
expect_identical(x$attributes$title, 'Genera on four human body sites')
expect_identical(x$attributes$file_written, as.POSIXct('2026-12-22', tz = 'UTC'))
expect_identical(x$matrix_attributes, list(normalization = 'none', value_type = 'count'))
expect_true(grepl('^[0-9a-f]{64}$', x$sha256))

# The tree: `ex_tree`, its clades in another order.
expect_preorder(x$tree)
expect_identical(names(x$tree), c('edge', 'Nnode', 'tip.label', 'edge.length'))
expect_identical(tip_paths(x$tree), tip_paths(ex_tree))

# The pieces go into mieco's functions as they are.
expect_identical(no_mieco(bray(x$counts)), no_mieco(bray(ex_counts)))
expect_equal(no_mieco(faith(x$counts, x$tree)), no_mieco(faith(ex_counts, ex_tree)))
expect_equal(no_mieco(unweighted_unifrac(x$counts, x$tree)), no_mieco(unweighted_unifrac(ex_counts, ex_tree)))
expect_equal(no_mieco(weighted_unifrac(x$counts, x$tree)), no_mieco(weighted_unifrac(ex_counts, ex_tree)))
r <- count_rollup(x$counts, x$taxonomy[, 'Phylum'])
expect_identical(as.vector(r[, 'Firmicutes']), as.vector(rowSums(ex_counts[, c('Streptococcus', 'Staphylococcus')])))
# (By name: any order of the features.)
expect_equal(no_mieco(count_rollup(x$counts[, 6:1], x$taxonomy[, 'Phylum'])), no_mieco(r))
tt <- taxonomy_tree(taxonomy_table(x$taxonomy, features = colnames(x$counts)))
expect_identical(sum(tt$clades$rank == 1L), 4L)
grDevices::pdf(NULL)
expect_inherits(plot_tree(x$tree), 'data.frame')
invisible(grDevices::dev.off())

# Sparse: the same cells.
has_matrix <- requireNamespace('Matrix', quietly = TRUE)
dense      <- function (s) as.matrix(s$counts)
if (has_matrix) {
  s <- read_moxi(example, sparse = TRUE)
  expect_identical(s[-1], x[-1])
  expect_true(inherits(s$counts, 'dgCMatrix'))
  expect_identical(dense(s), ex_counts)
  expect_identical(length(s$counts@x), sum(ex_counts != 0))
  expect_equal(no_mieco(bray(s$counts)), no_mieco(bray(ex_counts)))
  expect_equal(no_mieco(shannon(s$counts)), no_mieco(shannon(ex_counts)))
  expect_equal(no_mieco(faith(s$counts, s$tree)), no_mieco(faith(ex_counts, ex_tree)))
}


# Everything else a file can hold. ====

rd  <- function (...) read_moxi(edge, ...)
ids <- list(paste0('s', 1:4), paste0('asv', 1:5))

# Some of the samples and features, in the matrix's own order.
p <- rd('part')
expect_identical(p$counts, matrix(
  c(3L, 0L, 1L,  0L, 7L, 0L,  2L, 0L, 0L,  0L, 0L, 9L), nrow = 3,
  dimnames = list(c('s4', 's1', 's3'), c('asv4', 'asv1', 'asv5', 'asv2')) ))
expect_identical(rownames(p$data), rownames(p$counts))
expect_identical(rownames(p$taxonomy), colnames(p$counts))
expect_identical(rownames(p$features), colnames(p$counts))

# Metadata of every type; the matrix's own columns come last, renamed when
# the name is taken.
expect_identical(names(p$data), c('site', 'dose', 'treated', 'time', 'Body Site', 'control', 'runs', 'part.site', 'depth'))
expect_identical(p$data$site, factor(c(NA, 'b', 'b'), levels = c('b', 'a', 'unused')))
expect_identical(p$data$dose, c(0, 1.5, 2))
expect_identical(p$data$treated, c(TRUE, TRUE, NA))
expect_identical(p$data$time, as.POSIXct(c('2024-01-03 06:30:00', '2024-01-01 12:00:00', '2024-01-02 00:00:00'), tz = 'UTC'))
expect_identical(p$data[['Body Site']], c(intToUtf8(c(0x6E, 0xE9)), 'gut', NA))
expect_identical(p$data$control, c(NA, 's4', NA))
expect_identical(p$data$runs, list(integer(0), 1:2, NULL))
expect_identical(p$data$part.site, c('run1', 'run2', 'run2'))
expect_identical(p$data$depth, c(5L, 7L, 10L))
expect_identical(rd('present')$data, rd('missing')$data)
expect_identical(names(rd('missing')$data), names(p$data)[1:7])

expect_identical(p$taxonomy, matrix(
  c('P2', 'P1', NA, 'P1',  'G2', 'G1', NA, NA), ncol = 2,
  dimnames = list(colnames(p$counts), c('Phylum', 'Genus')) ))
expect_identical(p$features, data.frame(
  row.names = colnames(p$counts), conf = c(0.75, 0.9, NA, 0.5), sequence = c('TTTA', 'ACGT', 'GGGG', 'ACGA'),
  blank = c(TRUE, FALSE, FALSE, TRUE), stringsAsFactors = FALSE ))
expect_identical(p$attributes$data_owner, c('A', 'B'))
expect_identical(p$matrix_attributes, list(value_type = 'count'))

# The tree named "phylogeny", without asv2: support values as labels, a
# missing length as 0, and the root's length.
tr <- p$tree
expect_preorder(tr)
expect_identical(sort(tr$tip.label), c('asv1', 'asv3', 'asv4', 'asv5'))
expect_identical(tr$node.label, c('0.5', '0.9'))
expect_identical(tr$root.edge, 3)
same <- read_tree('((asv1:2,asv4:1)0.9:0.25,asv3,asv5:0.5)0.5:3;')
expect_identical(tr[names(same)], unclass(same)[names(same)])
keep <- colnames(p$counts) %in% tr$tip.label
expect_equal(no_mieco(faith(p$counts[, keep], tr)), no_mieco(faith(p$counts[, keep], same)))
expect_error(faith(p$counts, tr), class = 'mieco_input_error')

# Missing cells are NA, in both forms; logicals are 0 and 1.
full <- matrix(0L, 4, 5, dimnames = ids)
full[cbind(c(1, 2, 3, 4, 2), c(1, 3, 5, 2, 4))] <- c(4L, 1L, NA, 2L, 70000L)
expect_identical(rd('missing')$counts, full + 0)   # stored as uint32
expect_identical(rd('fraction')$counts, full / 8)
expect_identical(rd('present')$counts, matrix(as.integer(!is.na(full) & full > 0), 4, dimnames = ids))
if (has_matrix) for (m in c('part', 'missing', 'fraction', 'present'))
  expect_identical(dense(rd(m, sparse = TRUE)), rd(m)$counts + 0, info = m)
expect_null(rd('missing')$matrix_attributes)

# Features in rows: turned around.
expect_warning(g <- rd('genes'), '2 trees and none is named "phylogeny"')
expect_warning(rd('genes'), '2 classifications and none is named "taxonomy", so none was read: \'pathway\', \'role\'')
expect_identical(g$counts, matrix(
  c(1L, 0L, 7L,  0L, 0L, 0L,  2L, 5L, 0L), nrow = 3,
  dimnames = list(c('s3', 's1', 's2'), c('g1', 'g2', 'g3')) ))
if (has_matrix) expect_identical(dense(suppressWarnings(rd('genes', sparse = TRUE))), g$counts + 0)
expect_identical(rownames(g$data), rownames(g$counts))
expect_identical(g$data$lane, c('l1', 'l2', 'l1'))
expect_identical(g$features, data.frame(
  row.names = c('g1', 'g2', 'g3'), a = c('x', 'y', NA), b = c('u', 'v', 'w'), length = c(100L, 200L, 300L),
  stringsAsFactors = FALSE ))
expect_null(g$taxonomy)
expect_null(g$tree)

# Samples by something other than features.
o <- rd('pcoa')
expect_identical(o$counts[, 'PC1'], c(s1 = -1, s2 = 0.5, s3 = 0.25, s4 = 0.25))
expect_true(is.null(o$taxonomy) && is.null(o$tree) && is.null(o$features))
expect_identical(names(o), PARTS)

# Samples by samples.
expect_error(rd('distance'), '"distance" is a table of "sample" by "sample"', class = 'mieco_input_error')



# Errors. ====

arg_of <- function (expr) tryCatch({ expr; 'none' }, mieco_input_error = function (e) e$arg)

expect_error(rd(), '7 matrices and names no default. Give one of them as `matrix`: "part", "missing"', class = 'mieco_input_error')
expect_error(rd('nope'), 'no matrix "nope". It has: "part", "missing"', class = 'mieco_input_error')
expect_identical(arg_of(rd()), 'matrix')
expect_identical(arg_of(rd('nope')), 'matrix')
expect_identical(arg_of(rd('distance')), 'matrix')
for (bad in list(1, NA_character_, c('part', 'missing'), character(0))) expect_identical(arg_of(rd(bad)), 'matrix')
for (bad in list(NULL, 1, NA, 0:1)) {
  expect_identical(arg_of(rd('part', sparse = bad)), 'sparse')
  expect_identical(arg_of(rd('part', verify = bad)), 'verify')
}
for (bad in list(1, '', NA_character_, c(edge, edge), tempfile(), tempdir()))
  expect_identical(arg_of(read_moxi(bad)), 'file')
expect_error(read_moxi(tempfile()), 'There is no file', class = 'mieco_input_error')

local({
  bytes <- readBin(example, 'raw', file.size(example))
  tmp   <- tempfile(fileext = '.moxi')
  on.exit(unlink(tmp))
  put   <- function (b) { writeBin(b, tmp); tmp }

  # Not a moxi file, an empty one, and one that was cut short.
  expect_error(read_moxi(put(charToRaw('{"id": null}'))), 'not a valid moxi file', class = 'mieco_input_error')
  expect_error(read_moxi(put(raw(0))), class = 'mieco_input_error')
  expect_error(read_moxi(put(bytes[1:1000])), class = 'mieco_input_error')
  expect_error(read_moxi(put(bytes[1:1000]), verify = FALSE), class = 'mieco_input_error')

  # One changed byte anywhere is found.
  for (at in unique(c(1L, 9L, 17L, seq(40L, length(bytes), by = 97L), length(bytes)))) {
    b <- bytes
    b[[at]] <- xor(b[[at]], as.raw(0x10))
    expect_identical(arg_of(read_moxi(put(b))), 'file', info = at)
    # Unchecked, it is an error or a result, never a crash.
    r <- tryCatch(suppressWarnings(read_moxi(put(b), verify = FALSE)), error = function (e) NULL)
    expect_true(is.null(r) || identical(names(r), PARTS), info = at)
  }
})



# moxi's own datasets. ====

# The dump's tables: tab-separated, no quoting, `\N` for a missing value
# (testdata/source/README.md).
dump_table <- function (path) {
  lines <- strsplit(readLines(path, encoding = 'UTF-8'), '\t', fixed = TRUE)
  head  <- lines[[1L]]
  # strsplit() drops a last field that is empty.
  cells <- vapply(lines[-1L], function (l) c(l, rep('', length(head) - length(l))), character(length(head)))
  cells <- matrix(cells, ncol = length(head), byrow = TRUE, dimnames = list(NULL, head))
  cells[cells == '\\N'] <- NA
  cells
}

moxi_repo <- Sys.getenv('MIECO_MOXI_REPO', unset = file.path('..', '..', '..', 'moxi'))
testdata  <- file.path(moxi_repo, 'testdata')
if (dir.exists(file.path(testdata, 'moxi')) && dir.exists(file.path(testdata, 'source'))) {

  for (path in list.files(file.path(testdata, 'moxi'), pattern = '[.]moxi$', full.names = TRUE)) {

    study <- sub('[.]moxi$', '', basename(path))
    from  <- file.path(testdata, 'source', study)
    meta  <- dump_table(file.path(from, 'samples.tsv'))
    rownames(meta) <- meta[, '.sample']

    for (name in list.dirs(from, full.names = FALSE, recursive = FALSE)) {

      info <- paste0(study, '/', name)
      dir  <- file.path(from, name)
      x    <- read_moxi(path, name)

      # Counts.
      samples  <- readLines(file.path(dir, 'samples.txt'), encoding = 'UTF-8')
      features <- dump_table(file.path(dir, 'features.tsv'))
      ijv      <- as.matrix(utils::read.delim(file.path(dir, 'counts.tsv')))
      m        <- matrix(0, length(samples), nrow(features), dimnames = list(samples, features[, '.feature']))
      m[ijv[, 1:2] + 1] <- ijv[, 3]
      expect_true(identical(x$counts + 0, m), info = info)
      if (has_matrix) {
        s <- read_moxi(path, name, sparse = TRUE, verify = FALSE)$counts
        o <- order(ijv[, 2], ijv[, 1])   # by column, then row
        expect_true(identical(s@i, as.integer(ijv[o, 1])), info = info)
        expect_true(identical(diff(s@p), tabulate(ijv[, 2] + 1, ncol(m))), info = info)
        expect_true(identical(s@x, as.double(ijv[o, 3])), info = info)
        expect_identical(s@Dimnames, dimnames(m), info = info)
      }

      # Sample metadata.
      expect_identical(rownames(x$data), samples, info = info)
      expect_true(all(names(x$data) %in% colnames(meta)), info = info)
      expect_true(length(x$data) > 0L, info = info)
      for (col in colnames(meta)[-1L]) {
        want <- unname(meta[samples, col])
        have <- x$data[[col]]
        if (is.null(have)) expect_true(all(is.na(want)), info = paste(info, col))
        else expect_identical(if (is.numeric(have)) as.numeric(have) else as.character(have),
                              if (is.numeric(have)) as.numeric(want) else want, info = paste(info, col))
      }

      # Taxonomy and sequences.
      ranks <- setdiff(colnames(features), c('.feature', '.sequence'))
      if (length(ranks)) {
        want <- features[, ranks, drop = FALSE]
        rownames(want) <- features[, '.feature']
        expect_true(identical(x$taxonomy, want), info = info)
      } else expect_null(x$taxonomy, info = info)
      if ('.sequence' %in% colnames(features))
        expect_true(identical(x$features$sequence, unname(features[, '.sequence'])), info = info)

      # The tree: the same as read_tree() gives for the dump's Newick file.
      nwk <- file.path(dir, 'tree.nwk')
      expect_identical(is.null(x$tree), !file.exists(nwk), info = info)
      if (file.exists(nwk)) {
        tr <- read_tree(nwk, underscores = TRUE)
        expect_preorder(x$tree, info)
        expect_identical(sort(x$tree$tip.label), sort(tr$tip.label), info = info)
        expect_identical(x$tree$Nnode, tr$Nnode, info = info)
        expect_equal(sum(x$tree$edge.length), sum(tr$edge.length), info = info)
        i <- seq_len(min(20L, nrow(m)))
        for (f in list(faith, unweighted_unifrac, weighted_unifrac))
          expect_equal(suppressWarnings(no_mieco(f(x$counts[i, ], x$tree))),
                       suppressWarnings(no_mieco(f(m[i, ], tr))), tolerance = 1e-12, info = info)
      }
    }
  }
}

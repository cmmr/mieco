# read_moxi(): the same objects as the moxi package reads
# (data-raw/expected/read_moxi.r). What mieco's functions take from one
# (moxi_part()): of the example file, against the datasets it was made from
# (data-raw/example_moxi.r); of a file with the format's other possibilities,
# whose contents are written out here; and, in a checkout of
# github.com/cmmr/moxi next to mieco's, of moxi's real datasets, against their
# plain-text dump. Then the functions with an object, against the same with
# its counts, metadata and tree; and damaged files.

ex_counts <- mieco::ex_counts
ex_tree   <- mieco::ex_tree

example <- system.file('extdata', 'example.moxi', package = 'mieco')
edge    <- file.path('..', 'expected', 'read_moxi.moxi')
types   <- file.path('..', 'expected', 'read_moxi_types.moxi')
keys    <- file.path('..', 'expected', 'read_moxi_keys.moxi')
PARTS   <- c('version', 'sha256', 'attributes', 'axes', 'matrices', 'trees', 'hierarchies', 'history', 'history_info')

has_matrix <- requireNamespace('Matrix', quietly = TRUE)

# The object as the moxi package returns it: read_moxi() adds the class "mieco".
as_moxi <- function (x) structure(x, class = 'moxi')

# What mieco takes from an object, with the samples in rows.
parts <- function (x) {
  m <- moxi_part(x, 'counts')
  if (moxi_part(x, 'margin') == 2L) m <- if (isS4(m)) Matrix::t(m) else t(m)
  list(counts = m, data = sample_data(x), taxonomy = moxi_part(x, 'taxonomy'), tree = moxi_part(x, 'tree'))
}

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



# The same objects as moxi::moxi_read() returns. ====

ref <- readRDS(file.path('..', 'expected', 'read_moxi.rds'))
# (Its lines are drawn with the characters of ASCII, as in a locale that has no others, or not.)
ascii <- function (x) {
  drawn <- c('\u251c\u2500\u2500 ', '\u2514\u2500\u2500 ', '\u2502   ', ' \u00d7 ')
  for (k in 1:4) x <- gsub(drawn[[k]], c('|-- ', '`-- ', '|   ', ' x ')[[k]], x, fixed = TRUE)
  x
}
for (f in c('example', 'edge', 'types', 'keys')) {
  path <- c(example = example, edge = edge, types = types, keys = keys)[[f]]
  x    <- read_moxi(path)
  expect_identical(class(x), c('moxi', 'mieco'), info = f)
  expect_identical(as_moxi(x), ref[[f]]$object, info = f)
  expect_identical(read_moxi(path, verify = FALSE), x, info = f)
  if (has_matrix) {
    # (But for a matrix that is stored without its missing cells, which moxi_read()
    # gives as a sparse one with a mark, and read_moxi() as an ordinary one.)
    want <- ref[[f]]$sparse
    for (m in names(want$matrices)) if (identical(want$matrices[[m]]$implicit, 'missing')) {
      expect_identical(attr(want$matrices[[m]]$values, 'moxi_implicit'), 'missing')
      want$matrices[[m]] <- ref[[f]]$object$matrices[[m]]
    }
    expect_identical(as_moxi(read_moxi(path, sparse = TRUE)), want, info = f)
  }
  # Printed by print.mieco() as the moxi package prints it.
  lines <- moxi_lines(x, width = 80)
  expect_identical(ascii(lines), ascii(ref[[f]]$lines), info = f)
  expect_identical(ascii(moxi_lines(x, width = 30)), ascii(ref[[f]]$narrow), info = f)
  expect_identical(any(lines != ascii(lines)), isTRUE(l10n_info()[['UTF-8']]), info = f)
  expect_identical(utils::capture.output(print(x, width = 80)), utils::capture.output(cat(lines, sep = '\n')), info = f)
  expect_identical(utils::capture.output(print(as_moxi(x)))[[1]], '$version', info = f)   # no print.moxi() here
}
expect_identical(class(ref$types$sparse$matrices$counts$values)[[1]], 'dgCMatrix')
expect_identical(class(ref$types$sparse$matrices$present$values)[[1]], 'lgCMatrix')
# Integers are integers, but for those that R has no room for.
marked <- Filter(function (v) !is.null(attr(v, 'moxi_type')), ref$types$object$axes$samples$fields)
expect_identical(names(marked), c('u32_1', 'i64', 'u64', 'l_u64'))
expect_identical(unique(lapply(marked, attr, 'moxi_type')), list('integer'))
expect_identical(lapply(ref$types$object$matrices, `[[`, 'type'), list(counts = NULL, present = NULL, float = NULL, large = 'integer', few = NULL))
expect_identical(lapply(ref$types$sparse$matrices, `[[`, 'type'), list(counts = 'integer', present = NULL, float = NULL, large = 'integer', few = 'integer'))

# A user's attributes have the names that the user gave them, on whatever they are of.
x <- read_moxi(keys)
expect_identical(x$attributes[['Sampling Site']], 'Room 12')
expect_identical(x$attributes[['pH (water)']], 6.5)
expect_identical(x$attributes[['a/b=[c]\\']], 1:3)
expect_identical(x$attributes[[' ']], I('one'))
expect_true(intToUtf8(c(0x6E29, 0x5EA6)) %in% names(x$attributes))
expect_identical(x$axes$samples$attributes, list('Collected By' = 'A. B.'))
expect_identical(x$axes$samples$field_info[['Body Site']]$attributes, list('Term List' = c('gut', 'skin')))
expect_identical(x$axes$features$attributes, list(Primers = 'V4'))
expect_identical(x$matrices[[1L]]$attributes[['Run By']], 'C. D.')
expect_identical(x$hierarchies[[1L]]$attributes, list('Made With' = 'by eye'))
expect_identical(x$trees[[1L]]$attributes, list('Drawn By' = 'E. F.'))

# One whose name only begins as, or is but for its case, that of one of the format's own is
# not taken for it, as for the default matrix: without one, that is the first.
x <- y <- read_moxi(edge)
y$attributes[c('default_x', 'Default')] <- list('whole', 'whole')
for (z in list(x, y)) expect_identical(moxi_part(z, 'counts'), moxi_part(read_moxi(edge, matrix = 'part'), 'counts'))
expect_false(any(grepl(', default', utils::capture.output(print(y)))))
y$attributes$default <- 'missing'
expect_identical(moxi_part(y, 'counts'), moxi_part(read_moxi(edge, matrix = 'missing'), 'counts'))

# `matrix` sets the default, and nothing else.
x <- read_moxi(edge, matrix = 'part')
expect_identical(x$attributes$default, 'part')
x$attributes$default <- NULL
expect_identical(as_moxi(x), ref$edge$object)
expect_identical(read_moxi(types, 'present')$attributes$default, 'present')



# The example file. ====

x <- read_moxi(example)
expect_identical(class(x), c('moxi', 'mieco'))
expect_identical(names(x), PARTS)
expect_identical(x$version, '0.3')
expect_identical(x$attributes$title, 'Genera on four human body sites')
expect_identical(x$attributes$file_written, as.POSIXct('2026-12-22', tz = 'UTC'))
expect_identical(x$matrices[['16s']]$attributes, list(normalization = 'none', value_type = 'count'))
expect_true(grepl('^[0-9a-f]{64}$', x$sha256))

p <- parts(x)
expect_identical(typeof(p$counts), 'integer')
expect_identical(p$counts + 0, ex_counts)
expect_identical(p$data, data.frame(
  row.names = rownames(ex_counts),
  habitat   = factor(c('oral', 'oral', 'nasal', 'gut'), levels = c('oral', 'nasal', 'gut')),
  age       = c(34L, 41L, 29L, 38L),
  collected = as.Date(c('2024-03-04', '2024-03-04', '2024-03-05', NA)) ))
expect_identical(dimnames(p$taxonomy), list(colnames(ex_counts), c('Phylum', 'Class', 'Order', 'Family')))
expect_identical(p$taxonomy[['Haemophilus', 'Family']], 'Pasteurellaceae')

# The tree: `ex_tree`, its clades in another order.
expect_preorder(p$tree)
expect_identical(names(p$tree), c('edge', 'Nnode', 'tip.label', 'edge.length'))
expect_identical(tip_paths(p$tree), tip_paths(ex_tree))



# Everything else a file can hold. ====

rd  <- function (...) read_moxi(edge, ...)
of  <- function (...) parts(rd(...))
ids <- list(paste0('s', 1:4), paste0('asv', 1:5))

# Some of the samples and features, in the matrix's own order.
p <- of('part')
expect_identical(p$counts, matrix(
  c(3L, 0L, 1L,  0L, 7L, 0L,  2L, 0L, 0L,  0L, 0L, 9L), nrow = 3,
  dimnames = list(c('s4', 's1', 's3'), c('asv4', 'asv1', 'asv5', 'asv2')) ))
expect_identical(rownames(p$data), rownames(p$counts))
expect_identical(rownames(p$taxonomy), colnames(p$counts))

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
expect_identical(of('present')$data, of('missing')$data)
expect_identical(names(of('missing')$data), names(p$data)[1:7])
# (Two names that differ in letter case alone are one name, in a file.)
y <- rd('part')
names(y$matrices$part$row_fields)[1L] <- 'SITE'
expect_identical(names(sample_data(y)), sub('part.site', 'part.SITE', names(p$data), fixed = TRUE))
# No trace of how a column was stored.
d <- sample_data(read_moxi(types))
expect_identical(names(d), c(names(ref$types$object$axes$samples$fields), 'run'))
expect_identical(names(Filter(function (v) !is.null(attr(v, 'moxi_type', exact = TRUE)), d)), character(0))
expect_identical(d$f32[1:3], ref$types$object$axes$samples$fields$f32[1:3])
expect_identical(d$ref[1:3], c('s300', 's001', NA))
expect_identical(d$l_ref[1:3], list(c('s001', 's002'), 's003', NULL))

expect_identical(p$taxonomy, matrix(
  c('P2', 'P1', NA, 'P1',  'G2', 'G1', NA, NA), ncol = 2,
  dimnames = list(colnames(p$counts), c('Phylum', 'Genus')) ))

# The tree named "phylogeny", without asv2: support values as labels, a
# missing length as 0, and the root's length.
tr <- p$tree
expect_preorder(tr)
expect_identical(sort(tr$tip.label), c('asv1', 'asv3', 'asv4', 'asv5'))
expect_identical(tr$node.label, c('0.5', '0.9'))
expect_identical(tr$root.edge, 3)
same <- read_tree('((asv1:2,asv4:1)0.9:0.25,asv3,asv5:0.5)0.5:3;')
expect_identical(tr[names(same)], unclass(same)[names(same)])
expect_error(faith(rd('part')), class = 'mieco_input_error')   # asv2 has no tip

# A matrix that was changed: names are matched to the metadata.
y <- rd('part')
y$matrices$part$values <- y$matrices$part$values[c('s3', 's4'), c('asv5', 'asv4', 'asv1')]
q <- parts(y)
expect_identical(q$data, p$data[c('s3', 's4'), ])
expect_identical(q$taxonomy, p$taxonomy[c('asv5', 'asv4', 'asv1'), ])
expect_equal(suppressWarnings(no_mieco(faith(y))), suppressWarnings(no_mieco(faith(q$counts, tree = same))))   # (an unrooted tree)
rownames(y$matrices$part$values)[[1]] <- 's9'
expect_error(sample_data(y), "no metadata for 's9'", class = 'mieco_input_error')

# Missing cells are NA, in both forms; logicals are 0 and 1.
full <- matrix(0L, 4, 5, dimnames = ids)
full[cbind(c(1, 2, 3, 4, 2), c(1, 3, 5, 2, 4))] <- c(4L, 1L, NA, 2L, 70000L)
expect_identical(of('missing')$counts, full)
expect_identical(of('whole')$counts, full + 0)
expect_identical(of('fraction')$counts, full / 8)
expect_identical(of('present')$counts, matrix(as.integer(!is.na(full) & full > 0), 4, dimnames = ids))
if (has_matrix) {
  s <- parts(read_moxi(types, 'present', sparse = TRUE))$counts
  expect_inherits(s, 'dgCMatrix')
  expect_identical(as.matrix(s), parts(read_moxi(types, 'present'))$counts + 0)
  expect_equal(as.vector(observed(read_moxi(types, 'present', sparse = TRUE)))[c(1, 50, 300)], c(1, 1, 1))
  expect_identical(no_mieco(count_rollup(read_moxi(types, 'present', sparse = TRUE), 'Genus'))[c(1, 50), 'A'], c(s001 = 1, s050 = 0))
}

# A matrix that is mostly missing, which the file stores without its missing cells:
# every function has NA there, and the zero that is known is one, whichever way it is
# read, and of the moxi package's own object, sparse with a mark.
few <- read_moxi(types, 'few')
p   <- parts(few)$counts
expect_identical(sum(!is.na(p)), 3L)
expect_identical(p[cbind(c('s002', 's050', 's299'), c('t5', 't3', 't2'))], c(1L, 0L, 7L))
expect_true(all(is.na(suppressWarnings(shannon(few)))))
expect_identical(no_mieco(suppressWarnings(observed(few))), no_mieco(suppressWarnings(observed(p))))
if (has_matrix) {
  expect_identical(parts(read_moxi(types, 'few', sparse = TRUE))$counts, p)
  own <- ref$types$sparse
  own$attributes$default <- 'few'
  expect_identical(parts(own)$counts, p + 0)
  expect_identical(no_mieco(suppressWarnings(observed(own$matrices$few$values))), no_mieco(suppressWarnings(observed(p))))
}

# Features in rows: turned around.
gx <- rd('genes')
# Of several trees and classifications, none of the usual name: the first, which is said.
expect_warning(moxi_part(gx, 'tree'), '2 trees and none is named "phylogeny", so the first was used: \'one\', not \'two\'.', fixed = TRUE)
expect_warning(moxi_part(gx, 'taxonomy'), '2 classifications and none is named "taxonomy", so the first was used: \'pathway\', not \'role\'.', fixed = TRUE)
g <- suppressWarnings(parts(gx))
expect_identical(g$counts, matrix(
  c(1L, 0L, 7L,  0L, 0L, 0L,  2L, 5L, 0L), nrow = 3,
  dimnames = list(c('s3', 's1', 's2'), c('g1', 'g2', 'g3')) ))
expect_identical(rownames(g$data), rownames(g$counts))
expect_identical(g$data$lane, c('l1', 'l2', 'l1'))
expect_identical(g$taxonomy, matrix(c('x', 'y', NA), 3L, dimnames = list(c('g1', 'g2', 'g3'), 'a')))
expect_identical(sort(g$tree$tip.label), c('g1', 'g3'))
# The one with the usual name, in any letter case, wherever it is; and the only one, whatever its name.
y <- rd('genes')
names(y$trees)[match('two', names(y$trees))] <- 'Phylogeny'
y$trees$Phylogeny$parent <- rep(NA_integer_, length(y$trees$Phylogeny$parent))
y$trees$Phylogeny$parent[c(1L, 2L)] <- length(y$trees$Phylogeny$parent)
names(y$hierarchies)[match('role', names(y$hierarchies))] <- 'TAXONOMY'
expect_silent(g <- parts(y))
expect_identical(sort(g$tree$tip.label), c('g1', 'g2'))
expect_identical(colnames(g$taxonomy), 'b')
y$trees$Phylogeny <- y$hierarchies$TAXONOMY <- NULL
expect_silent(g <- parts(y))
expect_identical(sort(g$tree$tip.label), c('g1', 'g3'))
expect_identical(colnames(g$taxonomy), 'a')

# Samples by something other than features.
o <- of('pcoa')
expect_identical(o$counts[, 'PC1'], c(s1 = -1, s2 = 0.5, s3 = 0.25, s4 = 0.25))
expect_true(is.null(o$taxonomy) && is.null(o$tree))



# mieco's functions take the object: the same results as of its counts,
# metadata, taxonomy and tree. ====

arg_of <- function (expr) tryCatch({ expr; 'none' }, mieco_input_error = function (e) e$arg)

p <- parts(x)
expect_identical(no_mieco(bray(x)), no_mieco(bray(ex_counts)))
expect_identical(no_mieco(shannon(x)), no_mieco(shannon(ex_counts)))
expect_equal(no_mieco(faith(x)), no_mieco(faith(ex_counts, tree = ex_tree)))
y <- ex_tree
y$edge.length <- y$edge.length * 2
expect_equal(no_mieco(faith(x, tree = y)), no_mieco(faith(ex_counts, tree = y)))   # a `tree` given is used

# An object where a tree is wanted: the tree of its features. mieco registers
# no print method for "moxi": print.mieco() prints read_moxi()'s result.
xt <- moxi_part(x, 'tree')
expect_identical(moxi_tree(x), xt)
expect_identical(moxi_tree(ex_tree), ex_tree)
expect_equal(no_mieco(faith(ex_counts, tree = x)), no_mieco(faith(ex_counts, tree = ex_tree)))
expect_equal(no_mieco(unweighted_unifrac(ex_counts, tree = x)), no_mieco(unweighted_unifrac(ex_counts, tree = ex_tree)))
expect_equal(no_mieco(alpha_div(ex_counts, 'faith', tree = x)), no_mieco(alpha_div(ex_counts, 'faith', tree = ex_tree)))
expect_equal(no_mieco(philr(ex_counts, tree = x)), no_mieco(philr(ex_counts, tree = xt)))
expect_equal(no_mieco(dpcoa(ex_counts, tree = x)), no_mieco(dpcoa(ex_counts, tree = xt)))
expect_equal(no_mieco(mpd(ex_counts, tree = x)), no_mieco(mpd(ex_counts, tree = xt)))
expect_identical(root_midpoint(x), root_midpoint(xt))
expect_identical(prune_tree(x, colnames(ex_counts)[1:4]), prune_tree(xt, colnames(ex_counts)[1:4]))
expect_identical(mieco_resolve('faith', list(counts = ex_counts, tree = x)), mieco_resolve('faith', list(counts = ex_counts, tree = xt)))
expect_silent({ grDevices::pdf(NULL); plot_tree(x); grDevices::dev.off() })
no_tree <- x; no_tree$trees <- list()
expect_error(faith(ex_counts, tree = no_tree), 'has no tree of its features', class = 'mieco_input_error')
expect_error(root_midpoint(no_tree), 'has no tree of its features', class = 'mieco_input_error')
expect_null(utils::getS3method('print', 'moxi', optional = TRUE, envir = asNamespace('mieco')))
expect_equal(no_mieco(faith(as_moxi(x))), no_mieco(faith(x)))   # the moxi package's object
expect_equal(no_mieco(alpha_div(x, 'faith')), no_mieco(alpha_div(ex_counts, 'faith', tree = ex_tree)))
expect_equal(no_mieco(unweighted_unifrac(x)), no_mieco(unweighted_unifrac(ex_counts, tree = ex_tree)))
expect_equal(no_mieco(weighted_unifrac(x)), no_mieco(weighted_unifrac(ex_counts, tree = ex_tree)))
if (has_matrix) {
  s <- x
  s$matrices[['16s']]$values <- Matrix::Matrix(p$counts + 0, sparse = TRUE)
  expect_equal(no_mieco(bray(s)), no_mieco(bray(ex_counts)))
  expect_equal(no_mieco(faith(s)), no_mieco(faith(ex_counts, tree = ex_tree)))
}

# Its taxonomy, for a rank and for `taxonomy = TRUE`.
expect_identical(no_mieco(count_rollup(x, 'phylum')), no_mieco(count_rollup(p$counts, p$taxonomy[, 'Phylum'])))
expect_error(count_rollup(x, 'Genus'), 'must name a rank', class = 'mieco_input_error')
expect_identical(taxonomy_table(TRUE, colnames(ex_counts), x), p$taxonomy)
expect_error(taxonomy_table(TRUE, NULL, rd('pcoa')), 'needs a taxonomy table', class = 'mieco_input_error')
expect_error(count_rollup(rd('pcoa'), 'Phylum'), 'holds no taxonomy', class = 'mieco_input_error')

# Twelve samples of eight taxa, stored either way.
set.seed(1)
cts  <- matrix(
  stats::rpois(12 * 8, 20) * rep(1:8, each = 12), 12, 8,
  dimnames = list(paste0('S', 1:12), paste0('F', 1:8)) )
meta <- data.frame(
  row.names = rownames(cts), site = rep(c('a', 'b', 'c'), 4),
  ph = c(5.1, 6.3, 5.8, 7.0, 6.1, 5.5, 6.8, 7.2, 5.3, 6.0, 6.6, 5.9), stringsAsFactors = FALSE )
tax  <- data.frame(
  row.names = colnames(cts), Phylum = rep(c('P1', 'P2'), each = 4), Genus = rep(c('G1', 'G2', 'G3', 'G4'), each = 2),
  stringsAsFactors = FALSE )
o    <- 12:1
grDevices::pdf(NULL)
for (flip in c(FALSE, TRUE)) {
  m12  <- moxi_object(if (flip) t(cts) else cts, meta[o, ], tax[8:1, ], flip = flip)
  same <- function (a, b) expect_equal(no_mieco(a), no_mieco(b), info = flip)
  same(bray(m12), bray(cts))
  same(shannon(m12), shannon(cts))
  # A table comes back with the samples in rows, however the object has them.
  same(as.matrix(normalize(m12, 'percent')), as.matrix(normalize(cts, 'percent')))
  same(count_rollup(m12, 'Genus'), count_rollup(cts, tax$Genus))
  same(lefse(m12, meta$site, taxonomy = TRUE), lefse(cts, meta$site, taxonomy = tax))
  # `data` from the object: named as `data`, or because a formula, or
  # another argument, names a column of its metadata.
  dm <- bray(cts)
  same(permanova(dm, ~ site + ph, m12, permutations = 99, seed = 1), permanova(dm, ~ site + ph, meta, permutations = 99, seed = 1))
  same(da_lm(m12, formula = ~ site + ph), da_lm(cts, formula = ~ site + ph, data = meta))
  a <- da_wilcoxon(m12, 'site', contrast = c('a', 'b'))
  same(a, da_wilcoxon(cts, 'site', meta, contrast = c('a', 'b')))
  expect_false('data' %in% c(names(attr(a, '.mieco')$history[[1]]$args), attr(a, '.mieco')$history[[1]]$omitted))
  # A column that its metadata hasn't: that is what is said, not that `data`
  # is missing.
  no_col <- '`groups` must be the name of a column of `data`, but \'zzz\' is not one.'
  expect_error(da_wilcoxon(m12, groups = 'zzz'), no_col, fixed = TRUE, class = 'mieco_input_error')
  expect_error(da_wilcoxon(m12, 'site', split = 'zzz'), sub('groups', 'split', no_col), fixed = TRUE)
  expect_error(da_lm(m12, '~ zzz'), 'Not found in `data`: \'zzz\'', fixed = TRUE)
  expect_error(da_lm(m12, ~ zzz),   'Not found in `data`: \'zzz\'', fixed = TRUE)
  expect_error(da_lm(m12, ~ site + zzz), 'Not found in `data`: \'zzz\'', fixed = TRUE)
  # Values need no `data`, and still have none.
  arm <- meta$site
  same(da_wilcoxon(m12, groups = arm, contrast = c('a', 'b')), da_wilcoxon(cts, groups = arm, contrast = c('a', 'b')))
  ord <- pcoa(dm)
  expect_identical(plot_scatter(ord, groups = 'site', data = m12), ord)
  expect_equal(plot_composition(m12, groups = 'site', feature_groups = 'Phylum'),
               plot_composition(cts, groups = 'site', data = meta, feature_groups = tax$Phylum))
  expect_equal(plot_abundance(m12, groups = 'site', feature_groups = 'Phylum', annotations = 'site'),
               plot_abundance(cts, groups = 'site', data = meta, feature_groups = tax$Phylum, annotations = 'site'))
  expect_equal(plot_heatmap(m12), plot_heatmap(cts))
  md <- mieco_data(m12)
  expect_identical(md$ranks, names(tax))
  expect_identical(md[names(md) != 'ranks'], mieco_data(cts, meta), info = flip)
}
grDevices::dev.off()

# The history of a table that mieco made, put into an object.
rr <- suppressMessages(rarefy(cts, depth = 200))
y  <- moxi_object(rr, meta)
expect_equal(no_mieco(bray(y)), no_mieco(bray(rr)))
expect_identical(vapply(attr(bray(y), '.mieco')$history, function (h) h$fn, ''), c('rarefy', 'bray'))

# A list of objects as blocks; one object isn't a list of them.
expect_equal(no_mieco(diablo(list(a = moxi_object(cts), b = moxi_object(sqrt(cts))), 'site', meta, n_features = 2)),
             no_mieco(diablo(list(a = cts, b = sqrt(cts)), 'site', meta, n_features = 2)))
expect_error(diablo(y, 'site', meta), 'must be a list of tables', class = 'mieco_input_error')

# Which matrix: the first, wherever the object is given, when it names none. (Here it has some of the
# features, and a tree that lacks one of them.)
part <- rd('part')
expect_null(rd()$attributes$default)
for (f in list(function (x) bray(x), function (x) shannon(x), function (x) count_rollup(x, 'Phylum'), function (x) mieco_data(x),
               function (x) normalize(x, 'percent')))
  expect_identical(suppressWarnings(f(rd())), suppressWarnings(f(part)))
expect_identical(sample_data(rd()), sample_data(part))
expect_identical(rownames(sample_data(rd())), c('s4', 's1', 's3'))
expect_identical(arg_of(bray(rd('distance'))), 'counts')
expect_identical(arg_of(permanova(dm, ~ site, rd('distance'))), 'data')
y <- x
y$attributes$default <- 'gone'
expect_error(bray(y), 'default matrix, "gone", is not in it. It has: "16s"', class = 'mieco_input_error')
y$attributes$default <- NULL
y$matrices <- list()
expect_error(bray(y), 'without matrices', class = 'mieco_input_error')

# Samples by samples.
expect_error(bray(rd('distance')), 'the matrix "distance" is a table of "samples" by "samples"', class = 'mieco_input_error')
expect_error(sample_data(rd('distance')), '`data`: the matrix "distance"', class = 'mieco_input_error')
y <- x
y$axes <- c(list(first = y$axes$samples), y$axes)   # (The samples are those of the first axis.)
expect_error(bray(y), 'must have the samples on one side', class = 'mieco_input_error')



# Objects changed by hand, as those that moxi_new() makes can be. ====

# A matrix without names on one side or both has the axis's entries, in order.
p <- parts(x)
for (gone in list(1L, 2L, 1:2)) for (form in c('matrix', if (has_matrix) 'dgCMatrix')) {
  y <- x
  v <- p$counts + 0
  if (form == 'dgCMatrix') { v <- Matrix::Matrix(v, sparse = TRUE); v@Dimnames[gone] <- list(NULL) }
  else dimnames(v) <- if (length(gone) == 1L) replace(dimnames(v), gone, list(NULL))
  y$matrices[['16s']]$values <- v
  q <- parts(y)
  # Doubles, where the file has integers.
  expect_identical(utils::capture.output(print(y)), sub('<integer', '<float64', utils::capture.output(print(x)), fixed = TRUE), info = gone)
  q$counts <- as.matrix(q$counts)
  expect_identical(q, utils::modifyList(p, list(counts = p$counts + 0)), info = paste(form, toString(gone)))
}

# Metadata without row names are in the order of the samples; without any
# metadata, there is no `data`.
y <- x
row.names(y$axes$samples$fields) <- NULL
q <- parts(y)
expect_identical(q[c('data', 'taxonomy')], p[c('data', 'taxonomy')])
y$axes$samples$fields <- y$axes$samples$fields[1:3, ]
expect_error(sample_data(y), 'the moxi object has no metadata for \'Saliva\'', class = 'mieco_input_error')
expect_null(moxi_part(moxi_object(ex_counts), 'data'))

# A classification with a rank that no column holds.
y <- x
y$axes[[y$matrices[[1]]$col_axis]]$fields$Order <- NULL
expect_error(count_rollup(y, 'Phylum'), 'the features have no field for the rank \'Order\'', class = 'mieco_input_error')



# Errors. ====

expect_error(rd('nope'), 'no matrix "nope". It has: "part", "missing"', class = 'mieco_input_error')
expect_identical(arg_of(rd('nope')), 'matrix')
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

moxi_repo <- Sys.getenv('MIECO_MOXI_REPO', unset = file.path('..', '..', '..', '..', 'moxi'))
testdata  <- file.path(moxi_repo, 'testdata')
if (dir.exists(file.path(testdata, 'moxi')) && dir.exists(file.path(testdata, 'source'))) {

  n_sparse <- 0L
  for (path in list.files(file.path(testdata, 'moxi'), pattern = '[.]moxi$', full.names = TRUE)) {

    study <- sub('[.]moxi$', '', basename(path))
    from  <- file.path(testdata, 'source', study)
    meta  <- dump_table(file.path(from, 'samples.tsv'))
    rownames(meta) <- meta[, '.sample']

    for (name in list.dirs(from, full.names = FALSE, recursive = FALSE)) {

      info <- paste0(study, '/', name)
      dir  <- file.path(from, name)
      obj  <- read_moxi(path, name)
      x    <- parts(obj)

      # Counts.
      samples  <- readLines(file.path(dir, 'samples.txt'), encoding = 'UTF-8')
      features <- dump_table(file.path(dir, 'features.tsv'))
      ijv      <- as.matrix(utils::read.delim(file.path(dir, 'counts.tsv')))
      m        <- matrix(0, length(samples), nrow(features), dimnames = list(samples, features[, '.feature']))
      m[ijv[, 1:2] + 1] <- ijv[, 3]
      expect_true(identical(x$counts + 0, m), info = info)
      s <- if (has_matrix) read_moxi(path, sparse = TRUE, verify = FALSE)$matrices[[name]]$values
      if (isS4(s)) {   # not where the file has the matrix as dense
        n_sparse <- n_sparse + 1L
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
        expect_true(identical(obj$axes[[obj$matrices[[name]]$col_axis]]$fields$sequence, unname(features[, '.sequence'])), info = info)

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
  if (has_matrix) expect_true(n_sparse > 0L)
}

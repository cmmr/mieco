
# list_norms() and match_norm(): the registry of `norm` choices.

df <- list_norms()
expect_identical(names(df), c('id', 'name', 'kind', 'pseudocount', 'dense', 'negative', METHOD_INFO_COLS))
expect_identical(sort(df$id), sort(mieco:::NORM_NAMES))
expect_false(anyDuplicated(df$id) > 0)
expect_identical(list_norms('id', kind = 'size_factor'), names(mieco:::SF_NORM_LABELS))
expect_identical(list_norms('id', kind = 'log_ratio'), c('clr', 'rclr', 'log'))
expect_identical(names(list_norms('list')), df$id)
expect_identical(rownames(list_norms(nm = 'id')), df$id)
expect_identical(list_norms('name', nm = 'id')[['clr']], 'Centered Log Ratio')
expect_error(list_norms(kind = 'nope'), '`kind` must be')

# Every id but 'none' is one normalize() takes.
set.seed(3)
x <- matrix(rpois(6 * 12, 20) + 2, 6, 12, dimnames = list(paste0('s', 1:6), paste0('f', 1:12)))
for (id in setdiff(df$id, 'none'))
  expect_true(is.numeric(as.matrix(suppressWarnings(normalize(x, id, cpus = 1)))), info = id)

expect_identical(match_norm('clr'), list(id = 'clr', name = 'Centered Log Ratio', kind = 'log_ratio', pseudocount = TRUE, dense = TRUE))
expect_identical(match_norm('TSS')$id, 'percent')
expect_identical(match_norm('Relative Abundance')$id, 'percent')
expect_identical(match_norm('hell')$id, 'hellinger')
expect_identical(match_norm('poscounts')$id, 'rle_poscounts')
expect_error(match_norm('r'), 'matches multiple options')
expect_error(match_norm('zzz'), 'does not match any option')
expect_error(match_norm(1), 'character vector')
expect_error(match_norm(c('a', 'b')), 'length 1')
expect_error(match_norm(NA_character_), 'must not be NA')
expect_error(match_norm('123'), 'alphabetic')



# The record of normalizations, and its gate (?mieco_norm). ====

rec  <- function (m) attr(m, '.mieco', exact = TRUE)$norm
gate <- function (expr) expect_error(expr, class = 'mieco_norm_error')

set.seed(4)
cnt <- matrix(rpois(8 * 10, 30), 8, 10, dimnames = list(paste0('s', 1:8), paste0('f', 1:10)))
cnt[1, 2] <- 0

# normalize(): its id, after what the table recorded; nothing for 'none'.
for (id in setdiff(df$id, 'none')) {
  r <- suppressWarnings(normalize(cnt, id, cpus = 1))
  expect_identical(rec(r), id, info = id)
  expect_identical(class(r), c('mieco', 'matrix', 'array'), info = id)
  expect_identical(attr(r, '.mieco')$kind, 'table', info = id)
  expect_identical(attr(r, '.mieco')$fn, 'normalize', info = id)
  expect_identical(dimnames(r), dimnames(cnt), info = id)
}
r <- normalize(cnt, 'none', cpus = 1)
expect_null(rec(r))
expect_identical(attr(r, '.mieco')$fn, 'normalize')
expect_identical(attr(r, '.mieco')$history[[1]]$args$norm, 'none')

# A base matrix prints as a plain matrix.
out <- utils::capture.output(normalize(cnt, 'percent', cpus = 1))
expect_false(any(grepl('mieco', out)))
expect_identical(out, utils::capture.output(print(cnt / rowSums(cnt))))

# rarefy(), each of `times` too.
r <- rarefy(cnt, depth = 100, cpus = 1)
expect_identical(rec(r), 'rarefy')
expect_identical(attr(r, '.mieco')$history[[1]]$args$depth, 100)
expect_identical(lapply(rarefy(cnt, depth = 100, times = 2, cpus = 1), rec), list('rarefy', 'rarefy'))

# A chain: the record reaches the distances and the ordination.
p <- normalize(r, 'percent', cpus = 1)
expect_identical(rec(p), c('rarefy', 'percent'))
d <- bray(p, cpus = 1)
o <- pcoa(d, cpus = 1)
expect_identical(attr(d, '.mieco')$norm, c('rarefy', 'percent'))
expect_identical(attr(o, '.mieco')$norm, c('rarefy', 'percent'))
expect_identical(
  vapply(attr(o, '.mieco')$history, `[[`, '', 'fn'),
  c('rarefy', 'normalize', 'bray', 'pcoa') )

# Zero replacement (proportions), QMP, log-ratio transforms.
z <- replace_zeros(cnt, 'mult')
expect_identical(rec(z), 'zeros')
expect_identical(attr(z, '.mieco')$fn, 'replace_zeros_mult')
expect_identical(rec(replace_zeros_czm(r)), c('rarefy', 'zeros'))
load <- stats::setNames(seq(1e9, 8e9, length.out = 8), rownames(cnt))
expect_identical(rec(qmp_scale(cnt, load, cpus = 1)), 'qmp')
expect_identical(rec(qmp_rarefy(cnt, load, cpus = 1)), c('rarefy', 'qmp'))
expect_identical(rec(alr(z, 1, cpus = 1)), c('zeros', 'alr'))
expect_identical(rec(ilr(z, cpus = 1)), c('zeros', 'ilr'))
expect_identical(rec(philr(mieco::ex_counts, mieco::ex_tree, pseudocount = 1, cpus = 1)), 'philr')
expect_identical(dimnames(alr(z, 1, cpus = 1))[[1]], rownames(cnt))

# Refused: rarefying or size factors after rescaling.
gate(rarefy(p, cpus = 1))
gate(rarefy(z, cpus = 1))
gate(normalize(p, 'css', cpus = 1))
gate(normalize(normalize(cnt, 'tmm', cpus = 1), 'rle', cpus = 1))
gate(qmp_rarefy(p, load, cpus = 1))
# ... anything but chord and binary after hellinger; but binary after
# chisq and binary; and anything after logs.
h <- normalize(cnt, 'hellinger', cpus = 1)
gate(normalize(h, 'hellinger', cpus = 1))
gate(normalize(h, 'percent', cpus = 1))
gate(bray(h, norm = 'percent', cpus = 1))
gate(replace_zeros(h, 'mult'))
gate(normalize(normalize(cnt, 'chisq', cpus = 1), 'percent', cpus = 1))
gate(normalize(normalize(cnt, 'binary', cpus = 1), 'hellinger', cpus = 1))
clr <- normalize(cnt, 'clr', pseudocount = 1, cpus = 1)
for (id in c('clr', 'rclr', 'log', 'percent', 'chord', 'binary'))
  gate(normalize(clr, id, cpus = 1))
gate(rarefy(clr, cpus = 1))
gate(alr(clr, 1, cpus = 1))
gate(ilr(alr(z, 1, cpus = 1), cpus = 1))
gate(replace_zeros(clr, 'mult'))
gate(qmp_scale(clr, load, cpus = 1))
gate(log_ratio(clr, 1, 2))
gate(balance(clr, 1, 2))
gate(variation_array(clr, cpus = 1))
gate(combat(clr, rep(1:2, 4), norm = 'clr', cpus = 1))
gate(decontam_not(h, rep(c(TRUE, FALSE), 4)))

# The message names what was applied, what was asked, and the ways out.
msg <- tryCatch(bray(clr, norm = 'percent', cpus = 1), error = conditionMessage)
expect_true(grepl("'clr'", msg, fixed = TRUE))
expect_true(grepl("`norm = 'percent'`", msg, fixed = TRUE))
expect_true(grepl("`norm = 'none'`", msg, fixed = TRUE))
expect_true(grepl("attr(counts, '.mieco') <- NULL", msg, fixed = TRUE))
expect_false(grepl("norm = 'none'", tryCatch(normalize(clr, 'percent'), error = conditionMessage), fixed = TRUE))
expect_true(inherits(tryCatch(rarefy(clr), error = identity), 'mieco_input_error'))

# Allowed: repeats that change nothing, and what doesn't distort.
expect_identical(mieco_plain(normalize(p, 'percent', cpus = 1)), mieco_plain(p))
expect_identical(rec(normalize(p, 'percent', cpus = 1)), c('rarefy', 'percent', 'percent'))
ch <- normalize(cnt, 'chord', cpus = 1)
expect_equal(mieco_plain(normalize(ch, 'chord', cpus = 1)), mieco_plain(ch))
expect_equal(mieco_plain(normalize(h, 'chord', cpus = 1)), mieco_plain(h))
expect_identical(rec(normalize(normalize(h, 'chord', cpus = 1), 'binary', cpus = 1)), c('hellinger', 'chord', 'binary'))
b <- normalize(cnt, 'binary', cpus = 1)
expect_identical(mieco_plain(normalize(b, 'binary', cpus = 1)), mieco_plain(b))
expect_identical(rec(normalize(ch, 'hellinger', cpus = 1)), c('chord', 'hellinger'))
expect_equal(mieco_plain(normalize(ch, 'hellinger', cpus = 1)), mieco_plain(h))
expect_identical(rec(normalize(p, 'clr', pseudocount = 1e-3, cpus = 1)), c('rarefy', 'percent', 'clr'))
expect_identical(rec(normalize(normalize(cnt, 'css', cpus = 1), 'percent', cpus = 1)), c('css', 'percent'))
expect_identical(rec(alr(normalize(cnt, 'gmpr', cpus = 1), 1, pseudocount = 1, cpus = 1)), c('gmpr', 'alr'))
expect_identical(rec(qmp_scale(p, load, cpus = 1)), c('rarefy', 'percent', 'qmp'))
expect_identical(rec(rarefy(r, depth = 50, cpus = 1)), c('rarefy', 'rarefy'))
expect_silent(euclidean(clr, cpus = 1))           # norm = 'none'
expect_silent(normalize(clr, 'none', cpus = 1))
expect_identical(rec(normalize(clr, 'none', cpus = 1)), 'clr')
cb <- combat(clr, rep(1:2, 4), cpus = 1)           # batch after anything
expect_identical(rec(cb), c('clr', 'batch'))
gate(normalize(cb, 'percent', cpus = 1))          # still log ratios

# Only a table's record gates, not that of a result made from it.
expect_identical(norm_record(euclidean(clr, cpus = 1)), character(0))
expect_identical(norm_record(clr), 'clr')

# Sparse tables keep their class, and get the record.
if (requireNamespace('Matrix', quietly = TRUE)) {
  sp <- Matrix::Matrix(cnt, sparse = TRUE)
  rs <- rarefy(sp, depth = 100, cpus = 1)
  expect_inherits(rs, 'dgCMatrix')
  expect_true(methods::validObject(rs))
  expect_identical(rec(rs), 'rarefy')
  ps <- normalize(rs, 'percent', cpus = 1)
  expect_inherits(ps, 'dgCMatrix')
  expect_identical(rec(ps), c('rarefy', 'percent'))
  expect_identical(dimnames(ps), dimnames(cnt))
  gate(rarefy(ps, cpus = 1))
  hs <- normalize(sp, 'hellinger', cpus = 1)
  gate(normalize(hs, 'hellinger', cpus = 1))
  expect_identical(rec(normalize(methods::as(sp, 'TsparseMatrix'), 'chord', cpus = 1)), 'chord')
  de <- normalize(Matrix::Matrix(cnt, sparse = FALSE), 'percent', cpus = 1)
  expect_inherits(de, 'dgeMatrix')
  expect_identical(rec(de), 'percent')
  gate(normalize(de, 'css', cpus = 1))
  expect_identical(attr(bray(ps, cpus = 1), '.mieco')$norm, c('rarefy', 'percent'))
}
if (requireNamespace('slam', quietly = TRUE)) {
  st <- normalize(slam::as.simple_triplet_matrix(cnt), 'percent', cpus = 1)
  expect_inherits(st, 'simple_triplet_matrix')
  expect_identical(rec(st), 'percent')
  expect_identical(st$dimnames, dimnames(cnt))
  gate(rarefy(st, cpus = 1))
  expect_identical(rec(qmp_scale(slam::as.simple_triplet_matrix(cnt), load, cpus = 1)), 'qmp')
}

# Names carried forward: the dimnames of the input, for every input type,
# and with features in rows (margin = 2).
inputs <- list(matrix = cnt, data.frame = as.data.frame(cnt))
if (requireNamespace('Matrix', quietly = TRUE)) {
  inputs$dgCMatrix <- methods::as(Matrix::Matrix(cnt, sparse = TRUE), 'CsparseMatrix')
  inputs$dgTMatrix <- methods::as(inputs$dgCMatrix, 'TsparseMatrix')
  inputs$dgeMatrix <- Matrix::Matrix(cnt, sparse = FALSE)
}
if (requireNamespace('slam', quietly = TRUE))
  inputs$slam <- slam::as.simple_triplet_matrix(cnt)
dn <- function (m) if (inherits(m, 'simple_triplet_matrix')) m$dimnames else dimnames(m)
for (nm in names(inputs)) {
  m <- inputs[[nm]]
  expect_identical(dn(normalize(m, 'percent', cpus = 1)), dimnames(cnt), info = nm)
  expect_identical(dn(normalize(m, 'clr', pseudocount = 1, cpus = 1)), dimnames(cnt), info = nm)
  expect_identical(dn(rarefy(m, depth = 100, cpus = 1)), dimnames(cnt), info = nm)
  expect_identical(dn(replace_zeros(m, 'mult')), dimnames(cnt), info = nm)
  expect_identical(dn(qmp_scale(m, load, cpus = 1)), dimnames(cnt), info = nm)
  expect_identical(dimnames(alr(m, 'f1', pseudocount = 1, cpus = 1)), list(rownames(cnt), colnames(cnt)[-1]), info = nm)
  expect_identical(rownames(ilr(m, pseudocount = 1, cpus = 1)), rownames(cnt), info = nm)
  expect_identical(dimnames(combat(m, rep(1:2, 4), cpus = 1)), dimnames(cnt), info = nm)
  expect_identical(rec(normalize(m, 'percent', cpus = 1)), 'percent', info = nm)
}
tc <- t(cnt)
expect_identical(dimnames(normalize(tc, 'percent', margin = 2, cpus = 1)), dimnames(tc))
expect_identical(dimnames(rarefy(tc, depth = 100, margin = 2, cpus = 1)), dimnames(tc))
expect_identical(dimnames(replace_zeros(tc, 'mult', margin = 2)), dimnames(tc))
expect_identical(dimnames(qmp_scale(tc, load, margin = 2, cpus = 1)), dimnames(tc))
expect_identical(dimnames(combat(tc, rep(1:2, 4), margin = 2, cpus = 1)), dimnames(tc))

# `[` gives a plain matrix, without the record: the safe direction.
sub <- clr[1:4, ]
expect_identical(class(sub), class(matrix(0)))  # 'matrix' alone before R 4.0
expect_null(attr(sub, '.mieco'))
expect_silent(normalize(sub, 'percent', cpus = 1))
# So do arithmetic and as.matrix().
pm <- table_plain(clr)
expect_identical(class(pm), class(matrix(0)))
expect_null(attributes(pm)$class)
expect_identical(clr * 2, pm * 2)
expect_identical(exp(clr), exp(pm))
expect_identical(as.matrix(clr), pm)
cb2 <- combat(cnt, rep(1:2, 4), cpus = 1)
expect_identical(names(attributes(as.matrix(cb2))), c('dim', 'dimnames'))
expect_identical(names(attributes(cb2 + 0)), c('dim', 'dimnames'))
expect_identical(names(attributes(as.matrix(variation_array(cnt + 1, cpus = 1)))), c('dim', 'dimnames'))

# Overriding: drop the record.
y <- clr
attr(y, '.mieco') <- NULL
expect_silent(normalize(y, 'percent', cpus = 1))
y <- h
attr(y, '.mieco')$norm <- NULL
expect_identical(norm_record(y), character(0))
expect_silent(normalize(y, 'hellinger', cpus = 1))

# The gate's states.
expect_identical(norm_state(character(0)), 'counts')
expect_identical(norm_state(c('rarefy', 'batch')), 'counts')
expect_identical(norm_state(c('rarefy', 'zeros')), 'scaled')
expect_identical(norm_state(c('hellinger', 'chord')), 'hellinger')
expect_identical(norm_state(c('clr', 'batch')), 'log')
expect_identical(norm_state('mystery'), 'counts')

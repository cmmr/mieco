# The names in the moxi files that mieco writes: those of axes, matrices, trees and classifications
# are one set, and letter case tells no two apart (src/core/moxi_write.c, mi_moxi_own()). That the
# names of a study's own matrix are kept too: python/tests/test_dataset.py, where one can be given.

X    <- mieco::ex_counts
file <- tempfile(fileext = '.moxi')
base <- tempfile(fileext = '.moxi')
# `x` as a result file, beside what the moxi file `from` has. (The library refuses a file whose names clash.)
written <- function (x, from = NULL) {
  cli_result_write(x, NULL, file, if (is.null(from)) list() else list(file = from))
  expect_identical(read_result(file), x)
  read_moxi(file)
}
all_names <- function (x) c(names(x$axes), names(x$matrices), names(x$trees), names(x$hierarchies))
one_set   <- function (x) expect_false(any(duplicated(tolower(all_names(x)))))


# An ordination: the matrix has its name, and the axis of the components that of the matrix with _cols.

ord <- pcoa(bray(X), n_axes = 2)
y   <- written(ord)
expect_identical(names(y$matrices), 'pcoa')
expect_identical(names(y$axes), c('samples', 'pcoa_cols'))
expect_identical(y$matrices$pcoa$col_axis, 'pcoa_cols')
expect_identical(names(y$axes$pcoa_cols$fields), c('eigenvalue', 'variance_explained'))
expect_identical(y$attributes[['mieco:object']], 'pcoa')
# Its loadings are over the features, which the file hasn't got by themselves: an axis of their rows.
y <- written(pca(X, n_axes = 2))
expect_identical(names(y$matrices), c('pca', 'pca_loadings'))
expect_identical(names(y$axes), c('samples', 'pca_cols', 'pca_loadings_rows'))
expect_identical(c(y$matrices$pca_loadings$row_axis, y$matrices$pca_loadings$col_axis), c('pca_loadings_rows', 'pca_cols'))
# A matrix of other rows and columns than the file has.
m <- matrix(c(1.5, 2, 3, 4, 5, 6), 2L, dimnames = list(c('r1', 'r2'), c('c1', 'c2', 'c3')))
y <- written(m)
expect_identical(names(y$axes), c('samples', 'result_rows', 'result_cols'))

# The same again beside the first: each has names of its own.
file.copy(file, base, overwrite = TRUE)
write_result(ord, base)
y <- written(ord, base)
expect_identical(names(y$matrices), c('pcoa', 'pcoa_1'))
expect_identical(names(y$axes), c('samples', 'pcoa_cols', 'pcoa_1_cols'))
one_set(y)


# A list: what one element is called can be what another's axis would be, or differ from it by case.

df <- function (...) data.frame(..., stringsAsFactors = FALSE)
x  <- list(cols = df(a = 1:2), Cols = df(b = 1:3), M = m, m_rows = df(z = 1), x_attached_rows = df(y = 1:4), X_Attached_Cols = unname(m))
y  <- written(x)
one_set(y)
expect_identical(names(y$axes), c('samples', 'result_cols', 'result_Cols_1', 'result_M_rows', 'result_M_cols', 'result_m_rows_1', 'result_x_attached_rows_1',
                                  'result_X_Attached_Cols_1_rows', 'result_X_Attached_Cols_1_cols'))
expect_identical(names(y$matrices), c('result_M', 'result_X_Attached_Cols_1'))

# The axis of a table has its name; over a study whose objects have such names. (The study: a matrix `counts`.)
biom_convert(list(counts = X, tree = mieco::ex_tree), 'moxi', base)
expect_identical(all_names(read_moxi(base)), c('samples', 'features', 'counts', 'phylogeny'))
named <- function (x, fn) { attr(x, '.mieco') <- list(fn = fn); x }
for (fn in c('features', 'Counts', 'PHYLOGENY', 'Sample', 'samples')) {
  y <- read_moxi({ cli_result_write(named(df(a = 1:2), fn), NULL, file, list(file = base)); file })
  one_set(y)
  expect_identical(names(y$axes), c('samples', 'features', paste0(fn, '_1')), info = fn)
  y <- read_moxi({ cli_result_write(named(m, fn), NULL, file, list(file = base)); file })
  one_set(y)
  expect_identical(names(y$matrices), c('counts', paste0(fn, '_1')), info = fn)
  expect_identical(names(y$axes)[-(1:2)], paste0(fn, c('_1_rows', '_1_cols')), info = fn)
}


# Trees: the first of the features is `phylogeny`, and another has the name of a result.

tree <- root_midpoint(mieco::ex_tree)
y    <- written(tree)
expect_identical(names(y$axes), c('samples', 'features'))
expect_identical(names(y$trees), 'phylogeny')
y    <- written(tree, base)
expect_identical(names(y$trees), c('phylogeny', 'result'))


# Fields are their owner's: one name in two letter cases is one. ====

meta <- data.frame(row.names = rownames(X), Age = 1:4, age = 5:8, AGE = 9:12, age_1 = letters[1:4], samples = LETTERS[1:4], stringsAsFactors = FALSE)
put  <- function (...) { biom_convert(list(...), 'moxi', file); read_moxi(file) }
y    <- put(counts = X, data = meta)
expect_identical(names(y$axes$samples$fields), c('Age', 'age_2', 'AGE_3', 'age_1', 'samples'))
expect_identical(as.list(unname(sample_data(y))), as.list(unname(meta)))
expect_identical(names(put(counts = X, data = stats::setNames(meta[1:3], c('', 'V1', 'v2')))$axes$samples$fields), c('V1', 'V1_1', 'v2'))
# Given beside a file, a column takes the place of the one that differs from it by case alone.
file.copy(file, base, overwrite = TRUE)
biom_convert(list(counts = X, data = meta['Age']), 'moxi', base)
expect_identical(sample_data(put(file = base, data = data.frame(row.names = rownames(X), age = 4:1))), data.frame(row.names = rownames(X), age = 4:1))
cli_result_write(shannon(X), NULL, file, list(file = base, data = data.frame(row.names = rownames(X), AGE = 4:1)))
expect_identical(names(read_moxi(file)$axes$samples$fields), c('AGE', 'shannon'))
# A value per sample, and a table of a result.
biom_convert(list(counts = X, data = stats::setNames(meta['Age'], 'Shannon')), 'moxi', base)
expect_identical(names(written(shannon(X), base)$axes$samples$fields), c('Shannon', 'shannon_1'))
y <- written(df(P = 1:2, p = 3:4, p_1 = 5:6, sample = 7:8))
expect_identical(names(y$axes$result$fields), c('P', 'p_1', 'p_1_1', 'sample'))
# The ranks of a taxonomy; and those of a file that they take the place of.
tax <- matrix(letters[1:24], 6L, dimnames = list(colnames(X), c('Genus', 'genus', '', 'Rank3')))
y   <- put(counts = X, taxonomy = tax)
expect_identical(y$hierarchies$taxonomy$levels, c('Genus', 'genus_1', 'Rank3', 'Rank3_1'))
expect_identical(unname(moxi_part(y, 'taxonomy')), unname(tax))
file.copy(file, base, overwrite = TRUE)
y   <- put(file = base, taxonomy = matrix(LETTERS[1:6], 6L, dimnames = list(colnames(X), 'GENUS')))
expect_identical(names(y$axes$features$fields), 'GENUS')


# A tree that is given, where the features have several of other names. ====

# (Those of the genes: 'one' and 'two'. The first is the one that is used, and goes. `phylogeny` is the
# tree of the other features, so the new one can't be called so, and is not the one that is used.)
expect_message(y <- put(file = file.path('..', 'expected', 'read_moxi.moxi'), matrix = 'genes', tree = read_tree('((g1:1,g2:1):1,g3:1);')),
               '`tree` is in the file as "phylogeny_1", as another object there has the usual name. The first tree of the features, "two", is the one that is used.', fixed = TRUE)
one_set(y)
expect_identical(names(y$trees), c('phylogeny', 'second', 'two', 'phylogeny_1'))
unlink(c(file, base))

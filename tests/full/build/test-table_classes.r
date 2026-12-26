# The class and orientation of a count table don't change a result: each
# function's probe call (../schema_probes.r) on a Matrix table, and on a
# slam table with samples in columns, gives what the dense table gives.

if (!requireNamespace('Matrix', quietly = TRUE)) exit_file('Matrix is not installed')
if (!requireNamespace('slam', quietly = TRUE)) exit_file('slam is not installed')

source('../schema_probes.r', local = TRUE)
fx <- schema_fixtures()

quiet  <- function (expr) suppressMessages(suppressWarnings(expr))
sparse <- function (x) Matrix::Matrix(x * 1, sparse = TRUE)

# A result without its records (`.mieco`), at any depth; a table as a
# plain matrix.
bare <- function (x) {
  if (isS4(x) || inherits(x, 'simple_triplet_matrix')) x <- as.matrix(x)
  attr(x, '.mieco') <- NULL
  for (a in setdiff(names(attributes(x)), c('names', 'dim', 'dimnames', 'class', 'row.names', 'levels')))
    if (is.list(attr(x, a, exact = TRUE)) || !is.null(attributes(attr(x, a, exact = TRUE))))
      attr(x, a) <- bare(attr(x, a, exact = TRUE))
  if (is.list(x) && !is.data.frame(x))
    for (k in seq_along(x)) if (!is.null(x[[k]]) && !is.function(x[[k]]) && !is.language(x[[k]])) x[[k]] <- bare(x[[k]])
  x
}
is_table <- function (x) isS4(x) || inherits(x, 'simple_triplet_matrix') || is.matrix(x)

for (fn in names(SCHEMA_PROBES)) {

  cl   <- SCHEMA_PROBES[[fn]]
  args <- names(formals(get(fn, asNamespace('mieco'))))
  if (!is.call(cl) || !identical(args[[1]], 'counts')) next
  if (fn == 'write_biom') next   # (It returns the file's name. test-biom.r reads what it writes.)
  x <- eval(cl[[2]], fx)
  if (!is.matrix(x)) next
  ref <- quiet(eval(cl, fx))

  for (margin in 1:2) {
    if (margin == 2 && (!'margin' %in% args || 'margin' %in% names(cl))) next
    c2 <- cl
    c2[[2]] <- quote(.table)
    if (margin == 2) c2$margin <- 2L
    assign('.table', if (margin == 1) sparse(x) else slam::as.simple_triplet_matrix(t(x)), envir = fx)
    res  <- quiet(eval(c2, fx))
    info <- paste(fn, c('Matrix', 'slam, samples in columns')[[margin]])
    if (is_table(res) && is_table(ref)) {
      a <- unname(as.matrix(ref)); b <- unname(as.matrix(res))
      if (!identical(dim(a), dim(b))) b <- t(b)
      expect_equal(as.vector(b), as.vector(a), tolerance = 1e-8, info = info)
    }
    else expect_equal(bare(res), bare(ref), tolerance = 1e-8, info = info)
  }
}


# Functions whose probe takes distances, or an earlier fit.
cm <- sparse(fx$counts)
ct <- slam::as.simple_triplet_matrix(fx$counts)
g  <- fx$meta$grp
expect_equal(bare(plsda(cm, g, cpus = 1)), bare(plsda(fx$counts, g, cpus = 1)), tolerance = 1e-8)
expect_equal(bare(plsda(slam::as.simple_triplet_matrix(t(fx$counts)), g, margin = 2, cpus = 1)), bare(plsda(fx$counts, g, cpus = 1)), tolerance = 1e-8)
expect_equal(bare(oplsda(cm, g, cpus = 1)), bare(oplsda(fx$counts, g, cpus = 1)), tolerance = 1e-8)
expect_equal(bare(oplsda(slam::as.simple_triplet_matrix(t(fx$counts)), g, margin = 2, cpus = 1)), bare(oplsda(fx$counts, g, cpus = 1)), tolerance = 1e-8)
expect_identical(bare(structural_zeros(sparse(fx$cz), g)), bare(structural_zeros(fx$cz, g)))
expect_equal(css_size_factors_stat(cm, cpus = 1), css_size_factors_stat(fx$counts, cpus = 1))
en <- quiet(elastic_net(fx$counts, 'x', fx$meta, n_folds = 3, cpus = 1))
expect_equal(predict(en, cm), predict(en, fx$counts), tolerance = 1e-10)
e  <- list2env(list(counts = cm, g = replace(g, 2, NA)))
quiet(na_rule(e, 'counts', 'g', margin = 1L))
expect_identical(as.matrix(e$counts), fx$counts[-2, ] * 1)
e  <- list2env(list(counts = Matrix::t(cm), g = replace(g, 2, NA)))
quiet(na_rule(e, 'counts', 'g', margin = 2L))
expect_identical(as.matrix(e$counts), t(fx$counts)[, -2] * 1)
expect_equal(css_size_factors_stat(ct, cpus = 1), css_size_factors_stat(fx$counts, cpus = 1))
expect_identical(bare(structural_zeros(slam::as.simple_triplet_matrix(fx$cz), g)), bare(structural_zeros(fx$cz, g)))
expect_equal(predict(en, ct), predict(en, fx$counts), tolerance = 1e-10)
for (z in list(fx$counts, cm, ct)) {
  expect_error(cca_empty_check(z * 0, 1L, 's1'), 'has 1 sample with no observations')
  expect_silent(cca_empty_check(z, 1L, 's1'))
}
expect_equal(bare(quiet(envfit(fx$ord, counts = cm, permutations = 9))), bare(quiet(envfit(fx$ord, counts = fx$counts, permutations = 9))))
expect_equal(as.matrix(quiet(rarefy(Matrix::t(cm), 50, margin = 2L))), as.matrix(quiet(rarefy(t(fx$counts), 50, margin = 2L))), check.attributes = FALSE)

# ancombc2()'s bias table: logical (with a pseudocount: its zeros as
# missing values leave ones alone, with no variation), or an object with
# samples in columns.
a2 <- function (b, ...) bare(quiet(ancombc2(fx$counts, ~ grp, fx$meta, bias_counts = b, cpus = 1, ...)))
expect_equal(a2(fx$cz > 0, pseudocount = 1), a2((fx$cz > 0) * 1, pseudocount = 1))
expect_equal(a2(structure(list(counts = t(fx$nc)), class = 'rbiom')), a2(fx$nc))

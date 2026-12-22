# (Validation tier. The build tier's tests/full/build/test-filter_features.r has the rest.)

# filter_features(): features kept by abundance and prevalence.


# A plain double matrix, without the result's class, record and attributes.
plain <- function (x) {
  x <- as.matrix(x)
  attributes(x) <- attributes(x)[c('dim', 'dimnames')]
  storage.mode(x) <- 'double'
  x
}

# Without the warning that nothing was kept.
quiet <- function (...) suppressWarnings(filter_features(...))

ex  <- readRDS('../expected/filter_features.rds')
x   <- ex$counts

# The calls of a case, applied in turn (two calls: two conditions).
run_calls <- function (tab, calls, ...) {
  for (a in calls) tab <- do.call(quiet, c(list(tab), a, list(...)))
  tab
}


#test_that("the references' rules: microViz, phyloseq / genefilter, microbiome", {

  for (nm in names(ex$cases)) {
    cs  <- ex$cases[[nm]]
    tab <- ex[[cs$table]]
    one <- length(cs$calls) == 1L

    res <- run_calls(tab, cs$calls)
    expect_identical(colnames(res), names(cs$keep)[cs$keep], info = nm)
    if (!is.null(cs$pruned))
      expect_identical(plain(res), plain(cs$pruned), info = nm)

    if (one) {
      keep <- do.call(quiet, c(list(tab, value = 'logical'), cs$calls[[1]]))
      expect_identical(keep, cs$keep, info = nm)
      nms  <- do.call(quiet, c(list(tab, value = 'names'), cs$calls[[1]]))
      expect_identical(nms, names(cs$keep)[cs$keep], info = nm)
      expect_identical(attr(res, 'n_kept'), sum(cs$keep), info = nm)
      expect_identical(attr(res, 'n_dropped'), sum(!cs$keep), info = nm)
    }

    # Samples as columns, and sparse tables (which store no zeros).
    r2 <- run_calls(t(tab), cs$calls, margin = 2L)
    expect_identical(rownames(r2), names(cs$keep)[cs$keep], info = paste(nm, 'margin 2'))
    if (requireNamespace('Matrix', quietly = TRUE)) {
      sp <- methods::as(Matrix::Matrix(tab, sparse = TRUE), 'CsparseMatrix')
      r3 <- run_calls(sp, cs$calls)
      expect_identical(colnames(r3), names(cs$keep)[cs$keep], info = paste(nm, 'dgCMatrix'))
      expect_identical(plain(r3), plain(res), info = paste(nm, 'dgCMatrix'))
      r4 <- run_calls(Matrix::t(sp), cs$calls, margin = 2L)
      expect_identical(rownames(r4), names(cs$keep)[cs$keep], info = paste(nm, 'dgCMatrix margin 2'))
    }
    if (requireNamespace('slam', quietly = TRUE)) {
      r5 <- run_calls(slam::as.simple_triplet_matrix(tab), cs$calls)
      expect_identical(colnames(r5), names(cs$keep)[cs$keep], info = paste(nm, 'slam'))
    }
  }

  # Threads.
  big <- do.call(rbind, rep(list(x), 10))
  expect_identical(filter_features(big, total = 0.0004, detection = 0.01, cpus = 1),
                   filter_features(big, total = 0.0004, detection = 0.01, cpus = 4))
  xx   <- x
  xx[3, 5] <- NA      # a stored NA in the sparse tables

  tables <- list(base = xx)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    tables$dgCMatrix <- methods::as(Matrix::Matrix(xx, sparse = TRUE), 'CsparseMatrix')
    tables$dgTMatrix <- methods::as(tables$dgCMatrix, 'TsparseMatrix')
    tables$dgeMatrix <- Matrix::Matrix(xx, sparse = FALSE)
  }
  if (requireNamespace('slam', quietly = TRUE))
    tables$slam <- slam::as.simple_triplet_matrix(xx)
#})


#test_that("the same for any number of threads", {

  big <- do.call(rbind, rep(list(x), 20))
  rownames(big) <- paste0('S', seq_len(nrow(big)))
  for (args in list(list(detection = 26, prevalence = 3), list(detection = 0.01, prevalence = 0.2),
                    list(prevalence = 0.5, other = TRUE)))
    expect_identical(
      do.call(filter_features, c(list(big, cpus = 1), args)),
      do.call(filter_features, c(list(big, cpus = 4), args)) )
#})

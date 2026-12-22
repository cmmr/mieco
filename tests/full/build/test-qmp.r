# (Build tier. The validation tier's tests/full/validation/test-qmp.r has the rest.)

#test_that("qmp_scale() and qmp_rarefy()", {

  if (!requireNamespace('Matrix', quietly = TRUE)) exit_file('Matrix is not installed')
  if (!requireNamespace('slam', quietly = TRUE)) exit_file('slam is not installed')

  if (packageVersion("Matrix") >= "1.5") {
    COMPRESSED <- "CsparseMatrix"
    TRIPLET    <- "TsparseMatrix"
    UNPACKED   <- "unpackedMatrix"
  } else {
    COMPRESSED <- "dgCMatrix"
    TRIPLET    <- "dgTMatrix"
    UNPACKED   <- "dgeMatrix"
  }

  classes <- list(
    matrix = identity,
    dgC    = function (m) as(m, COMPRESSED),
    dgT    = function (m) as(m, TRIPLET),
    dge    = function (m) as(m, UNPACKED),
    slam   = slam::as.simple_triplet_matrix )

  # A 30 x 40 table with zeros and a few deep cells.
  x <- readRDS(file.path('..', 'expected', 'rarefy.rds'))$counts
  set.seed(11)
  L <- stats::setNames(exp(stats::rnorm(nrow(x), 23, 1)), rownames(x))

  # Base-R references.
  ref_scale <- function (x, L) x / rowSums(x) * L

  rel_diff <- function (a, b) max(abs(a - b) / pmax(abs(b), 1e-300))


  # ---------------------------------------------------------------------------
  # qmp_scale(): x / n * L, for every class and both margins.
  # ---------------------------------------------------------------------------

  expected <- ref_scale(x, L)
  for (cl in names(classes)) {
    for (margin in 1:2) {
      m <- if (margin == 1L) x else t(x)
      for (cpus in c(1L, 2L, 4L)) {
        q <- qmp_scale(classes[[cl]](m), L, margin = margin, cpus = cpus)
        expect_identical(class(table_plain(q)), class(classes[[cl]](m)), info = cl)
        expect_identical(attr(q, '.mieco')$norm, 'qmp', info = cl)
        qm <- as.matrix(q)
        if (margin == 2L) qm <- t(qm)
        expect_identical(dimnames(qm), dimnames(x), info = cl)
        expect_true(rel_diff(qm, expected) < 1e-15, info = paste(cl, margin, cpus))
        if (cpus == 1L) q1 <- q else expect_identical(q, q1, info = paste(cl, margin, cpus))
      }
    }
  }

  # Integer and logical input.
  xi <- x; storage.mode(xi) <- 'integer'
  xl <- x > 0
  expect_equal(table_plain(qmp_scale(xl, L)), ref_scale(xl * 1, L), tolerance = 1e-15)

  # load by name, by position, and as a data column all agree.
  o <- rev(seq_along(L))
  meta <- data.frame(cells = L[o], grp = 'a', row.names = names(L)[o])


  # ---------------------------------------------------------------------------
  # Errors.
  # ---------------------------------------------------------------------------

  expect_error(qmp_scale(x), '`load` is required')
  expect_error(qmp_rarefy(x), '`load` is required')
  bad <- L; bad[c(3, 7)] <- NA
  expect_error(qmp_scale(x, bad), "for 2 samples: 'S03', 'S07'")
  bad <- L; bad[3] <- 0
  bad <- L; bad[4] <- -1
  bad <- L; bad[4] <- Inf
  expect_error(qmp_scale(x, factor(L)), '`load` must be numeric')
  meta_na <- meta; meta_na$cells[2] <- NA
  expect_error(qmp_scale(x, 'cells', data = meta_na), "`data` column 'cells' has missing values (NA) for 1 sample", fixed = TRUE)
  expect_error(qmp_scale(x, 'cells', data = list(cells = L)), '`data` must be a data.frame')

  xe <- x; xe[c(2, 5), ] <- 0
  expect_error(qmp_rarefy(xe, L), "2 samples in `counts` are empty")
  expect_error(qmp_scale(-x, L), '`counts` must not contain negative values')
  xn <- x; xn[1] <- NA
  expect_error(qmp_scale(xn, L), '`counts` must not contain NA')
  expect_error(qmp_scale(matrix(letters[1:6], 2), 1:2), '`counts` must be numeric')
  si <- slam::as.simple_triplet_matrix(xi)
  expect_identical(
    qmp_rarefy(si, L, seed = 3),
    qmp_rarefy(slam::as.simple_triplet_matrix(x), L, seed = 3) )

  # A load so small that the sample would keep no reads.
  Lz <- L; Lz[[9]] <- Lz[[9]] * 1e-6
  expect_error(qmp_rarefy(x, Lz), "1 sample would be rarefied to 0 reads \\('S09'\\)")
  Lz[[4]] <- Lz[[4]] * 1e-6
  expect_error(qmp_rarefy(unname(x), unname(Lz)), "2 samples would be rarefied to 0 reads \\('4', '9'\\): their load .* or remove them")

  # Unnamed tables: errors name samples by number.
  bad <- unname(L); bad[3] <- 0
  expect_error(qmp_scale(unname(x), bad), "not for 1 sample: '3'")
  expect_error(qmp_scale(unname(xe), unname(L)), "2 samples in `counts` are empty \\(no counts\\): '2', '5'")
  expect_error(qmp_scale(xe[-5, ], L[-5]), "1 sample in `counts` is empty \\(no counts\\): 'S02'")

#})

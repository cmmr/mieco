# (Validation tier. The build tier's tests/full/build/test-limma.r has the rest.)

#test_that("limma", {

  # limma_voom() and limma(): limma 4.0.0 and edgeR 5.0.0
  # (data-raw/expected/limma.r) on the cases described there, and the
  # empirical Bayes code of src/core/ebayes.c on designed vectors.

  ref <- readRDS(file.path('..', 'expected', 'limma.rds'))

  # Relative difference, with an absolute floor for values near 0.
  maxrel <- function (a, b, floor = 1e-8) {
    a <- as.vector(a); b <- as.vector(b)
    if (length(a) != length(b)) return (Inf)
    if (!identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(is.infinite(a), is.infinite(b))) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }


  # -----------------------------------------------------------------------
  # Case d: fitFDist(), squeezeVar(), trigammaInverse(), logmdigamma().
  # -----------------------------------------------------------------------
  ffd <- function (x, df1, cov) .Call(mieco:::C_ebayes_fit_fdist, as.double(x), as.double(df1), cov)
  for (nm in names(ref$fdist)) {
    d   <- ref$fdist[[nm]]
    df1 <- rep_len(d$df1, length(d$x))
    r   <- ffd(d$x, df1, if (!is.null(d$cov)) as.double(d$cov))
    expect_true(maxrel(r$df2,   d$df2)   < 1e-10, info = nm)
    expect_true(maxrel(r$scale, d$scale) < 1e-10, info = nm)
  }


  # -----------------------------------------------------------------------
  # Threads, input types, margin, the wrapper.
  # -----------------------------------------------------------------------
  set.seed(5)

  x  <- ref$a_counts
  ra <- limma_voom(x, groups = 'g', data = ref$a_meta, cpus = 1L)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(limma_voom(Matrix::Matrix(x, sparse = TRUE), groups = 'g', data = ref$a_meta, cpus = 1L), ra)

#})

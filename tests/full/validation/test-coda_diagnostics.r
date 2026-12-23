# (Validation tier. The build tier's tests/full/build/test-coda_diagnostics.r has the rest.)

#test_that("coda_diagnostics", {

  # variation_array() and zero_pattern(). References from
  # data-raw/expected/coda_diagnostics.r: compositions' variation() and
  # mvar(), and zCompositions' zPatterns() (outputs only).


  # Draws on a null device; returns the result, with whether it was visible.
  drawn <- function (x, ...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    v <- withVisible(plot(x, ...))
    attr(v$value, 'visible') <- v$visible
    v$value
  }

  # The calls a plot records, as list(name, args).
  recorded <- function (x, ...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(x, ...)
    lapply(grDevices::recordPlot()[[1]], function (cl) list(name = cl[[2]][[1]]$name, args = cl[[2]][-1]))
  }

  set.seed(4)
  n <- 30L; D <- 9L
  x <- matrix(
    stats::rpois(n * D, rep(exp(seq(4, 0.5, length.out = D)), each = n)) + 1L, n, D,
    dimnames = list(paste0('S', 1:n), paste0('F', 1:D)) )
  xz <- x - 1L                      # with zeros
  xz[1, 2] <- 0L



  # Dense, sparse, margin = 2 and cpus agree exactly. ====

  vz <- suppressWarnings(variation_array(xz))
  if (requireNamespace('Matrix', quietly = TRUE)) {
    sp <- Matrix::Matrix(xz, sparse = TRUE)
    expect_identical(suppressWarnings(variation_array(sp)), vz)
    expect_identical(no_mieco(suppressWarnings(variation_array(Matrix::t(sp), margin = 2L))), no_mieco(vz))
  }


  # plot(). ====

  grDevices::pdf(NULL)
  grDevices::dev.off()


  # plot() of zero patterns. ====

  grDevices::pdf(NULL)
  grDevices::dev.off()
  grDevices::pdf(NULL)
  grDevices::dev.off()


  # More variation_array() and zero_pattern() inputs. ====

  # Over 2000 features: a warning about the dense result's size.
  wide <- matrix(rep(1:2, 2001) + rep(c(0, 1), each = 2001), 2, 2001)
  expect_warning(vw <- variation_array(wide, cpus = 2), 'dense 2001 x 2001 matrix')
  expect_identical(dim(vw), c(2001L, 2001L))

#})

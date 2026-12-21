# (Validation tier. The build tier's tests/full/build/test-mantel_correlogram.r has the rest.)

#test_that("mantel_correlogram", {

  ex <- readRDS('../expected/mantel_correlogram.rds')
  x  <- ex$x
  xy <- ex$xy
  n  <- attr(x, 'Size')



  # Same classes, statistics and p-values as vegan::mantel.correlog(),
  # given the same permutations: stored results. ====

  for (cs in ex$cases) {

    a    <- cs$args
    info <- paste(deparse(a), collapse = '')

    res <- mantel_correlogram(
      x, xy,
      breaks       = a$break.pts,
      n_classes    = a$n.class,
      cutoff       = if (is.null(a$cutoff)) TRUE else a$cutoff,
      method       = if (is.null(a$r.type)) 'pearson' else a$r.type,
      p_adjust     = if (is.null(a$mult)) 'holm' else a$mult,
      progressive  = if (is.null(a$progressive)) TRUE else a$progressive,
      permutations = ex$perms,
      cpus         = 1 )

    # vegan lowers its first break by .Machine$double.eps.
    expect_equal(attr(res, 'breaks')[-1], cs$breaks[-1], tolerance = 1e-14, info = info)
    expect_equal(attr(res, 'breaks')[[1]], cs$breaks[[1]], tolerance = 1e-12, info = info)
    expect_equal(res$class_mid, cs$class_mid, tolerance = 1e-12, info = info)
    expect_identical(2L * res$n_pairs, as.integer(cs$n_dist), info = info)
    expect_identical(is.na(res$r), is.na(cs$r), info = info)
    expect_identical(sum(!is.na(res$r)), cs$n_tests, info = info)
    expect_equal(res$r, cs$r, tolerance = 1e-12, info = info)
    expect_identical(res$p_value, cs$p_value, info = info)
    # Sidak's 1 - (1 - p)^k goes through a power function, whose last bits
    # differ between R builds and C libraries (R 4.6 and musl differ from
    # the R 4.3 / glibc that made the fixture); p.adjust()'s methods only
    # multiply and take minima, so they match exactly everywhere.
    if (identical(a$mult, 'sidak'))
      expect_equal(res$p_adjusted, cs$p_adjusted, tolerance = 1e-14, info = info)
    else
      expect_identical(res$p_adjusted, cs$p_adjusted, info = info)
  }



  # Titles: of both inputs when both have them, else of dm. ====

  set.seed(1)
  counts <- matrix(rpois(20 * 8, 5), 20, 8, dimnames = list(paste0('S', 1:20), NULL))
  geo    <- matrix(runif(40), 20, 2, dimnames = list(paste0('S', 1:20), c('lat', 'lon')))

  titles <- function (x, ...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(x, ...)
    txt <- unlist(lapply(grDevices::recordPlot()[[1]], function (op) {
      a <- unlist(op[[2]], recursive = TRUE)
      a[vapply(a, is.character, logical(1))]
    }))
    gsub('\n', ' ', unique(unlist(txt)))
  }



  # Each class is a Mantel test of dm against the class's 0/1 model matrix
  # (0 in the class), with the classes permuted: mantel() of the model
  # matrix against dm, given the same permutations. ====

  check_classes <- function (dm, y, method, perms, info, ...) {
    res <- mantel_correlogram(dm, y, method = method, permutations = perms, cpus = 1, ...)
    yd  <- as.matrix(if (inherits(y, 'dist')) y else dist(y))
    br  <- attr(res, 'breaks')
    rp  <- attr(res, 'r_perm')
    for (k in which(!is.na(res$r))) {
      inside <- (yd > br[[k]] & yd <= br[[k + 1]]) | (k == 1 & yd == br[[1]])
      m      <- suppressWarnings(mantel(
        as.dist(1 - inside), dm, method = method, permutations = perms,
        alternative = if (res$r[[k]] > 0) 'greater' else 'less', cpus = 1 ))
      expect_equal(res$r[[k]], m$statistic[['r']], tolerance = 1e-12, info = paste(info, k))
      expect_equal(rp[k, ], attr(m, 'r_perm'), tolerance = 1e-12, info = paste(info, k))
      expect_identical(res$p_value[[k]], m$p_value, info = paste(info, k))
    }
  }

  set.seed(2)
  perms <- t(replicate(49, sample(n)))
  for (method in c('pearson', 'spearman', 'kendall'))
    check_classes(x, xy, method, perms, method, n_classes = 6, cutoff = FALSE)

#})

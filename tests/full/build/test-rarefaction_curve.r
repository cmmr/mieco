# (Build tier. The validation tier's tests/full/validation/test-rarefaction_curve.r has the rest.)

#test_that("rarefaction curves", {

  # rarefaction_curve(): the closed forms against vegan::rarefy(), iNEXT's
  # sample coverage, a 50-digit mpmath computation of the published formulas
  # and a direct lchoose() computation; the resampled curves rebuilt from
  # mieco's own rarefy() + alpha_div(); the depth grid against NumPy; the
  # median against pandas (q2-diversity's summary). And rarefy(coverage =).
  # Fixtures: data-raw/expected/rarefaction_curve.r.

  if (!requireNamespace('Matrix', quietly = TRUE)) exit_file('Matrix is not installed')
  if (!requireNamespace('slam', quietly = TRUE)) exit_file('slam is not installed')

  fx <- readRDS('../expected/rarefaction_curve.rds')
  ex_counts <- mieco::ex_counts
  ex_tree   <- mieco::ex_tree

  cpus <- 2L


  # Closed forms. ====

  set.seed(3)



  # Result layout. ====

  rc <- rarefaction_curve(ex_counts, c('shannon', 'observed'), n_depths = 5, times = 2, cpus = cpus)
  expect_identical(attr(rc, '.mieco')$plots, 'curve')
  expect_identical(attr(rc, '.mieco')$title, attr(rc, '.mieco')$auto_title)
  # Unnamed samples are labelled by position.
  u  <- unname(ex_counts)
  ru <- rarefaction_curve(u, cpus = cpus)



  # The depth grid. ====

  for (k in seq_along(fx$grid)) {
    g <- mieco:::rc_grid(NULL, fx$grid_cases$steps[k], NULL, c(a = fx$grid_cases$max_depth[k]))
    expect_identical(as.integer(g), unique(fx$grid[[k]]), info = k)
    g <- mieco:::rc_grid(NULL, fx$grid_cases$steps[k], fx$grid_cases$max_depth[k], c(a = 5))
    expect_identical(as.integer(g), unique(fx$grid[[k]]), info = k)
  }
  g  <- unique(fx$grid[[2]])



  # Resampling. ====

  # Every rarefaction t is rarefy(counts, d, seed = seed + t - 1); at a
  # sample's own total, rarefy() returns the sample itself.
  mets  <- c('observed', 'shannon', 'faith', 'hill')

  dps <- c(1L, 30L, 345L, 400L, 886L, 1000L)
  rc1 <- rarefaction_curve(ex_counts, mets, depths = dps, times = 1, analytic = FALSE,
                           tree = ex_tree, q = 1, seed = 7, cpus = cpus)



  # Margins, classes and threads. ====

  set.seed(38)
  big <- matrix(rpois(120 * 30, rep(rexp(30, 1 / 5), each = 120)), 120, 30,
                dimnames = list(sprintf('S%03d', 1:120), sprintf('F%02d', 1:30)))
  big[1:3, ] <- 0L; big[1, 1] <- 1L; big[2, 1:2] <- 1L   # tiny samples
  ref <- rarefaction_curve(big, c('observed', 'simpson'), n_depths = 7, times = 3,
                           seed = 2, cpus = 1L)

  same <- function (y, ...) {
    r <- rarefaction_curve(y, c('observed', 'simpson'), n_depths = 7, times = 3, seed = 2, cpus = cpus, ...)
    expect_identical(unclass(r)[names(r)], unclass(ref)[names(ref)])
    expect_identical(attr(r, 'totals'), attr(ref, 'totals'))
  }
  same(t(big), margin = 2L)


  # Errors. ====

  expect_error(rarefaction_curve(ex_counts, character(0)), '`metric` must be one or more')
  expect_error(rarefaction_curve(-ex_counts), 'negative')
  expect_error(rarefaction_curve(ex_counts, depths = c(0, 5)), '`depths` must be NULL or whole numbers')
  expect_error(rarefaction_curve(ex_counts, max_depth = 0), '`max_depth` must be NULL or a whole number')
  expect_error(rarefaction_curve(ex_counts, 'shannon', analytic = TRUE), 'only "observed" has; not "shannon"')
  expect_error(rarefaction_curve(ex_counts, analytic = NA), '`analytic` must be NULL, TRUE or FALSE')
  expect_error(rarefaction_curve(ex_counts, average = 'mode'), '`average = "mode"` must be one of')
  expect_error(rarefaction_curve(ex_counts, average = 'medoid'), 'only for beta diversity')
  expect_error(rarefaction_curve(ex_counts, times = 0), '`times` must be a whole number of at least 1')
  expect_identical(no_mieco(rarefaction_curve(ex_counts, analytic = TRUE)), no_mieco(rarefaction_curve(ex_counts)))

  # The median of the draws, with their sd; one draw has none. A table
  # with no counts has no curve.
  md <- rarefaction_curve(ex_counts, 'shannon', n_depths = 4, times = 3, average = 'median', cpus = cpus)
  expect_true(all(is.finite(md$sd)))
  m1 <- rarefaction_curve(ex_counts, 'shannon', n_depths = 4, times = 1, average = 'median', cpus = cpus)
  expect_true(all(is.na(m1$sd)))
  expect_identical(m1$depth, md$depth)
  expect_identical(nrow(rarefaction_curve(matrix(0, 2, 3, dimnames = list(c('a', 'b'), NULL)), c('observed', 'shannon'))), 0L)


  # rarefy(coverage =). ====


  # Samples that can't reach it: dropped, or returned unrarefied.
  cv <- 0.9968
  expect_warning(rarefy(ex_counts, coverage = cv, warn = TRUE, cpus = cpus), 'estimated coverage below 0.9968 and will be dropped')

  # Classes, margins, threads and times.
  ref <- rarefy(big, coverage = 0.8, seed = 1, cpus = 1L)
  refp <- unclass(no_mieco(ref))
  expect_identical(unclass(no_mieco(as.matrix(rarefy(slam::as.simple_triplet_matrix(big), coverage = 0.8, seed = 1, cpus = cpus)))), refp)

  # Errors.
  expect_error(rarefy(ex_counts, depth = 100, coverage = 0.9), 'not both')



  # plot(). ====

  grDevices::pdf(NULL)
  invisibly <- function (x, ...) {
    v <- withVisible(plot(x, ...))
    identical(v$value, x) && !v$visible
  }
  rc <- rarefaction_curve(ex_counts, c('observed', 'shannon'), n_depths = 6, times = 3, cpus = cpus)
  grp <- c(Saliva = 'oral', Gums = 'oral', Nose = 'skin', Stool = 'gut')
  meta <- data.frame(site = grp, row.names = names(grp))
  expect_true(invisibly(rc))
  expect_true(invisibly(rc, 'shannon'))
  expect_true(invisibly(rc, 'Shannon Diversity Index', by = 'cov'))
  expect_true(invisibly(rc, by = 'completeness', depth = 500))
  expect_true(invisibly(rc, type = 'curve', by = 'completeness'))
  expect_identical(withVisible(plot_curve(rc, 'shannon', by = 'coverage'))$value, rc)
  expect_true(invisibly(rc, depth = 500, col = 'blue', lwd = 2))
  expect_true(invisibly(rc, groups = grp))
  expect_true(invisibly(rc, groups = unname(grp), legend = NULL))
  expect_true(invisibly(rc, 'shannon', groups = 'site', data = meta, by = 'coverage'))
  expect_true(invisibly(rc, groups = 'site', data = meta, col = c(oral = 'red', skin = 'blue', gut = 'green')))
  expect_true(invisibly(rc, groups = c(1, 1, 2, 3)))
  expect_true(invisibly(rc, main = 'Mine', xlab = 'Reads', log = 'x'))
  expect_true(invisibly(ru, groups = c('a', 'a', 'b', 'b')))
  expect_error(plot(rc, 'simpson'), 'is not in `x`')
  expect_error(plot(rc, by = 'co'), '`by` must be one of')
  expect_error(plot(rc, by = 'coverage', depth = 10), 'use by = "depth" or "completeness"')
  expect_error(plot_box(rc), 'cannot draw')
  expect_error(plot(rc, depth = -1), '`depth` must be a single number')
  expect_error(plot(rc, groups = c('a', 'b')))
  expect_error(plot(rc[0, ]), 'nothing to draw')
  # The x axis: an upper limit, and a log or square-root scale.
  expect_true(invisibly(rc, x_max = 300, depth = 200))
  expect_equal(graphics::par('usr')[[2]], 300 + 0.04 * (300 - 1))
  expect_true(invisibly(rc, x_scale = 'log', groups = grp))
  expect_true(graphics::par('xlog'))
  expect_true(invisibly(rc, x_scale = 'sq', x_max = 400, depth = 100))
  expect_equal(graphics::par('usr')[[2]], sqrt(400) + 0.04 * (sqrt(400) - 1))
  expect_true(invisibly(rc, by = 'coverage', x_max = 0.9, x_scale = 'log'))
  expect_error(plot(rc, x_scale = 'exp'), '`x_scale` must be one of', class = 'mieco_input_error')
  expect_error(plot(rc, x_max = 0), '`x_max`', class = 'mieco_input_error')
  expect_error(plot(rc, x_max = 0.5), '`x_max` must be above', class = 'mieco_input_error')

  # No median curve for a group without rows (an empty sample), nor for a
  # group whose samples share no depth.
  rz <- rarefaction_curve(rbind(ex_counts, Empty = 0L), n_depths = 4, cpus = cpus)
  expect_true(invisibly(rz, groups = c('a', 'a', 'b', 'b', 'z')))
  rn <- rarefaction_curve(matrix(c(50L, 70L), 2, 1, dimnames = list(c('p', 'q'), 'F')), depths = 100, cpus = cpus)
  expect_true(invisibly(rn, groups = c('g', 'g')))
  expect_identical(mieco:::rc_plot_labels(rc1, 'shannon', 'depth')$caption, 'Mean of 1 rarefaction')
  # A metric ID without a display name is shown as is.
  expect_identical(mieco:::rc_plot_labels(rc, 'nonesuch', 'depth')$main, 'Rarefaction Curves of nonesuch')
  grDevices::dev.off()

#})

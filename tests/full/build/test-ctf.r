# (Build tier. The validation tier's tests/full/validation/test-ctf.r has the rest.)

#test_that("ctf", {

  # Subjects in two groups, sampled at each state; zeros where a count was
  # dropped; samples named S<i>.
  repeated <- function (n_subj, states, p, dropout = 0.25, seed = 1) {
    set.seed(seed)
    n    <- n_subj * length(states)
    meta <- data.frame(
      row.names = paste0('S', seq_len(n)),
      subject   = rep(sprintf('p%02d', seq_len(n_subj)), each = length(states)),
      day       = rep(states, n_subj),
      group     = rep(rep_len(c('x', 'y'), n_subj), each = length(states)),
      stringsAsFactors = FALSE )
    mu <- rep(exp(rnorm(p, 3, 0.7)), each = n)
    up <- outer(1 + 2 * (meta$group == 'y') * match(meta$day, states), seq_len(p) <= 3)
    x  <- matrix(rpois(n * p, mu * ifelse(up > 0, up, 1)), n, p) * (runif(n * p) >= dropout)
    x[, 1:2] <- x[, 1:2] + 1    # no sample with fewer than two counts
    dimnames(x) <- list(rownames(meta), paste0('f', seq_len(p)))
    list(counts = x, meta = meta)
  }
  plain <- function (x) {
    attr(x, '.mieco') <- NULL
    attr(attr(x, 'dm'), '.mieco') <- NULL
    x
  }

  d      <- repeated(6, c(0, 7, 28), 15)
  counts <- d$counts[-5, ]      # p02 has no sample at day 7
  meta   <- d$meta[-5, ]



  # ====================================================================
  # The result.
  # ====================================================================

  ord <- ctf(counts, 'subject', 'day', meta, cpus = 1)
  pc  <- paste0('PC', 1:3)
  sub <- sprintf('p%02d', 1:6)

  expect_identical(class(ord), c('mieco', 'matrix', 'array'))
  expect_identical(dimnames(unclass(ord)), list(sub, pc))
  expect_identical(
    names(attributes(ord)),
    c('dim', 'dimnames', 'method', 'eig', 'prop', 'trace', 'loadings',
      'state_loadings', 'trajectories', 'feature_trajectories', 'dm',
      'factors', 'cost', 'n_iters', 'class', '.mieco') )
  expect_identical(attr(ord, 'method'), 'ctf')
  expect_identical(attr(ord, 'n_iters'), 25L)
  expect_identical(length(attr(ord, 'cost')), 25L)

  fa <- attr(ord, 'factors')
  A  <- fa$subjects; B <- fa$features; C <- fa$states
  expect_identical(dimnames(A), list(sub, pc))
  expect_identical(dimnames(B), list(colnames(counts), pc))
  expect_identical(dimnames(C), list(c('0', '7', '28'), pc))
  expect_identical(attr(ord, 'state_loadings'), C)
  expect_true(all(diff(fa$lambda) <= 0))
  expect_equal(colSums(C^2), c(PC1 = 1, PC2 = 1, PC3 = 1), tolerance = 1e-12)

  # The model's relative error over the observed values.
  rclr <- log(counts); rclr[counts == 0] <- NA
  rclr <- rclr - rowMeans(rclr, na.rm = TRUE)
  fit  <- function (r) fa$lambda[[r]] * A[meta$subject, r] * C[as.character(meta$day), r] *
    matrix(B[, r], nrow(counts), ncol(counts), byrow = TRUE)
  fitted <- fit(1) + fit(2) + fit(3)
  expect_equal(
    sqrt(sum((rclr - fitted)^2, na.rm = TRUE) / sum(rclr^2, na.rm = TRUE)),
    attr(ord, 'cost')[[25]], tolerance = 1e-10 )

  # The subject biplot: the PCA of A diag(lambda) B', rows and pairs kept.
  center <- function (x) sweep(x, 2, colMeans(x))
  X  <- center(A) %*% (fa$lambda * t(center(B)))
  sv <- svd(X, 3, 3)
  expect_equal(attr(ord, 'eig'), sv$d[1:3]^2 / 5, tolerance = 1e-10)
  expect_equal(attr(ord, 'prop'), sv$d[1:3]^2 / sum(sv$d^2), tolerance = 1e-10)
  expect_equal(attr(ord, 'trace'), sum(attr(ord, 'eig')), tolerance = 1e-12)
  ld <- attr(ord, 'loadings')
  expect_identical(dimnames(ld), list(colnames(counts), pc))
  expect_equal(unclass(ord)[, 1:3] %*% t(ld), X, tolerance = 1e-10, check.attributes = FALSE)
  expect_equal(crossprod(ld), diag(3), tolerance = 1e-10, check.attributes = FALSE)

  # The planted groups, on the first axis.
  y <- sub %in% meta$subject[meta$group == 'y']
  expect_true(max(ord[y, 1]) < min(ord[!y, 1]) || min(ord[y, 1]) > max(ord[!y, 1]))

  # Trajectories: a_i c_k, centred; one row per sample, in the table's order.
  tr <- attr(ord, 'trajectories')
  expect_identical(names(tr), c('sample', 'subject', 'state', pc))
  expect_identical(tr$sample, rownames(counts))
  expect_identical(tr$subject, meta$subject)
  expect_identical(tr$state, meta$day)
  expect_equal(as.matrix(tr[pc]), center(A[meta$subject, ] * C[as.character(meta$day), ]),
               tolerance = 1e-12, check.attributes = FALSE)
  ft <- attr(ord, 'feature_trajectories')
  expect_identical(names(ft), c('feature', 'state', pc))
  expect_identical(ft$feature, rep(colnames(counts), each = 3))
  expect_identical(ft$state, rep(c(0, 7, 28), 15))
  expect_equal(as.matrix(ft[pc]), center(B[ft$feature, ] * C[as.character(ft$state), ]),
               tolerance = 1e-12, check.attributes = FALSE)

  dm <- attr(ord, 'dm')
  expect_identical(attributes(dm)[c('Size', 'Labels', 'method', 'class')], list(
    Size = 17L, Labels = rownames(counts), method = 'ctf', class = c('mieco', 'dist') ))
  expect_identical(mieco_title(dm), 'CTF Trajectory Distance')
  expect_equal(c(unclass(dm)), c(dist(tr[pc])), tolerance = 1e-10, check.attributes = FALSE)

  # Kind, title, plots, history.
  expect_true(is_mieco(ord, 'ord'))
  expect_identical(mieco_title(ord), 'Compositional Tensor Factorization')
  expect_identical(attr(ord, '.mieco')$plots, c('scatter', 'rank', 'curve'))
  expect_true(grepl('compositional tensor factorization', methods_text(ord)[['text']]))
  expect_true('martino2021' %in% names(methods_text(ord)))
  expect_true(any(grepl('Compositional Tensor Factorization', capture.output(print(ord)))))

  # Tables.
  expect_identical(as.data.frame(ord, part = 'trajectories'), tr)
  expect_identical(as.data.frame(ord, part = 'feature_trajectories'), ft)
  sl <- as.data.frame(ord, part = 'state_loadings')
  expect_identical(names(sl), c('state', pc))
  expect_identical(sl$state, c(0, 7, 28))
  expect_identical(sl$PC2, unname(C[, 2]))
  expect_identical(as.data.frame(ord, part = 'axes')$eigenvalue, attr(ord, 'eig'))
  expect_error(as.data.frame(pca(counts, cpus = 1), part = 'trajectories'), 'no part "trajectories"')



  # ====================================================================
  # Subjects and states: vectors, columns, order, other types, NA.
  # ====================================================================

  expect_identical(plain(ctf(counts, meta$subject, meta$day, cpus = 1)), plain(ord))
  expect_identical(plain(ctf(t(counts), 'subject', 'day', meta[17:1, ], margin = 2, cpus = 1)), plain(ord))
  expect_identical(
    plain(ctf(slam::as.simple_triplet_matrix(counts), 'subject', 'day', meta, cpus = 1)), plain(ord))
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(plain(ctf(Matrix::Matrix(counts, sparse = TRUE), 'subject', 'day', meta, cpus = 1)), plain(ord))

  # A factor's levels order the results, not the factorization.
  visit <- factor(paste('day', meta$day), levels = paste('day', c(28, 0, 7)))
  o2 <- ctf(counts, meta$subject, visit, cpus = 1)
  expect_identical(rownames(attr(o2, 'state_loadings')), levels(visit))
  expect_identical(unname(attr(o2, 'state_loadings')), unname(C[c(3, 1, 2), ]))
  expect_identical(attr(o2, 'trajectories')$state, visit)
  expect_identical(unclass(o2)[, 1:3], unclass(ord)[, 1:3])

  # The order of the samples, and names.
  o2 <- ctf(counts[17:1, ], 'subject', 'day', meta, cpus = 1)
  expect_equal(attr(o2, 'factors'), fa, tolerance = 1e-10)
  o2 <- ctf(unname(counts), meta$subject, meta$day, cpus = 1)
  expect_identical(attr(o2, 'trajectories')$sample, as.character(1:17))
  expect_identical(rownames(attr(o2, 'loadings')), as.character(1:15))

  # A missing subject or state leaves the sample out.
  m2 <- meta; m2$day[4] <- NA
  expect_warning(o2 <- ctf(counts, 'subject', 'day', m2, cpus = 1), 'missing value')
  expect_identical(plain(o2), plain(ctf(counts[-4, ], 'subject', 'day', meta, cpus = 1)))

  # Samples of one subject at one state: as one sample with their mean.
  c2 <- rbind(counts, S99 = counts['S1', ] + 0:2)
  m2 <- rbind(meta, S99 = meta['S1', ])
  expect_warning(o2 <- ctf(c2, 'subject', 'day', m2, cpus = 1), '2 samples share .*averaged \\(p01 at 0\\)')
  c3 <- counts; c3['S1', ] <- (c2['S1', ] + c2['S99', ]) / 2
  o3 <- ctf(c3, 'subject', 'day', meta, cpus = 1)
  expect_equal(attr(o2, 'factors'), attr(o3, 'factors'), tolerance = 1e-10)
  expect_equal(unclass(o2)[, 1:3], unclass(o3)[, 1:3], tolerance = 1e-10)
  expect_identical(nrow(attr(o2, 'trajectories')), 18L)
  expect_equal(attr(o2, 'trajectories')[1:17, pc], attr(o3, 'trajectories')[pc], tolerance = 1e-10)
  expect_equal(as.matrix(attr(o2, 'dm'))['S1', 'S99'], 0)



  # ====================================================================
  # Filters and settings.
  # ====================================================================

  # A filtered sample is left out (gemelli fails).
  c2 <- counts; c2['S8', ] <- 0; c2['S8', 1:2] <- 1:2
  o2 <- ctf(c2, 'subject', 'day', meta, min_sample_count = 10, cpus = 1)
  expect_identical(plain(o2), plain(ctf(counts[-7, ], 'subject', 'day', meta, cpus = 1)))
  c2['S8', 2] <- 0
  expect_warning(o2 <- ctf(c2, 'subject', 'day', meta, cpus = 1), 'single non-zero feature removed.*S8')
  expect_false('S8' %in% attr(o2, 'trajectories')$sample)
  o2 <- ctf(counts, 'subject', 'day', meta, min_feature_frequency = 80, cpus = 1)
  expect_identical(rownames(attr(o2, 'loadings')), names(which(colMeans(counts > 0) > 0.8)))

  o1 <- ctf(counts, 'subject', 'day', meta, n_axes = 1, cpus = 1)
  expect_identical(dim(o1), c(6L, 1L))
  o2 <- ctf(counts, 'subject', 'day', meta, n_axes = 2, max_iters = 4, max_power_iters = 3, n_starts = 2, cpus = 1)
  expect_identical(dim(o2), c(6L, 2L))    # no third axis of zeros
  expect_identical(attr(o2, 'n_iters'), 4L)
  o2 <- ctf(counts, 'subject', 'day', meta, tol = 0.9, cpus = 1)
  expect_identical(attr(o2, 'n_iters'), 1L)

  # No more subjects than axes: fewer axes, all the components.
  few <- meta$subject %in% sub[1:3]
  expect_warning(o2 <- ctf(counts[few, ], 'subject', 'day', meta, cpus = 1), 'only 2 of the first 3 eigenvalues')
  expect_identical(dim(o2), c(3L, 2L))
  expect_identical(ncol(attr(o2, 'state_loadings')), 3L)



  # ====================================================================
  # Errors.
  # ====================================================================

  expect_error(ctf(counts, states = 'day', data = meta), '`subjects` is required')
  expect_error(ctf(counts, 'subject', data = meta), '`states` is required')
  expect_error(ctf(counts, NULL, 'day', meta), '`subjects` is required')
  expect_error(ctf(counts, 'day', 'day', meta), 'must be different columns')
  expect_error(ctf(counts, 'nope', 'day', meta), 'must be the name of a column')
  expect_error(ctf(counts, 'subject', 'day'), '`data` is not given')
  expect_error(ctf(counts, 1:3, 'day', meta), 'one value per row')
  expect_error(ctf(counts, 'subject', 'day', list(1)), '`data` must be a data frame')
  m2 <- meta; m2$lst <- as.list(1:17)
  expect_error(ctf(counts, 'lst', 'day', m2), '`subjects` must have one value per sample')
  expect_error(ctf(counts, rep('a', 17), meta$day), 'at least two subjects.*only one: .a')
  expect_error(ctf(counts, meta$subject, rep(1, 17)), 'at least two states')
  expect_error(ctf(counts + 1, meta$subject, meta$day, min_sample_count = 1e9), 'No samples are left')
  expect_error(ctf(d$counts + 1, 'subject', 'day', d$meta), 'CTF needs missing values')
  expect_error(ctf((counts > 0) * 5, 'subject', 'day', meta), 'no variation to ordinate')
  expect_error(
    ctf(counts[c(1, 2, 3, 4), 1:3], c('a', 'a', 'b', 'b'), c(1, 2, 1, 2), n_axes = 4),
    '`n_axes` \\(4\\) must be at most the largest')
  expect_error(ctf(counts, 'subject', 'day', meta, n_axes = 11),            '`n_axes` must be')
  expect_error(ctf(counts, 'subject', 'day', meta, max_iters = 0),          '`max_iters` must be')
  expect_error(ctf(counts, 'subject', 'day', meta, max_power_iters = 0),    '`max_power_iters` must be')
  expect_error(ctf(counts, 'subject', 'day', meta, n_starts = 0),           '`n_starts` must be')
  expect_error(ctf(counts, 'subject', 'day', meta, tol = -1),               '`tol` must be')
  expect_error(ctf(counts, 'subject', 'day', meta, min_sample_count = -1),  '`min_sample_count` must be')
  expect_error(ctf(counts, 'subject', 'day', meta, min_feature_count = -1), '`min_feature_count` must be')
  expect_error(ctf(counts, 'subject', 'day', meta, min_feature_frequency = 101), '`min_feature_frequency` must be')



  # mieco_check(), the same before the call.
  good <- list(subjects = 'subject', states = 'day', n_starts = 5)
  bad  <- function (...) tryCatch(mieco_check('ctf', utils::modifyList(good, list(...)), meta), error = function (e) e$arg)
  expect_silent(mieco_check('ctf', good, meta))
  expect_silent(mieco_check('ctf', utils::modifyList(good, list(states = 'group')), meta))   # not only numbers
  expect_identical(bad(n_starts = 0), 'n_starts')
  expect_identical(bad(max_power_iters = 0), 'max_power_iters')
  expect_identical(bad(n_axes = 11), 'n_axes')
  expect_identical(bad(min_feature_frequency = 101), 'min_feature_frequency')
  expect_identical(bad(states = 'nope'), 'states')
  m2 <- meta; m2$one <- 'a'
  expect_error(mieco_check('ctf', list(subjects = 'one', states = 'day'), m2))



  # ====================================================================
  # Plots. Groups per subject, or per sample.
  # ====================================================================

  grp <- c(p01 = 'x', p02 = 'y', p03 = 'x', p04 = 'y', p05 = 'x', p06 = 'y')
  by  <- function (groups, data = NULL) as.character(ord_plot_groups(ord, groups, data)$f)
  expect_identical(by('group', meta), unname(grp))                          # a row per sample
  expect_identical(by('g', data.frame(g = rev(grp))), unname(grp))          # a row per subject
  expect_identical(by(grp[6:1]), unname(grp))                               # by subject
  expect_identical(by(stats::setNames(meta$group, rownames(meta))[17:1]), unname(grp))
  expect_identical(by(meta$group), unname(grp))                             # by sample
  expect_error(by('group', list(1)), '`data` must be a data.frame')
  expect_error(by(c('x', 'y')))

  # Values named by subject are per subject, whatever their number.
  expect_null(ctf_subject_groups(ord, stats::setNames(seq_len(17), c(sub, letters[1:11])), NULL))

  grDevices::pdf(NULL)
  grDevices::dev.control('enable')
  expect_identical(plot_scatter(ord, groups = 'group', data = meta), ord)
  expect_identical(plot_rank(ord), ord)
  expect_identical(plot_curve(ord), ord)
  drawn <- function () unlist(lapply(grDevices::recordPlot()[[1]], function (x) Filter(is.character, as.list(x[[2]]))))
  expect_true(any(grepl('CTF Subject Trajectories', drawn(), fixed = TRUE)))
  expect_identical(plot_curve(ord, groups = 'group', data = meta, axes = 2, legend = 'bottom'), ord)
  expect_identical(plot_curve(ord, groups = seq_len(6), col = 'Viridis'), ord)
  vis <- ctf(counts, meta$subject, visit, cpus = 1)
  expect_identical(plot(vis, type = 'curve', main = 'Visits'), vis)
  expect_true(all(levels(visit) %in% drawn()))
  # The schema lists them, as ctf()'s alone (rpca_joint()'s curve takes none).
  ca <- mieco_schema('plot_curve')$kinds$ord$args
  expect_identical(vapply(ca, `[[`, '', 'name'), c('groups', 'data', 'axes', 'legend', 'col', '...'))
  for (a in ca[1:5]) expect_identical(a$methods, 'ctf', info = a$name)
  expect_null(mieco_schema('plot_scatter')$kinds$ord$args[[1]]$methods)
  expect_identical(mieco_check('plot_curve', list(groups = 'group'), meta, kind = ord), list(groups = 'group'))
  expect_error(plot_curve(ord, axes = 4), 'component number from 1 to 3')
  expect_error(plot_curve(ord, axes = 'PC1'), 'component number')
  invisible(grDevices::dev.off())



  # ====================================================================
  # The power method's factors; threads.
  # ====================================================================

  tab <- .Call(C_rpca_joint_table, counts, 1L, NULL, NULL, 0, 0, 0, 2L, 1L)
  expect_identical(tab$rval, t(counts)[t(counts) > 0])     # the counts, not their rclr
  te  <- ctf_tensor(tab, meta$subject, meta$day, rownames(counts), colnames(counts))
  res <- .Call(C_ctf, te$ei, te$ej, te$ek, te$ev, c(6L, 15L, 3L), 3L, 25L, 25L, 25L, 1e-7, TRUE, 1L)
  expect_identical(res$lambda, fa$lambda)
  expect_equal(c(colSums(res$A0^2), colSums(res$B0^2), colSums(res$C0^2)), rep(1, 9), tolerance = 1e-12)
  expect_identical(length(res$lambda0), 3L)

  big <- repeated(60, 1:4, 250)
  b1  <- ctf(big$counts, 'subject', 'day', big$meta, max_iters = 3, n_starts = 4, cpus = 1)
  b2  <- ctf(big$counts, 'subject', 'day', big$meta, max_iters = 3, n_starts = 4, cpus = 2)
  expect_identical(b1, b2)
  tab <- .Call(C_rpca_joint_table, big$counts, 1L, NULL, NULL, 0, 0, 0, 2L, 1L)
  te  <- ctf_tensor(tab, big$meta$subject, big$meta$day, rownames(big$counts), colnames(big$counts))
  res <- .Call(C_ctf, te$ei, te$ej, te$ek, te$ev, c(60L, 250L, 4L), 3L, 1L, 2L, 2L, 1e-7, FALSE, 2L)
  expect_identical(res$threads, 2L)      # enough work to start them

#})

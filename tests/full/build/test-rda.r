# (Build tier. The validation tier's tests/full/validation/test-rda.r has the rest.)

#test_that("rda", {

  # Inputs and reference results, written by data-raw/expected/rda.r.
  ref <- readRDS(file.path('..', 'expected', 'rda.rds'))

  # Threads: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- if (at_home()) 4L else 2L

  case_formula <- function (cs) {
    rhs <- c(cs$constraints, if (!is.null(cs$conditions)) paste0('Condition(', cs$conditions, ')'))
    if (length(rhs) == 0) return (NULL)
    stats::as.formula(paste('~', paste(rhs, collapse = ' + ')))
  }

  fit_case <- function (cs, cpus = 1, counts = cs$counts, ...) {
    f <- case_formula(cs)
    suppressMessages(if (is.null(f)) {
      rda(counts, norm = cs$norm, pseudocount = cs$pseudocount, scale = cs$scale,
          n_axes = cs$k, cpus = cpus, ...)
    } else {
      rda(counts, data = cs$data, formula = f, norm = cs$norm,
          pseudocount = cs$pseudocount, scale = cs$scale, n_axes = cs$k, cpus = cpus, ...)
    })
  }

  case <- function (name) {
    for (cs in ref$cases) if (cs$name == name) return (cs)
    stop('no case ', name)
  }



  # Result format. ====

  cs  <- case('dune, hellinger, factor + numeric')
  ord <- fit_case(cs)
  expect_true(is.matrix(ord) && is.double(ord))
  expect_identical(
    names(attributes(no_mieco(ord))),
    c('dim', 'dimnames', 'method', 'eig', 'prop', 'trace', 'inertia',
      'constrained_eig', 'r_squared', 'adj_r_squared', 'biplot', 'centroids', 'vif',
      'loadings', 'class') )
  expect_identical(attr(ord, 'method'), 'rda')
  expect_identical(colnames(ord), c('RDA1', 'RDA2', 'RDA3'))
  expect_identical(class(ord), c('mieco', 'matrix', 'array'))

  # Inertia components add up, and R-squared is the constrained share.
  expect_equal(attr(ord, 'trace'), sum(attr(ord, 'inertia')))
  expect_equal(attr(ord, 'r_squared'), attr(ord, 'inertia')[['constrained']] / attr(ord, 'trace'))
  expect_equal(attr(ord, 'adj_r_squared'), 1 - (1 - attr(ord, 'r_squared')) * 19 / 15)

  # Constrained axes, then PCs.
  cs6 <- case('dune, k > constrained axes')
  ord6 <- fit_case(cs6)
  expect_identical(colnames(ord6), c('RDA1', 'RDA2', 'PC1', 'PC2', 'PC3', 'PC4'))
  expect_identical(colnames(attr(ord6, 'loadings')), colnames(ord6))
  expect_true(all(attr(ord6, 'biplot')[, 3:6] == 0))



  # Ways to give the model, as dbrda(). ====

  counts <- cs$counts
  meta   <- cs$data
  one    <- rda(counts, data = meta, formula = ~ Management, norm = 'hellinger', cpus = 1)

  expect_identical(no_mieco(rda(counts, 'Management', meta, norm = 'hellinger', cpus = 1)), no_mieco(one))
  expect_equal(unclass(rda(counts, meta$Management, norm = 'hellinger', cpus = 1))[, ], unclass(one)[, ])

  # vegan's style: the table on the formula's left-hand side.
  expect_identical(no_mieco(rda(counts ~ Management, meta, norm = 'hellinger', cpus = 1)), no_mieco(one))
  expect_identical(no_mieco(rda(counts ~ Management, data = meta, norm = 'hellinger', cpus = 1)), no_mieco(one))
  expect_identical(no_mieco(rda(counts ~ Management + A1, meta, norm = 'hellinger', cpus = 1)), no_mieco(ord))
  expect_error(rda(counts ~ A1, meta, ~ A1), 'The formula comes before the data')
  expect_error(rda(counts ~ A1, data = meta, formula = ~ A1), 'not both')

  # count_ord() passes the same arguments on, and drops `seed`.
  expect_identical(no_mieco(count_ord(counts, 'rda', 'Management', meta, norm = 'hellinger', cpus = 1)), no_mieco(one))
  expect_identical(count_ord(counts, 'tbrda', data = meta, formula = ~ Management, norm = 'hellinger', seed = 1, cpus = 1), one)
  expect_error(dist_ord(bray(counts), 'rda'), 'count_ord')

  # Rows of `data` are matched to the samples by name.
  expect_identical(no_mieco(rda(counts, 'Management', meta[rev(seq_len(nrow(meta))), ], norm = 'hellinger', cpus = 1)), no_mieco(one))

  # Errors in the model.
  expect_error(rda(counts, meta$Managment, meta),         '`groups` is NULL')
  expect_error(rda(counts, NULL, meta),                   '`groups` is NULL')
  expect_error(rda(counts, formula = ~ Management),       '`data` is required')
  expect_error(rda(counts, meta, ~ A1),                   'The formula comes before the data')
  expect_error(rda(counts, 'Management', meta, formula = ~ A1), 'not both')
  expect_error(rda(counts, 'Mangement', meta),            'not one')
  bad <- meta
  bad$A1[3] <- NA
  expect_warning(rda(counts, 'A1', bad), class = 'mieco_na_dropped')

  # Other arguments are validated.
  expect_error(rda(counts, 'A1', meta, n_axes = 0),   '`n_axes`')
  expect_error(rda(counts, 'A1', meta, scale = NA),   '`scale`')
  expect_error(rda(counts, 'A1', meta, norm = 'xyz'), '`norm` must be one of "none", "percent"', fixed = TRUE)
  expect_error(rda(counts, 'A1', meta, cpus = 0),     '`cpus`')
  bc <- counts + 0
  bc[2, 2] <- NA
  expect_error(rda(bc, 'A1', meta), 'NA')
  expect_error(rda(-counts, 'A1', meta, norm = 'hellinger'), 'negative')



  # tb-RDA is db-RDA of the transformed table's Euclidean distances. Every
  # Hellinger distance is below 4, so dbrda()'s eigenvalues and inertia are
  # rda()'s times n - 1, and its scores rda()'s times (n - 1)^(1/4); prop,
  # R-squared and biplot scores are the same. ====

  hd <- euclidean(counts, norm = 'hellinger', cpus = 1)
  expect_true(max(hd) < 4)
  for (f in list(~ Management + A1, ~ Management + Condition(A1))) {
    o1 <- rda(counts, data = meta, formula = f, norm = 'hellinger', n_axes = 5, cpus = 1)
    o2 <- dbrda(hd, data = meta, formula = f, n_axes = 5, cpus = 1)
    lbl <- deparse(f)
    expect_equal(attr(o2, 'constrained_eig'), attr(o1, 'constrained_eig') * 19, tolerance = 1e-10, info = lbl)
    expect_equal(attr(o2, 'eig'),     attr(o1, 'eig') * 19,     tolerance = 1e-10, info = lbl)
    expect_equal(attr(o2, 'trace'),   attr(o1, 'trace') * 19,   tolerance = 1e-12, info = lbl)
    expect_equal(attr(o2, 'inertia'), attr(o1, 'inertia') * 19, tolerance = 1e-10, info = lbl)
    expect_equal(attr(o2, 'prop'),    attr(o1, 'prop'),         tolerance = 1e-10, info = lbl)
    expect_equal(attr(o2, 'r_squared'),     attr(o1, 'r_squared'),     tolerance = 1e-10, info = lbl)
    expect_equal(attr(o2, 'adj_r_squared'), attr(o1, 'adj_r_squared'), tolerance = 1e-10, info = lbl)
    expect_equal(unclass(o2)[, ], unclass(o1)[, ] * 19^0.25, check.attributes = FALSE, tolerance = 1e-8, info = lbl)
    expect_equal(attr(o2, 'biplot'), attr(o1, 'biplot'), check.attributes = FALSE, tolerance = 1e-8, info = lbl)
  }

  # Raw counts' Euclidean distances reach 4, and dbrda() then divides by
  # n - 1 as vegan does: the same eigenvalues as rda().
  ed <- euclidean(counts, cpus = 1)
  expect_true(max(ed) >= 4)
  o1 <- rda(counts, 'Management', meta, cpus = 1)
  o2 <- dbrda(ed, 'Management', meta, cpus = 1)
  expect_equal(attr(o2, 'eig'),   attr(o1, 'eig'),   tolerance = 1e-10)
  expect_equal(attr(o2, 'trace'), attr(o1, 'trace'), tolerance = 1e-12)
  expect_equal(unclass(o2)[, ], unclass(o1)[, ], check.attributes = FALSE, tolerance = 1e-8)


  # Deterministic, for any number of threads. ====


  # A larger, sparse table, where the products run in several blocks.
  set.seed(7)
  nb   <- 300
  bigc <- matrix(rpois(nb * 150, 2) * rbinom(nb * 150, 1, 0.2), nb, 150,
                 dimnames = list(paste0('S', 1:nb), paste0('F', 1:150)))
  bigm <- data.frame(row.names = rownames(bigc), g = rep(letters[1:3], each = 100), x = rnorm(nb))
  ob   <- rda(bigc, data = bigm, formula = ~ g + Condition(x), norm = 'hellinger', n_axes = 6, cpus = 1)
  expect_identical(colnames(ob), c('RDA1', 'RDA2', paste0('PC', 1:4)))
  expect_identical(rda(bigc, data = bigm, formula = ~ g + Condition(x), norm = 'hellinger', n_axes = 6, cpus = max_cpus), ob)

  # Unconstrained axes are orthogonal to the constraints, the conditions and
  # the ones vector.
  des <- cbind(1, model.matrix(~ g + x, bigm)[, -1])
  des <- des / rep(sqrt(colSums(des ^ 2)), each = nrow(des))
  pcs <- unclass(ob)[, 3:6]
  pcs <- pcs / rep(sqrt(colSums(pcs ^ 2)), each = nrow(pcs))
  expect_true(max(abs(crossprod(des, pcs))) < 1e-10)



  # Aliased (redundant) constraints are dropped with a message. ====

  cs  <- case('dune, hellinger, factor + numeric')
  dat <- cbind(cs$data, A1x2 = 2 * cs$data$A1)
  expect_message(o2 <- rda(cs$counts, data = dat, formula = ~ Management + A1 + A1x2, norm = 'hellinger', cpus = 1), 'linear combinations')
  o1 <- fit_case(cs)
  expect_equal(unclass(o2)[, ], unclass(o1)[, ])
  expect_identical(rownames(attr(o2, 'biplot')), rownames(attr(o1, 'biplot')))



  # Edge cases. ====

  # A constant feature and an all-zero feature: loadings of 0 with scale.
  cc <- cbind(counts, Const = 3, Zero = 0)
  os <- rda(cc, 'Management', meta, scale = TRUE, cpus = 1)
  expect_true(all(attr(os, 'loadings')[c('Const', 'Zero'), ] == 0))
  expect_equal(attr(os, 'trace'), ncol(counts))
  expect_equal(unclass(os)[, ], unclass(rda(counts, 'Management', meta, scale = TRUE, cpus = 1))[, ], tolerance = 1e-12)

  # A singleton level.
  m1 <- meta
  m1$Management <- as.character(m1$Management)
  m1$Management[1] <- 'ZZ'
  o1 <- rda(counts, 'Management', m1, norm = 'hellinger', cpus = 1)
  expect_identical(ncol(o1), 3L)
  expect_true('ManagementZZ' %in% rownames(attr(o1, 'centroids')))
  expect_true(all(is.finite(unclass(o1))))

  # Three samples.
  o3 <- suppressWarnings(rda(counts[1:3, ], c(1, 2, 4), norm = 'hellinger', n_axes = 3, cpus = 1))
  expect_identical(colnames(o3), c('RDA1', 'PC1'))
  expect_equal(attr(o3, 'trace'), sum(attr(o3, 'eig')))

  # Two samples: a saturated model.
  o2 <- suppressWarnings(rda(counts[1:2, ], c(1, 2), cpus = 1))
  expect_identical(colnames(o2), 'RDA1')
  expect_equal(attr(o2, 'r_squared'), 1)
  expect_true(all(attr(o2, 'inertia') >= 0))

  # One sample: no axes.
  o1 <- rda(counts[1, , drop = FALSE], cpus = 1)
  expect_identical(dim(o1), c(1L, 0L))
  expect_identical(dim(attr(o1, 'loadings')), c(ncol(counts), 0L))

  # One feature: one constrained axis (the fitted values) and one
  # unconstrained (the residuals).
  expect_warning(of <- rda(counts[, 1, drop = FALSE], 'A1', meta, cpus = 1), '`n_axes` reduced from 3 to 2')
  expect_identical(colnames(of), c('RDA1', 'PC1'))
  expect_equal(sum(attr(of, 'eig')), attr(of, 'trace'))

  # Constraints entirely within the conditions leave only PCs.
  expect_message(oc <- rda(counts, data = meta, formula = ~ A1 + Condition(A1), n_axes = 2, cpus = 1), 'linear combinations')
  expect_identical(colnames(oc), c('PC1', 'PC2'))
  expect_equal(attr(oc, 'inertia')[['constrained']], 0)

  # Unnamed samples and features.
  ou <- rda(unname(counts), meta$Management, cpus = 1)
  expect_null(rownames(ou))
  expect_null(rownames(attr(ou, 'loadings')))

#})

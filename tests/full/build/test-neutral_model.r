# (Build tier. The validation tier's tests/full/validation/test-neutral_model.r has the rest.)

# neutral_model(): Sloan et al.'s (2006) neutral community model.
#
# References (data-raw/expected/neutral_model.py and .r, folded into
# expected/neutral_model.rds):
#   * neufit (neufit.py, BSD-2), run as is on five tables: its m (lmfit, so
#     only to its stopping tolerance), R^2, standard error, predictions and
#     Wilson bands;
#   * a 40-digit mpmath reference for the least-squares m and its profile
#     interval (unbounded m);
#   * Burns et al.'s code, through iCAMP::snm() and tyRa's fit_sncm() (run,
#     never read): m, its confint() interval, R^2, RMSE, AIC and BIC of the
#     neutral, binomial and Poisson models, predictions and bands;
#   * statsmodels' and Hmisc's Wilson intervals at the edges.

E <- readRDS(file.path('..', 'expected', 'neutral_model.rds'))
q   <- function (expr) suppressWarnings(expr)
A   <- function (x, nm) attr(x, nm, exact = TRUE)

if (requireNamespace('Matrix', quietly = TRUE)) {
  if (utils::packageVersion("Matrix") >= "1.4.2") {
    COMPRESSED <- "CsparseMatrix"
  } else {
    COMPRESSED <- "dgCMatrix"
  }
}


#--------------------------------------------------
# Draws from the model: m is recovered, and the interval covers it in most
# replicates (it assumes equal variances, so less often than 95%).
#--------------------------------------------------
set.seed(20261124)
hits <- 0L; ms <- numeric(0)
for (rep in 1:20) {
  p   <- stats::rgamma(60, 0.3); p <- p / sum(p)
  x   <- matrix(stats::rbeta(60 * 30, 1000 * 0.05 * p, 1000 * 0.05 * (1 - p)), 60)
  occ <- rowMeans(x > 1e-3)
  k   <- occ > 0
  o   <- order(p[k])
  f   <- q(mieco:::neutral_fit(p[k][o], occ[k][o], 1000, 30L, 0.95))
  ms  <- c(ms, f$m)
  hits <- hits + (f$m_lower <= 0.05 && f$m_upper >= 0.05)
}


#--------------------------------------------------
# Input types, margin, threads.
#--------------------------------------------------
x    <- E$tables$dm
base <- neutral_model(x, cpus = 1L)
if (requireNamespace('Matrix', quietly = TRUE)) {
  expect_identical(neutral_model(as(as(x * 1.0, 'CsparseMatrix'), COMPRESSED), cpus = 2L), base)
  expect_identical(no_mieco(neutral_model(Matrix::t(as(as(x * 1.0, 'CsparseMatrix'), COMPRESSED)), margin = 2L, cpus = 3L)), no_mieco(base))
}
if (requireNamespace('slam', quietly = TRUE))
  expect_identical(neutral_model(slam::as.simple_triplet_matrix(x), cpus = 2L), base)

# Threads: a table large enough to start them, by group, with a pool.
set.seed(1)
big <- matrix(stats::rpois(300 * 1000, 2), 300, 1000)


#--------------------------------------------------
# The result.
#--------------------------------------------------
r <- neutral_model(E$tables$sim)
expect_identical(A(r, '.mieco')$plots, c('neutral', 'binomial'))


#--------------------------------------------------
# pool.
#--------------------------------------------------
x  <- E$tables$dm
pl <- E$tables$pool
expect_error(neutral_model(x, pool = pl[, !colnames(pl) %in% c('F1', 'F2')]), "2 features in `counts` are not in `pool`: 'F1', 'F2'")
expect_error(neutral_model(unname(x), pool = unname(pl)), '`pool` has 150 features, but `counts` has 110')
expect_error(neutral_model(x, pool = pl / 2), '`pool` must be counts')
expect_error(neutral_model(x, pool = pl * 0L), '`pool` is empty')
expect_error(neutral_model(x, pool = 'a'), '`pool`')


#--------------------------------------------------
# groups.
#--------------------------------------------------
x   <- E$tables$sim
grp <- rep(c('b', 'a'), 25)
rg  <- neutral_model(x, groups = grp)

# Factor levels keep their order; from `data`; NA groups are left out.
meta <- data.frame(hab = factor(grp, levels = c('b', 'a')), row.names = rownames(x))
rf   <- neutral_model(x, 'hab', meta)
expect_identical(neutral_model(x[50:1, ], 'hab', meta), rf)

expect_error(neutral_model(x, groups = c('a', rep('b', 49))), "at least 2 samples in group 'a', but there is 1")


#--------------------------------------------------
# Warnings and errors.
#--------------------------------------------------
x <- E$tables$sim
expect_error(neutral_model(-x), 'negative')
y <- x * 1.0; y[1, 1] <- NA
expect_error(neutral_model(y), 'NA')
expect_error(neutral_model(x * 0L), 'Every sample in `counts` is empty')
expect_error(neutral_model(x, conf_level = 1), '`conf_level`')
expect_error(neutral_model(x, data = 1:3), '`data` must be a data.frame')

# One feature with counts: no fit.
y <- matrix(0L, 5, 4); y[, 1] <- 100L
expect_error(neutral_model(y), 'at least 2 features with counts, but there is 1')
expect_warning(neutral_model(E$tables$uneven, groups = rep(1:2, 15)), "groups '1', '2' have different totals")

# Empty samples are left out.
y <- x; y[2, ] <- 0L
expect_warning(ry <- neutral_model(y), "Left out 1 sample with no counts: 'sample_2'")

# Every feature in every sample: R^2 undefined, m not identifiable.
y <- matrix(c(500L, 300L, 200L), 10, 3, byrow = TRUE)

# Two features: an interval that may be unbounded.
y <- matrix(0L, 5, 3); y[, 1] <- c(100L, 100L, 99L, 99L, 100L); y[, 2] <- c(0L, 0L, 1L, 1L, 0L)


#--------------------------------------------------
# Printing and plots.
#--------------------------------------------------
r   <- neutral_model(E$tables$sim)

drawn <- function (x, ...) {
  v <- withVisible(plot(x, ...))
  identical(v$value, x) && !v$visible
}
grDevices::pdf(NULL)
expect_true(drawn(rg, group = 2:1, type = 'binomial'))
expect_error(plot(r, 'nope'))
expect_error(mieco:::plot_mieco_neutral_model(r, 'nope'), "'arg' should be one of")
expect_true(identical(withVisible(plot_binomial(r))$value, r))
expect_true(identical(withVisible(plot_neutral(rg, group = 'a'))$value, rg))
expect_error(plot_breadth(r), 'cannot draw')
expect_error(plot(r, group = 'a'), 'only for a result made with `groups`')
expect_error(plot(rg, group = 'z'), "`group` must name groups of `x`: 'a', 'b'")
y <- r; attr(y, 'm') <- NULL
expect_error(plot(y), 'lost the attributes')
expect_error(plot(r[0, ]), 'no rows')
expect_error(plot(r, legend = 'middle'), '`legend`')
grDevices::dev.off()

# The title: "Neutral Community Model" (with groups, and the group), from
# the recorded display list.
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
expect_identical(mieco:::neutral_model_label(r)[[1]], 'Neutral Community Model')

  # -----------------------------------------------------------------------
  # Logical counts, a pool with duplicate names, m at the edge of the
  # search interval, and print() without a fit.
  # -----------------------------------------------------------------------

  set.seed(1)
  xp <- matrix(stats::rpois(20 * 8, 5), 20, 8, dimnames = list(NULL, paste0('f', 1:8)))
  xp[cbind(1:8, 1:8)] <- 0
  expect_identical(
    suppressWarnings(neutral_model(xp > 0, cpus = 1L)),
    suppressWarnings(neutral_model((xp > 0) * 1, cpus = 1L)) )
  pool <- xp[1:3, ]
  colnames(pool)[2] <- 'f1'
  expect_error(neutral_model(xp, pool = pool), '`pool` has duplicate feature names')

  # Every feature in every sample (presence only): the fit improves without
  # end as m grows.
  set.seed(1)

  # -----------------------------------------------------------------------
  # More edges: groups and empty samples, pools of each type, and the fit
  # of m (two equal minima; at the lower edge).
  # -----------------------------------------------------------------------

  x   <- E$tables$sim
  grp <- rep(c('b', 'a'), 25)
  # `data` without row names: matched by position.
  expect_identical(no_mieco(neutral_model(x, 'hab', data.frame(hab = grp))), no_mieco(neutral_model(x, groups = grp)))

  # Two empty samples, unnamed; a group left with none.
  y <- unname(x); y[1:2, ] <- 0L
  expect_error(
    suppressWarnings(neutral_model(y, groups = rep(c('a', 'b'), c(2, 48)))),
    "at least 2 samples in group 'a', but there are none" )

  # A pool where none of the features of `counts` has counts.
  pz <- matrix(0L, 1, ncol(x) + 1, dimnames = list(NULL, c(colnames(x), 'zz')))
  pz[1, 'zz'] <- 10L
  expect_error(neutral_model(x, pool = pz), 'at least 2 features with counts, but there are none')

  # Pools as sparse matrices; one feature missing from the pool.
  x  <- E$tables$dm
  pl <- E$tables$pool
  rp <- neutral_model(x, pool = pl)
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(neutral_model(x, pool = Matrix::Matrix(pl, sparse = TRUE)), rp)
  if (requireNamespace('slam', quietly = TRUE))
    expect_identical(neutral_model(x, pool = slam::as.simple_triplet_matrix(pl)), rp)
  expect_error(neutral_model(x, pool = pl[, colnames(pl) != 'F1']), "1 feature in `counts` is not in `pool`: 'F1'")

  # Two features with the same p below the detection limit, whose curve
  # rises and falls in m: their mean occurrence is met at two m's that fit
  # equally well.
  y <- matrix(0L, 100, 3, dimnames = list(NULL, c('f1', 'f2', 'f3')))
  y[1, 1] <- 1L; y[1:3, 2] <- 1L
  y[, 3] <- 1000L - rowSums(y)
  pz <- matrix(c(1L, 1L, 0L, 9998L), 1, 4, dimnames = list(NULL, c('f1', 'f2', 'f3', 'f4')))
  expect_warning(neutral_model(y, pool = pz, cpus = 1L), 'more than one minimum in m')

  # Occurrences below the pool's abundances: the fit improves as m falls.
  y <- matrix(0L, 10, 3, dimnames = list(NULL, c('f1', 'f2', 'f3')))
  y[1, 1] <- 100L; y[2, 2] <- 100L; y[3:10, 3] <- 100L
  pz <- matrix(c(45L, 45L, 1L, 9L), 1, 4, dimnames = list(NULL, c('f1', 'f2', 'f3', 'f4')))
  expect_warning(r <- neutral_model(y, pool = pz, cpus = 1L), 'keeps improving as m falls')

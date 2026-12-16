# Writes tests/full/expected/ord_surface.rds: inputs and vegan::ordisurf()
# results for test-ord_surface.r, so that the tests need no reference
# package.
#
# Run from the package root, with mieco installed:
#   Rscript data-raw/expected/ord_surface.r
#
# vegan is GPL: only its outputs (and its documentation, ?ordisurf) are
# used, never its source. Generated with vegan 2.7.8 and mgcv 1.9.1, on
# R 4.3.3. vegan is given the coordinates of mieco's ordinations (a plain
# matrix), so that any difference comes from ord_surface(), not from the
# ordination.
#
# Each case holds:
#   name      A label.
#   coords    The samples x axes coordinates given to both (row names are
#             the samples).
#   y         The variable, named by sample.
#   args      ord_surface()'s arguments besides `ord` and `y` (`family` as
#             a name, `weights` as values named by sample).
#   expected  vegan's results: `grid` (x, y, z), `fitted` (one per sample,
#             NA for those left out), and from summary.gam() of its fit,
#             `edf`, `ref_df`, `stat` and `stat_name` ('F' or 'Chi.sq'),
#             `p_value` (NA for the trend surfaces, which have no smooth),
#             `r_sq`, `dev_expl`, `n`; and `score` (gcv.ubre) and `scale`.
#
# The script ends by fitting every case with mieco and printing the largest
# differences.

suppressPackageStartupMessages({
  library(vegan)
  library(mieco)
})
cat('vegan', format(packageVersion('vegan')), ' mgcv', format(packageVersion('mgcv')),
    ' mieco', format(packageVersion('mieco')), ' ', R.version.string, '\n\n')

data(varespec, varechem)
vare <- as.matrix(varespec)

# mieco's ordinations.
pc   <- pcoa(bray(vare), n_axes = 3)
pc_x <- unclass(pc)
attributes(pc_x) <- list(dim = dim(pc), dimnames = dimnames(pc))

ir   <- nmds(bray(as.matrix(iris[, 1:4])), seed = 1)
ir_x <- unclass(ir)
attributes(ir_x) <- list(dim = dim(ir), dimnames = list(sprintf('s%03d', 1:150), colnames(ir)))

named <- function (v, nms) { names(v) <- nms; v }
bare  <- named(varechem$Baresoil, rownames(vare))

# A diamond of samples: the grid has points on every edge of the hull.
diamond <- rbind(c(0.5, 0), c(1, 0.5), c(0.5, 1), c(0, 0.5),
                 cbind(rep(c(0.35, 0.45, 0.55, 0.65), 5), rep(c(0.35, 0.42, 0.5, 0.58, 0.65), each = 4)))
dimnames(diamond) <- list(sprintf('d%02d', seq_len(nrow(diamond))), c('Dim1', 'Dim2'))
d_y <- named(round(2 * diamond[, 1] + diamond[, 2] + sin(7 * seq_len(nrow(diamond))) / 10, 6),
             rownames(diamond))

# 2500 distinct positions: mgcv builds the thin plate basis from a
# subsample of 2000 of them.
big   <- cbind(sin(1:2500 * 0.37), cos(1:2500 * 1.13) + (1:2500) / 5000)
dimnames(big) <- list(sprintf('b%04d', 1:2500), c('Dim1', 'Dim2'))
big_y <- named(round(big[, 1] + big[, 2]^2 + sin(1:2500), 8), rownames(big))

na_bare <- bare
na_bare[c(3, 17)] <- NA

cases <- list(
  list(name = 'default', coords = pc_x, y = bare, args = list()),
  list(name = 'GCV.Cp, select = FALSE', coords = pc_x, y = bare,
       args = list(method = 'GCV.Cp', select = FALSE)),
  list(name = 'REML, select = FALSE', coords = pc_x, y = bare, args = list(select = FALSE)),
  list(name = 'ML', coords = pc_x, y = bare, args = list(method = 'ML')),
  list(name = 'te, k = 4', coords = pc_x, y = bare, args = list(isotropic = FALSE, n_knots = 4L)),
  list(name = 'te, cr, k = c(3, 4)', coords = pc_x, y = bare,
       args = list(isotropic = FALSE, bs = 'cr', n_knots = c(3L, 4L))),
  list(name = 'ts', coords = pc_x, y = bare, args = list(bs = 'ts')),
  list(name = 'ds', coords = pc_x, y = bare, args = list(bs = 'ds')),
  list(name = 'fx, k = 4', coords = pc_x, y = bare, args = list(fx = TRUE, select = FALSE, n_knots = 4L)),
  list(name = 'quasipoisson', coords = pc_x, y = named(varespec$Cladarbu, rownames(vare)),
       args = list(family = 'quasipoisson')),
  list(name = 'poisson', coords = pc_x, y = named(round(varespec$Cladarbu), rownames(vare)),
       args = list(family = 'poisson')),
  list(name = 'binomial', coords = pc_x, y = named(as.numeric(varespec$Dicrsp > 0), rownames(vare)),
       args = list(family = 'binomial')),
  list(name = 'weights', coords = pc_x, y = bare,
       args = list(weights = named(rowSums(vare), rownames(vare)))),
  list(name = 'NA in y', coords = pc_x, y = na_bare, args = list()),
  list(name = 'axes 1 and 3', coords = pc_x, y = named(varechem$pH, rownames(vare)),
       args = list(axes = c(1L, 3L))),
  list(name = 'n_grid = 15', coords = pc_x, y = bare, args = list(n_grid = 15L)),
  list(name = 'plane (n_knots = 0)', coords = pc_x, y = bare, args = list(n_knots = 0L)),
  list(name = 'plane (n_knots = 1)', coords = pc_x, y = bare, args = list(n_knots = 1L)),
  list(name = 'quadratic (n_knots = 2)', coords = pc_x, y = bare, args = list(n_knots = 2L)),
  list(name = 'iris NMDS', coords = ir_x, y = named(iris$Petal.Width, rownames(ir_x)), args = list()),
  list(name = 'diamond hull', coords = diamond, y = d_y, args = list(n_grid = 9L)),
  list(name = '2500 positions', coords = big, y = big_y, args = list()) )


# vegan's call for a case: ordisurf()'s names, and only the arguments the
# case gives (vegan treats `fx` given at all, even FALSE, as asking for
# fixed degrees of freedom: an error with its default select = TRUE).
VEGAN_NAMES <- c(axes = 'choices', n_knots = 'knots', family = 'family',
                 isotropic = 'isotropic', bs = 'bs', fx = 'fx', weights = 'w',
                 n_grid = 'npoints', select = 'select', method = 'method')
vegan_fit <- function (cs) {
  a <- cs$args
  if (!is.null(a$weights)) a$weights <- unname(a$weights)
  names(a) <- VEGAN_NAMES[names(a)]
  do.call(ordisurf, c(list(cs$coords, unname(cs$y)), a, list(plot = FALSE)))
}

for (i in seq_along(cases)) {
  cs  <- cases[[i]]
  fit <- vegan_fit(cs)
  sm  <- summary(fit)
  st  <- sm$s.table
  n0  <- nrow(cs$coords)
  fv  <- rep(NA_real_, n0)
  fv[!is.na(cs$y)] <- fitted(fit)
  cases[[i]]$expected <- list(
    grid      = fit$grid,
    fitted    = named(fv, rownames(cs$coords)),
    edf       = if (is.null(st)) NA_real_ else st[1, 'edf'],
    ref_df    = if (is.null(st)) NA_real_ else st[1, 'Ref.df'],
    stat      = if (is.null(st)) NA_real_ else st[1, 3],
    stat_name = if (is.null(st)) NA_character_ else colnames(st)[3],
    p_value   = if (is.null(st)) NA_real_ else st[1, 'p-value'],
    r_sq      = sm$r.sq,
    dev_expl  = sm$dev.expl,
    score     = as.numeric(fit$gcv.ubre),
    scale     = sm$scale,
    n         = sm$n,
    formula   = paste(deparse(formula(fit), width.cutoff = 500L), collapse = ' ') )
  cat(sprintf('%-26s %s\n', cs$name, cases[[i]]$expected$formula))
}

# The large case's coordinates and variable are rebuilt by the tests
# (as above) rather than stored.
big_case <- which(vapply(cases, `[[`, '', 'name') == '2500 positions')
cases[[big_case]]$coords <- NULL
cases[[big_case]]$y      <- NULL

saveRDS(
  list(cases = cases, pcoa = pc_x, versions = c(
    vegan = format(packageVersion('vegan')), mgcv = format(packageVersion('mgcv')))),
  file.path('tests', 'full', 'expected', 'ord_surface.rds'), version = 2 )


#------------------------------------------------------------------------------
# mieco against vegan, case by case: the largest relative differences.
#------------------------------------------------------------------------------
cases[[big_case]]$coords <- big
cases[[big_case]]$y      <- big_y
rel <- function (a, b) {
  ok <- !is.na(a) & !is.na(b)
  if (!any(ok)) return (0)
  max(abs(a[ok] - b[ok]) / pmax(abs(b[ok]), 1e-8))
}
cat('\nLargest differences, mieco against vegan (relative, absolute below 1e-8):\n')
worst <- 0
for (cs in cases) {
  ex <- cs$expected
  r  <- suppressWarnings(do.call(ord_surface, c(list(cs$coords, cs$y), cs$args)))
  g  <- attr(r, 'grid')[[1]]
  st <- if (identical(ex$stat_name, 'Chi.sq')) r$chisq else r$F
  d  <- c(
    grid_xy   = max(rel(g$x, ex$grid$x), rel(g$y, ex$grid$y)),
    grid_z    = rel(g$z, ex$grid$z),
    na_match  = if (identical(is.na(g$z), is.na(ex$grid$z))) 0 else Inf,
    fitted    = rel(attr(r, 'fitted')[, 1], ex$fitted),
    edf       = rel(r$edf, ex$edf),
    ref_df    = rel(r$ref_df, ex$ref_df),
    stat      = rel(st, ex$stat),
    p_value   = rel(r$p_value, ex$p_value),
    r_sq      = rel(r$adj_r_squared, ex$r_sq),
    dev_expl  = rel(r$dev_explained, ex$dev_expl),
    score     = rel(r$score, ex$score),
    scale     = rel(r$scale, ex$scale),
    n         = abs(r$n - ex$n) )
  worst <- max(worst, d)
  cat(sprintf('%-26s %9.2e  (worst: %s)\n', cs$name, max(d), names(d)[which.max(d)]))
}
cat(sprintf('\nOverall: %.2e\n', worst))

# Writes tests/full/expected/coinertia.rds: inputs and reference results
# for tests/full/{build,validation}/test-coinertia.r, so that the tests
# need no reference package.
#
# Run from the package root:
#
#     Rscript data-raw/expected/coinertia.r      # writes the Python inputs
#     python data-raw/expected/coinertia.py      # hoggorm's and scikit-learn's outputs
#     Rscript data-raw/expected/coinertia.r      # folds them in
#
# ade4, vegan and FactoMineR are GPL: only their outputs are used, never
# their source. Generated with ade4 1.7-24, vegan 2.7.8 and FactoMineR
# 2.18; hoggorm 0.13.3 (BSD-2) and scikit-learn 1.10.0 (BSD-3).
#
# Tables: vegan's varespec (24 samples x 44 lichen and plant species) and
# varechem (14 soil variables), and a simulated pair with more columns
# than samples (30 samples, 60 and 40 columns), sharing two directions.
#
# Each case holds:
#   x, y            The names of the two tables (in `tables`), or "bray"
#                   or "euclid" for distances of one (in `dists`).
#   x_method, y_method   coinertia()'s analyses.
#   ade4            ade4::coinertia() of the matching dudi objects
#                   (dudi.pca(scale =), dudi.coa(), dudi.pco(); with a
#                   CA, the other analysis takes its row weights), with
#                   nf = 3: eig (all), RV, lX, lY, c1, l1 (3 axes), and
#                   summary()'s EigDec, InerX and InerY.
#
# `rtest`: ade4::RV.rtest() of the PCA case of varespec and varechem
# (scaled), with 9999 repetitions: its observed RV, p-value, and the mean
# and sd of its simulated values (its permutations come from R's random
# number generator, so the tests compare these statistically).
#
# `coeffrv`: FactoMineR::coeffRV() of the centred tables of each pair.
#
# `python`: hoggorm's RVcoeff() of the centred (and scaled) tables, and
# scikit-learn's PLSSVD(scale = FALSE) of the centred tables: x_weights,
# y_weights and the transformed scores, 3 components.

suppressMessages({
  library(ade4)
  library(vegan)
})

dir <- file.path('data-raw', 'expected', 'coinertia')
dir.create(dir, showWarnings = FALSE)

data(varespec)
data(varechem)

set.seed(115)
n  <- 30
z  <- matrix(rnorm(n * 2), n, 2)
sx <- matrix(rnorm(n * 60), n, 60) + z %*% matrix(rnorm(2 * 60), 2, 60)
sy <- matrix(rnorm(n * 40), n, 40) + z %*% matrix(rnorm(2 * 40), 2, 40)
dimnames(sx) <- list(paste0('S', 1:n), paste0('x', 1:60))
dimnames(sy) <- list(paste0('S', 1:n), paste0('y', 1:40))
sx <- round(sx, 4)
sy <- round(sy, 4)

tables <- list(
  varespec = as.matrix(varespec),
  varechem = as.matrix(varechem),
  sim_x    = sx,
  sim_y    = sy )

dists <- list(
  bray   = vegdist(varespec, 'bray'),
  euclid = dist(scale(varechem)) )


#--------------------------------------------------------
# The dudi of each side: `w` the row weights of the other
# side's CA, or NULL.
#--------------------------------------------------------
dudi <- function (name, method, w = NULL) {
  if (method %in% c('pca', 'pca_scaled')) {
    df <- as.data.frame(tables[[name]])
    if (is.null(w)) w <- rep(1, nrow(df)) / nrow(df)
    return (dudi.pca(df, row.w = w, scale = method == 'pca_scaled', scannf = FALSE, nf = 3))
  }
  if (method == 'ca')
    return (dudi.coa(as.data.frame(tables[[name]]), scannf = FALSE, nf = 3))
  d <- dists[[name]]
  if (is.null(w)) w <- rep(1, attr(d, 'Size')) / attr(d, 'Size')
  suppressWarnings(dudi.pco(d, row.w = w, scannf = FALSE, nf = 3))
}

cases <- list(
  list(x = 'varespec', y = 'varechem', x_method = 'pca',        y_method = 'pca_scaled'),
  list(x = 'varespec', y = 'varechem', x_method = 'pca',        y_method = 'pca'),
  list(x = 'varespec', y = 'varechem', x_method = 'ca',         y_method = 'pca_scaled'),
  list(x = 'varechem', y = 'varespec', x_method = 'pca_scaled', y_method = 'ca'),
  list(x = 'bray',     y = 'varechem', x_method = 'pcoa',       y_method = 'pca_scaled'),
  list(x = 'varespec', y = 'euclid',   x_method = 'ca',         y_method = 'pcoa'),
  list(x = 'sim_x',    y = 'sim_y',    x_method = 'pca',        y_method = 'pca'),
  list(x = 'sim_x',    y = 'sim_y',    x_method = 'pca_scaled', y_method = 'pca_scaled') )

for (i in seq_along(cases)) {
  cs <- cases[[i]]
  if (cs$x_method == 'ca') {
    dx <- dudi(cs$x, 'ca')
    dy <- dudi(cs$y, cs$y_method, dx$lw)
  } else if (cs$y_method == 'ca') {
    dy <- dudi(cs$y, 'ca')
    dx <- dudi(cs$x, cs$x_method, dy$lw)
  } else {
    dx <- dudi(cs$x, cs$x_method)
    dy <- dudi(cs$y, cs$y_method)
  }
  ci <- ade4::coinertia(dx, dy, scannf = FALSE, nf = 3)
  invisible(utils::capture.output(sm <- summary(ci)))
  m3 <- function (m) { m <- as.matrix(m)[, 1:3]; dimnames(m) <- NULL; m }
  cases[[i]]$ade4 <- list(
    eig  = ci$eig, RV = ci$RV,
    lX   = m3(ci$lX), lY = m3(ci$lY), c1 = m3(ci$c1), l1 = m3(ci$l1),
    eigdec = unname(as.matrix(sm$EigDec)),
    inerx  = unname(sm$InerX[, 'ratio']),
    inery  = unname(sm$InerY[, 'ratio']) )
}


#--------------------------------------------------------
# RV.rtest() and coeffRV().
#--------------------------------------------------------
set.seed(1)
rt <- RV.rtest(as.data.frame(scale(varespec, scale = FALSE)), as.data.frame(scale(varechem)), nrepet = 9999)
rtest <- list(obs = rt$obs, p_value = rt$pvalue, mean = unname(rt$expvar[['Expectation']]), sd = sqrt(unname(rt$expvar[['Variance']])))

coeffrv <- c(
  vare = FactoMineR::coeffRV(scale(varespec, scale = FALSE), scale(varechem, scale = FALSE))$rv,
  sim  = FactoMineR::coeffRV(scale(sx, scale = FALSE), scale(sy, scale = FALSE))$rv )


#--------------------------------------------------------
# Inputs for Python, and its outputs if already computed.
#--------------------------------------------------------
for (nm in names(tables))
  write.csv(format(tables[[nm]], digits = 17), file.path(dir, paste0(nm, '.csv')))

read_py <- function (f) {
  f <- file.path(dir, f)
  if (file.exists(f)) unname(as.matrix(read.csv(f, check.names = FALSE)))
}
python <- list(
  rv          = if (file.exists(file.path(dir, 'hoggorm_rv.csv')))
                  read.csv(file.path(dir, 'hoggorm_rv.csv'), stringsAsFactors = FALSE),
  pls_x_weights = read_py('plssvd_x_weights.csv'),
  pls_y_weights = read_py('plssvd_y_weights.csv'),
  pls_x_scores  = read_py('plssvd_x_scores.csv'),
  pls_y_scores  = read_py('plssvd_y_scores.csv') )

saveRDS(
  object = list(
    tables   = tables,
    dists    = dists,
    cases    = cases,
    rtest    = rtest,
    coeffrv  = coeffrv,
    python   = python,
    versions = list(
      ade4       = as.character(packageVersion('ade4')),
      vegan      = as.character(packageVersion('vegan')),
      FactoMineR = as.character(packageVersion('FactoMineR')),
      hoggorm    = '0.13.3',
      sklearn    = '1.10.0' ) ),
  file     = 'tests/full/expected/coinertia.rds',
  version  = 2 )

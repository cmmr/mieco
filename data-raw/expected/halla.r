# Writes tests/full/expected/halla.rds: inputs and reference results for
# the tests of halla(), so that the tests need no reference package.
#
# Run from the package root, with mieco installed (for normalize() only):
#
#     Rscript data-raw/expected/halla.r     # writes the R-made inputs
#     python data-raw/expected/halla.py     # HAllA's and SciPy's outputs
#     Rscript data-raw/expected/halla.r     # folds them in
#
# HAllA 0.8.40 is MIT, SciPy 1.18.1 BSD-3: see halla.py for what each run
# does and the versions.
#
# Inputs (data-raw/expected/halla/, samples in rows):
#   syn_x, syn_y    HAllA's synthetic generator: 50 samples, 30 x 30
#                   features in 3 blocks (written by halla.py).
#   syn2_x, syn2_y  Likewise, 60 samples, 40 x 20 features in 4 blocks,
#                   more noise.
#   taxa_x          Relative abundances (mieco::normalize(counts,
#                   'percent')) of 40 samples x 30 negative-binomial taxa
#                   with many zeros: taxa 1-6 follow a latent factor f1,
#                   taxa 7-12 a factor f2; taxon 30 is all zero (constant,
#                   so HAllA drops it).
#   taxa_y          15 metabolites: 1-5 follow f1, 6-9 follow -f2, 10-14
#                   noise; 15 takes one value in 37 of 40 samples (dropped
#                   with max_freq 0.9).
#   meta_y          6 clinical variables: age (follows f1), bmi (4 NAs),
#                   sex (0/1), crp (follows f2; 3 NAs), score (1 to 5; 2
#                   NAs, another pattern), noise.
#
# The fixture `halla.rds`: `inputs` (the tables, samples x features),
# `runs` (for each run of halla.py: `x`, `y` (input names), `args` (the
# arguments of halla() that mean HAllA's), `kept` (kept features, list(x,
# y)), `assoc` (data frame i, j, similarity, p_value, q_value, reject;
# x-major),
# `xlink`, `ylink` (SciPy linkage matrices, 0-based ids), `blocks` (data
# frame: x, y (list columns of names, tree order), q)), and `ties`
# (`d`, a list of distance vectors; `link`, their linkage matrices by
# method).

suppressPackageStartupMessages(library(mieco))

dir <- file.path('data-raw', 'expected', 'halla')
dir.create(dir, showWarnings = FALSE)

hex_write <- function (m, file) {
  v <- sprintf('%a', m)
  v[is.na(m)] <- 'NA'
  v <- matrix(v, nrow(m), ncol(m))
  lines <- c(paste(c('', colnames(m)), collapse = ','),
             paste(rownames(m), apply(v, 1, paste, collapse = ','), sep = ','))
  writeLines(lines, file.path(dir, file))
}

hex_read <- function (file) {
  d <- utils::read.csv(file.path(dir, file), check.names = FALSE, colClasses = 'character',
                       na.strings = c('NA', 'nan'))
  m <- vapply(d[-1], function (v) as.numeric(v), numeric(nrow(d)))
  m <- matrix(m, nrow(d), dimnames = list(d[[1]], names(d)[-1]))
  m
}


if (!file.exists(file.path(dir, 'syn_assoc.csv'))) {

  #--------------------------------------------------
  # Stage 1: the R-made inputs.
  #--------------------------------------------------
  set.seed(20261221)
  n  <- 40; p <- 30
  f1 <- rnorm(n); f2 <- rnorm(n)
  mu <- exp(rnorm(p, 2.5, 1))
  lmu <- matrix(log(rep(mu, each = n)), n, p)
  lmu[, 1:6]  <- lmu[, 1:6]  + 1.2 * f1
  lmu[, 7:12] <- lmu[, 7:12] + 1.2 * f2
  counts <- matrix(rnbinom(n * p, mu = exp(lmu), size = 0.7), n, p,
    dimnames = list(sprintf('S%02d', seq_len(n)), sprintf('Taxon%02d', seq_len(p))))
  counts[, 30] <- 0L
  stopifnot(all(rowSums(counts) > 0))
  rel <- normalize(counts, 'percent')

  met <- cbind(
    sapply(1:5, function (k) f1 + rnorm(n, sd = 0.6)),
    sapply(6:9, function (k) -f2 + rnorm(n, sd = 0.6)),
    sapply(10:14, function (k) rnorm(n)),
    c(rnorm(3), rep(2.5, 37)) )
  met[, 15] <- met[sample(n), 15]
  dimnames(met) <- list(rownames(counts), sprintf('M%02d', 1:15))

  meta <- cbind(
    age   = round(50 + 8 * f1 + rnorm(n, sd = 4)),
    bmi   = round(rnorm(n, 25, 3), 1),
    sex   = rbinom(n, 1, 0.5),
    crp   = exp(0.8 * f2 + rnorm(n, sd = 0.5)),
    score = sample(1:5, n, TRUE),
    noise = rnorm(n) )
  meta[c(3, 11, 25, 38), 'bmi'] <- NA
  meta[c(7, 11, 30), 'crp'] <- NA
  meta[c(2, 19), 'score'] <- NA
  rownames(meta) <- rownames(counts)

  hex_write(unclass(rel), 'taxa_x.csv')
  hex_write(met, 'taxa_y.csv')
  hex_write(meta, 'meta_y.csv')
  saveRDS(counts, file.path(dir, 'counts.rds'), version = 2)
  message('Inputs written; now run python data-raw/expected/halla.py, then this again.')

} else {

  #--------------------------------------------------
  # Stage 2: fold the outputs into the fixture.
  #--------------------------------------------------
  inputs <- list(
    syn_x  = hex_read('syn_x.csv'),  syn_y  = hex_read('syn_y.csv'),
    syn2_x = hex_read('syn2_x.csv'), syn2_y = hex_read('syn2_y.csv'),
    taxa_x = hex_read('taxa_x.csv'), taxa_y = hex_read('taxa_y.csv'),
    meta_y = hex_read('meta_y.csv'),
    counts = readRDS(file.path(dir, 'counts.rds')) )

  runs <- list(
    syn          = list(x = 'syn',  y = 'syn',  args = list()),
    syn_fnr      = list(x = 'syn',  y = 'syn',  args = list(fnr = 0.1)),
    syn_avg      = list(x = 'syn',  y = 'syn',  args = list(rank_by = 'average')),
    syn_gini0    = list(x = 'syn',  y = 'syn',  args = list(gini_tolerance = 0)),
    syn_complete = list(x = 'syn',  y = 'syn',  args = list(linkage = 'complete')),
    syn_single   = list(x = 'syn',  y = 'syn',  args = list(linkage = 'single')),
    syn_weighted = list(x = 'syn',  y = 'syn',  args = list(linkage = 'weighted')),
    syn_alpha    = list(x = 'syn',  y = 'syn',  args = list(alpha = 0.1)),
    syn2         = list(x = 'syn2', y = 'syn2', args = list(method = 'pearson')),
    syn2_fnr     = list(x = 'syn2', y = 'syn2', args = list(method = 'pearson', fnr = 0.3)),
    taxa         = list(x = 'taxa', y = 'taxa', args = list()),
    taxa_freq    = list(x = 'taxa', y = 'taxa', args = list(max_freq = 0.9)),
    taxa_gini0   = list(x = 'taxa', y = 'taxa', args = list(gini_tolerance = 0)),
    meta         = list(x = 'taxa', y = 'meta', args = list()),
    meta_pearson = list(x = 'taxa', y = 'meta', args = list(method = 'pearson')) )

  rd <- function (f) utils::read.csv(file.path(dir, f), colClasses = 'character')
  hx <- function (v) as.numeric(ifelse(v == 'nan', NA, v))

  ca_or <- function (a, b) if (is.null(a)) b else a
  first <- list()
  for (r in names(runs)) {
    kept <- rd(paste0(r, '_kept.csv'))
    # The pairs' values were written for the first run of each pair of
    # tables, metric and max_freq (all they depend on).
    key <- paste(runs[[r]]$x, runs[[r]]$y, ca_or(runs[[r]]$args$method, 'spearman'),
                 ca_or(runs[[r]]$args$max_freq, 1))
    if (is.null(first[[key]])) first[[key]] <- r
    a <- rd(paste0(first[[key]], '_assoc.csv'))
    assoc <- data.frame(
      i = as.integer(a$i), j = as.integer(a$j),
      similarity = hx(a$similarity), p_value = hx(a$p_value), q_value = hx(a$q_value) )
    assoc$reject <- strsplit(rd(paste0(r, '_reject.csv'))$reject, '')[[1]] == '1'
    link <- function (side) {
      l <- rd(sprintf('%s_%slink.csv', r, side))
      cbind(left = as.integer(l$left), right = as.integer(l$right),
            height = hx(l$height), size = as.integer(l$size))
    }
    b <- rd(paste0(r, '_blocks.csv'))
    blocks <- data.frame(q = hx(b$q))
    blocks$x <- strsplit(b$x, '|', fixed = TRUE)
    blocks$y <- strsplit(b$y, '|', fixed = TRUE)
    runs[[r]] <- c(runs[[r]], list(
      kept  = list(x = kept$feature[kept$table == 'x'], y = kept$feature[kept$table == 'y']),
      assoc = assoc, xlink = link('x'), ylink = link('y'), blocks = blocks ))
  }

  td <- rd('ties.csv')
  tl <- rd('ties_link.csv')
  ties <- list(
    d = lapply(split(hx(td$d), as.integer(td$case)), identity),
    link = lapply(split(tl, as.integer(tl$case)), function (l)
      lapply(split(l, factor(l$method, unique(l$method))), function (m)
        cbind(left = as.integer(m$left), right = as.integer(m$right),
              height = hx(m$height), size = as.integer(m$size)))) )

  saveRDS(list(inputs = inputs, runs = runs, ties = ties),
          file.path('tests', 'full', 'expected', 'halla.rds'), version = 2)
}

# Writes tests/full/expected/pairwise_letters.rds: significance patterns and
# the compact letter displays of multcompView and multcomp, for
# test-pairwise_letters.r, so that the tests need no reference package.
#
# Run from the package root:  Rscript data-raw/expected/pairwise_letters.r
#
# multcompView and multcomp are GPL-2: only their outputs (and their
# documentation, ?multcompLetters and ?cld) are used, never their source.
# Generated with multcompView 0.1-12 and multcomp 1.4-32 (R 4.3.3).
#
# The file holds:
#
#   mcv     multcompView::multcompLetters() on logical patterns, a list of
#           cases, each:
#             differs   a named logical vector, names "g1-g2" (the pairs,
#                       in the order given to multcompLetters());
#             letters   multcompLetters()$Letters (named by group).
#           Random patterns (k = 2 to 12 groups, densities 0.05 to 0.95,
#           pairs in combn() order or shuffled, group names with dots and
#           digits), and every pattern of k = 3, 4 and 5 groups.
#   mc      multcomp::cld() of Tukey glht() fits of one-way ANOVAs on
#           simulated data (k = 3 to 8; graded or shuffled means; several
#           effect sizes), each:
#             levels    the factor's levels;
#             means     the groups' fitted means (cld()'s `lp`, averaged);
#             differs   cld()'s `signif`, named "a-b" from its `comps`;
#             letters   cld()$mcletters$Letters (decreasing = FALSE).
#   versions  The reference packages' versions.

library(multcompView)
suppressMessages(library(multcomp))

set.seed(20261215)

pair_names <- function (lev, order = NULL) {
  cb <- utils::combn(length(lev), 2L)
  if (!is.null(order)) cb <- cb[, order, drop = FALSE]
  # Some pairs written the other way round ("b-a").
  flip <- stats::runif(ncol(cb)) < 0.3
  a <- ifelse(flip, lev[cb[2L, ]], lev[cb[1L, ]])
  b <- ifelse(flip, lev[cb[1L, ]], lev[cb[2L, ]])
  paste(a, b, sep = '-')
}

mcv_case <- function (differs) {
  list(differs = differs, letters = multcompLetters(differs)$Letters)
}


# multcompView: random patterns.
mcv <- list()
for (k in 2:12) for (dens in c(0.05, 0.2, 0.4, 0.6, 0.8, 0.95)) for (rep in 1:4) {
  lev <- if (rep %% 2L) paste0('g', seq_len(k)) else paste0('T.', sample(100, k))
  np  <- k * (k - 1L) / 2L
  ord <- if (rep > 2L) sample(np) else NULL
  d   <- stats::setNames(stats::runif(np) < dens, pair_names(lev, ord))
  mcv[[length(mcv) + 1L]] <- mcv_case(d)
}

# multcompView: every pattern of 3, 4 and 5 groups, pairs in combn() order.
for (k in 3:5) {
  lev <- LETTERS[seq_len(k)]
  cb  <- utils::combn(k, 2L)
  nm  <- paste(lev[cb[1L, ]], lev[cb[2L, ]], sep = '-')
  np  <- length(nm)
  for (code in 0:(2^np - 1)) {
    d <- stats::setNames(as.logical(bitwAnd(code, 2^(seq_len(np) - 1L))), nm)
    mcv[[length(mcv) + 1L]] <- mcv_case(d)
  }
}


# multcomp: Tukey contrasts of one-way ANOVAs.
mc <- list()
for (k in 3:8) for (rep in 1:12) {
  lev   <- paste0('L', seq_len(k))
  n     <- sample(4:8, 1L)
  step  <- c(0.3, 0.6, 1)[(rep - 1L) %% 3L + 1L]
  mu    <- seq(0, by = step, length.out = k)
  if (rep > 6L) mu <- sample(mu)
  g     <- factor(rep(lev, each = n), levels = lev)
  y     <- stats::rnorm(k * n, rep(mu, each = n))
  fit   <- stats::aov(y ~ g)
  tuk   <- glht(fit, linfct = mcp(g = 'Tukey'))
  cl    <- cld(tuk)
  mc[[length(mc) + 1L]] <- list(
    levels  = lev,
    means   = tapply(cl$lp, cl$x, mean),
    differs = stats::setNames(cl$signif, paste(cl$comps[, 1L], cl$comps[, 2L], sep = '-')),
    letters = cl$mcletters$Letters )
}

cat(length(mcv), 'multcompView cases;', length(mc), 'multcomp cases\n')

dir.create('tests/full/expected', showWarnings = FALSE, recursive = TRUE)
saveRDS(list(
  mcv = mcv, mc = mc,
  versions = c(multcompView = as.character(packageVersion('multcompView')),
               multcomp     = as.character(packageVersion('multcomp'))) ),
  'tests/full/expected/pairwise_letters.rds', version = 2)

# Writes tests/full/expected/pr_curves.rds: inputs and reference results
# for test-pr_curves.r, so that the tests need no reference package.
#
# Run from the package root:
#
#     python -I data-raw/expected/pr_curves.py      # scikit-learn 1.9.1
#     R_LIBS=<lib with PRROC> Rscript data-raw/expected/pr_curves.r
#
# References:
#   * scikit-learn 1.9.1 (BSD-3): precision_recall_curve() and
#     average_precision_score() (binary, and 'macro' and 'micro' over three
#     classes), on the stored scores of the random_forest() fixtures and a
#     few small cases (see the Python script).
#   * PRROC 1.4 (GPL-3; outputs only): pr.curve()'s two areas, the
#     integral of Keilwagen et al. (2014) and Davis & Goadrich's (2006)
#     interpolation, to show how far they are from the average precision
#     (SIAMCAT reports PRROC's).

dir <- file.path('data-raw', 'expected', 'pr_curves')

unhex <- function (x) {
  x[x %in% c('NA', 'nan', '')] <- NA
  x[x == 'inf'] <- 'Inf'
  x[x == '-inf'] <- '-Inf'
  as.numeric(x)
}

read_kv <- function (file) {
  lines <- readLines(file.path(dir, file))
  kv    <- strsplit(lines, '\t', fixed = TRUE)
  keys  <- vapply(kv, `[[`, '', 1)
  vals  <- lapply(kv, function (z) if (length(z) < 2 || z[[2]] == '') character(0) else strsplit(z[[2]], ' ', fixed = TRUE)[[1]])
  stats::setNames(vals, keys)
}

kv  <- read_kv('sklearn.txt')
num <- function (key) unhex(kv[[key]])

if (!requireNamespace('PRROC', quietly = TRUE))
  stop('PRROC is needed for the documented difference.')
prroc <- function (truth, score) {
  r <- PRROC::pr.curve(scores.class0 = score[truth == 1], scores.class1 = score[truth == 0],
                       dg.compute = TRUE)
  c(integral = r$auc.integral, davis_goadrich = r$auc.davis.goadrich)
}

# Binary cases: curves as mieco stores them (decreasing threshold, from
# the point at recall 0), and scikit-learn's AP.
cases <- c('bin', 'link', 'single', 'equal', 'perfect', 'reversed')
binary <- lapply(stats::setNames(cases, cases), function (cs) {
  truth <- num(paste0(cs, '_truth'))
  score <- num(paste0(cs, '_score'))
  list(
    truth     = truth,
    score     = score,
    precision = rev(num(paste0(cs, '_precision'))),
    recall    = rev(num(paste0(cs, '_recall'))),
    threshold = c(Inf, rev(num(paste0(cs, '_thresholds')))),
    ap        = num(paste0(cs, '_ap')),
    prroc     = prroc(truth, score) )
})

classes <- kv$three_classes
truth   <- kv$three_truth
probs   <- matrix(num('three_probabilities'), ncol = length(classes),
                  dimnames = list(NULL, classes))
three <- list(
  truth = truth, classes = classes, probabilities = probs,
  curves = lapply(stats::setNames(c(classes, 'micro'), c(classes, 'micro')), function (c) list(
    precision = rev(num(paste0('three_', c, '_precision'))),
    recall    = rev(num(paste0('three_', c, '_recall'))) )),
  ap = c(vapply(stats::setNames(classes, classes), function (c) num(paste0('three_', c, '_ap')), 0),
         macro = num('three_ap_macro'), micro = num('three_ap_micro')),
  prroc = t(vapply(stats::setNames(classes, classes), function (c)
    prroc(as.numeric(truth == c), probs[, c]), numeric(2))) )

versions <- read_kv('versions.txt')
versions <- lapply(versions, paste, collapse = ' ')
versions$PRROC <- as.character(utils::packageVersion('PRROC'))

saveRDS(
  list(binary = binary, three = three, none_ap = num('none_ap'), versions = versions),
  file.path('tests', 'full', 'expected', 'pr_curves.rds'),
  version = 2, compress = 'xz' )

cat('Wrote tests/full/expected/pr_curves.rds\n')

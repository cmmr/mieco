# (Validation tier. The build tier's tests/full/build/test-dysbiosis_score.r has the rest.)

# dysbiosis_score(): each sample's median distance to the controls, leaving
# out the controls of its own subject, and the controls' quantile as the
# cut-off (Lloyd-Price et al. 2019). No reference package: the scores are
# checked against hand-computed values and a brute-force reference over the
# full matrix.


plain  <- function (x) { nm <- names(x); x <- as.vector(unclass(x)); names(x) <- nm; x }

# Brute force over the full matrix, as a user would write it.
ds_ref <- function (dm, g, ctrl, subj = NULL, q = 0.9, f = stats::median) {
  D  <- as.matrix(dm)
  n  <- nrow(D)
  ic <- as.character(g) == as.character(ctrl)
  s  <- vapply(seq_len(n), function (i) {
    keep <- ic & seq_len(n) != i
    if (!is.null(subj)) keep <- keep & subj != subj[[i]]
    if (any(keep)) f(D[i, keep]) else NA_real_
  }, numeric(1))
  cut <- stats::quantile(s[ic], q, na.rm = TRUE, names = FALSE)
  list(score = stats::setNames(s, rownames(D)), cutoff = cut, dysbiotic = stats::setNames(s > cut, rownames(D)))
}


# Six samples: controls A1, A2 (subject A), B1, C1; cases X1, X2 (subject X).
D <- matrix(c(
  0,  .1, .4, .5, .7, .8,
  .1, 0,  .3, .6, .9, .2,
  .4, .3, 0,  .2, .5, .6,
  .5, .6, .2, 0,  .4, .3,
  .7, .9, .5, .4, 0,  .1,
  .8, .2, .6, .3, .1, 0 ), 6, 6)
ids <- c('A1', 'A2', 'B1', 'C1', 'X1', 'X2')
dimnames(D) <- list(ids, ids)
meta <- data.frame(
  row.names = ids,
  dx   = c('ctrl', 'ctrl', 'ctrl', 'ctrl', 'case', 'case'),
  subj = c('A', 'A', 'B', 'C', 'X', 'X'),
  stringsAsFactors = FALSE )

  # A logical column, control = TRUE; a factor and a factor control.
  meta$is_ctrl <- meta$dx == 'ctrl'
#})


#test_that("the result: kinds, attributes, printing, tables, tests and plots", {

  ds <- dysbiosis_score(bray(D + 0.5), 'dx', 'ctrl', meta, subjects = 'subj')

  # A row per sample.
  df <- as.data.frame(ds)
  expect_identical(df$sample, ids)

  # The box plot, with the cut-off; none when every score is NA.
  grDevices::pdf(NULL)
  grDevices::dev.off()
#})



#test_that("random data: the brute-force reference, exactly", {

  set.seed(106)
  for (case in 1:6) {
    n    <- c(30L, 80L, 150L, 40L, 200L, 60L)[[case]]
    x    <- matrix(stats::rpois(n * 15, 8), n, 15, dimnames = list(sprintf('s%03d', seq_len(n)), NULL))
    d    <- bray(x)
    g    <- sample(c('h', 'uc', 'cd'), n, replace = TRUE)
    subj <- sample(sprintf('p%02d', seq_len(max(2L, n %/% 4L))), n, replace = TRUE)
    q    <- c(0.9, 0.5, 0.75, 0.95, 0.9, 0.1)[[case]]
    avg  <- if (case %% 2L) 'median' else 'mean'
    f    <- if (avg == 'mean') mean else stats::median
    for (s in list(NULL, subj)) {
      ds <- dysbiosis_score(d, g, 'h', subjects = s, quantile = q, average = avg)
      r  <- ds_ref(d, g, 'h', s, q, f)
      expect_identical(plain(ds), r$score, info = paste(case, is.null(s)))
      expect_identical(attr(ds, 'cutoff'), r$cutoff, info = paste(case, is.null(s)))
      expect_identical(attr(ds, 'dysbiotic'), r$dysbiotic, info = paste(case, is.null(s)))
    }
  }
#})

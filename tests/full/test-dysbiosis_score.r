# dysbiosis_score(): each sample's median distance to the controls, leaving
# out the controls of its own subject, and the controls' quantile as the
# cut-off (Lloyd-Price et al. 2019). No reference package: the scores are
# checked against hand-computed values and a brute-force reference over the
# full matrix.


arg_of <- function (expr) tryCatch({ expr; NA_character_ }, mieco_input_error = function (e) e$arg)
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
dm   <- stats::as.dist(D)
meta <- data.frame(
  row.names = ids,
  dx   = c('ctrl', 'ctrl', 'ctrl', 'ctrl', 'case', 'case'),
  subj = c('A', 'A', 'B', 'C', 'X', 'X'),
  stringsAsFactors = FALSE )


#test_that("hand-computed scores, with and without subjects", {

  # Without subjects: a control leaves out only itself.
  ds <- dysbiosis_score(dm, 'dx', 'ctrl', meta)
  expect_equal(plain(ds), c(A1 = .4, A2 = .3, B1 = .3, C1 = .5, X1 = .6, X2 = .45))
  # Controls' scores .3 .3 .4 .5: type 7's 0.9 quantile, .4 + 0.7 * .1.
  expect_equal(attr(ds, 'cutoff'), .47)
  expect_identical(attr(ds, 'dysbiotic'), c(A1 = FALSE, A2 = FALSE, B1 = FALSE, C1 = TRUE, X1 = TRUE, X2 = FALSE))

  # With subjects: A1 and A2 leave out each other too.
  ds <- dysbiosis_score(dm, 'dx', 'ctrl', meta, subjects = 'subj')
  expect_equal(plain(ds), c(A1 = .45, A2 = .45, B1 = .3, C1 = .5, X1 = .6, X2 = .45))
  expect_equal(attr(ds, 'cutoff'), .485)
  expect_identical(unname(attr(ds, 'dysbiotic')), c(FALSE, FALSE, FALSE, TRUE, TRUE, FALSE))

  # The mean.
  dm_mean <- dysbiosis_score(dm, 'dx', 'ctrl', meta, average = 'mean')
  expect_equal(plain(dm_mean), c(A1 = 1 / 3, A2 = 1 / 3, B1 = .3, C1 = 1.3 / 3, X1 = .625, X2 = .475))
  expect_identical(attr(dm_mean, 'average'), 'mean')

  # Ties at the cut-off are not dysbiotic (strictly above): the 0 quantile
  # is .3 (A2, B1), the 1 quantile .5 (C1).
  d0 <- dysbiosis_score(dm, 'dx', 'ctrl', meta, quantile = 0)
  expect_identical(attr(d0, 'cutoff'), .3)
  expect_identical(unname(attr(d0, 'dysbiotic')), c(TRUE, FALSE, FALSE, TRUE, TRUE, TRUE))
  d1 <- dysbiosis_score(dm, 'dx', 'ctrl', meta, quantile = 1)
  expect_identical(attr(d1, 'cutoff'), .5)
  expect_identical(unname(attr(d1, 'dysbiotic')), c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE))

  # The brute-force reference, exactly.
  r <- ds_ref(dm, meta$dx, 'ctrl', meta$subj)
  expect_identical(plain(ds), r$score)
  expect_identical(attr(ds, 'cutoff'), r$cutoff)
#})


#test_that("samples without a control to compare with", {

  # A subject whose only controls are its own: X2 is of subject A, which
  # every control is of, so no score; nor do the controls have any.
  s <- c('A', 'A', 'A', 'A', 'X', 'A')
  expect_warning(ds <- dysbiosis_score(dm, meta$dx, 'ctrl', subjects = s), 'of another subject')
  expect_identical(plain(ds), c(A1 = NA, A2 = NA, B1 = NA, C1 = NA, X1 = .6, X2 = NA))
  expect_identical(attr(ds, 'cutoff'), NA_real_)
  expect_true(all(is.na(attr(ds, 'dysbiotic'))))

  # A single control: its own score is NA; the others' are their distance to it.
  g <- c('case', 'case', 'ctrl', 'case', 'case', 'case')
  expect_warning(ds <- dysbiosis_score(dm, g, 'ctrl'), 'other than itself')
  expect_identical(unname(plain(ds)), c(.4, .3, NA, .2, .5, .6))
  expect_identical(unname(ds_ref(dm, g, 'ctrl')$score), unname(plain(ds)))

  # Every sample a control.
  ds <- dysbiosis_score(dm, rep('h', 6), 'h')
  expect_equal(plain(ds), ds_ref(dm, rep('h', 6), 'h')$score)
#})


#test_that("groups and subjects as values, columns, factors and logicals", {

  base <- dysbiosis_score(dm, 'dx', 'ctrl', meta, subjects = 'subj')

  # Values, in the samples' order or named in another.
  o <- rev(seq_len(6))
  v <- dysbiosis_score(dm, stats::setNames(meta$dx[o], ids[o]), 'ctrl',
                       subjects = stats::setNames(meta$subj[o], ids[o]))
  expect_identical(plain(v), plain(base))
  expect_identical(attr(v, 'dysbiotic'), attr(base, 'dysbiotic'))

  # A logical column, control = TRUE; a factor and a factor control.
  meta$is_ctrl <- meta$dx == 'ctrl'
  lg <- dysbiosis_score(dm, 'is_ctrl', TRUE, meta, subjects = 'subj')
  expect_identical(plain(lg), plain(base))
  expect_identical(attr(lg, 'control'), TRUE)
  fc <- dysbiosis_score(dm, factor(meta$dx, c('ctrl', 'case')), factor('ctrl'), subjects = meta$subj)
  expect_identical(plain(fc), plain(base))
  expect_identical(attr(fc, 'control'), 'ctrl')
  expect_identical(levels(attr(fc, 'groups')), c('ctrl', 'case'))

  # A symmetric matrix in place of a dist.
  expect_identical(plain(dysbiosis_score(D, 'dx', 'ctrl', meta, subjects = 'subj')), plain(base))

  # Names that are not syntactic, for columns, values and samples.
  odd <- data.frame(`Dx (type)` = ifelse(meta$dx == 'ctrl', 'Healthy Ctrl', 'IBD: CD'),
                    `Subject ID` = paste('id', meta$subj), check.names = FALSE,
                    row.names = paste('S', ids))
  D2  <- D
  dimnames(D2) <- list(rownames(odd), rownames(odd))
  nn  <- dysbiosis_score(stats::as.dist(D2), 'Dx (type)', 'Healthy Ctrl', odd, subjects = 'Subject ID')
  expect_identical(unname(plain(nn)), unname(plain(base)))
  expect_identical(names(nn), rownames(odd))
  expect_identical(as.data.frame(nn)$group, odd[['Dx (type)']])
  expect_true(grepl("groups = 'Dx (type)'", methods_text(nn)[['text']], fixed = TRUE))

  # Missing values in `groups` or `subjects`: those samples are left out.
  m2 <- meta
  m2$subj[[2]] <- NA
  expect_warning(na <- dysbiosis_score(dm, 'dx', 'ctrl', m2, subjects = 'subj'), class = 'mieco_na_dropped')
  expect_identical(names(na), ids[-2])
  expect_identical(plain(na), ds_ref(stats::as.dist(D[-2, -2]), meta$dx[-2], 'ctrl', meta$subj[-2])$score)
#})


#test_that("argument checks", {

  expect_identical(arg_of(dysbiosis_score(dm, 'dx', data = meta)), 'control')
  expect_error(dysbiosis_score(dm, 'dx', data = meta), '`control` is required')
  expect_identical(arg_of(dysbiosis_score(dm, control = 'ctrl', data = meta)), 'groups')
  expect_identical(arg_of(dysbiosis_score(dm, NULL, 'ctrl')), 'groups')
  expect_identical(arg_of(dysbiosis_score(dm, 'dx', 'healthy', meta)), 'control')
  expect_error(dysbiosis_score(dm, 'dx', 'healthy', meta), "one of the values of `groups`: 'case', 'ctrl'")
  expect_identical(arg_of(dysbiosis_score(dm, 'dx', c('ctrl', 'case'), meta)), 'control')
  expect_identical(arg_of(dysbiosis_score(dm, 'dx', NA, meta)), 'control')
  expect_identical(arg_of(dysbiosis_score(dm, 'dx', 'ctrl', meta, quantile = 1.5)), 'quantile')
  expect_error(dysbiosis_score(dm, 'dx', 'ctrl', meta, quantile = -1), 'from 0 to 1')
  expect_identical(arg_of(dysbiosis_score(dm, 'dx', 'ctrl', meta, average = 'mode')), 'average')
  expect_identical(attr(dysbiosis_score(dm, 'dx', 'ctrl', meta, average = 'mea'), 'average'), 'mean')
  expect_identical(arg_of(dysbiosis_score(dm, 'dx', 'ctrl', meta, subjects = 'nope')), 'subjects')
  expect_identical(arg_of(dysbiosis_score(stats::as.dist(matrix(0, 1, 1)), 'a', 'a')), 'dm')
  expect_identical(arg_of(dysbiosis_score(dm, 'dx', 'ctrl', meta[-1, ])), 'data')

  # The schema: a good request passes, bad ones are refused.
  expect_identical(
    mieco_check('dysbiosis_score', list(groups = 'dx', control = 'ctrl', subjects = 'subj'), meta),
    list(groups = 'dx', control = 'ctrl', subjects = 'subj') )
  expect_identical(arg_of(mieco_check('dysbiosis_score', list(groups = 'dx', control = 'healthy'), meta)), 'control')
  expect_identical(arg_of(mieco_check('dysbiosis_score', list(groups = 'dx', control = 'ctrl', quantile = 2), meta)), 'quantile')
  expect_identical(arg_of(mieco_check('dysbiosis_score', list(groups = 'dx', control = 'ctrl', average = 'mode'), meta)), 'average')
  sch <- mieco_schema('dysbiosis_score')
  par <- function (nm) Filter(function (p) identical(p$name, nm), sch$params)[[1]]
  expect_identical(par('control')$of, 'groups')
  expect_identical(par('control')$type, 'levels')
  expect_true(isTRUE(par('control')$required))
  expect_true(grepl('leaves out only the control itself', par('subjects')$null))
  expect_identical(sch$returns$kind, c('dysbiosis_score', 'alpha'))
#})


#test_that("the result: kinds, attributes, printing, tables, tests and plots", {

  ds <- dysbiosis_score(bray(D + 0.5), 'dx', 'ctrl', meta, subjects = 'subj')
  expect_true(is_mieco(ds, 'dysbiosis_score') && is_mieco(ds, 'alpha'))
  expect_identical(attr(ds, 'method'), 'dysbiosis_score')
  expect_identical(attr(ds, '.mieco')$title, 'Dysbiosis Score of Bray-Curtis Dissimilarity')
  expect_identical(vapply(attr(ds, '.mieco')$history, `[[`, '', 'fn'), c('bray', 'dysbiosis_score'))
  expect_identical(attr(ds, 'quantile'), 0.9)
  expect_identical(attr(ds, 'groups'), stats::setNames(meta$dx, ids))

  # Printing: the values, then the cut-off.
  out <- capture.output(print(ds))
  expect_true(any(grepl('^Cut-off [0-9.]+: the 0.9 quantile of the 4 controls\' scores', out)))
  expect_true(any(grepl('Dysbiotic: [0-9] of 2 other samples, [0-9] of the controls', out)))

  # A row per sample.
  df <- as.data.frame(ds)
  expect_identical(names(df), c('sample', 'group', 'control', 'dysbiosis_score', 'dysbiotic'))
  expect_identical(df$sample, ids)
  expect_identical(df$control, meta$dx == 'ctrl')
  expect_identical(df$dysbiosis_score, unname(plain(ds)))

  # Arithmetic gives a plain vector; the alpha tests name the metric.
  expect_false(inherits(ds * 2, 'mieco'))
  at <- alpha_test(ds, 'kruskal', 'dx', meta)
  expect_identical(at$metric, 'dysbiosis_score')
  # ... by what they are, in the title and the methods paragraph, not as
  # an alpha diversity.
  expect_identical(get_mieco(at, 'title'), 'Kruskal-Wallis Test of Dysbiosis Score')
  at_txt <- methods_text(at)[['text']]
  expect_true(grepl('Dysbiosis Score was tested by Kruskal-Wallis Test', at_txt, fixed = TRUE))
  expect_false(grepl('Alpha diversity', at_txt, fixed = TRUE))
  al <- alpha_lm(ds, 'dx', meta)
  expect_identical(get_mieco(al, 'title'), 'Linear Model of Dysbiosis Score')
  expect_true(grepl('Dysbiosis Score was tested by Linear Model', methods_text(al)[['text']], fixed = TRUE))
  expect_identical(alpha_metric_name(c('dysbiosis_score', 'shannon', 'v')), c('Dysbiosis Score', 'Shannon Diversity Index', 'v'))
  # A diversity's wording is unchanged.
  sh <- shannon(D + 1)
  sh_txt <- methods_text(alpha_test(sh, 'kruskal', 'dx', meta))[['text']]
  expect_true(grepl('Alpha diversity was tested by Kruskal-Wallis Test', sh_txt, fixed = TRUE))
  expect_identical(get_mieco(alpha_kruskal(sh, 'dx', meta), 'title'), 'Kruskal-Wallis Test of Shannon Diversity Index')
  expect_identical(methods_lead('alpha_test', 'alpha_div_rarefied'), 'Alpha diversity was tested by')
  expect_identical(methods_lead('alpha_test', NA_character_), 'Alpha diversity was tested by')
  expect_identical(methods_lead('da_test', 'dysbiosis_score'), METHODS_WRAPPER_LEADS[['da_test']])

  # The methods paragraph.
  txt <- methods_text(ds)
  expect_true(grepl('median dissimilarity to the control samples', txt[['text']]))
  expect_true('lloydprice2019' %in% names(txt))
  expect_true(grepl('mean dissimilarity', methods_text(dm_mean)[['text']]))

  # The box plot, with the cut-off; none when every score is NA.
  grDevices::pdf(NULL)
  expect_identical(attr(ds, '.mieco')$plots, 'box')
  expect_identical(plot(ds), ds)
  expect_identical(plot_box(ds, caption = 'mine', main = 'Mine'), ds)
  expect_identical(plot(fc), fc)   # factor groups: their levels' order
  nas <- suppressWarnings(dysbiosis_score(dm, rep('h', 6), 'h', subjects = rep('s', 6)))
  expect_identical(arg_of(plot(nas)), 'x')
  grDevices::dev.off()
#})


# ---- validation ----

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

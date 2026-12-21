# (Build tier. The validation tier's tests/full/validation/test-batch_correct.r has the rest.)

#test_that("batch correction", {

  # mmuphin() and combat(): against MMUPHin's adjust_batch()
  # (MIT) and sva's ComBat() (Artistic-2.0), stored by
  # data-raw/expected/batch_mmuphin.r and data-raw/expected/batch_combat.r;
  # invariants; threads and table classes; arguments; printing and
  # plotting.

  exit_if_not(requireNamespace("Matrix", quietly = TRUE))
  exit_if_not(requireNamespace("slam",   quietly = TRUE))

  mm <- readRDS(file.path('..', 'expected', 'batch_mmuphin.rds'))
  cb <- readRDS(file.path('..', 'expected', 'batch_combat.rds'))

  # The values only, as a plain matrix.
  plain <- function (x) { m <- unclass(x); attributes(m) <- attributes(x)[c('dim', 'dimnames')]; m }

  # The largest relative difference, where both are numbers.
  rel_diff <- function (a, b) {
    ok <- !is.na(a) & !is.na(b)
    if (!any(ok)) return (0)
    max(abs(a[ok] - b[ok]) / pmax(abs(b[ok]), 1e-300))
  }


  #--------------------------------------------------
  # ComBat: every case at 1e-10.
  #--------------------------------------------------
  for (nm in names(cb$cases)) {
    cs  <- cb$cases[[nm]]
    md  <- cb$metas[[cs$table]]
    f   <- if (is.null(cs$cov)) NULL else stats::reformulate(cs$cov)
    res <- if (nm == 'clr')
             combat(cb$counts, 'batch', f, md, norm = 'clr', pseudocount = 1)
           else if (nm == 'single')
             expect_warning(
               combat(cb$tables[[cs$table]], 'batch', f, md, parametric = cs$par),
               'single sample' )
           else
             combat(
               cb$tables[[cs$table]], 'batch', f, md, parametric = cs$par,
               mean_only = isTRUE(cs$mo), ref_batch = cs$ref )
    if (nm == 'single') res <- suppressWarnings(combat(cb$tables[[cs$table]], 'batch', f, md))
    expect_true(rel_diff(plain(res), cb$results[[nm]]) < 1e-10, info = nm)
    expect_identical(attr(res, 'mean_only'), isTRUE(cs$mo) || nm == 'single', info = nm)
  }

  # Features constant within a batch are unchanged, and marked.
  lx  <- cb$tables$logx

  # The non-parametric priors with large batches, where sva's products of
  # densities underflow to 0 (and give NaN): finite.
  set.seed(1)
  big <- matrix(stats::rnorm(1600 * 12), 1600, 12)


  #--------------------------------------------------
  # Invariants.
  #--------------------------------------------------
  x  <- mm$tables$sim
  md <- mm$metas$sim
  b  <- md$batch
  base <- mmuphin(x, b)
  lxb <- cb$metas$logx$batch
  r0  <- combat(lx, lxb)
  set.seed(2)
  nb <- matrix(stats::rpois(40 * 30, 30), 40, 30)


  #--------------------------------------------------
  # Threads, table classes, orientation.
  #--------------------------------------------------
  if (packageVersion("Matrix") >= "1.5") {
    COMPRESSED <- "CsparseMatrix"; TRIPLET <- "TsparseMatrix"
  } else {
    COMPRESSED <- "dgCMatrix"; TRIPLET <- "dgTMatrix"
  }

  # Large enough for threads.
  set.seed(3)
  nbig <- 150; dbig <- 600
  bigb <- rep(c('p', 'q', 'r'), each = 50)
  mu   <- matrix(stats::rexp(dbig, 1 / 20), nbig, dbig, byrow = TRUE)
  mu[bigb == 'q', 1:200] <- mu[bigb == 'q', 1:200] * 2
  X    <- matrix(stats::rnbinom(nbig * dbig, mu = mu, size = 0.8), nbig, dbig)
  meta <- data.frame(g = rep(c('u', 'v'), 75), bat = bigb)

  for (zi in c(TRUE, FALSE)) {
    r1 <- mmuphin(X, 'bat', ~ g, meta, zero_inflation = zi, cpus = 1L)
    for (cpus in c(2L, 4L))
      expect_identical(mmuphin(X, 'bat', ~ g, meta, zero_inflation = zi, cpus = cpus), r1, info = cpus)
    expect_identical(mmuphin(as(as(X, 'CsparseMatrix'), COMPRESSED), 'bat', ~ g, meta, zero_inflation = zi, cpus = 3L), r1)
    expect_identical(mmuphin(as(as(X, 'CsparseMatrix'), TRIPLET), 'bat', ~ g, meta, zero_inflation = zi), r1)
    expect_identical(mmuphin(slam::as.simple_triplet_matrix(X), 'bat', ~ g, meta, zero_inflation = zi, cpus = 2L), r1)
    rt <- mmuphin(t(X), 'bat', ~ g, meta, margin = 2L, zero_inflation = zi, cpus = 2L)
    expect_identical(plain(rt), t(plain(r1)))
    expect_identical(attr(rt, 'batch_effects'), attr(r1, 'batch_effects'))
  }

  LX <- log(X + 1)
  for (par in c(TRUE, FALSE)) {
    r1 <- combat(LX, bigb, parametric = par, cpus = 1L)
    for (cpus in c(2L, 4L))
      expect_identical(combat(LX, bigb, parametric = par, cpus = cpus), r1, info = cpus)
    expect_identical(plain(combat(t(LX), bigb, margin = 2L, parametric = par)), t(plain(r1)))
  }


  #--------------------------------------------------
  # Per-sample arguments, and their checks.
  #--------------------------------------------------
  # `batch` as values, a column name, or named values in another order.
  r_col <- mmuphin(x, 'batch', data = md)

  # A character formula; a two-sided one's response is ignored.
  r_f <- mmuphin(x, 'batch', ~ cond + age, md)
  expect_identical(no_mieco(mmuphin(x, 'batch', 'cond + age', md)), no_mieco(r_f))
  expect_identical(no_mieco(mmuphin(x, 'batch', y ~ cond + age, md)), no_mieco(r_f))
  # A two-sided formula without an environment.
  expect_identical(no_mieco(mmuphin(x, 'batch', structure(quote(y ~ cond + age), class = 'formula'), md)), no_mieco(r_f))

  expect_error(mmuphin(x), '`batch` is required')
  expect_error(mmuphin(x, rep('a', 48)), 'at least two batches')
  expect_error(mmuphin(x, c(rep('a', 47), 'b')), 'at least 2 samples; this one has')
  expect_error(mmuphin(x, c(rep('a', 46), 'b', 'c')), "these have fewer: 'b', 'c'")
  expect_error(mmuphin(x, b, ~ cond), '`formula` needs `data`')
  expect_error(mmuphin(x, b, ~ nope, md), "Not found in `data`: 'nope'")
  expect_error(mmuphin(x, 'batch', ~ batch, md), 'Covariates and batch are confounded')
  md2 <- md; md2$cond2 <- md2$cond
  expect_error(mmuphin(x, 'batch', ~ cond + cond2, md2), 'covariates in `formula` are confounded')
  md2$one <- 'k'
  expect_error(mmuphin(x, 'batch', ~ one, md2), 'single value')

  x_na <- x; x_na[2, 2] <- NA
  expect_error(combat(x_na, b), 'NA')
  x_neg <- x; x_neg[2, 2] <- -1
  expect_error(combat(x_neg, b, norm = 'clr'), 'negative')
  expect_error(mmuphin(x * 0, b), 'only zeros')
  expect_error(combat(x * 0, b, norm = 'clr'), 'only zeros; cannot perform CLR normalization')
  expect_error(combat(x * 0, b, norm = 'log'), 'only zeros; cannot perform log normalization')
  expect_error(mmuphin(x, b, tol = 0), '`tol`')
  expect_error(mmuphin(x, b, max_iters = 1.5), '`max_iters`')
  expect_error(mmuphin(x, b, pseudocount = -1), '`pseudocount`')
  expect_error(mmuphin(x, b, zero_inflation = FALSE, pseudocount = 0), 'needs `zero_inflation = TRUE`')
  expect_error(mmuphin(x, b, max_iters = 1), 'did not converge in 1 iterations')

  # A batch can't be adjusted: present in fewer than two adjustable
  # features.
  xb <- x; xb[b == 'b3', -1] <- 0
  expect_error(mmuphin(xb, b), "can't be adjusted: .*'b3'")
  # No feature can be adjusted.
  xs <- matrix(0, 6, 3); xs[1:2, 1] <- 1; xs[3:4, 2] <- 1; xs[5:6, 3] <- 1
  expect_error(mmuphin(xs, rep(1:3, each = 2)), 'No feature can be adjusted')

  expect_error(combat(lx, lxb, norm = 'percent'), '`norm`')
  expect_error(combat(lx, lxb, parametric = 'yes'), '`parametric`')
  expect_error(combat(lx, lxb, ref_batch = 'zz'), '`ref_batch` must be one of')
  expect_error(combat(lx, lxb, max_iters = 1), 'did not converge')
  expect_error(combat(lx[, 24:25], lxb), 'Fewer than two features')
  expect_message(combat(cb$counts, lxb, norm = 'clr'), '^pseudocount = 0[.]5: half the smallest value above zero[.]$', class = 'mieco_auto')


  #--------------------------------------------------
  # Attributes, printing, plotting.
  #--------------------------------------------------

  expect_identical(attr(base, '.mieco')$plots, c('shrinkage', 'means'))
  out <- utils::capture.output(print(rt))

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
  # The caption's texts: grey, under the plot.
  captions <- function (x, ...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(x, ...)
    unlist(lapply(grDevices::recordPlot()[[1]], function (cl)
      if (identical(cl[[2]][[1]]$name, 'C_text') && identical(cl[[2]][[9]], 'grey30')) cl[[2]][[3]] ))
  }
  expect_identical(captions(combat(lx, lxb, mean_only = TRUE)), 'Locations only (mean_only)')

  grDevices::pdf(NULL)
  expect_silent(plot(base, type = 'means', log = 'xy'))
  expect_silent(plot(base, legend = NULL))
  expect_error(plot(base, type = 'other'), '`type`')
  lost <- base
  attr(lost, 'batch_means') <- NULL
  expect_error(plot(lost), 'lost the attributes')

  # Without a known method: a generic title, and values on the means plot.
  odd <- r0
  attr(odd, 'method') <- NULL
  expect_true('Batch Correction' %in% titles(odd))
  attr(odd, 'method') <- 'other'
  expect_true('Batch mean value' %in% titles(odd, type = 'means'))

  # No finite location effects: a default range.
  odd <- r0
  be  <- attr(odd, 'batch_effects')
  be$gamma_hat <- NA_real_
  attr(odd, 'batch_effects') <- be
  expect_silent(suppressWarnings(plot(odd)))
  grDevices::dev.off()


  #--------------------------------------------------
  # More argument checks.
  #--------------------------------------------------
  expect_error(combat(lx), '`batch` is required')
  expect_error(mmuphin(matrix(letters[1:8], 4), c(1, 1, 2, 2)), '`counts` must be numeric')
  expect_error(mmuphin(x, b, data = 1:48), '`data` must be a data.frame of sample metadata')
  expect_error(mmuphin(x, b, 'cond +', md), '`formula` must be a one-sided formula')
  expect_error(mmuphin(x, b, 5, md), '`formula` must be a one-sided formula')
  md3 <- md; md3$age[4] <- Inf
  md3$age2 <- md3$age
  expect_error(mmuphin(x, 'batch', ~ age + age2, md3), "Infinite values in `data` columns: 'age', 'age2'")
  md3$cond[4] <- NA; md3$age[4] <- NA
  expect_error(mmuphin(x, 'batch', ~ age + cond, md3), "Missing values \\(NA\\) in `data` columns")

  # `~ 1`: no covariates.
  expect_identical(no_mieco(mmuphin(x, 'batch', ~ 1, md)), no_mieco(r_col))

  # A logical covariate: as a factor of FALSE and TRUE.
  md3 <- md; md3$flag <- md3$cond == md3$cond[[1]]
  md3$fac <- factor(md3$flag)
  expect_identical(
    plain(mmuphin(x, 'batch', ~ flag, md3)),
    plain(mmuphin(x, 'batch', ~ fac, md3)) )

  # A logical table: 0/1 values.
  set.seed(4)
  lt <- matrix(stats::runif(48 * 6) > 0.5, 48, 6)
  expect_identical(plain(combat(lt, b)), plain(combat(lt * 1, b)))

  # ComBat's shrinkage gives NaN when every batch has the same mean for
  # every feature (gamma hat and its prior mean both 0).
  same <- cbind(c(1, 2, 3, 4, 4, 3, 2, 1), c(2, 4, 6, 8, 8, 6, 4, 2), c(0, 4, 0, 4, 4, 0, 4, 0))
  sb   <- rep(c('a', 'b'), each = 4)
  expect_error(combat(same, sb), "batch 'a''s effects gave NaN")

  # The non-parametric prior with no finite weight: the other feature's
  # variance in the batch is so small that every likelihood underflows.
  tiny <- cbind(c(0, 1e-155, 0, 1, 2, 3), c(10, -10, 0, 1, 5, 2))
  tb   <- rep(c('a', 'b'), each = 3)
  expect_error(
    combat(tiny, tb, parametric = FALSE),
    "non-parametric estimate for feature '2' in batch 'a' has no finite weight" )
  colnames(tiny) <- c('u', 'v')
  expect_error(combat(tiny, tb, parametric = FALSE), "feature 'v' in batch 'a'")

  # MMUPHin's shrinkage fails when a batch's standardised values are all
  # equal to the shrunken location: here every feature is constant in
  # batch a, with the same standardised value.
  sym <- rbind(matrix(1, 4, 4), c(1, 1, 3, 3), c(3, 3, 1, 1), c(1, 1, 3, 3), c(3, 3, 1, 1))
  expect_error(mmuphin(sym, sb), "batch 'a''s effects failed for feature '1'")
  colnames(sym) <- paste0('F', 1:4)
  expect_error(mmuphin(sym, sb, zero_inflation = FALSE), "failed for feature 'F1'")


  #--------------------------------------------------
  # The batch_correct() wrapper's registry.
  #--------------------------------------------------

  expect_identical(rownames(list_batch_corrections(nm = 'id')), list_batch_corrections('id'))
  expect_identical(names(list_batch_corrections('list')), list_batch_corrections('id'))
  expect_identical(list_batch_corrections('name', 'id')[['conqur']], 'ConQuR')
  expect_error(match_batch_correction('comb'), 'matches multiple options: combat, combat_seq')
  expect_error(match_batch_correction('xyz'), 'does not match any option')
  expect_error(match_batch_correction(1), '`method` must be a character vector')
  expect_error(match_batch_correction(c('a', 'b')), '`method` must be length 1')
  expect_error(match_batch_correction(NA_character_), '`method` must not be NA')
  expect_error(match_batch_correction('--'), '`method` must contain alphabetic characters')
  expect_error(batch_correct(x), '`method` is required')

#})

# (Build tier. The validation tier's tests/full/validation/test-decontam.r has the rest.)

#test_that("decontam", {

  # decontam() and decontam_not(): against decontam's isContaminant() and
  # isNotContaminant() (Artistic-2.0), stored by
  # data-raw/expected/decontam.r; the prevalence score against base R's
  # prop.test() and fisher.test(); and the rules for inputs, threads and
  # table classes.

  exit_if_not(requireNamespace("Matrix", quietly = TRUE))
  exit_if_not(requireNamespace("slam",   quietly = TRUE))

  f <- readRDS(file.path('..', 'expected', 'decontam.rds'))
  q <- function (expr) suppressWarnings(expr)

  # The largest relative difference, where both are numbers; and whether the
  # NAs agree.
  rel_diff <- function (a, b) {
    ok <- !is.na(a) & !is.na(b)
    if (!any(ok)) return (0)
    max(abs(a[ok] - b[ok]) / pmax(abs(b[ok]), 1e-300))
  }
  same_na <- function (a, b) identical(is.na(a), is.na(b))


  #--------------------------------------------------
  # isContaminant(): every method, batch combination and
  # threshold form; scores at 1e-12, calls and
  # prevalences identical.
  #--------------------------------------------------
  ref  <- f$contaminant
  keys <- unique(ref[, c('case', 'method', 'batch_combine', 'batched', 'threshold', 'normalize', 'use')])

  worst <- 0
  for (i in seq_len(nrow(keys))) {
    k   <- keys[i, ]
    r   <- ref[ref$case == k$case & ref$method == k$method & ref$batch_combine == k$batch_combine &
                 ref$batched == k$batched & ref$threshold == k$threshold &
                 ref$normalize == k$normalize & ref$use == k$use, ]
    t   <- f$tables[[k$case]]
    X   <- t$X
    if (!k$normalize) { X <- X / rowSums(X) * 1000; X[!is.finite(X)] <- 0 }
    use <- strsplit(k$use, ' ')[[1]]
    thr <- as.numeric(strsplit(k$threshold, ' ')[[1]])
    res <- q(decontam(
      X, conc = if ('conc' %in% use) t$conc, neg = if ('neg' %in% use) t$neg,
      method = k$method, batch = if (k$batched) t$batch, batch_combine = k$batch_combine,
      threshold = thr, norm = if (k$normalize) 'percent' else 'none', cpus = 2L ))
    info <- paste(unlist(k), collapse = ' ')

    expect_identical(res$feature, r$feature, info = info)
    expect_identical(res$prev, r$prev, info = info)
    expect_identical(res$contaminant, r$contaminant, info = info)
    for (col in c('freq', 'p_freq', 'p_prev', 'p')) {
      expect_true(same_na(res[[col]], r[[col]]), info = paste(info, col))
      d <- rel_diff(res[[col]], r[[col]])
      worst <- max(worst, d)
      expect_true(d < 1e-12, info = paste(info, col))
    }
  }


  #--------------------------------------------------
  # The prevalence score on every 2 x 2 table with up to
  # 10 controls and 10 samples: each feature of a table
  # is one (a, c), present in `a` of the `n1` controls
  # and `c` of the `n2` samples. Against prop.test() and,
  # where it warns, fisher.test()'s mid-p (decontam's
  # rule); 0.5 when present everywhere, NA in under two.
  #--------------------------------------------------
  fisher_mid <- function (tab) {
    g <- stats::fisher.test(tab, alternative = 'greater')$p.value
    l <- stats::fisher.test(tab, alternative = 'less')$p.value
    g - (g + l - 1) / 2
  }
  n_warned <- 0L
  worst    <- 0
  for (n1 in c(1:4, 7, 10)) for (n2 in c(1:4, 6, 10)) {
    ac <- expand.grid(a = 0:n1, c = 0:n2)
    X  <- matrix(0L, n1 + n2, nrow(ac))
    for (j in seq_len(nrow(ac))) {
      if (ac$a[j] > 0) X[seq_len(ac$a[j]), j] <- 1L
      if (ac$c[j] > 0) X[n1 + seq_len(ac$c[j]), j] <- 1L
    }
    X   <- cbind(X, 1L)   # no empty samples
    neg <- rep(c(TRUE, FALSE), c(n1, n2))
    res <- q(decontam(X, neg = neg, cpus = 1L))
    for (j in seq_len(nrow(ac))) {
      a <- ac$a[j]; c <- ac$c[j]
      tab <- matrix(c(a, c, n1 - a, n2 - c), 2)
      exp <- if (a + c < 2) NA_real_
             else if (a == n1 && c == n2) 0.5
             else tryCatch(
               stats::prop.test(tab, alternative = 'greater')$p.value,
               warning = function (w) { n_warned <<- n_warned + 1L; fisher_mid(tab) } )
      got <- res$p_prev[[j]]
      expect_identical(is.na(got), is.na(exp), info = paste(n1, n2, a, c))
      if (!is.na(exp)) {
        d <- abs(got - exp) / max(abs(exp), 1e-300)
        worst <- max(worst, d)
        expect_true(d < 1e-12, info = paste(n1, n2, a, c))
      }
    }
  }


  #--------------------------------------------------
  # Threads, table classes, orientation.
  #--------------------------------------------------
  t <- f$tables$main
  X <- t$X
  if (packageVersion("Matrix") >= "1.5") {
    COMPRESSED <- "CsparseMatrix"; TRIPLET <- "TsparseMatrix"; UNPACKED <- "unpackedMatrix"
  } else {
    COMPRESSED <- "dgCMatrix"; TRIPLET <- "dgTMatrix"; UNPACKED <- "dgeMatrix"
  }
  Xd <- X; storage.mode(Xd) <- 'double'
  base <- decontam(X, t$conc, t$neg, batch = t$batch, cpus = 1L)
  expect_identical(decontam(as(Matrix::Matrix(Xd, sparse = FALSE), UNPACKED), t$conc, t$neg, batch = t$batch), base)
  expect_identical(no_mieco(decontam(slam::as.simple_triplet_matrix(t(Xd)), t$conc, t$neg, margin = 2, batch = t$batch)), no_mieco(base))

  base_not <- decontam_not(X, t$neg, cpus = 1L)

  # A wide table, so that the threads have work.
  set.seed(3)


  #--------------------------------------------------
  # The result.
  #--------------------------------------------------


  # Features without names are numbered.
  expect_identical(decontam(unname(X), unname(t$conc))$feature, as.character(seq_len(ncol(X))))


  #--------------------------------------------------
  # Per-sample values: by name, from `data`.
  #--------------------------------------------------
  meta <- data.frame(dna = t$conc, blank = t$neg, run = t$batch, row.names = rownames(X))
  expect_identical(no_mieco(decontam(X, 'dna', 'blank', meta, batch = 'run')), no_mieco(base))
  meta_pos <- meta
  rownames(meta_pos) <- NULL   # matched by position
  expect_identical(no_mieco(decontam(X, 'dna', 'blank', meta_pos, batch = 'run')), no_mieco(base))


  #--------------------------------------------------
  # Edge cases.
  #--------------------------------------------------
  e <- f$tables$edge
  expect_warning(r <- decontam(e$X, e$conc, e$neg), 'Removed 1 sample with zero total')

  # Batches: at least 2 samples; a warning at 4 or fewer.
  b <- t$batch; b[1] <- 'solo'
  expect_error(decontam(X, t$conc, batch = b), "at least 2 samples, but 'solo' has fewer")
  b[2] <- 'solo2'
  expect_error(decontam(X, t$conc, batch = b), "'solo', 'solo2' have fewer")
  b <- t$batch; b[1:4] <- 'small'
  expect_warning(decontam(X, t$conc, batch = b), 'very few')

  # Invalid arguments.
  cz <- t$conc; cz[5] <- 0
  cz[5] <- NA
  cz[6] <- -1
  expect_error(decontam(unname(X), cz), "but is not for 2 samples: '5', '6'")
  cz[6] <- t$conc[6]
  expect_error(decontam(X, as.character(t$conc)), 'numeric')
  expect_error(decontam(X, neg = as.integer(t$neg)), 'logical')
  expect_error(decontam(X, t$conc, method = 'prevalence'), '`neg` is required')
  expect_error(decontam(X, neg = t$neg, method = 'frequency'), '`conc` is required')
  expect_error(decontam(X, t$conc, threshold = -0.1), 'from 0 to 1')
  expect_error(decontam(X, t$conc, threshold = c(0.1, 0.5)), 'single number')
  expect_error(decontam(X, t$conc, t$neg, method = 'both', threshold = c(0.1, 0.2, 0.3)), 'one or two')
  expect_error(decontam(X, t$conc, method = 'nope'), '`method` must be one of')
  expect_error(decontam(X, t$conc, norm = 'clr'), '"percent" or "none"')
  expect_error(decontam(-X, t$conc), 'negative')
  expect_error(decontam_not(X), '`neg` is required')
  expect_error(decontam(matrix(0, 3, 3), c(1, 2, 3)), 'empty')


  #--------------------------------------------------
  # Printing and plots.
  #--------------------------------------------------


  drawn <- function (x, ...) {
    v <- withVisible(plot(x, ...))
    identical(v$value, x) && !v$visible
  }
  grDevices::pdf(NULL)
  expect_true(drawn(decontam(X, t$conc, t$neg, method = 'both', threshold = c(0.1, 0.5))))
  expect_true(drawn(decontam(X, t$conc), breaks = 10))
  expect_true(drawn(decontam(X, neg = t$neg)))
  expect_true(drawn(decontam(X, t$conc, t$neg, method = 'minimum')))
  # Statistics in the subtitle, notes in the caption (grey): the texts the
  # plot draws with text() or mtext(), sorted by colour.
  heads <- function (x, ...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(x, ...)
    out <- list(sub = character(0), caption = character(0))
    for (cl in grDevices::recordPlot()[[1]]) {
      a  <- cl[[2]]
      nm <- a[[1]]$name
      if (!nm %in% c('C_text', 'C_mtext')) next
      lab <- if (nm == 'C_text') a[[3]] else a[[2]]
      col <- if (nm == 'C_text') a[[9]] else a[[10]]
      k   <- if (identical(col, 'grey30')) 'caption' else 'sub'
      if (is.character(lab)) out[[k]] <- c(out[[k]], gsub('\n', ' ', lab))
    }
    out
  }
  expect_identical(attr(decontam(X, t$conc), '.mieco')$plots, 'histogram')
  expect_identical(attr(base, '.mieco')$plots, c('histogram', 'scatter'))
  expect_error(plot_scatter(decontam(X, t$conc)), 'cannot draw a result of decontam')
  expect_error(plot_mieco_decontam(decontam(X, t$conc), 'scatter'), 'needs negative controls')
  expect_error(plot_mieco_decontam(base, 'nope'), '`type`')
  expect_error(plot(q(decontam(e$X[-3, 10:11], e$conc[-3]))), 'no scores')
  expect_identical(plot_histogram(base_not), base_not)
  expect_identical(plot_scatter(base_not), base_not)
  expect_identical(attr(base_not, '.mieco')$plots, c('histogram', 'scatter'))
  expect_error(plot(base, 'heatmap'),'cannot draw a result of decontam')
  expect_warning(plot_frequency(e$X, 1:3, e$conc, e$neg), 'Removed 1 sample with')
  X2 <- X; X2[1:2, ] <- 0L
  expect_warning(plot_frequency(X2, 1, t$conc), 'Removed 2 samples with')
  expect_error(plot_frequency(X, 'nope', t$conc), 'not in `counts`')
  expect_error(plot_frequency(X, 1), '`conc` is required')
  expect_error(plot_frequency(X, 1, t$conc, models = NA), '`models`')
  expect_error(plot_frequency(X, 1, t$conc, log = NA), '`log` must be TRUE or FALSE')
  expect_error(plot_frequency(X * 0, 1, t$conc), 'Every sample in `counts` is empty')
  expect_error(plot_frequency(X, 1, as.character(t$conc)), '`conc` must be numeric')
  expect_error(plot_frequency(X, 1, cz), "`conc` must be finite and greater than 0, but is not for 1 sample: 'S05'")
  expect_error(plot_frequency(X, 1, t$conc, as.integer(t$neg)), '`neg` must be logical')
  expect_error(plot_frequency(X, 1, 'dna', 'run', meta), "`data` column 'run' must be logical")

  # A feature with no counts on log axes: nothing to draw, a default range.
  Xz <- X; Xz[, 'F01'] <- 0L
  expect_silent(dz <- plot_frequency(Xz, 'F01', t$conc, t$neg))

  # A result without its `test` attribute is drawn as a prevalence test's.
  nt <- base_not
  attr(nt, 'test') <- NULL
  expect_true(drawn(nt))
  grDevices::dev.off()

  # Inputs: logical tables are 0/1 counts; other types, NA and `data` that
  # isn't a table are refused; a factor `neg` is not logical.
  Xl <- X > 2
  expect_identical(decontam(Xl, t$conc, t$neg), decontam(Xl * 1, t$conc, t$neg))
  expect_error(decontam(matrix(letters[1:6], 2), 1:2), '`counts` must be numeric')
  Xn <- Xd; Xn[3, 3] <- NA
  expect_error(decontam(Xn, t$conc), '`counts` must not contain NA, NaN, or infinite values')
  expect_error(decontam(X, 'dna', data = t$conc), '`data` must be a data.frame')
  expect_error(decontam_not(X, factor(t$neg)), '`neg` must be logical')

#})

# (Build tier. The validation tier's tests/full/validation/test-largevis.r has the rest.)

#test_that("largevis", {

source('../figure_parts.r', local = TRUE)

  quiet <- function (expr) suppressMessages(expr)
  plain <- function (x) unname(unclass(no_mieco(x))[, , drop = FALSE])


  #--------------------------------------------------
  # Defaults: attributes, title, plot.
  #--------------------------------------------------
  dm <- bray(iris[, 1:4])
  x  <- quiet(largevis(dm))

  expect_identical(dim(x), c(150L, 2L))
  expect_identical(colnames(x), c('LargeVis1', 'LargeVis2'))
  expect_identical(
    names(attributes(no_mieco(x))),
    c('dim', 'dimnames', 'method', 'eig', 'prop', 'init', 'n_epochs', 'perplexity', 'n_neighbors', 'class') )
  expect_identical(attr(x, 'method'), 'largevis')
  expect_identical(attr(x, 'eig'),  c(NA_real_, NA_real_))
  expect_identical(attr(x, 'prop'), c(NA_real_, NA_real_))
  expect_identical(attr(x, 'init'), 'pcoa')
  expect_equal(attr(x, 'perplexity'), 149 / 3)
  expect_identical(attr(x, 'n_neighbors'), 149L)
  expect_equal(unname(colMeans(x)), c(0, 0))
  expect_identical(attr(x, '.mieco')$title, 'LargeVis of Bray-Curtis Dissimilarity')
  mt <- methods_text(x)
  expect_true(grepl('Samples were ordinated by LargeVis', mt[[1]], fixed = TRUE))
  expect_true('tang2016' %in% names(mt))

  grDevices::pdf(NULL)
  expect_silent(plot(x, 'Species', iris))
  grDevices::dev.off()
  expect_null(ord_subtitle(x))
  expect_identical(ord_caption(x), 'Perplexity = 49.7, 149 nearest neighbours')

  # Through dist_ord(), by either name.
  few <- quiet(largevis(dm, n_epochs = 20))
  expect_identical(no_mieco(quiet(dist_ord(dm, 'largevis', n_epochs = 20))), no_mieco(few))
  expect_identical(no_mieco(quiet(dist_ord(dm, 'lvish',    n_epochs = 20))), no_mieco(few))

  # setosa apart from the rest, and near neighbours kept.
  d2 <- as.matrix(dist(plain(x)))
  nn <- apply(d2 + diag(Inf, 150), 1, which.min)
  expect_true(all((iris$Species == 'setosa') == (iris$Species[nn] == 'setosa')))


  #--------------------------------------------------
  # What "auto" chooses, and says.
  #--------------------------------------------------
  said <- function (expr) {
    out <- character(0)
    withCallingHandlers(expr, message = function (m) {
      out <<- c(out, trimws(conditionMessage(m)))
      invokeRestart('muffleMessage')
    })
    out
  }
  d20 <- dist(iris[1:20, 1:4])
  expect_identical(
    said(largevis(d20, n_epochs = 5)),
    c('perplexity = 6.333: the most that 20 samples allow, (n - 1) / 3.',
      'n_neighbors = 19: 3 times the perplexity.') )
  expect_identical(
    said(largevis(d20, n_neighbors = 6, n_epochs = 5)),
    'perplexity = 2: a third of `n_neighbors` = 6.' )
  s <- said(largevis(d20, perplexity = 5, n_neighbors = 10))
  expect_true(grepl('^n_epochs = [0-9]+: about 10,000 neighbour pairs sampled per sample[.]$', s))
  expect_identical(said(largevis(d20, perplexity = 5, n_neighbors = 10, n_epochs = 5)), character(0))

  # 50 with enough samples; NULL is "auto".
  b <- quiet(largevis(bray(big_mtx[rep(seq_len(nrow(big_mtx)), 2), ]), n_epochs = 1))
  expect_identical(attr(b, 'perplexity'),  50)
  expect_identical(attr(b, 'n_neighbors'), 150L)
  expect_identical(attr(quiet(largevis(d20, perplexity = NULL, n_neighbors = NULL, n_epochs = 5)), 'n_neighbors'), 19L)

  # 10,000 pairs per sample: an epoch samples sum(w) / max(w) of them.
  P  <- .Call(C_tsne_p, as.double(d20), 20L, 5, 9L, NA, 2^-floor(log2(max(d20))), 1L)
  a5 <- quiet(largevis(d20, perplexity = 5, n_neighbors = 10))
  expect_identical(attr(a5, 'n_epochs'), as.integer(round(10000 * 20 * max(P$val) / sum(P$val))))

  # Reductions to what the samples allow.
  expect_warning(r <- quiet(largevis(d20, perplexity = 30, n_epochs = 5)),
                 '`perplexity` reduced from 30 to 6.33333, the most that 20 samples allow', fixed = TRUE)
  expect_equal(attr(r, 'perplexity'), 19 / 3)
  expect_warning(r <- quiet(largevis(d20, perplexity = 30, n_neighbors = 40, n_epochs = 5)), 'reduced from 30 to 19')
  expect_identical(attr(r, 'n_neighbors'), 20L)


  #--------------------------------------------------
  # The weights: symmetric, each sample's neighbours at
  # the perplexity asked for, without rounding it to
  # single precision (tsne() does, as scikit-learn).
  #--------------------------------------------------
  ref <- readRDS('../expected/largevis.rds')
  n   <- 100L
  P   <- .Call(C_tsne_p, as.double(ref$d), n, 10, 29L, NA, 1, 1L)
  expect_identical(P$ptr, ref$weights$p)
  expect_identical(P$col, ref$weights$i)
  expect_true(max(abs(P$val * n / ref$weights$x - 1)) < 1e-12)

  # A power of 2 changes nothing.
  expect_identical(.Call(C_tsne_p, as.double(ref$d), n, 10, 29L, NA, 2^-3, 1L)$ptr, P$ptr)
  y <- quiet(largevis(ref$d, perplexity = 10, n_epochs = 5))
  expect_identical(plain(quiet(largevis(ref$d * 1024, perplexity = 10, n_epochs = 5))), plain(y))
  expect_identical(plain(quiet(largevis(ref$d * 2^-200, perplexity = 10, n_epochs = 5))), plain(y))


  #--------------------------------------------------
  # The layout: uwot's batch mode, from the same start
  # and seeds, for 5 epochs. (64-bit only: the x87 unit
  # of 32-bit builds rounds otherwise.)
  #--------------------------------------------------
  set.seed(ref$sgd$seed)
  seeds <- floor(runif(2 * n * 5) * 4294967295)
  opt   <- c(7, 1, 5, 0.5, 0.9, 1e-7)
  x5    <- .Call(C_largevis_sgd, P, ref$sgd$init, 5L, opt, seeds, 1L)
  if (.Machine$sizeof.pointer == 8)
    expect_equal(scale(x5, scale = FALSE), ref$sgd$epochs5, tolerance = 1e-5, check.attributes = FALSE)

  # largevis() runs it from its own seeds.
  z <- .Call(C_largevis_sgd, P, ref$sgd$init, 5L, opt, 9L, 1L)
  g <- largevis(ref$d, perplexity = 10, n_neighbors = 30, n_epochs = 5, init = ref$sgd$init, seed = 9)
  expect_equal(plain(g), ord_flip(scale(z, scale = FALSE)), check.attributes = FALSE)
  expect_identical(attr(g, 'init'), 'matrix')

  # Each setting reaches it.
  for (arg in list(list(learning_rate = 0.5), list(negative_sample_rate = 2), list(repulsion_strength = 1),
                   list(seed = 1), list(n_neighbors = 20), list(perplexity = 5))) {
    args <- list(dm = ref$d, perplexity = 10, n_neighbors = 30, n_epochs = 5, init = ref$sgd$init, seed = 9)
    args[names(arg)] <- arg
    expect_false(identical(plain(do.call(largevis, args)), plain(g)), info = names(arg))
  }


  #--------------------------------------------------
  # Deterministic, for any number of cpus (enough
  # samples to start threads), and R's RNG untouched.
  #--------------------------------------------------
  set.seed(1)
  rs   <- .Random.seed
  dbig <- bray(ref$counts)
  p1   <- quiet(largevis(dbig, n_epochs = 30, cpus = 1))
  expect_identical(quiet(largevis(dbig, n_epochs = 30, cpus = 2)), p1)
  expect_identical(.Random.seed, rs)


  #--------------------------------------------------
  # Starting coordinates.
  #--------------------------------------------------
  # PCoA axes with standard deviation 1e-4, in steps of 2^-12 of it.
  x0 <- quiet(largevis(ref$d, n_epochs = 0))
  expect_identical(attr(x0, 'n_epochs'), 0L)
  pc <- plain(pcoa(ref$d, n_axes = 2))
  st <- floor(scale(pc) * 2^12 + 0.5 + 1e-6) / 2^12 * 1e-4
  expect_equal(abs(plain(x0)), abs(scale(st, scale = FALSE)), tolerance = 1e-12, check.attributes = FALSE)

  # Random ones, from `seed`; also when PCoA has too few axes (a line).
  r0 <- quiet(largevis(ref$d, n_epochs = 0, init = 'random', seed = 3))
  expect_identical(attr(r0, 'init'), 'random')
  expect_true(all(apply(plain(r0), 2, sd) > 0.8e-4 & apply(plain(r0), 2, sd) < 1.2e-4))
  expect_false(identical(plain(quiet(largevis(ref$d, n_epochs = 0, init = 'random'))), plain(r0)))
  expect_identical(attr(quiet(largevis(dist(1:12), n_epochs = 5)), 'init'), 'random')

  # C_umap_scale(), in plain double: scale()'s result.
  m <- plain(pcoa(ref$d, n_axes = 3))
  expect_equal(.Call(C_umap_scale, m, 2), scale(m) * 2, tolerance = 1e-12, check.attributes = FALSE)

  # Names kept; other numbers of axes.
  dd <- as.matrix(d20)
  dimnames(dd) <- list(paste('S', 1:20), paste('S', 1:20))
  x3 <- quiet(largevis(dd, n_axes = 3, n_epochs = 5))
  expect_identical(dimnames(x3), list(paste('S', 1:20), paste0('LargeVis', 1:3)))


  #--------------------------------------------------
  # Small and degenerate inputs.
  #--------------------------------------------------
  for (k in 2:5) {
    s <- quiet(largevis(dist(iris[seq_len(k) * 20, 1:4]), n_axes = 1))
    expect_identical(dim(s), c(k, 1L))
    expect_true(all(is.finite(s)))
  }
  one <- largevis(dist(1))
  expect_identical(plain(one), matrix(0, 1, 2))
  expect_identical(attr(one, 'init'), 'none')
  expect_identical(attr(one, 'n_epochs'), 0L)
  expect_identical(attr(largevis(dist(1), init = matrix(5, 1, 2), n_epochs = 3), 'init'), 'matrix')
  expect_identical(dim(largevis(structure(numeric(0), Size = 0L, class = 'dist'))), c(0L, 2L))

  # Duplicates, and distances that are all 0.
  expect_true(all(is.finite(quiet(largevis(dist(rep(c(1, 2, 3, 5, 8), each = 4)), n_epochs = 20)))))
  expect_true(all(is.finite(quiet(largevis(dist(rep(1, 8)), n_epochs = 20)))))


  #--------------------------------------------------
  # Invalid arguments.
  #--------------------------------------------------
  expect_error(largevis(d20, n_axes = 0), '`n_axes` must be')
  expect_error(largevis(d20, n_axes = 1e9), '`n_axes` must be at most')
  expect_error(largevis(d20, perplexity = 0.5), '`perplexity` must be a number of at least 1')
  expect_error(largevis(d20, n_neighbors = 1), '`n_neighbors` must be a whole number of at least 2')
  expect_error(largevis(d20, perplexity = 10, n_neighbors = 10), '`n_neighbors` must be more than `perplexity`')
  expect_error(largevis(d20, n_epochs = -1), '`n_epochs` must be')
  expect_error(largevis(d20, n_epochs = 2.5), '`n_epochs` must be')
  expect_error(largevis(d20, learning_rate = 0), '`learning_rate` must be')
  expect_error(largevis(d20, negative_sample_rate = 0), '`negative_sample_rate` must be')
  expect_error(largevis(d20, repulsion_strength = -1), '`repulsion_strength` must be')
  expect_error(largevis(d20, init = 'spectral'), '`init` must be')
  expect_error(quiet(largevis(d20, init = matrix(0, 3, 2))), '20 rows and 2 columns')
  expect_error(quiet(largevis(d20, init = matrix(1, 20, 2))), 'all the same')
  expect_error(largevis(d20, seed = 0.5))
  expect_error(largevis(d20, cpus = 0))
  expect_error(largevis(dist(c(1, 2, NA))))
  expect_error(quiet(largevis(d20, n_epochs = 5, learning_rate = 1e300)), 'LargeVis diverged')

#})

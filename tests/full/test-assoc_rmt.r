#test_that("assoc_rmt", {

  # assoc_rmt() and assoc_network(threshold = 'rmt'): against RMThreshold's
  # outputs (data-raw/expected/assoc_rmt.r), against base-R versions of the
  # unfolding and the tests, and their edge cases, determinism and argument
  # checks.

  ref <- readRDS(file.path('expected', 'assoc_rmt.rds'))

  # A reference matrix, rebuilt from its lower triangle.
  ref_matrix <- function (r) {
    m <- diag(r$n)
    m[lower.tri(m)] <- r$matrix
    m <- m + t(m)
    diag(m) <- 1
    dimnames(m) <- list(r$labels, r$labels)
    m
  }

  # A correlation-like matrix from a symmetric one: scaled into [-1, 1]
  # off the diagonal, 1 on it.
  as_assoc <- function (a, s = max(abs(a)) * 1.001) {
    m <- a / s
    diag(m) <- 1
    dimnames(m) <- list(paste0('F', seq_len(nrow(m))), paste0('F', seq_len(nrow(m))))
    m
  }

  block <- ref_matrix(ref$block)
  noise <- ref_matrix(ref$noise)


  #----------------------------------------------------------------
  # RMThreshold: the same eigenvalues (it scales them to a largest of
  # 1), the same features kept, the same outliers left out, and the same
  # spacings with Gaussian unfolding, but for its density on a grid.
  #----------------------------------------------------------------
  for (nm in c('block', 'noise')) {
    r <- ref[[nm]]
    m <- if (nm == 'block') block else noise
    v <- abs(m[lower.tri(m)])
    for (e in r$eigen) {
      ev <- .Call(C_assoc_rmt, v, r$n, e$threshold, 1L)
      expect_identical(ev[[1]], as.integer(e$n), info = paste(nm, e$threshold))
      mine <- sort(ev[[3]][[1]])
      expect_equal(mine / max(mine), e$eigenvalues, tolerance = 1e-10, info = paste(nm, e$threshold))
      if (e$n >= 11) {
        sg <- rmt_spacings(mine, 'gaussian')
        expect_identical(attr(sg, 'n_outliers'), as.integer(e$n_outliers), info = paste('outliers', nm, e$threshold))
        expect_true(max(abs(sg - e$spacings_gaussian)) < 0.01, info = paste('spacings', nm, e$threshold))
      }
    }
  }

  # The block matrix: with Gaussian unfolding, RMThreshold's spacings are
  # closer to the Wigner surmise below 0.3 and to the exponential from
  # 0.3. mieco's GOE fit holds and its Poisson fit is rejected below 0.3,
  # and its transition ends at 0.35 with either unfolding.
  s     <- ref$block$scan[ref$block$scan$unfold == 'gaussian', ]
  expon <- s$dist_expon < s$dist_wigner
  expect_equal(s$threshold[which(expon)[1]], 0.3)
  expect_true(all(expon[s$threshold >= 0.3]))
  for (unf in c('gaussian', 'spline')) {
    x <- assoc_rmt(block, thresholds = s$threshold, unfold = unf, cpus = 1)
    expect_true(all(x$p_goe[!expon] > 0.01) && all(x$p_poisson[!expon] < 0.01), info = unf)
    expect_equal(attr(x, 'threshold'), 0.35, info = unf)
    expect_equal(attr(x, 'threshold_goe'), 0.35, info = unf)
    expect_true(all(x$p_goe[s$threshold > 0.5] < 0.01), info = unf)
  }


  #----------------------------------------------------------------
  # The unfolding and the tests, against base R.
  #----------------------------------------------------------------
  ev <- sort(.Call(C_assoc_rmt, abs(block[lower.tri(block)]), 120L, 0.4, 1L)[[3]][[1]])

  # Without the outliers (Tukey's fences): here the 4 blocks' eigenvalues.
  q  <- stats::quantile(ev, c(0.25, 0.75))
  ev <- ev[ev >= q[[1]] - 1.5 * diff(q) & ev <= q[[2]] + 1.5 * diff(q)]
  expect_identical(length(ev), 116L)
  expect_identical(attr(rmt_spacings(c(ev, 50), 'spline'), 'n_outliers'), 1L)

  # Spline: monotone cubic through every ~20th rank.
  k  <- length(ev)
  j  <- unique(round(1 + (k - 1) * (seq_len(max(4, ceiling(k / 20) + 1)) - 1) / (max(4, ceiling(k / 20) + 1) - 1)))
  e  <- stats::splinefun(ev[j], j, method = 'monoH.FC')(ev)
  expect_equal(as.vector(rmt_spacings(ev, 'spline')), diff(e) / mean(diff(e)), tolerance = 1e-14)

  # Gaussian: the kernel density's cumulative count.
  h  <- stats::bw.nrd0(ev)
  e  <- sapply(ev, function (l) sum(stats::pnorm((l - ev) / h)))
  expect_equal(as.vector(rmt_spacings(ev, 'gaussian')), diff(e) / mean(diff(e)), tolerance = 1e-12)

  # Chi-square on bins equally likely under the distribution.
  s  <- rmt_spacings(ev, 'spline')
  n  <- length(s)
  K  <- max(2, min(ceiling(2 * n^0.4), floor(n / 5)))
  for (q in list(function (u) -log(1 - u), function (u) sqrt(-4 * log(1 - u) / pi))) {
    br <- c(0, q((1:(K - 1)) / K), Inf)
    o  <- table(cut(s, br, right = FALSE))
    ct <- suppressWarnings(stats::chisq.test(as.vector(o), p = rep(1 / K, K)))
    expect_equal(rmt_chisq(s, q), c(unname(ct$statistic), K - 1, ct$p.value), tolerance = 1e-12)
  }

  # Equal eigenvalues at the spline's points make one point each; all
  # equal: no spacings.
  ev2 <- c(rep(-1, 30), seq(0, 1, length.out = 20), rep(2, 30))
  s2  <- rmt_spacings(ev2, 'spline')
  expect_identical(length(s2), 79L)
  expect_true(all(is.finite(s2)) && abs(mean(s2) - 1) < 1e-12)
  expect_null(rmt_spacings(rep(1, 20), 'spline'))
  expect_null(rmt_spacings(rep(1, 20), 'gaussian'))


  #----------------------------------------------------------------
  # The limits: a GOE matrix's spacings are the GOE's, a block-diagonal
  # matrix of small independent blocks has Poisson spacings.
  #----------------------------------------------------------------
  set.seed(7)
  g   <- matrix(rnorm(200 * 200), 200)
  goe <- as_assoc((g + t(g)) / 2)
  x   <- suppressWarnings(assoc_rmt(goe, thresholds = 0, cpus = 1))
  expect_true(x$p_goe > 0.01 && x$p_poisson < 1e-6)
  bd <- matrix(0, 200, 200)
  for (b in 0:49) {
    i <- b * 4 + 1:4
    a <- matrix(rnorm(16), 4)
    bd[i, i] <- a + t(a)
  }
  x <- assoc_rmt(as_assoc(bd), thresholds = 0, cpus = 1)
  expect_true(x$p_poisson > 0.01 && x$p_goe < 1e-6)
  for (unf in c('spline', 'gaussian')) {
    expect_true(suppressWarnings(assoc_rmt(goe, 0, unfold = unf))$p_goe > 0.01, info = unf)
    expect_true(assoc_rmt(as_assoc(bd), 0, unfold = unf)$p_poisson > 0.01, info = unf)
  }


  #----------------------------------------------------------------
  # The result.
  #----------------------------------------------------------------
  x <- assoc_rmt(block, thresholds = seq(0.2, 0.6, by = 0.05), cpus = 1)
  expect_true(is_mieco(x, 'assoc_rmt') && is.data.frame(x))
  expect_identical(names(x), c('threshold', 'n_nodes', 'n_edges', 'n_outliers', 'chisq_poisson', 'p_poisson', 'chisq_goe', 'p_goe', 'df'))
  expect_identical(x$threshold, seq(0.2, 0.6, by = 0.05))
  expect_true(is.integer(x$n_nodes) && is.integer(x$n_edges) && is.integer(x$df) && is.integer(x$n_outliers))
  expect_identical(x$n_outliers, rep(4L, 9))
  v <- abs(block[lower.tri(block)])
  expect_identical(x$n_edges, vapply(x$threshold, function (t) sum(v >= t), 1L))
  expect_identical(x$n_nodes, vapply(x$threshold, function (t) {
    a <- abs(block) >= t
    diag(a) <- FALSE
    sum(rowSums(a) > 0)
  }, 1L))
  expect_equal(attr(x, 'threshold'), 0.35)
  expect_equal(attr(x, 'threshold_goe'), 0.35)
  expect_identical(attr(x, 'alpha'), 0.01)
  expect_identical(attr(x, 'unfold'), 'spline')
  expect_identical(attr(x, 'method'), 'rmt')
  expect_equal(attr(x, 'spacings_threshold'), 0.35)
  expect_identical(length(attr(x, 'spacings')), 115L)
  expect_identical(get_mieco(x, 'plots'), c('curve', 'histogram'))
  expect_identical(mieco_title(x), 'RMT Threshold')
  out <- utils::capture.output(print(x))
  expect_true(any(grepl('Cutoff |r| >= 0.35: 120 features', out, fixed = TRUE)))

  # A title from a feature_assoc() result; alpha moves the cutoff.
  set.seed(1)
  basis <- matrix(rnorm(60 * 60), 60, 60)
  for (g in 0:3) basis[, g * 8 + 1:8] <- basis[, g * 8 + 1:8] + 1.5 * rnorm(60)
  cnt <- matrix(rpois(3600, exp(basis + 3)), 60, 60, dimnames = list(NULL, paste0('T', 1:60)))
  r   <- assoc_pearson(cnt, norm = 'log', pseudocount = 0.5)
  xr  <- assoc_rmt(r, cpus = 1)
  expect_equal(attr(xr, 'threshold'), 0.33)
  expect_identical(mieco_title(xr), 'RMT Threshold of Pearson Correlation')
  expect_identical(nrow(xr), 70L)
  expect_true(any(grepl('chosen by random matrix theory', methods_text(xr))))

  # cpus 1 and 2.
  expect_identical(assoc_rmt(block, cpus = 2), assoc_rmt(block, cpus = 1))


  #----------------------------------------------------------------
  # assoc_network(threshold = 'rmt').
  #----------------------------------------------------------------
  net <- assoc_network(block, threshold = 'rmt', cpus = 1)
  scan <- attr(net, 'rmt')
  expect_true(is_mieco(scan, 'assoc_rmt'))
  expect_identical(attr(net, 'threshold'), attr(scan, 'threshold'))
  net2 <- assoc_network(block, threshold = attr(scan, 'threshold'), cpus = 1)
  expect_identical(net$edges, net2$edges)
  expect_identical(net$nodes, net2$nodes)
  expect_identical(net$global, net2$global)
  expect_true(all(abs(net$edges$association) >= attr(net, 'threshold')))
  expect_error(assoc_network(block, threshold = 'x'), '`threshold` must be "auto", "rmt" or')
  expect_error(assoc_network(noise[1:12, 1:12], threshold = 'rmt'),
               '`threshold = "rmt"` found no cutoff')


  #----------------------------------------------------------------
  # No cutoff: a warning, the spacings of the best one kept.
  #----------------------------------------------------------------
  expect_warning(z <- assoc_rmt(goe, thresholds = c(0, 0.01), cpus = 1),
                 'At no cutoff did the eigenvalue spacings depart from the GOE')
  expect_true(is.na(attr(z, 'threshold')) && is.na(attr(z, 'threshold_goe')))
  expect_warning(z <- assoc_rmt(block, thresholds = c(0.25, 0.3), alpha = 0.5, cpus = 1),
                 'At no cutoff from 0.3, where the eigenvalue spacings depart')
  expect_identical(length(attr(z, 'spacings')), 115L)
  expect_warning(z <- assoc_rmt(noise, thresholds = 1, cpus = 1), 'No cutoff left 11 or more features')
  expect_identical(z$n_nodes, 0L)
  expect_true(is.na(z$p_poisson) && is.na(attr(z, 'spacings_threshold')))
  expect_identical(attr(z, 'spacings'), numeric(0))
  expect_true(any(grepl('No cutoff at which the spacings follow', utils::capture.output(print(z)))))
  expect_error(assoc_network(block, threshold = 'rmt', cpus = 1, alpha = NULL, sign = 'x'), '`sign` must be one of')

  # Missing values count as 0; ties in the eigenvalues.
  nm  <- block
  nm[1, 2] <- nm[2, 1] <- NA
  nb  <- block
  nb[1, 2] <- nb[2, 1] <- 0
  expect_identical(no_mieco(assoc_rmt(nm, cpus = 1)), no_mieco(assoc_rmt(nb, cpus = 1)))
  tie <- kronecker(diag(20), matrix(c(1, 0.9, 0.9, 1), 2))
  dimnames(tie) <- list(paste0('F', 1:40), paste0('F', 1:40))
  expect_warning(xt <- assoc_rmt(tie, thresholds = 0.5, cpus = 1), 'did they follow the Poisson')
  expect_true(xt$p_poisson < 1e-6 && xt$p_goe < 1e-6)   # every eigenvalue 0.1 or 1.9
  expect_error(assoc_network(tie, threshold = 'rmt', cpus = 1),
               'found no cutoff. At no cutoff from 0.3, where the eigenvalue spacings depart')

  # A star of 11 features: 11 eigenvalues, 2 of them outliers, too few
  # left to test.
  star <- diag(11)
  star[1, -1] <- star[-1, 1] <- 0.5
  dimnames(star) <- list(paste0('F', 1:11), paste0('F', 1:11))
  expect_warning(xs <- assoc_rmt(star, thresholds = 0.4, cpus = 1), 'No cutoff left 11 or more features')
  expect_identical(xs$n_nodes, 11L)
  expect_true(is.na(xs$p_poisson) && is.na(xs$n_outliers))
  expect_null(rmt_spacings(c(1, rep(0, 9), 1), 'spline'))

  # Rows taken with `[` lose the attributes the header needs.
  expect_true(any(grepl('RMT Threshold', utils::capture.output(print(x[1:2, ])))))


  #----------------------------------------------------------------
  # Plots.
  #----------------------------------------------------------------
  grDevices::pdf(NULL)
  expect_identical(plot(x), x)
  expect_identical(plot_curve(x, main = 'M'), x)
  expect_identical(plot_histogram(x), x)
  expect_identical(plot_histogram(xr), xr)
  expect_identical(plot(xt, type = 'histogram'), xt)
  expect_identical(plot(xt), xt)
  bd4 <- matrix(0, 420, 420)
  for (b in 0:104) {
    i <- b * 4 + 1:4
    a <- matrix(rnorm(16), 4)
    bd4[i, i] <- a + t(a)
  }
  x4 <- suppressWarnings(assoc_rmt(as_assoc(bd4), thresholds = 0, cpus = 1))
  expect_true(length(attr(x4, 'spacings')) >= 400)
  expect_identical(plot_histogram(x4), x4)
  expect_error(plot(z), 'There is nothing to plot')
  expect_error(plot_histogram(z), 'There is nothing to plot')
  expect_error(plot(x, type = 'x'), '`type` must be')
  grDevices::dev.off()


  #----------------------------------------------------------------
  # Arguments.
  #----------------------------------------------------------------
  expect_error(assoc_rmt(block, thresholds = 'a'), '`thresholds` must be numbers from 0 to 1')
  expect_error(assoc_rmt(block, thresholds = c(0.2, 1.2)), '`thresholds` must be numbers from 0 to 1')
  expect_error(assoc_rmt(block, thresholds = numeric(0)), '`thresholds` must be numbers')
  expect_error(assoc_rmt(block, unfold = 'x'), '`unfold` must be one of')
  expect_error(assoc_rmt(block, alpha = 1), '`alpha` must be a single number above 0 and below 1')
  expect_error(assoc_rmt(block, alpha = NA), '`alpha` must be')
  expect_error(assoc_rmt(block[1:10, 1:10]), '`x` must have at least 11 features')
  expect_error(assoc_rmt(block * 2), '`x` must be')
  expect_error(assoc_rmt(vlr(cnt)), 'a dissimilarity')
  expect_error(assoc_rmt(block, cpus = 0), 'cpus')
  expect_identical(assoc_rmt(block, thresholds = c(0.5, 0.3, 0.3))$threshold, c(0.3, 0.5))


# ---- validation ----

  # cpus 1, 2 and 4, on a larger matrix, both unfoldings.
  set.seed(11)
  big <- abs(cor(matrix(rnorm(80 * 300), 80)))
  for (g in 0:9) big[g * 12 + 1:12, g * 12 + 1:12] <- 0.7 + 0.2 * big[g * 12 + 1:12, g * 12 + 1:12]
  diag(big) <- 1
  big[lower.tri(big)] <- t(big)[lower.tri(big)]
  for (unf in c('spline', 'gaussian')) {
    b1 <- suppressWarnings(assoc_rmt(big, unfold = unf, cpus = 1))
    expect_identical(suppressWarnings(assoc_rmt(big, unfold = unf, cpus = 2)), b1)
    expect_identical(suppressWarnings(assoc_rmt(big, unfold = unf, cpus = 4)), b1)
  }

  # How often each limit is rejected at alpha = 0.01, on matrices of
  # either kind and of several sizes: near 1% when true, near 100% when
  # false (but for the smallest, where the tests have little power).
  set.seed(12)
  for (k in c(60, 200, 600)) {
    rej <- replicate(20, {
      g  <- matrix(rnorm(k * k), k)
      bd <- matrix(0, k, k)
      for (b in 0:(k / 4 - 1)) {
        i <- b * 4 + 1:4
        a <- matrix(rnorm(16), 4)
        bd[i, i] <- a + t(a)
      }
      xg <- suppressWarnings(assoc_rmt(as_assoc((g + t(g)) / 2), 0, cpus = 2))
      xp <- suppressWarnings(assoc_rmt(as_assoc(bd), 0, cpus = 2))
      c(xg$p_goe < 0.01, xg$p_poisson < 0.01, xp$p_poisson < 0.01, xp$p_goe < 0.01)
    })
    rate <- rowMeans(rej)
    expect_true(rate[[1]] <= 0.15 && rate[[3]] <= 0.15, info = paste('false rejections', k))
    expect_true(rate[[2]] >= if (k > 100) 1 else 0.6, info = paste('GOE: Poisson rejected', k))
    expect_true(rate[[4]] >= if (k > 100) 1 else 0.6, info = paste('Poisson: GOE rejected', k))
  }

#})

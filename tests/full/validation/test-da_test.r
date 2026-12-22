# (Validation tier. The build tier's tests/full/build/test-da_test.r has the rest.)

#test_that("da_test", {

  # da_test(), list_da_tests(), match_da_test(); da_wilcoxon(), da_ttest()
  # and da_lm() against base R's wilcox.test(), t.test() and lm(), feature
  # by feature, on the same normalized values; the OLS kernel against lm()
  # and the sandwich formulas; threading, input types, edge cases and
  # argument checks.

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.vector(a); b <- as.vector(b)
    if (!identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }

  set.seed(1)
  n <- 24L; D <- 30L
  x <- matrix(rpois(n * D, 6), n, D, dimnames = list(paste0('S', 1:n), paste0('F', 1:D)))
  x[sample(length(x), 120)] <- 0L
  x[, 1:4] <- x[, 1:4] + rep(c(0L, 8L), each = 12)
  meta <- data.frame(
    row.names = rownames(x),
    grp  = rep(c('a', 'b'), each = 12),
    g3   = rep(c('lo', 'mid', 'hi'), 8),
    age  = round(rnorm(n, 40, 10)),
    sex  = rep(c('f', 'm', 'm', 'f'), 6),
    stringsAsFactors = FALSE )
  pc <- 0.5

  # The values each test sees: a normalized table, NA where missing (rclr).
  nx <- function (x, norm, pc = 0.5) {
    y <- switch(norm, none = x + 0, normalize(x, norm, pseudocount = if (norm %in% c('clr', 'log')) pc))
    if (norm == 'rclr') y[x == 0] <- NA
    y
  }


  # -----------------------------------------------------------------------
  # da_wilcoxon() = wilcox.test()
  # -----------------------------------------------------------------------

  # With both sides under 50, the reference p-value is exact (given the
  # ties, if any): the distribution of the doubled rank sum of every
  # n1-subset, counted by adding one rank at a time; twice the smaller
  # tail. wilcox.test() gives the same from R 4.6.0 on (before, the normal
  # approximation with ties), but its pwilcox() could re-use cached counts
  # wrongly when m or n got smaller (PR#19375: R 4.6.0 to 4.6.2, and
  # R-devel before r91004), so its result depended on earlier calls.
  # wilcox.test(exact = FALSE) still gives W and the normal approximation,
  # and leaves that cache alone.
  exact_ties_p <- function (u, v) {
    a  <- as.integer(round(2 * rank(c(u, v))))
    n1 <- length(u)
    S  <- sum(a)
    cnt <- matrix(0, n1 + 1L, S + 1L)
    cnt[1, 1] <- 1
    for (ai in a) for (k in n1:1)
      cnt[k + 1, (ai + 1):(S + 1)] <- cnt[k + 1, (ai + 1):(S + 1)] + cnt[k, 1:(S + 1 - ai)]
    d <- cnt[n1 + 1, ]; s <- 0:S; obs <- sum(a[seq_len(n1)])
    min(1, 2 * min(sum(d[s <= obs]), sum(d[s >= obs])) / sum(d))
  }
  ref_w <- function (y, a, b) t(vapply(seq_len(ncol(y)), function (f) {
    u <- y[a, f]; v <- y[b, f]; u <- u[!is.na(u)]; v <- v[!is.na(v)]
    if (!length(u) || !length(v)) return (c(NaN, NaN, NaN))
    w <- suppressWarnings(stats::wilcox.test(u, v, exact = FALSE))
    p <- if (length(u) < 50 && length(v) < 50) exact_ties_p(u, v) else w$p.value
    c(w$statistic, p, stats::median(u) - stats::median(v))
  }, numeric(3)))

  for (norm in c('clr', 'percent', 'rclr', 'log', 'none')) {
    r <- da_wilcoxon(x, 'grp', meta, norm = norm, pseudocount = pc, cpus = 1L)
    e <- ref_w(nx(x, norm), meta$grp == 'a', meta$grp == 'b')
    expect_identical(r$w, e[, 1], info = norm)
    expect_true(maxrel(r$p_value, e[, 2]) < 1e-12, info = norm)
    expect_true(maxrel(r$median_diff, e[, 3]) < 1e-12, info = norm)
    if (norm != 'rclr') expect_true(maxrel(r$auc, e[, 1] / (12 * 12)) < 1e-15, info = norm)
    expect_true(maxrel(r$p_adjusted, stats::p.adjust(e[, 2], 'BH')) < 1e-12, info = norm)
  }

  # The exact branch (5 vs 6, no ties), the normal one (60 vs 60), and ties.
  set.seed(2)
  for (sz in list(c(5, 6), c(60, 60), c(3, 49), c(49, 50))) {
    xx <- matrix(rexp(sum(sz) * 6) * 100, sum(sz), 6)
    g  <- rep(c('a', 'b'), sz)
    r  <- da_wilcoxon(xx, g, norm = 'none', cpus = 1L)
    e  <- ref_w(xx, g == 'a', g == 'b')
    expect_identical(r$w, e[, 1], info = paste(sz, collapse = ' '))
    expect_true(maxrel(r$p_value, e[, 2]) < 1e-12, info = paste(sz, collapse = ' '))
  }
  for (sz in list(c(10, 12), c(49, 49), c(49, 50), c(3, 40), c(1, 6))) {
    xx <- matrix(sample(0:3, sum(sz) * 5, TRUE), sum(sz), 5)
    g  <- rep(c('a', 'b'), sz)
    r  <- da_wilcoxon(xx, g, norm = 'none', cpus = 1L)
    e  <- ref_w(xx, g == 'a', g == 'b')
    expect_identical(r$w, e[, 1], info = paste(sz, collapse = ' '))
    expect_true(maxrel(r$p_value, e[, 2]) < 1e-12, info = paste(sz, collapse = ' '))
  }

  # The tie distribution itself, against every subset.
  set.seed(5)
  for (it in 1:20) {
    sz <- sample(2:7, 2, TRUE)
    xx <- matrix(sample(0:2, sum(sz), TRUE) + 0, ncol = 1)
    xx[1] <- 3                                     # not all tied
    g  <- rep(c('a', 'b'), sz)
    rk <- rank(xx)
    Ws <- utils::combn(sum(sz), sz[[1]], function (i) sum(rk[i]))
    ob <- sum(rk[g == 'a'])
    e  <- min(1, 2 * min(mean(Ws <= ob + 1e-9), mean(Ws >= ob - 1e-9)))
    expect_true(abs(da_wilcoxon(xx, g, norm = 'none')$p_value - e) < 1e-12, info = it)
  }


  # -----------------------------------------------------------------------
  # da_ttest() = t.test()
  # -----------------------------------------------------------------------

  ref_t <- function (y, a, b, ...) t(vapply(seq_len(ncol(y)), function (f) {
    u <- y[a, f]; v <- y[b, f]; u <- u[!is.na(u)]; v <- v[!is.na(v)]
    tt <- stats::t.test(u, v, ...)
    c(tt$statistic, tt$parameter, tt$p.value, tt$conf.int, tt$estimate[[1]] - tt$estimate[[2]],
      mean(c(u, v)), sqrt(((length(u) - 1) * stats::var(u) + (length(v) - 1) * stats::var(v)) /
                            (length(u) + length(v) - 2)))
  }, numeric(8)))

  cols <- c('t', 'dof', 'p_value', 'ci_lower', 'ci_upper', 'diff', 'mean', 'pooled_sd')
  for (norm in c('clr', 'percent', 'rclr', 'log')) {
    for (ve in c(FALSE, TRUE)) {
      r <- da_ttest(x, 'grp', meta, norm = norm, pseudocount = pc, var_equal = ve,
                    conf_level = 0.9, cpus = 1L)
      e <- ref_t(nx(x, norm), meta$grp == 'a', meta$grp == 'b', var.equal = ve, conf.level = 0.9)
      for (k in seq_along(cols))
        expect_true(maxrel(r[[cols[[k]]]], e[, k], floor = 1e-8) < 1e-12, info = paste(norm, ve, cols[[k]]))
    }
  }

  # Contrasts: reversed, one group against the rest, two of three groups.
  y <- nx(x, 'clr')


  # -----------------------------------------------------------------------
  # da_lm() = summary(lm()), confint(lm())
  # -----------------------------------------------------------------------

  ref_lm <- function (y, fml, data) do.call(rbind, lapply(seq_len(ncol(y)), function (f) {
    data$y <- y[, f]
    m  <- stats::lm(stats::update(fml, y ~ .), data)
    cf <- stats::coef(m)
    s  <- matrix(NaN, length(cf), 4, dimnames = list(names(cf), NULL))
    sc <- summary(m)$coefficients
    s[rownames(sc), ] <- sc
    ci <- matrix(NaN, length(cf), 2)
    ci[!is.na(cf), ] <- stats::confint(m)[!is.na(cf), ]
    cbind(cf, s[, 2:4, drop = FALSE], ci, sigma = summary(m)$sigma, df = m$df.residual)
  }))

  m2 <- meta
  m2$grp <- factor(m2$grp); m2$g3 <- factor(m2$g3, levels = c('hi', 'lo', 'mid')); m2$sex <- factor(m2$sex)
  for (fml in list(~ grp, ~ grp + age + g3, ~ g3 * age, ~ 0 + g3 + sex, ~ age)) {
    for (norm in c('clr', 'percent', 'log')) {
      r <- da_lm(x, fml, meta, norm = norm, pseudocount = pc, conf_level = 0.9, cpus = 1L)
      e <- ref_lm(nx(x, norm), fml, m2)
      e[, 5:6] <- do.call(rbind, lapply(seq_len(D), function (f) {   # conf_level 0.9
        m2$y <- nx(x, norm)[, f]; stats::confint(stats::lm(stats::update(fml, y ~ .), m2), level = 0.9) }))
      info <- paste(format(fml), norm)
      expect_identical(r$covariate, rep(colnames(attr(r, 'design')), D), info = info)
      expect_identical(unname(r$covariate), rep(rownames(e)[seq_len(ncol(attr(r, 'design')))], D), info = info)
      k <- c('estimate', 'se', 't', 'p_value', 'ci_lower', 'ci_upper')
      for (j in seq_along(k))
        expect_true(maxrel(r[[k[[j]]]], e[, j], floor = 1e-8) < 1e-10, info = paste(info, k[[j]]))
      P <- ncol(attr(r, 'design'))
      expect_true(maxrel(attr(r, 'resid_sd'), e[seq(1, nrow(e), P), 'sigma']) < 1e-10, info = info)
      expect_identical(unname(attr(r, 'dof')), unname(e[seq(1, nrow(e), P), 'df']) + 0, info = info)
      expect_true(maxrel(attr(r, 'mean'), colMeans(nx(x, norm))) < 1e-13, info = info)
    }
  }


  # -----------------------------------------------------------------------
  # The OLS kernel: classical, HC0 and HC3 standard errors, missing values
  # and aliased columns.
  # -----------------------------------------------------------------------

  set.seed(3)
  X <- cbind(1, rnorm(30), rep(0:1, 15), rnorm(30))
  Y <- matrix(rnorm(30 * 5), 30, 5)
  Y[c(2, 9), 2] <- NaN
  Y[X[, 3] == 1, 3] <- NaN            # column 3 aliased for this response
  for (st in 0:2) {
    k <- .Call(C_feature_lm, X, Y, 1e-7, st)
    for (j in 1:5) {
      ok <- !is.na(Y[, j])
      Xo <- X[ok, , drop = FALSE]
      m  <- stats::lm(Y[ok, j] ~ Xo - 1)
      cf <- unname(stats::coef(m)); cf[is.na(cf)] <- NaN
      expect_true(maxrel(k$coef[j, ], cf) < 1e-11, info = paste(st, j))
      expect_identical(k$rank[[j]], m$rank, info = paste(st, j))
      expect_true(maxrel(k$rss[[j]], sum(stats::resid(m)^2)) < 1e-11, info = paste(st, j))
      keep <- !is.na(stats::coef(m))
      if (st == 0) {
        se <- rep(NaN, 4); se[keep] <- summary(m)$coefficients[, 2]
      }
      else {
        Xk <- Xo[, keep, drop = FALSE]
        e  <- stats::resid(m)
        h  <- stats::hatvalues(m)
        w  <- if (st == 1) e^2 else e^2 / (1 - h)^2
        B  <- solve(crossprod(Xk))
        V  <- B %*% crossprod(Xk * w, Xk) %*% B
        se <- rep(NaN, 4); se[keep] <- sqrt(diag(V))
        expect_true(maxrel(k$resid[ok, j], unname(e), floor = 1e-8) < 1e-10, info = paste(st, j))
      }
      expect_true(maxrel(k$se[j, ], se) < 1e-10, info = paste(st, j))
    }
  }


  # -----------------------------------------------------------------------
  # Invariance, threads, input types
  # -----------------------------------------------------------------------


  # Identical for any number of threads, with enough work to use them.
  set.seed(4)
  big  <- matrix(rpois(100 * 4000, 2), 100, 4000)
  bgrp <- rep(c('u', 'v'), 50)
  bm   <- data.frame(g = bgrp, z = rnorm(100))
  bf   <- ~ g + z   # one formula: the result keeps it, and its environment
  for (f in list(
      function (cpus) da_wilcoxon(big, bgrp, pseudocount = 1, cpus = cpus),
      function (cpus) da_ttest(big, bgrp, norm = 'rclr', cpus = cpus),
      function (cpus) da_lm(big, bf, bm, norm = 'rclr', cpus = cpus),
      function (cpus) da_lm(big, bf, bm, pseudocount = 1, cpus = cpus) )) {
    r1 <- f(1L)
    expect_identical(f(2L), r1)
    expect_identical(f(4L), r1)
  }

  # Dense = Matrix = slam = margin 2.
  tx <- t(x)
  fa <- ~ grp + age
  for (fn in list(
      function (m, ...) da_wilcoxon(m, meta$grp, pseudocount = pc, cpus = 1L, ...),
      function (m, ...) da_ttest(m, meta$grp, norm = 'rclr', cpus = 1L, ...),
      function (m, ...) da_lm(m, fa, meta, norm = 'log', pseudocount = pc, cpus = 1L, ...) )) {
    r <- fn(x)
    expect_identical(no_mieco(fn(tx, margin = 2L)), no_mieco(r))
    if (requireNamespace('Matrix', quietly = TRUE)) {
      expect_identical(fn(Matrix::Matrix(x, sparse = TRUE)), r)
      expect_identical(no_mieco(fn(Matrix::Matrix(tx, sparse = TRUE), margin = 2L)), no_mieco(r))
    }
    if (requireNamespace('slam', quietly = TRUE))
      expect_identical(fn(slam::as.simple_triplet_matrix(x)), r)
  }


  # -----------------------------------------------------------------------
  # Attributes, print and plot
  # -----------------------------------------------------------------------

  grDevices::pdf(NULL)
  grDevices::dev.off()


  # -----------------------------------------------------------------------
  # The registry: list_da_tests(), match_da_test(), aliases
  # -----------------------------------------------------------------------


  # Each name and alias selects its method.
  for (i in seq_len(nrow(DA_TESTS))) {
    nms <- c(DA_TESTS$name[[i]], DA_TESTS$id[[i]], stats::na.omit(strsplit(DA_TESTS$alt_ids[[i]], ' ')[[1]]))
    for (nm in nms) expect_identical(match_da_test(nm)$id, DA_TESTS$id[[i]], info = nm)
  }

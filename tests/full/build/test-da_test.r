# (Build tier. The validation tier's tests/full/validation/test-da_test.r has the rest.)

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

# How R's qr() decides that a column depends on those before it, from its
# results alone (dqrdc2 is GPL code, which nobody read to write
# src/core/linalg_qr.c). plans/core_linalg.md, "How qr()'s rule was found",
# has what this prints, and what follows from it. Base R only:
#
#   Rscript data-raw/qr_rule.r
#
# The probe: qr(X, tol)$rank steps from k to k - 1 at one value of `tol`,
# which bisection finds to the last bit. It is (the column's norm as qr() has
# it when its turn comes) / (its original norm), and so shows how that norm
# was computed.

norm2 <- function (v) { s <- 0; for (a in v) s <- s + a * a; sqrt(s) }

# y after the Householder reflection of x (LINPACK Users' Guide, chapter 9).
reflect <- function (x, y) {
  r <- norm2(x)
  if (x[[1]] < 0) r <- -r
  u <- x * (1 / r)
  u[[1]] <- 1 + u[[1]]
  d <- 0
  for (i in seq_along(u)) d <- d + u[[i]] * y[[i]]
  y - d / u[[1]] * u
}

critical <- function (X, k) {
  lo <- 0; hi <- 1
  repeat {
    m <- lo + (hi - lo) / 2
    if (m <= lo || m >= hi) return (lo)
    if (qr(X, tol = m)$rank >= k) lo <- m else hi <- m
  }
}


# 1. Two columns, the second nearly the first. `t`: the share of its squared
# norm that one reflection leaves. The step's place against the norm computed
# anew from what is left, and against dqrdc's downdate, norm * sqrt(t).
set.seed(2)
cat('t, critical tol / (norm anew) - 1, critical tol / (downdated) - 1\n')
for (e in seq(0, -8, by = -0.5)) {
  x <- rnorm(8)
  y <- x + 10^e * rnorm(8)
  z <- reflect(x, y)
  n <- norm2(y)
  t <- max(0, 1 - (abs(z[[1]]) / n)^2)
  k <- critical(cbind(x, y), 2) * n
  cat(sprintf('%.2e  %9.1e  %9.1e\n', t, k / norm2(z[-1]) - 1, k / (n * sqrt(t)) - 1))
}

# 2. The t at which the one gives way to the other.
lo <- 0; hi <- 1
for (i in 1:20000) {
  x <- rnorm(6)
  y <- x + 10^runif(1, -3.3, -2.7) * rnorm(6)
  z <- reflect(x, y)
  n <- norm2(y)
  t <- 1 - (abs(z[[1]]) / n)^2
  a <- norm2(z[-1]); d <- n * sqrt(t)
  if (t <= lo || t >= hi || abs(d / a - 1) < 1e-13) next
  kept <- qr(cbind(x, y), tol = (a + d) / 2 / n)$rank == 2
  if (kept == (d > a)) hi <- t else lo <- t
}
cat('\ndowndated above, anew below: t between', format(c(lo, hi), digits = 6), '\n')

# 3. Two reflections, each leaving more than that share, both together less:
# still downdated, so each step is judged by itself.
cat('\nt1, t2, critical tol / (downdated twice) - 1, / (norm anew) - 1\n')
for (a in c(1e-2, 3e-2)) for (b in c(1e-2, 5e-2)) {
  x <- rnorm(9); w <- rnorm(9)
  y <- x + a * (w + b * rnorm(9))
  w1 <- reflect(x, w); y1 <- reflect(x, y); n <- norm2(y)
  t1 <- 1 - (abs(y1[[1]]) / n)^2; n1 <- n * sqrt(t1)
  y2 <- reflect(w1[-1], y1[-1])
  t2 <- 1 - (abs(y2[[1]]) / n1)^2
  k <- critical(cbind(x, w, y), 3) * n
  cat(sprintf('%.1e  %.1e  %9.1e  %9.1e\n', t1, t2, k / (n1 * sqrt(t2)) - 1, k / norm2(y2[-1]) - 1))
}

# 4. Zero columns, the order of moved columns, and qraux past the last row.
show <- function (label, X, ...) {
  q <- qr(X, ...)
  cat(sprintf('\n%s: rank %d, pivot %s, qraux %s', label, q$rank, paste(q$pivot, collapse = ' '),
              paste(format(q$qraux, digits = 4), collapse = ' ')))
}
show('zeros, tol 1e-7', cbind(0, 1:4, 0, c(1, 0, 2, 0)))
show('zeros, tol 0',    cbind(0, 1:4, 0, c(1, 0, 2, 0)), tol = 0)
show('5 columns, 3 rows', cbind(1:3, 2:4, 3:5, c(1, 7, 2), c(5, 1, 1)))
cat('\n')

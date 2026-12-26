# (Validation tier.)

# A random intercept's fit is the lowest of its criterion's minima, or none
# (src/core/feature_lmm.c, src/core/maaslin3.c; plans/maaslin3.md, "The
# random-effects fit"): against the criteria computed here in R, over random
# designs that are small enough to have several minima, or no estimate.
set.seed(20261226)

#--------------------------------------------------------
# Linear, by REML. In the contrasts free of the fixed
# effects, with l the eigenvalues of their covariance's
# random part and z y's coordinates, the criterion is
# sum log(1 + l t^2) + m log sum z^2 / (1 + l t^2).
#--------------------------------------------------------
grid  <- c(0, exp(seq(log(0.01), log(1e4), length.out = 800)))
kinds <- c(flat = 0L, infinite = 0L, zero = 0L, inside = 0L)
wrong <- character(0)
for (rep in 1:4000) {
  n <- sample(c(6L, 8L, 12L, 16L, 24L, 40L), 1L)
  J <- sample(2:max(3L, n %/% 2L), 1L)
  g <- if (rep %% 2L) (seq_len(n) - 1L) %% J else sample.int(J, n, TRUE)
  X <- cbind(1, if (rep %% 3L) ((seq_len(n) - 1L) %/% J) %% 2L else g %% 2L, seq_len(n) %% 3L == 1L, seq_len(n) %% 3L == 2L, rnorm(n))[, sort(c(1L, sample(2:5, sample(1:4, 1L)))), drop = FALSE]
  y <- rnorm(J)[g %% J + 1L] * sample(c(0, 0.5, 2), 1L) + rnorm(n)
  o <- runif(n) < sample(c(0.3, 0.6, 1), 1L)
  if (sum(o) < 3L) next
  y <- y[o]; X <- X[o, , drop = FALSE]; g <- match(g[o], sort(unique(g[o]))); n <- sum(o); J <- max(g); p <- ncol(X)
  if (J < 2L || J >= n || n <= p || qr(X)$rank < p) next
  K   <- qr.Q(qr(X), complete = TRUE)[, (p + 1L):n, drop = FALSE]
  Z   <- outer(g, seq_len(J), '==') + 0
  e   <- eigen(crossprod(crossprod(Z, K)), symmetric = TRUE)
  l   <- pmax(e$values, 0); l[l < 1e-10] <- 0
  z2  <- drop(crossprod(e$vectors, crossprod(K, y)))^2
  dev <- function (t) sum(log1p(l * t^2)) + (n - p) * log(sum(z2 / (1 + l * t^2)))
  d   <- vapply(grid, dev, 0)
  kind <- if (diff(range(l)) < 1e-9) 'flat' else if (which.min(d) == length(grid)) 'infinite' else if (which.min(d) == 1L) 'zero' else 'inside'
  kinds[[kind]] <- kinds[[kind]] + 1L
  t  <- .Call(C_feature_lmm, X + 0, matrix(y), g, NULL)$theta
  ok <- if (kind %in% c('flat', 'infinite')) is.nan(t) else !is.nan(t) && dev(t) <= min(d) + 1e-10
  if (!ok) wrong <- c(wrong, sprintf('%d (n %d, J %d, p %d): %s, theta %g', rep, n, J, p, kind, t))
}
expect_identical(wrong, character(0))
expect_true(all(kinds > 40L), info = paste(names(kinds), kinds, collapse = ', '))


#--------------------------------------------------------
# Logistic, by the Laplace approximation, with maaslin3's
# augmentation `a`: glmer()'s criterion.
#--------------------------------------------------------
laplace <- function (par, y, X, id, a) {
  th <- abs(par[[1L]]); eta <- drop(X %*% par[-1L]); W <- 1 + 2 * a; out <- 0
  for (j in unique(id)) {
    s <- id == j
    f <- function (u) u - th * sum(y[s] + a - W * plogis(eta[s] + th * u))
    r <- th * sum(s) * (1 + a) + 1
    u <- if (th == 0) 0 else uniroot(f, c(-r, r), tol = 1e-13)$root
    m <- eta[s] + th * u
    out <- out - 2 * sum(plogis(ifelse(y[s] == 1, m, -m), log.p = TRUE)) + u^2 + log1p(th^2 * W * sum(plogis(m) * plogis(-m)))
  }
  out
}
n    <- 24L
D    <- 5L
more <- 0; fits <- 0L; inside <- 0L
for (rep in 1:24) {
  J <- c(3L, 6L, 8L, 12L)[[rep %% 4L + 1L]]
  g <- (seq_len(n) - 1L) %% J + 1L
  X <- cbind(1, (seq_len(n) + seq_len(n) %/% (J + 1L)) %% 2L, if (rep %% 2L) rnorm(n))
  y <- matrix(rbinom(n * D, 1L, plogis(outer(sample(0:3, 1L) * rnorm(J)[g], seq(-1.5, 1.5, length.out = D), '+'))), n)
  a <- (ncol(X) - 1) / (2 * n)
  r <- .Call(C_maaslin3_fit, y + 0, 1L, 0L, 0L, X + 0, 1L, g, NULL, a, 1L)
  expect_true(all(r$status %in% c(0L, 1L, 9L)), info = rep)
  for (j in which(r$status == 0L)) {
    mine <- laplace(c(r$theta[[j]], r$coef[j, ]), y[, j], X, g, a)
    b    <- suppressWarnings(coef(glm(y[, j] ~ X - 1, family = binomial())))
    best <- min(vapply(c(0.1, 1, 6), function (t) optim(c(t, b), laplace, y = y[, j], X = X, id = g, a = a, method = 'BFGS', control = list(reltol = 1e-10))$value, 0))
    more <- max(more, mine - best); fits <- fits + 1L; inside <- inside + (r$theta[[j]] > 0.01)
  }
}
expect_true(more < 1e-6, info = more)
expect_true(fits > 50L && inside > 10L && inside < fits, info = paste(fits, inside))

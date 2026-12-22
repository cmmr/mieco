# Fixtures for alpha_clme(): the outputs of CLME 2.0-13 (GPL-3, output-only:
# this script calls its exported functions; its source is not read). The data
# are simulated here, so nothing of CLME's is stored but its results.
#
#   R_LIBS=<scratch library with CLME> Rscript data-raw/expected/alpha_clme.r
#
# Run from the repository root; about 20 minutes. Writes
# tests/full/expected/alpha_clme.rds: list(cases, boot, monte_carlo).
#
# CLME's iteration stops when the mean of |change| / (old value, signed) is
# below em.eps, which a negative coefficient can meet after one step.
# alpha_clme() does not reproduce that: it computes where the iteration
# ends. em.eps = -1e10 makes CLME run all em.iter steps, to that point
# (but for m_singular, whose variance goes to 0 as 1 / steps).

suppressPackageStartupMessages(library(CLME))
stopifnot(packageVersion('CLME') == '2.0.13')
quiet <- suppressWarnings   # lme4's findbars() notice

sim <- function (seed, K, n, J = NULL, eff, sd_group = 1, ratio = 1, shift = 0) {
  set.seed(seed)
  s <- if (is.null(J)) rep(1L, n) else sort(sample(J, n, replace = TRUE))
  g <- sample(c(seq_len(K), seq_len(K), sample(K, n - 2 * K, replace = TRUE)))
  d <- data.frame(
    g = factor(paste0('G', g), levels = paste0('G', seq_len(K)), ordered = TRUE),
    x = round(runif(n, 1, 5), 2),
    f = sample(c('a', 'b', 'c'), n, replace = TRUE),
    s = factor(sprintf('S%02d', s)) )
  sd <- seq(1, ratio, length.out = K)[g]
  d$y <- round(shift + eff[g] + 0.3 * d$x + 0.4 * (d$f == 'b') +
               (if (is.null(J)) 0 else sd_group * rnorm(J)[s]) + sd * rnorm(n), 4)
  d
}

con <- function (order, decreasing, node = 1) list(order = order, decreasing = decreasing, node = node)
fixed <- function (rhs) as.formula(paste('y ~', rhs))

# id: data, right-hand side, CLME's constraints, alpha_clme()'s patterns and
# nodes, CLME's tsf, and whether each level has its own variance.
spec <- list(
  inc         = list(sim(1, 4, 40, eff = c(0, .6, .2, 1)), 'g + x + f', con('simple', FALSE), 'increasing'),
  satisfied   = list(sim(2, 4, 60, eff = c(0, 1, 2, 3)), 'g + x', con('simple', FALSE), 'increasing'),
  dec         = list(sim(3, 5, 45, eff = c(1, .9, 1.1, .4, .5)), 'g + x', con('simple', TRUE), 'decreasing'),
  pooled      = list(sim(4, 4, 80, eff = c(3, 2, 1, 0)), 'g + x', con('simple', FALSE), 'increasing'),
  both        = list(sim(5, 4, 50, eff = c(0, -.2, -.8, -.4), shift = -3), 'g + x + f', con('simple', c(FALSE, TRUE)), c('increasing', 'decreasing')),
  alone       = list(sim(6, 3, 24, eff = c(0, .5, .3)), 'g', con('simple', FALSE), 'increasing'),
  two         = list(sim(7, 2, 20, eff = c(0, .5)), 'g + x', con('simple', FALSE), 'increasing'),
  umbrella    = list(sim(8, 5, 60, eff = c(0, .8, .5, .9, .1)), 'g + x', con('umbrella', TRUE, 3), 'umbrella', 'G3'),
  peak        = list(sim(9, 5, 60, eff = c(0, .5, .3, 1, .1)), 'g + x', con('umbrella', TRUE, 2:4), 'umbrella'),
  valley      = list(sim(10, 5, 60, eff = c(1, .2, .5, 0, .8)), 'g + x', con('umbrella', FALSE, 3), 'valley', 3),
  tree        = list(sim(11, 5, 60, eff = c(.4, .8, .1, 1, .3)), 'g + x + f', con('simple.tree', FALSE, 1), 'tree'),
  tree_dec    = list(sim(12, 4, 50, eff = c(.4, .8, .9, .2)), 'g + x', con('simple.tree', TRUE, 2), 'tree_decreasing', 2),
  matrix      = list(sim(13, 6, 70, eff = c(0, .8, .5, .3, .2, .9)), 'g + x', list(A = rbind(1:2, 2:3, 4:5, 5:6), B = rbind(1:2, 2:3, 4:5, 5:6)), 'matrix'),
  w_dec       = list(sim(14, 4, 40, eff = c(1, .7, .9, 0)), 'g + x', con('simple', TRUE), 'decreasing', NULL, 'w'),
  w_umbrella  = list(sim(15, 5, 60, eff = c(0, .8, .5, .9, .1)), 'g + x', con('umbrella', TRUE, 3), 'umbrella', 3, 'w'),
  v_inc       = list(sim(16, 4, 60, eff = c(0, .6, .2, 1), ratio = 3), 'g + x', con('simple', FALSE), 'increasing', NULL, 'lrt', TRUE),
  v_tree      = list(sim(17, 4, 60, eff = c(.4, .6, .2, 1), ratio = 2), 'g + x + f', con('simple.tree', FALSE, 1), 'tree', NULL, 'w', TRUE),
  m_inc       = list(sim(21, 4, 50, 12, c(0, .6, .2, 1)), 'g + x + f + (1 | s)', con('simple', FALSE), 'increasing'),
  m_dec       = list(sim(22, 5, 60, 15, c(1, .9, 1.1, .4, .5), shift = -2), 'g + x + (1 | s)', con('simple', TRUE), 'decreasing'),
  m_both      = list(sim(23, 4, 70, 20, c(0, .1, .5, .3)), 'g + x + (1 | s)', con('simple', c(FALSE, TRUE)), c('increasing', 'decreasing')),
  m_alone     = list(sim(24, 3, 36, 9, c(0, .5, .3)), 'g + (1 | s)', con('simple', FALSE), 'increasing'),
  m_singular  = list(sim(25, 4, 60, 15, c(0, .6, .2, 1), sd_group = 0), 'g + x + (1 | s)', con('simple', FALSE), 'increasing'),
  m_peak      = list(sim(26, 5, 80, 16, c(0, .5, .3, 1, .1)), 'g + x + (1 | s)', con('umbrella', TRUE, 2:4), 'umbrella'),
  m_tree      = list(sim(27, 4, 60, 12, c(.4, .8, .1, 1)), 'g + x + (1 | s)', con('simple.tree', FALSE, 1), 'tree'),
  m_w         = list(sim(28, 4, 60, 12, c(0, .6, .2, 1)), 'g + x + (1 | s)', con('simple', FALSE), 'increasing', NULL, 'w'),
  # (No levels are pooled: where they are, alpha_clme() fits a model with
  # both by the paper's equation A5, CLME by its own projection.)
  m_v         = list(sim(29, 4, 70, 12, c(0, 1.5, 3, 4.5), ratio = 2), 'g + x + (1 | s)', con('simple', FALSE), 'increasing', NULL, 'lrt', TRUE) )

run <- function (sp, ..., data = NULL) {
  d <- if (is.null(data)) sp[[1]] else data
  v <- length(sp) >= 7 && sp[[7]]
  a <- list(fixed(sp[[2]]), data = d, constraints = sp[[3]], ...)
  if (length(sp) >= 6 && sp[[6]] == 'w') a$tsf <- w.stat
  if (v) a$gfix <- d$g
  quiet(do.call(clme, a))
}

# ONLY=m_v,...: those designs alone, put into the stored file.
only <- strsplit(Sys.getenv('ONLY'), ',')[[1]]
out  <- 'tests/full/expected/alpha_clme.rds'
old  <- if (length(only) && file.exists(out)) readRDS(out)
if (length(only)) spec <- spec[only]
cases <- as.list(old$cases); boot <- as.list(old$boot); mc <- as.list(old$monte_carlo)
for (id in names(spec)) {
  sp    <- spec[[id]]
  mixed <- grepl('|', sp[[2]], fixed = TRUE)
  own_v <- length(sp) >= 7 && sp[[7]]
  if (own_v) sp[[1]] <- sp[[1]][order(sp[[1]]$g), ]   # gfix: sorted rows
  d  <- sp[[1]]
  f  <- run(sp, em.eps = -1e10, em.iter = if (mixed) 3000 else 800)
  if (id == 'pooled') stopifnot(diff(range(f$theta[1:4])) < 1e-9)
  cases[[id]] <- list(
    data = d, rhs = sp[[2]], patterns = sp[[4]],
    nodes = if (length(sp) >= 5) sp[[5]], statistic = if (length(sp) >= 6 && sp[[6]] == 'w') 'williams' else 'lrt',
    var_equal = !own_v, mixed = mixed,
    theta = unname(f$theta), null = unname(f$theta.null), se = unname(sqrt(diag(f$cov.theta))),
    ssq = unname(f$ssq), tsq = unname(f$tsq), stat = unname(f$ts.glb), ind = unname(f$ts.ind),
    ci = unname(confint(f)) )

  # The bootstrap on given draws (the subjects', then the samples'): the
  # samples of the paper's algorithm, from the residuals, random effects
  # and variances CLME takes them from (clme_resids()), refitted to
  # convergence. (Drawn in this order from one seed, they are summary()'s
  # own samples.)
  n  <- nrow(d)
  B  <- if (mixed) 12L else 8L
  s  <- droplevels(d$s)
  Q  <- if (mixed) nlevels(s) else 0L
  set.seed(1)
  idx <- vapply(seq_len(B), function (b) c(if (Q) sample.int(Q, Q, TRUE), sample.int(n, n, TRUE)), integer(Q + n))
  cr <- quiet(if (own_v) clme_resids(fixed(sp[[2]]), d, gfix = d$g) else clme_resids(fixed(sp[[2]]), d))
  gr <- if (own_v) as.integer(d$g) else rep(1L, n)
  nu <- as.vector(unsplit(lapply(split(as.vector(cr$PA), gr), function (v) v / sd(v)), gr))
  X  <- with(quiet(model_terms_clme(fixed(sp[[2]]), d)), cbind(X1, X2))
  mu <- as.vector(X %*% f$theta.null)
  st <- vapply(seq_len(B), function (b) {
    db   <- d
    db$y <- mu + sqrt(cr$ssq[gr]) * nu[idx[Q + seq_len(n), b]]
    if (Q) db$y <- db$y + sqrt(cr$tsq) * (cr$xi / sd(cr$xi))[idx[seq_len(Q), b]][as.integer(s)]
    run(sp, em.eps = -1e10, em.iter = if (mixed) 1500 else 500, data = db)$ts.glb
  }, 0)
  boot[[id]] <- list(index = idx, stat = unname(st))
  cat(id, '')
}

# p-values with each package's own random numbers (CLME at its defaults).
for (id in intersect(c('w_dec', 'inc', 'm_alone'), names(spec))) {
  set.seed(1)
  s <- summary(run(spec[[id]]), nsim = 10000, seed = 1)
  mc[[id]] <- list(p = unname(s$p.value), p_ind = unname(s$p.value.ind))
  cat('mc', id, '')
}
cat('\n')

saveRDS(list(cases = cases, boot = boot, monte_carlo = mc), out, version = 2)

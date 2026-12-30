# `split` (R/split.r) over many levels, sizes, tests and plots. The build
# tier's tests/full/build/test-split.r and test-plot_panels.r have the
# contract.

ns <- asNamespace('mieco')
op <- options(mieco.plot_note = FALSE)


# Every alpha test, on levels of every size: each level is the call on its
# own samples, whose error is its `reason`. ====

set.seed(11)
sizes <- c(big = 40, mid = 16, few = 7, three = 3, pair = 2, lone = 1, plain = 12, two = 12)
n     <- sum(sizes)
meta  <- data.frame(
  row.names = paste0('S', seq_len(n)),
  site = factor(rep(names(sizes), sizes), names(sizes)),
  diet = sample(c('a', 'b', 'c'), n, TRUE),
  subj = sample(paste0('p', 1:6), n, TRUE),
  age  = round(runif(n, 20, 70)), stringsAsFactors = FALSE )
meta$diet[meta$site == 'plain'] <- 'a'
meta$diet[meta$site == 'two']   <- rep(c('a', 'b'), 6)
meta$arm  <- ifelse(meta$diet == 'c', 'a', meta$diet)
meta$dose <- factor(meta$diet, c('a', 'b', 'c'))
adiv <- cbind(shannon = rnorm(n, 3, 0.4), observed = rpois(n, 50) + 0, flat = 1)
rownames(adiv) <- rownames(meta)

quiet <- function (expr) suppressWarnings(suppressMessages(expr))
bare  <- function (x) {
  attr(x, '.mieco')$history <- NULL
  if (!is.null(attr(x, 'formula'))) environment(attr(x, 'formula')) <- globalenv()
  x
}

tests <- list(
  wilcoxon   = function (x, m, ...) alpha_wilcoxon(x, 'arm', m, ...),
  pairs      = function (x, m, ...) alpha_wilcoxon(x, 'diet', m, pairwise = TRUE, ...),
  rest       = function (x, m, ...) alpha_wilcoxon(x, 'diet', m, contrast = c('a', NA), ...),
  strat      = function (x, m, ...) alpha_wilcoxon(x, 'arm', m, strata = 'subj', ...),
  ttest      = function (x, m, ...) alpha_ttest(x, 'arm', m, ...),
  tpairs     = function (x, m, ...) alpha_ttest(x, 'diet', m, pairwise = TRUE, ...),
  kruskal    = function (x, m, ...) alpha_kruskal(x, 'diet', m, pairwise = TRUE, ...),
  kruskal2   = function (x, m, ...) alpha_kruskal(x, 'diet', m, pairwise = TRUE, posthoc = 'kruskal', ...),
  spearman   = function (x, m, ...) alpha_cor(x, 'age', m, ...),
  pearson    = function (x, m, ...) alpha_cor(x, 'age', m, method = 'pearson', ...),
  lm         = function (x, m, ...) alpha_lm(x, ~ diet, m, term = 'diet', pairwise = TRUE, ...),
  lm_age     = function (x, m, ...) alpha_lm(x, groups = 'age', data = m, by = 'onedf', ...),
  lm_terms   = function (x, m, ...) alpha_lm(x, ~ age + diet, m, by = 'terms', ...),
  lm_lrt     = function (x, m, ...) alpha_lm(x, ~ age + diet, m, statistic = 'lrt', ...),
  lmm        = function (x, m, ...) alpha_lm(x, ~ diet + (1 | subj), m, term = 'diet', pairwise = TRUE, ...),
  clme       = function (x, m, ...) alpha_clme(x, groups = 'dose', data = m, n_bootstraps = 60, ...) )
if (requireNamespace('mgcv', quietly = TRUE)) {
  tests$gam     <- function (x, m, ...) alpha_gam(x, ~ diet + s(age, k = 4), m, term = 'diet', pairwise = TRUE, ...)
  tests$gam_age <- function (x, m, ...) alpha_gam(x, groups = 'age', data = m, ...)
}

grDevices::pdf(NULL, 9, 7)
for (id in names(tests)) {
  f <- tests[[id]]
  # mgcv gives errors of its own for a constant or tiny input.
  use <- if (startsWith(id, 'gam')) meta$site %in% c('big', 'mid', 'plain') else rep(TRUE, n)
  x   <- if (startsWith(id, 'gam')) adiv[use, 1:2] else adiv
  m   <- meta[use, ]
  s   <- quiet(f(x, m, split = 'site', cpus = 2))
  lt  <- as.data.frame(s, part = 'levels')
  expect_identical(as.character(lt$site), names(sizes)[names(sizes) %in% m$site], info = id)
  expect_identical(lt$n_samples, as.integer(sizes[as.character(lt$site)]), info = id)
  expect_true(lt$tested[lt$site == 'big'], info = id)
  expect_identical(is.na(lt$reason), lt$tested, info = id)

  for (i in seq_len(nrow(lt))) {
    l   <- as.character(lt$site)[[i]]
    k   <- m$site == l
    own <- tryCatch(quiet(f(x[k, , drop = FALSE], droplevels(m[k, ]), cpus = 1)), mieco_error = identity)
    if (inherits(own, 'error')) expect_true(reads_well(lt$reason[[i]]), info = paste(id, l))
    else expect_identical(bare(split_level(s, l)), bare(own), info = paste(id, l))
  }

  # Each table with p-values: the families, for both scopes.
  s2  <- quiet(f(x, m, split = 'site', split_adjust = 'level', cpus = 1))
  tbs <- ns$SPLIT_FNS[[attr(s, 'method')]]$tables
  for (p in intersect(names(tbs), result_parts(s))) {
    tb  <- as.data.frame(s, part = p)
    tl  <- as.data.frame(s2, part = p)
    expect_identical(names(tb)[c(1, ncol(tb))], c('site', 'reason'), info = paste(id, p))
    expect_identical(tb$p_value, tl$p_value, info = paste(id, p))
    key <- do.call(paste, tb[intersect(tbs[[p]], names(tb))])
    for (u in unique(key)) {
      i <- key == u & !is.na(tb$p_value)
      expect_equal(tb$p_adjusted[i], p.adjust(tb$p_value[i], 'holm'), info = paste(id, p, u))
    }
    expect_true(all(is.na(tb$p_adjusted[is.na(tb$p_value)])), info = paste(id, p))
    own <- unlist(lapply(as.character(lt$site)[lt$tested], function (l) {
      o <- ns$split_table(split_level(s, l), p, 'tests')
      if (is.null(o$p_adjusted)) o$p_value else o$p_adjusted
    }))
    expect_identical(tl$p_adjusted[is.na(tl$reason)], own, info = paste(id, p))
  }

  # Every plot, on pages of several shapes, with every way to share axes.
  for (p in attr(s, '.mieco')$plots) for (metric in c('shannon', 'observed')) {
    g <- get(paste0('plot_', p))
    expect_identical(quiet(g(s, metric = metric)), s, info = paste(id, p))
    if (ns$split_plot_tier(attr(s, '.mieco')$kind, p) == 'panels')
      for (a in c('x', 'y', 'none')) expect_identical(quiet(g(s, metric = metric, shared_axes = a)), s, info = paste(id, p, a))
  }
  out <- utils::capture.output(print(s))
  expect_true(any(grepl('Split by site', out, fixed = TRUE)), info = id)
  expect_true(is.data.frame(alpha_table(s)), info = id)
}
grDevices::dev.off()


# Many levels: every one kept, 12 panels at most. ====

m30 <- data.frame(site = rep(sprintf('site %02d', 1:30), each = 8), arm = rep(c('x', 'y'), 120))
y30 <- rnorm(240)
s30 <- alpha_wilcoxon(y30, 'arm', m30, split = 'site')
expect_identical(nrow(s30), 30L)
expect_equal(s30$p_adjusted, p.adjust(s30$p_value, 'holm'))
expect_equal(s30$p_value, vapply(split(seq_len(240), m30$site), function (i)
  wilcox.test(y30[i][m30$arm[i] == 'x'], y30[i][m30$arm[i] == 'y'])$p.value, 0, USE.NAMES = FALSE))


# Null data: Holm over the levels keeps the family-wise error. ====

set.seed(5)
hits <- vapply(1:400, function (i) {
  r <- alpha_ttest(rnorm(60), rep(c('a', 'b'), 30), split = rep(1:6, each = 10), cpus = 1)
  c(all = any(r$p_adjusted <= 0.05), level = any(r$p_value <= 0.05))
}, logical(2))
expect_true(mean(hits['all', ]) < 0.085)
expect_true(mean(hits['level', ]) > 0.18)


# Ink stays inside the page and the panels' cells. ====

# Reads a bitmap's ink (readBin(), so no package is needed): a logical
# matrix, rows from the top.
ink <- function (expr, w, h, res = 72) {
  f <- tempfile(fileext = '.bmp'); on.exit(unlink(f))
  grDevices::bmp(f, w, h, 'in', res = res, type = 'cairo', antialias = 'none')
  tryCatch(force(expr), finally = grDevices::dev.off())
  raw  <- readBin(f, 'raw', file.size(f))
  int  <- function (at, k = 4L) sum(as.integer(raw[at + seq_len(k)]) * 256^(seq_len(k) - 1))
  off  <- int(10); W <- int(18); H <- int(22); bits <- int(28, 2L)
  by   <- bits / 8
  row  <- 4 * ceiling(W * by / 4)
  px   <- matrix(as.integer(raw[off + seq_len(row * H)]), row, H)
  dark <- if (bits == 8) {
    # An index into the palette, of 4 bytes a colour.
    pal <- matrix(as.integer(raw[55:off]), 4)[1:3, , drop = FALSE]
    t(matrix((colSums(pal < 250) > 0)[px[seq_len(W), ] + 1L], W, H))
  }
  else vapply(seq_len(W), function (j) colSums(px[(j - 1) * by + 1:3, , drop = FALSE] < 250) > 0, logical(H))
  dark[H:1, , drop = FALSE]
}

# The device must also write its file: on GitHub's Macs capabilities() says
# cairo is there and bmp() leaves nothing behind.
bmp_writes <- function () {
  f <- tempfile(fileext = '.bmp'); on.exit(unlink(f))
  ok <- tryCatch({
    grDevices::bmp(f, 2, 2, 'in', res = 72, type = 'cairo', antialias = 'none')
    graphics::plot.new(); grDevices::dev.off(); TRUE }, error = function (e) FALSE, warning = function (w) FALSE)
  ok && file.exists(f) && file.size(f) > 0
}
if (isTRUE(capabilities('cairo')) && .Platform$OS.type == 'unix' && bmp_writes()) {
  kw <- alpha_kruskal(adiv, 'diet', meta, pairwise = TRUE, split = 'site')
  cr <- quiet(alpha_cor(adiv, 'age', meta, split = 'site'))
  for (sz in list(c(9, 7), c(5, 5), c(12, 5), c(4, 9))) {
    for (d in list(function () plot_box(kw, p_max = 1), function () plot_scatter(cr), function () plot_forest(kw))) {
      m <- ink(quiet(d()), sz[1], sz[2])
      expect_true(any(m))
      expect_false(any(m[c(1, nrow(m)), ]) || any(m[, c(1, ncol(m))]), info = paste(sz, collapse = 'x'))
    }
  }
  # A drawing in one cell of the page leaves the rest of it blank.
  one <- split_level(kw, 'big')
  for (p in c('box', 'forest')) {
    m <- ink({
      par(mar = c(0, 0, 0, 0)); plot.new()
      ns$panel_cell(c(4.5, 0, 9, 3.5), c(9, 7), 0.8)
      ns$core_plot(one, p, if (p == 'box') list(p_max = 1) else list())
    }, 9, 7)
    r <- 3.5 * 72; c0 <- 4.5 * 72
    expect_true(any(m[(r + 1):nrow(m), (c0 + 1):ncol(m)]))
    m[(r + 1):nrow(m), (c0 + 1):ncol(m)] <- FALSE
    expect_false(any(m), info = p)
  }
}
options(op)

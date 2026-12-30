# `split` on ordinations and plot_composition(), over levels of every size,
# every method, and pages of every shape. The build tier's files of the same
# name have the contract.

ns <- asNamespace('mieco')
op <- options(mieco.plot_note = FALSE)
quiet <- function (expr) suppressWarnings(suppressMessages(expr))
bare  <- function (x) { attr(x, '.mieco') <- NULL; x }


# Levels of every size: each is the call on its own samples, or its error. ====

set.seed(21)
sizes <- c(big = 40, mid = 20, ten = 10, five = 5, three = 3, pair = 2, lone = 1, plain = 12, twins = 6)
n     <- sum(sizes)
p     <- 18
meta  <- data.frame(
  row.names = sprintf('S%03d', seq_len(n)), site = factor(rep(names(sizes), sizes), names(sizes)),
  diet = sample(c('a', 'b', 'c'), n, TRUE), ph = round(rnorm(n, 7, 0.5), 2), stringsAsFactors = FALSE )
meta$diet[meta$site == 'plain'] <- 'a'
meta$arm <- ifelse(meta$diet == 'c', 'a', meta$diet)
cnt <- matrix(rnbinom(n * p, mu = rep(exp(rnorm(p, 2)), each = n), size = 2), n, p, dimnames = list(rownames(meta), paste0('f', 1:p)))
cnt[, p] <- cnt[, p] + 1
cnt[meta$site == 'twins', ] <- rep(cnt[1, ], each = 6)
cnt[meta$site == 'five', 1:4] <- 0                  # features that a level lacks
dm   <- bray(cnt)
dmat <- as.matrix(dm)
tree <- read_tree(paste0('(', paste0('(f', seq(1, p, 2), ':0.5,f', seq(2, p, 2), ':0.3):', seq_len(p / 2) / 10, collapse = ','), ');'))

more <- list(
  capda = list(permutations = 19), cca = list(permutations = 9), nmds = list(n_starts = 1), mds = list(n_starts = 1),
  largevis = list(n_epochs = 10), umap = list(n_epochs = 10), tsne = list(max_iters = 30), pacmap = list(n_iters = 20, n_neighbors = 3),
  dpcoa = list(tree = tree), rpca_phylo = list(tree = tree), pca = list(norm = 'hellinger'), rda = list(norm = 'hellinger') )
run <- function (id, k, split = NULL, cpus = 2) {
  of  <- id %in% list_dist_ords('id')
  row <- if (of) list_dist_ords() else list_count_ords()
  des <- row$design[row$id == id]
  x   <- if (!of) cnt[k, , drop = FALSE] else stats::as.dist(dmat[k, k, drop = FALSE])
  if (id == 'lda') x <- x[, 5:7, drop = FALSE]
  m   <- droplevels(meta[k, ])
  a   <- c(list(x, id, data = m, cpus = cpus), more[[id]])
  if (des != 'none') a$groups <- if (id == 'oplsda') 'arm' else 'diet'
  if (!is.null(split)) a$split <- split
  do.call(if (of) dist_ord else count_ord, a)
}

for (id in c(list_dist_ords('id'), list_count_ords('id'))) {
  s  <- quiet(run(id, seq_len(n), 'site'))
  lt <- as.data.frame(s, part = 'levels')
  expect_identical(as.character(lt$site), names(sizes), info = id)
  expect_identical(lt$n_samples, as.integer(sizes), info = id)
  expect_identical(is.na(lt$reason), lt$tested, info = id)
  expect_true(all(lt$tested[1:2]), info = id)
  expect_false(any(lt$tested[lt$site %in% 'lone']), info = id)
  for (l in names(sizes)) {
    own <- tryCatch(quiet(run(id, meta$site == l, cpus = 1)), error = identity)
    if (inherits(own, 'error')) {
      expect_false(lt$tested[lt$site == l], info = paste(id, l))
      expect_true(reads_well(lt$reason[lt$site == l]), info = paste(id, l))
    }
    else if (ncol(own) && nrow(own) > 1) expect_identical(bare(split_level(s, l)), bare(own), info = paste(id, l))
    else expect_true(grepl('one sample|differ', lt$reason[lt$site == l]), info = paste(id, l))
  }
  expect_identical(quiet(run(id, seq_len(n), 'site', cpus = 1)), s, info = id)
  expect_identical(quiet(run(id, seq_len(n), 'site', cpus = 4)), s, info = id)

  # Its tables, one under the other; what is fitted to it; its figures.
  for (part in setdiff(result_parts(s), 'levels')) {
    tb  <- as.data.frame(s, part = part)
    got <- unlist(lapply(names(sizes)[lt$tested], function (l) nrow(as.data.frame(split_level(s, l), part = part))))
    expect_identical(as.vector(table(tb$site))[lt$tested], got, info = paste(id, part))
  }
  ef <- quiet(envfit(s, meta[c('ph', 'diet')], permutations = 19))
  expect_true(all(as.data.frame(ef, part = 'levels')$tested[1:2]), info = id)
  grDevices::pdf(NULL, 10, 8)
  for (g in c('diet', 'ph')) {
    expect_identical(quiet(plot_scatter(s, g, meta, axes = if (ncol(split_level(s, 'big')) > 1) c(2, 1) else c(1, 2))), s, info = id)
    expect_identical(quiet(plot_scatter(s, g, meta, shared_axes = 'both')), s, info = id)
  }
  expect_identical(quiet(plot_scatter(s, 'diet', meta, ellipses = 'data', hulls = TRUE, spiders = TRUE, fill = 0.1)), s, info = id)
  if (ncol(split_level(s, 'big')) > 1) expect_identical(quiet(plot_envfit(ef, add = TRUE)), ef, info = id)
  grDevices::dev.off()
}


# Ink stays inside the page, whatever its shape. ====

# Reads a bitmap's ink, as in test-split.r: a logical matrix, rows from the
# top.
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
  pc <- pcoa(dm, data = meta, split = 'site')
  rd <- quiet(rda(cnt, ~ diet + ph, meta, split = 'site'))
  ef <- quiet(envfit(pc, meta['ph'], permutations = 19))
  figures <- list(
    function () plot_scatter(pc, 'diet', meta), function () plot_scatter(pc, 'ph', meta, legend = 'bottom'),
    function () plot_scatter(rd, 'diet', meta), function () plot_envfit(ef),
    function () plot_composition(cnt, data = meta, split = 'site'),
    function () plot_composition(cnt, 'diet', meta, split = 'site', legend = 'bottom') )
  for (sz in list(c(9, 7), c(6, 6), c(12, 5), c(5, 9))) for (i in seq_along(figures)) {
    m    <- ink(quiet(figures[[i]]()), sz[1], sz[2])
    info <- paste('figure', i, 'on', paste(sz, collapse = 'x'))
    expect_true(any(m), info = info)
    expect_false(any(m[c(1, nrow(m)), ]) || any(m[, c(1, ncol(m))]), info = info)
  }
}
options(op)

# `split` (?mieco_split) on ordinations: one per level, in one result; what
# is fitted to them; and their panels. The shared machinery is in
# test-split.r and test-plot_panels.r; sweeps in the validation tier.

source('../figure_parts.r', local = TRUE)

ns <- asNamespace('mieco')
op <- options(mieco.plot_note = FALSE)

set.seed(8)
n    <- 54
p    <- 12
meta <- data.frame(
  row.names   = paste0('S', 1:n),
  `Body Site` = rep(c('oral', 'gut', 'skin'), each = 18),
  diet        = rep(c('b', 'a', 'c'), 18),
  arm         = rep(c('x', 'y'), each = 3, times = 9),
  subj        = rep(paste0('p', 1:9), 6),
  ph          = round(rnorm(n, 7), 2),
  check.names = FALSE, stringsAsFactors = FALSE )
site   <- meta$`Body Site`
counts <- matrix(rpois(n * p, 9) + 1, n, p, dimnames = list(rownames(meta), paste0('f', 1:p)))
counts[meta$diet == 'a', 1:3] <- counts[meta$diet == 'a', 1:3] * 4
counts[site == 'gut', 4:6]    <- counts[site == 'gut', 4:6] * 5
counts[cbind(1:n, 1 + (1:n) %% 5 + 7)] <- 0
dm <- bray(counts)
tree <- read_tree(paste0('(', paste0('(f', seq(1, 11, 2), ':0.5,f', seq(2, 12, 2), ':0.3):', 1:6 / 10, collapse = ','), ');'))
dsub <- function (k) stats::as.dist(as.matrix(dm)[k, k])

quiet <- function (expr) suppressWarnings(suppressMessages(expr))
# Without what tells of where it came from: its history and title.
bare <- function (x) { attr(x, '.mieco') <- NULL; x }
says <- function (x) paste(as.data.frame(methods_text(x))$text, collapse = ' ')


# Every method: each level's ordination is that of its samples. ====

dists <- list(
  capda    = function (d, m, ...) capda(d, 'diet', m, permutations = 49, seed = 3, cpus = 1, ...),
  capscale = function (d, m, ...) capscale(d, ~ diet + Condition(ph), m, cpus = 1, ...),
  dbrda    = function (d, m, ...) dbrda(d, 'diet', m, cpus = 1, ...),
  diffusion_map = function (d, m, ...) diffusion_map(d, data = m, cpus = 1, ...),
  isomap   = function (d, m, ...) isomap(d, data = m, cpus = 1, ...),
  largevis = function (d, m, ...) largevis(d, n_epochs = 20, data = m, cpus = 1, ...),
  mds      = function (d, m, ...) mds(d, n_starts = 1, max_iters = 50, data = m, cpus = 1, ...),
  nmds     = function (d, m, ...) nmds(d, n_starts = 1, max_iters = 50, data = m, cpus = 1, ...),
  pacmap   = function (d, m, ...) pacmap(d, n_neighbors = 4, n_iters = 30, data = m, cpus = 1, ...),
  pcoa     = function (d, m, ...) pcoa(d, correction = 'lingoes', data = m, cpus = 1, ...),
  phate    = function (d, m, ...) phate(d, data = m, cpus = 1, ...),
  tsne     = function (d, m, ...) tsne(d, max_iters = 50, data = m, cpus = 1, ...),
  umap     = function (d, m, ...) umap(d, n_epochs = 20, data = m, cpus = 1, ...) )
tables <- list(
  ca         = function (x, m, ...) ca(x, data = m, cpus = 1, ...),
  cca        = function (x, m, ...) cca(x, ~ diet + ph, m, permutations = 9, cpus = 1, ...),
  dca        = function (x, m, ...) dca(x, data = m, cpus = 1, ...),
  dpcoa      = function (x, m, ...) dpcoa(x, tree, data = m, cpus = 1, ...),
  lda        = function (x, m, ...) lda(x[, 1:4], 'diet', m, cpus = 1, ...),
  oplsda     = function (x, m, ...) oplsda(x, 'arm', m, cpus = 1, ...),
  pca        = function (x, m, ...) pca(x, norm = 'clr', scale = TRUE, data = m, cpus = 1, ...),
  plsda      = function (x, m, ...) plsda(x, 'diet', m, norm = 'clr', cpus = 1, ...),
  rda        = function (x, m, ...) rda(x, groups = 'diet', data = m, norm = 'hellinger', cpus = 1, ...),
  rpca       = function (x, m, ...) rpca(x, data = m, cpus = 1, ...),
  rpca_phylo = function (x, m, ...) rpca_phylo(x, tree, data = m, cpus = 1, ...),
  splsda     = function (x, m, ...) splsda(x, 'diet', m, n_features = 4, cpus = 1, ...) )
expect_identical(sort(names(dists)), sort(list_dist_ords('id')))
expect_identical(sort(names(tables)), sort(list_count_ords('id')))

res <- list()
grDevices::pdf(NULL, 9, 7)
for (id in c(names(dists), names(tables))) {
  of <- id %in% names(dists)
  f  <- if (of) dists[[id]] else tables[[id]]
  s  <- res[[id]] <- quiet(f(if (of) dm else counts, meta, split = 'Body Site'))
  kind <- attr(s, '.mieco')$kind
  expect_true('ord' %in% kind && identical(kind[length(kind)], 'split'), info = id)
  expect_identical(class(s), c('mieco', 'data.frame'), info = id)
  expect_identical(attr(s, 'method'), id, info = id)
  expect_identical(attr(s, '.mieco')$plots, 'scatter', info = id)
  expect_identical(names(s)[c(1, 2, ncol(s))], c('Body Site', 'sample', 'reason'), info = id)
  expect_identical(s$sample, rownames(meta)[order(site)], info = id)
  for (l in unique(site)) {
    k   <- site == l
    own <- quiet(f(if (of) dsub(k) else counts[k, ], meta[k, ]))
    lev <- split_level(s, l)
    expect_identical(bare(lev), bare(own), info = paste(id, l))
    a <- as.data.frame(own, part = 'axes')
    b <- as.data.frame(s, part = 'axes')
    b <- b[b$`Body Site` == l, names(a)]
    rownames(b) <- NULL
    expect_identical(b, a, info = paste(id, l))
  }
  expect_identical(result_parts(s), c(result_parts(own), 'levels'), info = id)
  for (part in result_parts(s)) expect_true(is.data.frame(as.data.frame(s, part = part)), info = paste(id, part))
  expect_identical(quiet(plot_scatter(s, 'diet', meta)), s, info = id)
  expect_true(grepl('separately in each of 3 levels of "Body Site"', says(s), fixed = TRUE), info = id)
}
grDevices::dev.off()

# Without `split`, nothing changes; `data` alone changes nothing.
expect_identical(bare(pcoa(dm)), bare(pcoa(dm, data = meta)))
expect_false(is_mieco(pcoa(dm, split = NULL), 'split'))

# The same for any `cpus` (300 samples a level start the threads).
set.seed(2)
big <- matrix(rpois(600 * 150, 5), 600)
g2  <- rep(1:2, 300)
for (f in list(function (k) pcoa(euclidean(big), split = g2, cpus = k), function (k) pca(big, norm = 'clr', pseudocount = 0.5, split = g2, cpus = k)))
  expect_identical(f(1), f(2))

# The wrappers, by name.
w <- dist_ord(dm, 'pcoa', data = meta, split = 'Body Site', correction = 'lingoes', cpus = 1)
expect_identical(bare(split_level(w, 'gut')), bare(split_level(res$pcoa, 'gut')))
w <- count_ord(counts, 'rda', 'diet', meta, split = site, norm = 'hellinger', cpus = 1)
expect_identical(names(w)[1], 'split')
expect_identical(bare(split_level(w, 'gut')), bare(split_level(res$rda, 'gut')))
w <- count_ord(counts[, 1:4], 'ca', data = meta, split = 'Body Site', cpus = 1)
expect_identical(bare(split_level(w, 'gut')), bare(ca(counts[site == 'gut', 1:4], cpus = 1)))
w <- dist_ord(dm, 'dbrda', 'diet', meta, given = 'ph', split = 'Body Site', cpus = 1)
expect_identical(bare(split_level(w, 'oral')), bare(dbrda(dsub(site == 'oral'), ~ diet + Condition(ph), meta, cpus = 1)))


# The summary of each fit, a part of plain results too. ====

expect_identical(as.data.frame(pcoa(dm), part = 'axes')$axis, paste0('PCoA', 1:3))
expect_false('fit' %in% result_parts(pcoa(dm)) || 'fit' %in% result_parts(rda(counts)))
expect_identical(names(as.data.frame(split_level(res$dbrda, 'gut'), part = 'fit')), c('r_squared', 'adj_r_squared'))
expect_identical(names(as.data.frame(split_level(res$nmds, 'gut'), part = 'fit')), 'stress')
ft <- as.data.frame(res$capda, part = 'fit')
expect_identical(names(ft), c('Body Site', 'trace_stat', 'p_value', 'p_adjusted', 'n_perm', 'reason'))
expect_equal(ft$p_adjusted, p.adjust(ft$p_value, 'holm'))
expect_identical(attr(res$capda, 'p_adjust'), 'holm')
expect_null(attr(res$pcoa, 'p_adjust'))
lv <- capda(dm, 'diet', meta, permutations = 49, seed = 3, split = 'Body Site', split_adjust = 'level', p_adjust = 'BH', cpus = 1)
expect_identical(as.data.frame(lv, part = 'fit')$p_adjusted, ft$p_value)
expect_error(capda(dm, 'diet', meta, p_adjust = 'BH'), '`p_adjust` is only used with `split`')
expect_error(capda(dm, 'diet', meta, split_adjust = 'level'), '`split_adjust` is only used with `split`')


# The input's other forms. ====

# The model as `dm ~ terms`, with `data` second or named; as text.
own <- split_level(dbrda(dm, ~ diet + ph, meta, split = 'Body Site'), 'gut')
for (s in list(dbrda(dm ~ diet + ph, meta, split = 'Body Site'),
               dbrda(dm ~ diet + ph, data = meta, split = 'Body Site'),
               dbrda(dm, '~ diet + ph', meta, split = 'Body Site')))
  expect_identical(bare(split_level(s, 'gut')), bare(own))
expect_identical(bare(split_level(cca(counts ~ diet, meta, permutations = 9, split = 'Body Site'), 'gut')),
                 bare(cca(counts[site == 'gut', ], 'diet', meta, permutations = 9)))
expect_error(dbrda(dm ~ diet, formula = ~ ph, data = meta, split = 'Body Site'), 'not both')

# Samples in columns; a plain matrix of distances; unnamed samples.
expect_identical(bare(split_level(pca(t(counts), margin = 2, norm = 'clr', scale = TRUE, data = meta, split = 'Body Site', cpus = 1), 'gut')),
                 bare(split_level(res$pca, 'gut')))
expect_equal(bare(split_level(pcoa(as.matrix(dm), correction = 'lingoes', data = meta, split = 'Body Site'), 'skin')),
             bare(split_level(res$pcoa, 'skin')))
um <- pcoa(unname(as.matrix(dm)), split = site)
expect_identical(as.data.frame(um)$sample[1:2], c('1', '2'))
expect_null(names(ns$split_info(um)$samples))

# A count table's own tree, and an object with one, of either margin.
ct <- counts; attr(ct, 'tree') <- tree
expect_identical(bare(split_level(rpca_phylo(ct, data = meta, split = 'Body Site', cpus = 1), 'gut')), bare(split_level(res$rpca_phylo, 'gut')))
expect_identical(bare(split_level(dpcoa(ct, data = meta, split = 'Body Site', cpus = 1), 'gut')), bare(split_level(res$dpcoa, 'gut')))
td <- stats::as.dist(1 - diag(p)); attr(td, 'Labels') <- colnames(counts)
d1 <- dpcoa(ct, taxa_dm = td, data = meta, split = 'Body Site', cpus = 1)
expect_identical(bare(split_level(d1, 'gut')), bare(dpcoa(counts[site == 'gut', ], taxa_dm = td, cpus = 1)))
expect_error(dpcoa(ct, tree, td, data = meta, split = 'Body Site'), 'not both')
for (flip in c(FALSE, TRUE)) {
  x <- moxi_object(if (flip) t(counts) else counts, meta, flip = flip)
  if (!flip) expect_identical(bare(split_level(ca(x, split = 'Body Site', cpus = 1), 'gut')), bare(split_level(res$ca, 'gut')))
}

# Samples with a missing value are left out, and kept track of.
m2 <- meta
m2$`Body Site`[c(1, 20)] <- NA
expect_warning(s <- pcoa(dm, data = m2, split = 'Body Site'), '2 samples with a missing value', class = 'mieco_na_dropped')
smp <- ns$split_info(s)$samples
expect_identical(names(smp), rownames(meta))
expect_identical(unname(which(is.na(smp))), c(1L, 20L))
expect_identical(as.data.frame(s, part = 'levels')$n_samples, c(17L, 17L, 18L))
expect_error(rda(counts, ~ diet, meta, split = 'diet'), 'both use the column')


# Levels that can't be ordinated. ====

m3 <- meta
m3$`Body Site`[1:17] <- 'gut'                # 'oral' keeps one sample
m3$diet[site == 'skin'] <- 'a'               # 'skin' has one group
s <- pcoa(dm, data = m3, split = 'Body Site')
lt <- as.data.frame(s, part = 'levels')
expect_identical(lt$tested, c(TRUE, FALSE, TRUE))
expect_true(grepl('It has one sample', lt$reason[2]))
expect_true(is.na(s$sample[s$`Body Site` == 'oral']) && sum(s$`Body Site` == 'oral') == 1L)
expect_error(split_level(s, 'oral'), 'has no result. It has one sample', fixed = TRUE)
expect_true(any(grepl("No result: 'oral' (see `reason`)", utils::capture.output(print(s)), fixed = TRUE)))
expect_true(grepl('2 of which could be analysed', says(s), fixed = TRUE))
s2 <- rda(counts, 'diet', m3, split = 'Body Site')
expect_true(grepl("'diet' is 'a' in all of its samples", as.data.frame(s2, part = 'levels')$reason[3], fixed = TRUE))
expect_error(rda(counts[site == 'skin', ], 'diet', m3), "'diet' has only one", class = 'mieco_input_error')
expect_error(cca(counts, ~ diet + arm, transform(meta, diet = 'a', arm = 'x')), "'diet', 'arm' have only one")
same <- counts
same[site == 'gut', ] <- rep(counts[1, ], each = 18)
s3 <- pcoa(bray(same), data = meta, split = 'Body Site')
expect_true(grepl("Its samples don't differ", as.data.frame(s3, part = 'levels')$reason[1], fixed = TRUE))
e <- tryCatch(pcoa(bray(rbind(counts[1, ], same[site == 'gut', ])), split = c('u', rep('v', 18))), error = identity)
expect_true(inherits(e, 'mieco_input_error'))
expect_true(grepl("None of the 2 levels of `split` has a result. In 'u'", conditionMessage(e), fixed = TRUE))


# What is fitted to a split ordination: to each level's own axes. ====

x  <- pcoa(dm, data = meta, split = 'Body Site')
k  <- site == 'gut'
ef <- envfit(x, meta, permutations = 99, seed = 2, cpus = 1)
expect_identical(attr(ef, '.mieco')$kind, c('envfit', 'split'))
expect_identical(attr(ef, '.mieco')$plots, 'envfit')
expect_false('Body Site' %in% ef$variable)                          # one value in each level
expect_equal(bare(split_level(ef, 'gut')), bare(envfit(split_level(x, 'gut'), meta[k, -1], permutations = 99, seed = 2, cpus = 1)))
# A factor's rows are one test.
for (v in unique(ef$variable)) {
  i <- which(ef$variable == v & !duplicated(ef[c('Body Site', 'variable')]))
  expect_equal(ef$p_adjusted[i], p.adjust(ef$p_value[i], 'holm'), info = v)
}
expect_identical(length(unique(ef$p_adjusted[ef$variable == 'diet' & ef$`Body Site` == 'gut'])), 1L)
expect_identical(result_parts(ef), c('variables', 'levels'))
expect_true(any(grepl('P-values adjusted by Holm', utils::capture.output(print(ef)))))
e2 <- envfit(x, meta[c('ph', 'diet')], permutations = 99, split_adjust = 'level', p_adjust = 'BH')
expect_identical(e2$p_adjusted, e2$p_value)
expect_warning(envfit(x, meta['ph'], permutations = 19), 'With 19 permutations, p-values are known to 0.05 at best: adjusted over 3 tests, none is below 0.05. Give at least `permutations = 59`', fixed = TRUE)
expect_silent(envfit(x, meta['ph'], permutations = 59))
expect_silent(envfit(x, meta['ph'], permutations = 0))

# Features, by name whatever their order; `strata`; samples by position.
e3 <- envfit(x, counts = counts[n:1, 1:3], permutations = 99, seed = 2, cpus = 1)
expect_equal(bare(split_level(e3, 'gut')), bare(envfit(split_level(x, 'gut'), counts = counts[k, 1:3], permutations = 99, seed = 2, cpus = 1)))
e4 <- envfit(x, meta['ph'], strata = meta$arm, permutations = 99, seed = 2, cpus = 1)
expect_equal(bare(split_level(e4, 'gut')), bare(envfit(split_level(x, 'gut'), meta[k, 'ph', drop = FALSE], strata = meta$arm[k], permutations = 99, seed = 2, cpus = 1)))
e5 <- envfit(um, data.frame(ph = meta$ph), counts = t(unname(counts[, 1:3])), margin = 2, permutations = 99, seed = 2, cpus = 1)
expect_equal(e5$r2[e5$split == 'gut'], envfit(split_level(um, 'gut'), data.frame(ph = meta$ph[k]), counts = unname(counts[k, 1:3]), permutations = 99)$r2)
expect_error(envfit(um, counts = unname(counts[1:5, ])), 'sample')
expect_error(envfit(pcoa(dm), meta['ph'], p_adjust = 'BH'), '`p_adjust` is only used with an `ord` made with `split`', fixed = TRUE)
expect_error(envfit(pcoa(dm), meta['ph'], split_adjust = 'level'), '`split_adjust` is only used with an `ord`', fixed = TRUE)
expect_error(envfit(x, meta['ph'], permutations = matrix(1:n, 1)), "`permutations` is a matrix for all the samples", fixed = TRUE)
expect_error(envfit(x, meta['Body Site']), 'has no variables to fit')
# Each level leaves out the columns that say nothing about its own samples.
mi <- meta; mi$id <- sprintf('p%02d', stats::ave(seq_len(n), site, FUN = seq_along))   # a name per subject, once in each level
expect_message(ei <- envfit(x, mi[c('ph', 'id')], permutations = 59), "In every level of 'Body Site': Left out 1 column with fewer than 2 samples per category: id.", fixed = TRUE)
expect_identical(unique(ei$variable), 'ph')
expect_identical(attr(split_level(ei, 'gut'), 'left_out'), c(id = 'fewer than 2 samples per category'))
expect_true('id' %in% envfit(x, mi, formula = ~ ph + id, permutations = 59)$variable)

# A level that wasn't ordinated has nothing fitted to it.
e6 <- envfit(s, meta['ph'], permutations = 99)
expect_true(grepl('It has one sample', e6$reason[e6$`Body Site` == 'oral']))
expect_identical(as.data.frame(e6, part = 'levels')$tested, c(TRUE, FALSE, TRUE))

ab <- ord_biplot(x, counts, cpus = 1)
expect_identical(names(ab), c('Body Site', 'feature', paste0('PCoA', 1:3), 'reason'))
expect_equal(bare(split_level(ab, 'gut')), bare(ord_biplot(split_level(x, 'gut'), counts[k, ], cpus = 1)))
expect_error(ord_biplot(res$tsne, counts), 'axes are not linear')

if (requireNamespace('mgcv', quietly = TRUE)) {
  y  <- meta$ph
  su <- ord_surface(x, y, n_knots = 4, n_grid = 9)
  expect_identical(su$variable, rep('y', 3))
  expect_equal(su$p_adjusted, p.adjust(su$p_value, 'holm'))
  s1 <- split_level(ord_surface(x, 'ph', meta, n_knots = 4, n_grid = 9), 'gut')
  s2 <- ord_surface(split_level(x, 'gut'), 'ph', meta, n_knots = 4, n_grid = 9)
  expect_equal(s1$p_value, s2$p_value)
  expect_identical(attr(s1, 'grid'), attr(s2, 'grid'))
  ord <- meta$ph
  expect_identical(ord_surface(x, ord, n_knots = 4, n_grid = 9)$variable[1], 'ord')
  expect_identical(ord_surface(x, meta$ph, n_knots = 4, n_grid = 9)$variable[1], 'ph')
}

# Other functions that take an ordination need one level's.
expect_error(vif(res$rda), '`ord` is a split result, with 3 levels of \'Body Site\': give one level\'s, such as split_level(ord, "gut")', fixed = TRUE)
expect_error(procrustes(x, pcoa(dm)), 'is a split result')
expect_error(plot_rank(res$pca), "plot_rank() can't show a split result", fixed = TRUE)
expect_error(plot_curve(x), 'use plot_scatter()', fixed = TRUE)


# The panels. ====

pages <- function (expr, w = 9, h = 7) {
  dir <- tempfile('pages'); dir.create(dir)
  grDevices::pdf(file.path(dir, 'p%03d.pdf'), w, h, onefile = FALSE)
  on.exit(unlink(dir, recursive = TRUE))
  tryCatch(force(expr), finally = grDevices::dev.off())
  length(list.files(dir))
}
# What is drawn: every string of text(), the colours of points() and plot(),
# and the legends' labels.
drawn <- function (expr, w = 9, h = 7) {
  grDevices::pdf(NULL, w, h)
  tryCatch({
    grDevices::dev.control('enable')
    force(expr)
    ops <- lapply(grDevices::recordPlot()[[1]], function (o) as.list(o[[2]]))
  }, finally = grDevices::dev.off())
  of  <- function (nm) Filter(function (a) identical(a[[1]]$name, nm), ops)
  txt <- lapply(of('C_text'), function (a) as.character(a[[3]]))
  # (A name over points is drawn several times, for its halo.)
  txt <- unlist(txt[!c(FALSE, vapply(seq_along(txt)[-1], function (i) identical(txt[[i]], txt[[i - 1]]), NA))])
  list(text = gsub('\n', ' ', txt, fixed = TRUE),
       cols = lapply(of('C_plotXY'), function (a) a[[5]]))
}
has <- function (w, s) any(grepl(s, w$text, fixed = TRUE))

w <- drawn(plot_scatter(x, 'diet', meta))
expect_true(all(c('gut', 'oral', 'skin') %in% w$text))
expect_identical(sum(w$text == 'diet'), 1L)                                    # one legend
expect_true(has(w, 'Principal Coordinates Analysis of Bray-Curtis Dissimilarity, Split by Body Site'))
expect_true(has(w, 'Each panel is an ordination of its own'))
prop <- as.data.frame(x, part = 'axes')
expect_true(all(sprintf('PCoA1 (%.1f%%)', 100 * prop$proportion[prop$axis == 'PCoA1']) %in% w$text))
expect_identical(pages(plot_scatter(x, 'diet', meta)), 1L)
expect_identical(pages(plot(x, 'diet', meta, ellipses = 'data', hulls = TRUE, spiders = TRUE, fill = 0.2, cex = 0.5)), 1L)
expect_identical(pages(plot_scatter(x, 'ph', meta)), 1L)
expect_identical(pages(plot_scatter(x, 'diet', meta, panels = 'gut')), 1L)
expect_true(has(drawn(plot_scatter(x, 'diet', meta, panels = 'gut')), 'Dissimilarity, Body Site: gut'))
expect_false(has(drawn(plot_scatter(x, 'diet', meta, panels = 'gut')), 'of its own'))
expect_identical(sum(drawn(plot_scatter(res$umap))$text == 'UMAP1'), 1L)       # the same title in all: once
for (sh in c('both', 'x', 'y')) expect_identical(pages(plot_scatter(x, 'diet', meta, shared_axes = sh)), 1L, info = sh)

# Each level's part of what is given for all the samples, with one colour
# for a group in every panel, and one scale for numbers.
look <- function (r, level, ...) {
  f <- figure_of(r, 'scatter', ...)
  p <- Find(function (p) p$name == level, f$panels)
  s <- Find(function (m) m$role == 'samples', p$marks)
  k <- figure_marks(f, 'legend', 'text')
  list(col = rep_len(s$color, length(s$x)), pch = s$shape, size = s$size, keys = if (length(k)) k[[length(k)]]$label)
}
pal  <- stats::setNames(ns$plot_palette(3), c('a', 'b', 'c'))
of   <- function (diet) unname(pal[diet])
for (r in list(x, um)) for (g in list(list(groups = 'diet', data = meta), list(groups = meta$diet))) {
  expect_identical(do.call(look, c(list(r, 'gut'), g))$col, of(meta$diet[site == 'gut']))
  expect_identical(do.call(look, c(list(r, 'skin'), g))$col, of(meta$diet[site == 'skin']))
}
m5 <- meta
m5$diet[site == 'gut' & meta$diet == 'c'] <- 'b'
m5$diet[site == 'skin' & meta$diet == 'c'] <- NA
expect_identical(look(x, 'gut', groups = 'diet', data = m5)$keys, c('a', 'b', 'c', 'NA'))
# (One scale for numbers, as over all the samples.)
all <- stats::setNames(ord_look(pcoa(dm), 'ph', meta)$col, rownames(meta))
for (l in unique(site)) expect_identical(look(x, l, groups = 'ph', data = meta)$col, unname(all[site == l]))
nas <- transform(meta, ph = NA_real_)
expect_null(look(x, 'gut', groups = 'ph', data = nas)$keys)
hues <- stats::setNames(c('#FF0000', '#0000FF', '#00FF00'), unique(site))
a    <- look(x, 'oral', col = unname(hues[site]), cex = 2, pch = rep_len(1:9, n))
expect_identical(a$col, unname(hues[site])[site == 'oral'])
expect_identical(a$pch, rep_len(1:9, n)[site == 'oral'])
expect_identical(unique(a$size), 2)
# The samples left out may be given or not.
s5 <- suppressWarnings(pcoa(dm, data = m2, split = 'Body Site'))
kept <- !is.na(m2$`Body Site`)
for (l in c('gut', 'skin')) {
  expect_identical(look(s5, l, groups = m2$diet), look(s5, l, groups = m2$diet[kept]))
  expect_identical(look(s5, l, groups = 'diet', data = m2[kept, ]), look(s5, l, groups = m2$diet))
}
expect_error(plot_scatter(s5, m2$diet[1:9]), '`groups`')
expect_error(plot_scatter(x, 'nope', meta), '`groups`')
# The method's own groups.
expect_identical(look(res$capda, 'gut')$keys, c('a', 'b', 'c'))
expect_identical(pages(plot_scatter(res$capda)), 1L)

# A level with fewer axes than are drawn; ordinations of one axis.
m6 <- meta
m6$`Body Site`[1:16] <- 'gut'
s6 <- pcoa(dm, data = m6, split = 'Body Site')
expect_true(has(w <- drawn(plot_scatter(s6, 'diet', meta)), 'Not drawn: its 2 samples give 1 axis.'))
expect_identical(pages(plot_scatter(s6, 'diet', meta, panels = 'oral')), 1L)   # alone, as a strip
expect_error(plot_scatter(x, axes = 'a'), '`axes`')
one <- nmds(dm, n_axes = 1, n_starts = 0, data = meta, split = 'Body Site')
expect_identical(pages(plot_scatter(one, 'diet', meta)), 1L)
expect_true(has(drawn(plot_scatter(s)), 'No result: It has one sample'))
expect_error(plot_scatter(s, panels = 'oral'), "None of these levels has a result to plot: 'oral'", fixed = TRUE)
o1 <- pcoa(dm, split = rep('all', n))                                         # one level: nothing to note
expect_false(any(grepl('Each level', utils::capture.output(print(o1)))))

# Arrows: the loadings, in a panel by default those with room; the
# constraints; ord_biplot()'s.
w <- drawn(plot_scatter(res$pca, 'diet', meta, loadings = 2))
expect_identical(sum(w$text %in% colnames(counts)), 6L)
expect_true(sum(drawn(plot_scatter(res$pca, 'diet', meta))$text %in% colnames(counts)) >= 3L)
expect_identical(sum(drawn(plot_scatter(res$cca, 'diet', meta, loadings = 0))$text == 'ph'), 3L)
w <- drawn(plot_scatter(x, 'diet', meta, arrows = ab, loadings = 3))
expect_identical(sum(w$text %in% colnames(counts)), 9L)
expect_error(plot_scatter(x, arrows = ord_biplot(pcoa(dm), counts)), '`arrows` must be the result of ord_biplot() for this split ordination', fixed = TRUE)

# The fitted variables, in panels of their own or over the ordination's.
w <- drawn(plot_envfit(ef, p_max = 0.05))
expect_true(has(w, "p-values adjusted by Holm's method over the 3 levels"))
expect_identical(pages(plot_envfit(ef)), 1L)
expect_true(has(drawn(plot_envfit(envfit(s6, meta['ph'], permutations = 99))), 'Not drawn: its 2 samples give 1 axis'))
expect_identical(pages({ plot_scatter(x, 'diet', meta); plot_envfit(ef, add = TRUE); plot_envfit(ef, add = TRUE, col = 'red') }), 1L)
w <- drawn({ plot_scatter(x, 'diet', meta); plot_envfit(ef, add = TRUE) })
expect_identical(sum(w$text == 'ph'), 3L)
w <- drawn({ plot_scatter(s6, 'diet', meta); plot_envfit(envfit(s6, meta[c('ph', 'arm')], permutations = 99), add = TRUE) })
expect_identical(sum(w$text == 'ph'), 2L)                                      # not over the one not drawn
expect_identical(sum(drawn({ plot_scatter(x, panels = 'gut'); plot_envfit(ef, panels = 'gut', add = TRUE) })$text == 'ph'), 1L)
grDevices::pdf(NULL)
plot(1:3)
expect_error(plot_envfit(ef, add = TRUE), '`add = TRUE` draws over the panels', fixed = TRUE)
plot_scatter(x, panels = c('gut', 'skin'))
expect_error(plot_envfit(ef, panels = 'oral', add = TRUE), 'draws over the panels')   # it has none there
plot_scatter(split_level(x, 'oral'))
expect_silent(plot_envfit(ef, panels = 'oral', add = TRUE))                    # over an ordinary plot of the level
par(mar = c(1, 2, 3, 4))
plot_scatter(x)
plot_envfit(ef, add = TRUE)
expect_equal(par('mar'), c(1, 2, 3, 4))
grDevices::dev.off()
if (requireNamespace('mgcv', quietly = TRUE)) {
  expect_identical(pages(plot_contour(su)), 1L)
  expect_true(has(drawn(plot_contour(su)), 'p-values adjusted'))
  expect_identical(pages({ plot_scatter(x); plot_contour(su, add = TRUE) }), 1L)
}


# Distances given as a table of counts are the square matrix of them, whose
# columns are the same at every level, as in the command-line program.
local({
  d <- bray(counts)
  a <- plsda(d, 'diet', meta, norm = 'none', split = 'Body Site', cpus = 1)
  b <- plsda(as.matrix(d), 'diet', meta, norm = 'none', split = 'Body Site', cpus = 1)
  expect_identical(c(as.matrix(as.data.frame(a)[c('PLSDA1', 'PLSDA2')])), c(as.matrix(as.data.frame(b)[c('PLSDA1', 'PLSDA2')])))
  expect_identical(nrow(attr(a, 'loadings')), length(unique(meta[['Body Site']])) * nrow(counts))
})


# The schema. ====

e <- mieco_schema('pcoa')
expect_identical(e$split, list(max_columns = 1L, adjust = FALSE, plots = list(scatter = 'panels')))
expect_true(mieco_schema('capda')$split$adjust)
expect_false(mieco_schema('dist_ord')$split$adjust)
expect_identical(mieco_schema('envfit')$split, list(follows = 'ord', max_columns = 0L, adjust = TRUE, plots = list(envfit = 'panels')))
expect_identical(length(mieco_schema('ord_biplot')$split$plots), 0L)
k <- mieco_schema('plot_scatter')$kinds$ord$split
expect_identical(k[c('shows', 'shared_axes')], list(shows = 'panels', shared_axes = 'none'))
expect_true(mieco_resolve('count_ord', list(method = 'cca', groups = 'diet', split = 'Body Site'), meta)$ok)
expect_true(mieco_resolve('dist_ord', list(method = 'pcoa', split = 'Body Site'), meta)$ok)
expect_true(mieco_resolve('pcoa', list(split = 'Body Site'), meta)$ok)
expect_false(mieco_resolve('capda', list(groups = 'diet', split = 'diet'), meta)$ok)
expect_silent(mieco_check('plot_scatter', list(panels = 'gut', ellipses = 'data'), kind = x))
expect_error(mieco_check('plot_rank', list(), kind = attr(res$pca, '.mieco')$kind), "can't show a split result", fixed = TRUE)

options(op)

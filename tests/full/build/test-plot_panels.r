# The figures of split results (R/plot_panels.r, R/plot_types.r's
# SPLIT_PLOTS): a panel per level, or one figure with the levels inside it.

source('../figure_parts.r', local = TRUE)

ns <- asNamespace('mieco')
use_schema_source('split_kinds')

set.seed(4)
n    <- 96
meta <- data.frame(
  row.names = paste0('S', 1:n), site = rep(sprintf('L%02d', 1:8), each = 12),
  diet = rep(c('low', 'mid', 'high', 'top'), 24), age = round(runif(n, 20, 70)), stringsAsFactors = FALSE )
meta$dose <- factor(meta$diet, c('low', 'mid', 'high', 'top'))
adiv <- cbind(shannon = rnorm(n, 3, 0.3) + (meta$site == 'L02') * (meta$diet == 'top') * 2, observed = rpois(n, 40) + 0)
rownames(adiv) <- rownames(meta)
one  <- meta
one$diet[meta$site == 'L03'] <- 'low'

# Runs `expr` on a new pdf; returns the number of pages, and leaves in
# `drawn` each panel that was drawn: its level, its axes and its cell.
drawn <- list()
pages <- function (expr, w = 9, h = 7) {
  dir <- tempfile('pages'); dir.create(dir)
  grDevices::pdf(file.path(dir, 'p%03d.pdf'), w, h, onefile = FALSE)
  on.exit(unlink(dir, recursive = TRUE))
  tryCatch(force(expr), finally = grDevices::dev.off())
  length(list.files(dir))
}
panels <- function (x, type, args = list(), shared = 'both') {
  f <- do.call(figure_of, c(list(x, type), args, list(shared_axes = shared, w = 9, h = 7)))
  drawn <<- lapply(Filter(function (p) !any(vapply(p$marks, function (m) m$role == 'reason', NA)), f$panels), function (p) {
    of  <- function (role, type) Filter(function (m) m$role == role && m$type == type, p$marks)
    box <- p$cell * c(9, 7, 9, 7)
    b   <- of('brackets', 'text')
    list(title = p$name, usr = p$window, log = p$log, cell = box, pin = c(box[3] - box[1] - sum(p$margins[c(2, 4)]), box[4] - box[2] - sum(p$margins[c(1, 3)])),
         above = if (length(b)) max(vapply(b, `[[`, 0, 'y')), places = unlist(lapply(of('x-axis', 'text'), `[[`, 'label')))
  })
}


# Every plot of the alpha tests draws on one page, and gives `x` back. ====

kw  <- alpha_kruskal(adiv, 'diet', one, pairwise = TRUE, split = 'site', cpus = 1)
two <- alpha_wilcoxon(adiv, 'diet', one, contrast = c('low', 'top'), split = 'site', cpus = 1)
cr  <- alpha_cor(adiv, 'age', meta, split = 'site', cpus = 1)
lmp <- alpha_lm(adiv, ~ diet * age, meta, term = 'diet', pairwise = TRUE, at = 40, split = 'site', p_adjust = 'BH', cpus = 1)
trd <- suppressWarnings(alpha_lm(adiv, ~ diet * age, meta, term = 'diet', pairwise = TRUE, trend = 'age', split = 'site', cpus = 1))
cl  <- suppressWarnings(alpha_clme(adiv, groups = 'dose', data = meta, n_bootstraps = 50, split = 'site', cpus = 1))

op <- options(mieco.plot_note = FALSE)
for (r in list(kw, two, cr, lmp, trd, cl)) for (p in attr(r, '.mieco')$plots) {
  f    <- get(paste0('plot_', p))
  info <- paste(attr(r, 'method'), p)
  expect_identical(pages(v <- withVisible(f(r))), 1L, info = info)
  expect_true(identical(v$value, r) && !v$visible, info = info)
  expect_identical(pages(f(r, metric = 'observed', panels = 2:4), 5, 4), 1L, info = info)
  expect_null(ns$PANEL$now)
}
expect_identical(pages(plot(kw)), 1L)
expect_identical(pages({ plot(kw); plot(kw, 'box', panels = 'L02'); plot_box(split_level(kw, 'L02')) }), 3L)

# The graphical parameters come back, and the user's device.
grDevices::pdf(NULL); d <- grDevices::dev.cur()
par(mar = c(1, 2, 3, 4)); before <- par('mar', 'mfrow', 'oma', 'cex')
plot_box(kw)
expect_identical(par('mar', 'mfrow', 'oma', 'cex'), before)
expect_identical(grDevices::dev.cur(), d)
expect_error(plot_box(kw, metric = 'x'), '`metric` must be')     # an error leaves no panel behind
expect_null(ns$PANEL$now)
expect_identical(grDevices::dev.cur(), d)


# Shared axes, places and cells. ====

panels(kw, 'box')
expect_identical(vapply(drawn, `[[`, '', 'title'), sprintf('L%02d', c(1:2, 4:8)))
usr <- do.call(rbind, lapply(drawn, `[[`, 'usr'))
expect_true(all(abs(sweep(usr, 2, usr[1, ])) < 1e-9))
expect_true(all(vapply(drawn, function (d) is.null(d$places) || identical(d$places, c('high', 'low', 'mid', 'top')), NA)))
# The panels' plots are of one size.
pin <- do.call(rbind, lapply(drawn, `[[`, 'pin'))
expect_true(all(abs(sweep(pin, 2, pin[1, ])) < 1e-9))
# Cells don't overlap.
box <- lapply(drawn, function (d) d$cell[c(1, 3, 2, 4)])
for (i in seq_along(box)) for (j in seq_len(i - 1L)) {
  a <- box[[i]]; b <- box[[j]]
  expect_true(min(a[2], b[2]) <= max(a[1], b[1]) + 1e-6 || min(a[4], b[4]) <= max(a[3], b[3]) + 1e-6)
}

# The brackets fit under the top of the panel that needs the most.
panels(two, 'box', list(p_max = 1))
expect_true(any(vapply(drawn, function (d) !is.null(d$above), NA)))
for (d in drawn) if (!is.null(d$above)) expect_true(d$above + 0.05 * diff(d$usr[3:4]) / d$pin[2] <= d$usr[4])

panels(kw, 'box', shared = 'y')
expect_true(length(unique(vapply(drawn, function (d) round(d$usr[4], 6), 0))) == 1L)
panels(kw, 'box', shared = 'none')
expect_true(length(unique(vapply(drawn, function (d) round(d$usr[4], 6), 0))) > 1L)
panels(cr, 'scatter', shared = 'x')
expect_true(length(unique(vapply(drawn, function (d) round(d$usr[1], 6), 0))) == 1L)
expect_true(length(unique(vapply(drawn, function (d) round(d$usr[4], 6), 0))) > 1L)
panels(cr, 'scatter', list(xlim = c(0, 100), ylim = c(0, 9)))
expect_true(all(vapply(drawn, function (d) all(abs(d$usr - c(-4, 104, -0.36, 9.36)) < 1e-9), NA)))
panels(cr, 'scatter', list(log = 'xy'))
expect_true(all(vapply(drawn, `[[`, '', 'log') == 'xy'))
expect_true(length(unique(vapply(drawn, function (d) round(d$usr[1], 6), 0))) == 1L)

# A group that one level lacks keeps its place; the groups keep their order.
gap <- meta
gap$dose[meta$site == 'L01' & meta$diet == 'mid'] <- 'low'
g <- alpha_kruskal(adiv, 'dose', gap, pairwise = TRUE, split = 'site', cpus = 1)
panels(g, 'box', list(letters = TRUE))
expect_true(all(c('low', 'high', 'top') %in% unlist(lapply(drawn, `[[`, 'places'))))
expect_identical(drawn[[1]]$usr, drawn[[2]]$usr)
expect_identical(pages(plot_box(suppressWarnings(alpha_clme(adiv, groups = 'dose', data = gap, n_bootstraps = 50, split = 'site', cpus = 1)))), 1L)


# The figure's text. ====

# Every string that text() draws, its lines joined.
words <- function (expr, w = 9, h = 7) {
  grDevices::pdf(NULL, w, h)
  tryCatch({
    grDevices::dev.control('enable')
    force(expr)
    out <- unlist(lapply(grDevices::recordPlot()[[1]], function (op) {
      a <- as.list(op[[2]])
      if (identical(a[[1]]$name, 'C_text')) as.character(a[[3]])
    }))
  }, finally = grDevices::dev.off())
  gsub('\n', ' ', out, fixed = TRUE)
}
has <- function (w, s) any(grepl(s, w, fixed = TRUE))

w <- words(plot_box(kw))
expect_identical(sum(w == 'Kruskal-Wallis Test of Shannon Diversity Index, Split by site'), 1L)
expect_true(all(sprintf('L%02d', 1:8) %in% w))
expect_identical(sum(w == 'Shannon Diversity Index'), 1L)         # one axis title
expect_true(has(w, "p-values adjusted by Holm's method over the 7 levels tested"))
expect_true(has(w, 'Not tested:'))

w <- words(plot_box(kw, max_panels = 3))
expect_true(has(w, 'the first 3 of 8 levels of site') && !'L04' %in% w)
expect_true(has(words(plot_box(kw), 3, 4), 'the first'))           # what the page has room for
w <- words(plot_box(kw, panels = c('L05', 'L02'), main = 'My title', sub = 'Sub', caption = 'Cap', ylab = 'Y'))
expect_true(all(c('My title', 'Sub', 'Cap', 'Y', 'L05', 'L02') %in% w))
expect_false('L01' %in% w || has(w, 'H =') || has(w, 'adjusted'))
expect_false(has(words(plot_box(kw, ann = FALSE)), 'Kruskal'))
expect_false(has(words(plot_box(kw, panels = 'L02', main = '')), 'L02'))

# A level that wasn't tested: with the shared axes, or none; its reason cut
# to what the panel holds.
expect_true(has(words(plot_box(kw, shared_axes = 'none')), 'Not tested:'))
few <- alpha_cor(adiv[1:37, ], 'age', meta[1:37, ], split = 'site', cpus = 1)
expect_identical(as.data.frame(few, part = 'levels')$tested, c(TRUE, TRUE, TRUE, FALSE))
for (a in c('both', 'x', 'none')) expect_true(has(words(plot_scatter(few, shared_axes = a)), 'Not tested:'), info = a)
attr(few, 'split')$levels$reason[4] <- paste(rep('for a very long reason', 20), collapse = ' ')
expect_true(has(words(plot_scatter(few), 3, 3.5), '...'))

# One level: an ordinary plot, titled with it.
w <- words(plot_box(kw, panels = 'L02'))
expect_true(has(w, 'site: L02') && has(w, 'over the 7 levels tested'))
v1 <- alpha_kruskal(adiv, 'diet', meta, split = meta$site, cpus = 1)
w  <- words(plot_box(v1, max_panels = 1))
expect_true(has(w, 'L01') && has(w, 'the first 1 of 8 levels of split'))

# The adjusted p-values are those shown.
f  <- ns$split_fit(kw, 2L)
expect_identical(f$p_adjusted, kw$p_adjusted[kw$site == 'L02'])
expect_identical(attr(f, 'pairwise')$p_adjusted, attr(kw, 'pairwise')$p_adjusted[attr(kw, 'pairwise')$site == 'L02'])
expect_true(has(w <- words(plot_box(kw, panels = 'L02', p_max = 1)), paste('p =', format(signif(f$p_adjusted[1], 2)))))

# Many brackets: the caption's word for those left out is the figure's.
many <- alpha_kruskal(cbind(shannon = sin(1:96)), rep(c('p', 'q'), 48), split = rep(1:12, each = 8), cpus = 1)
expect_identical(pages(plot_box(many, p_max = 1)), 1L)
six <- alpha_kruskal(adiv, rep(letters[1:12], 8), split = rep(c('u', 'v'), each = 48), pairwise = TRUE, cpus = 1)
expect_true(has(words(plot_box(six, p_max = 1), 5, 3.5), 'Brackets for p <= 0.05 only'))


# The forest: the levels as row groups. ====

w <- words(plot_forest(kw), 9, 12)
expect_identical(sum(w == 'high - low'), 7L)
expect_true(all(sprintf('L%02d', 1:8) %in% w))
expect_true(has(w, "Not tested: 'diet' is "))
w <- words(plot_forest(two))
expect_true(has(w, '(low - top)') && !'low - top' %in% w)          # one pair: a row per level
expect_true(has(words(plot_forest(lmp)), 'high - low (age 40)'))
expect_true(has(words(plot_forest(trd)), 'Difference in the slope of'))
expect_true(has(words(plot_forest(kw), 5, 4), 'the first'))
expect_error(plot_forest(kw, panels = 'L03'), 'None of these levels could be tested')
expect_error(plot_forest(kw, shared_axes = 'x'), '`shared_axes` is for plots with a panel per level')


# Arguments and errors. ====

expect_error(plot_box(kw, panels = 'L99'), "`panels` must be levels of 'site'", fixed = TRUE)
expect_error(plot_box(kw, panels = 'L03'), 'None of these levels could be tested')
expect_error(plot_box(kw, max_panels = 0), '`max_panels`')
expect_error(plot_box(kw, shared_axes = 'z'), '`shared_axes`')
expect_error(plot_box(split_level(kw, 'L01'), panels = 'L01'), '`panels` is for results made with `split`')

e <- tryCatch(plot_scatter(kw), error = identity)
expect_true(inherits(e, 'mieco_split_plot_error') && inherits(e, 'mieco_input_error'))
expect_true(grepl("plot_scatter() can't show a split result of alpha_kruskal()", conditionMessage(e), fixed = TRUE))
expect_true(grepl('use plot_box(), plot_forest()', conditionMessage(e), fixed = TRUE))
expect_true(grepl('split_level(x, "L01")', conditionMessage(e), fixed = TRUE))
expect_error(plot(kw, 'volcano'), "can't show a split result", fixed = TRUE)
expect_error(plot(split_level(kw, 'L01'), 'volcano'), 'cannot draw')


# A GAM's curves: one legend, each group one colour. ====

if (requireNamespace('mgcv', quietly = TRUE)) {
  m <- meta
  m$arm  <- rep(c('x', 'y'), 48)
  m$half <- rep(c('u', 'v'), each = 48)
  gm <- alpha_gam(adiv, ~ arm + s(age, by = factor(arm), k = 3), transform(m, arm = factor(arm)), term = 'arm', split = 'half', pairwise = TRUE)
  expect_true('curve' %in% attr(gm, '.mieco')$plots)
  for (p in attr(gm, '.mieco')$plots) expect_identical(pages(get(paste0('plot_', p))(gm)), 1L, info = p)
  w <- words(plot_curve(gm))
  expect_identical(sum(w == 'arm'), 1L)
  expect_false(has(w, 'p-values'))                                  # none is shown
  m$arm <- ifelse(m$arm == 'x', 'the first of the arms', 'the second of the arms')
  gl <- alpha_gam(adiv, ~ arm + s(age, k = 3), m, term = 'arm', split = 'half')
  w  <- words(plot_curve(gl), 3.6, 6)                                # its legend goes below
  expect_identical(length(w), length(words(plot_curve(gl), 9, 6)))
  expect_identical(pages(plot_curve(gm, panels = 'v')), 1L)
}


# The registry: every plot of every kind has its tier. ====

expect_identical(names(ns$SPLIT_PLOTS), names(MIECO_PLOTS))
for (k in names(MIECO_PLOTS)) {
  expect_true(all(MIECO_PLOTS[[k]] %in% names(ns$SPLIT_PLOTS[[k]])), info = k)
  # (More are plots that only split results have.)
  own <- ns$split_own_plots(k)
  expect_identical(own, if (k %in% c('test', 'mrpp', 'permdisp', 'mirkat', 'procrustes_test', 'coinertia')) 'dotchart' else character(0), info = k)
  expect_true(all(ns$SPLIT_PLOTS[[k]] %in% c('panels', 'combined', 'none')), info = k)
}
expect_identical(ns$split_plot_tier(c('deseq2', 'da', 'features'), 'volcano'), 'panels')
expect_identical(ns$split_plot_tier(c('deseq2', 'da', 'features'), 'rank'), 'none')
expect_identical(ns$split_plot_tier(c('permanova', 'test'), 'null'), 'panels')
expect_identical(ns$split_plot_tier(c('permanova', 'test'), 'dotchart'), 'combined')
expect_identical(ns$split_plot_tier('alpha_test', 'nope'), 'none')
expect_identical(ns$split_plot_tier('methods_text', 'box'), 'none')
expect_identical(ns$split_axes('ord', 'scatter'), 'none')
# Those that a function makes now: the core draws a combined one.
for (k in split_kinds()) for (p in names(ns$SPLIT_PLOTS[[k]])[ns$SPLIT_PLOTS[[k]] == 'combined'])
  expect_true(ns$core_draws(structure(list(), .mieco = list(kind = if (startsWith(k, 'alpha')) c(k, 'alpha_test') else c(k, 'test'))), p), info = k)

# The grid: the largest panels, a little wider than high.
grid_of <- function (n, w, h) {
  k <- vapply(asNamespace('mieco')$core_figure(many, 'box', list(panels = seq_len(n)), list(width = w, height = h))$panels, `[[`, numeric(4), 'cell')
  c(length(unique(round(k[4, ], 6))), length(unique(round(k[1, ], 6))))
}
many <- alpha_kruskal(cbind(shannon = sin(1:96)), rep(c('p', 'q'), 48), split = rep(1:12, each = 8), cpus = 1)
expect_identical(grid_of(2, 10, 7), c(1L, 2L))
expect_identical(grid_of(5, 10, 7), c(2L, 3L))
expect_identical(grid_of(12, 10, 7), c(3L, 4L))
expect_identical(grid_of(3, 4, 12), c(3L, 1L))

options(op)
grDevices::dev.off()

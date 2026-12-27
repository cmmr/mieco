# plot_composition(split = ): a panel per level, with what is drawn chosen
# once from every level's samples. (?mieco_split)

ns <- asNamespace('mieco')

set.seed(6)
n    <- 60
meta <- data.frame(
  row.names = paste0('S', 1:n), `Body Site` = rep(c('oral', 'gut', 'skin'), c(30, 20, 10)),
  diet = rep(c('b', 'a'), 30), check.names = FALSE, stringsAsFactors = FALSE )
site   <- meta$`Body Site`
counts <- matrix(rpois(n * 20, rep(exp(rnorm(60, 1.5)), each = 20)), n, 20, dimnames = list(rownames(meta), paste0('f', 1:20)))

pages <- function (expr, w = 9, h = 7) {
  dir <- tempfile('pages'); dir.create(dir)
  grDevices::pdf(file.path(dir, 'p%03d.pdf'), w, h, onefile = FALSE)
  on.exit(unlink(dir, recursive = TRUE))
  tryCatch(force(expr), finally = grDevices::dev.off())
  length(list.files(dir))
}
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
has   <- function (w, s) any(grepl(s, w, fixed = TRUE))
quiet <- function (expr) suppressMessages(expr)
draw  <- function (...) { grDevices::pdf(NULL, 9, 7); on.exit(grDevices::dev.off()); quiet(plot_composition(...)) }


# What it returns: as without a split, the samples in the levels' order. ====

plain <- draw(counts, 'diet', meta)
r     <- draw(counts, 'diet', meta, split = 'Body Site')
expect_identical(names(r), c('proportions', 'col', 'order', 'x', 'table', 'level', 'split'))
# As a table: the split column first, a row per sample and segment.
expect_identical(names(r$table), c('Body Site', 'sample', 'group', 'feature', 'proportion'))
expect_identical(nrow(r$table), length(r$proportions))
expect_identical(r$table$`Body Site`, rep(r$level, each = nrow(r$proportions)))
expect_identical(as.character(r$table$group), rep(meta$diet[r$order], each = nrow(r$proportions)))
expect_identical(r$table$proportion, unname(r$proportions[cbind(r$table$feature, r$table$sample)]))
# (Of the levels drawn; a group's column that is called as one of the others.)
r1 <- draw(counts, data = transform(meta, sample = site), split = 'sample', panels = 'gut')
expect_identical(names(r1$table), c('split_sample', 'sample', 'feature', 'proportion'))
expect_identical(as.character(unique(r1$table$split_sample)), 'gut')
expect_identical(r$col, plain$col)                                  # chosen from every sample
expect_identical(r$proportions, plain$proportions[, colnames(r$proportions)])
expect_identical(r$level, factor(site[r$order]))
expect_false(is.unsorted(as.integer(r$level)))
for (l in unique(site)) {
  k <- r$order[r$level == l]
  expect_identical(meta$diet[k], sort(meta$diet[site == l]), info = l)              # by group in a panel
  expect_identical(k, plain$order[plain$order %in% which(site == l)], info = l)     # in the common order
}
expect_identical(r$split$by, 'Body Site')
expect_identical(names(r$split$levels), c('Body Site', 'n_samples', 'tested', 'reason'))
expect_identical(r$split$levels$n_samples, c(20L, 30L, 10L))
expect_true(all(r$x[!duplicated(r$level)] < 1) && !anyNA(r$x))      # each panel's from its left
expect_identical(is.na(draw(counts, data = meta, split = 'Body Site', panels = 2:3)$x), r$level == 'gut')

# Values; another margin; the samples left out, by where they are.
v <- draw(t(counts), split = site, margin = 2, clust = 'none')
expect_identical(v$order, order(factor(site)))
expect_null(v$split$by)
m2 <- meta
m2$`Body Site`[2] <- NA
expect_warning(r2 <- draw(counts, 'diet', m2, split = 'Body Site'), "1 sample with a missing value (NA) in `data` column 'Body Site'", fixed = TRUE)
expect_identical(rownames(counts)[r2$order], colnames(r2$proportions))
expect_false('S2' %in% colnames(r2$proportions))
expect_warning(r3 <- draw(counts, split = replace(site, 2, NA)), '`split`')
expect_identical(rownames(counts)[r3$order], colnames(r3$proportions))


# The panels. ====

w <- words(quiet(plot_composition(counts, 'diet', meta, split = 'Body Site')))
expect_true(has(w, 'Composition of 60 Samples by diet, Split by Body Site'))
expect_true(all(c('gut', 'oral', 'skin') %in% w))
expect_identical(sum(w == 'Proportion'), 1L)
expect_true(has(w, 'Samples ordered by Aitchison PCoA axis 1 within groups, over every level of Body Site'))
expect_identical(sum(w == names(r$col)[1]), 1L)         # one legend
expect_identical(sum(w == 'a'), 3L)                                 # the groups, under each panel
w <- words(quiet(plot_composition(counts, 'diet', meta, split = 'Body Site', panels = 'gut')))
expect_true(has(w, 'Composition of 20 Samples by diet, Body Site: gut'))
expect_true(all(rownames(meta)[site == 'gut'] %in% w))
w <- words(quiet(plot_composition(counts, 'diet', meta, split = 'Body Site', panels = 'gut', main = 'T', caption = 'C')))
expect_true(all(c('T, Body Site: gut', 'C') %in% w))
w <- words(quiet(plot_composition(counts, data = meta, split = 'Body Site', main = 'Title', caption = '', legend = NULL)))
expect_true('Title' %in% w && !has(w, 'Aitchison') && !names(r$col)[1] %in% w)

# The samples' names in every panel, or in none.
small <- counts[c(1:8, 31:38, 51:58), ]
expect_true(all(rownames(small) %in% words(quiet(plot_composition(small, data = meta, split = 'Body Site')))))
expect_false(any(rownames(counts) %in% words(quiet(plot_composition(counts, data = meta, split = 'Body Site')), 5, 5)))
expect_identical(ns$cb_names_cex(61, 1, 1), 0)

for (l in list('right', 'bottom', FALSE)) for (g in list(NULL, 'diet'))
  expect_identical(pages(quiet(plot_composition(counts, g, meta, split = 'Body Site', legend = l))), 1L)
fg <- rep(c('A', 'B', NA), length.out = 20)
expect_identical(pages(quiet(plot_composition(counts, 'diet', meta, feature_groups = fg, split = 'Body Site', shared_axes = 'both'))), 1L)
expect_identical(pages(quiet(plot_composition(counts, 'diet', meta, split = 'Body Site', xlim = c(0, 40), max_panels = 2))), 1L)
expect_true(has(words(quiet(plot_composition(counts, data = meta, split = 'Body Site', max_panels = 2))), 'the first 2 of 3 levels of Body Site'))

# The groups' names are written alike in every panel, though they have more
# room in some.
written <- function (expr, w = 9, h = 7) {
  grDevices::pdf(NULL, w, h)
  on.exit(grDevices::dev.off())
  grDevices::dev.control('enable')
  force(expr)
  ops <- lapply(grDevices::recordPlot()[[1]], function (op) as.list(op[[2]]))
  ops <- Filter(function (a) identical(a[[1]]$name, 'C_text') && any(grepl('fibre', a[[3]])), ops)
  lapply(ops, function (a) list(a[[3]], a$srt, a[[8]]))
}
uneven <- meta
uneven$diet <- ifelse(site == 'gut', rep(c('High fibre', rep('Vegan', 9)), 6), rep(c('High fibre', 'Vegan'), 30))
expect_identical(rowSums(table(site, uneven$diet)[, 1, drop = FALSE]), c(gut = 2, oral = 15, skin = 5))
for (w in c(6.5, 9, 14)) for (s in c('y', 'both')) {
  a <- written(quiet(plot_composition(counts, 'diet', uneven, split = 'Body Site', shared_axes = s)), w)
  expect_identical(length(a), 3L, info = paste(w, s))
  expect_identical(length(unique(a)), 1L, info = paste(w, s))
  # Room for them under every panel, though the axis be shared.
  expect_true(all(vapply(ns$PANEL$last$panels, function (p) p$mai[[1]], 0) > 0.25), info = paste(w, s))
}
g <- data.frame(label = c('b', 'a', 'b'), span = c(4, 6, 2), of = c(10, 10, 5), stringsAsFactors = FALSE)
expect_equal(ns$cb_group_slots(g, 1.08), c(b = 0.4, a = 0.6))
expect_equal(ns$cb_group_slots(g, 1.08, c(0, 20)), c(b = 0.1, a = 0.3))
expect_null(ns$cb_group_slots(NULL, 1))

# A level with nothing to draw.
none <- counts
none[site == 'skin', ] <- 0
expect_warning(w <- words(quiet(plot_composition(none, 'diet', meta, split = 'Body Site'))), 'Left out 10 samples')
expect_true(has(w, 'No result: None of its samples has counts above 0.'))


# Errors. ====

e <- tryCatch(plot_composition(counts, data = meta, split = 'Body Site', heatmap = TRUE), error = identity)
expect_true(inherits(e, 'mieco_split_plot_error') && identical(e$arg, 'heatmap'))
expect_identical(conditionMessage(e), "The heatmap can't be drawn with the samples split into panels. Turn `heatmap` off, or draw the samples of one level of `split` on their own.")
expect_error(plot_composition(counts, panels = 'gut'), '`panels` is only used with `split`')
expect_error(plot_composition(counts, 'diet', meta, split = 'diet'), 'both use the column')
expect_error(plot_composition(counts, split = seq_len(n)), 'fewer than two samples each')
expect_error(draw(counts, split = site, panels = 'nose'), '`panels` must be levels of')
expect_error(draw(counts, split = site, shared_axes = 'z'), '`shared_axes`')
expect_error(plot_composition(counts, split = 'Body Site'), '`split` names a column')

s <- mieco_schema('plot_composition')$split
expect_identical(s[c('max_columns', 'adjust', 'plots')], list(max_columns = 1L, adjust = FALSE, plots = list(composition = 'panels')))
expect_identical(vapply(s$args, `[[`, '', 'name'), c('panels', 'max_panels', 'shared_axes'))
expect_true(mieco_resolve('plot_composition', list(split = 'Body Site', max_panels = 4), meta)$ok)
expect_false(mieco_resolve('plot_composition', list(split = 'Body Site', shared_axes = 'q'), meta)$ok)
expect_identical(s$shared_axes, 'y')
expect_null(mieco_schema('plot_abundance')$split$shared_axes)
p <- mieco_resolve('plot_composition', list(split = 'Body Site', heatmap = TRUE), meta, labels = list(heatmap = 'Heatmap', split = 'Split by'))$problems
expect_identical(p, list(list(arg = 'heatmap', message = "Heatmap can't be TRUE when Split by is given: the heatmap is of one plot, not of panels.", type = 'invalid', code = 'conflict')))
expect_true(mieco_resolve('plot_composition', list(heatmap = TRUE), meta)$ok)

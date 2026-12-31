# (Build tier. The validation tier's tests/full/validation/test-palettes.r has the rest.)

#test_that("named colour gradients for continuous scales", {

  # The gradients: rbiom's and atima v2's, and mieco's defaults first.
  g <- list_gradients()
  expect_identical(names(g), c('id', 'name', 'kind', 'colors'))
  expect_true(all(c('acton', 'bamako', 'batlow', 'bilbao', 'buda', 'davos', 'devon', 'hawaii',
                    'imola', 'lajolla', 'lapaz', 'nuuk', 'oslo', 'tokyo', 'turku',
                    'reds', 'oranges', 'greens', 'purples', 'grays') %in% g$id[g$kind == 'sequential']))
  expect_true(all(c('bam', 'berlin', 'broc', 'cork', 'lisbon', 'roma', 'tofino', 'vanimo', 'vik') %in%
                  g$id[g$kind == 'diverging']))
  expect_identical(g$id[g$kind == 'diverging'][[1]], 'bluered')
  expect_identical(g$id[g$kind == 'sequential'][[1]], 'ylorrd')
  expect_false(anyDuplicated(g$id) > 0)
  for (i in seq_len(nrow(g))) {
    v <- strsplit(g$colors[[i]], ',', fixed = TRUE)[[1]]
    expect_true(length(v) >= 9L && all(grepl('^#[0-9A-F]{6}$', v)), info = g$id[[i]])
  }
  expect_identical(list_gradients('diverging')$id, g$id[g$kind == 'diverging'])
  expect_error(list_gradients('qualitative'), '`kind`', class = 'mieco_input_error')
  # rbiom's colours, as rbiom has them.
  expect_identical(strsplit(g$colors[g$id == 'roma'], ',')[[1]][c(1, 9)], c('#7E1900', '#1A3399'))

  # A name (any case), reversed with "-", or colours; the defaults are the
  # colours they were.
  ab <- function (...) { grDevices::pdf(NULL); on.exit(grDevices::dev.off()); plot_abundance(matrix(1:12, 4), clust = 'none', ...)$col }
  expect_identical(ab(col = 'Roma')[c(1L, 64L)], ab(col = '-roma')[c(64L, 1L)])
  expect_identical(ab(norm = 'clr', pseudocount = 1), grDevices::hcl.colors(65, 'Blue-Red 3'))
  expect_identical(ab(), grDevices::hcl.colors(64, 'YlOrRd', rev = TRUE))
  expect_identical(ab(col = '-bluered'), rev(grDevices::hcl.colors(64, 'Blue-Red 3')))
  expect_identical(length(ab(col = 'vik', norm = 'clr', pseudocount = 1)), 65L)
  expect_identical(ab(col = c('white', 'black')), c('white', 'black'))
  expect_error(ab(col = 'nope'), 'gradient', class = 'mieco_input_error')

  # The plots take them.
  set.seed(1)
  cts  <- matrix(stats::rpois(20 * 8, 10), 20, 8, dimnames = list(paste0('S', 1:20), paste0('F', 1:8)))
  meta <- data.frame(row.names = rownames(cts), grp = rep(c('a', 'b'), 10), x = seq_len(20), stringsAsFactors = FALSE)
  grDevices::pdf(NULL)
  d <- bray(cts)
  expect_identical(plot_heatmap(d, col = 'davos'), d)
  expect_identical(plot_heatmap(d, col = '-davos'), d)
  expect_error(plot_heatmap(d, col = 'nope'), 'gradient', class = 'mieco_input_error')
  expect_silent(plot_abundance(cts, col = 'lajolla'))
  expect_silent(plot_abundance(cts, norm = 'clr', col = 'vik'))
  ca <- suppressMessages(cross_assoc(cts[, 1:4], meta['x']))
  expect_identical(plot_heatmap(ca, col = 'roma'), ca)
  rf <- suppressMessages(random_forest(cts, 'grp', meta, n_trees = 20, n_folds = 2))
  expect_identical(plot_heatmap(rf, col = 'reds'), rf)
  expect_identical(plot_scatter(pcoa(d), groups = 'x', data = meta, col = 'batlow'), pcoa(d))
  grDevices::dev.off()
  expect_identical(mieco_check('plot_heatmap', list(col = 'Roma'), kind = 'dist'), list(col = 'roma'))
  expect_error(mieco_check('plot_heatmap', list(col = 'nope'), kind = 'dist'), class = 'mieco_input_error')
  for (k in c('cross_assoc', 'ancombc_pairwise', 'ancombc_dunnett', 'random_forest', 'indicator_species'))
    expect_identical(Filter(function (p) p$name == 'col', mieco_schema('plot_heatmap')$kinds[[k]]$args)[[1]]$from, 'gradients', info = k)
  for (fn in c('plot_detection', 'plot_groups'))
    expect_identical(Filter(function (p) p$name == 'col', mieco_schema(fn)$kinds$core_features$args)[[1]]$from, 'gradients', info = fn)

#})

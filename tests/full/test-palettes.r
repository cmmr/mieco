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
  expect_identical(gradient_ramp('Roma'), rev(gradient_ramp('-roma')))
  expect_identical(scale_colors(NULL, 65L, 'diverging'), grDevices::hcl.colors(65, 'Blue-Red 3'))
  expect_identical(scale_colors(NULL, 64L, 'sequential'), grDevices::hcl.colors(64, 'YlOrRd', rev = TRUE))
  expect_identical(scale_colors('-bluered', 65L), rev(grDevices::hcl.colors(65, 'Blue-Red 3')))
  expect_identical(length(scale_colors('vik', 65L)), 65L)
  expect_identical(scale_colors(c('white', 'black'), 65L), c('white', 'black'))
  expect_error(scale_colors('nope', 65L), 'gradient', class = 'mieco_input_error')

  # The plots take them.
  set.seed(1)
  cts  <- matrix(stats::rpois(20 * 8, 10), 20, 8, dimnames = list(paste0('S', 1:20), paste0('F', 1:8)))
  meta <- data.frame(row.names = rownames(cts), grp = rep(c('a', 'b'), 10), x = seq_len(20), stringsAsFactors = FALSE)
  grDevices::pdf(NULL)
  d <- bray(cts)
  expect_identical(plot_heatmap(d, colors = 'davos'), d)
  expect_identical(plot_heatmap(d, colors = '-davos'), d)
  expect_error(plot_heatmap(d, colors = 'nope'), 'gradient', class = 'mieco_input_error')
  expect_silent(plot_abundance(cts, colors = 'lajolla'))
  expect_silent(plot_abundance(cts, norm = 'clr', colors = 'vik'))
  ca <- suppressMessages(cross_assoc(cts[, 1:4], meta['x']))
  expect_identical(plot_heatmap(ca, colors = 'roma'), ca)
  rf <- suppressMessages(random_forest(cts, 'grp', meta, n_trees = 20, n_folds = 2))
  expect_identical(plot_heatmap(rf, colors = 'reds'), rf)
  plot_tree(mieco::ex_tree, values = stats::setNames(seq_along(mieco::ex_tree$tip.label), mieco::ex_tree$tip.label) - 3, colors = 'cork')
  expect_identical(plot_scatter(pcoa(d), groups = 'x', data = meta, colors = 'batlow'), pcoa(d))
  grDevices::dev.off()

  # The schema: the scale's `colors` is a choice from the registry
  # "gradients", each with its kind and colours (for a menu of previews).
  a <- Filter(function (p) p$name == 'colors', mieco_schema('plot_heatmap')$kinds$dist$args)[[1]]
  expect_identical(a$from, 'gradients')
  ch <- a$choices[[which(vapply(a$choices, `[[`, '', 'id') == 'roma')]]
  expect_identical(ch$kind, 'diverging')
  expect_true(is.character(ch$colors) && length(ch$colors) == 9L)
  expect_identical(mieco_check('plot_heatmap', list(colors = 'Roma'), kind = 'dist'), list(colors = 'roma'))
  expect_error(mieco_check('plot_heatmap', list(colors = 'nope'), kind = 'dist'), class = 'mieco_input_error')
  for (fn in c('plot_abundance', 'plot_tree'))
    expect_identical(Filter(function (p) p$name == 'colors', mieco_schema(fn)$params)[[1]]$from, 'gradients', info = fn)
  for (k in c('cross_assoc', 'ancombc_pairwise', 'ancombc_dunnett', 'random_forest', 'indicator_species'))
    expect_identical(Filter(function (p) p$name == 'colors', mieco_schema('plot_heatmap')$kinds[[k]]$args)[[1]]$from, 'gradients', info = k)
  for (fn in c('plot_detection', 'plot_groups'))
    expect_identical(Filter(function (p) p$name == 'colors', mieco_schema(fn)$kinds$core_features$args)[[1]]$from, 'gradients', info = fn)

#})

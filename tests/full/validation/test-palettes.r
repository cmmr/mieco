# (Validation tier. The build tier's tests/full/build/test-palettes.r has the rest.)

#test_that("named colour gradients for continuous scales", {

  # The gradients: rbiom's and atima v2's, and mieco's defaults first.

  # The plots take them.
  set.seed(1)
  grDevices::pdf(NULL)
  grDevices::dev.off()

  # The schema: the scale's `col` is a choice from the registry
  # "gradients", each with its kind and colours (for a menu of previews).
  a <- Filter(function (p) p$name == 'col', mieco_schema('plot_heatmap')$kinds$dist$args)[[1]]
  expect_identical(a$from, 'gradients')
  ch <- a$choices[[which(vapply(a$choices, `[[`, '', 'id') == 'roma')]]
  expect_identical(ch$kind, 'diverging')
  expect_true(is.character(ch$colors) && length(ch$colors) == 9L)
  for (fn in c('plot_abundance', 'plot_tree'))
    expect_identical(Filter(function (p) p$name == 'col', mieco_schema(fn)$params)[[1]]$from, 'gradients', info = fn)

#})

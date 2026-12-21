# (Validation tier. The build tier's tests/full/build/test-ord_biplot.r has the rest.)

#test_that("ord_biplot", {

  # ord_biplot(): features regressed on an ordination's axes; the arrows
  # of plot_scatter(arrows =).


  set.seed(2)


  # -----------------------------------------------------------------------
  # Drawn: plot(ord, arrows = ).
  # -----------------------------------------------------------------------


  grDevices::pdf(NULL)
  grDevices::dev.off()


  # -----------------------------------------------------------------------
  # The schema: plot_scatter()'s `arrows` of an ordination.
  # -----------------------------------------------------------------------

  sa <- mieco_schema('plot_scatter')$kinds$ord$args
  ar <- sa[[which(vapply(sa, `[[`, '', 'name') == 'arrows')]]
  expect_identical(ar$type, 'result')
  expect_identical(ar$made_by, 'ord_biplot')
  expect_true(isTRUE(ar$r_only))
  expect_true('pcoa' %in% ar$methods && !'tsne' %in% ar$methods)

#})

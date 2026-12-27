# (Validation tier. The build tier's tests/full/build/test-plot_layout.r has the rest.)

#test_that("plot layout", {

  # Plots in panels. ====

  # Every plot that fits its labels draws without warnings, four to a page,
  # at three sizes.
  set.seed(1)
  n      <- 24
  site   <- rep(c('Anterior nares', 'Buccal mucosa', 'Mid vagina', 'Saliva'), each = 6)
  counts <- matrix(rpois(n * 12, 20), n, 12, dimnames = list(paste0('S', 1:n), paste('Feature', 1:12)))
  counts[1:6, 1:3] <- counts[1:6, 1:3] * 10
  md     <- data.frame(site = site, age = seq(20, 66, by = 2), row.names = rownames(counts))
  adv    <- alpha_div(counts, 'shannon')
  kw     <- alpha_kruskal(adv, 'site', md, pairwise = TRUE, cpus = 1L)
  ord    <- pcoa(bray(counts, cpus = 1L), cpus = 1L)

  draws <- list(
    box        = function () plot(kw),
    box_las    = function () plot(kw, las = 2, main = 'A main title long enough to wrap twice over'),
    forest     = function () plot(kw, type = 'forest'),
    scatter    = function () plot(alpha_cor(adv, 'age', md, cpus = 1L)),
    strip      = function () plot(lda(counts[1:12, 1:3], site[1:12])),
    ord        = function () plot(ord, 'site', md),
    ord_fn     = function () plot_scatter(ord, 'site', md),
    forest_fn  = function () plot_forest(kw),
    dist       = function () plot(bray(counts, cpus = 1L), 'site', md),
    comp       = function () plot_composition(counts, md$site, cpus = 1L),
    abund      = function () plot_abundance(counts, md$site, cpus = 1L),
    rf         = function () plot(random_forest(counts, site, n_trees = 20L, seed = 1L, cpus = 1L), type = 'heatmap') )

  # (The heatmaps' fixed parts don't fit panels of 2 x 1.5 inches.)
  heat <- c('dist', 'comp', 'abund')
  for (sz in list(c(4, 3), c(7, 5), c(10, 7))) {
    grDevices::pdf(NULL, width = sz[[1]], height = sz[[2]])
    graphics::par(mfrow = c(2, 2))
    for (nm in names(draws))
      if (sz[[1]] > 4 || !nm %in% heat)
        expect_silent(draws[[nm]](), info = paste(nm, sz[[1]]))
    grDevices::dev.off()
  }

#})

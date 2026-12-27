# (Build tier. The validation tier's tests/full/validation/test-plot_layout.r has the rest.)

#test_that("plot layout", {

  # The margins that the core sizes to what is in them, and labels that are never dropped:
  # read from the figures.
  source('../figure_parts.r', local = TRUE)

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

  # layout() too.
  grDevices::pdf(NULL, width = 7, height = 5)
  expect_silent(plot(kw))
  expect_silent(plot(kw, type = 'forest'))
  expect_silent(plot(ord, 'site', md))
  grDevices::dev.off()

  # The box plot's labels are drawn whole and level when they fit.
  grDevices::pdf(NULL, width = 10, height = 7)
  plot(kw)
  expect_true(graphics::par('mai')[[1]] < 1.2)
  grDevices::dev.off()

  # Margins. ====

  mai  <- function (..., w = 7, h = 5) figure_of(kw, 'box', ..., w = w, h = h)$panels[[1L]]$margins
  line <- 0.2
  a    <- mai(main = '', sub = '', caption = '', xlab = '', ylab = '')
  # Each piece of text widens its margin, by about its size.
  expect_true(mai(main = '', sub = '', caption = '', xlab = '')[[2]] > a[[2]])
  t1 <- mai(main = 'A title', sub = '', caption = '', xlab = '', ylab = '')
  expect_true(t1[[3]] > a[[3]])
  long <- paste(rep('A long title', 8), collapse = ' ')
  t2 <- mai(main = long, sub = '', caption = '', xlab = '', ylab = '')
  expect_true(t2[[3]] > t1[[3]] + 0.9 * line)
  expect_true(grepl('\n', figure_marks(figure_of(kw, 'box', main = long, w = 7, h = 5), 'title')[[1L]]$label, fixed = TRUE))
  # The subtitle goes under the title, the caption under the x axis title.
  b <- mai(main = 'A title', sub = 'sub', caption = '', xlab = '', ylab = '')
  expect_true(b[[3]] > t1[[3]] + 0.8 * line)
  expect_equal(b[[1]], a[[1]])
  b <- mai(main = '', sub = '', caption = 'note', xlab = 'x', ylab = '')
  expect_true(b[[1]] > a[[1]] + 1.5 * line)
  expect_equal(b[[3]], a[[3]])
  f <- figure_of(kw, 'box', main = 'T', sub = 'S', caption = 'C', xlab = 'x', w = 7, h = 5)
  y <- function (role) figure_marks(f, role)[[1L]]$y
  expect_true(y('title') > y('subtitle') && y('subtitle') > 5 - f$panels[[1L]]$margins[[3L]])
  expect_true(y('caption') < y('x-title') && y('x-title') < f$panels[[1L]]$margins[[1L]])

  # ann = FALSE and xaxt = "n" leave out what they say.
  expect_null(figure_text('title', kw, 'box', main = 'm', ann = FALSE))
  expect_null(figure_text('x-title', kw, 'box', xlab = 'x', ann = FALSE))
  expect_true(mai(xaxt = 'n')[[1]] < mai()[[1]])

  # A figure too small for its text keeps some plot.
  b <- mai(main = 'A title', sub = 'sub', caption = 'c', w = 1.5, h = 1.2)
  expect_true(sum(b[c(2, 4)]) < 1.5 && sum(b[c(1, 3)]) < 1.2)

  # The names of the groups are all there, whatever the width.
  for (w in c(10, 7, 4, 2.5)) {
    all <- unlist(lapply(figure_marks(figure_of(kw, 'box', w = w, h = 5)), function (m) c(m$label, m$labels)))
    expect_true(all(unique(site) %in% gsub('\n', ' ', all, fixed = TRUE)), info = w)
  }

#})

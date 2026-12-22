# (Build tier. The validation tier's tests/full/validation/test-plot_layout.r has the rest.)

#test_that("plot layout", {

  # The helpers that fit labels and size margins (R/plot_layout.r), and the
  # plots that use them, on a null device.

  grDevices::pdf(NULL, width = 7, height = 5)

  fit_labels <- mieco:::plot_fit_labels
  fit_text   <- mieco:::plot_fit_text
  slots      <- mieco:::plot_slots
  text_w     <- mieco:::plot_text_w
  line_h     <- mieco:::plot_line_h
  sites      <- c('Anterior nares', 'Buccal mucosa', 'Mid vagina', 'Saliva', 'Stool')


  # Labels. ====

  # Level, when every label fits its slot.
  f <- fit_labels(sites, 2)
  expect_identical(f$srt, 0)
  expect_identical(f$labels, sites)
  expect_equal(f$cex, 1)
  expect_equal(f$height, line_h(1))

  # Wrapped onto two lines, only those that need it.
  w <- max(text_w(c('Anterior', 'nares', 'Buccal', 'mucosa'))) + 0.3
  f <- fit_labels(sites, w)
  expect_identical(f$srt, 0)
  expect_identical(f$labels[1:2], c('Anterior\nnares', 'Buccal\nmucosa'))
  expect_identical(f$labels[4:5], c('Saliva', 'Stool'))
  expect_equal(f$height, 2 * line_h(1))

  # At 45 degrees when a word is too wide to wrap; at 90 when even that
  # doesn't fit; smaller when nothing does; never dropped.
  f <- fit_labels(c('Lactobacillus', 'Streptococcus'), 0.5)
  expect_identical(f$srt, 45)
  expect_true(all(f$left > f$right))
  f <- fit_labels(c('Lactobacillus', 'Streptococcus'), 0.3)
  expect_identical(f$srt, 90)
  expect_equal(f$height, max(text_w(c('Lactobacillus', 'Streptococcus'))))
  f <- fit_labels(c('Lactobacillus', 'Streptococcus'), 0.12)
  expect_identical(f$srt, 90)
  expect_true(f$cex < 1 && f$cex >= 0.5)
  f <- fit_labels(c('Lactobacillus', 'Streptococcus'), 0.01)
  expect_identical(f$cex, 0.5)
  expect_identical(f$labels, c('Lactobacillus', 'Streptococcus'))

  # A height limit shrinks the labels instead.
  f <- fit_labels(c('Lactobacillus', 'Streptococcus'), 0.5, max_h = 0.6)
  expect_true(f$height <= 0.6 && f$cex < 1)

  # Slots of their own (group widths); NA labels; none.
  f <- fit_labels(c('a', NA), c(1, 0.01))
  expect_identical(f$labels, c('a', 'NA'))
  expect_identical(fit_labels(character(0), 1)$height, 0)

  # The room between neighbours' centres, in inches.
  expect_equal(slots(1:3, c(0.5, 3.5), 3), c(1, 1, 1))
  expect_equal(slots(1, c(0, 2), 3), 3)

  # Text wrapped at spaces to a width, as evenly as it can.
  s <- 'Kruskal-Wallis Test of Lactobacillus in the Mid vagina samples'
  expect_identical(fit_text(s, 100), s)
  for (w in c(1, 2, 3)) {
    out <- fit_text(s, w)
    expect_identical(gsub('\n', ' ', out, fixed = TRUE), s)
    lines <- strsplit(out, '\n', fixed = TRUE)[[1]]
    expect_true(all(text_w(lines) <= w | !grepl(' ', lines, fixed = TRUE)))
    expect_true(length(lines) > 1)
  }
  expect_identical(fit_text('Supercalifragilistic', 0.2), 'Supercalifragilistic')
  expect_null(fit_text(NULL, 1))

  # y labels shrink to their spacing.
  y <- mieco:::plot_fit_ylabels(sites, 1)
  expect_equal(y$cex, 1)
  y <- mieco:::plot_fit_ylabels(sites, 0.1)
  expect_true(y$cex < 1)
  expect_equal(y$width, max(text_w(sites, y$cex)))


  # Margins. ====

  frame <- function (...) {
    fr <- mieco:::plot_frame(...)
    list(fr = fr, mai = graphics::par('mai'))
  }

  # Each piece of text widens its margin, by about its size.
  a <- frame(ylim = c(0, 1))
  b <- frame(ylim = c(0, 1), ylab = 'y')
  expect_true(b$mai[[2]] > a$mai[[2]])
  b <- frame(ylim = c(0, 1), main = 'A title')
  expect_true(b$mai[[3]] > a$mai[[3]])
  b <- frame(ylim = c(0, 1), main = paste(rep('A long title', 8), collapse = ' '))
  expect_true(grepl('\n', b$fr$main, fixed = TRUE))
  expect_true(b$mai[[3]] > frame(ylim = c(0, 1), main = 'A title')$mai[[3]])
  # The subtitle goes under the title, the caption under the x axis title.
  b <- frame(ylim = c(0, 1), main = 'A title', sub = 'sub')
  expect_true(b$mai[[3]] > frame(ylim = c(0, 1), main = 'A title')$mai[[3]] + line_h(1))
  expect_equal(b$mai[[1]], a$mai[[1]])
  b <- frame(ylim = c(0, 1), xlab = 'x', caption = 'note')
  expect_true(b$mai[[1]] > a$mai[[1]] + line_h(1) + line_h(0.8))
  expect_equal(b$mai[[3]], a$mai[[3]])
  b <- frame(ylim = c(0, 1), caption = 'note', args = list(ann = FALSE))
  expect_null(b$fr$caption)
  b <- frame(ylim = c(0, 1e6), args = list(las = 1))
  expect_true(b$mai[[2]] > frame(ylim = c(0, 1), args = list(las = 1))$mai[[2]])

  # Category labels: their height below; a legend's room at the right.
  b <- frame(xlim = c(0.5, 5.5), xcat = list(at = 1:5, labels = sites))
  expect_equal(b$mai[[1]] - a$mai[[1]], b$fr$xfit$height - line_h(1), tolerance = 1e-6)
  b <- frame(right = 1.5)
  expect_equal(b$mai[[4]] - a$mai[[4]], 1.5)

  # ann = FALSE and xaxt = "n" leave out what they say.
  b <- frame(main = 'm', xlab = 'x', args = list(ann = FALSE))
  expect_null(b$fr$main)
  expect_null(b$fr$xlab)
  b <- frame(xcat = list(at = 1:2, labels = 1:2), args = list(xaxt = 'n'))
  expect_null(b$fr$xcat)

  # A figure too small for its text keeps some plot.
  grDevices::pdf(NULL, width = 1.5, height = 1.2)
  b <- frame(main = 'A title', xlab = 'x', ylab = 'y', sub = 'sub', caption = 'c', ylim = c(0, 1))
  expect_true(sum(b$mai[c(2, 4)]) < 1.5 && sum(b$mai[c(1, 3)]) < 1.2)
  grDevices::dev.off()


  # Where plot_do() draws the subtitle and caption: the subtitle between
  # the plot and the title, the caption below the plot; with a frame or
  # without, and never passing `caption` to the plotting function.
  drawn <- function (...) {
    grDevices::pdf(NULL, width = 6, height = 5)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    mieco:::plot_do(...)
    usr <- graphics::par('usr')
    out <- list(usr = usr)
    for (cl in grDevices::recordPlot()[[1]]) {
      a <- cl[[2]]
      if (identical(a[[1]]$name, 'C_text') && is.character(a[[3]]))
        out[[a[[3]][[1]]]] <- a[[2]]$y[[1]]
      if (identical(a[[1]]$name, 'C_title') && is.character(a[[2]]) && nzchar(a[[2]]))
        out$title <- a[[2]]
    }
    out
  }
  defs <- list(main = 'The title', sub = 'S = 1', caption = 'A note', xlab = 'x', ylab = 'y')
  for (fr in c(FALSE, TRUE)) {
    expect_silent(d <- drawn(graphics::plot.default, list(1:3), defs, frame = fr))
    expect_true(d[['S = 1']] > d$usr[[4]], info = fr)
    expect_true(d[['A note']] < d$usr[[3]], info = fr)
    if (fr) expect_true(d[['The title']] > d[['S = 1']])
    else    expect_identical(d$title, 'The title')
    # The user's own replace them; '' removes them.
    d <- drawn(graphics::plot.default, list(1:3, sub = 'Mine', caption = ''), defs, frame = fr)
    expect_true(d[['Mine']] > d$usr[[4]], info = fr)
    expect_null(d[['A note']], info = fr)
  }


  # Brackets of the box plot. ====

  pairs <- data.frame(
    group1 = c('a', 'c', 'a'), group2 = c('b', 'd', 'd'),
    p = c(0.01, 0.2, 0.5), stringsAsFactors = FALSE )
  br <- mieco:::alpha_bracket_layout(pairs, c('a', 'b', 'c', 'd'), 5, 4)
  # a-b and c-d don't overlap, so share the bottom level; a-d goes above.
  lv <- function (a, b) br$pairs$level[br$pairs$x1 == a & br$pairs$x2 == b]
  expect_identical(c(lv(1, 2), lv(3, 4), lv(1, 4)), c(1L, 1L, 2L))
  expect_false(br$squeezed)
  expect_equal(br$height, br$gap + 2 * br$step)
  # A short plot shrinks the labels, then squeezes the levels.
  br <- mieco:::alpha_bracket_layout(pairs, c('a', 'b', 'c', 'd'), 5, 0.3)
  expect_true(br$squeezed)
  expect_true(br$height <= 0.6 * 0.3 + 1e-9)
  expect_identical(nrow(mieco:::alpha_bracket_layout(NULL, 'a', 1, 1)$pairs), 0L)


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

  # The helpers' corners. ====

  grDevices::pdf(NULL, width = 7, height = 5)
  expect_identical(plot_text_w(character(0)), numeric(0))
  expect_identical(plot_n_lines(character(0)), integer(0))
  expect_identical(strsplit(plot_fit_text('short\nA line of several words to wrap here', 1.5), '\n')[[1]][1], 'short')
  expect_equal(plot_fit_ylabels('a', numeric(0))$cex, 1)
  expect_true(plot_fit_ylabels(c('a', 'b'), 0.05)$cex < 1)
  expect_identical(plot_text_par(list(cex.main = 2), 'main')$cex, 2)
  expect_identical(plot_tick_w(1), 0)
  expect_true(plot_tick_w(c(1, 1000), log = TRUE) > 0)
  expect_identical(plot_heads_h(NULL, 'a', NULL, list(cex = 1), 0.2), plot_line_h(1))
  expect_identical(plot_title_room(list(main = 'a'), list(ann = FALSE)), list())
  expect_null(plot_top_text('a', 'b', 5, list(ann = FALSE))$main)

  # Labels on every side, level, at 45 and at 90 degrees; none.
  graphics::plot(1:3)
  expect_null(plot_draw_labels(1, numeric(0), list()))
  expect_null(plot_axis(1, numeric(0), character(0)))
  for (side in 1:4) for (srt in c(0, 45, 90))
    plot_draw_labels(side, 1:3, list(labels = c('a', 'b', 'c'), srt = srt, cex = 1))
  expect_identical(plot_cell_cex('', 2, 2, 1), 1)
  expect_null(plot_title_left(list(main = 'a'), list(ann = FALSE)))

  # Frames with category axes in their own type, a log axis, wide labels
  # that push the left margin, and limits given.
  fr <- plot_frame(
    main = 'T', ylab = 'Y', xcat = list(at = 1:2, labels = c('A very long label indeed', 'B'), font = 2, cex = 0.8),
    ycat = list(at = 1:3, labels = c('a', 'b', 'c'), font = 3), xlim = c(0, 3) )
  graphics::plot.window(c(0, 3), c(0, 4))
  plot_annotate(fr)
  expect_identical(fr$xcat$font, 2)
  fr <- plot_frame(xlab = 'X', xlim = c(1, 1000), log = 'x', args = list(las = 2))
  expect_true(fr$xtick_h > 0)
  # The same through plot_do(), whose `log` is read where the tick labels lie
  # across the axis: with one, and without.
  plot_do(graphics::plot, list(c(1, 1000), c(1, 2), log = 'x', las = 2), list(), frame = TRUE)
  plot_do(graphics::plot, list(c(1, 1000), c(1, 2), las = 2), list(), frame = TRUE)
  graphics::par(mai = c(1, 1, 1, 1))
  fr <- plot_frame(xcat = list(at = 1:12, labels = c('Lactobacillus crispatus group', paste0('Taxon', 2:12))), ylab = 'Y')
  expect_identical(fr$xfit$srt, 45)
  fr <- plot_frame(xcat = list(at = 1:12, labels = c('Lactobacillus crispatus group', paste0('Taxon', 2:12))))
  expect_true(graphics::par('mai')[[2]] > 1)
  fr <- plot_frame(ylim = c(0, 10), args = list(las = 1, xaxt = 'n'))
  expect_false(fr$xaxis)
  fr <- plot_frame(args = list(yaxt = 'n'))
  expect_false(fr$yaxis)
  grDevices::dev.off()

  # plot_do() and the legends (R/plot.r). ====

  grDevices::pdf(NULL, width = 7, height = 5)
  leg <- plot_legend_spec('bottom', c('a', 'b'), fill = c('red', 'blue'))
  expect_true(is.na(leg$keys$border))
  expect_identical(plot_legend_spec('right', 'a', fill = 'red', border = 'black')$keys$border, 'black')
  plot_do(graphics::plot, list(c(1, 10), c(2, 3), log = 'x'), list(main = 'M'), frame = TRUE, legend = leg)
  expect_identical(graphics::par('xlog'), TRUE)
  # The axes' ranges from the call's unnamed arguments.
  expect_identical(plot_lim(list(1:3, c(5, 9)), 'y'), c(5, 9))
  expect_identical(plot_lim(list(c(2, 4)), 'y'), c(2, 4))
  expect_identical(plot_lim(list(x = 1), 'x'), NULL)
  expect_identical(plot_lim(list(NA_real_), 'x'), NULL)
  expect_null(plot_spread_labels(numeric(0), numeric(0), character(0), 1))
  # Several panels, with the legend below them.
  f <- function () {
    plot_legend_outer_reserve(leg)
    graphics::plot(1)
    plot_legend_outer_draw(leg)
    graphics::par('omi')[[1]]
  }
  expect_true(f() > 0)
  expect_identical(graphics::par('omi')[[1]], 0)
  grDevices::dev.off()
  expect_error(plot_curve_x(c(0, 0), NULL, 'log', 'f'), '`x` has no values to draw on this axis.', fixed = TRUE)

#})

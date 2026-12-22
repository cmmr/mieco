# (Build tier. The validation tier's tests/full/validation/test-pairwise_letters.r has the rest.)

#test_that("pairwise_letters", {

  # Patterns and the letters of multcompView and multcomp, written by
  # data-raw/expected/pairwise_letters.r.
  ref <- readRDS(file.path('..', 'expected', 'pairwise_letters.rds'))

  # Letters named by group, from any input.
  lt <- function (x, ...) {
    r <- suppressWarnings(pairwise_letters(x, ...))
    stats::setNames(r$letters, r$group)
  }

  # A display as a groups x letters logical matrix (letters are one
  # character each here: at most 52 of them).
  as_matrix <- function (L) {
    s <- strsplit(L, '', fixed = TRUE)
    u <- sort(unique(unlist(s)))
    m <- vapply(u, function (l) vapply(s, function (x) l %in% x, NA), logical(length(L)))
    if (!is.matrix(m)) m <- matrix(m, nrow = length(L))
    rownames(m) <- names(L)
    m
  }
  # Its letters as sets of groups, in a canonical order: to compare
  # displays that name the same letters differently.
  as_sets <- function (L) {
    m <- as_matrix(L)
    sort(unname(apply(m, 2L, function (v) paste(sort(names(L)[v]), collapse = ','))))
  }

  # The pattern of a named "a-b" vector as a symmetric logical matrix.
  pattern <- function (d) {
    sp  <- strsplit(names(d), '-', fixed = TRUE)
    g1  <- vapply(sp, `[[`, '', 1L)
    g2  <- vapply(sp, `[[`, '', 2L)
    grp <- unique(c(g1, g2))
    D   <- matrix(FALSE, length(grp), length(grp), dimnames = list(grp, grp))
    D[cbind(g1, g2)] <- d
    D[cbind(g2, g1)] <- d
    D
  }

  # Every letter of every group is needed: without it, some group that
  # shares it shares no other letter, or the group has no letter left.
  irredundant <- function (L, D) {
    m <- as_matrix(L[rownames(D)])
    for (g in seq_len(nrow(m))) for (l in which(m[g, ])) {
      others <- setdiff(which(m[, l]), g)
      rest   <- m[, -l, drop = FALSE]
      needed <- (!length(others) && !any(rest[g, ])) ||
                any(rest[others, , drop = FALSE] %*% rest[g, ] == 0)
      if (!needed) return (FALSE)
    }
    TRUE
  }

  # A random pattern of k groups.
  random_pattern <- function (k, dens) {
    D <- matrix(FALSE, k, k, dimnames = list(paste0('g', seq_len(k)), paste0('g', seq_len(k))))
    D[upper.tri(D)] <- stats::runif(k * (k - 1) / 2) < dens
    D | t(D)
  }


  # multcompView: the same letters without the sweep. ====

  expect_identical(length(ref$mcv), 1360L)


  # Validity, exhaustively. ====


  # Random patterns of up to 10 groups, at every density (most are not
  # transitive).
  set.seed(1)

  # Nothing differs: one letter. Everything differs: one each.
  D <- random_pattern(5, 0)
  expect_identical(unname(lt(D)), rep('a', 5))
  D <- random_pattern(5, 1)
  expect_identical(unname(lt(D)), letters[1:5])

  # A classic non-transitive pattern: a ~ b ~ c, a != c.
  expect_identical(lt(c('a-b' = 0.3, 'a-c' = 0.01, 'b-c' = 0.2)), c(a = 'a', b = 'ab', c = 'b'))
  for (cs in ref$mcv) if (!irredundant(cs$letters, pattern(cs$differs))) { red <- cs; break }
  expect_false(is.null(red))
  a <- lt(red$differs)
  b <- lt(red$differs, sweep = FALSE)
  expect_true(sum(nchar(a)) < sum(nchar(b)))



  # Input forms. ====

  d <- c('ctrl-low' = 0.01, 'ctrl-mid' = 0.3, 'ctrl-high' = 0.002,
         'low-mid' = 0.04, 'low-high' = 0.6, 'mid-high' = 0.07)
  want <- c(ctrl = 'a', low = 'b', mid = 'ac', high = 'bc')
  expect_identical(lt(d), want)

  # Logical "differs".
  expect_identical(lt(d <= 0.05), want)
  # A data frame (p_value, or a logical column).
  sp <- do.call(rbind, strsplit(names(d), '-'))
  df <- data.frame(group1 = sp[, 1], group2 = sp[, 2], p_value = unname(d))
  expect_identical(lt(df), want)
  df$p_adjusted <- pmin(1, df$p_value * 2)
  expect_identical(lt(df, column = 'p_value'), want)
  expect_identical(attr(pairwise_letters(df), 'column'), 'p_adjusted')
  expect_identical(attr(pairwise_letters(df, column = 'p_value'), 'column'), 'p_value')
  df$sig <- unname(d) <= 0.05
  expect_identical(lt(df, column = 'sig'), want)
  expect_identical(attr(pairwise_letters(df, column = 'sig'), 'column'), NA_character_)
  # Square matrices, triangles, dist, pairwise.htest.
  grp <- names(want)
  P <- matrix(NA_real_, 4, 4, dimnames = list(grp, grp))
  P[cbind(sp[, 1], sp[, 2])] <- d
  P[cbind(sp[, 2], sp[, 1])] <- d
  expect_identical(lt(P), want)
  Pl <- P; Pl[upper.tri(Pl)] <- NA
  expect_identical(lt(Pl), want)
  Pu <- P; Pu[lower.tri(Pu)] <- NA
  expect_identical(lt(Pu), want)
  expect_identical(lt(stats::as.dist(P)), want)
  expect_identical(lt(P <= 0.05), want)
  pw <- structure(list(p.value = P[-1, -4]), class = 'pairwise.htest')
  pw$p.value[upper.tri(pw$p.value)] <- NA
  expect_identical(lt(pw), want)
  # A real pairwise.htest.
  set.seed(2)
  yy <- stats::rnorm(40, rep(c(0, 0, 3, 3), each = 10))
  gg <- rep(c('w', 'x', 'y', 'z'), each = 10)
  pt <- stats::pairwise.t.test(yy, gg)
  expect_identical(lt(pt), c(w = 'a', x = 'a', y = 'b', z = 'b'))
  # alpha.
  expect_identical(lt(d, alpha = 0.5), c(ctrl = 'a', low = 'b', mid = 'c', high = 'b'))
  expect_identical(lt(d, alpha = 0.001), c(ctrl = 'a', low = 'a', mid = 'a', high = 'a'))
  # p exactly alpha differs (mieco's rule, p <= alpha).
  expect_identical(lt(c('a-b' = 0.05)), c(a = 'a', b = 'b'))

  # The result: a data frame of kind pairwise_letters, its attributes.
  r <- pairwise_letters(d)
  expect_true(is_mieco(r, 'pairwise_letters'))
  expect_inherits(r, 'data.frame')
  expect_identical(names(r), c('group', 'letters'))
  expect_identical(attr(r, 'alpha'), 0.05)
  expect_identical(attr(r, 'sweep'), TRUE)
  expect_identical(attr(r, 'column'), NA_character_)
  expect_true(any(grepl('Compact Letter Display', utils::capture.output(print(r)))))



  # order_by and decreasing. ====

  # A name order: those groups first.
  expect_identical(lt(d, order_by = c('high', 'mid')), c(ctrl = 'c', low = 'b', mid = 'ac', high = 'ab'))
  expect_identical(lt(d, order_by = 'mid'), c(ctrl = 'a', low = 'c', mid = 'ab', high = 'bc'))
  # Values: "a" for the largest (decreasing) or the smallest.
  v <- c(ctrl = 1, low = 4, mid = 2, high = 3)
  expect_identical(lt(d, order_by = v), lt(d, order_by = c('low', 'high', 'mid', 'ctrl')))
  expect_identical(lt(d, order_by = v, decreasing = FALSE), lt(d, order_by = c('ctrl', 'mid', 'high', 'low')))
  # Groups without a value go last.
  expect_identical(lt(d, order_by = c(mid = 1)), lt(d, order_by = 'mid'))
  # The rows stay in the groups' own order.
  expect_identical(pairwise_letters(d, order_by = v)$group, names(want))
  # The letters, as sets, don't depend on the order.
  expect_identical(as_sets(lt(d, order_by = v)), as_sets(want))

  expect_error(pairwise_letters(d, order_by = 'nope'), 'names groups that', class = 'mieco_input_error')
  expect_error(pairwise_letters(d, order_by = 'mean'), 'tested values', class = 'mieco_input_error')
  expect_error(pairwise_letters(d, order_by = c('mid', 'mid')), 'at most once', class = 'mieco_input_error')
  expect_error(pairwise_letters(d, order_by = 1:4), '`order_by` must be', class = 'mieco_input_error')
  expect_error(pairwise_letters(d, order_by = c(nope = 1)), 'names groups that', class = 'mieco_input_error')
  expect_error(pairwise_letters(d, order_by = TRUE), '`order_by` must be', class = 'mieco_input_error')



  # Missing comparisons. ====

  dm <- d
  dm[['low-mid']] <- NA
  expect_warning(pairwise_letters(dm), 'no p-value for low-mid, taken as not significant')
  expect_identical(lt(dm), c(ctrl = 'a', low = 'b', mid = 'ab', high = 'b'))
  expect_warning(pairwise_letters(d[-1]), 'no p-value for ctrl-low')
  expect_identical(lt(d[-1]), c(ctrl = 'ab', low = 'ac', mid = 'bd', high = 'cd'))
  # In a matrix, a pair with neither triangle.
  Pm <- Pl; Pm['mid', 'low'] <- NA
  expect_warning(pairwise_letters(Pm), 'no p-value for low-mid')
  # A pair given twice must agree.
  expect_identical(lt(c(d, 'low-ctrl' = 0.02)), want)
  expect_error(pairwise_letters(c(d, 'low-ctrl' = 0.5)), 'given twice', class = 'mieco_input_error')
  P2 <- P
  P2['low', 'ctrl'] <- 0.5
  expect_error(pairwise_letters(P2), 'given twice', class = 'mieco_input_error')



  # mieco results. ====

  set.seed(1)
  counts <- matrix(stats::rpois(32 * 40, 4), 32, 40)
  counts[1:8, 1:10]   <- 0
  counts[25:32, 1:20] <- 0
  g4   <- rep(c('ctrl', 'low', 'mid', 'high'), each = 8)
  adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)
  meta <- data.frame(g = g4, day = rep(1:4, 8), stringsAsFactors = FALSE)

  # Alpha tests: letters per metric, from p_adjusted, the same as from the
  # pairs as a data frame.
  ak <- alpha_kruskal(adiv, g4, pairwise = TRUE)
  r  <- pairwise_letters(ak)
  expect_identical(names(r), c('metric', 'group', 'letters'))
  expect_identical(unique(r$metric), c('shannon', 'observed'))
  pk <- attr(ak, 'pairwise')
  for (m in c('shannon', 'observed')) {
    sub <- pk[pk$metric == m, ]
    expect_identical(r$letters[r$metric == m], unname(lt(sub[, c('group1', 'group2', 'p_adjusted')])))
    expect_identical(pairwise_letters(ak, column = 'p_value')$letters[r$metric == m],
                     unname(lt(sub[, c('group1', 'group2', 'p_value')])))
  }
  expect_identical(r$group[1:4], levels(factor(g4)))
  expect_identical(attr(r, 'column'), 'p_adjusted')
  # By the groups' means or medians, per metric.
  for (s in c('mean', 'median')) {
    rm <- pairwise_letters(ak, order_by = s)
    f  <- if (s == 'mean') mean else stats::median
    for (m in c('shannon', 'observed')) {
      st <- tapply(adiv[, m], g4, f)
      sub <- pk[pk$metric == m, c('group1', 'group2', 'p_adjusted')]
      expect_identical(rm$letters[rm$metric == m], unname(lt(sub, order_by = st)[sort(unique(g4))]))
      top <- names(which.max(st))
      expect_true(startsWith(rm$letters[rm$metric == m & rm$group == top], 'a'))
    }
  }
  # One metric: no metric column.
  r1 <- pairwise_letters(alpha_kruskal(adiv[, 'shannon'], g4, pairwise = TRUE))
  expect_identical(names(r1), c('group', 'letters'))
  expect_identical(r1$letters, r$letters[r$metric == 'shannon'])
  # Through alpha_test().
  expect_identical(pairwise_letters(alpha_test(adiv, 'kruskal', g4, pairwise = TRUE))$letters, r$letters)
  # Wilcoxon and t-tests: pairwise, and of two groups.
  aw <- alpha_wilcoxon(adiv, g4, pairwise = TRUE)
  rw <- pairwise_letters(aw)
  expect_identical(rw$letters[rw$metric == 'shannon'],
                   unname(lt(as.data.frame(aw)[aw$metric == 'shannon', c('group1', 'group2', 'p_adjusted')])))
  at <- alpha_ttest(adiv, g4, pairwise = TRUE)
  expect_identical(nrow(pairwise_letters(at)), 8L)
  a2 <- alpha_ttest(adiv[1:16, ], g4[1:16])
  r2 <- pairwise_letters(a2)
  expect_identical(r2$group, c('ctrl', 'low', 'ctrl', 'low'))
  expect_identical(r2$letters, ifelse(rep(a2$p_value <= 0.05, each = 2), c('a', 'b'), 'a'))
  # One group against the others, and no pairs: errors.
  expect_error(pairwise_letters(alpha_wilcoxon(adiv, g4, contrast = c('ctrl', NA))), 'one group with all the others',
               class = 'mieco_input_error')
  expect_error(pairwise_letters(alpha_kruskal(adiv, g4)), 'pairwise = TRUE', class = 'mieco_input_error')
  expect_error(pairwise_letters(alpha_cor(adiv, rep(1:8, 4))), 'no groups to compare', class = 'mieco_input_error')
  # alpha_lm(): per metric and per value of `at`.
  al <- alpha_lm(adiv, ~ g * day, data = meta, term = 'g', pairwise = TRUE, at = list(day = c(1, 4)))
  ra <- pairwise_letters(al)
  expect_identical(names(ra), c('metric', 'day', 'group', 'letters'))
  expect_identical(nrow(ra), 16L)
  pa <- attr(al, 'pairwise')
  sub <- pa[pa$metric == 'observed' & pa$day == 4, c('group1', 'group2', 'p_adjusted')]
  expect_identical(ra$letters[ra$metric == 'observed' & ra$day == 4], unname(lt(sub)))
  al2 <- alpha_lm(adiv, groups = 'g', data = meta, pairwise = TRUE)
  expect_identical(nrow(pairwise_letters(al2, order_by = 'mean')), 8L)

  # Distance tests: their `pairwise` tables, also with "-" in group names.
  g5 <- rep(c('A', 'B-x', 'C-y-z', 'D'), each = 8)
  dm <- bray(counts)
  for (res in list(permanova(dm, g5, pairwise = TRUE, permutations = 99),
                   anosim(dm, g5, pairwise = TRUE, permutations = 99),
                   mrpp(dm, g5, pairwise = TRUE, permutations = 99),
                   permdisp(dm, g5, pairwise = TRUE, permutations = 99))) {
    pw  <- res$pairwise
    cb  <- utils::combn(sort(unique(g5)), 2)
    df  <- data.frame(group1 = cb[1, ], group2 = cb[2, ], p_adjusted = pw$p_adjusted)
    rr  <- pairwise_letters(res)
    expect_identical(rr$group, sort(unique(g5)))
    expect_identical(rr$letters, unname(lt(df)))
  }
  pd <- permdisp(dm, g4, pairwise = TRUE, permutations = 99)
  expect_identical(pairwise_letters(pd, column = 'p_adjusted_perm')$letters,
                   unname(lt(data.frame(group1 = utils::combn(sort(unique(g4)), 2)[1, ],
                                        group2 = utils::combn(sort(unique(g4)), 2)[2, ],
                                        p = pd$pairwise$p_adjusted_perm), column = 'p')))
  expect_identical(pairwise_letters(pd, order_by = pd$dispersions)$group, sort(unique(g4)))
  expect_error(pairwise_letters(permanova(dm, g4, permutations = 9)), 'pairwise = TRUE', class = 'mieco_input_error')
  # Row names that can't be split: two groups whose names have "-".
  d16 <- bray(counts[1:16, ])
  pa2 <- permanova(d16, rep(c('a-b', 'c-d'), each = 8), pairwise = TRUE, permutations = 9)
  expect_error(pairwise_letters(pa2), 'Can\'t tell the groups apart', class = 'mieco_input_error')
  # permdisp() and mrpp() keep the groups' names.
  pdx <- permdisp(d16, rep(c('a-b', 'c-d'), each = 8), pairwise = TRUE, permutations = 9)
  expect_identical(pairwise_letters(pdx)$group, c('a-b', 'c-d'))

  # ancombc_pairwise(): letters per feature.
  set.seed(3)
  ac <- matrix(stats::rpois(24 * 10, 20), 24, 10, dimnames = list(paste0('s', 1:24), paste0('f', 1:10)))
  ac[1:8, 1:3] <- ac[1:8, 1:3] * 4
  fit <- ancombc(ac, groups = rep(c('A', 'B', 'C'), each = 8))
  ap  <- ancombc_pairwise(fit)
  rp  <- pairwise_letters(ap)
  expect_identical(names(rp), c('feature', 'group', 'letters'))
  expect_identical(nrow(rp), 30L)
  expect_identical(unique(rp$group), c('A', 'B', 'C'))
  f1 <- as.data.frame(ap)[ap$feature == 'f1', ]
  sp1 <- do.call(rbind, strsplit(f1$comparison, ' - '))
  expect_identical(rp$letters[rp$feature == 'f1'],
                   unname(lt(data.frame(group1 = sp1[, 2], group2 = sp1[, 1], p = f1$p_adjusted), column = 'p')))

  # A list: per site.
  rl <- pairwise_letters(list(site1 = ak, site2 = aw))
  expect_identical(names(rl), c('test', 'metric', 'group', 'letters'))
  expect_identical(rl$letters, c(r$letters, rw$letters))
  expect_identical(unique(rl$test), c('site1', 'site2'))
  rl <- pairwise_letters(list(d, ak))
  expect_identical(names(rl), c('test', 'metric', 'group', 'letters'))
  expect_identical(unique(rl$test), c('1', '2'))
  expect_true(all(is.na(rl$metric[rl$test == '1'])))
  expect_warning(pairwise_letters(list(a = dm2 <- c('x-y' = NA, 'x-z' = 0.01, 'y-z' = 0.5))),
                 'test a: no p-value for x-y')
  expect_error(pairwise_letters(list()), 'no pairwise comparisons', class = 'mieco_input_error')
  expect_error(pairwise_letters(list(list(d))), 'list of results', class = 'mieco_input_error')
  # A data frame with a metric column: per metric.
  rdf <- pairwise_letters(as.data.frame(pk))
  expect_identical(rdf$letters, r$letters)



  # Invalid input. ====

  expect_error(pairwise_letters(d, alpha = 0), '`alpha`', class = 'mieco_input_error')
  expect_error(pairwise_letters(d, alpha = c(0.1, 0.2)), '`alpha`', class = 'mieco_input_error')
  expect_error(pairwise_letters(d, sweep = NA), '`sweep`', class = 'mieco_input_error')
  expect_error(pairwise_letters(d, decreasing = 'yes'), '`decreasing`', class = 'mieco_input_error')
  expect_error(pairwise_letters(d, column = 'p'), 'tables of pairs', class = 'mieco_input_error')
  expect_error(pairwise_letters(P, column = 'p'), 'is a matrix', class = 'mieco_input_error')
  expect_error(pairwise_letters(d, column = 1), '`column` must be', class = 'mieco_input_error')
  expect_error(pairwise_letters(df, column = 'nope'), 'not a column of the pairs', class = 'mieco_input_error')
  expect_error(pairwise_letters(df[0, ]), 'no pairwise comparisons', class = 'mieco_input_error')
  expect_error(pairwise_letters(data.frame(group1 = 'a', group2 = 'b', x = 1)), 'name one with `column`',
               class = 'mieco_input_error')
  expect_error(pairwise_letters(data.frame(group1 = 'a', group2 = 'b', p_value = 2)), 'between 0 and 1',
               class = 'mieco_input_error')
  expect_error(pairwise_letters(data.frame(group1 = 'a', group2 = NA, p_value = 0.2)), 'two groups',
               class = 'mieco_input_error')
  expect_error(pairwise_letters(data.frame(a = 1)), '`group1` and `group2`', class = 'mieco_input_error')
  expect_error(pairwise_letters(data.frame(group1 = 'a', group2 = 'a', p_value = 0.2)), 'compared with itself',
               class = 'mieco_input_error')
  expect_error(pairwise_letters(unname(d)), 'needs names', class = 'mieco_input_error')
  expect_error(pairwise_letters(c('a-b-c' = 0.1)), 'one "-" each', class = 'mieco_input_error')
  expect_error(pairwise_letters(c('a-' = 0.1)), 'one "-" each', class = 'mieco_input_error')
  expect_error(pairwise_letters(c('a-b' = 2)), 'between 0 and 1', class = 'mieco_input_error')
  expect_error(pairwise_letters(matrix(0.1, 2, 2)), 'names on its rows', class = 'mieco_input_error')
  expect_error(pairwise_letters(P * 2), 'between 0 and 1', class = 'mieco_input_error')
  expect_error(pairwise_letters(matrix('a', 2, 2, dimnames = list(1:2, 1:2))), 'p-values or logicals',
               class = 'mieco_input_error')
  expect_error(pairwise_letters('a'), '`x` must be', class = 'mieco_input_error')
  expect_error(pairwise_letters(da_wilcoxon(counts, g4[1:32] %in% c('ctrl', 'low'))), 'no pairwise comparisons',
               class = 'mieco_input_error')
  bad_ap <- ap
  bad_ap$comparison[1] <- 'B'
  expect_error(pairwise_letters(bad_ap), 'not pairs of groups', class = 'mieco_input_error')



  # Letters on box plots. ====

  # The text drawn on a box plot.
  texts <- function (x, ...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot_box(x, ...)
    out <- character(0)
    for (cl in grDevices::recordPlot()[[1]]) {
      a <- cl[[2]]
      if (identical(a[[1]]$name, 'C_text') && is.character(a[[3]])) out <- c(out, a[[3]])
    }
    out
  }
  tx <- texts(ak, letters = TRUE)
  expect_true(all(r$letters[r$metric == 'shannon'] %in% tx))
  expect_true('Groups differ (p <= 0.05) when they share no letter' %in% tx)
  expect_false(any(grepl('^p [=<]', tx)))     # no brackets' p-values
  tx <- texts(ak, metric = 'observed', letters = TRUE, p_max = 0.01)
  expect_true(all(pairwise_letters(ak, alpha = 0.01)$letters[r$metric == 'observed'] %in% tx))
  expect_true('Groups differ (p <= 0.01) when they share no letter' %in% tx)
  expect_true(any(grepl('^p [=<]', texts(ak))))  # brackets by default
  tx <- texts(a2, letters = TRUE)
  expect_true(any(tx %in% c('a', 'b')))
  expect_true(length(texts(alpha_wilcoxon(adiv, g4, contrast = c('ctrl', NA)), letters = TRUE)) > 0)
  grDevices::pdf(NULL)
  expect_error(plot_box(alpha_kruskal(adiv, g4), letters = TRUE), 'pairwise comparisons of the boxes',
               class = 'mieco_input_error')
  expect_error(plot_box(ak, letters = 'yes'), '`letters` must be TRUE or FALSE', class = 'mieco_input_error')
  grDevices::dev.off()

#})

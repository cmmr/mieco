# (Build tier. The validation tier's tests/full/validation/test-indicator_species.r has the rest.)

#test_that("indicator_species", {

  # indicator_species() against indicspecies::multipatt() and strassoc(),
  # and labdsv::indval() (outputs only: they are GPL). Fixture:
  # data-raw/expected/indicator_species.r. The permutations there are
  # mieco's own (seed `ref$seed`), so p-values must be identical, with
  # random and with supplied permutations.

  max_cpus <- 4L

  ref  <- readRDS(file.path('..', 'expected', 'indicator_species.rds'))
  x    <- ref$x
  grp  <- ref$grp
  lev  <- sort(unique(grp))

  # NA where either is NA; the largest absolute difference elsewhere.
  same_na  <- function (a, b) identical(is.na(a), is.na(b))
  max_diff <- function (a, b) { ok <- !is.na(a) & !is.na(b); max(abs(a[ok] - b[ok]), 0) }

  # The texts a plot draws with graphics::text(): its subtitle and caption
  # among them.
  plot_texts <- function (x, ...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(x, ...)
    unlist(lapply(grDevices::recordPlot()[[1]], function (cl)
      if (identical(cl[[2]][[1]]$name, 'C_text')) cl[[2]][[3]] ))
  }


  # Every multipatt() case. ====


  # Near ties (broken at random by multipatt()) are rare in these data.
  near <- unlist(lapply(ref$cases, `[[`, 'near_tie'))
  expect_true(sum(near) <= 5)


  # strassoc(): single groups, every index, and A and B. ====

  ix <- c(IndVal = 'indval', IndVal.g = 'indval_g', r = 'r', r.g = 'r_g')
  for (f in names(ix)) {
    d <- indicator_species_details(x, grp, index = ix[[f]], max_order = 1L, permutations = 0, cpus = 1L)
    # strassoc() gives 0 where the index is undefined (F09 is absent
    # everywhere, F10 the same everywhere), and multipatt() NaN.
    sa <- ref$strassoc[[f]]
    expect_identical(colnames(d$strength), lev, info = f)
    expect_true(all(sa[is.na(d$strength)] == 0), info = f)
    expect_identical(unname(which(is.na(d$strength[, 1]))), if (f %in% c('r', 'r.g')) 9:10 else 9L, info = f)
    expect_true(max_diff(d$strength, sa) < 1e-12, info = f)
    if (f %in% c('IndVal', 'IndVal.g')) {
      r  <- d$result
      at <- cbind(seq_len(nrow(r)), match(r$combination, lev))
      Aj <- ref$strassoc[[if (f == 'IndVal') 'A' else 'A.g']]
      expect_true(max_diff(r$a, Aj[at]) < 1e-12 && same_na(r$a, Aj[at]), info = f)
      expect_true(max_diff(r$b, ref$strassoc$B[at]) < 1e-12, info = f)
    }
  }


  # labdsv::indval(): Dufrene & Legendre's IndVal (A B) is index =
  # 'indval_g', single groups, squared. ====

  lv <- ref$labdsv
  d  <- indicator_species_details(x[, lv$features], grp, max_order = 1L, permutations = 0, cpus = 1L)
  expect_true(max(abs(d$strength^2 - lv$indval)) < 1e-12)
  expect_true(max(abs(d$result$stat^2 - lv$indcls)) < 1e-12)
  expect_identical(d$result$combination, lev[lv$maxcls])


  # Ties are exact, as in multipatt(): the probe has one permutation, whose
  # value is below the observed one by about d / 32 (from 1e-15 to 1e-2),
  # so p = 1/2 for every d. ====

  pg <- rep(1:2, c(4, 4))
  ds <- 10^-(15:2)
  px <- sapply(ds, function (d) c(5, 4, 3, 2, 2 - d, 0, 0, 0))
  pp <- matrix(c(1, 2, 3, 5, 4, 6, 7, 8), 1)
  for (f in names(ix)) {
    r <- indicator_species(px, pg, index = ix[[f]], max_order = 1L, permutations = pp, p_adjust = 'none', cpus = 1L)
    expect_identical(r$p_value, ref$probe_ties[, f], info = f)
    expect_true(all(r$p_value == 0.5), info = f)
  }


  # Determinism: any cpus, the same seed, dense = sparse, margin. ====

  set.seed(11)
  y  <- matrix(rpois(60 * 80, 1) * rbinom(60 * 80, 1, 0.3), 60, 80,
               dimnames = list(paste0('S', 1:60), paste0('T', 1:80)))
  yg <- sample(rep(c('p', 'q', 'r', 's'), c(10, 15, 15, 20)))
  y[yg == 'p', 1:5] <- y[yg == 'p', 1:5] + 2

  for (index in ix) {
    r1 <- indicator_species(y, yg, index = index, permutations = 299, seed = 3, cpus = 1L)
    for (cpus in 2:max_cpus)
      expect_identical(indicator_species(y, yg, index = index, permutations = 299, seed = 3, cpus = cpus), r1, info = index)
    expect_identical(indicator_species(y, yg, index = index, permutations = 299, seed = 3, cpus = 1L), r1)
    expect_identical(no_mieco(indicator_species(t(y), yg, margin = 2L, index = index, permutations = 299, seed = 3, cpus = 1L)), no_mieco(r1))
    expect_identical(indicator_species(Matrix::Matrix(y, sparse = TRUE), yg, index = index, permutations = 299, seed = 3, cpus = 1L), r1)
    expect_identical(indicator_species(slam::as.simple_triplet_matrix(y), yg, index = index, permutations = 299, seed = 3, cpus = 1L), r1)
  }
  r3 <- indicator_species(y, yg, permutations = 299, seed = 4, cpus = 1L)
  r0 <- indicator_species(y, yg, permutations = 299, seed = 3, cpus = 1L)
  expect_false(identical(r3$p_value, r0$p_value))
  expect_identical(r3$stat, r0$stat)

  # Logical tables are presence-absence.
  expect_identical(
    indicator_species(y > 0, yg, permutations = 9, cpus = 1L),
    indicator_species((y > 0) * 1, yg, permutations = 9, cpus = 1L) )

  # The groups' order: a factor's levels.
  fg <- factor(yg, levels = c('s', 'r', 'q', 'p'))
  rf <- indicator_species(y, fg, permutations = 0, cpus = 1L)
  expect_identical(attr(rf, 'groups'), c('s', 'r', 'q', 'p'))
  expect_equal(rf$stat, indicator_species(y, yg, permutations = 0, cpus = 1L)$stat, tolerance = 1e-12)
  expect_identical(rf$combination[[1]], 'p')
  expect_identical(rf$combination_id[[1]], 4L)


  # Groups from `data`, strata from `data`, and a data frame's row order. ====

  meta <- data.frame(g = yg, b = rep(1:3, 20), row.names = rownames(y))
  r4   <- indicator_species(y, 'g', meta, strata = 'b', permutations = 99, cpus = 1L)
  expect_identical(no_mieco(r4), no_mieco(indicator_species(y, yg, strata = rep(1:3, 20), permutations = 99, cpus = 1L)))
  expect_identical(attr(r4, 'permutation'), 'within strata')
  expect_identical(r4, indicator_species(y, 'g', meta[60:1, ], strata = 'b', permutations = 99, cpus = 1L))


  # Invariance: with single groups, 'indval_g' doesn't change when every
  # sample of one group is duplicated (its mean and fidelity don't). ====

  dup <- c(seq_len(60), which(yg == 'q'))
  a1  <- indicator_species(y, yg, max_order = 1L, permutations = 0, cpus = 1L)
  a2  <- indicator_species(y[dup, ], yg[dup], max_order = 1L, permutations = 0, cpus = 1L)
  expect_equal(a2$stat, a1$stat, tolerance = 1e-12)
  expect_identical(a2$combination, a1$combination)


  # Combinations: names in any order, ids, the order filter, ids of four
  # groups, and group names with '+'. ====

  cb <- c('q+p', 'r', 's+r+q')
  r5 <- indicator_species(y, yg, combinations = cb, permutations = 0, cpus = 1L)
  expect_identical(attr(r5, 'combinations'), c(r = 3L, 'p+q' = 5L, 'q+r+s' = 14L))
  expect_identical(no_mieco(r5), no_mieco(indicator_species(y, yg, combinations = c(14, 5, 3, 5), permutations = 0, cpus = 1L)))
  expect_identical(
    attr(indicator_species(y, yg, combinations = cb, max_order = 2, permutations = 0, cpus = 1L), 'combinations'),
    c(r = 3L, 'p+q' = 5L) )
  all4 <- attr(indicator_species(y, yg, permutations = 0, cpus = 1L), 'combinations')
  expect_identical(unname(all4), 1:15)
  expect_identical(names(all4)[c(1, 5, 10, 11, 15)], c('p', 'p+q', 'r+s', 'p+q+r', 'p+q+r+s'))
  for (id in 1:15)
    expect_equal(mieco:::indsp_rank(mieco:::indsp_unrank(id, 4L), 4L), id)
  expect_identical(mieco:::indsp_unrank(1023, 10L), 1:10)
  expect_equal(mieco:::indsp_rank(c(2L, 9L, 10L), 10L),
               55 + which(apply(utils::combn(10, 3), 2, function (s) all(s == c(2, 9, 10)))))
  pg2 <- rep(c('a+b', 'a', 'b'), each = 4)
  r6  <- indicator_species(diag(12)[, 1:3] + 1, pg2, combinations = c('a+b+a', 'a+b'), permutations = 0, cpus = 1L)
  expect_identical(attr(r6, 'combinations'), c('a+b' = 2L, 'a+a+b' = 4L))
  r7  <- indicator_species(y, yg, index = 'r', permutations = 0, cpus = 1L)
  expect_identical(length(attr(r7, 'combinations')), 14L)


  # Edge cases. ====

  ez <- cbind(
    only_a = c(3, 2, 4, 0, 0, 0, 0, 0, 0),
    zero   = 0,
    const  = 2,
    every  = c(1, 2, 3, 1, 2, 3, 1, 2, 3),
    single = c(0, 0, 0, 0, 0, 0, 0, 0, 5) )
  eg <- rep(c('a', 'b', 'c'), each = 3)
  e1 <- indicator_species(ez, eg, permutations = 99, p_adjust = 'none', cpus = 1L)
  expect_identical(e1$combination, c('a', NA, 'a+b+c', 'a+b+c', 'c'))
  expect_identical(is.na(e1$p_value), c(FALSE, TRUE, TRUE, TRUE, FALSE))
  expect_identical(e1$stat[1:3], c(1, NA, 1))
  expect_identical(e1$reject, !is.na(e1$p_value) & e1$p_value <= 0.05)
  expect_identical(e1$p_adjusted, e1$p_value)
  e2 <- indicator_species(ez, eg, index = 'r', negative = TRUE, permutations = 99, cpus = 1L)
  expect_identical(e2$combination[2:3], c(NA_character_, NA_character_))
  expect_true(all(is.na(e2$a)))
  expect_identical(e2$combination[[5]], 'c')

  # BH over the tested features only.
  e3 <- indicator_species(ez, eg, permutations = 99, cpus = 1L)
  expect_equal(e3$p_adjusted, stats::p.adjust(e1$p_value, 'BH'))

  # A group of one sample, two groups, no permutations.
  g1 <- c(rep('a', 8), 'b')
  expect_identical(indicator_species(ez, g1, permutations = 9, cpus = 1L)$combination[[5]], 'b')
  e4 <- indicator_species(ez, rep(c('a', 'b'), c(4, 5)), permutations = 0, cpus = 1L)
  expect_true(all(is.na(e4$p_value)) && !any(e4$reject))
  expect_identical(attr(e4, 'n_perm'), 0L)

  # Many groups: only with fewer combinations.
  mg <- as.character(1:21)
  mx <- matrix(rpois(21 * 3, 2), 21, 3)
  expect_error(indicator_species(mx, mg, permutations = 0, cpus = 1L), 'more than 2\\^20')
  expect_identical(length(attr(indicator_species(mx, mg, max_order = 2, permutations = 0, cpus = 1L), 'combinations')), 231L)
  expect_error(indicator_species(matrix(1, 31, 2), as.character(1:31)), 'at most 30')
  # A bad combination's message lists the first 10 groups.
  expect_error(
    indicator_species(matrix(1:66, 22, 3), rep(letters[1:11], 2), combinations = 'z'),
    '"i", "j", and 1 more\\.$' )


  # Errors. ====

  expect_error(indicator_species(ez, eg, combinations = 'a+z'), '"a\\+z" is not a group')
  expect_error(indicator_species(ez, eg, combinations = 8), 'from 1 to 7')
  expect_error(indicator_species(ez, eg, combinations = list(1)), '`combinations` must be')
  expect_error(indicator_species(ez, eg, combinations = 'a+b+c', index = 'r'), 'None of `combinations`')
  expect_error(indicator_species(ez, eg, negative = TRUE), 'only for')
  expect_error(indicator_species(ez, eg, negative = NA), '`negative`')
  expect_error(indicator_species(ez, eg, index = 'cos'), '`index` must be')
  expect_identical(attr(indicator_species(ez, eg, index = 'IndVal.g', permutations = 0), 'index'), 'indval_g')
  expect_identical(attr(indicator_species(ez, eg, index = 'R.G', permutations = 0), 'index'), 'r_g')
  expect_error(indicator_species(ez, eg, min_order = 3, max_order = 2), '`min_order` must not')
  expect_error(indicator_species(ez, eg, max_order = 4), 'at most the number of groups')
  expect_error(indicator_species(ez, eg, min_order = 0), '`min_order` must be')
  expect_error(indicator_species(ez, eg, index = 'r', min_order = 3), "can't be tested")
  expect_error(indicator_species(ez, eg, alpha = 1), '`alpha`')
  expect_error(indicator_species(ez, eg, p_adjust = 'nope'), '`p_adjust`')
  expect_error(indicator_species(ez, rep('a', 9)), 'at least two')
  expect_error(indicator_species(ez), '`groups` is required')
  expect_error(indicator_species_details(ez), '`groups` is required')
  expect_error(indicator_species(ez, eg, index = 1), '`index` must be one of')
  expect_error(indicator_species(ez, eg, combinations = character(0)), 'must not be empty or contain NAs')
  expect_error(indicator_species(ez, eg, combinations = c('a', NA)), 'must not be empty or contain NAs')
  expect_error(indicator_species(ez, eg, strata = rep(1:3, 3), permutations = matrix(1:9, 1)), 'not both')
  bad <- ez; bad[1, 1] <- -1
  expect_error(indicator_species(bad, eg), 'negative')
  bad[1, 1] <- NA
  expect_error(indicator_species(bad, eg))


  # da_test(): the registry and its aliases. ====

  expect_identical(
    da_test(y, 'indicator_species', yg, permutations = 49, seed = 2, cpus = 1L),
    indicator_species(y, yg, permutations = 49, seed = 2, cpus = 1L) )
  expect_identical(
    da_test(y, 'indval', 'g', meta, index = 'r_g', permutations = 49, cpus = 1L),
    indicator_species(y, 'g', meta, index = 'r_g', permutations = 49, cpus = 1L) )
  expect_identical(match_da_test('multipatt')$id, 'indicator_species')
  expect_identical(match_da_test('Indicator Species Analysis')$id, 'indicator_species')
  expect_error(da_sensitivity(y, 'indicator_species', yg, zeros = TRUE), 'has no settings')
  expect_error(da_sensitivity(y, 'indicator_species', yg), 'has no settings')


  # Attributes, printing, the plot. ====

  out <- utils::capture.output(print(e1))
  expect_true(any(grepl('Indicator species (IndVal.g)', out, fixed = TRUE)))

  grDevices::pdf(NULL)
  rp <- indicator_species(y, yg, p_adjust = 'none', permutations = 99, cpus = 1L)
  expect_true(any(rp$reject))
  v <- withVisible(plot(rp))
  expect_identical(v$value, rp)
  expect_false(v$visible)
  expect_identical(plot(rp, 'heatmap', n_features = 3, main = 'x', sub = 'y'), rp)
  # The count found in the subtitle; alpha and the truncation in the caption.
  n_rep <- sum(rp$reject %in% TRUE & is.finite(rp$stat))
  txt   <- plot_texts(rp, n_features = 1)
  expect_true(sprintf('%d of %d features', n_rep, nrow(rp)) %in% txt)
  expect_true(sprintf('Alpha = %s%s', format(attr(rp, 'alpha')),
                      if (n_rep > 1) '; top 1 shown' else '') %in% txt)
  expect_silent(plot(e1))
  expect_silent(plot(e1, 'heatmap'))
  expect_silent(plot(e2))
  expect_error(plot(rp, n_features = -1), '`n_features`')
  expect_error(plot(rp, 'pie'))
  expect_identical(indsp_label(data.frame()), 'Indicator species')
  expect_identical(strsplit_combination(NA, c('a', 'b')), integer(0))
  expect_identical(strsplit_combination('zzz', c('a', 'b')), integer(0))
  grDevices::dev.off()

#})

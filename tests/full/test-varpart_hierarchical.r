#test_that("varpart_hierarchical", {

  # Inputs and reference results, written by
  # data-raw/expected/varpart_hierarchical.r.
  ref <- readRDS(file.path('expected', 'varpart_hierarchical.rds'))
  dat <- ref$data

  case_iv <- function (s) {
    if (!is.null(s$table)) {
      t <- dat[[s$table]]
      if (!is.null(s$cols)) t <- t[, s$cols, drop = FALSE]
      return (as.data.frame(t))
    }
    lapply(s, case_iv)
  }
  case_x <- function (kind, table) {
    y <- dat[[table]]
    if (kind == 'bray') bray(y) else y
  }
  fit_case <- function (cs, cpus = 1L, ...) {
    iv   <- case_iv(cs$iv)
    args <- list(...)
    if (is.null(args$adjusted)) args$adjusted <- cs$type == 'adjR2'
    suppressWarnings(do.call(varpart_hierarchical, c(
      list(case_x(cs$x$kind, cs$x$table)),
      if (is.data.frame(iv)) list(iv) else iv,
      list(norm = if (cs$x$kind == 'hellinger') 'hellinger' else 'none',
           chisquare = cs$x$kind == 'chisquare', cpus = cpus),
      args )))
  }

  # rdacca.hp's names of the commonalities: "Common to a, b, and c" -> "a & b & c".
  rd_sets <- function (rn) {
    rn <- trimws(rn)
    rn <- sub('^(Unique to|Common to) ', '', rn[rn != 'Total'])
    gsub(', (and )?', ' & ', rn)
  }

  meta <- dat$mite.env
  mite <- dat$mite



  # A regression check: rdacca.hp's example, to its four decimals. ====


  cs <- ref$cases$mite_env_hel
  hp <- fit_case(cs)
  e  <- cs$expected
  expect_equal(hp$unique,        unname(e$hier_part[, 'Unique']),        tolerance = 6e-5, scale = 1)
  expect_equal(hp$average_share, unname(e$hier_part[, 'Average.share']), tolerance = 1.5e-4, scale = 1)
  expect_equal(hp$individual,    unname(e$hier_part[, 'Individual']),    tolerance = 6e-5, scale = 1)
  expect_equal(attr(hp, 'explained'), e$total, tolerance = 6e-4, scale = 1)
  expect_equal(attr(hp, 'explained'), 0.436703834721, tolerance = 1e-10)
  expect_equal(hp$individual[1:2], c(0.0320494037979, 0.164222494829), tolerance = 1e-10)


  # The result. ====

  expect_true(is_mieco(hp, 'varpart_hierarchical') && is.data.frame(hp))
  expect_identical(names(hp), c('set', 'df', 'unique', 'average_share', 'individual', 'individual_percent'))
  expect_identical(hp$set, names(meta))
  expect_identical(hp$df, c(1L, 1L, 6L, 2L, 1L))
  expect_identical(get_mieco(hp, 'plots'), 'bar')
  expect_equal(sum(hp$individual), attr(hp, 'explained'), tolerance = 1e-12)
  expect_equal(sum(hp$individual_percent), 100, tolerance = 1e-12)
  expect_equal(hp$unique + hp$average_share, hp$individual, tolerance = 1e-14)
  cm <- attr(hp, 'commonalities')
  expect_identical(nrow(cm), 31L)
  expect_identical(names(cm), c('sets', 'n_sets', 'fraction', 'percent'))
  expect_equal(sum(cm$fraction), attr(hp, 'explained'), tolerance = 1e-12)
  expect_equal(cm$fraction[1:5], hp$unique, tolerance = 1e-14)
  un <- attr(hp, 'unions')
  expect_identical(un$sets[c(1, 6, 31)], c('SubsDens', 'SubsDens+WatrCont', 'SubsDens+WatrCont+Substrate+Shrub+Topo'))
  expect_identical(un$df[[31]], 11L)
  expect_identical(attr(hp, 'method'), 'rda')
  expect_identical(attr(hp, 'norm'), 'hellinger')
  expect_identical(attr(hp, 'n'), 70L)
  expect_true(attr(hp, 'adjusted'))
  expect_identical(attr(hp, 'set_labels'), stats::setNames(names(meta), names(meta)))
  expect_identical(result_parts(hp), c('sets', 'commonalities', 'unions'))
  expect_identical(as.data.frame(hp)$set, hp$set)
  expect_identical(as.data.frame(hp, part = 'commonalities')$sets, cm$sets)
  expect_identical(as.data.frame(hp, part = 'unions')$df, un$df)
  expect_stdout(print(hp), 'Hierarchical partitioning of the adjusted R-squared by RDA \\(hellinger\\): 70 samples, 5 sets')
  expect_identical(get_mieco(hp, 'title'), 'Hierarchical Partitioning')

  # The commonalities of two to four sets are varpart()'s fractions.
  for (k in 2:4) {
    sets <- list(w = ~ SubsDens + WatrCont, g = ~ Substrate + Shrub, t = ~ Topo, p = dat$mite.pcnm[, 1:4])[seq_len(k)]
    vp <- do.call(varpart, c(list(mite), sets, list(data = meta, norm = 'hellinger')))
    hk <- do.call(varpart_hierarchical, c(list(mite), sets, list(data = meta, norm = 'hellinger')))
    cm <- attr(hk, 'commonalities')
    key <- vapply(varpart_regions(k), function (r) paste(names(sets)[r], collapse = ' & '), '')
    expect_equal(cm$fraction[match(key, cm$sets)], vp$adj_r_squared[-nrow(vp)], tolerance = 1e-12, info = k)
    expect_equal(attr(hk, 'unions')$adj_r_squared, attr(vp, 'unions')$adj_r_squared, tolerance = 1e-12, info = k)
    expect_identical(get_mieco(hk, 'plots'), c('bar', 'venn'))
  }

  # Sets given in any form; a formula alone is split into its terms.
  h1 <- varpart_hierarchical(mite, ~ SubsDens + WatrCont + Topo, data = meta, norm = 'hellinger')
  h2 <- varpart_hierarchical(mite, meta[, c(1, 2, 5)], norm = 'hellinger')
  h3 <- varpart_hierarchical(mite, sets = list(a = c('SubsDens', 'WatrCont', 'Topo')), data = meta, norm = 'hellinger')
  h4 <- varpart_hierarchical(mite, SubsDens = meta$SubsDens, WatrCont = ~ WatrCont, Topo = meta['Topo'], data = meta, norm = 'hellinger')
  for (h in list(h2, h3, h4)) expect_equal(no_mieco(h)[names(h)], no_mieco(h1)[names(h1)], tolerance = 1e-12)
  expect_identical(h1$set, c('SubsDens', 'WatrCont', 'Topo'))
  h5 <- varpart_hierarchical(mite, as.matrix(dat$mite.pcnm[, 1:3]), norm = 'hellinger')
  expect_identical(h5$set, c('V1', 'V2', 'V3'))
  h6 <- varpart_hierarchical(mite, unname(as.matrix(dat$mite.pcnm[, 1:2])), norm = 'hellinger')
  expect_identical(h6$set, c('X1.1', 'X1.2'))

  # adjusted = FALSE: R-squared itself.
  h7 <- varpart_hierarchical(mite, ~ SubsDens + WatrCont + Topo, data = meta, norm = 'hellinger', adjusted = FALSE)
  expect_equal(attr(h7, 'explained'), attr(h1, 'unions')$r_squared[[7]], tolerance = 1e-14)
  expect_stdout(print(h7), 'of the R-squared')


  # The history keeps the sets, so that it can run the call again. ====

  last <- function (x) { h <- attr(x, '.mieco')$history; h[[length(h)]] }
  expect_identical(last(h1)$args$sets, list(X1 = c('SubsDens', 'WatrCont', 'Topo')))
  expect_identical(last(h3)$args$sets, list(a = c('SubsDens', 'WatrCont', 'Topo')))
  expect_true('sets' %in% last(h2)$omitted)
  hn <- varpart_hierarchical(mite, env = ~ SubsDens + log(WatrCont), topo = ~ Topo, data = meta, norm = 'hellinger')
  expect_identical(last(hn)$args$sets, list(env = '~SubsDens + log(WatrCont)', topo = 'Topo'))
  expect_false(any(c('env', 'topo') %in% c(names(last(hn)$args), last(hn)$omitted)))
  expect_silent(mieco_check('varpart_hierarchical', last(hn)$args, meta))
  expect_silent(mieco_check('varpart_hierarchical', last(h1)$args, meta))
  rerun <- do.call(varpart_hierarchical, c(list(mite, data = meta), last(hn)$args))
  expect_equal(no_mieco(rerun)[names(hn)], no_mieco(hn)[names(hn)], tolerance = 1e-14)
  expect_match(methods_text(hn)[[1]], "sets = list(env = ~SubsDens + log(WatrCont), topo = 'Topo')", fixed = TRUE)
  expect_error(mieco_check('varpart_hierarchical', list(sets = list(a = '~ nope + SubsDens')), meta), 'no column "nope"')

  hf <- varpart_hierarchical(bray(mite), sets = list(a = ~ SubsDens + WatrCont, b = 'Topo'), data = meta)
  expect_identical(last(hf)$args$sets, list(a = '~SubsDens + WatrCont', b = 'Topo'))
  # A set that is a mieco result keeps its history among the inputs.
  hs <- varpart_hierarchical(bray(mite), div = shannon(mite), topo = ~ Topo, data = meta)
  expect_identical(last(hs)$inputs$div[[1]]$fn, 'shannon')
  expect_true('sets' %in% last(hs)$omitted)

  # varpart() too: `sets` was omitted from its history.
  v1 <- varpart(mite, sets = list(w = c('SubsDens', 'WatrCont'), t = '~ Topo'), data = meta, norm = 'hellinger')
  expect_identical(last(v1)$args$sets, list(w = c('SubsDens', 'WatrCont'), t = '~ Topo'))
  expect_false('sets' %in% last(v1)$omitted)
  v2 <- do.call(varpart, c(list(mite, data = meta), last(v1)$args))
  expect_identical(no_mieco(v2), no_mieco(v1))
  v3 <- varpart(mite, w = ~ SubsDens + WatrCont, ~ Topo, data = meta, norm = 'hellinger')
  expect_identical(last(v3)$args$sets, list(w = c('SubsDens', 'WatrCont'), X2 = 'Topo'))
  expect_false('w' %in% names(last(v3)$args))
  v4 <- varpart(mite, ~ SubsDens, dat$mite.pcnm[, 1:2], data = meta, norm = 'hellinger')
  expect_identical(last(v4)$omitted, c('x', 'data', 'sets'))
  expect_null(last(v4)$args$sets)


  # The test. ====

  t1 <- varpart_hierarchical(mite, ~ SubsDens + WatrCont + Topo, data = meta, norm = 'hellinger',
                             test_permutations = 19, cpus = 1L)
  t2 <- varpart_hierarchical(mite, ~ SubsDens + WatrCont + Topo, data = meta, norm = 'hellinger',
                             test_permutations = 19, cpus = 2L)
  expect_identical(t1, t2)
  expect_identical(names(t1), c(names(h1), 'p_value'))
  expect_identical(attr(t1, 'permuted'), 'each set')
  expect_identical(attr(t1, 'n_perm_test'), 19L)
  expect_identical(dim(attr(t1, 'individual_perm')), c(19L, 3L))
  expect_equal(t1$p_value, unname(colSums(attr(t1, 'individual_perm') >= rep(t1$individual, each = 19) - 1e-12) + 1) / 20)
  expect_equal(no_mieco(t1)[names(h1)], no_mieco(h1)[names(h1)], tolerance = 1e-14)
  expect_stdout(print(t1), 'Test: 19 permutations of each set')
  t5 <- varpart_hierarchical(mite, ~ SubsDens + WatrCont + Topo, data = meta, norm = 'hellinger',
                             test_permutations = 19, adjusted = FALSE)
  expect_equal(no_mieco(t5)[names(h7)], no_mieco(h7)[names(h7)], tolerance = 1e-14)
  expect_true(all(t5$p_value <= 0.1))
  expect_match(methods_text(t5)[[1]], 'with 19 permutations', fixed = TRUE)
  expect_false(grepl('permutations', methods_text(h1)[[1]], fixed = TRUE))

  # Permutation i of set j is the generator's (i - 1) * k + j.
  pm <- .Call(C_perm_indices, 70L, 19L * 3L, NULL, 0L)
  d  <- meta[, c('SubsDens', 'WatrCont', 'Topo')]
  ip <- t(vapply(seq_len(19), function (i) {
    for (j in 1:3) d[[j]] <- meta[[names(d)[[j]]]][pm[, (i - 1) * 3 + j]]
    varpart_hierarchical(mite, d, norm = 'hellinger')$individual
  }, numeric(3)))
  expect_equal(unname(attr(t1, 'individual_perm')), ip, tolerance = 1e-12)

  # Sets given separately are permuted together; or by a matrix.
  t3 <- varpart_hierarchical(bray(mite), w = ~ SubsDens + WatrCont, t = ~ Topo, data = meta,
                             test_permutations = 19, cpus = 2L)
  expect_identical(attr(t3, 'permuted'), 'all sets together')
  expect_stdout(print(t3), 'by db-RDA: 70 samples, 2 sets')
  pm <- .Call(C_perm_indices, 70L, 19L, NULL, 0L)
  t4 <- varpart_hierarchical(bray(mite), w = ~ SubsDens + WatrCont, t = ~ Topo, data = meta,
                             test_permutations = t(pm), cpus = 1L)
  expect_identical(attr(t3, 'individual_perm'), attr(t4, 'individual_perm'))
  ip <- t(vapply(seq_len(19), function (i) {
    d <- meta[pm[, i], ]
    rownames(d) <- rownames(meta)
    varpart_hierarchical(bray(mite), w = ~ SubsDens + WatrCont, t = ~ Topo, data = d)$individual
  }, numeric(2)))
  expect_equal(unname(attr(t3, 'individual_perm')), ip, tolerance = 1e-12)


  # Plots. ====

  grDevices::pdf(NULL)
  expect_identical(plot(h1), h1)
  expect_identical(plot_bar(t1, percent = TRUE), t1)
  expect_identical(plot_venn(h1, digits = 3), h1)
  expect_identical(plot_bar(h7, col = 'navy'), h7)
  expect_error(plot_bar(h1, percent = NA), '`percent` must be TRUE or FALSE')
  expect_error(plot_venn(h1, digits = -1), '`digits` must be a number of at least 0')
  expect_error(plot_mieco_varpart_hierarchical(hp, type = 'venn'), 'draws two to four sets')
  grDevices::dev.off()


  # Too few samples for an adjusted R-squared of all the sets: NA.
  hz <- varpart_hierarchical(mite[1:5, ], a = meta$SubsDens[1:5], b = dat$mite.pcnm[1:5, 1:3])
  expect_true(is.na(attr(hz, 'explained')) && all(is.na(hz$individual)))
  expect_stdout(print(hz), 'by RDA: 5 samples.*Explained by all sets \\(adjusted R-squared\\): NA')
  grDevices::pdf(NULL)
  expect_identical(plot(hz), hz)
  grDevices::dev.off()


  # Errors and warnings. ====

  expect_error(varpart_hierarchical(mite, ~ SubsDens, data = meta), 'got one with one')
  expect_error(varpart_hierarchical(mite, data = meta), 'got none')
  expect_error(varpart_hierarchical(mite, ~ SubsDens + Topo, data = meta, adjusted = NA), '`adjusted` must be TRUE or FALSE')
  expect_error(varpart_hierarchical(mite, ~ SubsDens + Topo, data = meta, chisquare = 1), '`chisquare` must be TRUE or FALSE')
  expect_error(varpart_hierarchical(mite, ~ SubsDens + Topo, data = meta, test_permutations = -1), '`test_permutations` must be')
  expect_error(varpart_hierarchical(mite, ~ SubsDens + Topo, data = meta, test_permutations = 9, chisquare = TRUE), 'for RDA and db-RDA')
  expect_error(varpart_hierarchical(mite, ~ SubsDens + Topo, data = meta, test_permutations = t(pm)), 'permutes the rows of all the sets')
  expect_error(varpart_hierarchical(mite, ~ SubsDens, ~ Topo, data = meta, sets = list(a = 'Topo')), 'not both')
  expect_error(varpart_hierarchical(mite, a = ~ SubsDens, a = ~ Topo, data = meta), 'different names')
  expect_error(varpart_hierarchical(mite, ~ SubsDens, rep(1, 70), data = meta), 'has no variation')
  expect_warning(varpart_hierarchical(mite, ~ SubsDens + WatrCont, ~ WatrCont, data = meta), 'collinear')
  expect_error(varpart_hierarchical(mite, y ~ SubsDens + Topo, data = meta), 'one-sided formula')
  expect_error(varpart_hierarchical(mite, meta$SubsDens), 'got one with one')
  expect_error(varpart_hierarchical(mite, sets = meta), 'must be a named list of sets')
  expect_error(varpart_hierarchical(mite, sets = list(a = 1:2), data = meta), 'must hold column names')
  expect_error(mieco_check('varpart_hierarchical', list(sets = list('Topo')), meta), 'each named')
  expect_error(mieco_check('varpart_hierarchical', list(sets = list(a = 1)), meta), 'must hold column names')
  expect_error(varpart_hierarchical(mite * 0 + 1L, ~ SubsDens + Topo, data = meta), 'no variation to partition')
  expect_error(mieco_check('varpart_hierarchical', list(sets = list(a = 'Topo'), chisquare = TRUE, test_permutations = 9L)), class = 'mieco_input_error')
  expect_silent(mieco_check('varpart_hierarchical', list(sets = list(a = c('Topo', 'Shrub'))), meta))
  big <- as.data.frame(matrix(stats::rnorm(70 * 21), 70))
  expect_error(varpart_hierarchical(mite, big), 'at most 20 sets')
  expect_error(varpart_hierarchical(mite, big[, 1:14], test_permutations = 9), 'at most 13 sets')



  # ---- validation ----


  # Same as rdacca.hp::rdacca.hp(): stored results, which it rounds to four
  # decimals (and its total to three). ====

  for (cs in ref$cases) {
    lbl <- cs$name
    e   <- cs$expected
    hp  <- fit_case(cs, cpus = 2L)
    # CCA's adjusted R-squared is estimated by permutation (rdacca.hp's
    # n.perm = 5000; mieco's 1000, other permutations).
    tol <- if (identical(cs$type, 'adjR2') && cs$x$kind == 'chisquare') 0.01 else 6e-5
    expect_equal(attr(hp, 'explained'), e$total, tolerance = max(tol, 6e-4), scale = 1, info = lbl)
    expect_equal(hp$set, rownames(e$hier_part), info = lbl)
    expect_equal(hp$unique,     unname(e$hier_part[, 'Unique']),     tolerance = tol, scale = 1, info = lbl)
    expect_equal(hp$individual, unname(e$hier_part[, 'Individual']), tolerance = tol, scale = 1, info = lbl)
    expect_equal(hp$average_share, unname(e$hier_part[, 'Average.share']), tolerance = 2.5 * tol, scale = 1, info = lbl)
    # rdacca.hp's percentages are of rounded values (mostly its rounded
    # individual importances over its total rounded to three decimals).
    expect_equal(hp$individual_percent, as.numeric(e$hier_part[, 'I.perc(%)']), tolerance = if (tol > 1e-4) 2 else 0.1, scale = 1, info = lbl)
    cm <- attr(hp, 'commonalities')
    ix <- match(rd_sets(rownames(e$var_part)), cm$sets)
    expect_false(anyNA(ix), info = lbl)
    expect_equal(cm$fraction[ix], unname(e$var_part[seq_along(ix), 1]), tolerance = tol, scale = 1, info = lbl)
    expect_equal(sum(hp$individual), attr(hp, 'explained'), tolerance = 1e-12, info = lbl)
  }


  # vegan's rda() and dbrda() R-squared of every union, and the individual
  # importances by Chevan & Sutherland's definition (the average over all
  # orders of entry), at full precision. ====

  for (nm in names(ref$vegan)) {
    v  <- ref$vegan[[nm]]
    cs <- ref$cases[[nm]]
    hp <- fit_case(cs)
    expect_equal(attr(hp, 'unions')$r_squared,     v$r_squared,     tolerance = 1e-10, info = nm)
    expect_equal(attr(hp, 'unions')$adj_r_squared, v$adj_r_squared, tolerance = 1e-10, info = nm)
    expect_equal(hp$individual, v$individual, tolerance = 1e-10, info = nm)
    expect_equal(fit_case(cs, adjusted = FALSE)$individual, v$individual_r2, tolerance = 1e-10, info = nm)
  }


  # rdacca.hp::permu.hp(): its permutations, replayed from R's RNG, give its
  # p-values, by its rule (rounded importances, strictly greater) and by
  # mieco's. ====

  perms_of <- function (seed, n_perm, n, iv) {
    set.seed(seed)
    if (!is.data.frame(iv))
      return (t(vapply(seq_len(n_perm), function (i) sample(n), integer(n))))
    perms <- array(0L, c(n_perm, ncol(iv), n))
    for (i in seq_len(n_perm)) for (j in seq_len(ncol(iv))) perms[i, j, ] <- sample(n)
    perms
  }
  for (nm in names(ref$permu)) {
    pp   <- ref$permu[[nm]]
    x    <- case_x(pp$x$kind, pp$x$table)
    norm <- if (pp$x$kind == 'hellinger') 'hellinger' else 'none'
    P    <- perms_of(pp$seed, pp$n_perm, nrow(dat$mite), pp$iv)
    if (is.data.frame(pp$iv)) {
      obs <- varpart_hierarchical(x, pp$iv, norm = norm)$individual
      ip  <- t(vapply(seq_len(pp$n_perm), function (i) {
        d <- pp$iv
        for (j in seq_along(d)) d[[j]] <- d[[j]][P[i, j, ]]
        varpart_hierarchical(x, d, norm = norm)$individual
      }, numeric(ncol(pp$iv))))
      pv <- perm_p(obs, ip)
    }
    else {
      hp  <- do.call(varpart_hierarchical, c(list(x), pp$iv, list(norm = norm, test_permutations = P)))
      obs <- hp$individual
      ip  <- attr(hp, 'individual_perm')
      pv  <- hp$p_value
    }
    expect_equal(round(obs, 4), pp$individual, tolerance = 1e-12, info = nm)
    rule <- (colSums(round(ip, 4) > rep(round(obs, 4), each = nrow(ip))) + 1) / (nrow(ip) + 1)
    expect_equal(unname(rule), pp$p_value, info = nm)
    expect_equal(pv, pp$p_value, info = nm)
  }


  # CCA with R-squared, with adjusted R-squared, and with the same
  # permutations as cca(). ====

  cs <- ref$cases$mite_env_chi
  h1 <- fit_case(cs, permutations = 99L, seed = 3L)
  expect_identical(attr(h1, 'method'), 'cca')
  expect_identical(attr(h1, 'n_perm'), 99L)
  ca <- cca(mite, data = meta, formula = ~ ., permutations = 99L, seed = 3L)
  expect_equal(attr(h1, 'unions')$adj_r_squared[[31]], attr(ca, 'adj_r_squared'), tolerance = 1e-12)
  expect_equal(attr(h1, 'unions')$r_squared[[31]], attr(ca, 'r_squared'), tolerance = 1e-12)
  h2 <- fit_case(ref$cases$mite_env_chi_r2)
  expect_null(attr(h2, 'n_perm'))
  expect_true(all(is.na(attr(h2, 'unions')$adj_r_squared)))
  expect_stdout(print(h1), 'CCA \\(adjusted R-squared from 99 permutations\\)')
  expect_stdout(print(h2), 'by CCA: 70')


  # Identical for any number of threads, tests included. ====

  for (cpus in 2:4) {
    expect_identical(fit_case(ref$cases$vare6_hel, cpus = cpus), fit_case(ref$cases$vare6_hel, cpus = 1L), info = cpus)
    expect_identical(fit_case(ref$cases$mite_env_chi, cpus = cpus), fit_case(ref$cases$mite_env_chi, cpus = 1L), info = cpus)
    for (x in list(mite, bray(mite))) {
      a <- varpart_hierarchical(x, w = ~ SubsDens + WatrCont, g = ~ Substrate + Topo, data = meta,
                                norm = if (is.matrix(x)) 'hellinger' else 'none', test_permutations = 99, cpus = 1L)
      b <- varpart_hierarchical(x, w = ~ SubsDens + WatrCont, g = ~ Substrate + Topo, data = meta,
                                norm = if (is.matrix(x)) 'hellinger' else 'none', test_permutations = 99, cpus = cpus)
      expect_identical(a, b, info = cpus)
      a <- varpart_hierarchical(x, ~ SubsDens + WatrCont + Topo, data = meta,
                                norm = if (is.matrix(x)) 'hellinger' else 'none', test_permutations = 49, cpus = 1L)
      b <- varpart_hierarchical(x, ~ SubsDens + WatrCont + Topo, data = meta,
                                norm = if (is.matrix(x)) 'hellinger' else 'none', test_permutations = 49, cpus = cpus)
      expect_identical(a, b, info = cpus)
    }
  }


  # More sets: up to 13 without a warning, at most 20. ====

  set.seed(5)
  xs <- as.data.frame(matrix(stats::rnorm(70 * 14), 70))
  h  <- varpart_hierarchical(mite, xs[, 1:6], norm = 'hellinger')
  expect_equal(sum(h$individual), attr(h, 'explained'), tolerance = 1e-12)
  expect_identical(nrow(attr(h, 'commonalities')), 63L)
  expect_identical(get_mieco(h, 'plots'), 'bar')
  expect_warning(h <- varpart_hierarchical(mite, xs, norm = 'hellinger'), '16,383 unions')
  expect_equal(sum(h$individual), attr(h, 'explained'), tolerance = 1e-12)
  # Each importance from the unions, by the definition (orders of entry).
  h  <- varpart_hierarchical(mite, xs[, 1:6], norm = 'hellinger')
  un <- attr(h, 'unions')
  key <- vapply(unlist(lapply(1:6, function (j) utils::combn(6, j, simplify = FALSE)), recursive = FALSE),
                function (s) paste(s, collapse = ','), '')
  val <- function (s) if (!length(s)) 0 else un$adj_r_squared[[match(paste(sort(s), collapse = ','), key)]]
  sh  <- vapply(1:6, function (j) {
    others <- setdiff(1:6, j)
    sum(vapply(0:5, function (sz) {
      subs <- if (sz == 0) list(integer(0)) else utils::combn(others, sz, simplify = FALSE)
      sum(vapply(subs, function (s) val(c(s, j)) - val(s), 0)) * factorial(sz) * factorial(5 - sz) / factorial(6)
    }, 0))
  }, 0)
  expect_equal(h$individual, sh, tolerance = 1e-12)

  # A set that explains nothing, and samples with missing values.
  h <- varpart_hierarchical(mite, env = ~ WatrCont, noise = dat$noise_m, data = meta, norm = 'hellinger')
  expect_true(h$individual[[2]] < 0.02)
  mna <- meta
  mna$WatrCont[3] <- NA
  expect_warning(h <- varpart_hierarchical(mite, ~ SubsDens + WatrCont, data = mna, norm = 'hellinger'), class = 'mieco_na_dropped')
  expect_identical(attr(h, 'n'), 69L)
  expect_warning(h <- varpart_hierarchical(bray(mite), ~ SubsDens + WatrCont, data = mna), class = 'mieco_na_dropped')
  expect_identical(attr(h, 'n'), 69L)

#})

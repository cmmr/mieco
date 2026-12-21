# (Validation tier. The build tier's tests/full/build/test-varpart_hierarchical.r has the rest.)

#test_that("varpart_hierarchical", {

  # Inputs and reference results, written by
  # data-raw/expected/varpart_hierarchical.r.
  ref <- readRDS(file.path('..', 'expected', 'varpart_hierarchical.rds'))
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


  # The test. ====

  t1 <- varpart_hierarchical(mite, ~ SubsDens + WatrCont + Topo, data = meta, norm = 'hellinger',
                             test_permutations = 19, cpus = 1L)

  # Permutation i of set j is the generator's (i - 1) * k + j.
  pm <- .Call(C_perm_indices, 70L, 19L * 3L, NULL, 0L)
  d  <- meta[, c('SubsDens', 'WatrCont', 'Topo')]
  ip <- t(vapply(seq_len(19), function (i) {
    for (j in 1:3) d[[j]] <- meta[[names(d)[[j]]]][pm[, (i - 1) * 3 + j]]
    varpart_hierarchical(mite, d, norm = 'hellinger')$individual
  }, numeric(3)))
  expect_equal(unname(attr(t1, 'individual_perm')), ip, tolerance = 1e-12)


  # Plots. ====

  grDevices::pdf(NULL)
  grDevices::dev.off()
  grDevices::pdf(NULL)
  grDevices::dev.off()


  # Errors and warnings. ====

  big <- as.data.frame(matrix(stats::rnorm(70 * 21), 70))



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
  expect_warning(h <- varpart_hierarchical(mite, xs, norm = 'hellinger'), '16,383 unions')
  expect_equal(sum(h$individual), attr(h, 'explained'), tolerance = 1e-12)

#})

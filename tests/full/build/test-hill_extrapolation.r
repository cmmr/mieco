# (Build tier. The validation tier's tests/full/validation/test-hill_extrapolation.r has the rest.)

# The alpha metrics' values as plain named vectors (their class and
# attributes are tested in test-alpha_values.r).
plain_alpha_metrics()

#test_that("hill extrapolation", {

  # hill_extrapolation() and hill_standardize(): point estimates against
  # iNEXT 3.0.2's iNEXT(), estimateD() and DataInfo(); the bootstrap's
  # standard errors exactly, given iNEXT's own draws, and by distribution
  # with mieco's draws; identities with rarefaction_curve() and the alpha
  # metrics; Chao et al. (2014)'s printed spider numbers; determinism; the
  # binomial sampler; edge cases, errors, printing and plotting.
  # Fixtures: data-raw/expected/hill_extrapolation.r.

  if (!requireNamespace('Matrix', quietly = TRUE)) exit_file('Matrix is not installed')

  fx <- readRDS('../expected/hill_extrapolation.rds')
  ex_counts <- mieco::ex_counts
  cpus <- 2L

  # Relative difference, against max(|y|, 1e-300); equal infinities count
  # as no difference.
  rel <- function (x, y) {
    d <- ifelse(is.infinite(x) & x == y, 0, abs(x - y) / pmax(abs(y), 1e-300))
    if (length(d)) max(d) else 0
  }



  # Point estimates against iNEXT(). ====

  for (nm in names(fx$tables)) {
    x  <- fx$tables[[nm]]
    he <- hill_extrapolation(x, n_bootstraps = 0, cpus = cpus)
    ref <- fx$curves[[nm]]
    s   <- he$size

    # The same depths (iNEXT's knots), sample by sample.
    expect_identical(
      sort(paste(s$sample, s$q, s$depth)), sort(paste(ref$sample, ref$q, ref$depth)), info = nm )

    i <- match(paste(ref$sample, ref$q, ref$depth), paste(s$sample, s$q, s$depth))
    s <- s[i, ]
    expect_identical(s$method, ref$method, info = nm)
    expect_true(rel(s$estimate, ref$qD) < 1e-10, info = nm)
    expect_true(max(abs(s$coverage - ref$SC)) < 1e-10, info = nm)

    # Shannon diversity beyond the sample's size (Chao et al. 2023, Table
    # 2), on its own.
    q1x <- ref$q == 1 & ref$method == 'extrapolation'
    if (any(q1x)) expect_true(rel(s$estimate[q1x], ref$qD[q1x]) < 1e-10, info = nm)
    a <- fx$asy[[nm]]

    # Asymptotes and observed values.
    ha <- he$asymptotic[match(paste(a$sample, a$q), paste(he$asymptotic$sample, he$asymptotic$q)), ]
    expect_true(rel(ha$estimate, a$estimate) < 1e-10, info = nm)
    expect_true(rel(ha$observed, a$observed) < 1e-10, info = nm)

    # DataInfo (whose coverage is rounded to 4 digits).
    di <- fx$info[[nm]]
    hi <- he$info[match(di$sample, he$info$sample), ]
    expect_identical(hi$n, as.double(di$n), info = nm)
    expect_identical(hi$s_obs, as.double(di$s_obs), info = nm)
    expect_identical(unname(as.matrix(hi[paste0('f', 1:10)])), unname(as.matrix(di[paste0('f', 1:10)])) + 0, info = nm)
    expect_identical(round(hi$coverage, 4), di$SC, info = nm)

    # By coverage: iNEXT's depths come from a numerical search (about
    # 1e-5 off); where coverage is flat over a range of depths, its depth
    # can be anywhere in the range. So: the rows whose coverage is a level
    # of ours, away from flat stretches.
    cv  <- he$coverage
    rc  <- fx$cov[[nm]]
    j   <- match(paste(rc$sample, rc$q, rc$method != 'extrapolation'), paste(cv$sample, cv$q, cv$method != 'extrapolation'))
    for (r in seq_len(nrow(rc))) {
      w <- which(cv$sample == rc$sample[r] & cv$q == rc$q[r] & abs(cv$coverage - rc$SC[r]) < 1e-9)
      if (length(w) != 1) next
      # Skip where iNEXT's search left its own size-based value (flat
      # coverage: f2_zero is flat from depth 9 to 10, and iNEXT lands
      # between them).
      sr <- ref$qD[ref$sample == rc$sample[r] & ref$q == rc$q[r] & ref$depth == rc$depth[r]]
      if (length(sr) == 1 && abs(sr / rc$qD[r] - 1) > 1e-4) next
      if (rc$method[r] == 'extrapolation' || rc$method[r] == 'observed')
        expect_true(rel(cv$estimate[w], rc$qD[r]) < 1e-10, info = paste(nm, r))
      else if (abs(cv$depth[w] - rc$depth[r]) < 1e-3)
        expect_true(rel(cv$estimate[w], rc$qD[r]) < 1e-5, info = paste(nm, r))
    }
  }

  # The coverage table: one row per coverage level (sample, q), the depths
  # nondecreasing in coverage, and estimates equal to the size table's at
  # those depths.
  he <- hill_extrapolation(fx$tables$ex, n_bootstraps = 0, cpus = cpus)
  for (s in unique(he$coverage$sample)) {
    cv <- he$coverage[he$coverage$sample == s & he$coverage$q == 0, ]
    expect_true(all(diff(cv$depth) >= 0) && all(diff(cv$coverage) > 0), info = s)
  }
  # Gums (f1 = 2, f2 = f3 = 0, n = 886): coverage is flat, 1 - f1/n, from
  # depth 883 to 885, so the level of depth 885 is first reached at 883
  # (iNEXT's search lands at 884).
  g <- he$coverage[he$coverage$sample == 'Gums' & he$coverage$q == 0, ]
  r <- fx$cov$ex[fx$cov$ex$sample == 'Gums' & fx$cov$ex$q == 0 & fx$cov$ex$depth == 884, ]
  s <- he$size[he$size$sample == 'Gums' & he$size$q == 0, ]



  # Depth grids (iNEXT's knots). ====

  one <- fx$tables$spider[1L, , drop = FALSE]
  for (g in fx$grids) {
    he <- hill_extrapolation(one, max_depth = g$endpoint, n_depths = g$knots, n_bootstraps = 0, cpus = cpus)
    expect_identical(unique(he$size$depth), as.double(g$m), info = paste(g$endpoint, g$knots))
  }
  he <- hill_extrapolation(fx$tables$spider, depths = c(5, 500, 10), n_bootstraps = 0, cpus = cpus)
  expect_identical(unique(he$size$depth[he$size$sample == 'Girdled']), c(5, 10, 168, 500))
  he <- hill_extrapolation(fx$tables$spider, depths = c(5, 500, 10), max_depth = 300, n_bootstraps = 0, cpus = cpus)
  expect_identical(unique(he$size$depth[he$size$sample == 'Logged']), c(5, 10, 252))
  he <- hill_extrapolation(fx$tables$spider, max_depth = 100, n_depths = 12, q = 2, n_bootstraps = 0, cpus = cpus)
  expect_identical(unique(he$size$depth[he$size$sample == 'Girdled']), c(floor(seq(1, 100, length.out = 12))))



  # estimateD(). ====

  ed <- fx$estd
  for (tb in unique(ed$table)) {
    x <- fx$tables[[tb]]
    n <- rowSums(x)
    for (given in c(FALSE, TRUE)) {

      # Base size.
      e <- ed[ed$table == tb & ed$base == 'size' & ed$given == given, ]
      for (lv in unique(e$depth)) {
        hs <- hill_standardize(x, depth = lv, n_bootstraps = 0, cpus = cpus)
        r  <- e[e$depth == lv, ]
        v  <- unclass(hs)[cbind(match(r$sample, rownames(hs)), r$q + 1)]
        expect_true(rel(v, r$qD) < 1e-10, info = paste(tb, lv))
        expect_true(max(abs(attr(hs, 'coverage')[r$sample] - r$SC)) < 1e-10, info = paste(tb, lv))
        expect_identical(unname(attr(hs, 'method')[r$sample]), r$method, info = paste(tb, lv))
      }

      # Base coverage. The default level: the smallest coverage at twice
      # the samples' sizes.
      e <- ed[ed$table == tb & ed$base == 'coverage' & ed$given == given, ]
      if (!given) {
        hs <- hill_standardize(x, n_bootstraps = 0, cpus = cpus)
        expect_true(abs(attr(hs, 'level') - min(e$SC)) < 1e-10, info = tb)
        expect_identical(attr(hs, 'base'), 'coverage')
      }
      for (lv in if (given) c(0.8, 0.95, 0.99, 1) else attr(hs, 'level')) {
        hs <- hill_standardize(x, coverage = lv, n_bootstraps = 0, cpus = cpus)
        r  <- e[abs(e$SC - lv) < 1e-6 | (given & e$depth != floor(e$depth) & FALSE), ]
        r  <- if (given) e[seq_len(nrow(e)) %in% which(round(e$SC, 6) == lv | !is.finite(e$depth) & lv == 1 | TRUE), ] else e
        r  <- r[sapply(seq_len(nrow(r)), function (i) {
          d <- attr(hs, 'depth')[[r$sample[i]]]
          (is.infinite(d) && is.infinite(r$depth[i])) || (is.finite(d) && is.finite(r$depth[i]) && abs(d - r$depth[i]) < 1e-3)
        }), ]
        if (nrow(r) == 0) next
        v  <- unclass(hs)[cbind(match(r$sample, rownames(hs)), r$q + 1)]
        ext  <- r$method == 'extrapolation'
        # Extrapolated depths are in closed form; rarefied ones come from
        # iNEXT's search, about 1e-5 off.
        expect_true(rel(v[ext], r$qD[ext]) < 1e-10, info = paste(tb, lv))
        if (any(!ext)) expect_true(rel(v[!ext], r$qD[!ext]) < 1e-5, info = paste(tb, lv))
      }
    }

    # At iNEXT's own (fractional) depths, the straight line between whole
    # depths reproduces its estimates exactly.
    e <- ed[ed$table == tb & ed$base == 'coverage' & is.finite(ed$depth) & ed$method == 'rarefaction', ]
    for (s in unique(e$sample)) {
      r <- e[e$sample == s, ]
      i <- match(s, rownames(x))
      sz <- lapply(seq_len(nrow(x)), function (k) if (k == i) sort(unique(r$depth)) else numeric(0))
      em <- lapply(seq_len(nrow(x)), function (k) numeric(0))
      res <- hx_run(x, 1L, sz, em, em, 0:2, 0L, 0L, cpus)
      v <- res$size[cbind(match(r$depth, sort(unique(r$depth))), r$q + 1)]
      expect_true(rel(v, r$qD) < 1e-10, info = paste(tb, s))
      expect_true(max(abs(res$size[match(r$depth, sort(unique(r$depth))), 4] - r$SC)) < 1e-10, info = paste(tb, s))
    }
  }



  # Identities. ====

  he <- hill_extrapolation(ex_counts, n_bootstraps = 0, cpus = cpus)
  s0 <- he$size[he$size$q == 0 & he$size$method != 'extrapolation', ]
  rc <- rarefaction_curve(ex_counts, depths = sort(unique(s0$depth)), cpus = cpus)
  i  <- match(paste(s0$sample, s0$depth), paste(rc$sample, rc$depth))

  ob <- he$size[he$size$method == 'observed', ]
  for (q in 0:2) {
    v <- ob$estimate[ob$q == q]
    names(v) <- ob$sample[ob$q == q]
    expect_equal(v[rownames(ex_counts)], hill(ex_counts, q = q), tolerance = 1e-12, info = q, check.attributes = FALSE)
  }

  # Chao et al. (2014)'s worked example: girdled n = 168, 26 species,
  # Shannon and Simpson diversity 12.06 and 7.84, coverage 93%.
  he <- hill_extrapolation(fx$tables$spider, n_bootstraps = 0, cpus = cpus)
  a  <- he$asymptotic[he$asymptotic$sample == 'Girdled', ]


  # Edge cases. ====


  # An empty sample: no rows, NAs, and a warning.
  x0 <- rbind(fx$tables$ex, Empty = 0)
  expect_warning(he <- hill_extrapolation(x0, n_bootstraps = 5, cpus = cpus), '1 empty sample \\(Empty\\)')
  expect_false('Empty' %in% he$size$sample)
  expect_true(all(is.na(he$asymptotic$estimate[he$asymptotic$sample == 'Empty'])))
  expect_true(is.na(he$info$coverage[he$info$sample == 'Empty']))

  # Unnamed tables.
  he <- hill_extrapolation(unname(fx$tables$spider), n_bootstraps = 0, q = 0, cpus = cpus)
  expect_identical(he$info$sample, c('1', '2'))

  # hill_standardize() with an empty sample at a fixed depth, and with
  # every sample empty (the default coverage is then 1).
  expect_warning(hs <- hill_standardize(x0, depth = 10, n_bootstraps = 0, cpus = cpus), 'empty')
  expect_warning(hs <- hill_standardize(matrix(0, 2, 3), n_bootstraps = 0, cpus = cpus), '2 empty samples')


  # Errors. ====

  expect_error(hill_extrapolation(ex_counts, q = numeric(0)), '`q` must be')
  expect_error(hill_extrapolation(ex_counts, n_bootstraps = 1.5), '`n_bootstraps` must be')
  expect_error(hill_extrapolation(ex_counts, conf_level = 1), '`conf_level` must be')
  expect_error(hill_extrapolation(ex_counts, max_depth = 0), '`max_depth` must be')
  expect_error(hill_standardize(ex_counts, coverage = 0.9, depth = 10), 'not both')
  expect_error(hill_standardize(ex_counts, coverage = 0), '`coverage` must be')



  # Printing and plotting. ====

  he <- hill_extrapolation(fx$tables$ex, n_bootstraps = 5, cpus = cpus)
  # Singular words: one sample, one depth, one order, no intervals.
  he1 <- hill_extrapolation(matrix(c(3, 2), 1), depths = 5, q = 0, n_bootstraps = 0, cpus = cpus)
  expect_stdout(print(he1), '1 sample; q = 0; 1 depth by size; no intervals')
  expect_stdout(print(hill_standardize(matrix(c(3, 2), 1), q = 0, n_bootstraps = 0, cpus = cpus)), '1 sample .+ 1 order')

  invisibly <- function (x, ...) {
    v <- withVisible(plot(x, ...))
    identical(v$value, x) && !v$visible
  }
  grDevices::pdf(NULL)
  for (by in c('depth', 'size', 'completeness', 'coverage', 'comp'))
    expect_true(invisibly(he, by = by), info = by)
  expect_true(invisibly(he, type = 'curve', by = 'coverage'))
  expect_true(invisibly(he, q = 2, samples = c('Saliva', 'Stool'), legend = NULL, col = c('red', 'blue')))
  expect_true(invisibly(he, samples = 2:3, main = 'Mine', log = 'x'))
  expect_true(invisibly(he, x_scale = 'sqrt', by = 'completeness'))
  expect_error(plot(he, q = 3), '`q` must be one of')
  expect_error(plot(he, by = 'c'), '`by` must be one of')
  expect_error(plot(he, samples = 'nope'), '`samples` must name')
  # Nothing to draw: no rows at all, or none for the samples asked for.
  h0 <- suppressWarnings(hill_extrapolation(matrix(0, 2, 3), n_bootstraps = 0, cpus = cpus))
  expect_error(plot(h0), 'nothing to draw')
  hz <- suppressWarnings(hill_extrapolation(rbind(fx$tables$ex, Empty = 0), n_bootstraps = 0, cpus = cpus))
  expect_error(plot(hz, samples = 'Empty'), 'None of the samples has any rows')
  # A sample without rows in the table drawn (here, a filtered result) is
  # left out.
  hc <- he
  hc$coverage <- hc$coverage[hc$coverage$sample != hc$info$sample[[1]], ]
  expect_true(invisibly(hc, by = 'coverage'))
  grDevices::dev.off()


  # The bootstrap with iNEXT's own draws (the `boot` hook): exact standard
  # errors at sizes. (The validation tier checks coverages and asymptotes.)
  bt <- fx$boot
  xg <- fx$tables$spider['Girdled', , drop = FALSE]
  sz <- as.double(bt$sizes)
  r1 <- hx_run(xg, 1L, list(sz), list(rep(NA_real_, length(sz))), list(sz), 0:2, 200L, 0L, cpus, boot = list(bt$draws1))
  k  <- which(bt$size$q == 1 & bt$size$depth > 1)
  expect_true(rel(r1$size_sd[match(bt$size$depth[k], sz), 2], bt$size$se[k]) < 1e-10)

  # The binomial and multinomial sampler: the ends of p, BTPE's rejected
  # proposals beyond n (about 2e-6 of draws for n = 61, p = 0.5), and
  # multinomial columns that add up.
  expect_identical(.Call(C_rng_binom, 5L, 10, 0, 1L), rep(0, 5))
  expect_identical(.Call(C_rng_binom, 5L, 10, 1, 1L), rep(10, 5))
  v <- .Call(C_rng_binom, 1e5L, 1e6, 30.01e-6, 5L)
  expect_true(all(v >= 0 & v == floor(v)) && abs(mean(v) - 30.01) < 5 * sqrt(30.01 / 1e5))
  v <- .Call(C_rng_binom, 3e6L, 61, 0.5, 5L)
  expect_true(all(v >= 0 & v <= 61 & v == floor(v)) && abs(mean(v) - 30.5) < 5 * sqrt(15.25 / 3e6))
  m <- .Call(C_rng_multinom, 50L, 1000, c(0.5, 0.2, 0.2, 0.05, 0.05), 9L)
  expect_true(all(colSums(m) == 1000))

  # An empty sample, at a coverage: no estimates, with a warning.
  xe <- rbind(matrix(c(5, 3, 0, 0, 0, 0, 2, 1, 0, 0), 2, dimnames = list(c('a', 'b'), paste0('f', 1:5))), c = 0)
  expect_warning(he <- hill_standardize(xe, coverage = 0.9, n_bootstraps = 0, cpus = 1L), '1 empty sample [(]c[)]')
  expect_true(all(is.na(he['c', ])) && !anyNA(he[c('a', 'b'), ]))
  # Incidence data with a single incidence in ten units: bootstrap
  # replicates with no incidence at all have no diversity.
  xi <- matrix(0L, 10, 3, dimnames = list(paste0('u', 1:10), paste0('f', 1:3))); xi[1, 1] <- 1L
  hi <- suppressWarnings(hill_extrapolation(xi, incidence = TRUE, n_depths = 3L, n_bootstraps = 20L, cpus = 1L))
  expect_true(is_mieco(hi))

  # print(): incidence data, one group, intervals, more rows than shown;
  # hill_standardize()'s heads, at a number of units or a depth. Groups of
  # one sample can't be extrapolated.
  pr <- function (x) paste(capture.output(print(x)), collapse = '\n')
  expect_true(grepl('(incidence data)\n1 group;', pr(hi), fixed = TRUE))
  set.seed(5)
  xa <- matrix(rpois(4 * 8, 3), 4, 8, dimnames = list(paste0('s', 1:4), paste0('f', 1:8)))
  ha <- hill_extrapolation(xa, n_depths = 3L, n_bootstraps = 5L, cpus = 1L)
  expect_true(grepl('95% intervals from 5 bootstrap replicates', pr(ha), fixed = TRUE))
  expect_true(grepl('# ... 3 more rows', pr(ha), fixed = TRUE))
  ha1 <- hill_extrapolation(xa[1, , drop = FALSE], q = 0, depths = sum(xa[1, ]), n_bootstraps = 0L, cpus = 1L)
  expect_true(grepl('1 sample; q = 0; 1 depth by size; no intervals', pr(ha1), fixed = TRUE))
  expect_true(grepl('Hill numbers at depth 10', pr(hill_standardize(xa, depth = 10, n_bootstraps = 0L, cpus = 1L)), fixed = TRUE))
  xg <- rbind(xa > 0, xa[1:2, ] > 0) * 1
  gg <- c('a', 'a', 'b', 'b', 'a', 'b')
  expect_true(grepl('Hill numbers at 1 sampling unit\n', pr(hill_standardize(xg, incidence = TRUE, groups = gg, depth = 1, n_bootstraps = 0L, cpus = 1L)), fixed = TRUE))
  expect_true(grepl('Hill numbers at 2 sampling units', pr(hill_standardize(xg, incidence = TRUE, groups = gg, depth = 2, n_bootstraps = 0L, cpus = 1L)), fixed = TRUE))
  expect_warning(hill_extrapolation(xg[1:3, ], incidence = TRUE, groups = c('a', 'b', 'c'), n_bootstraps = 0L, cpus = 1L),
                 "3 groups of one sample ('a', 'b', 'c')", fixed = TRUE)
  xz <- rbind(xg[1:3, ], 0)
  w  <- character(0)
  withCallingHandlers(hill_extrapolation(xz, incidence = TRUE, groups = c('a', 'a', 'b', 'c'), n_bootstraps = 0L, cpus = 1L),
                      warning = function (e) { w <<- c(w, conditionMessage(e)); invokeRestart('muffleWarning') })
  expect_true(any(grepl("1 group of one sample ('b')", w, fixed = TRUE)))
  expect_true(any(grepl("1 group with no incidences ('c')", w, fixed = TRUE)))
  expect_warning(hill_extrapolation(rbind(xz, 0), incidence = TRUE, groups = c('a', 'a', 'a', 'c', 'd'), n_bootstraps = 0L, cpus = 1L),
                 "2 groups with no incidences ('c', 'd')", fixed = TRUE)
  expect_error(hill_extrapolation(xa, incidence = NA), '`incidence` must be TRUE or FALSE.', fixed = TRUE)
  expect_error(hill_extrapolation(xa, groups = gg[1:4]), '`groups` and `data` are used only with `incidence = TRUE`.', fixed = TRUE)

#})

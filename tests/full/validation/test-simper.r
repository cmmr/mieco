# (Validation tier. The build tier's tests/full/build/test-simper.r has the rest.)

#test_that("simper", {

  # Threads: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- if (at_home()) 4L else 2L

  cols <- c('pair', 'feature', 'average', 'sd', 'ratio', 'mean_a', 'mean_b',
            'cumsum', 'p_value', 'p_adjusted')

  set.seed(4)
  cnt <- matrix(rpois(18 * 15, 3) * rbinom(18 * 15, 1, 0.5), 18, 15,
    dimnames = list(paste0('S', 1:18), paste0('T', 1:15)) )
  cnt[, 1] <- cnt[, 1] + 1L
  cnt[, 'T7'] <- 0L
  grp <- rep(c('a', 'b', 'c'), c(7, 6, 5))
  cnt[grp == 'c', 2] <- cnt[grp == 'c', 2] + 6L


  # Stored results from vegan::simper() and summary() of it, on each pair's
  # samples with the induced permutations. p-values follow Clarke's "at
  # least as large" rule, where vegan counts only larger permuted averages:
  # they are checked against a direct computation of the rule on the same
  # permutations, and are never smaller than vegan's. ====

  # Clarke's p-values for one pair, directly: each sample pair's taxon
  # contributions, and for each permutation (permuted sample a takes the
  # label lab[p[a]]) the mean over the pairs whose labels differ.
  clarke_p <- function (x, lab, perms) {
    m  <- nrow(x)
    ij <- which(lower.tri(diag(m)), arr.ind = TRUE)
    tt <- rowSums(x)
    cc <- abs(x[ij[, 1], , drop = FALSE] - x[ij[, 2], , drop = FALSE]) /
          (tt[ij[, 1]] + tt[ij[, 2]])
    avg <- function (l) colMeans(cc[l[ij[, 1]] != l[ij[, 2]], , drop = FALSE])
    obs <- avg(lab)
    cnt <- numeric(ncol(x))
    for (b in seq_len(nrow(perms))) {
      pa  <- avg(lab[perms[b, ]])
      cnt <- cnt + (pa >= obs - 1e-7 * obs)
    }
    p <- (cnt + 1) / (nrow(perms) + 1)
    p[obs == 0] <- NA_real_
    stats::setNames(p, colnames(x))
  }

  if (at_home()) {

    ref <- readRDS(file.path('..', 'expected', 'simper.rds'))

    for (cs in ref$cases) {

      lbl <- cs$name
      res <- simper(cs$counts, cs$groups, norm = cs$norm,
                    permutations = cs$perms, cpus = 1)
      ex  <- cs$expected

      expect_true(is_mieco(res, 'simper') && is.data.frame(res), info = lbl)
      expect_identical(get_mieco(res, 'kind'), c('simper', 'features'), info = lbl)
      expect_identical(names(res), cols, info = lbl)
      expect_identical(unique(res$pair), unique(ex$pair), info = lbl)
      expect_identical(attr(res, 'permutation'), 'supplied matrix', info = lbl)
      expect_identical(attr(res, 'n_perm'), nrow(cs$perms), info = lbl)

      for (pr in unique(ex$pair)) {
        r <- res[res$pair == pr, ]
        e <- ex[ex$pair == pr, ]
        info <- paste(lbl, pr)

        # The same order of taxa, by decreasing average (ties in the order
        # of the columns).
        expect_identical(r$feature, e$taxon, info = info)

        for (v in c('average', 'sd', 'ratio', 'mean_a', 'mean_b', 'cumsum'))
          expect_equal(r[[v]], e[[v]], tolerance = 1e-10, info = paste(info, v))

        ab  <- strsplit(pr, '-', fixed = TRUE)[[1]]
        idx <- which(as.character(cs$groups) %in% ab)
        x   <- as.matrix(cs$counts)[idx, , drop = FALSE]
        if (identical(cs$norm, 'percent')) x <- x / rowSums(x)
        cp  <- clarke_p(x, as.character(cs$groups)[idx],
                        mieco:::induced_perms(cs$perms, idx))
        expect_equal(r$p_value, unname(cp[r$feature]), info = info)
        ok <- !is.na(e$p_value)
        expect_identical(is.na(r$p_value), is.na(e$p_value), info = info)
        expect_true(all(r$p_value[ok] >= e$p_value[ok]), info = info)
        expect_equal(attr(res, 'overall')[[pr]], e$overall[[1]], tolerance = 1e-10, info = info)
        expect_equal(r$p_adjusted, p.adjust(r$p_value, 'BH'), info = info)
      }

      # Results are identical for any number of threads.
      for (cpus in 2:max_cpus)
        expect_identical(
          simper(cs$counts, cs$groups, norm = cs$norm,
                 permutations = cs$perms, cpus = cpus),
          res, info = paste(lbl, cpus) )

      # The blocked permutations stay within the blocks; `strata` gives
      # random ones within them too.
      if (!is.null(cs$blocks)) {
        st <- simper(cs$counts, cs$groups, strata = cs$blocks,
                     permutations = 99, cpus = 1)
        expect_identical(attr(st, 'permutation'), 'within strata', info = lbl)
        expect_equal(st$average, res$average, info = lbl)
        expect_identical(simper(cs$counts, cs$groups, strata = cs$blocks,
                                permutations = 99, cpus = max_cpus), st, info = lbl)
      }
    }
  }



  # The averages sum to the mean between-group Bray-Curtis
  # dissimilarity. ====

  res <- simper(cnt, grp, permutations = 99, cpus = 1)


  # Seeds and threads: reproducible, and the same for any `cpus`. ====


  st <- rep(1:3, 6)
  expect_identical(simper(cnt, grp, strata = st, permutations = 199, cpus = 1),
                   simper(cnt, grp, strata = st, permutations = 199, cpus = max_cpus))

  # A larger table, so that the observed sums split over several tasks.
  set.seed(5)
  big <- matrix(rpois(60 * 700, 1) * rbinom(60 * 700, 1, 0.2), 60, 700)
  big[, 1] <- big[, 1] + 1L
  bg  <- rep(c('u', 'v'), 30)
  b1  <- simper(big, bg, permutations = 49, cpus = 1)
  expect_identical(simper(big, bg, permutations = 49, cpus = max_cpus), b1)

  # A supplied matrix is cut down to each pair, as in the pairwise tests.
  set.seed(6)



  # Inputs: sparse tables, margin, data, names. ====

  if (requireNamespace('Matrix', quietly = TRUE)) {
    sp <- Matrix::Matrix(cnt, sparse = TRUE)
    expect_equal(no_mieco(simper(sp, grp, permutations = 99, cpus = 1)), no_mieco(res), tolerance = 1e-12)
    expect_equal(no_mieco(simper(Matrix::t(sp), grp, margin = 2, permutations = 99, cpus = 1)), no_mieco(res), tolerance = 1e-12)
  }

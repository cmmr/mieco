# (Validation tier. The build tier's tests/full/build/test-permanova.r has the rest.)

#test_that("permanova", {

  ex   <- readRDS('../expected/permanova.rds')
  d    <- bray(ex$counts)
  meta <- ex$meta



  # Same tables as the reference, given the same permutations: stored
  # results. Every permuted F, and so every p-value, matches exactly. ====

  for (cs in ex$cases) {

    obj <- permanova(
      d, data = meta, formula = stats::as.formula(cs$formula), by = cs$by,
      permutations = ex$perms, cpus = 1 )
    res <- obj$table

    info <- paste(cs$formula, cs$by)
    tbl  <- unname(as.matrix(res))
    rows <- rownames(res)

    if (cs$ref == 'dbrda') { # No Total row or R2 column.
      keep <- !rows %in% c('Conditional', 'Total')
      tbl  <- tbl[keep, -3, drop = FALSE]
      rows <- rows[keep]
    }

    expect_identical(rows, cs$rows, info = info)
    expect_equal(tbl[, -ncol(tbl)], cs$table[, -ncol(tbl)], tolerance = 1e-10, info = info)
    expect_identical(tbl[, ncol(tbl)], cs$table[, ncol(tbl)], info = info)

    if (!is.null(cs$f_perm))
      expect_equal(unname(attr(res, 'f_perm')), cs$f_perm, tolerance = 1e-10, info = info)

    # The model as a whole: the "Model" row of by = 'overall'.
    if (cs$by == 'overall') {
      expect_identical(obj$statistic[['F']], res[['F']][rownames(res) == 'Model'], info = info)
      expect_identical(obj$p_value, res[['Pr(>F)']][rownames(res) == 'Model'], info = info)
      expect_identical(attr(obj, 'f_perm'), unname(attr(res, 'f_perm')[, 'Model']), info = info)
    }
  }

  # Ordered factors, poly(), character and logical columns, unbalanced
  # and unused levels, permutations within blocks, and the one-factor
  # path with 500 samples.
  sets <- list(
    meta2  = list(d = d,                  data = ex$meta2,   perms = ex$perms),
    blocks = list(d = d,                  data = meta,       perms = ex$block_perms),
    n500   = list(d = bray(ex$counts500), data = ex$meta500, perms = ex$perms500) )

  for (cs in ex$more_cases) {

    s   <- sets[[cs$set]]
    res <- permanova(
      s$d, data = s$data, formula = stats::as.formula(cs$formula), by = cs$by,
      permutations = s$perms, cpus = 2 )$table

    info <- paste(cs$set, cs$formula, cs$by)
    tbl  <- unname(as.matrix(res))

    expect_identical(rownames(res), cs$rows, info = info)
    expect_equal(tbl[, -ncol(tbl)], cs$table[, -ncol(tbl)], tolerance = 1e-10, info = info)
    expect_identical(tbl[, ncol(tbl)], cs$table[, ncol(tbl)], info = info)

    if (!is.null(cs$f_perm))
      expect_equal(unname(attr(res, 'f_perm')), cs$f_perm, tolerance = 1e-10, info = info)
  }



  # Deterministic: the same for any number of cpus, and from run to run. ====

  for (f in list(~ trt, ~ trt * site + ph, ~ ph + Condition(site))) {
    r1 <- permanova(d, data = meta, formula = f, by = 'terms', permutations = 199, seed = 7, cpus = 1)
    r3 <- permanova(d, data = meta, formula = f, by = 'terms', permutations = 199, seed = 7, cpus = 3)
    expect_identical(r1, r3, info = deparse(f))
    expect_identical(r1, permanova(d, data = meta, formula = f, by = 'terms', permutations = 199, seed = 7, cpus = 1))
  }

#})

# (Build tier. The validation tier's tests/full/validation/test-permanova.r has the rest.)

#test_that("permanova", {

  ex   <- readRDS('../expected/permanova.rds')
  d    <- bray(ex$counts)
  meta <- ex$meta



  # Result format. ====

  obj <- permanova(d, data = meta, formula = ~ trt + ph, by = 'terms', permutations = 99, cpus = 1)
  res <- obj$table

  expect_identical(class(obj), 'mieco'); expect_identical(attr(obj, '.mieco')$kind, c('permanova', 'test'))
  expect_identical(
    names(obj),
    c('statistic', 'p_value', 'z', 'n_perm', 'n_samples', 'r2', 'table', 'by', 'pairwise', 'p_adjust', 'permutation') )
  expect_identical(names(obj$statistic), 'F')
  expect_identical(obj$n_perm, 99L)
  expect_identical(obj$by, 'terms')
  expect_identical(obj$permutation, 'free')
  expect_identical(length(attr(obj, 'f_perm')), 99L)
  expect_true(obj$z > 0)  # A real treatment effect.
  expect_equal(obj$z, (obj$statistic[['F']] - mean(attr(obj, 'f_perm'))) / sd(attr(obj, 'f_perm')))

  # The core is the model as a whole, whatever `by` is.
  ov <- permanova(d, data = meta, formula = ~ trt + ph, permutations = 99, cpus = 1)
  for (by in c('terms', 'margin', 'onedf')) {
    o <- permanova(d, data = meta, formula = ~ trt + ph, by = by, permutations = 99, cpus = 1)
    expect_identical(o[c('statistic', 'p_value', 'z', 'n_perm', 'r2')],
                     ov[c('statistic', 'p_value', 'z', 'n_perm', 'r2')], info = by)
    expect_identical(attr(o, 'f_perm'), attr(ov, 'f_perm'), info = by)
  }
  expect_identical(ov$statistic[['F']], ov$table$F[[1]])
  expect_identical(ov$p_value, ov$table[['Pr(>F)']][[1]])
  expect_identical(ov$r2, ov$table$R2[[1]])

  # One term: the core and the table's first row agree, for every `by`
  # with one row per term (the one-factor path and the general one).
  for (f in list(~ trt, ~ ph)) {
    for (by in c('overall', 'terms', 'margin')) {
      o <- permanova(d, data = meta, formula = f, by = by, permutations = 99, cpus = 1)
      expect_identical(o$statistic[['F']], o$table$F[[1]], info = paste(deparse(f), by))
      expect_identical(o$p_value, o$table[['Pr(>F)']][[1]], info = paste(deparse(f), by))
      expect_identical(attr(o, 'f_perm'), unname(attr(o$table, 'f_perm')[, 1]))
    }
  }

  # One row of the shared core fields.
  df <- as.data.frame(obj)
  expect_identical(names(df), c('test', 'stat_name', 'statistic', 'p_value', 'z', 'n_perm', 'n_samples'))
  expect_identical(df$test, 'permanova')
  expect_identical(df$stat_name, 'F')
  expect_identical(df$statistic, obj$statistic[['F']])

  out <- capture.output(print(obj))
  expect_identical(out[[1]], 'Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity')
  expect_true(any(grepl('^F = .*, p = .*, z = ', out)))
  expect_true(any(grepl('Terms added sequentially', out)))
  expect_true(any(grepl('^Residual', out)))
  out <- capture.output(print(permanova(d, data = meta, formula = ~ trt + ph, by = 'margin', permutations = 9, cpus = 1)))
  expect_true(any(grepl('Marginal effects of terms:', out, fixed = TRUE)))
  out <- capture.output(print(permanova(d, data = meta, formula = ~ trt, by = 'onedf', permutations = 9, cpus = 1)))
  expect_true(any(grepl('Sequential test for contrasts:', out, fixed = TRUE)))

  expect_inherits(res, 'anova')
  expect_inherits(res, 'data.frame')
  expect_identical(names(res), c('Df', 'SumOfSqs', 'R2', 'F', 'Pr(>F)'))
  expect_identical(rownames(res), c('trt', 'ph', 'Residual', 'Total'))
  expect_identical(dim(attr(res, 'f_perm')), c(99L, 2L))
  expect_identical(colnames(attr(res, 'f_perm')), c('trt', 'ph'))
  expect_equal(sum(res$SumOfSqs[1:3]), res$SumOfSqs[[4]], tolerance = 1e-12)
  expect_equal(res$R2[[4]], 1)
  expect_true(all(res[['Pr(>F)']][1:2] >= 1 / 100))
  expect_true(any(grepl('Number of permutations: 99', attr(res, 'heading'))))

  # Conditional row.
  obj <- permanova(d, data = meta, formula = ~ trt + Condition(site), permutations = 9, cpus = 1)
  res <- obj$table
  expect_identical(obj$statistic[['F']], res$F[[2]])
  expect_identical(rownames(res), c('Conditional', 'Model', 'Residual', 'Total'))
  expect_equal(sum(res$SumOfSqs[1:3]), res$SumOfSqs[[4]], tolerance = 1e-12)
  expect_identical(res$Df, c(1, 2, 32, 35))

  # A permutation can put a term in the span of the conditions (here x
  # permuted to z or 1 - z): it is aliased, and that permutation's F is 0.
  ali <- data.frame(z = rep(0:1, each = 4), x = rep(0:1, 4))
  dz  <- stats::dist(matrix(c(1, 3, 2, 5, 4, 7, 6, 9, 2, 1, 4, 3, 6, 5, 8, 7), 8))
  obj <- permanova(dz, data = ali, formula = ~ x + Condition(z), permutations = 99, cpus = 1)
  fp  <- attr(obj$table, 'f_perm')
  pm  <- apply(.Call(mieco:::C_perm_indices, 8L, 99L, NULL, 0L), 2, order)   # row a is original row pm[a]
  ax  <- apply(pm, 2, function (p) abs(sum(ali$x[p] == ali$z) - 4) == 4)
  expect_true(any(ax))
  expect_identical(which(fp == 0), which(ax))
  expect_identical(
    attr(permanova(dz, data = ali, formula = ~ x + Condition(z), permutations = 99, cpus = 2)$table, 'f_perm'),
    fp )

  # No permutations: no p-values.
  obj <- permanova(d, data = meta, formula = ~ trt, permutations = 0, cpus = 1)
  res <- obj$table
  expect_true(is.na(res[['Pr(>F)']][[1]]))
  expect_identical(dim(attr(res, 'f_perm')), c(0L, 1L))
  expect_true(is.na(obj$p_value) && is.na(obj$z))
  expect_false(is.na(obj$statistic[['F']]))
  expect_identical(attr(obj, 'f_perm'), numeric(0))
  expect_false(any(grepl('p = ', capture.output(print(obj)), fixed = TRUE)))


  # Deterministic: the same for any number of cpus, and from run to run. ====


  # Large enough for run_parallel() to start threads.
  big  <- bray(big_mtx)
  bmeta <- data.frame(
    row.names = rownames(big_mtx),
    g = rep(c('a', 'b', 'c', 'd'), 26),
    x = sin(seq_len(104)) )
  r1 <- permanova(big, data = bmeta, formula = ~ g + x, by = 'terms', permutations = 999, cpus = 1)
  r4 <- permanova(big, data = bmeta, formula = ~ g + x, by = 'terms', permutations = 999, cpus = 4)
  expect_identical(r1, r4)
  r1 <- permanova(big, data = bmeta, formula = ~ g, permutations = 999, cpus = 1)
  r4 <- permanova(big, data = bmeta, formula = ~ g, permutations = 999, cpus = 4)
  expect_identical(r1, r4)

  # The seed changes the permutations, not the statistics.
  r2 <- permanova(d, data = meta, formula = ~ trt, permutations = 99, seed = 2, cpus = 1)
  r3 <- permanova(d, data = meta, formula = ~ trt, permutations = 99, seed = 3, cpus = 1)
  expect_identical(r2$table[, 1:4], r3$table[, 1:4])
  expect_false(identical(attr(r2, 'f_perm'), attr(r3, 'f_perm')))



  # The one-factor path gives the same sums of squares as the general one. ====

  dv  <- dist_vector(d)
  pm  <- perm_matrix(50L, dv$n)
  x   <- model_design(meta, ~ trt, dv$labels, dv$n)$x
  q   <- design_basis(x)$cols
  gen <- perm_ss(dv$dm, dv$n, cols = q, pm = pm, seed = 5L)
  fac <- perm_ss(dv$dm, dv$n, grp = as.integer(meta$trt) - 1L, pm = pm, seed = 5L)
  expect_equal(fac$ss[, 1], rowSums(gen$ss), tolerance = 1e-12)
  expect_identical(fac$total, gen$total)
  expect_equal(gen$total, sum(as.vector(d)^2) / attr(d, 'Size'), tolerance = 1e-14)



  # Strata. ====

  # A factor that is constant within strata can't change: every permuted F
  # equals the observed one.
  obj <- permanova(d, data = meta, formula = ~ site, permutations = 99, strata = 'site', cpus = 1)
  res <- obj$table
  expect_identical(obj$permutation, 'within strata')
  expect_true(is.na(obj$z))
  expect_identical(res[['Pr(>F)']][[1]], 1)
  expect_equal(as.vector(attr(res, 'f_perm')), rep(res$F[[1]], 99), tolerance = 1e-10)

  # The same p-value as the reference, up to sampling error (stored).
  res <- permanova(d, data = meta, formula = ~ ph, permutations = 9999, strata = meta$block, cpus = 1)$table
  expect_true(abs(res[['Pr(>F)']][[1]] - ex$strata_p) < 0.02)

  # No default model (as adonis2): `groups` or a `formula` is required.
  expect_error(permanova(d, data = meta[c('ph', 'block')], strata = 'block'), '`groups` is required')
  expect_error(permanova(d, NULL, meta), '`groups` is NULL')

  expect_error(permanova(d, data = meta, formula = ~ ph, permutations = ex$perms, strata = 'block'), 'not both')
  expect_error(permanova(d, data = meta, formula = ~ ph, strata = 1:3), 'strata')
  expect_warning(permanova(d, data = meta, formula = ~ ph, strata = c(NA, meta$block[-1])), class = 'mieco_na_dropped')



  # `groups`: one variable, as in mrpp(), the same as `formula = ~ groups`. ====

  for (by in c('overall', 'terms', 'margin', 'onedf')) {
    for (v in c('trt', 'ph')) {
      expect_identical(
        no_mieco(permanova(d, v, meta, by = by, permutations = 19, cpus = 1)),
        no_mieco(permanova(d, data = meta, formula = stats::as.formula(paste('~', v)),
                  by = by, permutations = 19, cpus = 1)),
        info = paste(v, by) )
    }
  }

  # A vector: the variable `group`, matched by name (in any order) or by
  # position.
  gref <- permanova(
    d, data = data.frame(group = meta$trt, row.names = rownames(meta)),
    formula = ~ group, by = 'terms', permutations = 19, cpus = 1 )
  expect_identical(no_mieco(permanova(d, meta$trt, by = 'terms', permutations = 19, cpus = 1)), no_mieco(gref))
  named <- setNames(meta$trt, rownames(meta))
  expect_identical(no_mieco(permanova(d, rev(named), by = 'terms', permutations = 19, cpus = 1)), no_mieco(gref))
  expect_identical(
    permanova(d, as.character(meta$trt), permutations = 19, cpus = 1)$statistic,
    gref$statistic )

  # A numeric covariate.
  expect_identical(
    permanova(d, meta$ph, permutations = 19, cpus = 1)$statistic,
    permanova(d, data = meta, formula = ~ ph, permutations = 19, cpus = 1)$statistic )

  # With strata, as a column or a vector.
  expect_identical(
    no_mieco(permanova(d, 'ph', meta, strata = 'block', permutations = 19, cpus = 1)),
    no_mieco(permanova(d, data = meta, formula = ~ ph, strata = 'block', permutations = 19, cpus = 1)) )
  expect_identical(
    permanova(d, meta$ph, strata = meta$block, permutations = 19, cpus = 1)$p_value,
    permanova(d, data = meta, formula = ~ ph, strata = 'block', permutations = 19, cpus = 1)$p_value )

  # Give `groups` or `formula` (with `data`), not both.
  expect_error(permanova(d, 'trt', meta, formula = ~ ph), 'not both')
  expect_error(permanova(d ~ trt, 'ph', data = meta), 'not both')
  expect_error(permanova(d), '`groups` is required')
  expect_error(permanova(d, data = NULL, formula = ~ trt), '`data` is required with `formula`')
  expect_error(permanova(d, meta, ~ trt), 'The formula comes before the data')
  expect_identical(no_mieco(permanova(d, ~ trt, meta)), no_mieco(permanova(d, 'trt', meta)))
  expect_error(permanova(d, meta), '`groups` must be a vector')
  expect_error(permanova(d, 'trt'), '`data` is not given')

  # Wrong lengths name `dm`, for the functions that take distances.
  expect_error(permanova(d, meta$trt[-1]),
               paste0('`groups` has ', nrow(meta) - 1, ' values, but `dm` has ', nrow(meta), ' samples.'), fixed = TRUE)
  expect_error(permanova(d, 'trt', meta[-1, ]),
               paste0('sample in `dm` has no row in `data`'), fixed = TRUE)
  m1 <- meta[-1, ]
  rownames(m1) <- NULL
  expect_error(permanova(d, 'trt', m1),
               paste0('`data` has ', nrow(meta) - 1, ' rows, but `dm` has ', nrow(meta), ' samples.'), fixed = TRUE)
  expect_error(permanova(d, 'nothere', meta), "'nothere' is not one")
  expect_identical(
    no_mieco(permanova(d, meta$trt, meta, strata = 'block', permutations = 19, cpus = 1)),
    no_mieco(permanova(d, meta$trt, strata = meta$block, permutations = 19, cpus = 1)) )
  expect_error(permanova(d, meta$trt[-1], meta), 'one value per row')
  expect_warning(permanova(d, c(NA, meta$ph[-1])), class = 'mieco_na_dropped')
  expect_error(permanova(d, meta$ph[-1]), 'has 35 values')
  expect_error(permanova(d, meta$ph, strata = 1:3), 'strata')

  # adonis2()'s style, with the metadata second or named.
  expect_identical(
    no_mieco(permanova(d ~ trt, meta, permutations = 19, cpus = 1)),
    no_mieco(permanova(d, 'trt', meta, permutations = 19, cpus = 1)) )



  # Metadata alignment. ====

  ref <- permanova(d, data = meta, formula = ~ trt + ph, permutations = 19, cpus = 1)

  # Rows are matched by name.
  shuffled <- meta[rev(seq_len(nrow(meta))), ]
  expect_identical(permanova(d, data = shuffled, formula = ~ trt + ph, permutations = 19, cpus = 1), ref)

  # ... or by position, without row names.
  unnamed <- meta
  rownames(unnamed) <- NULL
  expect_identical(permanova(d, data = unnamed, formula = ~ trt + ph, permutations = 19, cpus = 1), ref)

  # A symmetric matrix works like a dist.
  expect_identical(no_mieco(permanova(as.matrix(d), data = meta, formula = ~ trt + ph, permutations = 19, cpus = 1)), no_mieco(ref))

  # A left-hand side is ignored; character columns are factors.
  expect_identical(no_mieco(permanova(d, data = meta, formula = dm ~ trt + ph, permutations = 19, cpus = 1)), no_mieco(ref))
  chr <- meta
  chr$trt <- as.character(chr$trt)
  expect_equal(
    permanova(d, data = chr, formula = ~ trt + ph, permutations = 19, cpus = 1)$table$SumOfSqs,
    ref$table$SumOfSqs, tolerance = 1e-12 )

  # A single vector or factor, named or not.
  res <- permanova(d, meta$trt, permutations = 19, cpus = 1)
  expect_identical(rownames(res$table), c('Model', 'Residual', 'Total'))
  expect_equal(res$table$F[[1]], permanova(d, data = meta, formula = ~ trt, permutations = 0)$table$F[[1]], tolerance = 1e-12)
  expect_identical(res, permanova(d, setNames(meta$trt, rownames(meta)), permutations = 19, cpus = 1))

  # All columns with `formula = ~ .`, as in a model formula.
  expect_identical(
    no_mieco(permanova(d, data = meta[c('trt', 'ph')], formula = ~ ., by = 'terms', permutations = 19, cpus = 1)),
    no_mieco(permanova(d, data = meta, formula = ~ trt + ph, by = 'terms', permutations = 19, cpus = 1)) )

  expect_error(permanova(d, data = meta[-1, ], formula = ~ trt), "1 sample in `dm` has no row in `data`: 'S01'")
  expect_error(permanova(d, data = meta[-(1:2), ], formula = ~ trt), '2 samples')
  extra <- rbind(meta, meta[1, ])
  rownames(extra)[nrow(extra)] <- 'X'
  # Rows for other samples are ignored, even with NAs.
  extra$ph[nrow(extra)] <- NA
  expect_identical(permanova(d, data = extra, formula = ~ trt + ph, permutations = 19, cpus = 1), ref)

  # ... and factor levels found only in those rows are dropped.
  lv <- extra
  levels(lv$trt) <- c(levels(lv$trt), 'only_x')
  lv$trt[nrow(lv)] <- 'only_x'
  des <- model_design(lv, ~ trt, attr(d, 'Labels'), attr(d, 'Size'))
  expect_identical(levels(des$data$trt), levels(meta$trt))
  expect_identical(colnames(des$x), c('trtlow', 'trthigh'))
  expect_identical(
    permanova(d, data = lv, formula = ~ trt, by = 'onedf', permutations = 19, cpus = 1),
    permanova(d, data = meta, formula = ~ trt, by = 'onedf', permutations = 19, cpus = 1) )

  # ... including NAs in `strata`, as a column or as a vector.
  extra$block[nrow(extra)] <- NA
  sref <- permanova(d, data = meta, formula = ~ ph, permutations = 19, strata = 'block', cpus = 1)
  expect_identical(permanova(d, data = extra, formula = ~ ph, permutations = 19, strata = 'block', cpus = 1), sref)
  expect_identical(no_mieco(permanova(d, data = extra, formula = ~ ph, permutations = 19, strata = extra$block, cpus = 1)), no_mieco(sref))
  expect_warning(permanova(d, data = extra[c(2:36, 1, 37), ], formula = ~ ph, strata = c(NA, extra$block[-1])), class = 'mieco_na_dropped')
  expect_error(permanova(d, data = unnamed[-1, ], formula = ~ trt), 'has 35 rows')
  expect_error(permanova(d, data = meta, formula = ~ nothere), "Not found in `data`: 'nothere'")
  na <- meta
  na$ph[3] <- NA
  expect_warning(permanova(d, data = na, formula = ~ ph), class = 'mieco_na_dropped')
  expect_error(permanova(d, data = meta, formula = ~ Condition(site)), 'no terms')
  expect_identical(permanova(d, data = meta, formula = 'trt'), permanova(d, 'trt', meta))



  # Other arguments. ====

  expect_error(permanova(d, data = meta, formula = ~ trt, permutations = -1), 'permutations')
  expect_error(permanova(d, data = meta, formula = ~ trt, permutations = 1.5), 'permutations')
  expect_error(permanova(d, data = meta, formula = ~ trt, permutations = Inf), 'permutations')
  expect_error(permanova(d, data = meta, formula = ~ trt, permutations = ex$perms[, -1]), '36 columns')
  bad <- ex$perms
  bad[2, 1:2] <- 1L
  expect_error(permanova(d, data = meta, formula = ~ trt, permutations = bad), 'Row 2')
  expect_error(permanova(d, data = meta, formula = ~ trt, by = 'nope'))
  expect_error(permanova(d, data = meta, formula = ~ trt, seed = 1.5), 'seed')
  expect_error(permanova(d, data = meta, formula = ~ trt, cpus = 0), 'cpus')

  bad_d <- d
  bad_d[1] <- NA
  expect_error(permanova(bad_d, data = meta, formula = ~ trt), 'NA')
  bad_d[1] <- -1
  expect_error(permanova(bad_d, data = meta, formula = ~ trt), 'negative')

  # Saturated model: no residual degrees of freedom.
  sat <- data.frame(row.names = rownames(meta), id = rownames(meta))
  expect_warning(res <- permanova(d, data = sat, formula = ~ id, permutations = 9), 'no residual')
  expect_true(is.na(res$table$F[[1]]))
  expect_true(is.na(res$statistic[['F']]) && is.na(res$p_value) && is.na(res$z))

  # Regression: values beyond the integer range became NA and slipped past
  # the per-row check into C as sample indices (a segfault).
  nd <- attr(d, 'Size')
  expect_error(permanova(d, data = meta, formula = ~ trt, permutations = matrix(1e10, 1, nd)), 'one permutation of 1 to')
  expect_error(permanova(d, data = meta, formula = ~ trt, permutations = matrix(0:(nd - 1), 1, nd)), 'one permutation of 1 to')

  # adonis2()'s style: the distances on the formula's left-hand side.
  expect_identical(no_mieco(permanova(d ~ trt + ph, meta, permutations = 19, cpus = 1)), no_mieco(ref))
  expect_identical(no_mieco(permanova(d ~ trt + ph, data = meta, permutations = 19, cpus = 1)), no_mieco(ref))
  expect_error(permanova(d ~ trt, meta, formula = ~ ph), 'not both')

  # Degenerate tables.
  expect_warning(z <- permanova(d * 0, data = meta, formula = ~ trt, permutations = 9, cpus = 1), 'All distances are 0')
  expect_true(is.na(z$statistic[['F']]) && is.na(z$r2) && all(is.na(attr(z, 'f_perm'))))
  z <- z$table
  expect_true(all(is.na(z$F)) && all(is.na(z$R2)) && all(is.na(attr(z, 'f_perm'))))
  const <- data.frame(row.names = rownames(meta), k = rep(1, nrow(meta)))
  expect_warning(z <- permanova(d, data = const, formula = ~ k, permutations = 9, cpus = 1), 'No terms to test')
  expect_true(is.na(z$statistic[['F']]) && is.na(z$p_value))
  expect_identical(z$r2, 0)
  expect_identical(rownames(z$table), c('Residual', 'Total'))
  expect_true(any(grepl('Residual', capture.output(print(z)))))
  expect_warning(res <- permanova(d, data = sat, formula = ~ id, permutations = 9), 'no residual')
  expect_true(all(is.na(attr(res, 'f_perm'))))
  al <- meta
  al$ph2 <- 2 * al$ph
  z <- suppressMessages(permanova(d, data = al, formula = ~ trt + ph + ph2, by = 'margin', permutations = 9, cpus = 1))$table
  zero_df <- z$Df == 0 & !rownames(z) %in% c('Residual', 'Total')
  expect_true(all(is.na(z$F[zero_df])) && all(is.na(z[['Pr(>F)']][zero_df])))

  # No term left to drop (the only marginal term is aliased): a table, not
  # "subscript out of bounds".
  al$sq <- as.numeric(factor(al$trt))^2
  z <- permanova(d, data = al, formula = ~ trt * sq, by = 'margin', permutations = 9, cpus = 1)
  expect_identical(rownames(z$table), c('Residual', 'Total'))

  # Infinite values in a term.
  inf <- meta
  inf$ph[3] <- Inf
  expect_error(permanova(d, data = inf, formula = ~ ph), 'Infinite values')

  # Duplicate sample names, with `data` matched by position.
  dd <- d
  attr(dd, 'Labels')[2] <- attr(dd, 'Labels')[1]
  expect_identical(
    permanova(dd, data = unnamed, formula = ~ trt, permutations = 19, cpus = 1)$table[, 1:4],
    permanova(d,  data = unnamed, formula = ~ trt, permutations = 19, cpus = 1)$table[, 1:4] )

  # A character formula is parsed, not evaluated (R 3.6 evaluated it).
  expect_error(permanova(d, data = meta, formula = c('~ a', '~ b')), '`groups`')
  expect_identical(
    no_mieco(permanova(d, data = meta, formula = '~ trt + ph', permutations = 19, cpus = 1)),
    no_mieco(permanova(d, data = meta,  formula = ~ trt + ph,  permutations = 19, cpus = 1)) )



  # Too few samples, and negative distances.
  expect_error(permanova(stats::dist(1), 'a', permutations = 9), '`dm` must have at least 2 samples')
  mneg <- as.matrix(stats::dist(1:6))
  mneg[1, 2] <- mneg[2, 1] <- -1
  expect_error(permanova(mneg, rep(c('a', 'b', 'c'), 2), permutations = 9), 'negative distances')


  # The result as mieco records it. ====

  r9  <- permanova(d, 'trt', meta, by = 'terms', permutations = 9, cpus = 1)
  inf <- attr(r9, '.mieco')
  expect_identical(class(r9), 'mieco')
  expect_identical(inf$fn, 'permanova')
  expect_identical(inf$kind, c('permanova', 'test'))
  expect_identical(inf$plots, 'null')
  expect_identical(inf$history[-length(inf$history)], attr(d, '.mieco')$history)
  last <- inf$history[[length(inf$history)]]
  expect_identical(last$fn, 'permanova')
  expect_identical(last$args, list(formula = 'trt', by = 'terms', permutations = 9))  # as given
  expect_identical(last$omitted, 'data')

  # No permutations: nothing to plot.
  r0 <- permanova(d, 'trt', meta, permutations = 0, cpus = 1)
  expect_null(attr(r0, '.mieco')$plots)
  grDevices::pdf(NULL)
  expect_identical(plot(r9), r9)
  expect_identical(plot_null(r9, main = 'F'), r9)
  expect_error(plot(r0), 'no plot')
  expect_error(plot_null(r0), 'cannot draw')
  grDevices::dev.off()

#})


#--------------------------------------------------
# `plots`: whole subjects are permuted. (The validation tier compares them
# with permute's, and the p-values with adonis2()'s.)
#--------------------------------------------------
set.seed(1)
subj <- rep(1:8, each = 3)[order(rep(1:3, 8))]
own  <- matrix(exp(rnorm(8 * 6, 2, 0.5)), 8)
cnt  <- matrix(rpois(24 * 6, own[subj, ]), 24, dimnames = list(paste0('s', 1:24), NULL))
md   <- data.frame(row.names = rownames(cnt), subject = subj, trt = c('a', 'b')[1 + subj %% 2],
                   arm = c('x', 'x', 'x', 'y', 'y', 'y', 'z', 'z')[subj], ph = rnorm(24))
dm   <- bray(cnt, cpus = 1)
r    <- permanova(dm, 'trt', md, plots = 'subject', permutations = 99, cpus = 1)
expect_identical(r$permutation, 'whole plots')
expect_true(any(grepl('whole plots', capture.output(print(r)))))
says <- function (x, msg) expect_true(grepl(msg, methods_text(x)[['text']], fixed = TRUE), info = msg)
says(r, "plots = 'subject'")
says(r, ', with 99 permutations that exchanged whole plots, keeping together the samples with the same "subject".')
says(permanova(dm, md$trt, plots = subj, permutations = 99, cpus = 1),
     ', with 99 permutations that exchanged whole plots, keeping the samples of each together.')
says(permanova(dm, 'trt', md, permutations = 99, cpus = 1), ', with 99 permutations.')
# The null distribution's plot says what its line is in the caption, where it
# can't meet the subtitle.
pdf(NULL)
dev.control('enable')
plot_null(r)
txt <- unlist(lapply(recordPlot()[[1]], function (op) Filter(is.character, as.list(op[[2]])[-1])))
dev.off()
expect_true('99 permutations, whole plots; red line: observed' %in% gsub('\n', ' ', txt, fixed = TRUE) && !'observed' %in% txt)
# (The .mieco record says how `plots` was given.)
same <- function (a) expect_identical(no_mieco(a), no_mieco(r))
same(permanova(dm, 'trt', md[24:1, ], plots = 'subject', permutations = 99, cpus = 1))
same(permanova(dm, md$trt, plots = subj, permutations = 99, cpus = 1))
same(permanova(dm, ~ trt, md, plots = stats::setNames(subj, rownames(md)), permutations = 99, cpus = 1))
same(dist_test(dm, 'permanova', 'trt', md, plots = 'subject', permutations = 99, cpus = 1))
# The permutations: every subject's samples go, in order, to another's.
pm <- t(plot_perms(subj, 50L, 1L)$perms) + 1L
expect_true(all(apply(pm, 1, function (p) all(table(subj, subj[p]) %in% c(0L, 3L)))))
expect_true(all(apply(pm, 1, function (p) all(tapply(p, subj, function (v) !is.unsorted(v))))))
expect_identical(attr(r, 'f_perm'),
                 attr(permanova(dm, 'trt', md, permutations = t(plot_perms(subj, 99L, 0L)$perms) + 1L, cpus = 1), 'f_perm'))
expect_identical(permanova(dm, 'trt', md, plots = 'subject', permutations = 0, cpus = 1)$n_perm, 0L)
# Each pair of groups, its own subjects.
w <- permanova(dm, 'arm', md, plots = 'subject', pairwise = TRUE, permutations = 99, cpus = 1)$pairwise
i <- md$arm != 'z'
expect_equal(w['x-y', 'p_value'],
             permanova(as.dist(as.matrix(dm)[i, i]), md$arm[i], plots = subj[i], permutations = 99, seed = pair_seed(0L, 1L), cpus = 1)$p_value)
# Subjects with different numbers of samples: exchanged with those of as many.
odd <- c(1, 1, 1, 2, 2, 2, 3, 3, 4, 4, 5)
expect_warning(pm <- t(plot_perms(odd, 40L, 1L)$perms) + 1L, '1 of 5 can\'t): the test has less power', fixed = TRUE)
expect_true(all(pm[, 11] == 11L) && all(pm[, 1:6] <= 6L) && length(unique(pm[, 1])) == 2L && length(unique(pm[, 7])) == 2L)
expect_warning(plot_perms(odd[1:10], 1L, 1L), 'change places: the test has less power', fixed = TRUE)
i <- 1:23
expect_warning(permanova(as.dist(as.matrix(dm)[i, i]), 'trt', md[i, ], plots = 'subject', permutations = 9, cpus = 1), 'less power')
na <- md; na$subject[2] <- NA
expect_warning(permanova(dm, 'trt', na, plots = 'subject', permutations = 9, cpus = 1), class = 'mieco_na_dropped')
# What can't be permuted.
err <- function (expr, msg) expect_error(expr, msg, fixed = TRUE, class = 'mieco_input_error')
err(permanova(dm, 'trt', md, plots = 'arm', strata = 'subject'), 'Give only one of `strata`, `plots`')
err(permanova(dm, 'trt', md, plots = 'subject', permutations = matrix(1:24, 1)), 'Give only one of `strata`, `plots`')
err(permanova(dm, 'trt', md, plots = 'nope'), '`plots` must be the name of a column')
err(permanova(dm, 'trt', md, plots = rep(1, 24)), 'at least two plots to permute')
err(plot_perms(c(1, 2, 2), 9L, 1L), 'No two of the 2 `plots` have the same number of samples')
expect_identical(mieco_resolve('permanova', list(groups = 'trt', plots = 'subject', strata = 'arm'))$problems[[1]]$arg, 'plots')
# A tested variable that changes within plots: its p-value would mean nothing.
md$visit <- factor(stats::ave(seq_len(24), subj, FUN = seq_along))
pp <- function (...) permanova(dm, data = md, plots = 'subject', permutations = 9, cpus = 1, ...)
at <- function (expr) tryCatch(expr, mieco_input_error = function (e) e$arg)
expect_identical(at(pp(groups = 'visit')), 'groups')
expect_identical(at(pp(~ trt * visit)), 'formula')
err(pp(groups = 'visit'), '"visit" changes within plot "1" ("1", "2", "3"). To test it, permute the samples within each plot: give `strata`')
err(permanova(dm, md$ph, plots = md$arm, cpus = 1), '`groups` changes within plot "x"')
err(permanova(dm, md$ph, plots = md$arm, cpus = 1), ', ...). To test it')
err(pp(~ trt + visit), 'only something to account for, put it in `Condition()`')
err(pp(~ trt + visit:ph), '"visit" changes within plot')
expect_identical(pp(~ trt + trt:visit + Condition(visit), by = 'terms')$n_perm, 9L)
expect_identical(dist_test(dm, 'permanova', 'trt', md, given = 'visit', plots = 'subject', permutations = 9, cpus = 1)$n_perm, 9L)
# So does the schema, before the call: from the data, or their summary.
for (d in list(md, mieco_data(data = md))) {
  arg <- function (...) vapply(mieco_resolve('permanova', list(plots = 'subject', ...), d)$problems, `[[`, '', 'arg')
  expect_identical(arg(groups = 'visit'), 'groups')
  expect_identical(arg(formula = '~ trt + visit'), 'formula')
  expect_identical(length(arg(groups = 'trt')) + length(arg(formula = '~ trt * visit + Condition(visit)')), 1L)
  expect_identical(length(arg(formula = '~ trt + trt:visit + Condition(visit)')), 0L)
  expect_identical(length(arg(groups = 'visit', split = 'arm')), 0L)
  expect_error(mieco_check('dist_test', list(test = 'permanova', groups = 'visit', plots = 'subject'), d),
               '`groups` must be the same in all the samples of each of `plots`', fixed = TRUE)
}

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


#--------------------------------------------------
# `plots`: whole subjects permuted, against permute's
# how(plots = Plots(subject, 'free'), within = Within('none')) and
# vegan::adonis2() run with it (data-raw/expected/permanova_plots.r).
#--------------------------------------------------
pl <- readRDS('../expected/permanova_plots.rds')
s  <- pl$small
dm <- bray(s$counts)

# Every permutation of the 5 subjects, given: adonis2()'s F of each.
r  <- permanova(dm, 'trt', s$meta, permutations = s$perms, cpus = 1)
expect_equal(unname(as.matrix(r$table))[, 1:4], s$table[, 1:4], tolerance = 1e-10)
expect_equal(attr(r, 'f_perm'), s$f_perm, tolerance = 1e-10)

# Those drawn are of that set, each as often (chi-squared, 119 degrees of
# freedom: below 190 but once in 30,000 seeds).
key   <- function (m) apply(m, 1, paste, collapse = ' ')
drawn <- t(plot_perms(s$meta$subject, 12000L, 3L)$perms) + 1L
expect_true(all(key(drawn) %in% key(s$perms)))
freq  <- table(factor(key(drawn), levels = key(s$perms)))
expect_true(sum((freq - 100)^2 / 100) < 190)

# So the p-value is that of the whole set, to its sampling error.
exact <- mean(s$f_perm >= s$f_perm[[1]] - 1e-8)
p <- permanova(dm, 'trt', s$meta, plots = 'subject', permutations = 19999, cpus = 2)$p_value
expect_true(abs(p - exact) < 0.015)

# 14 subjects of 4 samples, with adonis2()'s own random permutations of
# them; freely permuted, the samples say that the treatments differ.
l  <- pl$large
dm <- bray(l$counts)
p  <- function (...) permanova(dm, data = l$meta, permutations = 9999, cpus = 2, ...)
r  <- p(groups = 'trt', plots = 'subject')
expect_true(abs(r$p_value - l$plots) < 0.025)
expect_true(abs(p(groups = 'trt')$p_value - l$free) < 0.003 && l$free < 0.01)
# With the time accounted for: as adonis2()'s term after it. (adonis2() tests
# the time too, by the same permutations; permanova() refuses that, but gives
# its p-value when handed them as a matrix.)
expect_true(abs(p(formula = ~ trt + Condition(time), plots = 'subject')$p_value - l$terms[[2]]) < 0.025)
expect_error(p(formula = ~ time + trt, by = 'terms', plots = 'subject'), '"time" changes within plot', fixed = TRUE)
whole <- t(plot_perms(l$meta$subject, 9999L, 0L)$perms) + 1L
both  <- permanova(dm, ~ time + trt, l$meta, by = 'terms', permutations = whole, cpus = 2)$table[['Pr(>F)']][1:2]
expect_true(all(abs(both - l$terms) < 0.025))
for (cpus in c(1, 4))
  expect_identical(no_mieco(permanova(dm, 'trt', l$meta, permutations = 9999, plots = 'subject', cpus = cpus)), no_mieco(r))

# Without a treatment effect: 5% of tests at 5% with whole subjects (10 of 200,
# standard deviation 3), nearly all with samples permuted freely.
set.seed(1)
subj <- rep(1:20, each = 5)
trt  <- rep(c('a', 'b'), each = 10)[subj]
hits <- rowSums(vapply(1:200, function (i) {
  own <- matrix(exp(rnorm(20 * 12, 2, 0.5)), 20)
  dm  <- bray(matrix(rpois(100 * 12, own[subj, ]), 100), cpus = 1)
  c(permanova(dm, trt, plots = subj, permutations = 99, seed = i, cpus = 1)$p_value,
    permanova(dm, trt, permutations = 99, seed = i, cpus = 1)$p_value) <= 0.05
}, logical(2)))
expect_true(hits[[1]] <= 22)
expect_true(hits[[2]] >= 150)

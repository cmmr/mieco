# Results that rounding used to decide (plans/perturbation.md, "Mended"): ties of numbers that
# are the same but for their last bit, fits that end where rounding stops them, and input that has
# no answer. test-native_stored.r holds the results themselves to a tolerance on every platform.

quiet <- function (x) suppressMessages(suppressWarnings(x))
says  <- function (x, what) expect_error(quiet(x), what, class = 'mieco_input_error')
set.seed(11)
n    <- 24L
meta <- data.frame(row.names = sprintf('S%02d', seq_len(n)), g = rep(c('a', 'b'), each = 12L), b = rep(c('p', 'q', 'r'), 8L), age = round(stats::rnorm(n, 40, 9)), stringsAsFactors = FALSE)
meta$day   <- as.Date('2024-01-01') + sample(0:60, n)
meta$twice <- 2 * meta$age
x <- matrix(stats::rnbinom(n * 20L, mu = rep(c(5, 20, 80, 300), each = n * 5L), size = 2), n, dimnames = list(rownames(meta), sprintf('f%02d', 1:20)))


# --- Designs whose columns say the same: an error that names them, from every count model. ---
for (fn in c('edger', 'edger_lrt', 'deseq2', 'corncob', 'dirmult_lm', 'fastancom', 'ancombc', 'ancombc2', 'rademu')) {
  says(do.call(fn, list(x, ~ g + age + twice, meta)), "rank deficient: 'twice' is a combination of its other columns")
}
says(edger(x, ~ g:b, meta), "design of `formula` is rank deficient: 'gb:br' is a combination")
# (The least squares models: as lm()'s NA.)
for (fn in c('da_lm', 'limma', 'linda')) {
  r <- quiet(do.call(fn, list(x, ~ g + age + twice, meta)))
  expect_true(all(is.nan(r[r$covariate == 'twice', 'p_value']) | is.na(r[r$covariate == 'twice', 'p_value'])), info = fn)
  expect_true(any(is.finite(r[r$covariate == 'age', 'p_value'])), info = fn)
}
# (The mixed logistic model too: the fit is that of the design without the column.)
meta$who <- rep(letters[1:6], length.out = nrow(meta))
two <- lapply(c('twice + (1 | who)', '(1 | who)'), function (more)
  quiet(maaslin3(x, as.formula(paste('~ g + age +', more)), meta, n_draws = 100L, augment = FALSE, cpus = 1L)))   # (Its weight counts the columns.)
at  <- two[[1L]]$covariate == 'twice'
expect_true(all(is.nan(two[[1L]]$coef_prevalence[at])))
expect_identical(two[[1L]]$coef_prevalence[!at], two[[2L]]$coef_prevalence)
expect_identical(two[[1L]]$se_prevalence[!at], two[[2L]]$se_prevalence)


# --- A date is centred: the same coefficients as in days from the first. ---
since <- transform(meta, day = as.numeric(day - min(day)))
for (fn in c('edger', 'edger_lrt', 'deseq2')) {
  a <- quiet(do.call(fn, list(x, ~ g + day, transform(meta, day = as.numeric(day)))))
  b <- quiet(do.call(fn, list(x, ~ g + day, since)))
  # (deseq2()'s penalty on the intercept is of another intercept.)
  expect_equal(a$log2_fc, b$log2_fc, tolerance = if (fn == 'deseq2') 1e-4 else 1e-9, info = fn)
  expect_equal(a$p_value, b$p_value, tolerance = if (fn == 'deseq2') 1e-4 else 1e-8, info = fn)
}
a <- quiet(corncob(x, ~ g + day, transform(meta, day = as.numeric(day))))
b <- quiet(corncob(x, ~ g + day, since))
expect_equal(a$estimate, b$estimate, tolerance = 1e-8)
expect_equal(attr(a, 'coef_phi')[, 'day'], attr(b, 'coef_phi')[, 'day'], tolerance = 1e-7)
first <- as.numeric(min(meta$day))
expect_equal(attr(a, 'coef_phi')[, 1L] + first * attr(a, 'coef_phi')[, 'day'], attr(b, 'coef_phi')[, 1L], tolerance = 1e-6)


# --- corncob(): no over-dispersion in one group, or in none. ---
even <- x
even[, 1L]     <- round(rowSums(x) * 0.02)          # Shares that hardly vary.
even[1:12, 2L] <- round(rowSums(x)[1:12] * 0.05)    # In group a only.
r   <- quiet(corncob(even, ~ g, meta, variability = TRUE))
phi <- attr(r, 'coef_phi')
expect_true(all(is.na(phi['f01', ])) && all(is.na(phi['f02', ])))
expect_identical(r$reason[r$feature %in% c('f01', 'f02')], rep('no over-dispersion', 2L))
expect_true(all(is.finite(r$p_value[1:2])) && all(is.na(r$phi_p_value[1:2])))
expect_true(all(is.finite(phi[-(1:2), ])) && all(is.na(r$reason[-(1:2)])))
# The abundance model of a feature without any is the binomial GLM (its totals M_i given).
M   <- rowSums(even)
fit <- summary(suppressWarnings(stats::glm(cbind(even[, 1L], M - even[, 1L]) ~ g, stats::binomial(), meta, epsilon = 1e-14)))$coefficients
expect_equal(c(r$estimate[[1L]], r$se[[1L]]), unname(fit['gb', 1:2]), tolerance = 1e-9)
r <- quiet(corncob(even, ~ g, meta, variability = TRUE, lrt = TRUE, n_draws = 5L))
expect_true(all(is.finite(r$p_value[1:2])))


# --- conqur(): a level of `taus` that is 1 - pi is below it, however 1 - pi comes out. ---
y <- matrix(c(rep(c(0, 0, 0, 7), 6L), rep(c(0, 3, 9, 4), 6L), 1:24), n)
for (taus in list(c(0.25, 0.5, 0.75), c(0.25, 0.5, 0.75) + 1e-13, c(0.25, 0.5, 0.75) - 1e-13))
  expect_identical(as.vector(quiet(conqur(y, meta$g, taus = taus))), as.vector(quiet(conqur(y, meta$g, taus = c(0.25, 0.5, 0.75)))))
expect_identical(as.vector(quiet(conqur(y, meta$g, taus = c(0.25, 0.5, 0.75) + 1e-13, libsize = TRUE))), as.vector(quiet(conqur(y, meta$g, taus = c(0.25, 0.5, 0.75), libsize = TRUE))))


# --- The lasso on log ratios: features that are the same, in proportion; nothing left to explain. ---
twin <- cbind(x[, 1:8], x[, 1:4], 3 * (x[, 5:6] + 0.5) - 0.5)
colnames(twin) <- sprintf('t%02d', seq_len(ncol(twin)))
for (fn in c('coda_lasso', 'coda_lasso_pairwise')) {
  r <- quiet(do.call(get(fn), list(twin, 'g', meta, n_folds = 3L, pseudocount = 0.5)))
  k <- attr(r, 'coef_path')
  expect_identical(sum(k[, 1L] != 0), 0L, info = fn)                       # Nothing at the largest lambda.
  expect_true(max(abs(k)) < 1e3, info = fn)
}
r <- quiet(coda_lasso(twin, 'g', meta, n_folds = 3L, pseudocount = 0.5))
expect_true(all(attr(r, 'coef_path')[9:14, ] == 0) && any(attr(r, 'coef_path')[1:4, ] != 0))   # The first of two that say the same.
r <- quiet(elastic_net(twin, 'g', meta, n_folds = 3L, norm = 'log', pseudocount = 0.5))
expect_true(all(attr(r, 'coef_path')[9:12, ] == 0) && any(attr(r, 'coef_path')[1:4, ] != 0))
expect_warning(r <- suppressMessages(coda_lasso(x, 'age', meta, given = 'twice', n_folds = 3L)), 'explain all of `y`')
expect_true(all(r$coefficient == 0))


# --- Ranks of normalized values: equal but for rounding is tied. ---
flat <- cbind(c(10, 20, 30, 40, 50, 70), c(20, 40, 60, 80, 100, 140), c(5, 1, 2, 9, 3, 3), c(1, 8, 1, 0, 2, 2))
r <- quiet(assoc_pearson(flat, norm = 'rle'))
k <- quiet(cross_assoc(flat, c(3, 1, 4, 1, 5, 9), norm = 'clr', method = 'spearman'))
size <- normalize(flat, 'rclr')
expect_true(length(unique(signif(size[, 1L] - size[, 2L], 12))) == 1L && all(is.finite(k$p_value)))
w <- quiet(da_wilcoxon(rbind(flat, 2 * flat), rep(c('a', 'b'), each = 6L), norm = 'rclr'))
expect_equal(w$w, rep(18, 4L) - c(0, 0, 0, 5.5))   # Each sample beside its double: every rank is tied.


# --- A pseudocount that drowns the counts. ---
for (fn in c('aitchison', 'linda', 'combat', 'secom_pearson'))
  says(do.call(fn, c(list(x, pseudocount = 1e12), switch(fn, linda = list(groups = meta$g), combat = list(batch = meta$g, norm = 'clr')))), 'more than 1,000 times the largest value')
expect_true(all(is.finite(quiet(aitchison(x, pseudocount = 1000 * max(x))))))

# (Validation tier. The build tier's tests/full/build/test-native_da_models.r has every
# argument, error and awkward input.)

# Differential abundance by models of counts by name in the C core against the R
# functions, over random tables, metadata and arguments. Each call must give the
# same object to the last bit, or the same error, and the same warnings and messages.
set.seed(20261227)
# (Where the session's encoding has no \u00e9, base R's sprintf() writes "<U+00E9>".)
accent <- if (l10n_info()[['UTF-8']]) '\u00e9' else 'e'
pick <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
yes  <- function (p) runif(1) < p
sparse <- function (x) {
  at <- which(is.na(x) | x != 0, arr.ind = TRUE)
  Matrix::sparseMatrix(at[, 1L], at[, 2L], x = as.double(x[at]), dims = dim(x), dimnames = if (is.null(dimnames(x))) list(NULL, NULL) else dimnames(x))
}
forms <- c(if (requireNamespace('Matrix', quietly = TRUE)) c('dgC', 'dgT'), if (requireNamespace('slam', quietly = TRUE)) 'slam', rep('base', 3L))

# What else each function takes: each value with the chance that it is given.
MORE <- list(
  deseq2 = list(
    norm = list(0.4, 'rle_poscounts', 'rle', 'css', 'tmm', 'gmpr', 'iterate', 'given'), fit_type = list(0.3, 'mean', 'parametric'), cooks = list(0.15, FALSE), refit_outliers = list(0.2, FALSE),
    min_replicates = list(0.4, 3, 5L, Inf), independent_filter = list(0.3, FALSE), shrink = list(0.3, 'apeglm'), lfc_threshold = list(0.3, 0.5, 1),
    alternative = list(0.3, 'equivalence', 'greater', 'less') ),
  deseq2_lrt = list(
    norm = list(0.3, 'rle', 'css', 'tmm', 'gmpr', 'given'), fit_type = list(0.3, 'mean', 'parametric'), cooks = list(0.15, FALSE), refit_outliers = list(0.2, FALSE),
    min_replicates = list(0.4, 3, 5L, Inf), independent_filter = list(0.3, FALSE), shrink = list(0.3, 'apeglm'), reduced = list(0.2, ~ u, '~ g', ~ v + u, ~ h) ),
  edger = list(norm = list(0.4, 'none', 'rle', 'rle_poscounts', 'css', 'gmpr'), filter = list(0.4, FALSE), abundance_trend = list(0.3, FALSE), robust = list(0.3, TRUE)),
  edger_lrt = list(norm = list(0.4, 'none', 'rle', 'rle_poscounts', 'css', 'gmpr'), filter = list(0.4, FALSE)),
  edger_exact = list(norm = list(0.4, 'none', 'rle', 'rle_poscounts', 'css', 'gmpr'), filter = list(0.4, FALSE)),
  limma = list(
    norm = list(0.7, 'none', 'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr'), trend = list(0.4, TRUE), zeros = list(0.15, 'mult', 'czm', 'sq'),
    pseudocount = list(0.1, 0.5, 1), conf_level = list(0.2, 0.5, 0.99) ),
  limma_voom = list(
    norm = list(0.4, 'none', 'rle', 'rle_poscounts', 'css', 'gmpr'), filter = list(0.4, FALSE), span = list(0.3, 0.5, 1), conf_level = list(0.2, 0.5, 0.99) ),
  metagenomeseq = list(norm = list(0.5, 'tmm', 'rle', 'rle_poscounts', 'gmpr', 'percent'), shrink_positive = list(0.3, FALSE), shrink_zero = list(0.3, TRUE)),
  metagenomeseq_zig = list(css_offset = list(0.4, FALSE), df_method = list(0.3, 'default'), max_iters = list(0.3, 1L, 3, 30), tol = list(0.2, 0, 0.1)),
  corncob = list(
    phi_formula = list(0.4, ~ 1, ~ u, '~ g', ~ h + u), variability = list(0.4, TRUE), lrt = list(0.4, TRUE), n_draws = list(0.15, 5, 20L), seed = list(0.2, 3L), max_iters = list(0.15, 3, 500), tol = list(0.15, 1e-4) ),
  linda = list(
    zero_handling = list(0.5, 'pseudocount', 'imputation'), pseudocount = list(0.2, 0.5, 1), zeros = list(0.15, 'mult', 'czm'), corr_cut = list(0.2, 0.5), outlier_pct = list(0.3, 0, 0.1), standardize = list(0.3, FALSE) ),
  maaslin2 = list(
    norm = list(0.6, 'clr', 'css', 'tmm', 'none'), transform = list(0.4, 'none', 'none', 'logit', 'ast'), min_abundance = list(0.2, 0.01), min_prevalence = list(0.3, 0, 0.5), min_variance = list(0.2, 0.1), standardize = list(0.3, FALSE),
    zeros = list(0.1, 'mult') ),
  maaslin3 = list(
    norm = list(0.2, 'none', 'rclr'), transform = list(0.1, 'none'), warn_prevalence = list(0.5, FALSE), standardize = list(0.3, FALSE), augment = list(0.3, FALSE), median_comparison_abundance = list(0.3, FALSE),
    median_comparison_prevalence = list(0.3, TRUE), median_comparison_abundance_threshold = list(0.2, 0.5), subtract_median = list(0.3, TRUE), small_random_effects = list(0.05, TRUE), n_draws = list(1, 20, 100L), seed = list(0.3, 5L) ),
  fastancom = list(pseudocount = list(0.2, 0.5, 1), zeros = list(0.15, 'mult', 'czm'), detect_rate = list(0.4, 0.2, 0.5), ref_rate = list(0.3, 0.2, 0.5)),
  ancom = list(pseudocount = list(0.2, 0.5, 1), zeros = list(0.15, 'mult', 'czm'), sig_test = list(0.4, 'kruskal'), tau = list(0.2, 0.1), theta = list(0.2, 0.3)),
  ancombc = list(pseudocount = list(0.2, 0.5, 1), zeros = list(0.1, 'mult'), sensitivity = list(0.3, TRUE, 1), max_iters = list(0.4, 5, 1000L), tol = list(0.2, 1e-3)),
  ancombc2 = list(
    bias_counts = list(0.2, 'table'), pseudocount = list(0.3, 0.5, 1), zeros = list(0.1, 'mult'), sensitivity = list(0.3, FALSE, c(0.2, 1)), max_iters = list(0.4, 5, 1000L), tol = list(0.2, 1e-3), var_quantile = list(0.2, 0, 0.5) ),
  lefse = list(
    subgroups = list(0.4, 'z', 's'), taxonomy = list(0.4, 'taxa'), zeros = list(0.1, 'mult'), total = list(0.3, 1, 1e3), wilcoxon = list(0.2, FALSE), wilcoxon_alpha = list(0.3, 0.2, 0.5), lda_threshold = list(0.5, 0, 3, -1),
    n_bootstraps = list(0.5, 1, 5L), boot_fraction = list(0.3, 0.5, 0.9, 1), min_subgroup = list(0.5, 0, 3L), one_against_one = list(0.3, TRUE), same_subgroups = list(0.3, TRUE), seed = list(0.3, 7) ),
  dirmult_ttest = list(pseudocount = list(0.2, 0.1, 1), scale_sd = list(0.5, 0.3, 1), n_draws = list(1, 3, 10L, 40), conf_level = list(0.2, 0.5, 0.99), seed = list(0.3, 5L, 7)),
  dirmult_lm = list(
    pseudocount = list(0.2, 0.1, 1), scale_model = list(0.4, 'tss', 'clr'), scale_sd = list(0.4, 0, 1), load = list(0.2, 'load'), n_draws = list(1, 3, 10L, 40), se_type = list(0.4, 'hc0', 'classical'), seed = list(0.3, 5L, 7) ),
  rademu = list(
    subjects = list(0.3, 'z', 's', 'h'), penalize = list(0.2, FALSE), score_tests = list(0.5, FALSE, 'g', 'u'), constraint_param = list(0.2, 1), conf_level = list(0.2, 0.5), max_iters = list(0.1, 5, 2000L), tol = list(0.2, 1e-3), max_abs_coef = list(0.1, 20) ) )
MIXED <- c('linda', 'maaslin2', 'maaslin3', 'dirmult_lm')

random_call <- function (fn) {

  n  <- pick(c(4:12, 12, 15, 18, 24, 30, 48))
  D  <- pick(c(1:4, 8, 20, 20, 40, 60))
  mu <- exp(runif(D, 0, 7))
  x  <- matrix(rnbinom(n * D, mu = rep(mu, each = n), size = rep(1 / (0.05 + 2 / mu), each = n)), n)
  if (yes(0.3))  x <- matrix(rpois(n * D, pick(c(0.5, 3, 50))), n)
  if (yes(0.02)) x[sample.int(length(x), 1L)] <- pick(c(NA, -1, Inf, 0.5))
  if (yes(0.3))  x[sample.int(length(x), 1L + length(x) %/% 30L)] <- 5000
  if (yes(0.3))  x[seq_len(n %/% 2), seq_len(D %/% 4)] <- 0
  if (yes(0.8))  rownames(x) <- pick(list(paste0('s', seq_len(n)), sample(n), paste0(accent, n:1)))[[1L]]
  if (yes(0.7))  colnames(x) <- if (yes(0.1)) pick(c('a', 'b'), D, replace = TRUE) else paste0('f', sample(D))

  # A grouping of k levels, of any type.
  group <- function (k = pick(c(2L, 2L, 2L, 3L, 3L, 4L))) {
    g <- if (yes(0.8)) rep_len(seq_len(k), n) else sample.int(k, n, replace = TRUE)
    g <- switch(pick(1:7), letters[g], factor(letters[g], levels = letters[6:1]), g > 1, factor(letters[g], levels = sample(letters[1:k]), ordered = TRUE), LETTERS[g], paste('a', g), as.double(g))
    if (yes(0.07)) g[sample.int(n, 1L)] <- NA
    g
  }
  data <- data.frame(g = group(), h = group(), u = round(rnorm(n), 3), v = sample(n) / 7, s = sort(rep_len(pick(1:3), n) * 0L + rep_len(seq_len(pick(1:3)), n)), z = group(3L), stringsAsFactors = FALSE)
  if (!is.null(rownames(x)) && yes(0.7)) {
    rownames(data) <- rownames(x)
    if (yes(0.5)) data <- data[sample.int(n), , drop = FALSE]
  }

  form <- pick(forms)
  if (form != 'base') x[, D] <- pmax(x[, D], 1)
  args <- list(fn, counts = x)
  if (yes(0.3)) { args$counts <- t(x); args$margin <- 2L }
  args$counts <- switch(form, dgC = sparse(args$counts), dgT = methods::as(sparse(args$counts), 'TsparseMatrix'), slam = slam::as.simple_triplet_matrix(args$counts), args$counts)



  # The groups, or a model.
  if (!'formula' %in% names(formals(fn)) || yes(0.35)) {
    g    <- pick(c('g', 'h'))
    args <- c(args, if (yes(0.8)) list(groups = g, data = data) else list(groups = data[[g]]))
  }
  else {
    f <- pick(list(~ g, ~ g + u, ~ u + g, ~ g + h, ~ g * u, ~ g + z, ~ 0 + g, ~ g + log(v), '~ g + u + v', ~ u, ~ h + splines::ns(v, 2), ~ factor(z) + u))[[1L]]
    if (fn %in% MIXED && yes(0.3)) f <- pick(list(~ g + (1 | z), ~ g + u + (1 | h), '~ u + (1 | z)'))[[1L]]
    if (inherits(f, 'formula')) environment(f) <- globalenv()
    args <- c(args, list(formula = f, data = data))
    if (yes(0.4)) args$term <- intersect(if (inherits(f, 'formula')) all.vars(f) else c('g', 'u'), names(data))[[1L]]
  }
  if ('contrast' %in% names(formals(fn)) && yes(0.3)) args$contrast <- as.character(pick(list(rev(unique(data$g))[1:2], unique(data$h)[1:2], c('b', 'a')), prob = c(4, 2, 1))[[1L]])
  if (yes(0.3)) args$p_adjust <- pick(stats::p.adjust.methods)
  if (yes(0.2)) args$alpha    <- pick(c(0.01, 0.5, 0.9))
  if (yes(0.3) && n >= 8L) {
    args$split <- if (is.null(args$data) || yes(0.2)) data$s else 's'
    if (yes(0.3)) args$split_adjust <- pick(c('all', 'level'))
  }
  for (a in names(MORE[[fn]])) {
    v <- MORE[[fn]][[a]]
    if (!yes(v[[1L]])) next
    v <- v[-1L][[sample.int(length(v) - 1L, 1L)]]
    if (inherits(v, 'formula')) environment(v) <- globalenv()
    if (identical(v, 'given')) v <- round(exp(rnorm(n)), 3)
    if (identical(v, 'table')) {
      v <- cbind(x, x[, 1L] + rpois(n, 5))[, sample(D + 1L), drop = FALSE]
      if (!is.null(rownames(v)) && yes(0.3)) v <- v[sample(n), , drop = FALSE]
      if (!is.null(args$margin)) v <- t(v)
    }
    if (identical(v, 'taxa')) {
      v <- cbind(Phylum = pick(c('P1', 'P2', 'p3', NA), D, replace = TRUE, prob = c(4, 4, 4, 1)), Family = pick(c(letters[1:5], NA), D, replace = TRUE), Genus = paste0('G', seq_len(D)))
      rownames(v) <- if (yes(0.8)) colnames(x)
      if (yes(0.3)) v <- as.data.frame(v)
      if (yes(0.2)) v <- stats::setNames(paste(v[, 1L], v[, 2L], sep = '; '), rownames(v))
    }
    if (identical(v, 'load')) {
      v <- if (is.null(args$data) || yes(0.3)) round(exp(rnorm(n)), 3) else 'v'
      args$scale_model <- args$scale_sd <- NULL
      args$load_sd <- if (yes(0.5)) 0.3 else round(runif(n), 2)
    }
    args[[a]] <- v
  }
  args
}

# Of 60 of each function's calls, how many give a result.
CALLS  <- as.integer(Sys.getenv('MIECO_NATIVE_CALLS', '400'))
result <- c()
for (fn in intersect(names(MORE), strsplit(Sys.getenv('MIECO_NATIVE_FNS', paste(names(MORE), collapse = ' ')), ' ')[[1L]])) {
  for (batch in seq_len(CALLS %/% 50L)) {
    cases <- lapply(stats::setNames(nm = 1:50), function (i) random_call(fn))
    expect_identical(native_differ(cases), character(0), info = paste(fn, batch))
    if (batch == 1L) {
      got <- vapply(cases, function (case) is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error), NA)
      result[[fn]] <- mean(got)
    }
  }
}
# The post-hoc tests of random fits, and structural_zeros().
quiet <- function (expr) suppressWarnings(suppressMessages(tryCatch(expr, error = function (e) NULL)))
for (batch in seq_len(CALLS %/% 50L)) {
  cases <- list()
  for (i in 1:50) {
    fn   <- pick(c('ancombc', 'ancombc2'))
    args <- random_call(fn)[-1L]
    args$split <- args$split_adjust <- NULL
    cases[[paste(i, 'zeros')]] <- c(list('structural_zeros'), args[names(args) %in% c('counts', 'margin', 'data')], list(groups = args$groups %||% 'g', neg_lb = yes(0.5)))
    fit  <- quiet(do.call(fn, args, quote = TRUE))
    if (is.null(fit)) next
    for (test in paste0('ancombc_', c('global', 'pairwise', 'dunnett', 'trend'))) {
      more <- c(if (yes(0.4)) list(groups = pick(c('g', 'h', 'z', 'u', 'factor(z)'))), if (yes(0.3)) list(p_adjust = pick(stats::p.adjust.methods)), if (yes(0.3)) list(alpha = 0.5),
                if (test %in% c('ancombc_dunnett', 'ancombc_trend')) list(n_bootstraps = pick(c(5, 20)), seed = pick(1:9)))
      if (test == 'ancombc_trend' && yes(0.3)) more$patterns <- list(up = matrix(c(1, 0, -1, 1), 2L, byrow = TRUE), peak = matrix(c(1, 0, 1, -1), 2L, byrow = TRUE))
      cases[[paste(i, test)]] <- c(list(test, fit = fit), more)
    }
  }
  expect_identical(native_differ(cases), character(0), info = paste('post-hoc', batch))
  if (batch == 1L) result[['posthoc']] <- mean(vapply(cases, function (case) is.null(call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))$error), NA))
}
print(round(unlist(result), 2))
# Most give a result, and some an error.
expect_true(mean(unlist(result)) > 0.5 && mean(unlist(result)) < 1, info = paste(names(result), round(unlist(result), 2), collapse = ' '))
